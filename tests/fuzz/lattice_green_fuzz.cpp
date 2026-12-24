// Fuzz tests for nimblecas.lattice_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The equation (E - H) G = delta for lattices with random amplitudes, closed forms against the sum over the zone, and the recursion against the solution of a linear system.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.lattice_green;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
using Cell = std::vector<int>;

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }
auto between(fuzz::Source& s, double low, double high) -> double { return low + (high - low) * unit(s); }
auto value(const LatticeValue& v) -> Z { return v.value; }

// Up to three bonds that are different also up to their sign.
auto random_lattice(fuzz::Source& s) -> TightBinding {
    TightBinding l{.dimension = 1 + static_cast<int>(s.below(3)), .site = between(s, -1.0, 1.0), .hoppings = {}};
    const std::uint64_t count = 1 + s.below(3);
    std::vector<Cell> seen;
    for ([[maybe_unused]] const std::uint64_t i : std::views::iota(std::uint64_t{0}, count)) {
        Cell to;
        for ([[maybe_unused]] const int d : std::views::iota(0, l.dimension)) {
            to.push_back(static_cast<int>(s.below(4)) - 1);
        }
        Cell back = to;
        std::ranges::for_each(back, [](int& c) { c = -c; });
        const double re = between(s, 0.2, 1.0);
        const double im = between(s, -0.5, 0.5);
        if (to != back && !std::ranges::contains(seen, to) && !std::ranges::contains(seen, back)) {
            seen.push_back(to);
            l.hoppings.push_back({.to = to, .amplitude = {re, im}});
        }
    }
    if (l.hoppings.empty()) {
        Cell to(static_cast<std::size_t>(l.dimension));
        to.front() = 1;
        l.hoppings.push_back({.to = to});
    }
    return l;
}
auto moved(const Cell& n, const Cell& by, int sign) -> Cell {
    Cell out;
    std::ranges::transform(n, by, std::back_inserter(out), [&](int a, int b) { return a + sign * b; });
    return out;
}

auto equation(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const TightBinding l = random_lattice(s);
    const double width = std::ranges::fold_left(l.hoppings, 0.0, [](double sum, const Hopping& h) { return sum + 2 * std::abs(h.amplitude); });
    const double re = between(s, -1.2, 1.2) * width;
    // In space the imaginary part keeps the number of points small.
    const double im = between(s, l.dimension == 3 ? 0.6 : 0.25, 1.0) * width * (s.below(2) == 0 ? 1 : -1);
    const Z energy{l.site + re, im};
    Cell n;
    for ([[maybe_unused]] const int d : std::views::iota(0, l.dimension)) {
        n.push_back(static_cast<int>(s.below(4)) - 1);
    }
    const bool origin = std::ranges::all_of(n, [](int c) { return c == 0; });
    const auto green = [&](const Cell& c) { return lattice_green(l, energy, c).transform(value); };
    const auto hops = try_fold(l.hoppings, Z{}, [&](Z sum, const Hopping& h) {
        return zip_results(green(moved(n, h.to, -1)), green(moved(n, h.to, 1))).transform(unpacked([&](Z before, Z after) { return sum + h.amplitude * before + std::conj(h.amplitude) * after; }));
    });
    return zip_results(green(n), hops)
        .transform(unpacked([&](Z g, Z sum) {
            const Z rest = (energy - l.site) * g - sum - (origin ? 1.0 : 0.0);
            return verdict(std::abs(rest) <= 1e-9, std::format("{} is left in {} dimensions", std::abs(rest), l.dimension));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

auto closed_forms(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    constexpr std::array kKinds{LatticeKind::chain, LatticeKind::square, LatticeKind::body_centered, LatticeKind::cubic};
    const LatticeKind kind = kKinds.at(s.below(4));
    const double amplitude = between(s, 0.3, 2.0) * (s.below(2) == 0 ? 1 : -1);
    const double site = between(s, -1.0, 1.0);
    const double edge = std::abs(amplitude) * (kind == LatticeKind::chain ? 2 : kind == LatticeKind::square ? 4 : kind == LatticeKind::cubic ? 6 : 8);
    const bool outside = kind == LatticeKind::cubic || s.below(3) == 0;
    const double re = outside ? edge * between(s, 1.2, 2.0) * (s.below(2) == 0 ? 1 : -1) : edge * between(s, -1.2, 1.2);
    const double im = outside ? 0.0 : edge * between(s, 0.2, 1.0) * (s.below(2) == 0 ? 1 : -1);
    const Z energy{site + re, im};
    return zip_results(onsite_green(kind, amplitude, site, energy), nearest_neighbours(kind, amplitude, site).and_then([&](const TightBinding& l) { return lattice_green(l, energy, Cell(static_cast<std::size_t>(l.dimension))); }))
        .transform(unpacked([&](Z closed, const LatticeValue& sum) { return verdict(std::abs(closed - sum.value) <= 1e-9 * std::abs(closed), std::format("{} {} and {} {}", closed.real(), closed.imag(), sum.value.real(), sum.value.imag())); }))
        .value_or(fuzz::Verdict{"no value"});
}

// G of the first site of a random symmetric matrix: by the chain of the recursion, and by elimination.
auto recursion(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const std::size_t n = 1 + s.below(8);
    std::vector<std::vector<double>> h(n, std::vector<double>(n));
    for (const std::size_t i : std::views::iota(std::size_t{0}, n)) {
        for (const std::size_t j : std::views::iota(std::size_t{0}, i + 1)) {
            h[i][j] = h[j][i] = s.below(4) == 0 ? 0.0 : between(s, -1.0, 1.0);
        }
    }
    const double re = between(s, -2.0, 2.0);
    const Z energy{re, between(s, 0.2, 1.0)};
    std::vector<double> start(n);
    start.front() = 3.0;
    const ApplyMatrix apply = [&](std::span<const double> v) { return h | std::views::transform([&](const std::vector<double>& row) { return std::inner_product(row.begin(), row.end(), v.begin(), 0.0); }) | std::ranges::to<std::vector>(); };
    // From the last site on: each one that goes changes the matrix of the others, and at the end 1 / (E - h_00) is left.
    std::vector<std::vector<Z>> left;
    for (const std::size_t i : std::views::iota(std::size_t{0}, n)) {
        left.emplace_back(h[i].begin(), h[i].end());
    }
    while (left.size() > 1) {
        const std::vector<Z> last = left.back();
        left.pop_back();
        for (auto& row : left) {
            const Z factor = row.back() / (energy - last.back());
            for (auto&& [x, y] : std::views::zip(row, last)) {
                x += factor * y;
            }
            row.pop_back();
        }
    }
    const Z want = 1.0 / (energy - left.front().front());
    return recursion_chain(apply, start, 20).and_then([&](const RecursionChain& c) { return recursion_green(c, energy); }).transform([&](Z g) { return verdict(std::abs(g - want) <= 1e-11 * std::abs(want), std::format("{} and not {}", std::abs(g), std::abs(want))); }).value_or(fuzz::Verdict{"no value"});
}

// The row of (E - H) G = 0 for a site A next to the one with the source, on the lattices of two kinds of sites.
auto two_sites(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const int d = 1 + static_cast<int>(s.below(3));
    const double amplitude = between(s, 0.5, 1.5) * (s.below(2) == 0 ? 1 : -1);
    const double re = between(s, -2.0, 2.0) * std::abs(amplitude);
    const Z energy{re, between(s, 1.0, 2.0) * std::abs(amplitude) * (s.below(2) == 0 ? 1 : -1)};
    Cell n;
    for ([[maybe_unused]] const int k : std::views::iota(0, d)) {
        n.push_back(static_cast<int>(s.below(3)) - 1);
    }
    const bool origin = std::ranges::all_of(n, [](int c) { return c == 0; });
    // <n, B|G|0, A> = <-n, A|G|0, B>, since the lattice is the same when it is turned around the middle of a bond. A(n) has the neighbours B(n) and B(n - e_j).
    const auto from_b = [&](const Cell& cell) { return bipartite_green(d, amplitude, energy, moved(Cell(cell.size()), cell, -1), false).transform(value); };
    const auto neighbours = try_fold(std::views::iota(0, d), Z{}, [&](Z sum, int j) {
        Cell cell = n;
        cell.at(static_cast<std::size_t>(j)) -= 1;
        return from_b(cell).transform([&](Z g) { return sum + g; });
    });
    return zip_results(bipartite_green(d, amplitude, energy, n).transform(value), from_b(n), neighbours)
        .transform(unpacked([&](Z g, Z own, Z others) {
            const Z rest = energy * g - amplitude * (own + others) - (origin ? 1.0 : 0.0);
            return verdict(std::abs(rest) <= 1e-9, std::format("{} is left in {} dimensions", std::abs(rest), d));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 2, true), fuzz::any_real(), 0.2);
    const auto kinds = fuzz::integers(0, 5);
    const auto kind = [](std::int64_t k) { return static_cast<LatticeKind>(k); };
    const auto cells = fuzz::integers(-10, 10);
    const auto line = [](double t, double site) { return TightBinding{.dimension = 1, .site = site, .hoppings = {{.to = {1}, .amplitude = {t, 0.5}}}}; };
    return fuzz::Suite("nimblecas.lattice_green", 40)
        .function("nearest_neighbours", [=](std::int64_t k, double t, double site) { return nearest_neighbours(kind(k), t, site).transform([](const TightBinding& l) { return l.hoppings.size(); }); }, kinds, number, number)
        .function("lattice_energy", [=](double t, double site, double k) { return lattice_energy(line(t, site), std::array{k}); }, number, number, number)
        .function("lattice_green", [=](double t, double re, double im, std::int64_t n) { return lattice_green(line(t, 0), {re, im + 0.1}, Cell{static_cast<int>(n)}); }, number, number, number, cells)
        .function("lattice_density_of_states", [=](double t, double e) { return lattice_density_of_states(line(t, 0), 3 + std::abs(e)); }, fuzz::magnitudes(-2, 0, true), number)
        .function("onsite_green", [=](std::int64_t k, double t, double re, double im) { return onsite_green(kind(k), t, 0.5, {re, im}); }, kinds, number, number, number)
        .function("bipartite_green", [=](double t, double re, double im, std::int64_t n) { return bipartite_green(1, t, {re, im + 0.1}, Cell{static_cast<int>(n)}, n % 2 == 0); }, number, number, number, cells)
        .function("recursion_chain", [](double a, double b, std::int64_t steps) { return recursion_chain([=](std::span<const double> v) { return std::vector<double>{a * v.front() + b * v.back(), b * v.front()}; }, {1, a}, static_cast<int>(steps)).transform([](const RecursionChain& c) { return c.site.size(); }); }, number, number, fuzz::integers(-1, 1001))
        .function("recursion_green", [](double a, double b, double re, double im) { return recursion_green({.site = {a, b}, .coupling = {b}}, {re, im}, a > 0); }, number, number, number, number)
        .law("equation", equation, seeds)
        .law("closed_forms", closed_forms, seeds)
        .law("recursion", recursion, seeds)
        .law("two_sites", two_sites, seeds)
        .run();
}
