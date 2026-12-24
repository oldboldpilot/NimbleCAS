// Fuzz tests for nimblecas.dyson_series (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The equations of Dyson and of Lippmann and Schwinger themselves for random matrices, series that add up to their solutions, and in time a unitary sum whose terms
// go like powers of the strength.

import std;
import nimblecas.core;
import nimblecas.dyson_series;
import nimblecas.fuzz;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }

auto hermitian(fuzz::Source& s, std::size_t n, double size) -> ComplexRows {
    ComplexRows h(n, std::vector<Z>(n));
    for (const std::size_t i : std::views::iota(std::size_t{0}, n)) {
        for (const std::size_t j : std::views::iota(std::size_t{0}, i + 1)) {
            const double re = size * (2 * unit(s) - 1);
            const double im = i == j ? 0.0 : size * (2 * unit(s) - 1);
            h[i][j] = {re, im};
            h[j][i] = {re, -im};
        }
    }
    return h;
}
auto times(const ComplexRows& a, const ComplexRows& b) -> ComplexRows {
    ComplexRows out;
    for (const auto& row : a) {
        std::vector<Z> sum(b.front().size());
        for (const auto& [x, other] : std::views::zip(row, b)) {
            for (auto&& [into, y] : std::views::zip(sum, other)) {
                into += x * y;
            }
        }
        out.push_back(std::move(sum));
    }
    return out;
}
auto plus(ComplexRows a, const ComplexRows& b, double factor = 1.0) -> ComplexRows {
    for (auto&& [into, row] : std::views::zip(a, b)) {
        for (auto&& [x, y] : std::views::zip(into, row)) {
            x += factor * y;
        }
    }
    return a;
}
auto size_of(const ComplexRows& a) -> double {
    return std::ranges::fold_left(a | std::views::join, 0.0, [](double most, Z z) { return std::max(most, std::abs(z)); });
}
auto sum_of(const std::vector<ComplexRows>& terms) -> ComplexRows {
    return std::ranges::fold_left(terms | std::views::drop(1), terms.front(), [](ComplexRows sum, const ComplexRows& t) { return plus(std::move(sum), t); });
}

auto equations(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const std::size_t n = 1 + s.below(5);
    const ComplexRows h0 = hermitian(s, n, 1.0);
    const ComplexRows v = hermitian(s, n, 1.0);
    const Z energy{4 * unit(s) - 2, 0.3 + unit(s)};
    return resolvent_matrix(h0, energy).and_then([&](const ComplexRows& g0) {
        return zip_results(resolvent_matrix(plus(h0, v), energy), dyson_green(g0, v), transition_matrix(g0, v)).transform(unpacked([&](const ComplexRows& whole, const ComplexRows& g, const ComplexRows& t) {
            const double a = size_of(plus(whole, g, -1));
            const double b = size_of(plus(plus(t, v, -1), times(v, times(g0, t)), -1));
            const double c = size_of(plus(plus(g, g0, -1), times(g0, times(t, g0)), -1));
            return verdict(std::max({a, b, c}) <= 1e-11, std::format("left: {}, {}, {}", a, b, c));
        }));
    }).value_or(fuzz::Verdict{"no matrix"});
}

auto series(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const std::size_t n = 1 + s.below(5);
    const ComplexRows h0 = hermitian(s, n, 1.0);
    const ComplexRows v = hermitian(s, n, 0.1);
    const Z energy{4 * unit(s) - 2, 1.0 + unit(s)};
    return resolvent_matrix(h0, energy).and_then([&](const ComplexRows& g0) {
        return zip_results(born_radius(g0, v), born_terms(g0, v, 200), dyson_terms(g0, v, 200), transition_matrix(g0, v), dyson_green(g0, v)).transform(unpacked([&](double radius, const auto& born, const auto& dyson, const ComplexRows& t, const ComplexRows& g) {
            const bool sums = size_of(plus(sum_of(born), t, -1)) <= 1e-12 && size_of(plus(sum_of(dyson), g, -1)) <= 1e-12;
            // The terms fall like the powers of the radius.
            const double fall = size_of(born[40]) == 0.0 ? 0.0 : std::pow(size_of(born[60]) / size_of(born[40]), 0.05);
            return verdict(radius < 0.9 ? sums && fall <= 1.6 * radius + 1e-9 : true, std::format("radius {}, the terms fall by {}", radius, fall));
        }));
    }).value_or(fuzz::Verdict{"no matrix"});
}

auto in_time(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const std::size_t n = 1 + s.below(4);
    const ComplexRows h0 = hermitian(s, n, 1.0);
    const ComplexRows v = hermitian(s, n, 0.5);
    const double t = 4 * unit(s) - 2;
    const ComplexRows none(n, std::vector<Z>(n));
    return zip_results(time_ordered_terms(h0, v, t, 30), time_ordered_terms(plus(h0, v), none, t, 0), time_ordered_terms(h0, plus(none, v, 0.5), t, 3)).transform(unpacked([&](const auto& terms, const auto& whole, const auto& half) {
        const double rest = size_of(plus(sum_of(terms), whole.front(), -1));
        const double power = size_of(plus(half[3], terms[3], -0.125));
        return verdict(rest <= 1e-12 && power <= 1e-14, std::format("{} and {}", rest, power));
    })).value_or(fuzz::Verdict{"no matrix"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 2, true), fuzz::any_real(), 0.2);
    const auto two = [](double a, double b) { return ComplexRows{{a, Z{0.0, b}}, {b, 1.0}}; };
    const auto orders = fuzz::integers(-1, 20);
    return fuzz::Suite("nimblecas.dyson_series", 60)
        .function("resolvent_matrix", [=](double a, double b, double re) { return resolvent_matrix(two(a, b), re); }, number, number, number)
        .function("dyson_green", [=](double a, double b, double c) { return dyson_green(two(a, b), two(c, a)); }, number, number, number)
        .function("transition_matrix", [=](double a, double b, double c) { return transition_matrix(two(a, b), two(c, a)); }, number, number, number)
        .function("born_terms", [=](double a, double b, std::int64_t order) { return born_terms(two(a, b), two(b, a), static_cast<int>(order)); }, number, number, orders)
        .function("dyson_terms", [=](double a, double b, std::int64_t order) { return dyson_terms(two(a, b), two(b, a), static_cast<int>(order)); }, number, number, orders)
        .function("born_radius", [=](double a, double b) { return born_radius(two(a, b), two(b, a)); }, number, number)
        .function("time_ordered_terms", [=](double a, double b, double t, std::int64_t order) { return time_ordered_terms(two(a, b), two(b, a), t, static_cast<int>(order)); }, number, number, number, orders)
        .law("equations", equations, seeds)
        .law("series", series, seeds)
        .law("in_time", in_time, seeds)
        .run();
}
