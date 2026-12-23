// Fuzz tests for nimblecas.quantum_states (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.quantum_states;
import nimblecas.fuzz;

using namespace nimblecas;
using cd = std::complex<double>;

namespace {

constexpr cd i_unit{0.0, 1.0};
auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto close(double a, double b, double absolute = 1e-9) -> bool { return std::abs(a - b) <= absolute * std::max(1.0, std::abs(b)); }
auto same(const StateMatrix& a, const StateMatrix& b, double absolute = 1e-9) -> bool {
    const auto d = add(a, b.scaled(-1));
    return d && d->size() <= absolute * std::max(1.0, a.size());
}
auto same(const Result<StateMatrix>& a, const Result<StateMatrix>& b, double absolute = 1e-9) -> bool { return a && b && same(*a, *b, absolute); }

// Random objects of dimension n. One draw in four has whole entries, so that many are equal or 0.
class Draw {
public:
    explicit Draw(std::uint64_t seed) : source_(seed), whole_(source_.below(4) == 0) {}
    auto number() -> double { return whole_ ? static_cast<double>(source_.below(5)) - 2 : fuzz::reals(-2, 2).draw(source_); }
    auto below(std::uint64_t n) -> std::size_t { return static_cast<std::size_t>(source_.below(n)); }
    auto vector(std::size_t n) -> std::vector<cd> {
        std::vector<cd> out;
        for (std::size_t i = 0; i < n; ++i) {
            out.emplace_back(number(), number());
        }
        return out;
    }
    auto matrix(std::size_t n) -> StateMatrix {
        std::vector<std::vector<cd>> rows;
        for (std::size_t i = 0; i < n; ++i) {
            rows.push_back(vector(n));
        }
        return StateMatrix::from_rows(rows).value();
    }
    auto hermitian(std::size_t n) -> StateMatrix {
        const auto a = matrix(n);
        return add(a, a.adjoint()).value();
    }
    // A mixture of 1 .. n pure states.
    auto state(std::size_t n) -> StateMatrix {
        StateMatrix sum(n);
        for (std::size_t k = below(n) + 1; k > 0; --k) {
            auto v = vector(n);
            v.front() += 5.0;  // never 0
            sum = add(sum, StateMatrix::outer(v, v).value()).value();
        }
        return sum.scaled(1.0 / sum.trace());
    }
    auto unitary(std::size_t n) -> StateMatrix {
        return hermitian_function(hermitian(n), [](double e) { return std::polar(1.0, e); }).value();
    }

private:
    fuzz::Source source_;
    bool whole_;
};
auto turned(const StateMatrix& u, const StateMatrix& a) -> StateMatrix { return multiply(multiply(u, a).value(), u.adjoint()).value(); }

auto algebra(std::uint64_t seed, std::int64_t size) -> fuzz::Verdict {
    Draw draw(seed);
    const auto n = static_cast<std::size_t>(size);
    const auto a = draw.matrix(n);
    const auto b = draw.matrix(n);
    const auto c = draw.matrix(2);
    const auto d = draw.matrix(2);
    const auto left = tensor_product(a, c).and_then([&](const auto& x) { return tensor_product(b, d).and_then([&](const auto& y) { return multiply(x, y); }); });
    const auto right = tensor_product(multiply(a, b).value(), multiply(c, d).value());
    const auto bracket = state_commutator(a, b);
    return holds(same(left, right) && same(multiply(a, b).value().adjoint(), multiply(b.adjoint(), a.adjoint()).value()) && bracket &&
                     std::abs(bracket->trace()) < 1e-9 && same(add(*bracket, multiply(b, a).value()).value(), multiply(a, b).value()),
                 "products");
}
auto spectrum(std::uint64_t seed, std::int64_t size) -> fuzz::Verdict {
    Draw draw(seed);
    const auto n = static_cast<std::size_t>(size);
    const auto a = draw.hermitian(n);
    const auto s = hermitian_spectrum(a);
    if (!s || !std::ranges::is_sorted(s->values)) {
        return "no spectrum";
    }
    const auto& v = s->vectors;
    StateMatrix diagonal(n);
    double sum = 0.0;
    for (const auto& [i, e] : std::views::zip(std::views::iota(std::size_t{0}), s->values)) {
        diagonal.set(i, i, e);
        sum += e;
    }
    // f(A) for a square and an exponential.
    const auto squared = hermitian_function(a, [](double e) { return cd{e * e}; });
    const auto u = hermitian_function(a, [](double e) { return std::polar(1.0, e); });
    return holds(same(multiply(v, v.adjoint()).value(), StateMatrix::identity(n), 1e-12) && same(turned(v, diagonal), a, 1e-12) &&
                     close(sum, a.trace().real(), 1e-11) && same(squared, multiply(a, a), 1e-11) && u &&
                     same(multiply(*u, u->adjoint()).value(), StateMatrix::identity(n), 1e-12),
                 "V D V+ = A");
}
// The rows of the matrix that from_rows made are the rows given to it, and a write through a row is seen by the entry.
auto rows_of(std::uint64_t seed, std::int64_t size) -> fuzz::Verdict {
    std::mt19937_64 engine(seed);
    std::uniform_real_distribution<double> entry(-1.0, 1.0);
    const auto n = static_cast<std::size_t>(size);
    std::vector<std::vector<cd>> rows(n, std::vector<cd>(n));
    for (cd& x : rows | std::views::join) {
        x = cd{entry(engine), entry(engine)};
    }
    auto m = StateMatrix::from_rows(rows);
    if (!m) {
        return holds(false, "from_rows refused a square matrix");
    }
    for (const auto& [i, given] : std::views::zip(std::views::iota(std::size_t{0}), rows)) {
        if (!std::ranges::equal(std::as_const(*m).row(i), given)) {
            return holds(false, std::format("row {}", i));
        }
    }
    m->row(n - 1).back() = cd{2.0, 3.0};
    return holds(std::as_const(*m).row(n - 1).back() == cd{2.0, 3.0} &&
                     std::ranges::equal(std::as_const(*m).row(0) | std::views::take(n - 1), rows.front() | std::views::take(n - 1)),
                 "a write through a row");
}
auto measures(std::uint64_t seed, std::int64_t size) -> fuzz::Verdict {
    Draw draw(seed);
    const auto n = static_cast<std::size_t>(size);
    const auto rho = draw.state(n);
    const auto sigma = draw.state(n);
    const auto u = draw.unitary(n);
    const auto s = von_neumann_entropy(rho);
    const auto p = purity(rho);
    const auto f = fidelity(rho, sigma);
    const auto t = trace_distance(rho, sigma);
    if (!is_density_matrix(rho) || !s || !p || !f || !t) {
        return "refused";
    }
    const double most = std::log2(static_cast<double>(n));
    // Bounds of Fuchs and van de Graaf; Pinsker; symmetry; nothing changes under a unitary map.
    if (*s < 0 || *s > most + 1e-9 || *p > 1 + 1e-9 || *p < 1 / static_cast<double>(n) - 1e-9 || -std::log2(*p) > *s + 1e-9 ||
        1 - std::sqrt(*f) > *t + 1e-7 || *t > std::sqrt(1 - std::min(1.0, *f)) + 1e-7) {
        return std::format("bounds: S {}, purity {}, F {}, T {}", *s, *p, *f, *t);
    }
    const auto relative = relative_entropy(rho, sigma);
    const auto to_mixed = relative_entropy(rho, StateMatrix::identity(n).scaled(1 / static_cast<double>(n)));
    const auto a = draw.hermitian(n);
    return holds(close(*f, fidelity(sigma, rho).value(), 1e-6) && close(*s, von_neumann_entropy(turned(u, rho)).value(), 1e-8) &&
                     close(*t, trace_distance(turned(u, rho), turned(u, sigma)).value()) && close(*f, fidelity(turned(u, rho), turned(u, sigma)).value(), 1e-6) &&
                     to_mixed && close(*to_mixed, most - *s, 1e-8) && (!relative || *relative >= 2 * *t * *t / std::numbers::ln2 - 1e-8) &&
                     std::abs(expectation(rho, a).value().imag()) < 1e-9,
                 "the measures");
}
auto pure(std::uint64_t seed, std::int64_t size) -> fuzz::Verdict {
    Draw draw(seed);
    const auto v = draw.vector(static_cast<std::size_t>(size));
    const auto w = draw.vector(static_cast<std::size_t>(size));
    const auto a = pure_state(v);
    const auto b = pure_state(w);
    if (!a || !b) {
        const auto zero = [](const auto& x) { return std::ranges::all_of(x, [](cd z) { return z == 0.0; }); };
        return holds(zero(v) || zero(w), "refused");
    }
    cd inner = 0.0;
    double nv = 0.0;
    double nw = 0.0;
    for (const auto& [x, y] : std::views::zip(v, w)) {
        inner += std::conj(x) * y;
        nv += std::norm(x);
        nw += std::norm(y);
    }
    const double overlap = std::norm(inner) / nv / nw;
    return holds(close(purity(*a).value(), 1) && std::abs(von_neumann_entropy(*a).value()) < 1e-7 && close(fidelity(*a, *b).value(), overlap, 1e-7) &&
                     close(trace_distance(*a, *b).value(), std::sqrt(std::max(0.0, 1 - overlap)), 1e-7),
                 "pure states");
}
auto thermal(std::uint64_t seed, std::int64_t size, double temperature) -> fuzz::Verdict {
    Draw draw(seed);
    const auto h = draw.hermitian(static_cast<std::size_t>(size));
    const auto rho = thermal_state(h, temperature);
    // It has the least free energy E - T S.
    const auto free_energy = [&](const StateMatrix& r) { return expectation(r, h).value().real() - temperature * std::numbers::ln2 * von_neumann_entropy(r).value(); };
    return holds(rho && is_density_matrix(*rho) && state_commutator(*rho, h).value().size() < 1e-9 &&
                     free_energy(*rho) <= free_energy(draw.state(static_cast<std::size_t>(size))) + 1e-8,
                 "the free energy");
}
auto parts(std::uint64_t seed, std::int64_t first, std::int64_t second) -> fuzz::Verdict {
    Draw draw(seed);
    const auto da = static_cast<std::size_t>(first);
    const auto db = static_cast<std::size_t>(second);
    const auto a = draw.state(da);
    const auto b = draw.state(db);
    const auto product = tensor_product(a, b).value();
    if (!same(partial_trace(product, da, db, true), Result<StateMatrix>{a}) || !same(partial_trace(product, da, db, false), Result<StateMatrix>{b}) ||
        negativity(product, da, db).value() > 1e-9 || mutual_information(product, da, db).value() > 1e-7) {
        return "a product state";
    }
    const auto rho = draw.state(da * db);
    const auto twice = partial_transpose(rho, da, db).and_then([&](const auto& x) { return partial_transpose(x, da, db); });
    // Local unitary maps change none of the measures.
    const auto u = tensor_product(draw.unitary(da), draw.unitary(db)).value();
    if (!same(twice, Result<StateMatrix>{rho}, 1e-15) || !close(negativity(rho, da, db).value(), negativity(turned(u, rho), da, db).value(), 1e-8) ||
        !close(mutual_information(rho, da, db).value(), mutual_information(turned(u, rho), da, db).value(), 1e-7)) {
        return "local maps";
    }
    // A pure state: N = ((sum s)^2 - 1) / 2, and both parts have the entropy of s^2.
    auto psi = draw.vector(da * db);
    psi.front() += 5.0;
    const auto s = schmidt_coefficients(psi, da, db);
    const auto whole = pure_state(psi).value();
    if (!s || s->size() != std::min(da, db)) {
        return "Schmidt";
    }
    const double sum = std::ranges::fold_left(*s, 0.0, std::plus{});
    return holds(close(negativity(whole, da, db).value(), (sum * sum - 1) / 2, 1e-7) &&
                     close(mutual_information(whole, da, db).value(), 2 * von_neumann_entropy(partial_trace(whole, da, db, true).value()).value(), 1e-6),
                 "a pure state of two parts");
}
auto qubits(std::uint64_t seed) -> fuzz::Verdict {
    Draw draw(seed);
    const auto rho = draw.state(4);
    const auto c = concurrence(rho);
    const auto n = negativity(rho, 2, 2);
    const auto u = tensor_product(draw.unitary(2), draw.unitary(2)).value();
    auto psi = draw.vector(4);
    psi.front() += 5.0;
    const double norm = std::ranges::fold_left(psi, 0.0, [](double s, cd z) { return s + std::norm(z); });
    const double pure = 2 * std::abs(psi.at(0) * psi.at(3) - psi.at(1) * psi.at(2)) / norm;
    const auto whole = pure_state(psi).value();
    // Verstraete: sqrt((1 - C)^2 + C^2) - (1 - C) <= 2 N <= C. For a pure state the entanglement is the
    // entropy of a part.
    return holds(c && n && 2 * *n <= *c + 1e-7 && 2 * *n >= std::hypot(1 - *c, *c) - (1 - *c) - 1e-7 && close(*c, concurrence(turned(u, rho)).value(), 1e-6) &&
                     close(concurrence(whole).value(), pure, 1e-6) &&
                     close(entanglement_of_formation(whole).value(), von_neumann_entropy(partial_trace(whole, 2, 2, true).value()).value(), 1e-5),
                 std::format("C {}, N {}, pure {}", c.value_or(-1), n.value_or(-1), pure));
}
auto channel(std::uint64_t seed, double p, double q) -> fuzz::Verdict {
    Draw draw(seed);
    const auto rho = draw.state(2);
    const auto sigma = draw.state(2);
    const auto expected = [&](double keep_z, double keep_xy, double shift) {
        const double z = (rho.at(0, 0) - rho.at(1, 1)).real() * keep_z + shift;
        const cd x = rho.at(0, 1) * keep_xy;
        return StateMatrix::from_rows({{(1 + z) / 2, x}, {std::conj(x), (1 - z) / 2}});
    };
    const std::array found{depolarizing_channel(p), amplitude_damping_channel(p), phase_damping_channel(p)};
    const std::array wanted{expected(1 - p, 1 - p, 0), expected(1 - p, std::sqrt(1 - p), p), expected(1, std::sqrt(1 - p), 0)};
    for (const auto& [k, want] : std::views::zip(found, wanted)) {
        if (!k) {
            return "refused";
        }
        const auto out = apply_channel(*k, rho);
        const auto choi = choi_matrix(*k);
        if (!same(out, want) || trace_distance(*out, apply_channel(*k, sigma).value()).value() > trace_distance(rho, sigma).value() + 1e-9) {
            return "the state, or the distance grows";
        }
        if (!choi || hermitian_spectrum(*choi)->values.front() < -1e-12 || !same(partial_trace(*choi, 2, 2, true), Result<StateMatrix>{StateMatrix::identity(2)})) {
            return "the matrix of Choi";
        }
    }
    // Two dampings are one that keeps the product of the shares kept. The loss 1 - kept is not used for it: near
    // 1 it loses the digits of `kept`, of which the channel takes the square root.
    const double kept = (1 - p) * (1 - q);
    const auto two = apply_channel(*found.at(1), rho).and_then([&](const auto& r) { return apply_channel(amplitude_damping_channel(q).value(), r); });
    return holds(same(two, expected(kept, std::sqrt(kept), 1 - kept)), "composition");
}
auto open_system(std::uint64_t seed, std::int64_t size, double time) -> fuzz::Verdict {
    Draw draw(seed);
    const auto n = static_cast<std::size_t>(size);
    const auto h = draw.hermitian(n).scaled(0.3);
    const std::vector jumps{draw.matrix(n).scaled(0.3), draw.matrix(n).scaled(0.2)};
    const auto rho = draw.state(n);
    const auto rate = lindblad_generator(h, jumps, rho);
    const auto later = lindblad_evolve(h, jumps, rho, time);
    const auto half = lindblad_evolve(h, jumps, rho, time / 2).and_then([&](const auto& r) { return lindblad_evolve(h, jumps, r, time / 2); });
    if (!rate || std::abs(rate->trace()) > 1e-10 || !later || !is_density_matrix(*later) || !same(later, half)) {
        return "the evolution";
    }
    if (!same(lindblad_evolve(h, {}, rho, time), evolve_state(h, rho, time))) {
        return "without jumps";
    }
    const auto steady = lindblad_steady_state(h, jumps);
    if (!steady) {
        return fuzz::pass();  // more than one, or too close to that
    }
    return holds(is_density_matrix(*steady) && lindblad_generator(h, jumps, *steady).value().size() < 1e-7, "the steady state");
}
// Two levels with rates up and down, against the solution of the Bloch equations. The other law
// draws rates near 1 only, and tests a residual, which is small for a wrong state when the rates are.
auto weakly_damped(double a, double b, double up, double down) -> fuzz::Verdict {
    const auto h = StateMatrix::from_rows({{b, a}, {a, -b}}).value();
    const std::array jumps{StateMatrix::from_rows({{0, std::sqrt(up)}, {0, 0}}).value(), StateMatrix::from_rows({{0, 0}, {std::sqrt(down), 0}}).value()};
    const double both = up + down;
    const double turn = 16 * b * b + both * both;
    const double z = (up - down) / both * turn / (turn + 8 * a * a);
    const double y = -4 * a * both * z / turn;
    const double x = -4 * b * y / both;
    const auto rho = lindblad_steady_state(h, jumps);
    if (!rho) {
        return holds(both < 1e-6 * (1 + std::hypot(a, b)), "refused");
    }
    return holds(same(rho, StateMatrix::from_rows({{(1 + z) / 2, cd{x, -y} / 2.0}, {cd{x, y} / 2.0, (1 - z) / 2}}), 1e-7), "the Bloch equations");
}
auto scaled_pure(std::uint64_t seed, std::int64_t size, double scale) -> fuzz::Verdict {
    Draw draw(seed);
    auto v = draw.vector(static_cast<std::size_t>(size));
    if (std::ranges::all_of(v, [](cd z) { return z == 0.0; })) {
        return fuzz::skip();
    }
    const auto rho = pure_state(v);
    std::ranges::transform(v, v.begin(), [scale](cd z) { return z * scale; });
    return holds(rho.has_value() && same(pure_state(v), rho, 1e-12), "the scale of the amplitudes matters");
}
auto unitary(std::uint64_t seed, std::int64_t size, double time) -> fuzz::Verdict {
    Draw draw(seed);
    const auto n = static_cast<std::size_t>(size);
    const auto h = draw.hermitian(n);
    const auto rho = draw.state(n);
    const auto later = evolve_state(h, rho, time);
    const auto back = later.and_then([&](const auto& r) { return evolve_state(h, r, -time); });
    // d rho / dt = -i [H, rho].
    constexpr double step = 1e-4;
    const auto slope = add(evolve_state(h, rho, step).value(), evolve_state(h, rho, -step).value().scaled(-1)).value().scaled(1 / (2 * step));
    return holds(same(back, Result<StateMatrix>{rho}) && close(purity(*later).value(), purity(rho).value()) &&
                     same(slope, state_commutator(h, rho).value().scaled(-i_unit), 1e-4),
                 "unitary evolution");
}
auto fermions(std::uint64_t seed, std::int64_t modes) -> fuzz::Verdict {
    Draw draw(seed);
    std::vector<StateMatrix> c;
    for (std::int64_t k = 0; k < modes; ++k) {
        c.push_back(fermion_annihilation(modes, k).value());
    }
    const auto one = StateMatrix::identity(c.front().dimension());
    for (std::size_t i = 0; i < c.size(); ++i) {
        for (std::size_t j = 0; j < c.size(); ++j) {
            const auto anti = [](const StateMatrix& a, const StateMatrix& b) { return add(multiply(a, b).value(), multiply(b, a).value()).value(); };
            if (anti(c.at(i), c.at(j)).size() != 0 || !same(anti(c.at(i), c.at(j).adjoint()), one.scaled(i == j ? 1 : 0), 0)) {
                return "{c, c+} = 1";
            }
        }
    }
    // The levels of the operator are the sums over the occupied levels of h.
    const auto h = draw.hermitian(static_cast<std::size_t>(modes));
    const auto single = hermitian_spectrum(h)->values;
    std::vector<double> sums{0.0};
    for (const double e : single) {
        const auto before = sums;
        for (const double s : before) {
            sums.push_back(s + e);
        }
    }
    std::ranges::sort(sums);
    const auto many = fermion_quadratic(h).and_then(hermitian_spectrum);
    return holds(many && std::ranges::equal(many->values, sums, [](double a, double b) { return close(a, b, 1e-9); }), "the sums of levels");
}
auto bosons(std::int64_t levels) -> fuzz::Verdict {
    const auto a = boson_annihilation(levels).value();
    auto bracket = state_commutator(a, a.adjoint()).value();
    const auto n = static_cast<std::size_t>(levels);
    bracket.set(n - 1, n - 1, bracket.at(n - 1, n - 1) + static_cast<double>(levels));
    return holds(same(bracket, StateMatrix::identity(n), 1e-12), "[a, a+] = 1 below the last state");
}
auto dirac(double x, double y, double z, double mass) -> fuzz::Verdict {
    std::array<StateMatrix, 4> g{};
    for (std::size_t mu = 0; mu < 4; ++mu) {
        g.at(mu) = dirac_gamma(static_cast<std::int64_t>(mu)).value();
    }
    const auto five = dirac_gamma(5).value();
    for (std::size_t mu = 0; mu < 4; ++mu) {
        for (std::size_t nu = 0; nu < 4; ++nu) {
            const auto sum = add(multiply(g.at(mu), g.at(nu)).value(), multiply(g.at(nu), g.at(mu)).value()).value();
            if (!same(sum, StateMatrix::identity(4).scaled(mu != nu ? 0 : mu == 0 ? 2 : -2), 0)) {
                return "{g, g} = 2 eta";
            }
        }
        if (add(multiply(g.at(mu), five).value(), multiply(five, g.at(mu)).value()).value().size() != 0) {
            return "gamma5";
        }
    }
    const double energy = std::sqrt(x * x + y * y + z * z + mass * mass);
    auto slash = g.at(0).scaled(energy);
    for (const auto& [k, p] : std::views::zip(std::views::iota(std::size_t{1}), std::array{x, y, z})) {
        slash = add(slash, g.at(k).scaled(-p)).value();
    }
    const auto up = dirac_spinor(mass, {x, y, z}, true).value();
    const auto down = dirac_spinor(mass, {x, y, z}, false).value();
    // The sum over the spins of u u-bar is p-slash + m.
    const auto bar = [&](const auto& u) { return multiply(StateMatrix::outer(u, u).value(), g.at(0)).value(); };
    return holds(same(add(bar(up), bar(down)).value(), add(slash, StateMatrix::identity(4).scaled(mass)).value(), 1e-12), "the sum over the spins");
}
// Levels rise with n and k, are below the Bohr levels, and approach them for small Z.
auto relativistic(double z, std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    const auto e = dirac_hydrogen_level(z, n, k);
    constexpr double alpha = 7.2973525643e-3;
    if (k > n) {
        return holds(!e, "k > n");
    }
    const auto nd = static_cast<double>(n);
    const double bohr = -std::pow(z * alpha / nd, 2) / 2;
    const double fine = bohr * (1 + std::pow(z * alpha / nd, 2) * (nd / static_cast<double>(k) - 0.75));
    const double small = std::pow(z * alpha / static_cast<double>(k), 4);
    return holds(e && *e < 0 && (n == 1 || k == n || *e > dirac_hydrogen_level(z, n - 1, k).value()) && *e < bohr * (1 - 1e-15) &&
                     std::abs(*e / fine - 1) < 5 * small,
                 std::format("{} and {}", e.value_or(0), fine));
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    const auto seed = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.quantum_states", 60)
        .function("StateMatrix::row", rows_of, seed, integers(1, 6))
        .function("add", algebra, seed, integers(1, 5))
        .function("multiply", algebra, seed, integers(1, 5))
        .function("tensor_product", algebra, seed, integers(1, 5))
        .function("state_commutator", algebra, seed, integers(1, 5))
        .function("hermitian_spectrum", spectrum, seed, integers(1, 12))
        .function("hermitian_function", spectrum, seed, integers(1, 12))
        .function("is_density_matrix", measures, seed, integers(1, 6))
        .function("purity", measures, seed, integers(1, 6))
        .function("von_neumann_entropy", measures, seed, integers(1, 6))
        .function("relative_entropy", measures, seed, integers(1, 6))
        .function("fidelity", measures, seed, integers(1, 6))
        .function("trace_distance", measures, seed, integers(1, 6))
        .function("expectation", measures, seed, integers(1, 6))
        .function("pure_state", pure, seed, integers(1, 6))
        .function("thermal_state", thermal, seed, integers(1, 6), reals(0.05, 20))
        .function("partial_trace", parts, seed, integers(1, 4), integers(1, 4))
        .function("partial_transpose", parts, seed, integers(1, 4), integers(1, 4))
        .function("negativity", parts, seed, integers(1, 4), integers(1, 4))
        .function("mutual_information", parts, seed, integers(1, 4), integers(1, 4))
        .function("schmidt_coefficients", parts, seed, integers(1, 4), integers(1, 4))
        .function("concurrence", qubits, seed)
        .function("entanglement_of_formation", qubits, seed)
        .function("apply_channel", channel, seed, reals(0, 1), reals(0, 1))
        .function("depolarizing_channel", channel, seed, reals(0, 1), reals(0, 1))
        .function("amplitude_damping_channel", channel, seed, reals(0, 1), reals(0, 1))
        .function("phase_damping_channel", channel, seed, reals(0, 1), reals(0, 1))
        .function("choi_matrix", channel, seed, reals(0, 1), reals(0, 1))
        .function("lindblad_generator", open_system, seed, integers(1, 3), reals(0, 3))
        .function("lindblad_evolve", open_system, seed, integers(1, 3), reals(0, 3))
        .function("lindblad_steady_state", open_system, seed, integers(1, 3), reals(0, 3))
        .law("steady state of a weakly damped system", weakly_damped, reals(-2, 2), reals(0.05, 2), fuzz::magnitudes(-12, 1), fuzz::magnitudes(-12, 1))
        .law("pure state at any scale", scaled_pure, seed, integers(1, 6), fuzz::magnitudes(-290, 290))
        .function("evolve_state", unitary, seed, integers(1, 6), reals(-10, 10))
        .function("fermion_annihilation", fermions, seed, integers(1, 4))
        .function("fermion_quadratic", fermions, seed, integers(1, 4))
        .function("boson_annihilation", bosons, integers(1, 40))
        .function("dirac_gamma", dirac, reals(-9, 9), reals(-9, 9), reals(-9, 9), reals(0.1, 5))
        .function("dirac_spinor", dirac, reals(-9, 9), reals(-9, 9), reals(-9, 9), reals(0.1, 5))
        .function("dirac_hydrogen_level", relativistic, reals(1, 60), integers(1, 8), integers(1, 8))
        .run();
}
