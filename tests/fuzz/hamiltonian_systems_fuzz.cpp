// Fuzz tests for nimblecas.hamiltonian_systems (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.hamiltonian_systems;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Vec = std::vector<double>;

template <class T>
auto count(const Result<T>& r) -> Result<std::size_t> {
    if (!r) {
        return make_error<std::size_t>(r.error());
    }
    return std::size_t{1};
}

// The pendulum, force -k sin q.
auto pendulum(double k) -> ForceField {
    return [k](std::span<const double> q, std::span<double> f) -> Result<void> {
        std::ranges::transform(q, f.begin(), [k](double v) { return -k * std::sin(v); });
        return {};
    };
}

auto linear(double a) -> OdeRhs {
    return [a](double, std::span<const double> y, std::span<double> d) -> Result<void> {
        std::ranges::transform(y, d.begin(), [a](double v) { return a * v; });
        return {};
    };
}

// Both methods of splitting run backwards to where they started.
auto reversible(double q, double p, double h, std::int64_t which) -> Verdict {
    const auto method = which == 0 ? SymplecticMethod::stormer_verlet : SymplecticMethod::yoshida4;
    const auto there = symplectic_integrate(pendulum(1.0), {{q}, {p}}, h, 50, method);
    if (!there) {
        return std::string{to_string_view(there.error())};
    }
    const auto back = symplectic_integrate(pendulum(1.0), there->back(), -h, 50, method);
    if (!back) {
        return std::string{to_string_view(back.error())};
    }
    return std::abs(back->back().q[0] - q) < 1e-9 && std::abs(back->back().p[0] - p) < 1e-9
               ? fuzz::pass()
               : Verdict{std::format("returns to {} {}", back->back().q[0], back->back().p[0])};
}

// The step map of a symplectic method preserves area: its Jacobian determinant is 1.
auto area(double q, double p, double h, std::int64_t which) -> Verdict {
    const auto method = which == 0 ? SymplecticMethod::stormer_verlet : SymplecticMethod::yoshida4;
    const double e = 1e-5;
    const auto at = [&](double a, double b) {
        return symplectic_integrate(pendulum(1.0), {{a}, {b}}, h, 1, method);
    };
    const auto q1 = at(q + e, p);
    const auto q0 = at(q - e, p);
    const auto p1 = at(q, p + e);
    const auto p0 = at(q, p - e);
    if (!q1 || !q0 || !p1 || !p0) {
        return "refused";
    }
    const double a = (q1->back().q[0] - q0->back().q[0]) / (2 * e);
    const double b = (p1->back().q[0] - p0->back().q[0]) / (2 * e);
    const double c = (q1->back().p[0] - q0->back().p[0]) / (2 * e);
    const double d = (p1->back().p[0] - p0->back().p[0]) / (2 * e);
    const double det = a * d - b * c;
    return std::abs(det - 1.0) < 1e-8 ? fuzz::pass() : Verdict{std::format("determinant {}", det)};
}

// One Verlet step of the oscillator: q1 = q + h p - h^2 q / 2, p1 = p - h (q + q1) / 2.
auto oscillator_step(double q, double p, double h) -> Verdict {
    const ForceField spring = [](std::span<const double> x, std::span<double> f) -> Result<void> {
        f.front() = -x.front();
        return {};
    };
    const auto path = symplectic_integrate(spring, {{q}, {p}}, h, 1);
    if (!path) {
        return std::string{to_string_view(path.error())};
    }
    const double q1 = q + h * p - 0.5 * h * h * q;
    const double p1 = p - 0.5 * h * (q + q1);
    return std::abs(path->back().q[0] - q1) < 1e-12 && std::abs(path->back().p[0] - p1) < 1e-12
               ? fuzz::pass()
               : Verdict{std::format("{} {}", path->back().q[0], path->back().p[0])};
}

// For y' = a y the Gauss method multiplies by (1 + z/2 + z^2/12) / (1 - z/2 + z^2/12), z = a h.
auto gauss_factor(double a, double h) -> Verdict {
    const auto path = gauss_legendre_integrate(linear(a), Vec{1.0}, h, 1);
    if (!path) {
        return std::string{to_string_view(path.error())};
    }
    const double z = a * h;
    const double exact = (1 + z / 2 + z * z / 12) / (1 - z / 2 + z * z / 12);
    return std::abs(path->back()[0] - exact) < 1e-12 ? fuzz::pass()
                                                    : Verdict{std::format("{} against {}", path->back()[0], exact)};
}

// M for x' = y, y' = x - x^3 forced by (0, g - d y): -4 d / 3 and no part from a constant g.
auto duffing(double g, double d) -> Verdict {
    const auto m = melnikov_function(
        [](double s) {
            const double sech = 1.0 / std::cosh(s);
            return std::array{std::numbers::sqrt2 * sech, -std::numbers::sqrt2 * sech * std::tanh(s)};
        },
        [](double x, double y) { return std::array{y, x - x * x * x}; },
        [=](double, double y, double) { return std::array{0.0, g - d * y}; }, 0.0);
    if (!m) {
        return std::string{to_string_view(m.error())};
    }
    return std::abs(m->value + 4 * d / 3) < 1e-8 ? fuzz::pass() : Verdict{std::format("M = {}", m->value)};
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(fuzz::reals(-2, 2), fuzz::any_real(), 0.1);
    const auto state = fuzz::vectors_of(wild, 0, 3);
    const auto steps = fuzz::integers(0, 30);
    const auto width = fuzz::mixed(fuzz::reals(1.0, 30.0), fuzz::any_real(), 0.1);
    return fuzz::Suite("fuzz: nimblecas.hamiltonian_systems", 100)
        .function("symplectic_integrate",
                  [](double k, const Vec& q, const Vec& p, double h, std::int64_t n, std::int64_t which) {
                      return count(symplectic_integrate(pendulum(k), {q, p}, h, static_cast<std::size_t>(n),
                                                        which == 0 ? SymplecticMethod::stormer_verlet
                                                                   : SymplecticMethod::yoshida4));
                  },
                  wild, state, state, wild, steps, fuzz::integers(0, 1))
        .function("gauss_legendre_integrate",
                  [](double a, const Vec& y, double h, std::int64_t n) {
                      return count(gauss_legendre_integrate(linear(a), y, h, static_cast<std::size_t>(n)));
                  },
                  wild, state, wild, steps)
        .function("melnikov_function",
                  [](double a, double t0, double half) {
                      return count(melnikov_function(
                          [](double s) { return std::array{1.0 / std::cosh(s), 0.0}; },
                          [a](double x, double) { return std::array{a * x, 0.0}; },
                          [](double, double, double t) { return std::array{0.0, std::cos(t)}; }, t0, half));
                  },
                  wild, wild, width)
        .law("the splitting methods are reversible", reversible, fuzz::reals(-2, 2), fuzz::reals(-2, 2),
             fuzz::reals(0.01, 0.2), fuzz::integers(0, 1))
        .law("one step of the oscillator", oscillator_step, fuzz::reals(-2, 2), fuzz::reals(-2, 2),
             fuzz::reals(0.01, 0.5))
        .law("area is preserved", area, fuzz::reals(-2, 2), fuzz::reals(-2, 2), fuzz::reals(0.01, 0.5),
             fuzz::integers(0, 1))
        .law("the stability function of Gauss", gauss_factor, fuzz::reals(-2, 2), fuzz::reals(0.01, 0.4))
        .law("Melnikov of constant forcing and damping", duffing, fuzz::reals(-2, 2), fuzz::reals(-2, 2))
        .run();
}
