// Tests for nimblecas.hamiltonian_systems: the harmonic oscillator, the orders of the methods, the
// bounded energy error of symplectic methods, and Melnikov's function of the damped forced Duffing
// oscillator x'' = x - x^3 + eps (g cos w t - d x'), which is
// -4 d / 3 + sqrt(2) pi g w sech(pi w / 2) sin(w t0) (Guckenheimer and Holmes, section 4.5).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.hamiltonian_systems;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Vec = std::vector<double>;

const ForceField spring = [](std::span<const double> q, std::span<double> f) -> Result<void> {
    f.front() = -q.front();
    return {};
};

auto error_at_one(SymplecticMethod method, double h) -> double {
    const auto n = static_cast<std::size_t>(std::llround(1.0 / h));
    const auto path = symplectic_integrate(spring, {{1.0}, {0.0}}, h, n, method);
    return path ? std::abs(path->back().q.front() - std::cos(1.0)) : 1.0;
}

auto orders(TestContext& t) -> void {
    const double verlet = error_at_one(SymplecticMethod::stormer_verlet, 0.01) /
                          error_at_one(SymplecticMethod::stormer_verlet, 0.005);
    const double yoshida =
        error_at_one(SymplecticMethod::yoshida4, 0.05) / error_at_one(SymplecticMethod::yoshida4, 0.025);
    t.expect(std::abs(verlet - 4.0) < 0.1, "order 2");
    t.expect(std::abs(yoshida - 16.0) < 0.5, "order 4");
}

auto energy(TestContext& t) -> void {
    const auto path = symplectic_integrate(spring, {{1.0}, {0.0}}, 0.1, 100'000);
    t.expect(path.has_value(), "path");
    if (path) {
        double worst = 0.0;
        for (const PhaseState& s : *path) {
            worst = std::max(worst, std::abs(0.5 * (s.q[0] * s.q[0] + s.p[0] * s.p[0]) - 0.5));
        }
        t.expect(worst < 2e-3, "Verlet's energy stays close");
    }
    // Gauss keeps a quadratic invariant exactly.
    const OdeRhs turn = [](double, std::span<const double> y, std::span<double> d) -> Result<void> {
        d[0] = y[1];
        d[1] = -y[0];
        return {};
    };
    const auto gauss = gauss_legendre_integrate(turn, Vec{1, 0}, 0.1, 10'000);
    t.expect(gauss && std::abs(std::hypot(gauss->back()[0], gauss->back()[1]) - 1.0) < 1e-11 &&
                 std::abs(gauss->back()[0] - std::cos(1000.0)) < 2e-3,
             "Gauss");
}

auto melnikov(TestContext& t) -> void {
    const double g = 0.3;
    const double d = 0.25;
    const double w = 1.2;
    const PlanarOrbit orbit = [](double s) {
        const double sech = 1.0 / std::cosh(s);
        return std::array{std::numbers::sqrt2 * sech, -std::numbers::sqrt2 * sech * std::tanh(s)};
    };
    const PlanarField field = [](double x, double y) { return std::array{y, x - x * x * x}; };
    const PlanarForcing forcing = [=](double, double y, double s) {
        return std::array{0.0, g * std::cos(w * s) - d * y};
    };
    for (const double t0 : {0.0, 0.7, 2.0}) {
        const auto m = melnikov_function(orbit, field, forcing, t0);
        const double exact = -4 * d / 3 + std::numbers::sqrt2 * std::numbers::pi * g * w /
                                              std::cosh(std::numbers::pi * w / 2) * std::sin(w * t0);
        t.expect(m && std::abs(m->value - exact) < 1e-9, "Duffing");
    }
}

auto errors(TestContext& t) -> void {
    t.expect(!symplectic_integrate(spring, {{1.0}, {}}, 0.1, 1), "sizes");
    t.expect(!symplectic_integrate(spring, {{1.0}, {0.0}}, 0.0, 1), "no step");
    const OdeRhs stiff = [](double, std::span<const double> y, std::span<double> d) -> Result<void> {
        d.front() = -100 * y.front();
        return {};
    };
    t.expect(gauss_legendre_integrate(stiff, Vec{1}, 1.0, 1) == std::unexpected(MathError::not_converged), "stages diverge");
    const auto flat = melnikov_function([](double) { return std::array{1.0, 0.0}; },
                                        [](double x, double) { return std::array{x, 0.0}; },
                                        [](double, double, double) { return std::array{0.0, 1.0}; }, 0.0);
    t.expect(!flat, "not a homoclinic orbit");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.hamiltonian_systems")
        .test("orders", orders)
        .test("energy", energy)
        .test("Melnikov", melnikov)
        .test("errors", errors)
        .run();
}
