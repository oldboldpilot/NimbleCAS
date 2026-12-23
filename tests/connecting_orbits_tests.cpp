// Tests for nimblecas.connecting_orbits against exact connections: the homoclinic loop
// x = 3/2 sech^2(t/2) of x'' = x - x^2, the kink tanh(t / sqrt 2) of x'' = x^3 - x, and the
// Nagumo front u = 1 / (1 + exp(-z / sqrt 2)), which exists only at speed c = sqrt 2 (a - 1/2).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bifurcation;
import nimblecas.connecting_orbits;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Vec = std::vector<double>;

auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto add(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto mul(std::vector<Expr> t) -> Expr { return Expr::product(std::move(t)); }
auto neg(const Expr& e) -> Expr { return mul({n(-1), e}); }
auto pw(const Expr& e, std::int64_t k) -> Expr { return Expr::power(e, n(k)); }

// x' = y, y' = x - x^2 + p y.
auto loop_system() -> SymbolicSystem {
    return {{s("y"), add({s("x"), neg(pw(s("x"), 2)), mul({s("p"), s("y")})})}, {"x", "y"}, {"p"}};
}
auto loop_guess(double half, std::size_t segments, double error) -> ConnectionGuess {
    ConnectionGuess g{{}, 2 * half, {0, 0}, {0, 0}};
    for (std::size_t k = 0; k <= segments; ++k) {
        const double t = -half + 2 * half * static_cast<double>(k) / static_cast<double>(segments);
        const double sech = 1.0 / std::cosh(0.5 * t);
        g.points.push_back({1.5 * sech * sech + error, -1.5 * sech * sech * std::tanh(0.5 * t) - error});
    }
    return g;
}

auto homoclinic(TestContext& t) -> void {
    const auto found = find_connecting_orbit(loop_system(), loop_guess(12, 16, 0.02), Vec{0.05}, 0);
    t.expect(found.has_value(), "found");
    if (found) {
        t.expect(std::abs(found->parameter) < 1e-8 && found->parameter_error < 1e-6, "p = 0");
        // Every point is on y^2 = x^2 - 2 x^3 / 3; the phase condition puts the middle one near the tip.
        for (const Vec& z : found->points) {
            t.expect(std::abs(z[1] * z[1] - z[0] * z[0] + 2.0 * z[0] * z[0] * z[0] / 3.0) < 1e-7, "on the loop");
        }
        t.expect(std::abs(found->points[8][0] - 1.5) < 0.01, "near the tip");
        t.expect(found->start_distance < 1e-4 && found->end_distance < 1e-4, "ends");
    }
}

auto heteroclinic(TestContext& t) -> void {
    // u' = v, v' = -c v - u (1 - u)(u - a) with a = 1/4.
    const Expr a = Expr::rational(1, 4).value();
    const SymbolicSystem front{{s("v"), add({neg(mul({s("c"), s("v")})),
                                            neg(mul({s("u"), add({n(1), neg(s("u"))}), add({s("u"), neg(a)})}))})},
                               {"u", "v"},
                               {"c"}};
    ConnectionGuess g{{}, 40, {0, 0}, {1, 0}};
    for (int k = 0; k <= 16; ++k) {
        const double z = -20.0 + 2.5 * k;
        const double u = 1.0 / (1.0 + std::exp(-z / std::sqrt(2.0)));
        g.points.push_back({u, u * (1 - u) / std::sqrt(2.0)});
    }
    const auto found = find_connecting_orbit(front, g, Vec{-0.3}, 0);
    t.expect(found && std::abs(found->parameter - std::sqrt(2.0) * (0.25 - 0.5)) < 1e-7, "speed of the front");

    const SymbolicSystem kink{{s("y"), add({neg(s("x")), pw(s("x"), 3), mul({s("p"), s("y")})})}, {"x", "y"}, {"p"}};
    ConnectionGuess h{{}, 24, {-1, 0}, {1, 0}};
    for (int k = 0; k <= 12; ++k) {
        const double z = -12.0 + 2.0 * k;
        const double u = std::tanh(z / std::sqrt(2.0));
        h.points.push_back({u, (1 - u * u) / std::sqrt(2.0)});
    }
    const auto other = find_connecting_orbit(kink, h, Vec{0.03}, 0);
    t.expect(other && std::abs(other->parameter) < 1e-8, "kink");
}

auto from_a_long_orbit(TestContext& t) -> void {
    // Just inside the loop the closed orbits have long periods (18.37986833 from scipy, DOP853).
    const auto guess = homoclinic_guess_from_orbit(loop_system(), Vec{1.499999, 0}, 18.37986833, Vec{0, 0}, Vec{0}, 20);
    t.expect(guess && std::hypot(guess->points.front()[0], guess->points.front()[1]) < 0.05, "cut at the saddle");
    if (guess) {
        const auto found = find_connecting_orbit(loop_system(), *guess, Vec{0}, 0);
        t.expect(found && std::abs(found->parameter) < 1e-6,
                 found ? std::format("p = {}", found->parameter) : std::string{to_string_view(found.error())});
    }
}

auto errors(TestContext& t) -> void {
    auto g = loop_guess(8, 8, 0);
    g.points.resize(3);
    t.expect(find_connecting_orbit(loop_system(), g, Vec{0}, 0) == std::unexpected(MathError::domain_error), "few points");
    const SymbolicSystem centre{{s("y"), add({neg(s("x")), mul({s("p"), s("y")})})}, {"x", "y"}, {"p"}};
    t.expect(!find_connecting_orbit(centre, loop_guess(8, 8, 0), Vec{0}, 0), "not hyperbolic");
    const SymbolicSystem sinks{{neg(s("x")), neg(mul({s("p"), s("y")}))}, {"x", "y"}, {"p"}};
    t.expect(find_connecting_orbit(sinks, loop_guess(8, 8, 0), Vec{1}, 0) == std::unexpected(MathError::domain_error),
             "not of codimension one");
    // From p = -5 the correction still finds its way; from -3000, where the equations are stiff,
    // it stops at its budget of steps.
    const auto far = find_connecting_orbit(loop_system(), loop_guess(12, 16, 0), Vec{-5}, 0);
    t.expect(far && std::abs(far->parameter) < 1e-8, "a start far from the connection");
    t.expect(find_connecting_orbit(loop_system(), loop_guess(12, 16, 0), Vec{-3000}, 0) ==
                 std::unexpected(MathError::not_converged),
             "a hopeless start");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.connecting_orbits")
        .test("homoclinic", homoclinic)
        .test("heteroclinic", heteroclinic)
        .test("from a long orbit", from_a_long_orbit)
        .test("errors", errors)
        .run();
}
