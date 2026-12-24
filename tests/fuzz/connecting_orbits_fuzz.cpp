// Fuzz tests for nimblecas.connecting_orbits (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bifurcation;
import nimblecas.connecting_orbits;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

using fuzz::Verdict;
using Vec = std::vector<double>;

auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto add(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto mul(std::vector<Expr> t) -> Expr { return Expr::product(std::move(t)); }
auto neg(const Expr& e) -> Expr { return mul({n(-1), e}); }
auto pw(const Expr& e, std::int64_t k) -> Expr { return Expr::power(e, n(k)); }

// x' = y, y' = k (x - x0) - (x - x0)^2 + p y: the loop x = x0 + 3 k / 2 sech^2(sqrt(k) t / 2) at p = 0.
auto loop_system(std::int64_t k, std::int64_t x0) -> SymbolicSystem {
    const Expr u = add({s("x"), n(-x0)});
    return {{s("y"), add({mul({n(k), u}), neg(pw(u, 2)), mul({s("p"), s("y")})})}, {"x", "y"}, {"p"}};
}

auto loop_guess(std::int64_t k, std::int64_t x0, double error) -> ConnectionGuess {
    const double rate = std::sqrt(static_cast<double>(k));
    const double half = 12.0 / rate;
    const Vec rest{static_cast<double>(x0), 0.0};
    ConnectionGuess g{{}, 2 * half, rest, rest};
    for (int i = 0; i <= 16; ++i) {
        const double t = -half + half * i / 8.0;
        const double sech = 1.0 / std::cosh(0.5 * rate * t);
        const double u = 1.5 * static_cast<double>(k) * sech * sech;
        g.points.push_back({static_cast<double>(x0) + u + error, -u * rate * std::tanh(0.5 * rate * t) - error});
    }
    return g;
}

auto homoclinic(std::int64_t k, std::int64_t x0, double parameter, double error) -> Verdict {
    const auto found = find_connecting_orbit(loop_system(k, x0), loop_guess(k, x0, error), Vec{parameter}, 0);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    if (std::abs(found->parameter) > 1e-7 || found->parameter_error > 1e-5) {
        return std::format("p = {} with error {}", found->parameter, found->parameter_error);
    }
    const double scale = static_cast<double>(k);
    for (const Vec& z : found->points) {
        const double u = z[0] - static_cast<double>(x0);
        if (std::abs(z[1] * z[1] - scale * u * u + 2.0 * u * u * u / 3.0) > 1e-6 * scale * scale * scale) {
            return "off the loop";
        }
    }
    return fuzz::pass();
}

// The loop in other units of length and time.
auto units_of_measurement(double length, double rate, double parameter, double error) -> Verdict {
    const auto number = [](double v) { return Expr::real(v); };
    const SymbolicSystem scaled{
        {s("y"), add({mul({number(rate * rate), s("x")}), mul({number(-rate * rate / length), pw(s("x"), 2)}),
                      mul({number(rate), s("p"), s("y")})})},
        {"x", "y"},
        {"p"}};
    auto guess = loop_guess(1, 0, error);
    guess.time /= rate;
    for (Vec& z : guess.points) {
        z = {z[0] * length, z[1] * length * rate};
    }
    const auto found = find_connecting_orbit(scaled, guess, Vec{parameter}, 0);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    if (std::abs(found->parameter) > 1e-7) {
        return std::format("p = {}", found->parameter);
    }
    for (const Vec& z : found->points) {
        const double x = z[0] / length;
        const double y = z[1] / (length * rate);
        if (std::abs(y * y - x * x + 2.0 * x * x * x / 3.0) > 1e-6) {
            return "off the loop";
        }
    }
    return fuzz::pass();
}

// u' = v, v' = -c v - k u (1 - u)(u - a): the front exists at c = sqrt(2 k) (a - 1/2).
auto front_speed(double a, std::int64_t k) -> Verdict {
    const Expr rest = expr_ratio(static_cast<std::int64_t>(std::llround(a * 100)), 100);
    const double used = static_cast<double>(std::llround(a * 100)) / 100.0;
    const SymbolicSystem front{
        {s("v"), add({neg(mul({s("c"), s("v")})),
                      neg(mul({n(k), s("u"), add({n(1), neg(s("u"))}), add({s("u"), neg(rest)})}))})},
        {"u", "v"},
        {"c"}};
    const double rate = std::sqrt(static_cast<double>(k) / 2.0);
    const double half = 14.0 / rate;
    ConnectionGuess g{{}, 2 * half, {0, 0}, {1, 0}};
    for (int i = 0; i <= 16; ++i) {
        const double u = 1.0 / (1.0 + std::exp(-rate * (-half + half * i / 8.0)));
        g.points.push_back({u, rate * u * (1 - u)});
    }
    const double expected = std::sqrt(2.0 * static_cast<double>(k)) * (used - 0.5);
    const auto found = find_connecting_orbit(front, g, Vec{expected + 0.05}, 0);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    return std::abs(found->parameter - expected) < 1e-6 ? fuzz::pass()
                                                        : Verdict{std::format("{} against {}", found->parameter, expected)};
}

template <class T>
auto count(const Result<T>& r) -> Result<std::size_t> {
    if (!r) {
        return make_error<std::size_t>(r.error());
    }
    return std::size_t{1};
}

}  // namespace

auto main() -> int {
    const auto k = fuzz::integers(1, 2);
    const auto x0 = fuzz::integers(-2, 2);
    return fuzz::Suite("fuzz: nimblecas.connecting_orbits", 16)
        .function("find_connecting_orbit",
                  [](std::int64_t speed, double error, double p, double time) {
                      ConnectionGuess g = loop_guess(speed, 0, error);
                      g.time = time;
                      return count(find_connecting_orbit(loop_system(speed, 0), g, Vec{p}, 0));
                  },
                  k, fuzz::mixed(fuzz::reals(-0.05, 0.05), fuzz::any_real(), 0.1),
                  fuzz::mixed(fuzz::reals(-0.05, 0.05), fuzz::any_real(), 0.1),
                  fuzz::mixed(fuzz::one_of(std::vector<double>{24.0}), fuzz::any_real(), 0.2))
        .function("homoclinic_guess_from_orbit",
                  [](double x, double y, double period, std::int64_t segments) {
                      return count(homoclinic_guess_from_orbit(loop_system(1, 0), Vec{x, y}, period, Vec{0, 0},
                                                               Vec{0}, static_cast<std::size_t>(segments)));
                  },
                  fuzz::mixed(fuzz::reals(-0.5, 1.5), fuzz::any_real(), 0.1), fuzz::reals(-0.5, 0.5),
                  fuzz::mixed(fuzz::reals(1, 12), fuzz::any_real(), 0.1), fuzz::integers(0, 12))
        .law("the homoclinic loop", homoclinic, k, x0, fuzz::reals(-0.05, 0.05), fuzz::reals(-0.02, 0.02))
        .law("units of measurement", units_of_measurement, fuzz::magnitudes(-12, 12), fuzz::magnitudes(-9, 9),
             fuzz::reals(-0.05, 0.05), fuzz::reals(-0.02, 0.02))
        .law("the speed of the Nagumo front", front_speed, fuzz::reals(0.1, 0.45), k)
        .run();
}
