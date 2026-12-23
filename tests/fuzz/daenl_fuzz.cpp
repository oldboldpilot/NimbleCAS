// Fuzz tests for nimblecas.daenl.
// @author Olumuyiwa Oluwasanmi
//
// The system x' = a x, y = x^p has the solution x0 e^{a t}, x0^p e^{p a t}, which the series
// must reproduce exactly. The implicit ODE x' + y' = a x + b y, y' = b y must step as
// implicit Euler does, x0 / (1 - a h)^k and y0 / (1 - b h)^k.

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.symbolic;
import nimblecas.powerseries;
import nimblecas.dae;
import nimblecas.daenl;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Doubles = std::vector<double>;

[[nodiscard]] auto sym(const std::string& name) -> Expr { return Expr::symbol(name); }
[[nodiscard]] auto num(std::int64_t v) -> Expr { return Expr::integer(v); }
[[nodiscard]] auto minus(const Expr& a, const Expr& b) -> Expr {
    return Expr::sum({a, Expr::product({num(-1), b})});
}

// x' + y' - a x - b y = 0, y' - b y = 0.
[[nodiscard]] auto system(std::int64_t a, std::int64_t b) -> daenl::DaeSystem {
    const Expr ax = Expr::product({num(a), sym("x")});
    const Expr by = Expr::product({num(b), sym("y")});
    return {.residuals = {minus(Expr::sum({sym("dx"), sym("dy")}), Expr::sum({ax, by})),
                          minus(sym("dy"), by)},
            .vars = {"x", "y"},
            .ders = {"dx", "dy"}};
}

auto series_law(std::int64_t a, std::int64_t p, std::int64_t x0, std::int64_t order)
    -> fuzz::Verdict {
    std::int64_t y0 = 1;
    for (std::int64_t i = 0; i < p; ++i) {
        y0 *= x0;
    }
    const auto terms = static_cast<std::size_t>(order);
    const auto got = daenl::solve_semiexplicit_nonlinear_series(
        {Expr::product({num(a), sym("x")})}, {minus(sym("y"), Expr::power(sym("x"), num(p)))},
        {"x"}, {"y"}, "t", {Rational::from_int(x0)}, {Rational::from_int(y0)}, terms);
    if (!got) {
        return "refused";
    }
    std::int64_t x_power = x0;
    std::int64_t y_power = y0;
    std::int64_t factorial = 1;
    for (std::size_t k = 0; k < terms; ++k) {
        const auto x = Rational::make(x_power, factorial);
        const auto y = Rational::make(y_power, factorial);
        if (!x || !y || got->x.at(0).coefficient(k) != *x || got->y.at(0).coefficient(k) != *y) {
            return std::format("coefficient {}", k);
        }
        x_power *= a;
        y_power *= a * p;
        factorial *= static_cast<std::int64_t>(k + 1);
    }
    return fuzz::pass();
}

auto euler_law(std::int64_t a, std::int64_t b, double x0, std::int64_t steps)
    -> fuzz::Verdict {
    daenl::NlDaeOptions opts;
    opts.bdf_order = 1;
    const Doubles x{x0, 1.0};
    const Doubles dx{0.0, 0.0};
    const auto got = daenl::solve_nonlinear_dae(system(a, b), x, dx, 0.0, 0.5,
                                                static_cast<std::uint64_t>(steps), opts);
    if (!got) {
        return "refused";
    }
    const double h = 0.5 / static_cast<double>(steps);
    double want_x = x0;
    double want_y = 1.0;
    for (std::size_t k = 0; k < got->states.size(); ++k) {
        const auto& state = got->states.at(k);
        if (std::abs(state.at(0) - want_x) > 1e-7 * (1.0 + std::abs(want_x)) ||
            std::abs(state.at(1) - want_y) > 1e-7 * (1.0 + std::abs(want_y))) {
            return std::format("step {}: {} and {}", k, state.at(0), want_x);
        }
        want_x /= 1.0 - static_cast<double>(a) * h;
        want_y /= 1.0 - static_cast<double>(b) * h;
    }
    return got->states.size() == static_cast<std::size_t>(steps) + 1 ? fuzz::pass()
                                                                     : fuzz::Verdict{"length"};
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    const auto counts = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 3, 9, 1000000, std::numeric_limits<std::size_t>::max()});
    const auto steps = fuzz::one_of(std::vector<std::uint64_t>{
        0, 1, 5, std::uint64_t{1} << 40U, std::numeric_limits<std::uint64_t>::max()});
    const auto powers = fuzz::one_of(std::vector<std::int64_t>{least, -2, 0, 3, 1000000, most});
    const auto values = fuzz::one_of(Doubles{0.0, 1.0, -2.0, 1e308,
                                             std::numeric_limits<double>::infinity(),
                                             std::numeric_limits<double>::quiet_NaN()});

    return fuzz::Suite("fuzz: nimblecas.daenl", 100)
        .function("analyze_structure",
                  [](std::int64_t p, std::size_t index) {
                      // Both residuals hold the same derivatives, so one sweep is needed.
                      const Expr both = Expr::sum({sym("dx"), sym("dy")});
                      const daenl::DaeSystem stuck{
                          .residuals = {minus(both, Expr::power(sym("x"), num(p))),
                                        minus(both, sym("t"))},
                          .vars = {"x", "y"},
                          .ders = {"dx", "dy"}};
                      return daenl::analyze_structure(stuck, index)
                          .transform([](const daenl::StructuralInfo& s) {
                              return s.structural_index;
                          });
                  },
                  powers, counts)
        .function("consistent_initial_values",
                  [](double x, double dx) {
                      const Doubles guess{x, x};
                      const Doubles slope{dx, dx};
                      return daenl::consistent_initial_values(system(1, -1), guess, slope, 0.0)
                          .transform([](const auto& pair) { return pair.second.size(); });
                  },
                  values, values)
        .function("solve_nonlinear_dae",
                  [](double x, double end, std::uint64_t n) {
                      const Doubles guess{x, x};
                      const Doubles slope{0.0, 0.0};
                      return daenl::solve_nonlinear_dae(system(1, -1), guess, slope, 0.0, end, n)
                          .transform([](const daenl::NlDaeSolution& s) { return s.times.size(); });
                  },
                  values, values, steps)
        .function("solve_semiexplicit_nonlinear_series",
                  [](std::int64_t p, std::int64_t x0, std::size_t order) {
                      return daenl::solve_semiexplicit_nonlinear_series(
                                 {sym("x")}, {minus(sym("y"), Expr::power(sym("x"), num(p)))},
                                 {"x"}, {"y"}, "t", {Rational::from_int(x0)},
                                 {Rational::from_int(1)}, order)
                          .transform([](const DaeSolution& s) { return s.x.size(); });
                  },
                  powers, fuzz::integers(-2, 2), counts)
        .law("series", series_law, fuzz::integers(-3, 3), fuzz::integers(0, 4),
             fuzz::integers(-3, 3), fuzz::integers(1, 6))
        .law("implicit_euler", euler_law, fuzz::integers(-3, 1), fuzz::integers(-3, 1),
             fuzz::reals(-2.0, 2.0), fuzz::integers(1, 6))
        .run();
}
