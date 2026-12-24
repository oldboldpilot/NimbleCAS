// The implementation of nimblecas.g_expectation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.g_expectation;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.diff;
import nimblecas.expr_operators;
import nimblecas.roots.real_roots;
import nimblecas.special;
import nimblecas.symbolic;

namespace nimblecas {

namespace {

auto check(const VarianceRange& v) -> Result<void> {
    return v.lower >= 0.0 && v.upper >= v.lower && std::isfinite(v.upper) ? Result<void>{} : make_error<void>(MathError::domain_error);
}
auto generator_of(double a, const VarianceRange& v) -> double { return 0.5 * a * (a > 0.0 ? v.upper : v.lower); }

// The factors of p of multiplicity 1, and p with each multiplicity less by one, but for constants.
struct Peeled {
    BigRationalPoly simple;
    BigRationalPoly rest;
};
auto peeled(const BigRationalPoly& p) -> Result<Peeled> {
    return p.gcd(p.derivative()).and_then([&](const BigRationalPoly& rest) {
        return p.divide(rest).and_then([&](const BigRatPolyDivMod& each) {
            return each.quotient.gcd(rest)
                .and_then([&](const BigRationalPoly& repeated) { return each.quotient.divide(repeated); })
                .transform([&](const BigRatPolyDivMod& once) { return Peeled{once.quotient, rest}; });
        });
    });
}
// The sign of p on the real line, for p not 0: 0 when it takes both. It changes exactly at the real roots of odd multiplicity.
auto sign_everywhere(const BigRationalPoly& p) -> Result<int> {
    struct State {
        BigRationalPoly rest;  // the factors of multiplicity above m, each to its own less m
        bool changes = false;
    };
    Result<State> state{State{p}};
    const auto goes_on = [](const State& s) { return !s.changes && s.rest.degree() > 0; };
    for (std::size_t m = 0; state.transform(goes_on).value_or(false); ++m) {
        state = state.and_then([&](const State& s) {
            return peeled(s.rest).and_then([&](const Peeled& factors) {
                return m % 2 == 0 && factors.simple.degree() > 0
                           ? isolate_real_roots(factors.simple).transform([&](const auto& roots) { return State{factors.rest, !roots.empty()}; })
                           : Result<State>{State{factors.rest}};
            });
        });
    }
    return state.transform([&](const State& s) { return s.changes ? 0 : p.leading_coefficient().sign(); });
}

// sup P(X > c): the solution of the G-heat equation from the step, convex below 0 and concave above.
auto largest_tail(double c, double lower, double upper) -> Result<double> {
    const double weight = upper / (lower + upper);  // of the deviations
    return c >= 0.0 ? normal_cdf(-c / upper).transform([&](double p) { return 2.0 * weight * p; })
                    : normal_cdf(c / lower).transform([&](double p) { return 1.0 - 2.0 * (1.0 - weight) * p; });
}

auto run_heat(const std::function<double(double)>& f, const VarianceRange& v, double t, double x, std::size_t cells, double half_width) -> Result<double> {
    // `cells` steps on each side of x.
    const double dx = half_width / static_cast<double>(cells);
    std::vector<double> u;
    for (std::size_t i = 0; i <= 2 * cells; ++i) {
        u.push_back(f(x - half_width + dx * static_cast<double>(i)));
    }
    if (!std::ranges::all_of(u, [](double a) { return std::isfinite(a); })) {
        return make_error<double>(MathError::undefined_value);
    }
    // Monotone for upper dt <= dx^2. With a third of it the scheme for constant curvature has an error of order dx^4.
    const double steps = std::ceil(3.0 * v.upper * t / (dx * dx));
    const double factor = t / steps / (dx * dx);
    for (double n = 0.0; n < steps; ++n) {
        std::vector<double> next{u.front()};
        for (const auto& [a, b, c] : std::views::zip(u, u | std::views::drop(1), u | std::views::drop(2))) {
            next.push_back(b + factor * generator_of(a - 2.0 * b + c, v));
        }
        next.push_back(u.back());
        u = std::move(next);
    }
    const double value = u.at(cells);
    return std::isfinite(value) ? Result<double>{value} : make_error<double>(MathError::overflow);
}

}  // namespace

auto g_function(double a, const VarianceRange& variance) -> Result<double> {
    return check(variance).and_then([&] {
        const double g = generator_of(a, variance);
        return std::isnan(a) ? make_error<double>(MathError::domain_error) : std::isfinite(g) ? Result<double>{g} : make_error<double>(MathError::overflow);
    });
}

auto curvature(const BigRationalPoly& p) -> Result<Curvature> {
    const BigRationalPoly second = p.derivative().derivative();
    if (second.is_zero()) {
        return Curvature::linear;
    }
    return sign_everywhere(second).transform([](int sign) { return sign > 0 ? Curvature::convex : sign < 0 ? Curvature::concave : Curvature::mixed; });
}

auto g_normal_mean(const BigRationalPoly& p, const BigRational& lower, const BigRational& upper) -> Result<BigRational> {
    if (lower.sign() < 0 || upper < lower) {
        return make_error<BigRational>(MathError::domain_error);
    }
    return curvature(p).and_then([&](Curvature shape) -> Result<BigRational> {
        if (shape == Curvature::mixed && lower != upper) {
            return make_error<BigRational>(MathError::not_implemented);
        }
        const BigRational& v = shape == Curvature::concave ? lower : upper;
        BigRational sum;
        BigRational moment = BigRational::from_int(1);
        for (std::int64_t n = 0; n <= p.degree(); n += 2) {
            sum = sum.add(p.coefficient(static_cast<std::size_t>(n)).multiply(moment));
            moment = moment.multiply(BigRational::from_int(n + 1)).multiply(v);
        }
        return sum;
    });
}

auto g_normal_tail(double c, const VarianceRange& variance) -> Result<ProbabilityRange> {
    return check(variance).and_then([&]() -> Result<ProbabilityRange> {
        if (std::isnan(c)) {
            return make_error<ProbabilityRange>(MathError::domain_error);
        }
        if (variance.lower == 0.0) {
            return make_error<ProbabilityRange>(MathError::undefined_value);
        }
        const double lower = std::sqrt(variance.lower);
        const double upper = std::sqrt(variance.upper);
        // The smallest one is 1 - the largest of -X > -c. Written out, that is the same formula with the bounds exchanged,
        // which keeps the digits of a small probability.
        return largest_tail(c, lower, upper).and_then([&](double largest) {
            return largest_tail(c, upper, lower).transform([&](double smallest) { return ProbabilityRange{.smallest = smallest, .largest = largest}; });
        });
    });
}

auto solve_g_heat(const std::function<double(double)>& f, const VarianceRange& variance, double t, double x, const GHeatGrid& grid) -> Result<GHeatValue> {
    return check(variance).and_then([&]() -> Result<GHeatValue> {
        if (!f || !(t > 0.0) || !std::isfinite(t) || !std::isfinite(x) || grid.points < 11 || grid.points > 1001 || !(grid.width >= 2.0 && grid.width <= 40.0)) {
            return make_error<GHeatValue>(MathError::domain_error);
        }
        const double half_width = grid.width * std::sqrt(variance.upper * t);
        if (half_width == 0.0) {
            const double value = f(x);
            return std::isfinite(value) ? Result<GHeatValue>{{.value = value, .difference = 0.0}} : make_error<GHeatValue>(MathError::undefined_value);
        }
        return run_heat(f, variance, t, x, grid.points / 2, half_width).and_then([&](double coarse) {
            return run_heat(f, variance, t, x, grid.points / 2 * 2, half_width).transform([&](double fine) {
                const double value = fine + (fine - coarse) / 3.0;
                return GHeatValue{.value = value, .difference = std::abs(value - fine)};
            });
        });
    });
}

auto g_ito_formula(const Expr& f, std::string_view time, std::string_view path) -> Result<GDifferential> {
    if (time.empty() || path.empty() || time == path) {
        return make_error<GDifferential>(MathError::domain_error);
    }
    return differentiate(f, path).and_then([&](const Expr& slope) {
        return differentiate(f, time).and_then(elementary_form).and_then([&](const Expr& rate) {
            return differentiate(slope, path).and_then([](const Expr& c) { return elementary_form(c / Expr::integer(2)); }).and_then([&](const Expr& variation) {
                return elementary_form(slope).transform([&](const Expr& noise) { return GDifferential{.time = rate, .noise = noise, .variation = variation}; });
            });
        });
    });
}

}  // namespace nimblecas
