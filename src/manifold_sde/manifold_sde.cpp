// The implementation of nimblecas.manifold_sde.
// @author Olumuyiwa Oluwasanmi

module nimblecas.manifold_sde;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.diff;
import nimblecas.expr_operators;
import nimblecas.linear_systems;
import nimblecas.ratpoly.rational;
import nimblecas.rng;
import nimblecas.special;
import nimblecas.stochastic_calculus;
import nimblecas.symbolic;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxDivisionSteps = 10000;

auto number(std::int64_t n) -> Expr { return Expr::integer(n); }

auto derivative_along(const std::vector<std::string>& names, const ExprRow& field, const Expr& g) -> Result<Expr> {
    Expr sum = number(0);
    return try_for_each(std::views::zip(names, field), [&](const auto& entry) -> Result<void> {
        const auto& [name, speed] = entry;
        return differentiate(g, name).transform([&](const auto& slope) { sum = sum + slope * speed; });
    }).and_then([&]() -> Result<Expr> { return elementary_form(sum); });
}

// Whether g divides f. In the lexicographic order of the exponents the leading term of a product is the product of the
// leading terms, and one polynomial is its own basis of Groebner, so the division by leading terms decides it.
auto divides(const PolynomialTerms& g, PolynomialTerms f) -> Result<bool> {
    const auto& [lead, scale] = *g.rbegin();
    return try_find_first(std::views::iota(0UZ, kMaxDivisionSteps), [&](std::size_t step) -> Result<std::optional<bool>> {
        if (f.empty()) {
            return true;
        }
        const auto [top, c] = *f.rbegin();
        if (std::ranges::any_of(std::views::zip(top, lead), [](const auto& pair) { return std::get<0>(pair) < std::get<1>(pair); })) {
            return false;
        }
        const Expr factor = c / scale;
        for (const auto& [powers, d] : g) {
            std::vector<std::size_t> place;
            for (const auto& [a, b, l] : std::views::zip(top, powers, lead)) {
                place.push_back(a - l + b);
            }
            const auto entry = f.try_emplace(place, number(0)).first;
            const auto left = elementary_form(entry->second - factor * d);
            if (!left) {
                return make_error<std::optional<bool>>(left.error());
            }
            entry->second = *left;
            if (powers == lead || vanishes(*left)) {
                f.erase(entry);
            }
        }
        return {};
    }).and_then([&](auto decided) -> Result<bool> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<bool>(MathError::not_implemented);
    });
}

auto draw_normal(Rng& rng) -> double {
    double u = 0.0;
    while (u <= 0.0) {
        u = rng.next_unit();
    }
    return normal_quantile(u).value_or(0.0);  // u is inside (0, 1)
}

auto check(const GroupEquation& e) -> Result<void> {
    const std::size_t n = e.drift.rows;
    const auto fits = [&](const lti::RealMatrix& m) {
        return m.rows == n && m.cols == n && m.values.size() == n * n && std::ranges::all_of(m.values, [](double v) { return std::isfinite(v); });
    };
    return n > 0 && n <= 1000 && fits(e.drift) && std::ranges::all_of(e.noise, fits) ? Result<void>{} : make_error<void>(MathError::domain_error);
}
auto finite(const lti::RealMatrix& m) -> Result<lti::RealMatrix> {
    return std::ranges::all_of(m.values, [](double v) { return std::isfinite(v); }) ? Result<lti::RealMatrix>{m} : make_error<lti::RealMatrix>(MathError::overflow);
}

}  // namespace

auto level_rates(const Sde& sde, const Expr& g) -> Result<ExprRow> {
    if (!sde.jumps.empty() || !sde.correlation.empty()) {
        return make_error<ExprRow>(MathError::domain_error);
    }
    return Rational::make(1, 2).and_then([&](const Rational& half) { return convert_integral(sde, half); }).and_then([&](const Sde& s) -> Result<ExprRow> {
        ExprRow out;
        const std::size_t sources = s.noise.empty() ? 0 : s.noise.front().size();
        return try_for_each(std::views::iota(0UZ, sources + 1), [&](std::size_t field) -> Result<void> {
            ExprRow speeds = s.drift;
            if (field > 0) {
                std::ranges::transform(s.noise, speeds.begin(), [&](const ExprRow& row) { return row.at(field - 1); });
            }
            return derivative_along(s.variables, speeds, g).transform([&](const auto& rate) { out.push_back(rate); });
        }).and_then([&]() -> Result<ExprRow> { return std::move(out); });
    });
}

auto stays_on_level_set(const Sde& sde, const Expr& g) -> Result<bool> {
    return level_rates(sde, g).and_then([&](const ExprRow& rates) {
        return polynomial_terms(g, sde.variables).and_then([&](const PolynomialTerms& divisor) -> Result<bool> {
            if (divisor.empty() || std::ranges::all_of(divisor.rbegin()->first, [](std::size_t p) { return p == 0; })) {
                return make_error<bool>(MathError::domain_error);
            }
            for (const Expr& rate : rates) {
                const auto good = polynomial_terms(rate, sde.variables).and_then([&](const PolynomialTerms& f) { return divides(divisor, f); });
                if (!good || !*good) {
                    return good;
                }
            }
            return true;
        });
    });
}

auto sphere_brownian_motion(const std::vector<std::string>& variables) -> Result<Sde> {
    if (variables.size() < 2) {
        return make_error<Sde>(MathError::domain_error);
    }
    return Rational::make(1, 2).and_then([&](const Rational& half) {
        Sde out{.variables = variables, .drift = ExprRow(variables.size(), number(0)), .noise = {}, .alpha = half};
        for (const std::string& i : variables) {
            ExprRow& row = out.noise.emplace_back();
            for (const std::string& j : variables) {
                row.push_back(number(i == j ? 1 : 0) - Expr::symbol(i) * Expr::symbol(j));
            }
        }
        return check_sde(out).transform([&] { return out; });
    });
}
auto sphere_decay_rate(std::size_t dimension, std::size_t degree) -> Result<double> {
    if (dimension < 2) {
        return make_error<double>(MathError::domain_error);
    }
    const double l = static_cast<double>(degree);
    return 0.5 * l * (l + static_cast<double>(dimension - 2));  // below 2^128
}

auto draw_sphere_step(std::span<const double> x, double step, Rng& rng) -> Result<std::vector<double>> {
    const auto length = [](std::span<const double> v) { return std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), 0.0)); };
    if (x.size() < 2 || !(std::abs(length(x) - 1.0) <= 1e-9) || !(step > 0.0) || !std::isfinite(step)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> v;
    std::ranges::generate_n(std::back_inserter(v), static_cast<std::ptrdiff_t>(x.size()), [&] { return std::sqrt(step) * draw_normal(rng); });
    const double along = std::inner_product(x.begin(), x.end(), v.begin(), 0.0);
    std::ranges::transform(v, x, v.begin(), [&](double a, double b) { return a - along * b; });
    const double angle = length(v);
    std::vector<double> out;
    std::ranges::transform(x, v, std::back_inserter(out), [&](double a, double b) { return std::cos(angle) * a + (angle > 0.0 ? std::sin(angle) * b / angle : 0.0); });
    const double size = length(out);
    std::ranges::for_each(out, [&](double& a) { a /= size; });
    return out;
}

auto rotation_generators(std::size_t n) -> Result<std::vector<lti::RealMatrix>> {
    if (n == 0 || n > 64) {
        return make_error<std::vector<lti::RealMatrix>>(MathError::domain_error);
    }
    std::vector<lti::RealMatrix> out;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            out.push_back(lti::zeros(n, n));
            out.back().ref(i, j) = 1.0;
            out.back().ref(j, i) = -1.0;
        }
    }
    return out;
}

auto group_mean(const GroupEquation& equation, double t) -> Result<lti::RealMatrix> {
    if (!(t >= 0.0) || !std::isfinite(t)) {
        return make_error<lti::RealMatrix>(MathError::domain_error);
    }
    return check(equation).and_then([&] {
        const lti::RealMatrix zero = lti::zeros(equation.drift.rows, equation.drift.cols);
        Result<lti::RealMatrix> sum = lti::add(zero, equation.drift, t);
        for (const auto& b : equation.noise) {
            sum = sum.and_then([&](const lti::RealMatrix& s) {
                return lti::multiply(b, b).and_then([&](const lti::RealMatrix& square) { return lti::add(s, square, 0.5 * t); });
            });
        }
        return sum;
    }).and_then(finite).and_then(lti::expm).and_then(finite);
}

auto group_step(const GroupEquation& equation, const lti::RealMatrix& y, double dt, std::span<const double> dw) -> Result<lti::RealMatrix> {
    return check(equation).and_then([&]() -> Result<lti::RealMatrix> {
        if (dw.size() != equation.noise.size() || y.cols != equation.drift.rows || y.rows == 0 || y.rows > 1000 || y.values.size() != y.rows * y.cols ||
            !(dt >= 0.0) || !std::isfinite(dt)) {
            return make_error<lti::RealMatrix>(MathError::domain_error);
        }
        Result<lti::RealMatrix> sum = lti::add(lti::zeros(equation.drift.rows, equation.drift.cols), equation.drift, dt);
        for (const auto& [b, w] : std::views::zip(equation.noise, dw)) {
            sum = sum.and_then([&](const lti::RealMatrix& s) { return lti::add(s, b, w); });
        }
        return sum.and_then(finite).and_then(lti::expm).and_then([&](const lti::RealMatrix& e) { return lti::multiply(y, e); }).and_then(finite);
    });
}

auto draw_group_end(const GroupEquation& equation, const lti::RealMatrix& start, double horizon, std::size_t steps, Rng& rng) -> Result<lti::RealMatrix> {
    if (!(horizon > 0.0) || !std::isfinite(horizon) || steps == 0 || steps > 1000000) {
        return make_error<lti::RealMatrix>(MathError::domain_error);
    }
    const double dt = horizon / static_cast<double>(steps);
    Result<lti::RealMatrix> y = start;
    std::vector<double> dw(equation.noise.size());
    for (std::size_t n = 0; n < steps && y; ++n) {
        std::ranges::generate(dw, [&] { return std::sqrt(dt) * draw_normal(rng); });
        y = y.and_then([&](const lti::RealMatrix& m) { return group_step(equation, m, dt, dw); });
    }
    return y;
}

}  // namespace nimblecas
