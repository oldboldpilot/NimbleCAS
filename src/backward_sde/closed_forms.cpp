// The symbolic part of nimblecas.backward_sde.
// @author Olumuyiwa Oluwasanmi

module nimblecas.backward_sde;

import std;
import nimblecas.core;
import nimblecas.diff;
import nimblecas.expr_operators;
import nimblecas.symbolic;

namespace nimblecas {

namespace {

auto number(std::int64_t n) -> Expr { return Expr::integer(n); }

auto check_names(const BackwardNames& n) -> Result<void> {
    const std::set<std::string> all{n.time, n.state, n.value, n.control};
    return all.size() == 4 && !all.contains("") ? Result<void>{} : make_error<void>(MathError::domain_error);
}

// The integral over s from 0 to tau of s^n exp(k s).
auto growth_integral(std::size_t n, const Expr& k, const Expr& tau) -> Expr {
    const auto power = [&](std::size_t j) { return Expr::power(tau, number(static_cast<std::int64_t>(j))); };  // j > 0
    if (vanishes(k)) {
        return power(n + 1) / number(static_cast<std::int64_t>(n) + 1);
    }
    Expr out = (exponential(k * tau) - number(1)) / k;
    for (std::size_t j = 1; j <= n; ++j) {
        out = (power(j) * exponential(k * tau) - number(static_cast<std::int64_t>(j)) * out) / k;
    }
    return out;
}

auto constants_are_constant(const LinearBackward& e) -> bool {
    return std::ranges::all_of(std::array{e.drift, e.noise, e.a, e.b, e.horizon}, [&](const Expr& c) {
        return std::ranges::all_of(std::array{e.names.time, e.names.state, e.names.value, e.names.control},
                                   [&](const std::string& name) { return constant_in(c, name).has_value(); });
    }) && std::ranges::all_of(std::array{e.source, e.terminal}, [&](const Expr& f) { return constant_in(f, e.names.time).has_value(); });
}

}  // namespace

auto semilinear_residual(const BackwardEquation& equation, const Expr& u) -> Result<Expr> {
    const auto& n = equation.names;
    return check_names(n).and_then([&] { return differentiate(u, n.state); }).and_then([&](const Expr& slope) {
        return differentiate(u, n.time).and_then([&](const Expr& rate) {
            return differentiate(slope, n.state).and_then([&](const Expr& curvature) {
                // First the control, which may contain the symbols of the state, then the value.
                const Expr with_control = substitute(equation.driver, Expr::symbol(n.control), equation.noise * slope);
                const Expr driver = substitute(with_control, Expr::symbol(n.value), u);
                return elementary_form(rate + equation.drift * slope + equation.noise * equation.noise * curvature / number(2) + driver);
            });
        });
    });
}
auto backward_control(const BackwardEquation& equation, const Expr& u) -> Result<Expr> {
    return check_names(equation.names).and_then([&] { return differentiate(u, equation.names.state); }).and_then([&](const Expr& slope) {
        return elementary_form(equation.noise * slope);
    });
}

auto solve_linear_backward(const LinearBackward& e) -> Result<Expr> {
    return check_names(e.names).and_then([&]() -> Result<Expr> {
        if (!constants_are_constant(e)) {
            return make_error<Expr>(MathError::domain_error);
        }
        const std::string elapsed = e.names.time + "_elapsed";
        const Expr s = Expr::symbol(elapsed);
        const Expr tau = e.horizon - Expr::symbol(e.names.time);
        // The mean of f(X) after the time s from x, with the drift of the measure that takes b z into account.
        const auto mean = [&](const Expr& f, const Expr& after) {
            return gaussian_mean(f, e.names.state, Expr::symbol(e.names.state) + (e.drift + e.b * e.noise) * after, e.noise * e.noise * after);
        };
        return mean(e.terminal, tau).and_then([&](const Expr& last) {
            return mean(e.source, s).and_then([&](const Expr& flow) { return exponential_terms(exponential(e.a * s) * flow, elapsed); }).and_then(
                [&](const std::vector<ExponentialTerm>& terms) {
                    Expr sum = exponential(e.a * tau) * last;
                    for (const auto& [coefficient, power, rate] : terms) {
                        sum = sum + coefficient * growth_integral(power, rate, tau);
                    }
                    return elementary_form(sum);
                });
        });
    });
}

auto solve_quadratic_backward(const LinearBackward& e, const Expr& gamma) -> Result<Expr> {
    if (!vanishes(e.a) || !vanishes(e.b) || !vanishes(e.source)) {
        return make_error<Expr>(MathError::domain_error);
    }
    if (vanishes(gamma)) {
        return make_error<Expr>(MathError::undefined_value);
    }
    LinearBackward transformed = e;
    transformed.terminal = exponential(gamma * e.terminal);
    return solve_linear_backward(transformed).and_then([&](const Expr& mean) {
        return elementary_form(Expr::apply("ln", {mean}) / gamma);
    });
}

}  // namespace nimblecas
