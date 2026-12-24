// Fuzz tests for nimblecas.decomposition_methods (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.fuzz;
import nimblecas.decomposition_methods;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;
using Poly = BigRationalPoly;

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
const Expr kX = Expr::symbol("x");
const Expr kU = Expr::symbol("u");
const Expr kSlope = Expr::symbol("du");
const Expr kV = Expr::symbol("v");

auto derivative(Poly p, std::size_t k) -> Poly {
    for (std::size_t i = 0; i < k; ++i) {
        p = p.derivative();
    }
    return p;
}

// u'' + (s/x) u' = F(x, u, u', v), v' = G(x, u): with values at 0 the residual of n terms starts at a power of x that grows with n.
// Whether the series solves the equations is so tested exactly, by the lowest coefficients of L u - rhs.
auto initial_problem(const Codes& c) -> DecompositionProblem {
    const bool singular = c.at(6) > 0;
    const Expr power = Expr::power(kU, num(2 + (c.at(7) + 3) % 2));
    DecomposedEquation first{.names = {"u", "du"}, .order = 2, .rhs = num(c.at(0)) * power + num(c.at(1)) * kX * kU + num(c.at(2)) * kV * kU + num(c.at(3)) + num(c.at(4)) * kX * kSlope, .conditions = {{.terms = {{0, q(0)}}, .value = q(c.at(5), 2)}}};
    if (singular) {
        first.singular = q(c.at(6), 2);
    } else {
        first.conditions.push_back({.terms = {{1, q(0)}}, .value = q(c.at(6))});
    }
    return {"x", {first, {.names = {"v"}, .order = 1, .rhs = kU * num(c.at(1)) + num(c.at(3)) * kX, .conditions = {{.terms = {{0, q(0)}}, .value = q(c.at(2), 3)}}}}};
}
// The same right sides for polynomials.
auto residuals(const Codes& c, const Poly& u, const Poly& v) -> std::pair<Poly, Poly> {
    const Poly x = Poly::monomial(q(1), 1);
    Poly power = u.multiply(u);
    if ((c.at(7) + 3) % 2 == 1) {
        power = power.multiply(u);
    }
    const Poly slope = u.derivative();
    const Poly rhs = power.scale(q(c.at(0))).add(x.multiply(u).scale(q(c.at(1)))).add(v.multiply(u).scale(q(c.at(2)))).add(Poly::constant(q(c.at(3)))).add(x.multiply(slope).scale(q(c.at(4))));
    // x times the equation has no pole.
    const Poly left = x.multiply(derivative(u, 2)).add(slope.scale(c.at(6) > 0 ? q(c.at(6), 2) : q(0)));
    return {left.subtract(x.multiply(rhs)), v.derivative().subtract(u.scale(q(c.at(1)))).subtract(x.scale(q(c.at(3))))};
}
auto lowest(const Poly& p) -> std::int64_t {
    const auto all = p.coefficients();
    return std::ranges::find_if(all, [](const BigRational& r) { return !r.is_zero(); }) - all.begin();
}
auto series(const Codes& c, std::int64_t method) -> Verdict {
    const DecompositionProblem p = initial_problem(c);
    const auto s = solve_by_decomposition(p, {.method = method == 0 ? DecompositionMethod::adomian : DecompositionMethod::homotopy_perturbation, .terms = 7});
    if (!s) {
        return "refused";
    }
    const auto [first, second] = residuals(c, s->sums.front(), s->sums.back());
    const bool start = s->sums.front().coefficient(0) == q(c.at(5), 2) && s->sums.back().coefficient(0) == q(c.at(2), 3);
    // Each term raises the lowest power by at least 1.
    const auto good = [](const Poly& r) { return r.is_zero() || lowest(r) >= 5; };
    return start && good(first) && good(second) ? fuzz::pass() : Verdict{std::format("residuals start at {} and {}", lowest(first), lowest(second))};
}

// hbar does not change the limit: for u' = a u + b, u(0) = c the sum with n terms is the series of the solution up to
// the factor that Liao's convergence gives each power, 1 - (1 + hbar)^m sum: checked for the power 1, 1 - (1 + hbar)^(n-1).
auto deformation(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t h) -> Verdict {
    const BigRational hbar = q(-h, 4);
    const DecompositionProblem p{"x", {{.names = {"u"}, .order = 1, .rhs = num(a) * kU + num(b), .conditions = {{.terms = {{0, q(0)}}, .value = q(c)}}}}};
    const auto s = solve_by_decomposition(p, {.method = DecompositionMethod::homotopy_analysis, .terms = 6, .hbar = hbar});
    if (!s) {
        return "refused";
    }
    const BigRational left = q(1).subtract(q(1).add(hbar).pow(5).value_or(q(0)));
    return s->sums.front().coefficient(1) == left.multiply(q(a * c + b)) && s->sums.front().coefficient(0) == q(c) ? fuzz::pass() : Verdict{"the slope at 0"};
}

// Right sides that are equal by an identity of the functions have the same components.
auto identities(std::int64_t kind, std::int64_t a, std::int64_t b, std::int64_t c) -> Verdict {
    const auto call = [](std::string name, const Expr& e) { return Expr::apply(std::move(name), {e}); };
    const Expr v = num(b) * kU + num(c) * kU * kU + kX * kU;
    const Expr w = num(1) + v;
    const auto squared = [](const Expr& e) { return e * e; };
    const std::array pairs{std::pair{squared(call("sin", v)) + squared(call("cos", v)), num(1)},
                           std::pair{squared(call("cosh", v)) - squared(call("sinh", v)), num(1)},
                           std::pair{call("exp", v) * call("exp", -v), num(1)},
                           std::pair{call("ln", call("exp", v)), v},
                           std::pair{call("exp", call("ln", w)), w},
                           std::pair{squared(call("sqrt", w)), w},
                           std::pair{Expr::power(w, num(-2)) * w * w, num(1)},
                           std::pair{Expr::power(w, expr_ratio(-2, 3)) * Expr::power(w, expr_ratio(5, 3)), w}};
    const auto& [left, right] = pairs.at(static_cast<std::size_t>(kind));
    const auto solved = [&](const Expr& rhs) {
        const DecompositionProblem p{"x", {{.names = {"u"}, .order = 2, .rhs = num(a) + rhs, .conditions = {{.terms = {{0, q(0)}}, .value = q(0)}, {.terms = {{1, q(1)}, {0, q(1), q(2)}}, .value = q(0)}}}}};
        return solve_by_decomposition(p, {.method = DecompositionMethod::homotopy_perturbation, .terms = 5});
    };
    const auto first = solved(left);
    const auto second = solved(right);
    if (!first || !second) {
        return "refused";
    }
    const auto same = [](const std::vector<Poly>& x, const std::vector<Poly>& y) { return x.front().is_equal(y.front()); };
    return std::ranges::equal(first->components, second->components, same) ? fuzz::pass() : Verdict{left.to_string()};
}

// Two-point problems: every partial sum meets the conditions, and the residual of small equations shrinks.
auto polynomial_boundary(std::int64_t a, std::int64_t b, std::int64_t left, std::int64_t right, std::int64_t end) -> Verdict {
    const Expr rhs = expr_ratio(a, 9) * kU * kU + num(b) * kX;
    const std::vector<PointCondition> conditions{{.terms = {{0, q(0)}}, .value = q(left, 3)}, {.terms = {{static_cast<std::size_t>(end), q(1)}, {0, q(1), q(1, 3)}}, .value = q(right, 3)}};
    const DecompositionProblem p{"x", {{.names = {"u"}, .order = 2, .rhs = rhs, .conditions = conditions}}};
    std::vector<double> size;
    for (const std::size_t terms : {2UZ, 7UZ}) {
        const auto s = solve_by_decomposition(p, {.method = b % 2 == 0 ? DecompositionMethod::adomian : DecompositionMethod::homotopy_perturbation, .terms = terms});
        if (!s) {
            return "refused";
        }
        const Poly& u = s->sums.front();
        const auto evaluate_result = derivative(u, static_cast<std::size_t>(end)).evaluate(q(1));
        const auto evaluate_result_2 = u.evaluate(q(1));
        if (!evaluate_result || !evaluate_result_2) { return "evaluate gives an error"; }
        const auto far = evaluate_result->add(evaluate_result_2->multiply(q(1, 3)));
        if (u.coefficient(0) != q(left, 3) || far != q(right, 3)) {
            return "the conditions";
        }
        size.push_back(std::abs(decomposition_residual(p, s->sums, q(2, 5)).value_or(std::vector{std::nan("")}).front()));
    }
    return size.back() <= 1e-3 + 0.2 * size.front() ? fuzz::pass() : Verdict{std::format("{} terms do not help: {} after {}", 7, size.back(), size.front())};
}

// The sum of A_n l^n is N of the sum of u_n l^n, to the order of the terms left out.
auto expressions(std::int64_t kind, double u0, double u1, double u2) -> Verdict {
    const std::array functions{Expr::power(kU, num(3)) * kV, Expr::apply("sin", {kU * kV}), Expr::apply("exp", {kU}) * kV, num(1) / (num(4) + kU + kV)};
    const Expr& n = functions.at(static_cast<std::size_t>(kind));
    const auto all = adomian_expressions(n, std::vector<std::string>{"u", "v"}, 5);
    if (!all) {
        return "refused";
    }
    const std::unordered_map<std::string, double> at{{"u0", u0}, {"u1", u1}, {"u2", u2}, {"u3", 0.3}, {"u4", 0.1}, {"v0", u1}, {"v1", u2}, {"v2", u0}, {"v3", -0.2}, {"v4", 0.4}};
    const auto miss = [&](double l) {
        double sum = 0.0;
        double u = 0.0;
        double v = 0.0;
        double power = 1.0;
        for (const auto& [k, a] : std::views::enumerate(*all)) {
            sum += power * eval_double(a, at).value_or(std::nan(""));
            u += power * at.at(std::format("u{}", k));
            v += power * at.at(std::format("v{}", k));
            power *= l;
        }
        return std::abs(sum - eval_double(n, {{"u", u}, {"v", v}}).value_or(std::nan("")));
    };
    // The distance falls like l^5.
    return miss(0.01) <= 5e-8 ? fuzz::pass() : Verdict{std::format("{}", miss(0.01))};
}
auto hbar_choice(std::int64_t a, std::int64_t c) -> Verdict {
    const DecompositionProblem p{"x", {{.names = {"u"}, .order = 1, .rhs = num(a) * kU * kU + num(1), .conditions = {{.terms = {{0, q(0)}}, .value = q(c, 4)}}}}};
    const auto best = choose_hbar(p, 4, q(0), q(1));
    const auto plain = solve_by_decomposition(p, {.method = DecompositionMethod::homotopy_analysis, .terms = 4});
    if (!best || !plain) {
        return "refused";
    }
    double sum = 0.0;
    for (int k = 1; k < 13; ++k) {
        const double r = decomposition_residual(p, plain->sums, q(k, 13)).value_or(std::vector{0.0}).front();
        sum += r * r / 12.0;
    }
    return best->residual <= std::sqrt(sum) * (1.0 + 1e-12) ? fuzz::pass() : Verdict{"worse than hbar = -1"};
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-3, 3);
    return fuzz::Suite("decomposition_methods", 25)
        .function("solve_by_decomposition", series, fuzz::vectors_of(small, 8, 8), fuzz::integers(0, 1))
        .law("solve_by_decomposition with hbar", deformation, small, small, small, fuzz::integers(1, 7))
        .law("solve_by_decomposition with functions", identities, fuzz::integers(0, 7), small, small, small)
        .function("decomposition_residual", polynomial_boundary, fuzz::integers(-2, 2), fuzz::integers(-2, 2), small, small, fuzz::integers(0, 1))
        .function("adomian_expressions", expressions, fuzz::integers(0, 3), fuzz::reals(-1.0, 1.0), fuzz::reals(-1.0, 1.0), fuzz::reals(-1.0, 1.0))
        .function("choose_hbar", hbar_choice, small, small)
        .run();
}
