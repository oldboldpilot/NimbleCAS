// Fuzz tests for nimblecas.exact_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A function is chosen first, and the equation and the values of the conditions are made from it: the solution by the Green function has
// to be that function. Kernels of self-adjoint problems are symmetric.

import std;
import nimblecas.core;
import nimblecas.evalnum;
import nimblecas.exact_green;
import nimblecas.expr_operators;
import nimblecas.fuzz;
import nimblecas.matrix;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.reader;
import nimblecas.symbolic;
import nimblecas.tensor_algebra.zero;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Exprs = std::vector<Expr>;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto failed(const auto& result, MathError error) -> bool { return result.transform([](const auto&) { return true; }) == std::unexpected(error); }
auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::integer(0)); }
auto small(fuzz::Source& s, std::int64_t most) -> std::int64_t { return static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(2 * most + 1))) - most; }
auto pick(fuzz::Source& s, const std::vector<std::string_view>& all) -> Expr { return e(all[s.below(all.size())]); }

// Constant coefficients or Euler's equation, of order 1 to 3, whose characteristic roots are whole numbers.
struct Case {
    LinearOperator op;
    bool euler = false;
};
auto operator_from(fuzz::Source& s, std::size_t order) -> Case {
    const bool euler = s.chance(0.3);
    // The product of the factors D - r, or x D - r.
    std::vector<std::int64_t> p{1};
    for (std::size_t i = 0; i < order; ++i) {
        const std::int64_t r = small(s, 2);
        std::vector<std::int64_t> next(p.size() + 1);
        for (const auto& [k, c] : std::views::enumerate(p)) {
            next.at(static_cast<std::size_t>(k)) -= r * c;
            next.at(static_cast<std::size_t>(k) + 1) += c;
        }
        p = std::move(next);
    }
    Case out{.op = {}, .euler = euler};
    if (!euler) {
        out.op.coefficients = p | std::views::transform(&Expr::integer) | std::ranges::to<Exprs>();
        return out;
    }
    // (x D)^2 = x^2 D^2 + x D and (x D)^3 = x^3 D^3 + 3 x^2 D^2 + x D.
    p.resize(4);
    const Expr x = Expr::symbol("x");
    const Exprs all{Expr::integer(p[0]), Expr::integer(p[1] + p[2] + p[3]) * x, Expr::integer(p[2] + 3 * p[3]) * x * x, Expr::integer(p[3]) * x * x * x};
    out.op.coefficients.assign(all.begin(), std::next(all.begin(), static_cast<std::ptrdiff_t>(order) + 1));
    return out;
}
auto conditions_from(fuzz::Source& s, const LinearOperator& op) -> BoundaryProblem {
    const std::size_t n = op.coefficients.size() - 1;
    const std::uint64_t kind = s.below(4);
    if (kind == 0) {
        return initial_problem(op, e("1"));
    }
    if (kind == 1) {
        return periodic_problem(op, e("1"), e("2"));
    }
    BoundaryProblem p{.op = op, .points = {e("1"), e("2")}, .conditions = {}};
    if (kind == 2) {
        p.points.push_back(e("3"));
    }
    for (std::size_t c = 0; c < n; ++c) {
        BoundaryForm form;
        for (std::size_t j = 0; j < p.points.size(); ++j) {
            Exprs weights;
            for (std::size_t k = 0; k < n; ++k) {
                weights.push_back(Expr::integer(small(s, 2)));
            }
            form.weights.push_back(std::move(weights));
        }
        p.conditions.push_back(std::move(form));
    }
    return p;
}
auto form_of(const BoundaryProblem& p, const BoundaryForm& form, const Expr& u) -> Result<Expr> {
    // As the residual of a first order: derivatives by the operator D.
    return try_fold(std::views::zip(p.points, form.weights), Expr::integer(0), [&](const Expr& sum, const auto& part) {
        const auto& [point, weights] = part;
        return try_fold(weights, std::pair{Expr::integer(0), u}, [&](const std::pair<Expr, Expr>& state, const Expr& w) {
                   return apply_linear({.coefficients = {Expr::integer(0), Expr::integer(1)}}, state.second).transform([&](const Expr& d) { return std::pair{state.first + w * substitute(state.second, Expr::symbol("x"), point), d}; });
               })
            .transform([&](const std::pair<Expr, Expr>& state) { return sum + state.first; });
    });
}

auto chosen_solution(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t order = 1 + s.below(3);
    const Case c = operator_from(s, order);
    const Expr first = pick(s, c.euler ? std::vector<std::string_view>{"x^2", "x^3", "x", "1", "x^(-1)", "x*log(x)"} : std::vector<std::string_view>{"x^2", "exp(x)", "exp(-3*x)", "x*exp(2*x)", "sin(x)", "cos(2*x)", "1"});
    const Expr second = pick(s, {"x", "1", "x^2"});
    const Expr u = Expr::integer(1 + small(s, 3)) * first + Expr::integer(small(s, 3)) * second;
    BoundaryProblem p = conditions_from(s, c.op);
    const auto values = try_transform(p.conditions, [&](const BoundaryForm& f) { return form_of(p, f, u); });
    const auto load = apply_linear(c.op, u);
    return zip_results(values, load).transform(unpacked([&](const Exprs& v, const Expr& f) -> fuzz::Verdict {
        for (const auto& [form, value] : std::views::zip(p.conditions, v)) {
            form.value = value;
        }
        const auto g = ode_green(p);
        if (failed(g, MathError::domain_error)) {
            // Then there is a solution with all conditions equal to 0.
            BoundaryProblem q = p;
            std::ranges::for_each(q.conditions, [](BoundaryForm& form) { form.value = Expr::integer(0); });
            const auto general = generalized_green(q);
            // domain_error here is for conditions that depend on each other.
            const bool out_of_reach = order == 3 && failed(general, MathError::not_implemented);
            return q.points.size() != 2 || out_of_reach || failed(general, MathError::domain_error) ? fuzz::skip() : verdict(general.and_then(verify_ode_green) == Proof::yes, "a generalized Green function");
        }
        const auto solved = g.and_then([&](const OdeGreen& k) { return solve_with_green(k, f); });
        if (failed(solved, MathError::not_implemented) && order * p.points.size() >= 6) {
            return fuzz::skip();  // the zero test has its limits
        }
        // Two sums of a few exponentials and powers that agree at five points.
        return solved.transform([&](const Expr& w) {
            const bool agree = std::ranges::all_of(std::array{1.0, 1.21, 1.5, 1.83, 2.0}, [&](double x) {
                return zip_results(eval_double(w, "x", x), eval_double(u, "x", x)).transform(unpacked([](double a, double b) { return std::abs(a - b) < 1e-6 * (1 + std::abs(b)); })) == true;
            });
            return verdict(agree, "another solution than " + u.to_string());
        }).value_or(fuzz::Verdict{"no solution for " + u.to_string()});
    })).value_or(fuzz::Verdict{"no equation"});
}

auto symmetric(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    // -(p u')' + q u with p = 1 or x^2 and separated conditions.
    const bool euler = s.chance(0.4);
    const std::int64_t q = static_cast<std::int64_t>(s.below(5));
    const Expr x = Expr::symbol("x");
    const LinearOperator op{.coefficients = euler ? Exprs{Expr::integer(2 * q), Expr::integer(-2) * x, -(x * x)} : Exprs{Expr::integer(q), Expr::integer(0), Expr::integer(-1)}};
    const std::array left{Expr::integer(1 + small(s, 1)), Expr::integer(-1)};
    const std::array right{Expr::integer(1), Expr::integer(static_cast<std::int64_t>(s.below(3)))};
    const auto g = ode_green(separated_problem(op, e("1"), e("2"), left, right));
    return g.transform([](const OdeGreen& k) { return verdict(is_symmetric_green(k) == Proof::yes, "not symmetric"); }).value_or(fuzz::Verdict{"no Green function"});
}

auto system_law(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto matrix = [&](std::int64_t most) {
        std::vector<std::vector<Rational>> rows(2);
        for (auto& row : rows) {
            row = {Rational::from_int(small(s, most)), Rational::from_int(small(s, most))};
        }
        return Matrix::from_rows(rows).value_or(Matrix::identity(2));
    };
    const Matrix a = matrix(2);
    const Matrix m = matrix(2);
    const Matrix n = matrix(1);
    const auto g = system_green(a, m, n, e("1"));
    return !g ? verdict(failed(g, MathError::domain_error), std::format("a system that is not solved {} {} {} {}", a.to_string(), m.to_string(), n.to_string(), to_string_view(g.error()))) : verdict(g.and_then(verify_system_green) == Proof::yes, "a system");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto text = fuzz::one_of(std::vector<std::string>{"0", "1", "-1", "x", "x^2", "k", "exp(x)", "1/x", "sin(k*x)", "s", "abs(x)", "log(x)"});
    // Four of five arguments fit by construction, so that most cases have a value at every seed: a constant and a line that is none are independent solutions of u'' = 0, and
    // c u'' + a u with u(0) = 0, u'(b) = 0 has one solution for these numbers.
    const auto choice = [&](std::vector<std::string> fitting) { return fuzz::mixed(fuzz::one_of(std::move(fitting)), text, 0.2); };
    const auto constant = choice({"1", "-1", "k", "2/3"});
    const auto line = choice({"x", "x + 1", "2*x - 3", "k*x + 1", "1 - x"});
    const auto stiffness = choice({"0", "1", "4", "k^2", "-1"});
    const auto length = choice({"1", "2", "1/2"});
    const auto leading = choice({"-1", "1", "-2"});
    const auto made = [](const std::string& a, const std::string& b, const std::string& c) { return LinearOperator{.coefficients = {e(a), e(b), e(c)}}; };
    const auto answered = [](const auto& r) { return r.transform([](const auto&) { return true; }); };
    const auto problem = [=](const std::string& a, const std::string& b, const std::string& c) { return separated_problem(made(a, "0", c), e("0"), e(b), {e("1"), e("0")}, {e("0"), e("1")}); };
    const auto systems = fuzz::integers(1, 5);
    return fuzz::Suite("nimblecas.exact_green", 40)
        .function("apply_linear", [=](const std::string& a, const std::string& b, const std::string& u) { return apply_linear(made(a, "0", b), e(u)); }, text, text, text)
        .function("adjoint_linear", [=](const std::string& a, const std::string& b, const std::string& c) { return answered(adjoint_linear(made(a, b, c))); }, text, text, text)
        .function("is_formally_self_adjoint", [=](const std::string& a, const std::string& b, const std::string& c) { return is_formally_self_adjoint(made(a, b, c)); }, text, text, text)
        .function("sturm_liouville_form", [=](const std::string& a, const std::string& b, const std::string& c) { return answered(sturm_liouville_form(made(a, b, c))); }, text, text, text)
        .function("homogeneous_solutions", [=](const std::string& a, const std::string& b, const std::string& c) { return answered(homogeneous_solutions(made(a, b, c))); }, stiffness, choice({"0", "1", "-3"}), leading)
        .function("fundamental_set", [=](const std::string& u, const std::string& v) { return answered(fundamental_set(made("0", "0", "1"), {e(u), e(v)})); }, constant, line)
        .function("initial_problem", [=](const std::string& a, const std::string& b) { return answered(ode_green(initial_problem(made(a, "0", "1"), e(b)))); }, stiffness, length)
        .function("periodic_problem", [=](const std::string& a, const std::string& b) { return answered(ode_green(periodic_problem(made(a, "0", "1"), e("0"), e(b)))); }, stiffness, length)
        .function("separated_problem", [=](const std::string& a, const std::string& b, const std::string& c) { return problem(a, b, c).conditions.size(); }, stiffness, length, leading)
        .function("ode_green", [=](const std::string& a, const std::string& b, const std::string& c) { return answered(ode_green(problem(a, b, c))); }, stiffness, length, leading)
        .function("generalized_green", [=](const std::string& a, const std::string& b) { return answered(generalized_green(separated_problem(made(a, "0", "1"), e("0"), e(b), {e("0"), e("1")}, {e("0"), e("1")}))); }, fuzz::one_of(std::vector<std::string>{"0", "1"}), fuzz::one_of(std::vector<std::string>{"1", "2", "pi", "k", "x"}))
        .function("split_green", [=](const std::string& u, const std::string& v) { return answered(split_green(made("0", "0", "1"), {e(u)}, {e(v)})); }, constant, line)
        .function("causal_green", [=](const std::string& a, const std::string& source) { return answered(causal_green(made(a, "0", "1"), source)); }, text, fuzz::one_of(std::vector<std::string>{"s", "x", "", "t"}))
        .function("anticausal_green", [=](const std::string& a, const std::string& source) { return answered(anticausal_green(made(a, "0", "1"), source)); }, text, fuzz::one_of(std::vector<std::string>{"s", "x", "", "t"}))
        .function("verify_ode_green", [=](const std::string& below, const std::string& above) { return verify_ode_green({.problem = problem("0", "1", "-1"), .pieces = {{.from = e("0"), .to = e("1"), .below = e(below), .above = e(above)}}}); }, text, text)
        .function("verify_split_green", [=](const std::string& below, const std::string& above) { return verify_split_green({.op = made("1", "0", "-1"), .below = e(below), .above = e(above)}); }, text, text)
        .function("is_symmetric_green", [=](const std::string& below, const std::string& above) { return is_symmetric_green({.problem = problem("0", "1", "-1"), .pieces = {{.from = e("0"), .to = e("1"), .below = e(below), .above = e(above)}}}); }, text, text)
        .function("ode_green_value", [=](const std::string& below, double x, double s) { return ode_green_value({.problem = problem("0", "1", "-1"), .pieces = {{.from = e("0"), .to = e("1"), .below = e(below), .above = e("x")}}}, {{"x", x}, {"s", s}}); }, text, fuzz::magnitudes(-3, 1, true), fuzz::magnitudes(-3, 1, true))
        .function("solve_with_green", [=](const std::string& f) { return ode_green(problem("1", "1", "-1")).and_then([&](const OdeGreen& g) { return solve_with_green(g, e(f)); }); }, text)
        .function("verify_ode_solution", [=](const std::string& f, const std::string& u) { return verify_ode_solution(problem("0", "1", "-1"), e(f), e(u)); }, text, text)
        .function("system_green", [=](std::int64_t n, std::int64_t last, const std::string& to) { return answered(system_green(Matrix::identity(static_cast<std::size_t>(n)), Matrix::identity(static_cast<std::size_t>(n)), Matrix::zero(static_cast<std::size_t>(n), static_cast<std::size_t>(last == 0 ? 2 : n)), e(to))); }, systems, fuzz::integers(0, 4), length)
        .function("verify_system_green", [=](const std::string& below, const std::string& above) { return verify_system_green({.a = Matrix::identity(1), .first = Matrix::identity(1), .last = Matrix::zero(1, 1), .below = {{e(below)}}, .above = {{e(above)}}, .responses = {{e("exp(x)")}}}); }, text, text)
        .law("chosen_solution", chosen_solution, seeds)
        .law("symmetric", symmetric, seeds)
        .law("system_law", system_law, seeds)
        .run();
}
