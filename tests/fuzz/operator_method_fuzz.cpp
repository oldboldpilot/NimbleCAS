// Fuzz tests for nimblecas.operator_method (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is substitution: the returned expressions are differentiated by nimblecas.diff
// and evaluated in the equation at points.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.bigratpoly;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.operator_method;
import nimblecas.simplify;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto num(std::int64_t v) -> Expr { return Expr::integer(v); }
auto x() -> Expr { return Expr::symbol("x"); }

// ---- domains --------------------------------------------------------------------------------

// Products of monic factors of degree 1 and 2 with small coefficients, so that roots repeat
// and meet the frequencies of the right-hand side.
auto operators() -> fuzz::Domain<BigRationalPoly> {
    const auto factor = fuzz::mapped(
        fuzz::vectors_of(fuzz::integers(-2, 2), 1, 2), [](const std::vector<std::int64_t>& c) {
            std::vector<BigRational> out;
            for (const auto v : c) {
                out.push_back(q(v));
            }
            out.push_back(q(1));
            return BigRationalPoly::from_coeffs(std::move(out));
        });
    return fuzz::mapped(fuzz::vectors_of(factor, 1, 2),
                        [](const std::vector<BigRationalPoly>& factors) {
                            auto p = BigRationalPoly::constant(q(1));
                            for (const auto& f : factors) {
                                p = p.multiply(f);
                            }
                            return p;
                        });
}

// c x^k e^(ax) and a trigonometric or hyperbolic factor of b x.
auto atoms() -> fuzz::Domain<Expr> {
    return {[](fuzz::Source& s) {
        const auto pick = [&s](std::int64_t lo, std::int64_t hi) {
            return lo + static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(hi - lo + 1)));
        };
        std::vector<Expr> factors{num(pick(-3, 3))};
        if (const auto k = pick(0, 2); k != 0) {
            factors.push_back(x().pow(num(k)));
        }
        if (const auto a = pick(-2, 2); a != 0) {
            factors.push_back(Expr::apply("exp", {num(a).mul(x())}));
        }
        const std::array names{"sin", "cos", "sinh", "cosh"};
        if (const auto which = pick(0, 6); which < 4) {
            factors.push_back(Expr::apply(names.at(static_cast<std::size_t>(which)),
                                          {num(pick(-2, 2)).mul(x())}));
        }
        return Expr::product(std::move(factors));
    }};
}

// One or two atoms. Expr has no default value, so vectors_of cannot build the list.
auto forcings() -> fuzz::Domain<Expr> {
    return {[atom = atoms()](fuzz::Source& s) {
        auto first = atom.draw(s);
        return s.chance(0.5) ? Expr::sum({first, atom.draw(s)}) : first;
    }};
}

// ---- substitution ---------------------------------------------------------------------------

auto at(const Expr& e, double point) -> std::optional<double> {
    const auto v = eval_double(e, "x", point);
    return v ? std::optional{*v} : std::nullopt;
}

// y, y', ..., up to the order given. nullopt when the simplifier overflows.
auto derivatives(const Expr& y, std::size_t order) -> std::optional<std::vector<Expr>> {
    std::vector<Expr> out{y};
    while (out.size() <= order) {
        const auto d = differentiate(out.back(), "x");
        const auto s = d ? simplify(*d) : make_error<Expr>(d.error());
        if (!s || s->size() > 4000) {
            return std::nullopt;
        }
        out.push_back(*s);
    }
    return out;
}

// sum of weight_k(x) y^(k) = right at two points, relative to the size of the terms.
auto satisfies(const std::vector<Expr>& y, const BigRationalPoly& p, const Expr& right,
               bool euler) -> fuzz::Verdict {
    for (const double point : {0.4, 1.3}) {
        const auto want = at(right, point);
        if (!want) {
            return std::string{"right-hand side not evaluated"};
        }
        double total = 0.0;
        double size = std::abs(*want);
        std::size_t k = 0;
        for (const auto& c : p.coefficients()) {
            const auto v = at(y.at(k), point);
            if (!v) {
                return std::format("not evaluated: {}", y.at(k).to_string());
            }
            const double term = c.to_double() * *v *
                                (euler ? std::pow(point, static_cast<double>(k)) : 1.0);
            total += term;
            size += std::abs(term);
            ++k;
        }
        if (std::abs(total - *want) > 1e-7 * (1.0 + size)) {
            return std::format("{} instead of {} at {} for y = {}", total, *want, point,
                               y.front().to_string());
        }
    }
    return fuzz::pass();
}

// ---- laws -----------------------------------------------------------------------------------

auto ode_solves(const BigRationalPoly& p, const Expr& f) -> fuzz::Verdict {
    const auto s = solve_linear_ode(p, f);
    if (!s) {
        return std::format("{}: P = {}, f = {}", to_string_view(s.error()), p.to_string("D"),
                           f.to_string());
    }
    if (s->basis.size() != static_cast<std::size_t>(p.degree())) {
        return std::string{"wrong number of basis solutions"};
    }
    const auto order = static_cast<std::size_t>(p.degree());
    const auto y = derivatives(s->particular, order);
    return y ? satisfies(*y, p, f, false) : fuzz::skip();
}

auto basis_solves(const BigRationalPoly& p) -> fuzz::Verdict {
    const auto basis = complementary_basis(p);
    if (!basis) {
        return std::string{to_string_view(basis.error())};
    }
    // Independence: the Wronskian does not vanish at a point.
    const auto order = static_cast<std::size_t>(p.degree());
    std::vector<std::vector<double>> wronskian;
    for (const auto& element : *basis) {
        const auto y = derivatives(element, order);
        if (!y) {
            return fuzz::skip();
        }
        if (const auto v = satisfies(*y, p, num(0), false); v) {
            return v;
        }
        auto& row = wronskian.emplace_back();
        for (const auto& d : *y | std::views::take(order)) {
            row.push_back(at(d, 0.4).value_or(0.0));
        }
    }
    for (auto row = wronskian.begin(); row != wronskian.end(); ++row) {
        const auto column = static_cast<std::size_t>(row - wronskian.begin());
        const auto pivot = std::max_element(row, wronskian.end(), [column](auto& a, auto& b) {
            return std::abs(a.at(column)) < std::abs(b.at(column));
        });
        std::iter_swap(row, pivot);
        if (std::abs(row->at(column)) < 1e-9) {
            return std::string{"dependent basis"};
        }
        for (auto below = row + 1; below != wronskian.end(); ++below) {
            const double factor = below->at(column) / row->at(column);
            std::ranges::transform(*below, *row, below->begin(),
                                   [factor](double a, double b) { return a - factor * b; });
        }
    }
    return fuzz::pass();
}

// The coefficients c_k of x^k D^k for which the equation in t = log x has the operator p:
// theta^n = sum S(n, k) x^k D^k with the Stirling numbers of the second kind.
auto euler_coefficients(const BigRationalPoly& p) -> std::vector<BigRational> {
    std::vector<BigRational> out(p.coefficients().size());
    std::vector<std::int64_t> row{1};  // S(n, k), k = 0..n
    for (const auto& c : p.coefficients()) {
        auto target = out.begin();
        for (const auto s : row) {
            *target = target->add(c.multiply(q(s)));
            ++target;
        }
        // S(n+1, k) = k S(n, k) + S(n, k-1).
        std::vector<std::int64_t> next;
        std::int64_t k = 0;
        std::int64_t previous = 0;
        for (const auto s : row) {
            next.push_back(k * s + previous);
            previous = s;
            ++k;
        }
        next.push_back(previous);
        row = std::move(next);
    }
    return out;
}

auto cauchy_euler_solves(const BigRationalPoly& p, std::int64_t c, std::int64_t a,
                         std::int64_t j, std::int64_t b) -> fuzz::Verdict {
    std::vector<Expr> factors{num(c), x().pow(num(a))};
    const auto log_x = Expr::apply("log", {x()});
    if (j != 0) {
        factors.push_back(log_x.pow(num(j)));
    }
    if (b != 0) {
        factors.push_back(Expr::apply(b > 0 ? "cos" : "sin", {num(b).mul(log_x)}));
    }
    const auto f = Expr::product(std::move(factors));
    const auto coefficients = euler_coefficients(p);
    const auto weights = BigRationalPoly::from_coeffs(coefficients);
    const auto s = solve_cauchy_euler(coefficients, f);
    if (!s) {
        return std::format("{}: {}", to_string_view(s.error()), f.to_string());
    }
    const auto order = static_cast<std::size_t>(p.degree());
    for (const auto& element : s->basis) {
        const auto y = derivatives(element, order);
        if (!y) {
            return fuzz::skip();
        }
        if (const auto v = satisfies(*y, weights, num(0), true); v) {
            return v;
        }
    }
    const auto y = derivatives(s->particular, order);
    return y ? satisfies(*y, weights, f, true) : fuzz::skip();
}

auto exp_polynomial_reads(const Expr& f, const Expr& g) -> fuzz::Verdict {
    const auto product = f.mul(g);
    const auto read = to_exp_polynomial(product);
    if (!read) {
        return std::string{to_string_view(read.error())};
    }
    const auto written = exp_polynomial_expr(*read);
    if (!written) {
        return fuzz::skip();
    }
    for (const double point : {0.4, 1.3}) {
        const auto a = at(product, point);
        const auto b = at(*written, point);
        // The atoms are bounded by 3 x^2 e^(2x) e^(2x), which sets the scale of cancellation.
        const double scale = 1.0 + std::pow(3.0 * point * point * std::exp(4.0 * point), 2);
        if (!a || !b || std::abs(*a - *b) > 1e-11 * scale) {
            return std::format("{} became {}", product.to_string(), written->to_string());
        }
    }
    return fuzz::pass();
}

auto particular_is_exact(const BigRationalPoly& p, const Expr& f) -> fuzz::Verdict {
    const auto read = to_exp_polynomial(f);
    if (!read) {
        return std::string{"not read"};
    }
    const auto y = particular_solution(p, *read);
    const auto back = y ? apply_operator(p, *y) : make_error<ExpPolynomial>(y.error());
    const auto a = annihilator(*read);
    if (!back || !a) {
        return std::string{"refused"};
    }
    const auto zero = apply_operator(*a, *read);
    const bool same = *back == *read;
    return holds(same && zero && zero->empty(), f.to_string());
}

auto any_exp_polynomials() -> fuzz::Domain<ExpPolynomial> {
    return {[value = fuzz::big_rationals(3),
             poly = fuzz::Arbitrary<BigRationalPoly>::make()](fuzz::Source& s) {
        ExpPolynomial out;
        const auto terms = s.below(4);
        for (std::uint64_t i = 0; i < terms; ++i) {
            out.push_back({value.draw(s), value.draw(s), poly.draw(s), poly.draw(s)});
        }
        return out;
    }};
}

}  // namespace

auto main() -> int {
    const auto p = operators();
    const auto f = forcings();
    const auto expr = fuzz::expressions(3);
    const auto any = any_exp_polynomials();
    const auto any_p = fuzz::Arbitrary<BigRationalPoly>::make();
    return fuzz::Suite("fuzz: nimblecas.operator_method", 150)
        .function("to_exp_polynomial",
                  [](const Expr& e) { return to_exp_polynomial(e, "x"); }, expr)
        .function("exp_polynomial_expr",
                  [](const ExpPolynomial& y) { return exp_polynomial_expr(y, "x"); }, any)
        .function("apply_operator", apply_operator, any_p, any)
        .function("annihilator", annihilator, any)
        .function("particular_solution", particular_solution, any_p, any)
        .function("complementary_basis",
                  [](const BigRationalPoly& a) { return complementary_basis(a, "x"); }, any_p)
        .function("solve_linear_ode",
                  [](const BigRationalPoly& a, const Expr& e) {
                      return solve_linear_ode(a, e, "x");
                  },
                  any_p, expr)
        .function("solve_cauchy_euler",
                  [](const std::vector<BigRational>& c, const Expr& e) {
                      return solve_cauchy_euler(c, e, "x");
                  },
                  fuzz::vectors_of(fuzz::big_rationals(3), 0, 6), expr)
        .law("solve_linear_ode_substitutes", ode_solves, p, f)
        .law("complementary_basis_solves", basis_solves, p)
        .law("solve_cauchy_euler_substitutes", cauchy_euler_solves, p, fuzz::integers(-3, 3),
             fuzz::integers(-2, 3), fuzz::integers(0, 2), fuzz::integers(-2, 2))
        .law("to_exp_polynomial_and_exp_polynomial_expr", exp_polynomial_reads, f, f)
        .law("particular_solution_apply_operator_annihilator", particular_is_exact, p, f)
        .run();
}
