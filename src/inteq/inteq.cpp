// The implementation of nimblecas.inteq.
// @author Olumuyiwa Oluwasanmi

module nimblecas.inteq;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.integrate;
import nimblecas.symbolic;
import nimblecas.laplace;
import nimblecas.simplify;
import nimblecas.rational_tools;

namespace nimblecas {
namespace {

using Values = std::vector<Rational>;
using Polys = std::vector<RationalPoly>;

// --- Integrals of polynomials, exactly ---

// The antiderivative of p that is 0 at 0. not_implemented when it is not a polynomial, which cannot be for a
// polynomial p.
[[nodiscard]] auto antiderivative(const RationalPoly& p) -> Result<RationalPoly> {
    if (p.is_zero()) {
        return RationalPoly{};
    }
    return integrate_rational(p, RationalPoly::constant(Rational::from_int(1))).and_then([](const auto& integral) {
        const bool rational = integral.log_terms.empty();
        return integral.rational_num.divide(integral.rational_den).and_then([rational](const auto& division) {
            return rational && division.remainder.is_zero() ? Result<RationalPoly>{division.quotient} : make_error<RationalPoly>(MathError::not_implemented);
        });
    });
}

// The integral of p from a to b.
[[nodiscard]] auto definite_integral(const RationalPoly& p, const Rational& a, const Rational& b)
    -> Result<Rational> {
    return antiderivative(p).and_then([&](const RationalPoly& g) { return evaluate_at(g, b) - evaluate_at(g, a); });
}

// The integral of p from a to x, as a polynomial in x.
[[nodiscard]] auto integral_from(const RationalPoly& p, const Rational& a)
    -> Result<RationalPoly> {
    return antiderivative(p).and_then([&](const RationalPoly& g) {
        return evaluate_at(g, a).and_then([&](const Rational& start) { return g.subtract(RationalPoly::constant(start)); });
    });
}

[[nodiscard]] auto sum_of(const Polys& terms) -> Result<RationalPoly> {
    return try_fold(terms, RationalPoly{}, [](const RationalPoly& sum, const RationalPoly& p) { return sum.add(p); });
}

// --- Power series in p over Q[x], for the polynomials of Adomian: entry i is the coefficient of p^i ---

// a * b up to p^(length - 1)
[[nodiscard]] auto series_product(const Polys& a, const Polys& b, std::size_t length) -> Result<Polys> {
    Polys out(length);
    return try_for_each(std::views::iota(0UZ, std::min(a.size(), length)), [&](std::size_t i) -> Result<void> {
        if (a[i].is_zero()) {
            return {};
        }
        return try_for_each(std::views::zip(out | std::views::drop(i), b), [&](const auto& pair) {
            auto& [sum, factor] = pair;
            return (sum + a[i].multiply(factor)).transform(assign_to(sum));
        });
    }).transform([&] { return std::move(out); });
}

// n(s) by Horner's rule, up to p^(length - 1)
[[nodiscard]] auto apply_to_series(const Nonlinearity& n, const Polys& s, std::size_t length) -> Result<Polys> {
    Polys sum(length);
    return try_for_each(n.coefficients() | std::views::reverse, [&](const Rational& c) {
        return series_product(sum, s, length).transform(assign_to(sum)).and_then([&] { return sum.front().add(RationalPoly::constant(c)).transform(assign_to(sum.front())); });
    }).transform([&] { return std::move(sum); });
}

// --- The recursions ---

// f + K f + ... + K^order f for the operator K, which has lambda in it. This is the iterate of Picard too.
[[nodiscard]] auto neumann_sum(const IntegralOperator& op, const RationalPoly& f,
                               std::size_t order) -> Result<RationalPoly> {
    struct Partial {
        RationalPoly term;
        RationalPoly sum;
    };
    return try_fold(std::views::iota(0UZ, order), Partial{f, f}, [&](const Partial& now, std::size_t) {
        return op.apply(now.term).and_then([&](const RationalPoly& term) { return now.sum.add(term).transform([&](RationalPoly sum) { return Partial{term, std::move(sum)}; }); });
    }).transform([](Partial p) { return std::move(p.sum); });
}

// psi <- f + K n(psi), from psi = f
[[nodiscard]] auto picard_iterate(const IntegralOperator& op, const RationalPoly& f,
                                  const Nonlinearity& n, std::size_t iterations)
    -> Result<RationalPoly> {
    return try_fold(std::views::iota(0UZ, iterations), f, [&](const RationalPoly& psi, std::size_t) {
        return f + n.apply(psi).and_then([&](const RationalPoly& image) { return op.apply(image); });
    });
}

// An integer where it is one.
[[nodiscard]] auto to_expr(const Rational& r) -> Result<Expr> {
    return r.is_integer() ? Result<Expr>{Expr::integer(r.numerator())} : Expr::rational(r.numerator(), r.denominator());
}

// The moments c_i, the integrals of h_i phi from a to b, of the solution phi = f + lambda sum_j c_j g_j. They solve
// (I - lambda M) c = d with M_ij the integral of h_i g_j and d_i that of h_i f. domain_error when lambda is an eigenvalue.
[[nodiscard]] auto moments_of(const RationalPoly& f, const Polys& g, const Polys& h, const Rational& lambda, const Rational& a, const Rational& b) -> Result<Values> {
    const std::size_t r = g.size();
    const auto product_integral = [&](const RationalPoly& p, const RationalPoly& q) { return p.multiply(q).and_then([&](const RationalPoly& pq) { return definite_integral(pq, a, b); }); };
    return matrix_of(r, r, [&](std::size_t i, std::size_t j) { return Rational::from_int(i == j ? 1 : 0) - lambda * product_integral(h[i], g[j]); })
        .and_then([&](const Matrix& m) {
            return try_transform(h, [&](const RationalPoly& p) { return product_integral(p, f); }).and_then([&](const Values& d) { return solve_vector(m, d); });
        });
}

// f + lambda sum_i c_i g_i
[[nodiscard]] auto combined(const RationalPoly& f, const Rational& lambda, const Values& c, const Polys& g) -> Result<RationalPoly> {
    return try_fold(std::views::zip(c, g), f, [&](const RationalPoly& sum, const auto& term) {
        return sum + lambda.multiply(std::get<0>(term)).and_then([&](const Rational& weight) { return std::get<1>(term).scale(weight); });
    });
}

}  // namespace

// --- Nonlinearity -----------------------------------------------------------------------

auto Nonlinearity::power(std::size_t p) -> Nonlinearity {
    Nonlinearity out{{}};
    out.valid_ = p <= kMaxPower;
    if (out.valid_) {
        out.coeffs_.resize(p + 1);
        out.coeffs_.back() = Rational::from_int(1);
    }
    return out;
}

auto Nonlinearity::apply(const RationalPoly& phi) const -> Result<RationalPoly> {
    if (!valid_) {
        return make_error<RationalPoly>(MathError::domain_error);
    }
    if (coeffs_.empty()) {
        return RationalPoly{};
    }
    return try_fold(coeffs_ | std::views::reverse | std::views::drop(1), RationalPoly::constant(coeffs_.back()),
                    [&](const RationalPoly& sum, const Rational& c) { return sum.multiply(phi) + RationalPoly::constant(c); });
}

// --- IntegralOperator ------------------------------------------------------------------

auto IntegralOperator::fredholm(SeparableKernel kernel, Rational lambda, Rational a, Rational b)
    -> Result<IntegralOperator> {
    return kernel.is_valid() ? Result<IntegralOperator>{IntegralOperator{std::move(kernel), lambda, a, b, false}} : make_error<IntegralOperator>(MathError::domain_error);
}

auto IntegralOperator::volterra(SeparableKernel kernel, Rational lambda, Rational a)
    -> Result<IntegralOperator> {
    return kernel.is_valid() ? Result<IntegralOperator>{IntegralOperator{std::move(kernel), lambda, a, a, true}} : make_error<IntegralOperator>(MathError::domain_error);
}

auto IntegralOperator::apply(const RationalPoly& u) const -> Result<RationalPoly> {
    // g(x) times the integral of h u, up to x or up to b.
    const auto term = [&](const RationalPoly& g, const RationalPoly& h) {
        return h.multiply(u).and_then([&](const RationalPoly& hu) {
            return volterra_ ? g * integral_from(hu, a_) : definite_integral(hu, a_, b_).and_then([&](const Rational& c) { return g.scale(c); });
        });
    };
    return try_fold(std::views::zip(kernel_.g, kernel_.h), RationalPoly{}, [&](const RationalPoly& sum, const auto& pair) { return sum + term(std::get<0>(pair), std::get<1>(pair)); })
        .and_then([&](const RationalPoly& sum) { return sum.scale(lambda_); });
}

// --- Fredholm equations of the second kind ----------------------------------------------

auto fredholm2_separable(const RationalPoly& f, const SeparableKernel& kernel,
                         const Rational& lambda, const Rational& a, const Rational& b)
    -> Result<FredholmSolution> {
    if (!kernel.is_valid()) {
        return make_error<FredholmSolution>(MathError::domain_error);
    }
    if (kernel.rank() == 0) {
        return FredholmSolution{.phi = f, .coefficients = {}};
    }
    return moments_of(f, kernel.g, kernel.h, lambda, a, b).and_then([&](const Values& c) {
        return combined(f, lambda, c, kernel.g).transform([&](RationalPoly phi) { return FredholmSolution{.phi = std::move(phi), .coefficients = c}; });
    });
}

auto fredholm2_neumann(const RationalPoly& f, const SeparableKernel& kernel,
                       const Rational& lambda, const Rational& a, const Rational& b,
                       std::size_t order) -> Result<RationalPoly> {
    return IntegralOperator::fredholm(kernel, lambda, a, b).and_then([&](const IntegralOperator& op) { return neumann_sum(op, f, order); });
}

// --- Fredholm equations of the first kind, which are ill-posed ----------------------------

namespace {

// c with G c = f by the normal equations. not_implemented when they are singular, for then c is not unique;
// domain_error when f is not in the span of the columns.
[[nodiscard]] auto coordinates(const Matrix& g, const Matrix& f) -> Result<Values> {
    return g.transpose()
        .and_then([&](const Matrix& gt) {
            return zip_results(gt.multiply(g), gt.multiply(f)).and_then(unpacked([](const Matrix& gram, const Matrix& right) {
                return gram.solve(right).transform_error([](MathError) { return MathError::not_implemented; });
            }));
        })
        .and_then([&](const Matrix& c) {
            return g.multiply(c).and_then([&](const Matrix& again) { return again == f ? Result<Values>{column_of(c, 0)} : make_error<Values>(MathError::domain_error); });
        });
}

}  // namespace

auto fredholm1_separable(const RationalPoly& f, const SeparableKernel& kernel,
                         [[maybe_unused]] const Rational& a, [[maybe_unused]] const Rational& b) -> Result<FirstKindSolution> {
    // f = sum_i c_i g_i gives the moments c_i, whatever the limits of the integral are.
    if (!kernel.is_valid() || (kernel.rank() == 0 && !f.is_zero())) {
        return make_error<FirstKindSolution>(MathError::domain_error);
    }
    if (kernel.rank() == 0) {
        return FirstKindSolution{.moments = {}};
    }
    const auto length = [](const RationalPoly& p) { return p.coefficients().size(); };
    const std::size_t rows = std::max(length(f), std::ranges::max(kernel.g | std::views::transform(length)));
    if (rows == 0) {
        return make_error<FirstKindSolution>(MathError::not_implemented);  // 0 = sum_i c_i 0 for all c
    }
    return matrix_of(rows, kernel.rank(), [&](std::size_t k, std::size_t i) { return kernel.g[i].coefficient(k); })
        .and_then([&](const Matrix& g) { return matrix_of(rows, 1, [&](std::size_t k, std::size_t) { return f.coefficient(k); }).and_then([&](const Matrix& right) { return coordinates(g, right); }); })
        .transform([](Values moments) { return FirstKindSolution{.moments = std::move(moments)}; });
}

// --- Volterra equations of the second kind -------------------------------------------------

auto volterra2_picard(const RationalPoly& f, const SeparableKernel& kernel, const Rational& lambda,
                      const Rational& a, std::size_t order) -> Result<RationalPoly> {
    return IntegralOperator::volterra(kernel, lambda, a).and_then([&](const IntegralOperator& op) { return neumann_sum(op, f, order); });
}

auto volterra_convolution_laplace(const Expr& f, const Expr& kernel, const Rational& lambda,
                                  std::string_view var, std::string_view s) -> Result<Expr> {
    // F(s) / (1 - lambda k(s)) for the transforms F and k. The denominator is simplified first: the inverse power then
    // has the canonical form that a consumer cancels.
    return laplace_transform(f, var, s).and_then([&](const Expr& f_hat) {
        return laplace_transform(kernel, var, s)
            .and_then([&](const Expr& k_hat) {
                return to_expr(lambda).and_then([&](const Expr& l) { return simplify(Expr::sum({Expr::integer(1), Expr::product({Expr::integer(-1), l, k_hat})})); });
            })
            .and_then([&](const Expr& below) { return simplify(Expr::product({f_hat, Expr::power(below, Expr::integer(-1))})); });
    });
}

// --- Picard's iteration for nonlinear equations ----------------------------------------------

auto volterra_nonlinear_picard(const RationalPoly& f, const SeparableKernel& kernel,
                               const Rational& lambda, const Rational& a, const Nonlinearity& n,
                               std::size_t iterations) -> Result<RationalPoly> {
    return IntegralOperator::volterra(kernel, lambda, a).and_then([&](const IntegralOperator& op) { return picard_iterate(op, f, n, iterations); });
}

auto hammerstein_picard(const RationalPoly& f, const SeparableKernel& kernel,
                        const Rational& lambda, const Rational& a, const Rational& b,
                        const Nonlinearity& n, std::size_t iterations) -> Result<RationalPoly> {
    return IntegralOperator::fredholm(kernel, lambda, a, b).and_then([&](const IntegralOperator& op) { return picard_iterate(op, f, n, iterations); });
}

// --- The decomposition of Adomian, and homotopies -------------------------------------------

auto adomian_polynomials(const Nonlinearity& n, const std::vector<RationalPoly>& components)
    -> Result<std::vector<RationalPoly>> {
    // A_m is the coefficient of p^m in n(sum_i p^i phi_i), on which no phi_i with i > m has an influence.
    return components.empty() || !n.is_valid() ? make_error<Polys>(MathError::domain_error) : apply_to_series(n, components, components.size());
}

namespace {

// The sum of phi_0 = f and `order` more components. next makes the next one from those so far and from K A, A being
// the last polynomial of Adomian.
template <typename F>
[[nodiscard]] auto decomposition(const IntegralOperator& op, const RationalPoly& f, const Nonlinearity& n, std::size_t order, const F& next) -> Result<RationalPoly> {
    Polys components{f};
    return try_for_each(std::views::iota(0UZ, order), [&](std::size_t) {
        return adomian_polynomials(n, components)
            .and_then([&](const Polys& a) { return op.apply(a.back()); })
            .and_then([&](RationalPoly image) { return next(components, std::move(image)); })
            .transform([&](RationalPoly phi) { components.push_back(std::move(phi)); });
    }).and_then([&] { return sum_of(components); });
}

}  // namespace

auto adm_solve(const IntegralOperator& op, const RationalPoly& f, const Nonlinearity& n,
               std::size_t order) -> Result<RationalPoly> {
    return decomposition(op, f, n, order, [](const Polys&, RationalPoly image) { return Result<RationalPoly>{std::move(image)}; });
}

auto hpm_solve(const IntegralOperator& op, const RationalPoly& f, const Nonlinearity& n,
               std::size_t order) -> Result<RationalPoly> {
    // Graded by the powers of the homotopy parameter this is the same recursion as Adomian's.
    return adm_solve(op, f, n, order);
}

auto ham_solve(const IntegralOperator& op, const RationalPoly& f, const Nonlinearity& n,
               const Rational& hbar, std::size_t order) -> Result<RationalPoly> {
    // phi_1 = -hbar K A_0, and phi_m = phi_(m-1) + hbar (phi_(m-1) - K A_(m-1)) after that.
    return decomposition(op, f, n, order, [&](const Polys& components, const RationalPoly& image) {
        const bool first = components.size() == 1;
        const RationalPoly before = first ? RationalPoly{} : components.back();
        return before + before.subtract(image).and_then([&](const RationalPoly& r) { return r.scale(hbar); });
    });
}

// --- Integro-differential equations ------------------------------------------------------------

auto volterra_ide_picard(const RationalPoly& f,
                         const RationalPoly& alpha,
                         const SeparableKernel& kernel,
                         const Rational& lambda,
                         const Rational& a,
                         const Rational& u0,
                         std::size_t iterations) -> Result<RationalPoly> {
    const RationalPoly start = RationalPoly::constant(u0);
    return IntegralOperator::volterra(kernel, lambda, a).and_then([&](const IntegralOperator& op) {
        return try_fold(std::views::iota(0UZ, iterations), start, [&](const RationalPoly& u, std::size_t) {
            return (f + alpha.multiply(u) + op.apply(u)).and_then([&](const RationalPoly& slope) { return integral_from(slope, a); }) + start;
        });
    });
}

auto fredholm_ide_separable(const RationalPoly& f,
                            const SeparableKernel& kernel,
                            const Rational& lambda,
                            const Rational& a,
                            const Rational& b,
                            const Rational& x0,
                            const Rational& u0) -> Result<RationalPoly> {
    if (!kernel.is_valid()) {
        return make_error<RationalPoly>(MathError::domain_error);
    }
    // Integrated from x0 this is the equation of the second kind for u with the integrals of f and of the g_i.
    return (integral_from(f, x0) + RationalPoly::constant(u0)).and_then([&](const RationalPoly& free) -> Result<RationalPoly> {
        if (kernel.rank() == 0 || lambda.is_zero()) {
            return free;
        }
        return try_transform(kernel.g, [&](const RationalPoly& g) { return integral_from(g, x0); }).and_then([&](const Polys& g) {
            return moments_of(free, g, kernel.h, lambda, a, b).and_then([&](const Values& c) { return combined(free, lambda, c, g); });
        });
    });
}

}  // namespace nimblecas
