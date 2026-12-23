// Implementation of nimblecas.recurrence.
// @author Olumuyiwa Oluwasanmi

module nimblecas.recurrence;

import nimblecas.bigmatrix;
import nimblecas.bigratpoly;
import nimblecas.bigrational;

namespace nimblecas {

auto characteristic_polynomial(std::span<const Rational> coeffs) -> Result<RationalPoly> {
    if (coeffs.empty()) {
        return make_error<RationalPoly>(MathError::domain_error);  // no recurrence
    }
    const std::size_t k = coeffs.size();
    // Build x^k - c_0 x^{k-1} - ... - c_{k-1} low-order first: the x^k term is monic (1),
    // and the coefficient of x^(k-1-i) is -c_i, i.e. coeff[k-1-i] = -coeffs[i].
    std::vector<Rational> out(k + 1);
    out[k] = Rational::from_int(1);
    for (std::size_t i = 0; i < k; ++i) {
        auto neg = coeffs[i].negate();
        if (!neg) {
            return make_error<RationalPoly>(neg.error());
        }
        out[k - 1 - i] = *neg;
    }
    return RationalPoly::from_coeffs(std::move(out));
}

auto characteristic_roots(std::span<const Rational> coeffs)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>> {
    using Roots = std::vector<std::pair<Rational, std::int64_t>>;
    auto poly = characteristic_polynomial(coeffs);
    if (!poly) {
        return make_error<Roots>(poly.error());
    }
    return rational_roots(*poly);  // rational roots with multiplicities; monic, non-zero
}

auto all_roots_rational(std::span<const Rational> coeffs) -> Result<bool> {
    auto roots = characteristic_roots(coeffs);
    if (!roots) {
        return make_error<bool>(roots.error());
    }
    // The characteristic polynomial has degree k == coeffs.size(); it splits over Q iff
    // the rational-root multiplicities account for all k of its roots.
    std::int64_t total = 0;
    for (const auto& [root, mult] : *roots) {
        total += mult;  // each mult >= 1, at most k roots, so the sum cannot overflow int64
    }
    return total == static_cast<std::int64_t>(coeffs.size());
}

namespace {

[[nodiscard]] auto widen(const Rational& r) -> BigRational {
    return BigRationalPoly::from_ratpoly(RationalPoly::constant(r)).coefficient(0);
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return BigRationalPoly::constant(v).to_ratpoly().transform(
        [](const RationalPoly& c) { return c.coefficient(0); });
}

// A rational as a canonical constant Expr: an integer collapses to an integer leaf,
// otherwise a reduced fraction. Rational is already canonical (den > 0, never INT64_MIN),
// so Expr::rational cannot fail here, but its Result is threaded through regardless.
[[nodiscard]] auto rational_to_expr(const Rational& r) -> Result<Expr> {
    if (r.is_integer()) {
        return Expr::integer(r.numerator());
    }
    return Expr::rational(r.numerator(), r.denominator());
}

// One basis solution of the general closed form: the term n^j * r^n. The flat list of
// these (roots in characteristic_roots order, j ascending within each root) fixes both
// the column order of the linear system and the order the solved constants are consumed.
struct Basis {
    Rational root;
    std::int64_t power;  // the j in n^j
};

}  // namespace

auto closed_form(std::span<const Rational> coeffs, std::span<const Rational> initial)
    -> Result<Expr> {
    if (coeffs.empty()) {
        return make_error<Expr>(MathError::domain_error);  // no recurrence
    }
    if (initial.size() != coeffs.size()) {
        return make_error<Expr>(MathError::domain_error);  // need exactly k initial values
    }
    const std::size_t k = coeffs.size();

    if (k > kMaxClosedFormOrder) {
        return make_error<Expr>(MathError::not_implemented);
    }

    // Only the split-over-Q case has a rational closed form; otherwise be honest.
    auto splits = all_roots_rational(coeffs);
    if (!splits) {
        return make_error<Expr>(splits.error());
    }
    if (!*splits) {
        return make_error<Expr>(MathError::not_implemented);
    }
    auto roots_res = characteristic_roots(coeffs);
    if (!roots_res) {
        return make_error<Expr>(roots_res.error());
    }
    const auto& roots = *roots_res;

    // Flat basis list n^j * r^n; its length equals k because the polynomial splits.
    std::vector<Basis> basis;
    basis.reserve(k);
    for (const auto& [root, mult] : roots) {
        for (std::int64_t j = 0; j < mult; ++j) {
            basis.push_back(Basis{.root = root, .power = j});
        }
    }

    // Confluent-Vandermonde system M c = b: row n (n = 0..k-1) is a(n) = a_n, i.e.
    // sum_col c_col * (n^{basis[col].power} * basis[col].root^n) = initial[n]. The powers
    // outgrow 64 bits long before the constants do, so it is solved in big rationals.
    std::vector<std::vector<BigRational>> m_rows(k);
    std::vector<std::vector<BigRational>> b_rows;
    std::vector<BigRational> root_powers(k, BigRational::from_int(1));
    std::int64_t n = 0;
    for (std::vector<BigRational>& row : m_rows) {
        auto root_power = root_powers.begin();
        for (const Basis& term : basis) {
            auto n_power = BigRational::from_int(n).pow(term.power);
            if (!n_power) {
                return make_error<Expr>(n_power.error());
            }
            row.push_back(n_power->multiply(*root_power));
            *root_power = root_power->multiply(widen(term.root));
            ++root_power;
        }
        ++n;
    }
    for (const Rational& value : initial) {
        b_rows.push_back({widen(value)});
    }

    auto m = BigMatrix::from_rows(std::move(m_rows));
    if (!m) {
        return make_error<Expr>(m.error());
    }
    auto b = BigMatrix::from_rows(std::move(b_rows));
    if (!b) {
        return make_error<Expr>(b.error());
    }
    auto sol = m->solve(*b);  // domain_error if singular (a repeated zero root)
    if (!sol) {
        return make_error<Expr>(sol.error());
    }

    // Assemble a(n) = sum over roots of (poly in n) * r^n from the solved constants,
    // consuming them in the same (root, j-ascending) order as the basis was built.
    const Expr n_sym = Expr::symbol("n");
    std::vector<Expr> outer_terms;
    outer_terms.reserve(roots.size());
    std::size_t idx = 0;
    for (const auto& [root, mult] : roots) {
        std::vector<Expr> poly_terms;
        poly_terms.reserve(static_cast<std::size_t>(mult));
        for (std::int64_t j = 0; j < mult; ++j) {
            auto constant = narrow(sol->at(idx, 0));
            if (!constant) {
                return make_error<Expr>(constant.error());
            }
            auto c_expr = rational_to_expr(*constant);
            if (!c_expr) {
                return make_error<Expr>(c_expr.error());
            }
            ++idx;
            if (j == 0) {
                poly_terms.push_back(*c_expr);  // constant term c_{i,0}
            } else {
                // c_{i,j} * n^j
                poly_terms.push_back(
                    Expr::product({*c_expr, Expr::power(n_sym, Expr::integer(j))}));
            }
        }
        Expr poly_part = poly_terms.size() == 1 ? poly_terms.front()
                                                : Expr::sum(std::move(poly_terms));
        auto r_expr = rational_to_expr(root);
        if (!r_expr) {
            return make_error<Expr>(r_expr.error());
        }
        const Expr base_pow = Expr::power(*r_expr, n_sym);  // r^n
        outer_terms.push_back(Expr::product({std::move(poly_part), base_pow}));
    }
    return outer_terms.size() == 1 ? outer_terms.front() : Expr::sum(std::move(outer_terms));
}

auto generating_function(std::span<const Rational> coeffs, std::span<const Rational> initial)
    -> Result<GeneratingFunction> {
    if (coeffs.empty()) {
        return make_error<GeneratingFunction>(MathError::domain_error);  // no recurrence
    }
    if (initial.size() != coeffs.size()) {
        return make_error<GeneratingFunction>(MathError::domain_error);
    }
    const std::size_t k = coeffs.size();

    // Denominator Q(x) = 1 - c_0 x - c_1 x^2 - ... - c_{k-1} x^k (low-order first):
    // q[0] = 1 and q[j] = -c_{j-1} for j = 1..k.
    std::vector<Rational> q(k + 1);
    q[0] = Rational::from_int(1);
    for (std::size_t j = 1; j <= k; ++j) {
        auto neg = coeffs[j - 1].negate();
        if (!neg) {
            return make_error<GeneratingFunction>(neg.error());
        }
        q[j] = *neg;
    }

    // Numerator P(x) = sum_{m=0}^{k-1} p_m x^m with p_m = a_m - sum_{j=1}^{m} c_{j-1} a_{m-j}
    // (the convolution G*Q truncated below degree k, where the recurrence has not yet
    // taken over). Every a index used here is an initial condition (m - j < m <= k-1).
    std::vector<Rational> p;
    for (std::size_t m = 0; m < k; ++m) {
        BigRational acc = widen(initial[m]);  // a_m
        auto earlier = initial.first(m) | std::views::reverse;  // a_{m-1}, ..., a_0
        for (const auto& [c, a] : std::views::zip(coeffs.first(m), earlier)) {
            acc = acc.subtract(widen(c).multiply(widen(a)));
        }
        auto value = narrow(acc);
        if (!value) {
            return make_error<GeneratingFunction>(value.error());
        }
        p.push_back(*value);
    }

    return GeneratingFunction{.numerator = RationalPoly::from_coeffs(std::move(p)),
                              .denominator = RationalPoly::from_coeffs(std::move(q))};
}

}  // namespace nimblecas
