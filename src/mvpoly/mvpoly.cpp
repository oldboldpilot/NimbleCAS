// Implementation of nimblecas.mvpoly: exact division and the gcd.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mvpoly;

namespace nimblecas {

auto exact_divide(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
    if (b.is_zero()) {
        return make_error<MvPoly>(MathError::division_by_zero);
    }
    if (a.is_zero()) {
        return MvPoly::zero();
    }

    MvPoly rem = a;
    std::vector<MvTerm> quot_terms;
    const Monomial& lt_b = b.leading_monomial();
    const BigRational& lc_b = b.leading_coeff();
    auto inv_lc_b = lc_b.reciprocal();
    if (!inv_lc_b) {
        return make_error<MvPoly>(inv_lc_b.error());
    }

    // Every step removes the leading term, but the steps and the remainder can both be huge.
    std::size_t work = 0;
    while (!rem.is_zero()) {
        work += rem.terms().size() + b.terms().size() + 16;
        if (work > kMaxMvDivisionWork) {
            return make_error<MvPoly>(MathError::not_implemented);
        }
        const Monomial& lt_r = rem.leading_monomial();
        auto qm = lt_r.divide_exact(lt_b);
        if (!qm) {
            return make_error<MvPoly>(MathError::domain_error);
        }
        const BigRational qc = rem.leading_coeff().multiply(*inv_lc_b);
        MvPoly sub_poly = MvPoly::from_terms({MvTerm{*qm, qc}});
        quot_terms.push_back(MvTerm{std::move(*qm), qc});
        rem = rem - (sub_poly * b);
    }

    return MvPoly::from_terms(std::move(quot_terms));
}

namespace {

// At least the bits of the largest numerator plus denominator, from the decimal length.
[[nodiscard]] auto coefficient_bits(const MvPoly& p) -> std::size_t {
    std::size_t most = 0;
    for (const MvTerm& t : p.terms()) {
        const std::size_t digits = t.coeff.numerator().to_string().size() +
                                   t.coeff.denominator().to_string().size();
        most = std::max(most, digits * 10 / 3);
    }
    return most;
}

// One product, taking its pairs of terms out of `left`.
[[nodiscard]] auto product_within(const MvPoly& a, const MvPoly& b, std::size_t& left)
    -> Result<MvPoly> {
    const std::size_t terms = a.terms().size();
    if (terms != 0 && b.terms().size() > left / terms) {
        return make_error<MvPoly>(MathError::not_implemented);
    }
    if (coefficient_bits(a) > kMaxMvCoefficientBits ||
        coefficient_bits(b) > kMaxMvCoefficientBits) {
        return make_error<MvPoly>(MathError::not_implemented);
    }
    left -= terms * b.terms().size();
    return a * b;
}

}  // namespace

auto checked_multiply(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
    std::size_t left = kMaxMvProductWork;
    return product_within(a, b, left);
}

auto checked_pow(const MvPoly& base, std::size_t n) -> Result<MvPoly> {
    std::size_t left = kMaxMvProductWork;
    MvPoly result = MvPoly::one();
    MvPoly square = base;
    while (n > 0) {
        if ((n & 1U) != 0U) {
            auto next = product_within(result, square, left);
            if (!next) {
                return next;
            }
            result = *std::move(next);
        }
        n >>= 1U;
        if (n > 0) {
            auto next = product_within(square, square, left);
            if (!next) {
                return next;
            }
            square = *std::move(next);
        }
    }
    return result;
}

auto divides(const MvPoly& a, const MvPoly& b) -> bool {
    return exact_divide(a, b).has_value();
}

namespace {


[[nodiscard]] auto make_int_primitive(const MvPoly& p) -> MvPoly {
    if (p.is_zero()) return MvPoly::zero();
    BigInt lcm_den = BigInt::from_u64(1);
    for (const auto& t : p.terms()) {
        const BigInt& d = t.coeff.denominator();
        const BigInt g_den = BigInt::gcd(lcm_den, d);
        if (auto q = lcm_den.divide(g_den)) {
            lcm_den = q->multiply(d);
        }
    }
    std::vector<BigInt> int_coeffs;
    int_coeffs.reserve(p.terms().size());
    BigInt g = BigInt::from_u64(0);
    for (const auto& t : p.terms()) {
        auto q = t.coeff.multiply(BigRational::from_bigint(lcm_den)).numerator();
        g = BigInt::gcd(g, q.abs());
        int_coeffs.push_back(std::move(q));
    }
    if (g.is_zero()) return MvPoly::zero();
    std::vector<MvTerm> out;
    out.reserve(p.terms().size());
    for (std::size_t i = 0; i < p.terms().size(); ++i) {
        auto div = int_coeffs[i].divmod(g);
        if (!div) return p;
        out.push_back(MvTerm{p.terms()[i].mon, BigRational::from_bigint(div->first)});
    }
    auto res = MvPoly::from_terms(std::move(out));
    if (!res.is_zero() && res.leading_coeff().sign() < 0) {
        res = -res;
    }
    return res;
}

// Split polynomial as univariate in `var`: coeffs[d] is in Z[vars \ {var}].
[[nodiscard]] auto coeffs_in_var(const MvPoly& p, std::string_view var) -> std::vector<MvPoly> {
    const std::size_t deg = p.degree_in(var);
    std::vector<std::vector<MvTerm>> buckets(deg + 1);
    for (const auto& t : p.terms()) {
        const std::size_t d = t.mon.degree_in(var);
        buckets[d].push_back(MvTerm{t.mon.without_var(var), t.coeff});
    }
    std::vector<MvPoly> out(deg + 1);
    for (std::size_t i = 0; i <= deg; ++i) {
        out[i] = MvPoly::from_terms(std::move(buckets[i]));
    }
    return out;
}

[[nodiscard]] auto mvgcd_impl(const MvPoly& a_in, const MvPoly& b_in, std::size_t& work) -> Result<MvPoly>;

[[nodiscard]] auto content_in_var(const MvPoly& p, std::string_view var, std::size_t& work)
    -> Result<MvPoly> {
    auto cs = coeffs_in_var(p, var);
    MvPoly c = MvPoly::zero();
    for (const auto& ci : cs) {
        if (ci.is_zero()) continue;
        if (c.is_zero()) {
            c = make_int_primitive(ci);
        } else {
            auto g = mvgcd_impl(c, ci, work);
            if (!g) return make_error<MvPoly>(g.error());
            c = *g;
        }
        if (c.is_constant()) {
            return MvPoly::one();
        }
    }
    return c.is_zero() ? MvPoly::one() : c;
}

[[nodiscard]] auto pseudo_rem_var(const MvPoly& a, const MvPoly& b, std::string_view var,
                                  std::size_t& work) -> Result<MvPoly> {
    if (a.is_zero() || b.is_zero()) return MvPoly::zero();
    const std::size_t db = b.degree_in(var);
    auto b_cs = coeffs_in_var(b, var);
    const MvPoly& lcb = b_cs[db];

    MvPoly r = a;
    while (!r.is_zero() && r.degree_in(var) >= db) {
        const std::size_t dr = r.degree_in(var);
        auto r_cs = coeffs_in_var(r, var);
        const MvPoly& lcr = r_cs[dr];
        const std::size_t shift = dr - db;
        MvPoly term = lcr * MvPoly::variable(std::string(var), shift);
        work += r.terms().size() * lcb.terms().size() + term.terms().size() * b.terms().size() + 16;
        if (work > kMaxMvGcdWork) {
            return make_error<MvPoly>(MathError::not_implemented);
        }
        r = (r * lcb) - (term * b);
    }
    return r;
}

[[nodiscard]] auto mvgcd_impl(const MvPoly& a_in, const MvPoly& b_in, std::size_t& work)
    -> Result<MvPoly> {
    if (a_in.is_zero() && b_in.is_zero()) return MvPoly::zero();
    if (a_in.is_zero()) return make_int_primitive(b_in);
    if (b_in.is_zero()) return make_int_primitive(a_in);

    MvPoly a = make_int_primitive(a_in);
    MvPoly b = make_int_primitive(b_in);

    auto vars_a = a.variables();
    auto vars_b = b.variables();
    if (vars_a.empty() || vars_b.empty()) {
        return MvPoly::one();
    }

    // Pick a shared variable if one exists; otherwise GCD of coprime variable sets is 1.
    std::string pivot;
    for (const auto& va : vars_a) {
        if (std::ranges::binary_search(vars_b, va)) {
            pivot = va;
            break;
        }
    }
    if (pivot.empty()) {
        return MvPoly::one();
    }

    auto ca = content_in_var(a, pivot, work);
    auto cb = content_in_var(b, pivot, work);
    if (!ca || !cb) return make_error<MvPoly>(!ca ? ca.error() : cb.error());

    auto common_c = mvgcd_impl(*ca, *cb, work);
    if (!common_c) return make_error<MvPoly>(common_c.error());

    auto ppa = exact_divide(a, *ca);
    auto ppb = exact_divide(b, *cb);
    if (!ppa || !ppb) return make_error<MvPoly>(!ppa ? ppa.error() : ppb.error());

    MvPoly u = make_int_primitive(*ppa);
    MvPoly v = make_int_primitive(*ppb);
    if (u.degree_in(pivot) < v.degree_in(pivot)) {
        std::swap(u, v);
    }

    while (!v.is_zero()) {
        if (v.degree_in(pivot) == 0) {
            u = MvPoly::one();
            break;
        }
        auto remainder = pseudo_rem_var(u, v, pivot, work);
        if (!remainder) return remainder;
        const MvPoly& r = *remainder;
        if (r.is_zero()) {
            u = v;
            break;
        }
        auto cr = content_in_var(r, pivot, work);
        if (!cr) return make_error<MvPoly>(cr.error());
        auto ppr = exact_divide(r, *cr);
        if (!ppr) return make_error<MvPoly>(ppr.error());
        u = std::move(v);
        v = make_int_primitive(*ppr);
    }

    return make_int_primitive((*common_c) * u);
}

}  // namespace

auto mvgcd(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
    if (a.is_zero() && b.is_zero()) return MvPoly::zero();
    if (a.is_zero()) return b.monic();
    if (b.is_zero()) return a.monic();

    if (a.total_degree() > kMaxMvGcdDegree || b.total_degree() > kMaxMvGcdDegree) {
        return make_error<MvPoly>(MathError::not_implemented);
    }

    std::size_t work = 0;
    auto g = mvgcd_impl(a, b, work);
    if (!g) return make_error<MvPoly>(g.error());
    MvPoly monic_g = g->monic();
    if (!divides(a, monic_g) || !divides(b, monic_g)) {
        return make_error<MvPoly>(MathError::domain_error);
    }
    return monic_g;
}

}  // namespace nimblecas
