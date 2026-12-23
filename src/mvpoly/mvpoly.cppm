// NimbleCAS exact sparse multivariate polynomials over Q[x_1, ..., x_n] and
// exact multivariate GCD via recursive Primitive PRS.
// @author Olumuyiwa Oluwasanmi
//
// HONESTY: Every operation is exact over Q[x_1, ..., x_n] backed by BigRational.
// Nothing truncates or rounds. Division returns MathError::division_by_zero on
// zero divisor and MathError::domain_error when the divisor does not divide evenly.

export module nimblecas.mvpoly;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas {

// Canonical sparse monomial: sorted (var, exp) pairs with exp > 0.
struct Monomial {
    std::vector<std::pair<std::string, std::size_t>> powers;

    [[nodiscard]] auto is_one() const noexcept -> bool { return powers.empty(); }

    [[nodiscard]] auto total_degree() const noexcept -> std::size_t {
        std::size_t d = 0;
        for (const auto& [_, e] : powers) d += e;
        return d;
    }

    [[nodiscard]] auto degree_in(std::string_view var) const noexcept -> std::size_t {
        for (const auto& [v, e] : powers) {
            if (v == var) return e;
        }
        return 0;
    }

    [[nodiscard]] auto multiply(const Monomial& other) const -> Monomial {
        Monomial res;
        std::size_t i = 0, j = 0;
        while (i < powers.size() && j < other.powers.size()) {
            if (powers[i].first < other.powers[j].first) {
                res.powers.push_back(powers[i++]);
            } else if (other.powers[j].first < powers[i].first) {
                res.powers.push_back(other.powers[j++]);
            } else {
                res.powers.emplace_back(powers[i].first, powers[i].second + other.powers[j].second);
                ++i;
                ++j;
            }
        }
        while (i < powers.size()) res.powers.push_back(powers[i++]);
        while (j < other.powers.size()) res.powers.push_back(other.powers[j++]);
        return res;
    }

    [[nodiscard]] auto divisible_by(const Monomial& other) const noexcept -> bool {
        for (const auto& [v, e] : other.powers) {
            if (degree_in(v) < e) return false;
        }
        return true;
    }

    [[nodiscard]] auto divide_exact(const Monomial& other) const -> std::optional<Monomial> {
        if (!divisible_by(other)) return std::nullopt;
        Monomial res;
        for (const auto& [v, e] : powers) {
            const std::size_t oe = other.degree_in(v);
            if (e > oe) {
                res.powers.emplace_back(v, e - oe);
            }
        }
        return res;
    }

    [[nodiscard]] auto without_var(std::string_view var) const -> Monomial {
        Monomial res;
        for (const auto& [v, e] : powers) {
            if (v != var) res.powers.emplace_back(v, e);
        }
        return res;
    }

    auto operator==(const Monomial& other) const -> bool = default;

    // Graded reverse lexicographic (grevlex) descending order: larger total degree first,
    // ties broken by smallest exponent in the last differing variable.
    [[nodiscard]] static auto grevlex_greater(const Monomial& a, const Monomial& b) -> bool {
        const std::size_t da = a.total_degree();
        const std::size_t db = b.total_degree();
        if (da != db) return da > db;

        // Collect union of variables in reverse alphabetical order.
        std::vector<std::string_view> vars;
        vars.reserve(a.powers.size() + b.powers.size());
        for (const auto& [v, _] : a.powers) vars.push_back(v);
        for (const auto& [v, _] : b.powers) vars.push_back(v);
        std::ranges::sort(vars);
        const auto [ufirst, ulast] = std::ranges::unique(vars);
        vars.erase(ufirst, ulast);

        for (auto it = vars.rbegin(); it != vars.rend(); ++it) {
            const std::size_t ea = a.degree_in(*it);
            const std::size_t eb = b.degree_in(*it);
            if (ea != eb) return ea < eb;
        }
        return false;
    }
};

struct MvTerm {
    Monomial mon;
    BigRational coeff;
};

class MvPoly {
public:
    MvPoly() = default;

    [[nodiscard]] static auto zero() -> MvPoly { return MvPoly{}; }

    [[nodiscard]] static auto one() -> MvPoly {
        return constant(BigRational::from_int(1));
    }

    [[nodiscard]] static auto constant(BigRational c) -> MvPoly {
        MvPoly p;
        if (!c.is_zero()) {
            p.terms_.push_back(MvTerm{Monomial{}, std::move(c)});
        }
        return p;
    }

    [[nodiscard]] static auto variable(std::string name, std::size_t exp = 1) -> MvPoly {
        if (exp == 0) return one();
        MvPoly p;
        Monomial m;
        m.powers.emplace_back(std::move(name), exp);
        p.terms_.push_back(MvTerm{std::move(m), BigRational::from_int(1)});
        return p;
    }

    [[nodiscard]] static auto from_terms(std::vector<MvTerm> terms) -> MvPoly {
        MvPoly p;
        p.terms_ = std::move(terms);
        p.normalise();
        return p;
    }

    [[nodiscard]] auto is_zero() const noexcept -> bool { return terms_.empty(); }

    [[nodiscard]] auto is_constant() const noexcept -> bool {
        return terms_.empty() || (terms_.size() == 1 && terms_[0].mon.is_one());
    }

    [[nodiscard]] auto constant_value() const -> BigRational {
        if (terms_.empty()) return BigRational{};
        for (const auto& t : terms_) {
            if (t.mon.is_one()) return t.coeff;
        }
        return BigRational{};
    }

    [[nodiscard]] auto terms() const noexcept -> const std::vector<MvTerm>& { return terms_; }

    [[nodiscard]] auto variables() const -> std::vector<std::string> {
        std::vector<std::string> vars;
        for (const auto& t : terms_) {
            for (const auto& [v, _] : t.mon.powers) {
                vars.push_back(v);
            }
        }
        std::ranges::sort(vars);
        const auto [f, l] = std::ranges::unique(vars);
        vars.erase(f, l);
        return vars;
    }

    [[nodiscard]] auto total_degree() const noexcept -> std::size_t {
        std::size_t d = 0;
        for (const auto& t : terms_) {
            d = std::max(d, t.mon.total_degree());
        }
        return d;
    }

    [[nodiscard]] auto degree_in(std::string_view var) const noexcept -> std::size_t {
        std::size_t d = 0;
        for (const auto& t : terms_) {
            d = std::max(d, t.mon.degree_in(var));
        }
        return d;
    }

    [[nodiscard]] auto leading_coeff() const -> BigRational {
        return terms_.empty() ? BigRational{} : terms_.front().coeff;
    }

    [[nodiscard]] auto leading_monomial() const -> Monomial {
        return terms_.empty() ? Monomial{} : terms_.front().mon;
    }

    [[nodiscard]] auto operator-() const -> MvPoly {
        MvPoly out = *this;
        for (auto& t : out.terms_) t.coeff = t.coeff.negate();
        return out;
    }

    [[nodiscard]] auto operator+(const MvPoly& rhs) const -> MvPoly {
        std::vector<MvTerm> combined;
        combined.reserve(terms_.size() + rhs.terms_.size());
        combined.insert(combined.end(), terms_.begin(), terms_.end());
        combined.insert(combined.end(), rhs.terms_.begin(), rhs.terms_.end());
        return from_terms(std::move(combined));
    }

    [[nodiscard]] auto operator-(const MvPoly& rhs) const -> MvPoly {
        return *this + (-rhs);
    }

    [[nodiscard]] auto operator*(const MvPoly& rhs) const -> MvPoly {
        if (is_zero() || rhs.is_zero()) return zero();
        std::vector<MvTerm> prod;
        prod.reserve(terms_.size() * rhs.terms_.size());
        for (const auto& a : terms_) {
            for (const auto& b : rhs.terms_) {
                prod.push_back(MvTerm{a.mon.multiply(b.mon), a.coeff.multiply(b.coeff)});
            }
        }
        return from_terms(std::move(prod));
    }

    [[nodiscard]] auto scalar_mul(const BigRational& s) const -> MvPoly {
        if (s.is_zero() || is_zero()) return zero();
        MvPoly out = *this;
        for (auto& t : out.terms_) t.coeff = t.coeff.multiply(s);
        out.normalise();
        return out;
    }

    [[nodiscard]] auto pow(std::size_t n) const -> MvPoly {
        MvPoly res = one();
        MvPoly base = *this;
        while (n > 0) {
            if (n & 1U) res = res * base;
            n >>= 1U;
            if (n > 0) base = base * base;
        }
        return res;
    }

    [[nodiscard]] auto monic() const -> MvPoly {
        if (is_zero()) return zero();
        auto lc = terms_.front().coeff;
        auto inv = lc.reciprocal();
        if (!inv) return *this;
        return scalar_mul(*inv);
    }

    [[nodiscard]] auto evaluate(const std::unordered_map<std::string, BigRational>& env) const
        -> Result<BigRational> {
        BigRational sum;
        for (const auto& t : terms_) {
            BigRational term_val = t.coeff;
            for (const auto& [v, e] : t.mon.powers) {
                auto it = env.find(v);
                if (it == env.end()) {
                    return make_error<BigRational>(MathError::domain_error);
                }
                auto p = it->second.pow(static_cast<std::int64_t>(e));
                if (!p) return make_error<BigRational>(p.error());
                term_val = term_val.multiply(*p);
            }
            sum = sum.add(term_val);
        }
        return sum;
    }

    [[nodiscard]] auto partial_derivative(std::string_view var) const -> MvPoly {
        std::vector<MvTerm> out;
        for (const auto& t : terms_) {
            const std::size_t e = t.mon.degree_in(var);
            if (e == 0) continue;
            Monomial m = t.mon.without_var(var);
            if (e > 1) {
                m.powers.emplace_back(std::string(var), e - 1);
                std::ranges::sort(m.powers,
                    [](const auto& a, const auto& b) { return a.first < b.first; });
            }
            out.push_back(MvTerm{
                std::move(m),
                t.coeff.multiply(BigRational::from_int(static_cast<std::int64_t>(e)))});
        }
        return from_terms(std::move(out));
    }

    auto operator==(const MvPoly& other) const -> bool {
        if (terms_.size() != other.terms_.size()) return false;
        for (std::size_t i = 0; i < terms_.size(); ++i) {
            if (terms_[i].mon != other.terms_[i].mon ||
                terms_[i].coeff != other.terms_[i].coeff) {
                return false;
            }
        }
        return true;
    }

private:
    auto normalise() -> void {
        if (terms_.empty()) return;
        std::ranges::sort(terms_, [](const MvTerm& a, const MvTerm& b) {
            return Monomial::grevlex_greater(a.mon, b.mon);
        });
        std::vector<MvTerm> merged;
        merged.reserve(terms_.size());
        for (auto& t : terms_) {
            if (t.coeff.is_zero()) continue;
            if (!merged.empty() && merged.back().mon == t.mon) {
                merged.back().coeff = merged.back().coeff.add(t.coeff);
                if (merged.back().coeff.is_zero()) merged.pop_back();
            } else {
                merged.push_back(std::move(t));
            }
        }
        terms_ = std::move(merged);
    }

    std::vector<MvTerm> terms_;
};

// Exact division in Q[x_1, ..., x_n]: returns q such that a == b * q,
// or division_by_zero if b == 0, or domain_error if b does not divide a evenly.
[[nodiscard]] auto exact_divide(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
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

    // Bounded by term/degree reduction; guard against non-terminating bad input.
    const std::size_t max_steps = (a.total_degree() + 1) * (a.terms().size() + 8) * 16 + 64;
    for (std::size_t step = 0; step < max_steps && !rem.is_zero(); ++step) {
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

    if (!rem.is_zero()) {
        return make_error<MvPoly>(MathError::domain_error);
    }
    return MvPoly::from_terms(std::move(quot_terms));
}

[[nodiscard]] auto divides(const MvPoly& a, const MvPoly& b) -> bool {
    return exact_divide(a, b).has_value();
}

namespace detail {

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

[[nodiscard]] auto mvgcd_impl(const MvPoly& a_in, const MvPoly& b_in) -> Result<MvPoly>;

[[nodiscard]] auto content_in_var(const MvPoly& p, std::string_view var) -> Result<MvPoly> {
    auto cs = coeffs_in_var(p, var);
    MvPoly c = MvPoly::zero();
    for (const auto& ci : cs) {
        if (ci.is_zero()) continue;
        if (c.is_zero()) {
            c = make_int_primitive(ci);
        } else {
            auto g = mvgcd_impl(c, ci);
            if (!g) return make_error<MvPoly>(g.error());
            c = *g;
        }
        if (c.is_constant()) {
            return MvPoly::one();
        }
    }
    return c.is_zero() ? MvPoly::one() : c;
}

[[nodiscard]] auto pseudo_rem_var(const MvPoly& a, const MvPoly& b, std::string_view var)
    -> MvPoly {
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
        r = (r * lcb) - (term * b);
    }
    return r;
}

[[nodiscard]] auto mvgcd_impl(const MvPoly& a_in, const MvPoly& b_in) -> Result<MvPoly> {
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

    auto ca = content_in_var(a, pivot);
    auto cb = content_in_var(b, pivot);
    if (!ca || !cb) return make_error<MvPoly>(MathError::domain_error);

    auto common_c = mvgcd_impl(*ca, *cb);
    if (!common_c) return make_error<MvPoly>(common_c.error());

    auto ppa = exact_divide(a, *ca);
    auto ppb = exact_divide(b, *cb);
    if (!ppa || !ppb) return make_error<MvPoly>(MathError::domain_error);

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
        MvPoly r = pseudo_rem_var(u, v, pivot);
        if (r.is_zero()) {
            u = v;
            break;
        }
        auto cr = content_in_var(r, pivot);
        if (!cr) return make_error<MvPoly>(cr.error());
        auto ppr = exact_divide(r, *cr);
        if (!ppr) return make_error<MvPoly>(ppr.error());
        u = std::move(v);
        v = make_int_primitive(*ppr);
    }

    return make_int_primitive((*common_c) * u);
}

}  // namespace detail

// Exact monic GCD of two multivariate polynomials in Q[x_1, ..., x_n].
// Verified by exact division of both inputs.
[[nodiscard]] auto mvgcd(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
    if (a.is_zero() && b.is_zero()) return MvPoly::zero();
    if (a.is_zero()) return b.monic();
    if (b.is_zero()) return a.monic();

    auto g = detail::mvgcd_impl(a, b);
    if (!g) return make_error<MvPoly>(g.error());
    MvPoly monic_g = g->monic();
    if (!divides(a, monic_g) || !divides(b, monic_g)) {
        return make_error<MvPoly>(MathError::domain_error);
    }
    return monic_g;
}

}  // namespace nimblecas
