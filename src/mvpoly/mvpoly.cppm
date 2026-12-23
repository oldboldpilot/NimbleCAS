// NimbleCAS exact sparse multivariate polynomials over Q[x_1, ..., x_n] and
// exact multivariate GCD via recursive Primitive PRS.
// @author Olumuyiwa Oluwasanmi
//
// HONESTY: Every operation is exact over Q[x_1, ..., x_n] backed by BigRational.
// Nothing truncates or rounds. Division returns MathError::division_by_zero on
// zero divisor and MathError::domain_error when the divisor does not divide evenly. The
// arithmetic operators and pow return polynomials, whose size grows with the inputs; the
// functions that return a Result have the limits declared with them.

export module nimblecas.mvpoly;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas {

// a + b, or the largest std::size_t when that does not fit. A degree that large is refused by
// every function with a limit; wrapping round would give a small and wrong one.
[[nodiscard]] constexpr auto add_saturating(std::size_t a, std::size_t b) noexcept
    -> std::size_t {
    return b > std::numeric_limits<std::size_t>::max() - a
               ? std::numeric_limits<std::size_t>::max()
               : a + b;
}

}  // namespace nimblecas

export namespace nimblecas {

// The largest exponent MvPoly::evaluate accepts.
inline constexpr std::size_t kMaxMvExponent = 100'000;

// The budget of checked_multiply and checked_pow: the pairs of terms multiplied, over the whole
// power, and the bits of a coefficient of a factor's numerator and denominator.
inline constexpr std::size_t kMaxMvProductWork = 100'000;
inline constexpr std::size_t kMaxMvCoefficientBits = 20'000;

// Canonical sparse monomial: sorted (var, exp) pairs with exp > 0.
struct Monomial {
    std::vector<std::pair<std::string, std::size_t>> powers;

    [[nodiscard]] auto is_one() const noexcept -> bool { return powers.empty(); }

    [[nodiscard]] auto total_degree() const noexcept -> std::size_t {
        std::size_t d = 0;
        for (const auto& [_, e] : powers) d = add_saturating(d, e);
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
                res.powers.emplace_back(powers[i].first,
                                        add_saturating(powers[i].second, other.powers[j].second));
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

    // + and - cost the sizes of their operands. * and pow have no budget and no way to report
    // a refusal: where the sizes or the exponent come from outside, use checked_multiply and
    // checked_pow.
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
                if (e > kMaxMvExponent) {
                    return make_error<BigRational>(MathError::not_implemented);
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
                t.coeff.multiply(BigRational::from_bigint(BigInt::from_u64(e)))});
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
    // Variables in order, each once, with a positive exponent.
    static auto canonicalise(Monomial& m) -> void {
        std::ranges::sort(m.powers, {}, [](const auto& power) { return power.first; });
        std::vector<std::pair<std::string, std::size_t>> out;
        for (auto& [name, e] : m.powers) {
            if (e == 0) continue;
            if (!out.empty() && out.back().first == name) {
                out.back().second = add_saturating(out.back().second, e);
            } else {
                out.emplace_back(std::move(name), e);
            }
        }
        m.powers = std::move(out);
    }

    auto normalise() -> void {
        if (terms_.empty()) return;
        for (MvTerm& t : terms_) canonicalise(t.mon);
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

// The limits of the functions that return a Result; past them they are not_implemented.
inline constexpr std::size_t kMaxMvGcdDegree = 128;        // total degree of each mvgcd input
inline constexpr std::size_t kMaxMvDivisionWork = 4'000'000;  // terms touched by a division
inline constexpr std::size_t kMaxMvGcdWork = 4'000'000;    // term products of one mvgcd

// a * b, or not_implemented past kMaxMvProductWork or kMaxMvCoefficientBits.
[[nodiscard]] auto checked_multiply(const MvPoly& a, const MvPoly& b) -> Result<MvPoly>;

// base^n by repeated squaring, under the same budget for the whole power.
[[nodiscard]] auto checked_pow(const MvPoly& base, std::size_t n) -> Result<MvPoly>;

// Exact division in Q[x_1, ..., x_n]: returns q such that a == b * q, or division_by_zero if
// b == 0, domain_error if b does not divide a evenly, or not_implemented when the division
// would exceed kMaxMvDivisionWork.
[[nodiscard]] auto exact_divide(const MvPoly& a, const MvPoly& b) -> Result<MvPoly>;

// Whether exact_divide(a, b) succeeds: false also when it is beyond the work limit.
[[nodiscard]] auto divides(const MvPoly& a, const MvPoly& b) -> bool;

// Exact monic GCD of two multivariate polynomials in Q[x_1, ..., x_n], verified by exact
// division of both inputs. A zero input gives the other one made monic. Inputs of total
// degree above kMaxMvGcdDegree, or a computation beyond kMaxMvGcdWork, are not_implemented.
[[nodiscard]] auto mvgcd(const MvPoly& a, const MvPoly& b) -> Result<MvPoly>;

}  // namespace nimblecas
