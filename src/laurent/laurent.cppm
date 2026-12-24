// NimbleCAS truncated Laurent series over Q (ROADMAP 7.4/7.5, extends powerseries).
// @author Olumuyiwa Oluwasanmi
//
// A Laurent series is an element of Q((x)): a *finite* principal part of negative-power
// terms plus a truncated Taylor tail. Where nimblecas.powerseries models Q[[x]]/(x^N)
// (coefficients c_0..c_{N-1} with an implicit O(x^N) tail), Laurent lifts the lower
// bound to an arbitrary integer valuation: it stores coefficients c_k for exponents k in
// [order_min, truncation_order), i.e. a leading (lowest) exponent order_min (which MAY be
// negative) and a dense vector of Rational coefficients, with everything of exponent
// >= truncation_order discarded behind an implicit O(x^{truncation_order}) tail.
//
// Honesty boundary (Rule 32), mirroring powerseries:
//   * The UPPER end is truncated: coefficients at exponents >= truncation_order() are
//     UNKNOWN. A result is only valid up to its tracked truncation order.
//   * The LOWER end is EXACT: the principal part is finite by definition, so every
//     coefficient at an exponent < order_min() is a genuine zero, not a truncation.
// Binary operations combine the two operands' tracked ranges honestly (Cauchy products
// shift the valuation and take the smaller relative precision), so the result's tracked
// order never over-claims. All arithmetic flows through the overflow-checked Rational
// operations and propagates their errors along the railway -- no raw int64 products that
// could silently wrap; an int64 numerator/denominator that would exceed range surfaces
// as MathError::overflow.

export module nimblecas.laurent;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.powerseries;

export namespace nimblecas {

// Truncated Laurent series over Q: coefficients c_k for k in
// [order_min(), truncation_order()), with an implicit O(x^{truncation_order()}) tail and
// a genuine zero below order_min().
class Laurent {
public:
    // --- Factories -------------------------------------------------------------
    // No factory builds more than 2^22 terms: a longer series is an overflow.
    // Build from an explicit coefficient list whose first entry is the coefficient of
    // x^{order_min}; coeffs[i] is the coefficient of x^{order_min + i}. The vector may
    // NOT be empty (a series must track at least one term) -> domain_error. Fails with
    // overflow if order_min + coeffs.size() would exceed the int64 exponent range. Note:
    // leading/trailing zeros are retained as written (they carry precision information);
    // is_equal compares this stored representation structurally.
    [[nodiscard]] static auto from_coeffs(std::int64_t order_min, std::vector<Rational> coeffs)
        -> Result<Laurent>;
    // The zero series tracked over [order_min, order_min + size). size == 0 -> domain_error.
    [[nodiscard]] static auto zero(std::int64_t order_min, std::size_t size) -> Result<Laurent>;
    // The constant series c + O(x^size) (order_min == 0). size == 0 -> domain_error.
    [[nodiscard]] static auto constant(const Rational& c, std::size_t size) -> Result<Laurent>;
    // The multiplicative identity 1 + O(x^size) (order_min == 0). size == 0 -> domain_error.
    [[nodiscard]] static auto one(std::size_t size) -> Result<Laurent>;
    // The single term c*x^exponent tracked over [order_min, order_min + size). Requires
    // order_min <= exponent < order_min + size (else domain_error: the term would fall
    // outside the tracked window and be silently lost). size == 0 -> domain_error.
    [[nodiscard]] static auto monomial(const Rational& c, std::int64_t exponent,
                                       std::int64_t order_min, std::size_t size)
        -> Result<Laurent>;
    // Lift a truncated power series c_0..c_{N-1} + O(x^N) into a Laurent series with
    // order_min == 0 and truncation_order == N.
    [[nodiscard]] static auto from_power_series(const PowerSeries& p) -> Result<Laurent>;

    // Laurent-expand the rational function num/den about `point`, in powers of
    // (x - point), keeping `order` coefficients of relative precision. The valuation is
    // discovered exactly: when `point` is a pole of num/den the result carries a genuine
    // negative principal part. The returned series has order_min == v (the valuation, the
    // order of the pole negated) and truncation_order == v + order, i.e. exactly `order`
    // tracked coefficients c_v..c_{v+order-1}. den must not be the zero polynomial
    // (division_by_zero); order == 0 -> domain_error. If num vanishes identically the
    // result is the zero series 0 + O(x^order) at order_min 0.
    [[nodiscard]] static auto from_rational_function(const RationalPoly& num,
                                                     const RationalPoly& den,
                                                     const Rational& point, std::size_t order)
        -> Result<Laurent>;

    // --- Accessors -------------------------------------------------------------
    // Lowest tracked exponent (the coefficient of x^{order_min()} is coefficients()[0]).
    // May be negative. Exponents strictly below this are genuine zeros.
    [[nodiscard]] auto order_min() const noexcept -> std::int64_t { return order_min_; }
    // The exponent of the O() tail: coefficients at exponents >= this are UNKNOWN
    // (truncated). Equals order_min() + size().
    [[nodiscard]] auto truncation_order() const noexcept -> std::int64_t {
        return order_min_ + static_cast<std::int64_t>(coeffs_.size());
    }
    // Number of tracked coefficients (the relative precision).
    [[nodiscard]] auto size() const noexcept -> std::size_t { return coeffs_.size(); }
    // Coefficient of x^k. Returns 0 for k < order_min() (a genuine zero). Also returns 0
    // for k >= truncation_order(), but there the 0 is the *truncation*, not a known value
    // -- query truncation_order() to tell the two apart (mirrors PowerSeries::coefficient).
    [[nodiscard]] auto coefficient(std::int64_t k) const -> Rational;
    // Read-only view of the tracked coefficients (index i is the coefficient of
    // x^{order_min() + i}).
    [[nodiscard]] auto coefficients() const noexcept -> std::span<const Rational> {
        return coeffs_;
    }
    // Human-readable form, e.g. "x^-1 + 1 + x + O(x^3)".
    [[nodiscard]] auto to_string(std::string_view var = "x") const -> std::string;
    // Structural equality: same order_min and identical coefficient vector.
    [[nodiscard]] auto is_equal(const Laurent& o) const -> bool;

    // --- Structure -------------------------------------------------------------
    // Exponent of the first nonzero tracked coefficient. domain_error when the tracked
    // part is entirely zero (the valuation cannot be determined -- it is >= truncation
    // order, or the series is the zero series).
    [[nodiscard]] auto valuation() const -> Result<std::int64_t>;
    // The finite principal part: the terms of exponent < 0 (returned as a Laurent whose
    // truncation order is min(0, truncation_order())). The zero series 0 + O(x) when there
    // are no negative-power terms.
    [[nodiscard]] auto principal_part() const -> Result<Laurent>;
    // The regular (Taylor) part: the terms of exponent >= 0, carrying the original
    // O(x^{truncation_order()}) tail. The zero series 0 + O(x) when nothing of exponent
    // >= 0 is tracked.
    [[nodiscard]] auto regular_part() const -> Result<Laurent>;
    // The residue: the coefficient c_{-1}. A genuine 0 when order_min() > -1. domain_error
    // when x^{-1} lies at or beyond the truncation order (its value is unknown).
    [[nodiscard]] auto residue() const -> Result<Rational>;

    // --- Arithmetic ------------------------------------------------------------
    // Sum / difference over the union of tracked ranges: order_min becomes the smaller of
    // the two, and the truncation order the smaller of the two (a result is honest only up
    // to where BOTH inputs are known).
    [[nodiscard]] auto add(const Laurent& o) const -> Result<Laurent>;
    [[nodiscard]] auto subtract(const Laurent& o) const -> Result<Laurent>;
    // Multiply every coefficient by the scalar s (order_min and truncation unchanged).
    [[nodiscard]] auto scale(const Rational& s) const -> Result<Laurent>;
    // Cauchy product with valuation shift: order_min adds (order_min(a)+order_min(b)) and
    // the relative precision is min(size(a), size(b)) -- the honest number of coefficients
    // the truncated inputs jointly determine.
    [[nodiscard]] auto multiply(const Laurent& o) const -> Result<Laurent>;
    // Multiplicative inverse. Factors out the valuation v (Laurent = x^v * unit, unit a
    // power series with nonzero constant term) and inverts the unit via the PowerSeries
    // recurrence; the result has valuation -v. domain_error when the tracked part is
    // entirely zero (no invertible leading term).
    [[nodiscard]] auto inverse() const -> Result<Laurent>;
    // Division: this * o.inverse() (o's tracked part must have a nonzero leading term).
    [[nodiscard]] auto divide(const Laurent& o) const -> Result<Laurent>;

private:
    Laurent(std::int64_t order_min, std::vector<Rational> coeffs)
        : order_min_(order_min), coeffs_(std::move(coeffs)) {}

    std::int64_t order_min_{0};      // exponent of coeffs_[0]; may be negative
    std::vector<Rational> coeffs_;   // coeffs_[i] is the coefficient of x^{order_min_ + i}
};

}  // namespace nimblecas
