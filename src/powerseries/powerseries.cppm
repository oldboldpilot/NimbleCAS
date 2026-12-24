// NimbleCAS truncated formal power series over Q (ROADMAP 7.4/7.5 dependency).
// @author Olumuyiwa Oluwasanmi
//
// A PowerSeries is an element of Q[[x]] / (x^N): it retains a fixed number of
// coefficients `order = N`, representing the terms c_0 + c_1 x + ... + c_{N-1} x^{N-1}
// with everything of degree >= N discarded (an implicit O(x^N) tail). The coefficient
// vector always holds exactly N Rationals. Every binary operation requires the two
// operands to share the same order (otherwise MathError::domain_error); this keeps the
// truncation ring unambiguous. All arithmetic flows through the overflow-checked
// Rational operations and propagates their errors along the railway (Rule 32) — no raw
// int64 products that could silently wrap.

export module nimblecas.powerseries;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;

export namespace nimblecas {

// Truncated formal power series over Q, working modulo x^N where N == order().
class PowerSeries {
public:
    // --- Factories -------------------------------------------------------------
    // Build from an explicit coefficient list, padded with zeros or truncated so the
    // result holds exactly `order` coefficients (c_0..c_{order-1}). order == 0 is a
    // domain_error. In every factory an order above 2^22 is an overflow.
    [[nodiscard]] static auto from_coeffs(std::vector<Rational> coeffs, std::size_t order)
        -> Result<PowerSeries>;
    // The constant series c + O(x^N). order == 0 is a domain_error.
    [[nodiscard]] static auto constant(const Rational& c, std::size_t order)
        -> Result<PowerSeries>;
    // The series x (c_1 = 1). For order == 1 this truncates to 0; order == 0 is a
    // domain_error.
    [[nodiscard]] static auto variable(std::size_t order) -> Result<PowerSeries>;
    // The additive identity 0 + O(x^N). order == 0 is a domain_error.
    [[nodiscard]] static auto zero(std::size_t order) -> Result<PowerSeries>;
    // The multiplicative identity 1 + O(x^N). order == 0 is a domain_error.
    [[nodiscard]] static auto one(std::size_t order) -> Result<PowerSeries>;

    // --- Accessors -------------------------------------------------------------
    // Number of retained coefficients N (terms x^0..x^{N-1}).
    [[nodiscard]] auto order() const noexcept -> std::size_t { return coeffs_.size(); }
    // Coefficient of x^k; 0 for k >= order().
    [[nodiscard]] auto coefficient(std::size_t k) const -> Rational;
    // Read-only view of all N coefficients (index i is the coefficient of x^i).
    [[nodiscard]] auto coefficients() const noexcept -> std::span<const Rational> {
        return coeffs_;
    }
    // Human-readable form, e.g. "1 + 2*x + x^2 + O(x^3)".
    [[nodiscard]] auto to_string(std::string_view var = "x") const -> std::string;
    // Same order and identical coefficients.
    [[nodiscard]] auto is_equal(const PowerSeries& o) const -> bool;

    // --- Arithmetic ------------------------------------------------------------
    // Coefficient-wise sum / difference (requires equal order).
    [[nodiscard]] auto add(const PowerSeries& o) const -> Result<PowerSeries>;
    [[nodiscard]] auto subtract(const PowerSeries& o) const -> Result<PowerSeries>;
    // Multiply every coefficient by the scalar s.
    [[nodiscard]] auto scale(const Rational& s) const -> Result<PowerSeries>;
    // Truncated Cauchy product: (a*b)_k = sum_{i+j=k} a_i b_j for k < N (requires equal
    // order).
    [[nodiscard]] auto multiply(const PowerSeries& o) const -> Result<PowerSeries>;
    // Multiplicative inverse. Requires c_0 != 0 (else domain_error). Uses the standard
    // recurrence b_0 = 1/a_0, b_k = -(1/a_0) sum_{i=1..k} a_i b_{k-i}.
    [[nodiscard]] auto inverse() const -> Result<PowerSeries>;
    // Division = multiply by the inverse of o (requires equal order; o_0 != 0).
    [[nodiscard]] auto divide(const PowerSeries& o) const -> Result<PowerSeries>;

    // --- Calculus --------------------------------------------------------------
    // Formal derivative. Order convention: the result KEEPS the same order N, with the
    // top coefficient set to 0 (since the x^{N-1} term would come from the truncated
    // x^N coefficient). result_k = (k+1) c_{k+1} for k < N-1, result_{N-1} = 0.
    [[nodiscard]] auto derivative() const -> Result<PowerSeries>;
    // Formal integral with zero constant of integration. result_0 = 0,
    // result_k = c_{k-1}/k for 1 <= k < N (the old top term c_{N-1} is truncated away).
    [[nodiscard]] auto integrate() const -> Result<PowerSeries>;

    // --- Composition -----------------------------------------------------------
    // Compose this with g, i.e. (this o g)(x) = this(g(x)), evaluated by Horner over
    // the truncated ring. Requires g.coefficient(0) == 0 (else domain_error) so the
    // result is a well-defined power series, and equal order.
    [[nodiscard]] auto compose(const PowerSeries& g) const -> Result<PowerSeries>;

    // --- Transcendental (exact coefficient recurrences over Q) ------------------
    // exp(f). Requires c_0 == 0 (else domain_error) so the constant term e^{c_0} = 1
    // stays rational and the result is a genuine power series. Recurrence from
    // (exp f)' = f' exp f: e_0 = 1, e_k = (1/k) sum_{i=1..k} i f_i e_{k-i}.
    [[nodiscard]] auto exp() const -> Result<PowerSeries>;
    // log(f). Requires c_0 == 1 (else domain_error). Computed as integrate(f'/f), which
    // gives l_0 = 0 automatically.
    [[nodiscard]] auto log() const -> Result<PowerSeries>;

private:
    explicit PowerSeries(std::vector<Rational> coeffs) : coeffs_(std::move(coeffs)) {}

    std::vector<Rational> coeffs_;  // exactly order() entries; coeffs_[i] is c_i
};

}  // namespace nimblecas
