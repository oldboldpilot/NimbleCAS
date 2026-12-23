// NimbleCAS p-adic numbers with honest precision, Hensel lifting and quadratic forms over Q_p.
// @author Olumuyiwa Oluwasanmi
//
// A Padic is x = p^v u + O(p^(v + n)): the valuation v, a unit u known modulo p^n, and the
// relative precision n >= 1. Zero is only known as O(p^k), the absolute precision k. Every
// operation returns the precision that the arguments justify and no more: a cancellation
// shortens it, a division does not lengthen it, and a result with no digits left is zero to
// its precision. The prime is at most 2^64; precision is at most 2000 digits.
//
// Limits are errors and not truncations: domain_error for a bad prime or argument, overflow
// for a size above a limit, not_converged where a decision needs more digits than are known.

export module nimblecas.padic;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas::padic {

class Padic {
public:
    // n + O(p^(v(n) + precision)), or O(p^precision) for n = 0. p prime, 1 <= precision <= 2000.
    [[nodiscard]] static auto from_integer(std::uint64_t p, const BigInt& n, std::uint64_t precision)
        -> Result<Padic>;
    // num / den with the same precision; den = 0 is division_by_zero.
    [[nodiscard]] static auto from_rational(std::uint64_t p, const BigInt& num, const BigInt& den,
                                            std::uint64_t precision) -> Result<Padic>;
    // p^valuation * unit + O(p^(valuation + precision)) for any integer `unit`, which is reduced
    // modulo p^precision; factors of p in it move to the valuation and cost digits of precision,
    // and nothing left is zero to the absolute precision valuation + precision.
    [[nodiscard]] static auto from_parts(std::uint64_t p, std::int64_t valuation, const BigInt& unit,
                                         std::uint64_t precision) -> Result<Padic>;
    // O(p^absolute_precision): zero, known up to that power.
    [[nodiscard]] static auto zero(std::uint64_t p, std::int64_t absolute_precision)
        -> Result<Padic>;

    [[nodiscard]] auto prime() const noexcept -> std::uint64_t { return prime_; }
    // nullopt for zero.
    [[nodiscard]] auto valuation() const noexcept -> std::optional<std::int64_t>;
    // Digits of the unit known; 0 for zero.
    [[nodiscard]] auto relative_precision() const noexcept -> std::uint64_t { return precision_; }
    // The power of p that the error is divisible by: v + n, and k for O(p^k).
    [[nodiscard]] auto absolute_precision() const noexcept -> std::int64_t;
    [[nodiscard]] auto is_zero() const noexcept -> bool { return zero_; }
    // The unit part in [0, p^n): 0 for zero.
    [[nodiscard]] auto unit() const -> const BigInt& { return unit_; }
    // The base p digits of the unit, least significant first, `relative_precision()` of them.
    [[nodiscard]] auto digits() const -> std::vector<std::uint64_t>;

    [[nodiscard]] auto add(const Padic& o) const -> Result<Padic>;
    [[nodiscard]] auto subtract(const Padic& o) const -> Result<Padic>;
    [[nodiscard]] auto multiply(const Padic& o) const -> Result<Padic>;
    // division_by_zero if the divisor is zero to its precision.
    [[nodiscard]] auto divide(const Padic& o) const -> Result<Padic>;
    [[nodiscard]] auto negate() const -> Padic;
    [[nodiscard]] auto inverse() const -> Result<Padic>;
    // |exponent| <= 10^9; a negative exponent needs a non-zero base.
    [[nodiscard]] auto pow(std::int64_t exponent) const -> Result<Padic>;
    // Whether the two agree to the smaller of their absolute precisions.
    [[nodiscard]] auto congruent(const Padic& o) const -> Result<bool>;
    // p^v (d_0 + d_1 p + ...) + O(p^k), with the digits written out in base p.
    [[nodiscard]] auto to_string() const -> std::string;
    auto operator==(const Padic&) const -> bool = default;

private:
    std::uint64_t prime_{2};
    std::int64_t valuation_{0};  // for zero: the absolute precision
    BigInt unit_;
    std::uint64_t precision_{0};
    bool zero_{true};

};

// v_p of a non-zero rational; domain_error for zero or a bad prime.
[[nodiscard]] auto rational_valuation(const BigRational& x, std::uint64_t p)
    -> Result<std::int64_t>;

// ---- Hensel lifting and roots -----------------------------------------------------------------
// A polynomial is given by integer coefficients from degree 0.

// The root of f that is r0 modulo p, to `precision` digits; needs f(r0) = 0 and f'(r0) != 0
// modulo p (domain_error otherwise).
[[nodiscard]] auto hensel_lift(const std::vector<BigInt>& f, std::uint64_t p, const BigInt& r0,
                               std::uint64_t precision) -> Result<Padic>;
// The distinct roots of f in Q_p, each with at least `precision` digits (a root equal to zero
// is O(p^precision)). Multiple roots are listed once. p <= 10^6, deg f <= 100, coefficients below
// 2^2048. not_converged if two branches cannot be told apart at this precision.
[[nodiscard]] auto padic_roots(const std::vector<BigInt>& f, std::uint64_t p,
                               std::uint64_t precision) -> Result<std::vector<Padic>>;
// A square root of x, nullopt when x is proved not to be a square. For p = 2 the unit must be
// known to 3 digits (not_converged otherwise); x = O(p^k) has the root O(p^ceil(k/2)).
[[nodiscard]] auto square_root(const Padic& x) -> Result<std::optional<Padic>>;
// The Teichmueller representative of a unit: the root of unity of order p - 1 congruent to it.
[[nodiscard]] auto teichmuller(const Padic& x) -> Result<Padic>;

// ---- Analytic functions -----------------------------------------------------------------------
// exp(x) = sum x^k / k! for v(x) >= 1 (p odd) or >= 2 (p = 2), the whole disc of convergence;
// outside it domain_error. The absolute precision of the result is that of x.
[[nodiscard]] auto exp(const Padic& x) -> Result<Padic>;
// log(x) = sum (-1)^(k+1) (x - 1)^k / k for v(x - 1) >= 1, and for any other unit
// log(x) = log(x^(p-1)) / (p - 1) (Iwasawa; log p = 0 is not offered). Non-units are a
// domain_error. The absolute precision of the result is that of x (one digit less for p = 2, where log is not an isometry).
[[nodiscard]] auto log(const Padic& x) -> Result<Padic>;

// ---- Hilbert symbols --------------------------------------------------------------------------
// a, b non-zero rationals; |numerator| and denominator below 2^2048.

// (a, b)_p in {1, -1}.
[[nodiscard]] auto hilbert_symbol(const BigRational& a, const BigRational& b, std::uint64_t p)
    -> Result<int>;
// (a, b)_infinity: -1 iff both are negative.
[[nodiscard]] auto hilbert_symbol_real(const BigRational& a, const BigRational& b) -> Result<int>;
// Whether x is a square in Q_p.
[[nodiscard]] auto is_square_in_qp(const BigRational& x, std::uint64_t p) -> Result<bool>;

// ---- Quadratic forms over Q -------------------------------------------------------------------
// The diagonal form a_1 x_1^2 + ... + a_n x_n^2 with every a_i non-zero, 1 <= n <= 30.

[[nodiscard]] auto form_discriminant(const std::vector<BigRational>& a) -> Result<BigRational>;
// (positive, negative) entries.
[[nodiscard]] auto form_signature(const std::vector<BigRational>& a)
    -> Result<std::pair<std::size_t, std::size_t>>;
// The Hasse invariant: the product of (a_i, a_j)_p over i < j.
[[nodiscard]] auto hasse_invariant(const std::vector<BigRational>& a, std::uint64_t p)
    -> Result<int>;
// Whether the form has a non-trivial zero in Q_p, by the criteria of Serre, A Course in
// Arithmetic, IV.2.
[[nodiscard]] auto isotropic_over_qp(const std::vector<BigRational>& a, std::uint64_t p)
    -> Result<bool>;
[[nodiscard]] auto isotropic_over_r(const std::vector<BigRational>& a) -> Result<bool>;
// Hasse-Minkowski: isotropic over Q iff over R and over every Q_p, and only 2 and the primes
// dividing a numerator or denominator need a look. Those primes need a complete factorization:
// not_converged when it is not found.
[[nodiscard]] auto isotropic_over_q(const std::vector<BigRational>& a) -> Result<bool>;
// Equivalence over Q_p: same dimension, discriminant modulo squares and Hasse invariant.
[[nodiscard]] auto equivalent_over_qp(const std::vector<BigRational>& a,
                                      const std::vector<BigRational>& b, std::uint64_t p)
    -> Result<bool>;
// Equivalence over Q: also the same signature, and the local conditions at the primes of both.
// overflow when the quotient of the discriminants has more than 2048 bits.
[[nodiscard]] auto equivalent_over_q(const std::vector<BigRational>& a,
                                     const std::vector<BigRational>& b) -> Result<bool>;

}  // namespace nimblecas::padic
