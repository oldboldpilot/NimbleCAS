// NimbleCAS recurrence solving beyond the rational-root homogeneous case of nimblecas.recurrence.
// @author Olumuyiwa Oluwasanmi
//
// All arithmetic is exact (BigInt / BigRational). A function returns the true value or a
// MathError; a case outside the stated scope is not_implemented.

export module nimblecas.rsolve;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.symbolic;

export namespace nimblecas {

// polynomial(n) * base^n on the right-hand side of a recurrence.
struct ForcingTerm {
    BigRationalPoly polynomial;
    BigRational base;
};

// a_n = coefficients[0] a_{n-1} + ... + coefficients[k-1] a_{n-k} + sum of forcing(n), n >= k,
// with a_0 .. a_{k-1} = initial. Requires k >= 1 and initial.size() == k (domain_error).
struct LinearRecurrence {
    std::vector<BigRational> coefficients;
    std::vector<BigRational> initial;
    std::vector<ForcingTerm> forcing;
};

// n^power * s * u^n when radicand == 0; otherwise, with alpha = u + v sqrt(radicand),
// n^power * ((s + t sqrt(radicand)) alpha^n + conjugate). radicand < 0 means a complex pair.
struct ClosedTerm {
    std::size_t power = 0;
    BigRational radicand;
    BigRational u;
    BigRational v;
    BigRational s;
    BigRational t;

    [[nodiscard]] auto operator==(const ClosedTerm&) const -> bool = default;
};

struct ClosedForm {
    // The formula equals a_n for every n >= valid_from. It is positive only when the
    // recurrence has a zero characteristic root (the earlier terms are then transients).
    std::int64_t valid_from = 0;
    std::vector<ClosedTerm> terms;

    // The exact value of the formula. domain_error for n < valid_from, not_implemented for
    // n above 100000.
    [[nodiscard]] auto value(std::int64_t n) const -> Result<BigRational>;
    // The formula as an expression in the symbol `variable`. A complex pair is written with
    // cos, sin and acos. overflow if a constant does not fit int64.
    [[nodiscard]] auto to_expr(std::string_view variable = "n") const -> Result<Expr>;
};

// The first `count` terms by direct iteration. count <= 100001. not_implemented also when the
// terms would hold more than about 10^7 bits in all.
[[nodiscard]] auto linear_iterate(const LinearRecurrence& recurrence, std::int64_t count)
    -> Result<std::vector<BigRational>>;

// a_n for 0 <= n <= 100000 by polynomial powering modulo the characteristic polynomial.
// The order plus the total size of the forcing (degree + 1 per term) is limited to 24. An
// integer result of more than about 100000 bits, or a fraction of more than about 20000 bits,
// is not_implemented; the same limits hold for linear_iterate, ClosedForm::value,
// FirstOrderSolution::term and linear_system_term.
[[nodiscard]] auto linear_nth_term(const LinearRecurrence& recurrence, std::int64_t n)
    -> Result<BigRational>;

// The closed form, when every characteristic root (and forcing base) is rational, a quadratic
// irrational or a complex quadratic. A factor of degree 3 or more is not_implemented. The result
// is checked against iteration on enough terms to determine the sequence before it is returned.
[[nodiscard]] auto solve_linear_recurrence(const LinearRecurrence& recurrence)
    -> Result<ClosedForm>;

// An irreducible factor over Q of degree 1 or 2: (x - u), or (x - alpha)(x - conjugate) with
// alpha = u + v sqrt(radicand), v > 0 and radicand an integer that is not a square.
struct SpectralFactor {
    BigRational radicand;  // 0 for a rational root
    BigRational u;
    BigRational v;
    std::size_t multiplicity = 1;

    [[nodiscard]] auto operator==(const SpectralFactor&) const -> bool = default;
};

// The roots of p as rational and quadratic factors. domain_error for the zero polynomial,
// not_implemented when something of degree 3 or more remains after those, for a degree above
// 24, a coefficient (denominators cleared) above 10^12, or more than 2*10^6 candidate factors.
[[nodiscard]] auto spectral_factors(const BigRationalPoly& p)
    -> Result<std::vector<SpectralFactor>>;

// value as an Expr constant; overflow when numerator or denominator exceeds int64.
[[nodiscard]] auto rational_expr(const BigRational& value) -> Result<Expr>;

// a_{n+1} = p(n) a_n + q(n) for n >= start, a_start = initial, p = p_num/p_den and
// q = q_num/q_den.
struct FirstOrderRecurrence {
    BigRationalPoly p_num;
    BigRationalPoly p_den;
    BigRationalPoly q_num;
    BigRationalPoly q_den;
    std::int64_t start = 0;
    BigRational initial;
};

struct FirstOrderSolution {
    FirstOrderRecurrence recurrence;
    // initial * Product(p(j), j, start, n-1)
    //   + Sum(q(k) * Product(p(j), j, k+1, n-1), k, start, n-1),
    // written with apply("Product"|"Sum", {body, index, lower, upper}) in the symbol n.
    // An empty product is 1 and an empty sum is 0.
    Expr closed;

    // The exact a_n for start <= n <= start + 10000.
    [[nodiscard]] auto term(std::int64_t n) const -> Result<BigRational>;
};

// domain_error when a denominator is zero or vanishes at an integer n >= start.
[[nodiscard]] auto solve_first_order(const FirstOrderRecurrence& recurrence)
    -> Result<FirstOrderSolution>;

// a_n of a_{n+1} = A a_n + b, a_0 = initial, exactly, by binary powering. A is square of size
// 1..16, b and initial have that size, 0 <= n <= 10000.
[[nodiscard]] auto linear_system_term(const BigMatrix& a, std::span<const BigRational> b,
                                      std::span<const BigRational> initial, std::int64_t n)
    -> Result<std::vector<BigRational>>;

enum class MasterCase : std::uint8_t { leaves, balanced, root };

struct MasterBound {
    MasterCase which = MasterCase::leaves;
    Expr theta;  // T(n) = Theta(theta), in the symbol n
};

// T(n) = a T(n/b) + Theta(n^c (log n)^k) with a >= 1, b > 1, c >= 0.
//   c < log_b a : Theta(n^(log_b a))
//   c > log_b a : Theta(n^c (log n)^k)
//   c = log_b a : Theta(n^c (log n)^(k+1)) for k >= 0; k < 0 is the gap of the theorem and is
//                 not_implemented.
// c needs denominator <= 64 and numerator <= 1024.
[[nodiscard]] auto master_theorem(const BigRational& a, const BigRational& b, const BigRational& c,
                                  std::int64_t k) -> Result<MasterBound>;

// The answer of Gosper's algorithm for a term t(n) with t(n+1)/t(n) = num(n)/den(n).
struct GosperResult {
    // false is a proof that no hypergeometric T(n) has T(n+1) - T(n) = t(n).
    bool summable = false;
    // When summable, T(n) = y(n) t(n) with y = y_num/y_den in lowest terms, y_den monic.
    BigRationalPoly y_num;
    BigRationalPoly y_den;
};

// domain_error if num or den is zero. not_implemented when a shift between factors exceeds 100, the root bounds add up to more than 10^5
// or a polynomial degree exceeds 100. The identity y(n+1) num/den - y(n) = 1 is checked exactly.
[[nodiscard]] auto gosper(const BigRationalPoly& num, const BigRationalPoly& den)
    -> Result<GosperResult>;

}  // namespace nimblecas
