// Umbral calculus: Sheffer sequences, delta operators and Riordan arrays, exact over Q.
// @author Olumuyiwa Oluwasanmi
//
// Conventions of S. Roman, "The Umbral Calculus" (1984). A power series in t stands for the
// operator with t = D = d/dx. The Sheffer sequence s_0, s_1, ... for (g, f), with g(0) != 0,
// f(0) = 0 and f'(0) != 0, has the generating function
//     sum_n s_n(x) t^n / n! = exp(x h(t)) / g(h(t)),   h the compositional inverse of f,
// and satisfies f(D) s_n = n s_{n-1}. It is the basic sequence of f(D) when g = 1, and an Appell
// sequence when f = t.
//
// Series are truncated: an object of order N knows s_0 .. s_{N-1} and nothing beyond.

export module nimblecas.umbral;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigpowerseries;

export namespace nimblecas {

constexpr std::size_t kMaxUmbralOrder = 128;

// --- Series ------------------------------------------------------------------

// The h with f(h(t)) = t, by Lagrange inversion. domain_error unless f(0) = 0, f'(0) != 0 and the
// order is 2 to kMaxUmbralOrder.
[[nodiscard]] auto series_reversion(const BigPowerSeries& f) -> Result<BigPowerSeries>;

// The common delta operators as series in D. domain_error unless the order is 2 to kMaxUmbralOrder.
// Each has the basic sequence named.
[[nodiscard]] auto derivative_delta(std::size_t order) -> Result<BigPowerSeries>;     // t: x^n
[[nodiscard]] auto forward_delta(std::size_t order) -> Result<BigPowerSeries>;        // e^t - 1: x (x-1) .. (x-n+1)
[[nodiscard]] auto backward_delta(std::size_t order) -> Result<BigPowerSeries>;       // 1 - e^-t: x (x+1) .. (x+n-1)
[[nodiscard]] auto central_delta(std::size_t order) -> Result<BigPowerSeries>;        // e^(t/2) - e^(-t/2): central factorials
[[nodiscard]] auto touchard_delta(std::size_t order) -> Result<BigPowerSeries>;       // log(1 + t): sum of S(n, k) x^k
[[nodiscard]] auto abel_delta(const BigRational& a, std::size_t order) -> Result<BigPowerSeries>;  // t e^(at): x (x - an)^(n-1)

// --- Operators ---------------------------------------------------------------

// T(D) p for the shift-invariant operator with this series. domain_error when the degree of p is
// not below the order of the series, because then a needed coefficient is unknown.
[[nodiscard]] auto apply_operator(const BigPowerSeries& t, const BigRationalPoly& p) -> Result<BigRationalPoly>;

// The first expansion theorem: the c with T(D) = sum_k c_k Q^k for the delta operator Q = delta(D).
[[nodiscard]] auto expand_operator(const BigPowerSeries& t, const BigPowerSeries& delta) -> Result<BigPowerSeries>;

// --- Riordan group -----------------------------------------------------------

// The lower triangular array with the entry [t^n] d(t) h(t)^k in row n and column k.
class RiordanArray {
public:
    // domain_error unless d(0) != 0, h(0) = 0, h'(0) != 0, and both have the same order, 2 to
    // kMaxUmbralOrder.
    [[nodiscard]] static auto make(BigPowerSeries d, BigPowerSeries h) -> Result<RiordanArray>;

    [[nodiscard]] auto order() const noexcept -> std::size_t { return d_.order(); }
    [[nodiscard]] auto d() const noexcept -> const BigPowerSeries& { return d_; }
    [[nodiscard]] auto h() const noexcept -> const BigPowerSeries& { return h_; }

    // Row n has n + 1 entries.
    [[nodiscard]] auto rows() const -> Result<std::vector<std::vector<BigRational>>>;
    // The matrix product. domain_error when the orders differ.
    [[nodiscard]] auto multiply(const RiordanArray& other) const -> Result<RiordanArray>;
    [[nodiscard]] auto inverse() const -> Result<RiordanArray>;

    [[nodiscard]] auto operator==(const RiordanArray&) const -> bool = default;

private:
    RiordanArray(BigPowerSeries d, BigPowerSeries h) : d_(std::move(d)), h_(std::move(h)) {}
    BigPowerSeries d_;
    BigPowerSeries h_;
};

// --- Sheffer sequences -------------------------------------------------------

class ShefferSequence {
public:
    // The sequence for (g, f). domain_error as for RiordanArray::make.
    [[nodiscard]] static auto make(const BigPowerSeries& g, const BigPowerSeries& f) -> Result<ShefferSequence>;
    [[nodiscard]] static auto basic(const BigPowerSeries& f) -> Result<ShefferSequence>;   // g = 1
    [[nodiscard]] static auto appell(const BigPowerSeries& g) -> Result<ShefferSequence>;  // f = t
    // The Sheffer sequence that starts with these polynomials, s_n of degree n. domain_error when
    // there is none, or with fewer than 2 polynomials.
    [[nodiscard]] static auto recognise(std::span<const BigRationalPoly> polynomials) -> Result<ShefferSequence>;

    [[nodiscard]] auto order() const noexcept -> std::size_t { return generating_.order(); }
    [[nodiscard]] auto g() const noexcept -> const BigPowerSeries& { return operators_.d(); }
    [[nodiscard]] auto f() const noexcept -> const BigPowerSeries& { return operators_.h(); }
    // 1 / g(h) and h of the generating function.
    [[nodiscard]] auto generating() const noexcept -> const RiordanArray& { return generating_; }

    // s_0 .. s_{order - 1}.
    [[nodiscard]] auto polynomials() const -> Result<std::vector<BigRationalPoly>>;

    // Umbral composition: each x^k in s_n replaced by other_k(x). domain_error when the orders
    // differ, as below.
    [[nodiscard]] auto compose(const ShefferSequence& other) const -> Result<ShefferSequence>;
    // The inverse under umbral composition: composing the two gives x^n.
    [[nodiscard]] auto inverse() const -> Result<ShefferSequence>;
    // The connection constants: the coefficient of x^k in polynomial n of the result is the c_nk
    // of s_n = sum_k c_nk other_k.
    [[nodiscard]] auto connection_to(const ShefferSequence& other) const -> Result<ShefferSequence>;

    [[nodiscard]] auto operator==(const ShefferSequence&) const -> bool = default;

private:
    ShefferSequence(RiordanArray generating, RiordanArray operators)
        : generating_(std::move(generating)), operators_(std::move(operators)) {}
    [[nodiscard]] static auto from_generating(RiordanArray generating) -> Result<ShefferSequence>;
    RiordanArray generating_;
    RiordanArray operators_;  // (g, f), which is the inverse of generating_
};

[[nodiscard]] auto bernoulli_sequence(std::size_t order) -> Result<ShefferSequence>;  // B_n(x)
[[nodiscard]] auto euler_sequence(std::size_t order) -> Result<ShefferSequence>;      // E_n(x)
[[nodiscard]] auto hermite_sequence(std::size_t order) -> Result<ShefferSequence>;    // He_n(x), monic
// n! L_n^(alpha)(x).
[[nodiscard]] auto laguerre_sequence(const BigRational& alpha, std::size_t order) -> Result<ShefferSequence>;

// --- Umbrae ------------------------------------------------------------------

// The linear functional that maps x^k to moments[k], applied to p: "replace powers by indices".
// domain_error when a moment that p needs is missing.
[[nodiscard]] auto umbral_evaluate(const BigRationalPoly& p, std::span<const BigRational> moments)
    -> Result<BigRational>;
// The moments of the sum of two uncorrelated umbrae: sum_k C(n, k) a_k b_{n-k}, as many as both have.
[[nodiscard]] auto umbral_sum(std::span<const BigRational> a, std::span<const BigRational> b)
    -> std::vector<BigRational>;

}  // namespace nimblecas
