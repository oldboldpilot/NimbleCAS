// NimbleCAS hypercomplex numbers: dual, split-complex, multicomplex and Clifford algebras.
// @author Olumuyiwa Oluwasanmi
//
// Exact types use BigRational. A double type has only finite parts: a NaN or infinity from a
// caller is MathError::domain_error, a result out of range is MathError::overflow.
//
// The templates are only declared here; the members are defined and instantiated for the two
// scalar types in hypercomplex.cpp.

export module nimblecas.hypercomplex;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas {

template <class S>
concept HypercomplexScalar = std::same_as<S, double> || std::same_as<S, BigRational>;

// ---------------------------------------------------------------------------
// Dual numbers a + b eps with eps^2 = 0: forward-mode first derivatives.
// ---------------------------------------------------------------------------
template <HypercomplexScalar S>
class Dual {
public:
    Dual() = default;  // 0 + 0 eps

    [[nodiscard]] static auto make(S value, S derivative) -> Result<Dual>;
    [[nodiscard]] static auto constant(S value) -> Result<Dual>;  // derivative 0
    [[nodiscard]] static auto variable(S value) -> Result<Dual>;  // derivative 1

    [[nodiscard]] constexpr auto value() const -> const S& { return a_; }
    [[nodiscard]] constexpr auto derivative() const -> const S& { return b_; }

    [[nodiscard]] auto add(const Dual& o) const -> Result<Dual>;
    [[nodiscard]] auto subtract(const Dual& o) const -> Result<Dual>;
    [[nodiscard]] auto multiply(const Dual& o) const -> Result<Dual>;
    // division_by_zero when o has value 0: such a dual number is a zero divisor.
    [[nodiscard]] auto divide(const Dual& o) const -> Result<Dual>;
    [[nodiscard]] auto reciprocal() const -> Result<Dual>;
    [[nodiscard]] auto negate() const -> Dual;
    // Integer power; 0 to a negative power is division_by_zero. |n| above 4096 (exact) or 2^53
    // (double) is not_implemented.
    [[nodiscard]] auto pow(std::int64_t n) const -> Result<Dual>;

    [[nodiscard]] auto operator==(const Dual& o) const -> bool;
    [[nodiscard]] auto to_string() const -> std::string;  // "a + b eps"

    // The elementary functions, f(a) + f'(a) b eps. domain_error where f or its derivative does
    // not exist (log and sqrt at a <= 0, asin and acos at |a| >= 1). not_implemented (here and in
    // pow) when f'(a) underflows and |b| > 1 would magnify what was lost.
    [[nodiscard]] auto exp() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto log() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto sqrt() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto sin() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto cos() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto tan() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto asin() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto acos() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto atan() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto sinh() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto cosh() const -> Result<Dual>
        requires std::same_as<S, double>;
    [[nodiscard]] auto tanh() const -> Result<Dual>
        requires std::same_as<S, double>;

private:
    constexpr Dual(S a, S b) : a_(std::move(a)), b_(std::move(b)) {}

    S a_{};
    S b_{};
};

// f(x) and f'(x) by evaluating f on x + eps.
[[nodiscard]] auto derivative(
    const std::function<Result<Dual<double>>(const Dual<double>&)>& f, double x)
    -> Result<Dual<double>>;

// ---------------------------------------------------------------------------
// Split-complex numbers a + b j with j^2 = +1, exact.
// ---------------------------------------------------------------------------
class SplitComplex {
public:
    SplitComplex() = default;  // zero

    [[nodiscard]] static auto make(BigRational a, BigRational b) -> SplitComplex;
    // The inverse of null_components.
    [[nodiscard]] static auto from_null_components(const BigRational& plus,
                                                   const BigRational& minus) -> SplitComplex;

    [[nodiscard]] constexpr auto real() const -> const BigRational& { return a_; }
    [[nodiscard]] constexpr auto imag() const -> const BigRational& { return b_; }

    [[nodiscard]] auto add(const SplitComplex& o) const -> SplitComplex;
    [[nodiscard]] auto subtract(const SplitComplex& o) const -> SplitComplex;
    [[nodiscard]] auto multiply(const SplitComplex& o) const -> SplitComplex;
    [[nodiscard]] auto negate() const -> SplitComplex;
    [[nodiscard]] auto conjugate() const -> SplitComplex;
    // a^2 - b^2, which can be negative or zero.
    [[nodiscard]] auto modulus() const -> BigRational;
    // (a + b, a - b): addition and multiplication act on each separately.
    [[nodiscard]] auto null_components() const -> std::pair<BigRational, BigRational>;
    // division_by_zero for zero and for the zero divisors a = +-b.
    [[nodiscard]] auto reciprocal() const -> Result<SplitComplex>;
    [[nodiscard]] auto divide(const SplitComplex& o) const -> Result<SplitComplex>;

    [[nodiscard]] constexpr auto operator==(const SplitComplex& o) const -> bool {
        return a_ == o.a_ && b_ == o.b_;
    }
    [[nodiscard]] auto to_string() const -> std::string;  // "a + b j"

private:
    BigRational a_;
    BigRational b_;
};

// ---------------------------------------------------------------------------
// Multicomplex numbers C_n: C_0 the reals, C_n = C_{n-1} + C_{n-1} i_n with i_n^2 = -1, all
// units commuting. C_1 is the complex numbers, C_2 the bicomplex numbers. A value has 2^n
// coefficients; coefficient `mask` belongs to the product of the i_k for which bit k-1 is set.
//
// For n >= 1, C_n is isomorphic to 2^(n-1) copies of the complex numbers (of Q(i) when exact),
// obtained by substituting i_1 = i and i_k = +-i for k >= 2: these are the idempotent
// components. Component m takes the minus sign for i_k when bit k-2 of m is set, so for
// z = z1 + z2 i_2 component 0 is z1 + i z2 and component 1 is z1 - i z2. z is invertible exactly
// when no component is zero.
// ---------------------------------------------------------------------------
template <class S>
struct ComplexPair {
    S re{};
    S im{};
};

template <HypercomplexScalar S>
class Multicomplex {
public:
    static constexpr std::size_t kMaxOrder = 10;

    constexpr Multicomplex() : c_(1) {}  // the zero of C_0

    // 2^n coefficients for n <= kMaxOrder; anything else is domain_error.
    [[nodiscard]] static auto make(std::vector<S> coefficients) -> Result<Multicomplex>;
    [[nodiscard]] static auto scalar(std::size_t order, S value) -> Result<Multicomplex>;
    // i_k in C_order, 1 <= k <= order.
    [[nodiscard]] static auto unit(std::size_t order, std::size_t k) -> Result<Multicomplex>;
    // a + b i_n, where a and b have order n-1.
    [[nodiscard]] static auto join(const Multicomplex& a, const Multicomplex& b)
        -> Result<Multicomplex>;
    [[nodiscard]] static auto from_idempotent_components(
        const std::vector<ComplexPair<S>>& components) -> Result<Multicomplex>;

    [[nodiscard]] auto order() const -> std::size_t;
    [[nodiscard]] constexpr auto coefficients() const -> const std::vector<S>& { return c_; }
    [[nodiscard]] auto coefficient(std::size_t mask) const -> Result<S>;
    // (a, b) with *this = a + b i_n; domain_error at order 0.
    [[nodiscard]] auto split() const -> Result<std::pair<Multicomplex, Multicomplex>>;
    // 2^(n-1) components; domain_error at order 0.
    [[nodiscard]] auto idempotent_components() const -> Result<std::vector<ComplexPair<S>>>;

    // Operands of different orders are domain_error.
    [[nodiscard]] auto add(const Multicomplex& o) const -> Result<Multicomplex>;
    [[nodiscard]] auto subtract(const Multicomplex& o) const -> Result<Multicomplex>;
    [[nodiscard]] auto multiply(const Multicomplex& o) const -> Result<Multicomplex>;
    [[nodiscard]] auto scale(const S& s) const -> Result<Multicomplex>;
    [[nodiscard]] auto negate() const -> Multicomplex;
    // i_k -> -i_k.
    [[nodiscard]] auto conjugate(std::size_t k) const -> Result<Multicomplex>;
    // Exact: division_by_zero exactly when the inverse does not exist. Double: division_by_zero
    // for zero; not_implemented when a component is at most 2^-20 of the largest coefficient (a
    // zero divisor, or too close to one to decide) or when |z z^-1 - 1| exceeds 1e-8.
    [[nodiscard]] auto reciprocal() const -> Result<Multicomplex>;
    [[nodiscard]] auto divide(const Multicomplex& o) const -> Result<Multicomplex>;

    [[nodiscard]] auto operator==(const Multicomplex& o) const -> bool;
    // "1 - 2 i1 + 3 i1i2"; "0" for zero.
    [[nodiscard]] auto to_string() const -> std::string;

    // The entire functions, computed by the addition theorems on a + b i_n, so that a small
    // coefficient keeps its relative accuracy. From order 2 on they are not_implemented when the
    // absolute values of the non-real coefficients sum to more than 300.
    [[nodiscard]] auto exp() const -> Result<Multicomplex>
        requires std::same_as<S, double>;
    [[nodiscard]] auto sin() const -> Result<Multicomplex>
        requires std::same_as<S, double>;
    [[nodiscard]] auto cos() const -> Result<Multicomplex>
        requires std::same_as<S, double>;
    [[nodiscard]] auto sinh() const -> Result<Multicomplex>
        requires std::same_as<S, double>;
    [[nodiscard]] auto cosh() const -> Result<Multicomplex>
        requires std::same_as<S, double>;

private:
    constexpr explicit Multicomplex(std::vector<S> c) : c_(std::move(c)) {}

    std::vector<S> c_;
};

// ---------------------------------------------------------------------------
// Multicomplex-step differentiation.
// ---------------------------------------------------------------------------
struct StepOptions {
    double step = 0x1p-30;  // must be small against the scale on which f varies
};

using MulticomplexFunction =
    std::function<Result<Multicomplex<double>>(const std::vector<Multicomplex<double>>&)>;

// The partial derivative of f at `point` with respect to the variables listed in `wrt`, once for
// each entry: {0, 0, 1} is d^3 f / dx0^2 dx1. f receives one element of C_n per variable,
// n = wrt.size(), and must be real-analytic and built from the operations above. The result is
// numerical: there is no subtractive cancellation, and the truncation error is O(step^2).
//
// domain_error for an empty or too long wrt, a variable out of range, a step outside (0, 1] or
// with step^n below 2^-900, or an f that returns another order. not_implemented when the carried
// coefficient step^n * derivative is subnormal, or is 0 while step^n times the value of f is
// below 2^-1022. A result of 0 otherwise means that |derivative| is below 2^-1074 / step^n.
[[nodiscard]] auto multicomplex_derivative(const MulticomplexFunction& f,
                                           const std::vector<double>& point,
                                           const std::vector<std::size_t>& wrt,
                                           StepOptions options = {}) -> Result<double>;

// ---------------------------------------------------------------------------
// Clifford algebras Cl(p, q, r) over the rationals: generators e1..en, n = p+q+r <= 16, that
// anticommute, with e_k^2 = +1 for the first p, -1 for the next q and 0 for the last r. A basis
// blade is a bitmask: bit k-1 stands for e_k, and the factors are taken in increasing order.
// ---------------------------------------------------------------------------
struct Signature {
    std::size_t p{};
    std::size_t q{};
    std::size_t r{};
    [[nodiscard]] auto operator==(const Signature&) const -> bool = default;
};

class Multivector {
public:
    static constexpr std::size_t kMaxDimension = 16;
    using Terms = std::map<std::uint32_t, BigRational>;

    Multivector() = default;  // the zero of Cl(0,0,0)

    // domain_error for p+q+r > 16 or a mask with a bit beyond n.
    [[nodiscard]] static auto make(Signature signature, Terms terms) -> Result<Multivector>;
    [[nodiscard]] static auto scalar(Signature signature, BigRational value)
        -> Result<Multivector>;
    // e_k, 1 <= k <= n.
    [[nodiscard]] static auto generator(Signature signature, std::size_t k) -> Result<Multivector>;
    // e1 e2 ... en.
    [[nodiscard]] static auto pseudoscalar(Signature signature) -> Result<Multivector>;

    [[nodiscard]] constexpr auto signature() const -> Signature { return signature_; }
    [[nodiscard]] constexpr auto terms() const -> const Terms& { return terms_; }  // nonzero ones only
    [[nodiscard]] auto coefficient(std::uint32_t mask) const -> BigRational;
    [[nodiscard]] constexpr auto is_zero() const -> bool { return terms_.empty(); }

    // Operands of different signatures are domain_error. A product of more than 2^22 pairs of
    // terms is not_implemented.
    [[nodiscard]] auto add(const Multivector& o) const -> Result<Multivector>;
    [[nodiscard]] auto subtract(const Multivector& o) const -> Result<Multivector>;
    [[nodiscard]] auto geometric(const Multivector& o) const -> Result<Multivector>;
    [[nodiscard]] auto outer(const Multivector& o) const -> Result<Multivector>;
    // The inner product as the left contraction: <A_r B_s>_(s-r), zero for r > s.
    [[nodiscard]] auto inner(const Multivector& o) const -> Result<Multivector>;
    [[nodiscard]] auto scale(const BigRational& s) const -> Multivector;
    [[nodiscard]] auto negate() const -> Multivector;
    [[nodiscard]] auto reverse() const -> Multivector;              // (-1)^(k(k-1)/2) on grade k
    [[nodiscard]] auto grade_involution() const -> Multivector;     // (-1)^k
    [[nodiscard]] auto clifford_conjugate() const -> Multivector;   // (-1)^(k(k+1)/2)
    [[nodiscard]] auto grade(std::size_t k) const -> Multivector;   // the grade-k part
    // The right complement: blade ^ complement(blade) = e1...en. Defined in every signature.
    [[nodiscard]] auto complement() const -> Multivector;
    // A inner I^-1. domain_error when r > 0: the pseudoscalar then has no inverse.
    [[nodiscard]] auto dual() const -> Result<Multivector>;
    // With X the reverse, then the Clifford conjugate: X / (A X) when A X is a nonzero scalar
    // (every invertible versor); division_by_zero for zero and when A X = 0, which means no
    // inverse exists; otherwise not_implemented.
    [[nodiscard]] auto inverse() const -> Result<Multivector>;

    [[nodiscard]] constexpr auto operator==(const Multivector& o) const -> bool {
        return signature_ == o.signature_ && terms_ == o.terms_;
    }
    // "3 - e1 + 2 e12"; beyond nine generators a blade is written e(1,10).
    [[nodiscard]] auto to_string() const -> std::string;

private:
    constexpr Multivector(Signature signature, Terms terms)
        : signature_(signature), terms_(std::move(terms)) {}

    Signature signature_;
    Terms terms_;
};

}  // namespace nimblecas
