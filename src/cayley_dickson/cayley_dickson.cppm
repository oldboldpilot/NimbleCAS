// NimbleCAS Cayley-Dickson algebras: complex numbers, quaternions, octonions, sedenions, ... and their
// split and generalized forms, of dimension 2^n.
// @author Olumuyiwa Oluwasanmi
//
// Each step doubles an algebra A with a number gamma that is not 0:
//   (a, b)(c, d) = (a c + gamma conj(d) b, d a + b conj(c)),   conj(a, b) = (conj(a), -b).
// For gamma = -1 this is the product of Moreno (arXiv:q-alg/9710013) and of nimblecas.quaternion. Others,
// Baez for one, put the conjugates elsewhere, which gives an isomorphic algebra with another table.
//
// The basis e_0 = 1, ..., e_(N-1), N = 2^n: in a double, e_0 .. e_(N/2-1) are the (e_i, 0) and
// e_(N/2+i) is (0, e_i). Then e_i e_j is a number times e_(i xor j), and the unit that step k adds,
// k = 1 .. n, is e_(2^(k-1)) with the square gamma_k. For quaternions (e1, e2, e3) = (i, j, k); the
// octonions have e_a e_b = e_c for 123, 145, 176, 246, 257, 347, 365.
//
// Coefficients are BigRational (exact), double, or Expr. Doubles are finite: a NaN or infinity from a
// caller is domain_error, a result out of range is overflow; sums and products are accurate to a few
// units in the last place of the product of the Euclidean lengths, not of each coefficient. Expr
// coefficients are expanded, so polynomials in the symbols are equal exactly when their elements are.

export module nimblecas.cayley_dickson;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.quaternion;
import nimblecas.symbolic;

export namespace nimblecas {

template <class S>
concept CayleyDicksonScalar = std::same_as<S, double> || std::same_as<S, BigRational> || std::same_as<S, Expr>;

// e_i e_j = factor e_index.
struct BasisProduct {
    BigRational factor;
    std::size_t index{};
    [[nodiscard]] auto operator==(const BasisProduct&) const -> bool = default;
};

// One of the algebras: complex numbers (dimension 2), quaternions (4), octonions (8), sedenions (16),
// trigintaduonions (32), sexagintaquatronions (64) and on, and their split and generalized forms.
class CayleyDicksonAlgebra {
public:
    static constexpr std::size_t kMaxSteps = 12;            // dimension 4096
    static constexpr std::size_t kMaxTableDimension = 256;  // of tables and matrices

    CayleyDicksonAlgebra() = default;  // the numbers themselves, dimension 1

    // gamma_1, ..., gamma_n. domain_error for a 0 and for more than kMaxSteps.
    [[nodiscard]] static auto make(std::vector<BigRational> gammas) -> Result<CayleyDicksonAlgebra>;
    // Every gamma = -1: complex numbers, quaternions, octonions, sedenions, trigintaduonions, sexagintaquatronions,
    // ... for 1, 2, 3, 4, 5, 6, ... steps.
    [[nodiscard]] static auto standard(std::size_t steps) -> Result<CayleyDicksonAlgebra>;
    // The last gamma = +1 and the others -1: split-complex numbers, split-quaternions, split-octonions, ...
    // domain_error for 0 steps.
    [[nodiscard]] static auto split(std::size_t steps) -> Result<CayleyDicksonAlgebra>;

    [[nodiscard]] auto steps() const -> std::size_t { return gammas_.size(); }
    [[nodiscard]] auto dimension() const -> std::size_t { return std::size_t{1} << gammas_.size(); }
    [[nodiscard]] auto gammas() const -> const std::vector<BigRational>& { return gammas_; }
    [[nodiscard]] auto is_standard() const -> bool;
    // Whether x conj(x) > 0 for every real x other than 0: exactly when every gamma is below 0.
    [[nodiscard]] auto is_definite() const -> bool;

    // domain_error for an index that is not below the dimension.
    [[nodiscard]] auto basis_product(std::size_t i, std::size_t j) const -> Result<BasisProduct>;
    // e_i conj(e_i): the product of -gamma_k over the units k in e_i.
    [[nodiscard]] auto basis_norm(std::size_t i) const -> Result<BigRational>;
    // Row i, column j: e_i e_j. not_implemented above kMaxTableDimension.
    [[nodiscard]] auto multiplication_table() const -> Result<std::vector<std::vector<BasisProduct>>>;
    // "sedenions", "split-octonions" or "Cayley-Dickson algebra (2, -3)".
    [[nodiscard]] auto name() const -> std::string;

    [[nodiscard]] auto operator==(const CayleyDicksonAlgebra&) const -> bool = default;

private:
    explicit CayleyDicksonAlgebra(std::vector<BigRational> gammas) : gammas_(std::move(gammas)) {}

    std::vector<BigRational> gammas_;
};

// x = x0 + X with X^2 = a number m: 1 and X span a plane that is closed under multiplication. It is a
// copy of the complex numbers for m < 0, of the split-complex numbers for m > 0, and of the dual
// numbers for m = 0. An x without X counts as elliptic.
enum class ElementPlane : std::uint8_t { elliptic, hyperbolic, parabolic };

struct CayleyDicksonPolar;

template <CayleyDicksonScalar S>
class CayleyDickson {
public:
    static constexpr std::size_t kMaxExactSolve = 64;       // dimension of an exact division from 4 steps on
    static constexpr std::size_t kMaxSymbolicProduct = 64;  // dimension of a product of Expr

    CayleyDickson() : c_(1, zero_scalar()) {}  // the number 0

    // As many coefficients as the dimension, else domain_error.
    [[nodiscard]] static auto make(CayleyDicksonAlgebra algebra, std::vector<S> coefficients) -> Result<CayleyDickson>;
    [[nodiscard]] static auto basis(CayleyDicksonAlgebra algebra, std::size_t i) -> Result<CayleyDickson>;
    [[nodiscard]] static auto scalar(CayleyDicksonAlgebra algebra, S value) -> Result<CayleyDickson>;
    // (a, b), an element of the double of the algebra of a and b by gamma.
    [[nodiscard]] static auto join(const CayleyDickson& a, const CayleyDickson& b, const BigRational& gamma)
        -> Result<CayleyDickson>;

    [[nodiscard]] auto algebra() const -> const CayleyDicksonAlgebra& { return algebra_; }
    [[nodiscard]] auto coefficients() const -> const std::vector<S>& { return c_; }
    // (a, b) with *this = (a, b); domain_error in dimension 1.
    [[nodiscard]] auto halves() const -> Result<std::pair<CayleyDickson, CayleyDickson>>;
    [[nodiscard]] auto is_zero() const -> bool;
    [[nodiscard]] auto operator==(const CayleyDickson& o) const -> bool;
    // "1 - 2 e3 + 1/2 e7"; "0" for zero.
    [[nodiscard]] auto to_string() const -> std::string;

    // Elements of different algebras are domain_error.
    [[nodiscard]] auto add(const CayleyDickson& o) const -> Result<CayleyDickson>;
    [[nodiscard]] auto subtract(const CayleyDickson& o) const -> Result<CayleyDickson>;
    [[nodiscard]] auto scale(const S& s) const -> Result<CayleyDickson>;
    [[nodiscard]] auto negate() const -> Result<CayleyDickson>;
    [[nodiscard]] auto conjugate() const -> Result<CayleyDickson>;
    // this * o. In large dimensions O(N log N) products of coefficients where every gamma is 1 or -1, and
    // O(N^1.6) else; not_implemented for Expr above kMaxSymbolicProduct.
    [[nodiscard]] auto multiply(const CayleyDickson& o) const -> Result<CayleyDickson>;
    // The same by the N^2 products of the full table, for comparison.
    [[nodiscard]] auto multiply_by_table(const CayleyDickson& o) const -> Result<CayleyDickson>;

    // x + conj(x) and x conj(x), which are numbers: x^2 = trace x - norm_squared. norm_squared is a quadratic
    // form, the sum of basis_norm(i) x_i^2; it can be negative where a gamma is positive.
    [[nodiscard]] auto trace() const -> Result<S>;
    [[nodiscard]] auto norm_squared() const -> Result<S>;
    // Its polar form, half of the trace of x conj(y).
    [[nodiscard]] auto inner(const CayleyDickson& o) const -> Result<S>;
    // conj(x) / norm_squared. division_by_zero where norm_squared is 0: x y = 1 has no solution then, up to 3
    // steps or for a multiple of conj(x). For Expr the norm is taken not to be 0 unless it is 0 for all values.
    [[nodiscard]] auto inverse() const -> Result<CayleyDickson>;
    // The x that solves d x = this, and the x that solves x d = this. Up to 3 steps d^-1 this and this d^-1;
    // from 4 steps on that is wrong, and a linear system is solved: not_implemented above kMaxExactSolve for
    // BigRational, above kMaxTableDimension for double, and for Expr. division_by_zero where the
    // solution does not exist for each right side, for double also where rounding hides that it does.
    [[nodiscard]] auto divide_left(const CayleyDickson& d) const -> Result<CayleyDickson>;
    [[nodiscard]] auto divide_right(const CayleyDickson& d) const -> Result<CayleyDickson>;
    // The integer power, which needs no brackets in any of these algebras; x^0 = 1. |n| above 4096 for
    // BigRational, 2^20 for double and 64 for Expr is not_implemented.
    [[nodiscard]] auto pow(std::int64_t n) const -> Result<CayleyDickson>;

    // x y - y x.
    [[nodiscard]] auto commutator(const CayleyDickson& y) const -> Result<CayleyDickson>;
    // (x y) z - x (y z).
    [[nodiscard]] auto associator(const CayleyDickson& y, const CayleyDickson& z) const -> Result<CayleyDickson>;
    // (x x) y - x (x y) and (y x) x - y (x x): both are 0 for all x and y in an alternative algebra.
    [[nodiscard]] auto left_alternator(const CayleyDickson& y) const -> Result<CayleyDickson>;
    [[nodiscard]] auto right_alternator(const CayleyDickson& y) const -> Result<CayleyDickson>;

    // The matrices of y -> x y and y -> y x on columns of coefficients, by rows. not_implemented above
    // kMaxTableDimension.
    [[nodiscard]] auto left_matrix() const -> Result<std::vector<std::vector<S>>>;
    [[nodiscard]] auto right_matrix() const -> Result<std::vector<std::vector<S>>>;

    // --- double only --------------------------------------------------------------------------
    // Near the null cone of an indefinite algebra the kind of the plane is decided by rounded
    // numbers. exp does not depend on it; the others lose up to half of their digits there.

    // The square root of norm_squared; domain_error where that is negative.
    [[nodiscard]] auto norm() const -> Result<double>
        requires std::same_as<S, double>;
    [[nodiscard]] auto plane() const -> Result<ElementPlane>
        requires std::same_as<S, double>;
    // The sum of x^k / k!. not_implemented in an elliptic plane when two or more coefficients of X are not 0
    // and the angle is above 2^20, where rounding loses the phase.
    [[nodiscard]] auto exp() const -> Result<CayleyDickson>
        requires std::same_as<S, double>;
    // The principal logarithm in the plane of x, with the angle in [0, pi]. A negative number has no plane:
    // its angle pi is put on the first e_i with a negative square. domain_error for 0, and in the planes that
    // are not elliptic unless x0 > 0 and norm_squared > 0, where the plane holds no logarithm;
    // not_implemented for x0 < 0 so near to the null cone that rounding decides between these.
    [[nodiscard]] auto log() const -> Result<CayleyDickson>
        requires std::same_as<S, double>;
    // exp(t log x); 0 to a positive power is 0, to a negative one division_by_zero, and x^0 = 1.
    // not_implemented for an angle above 2^20.
    [[nodiscard]] auto power(double t) const -> Result<CayleyDickson>
        requires std::same_as<S, double>;
    // domain_error for 0, and in the planes that are not elliptic unless norm_squared > 0.
    [[nodiscard]] auto polar() const -> Result<CayleyDicksonPolar>
        requires std::same_as<S, double>;
    // f(x) for an f with real Taylor coefficients, so that f(conj z) = conj f(z), by its values in the
    // plane of x: f(x0 + i r) in an elliptic plane, f(x0 +- r) in a hyperbolic one, and f and f' at x0 in a
    // parabolic one, f' from f(x0 + 2^-100 i). domain_error where f is not finite, or not real on the
    // real axis.
    [[nodiscard]] auto evaluate(const std::function<std::complex<double>(std::complex<double>)>& f) const
        -> Result<CayleyDickson>
        requires std::same_as<S, double>;

private:
    CayleyDickson(CayleyDicksonAlgebra algebra, std::vector<S> c) : algebra_(std::move(algebra)), c_(std::move(c)) {}
    [[nodiscard]] static auto zero_scalar() -> S;
    // Checks doubles and expands expressions.
    [[nodiscard]] static auto finished(const CayleyDicksonAlgebra& algebra, std::vector<S> c) -> Result<CayleyDickson>;

    CayleyDicksonAlgebra algebra_;
    std::vector<S> c_;
};

// x = modulus exp(angle axis). Elliptic: axis^2 = -1, angle in [0, pi], modulus > 0. Hyperbolic: axis^2 = 1,
// angle >= 0, and the modulus has the sign of x0. Parabolic: axis^2 = 0, the angle is the largest
// absolute value of a coefficient of X / x0, and the modulus is x0. A number has the axis e_i of log, or 0
// where the algebra has none.
struct CayleyDicksonPolar {
    ElementPlane plane = ElementPlane::elliptic;
    double modulus = 0.0;
    double angle = 0.0;
    CayleyDickson<double> axis;
};

// --- The types of nimblecas.quaternion ---------------------------------------------------------

[[nodiscard]] auto as_cayley_dickson(const Quaternion<BigRational>& q) -> Result<CayleyDickson<BigRational>>;
[[nodiscard]] auto as_cayley_dickson(const Quaternion<double>& q) -> Result<CayleyDickson<double>>;
[[nodiscard]] auto as_cayley_dickson(const Octonion& x) -> Result<CayleyDickson<BigRational>>;
// domain_error unless the algebra is that of the quaternions, or of the octonions, with every gamma = -1.
[[nodiscard]] auto as_quaternion(const CayleyDickson<BigRational>& x) -> Result<Quaternion<BigRational>>;
[[nodiscard]] auto as_quaternion(const CayleyDickson<double>& x) -> Result<Quaternion<double>>;
[[nodiscard]] auto as_octonion(const CayleyDickson<BigRational>& x) -> Result<Octonion>;

}  // namespace nimblecas
