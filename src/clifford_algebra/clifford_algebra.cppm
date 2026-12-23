// NimbleCAS Clifford algebras of any quadratic form over the rationals, with coefficients that are exact, double or
// symbolic.
// @author Olumuyiwa Oluwasanmi
//
// Generators e_1 .. e_n, n <= 12, with e_i e_j + e_j e_i = 2 g_ij for a symmetric matrix g that need not be diagonal nor
// invertible: v^2 = g(v, v). A basis blade is a bitmask, bit k-1 for e_k, and stands for the OUTER product of its
// generators in increasing order; where g is diagonal that is also their product. So grades, the outer
// product, the reverse and the complements do not depend on g. nimblecas.hypercomplex has the class Multivector for
// diagonal forms with 1, -1 and 0 over the rationals, in up to 16 dimensions.
//
// Doubles are finite: a NaN or infinity from a caller is domain_error, a result out of range is overflow. Expr
// coefficients are expanded. Elements of different algebras are domain_error.

export module nimblecas.clifford_algebra;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.hypercomplex;
import nimblecas.symbolic;

export namespace nimblecas {

class CliffordAlgebra {
public:
    static constexpr std::size_t kMaxGenerators = 12;

    CliffordAlgebra() = default;  // no generators: the numbers

    // e_i^2 = 1 for the first p, -1 for the next q and 0 for the last r. domain_error for more than kMaxGenerators.
    [[nodiscard]] static auto make(Signature signature) -> Result<CliffordAlgebra>;
    // g by rows. domain_error unless it is square, symmetric and of order at most kMaxGenerators.
    [[nodiscard]] static auto from_form(std::vector<std::vector<BigRational>> g) -> Result<CliffordAlgebra>;

    [[nodiscard]] auto generators() const -> std::size_t { return form_.size(); }
    [[nodiscard]] auto dimension() const -> std::size_t { return std::size_t{1} << form_.size(); }
    [[nodiscard]] auto form() const -> const std::vector<std::vector<BigRational>>& { return form_; }
    [[nodiscard]] auto is_diagonal() const -> bool { return diagonal_; }
    // The numbers of positive, negative and zero squares of an orthogonal basis (Sylvester).
    [[nodiscard]] auto signature() const -> Signature;
    // det g.
    [[nodiscard]] auto determinant() const -> BigRational;

    [[nodiscard]] auto operator==(const CliffordAlgebra&) const -> bool = default;

private:
    explicit CliffordAlgebra(std::vector<std::vector<BigRational>> form);

    std::vector<std::vector<BigRational>> form_;
    bool diagonal_ = true;
};

template <class S>
concept CliffordScalar = std::same_as<S, double> || std::same_as<S, BigRational> || std::same_as<S, Expr>;

template <CliffordScalar S>
class CliffordElement {
public:
    static constexpr std::size_t kMaxInverseGenerators = 8;

    CliffordElement() : c_(1, zero_scalar()) {}  // the number 0

    // One coefficient for each of the 2^n blades.
    [[nodiscard]] static auto make(CliffordAlgebra algebra, std::vector<S> coefficients) -> Result<CliffordElement>;
    [[nodiscard]] static auto from_terms(CliffordAlgebra algebra, const std::map<std::uint32_t, S>& terms) -> Result<CliffordElement>;
    [[nodiscard]] static auto scalar(CliffordAlgebra algebra, S value) -> Result<CliffordElement>;
    // e_k, 1 <= k <= n.
    [[nodiscard]] static auto generator(CliffordAlgebra algebra, std::size_t k) -> Result<CliffordElement>;
    // The sum of components[k-1] e_k.
    [[nodiscard]] static auto vector(CliffordAlgebra algebra, const std::vector<S>& components) -> Result<CliffordElement>;
    // I = e_1 ^ ... ^ e_n.
    [[nodiscard]] static auto pseudoscalar(CliffordAlgebra algebra) -> Result<CliffordElement>;

    [[nodiscard]] auto algebra() const -> const CliffordAlgebra& { return algebra_; }
    [[nodiscard]] auto coefficients() const -> const std::vector<S>& { return c_; }
    // domain_error for a mask with a bit beyond n.
    [[nodiscard]] auto coefficient(std::uint32_t mask) const -> Result<S>;
    [[nodiscard]] auto is_zero() const -> bool;
    [[nodiscard]] auto operator==(const CliffordElement& o) const -> bool;
    // "3 - e1 + 2 e12"; beyond nine generators a blade is written e(1,10).
    [[nodiscard]] auto to_string() const -> std::string;

    [[nodiscard]] auto add(const CliffordElement& o) const -> Result<CliffordElement>;
    [[nodiscard]] auto subtract(const CliffordElement& o) const -> Result<CliffordElement>;
    [[nodiscard]] auto scale(const S& s) const -> Result<CliffordElement>;
    [[nodiscard]] auto negate() const -> Result<CliffordElement>;

    // The product of the algebra.
    [[nodiscard]] auto multiply(const CliffordElement& o) const -> Result<CliffordElement>;
    [[nodiscard]] auto outer(const CliffordElement& o) const -> Result<CliffordElement>;
    // <A_r B_s> of grade s - r, 0 for r > s, and of grade r - s, 0 for r < s.
    [[nodiscard]] auto left_contraction(const CliffordElement& o) const -> Result<CliffordElement>;
    [[nodiscard]] auto right_contraction(const CliffordElement& o) const -> Result<CliffordElement>;
    // The grade 0 part of the product.
    [[nodiscard]] auto scalar_product(const CliffordElement& o) const -> Result<S>;
    // (A B - B A) / 2. For a bivector A it keeps the grade of B.
    [[nodiscard]] auto commutator_product(const CliffordElement& o) const -> Result<CliffordElement>;
    // The outer product of complements: complement(A v B) = complement(A) ^ complement(B). For blades that span the space
    // together it is their intersection. Defined for every form.
    [[nodiscard]] auto regressive(const CliffordElement& o) const -> Result<CliffordElement>;

    [[nodiscard]] auto reverse() const -> Result<CliffordElement>;             // (-1)^(k(k-1)/2) on grade k
    [[nodiscard]] auto grade_involution() const -> Result<CliffordElement>;    // (-1)^k
    [[nodiscard]] auto clifford_conjugate() const -> Result<CliffordElement>;  // (-1)^(k(k+1)/2)
    [[nodiscard]] auto grade(std::size_t k) const -> Result<CliffordElement>;  // the part of grade k; 0 for k > n
    [[nodiscard]] auto even_part() const -> Result<CliffordElement>;
    // The grades with a coefficient that is not 0.
    [[nodiscard]] auto grades() const -> std::vector<std::size_t>;

    // blade ^ complement(blade) = I, and left_complement(blade) ^ blade = I.
    [[nodiscard]] auto complement() const -> Result<CliffordElement>;
    [[nodiscard]] auto left_complement() const -> Result<CliffordElement>;
    // The left contraction on I^-1. domain_error where det g = 0: I has no inverse then.
    [[nodiscard]] auto dual() const -> Result<CliffordElement>;

    // The coefficients c_0 .. c_N, c_N = 1, of the characteristic polynomial of x -> A x on a module of dimension
    // N = 2^ceil(n/2), by the algorithm of Faddeev and LeVerrier inside of the algebra (Shirokov, arXiv:2005.04015,
    // theorem 4). A is a root of it. For n > 0 c_0 is the determinant of A, which is multiplicative.
    // not_implemented for n > kMaxInverseGenerators.
    [[nodiscard]] auto characteristic_polynomial() const -> Result<std::vector<S>>;
    // The inverse on both sides, for any form. division_by_zero where there is none (for double: none to working precision);
    // for Expr the determinant is taken not to be 0 unless it is 0 for all values. not_implemented for n > kMaxInverseGenerators
    // unless A times its reverse or Clifford conjugate is a number.
    [[nodiscard]] auto inverse() const -> Result<CliffordElement>;
    // |exponent| above 1024 is not_implemented.
    [[nodiscard]] auto pow(std::int64_t exponent) const -> Result<CliffordElement>;

    // The linear map of the vectors with e_k -> images[k-1], vectors of the algebra of the images, extended to outer
    // products. Where it keeps the form, g(f(v), f(w)) = g(v, w), it is also a map of the products. domain_error for
    // another number of images, for images of different algebras, or that are not vectors.
    [[nodiscard]] auto outermorphism(const std::vector<CliffordElement>& images) const -> Result<CliffordElement>;

    // The sum of A^k / k!, with an error of a few units in the last place of the exponential of the sum of the absolute
    // values of the coefficients. not_implemented where that sum, times the size of the form, is above 500.
    [[nodiscard]] auto exp() const -> Result<CliffordElement>
        requires std::same_as<S, double>;

private:
    CliffordElement(CliffordAlgebra algebra, std::vector<S> c) : algebra_(std::move(algebra)), c_(std::move(c)) {}
    [[nodiscard]] static auto zero_scalar() -> S;
    [[nodiscard]] static auto finished(const CliffordAlgebra& algebra, std::vector<S> c) -> Result<CliffordElement>;

    CliffordAlgebra algebra_;
    std::vector<S> c_;
};

// To and from the class of nimblecas.hypercomplex. domain_error for more than 12 generators, and unless g is diagonal with
// ones, then minus ones, then zeros.
[[nodiscard]] auto as_clifford_element(const Multivector& a) -> Result<CliffordElement<BigRational>>;
[[nodiscard]] auto as_multivector(const CliffordElement<BigRational>& a) -> Result<Multivector>;

}  // namespace nimblecas
