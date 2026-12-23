// NimbleCAS Diophantine equations, Dirichlet characters and lattice reduction, all exact.
// @author Olumuyiwa Oluwasanmi
//
// Conventions: a Result<std::optional<T>> answers std::nullopt only when no solution exists;
// MathError::not_converged means a search ran out of budget (undecided). Sizes above the stated
// limits are refused with MathError::overflow.

export module nimblecas.diophantine;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas::diophantine {

// Rows of equal length.
using IntegerMatrix = std::vector<std::vector<BigInt>>;

// ---- Linear systems over Z --------------------------------------------------------------------
// At most 60 rows and 60 columns, entries below 2^256 in absolute value.

// H = U A with U unimodular and H the row Hermite normal form: echelon, pivots positive, the
// entries above a pivot in [0, pivot), zero rows last. The form is unique.
struct HermiteForm {
    IntegerMatrix form;
    IntegerMatrix transform;
    std::size_t rank{};
    auto operator==(const HermiteForm&) const -> bool = default;
};
[[nodiscard]] auto hermite_normal_form(const IntegerMatrix& a) -> Result<HermiteForm>;

// All integer solutions of A x = b: particular + the Z-span of the kernel basis.
struct LinearSolution {
    std::vector<BigInt> particular;
    IntegerMatrix kernel;  // one vector per row
    auto operator==(const LinearSolution&) const -> bool = default;
};
[[nodiscard]] auto solve_linear(const IntegerMatrix& a, const std::vector<BigInt>& b)
    -> Result<std::optional<LinearSolution>>;

// ---- Pell equations ---------------------------------------------------------------------------
// D is positive and not a square (domain_error otherwise), D <= 10^12, |N| <= 10^12. A continued
// fraction period above 100000 gives not_converged.

struct IntegerPoint {
    BigInt x;
    BigInt y;
    auto operator==(const IntegerPoint&) const -> bool = default;
};

// The least x, y > 0 with x^2 - D y^2 = 1.
[[nodiscard]] auto pell_fundamental(const BigInt& d) -> Result<IntegerPoint>;
// The least x, y > 0 with x^2 - D y^2 = -1; nullopt when there is none.
[[nodiscard]] auto pell_negative(const BigInt& d) -> Result<std::optional<IntegerPoint>>;

// x^2 - D y^2 = N. Every solution is +-(x_i + y_i sqrt D)(unit)^n for exactly one seed (x_i, y_i)
// and one n in Z. No seeds: no solutions. N = 0 has the single solution (0, 0), given as a seed.
struct PellSolutions {
    IntegerPoint unit;
    std::vector<IntegerPoint> seeds;
    auto operator==(const PellSolutions&) const -> bool = default;
};
[[nodiscard]] auto pell_general(const BigInt& d, const BigInt& n) -> Result<PellSolutions>;

// ---- The general binary quadratic equation ----------------------------------------------------
// a x^2 + b x y + c y^2 + d x + e y + f = 0 with coefficients of absolute value at most 10^4.

// x = x0 + x1 t + x2 t^2 and y likewise, for every integer t.
struct ParametricFamily {
    std::array<BigInt, 3> x;
    std::array<BigInt, 3> y;
    [[nodiscard]] auto at(const BigInt& t) const -> IntegerPoint;
    auto operator==(const ParametricFamily&) const -> bool = default;
};
// Solutions given through (X + Y sqrt D)(unit)^n, n in Z, for each seed (X, Y):
// y = (X - shift) / D and x = (Y - d - b y) / (2 a), after x and y were exchanged if `swapped`.
struct HyperbolicFamilies {
    BigInt discriminant;  // D = b^2 - 4 a c, positive and not a square
    IntegerPoint unit;
    std::vector<IntegerPoint> seeds;
    BigInt a, b, d, shift;
    bool swapped{};
    // The solution of seed `seed` and power n. domain_error for a bad index, overflow for |n| > 1000.
    [[nodiscard]] auto at(std::size_t seed, std::int64_t n) const -> Result<IntegerPoint>;
    auto operator==(const HyperbolicFamilies&) const -> bool = default;
};
// The solution set is the union of the points, the families and the hyperbolic families; every
// pair of integers when every_pair is set. All empty: there is no solution.
struct QuadraticSolutions {
    bool every_pair{};
    std::vector<IntegerPoint> points;
    std::vector<ParametricFamily> families;
    std::optional<HyperbolicFamilies> hyperbolic;
    auto operator==(const QuadraticSolutions&) const -> bool = default;
};
[[nodiscard]] auto solve_binary_quadratic(const BigInt& a, const BigInt& b, const BigInt& c,
                                          const BigInt& d, const BigInt& e, const BigInt& f)
    -> Result<QuadraticSolutions>;

// ---- Sums of squares --------------------------------------------------------------------------
// 0 <= n < 10^40 (domain_error below, overflow above). The squares are returned as non-negative
// roots in ascending order.

[[nodiscard]] auto sum_of_two_squares(const BigInt& n)
    -> Result<std::optional<std::array<BigInt, 2>>>;
[[nodiscard]] auto sum_of_three_squares(const BigInt& n)
    -> Result<std::optional<std::array<BigInt, 3>>>;
[[nodiscard]] auto sum_of_four_squares(const BigInt& n) -> Result<std::array<BigInt, 4>>;
// r_2(n) and r_4(n): the number of ordered representations with signs, n >= 1.
[[nodiscard]] auto two_squares_count(const BigInt& n) -> Result<BigInt>;
[[nodiscard]] auto four_squares_count(const BigInt& n) -> Result<BigInt>;

// ---- Pythagorean triples ----------------------------------------------------------------------

struct PythagoreanTriple {
    BigInt a, b, c;  // a^2 + b^2 = c^2
    auto operator==(const PythagoreanTriple&) const -> bool = default;
};
struct PythagoreanParameters {
    BigInt m, n, k;  // a = k (m^2 - n^2), b = 2 k m n, c = k (m^2 + n^2), or a and b exchanged
    auto operator==(const PythagoreanParameters&) const -> bool = default;
};
// The primitive triples with a odd, b even and c <= limit <= 10^6, in order of (c, a).
[[nodiscard]] auto primitive_pythagorean_triples(std::uint64_t limit)
    -> Result<std::vector<PythagoreanTriple>>;
// m > n >= 0 coprime and of opposite parity and k >= 1, for a triple of positive integers;
// nullopt when (a, b, c) is not one.
[[nodiscard]] auto pythagorean_parameters(const BigInt& a, const BigInt& b, const BigInt& c)
    -> Result<std::optional<PythagoreanParameters>>;

// ---- The coin problem -------------------------------------------------------------------------
// Positive coins, at most 1000 of them, the smallest at most 2^20 and the largest at most 2^40 (overflow).
// The Frobenius number and the gap count need gcd(coins) = 1 (domain_error otherwise).

// The largest integer that is not a non-negative combination; -1 when 1 is a coin.
[[nodiscard]] auto frobenius_number(const std::vector<std::uint64_t>& coins)
    -> Result<std::int64_t>;
// The number of non-negative integers that are not combinations.
[[nodiscard]] auto frobenius_gaps(const std::vector<std::uint64_t>& coins) -> Result<BigInt>;
// Multiplicities x_i >= 0 with sum x_i coins_i = n, or nullopt. Any gcd.
[[nodiscard]] auto coin_representation(const std::vector<std::uint64_t>& coins, std::uint64_t n)
    -> Result<std::optional<std::vector<std::uint64_t>>>;

// ---- Cyclotomic integers and Dirichlet characters ---------------------------------------------

// The coefficients of Phi_n from degree 0, 1 <= n <= 5000.
[[nodiscard]] auto cyclotomic_polynomial(std::uint64_t n) -> Result<std::vector<BigInt>>;

// An element of Z[zeta_m]: phi(m) coefficients on 1, zeta, ..., zeta^(phi(m)-1); m <= 5000.
struct CyclotomicInteger {
    std::uint64_t order{1};
    std::vector<BigInt> coefficients{BigInt{}};
    auto operator==(const CyclotomicInteger&) const -> bool = default;
};
// The sum of value[k] zeta_m^k over all k.
[[nodiscard]] auto cyclotomic_reduce(std::uint64_t order, const std::vector<BigInt>& values)
    -> Result<CyclotomicInteger>;
[[nodiscard]] auto cyclotomic_add(const CyclotomicInteger& a, const CyclotomicInteger& b)
    -> Result<CyclotomicInteger>;  // domain_error for different orders
[[nodiscard]] auto cyclotomic_multiply(const CyclotomicInteger& a, const CyclotomicInteger& b)
    -> Result<CyclotomicInteger>;
[[nodiscard]] auto cyclotomic_conjugate(const CyclotomicInteger& a) -> Result<CyclotomicInteger>;

// A character modulo q <= 5000: chi(a) = zeta_L^(exponent[a]) with L = root_order, the exponent
// of the unit group, and nullopt where chi(a) = 0.
struct DirichletCharacter {
    std::uint64_t modulus{1};
    std::uint64_t root_order{1};
    std::vector<std::optional<std::uint64_t>> exponents;
    auto operator==(const DirichletCharacter&) const -> bool = default;
};
// The index-th of the phi(q) characters; index 0 is the principal one.
[[nodiscard]] auto dirichlet_character(std::uint64_t q, std::uint64_t index)
    -> Result<DirichletCharacter>;
// The exponent of chi(n), nullopt where chi(n) = 0. domain_error for a malformed character.
[[nodiscard]] auto character_value(const DirichletCharacter& chi, const BigInt& n)
    -> Result<std::optional<std::uint64_t>>;
[[nodiscard]] auto character_order(const DirichletCharacter& chi) -> Result<std::uint64_t>;
// The least modulus that chi comes from.
[[nodiscard]] auto character_conductor(const DirichletCharacter& chi) -> Result<std::uint64_t>;
// sum over a mod q of chi(a) zeta_q^(a n), in Z[zeta_lcm(L, q)]; overflow above order 5000.
[[nodiscard]] auto gauss_sum(const DirichletCharacter& chi, const BigInt& n)
    -> Result<CyclotomicInteger>;

// ---- Lattices ---------------------------------------------------------------------------------
// A basis is given by its rows, which must be linearly independent (domain_error): at most 30 of
// them in dimension at most 30, entries below 2^256.

// LLL reduction with exact rationals, 1/4 < delta <= 1.
[[nodiscard]] auto lll_reduce(const IntegerMatrix& basis, const BigRational& delta)
    -> Result<IntegerMatrix>;
[[nodiscard]] auto lll_reduce(const IntegerMatrix& basis) -> Result<IntegerMatrix>;  // delta 3/4
// Size reduced and satisfying the Lovasz condition.
[[nodiscard]] auto is_lll_reduced(const IntegerMatrix& basis, const BigRational& delta)
    -> Result<bool>;
// A shortest non-zero vector, by enumeration; rank at most 10, not_converged after 10^6 nodes.
[[nodiscard]] auto shortest_vector(const IntegerMatrix& basis) -> Result<std::vector<BigInt>>;

}  // namespace nimblecas::diophantine
