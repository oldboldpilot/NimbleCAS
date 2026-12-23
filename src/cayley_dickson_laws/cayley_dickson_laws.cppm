// NimbleCAS: which laws a Cayley-Dickson algebra obeys, its zero divisors, annihilators, centre, nucleus
// and derivations.
// @author Olumuyiwa Oluwasanmi
//
// The algebras and the numbering of their basis are those of nimblecas.cayley_dickson. All results are
// exact. Where a law fails, the report has elements that break it; where it holds, the reason says
// whether it was checked on the basis, which proves it, or follows from a theorem.

export module nimblecas.cayley_dickson_laws;

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;

export namespace nimblecas {

inline constexpr std::size_t kMaxLawDimension = 64;  // for all functions here but algebra_law

// The numbers that the coefficients range over. x^2 = 2 has a root in one and not in the other, so
// orders, division and composition can depend on it.
enum class CoefficientField : std::uint8_t { rational, real };

enum class AlgebraLaw : std::uint8_t {
    ordered,            // an order that addition and multiplication by positive elements keep
    commutative,        // x y = y x
    associative,        // (x y) z = x (y z)
    alternative,        // (x x) y = x (x y) and (y x) x = y (x x)
    flexible,           // (x y) x = x (y x)
    moufang,            // z (x (z y)) = ((z x) z) y
    power_associative,  // the powers of an element need no brackets
    composition,        // N(x y) = N(x) N(y) for N(x) = x conj(x)
    division            // x y = 0 only for x = 0 or y = 0
};

struct LawReport {
    AlgebraLaw law = AlgebraLaw::ordered;
    bool holds = false;
    // The elements x, y, z of the law for which it fails, for an order a nonzero x whose square is a negative number or
    // two nonzero elements with product 0. Empty where the law holds, and in the rare case that none was
    // found: reason says why the law fails.
    std::vector<CayleyDickson<BigRational>> counterexample;
    std::string reason;
};
// not_converged when the decision over the rationals needs a factorization that was not found.
[[nodiscard]] auto algebra_law(const CayleyDicksonAlgebra& algebra, AlgebraLaw law, CoefficientField field = CoefficientField::rational)
    -> Result<LawReport>;
// All of them, in the order of AlgebraLaw.
[[nodiscard]] auto algebra_laws(const CayleyDicksonAlgebra& algebra, CoefficientField field = CoefficientField::rational)
    -> Result<std::vector<LawReport>>;

// --- Zero divisors ------------------------------------------------------------------------------

struct ZeroProduct {  // x y = 0
    CayleyDickson<BigRational> x;
    CayleyDickson<BigRational> y;
};
// All x = e_a + r e_b, y = e_c + s e_d with a < b, c < d, rational r and s other than 0, and x y = 0, by a, b, c, r.
// For sedenions 336: 84 elements x, r = 1 or -1 on 42 pairs of units, with 4 partners y each. The 84
// quadruples of the literature are those with r = 1 up to exchange of x and y.
[[nodiscard]] auto basis_zero_products(const CayleyDicksonAlgebra& algebra) -> Result<std::vector<ZeroProduct>>;

// A basis of the y with x y = 0, and of the y with y x = 0; empty when x is no zero divisor. For real algebras
// with all gammas -1 and x without e_0 the dimension is a multiple of 4 (Moreno).
[[nodiscard]] auto left_annihilator(const CayleyDickson<BigRational>& x) -> Result<std::vector<CayleyDickson<BigRational>>>;
[[nodiscard]] auto right_annihilator(const CayleyDickson<BigRational>& x) -> Result<std::vector<CayleyDickson<BigRational>>>;

// --- Structure ----------------------------------------------------------------------------------

// The i for which e_i associates with all elements in every place, and those for which it also commutes with
// all: these e_i span the nucleus and the centre.
[[nodiscard]] auto nucleus_units(const CayleyDicksonAlgebra& algebra) -> Result<std::vector<std::size_t>>;
[[nodiscard]] auto centre_units(const CayleyDicksonAlgebra& algebra) -> Result<std::vector<std::size_t>>;

// A basis of the derivations, the linear maps D with D(x y) = D(x) y + x D(y), as matrices on columns of
// coefficients. They form a Lie algebra under the commutator, of dimension 0, 0, 3 for numbers, complex numbers and
// quaternions, and 14 from the octonions on: G2 or its split form.
[[nodiscard]] auto derivations(const CayleyDicksonAlgebra& algebra) -> Result<std::vector<BigMatrix>>;
// domain_error for a matrix of another size.
[[nodiscard]] auto is_derivation(const CayleyDicksonAlgebra& algebra, const BigMatrix& map) -> Result<bool>;
// Whether the map is invertible and f(x y) = f(x) f(y).
[[nodiscard]] auto is_automorphism(const CayleyDicksonAlgebra& algebra, const BigMatrix& map) -> Result<bool>;

}  // namespace nimblecas
