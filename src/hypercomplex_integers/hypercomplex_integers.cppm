// NimbleCAS: integers among the complex numbers, quaternions and octonions, with division with remainder, and
// the formulas for products of sums of squares. Exact.
// @author Olumuyiwa Oluwasanmi
//
// Elements are those of nimblecas.cayley_dickson with every gamma = -1 and 1, 2 or 3 steps. An element of an
// algebra other than that of the ring is domain_error. Sides: a common right divisor d has a = x d.

export module nimblecas.hypercomplex_integers;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;

export namespace nimblecas {

enum class IntegerRing : std::uint8_t {
    gaussian,   // a + b i, whole a and b
    lipschitz,  // quaternions with whole coefficients
    hurwitz,    // quaternions with four whole coefficients or four halves of odd numbers
    gravesian,  // octonions with whole coefficients
    // Octonions whose coefficients are whole but for halves of odd numbers at one of these places: 0123, 0145, 0167, 0247,
    // 0256, 0346, 0357, their complements, or all eight. This is one of the seven maximal rings that hold the
    // gravesian ones, Kirmse's lattice with the places 0 and 1 exchanged; scaled by the root of 2 it is
    // the lattice E8.
    octavian
};

[[nodiscard]] auto is_integral(IntegerRing ring, const CayleyDickson<BigRational>& x) -> Result<bool>;
// Integers of the ring such that each of its integers is a sum of them with whole factors, in one way.
[[nodiscard]] auto integral_basis(IntegerRing ring) -> Result<std::vector<CayleyDickson<BigRational>>>;
// The integers x with norm_squared n: 4, 8, 24, 16 and 240 units for n = 1. not_implemented for n above 10000, 200
// and 5 in dimension 2, 4 and 8.
[[nodiscard]] auto integers_of_norm(IntegerRing ring, std::int64_t n) -> Result<std::vector<CayleyDickson<BigRational>>>;
// An integer of the ring at the least distance from x. |x - q|^2 is at most 1/2 for gaussian, hurwitz and octavian
// integers, 1 for lipschitz and 2 for gravesian ones.
[[nodiscard]] auto nearest_integer(IntegerRing ring, const CayleyDickson<BigRational>& x) -> Result<CayleyDickson<BigRational>>;

enum class DivisorSide : std::uint8_t { left, right };
struct IntegerDivision {
    CayleyDickson<BigRational> quotient;
    CayleyDickson<BigRational> remainder;
};
// a = q b + r for a divisor on the right, a = b q + r for one on the left, with the least norm of r: at most half of that
// of b for gaussian, hurwitz and octavian integers. domain_error where no q gives a smaller norm than that of b, which
// happens for lipschitz and gravesian integers, and for a or b outside of the ring; division_by_zero for b = 0.
[[nodiscard]] auto divide_integers(IntegerRing ring, const CayleyDickson<BigRational>& a, const CayleyDickson<BigRational>& b, DivisorSide side)
    -> Result<IntegerDivision>;
// A common divisor on that side that all others divide on that side; it is unique up to a unit on the other side.
// Gaussian and hurwitz integers only: not_implemented for the other rings, where such a divisor need not exist or
// the algorithm of Euclid does not find it. 0 for a = b = 0.
[[nodiscard]] auto greatest_common_divisor(IntegerRing ring, const CayleyDickson<BigRational>& a, const CayleyDickson<BigRational>& b, DivisorSide side)
    -> Result<CayleyDickson<BigRational>>;

// x = f_1 f_2 ... f_k u with hurwitz integers f_i whose norms are the primes of N(x) in increasing order, and a unit u.
struct HurwitzFactors {
    std::vector<CayleyDickson<BigRational>> primes;
    CayleyDickson<BigRational> unit;
};
// domain_error for 0 and for an x that is no hurwitz integer; not_converged where N(x) could not be factored.
[[nodiscard]] auto factor_hurwitz(const CayleyDickson<BigRational>& x) -> Result<HurwitzFactors>;

// --- Products of sums of squares ---------------------------------------------------------------

// A formula (x_1^2 + ... + x_r^2)(y_1^2 + ... + y_n^2) = z_1^2 + ... + z_n^2 with z = (x_1 A_1 + ... + x_r A_r) y is given by
// its n by n matrices A_i. It is one for all numbers x and y exactly when A_i' A_j + A_j' A_i = 2 delta_ij.
[[nodiscard]] auto is_square_formula(const std::vector<BigMatrix>& matrices) -> bool;
// The largest r for n squares, the number of Hurwitz and Radon: 8 d + 2^c for n = 2^(4 d + c) odd, c = 0 .. 3.
// domain_error for n < 1.
[[nodiscard]] auto hurwitz_radon_number(std::int64_t n) -> Result<std::int64_t>;
// Hurwitz's theorem: a product of two sums of n squares is one again by such a formula only for n = 1, 2, 4, 8.
[[nodiscard]] auto has_square_identity(std::int64_t n) -> Result<bool>;
// A formula with r = hurwitz_radon_number(n), by matrices with entries 0, 1 and -1; A_1 is the identity. For n = 1, 2, 4, 8 it is
// the product of numbers, complex numbers (Diophantus), quaternions (Euler) and octonions (Degen).
// not_implemented for n above 128.
[[nodiscard]] auto square_formula(std::int64_t n) -> Result<std::vector<BigMatrix>>;
// z for these x and y. domain_error for sizes that do not match.
[[nodiscard]] auto apply_square_formula(const std::vector<BigMatrix>& matrices, const std::vector<BigRational>& x, const std::vector<BigRational>& y)
    -> Result<std::vector<BigRational>>;

}  // namespace nimblecas
