// NimbleCAS: all complex zeros of a polynomial with rational complex coefficients, with any number of digits, their multiplicity and a proof for each,
// and on which side of the unit circle they lie, exactly.
// @author Olumuyiwa Oluwasanmi
//
// Multiple zeros are taken apart exactly first. For the simple zeros the iteration of Aberth gives points z_1, .., z_n, and the discs about them with the
// radii n |p(z_i)| / |a product of the z_i - z_j| hold all zeros, one each where they do not meet (D. Braess and K. Hadeler 1973,
// Simultaneous inclusion of the zeros of a polynomial). All of it is ball arithmetic, repeated with more bits until the discs are small enough.
//
// A zero on the circle cannot be told by its digits. But then it is a zero of the polynomial with the zeros 1 / conj(z) too, whose common part with p
// is found exactly; and a zero of that whose disc meets the circle, far from the other discs, is its own mirror image and on the circle.
//
// nimblecas.certified_roots does the same for coefficients in double precision.

export module nimblecas.polynomial_zeros;

import std;
import nimblecas.core;
import nimblecas.big_complex;
import nimblecas.exact_complex;

export namespace nimblecas {

struct PolynomialZero {
    balls::ComplexBall at;  // holds this zero and no other one
    std::int64_t multiplicity = 1;
};
// In ascending order of the real part, then of the imaginary part, as far as the balls tell them apart. The radius of each is at most
// 2^-prec max(1, |z|). Rational zeros are not exact, but for 0. domain_error for the polynomial 0 and prec < 2; not_implemented for a degree above 150 and
// prec > 10000; not_converged where the zeros are not told apart with 60000 bits.
[[nodiscard]] auto polynomial_zeros(const ExactComplexPoly& p, std::int64_t prec) -> Result<std::vector<PolynomialZero>>;

// The proof alone, for approximations of the zeros from elsewhere, as many as the degree and all different: discs about the middles of the points, with one
// zero of p in each, more than 8 (r_i + r_j) apart. domain_error for another number of points, not_converged where the discs are not that far apart, as for
// multiple zeros and poor approximations.
[[nodiscard]] auto zero_discs(const ExactComplexPoly& p, const std::vector<balls::ComplexBall>& points) -> Result<std::vector<balls::ComplexBall>>;

struct ZerosByCircle {
    std::vector<PolynomialZero> inside;   // |z| < 1
    std::vector<PolynomialZero> on;       // |z| = 1, exactly
    std::vector<PolynomialZero> outside;  // |z| > 1
};
[[nodiscard]] auto zeros_by_circle(const ExactComplexPoly& p, std::int64_t prec) -> Result<ZerosByCircle>;

// p = inside * rest, with leading coefficient 1 and all zeros of p in |z| < 1 for the first. In general its coefficients are not rational: then nothing, and that is
// proved. The errors of zeros_by_circle.
[[nodiscard]] auto inside_factor(const ExactComplexPoly& p) -> Result<std::optional<ExactComplexPoly>>;

}  // namespace nimblecas
