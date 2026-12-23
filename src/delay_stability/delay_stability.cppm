// Characteristic roots and stability of linear delay equations with constant coefficients.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.delay_stability;

import std;
import nimblecas.core;
import nimblecas.eigensolve;

export namespace nimblecas {

struct DelayTerm {
    double delay;  // above 0
    DenseMatrix matrix;
};
// y'(t) = instant y(t) + the sum of matrix y(t - delay) over late + the sum of matrix y'(t - delay) over late_slopes.
struct LinearDelaySystem {
    DenseMatrix instant;
    std::vector<DelayTerm> late;
    std::vector<DelayTerm> late_slopes = {};
};

// z I - instant - the sum of exp(-z delay) matrix - the sum of z exp(-z delay) matrix. exp(z t) v solves the equation
// when this matrix takes v to 0, and z is then a characteristic root.
//
// For all functions domain_error when the matrices are not square, finite and of one size, or a delay is not positive and
// finite. overflow when an exponential is too large.
[[nodiscard]] auto delay_characteristic(const LinearDelaySystem& system, ComplexDouble z) -> Result<DenseMatrix>;

struct DelayRoot {
    ComplexDouble value;
    std::size_t multiplicity;  // as a zero of the determinant
    double residual;           // the smallest singular value of the characteristic matrix there, over the size of its terms and 1 / delay
};
// Every characteristic root with real part at least `from`, the rightmost first, of a conjugate pair the one with the
// positive imaginary part first. The eigenvalues of the generator, discretized at Chebyshev points, are corrected by
// Newton's method; a multiple root is the mean of its cluster. The number of roots is compared with the turns of the
// determinant round the region that can hold them, which is evidence and not a proof, because the determinant is
// sampled.
//
// not_implemented for a size above 12, for more than 60 roots or a region that needs too fine a discretization, and for a
// neutral equation when the norms |matrix| exp(-from delay) of late_slopes add up to 0.98 or more, where there may be
// infinitely many roots; not_converged when the counts differ, and for different roots
// closer than about 1e-4 (1 + |z|).
[[nodiscard]] auto delay_roots(const LinearDelaySystem& system, double from) -> Result<std::vector<DelayRoot>>;

struct DelayStability {
    std::optional<bool> stable;    // all solutions tend to 0; nothing when a root is within 1e-8 of the imaginary axis
    double abscissa;               // the largest real part of a root
    bool attained;                 // false: no root was found, and abscissa is only an upper bound
    std::vector<DelayRoot> roots;  // those with this real part, to 1e-6
};
// Refusals as for delay_roots, a neutral equation being refused when the norms of late_slopes add up to 0.98 or more.
[[nodiscard]] auto delay_stability(const LinearDelaySystem& system) -> Result<DelayStability>;

}  // namespace nimblecas
