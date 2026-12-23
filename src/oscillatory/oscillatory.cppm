// Integrals of oscillating functions, whose cost does not grow with the frequency.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.oscillatory;

import std;
import nimblecas.core;
import nimblecas.quadrature;

export namespace nimblecas {

struct OscillatoryResult {
    std::complex<double> value;
    double error;  // estimated, absolute
    std::size_t evaluations;  // of the amplitude; the phase is evaluated as often
};

// The integral of amplitude(x) exp(i phase(x)) over finite [a, b], by adaptive Levin collocation. The
// real and imaginary parts are the integrals with the cosine and the sine of the phase. Both
// functions must be smooth between the breakpoints, but the amplitude may have an integrable
// singularity at a limit or a breakpoint, where it is never evaluated. Points where the phase is
// stationary need no special care. The rounding of the phase, about 1e-16 |phase|, is in the error, and
// can make a tolerance unreachable.
// Errors as for `integrate_adaptive`: domain_error for bad options, infinite limits or values that are
// not finite; not_converged when the tolerance is not met.
[[nodiscard]] auto integrate_oscillatory(const Integrand& amplitude, const Integrand& phase, double a, double b,
                                         const QuadratureOptions& options = {}) -> Result<OscillatoryResult>;

enum class OscillatingKernel : std::uint8_t { cosine, sine, bessel_j };

struct Oscillation {
    double frequency;  // the kernel is evaluated at frequency * x
    OscillatingKernel kernel = OscillatingKernel::cosine;
    double order = 0.0;  // of the Bessel function, in [0, 100]; 0 for the others
};

// The integral of f(x) K(frequency x) from a to b, either of which may be infinite: Fourier and Hankel
// integrals, also when f falls so slowly that the integral converges only by cancellation. f must
// tend to 0 there (for a Bessel kernel, grow slower than sqrt(x)) and be smooth beyond the last
// breakpoint; a function that oscillates itself is refused or needs `integrate_oscillatory`. Beyond
// the last breakpoint the integral is summed over half periods, and the sum is accelerated.
// domain_error as above, for a Bessel kernel with a frequency that is not positive or a negative limit,
// and for an order outside its range. With frequency 0 the sine gives 0 and f is not evaluated.
[[nodiscard]] auto integrate_fourier(const Integrand& f, const Oscillation& oscillation, double a, double b,
                                     const QuadratureOptions& options = {}) -> Result<QuadratureResult>;

}  // namespace nimblecas
