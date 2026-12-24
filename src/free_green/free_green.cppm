// NimbleCAS Green functions of partial differential equations in all of space, in 1 to 100 dimensions.
// @author Olumuyiwa Oluwasanmi
//
// Convention: L G = delta at the origin, and at the time 0 with G = 0 before, for the L that is written at each function: -Delta, not Delta.
// Books with Delta G = delta have the other sign, and those with a factor 4 pi have G without 1 / (4 pi). Waves are outgoing for the time
// factor exp(-i w t): the operator -Delta - k^2 is -Delta + sigma with sigma = -k^2 and gives exp(i k r) / (4 pi r) in three dimensions.
//
// A kernel depends on r = |x - s| only, unless vectors are given. For every operator that is a function of Delta the kernels of n and n + 2
// dimensions are bound by dG_n / dr = -2 pi r G_(n+2), which gives all gradients. nimblecas.pde_analysis has the symbolic forms with proofs in
// 1 to 3 dimensions. Sources: Polyanin and Nazaikinskii, Handbook of Linear Partial Differential Equations (2nd ed.); Morse and Feshbach,
// Methods of Theoretical Physics, chapter 7; DLMF 10 for the functions of Bessel.
//
// Errors: domain_error for arguments outside the stated range or not finite, and at r = 0 where the kernel is infinite; overflow for a
// value beyond double; not_implemented where the functions of Bessel lose their digits.

export module nimblecas.free_green;

import std;
import nimblecas.core;
import nimblecas.linear_systems;

export namespace nimblecas::green {

// -Delta: -r / 2, -log(r) / (2 pi), 1 / (4 pi r), ..
[[nodiscard]] auto laplace_free(int dimension, double r) -> Result<double>;
// -Delta + sigma: (2 pi)^(-n/2) (k / r)^(n/2 - 1) K_(n/2 - 1)(k r) with k = sqrt(sigma), Re k >= 0. For sigma = 0 as laplace_free.
[[nodiscard]] auto helmholtz_free(int dimension, std::complex<double> sigma, double r) -> Result<std::complex<double>>;
// (-Delta + sigma)^power for sigma > 0, power > 0: the covariance of Matern.
[[nodiscard]] auto resolvent_power_free(int dimension, double power, double sigma, double r) -> Result<double>;
// (-Delta)^(alpha/2) for 0 < alpha < n: the potential of Riesz.
[[nodiscard]] auto riesz_free(int dimension, double alpha, double r) -> Result<double>;
// Delta^2: r^3 / 12, r^2 log(r) / (8 pi), -r / (8 pi), -log(r) / (8 pi^2), .. In the plane one may add a multiple of r^2.
[[nodiscard]] auto biharmonic_free(int dimension, double r) -> Result<double>;

// d/dt - D Delta for D > 0: (4 pi D t)^(-n/2) exp(-r^2 / (4 D t)), 0 for t <= 0 (domain_error for t = r = 0).
[[nodiscard]] auto heat_free(int dimension, double diffusivity, double t, double r) -> Result<double>;
// d/dt - i a Delta, a = hbar / (2 m), for t > 0; for t < 0 the conjugate, so that it is the propagator for both directions of time.
[[nodiscard]] auto schroedinger_free(int dimension, double a, double t, double r) -> Result<std::complex<double>>;

// (1/c^2) d^2/dt^2 + damping d/dt - Delta + mass in 1 to 3 dimensions: waves, and the equations of Klein and Gordon and of the telegraph.
struct WaveMedium {
    double speed = 1.0;    // > 0
    double damping = 0.0;  // >= 0
    double mass = 0.0;     // the square of a wave number, of any sign
};
// G = shell delta(t - r / c) + inside, where `inside` is 0 for r > c t.
struct RetardedValue {
    double shell = 0.0;
    double inside = 0.0;
};
[[nodiscard]] auto wave_free(int dimension, const WaveMedium& medium, double t, double r) -> Result<RetardedValue>;
// The field at the distance r and the time t of a source q(t) at the origin that has been 0 before t = 0, by quadrature.
[[nodiscard]] auto wave_of_source(int dimension, const WaveMedium& medium, const std::function<double(double)>& q, double t, double r) -> Result<double>;

// -D Delta u + v . grad u + sigma u with a constant velocity v; the size of x is the dimension.
[[nodiscard]] auto advection_free(double diffusivity, std::span<const double> velocity, double sigma, std::span<const double> x) -> Result<double>;
// -div(A grad u) + sigma u for a symmetric positive definite A.
[[nodiscard]] auto anisotropic_free(const lti::RealMatrix& a, std::complex<double> sigma, std::span<const double> x) -> Result<std::complex<double>>;

}  // namespace nimblecas::green
