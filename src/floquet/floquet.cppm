// Floquet theory of periodic linear systems, Hill and Mathieu equations, and the multipliers of
// periodic orbits.
// @author Olumuyiwa Oluwasanmi
//
// Everything here is double precision. A stability verdict is a statement about the computed
// monodromy matrix and its estimated error, not a proof: it is `undecided` whenever a perturbation
// of the size of that error could move a multiplier across the unit circle.
//
// Errors:
//   domain_error     bad input: a size, a non-finite value, a period that is not positive
//   undefined_value  the coefficient or the vector field is not finite
//   overflow         the solution or a result does not fit in a double
//   not_converged    an integration or an iteration ran out of steps, or a result failed its check
//   not_implemented  a dimension above max_floquet_dimension

export module nimblecas.floquet;

import std;
import nimblecas.core;
import nimblecas.odesolve;

export namespace nimblecas {

inline constexpr std::size_t max_floquet_dimension = 32;

// The n * n values of A(t), row by row, into a span of that size.
using PeriodicCoefficient = std::function<Result<void>(double t, std::span<double> a)>;

struct MonodromyOptions {
    double tolerance = 1e-11;  // relative local tolerance of the integration
    // 0: an adaptive integrator of order 8. Otherwise the symplectic Gauss method of order 6 with
    // that many steps in a period, which keeps M^T J M = J for a Hamiltonian system.
    std::size_t symplectic_steps = 0;
    std::size_t max_steps = 200'000;
};

// M = Phi(T), where Phi' = A(t) Phi and Phi(0) = I.
class Monodromy {
public:
    Monodromy(std::size_t dimension, double period, std::vector<double> matrix, double error,
              double trace_integral, OdeSolution solution)
        : dimension_(dimension),
          period_(period),
          matrix_(std::move(matrix)),
          error_(error),
          trace_integral_(trace_integral),
          solution_(std::move(solution)) {}
    [[nodiscard]] auto dimension() const -> std::size_t { return dimension_; }
    [[nodiscard]] auto period() const -> double { return period_; }
    [[nodiscard]] auto matrix() const -> std::span<const double> { return matrix_; }  // row by row
    // An estimate, not a bound, of the Frobenius norm of the error of matrix(): its change between
    // two accuracies, plus rounding.
    [[nodiscard]] auto error_estimate() const -> double { return error_; }
    // The integral of tr A over a period: det M is its exponential (Liouville).
    [[nodiscard]] auto trace_integral() const -> double { return trace_integral_; }
    // |det M * exp(-trace_integral()) - 1|; overflow or undefined_value if det M cannot be formed.
    [[nodiscard]] auto liouville_defect() const -> Result<double>;
    // Phi(t) for t in [0, period()].
    [[nodiscard]] auto fundamental(double t) const -> Result<std::vector<double>>;

private:
    std::size_t dimension_;
    double period_;
    std::vector<double> matrix_;
    double error_;
    double trace_integral_;
    OdeSolution solution_;
};

[[nodiscard]] auto monodromy(const PeriodicCoefficient& a, std::size_t dimension, double period,
                             const MonodromyOptions& options = {}) -> Result<Monodromy>;

// The principal fundamental matrix Phi(t, t0), row by row: Phi' = A(t) Phi, Phi(t0, t0) = I. t may
// lie before t0.
[[nodiscard]] auto principal_fundamental_matrix(const PeriodicCoefficient& a, std::size_t dimension,
                                                double t0, double t,
                                                const MonodromyOptions& options = {})
    -> Result<std::vector<double>>;

// The Frobenius norm of M^T J M - J with J = [[0, I], [-I, 0]], the state being (q, p).
// domain_error for an odd dimension.
[[nodiscard]] auto symplectic_defect(std::span<const double> m, std::size_t dimension)
    -> Result<double>;

// The eigenvalues of M, the largest modulus first.
[[nodiscard]] auto floquet_multipliers(std::span<const double> m, std::size_t dimension)
    -> Result<std::vector<std::complex<double>>>;

// log(mu) / period with the imaginary part in (-pi / period, pi / period]. domain_error for a zero
// multiplier or a period that is not positive.
[[nodiscard]] auto floquet_exponents(std::span<const std::complex<double>> multipliers,
                                     double period) -> Result<std::vector<std::complex<double>>>;

enum class FloquetStability : std::uint8_t {
    asymptotically_stable,  // every multiplier inside the unit circle
    unstable,               // some multiplier outside it
    undecided,              // the error estimate does not separate the multipliers from the circle
};

struct FloquetVerdict {
    FloquetStability stability;
    double spectral_radius;
    std::size_t inside;   // multipliers of modulus < 1 and > 1; meaningful unless undecided
    std::size_t outside;
    bool circle_separated;  // no matrix within `error` of M has an eigenvalue on the unit circle
};

// `error` bounds the Frobenius norm of the error of m. One multiplier outside the circle beyond
// doubt gives unstable even if others sit on it; a multiplier on the circle otherwise gives
// undecided, a stable centre included, because the linear part cannot settle it.
[[nodiscard]] auto floquet_stability(std::span<const double> m, std::size_t dimension, double error)
    -> Result<FloquetVerdict>;

// Phi(t) = P(t) exp(R t) with R real and P of period `period_multiple` * T: 1 when M has no real
// negative multiplier, else 2.
class FloquetFactorisation {
public:
    FloquetFactorisation(Monodromy solution, std::vector<double> exponent, std::size_t multiple,
                         std::vector<double> half_turn, double residual)
        : solution_(std::move(solution)),
          exponent_(std::move(exponent)),
          multiple_(multiple),
          half_turn_(std::move(half_turn)),
          residual_(residual) {}
    [[nodiscard]] auto exponent_matrix() const -> std::span<const double> { return exponent_; }  // R
    [[nodiscard]] auto period_multiple() const -> std::size_t { return multiple_; }
    // ||exp(k T R) - M^k|| / ||M^k|| with k = period_multiple().
    [[nodiscard]] auto residual() const -> double { return residual_; }
    // P(t), for any finite t.
    [[nodiscard]] auto periodic_factor(double t) const -> Result<std::vector<double>>;

private:
    Monodromy solution_;
    std::vector<double> exponent_;
    std::size_t multiple_;
    std::vector<double> half_turn_;  // M exp(-T R): the identity, or a reflection when multiple is 2
    double residual_;
};

// not_converged if exp(k T R) does not reproduce M^k to 1e-6 relative, as for a matrix too close to
// singular; domain_error for a singular M.
[[nodiscard]] auto floquet_factorisation(const Monodromy& solution) -> Result<FloquetFactorisation>;

// Phi(t) = P(t) exp(B t) with P of period T and B complex, which exists for every monodromy matrix.
class ComplexFloquetFactorisation {
public:
    ComplexFloquetFactorisation(Monodromy solution, std::vector<std::complex<double>> exponent,
                                double residual)
        : solution_(std::move(solution)), exponent_(std::move(exponent)), residual_(residual) {}
    [[nodiscard]] auto exponent_matrix() const -> std::span<const std::complex<double>> {  // B
        return exponent_;
    }
    [[nodiscard]] auto residual() const -> double { return residual_; }  // ||exp(TB) - M|| / ||M||
    [[nodiscard]] auto periodic_factor(double t) const -> Result<std::vector<std::complex<double>>>;

private:
    Monodromy solution_;
    std::vector<std::complex<double>> exponent_;
    double residual_;
};

// The errors of floquet_factorisation.
[[nodiscard]] auto complex_floquet_factorisation(const Monodromy& solution)
    -> Result<ComplexFloquetFactorisation>;

// --- Hamiltonian systems ------------------------------------------------------

struct HamiltonianMultiplier {
    std::complex<double> value;
    // For a simple multiplier on the unit circle, the sign of i v^H J v for its eigenvector v, with
    // J = [[0, I], [-I, 0]] (Krein signature); 0 off the circle or where the form vanishes.
    int krein_signature;
    bool on_circle;  // to within the error and the condition of the multiplier
};

enum class HamiltonianStability : std::uint8_t {
    strongly_stable,  // bounded, and so is every nearby symplectic matrix (Krein)
    unstable,         // a multiplier outside the circle
    undecided,        // multipliers of opposite signature too close, or repeated
};

struct HamiltonianSpectrum {
    std::vector<HamiltonianMultiplier> multipliers;
    double reciprocal_defect;  // the largest distance from 1 of mu times its best partner
    HamiltonianStability stability;
};

// For a matrix that is symplectic in exact arithmetic (domain_error if its symplectic_defect is
// not explained by `error`, or for an odd dimension). A floating-point verdict, not a proof.
[[nodiscard]] auto hamiltonian_spectrum(std::span<const double> m, std::size_t dimension,
                                        double error) -> Result<HamiltonianSpectrum>;

// --- Hill's equation y'' + q(t) y = 0 ----------------------------------------

using ScalarPeriodic = std::function<Result<double>(double t)>;

enum class HillStability : std::uint8_t {
    stable,     // |trace| < 2 beyond the error: every solution is bounded
    unstable,   // |trace| > 2 beyond the error: some solution grows exponentially
    undecided,  // |trace| = 2 to within the error: the edge of a tongue, or a coexistence point
};

struct HillResult {
    double discriminant;  // trace of the monodromy matrix
    double error_estimate;
    double wronskian_defect;  // |det M - 1|
    HillStability stability;
};

[[nodiscard]] auto hill_discriminant(const ScalarPeriodic& q, double period,
                                     const MonodromyOptions& options = {}) -> Result<HillResult>;

// y'' + (a + 2 sum theta[k] cos(2 (k + 1) x)) y = 0 by Hill's infinite determinant truncated to
// harmonics |m| <= size (Whittaker and Watson 19.42), without integrating. The result is the
// discriminant over the period pi; its error estimate compares two truncations. domain_error when
// a is within 1e-6 of (2 m)^2, where the determinant has a pole.
struct HillDeterminant {
    double discriminant;
    double error_estimate;
};
[[nodiscard]] auto hill_determinant(double a, std::span<const double> theta, std::size_t size = 32)
    -> Result<HillDeterminant>;

// The first `count` values of a, increasing, at which that equation has a solution of period pi or
// 2 pi: the first is the lower end of the spectrum, and tongue n >= 1 (where the solutions are
// unstable) lies between values 2 n - 1 and 2 n, which coincide when the tongue is closed. From the
// eigenvalues of the Fourier matrix, checked against a larger one (not_converged otherwise).
// count <= 64.
[[nodiscard]] auto hill_characteristic_values(std::span<const double> theta, std::size_t count)
    -> Result<std::vector<double>>;

// --- Mathieu's equation y'' + (a - 2 q cos 2x) y = 0 --------------------------
// The characteristic values a_n(q), b_n(q) are nimblecas.special's mathieu_a and mathieu_b.

[[nodiscard]] auto mathieu_discriminant(double a, double q) -> Result<HillResult>;

enum class MathieuKind : std::uint8_t {
    stable_band,  // index n >= 0: between the tongues n and n + 1
    tongue,       // index n >= 0: resonance tongue n, where n = 0 is everything below the first band
    boundary,     // on a characteristic value of index n to within rounding: undecided
};

struct MathieuRegion {
    MathieuKind kind;
    int index;
};

// Which region of the stability chart (a, q) lies in, from the characteristic values. domain_error
// outside |q| <= 400 (mathieu_discriminant, by integration, goes to 500) and not_implemented above
// tongue 40.
[[nodiscard]] auto mathieu_region(double a, double q) -> Result<MathieuRegion>;

// The characteristic exponent nu, y = exp(i nu x) p(x) with p of period pi: in a stable band n it
// is real and in (n, n + 1); in tongue n >= 1 it is n + i mu with mu > 0 (and i mu below the first
// band). The sign of nu is arbitrary. On a boundary it is the integer.
[[nodiscard]] auto mathieu_exponent(double a, double q) -> Result<std::complex<double>>;

// The regions on a grid, a row for each q and a column for each a, both ends included. At least
// two points each way and at most 1e6 in all.
struct StabilityChart {
    std::vector<double> a;
    std::vector<double> q;
    std::vector<MathieuRegion> regions;  // q.size() rows of a.size()
};
[[nodiscard]] auto mathieu_stability_chart(double a_low, double a_high, std::size_t a_points,
                                           double q_low, double q_high, std::size_t q_points)
    -> Result<StabilityChart>;

struct ResonanceTongue {
    double lower;  // in a
    double upper;
};
// The tongue n >= 1 at q: between b_n(q) and a_n(q).
[[nodiscard]] auto mathieu_tongue(int n, double q) -> Result<ResonanceTongue>;

// --- Periodic orbits of autonomous systems ------------------------------------

struct PeriodicOrbitOptions {
    double tolerance = 1e-9;  // on the closing defect, relative to 1 + |x|
    std::size_t max_newton = 40;
    MonodromyOptions integration = {.tolerance = 1e-12};
    OdeJacobian jacobian = {};  // else central differences
};

struct PeriodicOrbit {
    std::vector<double> point;  // one point of the orbit
    double period;
    double closing_defect;  // |x(period) - point|
    std::vector<double> monodromy;  // row by row
    double monodromy_error;
    std::complex<double> trivial_multiplier;  // that of the flow direction, 1 in exact arithmetic
    std::vector<std::complex<double>> multipliers;  // the other dimension - 1
    FloquetStability stability;  // orbital, from those
};

// The monodromy matrix of the variational equation v' = Df(x(t)) v along the solution from
// `point`, over `period`: that of a periodic orbit when closing_defect vanishes.
struct OrbitMonodromy {
    std::vector<double> matrix;  // row by row
    double error_estimate;
    double closing_defect;  // |x(period) - point|
};
[[nodiscard]] auto orbit_monodromy(const OdeRhs& f, std::span<const double> point, double period,
                                   const PeriodicOrbitOptions& options = {})
    -> Result<OrbitMonodromy>;

// Newton's method on (point, period) from a guess, the correction of the point orthogonal to the
// flow. f must not depend on t. not_converged also when the iteration reaches an equilibrium.
[[nodiscard]] auto find_periodic_orbit(const OdeRhs& f, std::span<const double> point_guess,
                                       double period_guess,
                                       const PeriodicOrbitOptions& options = {})
    -> Result<PeriodicOrbit>;

}  // namespace nimblecas
