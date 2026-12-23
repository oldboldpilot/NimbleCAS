// Discrete dynamics: the classical maps, orbits and periodic points, cobwebs, rotation numbers,
// Sharkovskii's order, subshifts of finite type and kneading theory.
// @author Olumuyiwa Oluwasanmi
//
// Counts, the zeta function and Sharkovskii's order are exact. Orbits, periodic points and
// multipliers are double precision findings, not proofs.
//
// Errors:
//   domain_error     bad input
//   undefined_value  the map is not finite somewhere on the orbit, or an empty shift
//   not_converged    Newton's method found no periodic point from this guess
//   not_implemented  a size beyond the stated limits
//   overflow         a result beyond double

export module nimblecas.discrete_maps;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas {

inline constexpr std::size_t max_map_dimension = 8;
inline constexpr std::size_t max_orbit_length = 1'000'000;

using DiscreteMap = std::function<Result<void>(std::span<const double>, std::span<double>)>;

[[nodiscard]] auto logistic_map(double r) -> DiscreteMap;         // r x (1 - x)
[[nodiscard]] auto tent_map(double mu) -> DiscreteMap;            // mu min(x, 1 - x)
[[nodiscard]] auto henon_map(double a, double b) -> DiscreteMap;  // (1 - a x^2 + y, b x)
// (q, p) -> (q + p', p'), p' = p + k sin q, both taken modulo 2 pi (Chirikov).
[[nodiscard]] auto standard_map(double k) -> DiscreteMap;
// (x, y) -> (2 x mod 1, (y + floor(2 x)) / 2) on the unit square. In double precision every orbit
// reaches the line x = 0 after about 53 steps, because doubling shifts the digits out.
[[nodiscard]] auto baker_map() -> DiscreteMap;

// x0, f(x0), ..., f^count(x0).
[[nodiscard]] auto map_orbit(const DiscreteMap& f, std::span<const double> x0, std::size_t count)
    -> Result<std::vector<std::vector<double>>>;

struct CobwebPoint {
    double x;
    double y;
};

// The cobweb of a map of the line: (x0, 0), (x0, x1), (x1, x1), (x1, x2), ...
[[nodiscard]] auto cobweb(const DiscreteMap& f, double x0, std::size_t count)
    -> Result<std::vector<CobwebPoint>>;

enum class MapStability : std::uint8_t { attracting, repelling, saddle, undecided };

struct PeriodicPoint {
    std::vector<std::vector<double>> orbit;  // the points of one period, the period being minimal
    std::vector<std::complex<double>> multipliers;
    MapStability stability;  // undecided when a multiplier is within 1e-6 of the unit circle
    double residual;         // |f^period(x) - x|
};

// Newton's method from the guess for a point of period dividing `period` (at most 4096). The
// derivative is taken by central differences, so the map should be smooth near the orbit. An orbit with a
// multiplier within 1e-5 of 1 cannot be resolved and is not_converged.
[[nodiscard]] auto find_periodic_point(const DiscreteMap& f, std::span<const double> guess,
                                       std::size_t period) -> Result<PeriodicPoint>;

struct RotationNumber {
    double value;
    double error_bound;  // 1 / count, for a lift of an orientation preserving circle homeomorphism
};

// (F^n(x0) - x0) / n for the lift F of a circle map, in turns (F(x + 1) = F(x) + 1). The bound
// holds only if F is continuous and increasing, which is not checked.
[[nodiscard]] auto rotation_number(const std::function<double(double)>& lift, double x0,
                                   std::size_t count) -> Result<RotationNumber>;

// Whether m comes strictly before n in Sharkovskii's order: a continuous map of the interval with a
// point of period m then has one of period n.
[[nodiscard]] auto sharkovskii_precedes(std::uint64_t m, std::uint64_t n) -> Result<bool>;
// The periods up to `limit` that period m forces, m included.
[[nodiscard]] auto sharkovskii_forced(std::uint64_t m, std::uint64_t limit)
    -> Result<std::vector<std::uint64_t>>;

// A subshift of finite type: entry (i, j) of the square matrix, row by row, counts the edges from
// symbol i to symbol j. At most 32 symbols and entries at most 1000.
struct EntropyBounds {
    double lower;
    double upper;  // the topological entropy log(spectral radius) lies between
};
[[nodiscard]] auto subshift_entropy(std::span<const std::uint32_t> adjacency, std::size_t symbols)
    -> Result<EntropyBounds>;
// trace(A^n), the number of points fixed by the n-th iterate of the shift, 1 <= n <= 256.
[[nodiscard]] auto subshift_periodic_points(std::span<const std::uint32_t> adjacency,
                                            std::size_t symbols, std::size_t n) -> Result<BigInt>;
// det(I - t A), constant term first; the Artin-Mazur zeta function is its reciprocal.
[[nodiscard]] auto subshift_zeta_denominator(std::span<const std::uint32_t> adjacency,
                                             std::size_t symbols) -> Result<std::vector<BigInt>>;

// For a unimodal map with its maximum at `critical`: the symbols L, C, R of f(c), f^2(c), ...
// The symbol of a point within `tolerance` of c is C.
[[nodiscard]] auto kneading_sequence(const DiscreteMap& f, double critical, std::size_t count,
                                     double tolerance = 0.0) -> Result<std::string>;
// The coefficients 1, e1, e1 e2, ... of the kneading determinant of Milnor and Thurston, with
// e = +1 for L, -1 for R and 0 for C.
[[nodiscard]] auto kneading_determinant(std::string_view sequence) -> Result<std::vector<int>>;

}  // namespace nimblecas
