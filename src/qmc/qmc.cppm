// NimbleCAS Quasi-Monte Carlo: low-discrepancy sequences & adaptive integration (ROADMAP 7.8).
// @author Olumuyiwa Oluwasanmi
//
// The low-discrepancy counterpart of nimblecas.montecarlo. Where plain Monte Carlo scatters
// pseudorandom points (RNG from nimblecas.rng) and converges at the dimension-independent
// O(1/sqrt(N)) rate, QMC lays down a *deterministic* low-discrepancy point set whose extra
// uniformity gives, for smooth low-dimensional integrands, the faster O((log N)^d / N) rate.
//
// ── HONESTY BOUNDARY (documented and enforced by the API split) ──────────────────────────
//   * The low-discrepancy POINTS themselves are EXACT. The radical-inverse (Van der Corput)
//     of an integer in base b is an exact reduced fraction; Halton/Hammersley stack those
//     per dimension; Sobol' direction numbers are dyadic so its points are exact multiples of
//     2^-32; a rank-1 lattice point n·z/N mod 1 is an exact fraction with denominator N. Each
//     of those is offered on an EXACT `Rational` path (`*_rational`) plus a `double` view.
//   * QMC INTEGRATION of a general f is NUMERICAL: the equal-weight average of f over the
//     points is a floating-point estimate. When f is itself rational-valued on rational points
//     the average is an exact `Rational` — that path is offered separately (`qmc_integrate_exact`).
//   * The RQMC error is a STATISTICAL (variance) estimate from independent randomizations, NOT
//     a deterministic error bound. The deterministic Koksma–Hlawka bound |error| ≤ V(f)·D*(P)
//     needs the Hardy–Krause total variation V(f) of the integrand, which this module does not
//     compute — so we report the empirical RQMC standard error and say so.
//   * QMC beats plain MC ONLY for integrands that are smooth and of low effective dimension;
//     for rough/high-dimensional f the (log N)^d factor dominates and MC can be competitive or
//     better. No universal-superiority claim is made.
//
// Every failure travels the railway (Result<T> / MathError) — nothing throws. Point routines
// are stateless pure functions of their index (mirroring counter_u64), so any partition of the
// index range reproduces the whole set; the RQMC randomizations are seeded from nimblecas.rng
// so equal seeds reproduce equal results.

export module nimblecas.qmc;

import std;
import nimblecas.core;
import nimblecas.ratpoly;   // Rational — exact reduced int64 fraction
import nimblecas.rng;       // counter-based RNG for RQMC randomization
import nimblecas.parallel;  // deterministic, order-preserving fork-join runtime (TBB/standard library/serial)

export namespace nimblecas {

// Limits for the work, beyond which the functions below refuse with not_implemented: the
// coordinates of one Halton or Hammersley point, the coordinates of all the points that an
// integral asks for (N * dimension * replications), and the points of parallel_qmc_integrate,
// which keeps all the values.
inline constexpr std::size_t kMaxQmcDimension = 100'000;
inline constexpr std::uint64_t kMaxQmcCoordinates = std::uint64_t{1} << 40U;
inline constexpr std::uint64_t kMaxParallelPoints = std::uint64_t{1} << 28U;

// ---------------------------------------------------------------------------
// Utility: exact Rational -> double view (num/den in IEEE-754). Pure.
// ---------------------------------------------------------------------------
[[nodiscard]] auto rational_to_double(const Rational& r) noexcept -> double;

// ===========================================================================
// LOW-DISCREPANCY POINTS — exact by construction.
// ===========================================================================

// Radical inverse (Van der Corput) of index n in base b, as an EXACT reduced fraction in
// [0,1). phi_b(n) reflects the base-b digits of n about the radix point. Canonical examples
// (base 2): phi(0)=0, phi(1)=1/2, phi(2)=1/4, phi(3)=3/4, phi(4)=1/8, … Fails with
// domain_error if base < 2, and overflow if the denominator b^(#digits) exceeds int64 (use the
// `double` view below for indices whose exact denominator would not fit).
[[nodiscard]] auto van_der_corput_rational(std::uint64_t n, std::uint64_t base) -> Result<Rational>;

// Numerical double view of the same radical inverse. Works for every index (never overflows,
// since it accumulates the fraction directly in floating point). Fails only if base < 2.
[[nodiscard]] auto van_der_corput(std::uint64_t n, std::uint64_t base) -> Result<double>;

// Halton point of index n in `dimension` dimensions, using the first `dimension` primes as the
// per-dimension (pairwise-coprime) bases: coordinate j is phi_{p_j}(n). EXACT rationals. Fails
// with domain_error if dimension == 0, or overflow if any coordinate's denominator exceeds int64.
[[nodiscard]] auto halton_point_rational(std::uint64_t n, std::size_t dimension)
    -> Result<std::vector<Rational>>;
[[nodiscard]] auto halton_point(std::uint64_t n, std::size_t dimension) -> Result<std::vector<double>>;

// Hammersley point i (of a set of size total_n) in `dimension` dimensions: coordinate 0 is the
// EXACT fraction i/total_n, and coordinates 1..d-1 are the Halton coordinates phi_{p_k}(i) with
// the first d-1 primes. Because the first coordinate needs the set size, Hammersley is a finite
// point set (unlike the extensible Halton). Fails with domain_error if dimension == 0 or
// total_n == 0, or overflow on an int64 denominator boundary.
[[nodiscard]] auto hammersley_point_rational(std::uint64_t i, std::uint64_t total_n,
                                             std::size_t dimension) -> Result<std::vector<Rational>>;
[[nodiscard]] auto hammersley_point(std::uint64_t i, std::uint64_t total_n, std::size_t dimension)
    -> Result<std::vector<double>>;

// Sobol' point n (a base-2 digital net built from integer direction numbers) in `dimension`
// dimensions. Points are DYADIC-EXACT: each coordinate is an exact multiple of 2^-32. The
// built-in Joe–Kuo/Bratley–Fox direction-number table covers dimensions 1..8; a larger
// dimension yields domain_error (honest: we do not fabricate direction numbers we cannot
// vouch for). n must be < 2^32 (the 32-bit resolution of the net); a larger n yields
// domain_error. n == 0 maps to the origin.
[[nodiscard]] auto sobol_point_rational(std::uint64_t n, std::size_t dimension)
    -> Result<std::vector<Rational>>;
[[nodiscard]] auto sobol_point(std::uint64_t n, std::size_t dimension) -> Result<std::vector<double>>;

// Rank-1 lattice point n of a set of size total_n with generating vector z (one entry per
// dimension): coordinate j is the EXACT fraction ((n·z_j) mod total_n)/total_n. Fails with
// domain_error if total_n == 0, z.size() != dimension implied (z.size() is the dimension), or
// overflow if total_n > 2^32 (beyond which the modular product would exceed 64 bits).
[[nodiscard]] auto lattice_point_rational(std::uint64_t n, std::uint64_t total_n,
                                          std::span<const std::uint64_t> z)
    -> Result<std::vector<Rational>>;
[[nodiscard]] auto lattice_point(std::uint64_t n, std::uint64_t total_n,
                                 std::span<const std::uint64_t> z) -> Result<std::vector<double>>;

// ===========================================================================
// QMC INTEGRATION.
// ===========================================================================

// Numerical integrand: maps a point in [0,1]^d to a real value.
using ScalarField = std::function<double(std::span<const double>)>;
// Exact integrand: maps an exact rational point to a Result<Rational> (so an integrand that is
// undefined at a point can report it on the railway).
using RationalField = std::function<Result<Rational>(std::span<const Rational>)>;

// Estimate ∫_{[0,1]^d} f as the equal-weight average of f over the first N Halton points
// (indices 1..N; index 0 = origin is skipped). NUMERICAL. Fails with domain_error if
// dimension == 0 or N == 0, and propagates any error from generating a Halton coordinate.
[[nodiscard]] auto qmc_integrate(const ScalarField& f, std::size_t dimension, std::uint64_t N)
    -> Result<double>;

// EXACT variant: when f is rational-valued on the exact Halton points, the equal-weight average
// is an exact Rational (∫ is still only approximated by the finite average — "exact" refers to
// the arithmetic, not to the integral being resolved). Fails with domain_error on dimension/N
// zero, and propagates overflow from the exact rational sum or from f.
[[nodiscard]] auto qmc_integrate_exact(const RationalField& f, std::size_t dimension,
                                       std::uint64_t N) -> Result<Rational>;

// ===========================================================================
// RANDOMIZED QMC (RQMC).
// ===========================================================================

// Result of a randomized-QMC integration: the mean over `replications` independent
// randomizations, an empirical standard error (statistical, not a deterministic bound), and the
// number of integrand evaluations spent.
struct RqmcResult {
    double        estimate;        // mean of the per-replication QMC averages (UNBIASED for ∫ f)
    double        error_estimate;  // standard error of that mean (sqrt(var / replications))
    std::uint64_t points_used;     // total integrand evaluations = N * replications
    std::uint64_t replications;    // number of independent randomizations
};

// Randomized QMC by Cranley–Patterson rotation: for each replication a uniform random shift
// s ∈ [0,1)^d (drawn from a nimblecas.rng child stream) is added mod 1 to every Halton point,
// then f is averaged. Each replication is an UNBIASED estimator of ∫ f, so the mean over
// replications is unbiased and their spread yields the standard error. Fails with domain_error
// if dimension == 0, N == 0, or replications < 2 (two are needed for a variance).
[[nodiscard]] auto rqmc_integrate(const ScalarField& f, std::size_t dimension, std::uint64_t N,
                                  std::uint64_t replications, std::uint64_t seed)
    -> Result<RqmcResult>;

// ===========================================================================
// PARALLEL + DISTRIBUTED ACCELERATION (additive; reuses nimblecas.parallel).
// ===========================================================================
//
// ── DETERMINISM / HONESTY BOUNDARY ───────────────────────────────────────────────────────
//   QMC/RQMC integration remains NUMERICAL. The functions below are purely a WALL-CLOCK
//   acceleration of the serial estimators — they do NOT change the answer, its accuracy, or
//   its statistical meaning. Concretely:
//     * parallel_rqmc_integrate returns a result that is BIT-IDENTICAL to rqmc_integrate for
//       the same (f, dimension, N, replications, seed), for ANY thread count. This holds
//       because (a) replication r's estimate is a pure function of the child stream
//       base.split(r) (base = Rng::seeded(seed)) and of the fixed Halton points 1..N — it
//       does not depend on which thread runs it or on how the range was partitioned; and
//       (b) the mean/variance reduction over replications is performed in a FIXED index order
//       0..replications-1 (never in thread-completion order). nimblecas.parallel's
//       transform_index is order-preserving: slot i is written only by the task owning index
//       i, so the returned vector is always in index order regardless of scheduling.
//     * parallel_qmc_integrate evaluates the N Halton points (indices 1..N) concurrently but
//       ACCUMULATES them sequentially in index order, so it is bit-identical to qmc_integrate.
//   PRECONDITION (thread-safety): `f` is invoked concurrently for distinct point indices, so
//   the caller's integrand MUST be safe to call concurrently — i.e. stateless / reentrant, or
//   internally synchronised. The low-discrepancy point routines and the RNG are already pure.
//
// PARALLEL point-batch integration: same value as qmc_integrate, computed with the N point
// evaluations spread across nimblecas.parallel workers. Same domain errors as qmc_integrate.
[[nodiscard]] auto parallel_qmc_integrate(const ScalarField& f, std::size_t dimension,
                                          std::uint64_t N) -> Result<double>;

// PARALLEL RQMC: same {estimate, error_estimate, points_used, replications} as rqmc_integrate,
// with the `replications` independent randomized copies evaluated in parallel and reduced in
// fixed index order. Bit-identical to rqmc_integrate. Same domain errors (dimension/N zero,
// replications < 2).
[[nodiscard]] auto parallel_rqmc_integrate(const ScalarField& f, std::size_t dimension,
                                           std::uint64_t N, std::uint64_t replications,
                                           std::uint64_t seed) -> Result<RqmcResult>;

// ── DISTRIBUTED SHARDING ─────────────────────────────────────────────────────────────────
// The building block a SGE array task / Ray task / MPI rank computes: the per-replication
// estimates for the subset of replications this shard owns, as a STATELESS PURE function of
// (shard_index, num_shards, seed) with NO shared state between shards. A driver collects the
// shards and calls rqmc_reduce_shards to obtain the global RqmcResult.
//
// PARTITION: shard s of num_shards owns the global replication indices
//   { i in [0, total_replications) : i % num_shards == s }   (a STRIDED / round-robin split).
// Round-robin is chosen over a contiguous block so that any num_shards evenly balances the
// (identical-cost) replications; a shard may legitimately own 0 replications (e.g. total=2,
// num_shards=4, shard 3). Replication i's estimate is seeded from base.split(i) with
// base = Rng::seeded(seed) — INDEPENDENT of shard_index/num_shards — so it is bit-identical to
// the serial rqmc_integrate replication i regardless of how the work is partitioned.
struct RqmcShardResult {
    std::uint64_t              shard_index;         // this shard's id in [0, num_shards)
    std::uint64_t              num_shards;          // total number of shards in the partition
    std::uint64_t              total_replications;  // GLOBAL replication count (for the reduce)
    std::uint64_t              n_per_replication;   // N points per replication (for the reduce)
    std::vector<std::uint64_t> replication_indices; // GLOBAL indices this shard computed
    std::vector<double>        estimates;           // estimates[k] is for replication_indices[k]
    std::uint64_t              points_used;         // N * (number of replications this shard did)
};

// Compute this shard's replication estimates. The per-replication estimate is identical to the
// serial rqmc_integrate's, so the union over all shards reproduces the full estimate set exactly.
// Fails with domain_error if dimension == 0, N == 0, num_shards == 0, shard_index >= num_shards,
// or total_replications == 0, and propagates any Halton-generation error. (total_replications < 2
// is permitted here — a single shard need not hold two replications; the >= 2 requirement for a
// variance is enforced by rqmc_reduce_shards over the assembled global set.)
[[nodiscard]] auto rqmc_shard(const ScalarField& f, std::size_t dimension, std::uint64_t N,
                              std::uint64_t total_replications, std::uint64_t shard_index,
                              std::uint64_t num_shards, std::uint64_t seed)
    -> Result<RqmcShardResult>;

// DRIVER reduction: assemble the shards' per-replication estimates back into GLOBAL index order
// 0..total_replications-1 and reduce them into the global RqmcResult. Because the reassembly is
// in a fixed canonical index order (independent of how the replications were sharded), the result
// is bit-identical to rqmc_integrate / parallel_rqmc_integrate for the same (seed, N, total) —
// i.e. the global answer is PARTITION-INDEPENDENT: any num_shards gives the same estimate.
//
// ASSOCIATIVE REDUCTION: the global estimate is the equal-weight mean (1/M) Σ_{i<M} estimate_i
// and the variance is Σ (estimate_i - mean)^2 / (M-1); each is an associative sum over the M
// replications. The shards partition [0, M) disjointly and cover it exactly, so their estimate
// lists concatenate (in canonical order) to the full set — a shard contributes a disjoint slice
// of the sum. Fails with domain_error on an empty shard span, total_replications < 2, mismatched
// total/N across shards, an out-of-range or duplicated global index, or an incompletely covered
// index range (a gap left by a missing shard).
[[nodiscard]] auto rqmc_reduce_shards(std::span<const RqmcShardResult> shards) -> Result<RqmcResult>;

// ===========================================================================
// ITERATIVE / ADAPTIVE QMC.
// ===========================================================================

// Result of an adaptive refinement: the running estimate, the final RQMC standard error, the
// total integrand evaluations spent, and whether the error tolerance was met before the budget.
struct AdaptiveResult {
    double        estimate;
    double        error_estimate;
    std::uint64_t points_used;   // cumulative integrand evaluations across all refinement levels
    bool          converged;     // true iff error_estimate <= tol before the budget ran out
};

// Progressively refine an RQMC estimate by DOUBLING the Halton point count N (the Halton
// sequence is extensible, so each level's points extend the previous level's — earlier points
// are conceptually reused). At each level `replications` randomizations give a running estimate
// and an RQMC standard-error estimate; refinement stops as soon as the error drops to `tol` or
// the cumulative evaluation budget `max_points` is reached. ALWAYS terminates (N doubles and the
// budget is a hard cap). Fails with domain_error if dimension == 0, tol < 0, max_points == 0, or
// replications < 2.
[[nodiscard]] auto adaptive_qmc(const ScalarField& f, std::size_t dimension, double tol,
                                std::uint64_t max_points, std::uint64_t replications,
                                std::uint64_t seed) -> Result<AdaptiveResult>;

// ===========================================================================
// DISCREPANCY DIAGNOSTIC (Warnock L2 star discrepancy).
// ===========================================================================

// L2 star discrepancy of a point set via Warnock's closed form, NUMERICAL (double). A smaller
// value means a more uniform set. Each point must have exactly `dimension` coordinates in [0,1].
// Fails with domain_error on an empty set, dimension == 0, or a point of the wrong size.
[[nodiscard]] auto l2_star_discrepancy(std::span<const std::vector<double>> points,
                                       std::size_t dimension) -> Result<double>;

// EXACT squared L2 star discrepancy of a set of exact rational points (Warnock's formula is a
// finite sum of products of rationals, hence exact). The square root is generally irrational, so
// we return the exact SQUARED value; take rational_to_double(...) then std::sqrt for the norm.
// Fails with domain_error on an empty set / dimension mismatch, or overflow (the products grow
// as denom^(2·dimension) and quickly exceed int64 — the numerical version has no such limit).
[[nodiscard]] auto l2_star_discrepancy_squared_exact(std::span<const std::vector<Rational>> points,
                                                     std::size_t dimension) -> Result<Rational>;

}  // namespace nimblecas
