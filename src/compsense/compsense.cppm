// NimbleCAS compressed sensing / sparse recovery (ROADMAP §7 algorithmics layer).
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions),
// [[nodiscard]] everywhere, and — above all — an HONEST exact-vs-numerical boundary.
//
// ---------------------------------------------------------------------------
// The honesty boundary (documented and true)
// ---------------------------------------------------------------------------
// * BASIS PURSUIT is EXACT over Q. It solves  min ||x||_1  s.t.  A x = b  as a
//   linear program and returns the exact rational minimiser. There is no rounding:
//   an answer reported as p/q is exactly p/q. This is a genuine exact-rational L1
//   sparse recovery — exact whenever the underlying LP has a rational optimum
//   (which it always does when A, b are rational and the program is feasible and
//   bounded, i.e. b in range(A)).
//
//   Mechanics: with x split into x = x+ - x- (x+, x- >= 0) the program becomes
//       min 1.(x+ + x-)   s.t.  [A | -A] (x+; x-) = b,   (x+; x-) >= 0,
//   a standard-form equality LP. nimblecas.lp's Simplex (maximize) solves only
//   INEQUALITY programs A z <= b with b >= 0 (a single-phase, origin-feasible
//   Simplex — no Phase I), so it cannot take an equality/RHS-signed program
//   directly. We therefore feed nimblecas.lp the exact DUAL of the split program,
//       max b.y   s.t.  |a_j . y| <= 1  for every atom a_j,   y free,
//   which is exactly an inequality LP with an all-ones (hence >= 0) right-hand
//   side — a perfect fit for maximize. Strong duality gives the optimal L1 value,
//   and the optimal y* pins the support via complementary slackness: x_j can be
//   nonzero only where |a_j . y*| = 1 (an EXACT rational equality test). The
//   values on that support are then recovered exactly by an exact-rational normal-
//   equation solve through nimblecas.matrix. Everything is over Q; nothing rounds.
//
//   Honest caveat: the support read-off is exact under the standard BASIS-PURSUIT
//   non-degeneracy / uniqueness regime (the regime in which L1 recovery is meant to
//   be used). Under LP degeneracy the tight set can be a superset of the true
//   support; the normal-equation solve still returns the exact minimiser as long as
//   the tight columns are linearly independent, and otherwise reports domain_error
//   rather than guessing.
//
// * ORTHOGONAL MATCHING PURSUIT, CoSaMP and ITERATIVE HARD THRESHOLDING are
//   NUMERICAL (double precision), greedy / thresholding heuristics. They carry NO
//   global-optimality guarantee: they recover the sparse signal only under
//   sparsity / RIP / incoherence conditions, and can fail silently outside them.
//   They are fast and practical, not exact.
//
// * MUTUAL COHERENCE is provided EXACTLY in its SQUARED form over Q — we compare
//   <a_i,a_j>^2 / (||a_i||^2 ||a_j||^2) to sidestep the sqrt, so the diagnostic is
//   an exact rational — and NUMERICALLY as the plain coherence (a double sqrt). The
//   companion recovery bound  k < (1 + 1/mu)/2  is only a SUFFICIENT condition:
//   satisfying it guarantees OMP / basis-pursuit recovery of every k-sparse signal;
//   violating it does NOT imply failure. Recovery is never universal.
//
// ---------------------------------------------------------------------------
// PARALLEL + DISTRIBUTED batch recovery (acceleration only; see below)
// ---------------------------------------------------------------------------
// A single measurement matrix (dictionary) A is frequently reused to recover MANY
// signals from MANY measurement vectors b_1..b_K. Each recovery x_k = f(A, b_k) is
// INDEPENDENT of the others (it reads only the shared, immutable A and its own b_k
// and writes only its own output slot), so the batch is an EMBARRASSINGLY PARALLEL,
// order-preserving map k -> f(A, b_k). We express it over nimblecas.parallel's
// deterministic fork-join runtime (TBB on Linux/macOS, standard library on Windows, serial
// fallback otherwise).
//
// HONESTY (documented and true):
//   * The parallel/distributed batch is DETERMINISTIC and BIT-IDENTICAL to recovering
//     each signal serially, REGARDLESS of thread count, backend, or shard split. This
//     is guaranteed structurally: recoveries share no mutable state, results are
//     written to per-index slots (never reduced with a non-associative combine), and
//     the map is order-preserving (result[k] depends only on f and b_k, never on
//     scheduling). Running on 1 thread, 64 threads, or 8 machines yields the same
//     vectors in the same order.
//   * Consequently the acceleration is WALL-CLOCK ONLY. It changes NOTHING about the
//     numerics or the guarantees: basis_pursuit stays EXACT over Q for every column;
//     OMP stays NUMERICAL (double, greedy) for every column. Recovery of any given
//     b_k still holds only under that method's sparsity / coherence / RIP regime —
//     parallelism neither strengthens nor weakens per-signal recovery.
//   * The DISTRIBUTED entrypoints (recover_batch_shard / basis_pursuit_batch_shard)
//     are STATELESS PURE functions: shard s independently recovers exactly the columns
//     i with i % num_shards == s, in ascending index order, touching no other shard's
//     data. concat_shards deterministically reassembles the shards back into original
//     input order, so the sharded result equals the whole-batch result equals the
//     serial result. A driver (SGE / Ray / MPI) may run shards on separate machines.

export module nimblecas.compsense;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.lp;
import nimblecas.parallel;

export namespace nimblecas {

// ===========================================================================
// EXACT-RATIONAL sparse recovery.
// ===========================================================================

// Basis pursuit: the exact minimiser of ||x||_1 subject to A x = b, over Q.
//
// A is an m x n rational matrix given as m rows of width n (the n atoms are its
// columns); b has length m. Returns the length-n exact rational minimiser x.
//
// Errors (MathError):
//   * domain_error   — a ragged A, an empty A / zero-width rows, a b whose length
//                      disagrees with A, an INFEASIBLE system (b not in range(A)),
//                      or a degenerate optimum whose tight columns are dependent so
//                      the exact support cannot be uniquely recovered.
//   * overflow       — an int64 numerator/denominator overflow in the exact tableau
//                      or the recovery solve (propagated from Rational / lp / matrix).
[[nodiscard]] auto basis_pursuit(const std::vector<std::vector<Rational>>& A,
                                 const std::vector<Rational>& b)
    -> Result<std::vector<Rational>>;

// The EXACT squared mutual coherence of a dictionary whose atoms are the columns of
// A (m rows x n columns):  max_{i != j} <a_i,a_j>^2 / (||a_i||^2 ||a_j||^2).
// Squaring avoids the sqrt so the result is an exact rational in [0, 1].
//
// Errors: domain_error for a ragged A, fewer than two atoms, or a zero-norm atom
// (its coherence is undefined); overflow from the exact inner products.
[[nodiscard]] auto mutual_coherence_squared(const std::vector<std::vector<Rational>>& A)
    -> Result<Rational>;

// The EXACT sufficient recovery test  k < (1 + 1/mu)/2, evaluated without a sqrt.
// For k >= 1 and mu > 0 the bound is equivalent to  mu^2 (2k - 1)^2 < 1, an exact
// rational comparison taking the squared coherence directly. Returns true when the
// (sufficient, NOT necessary) guarantee holds. domain_error for k == 0.
[[nodiscard]] auto coherence_guarantees_recovery(const Rational& mu_squared, std::size_t k)
    -> Result<bool>;

// ===========================================================================
// NUMERICAL (double) sparse recovery. Greedy / thresholding heuristics; no global
// optimality — correct only under sparsity / RIP / incoherence conditions.
// ===========================================================================
// Every measurement matrix is passed as a row-major std::span<const double> of
// rows*cols entries: entry (i, j) lives at data[i * cols + j]; its n atoms are the
// columns. Domain errors (shape mismatch) surface as MathError::domain_error.

// Orthogonal Matching Pursuit. Greedily selects, at each step, the atom most
// correlated with the current residual, re-solves the least squares over the active
// set, and updates the residual. Stops at `sparsity` atoms or when the residual norm
// falls to <= tol. Returns the length-cols coefficient vector.
[[nodiscard]] auto orthogonal_matching_pursuit(std::span<const double> A, std::size_t rows,
                                               std::size_t cols, std::span<const double> b,
                                               std::size_t sparsity, double tol = 1e-9)
    -> Result<std::vector<double>>;

// CoSaMP (Compressive Sampling Matching Pursuit). Each iteration forms the signal
// proxy A^T r, merges its 2k largest-magnitude coordinates with the current support,
// least-squares-fits on that enlarged set, then prunes back to the k largest. Stops
// on a small residual or after max_iter iterations.
[[nodiscard]] auto cosamp(std::span<const double> A, std::size_t rows, std::size_t cols,
                          std::span<const double> b, std::size_t sparsity, int max_iter = 50,
                          double tol = 1e-9) -> Result<std::vector<double>>;

// Iterative Hard Thresholding:  x <- H_k( x + step * A^T (b - A x) ), where H_k keeps
// the k largest-magnitude coordinates and zeroes the rest. Stops when the update is
// smaller than tol or after max_iter iterations.
[[nodiscard]] auto iterative_hard_thresholding(std::span<const double> A, std::size_t rows,
                                               std::size_t cols, std::span<const double> b,
                                               std::size_t sparsity, double step = 1.0,
                                               int max_iter = 500, double tol = 1e-9)
    -> Result<std::vector<double>>;

// The NUMERICAL mutual coherence of the column-atom dictionary A (m x n): the plain
// max_{i != j} |<a_i,a_j>| / (||a_i|| ||a_j||) as a double. domain_error for a ragged
// shape, fewer than two atoms, or a zero-norm atom.
[[nodiscard]] auto mutual_coherence(std::span<const double> A, std::size_t rows,
                                    std::size_t cols) -> Result<double>;

// ===========================================================================
// PARALLEL batch recovery (acceleration only; DETERMINISTIC == serial).
// ===========================================================================
// A batch is a range of measurement vectors b_0..b_{K-1} sharing ONE dictionary A.
// Each returns its own independent recovery, so the batch return type is a per-signal
// vector of Results (one signal's failure never poisons the others) in INPUT ORDER.
// `grain` is the nimblecas.parallel cutoff: below `grain` measurements the map runs
// serially. It defaults to 1 because each recovery is coarse-grained work, so one task
// per signal (with the backend auto-chunking) is the right granularity — but ANY grain
// yields identical results, differing only in wall-clock time.

// NUMERICAL OMP over a whole batch. Recovers measurements[k] with
// orthogonal_matching_pursuit(A, rows, cols, measurements[k], sparsity, tol) for every
// k, in parallel, returning the recoveries in input order. Deterministic: element k is
// bit-identical to calling orthogonal_matching_pursuit serially on measurements[k].
[[nodiscard]] auto parallel_omp_batch(std::span<const double> A, std::size_t rows,
                                      std::size_t cols,
                                      std::span<const std::vector<double>> measurements,
                                      std::size_t sparsity, double tol = 1e-9,
                                      std::size_t grain = 1)
    -> std::vector<Result<std::vector<double>>>;

// EXACT (over Q) basis pursuit over a whole batch. Recovers measurements[k] with
// basis_pursuit(A, measurements[k]) for every k, in parallel, in input order.
// Deterministic: element k equals basis_pursuit(A, measurements[k]) run serially.
[[nodiscard]] auto parallel_basis_pursuit_batch(
    const std::vector<std::vector<Rational>>& A,
    std::span<const std::vector<Rational>> measurements, std::size_t grain = 1)
    -> std::vector<Result<std::vector<Rational>>>;

// ===========================================================================
// DISTRIBUTED shard entrypoints (stateless pure; a driver concatenates by index).
// ===========================================================================
// Shard `shard_index` (of `num_shards`) recovers EXACTLY the measurement vectors whose
// original index i satisfies  i % num_shards == shard_index, returned in ASCENDING
// original-index order. Pure and stateless: it reads only A and its assigned columns,
// so shards may run on different threads, processes, or machines. domain_error if
// num_shards == 0 or shard_index >= num_shards. Inside the shard the assigned
// recoveries themselves run in parallel (deterministically).

[[nodiscard]] auto recover_batch_shard(std::span<const double> A, std::size_t rows,
                                       std::size_t cols,
                                       std::span<const std::vector<double>> measurements,
                                       std::size_t shard_index, std::size_t num_shards,
                                       std::size_t sparsity, double tol = 1e-9,
                                       std::size_t grain = 1)
    -> Result<std::vector<Result<std::vector<double>>>>;

[[nodiscard]] auto basis_pursuit_batch_shard(
    const std::vector<std::vector<Rational>>& A,
    std::span<const std::vector<Rational>> measurements, std::size_t shard_index,
    std::size_t num_shards, std::size_t grain = 1)
    -> Result<std::vector<Result<std::vector<Rational>>>>;

// Reassemble `num_shards` shard outputs (as produced by *_batch_shard, i.e. shard s is
// the ascending subsequence of indices i with i % num_shards == s) back into the full
// `total`-length batch in ORIGINAL input order: out[i] = shards[i % num_shards] at its
// (i / num_shards)-th position. This is the DRIVER-side reduction; it is a pure,
// deterministic gather with NO recomputation, so out == the whole-batch result ==
// the serial result. domain_error if num_shards == 0, shards.size() != num_shards, or
// any shard's length disagrees with the count of indices assigned to it.
template <typename T>
[[nodiscard]] auto concat_shards(std::size_t total, std::size_t num_shards,
                                 std::vector<std::vector<Result<std::vector<T>>>> shards)
    -> Result<std::vector<Result<std::vector<T>>>> {
    using Batch = std::vector<Result<std::vector<T>>>;
    if (num_shards == 0 || shards.size() != num_shards) {
        return make_error<Batch>(MathError::domain_error);
    }
    // Each shard must hold exactly its assigned count: |{ i < total : i % num_shards == s }|.
    for (std::size_t s = 0; s < num_shards; ++s) {
        std::size_t assigned = 0;
        for (std::size_t i = s; i < total; i += num_shards) {
            ++assigned;
        }
        if (shards[s].size() != assigned) {
            return make_error<Batch>(MathError::domain_error);
        }
    }
    Batch out;
    out.reserve(total);
    std::vector<std::size_t> cursor(num_shards, 0);  // next unread position per shard
    for (std::size_t i = 0; i < total; ++i) {
        const std::size_t s = i % num_shards;
        out.push_back(std::move(shards[s][cursor[s]]));
        ++cursor[s];
    }
    return out;
}

}  // namespace nimblecas
