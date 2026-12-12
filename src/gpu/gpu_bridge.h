// Plain C ABI bridge to the NimbleCAS CUDA GPU kernels (ROADMAP 5).
// @author Olumuyiwa Oluwasanmi
//
// This header is included both by gpu_kernels.cu (compiled by nvcc) and in the global
// module fragment of nimblecas.gpu (compiled by clang + libc++). It deliberately exposes
// only a plain C interface over POD types, so no C++ standard-library object crosses the
// nvcc <-> clang/libc++ boundary and the two objects link cleanly.

#ifndef NIMBLECAS_GPU_BRIDGE_H
#define NIMBLECAS_GPU_BRIDGE_H

// uint64_t rather than "unsigned long long": on LP64 the two are the same WIDTH but distinct
// TYPES, and the module side speaks std::uint64_t. Naming the fixed-width type on both sides is
// what makes the declaration and the definition actually match.
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// Number of CUDA-capable devices (0 if none or CUDA is unavailable).
int nimblecas_gpu_device_count(void);

// Batched first-argument clause probe: the GPU mirror of nimblecas.logic_index.
//
// For goal g and clause c, bit c of row g of out_words is set iff clause c is a CANDIDATE for
// goal g -- that is, iff goal_keys[g] == 0 || clause_keys[c] == 0 || the two are equal, where
// a key of 0 means "unknown, matches anything". Each row is (clause_count + 63) / 64 words and
// out_words must hold goal_count of them. The CPU path in nimblecas.logic_index is
// AUTHORITATIVE; this kernel must produce the same bits. Returns 0 on success, or a non-zero
// CUDA error code on failure.
int nimblecas_gpu_index_probe_batch(const uint64_t* clause_keys, int clause_count,
                                    const uint64_t* goal_keys, int goal_count,
                                    uint64_t* out_words);

// Evaluate the polynomial coeffs[0..n_coeffs-1] (low degree first) at each of the n
// points x[0..n-1], writing p(x_i) to out[i]. Returns 0 on success, or a non-zero CUDA
// error code on failure.
int nimblecas_gpu_poly_eval(const double* coeffs, int n_coeffs,
                            const double* x, double* out, int n);

// Batched Levenshtein edit distance, one thread per (a_i, b_i) pair. The sequences are stored
// flattened as integer code points in a_flat / b_flat; a_off / b_off are prefix-offset arrays
// of length pairs+1 so that pair i spans [a_off[i], a_off[i+1]) and [b_off[i], b_off[i+1]).
// Writes the distance of pair i to out[i]. Returns 0 on success, or a non-zero CUDA error
// code on failure.
int nimblecas_gpu_edit_distance_batch(const int* a_flat, const int* a_off, const int* b_flat,
                                      const int* b_off, int pairs, int* out);

// Level-synchronous single-source BFS over a CSR graph (row_offsets length num_vertices+1,
// col_indices length num_edges). Fills dist[0..num_vertices-1] with the hop distance from
// source (unreachable vertices remain -1). Returns 0 on success, or a non-zero CUDA error
// code on failure.
int nimblecas_gpu_bfs(const int* row_offsets, const int* col_indices, int num_vertices,
                      int num_edges, int source, int* dist);

// Count the solutions to the n-queens problem on the GPU, one thread per partial placement of
// the first row(s), each thread completing its subtree with the classic three-bitmask method.
// Writes the total solution count to *out_count. Returns 0 on success, or a non-zero CUDA
// error code on failure.
int nimblecas_gpu_nqueens_count(int n, unsigned long long* out_count);

// QMC integration reduction. Horner-evaluate the polynomial integrand coeffs[0..n_coeffs-1]
// (low degree first) at each of the n sample points x[0..n-1] on the device and reduce (sum),
// writing the equal-weight average (1/n) * sum p(x_i) to *out_mean. This is the device analogue
// of the numerical qmc_integrate: the caller supplies the (low-discrepancy) sample points. The
// device sums in block/tree order, which differs from a strict left-to-right CPU sum, so the
// last bits of *out_mean may differ from a CPU average (each is a valid estimate). Returns 0 on
// success, or a non-zero CUDA error code on failure.
int nimblecas_gpu_qmc_poly_integrate(const double* coeffs, int n_coeffs, const double* x, int n,
                                     double* out_mean);

// One-level batch Haar discrete wavelet transform (orthonormal 1/sqrt(2) normalization), one
// thread per output coefficient pair, grid-stride over the batch. `data` holds `batch` contiguous
// signal blocks of `len` samples each (len must be even), row-major. For each block, writes its
// len/2 approximation coefficients followed by its len/2 detail coefficients to the matching
// block of `out` (same size and layout as the input). Returns 0 on success, or a non-zero CUDA
// error code on failure.
int nimblecas_gpu_haar_dwt_batch(const double* data, int batch, int len, double* out);

// Batched dense double matrix multiply, one thread per output element. `a` holds `batch`
// contiguous row-major A blocks (each m x k) and `b` holds `batch` contiguous row-major B blocks
// (each k x n); writes the `batch` row-major products C_b = A_b * B_b (each m x n) to `c`, in the
// same contiguous block layout. Returns 0 on success, or a non-zero CUDA error code on failure.
int nimblecas_gpu_batched_matmul(const double* a, const double* b, double* c, int batch, int m,
                                 int k, int n);

// Batched radix-2 forward FFT (Cooley-Tukey, decimation-in-time), one CUDA block per signal.
// `in` holds `batch` complex signals of length `n` (n a power of two), each stored as 2*n
// interleaved doubles (re, im, re, im, ...) contiguously; writes the DFT of each signal
// X_k = sum_j x_j e^{-2*pi*i*k*j/n} (FORWARD, negative exponent) to `out` in the same interleaved
// layout. n must be a power of two with 1 <= n <= 2048 (the shared-memory length cap). Returns 0
// on success, or a non-zero CUDA error code on failure (cudaErrorInvalidValue for a bad shape).
int nimblecas_gpu_fft_batch(const double* in, double* out, int batch, int n);

// A single Black-Scholes-Merton option in POD form for the batched device pricer. Fields
// mirror nimblecas::pricing::OptionSpec; is_call is 1 for a call, 0 for a put.
typedef struct {
    double spot;
    double strike;
    double rate;
    double dividend;
    double volatility;
    double time;
    int is_call;
} NimblecasBsOption;

// Batched Black-Scholes-Merton pricing, one thread per option (grid-stride). Writes the
// price of opts[i] to out[i]. Inputs must be physically valid (spot>0, strike>0, time>=0,
// volatility>=0) — nimblecas.gpu validates before calling. Returns 0 on success or a
// non-zero CUDA error code.
int nimblecas_gpu_black_scholes_batch(const NimblecasBsOption* opts, double* out, int n);

// Same computation, but the kernel launch is captured once into a CUDA graph and replayed
// `iterations` times on persistent device buffers before the result is read back.
// Numerically identical to the direct version; the graph amortizes per-launch overhead
// across repeated re-pricing of a fixed-shape grid (a live risk sweep). iterations<1 is
// treated as 1. Returns 0 on success or a non-zero CUDA error code.
int nimblecas_gpu_black_scholes_batch_graphed(const NimblecasBsOption* opts, double* out,
                                              int n, int iterations);

// Conjugate-gradient solve of a SYMMETRIC POSITIVE-DEFINITE sparse system A x = b, with A in
// CSR form: row_offsets length n+1, col_indices/values length nnz. x is the solution (the
// caller supplies an initial guess, typically zeros, in x on entry). Iterates until the
// residual 2-norm <= tol*||b|| or max_iters is reached. Writes the iteration count to
// *out_iters, 1/0 (converged?) to *out_converged, and the final residual 2-norm to *out_resid.
// Returns 0 on success, or a non-zero CUDA error code. NOTE: device dot-product reductions sum
// in block/tree order, so the last bits may differ from a sequential CPU CG (each is a valid
// numerical solution) -- the CPU krylov::cg remains authoritative; this is a numerical mirror.
int nimblecas_gpu_cg_csr(const int* row_offsets, const int* col_indices, const double* values,
                         int n, int nnz, const double* b, double* x, int max_iters, double tol,
                         int* out_iters, int* out_converged, double* out_resid);

/* BiCGStab solve of a GENERAL (possibly non-symmetric) sparse system A x = b, with A in CSR
 * form: row_offsets length n+1, col_indices/values length nnz. x is the solution (caller
 * supplies the initial guess, typically zeros, in x on entry). Iterates until the residual
 * 2-norm <= tol*||b|| or max_iters is reached; breakdown (rho, r0hat.v, t.t, or omega
 * collapsing below 1e-300) stops early with *out_converged = 0 — mirrors the CPU
 * nimblecas::krylov::bicgstab, which remains authoritative. *out_resid is the TRUE
 * ||b - A x|| recomputed on the device at exit (never the recursive estimate) and
 * *out_converged is derived from it. Device dot reductions sum in block/tree order, so the
 * last bits may differ from the sequential CPU solver (each is a valid numerical solution).
 * Returns 0 on success, or a non-zero CUDA error code. */
int nimblecas_gpu_bicgstab_csr(const int* row_offsets, const int* col_indices,
                               const double* values, int n, int nnz, const double* b,
                               double* x, int max_iters, double tol, int* out_iters,
                               int* out_converged, double* out_resid);

/* Restarted GMRES(m) solve of a GENERAL (possibly non-symmetric) sparse system A x = b, with
 * A in CSR form: row_offsets length n+1, col_indices/values length nnz. x is the solution
 * (caller supplies the initial guess, typically zeros, in x on entry). Inner Arnoldi with
 * modified Gram-Schmidt builds a (restart+1)-vector Krylov basis (device memory
 * O(n*(restart+1))); Givens rotations track the residual on the host; the solver restarts
 * until the residual 2-norm <= tol*||b|| or max_iters total inner iterations. *out_resid is
 * the TRUE ||b - A x|| recomputed on the device at exit (never the Givens estimate) and
 * *out_converged is derived from it; running out of iterations is an outcome (0), not an
 * error. restart is clamped to n. Device dot reductions sum in block/tree order, so the last
 * bits may differ from the sequential CPU nimblecas::gmres, which remains authoritative.
 * Returns 0 on success, or a non-zero CUDA error code. */
int nimblecas_gpu_gmres_csr(const int* row_offsets, const int* col_indices,
                            const double* values, int n, int nnz, const double* b,
                            double* x, int max_iters, double tol, int restart,
                            int* out_iters, int* out_converged, double* out_resid);

/* Batched CG solve of K independent SYMMETRIC POSITIVE-DEFINITE sparse CSR systems, one CUDA
 * block per system, the whole iteration in-kernel (no per-iteration host sync). Layout:
 * x_off/nz_off are int prefix arrays (length K+1) of the per-system n_i / nnz_i;
 * row_offsets_cat concatenates each system's LOCAL row_offsets (system i starts at index
 * x_off[i] + i and has n_i + 1 entries); col_indices_cat/values_cat/b_cat/x_cat are
 * concatenated with LOCAL column indices. Each system iterates until its residual 2-norm
 * <= tol*||b_i|| or max_iters, writing per-system out_iters[i], out_converged[i] (1/0), and
 * the TRUE ||b_i - A_i x_i|| recomputed in-kernel to out_resid[i]. A non-SPD system breaks
 * down honestly (p.Ap <= 0 stops that system with converged 0) without affecting the others.
 * The per-block reduction tree has a FIXED 256-thread shape and each thread accumulates its
 * strided slice in index order, so the result is a pure function of the inputs — independent
 * of grid geometry and bitwise repeatable run-to-run — but NOT bit-for-bit equal to the
 * sequential CPU krylov::cg, which remains authoritative. Returns 0 on success, or a
 * non-zero CUDA error code. */
int nimblecas_gpu_batched_cg_csr(const int* row_offsets_cat, const int* col_indices_cat,
                                 const double* values_cat, const int* x_off,
                                 const int* nz_off, int num_systems, const double* b_cat,
                                 double* x_cat, int max_iters, double tol, int* out_iters,
                                 int* out_converged, double* out_resid);


/* --- FAMILY A: batched derivative pricing (gpu_pricing_kernels.cu) --- */

/* A Monte Carlo estimate in POD form: the price and its standard error. */
typedef struct {
    double price;
    double std_error;
} NimblecasMcEstimate;

/* Batched reproducible European Monte Carlo. Prices each of the n options over the SAME
 * counter stream [0, paths) with key = splitmix64(seed) — the identical Threefry-2x64-20
 * draw indexing as nimblecas.rng's counter_u64 — using antithetic variates, and writes
 * { price, std_error } to out[i]. The path range is decomposed into FIXED segments of
 * kMcSegPaths (4096) paths; one thread sums one segment serially in index order, and a
 * fixed-shape 256-thread block per option folds the segment partials — so the result is a
 * pure function of (opts, paths, seed), independent of launch geometry. Inputs must be
 * physically valid and paths in [1, 1e9] (the C++ wrapper validates). Returns 0 on success
 * or a non-zero CUDA error code. */
int nimblecas_gpu_mc_european_batch(const NimblecasBsOption* opts, int n,
                                    unsigned long long paths, unsigned long long seed,
                                    NimblecasMcEstimate* out);

/* Black-Scholes first-order Greeks in POD form (fields mirror pricing::Greeks). */
typedef struct {
    double price;
    double delta;
    double gamma;
    double vega;
    double theta;
    double rho;
} NimblecasBsGreeks;

/* Batched analytic Black-Scholes Greeks, one thread per option (grid-stride). Mirrors
 * pricing::black_scholes_greeks exactly (same d1/d2, same degenerate T==0/vol==0 collapse
 * with limit delta). Inputs must be physically valid — the C++ wrapper validates. Returns
 * 0 on success or a non-zero CUDA error code. */
int nimblecas_gpu_bs_greeks_batch(const NimblecasBsOption* opts, NimblecasBsGreeks* out,
                                  int n);

/* Extended Black-Scholes Greeks in POD form (fields mirror pricing::ExtendedGreeks). */
typedef struct {
    double vanna;
    double charm;
    double vomma;
    double veta;
    double speed;
    double zomma;
    double color;
    double lambda;
    double dual_delta;
    double dual_gamma;
    double epsilon;
    double vera;
    double ultima;
} NimblecasBsExtGreeks;

/* Batched extended Greeks, one thread per option (grid-stride). Mirrors
 * pricing::black_scholes_extended_greeks INCLUDING its central-finite-difference fields
 * (charm/color/veta with h = 1e-4*T; vera with hv = 1e-4*sig). Requires T > 0 and vol > 0
 * for every option — the C++ wrapper validates. Returns 0 on success or a non-zero CUDA
 * error code. */
int nimblecas_gpu_bs_extended_greeks_batch(const NimblecasBsOption* opts,
                                           NimblecasBsExtGreeks* out, int n);
/* --- FAMILY B: strategy payoff / P&L grid sweeps (gpu_sweep_kernels.cu) --- */

/* One signed strategy leg in POD form. Fields mirror optstrat::StrategyLeg; right is
 * 0 = call, 1 = put, 2 = underlying (strike ignored for underlying). */
typedef struct {
    double strike;
    double quantity;   /* signed: long (+) / short (-) */
    double premium;    /* per-unit price paid (option premium / underlying entry) */
    int right;         /* 0 call, 1 put, 2 underlying */
} NimblecasSweepLeg;

/* Aggregate expiry payoff / P&L sweep, one thread per grid point (grid-stride). For each
 * grid price s the thread sums quantity*terminal_value(s) over the legs IN ARRAY ORDER and,
 * when net_of_premium is non-zero, separately sums quantity*premium in array order and
 * subtracts — the exact operation sequence of optstrat's payoff_at/pnl_at. All arithmetic
 * uses the non-contracted __dadd_rn/__dsub_rn/__dmul_rn/fmax intrinsics so the result is
 * bit-equal to the CPU double evaluation (whose optstrat oracle is likewise pinned
 * FP_CONTRACT off) -- an exactly-reproducible piecewise-linear
 * computation, not a statistical one). Returns 0 on success or a non-zero CUDA error code. */
int nimblecas_gpu_strategy_grid(const NimblecasSweepLeg* legs, int n_legs,
                                const double* grid, int n_grid, int net_of_premium,
                                double* out);

/* One futures leg in POD form: scaled_quantity = quantity * contract_size (precomputed on
 * the host to preserve the CPU association), entry_price the per-unit entry. */
typedef struct {
    double scaled_quantity;
    double entry_price;
} NimblecasFuturesSweepLeg;

/* Uniform-settlement futures P&L sweep, one thread per grid point (grid-stride):
 * out[j] = sum_i scaled_quantity_i * (grid[j] - entry_price_i), legs in array order, with
 * the non-contracted __dsub_rn/__dmul_rn/__dadd_rn intrinsics — bit-equal to the CPU
 * FuturesStrategy::pnl_at_uniform evaluation. Returns 0 on success or a non-zero CUDA
 * error code. */
int nimblecas_gpu_futures_grid(const NimblecasFuturesSweepLeg* legs, int n_legs,
                               const double* grid, int n_grid, double* out);

/* --- FAMILY C: path-dependent MC (gpu_asian_kernels.cu) --- */

/* Batched reproducible arithmetic-average Asian Monte Carlo. Prices each of the n options
 * over the SAME counter stream [0, paths*steps) with key = splitmix64(seed) — identical
 * Threefry-2x64-20 draw indexing as nimblecas.rng's counter_u64 — and writes { price, std_error }
 * to out[i]. Path step t of path p draws counter index (p*steps + t). The path range is
 * decomposed into FIXED segments of kMcSegPaths (4096) paths; partials are folded by a
 * fixed-shape 256-thread block per option. Geometric control variate is CPU-only. Returns
 * 0 on success or a non-zero CUDA error code. */
int nimblecas_gpu_mc_asian_batch(const NimblecasBsOption* opts, int n, int steps,
                                 unsigned long long paths, unsigned long long seed,
                                 NimblecasMcEstimate* out);
/* --- FAMILY D: barrier MC (gpu_barrier_kernels.cu) --- */

/* Batched reproducible barrier option Monte Carlo. Prices each of the n options over the
 * SAME counter stream [0, paths*steps) with key = splitmix64(seed) — using the exact
 * per-path per-step counter indexing p*steps + t as pricing::barrier_option_mc — and
 * writes { price, std_error } to out[i]. Inputs must be physically valid, steps >= 1,
 * and barrier > 0 (the C++ wrapper validates). Returns 0 on success or a non-zero CUDA
 * error code. */
int nimblecas_gpu_mc_barrier_batch(const NimblecasBsOption* opts, int n, double barrier,
                                   int knock_in, int steps, unsigned long long paths,
                                   unsigned long long seed, NimblecasMcEstimate* out);

/* --- FAMILY E: Longstaff-Schwartz American MC (gpu_lsm_kernels.cu) --- */

/* Batched reproducible Longstaff-Schwartz American option Monte Carlo. Prices each of the n
 * options over the SAME counter stream [0, paths*steps) with key = splitmix64(seed) — using the
 * exact per-path per-step counter indexing p*steps + t as pricing::longstaff_schwartz_american.
 * Forward-simulates and stores the full price grid, then rolls backward t = steps-1..1, discounting
 * EVERY path each step and regressing continuation on {1,s,s^2} over the in-the-money paths (host
 * solve3). Fixed kLsmSegPaths (4096) segments + fixed-shape 256-thread reductions and NO atomicAdd
 * make the result a pure function of (opts, paths, steps, seed). Writes { price, std_error } to
 * out[i]. HONESTY: the Threefry draw BITS are bit-identical to the CPU counter RNG and the forward
 * grid matches to ~1e-6, but the American PRICE matches the CPU oracle only to ~1e-3 relative
 * (ill-conditioned regression + exact exercise-threshold flips). Inputs must be physically valid,
 * paths >= 4, steps >= 1 (the C++ wrapper validates). Returns 0 on success or a non-zero CUDA
 * error code. */
int nimblecas_gpu_lsm_american_batch(const NimblecasBsOption* opts, int n, int steps,
                                     unsigned long long paths, unsigned long long seed,
                                     NimblecasMcEstimate* out);

/* --- FAMILY F: control frequency-response sweeps (gpu_control_kernels.cu) --- */

int nimblecas_gpu_bode_sweep(const double* num, int n_num, const double* den, int n_den,
                            const double* omegas, int n_omega, double* out_mag_db,
                            double* out_phase_deg);

int nimblecas_gpu_nyquist_sweep(const double* num, int n_num, const double* den, int n_den,
                               const double* omegas, int n_omega, double* out_re,
                               double* out_im);

/* --- FAMILY G: batched wavelet transforms (gpu_wavelet_kernels.cu) --- */

/* Batched 1D discrete wavelet transform for an arbitrary FilterBank. `data` holds `batch`
 * contiguous signal blocks of `len` samples each (len must be even). `lo` and `hi` are analysis
 * low-pass and high-pass filters of length `flen`. For each block, writes its len/2 approximation
 * coefficients followed by its len/2 detail coefficients to `out`. Returns 0 on success or a
 * non-zero CUDA error code. */
int nimblecas_gpu_dwt_batch(const double* data, int batch, int len, const double* lo,
                            const double* hi, int flen, double* out);

/* Batched 1D stationary wavelet transform (level 1) for an arbitrary FilterBank. `data` holds
 * `batch` contiguous signal blocks of `len` samples each. For each block, writes its `len`
 * approximation coefficients followed by its `len` detail coefficients to `out` (total 2*len
 * per block). Returns 0 on success or a non-zero CUDA error code. */
int nimblecas_gpu_swt_batch(const double* data, int batch, int len, const double* lo,
                            const double* hi, int flen, double* out);

/* --- FAMILY H: quasi-Monte-Carlo (gpu_qmc_kernels.cu) --- */

int nimblecas_gpu_l2_star_discrepancy(const double* points, int n, int dimension, double* out);
int nimblecas_gpu_sobol_batch(const unsigned int* dir_numbers, int dir_stride,
                              unsigned long long n0, int count, int dimension, double* out);
int nimblecas_gpu_halton_batch(const int* primes, unsigned long long n0, int count,
                               int dimension, double* out);

/* --- FAMILY I: batched Levenberg-Marquardt curve fitting (gpu_lmfit_kernels.cu) --- */

/* Batched LM curve fit over num_problems independent problems, one CUDA block per
 * problem, the whole LM iteration in-kernel. Layout (all offsets are int prefix
 * arrays of length num_problems+1, validated by the C++ wrapper):
 *   model[k]      : model selector (0 poly, 1 exp, 2 gauss, 3 logistic, 4 sinusoid,
 *                   5 power law) for problem k
 *   t_cat / y_cat : concatenated abscissae/observations; problem k spans
 *                   [pt_off[k], pt_off[k+1]) with n_k = pt_off[k+1]-pt_off[k]
 *   theta_cat     : concatenated parameters, prefix th_off, m_k = th_off[k+1]-th_off[k]
 *                   (1 <= m_k <= 8, m_k <= n_k). IN: theta0. OUT: final theta.
 *   jac_off       : prefix offsets for column-major per-problem Jacobian scratch (n_k * m_k)
 *   use_fd        : 0 = analytic Jacobian, 1 = in-kernel forward FD with
 *                   h_j = fd_step*(1+|theta_j|) per column
 * Each problem iterates the exact CPU-oracle LM control flow (accept iff the trial
 * 2-norm strictly decreases; lambda /3 floor 1e-12 on accept, *4 on reject, stop at
 * lambda > 1e18 or 40 inner tries; convergence when ||r|| <= tol or ||J^T r||_inf
 * <= tol) and writes per-problem out_iters[k], out_converged[k] (1/0), and the TRUE
 * final ||r|| recomputed in-kernel to out_resid[k]. Per-block reductions have a
 * FIXED 256-thread tree shape with index-ordered strided accumulation, so each
 * problem's result is a pure function of its own inputs — independent of grid
 * geometry, independent of the other problems in the batch, and bitwise repeatable
 * run-to-run — but NOT bit-for-bit equal to the CPU nlsolve oracle, which remains
 * authoritative. Returns 0 on success, or a non-zero CUDA error code. */
int nimblecas_gpu_batched_lm_curvefit(
    const int* model, const double* t_cat, const double* y_cat, const int* pt_off,
    double* theta_cat, const int* th_off, const int* jac_off, int num_problems, int max_iter,
    double tol, double lambda0, int use_fd, double fd_step,
    int* out_iters, int* out_converged, double* out_resid);

/* --- FAMILY J: DLMF special functions batch (CUDA / ROCm HIP / Metal) --- */

/* Batch principal Lambert W_0(x[i]) for x[i] >= -1/e. Writes out_status[i] = 0 on ok,
 * 1 on domain_error (x < -1/e or non-finite). Returns 0 on launch/transfer success. */
int nimblecas_gpu_lambert_w0_batch(const double* x, int n, double* out, int* out_status);

/* Batch Dawson's integral D(x[i]) for finite x[i]. */
int nimblecas_gpu_dawson_batch(const double* x, int n, double* out, int* out_status);

/* Batch imaginary error function erfi(x[i]) for finite x[i]. */
int nimblecas_gpu_erfi_batch(const double* x, int n, double* out, int* out_status);

/* Batch dilogarithm Li_2(x[i]) for x[i] <= 1. */
int nimblecas_gpu_dilog_batch(const double* x, int n, double* out, int* out_status);

/* --- FAMILY K: SDE ensemble terminal simulation (CUDA / ROCm HIP / Metal) --- */

/* Batch SDE terminal simulator for Geometric Brownian Motion (model=0: a=mu*x, b=sigma*x)
 * and Ornstein-Uhlenbeck (model=1: a=mu*(theta - x), b=sigma).
 * scheme: 0 = Euler-Maruyama, 1 = Milstein, 2 = Weak Platen RK2.
 * Uses stateless counter_u64(splitmix64(seed ^ path_idx), step) so every path is
 * independent and reproducible across GPU backends. */
int nimblecas_gpu_sde_terminal_batch(int model, int scheme, double x0, double p1, double p2,
                                     double p3, double T, uint64_t steps, uint64_t paths,
                                     uint64_t seed, double* out_terminals);

#ifdef __cplusplus
}  // extern "C"
#endif

#endif  // NIMBLECAS_GPU_BRIDGE_H


