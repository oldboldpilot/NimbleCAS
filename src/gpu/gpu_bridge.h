// The interface between nimblecas.gpu and the GPU kernels (CUDA, ROCm, Metal).
// @author Olumuyiwa Oluwasanmi
//
// nvcc compiles the CUDA kernels against libstdc++ and clang compiles the module against
// libc++. Their std::span are different types with different mangled names, so a function that
// takes one cannot be linked with a caller that passes the other. cuda::std::span is the same
// type on both sides. The ROCm and Metal kernels use the module's own standard library, and
// with it std::span.
//
// Every function returns 0, or a non-zero code of the backend when a call to it failed. The
// caller has checked the sizes and the values; sizes that follow from another view are not
// passed again. Views must not overlap an output view.

#ifndef NIMBLECAS_GPU_BRIDGE_H
#define NIMBLECAS_GPU_BRIDGE_H

#include <cstddef>
#include <cstdint>
#ifdef NIMBLECAS_GPU_CUDA
#include <cuda/std/span>
#else
#include <span>
#endif

namespace nimblecas::gpu_bridge {

// A view of host memory.
#ifdef NIMBLECAS_GPU_CUDA
template <typename T>
using HostView = cuda::std::span<T>;
#else
template <typename T>
using HostView = std::span<T>;
#endif

// Number of devices (0 if there is none or the runtime is unavailable).
[[nodiscard]] auto device_count() -> int;

// --- Search, graphs and sequences -------------------------------------------

// First-argument clause probe, the mirror of nimblecas.logic_index: bit c of row g is set iff
// clause c is a CANDIDATE for goal g, that is iff goal_keys[g] == 0 || clause_keys[c] == 0 ||
// the two are equal; a key of 0 means "unknown, matches anything". `rows` holds one row of
// (clause_keys.size() + 63) / 64 words for each goal. The CPU path is AUTHORITATIVE; the
// kernel must produce the same bits.
[[nodiscard]] auto index_probe_batch(HostView<const std::uint64_t> clause_keys,
                                     HostView<const std::uint64_t> goal_keys,
                                     HostView<std::uint64_t> rows) -> int;

// Levenshtein distance of each pair of sequences of code points. Pair i is
// a_flat[a_offsets[i], a_offsets[i+1]) and the same of b; the offsets have distances.size() + 1
// entries, and the shorter sequence of a pair has at most 256 elements.
[[nodiscard]] auto edit_distance_batch(HostView<const int> a_flat, HostView<const int> a_offsets,
                                       HostView<const int> b_flat, HostView<const int> b_offsets,
                                       HostView<int> distances) -> int;

// Level-synchronous BFS over a CSR graph with distances.size() vertices: the hop distance from
// `source`, -1 where unreachable (everywhere, when the source is out of range).
[[nodiscard]] auto bfs(HostView<const int> row_offsets, HostView<const int> col_indices,
                       int source, HostView<int> distances) -> int;

// Number of solutions of the n-queens problem, one thread for each placement of the first two
// rows. n > 31 is an error: the masks have 32 bits.
[[nodiscard]] auto nqueens_count(int n, std::uint64_t& count) -> int;

// --- Polynomials, transforms and matrices ------------------------------------

// values[i] = the polynomial with the coefficients `coeffs` (low degree first) at x[i].
[[nodiscard]] auto poly_eval(HostView<const double> coeffs, HostView<const double> x,
                             HostView<double> values) -> int;

// The equal-weight average (1/n) * sum p(x_i) over the sample points x that the caller
// supplies. The device sums in block and tree order, so the last bits can differ from a
// left-to-right sum on the CPU; each is a valid estimate.
[[nodiscard]] auto qmc_poly_integrate(HostView<const double> coeffs, HostView<const double> x,
                                      double& mean) -> int;

// One level of the orthonormal Haar transform of `batch` contiguous signals of even length. Each
// block of `out` holds the approximation coefficients, then the detail coefficients.
[[nodiscard]] auto haar_dwt_batch(HostView<const double> data, int batch, HostView<double> out)
    -> int;

// C_b = A_b * B_b for `batch` contiguous row-major problems, A_b of m x k and B_b of k x n.
[[nodiscard]] auto batched_matmul(HostView<const double> a, HostView<const double> b,
                                  HostView<double> c, int batch, int m, int k, int n) -> int;

// Forward DFT X_k = sum_j x_j e^{-2*pi*i*k*j/n} of `batch` contiguous signals of n complex
// samples stored as (re, im) pairs. n is a power of two, at most 2048 (one signal must fit the
// shared memory of a block); another n is an error.
[[nodiscard]] auto fft_batch(HostView<const double> in, HostView<double> out, int batch, int n)
    -> int;

// One level of the discrete wavelet transform of `batch` contiguous signals of even length with
// the analysis filters lo and hi, which have equal lengths. Layout as haar_dwt_batch.
[[nodiscard]] auto dwt_batch(HostView<const double> data, int batch, HostView<const double> lo,
                             HostView<const double> hi, HostView<double> out) -> int;

// Level 1 of the stationary wavelet transform. For each signal of length len, `out` holds len
// approximation coefficients, then len detail coefficients.
[[nodiscard]] auto swt_batch(HostView<const double> data, int batch, HostView<const double> lo,
                             HostView<const double> hi, HostView<double> out) -> int;

// --- Sparse linear systems ---------------------------------------------------

// A square matrix in CSR form: row_offsets has n + 1 entries.
struct CsrView {
    HostView<const int> row_offsets;
    HostView<const int> col_indices;
    HostView<const double> values;
};
struct SolveOutcome {
    int iterations;
    int converged;    // 1 or 0
    double residual;  // the 2-norm of b - A x
};

// The three solvers start from the guess in x and stop when the residual 2-norm is at most
// tol * ||b|| or after max_iters. Their dot products sum in block and tree order, so the last
// bits can differ from the CPU solvers of nimblecas.krylov, which remain authoritative.

// Conjugate gradients for a SYMMETRIC POSITIVE-DEFINITE matrix. p.Ap <= 1e-300 is a breakdown:
// the solver stops and has not converged.
[[nodiscard]] auto cg_csr(const CsrView& a, HostView<const double> b, HostView<double> x,
                          int max_iters, double tol, SolveOutcome& outcome) -> int;

// BiCGStab for a GENERAL matrix. A breakdown (rho, r0hat.v, t.t or omega below 1e-300) stops it
// early. The residual is recomputed at the end, and `converged` is derived from it.
[[nodiscard]] auto bicgstab_csr(const CsrView& a, HostView<const double> b, HostView<double> x,
                                int max_iters, double tol, SolveOutcome& outcome) -> int;

// Restarted GMRES for a GENERAL matrix: modified Gram-Schmidt on the device, Givens rotations on
// the host. max_iters counts inner iterations; `restart` >= 1 is limited to n; the basis takes
// n * (restart + 1) doubles. The residual is recomputed at the end, as in bicgstab_csr.
[[nodiscard]] auto gmres_csr(const CsrView& a, HostView<const double> b, HostView<double> x,
                             int max_iters, double tol, int restart, SolveOutcome& outcome) -> int;

// Conjugate gradients for independent systems, one block for each, with the whole iteration in
// the kernel. System i has the unknowns [x_offsets[i], x_offsets[i+1]) of b and x and the entries
// [nz_offsets[i], nz_offsets[i+1]) of the matrix; its row offsets start at x_offsets[i] + i, and
// row offsets and column indices are local to the system. The residuals are recomputed at the
// end. The breakdown of one system does not affect another, and the result of a system is a pure
// function of its input.
[[nodiscard]] auto batched_cg_csr(const CsrView& systems, HostView<const int> x_offsets,
                                  HostView<const int> nz_offsets, HostView<const double> b,
                                  HostView<double> x, int max_iters, double tol,
                                  HostView<SolveOutcome> outcomes) -> int;

// --- Option pricing ----------------------------------------------------------

// Fields mirror nimblecas::pricing::OptionSpec. The options that the caller passes are
// physically valid: spot > 0, strike > 0, time >= 0, volatility >= 0.
struct BsOption {
    double spot;
    double strike;
    double rate;
    double dividend;
    double volatility;
    double time;
    int is_call;  // 1 for a call, 0 for a put
};
struct McEstimate {
    double price;
    double std_error;
};
struct BsGreeks {
    double price;
    double delta;
    double gamma;
    double vega;
    double theta;
    double rho;
};
struct BsExtGreeks {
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
};

// Black-Scholes-Merton prices.
[[nodiscard]] auto black_scholes_batch(HostView<const BsOption> options, HostView<double> prices)
    -> int;
// The same numbers from a launch that is captured into a CUDA graph and replayed `iterations`
// times (at least once), which measures repeated pricing of a grid of fixed shape.
[[nodiscard]] auto black_scholes_batch_graphed(HostView<const BsOption> options,
                                               HostView<double> prices, int iterations) -> int;
// Mirrors pricing::black_scholes_greeks, with its limits for time == 0 or volatility == 0.
[[nodiscard]] auto bs_greeks_batch(HostView<const BsOption> options, HostView<BsGreeks> greeks)
    -> int;
// Mirrors pricing::black_scholes_extended_greeks with its central differences for charm, color,
// veta (step 1e-4 * time) and vera (step 1e-4 * volatility). Needs time > 0 and volatility > 0.
[[nodiscard]] auto bs_extended_greeks_batch(HostView<const BsOption> options,
                                            HostView<BsExtGreeks> greeks) -> int;

// The Monte Carlo pricers draw from the counter stream of nimblecas.rng with the key
// splitmix64(seed), the same for every option; step t of path p has the counter p * steps + t.
// Segments of 4096 paths are summed in order and folded by a tree of fixed shape, so a result
// depends on the arguments only, not on the launch.

// European options with antithetic variates; 1 <= paths <= 1e9.
[[nodiscard]] auto mc_european_batch(HostView<const BsOption> options, std::uint64_t paths,
                                     std::uint64_t seed, HostView<McEstimate> estimates) -> int;
// Arithmetic-average Asian options, without the control variate of the CPU pricer.
[[nodiscard]] auto mc_asian_batch(HostView<const BsOption> options, int steps,
                                  std::uint64_t paths, std::uint64_t seed,
                                  HostView<McEstimate> estimates) -> int;
// Options with one barrier > 0, monitored at every step.
[[nodiscard]] auto mc_barrier_batch(HostView<const BsOption> options, double barrier,
                                    bool knock_in, int steps, std::uint64_t paths,
                                    std::uint64_t seed, HostView<McEstimate> estimates) -> int;
// American options by Longstaff-Schwartz regression on {1, s, s^2}; paths >= 4 and
// paths * (steps + 1) <= 5e8. The draws equal those of the CPU pricer, but the price agrees only
// to about 1e-3: the regression is ill-conditioned and the exercise test is a threshold.
[[nodiscard]] auto lsm_american_batch(HostView<const BsOption> options, int steps,
                                      std::uint64_t paths, std::uint64_t seed,
                                      HostView<McEstimate> estimates) -> int;

// --- Payoff grids ------------------------------------------------------------

// Fields mirror optstrat::StrategyLeg.
struct SweepLeg {
    double strike;    // ignored for the underlying
    double quantity;  // long > 0, short < 0
    double premium;   // the price paid for one unit
    int right;        // 0 call, 1 put, 2 underlying
};
struct FuturesSweepLeg {
    double scaled_quantity;  // quantity * contract size, multiplied on the host as the CPU does
    double entry_price;
};

// The payoff at expiry, or the profit when net_of_premium, for each price of the grid. The legs
// are summed in order by operations that are never contracted, so the values equal those of
// optstrat bit for bit.
[[nodiscard]] auto strategy_grid(HostView<const SweepLeg> legs, HostView<const double> prices,
                                 bool net_of_premium, HostView<double> out) -> int;
// sum_i scaled_quantity_i * (price - entry_price_i), equal to futures::pnl_at_uniform.
[[nodiscard]] auto futures_grid(HostView<const FuturesSweepLeg> legs,
                                HostView<const double> prices, HostView<double> out) -> int;

// --- Frequency responses -----------------------------------------------------

// H(i w) = numerator(i w) / denominator(i w), coefficients low degree first: 20 log10 |H| and
// arg H in degrees, or the real and imaginary parts.
[[nodiscard]] auto bode_sweep(HostView<const double> numerator, HostView<const double> denominator,
                              HostView<const double> omegas, HostView<double> magnitude_db,
                              HostView<double> phase_deg) -> int;
[[nodiscard]] auto nyquist_sweep(HostView<const double> numerator,
                                 HostView<const double> denominator,
                                 HostView<const double> omegas, HostView<double> re,
                                 HostView<double> im) -> int;

// --- Quasi-Monte Carlo -------------------------------------------------------

// Warnock's closed form for a row-major set of points.
[[nodiscard]] auto l2_star_discrepancy(HostView<const double> points, int dimension,
                                       double& discrepancy) -> int;
// Row-major points n0, n0 + 1, ... of the Sobol' sequence (32 direction numbers for each
// dimension) and of the Halton sequence (one prime for each dimension).
[[nodiscard]] auto sobol_batch(HostView<const std::uint32_t> directions, std::uint64_t n0,
                               int dimension, HostView<double> points) -> int;
[[nodiscard]] auto halton_batch(HostView<const int> primes, std::uint64_t n0,
                                HostView<double> points) -> int;

// --- Levenberg-Marquardt curve fits ------------------------------------------

// Problem k has the model models[k] (0 polynomial, 1 exponential, 2 gaussian, 3 logistic,
// 4 sinusoid, 5 power law), the observations [pt_offsets[k], pt_offsets[k+1]) of t and y and the
// parameters [th_offsets[k], th_offsets[k+1]) of theta, at most 8 and no more than observations.
// jac_offsets has the running sums of observations * parameters.
struct LmProblems {
    HostView<const int> models;
    HostView<const double> t;
    HostView<const double> y;
    HostView<const int> pt_offsets;
    HostView<const int> th_offsets;
    HostView<const int> jac_offsets;
};
struct LmControl {
    int max_iter;
    double tol;
    double lambda0;
    bool forward_differences;  // instead of the analytic Jacobian, step fd_step * (1 + |theta_j|)
    double fd_step;
};
// Fits every problem, one block for each, with the control flow of nlsolve::levenberg_marquardt.
// theta holds the starting points and receives the final parameters; the residual norms are
// recomputed at the end. The result of a problem depends on its input only, and repeats bit for
// bit, but can differ from the CPU solver, which remains authoritative.
[[nodiscard]] auto batched_lm_curvefit(const LmProblems& problems, const LmControl& control,
                                       HostView<double> theta, HostView<SolveOutcome> outcomes)
    -> int;

// --- Special functions and stochastic differential equations -----------------

// Lambert W_0, Dawson's integral, erfi and the dilogarithm of each x[i]. status[i] is 0, or 1
// where x[i] is outside the domain, or 2 where the value overflows.
[[nodiscard]] auto lambert_w0_batch(HostView<const double> x, HostView<double> values,
                                    HostView<int> status) -> int;
[[nodiscard]] auto dawson_batch(HostView<const double> x, HostView<double> values,
                                HostView<int> status) -> int;
[[nodiscard]] auto erfi_batch(HostView<const double> x, HostView<double> values,
                              HostView<int> status) -> int;
[[nodiscard]] auto dilog_batch(HostView<const double> x, HostView<double> values,
                               HostView<int> status) -> int;

// Geometric Brownian motion (model 0: drift p1 x, diffusion p2 x) or Ornstein-Uhlenbeck (model 1:
// drift p1 (p2 - x), diffusion p3), by Euler-Maruyama (scheme 0), Milstein (1) or the weak Platen
// method of order 2 (2).
struct SdeProblem {
    int model;
    int scheme;
    double x0;
    double p1;
    double p2;
    double p3;
    double T;
    std::uint64_t steps;
    std::uint64_t seed;
};
// The value at time T of terminals.size() paths; path i depends on the seed and i only.
[[nodiscard]] auto sde_terminal_batch(const SdeProblem& problem, HostView<double> terminals)
    -> int;

}  // namespace nimblecas::gpu_bridge

// Kernels that still use the C interface.
#include <stdint.h>
extern "C" {
typedef struct {
    double spot;
    double strike;
    double rate;
    double dividend;
    double volatility;
    double time;
    int is_call;
} NimblecasBsOption;
typedef struct {
    double price;
    double std_error;
} NimblecasMcEstimate;
typedef struct {
    double price;
    double delta;
    double gamma;
    double vega;
    double theta;
    double rho;
} NimblecasBsGreeks;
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
int nimblecas_gpu_device_count(void);
int nimblecas_gpu_poly_eval(const double* coeffs, int n_coeffs,
                            const double* x, double* out, int n);
int nimblecas_gpu_edit_distance_batch(const int* a_flat, const int* a_off, const int* b_flat,
                                      const int* b_off, int pairs, int* out);
int nimblecas_gpu_bfs(const int* row_offsets, const int* col_indices, int num_vertices,
                      int num_edges, int source, int* dist);
int nimblecas_gpu_nqueens_count(int n, unsigned long long* out_count);
int nimblecas_gpu_qmc_poly_integrate(const double* coeffs, int n_coeffs, const double* x, int n,
                                     double* out_mean);
int nimblecas_gpu_haar_dwt_batch(const double* data, int batch, int len, double* out);
int nimblecas_gpu_batched_matmul(const double* a, const double* b, double* c, int batch, int m,
                                 int k, int n);
int nimblecas_gpu_fft_batch(const double* in, double* out, int batch, int n);
int nimblecas_gpu_black_scholes_batch(const NimblecasBsOption* opts, double* out, int n);
int nimblecas_gpu_black_scholes_batch_graphed(const NimblecasBsOption* opts, double* out,
                                              int n, int iterations);
int nimblecas_gpu_cg_csr(const int* row_offsets, const int* col_indices, const double* values,
                         int n, int nnz, const double* b, double* x, int max_iters, double tol,
                         int* out_iters, int* out_converged, double* out_resid);
int nimblecas_gpu_bicgstab_csr(const int* row_offsets, const int* col_indices,
                               const double* values, int n, int nnz, const double* b,
                               double* x, int max_iters, double tol, int* out_iters,
                               int* out_converged, double* out_resid);
int nimblecas_gpu_gmres_csr(const int* row_offsets, const int* col_indices,
                            const double* values, int n, int nnz, const double* b,
                            double* x, int max_iters, double tol, int restart,
                            int* out_iters, int* out_converged, double* out_resid);
int nimblecas_gpu_batched_cg_csr(const int* row_offsets_cat, const int* col_indices_cat,
                                 const double* values_cat, const int* x_off,
                                 const int* nz_off, int num_systems, const double* b_cat,
                                 double* x_cat, int max_iters, double tol, int* out_iters,
                                 int* out_converged, double* out_resid);
int nimblecas_gpu_mc_european_batch(const NimblecasBsOption* opts, int n,
                                    unsigned long long paths, unsigned long long seed,
                                    NimblecasMcEstimate* out);
int nimblecas_gpu_bs_greeks_batch(const NimblecasBsOption* opts, NimblecasBsGreeks* out,
                                  int n);
int nimblecas_gpu_bs_extended_greeks_batch(const NimblecasBsOption* opts,
                                           NimblecasBsExtGreeks* out, int n);
int nimblecas_gpu_mc_asian_batch(const NimblecasBsOption* opts, int n, int steps,
                                 unsigned long long paths, unsigned long long seed,
                                 NimblecasMcEstimate* out);
int nimblecas_gpu_mc_barrier_batch(const NimblecasBsOption* opts, int n, double barrier,
                                   int knock_in, int steps, unsigned long long paths,
                                   unsigned long long seed, NimblecasMcEstimate* out);
int nimblecas_gpu_lsm_american_batch(const NimblecasBsOption* opts, int n, int steps,
                                     unsigned long long paths, unsigned long long seed,
                                     NimblecasMcEstimate* out);
int nimblecas_gpu_bode_sweep(const double* num, int n_num, const double* den, int n_den,
                            const double* omegas, int n_omega, double* out_mag_db,
                            double* out_phase_deg);
int nimblecas_gpu_nyquist_sweep(const double* num, int n_num, const double* den, int n_den,
                               const double* omegas, int n_omega, double* out_re,
                               double* out_im);
int nimblecas_gpu_dwt_batch(const double* data, int batch, int len, const double* lo,
                            const double* hi, int flen, double* out);
int nimblecas_gpu_swt_batch(const double* data, int batch, int len, const double* lo,
                            const double* hi, int flen, double* out);
int nimblecas_gpu_l2_star_discrepancy(const double* points, int n, int dimension, double* out);
int nimblecas_gpu_sobol_batch(const unsigned int* dir_numbers, int dir_stride,
                              unsigned long long n0, int count, int dimension, double* out);
int nimblecas_gpu_halton_batch(const int* primes, unsigned long long n0, int count,
                               int dimension, double* out);
int nimblecas_gpu_batched_lm_curvefit(
    const int* model, const double* t_cat, const double* y_cat, const int* pt_off,
    double* theta_cat, const int* th_off, const int* jac_off, int num_problems, int max_iter,
    double tol, double lambda0, int use_fd, double fd_step,
    int* out_iters, int* out_converged, double* out_resid);
int nimblecas_gpu_lambert_w0_batch(const double* x, int n, double* out, int* out_status);
int nimblecas_gpu_dawson_batch(const double* x, int n, double* out, int* out_status);
int nimblecas_gpu_erfi_batch(const double* x, int n, double* out, int* out_status);
int nimblecas_gpu_dilog_batch(const double* x, int n, double* out, int* out_status);
int nimblecas_gpu_sde_terminal_batch(int model, int scheme, double x0, double p1, double p2,
                                     double p3, double T, uint64_t steps, uint64_t paths,
                                     uint64_t seed, double* out_terminals);
}

#endif  // NIMBLECAS_GPU_BRIDGE_H
