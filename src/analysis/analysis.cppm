// NimbleCAS numerical / exact analysis: conditioning, convergence, Lyapunov stability.
// @author Olumuyiwa Oluwasanmi
//
// This module sits on top of the exact rational Matrix substrate (nimblecas.matrix)
// and the Routh-Hurwitz stability engine (nimblecas.dynamics). It groups three
// classical analysis facilities and is scrupulously honest about which results are
// EXACT over the rationals Q and which are NUMERICAL (double) estimates:
//
//   CONDITION NUMBER
//     condition_1 / condition_inf : kappa_p(A) = ||A||_p * ||A^{-1}||_p for p = 1 and
//        p = infinity. Both norms (max abs column sum / max abs row sum) and the inverse
//        are computed with exact Rational arithmetic, so kappa_1 and kappa_inf are EXACT.
//     condition_2_estimate         : the spectral condition number sigma_max/sigma_min,
//        obtained by power iteration on A^T A in double precision -- NUMERICAL, an estimate.
//
//   CONVERGENCE TESTS for a series sum a_n
//     ratio_test  : L = lim |a_{n+1}/a_n|. When the ratio is a constant rational (e.g. a
//        geometric series) the limit is detected and returned EXACTLY over Q; otherwise a
//        NUMERICAL estimate of the finite-n ratio is reported (a documented heuristic).
//     root_test / comparison_test / integral_test / alternating_series_test : NUMERICAL
//        (double) verdicts. The alternating (Leibniz) test is exact in its logic but
//        evaluated on sampled doubles.
//
//   LYAPUNOV
//     lyapunov_solve  : the continuous equation A^T P + P A = -Q solved EXACTLY over Q by
//        vectorization -- (I (x) A^T + A^T (x) I) vec(P) = -vec(Q) -- an exact rational
//        linear solve (Matrix::solve on the Kronecker-sum system).
//     stein_solve     : the discrete Stein equation A^T P A - P = -Q, likewise EXACT via
//        (A^T (x) A^T - I) vec(P) = -vec(Q).
//     is_positive_definite : Sylvester's criterion -- all leading principal minors > 0,
//        each an EXACT rational determinant (assumes a symmetric input, as the Lyapunov
//        solution is for symmetric Q).
//     is_stable_lyapunov   : continuous-LTI asymptotic stability, decided EXACTLY -- pick
//        Q = I, solve the Lyapunov equation, and test P > 0 by Sylvester's criterion.
//     stability_cross_check: cross-checks the exact Lyapunov verdict against the exact
//        Routh-Hurwitz verdict (nimblecas.dynamics) on the characteristic polynomial.
//     lyapunov_exponent    : the leading Lyapunov exponent of a Jacobian product,
//        (1/n) log ||J_n ... J_1||, by probe-vector growth in double precision --
//        NUMERICAL, an estimate.
//
// Every fallible step is threaded on the Result railway; dimension violations surface as
// MathError::domain_error and int64 arithmetic boundaries as MathError::overflow.

export module nimblecas.analysis;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.dynamics;
import nimblecas.eigensolve;

export namespace nimblecas {

// ===========================================================================
// Condition number.
// ===========================================================================

// ||A||_1 = max over columns j of sum_i |a_ij| (max absolute column sum). EXACT over Q.
// Requires a non-empty matrix; a 0x0 / 0-column matrix yields domain_error.
// This is operator_norm_1 of nimblecas.semigroup, which gives 0 for an empty matrix.
[[nodiscard]] auto matrix_norm_1(const Matrix& a) -> Result<Rational>;

// ||A||_inf = max over rows i of sum_j |a_ij| (max absolute row sum). EXACT over Q.
// Requires a non-empty matrix; a 0-row matrix yields domain_error.
// This is operator_norm_inf of nimblecas.semigroup, which gives 0 for an empty matrix.
[[nodiscard]] auto matrix_norm_inf(const Matrix& a) -> Result<Rational>;

// kappa_1(A) = ||A||_1 * ||A^{-1}||_1, EXACT over Q. Requires a square, nonsingular
// matrix (a singular or non-square A yields domain_error from the inverse).
[[nodiscard]] auto condition_1(const Matrix& a) -> Result<Rational>;

// kappa_inf(A) = ||A||_inf * ||A^{-1}||_inf, EXACT over Q. Same requirements as above.
[[nodiscard]] auto condition_inf(const Matrix& a) -> Result<Rational>;

// The spectral condition number kappa_2(A) = sigma_max / sigma_min, where the singular
// values sigma are the square roots of the eigenvalues of A^T A. NUMERICAL: the largest
// singular value of A times that of the exactly computed A^{-1}, each by one-sided Jacobi in
// double precision -- an ESTIMATE, not an exact rational value. Requires a square,
// nonsingular matrix (singular => domain_error).
[[nodiscard]] auto condition_2_estimate(const Matrix& a) -> Result<double>;

// ===========================================================================
// Convergence tests for a series sum a_n.
// ===========================================================================

// A real-valued sequence term a_n (n >= 0). Total, never fails by signature.
using RealSequence = std::function<double(std::int64_t)>;

// An exact rational sequence term a_n (n >= 0). Total, never fails by signature.
using RationalSequence = std::function<Rational(std::int64_t)>;

enum class Verdict : std::uint8_t { converges, diverges, inconclusive };

[[nodiscard]] auto to_string_view(Verdict v) noexcept -> std::string_view;

// Result of the ratio (d'Alembert) test.
struct RatioTest {
    Verdict verdict{Verdict::inconclusive};
    // `exact` == true means the decisive statistic was a CONSTANT RATIONAL across the
    // sampled indices, and that constant is taken as the exact rational limit in
    // `exact_limit`. This is a sampling determination, not a proof of constancy: it is
    // correct for the intended inputs (geometric / bounded-degree rational-function ratios),
    // but a pathological sequence engineered to match the statistic at every sampled index
    // yet differ elsewhere could defeat it. The samples are spread widely enough that only a
    // very-high-degree crafted sequence could do so; realistic inputs cannot.
    bool exact{false};
    std::optional<Rational> exact_limit;  // the constant rational limit when `exact`
    double numeric_limit{0.0};              // a double view of the limit / finite-n estimate
};

// Ratio test on the exact rational term a_n. If |a_{n+1}/a_n| is a CONSTANT RATIONAL across
// the widely-spread sampled indices (as for a geometric series a_n = c r^n, whose ratio is
// exactly |r| at every n), that constant is taken as the limit L and the verdict follows
// from it: L < 1 converges, L > 1 diverges, L == 1 inconclusive. Otherwise the limit is not
// pinned down and a NUMERICAL finite-n estimate is reported with an inconclusive verdict --
// a few finite samples cannot distinguish a genuine L < 1 from L -> 1 (the harmonic series
// has ratios n/(n+1) -> 1 yet diverges). See RatioTest::exact for the sampling caveat.
[[nodiscard]] auto ratio_test(const RationalSequence& a) -> RatioTest;

// Result of a numerical convergence test.
struct NumericTest {
    Verdict verdict{Verdict::inconclusive};
    double numeric_limit{0.0};  // the computed test statistic (NUMERICAL estimate)
};

// Root (Cauchy) test: estimate L = lim |a_n|^{1/n} at the sample index n (NUMERICAL).
// L < 1 converges, L > 1 diverges. Inconclusive if the estimate is within 0.1 of 1, if n < 2,
// or if the estimates at n/2 and n lie on different sides of 1 or are closing in on it.
[[nodiscard]] auto root_test(const RealSequence& a, std::int64_t n = 64) -> NumericTest;

// The NUMERICAL tests are evidence from finitely many terms, not proofs: a sequence that
// behaves differently past the sampled range is judged by what was sampled. None of them
// samples more than kMaxSeriesSamples terms; a request for more is inconclusive (or
// not_implemented where the result is a Result).
inline constexpr std::int64_t kMaxSeriesSamples = 1 << 20;

// Direct comparison test (NUMERICAL). Given the known behaviour of a non-negative
// reference b_n, decide a_n by term-wise domination over n = 1..samples:
//   b converges and 0 <= a_n <= b_n for all sampled n  => a converges
//   b diverges  and a_n >= b_n >= 0 for all sampled n   => a diverges
//   otherwise                                           => inconclusive
[[nodiscard]] auto comparison_test(const RealSequence& a, const RealSequence& b,
                                   Verdict b_behaviour, std::int64_t samples = 200) -> Verdict;

// Integral test hook (NUMERICAL). For a non-negative, non-increasing f, sum a_n converges iff
// the improper integral of f converges. With the trapezoidal rule on the integer grid and N =
// upper rounded down to a multiple of 4, the increments over [N/4, N/2], [N/2, N] and [N, 2N]
// are compared. The last ratio at most 0.85 and not above the one before (as for a power or a
// geometric decay; logarithms have rising ratios) converges, an increment that does not shrink,
// with a ratio that is not falling (as it does for a slow geometric decay), diverges, anything else is inconclusive, as is upper < 16 or an f that is not finite, non-negative and non-increasing where sampled.
// `numeric_limit` carries the partial integral I(N).
[[nodiscard]] auto integral_test(const RealSequence& f, std::int64_t upper = 4096) -> NumericTest;

// Alternating-series (Leibniz) test (NUMERICAL). `magnitude` supplies b_n = |a_n| >= 0 of
// an alternating series sum (-1)^n b_n. For b_n non-increasing on n = 1..samples: converges
// when b_{2 samples} is at most 0.85 b_samples, diverges when the two are equal and positive;
// otherwise inconclusive.
[[nodiscard]] auto alternating_series_test(const RealSequence& magnitude,
                                           std::int64_t samples = 1000) -> Verdict;

// ---------------------------------------------------------------------------
// Extended classical battery (Raabe, Kummer, Gauss, limit-comparison, Cauchy
// condensation, Dirichlet, Abel, and the p-series / Bertrand threshold wrappers).
// ---------------------------------------------------------------------------
//
// Each is as honest about exactness as ratio_test: when the test's decisive statistic is a
// CONSTANT RATIONAL across the widely-spread sampled indices it is TAKEN as the exact
// rational limit (`exact` set, `exact_limit` filled) and the verdict follows from it --
// including the boundary cases a test is designed to resolve; otherwise a NUMERICAL finite-n
// estimate is reported and the verdict is inconclusive whenever the estimate is too close to
// the test's threshold to certify a strict inequality. The constant-across-samples inference
// is a sampling determination (see RatioTest::exact): correct for the intended bounded-degree
// rational statistics, though a pathological high-degree crafted sequence could defeat it.
// A finite-n estimate concludes only if it is clear of the threshold and is not closing in on
// it: its distance at n must be at least 0.85 of the distance at n/2.

// Raabe's test: l = lim n (a_n/a_{n+1} - 1). l > 1 converges, l < 1 diverges, l == 1
// INCONCLUSIVE (the boundary Raabe cannot resolve). Reuses the RatioTest carrier: `exact` /
// `exact_limit` hold l when it is a constant rational over the samples (e.g. a_n =
// 1/(n(n+1)) gives l = 2 exactly => converges; a_n = 1/n gives l = 1 exactly =>
// inconclusive), otherwise `numeric_limit` holds a finite-n estimate and the verdict is
// inconclusive within a band of 1. NOTE: the RatioTest verdict here is compared to 1 with
// Raabe's (reversed) direction, not the ratio test's L-vs-1 direction.
[[nodiscard]] auto raabe_test(const RationalSequence& a) -> RatioTest;

// Kummer's general test with a positive auxiliary sequence b_n: l = lim (b_n a_n/a_{n+1} -
// b_{n+1}). l > 0 converges. l < 0 diverges ONLY when Sum 1/b_n diverges -- a side condition
// the caller certifies via `one_over_b_diverges`; without it a negative l is reported
// inconclusive (honest: divergence is not established). l == 0 is inconclusive. RatioTest
// carrier: exact l over Q when it is constant on the samples (e.g. a_n = 1/(n(n+1)), b_n = n
// gives l = 1 exactly => converges), otherwise a numeric estimate with an inconclusive band
// about 0. (b_n == 1 recovers the d'Alembert ratio test in the form l = lim(a_n/a_{n+1}-1).)
[[nodiscard]] auto kummer_test(const RationalSequence& a, const RationalSequence& b,
                               bool one_over_b_diverges = false) -> RatioTest;

// Gauss's test. ASSUMES the ratio has the asymptotic form a_n/a_{n+1} = 1 + h/n +
// O(1/n^{1+r}) with r > 0 (an unverifiable precondition on the sequence); it extracts
// h = lim n (a_n/a_{n+1} - 1) and concludes converges iff h > 1, diverges iff h <= 1.
// Unlike Raabe it RESOLVES the boundary h == 1 (to diverges) -- but only on the EXACT path,
// where h is a constant rational (e.g. the harmonic a_n = 1/n gives h = 1 exactly =>
// diverges). On the numeric path a near-1 estimate cannot certify the boundary and is
// reported inconclusive. Shares the RatioTest carrier and the h extraction with raabe_test.
[[nodiscard]] auto gauss_test(const RationalSequence& a) -> RatioTest;

// Limit-comparison test (NUMERICAL): l = lim a_n/b_n. When 0 < l < infinity the series
// Sum a_n shares the behaviour of the reference Sum b_n, so the verdict echoes `b_behaviour`.
// The hypothesis 0 < l < infinity must be EVIDENCED: the ratio is probed at geometrically
// spaced indices and only a settled positive plateau (successive probe ratios near 1) echoes
// b_behaviour. A ratio drifting to 0 or infinity -- which stays finite and positive over any
// window (e.g. q_n = 1/(ln n)^2) -- is rejected when its steps between the probes do not
// shrink to 0.6 of the previous step, as are a non-finite/non-positive sampled ratio and
// samples < 8. A drift slow enough to look settled over the probes is not detected. `numeric_limit` carries the finite-n
// estimate of l. Sampled over n = 1..samples plus the spaced probes.
[[nodiscard]] auto limit_comparison_test(const RealSequence& a, const RealSequence& b,
                                         Verdict b_behaviour, std::int64_t samples = 200)
    -> NumericTest;

// Cauchy condensation (NUMERICAL): for a_n >= 0 monotonically non-increasing, Sum a_n
// converges iff the condensed series Sum 2^k a_{2^k} converges. The successive condensed-term
// ratios are examined over an asymptotic window: clear geometric decay => converges; terms
// not tending to 0 (flat/growing) => diverges (nth-term test); a SUB-GEOMETRIC decay that is
// neither -- e.g. a logarithmic / Bertrand-rate condensed series like 1/(n (ln n)^p), whose
// condensed terms decay like 1/k^p -- is genuinely undecidable on the sampled window and is
// reported INCONCLUSIVE (never a wrong definite verdict). The monotonicity / non-negativity
// precondition is CHECKED on [1, samples]; a violation there yields domain_error (it is
// assumed, not checked, beyond the sampled range).
[[nodiscard]] auto cauchy_condensation_test(const RealSequence& a, std::int64_t samples = 1000)
    -> Result<Verdict>;

// Dirichlet's test for Sum a_n b_n (NUMERICAL). Reports converges from two hypotheses seen on
// the sampled range: the partial sums stay bounded (their largest size in the second half is at
// most 1.01 times that in the first) and b_n is monotone with |b_samples| at most 0.85
// |b_{samples/2}|. Otherwise inconclusive; never diverges. Sampled over n = 1..samples.
[[nodiscard]] auto dirichlet_test(const RealSequence& a, const RealSequence& b,
                                  std::int64_t samples = 1000) -> Verdict;

// Abel's test for Sum a_n b_n (NUMERICAL). Reports converges when Sum a_n looks convergent and
// b_n monotone and convergent: from [samples/2, samples] to [samples, 2 samples] the increment of
// the partial sum, the largest |a_n| and the increment of b must each shrink to 0.85 or be zero.
// Otherwise inconclusive. Sampled over n = 1..2*samples.
[[nodiscard]] auto abel_test(const RealSequence& a, const RealSequence& b,
                             std::int64_t samples = 1000) -> Verdict;

// p-series threshold (EXACT over Q): Sum 1/n^p converges iff p > 1, else diverges. A sharp,
// decidable threshold -- never inconclusive.
[[nodiscard]] auto p_series_test(const Rational& p) -> Verdict;

// Bertrand-series threshold (EXACT over Q): Sum_{n>=2} 1/(n (ln n)^p) converges iff p > 1,
// else diverges. The known logarithmic-scale threshold -- sharp and decidable.
[[nodiscard]] auto bertrand_test(const Rational& p) -> Verdict;

// ===========================================================================
// Lyapunov equations and stability.
// ===========================================================================

// Solve the continuous Lyapunov equation A^T P + P A = -Q for P, EXACTLY over Q, by
// vectorization: (I (x) A^T + A^T (x) I) vec(P) = -vec(Q) with column-major vec. `A` and
// `Q` must both be square and of the same size n >= 1, else domain_error; n above
// kMaxLyapunovSize is not_implemented (the system has n^2 unknowns). The Kronecker-
// sum system is singular exactly when two eigenvalues of A sum to zero (e.g. a zero or a
// purely imaginary eigenvalue) -- that surfaces as domain_error from the underlying solve.
inline constexpr std::size_t kMaxLyapunovSize = 24;
[[nodiscard]] auto lyapunov_solve(const Matrix& a, const Matrix& q) -> Result<Matrix>;

// Solve the discrete Stein equation A^T P A - P = -Q for P, EXACTLY over Q, by
// vectorization: (A^T (x) A^T - I) vec(P) = -vec(Q). Same shape requirements as above; the
// system is singular exactly when a product of two eigenvalues of A equals 1.
[[nodiscard]] auto stein_solve(const Matrix& a, const Matrix& q) -> Result<Matrix>;

// Whether a SYMMETRIC P is positive definite, exact for entries of any size; domain_error for a
// matrix that is not symmetric. nimblecas.matstruct decides it: is_symmetric_positive_definite
// there says false instead.
[[nodiscard]] auto is_positive_definite(const Matrix& p) -> Result<bool>;

// Continuous-LTI asymptotic stability of dx/dt = A x, decided EXACTLY over Q: pick Q = I,
// solve A^T P + P A = -I, and return whether P > 0 by Sylvester's criterion. A is
// asymptotically stable iff such a P is positive definite. A singular Kronecker-sum system
// (an eigenvalue pair summing to zero -- necessarily non-Hurwitz) is reported as not stable
// (false). Requires a square matrix with n >= 1, else domain_error.
[[nodiscard]] auto is_stable_lyapunov(const Matrix& a) -> Result<bool>;

// The two exact stability verdicts side by side.
struct StabilityCrossCheck {
    bool lyapunov_stable{false};      // exact: Sylvester on the Lyapunov solution (Q = I)
    bool routh_hurwitz_stable{false}; // exact: nimblecas.dynamics Routh-Hurwitz criterion
    bool agree{false};                // lyapunov_stable == routh_hurwitz_stable
};

// Cross-check the exact Lyapunov/Sylvester stability verdict against the exact Routh-
// Hurwitz verdict on the characteristic polynomial. Both are exact over Q and must agree
// for an asymptotically stable / unstable A. Requires a square matrix n >= 1.
[[nodiscard]] auto stability_cross_check(const Matrix& a) -> Result<StabilityCrossCheck>;

// The leading Lyapunov exponent of a product of Jacobians J_count ... J_1:
// (1/count) * log (||J_count ... J_1|| / sqrt n) in the Frobenius norm (exact for multiples of the
// identity), the product renormalized at each step, in double precision -- NUMERICAL, an ESTIMATE. `jacobians`
// holds J_1, J_2, ... in application order (J_1 first). Requires a non-empty span of
// square matrices of one common size n >= 1, else domain_error. A product that is zero
// yields -infinity (total contraction).
[[nodiscard]] auto lyapunov_exponent(std::span<const Matrix> jacobians) -> Result<double>;

}  // namespace nimblecas
