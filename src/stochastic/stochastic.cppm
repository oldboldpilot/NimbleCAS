// NimbleCAS stochastic-process analysis (ROADMAP §7.8 stationary-process slice).
// @author Olumuyiwa Oluwasanmi
//
// This module is STOCHASTIC-PROCESS ANALYSIS: the *structure* of a stationary process
// -- its stationary law, its correlation in time, and its spectrum. It is deliberately
// distinct from the numerical sampling modules (nimblecas.sde simulates SDE paths,
// nimblecas.montecarlo / nimblecas.mcmc draw samples). Nothing here draws a random
// number; everything is an exact algebraic statement about the process (or, where the
// mathematics leaves the field Q, an honestly-labelled numerical evaluation).
//
// It covers three families:
//
//   1. FINITE-STATE MARKOV CHAINS. A discrete-time chain is a row-stochastic rational
//      transition matrix P (rows sum to 1, entries >= 0, checked EXACTLY over Q). The
//      stationary distribution pi (pi P = pi, sum pi = 1) is the left Perron eigenvector,
//      obtained by an EXACT rational linear solve of (P^T - I) augmented with the
//      normalisation row -- not a power iteration. n-step transitions P^n, irreducibility
//      and aperiodicity (graph reachability / primitivity over Q), and mean first-passage
//      / recurrence times via the fundamental matrix Z = (I - P + W)^{-1} are likewise
//      EXACT over Q. A continuous-time chain is a rational generator Q (rows sum to 0,
//      off-diagonals >= 0); its stationary pi solves pi Q = 0, again an EXACT solve.
//
//   2. WIDE-SENSE-STATIONARY (WSS) SAMPLE ANALYSIS. For a finite record of rational
//      samples the mean, the biased/unbiased autocovariance R(tau) and autocorrelation
//      rho(tau), and the cross-covariance of two records are EXACT over Q. is_wss() is a
//      finite-record DIAGNOSTIC: it splits the record and checks that the mean and the
//      lagged autocovariances agree between halves. HONESTY: a finite sample can only
//      DIAGNOSE wide-sense stationarity of the record in hand -- it can never certify the
//      stationarity of the underlying process law, which is a statement about an infinite
//      ensemble. A normalised cross-CORRELATION coefficient needs sqrt(var_x var_y) and
//      so is NOT exact over Q; the exact deliverable here is the cross-COVARIANCE.
//
//   3. AR / MA / ARMA PROCESSES. The Yule-Walker equations for an AR(p) process are an
//      EXACT rational linear system, so the autocorrelation sequence rho(k), and thence
//      the theoretical autocovariance gamma(k) and the process variance gamma(0), are
//      EXACT over Q. The MA(q) autocovariance is an EXACT finite convolution of the MA
//      coefficients. Stationarity (AR) and invertibility (MA) are decided from the roots
//      of the characteristic polynomial: RATIONAL roots are found exactly (nimblecas.roots)
//      and tested against the unit circle exactly; when irrational/complex roots remain
//      unenumerated the verdict is honestly reported as `indeterminate`.
//
//   4. POWER SPECTRAL DENSITY (Wiener-Khinchin). S(f) is the Fourier transform of the
//      autocovariance. This is the one place the mathematics leaves Q: the transform is a
//      trigonometric sum, so power_spectral_density() and arma_spectral_density() are
//      NUMERICAL (double). They return (frequency, value) arrays over a one-sided grid
//      [0, 1/2]. The AR/MA closed form S(f) = sigma^2 |Theta(e^{-iw})|^2 / |Phi(e^{-iw})|^2
//      is a rational function of e^{-iw} evaluated numerically.
//
//   5. ERGODICITY. For an irreducible, aperiodic finite chain the ergodic theorem states
//      the time average (1/T) sum_t f(X_t) converges almost surely to the space average
//      sum_i pi_i f(i). ergodic_mean() returns that stationary (space) average EXACTLY
//      over Q; the convergence of the time average to it is the ergodic theorem, which we
//      state but (being a limit statement) do not and cannot certify from a finite path.
//
// HONESTY BOUNDARY (documented and true). EXACT over Q: is_stochastic, the Markov
// stationary distribution, P^n, irreducibility/aperiodicity, mean first-passage /
// fundamental-matrix quantities, the CTMC stationary distribution, the autocovariance /
// autocorrelation / cross-covariance of rational records, the Yule-Walker
// autocorrelation and AR/MA autocovariance, and the unit-circle test of RATIONAL
// characteristic roots. NUMERICAL (double): every power-spectral-density / frequency-
// domain value. DIAGNOSTIC only: is_wss on a finite record. We state this and do not
// overclaim.
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return types,
// no owning raw pointers, std::expected railway error handling via make_error (no
// exceptions), [[nodiscard]] throughout, exact overflow-checked Rational arithmetic.

export module nimblecas.stochastic;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

export namespace nimblecas {

// ===========================================================================
// Discrete-time finite-state Markov chains (EXACT over Q).
// ===========================================================================

// True iff P is a row-stochastic matrix over Q: square, every entry >= 0, and every row
// summing EXACTLY to 1. A non-square matrix is simply not row-stochastic and yields
// false (it is not an error to ask). Propagates overflow from the exact row sums.
[[nodiscard]] auto is_stochastic(const Matrix& p) -> Result<bool>;

// The stationary distribution pi of a discrete-time chain: the unique probability row
// vector with pi P = pi and sum_i pi_i = 1. Solved EXACTLY as the left null space of
// (P^T - I): the last row of that system is replaced by the normalisation 1^T pi = 1 and
// the resulting n x n system is solved over Q (Matrix::solve). Fails with domain_error
// when P is not row-stochastic or the system is singular (no unique stationary law, e.g.
// a reducible chain with several stationary distributions).
[[nodiscard]] auto stationary_distribution(const Matrix& p) -> Result<std::vector<Rational>>;

// The n-step transition matrix P^n, formed by exact binary exponentiation. P^0 is the
// identity. Requires a square P (domain_error otherwise); P need not be stochastic for
// the raw matrix power, but the probabilistic reading assumes it is. Propagates overflow.
[[nodiscard]] auto n_step_transition(const Matrix& p, std::size_t n) -> Result<Matrix>;

// True iff the chain is irreducible: every state reaches every other state (the directed
// graph of positive transitions is strongly connected). Computed by transitive closure
// over Q (an entry "exists" iff it is nonzero -- exact, no tolerance). Requires a
// non-empty square P (domain_error otherwise).
[[nodiscard]] auto is_irreducible(const Matrix& p) -> Result<bool>;

// True iff an IRREDUCIBLE chain is aperiodic (period 1). Decided by primitivity: an
// irreducible chain is aperiodic iff some boolean power of its adjacency matrix is
// strictly positive, which by Wielandt's bound occurs within (n-1)^2 + 1 steps if at all.
// Requires an irreducible chain; a reducible chain has per-class periods and yields
// domain_error ("aperiodicity where tractable").
[[nodiscard]] auto is_aperiodic(const Matrix& p) -> Result<bool>;

// The fundamental matrix Z = (I - P + W)^{-1} of an ergodic chain, where W has every row
// equal to the stationary distribution pi. EXACT over Q. Fails with domain_error when pi
// does not exist (see stationary_distribution) or I - P + W is singular.
[[nodiscard]] auto fundamental_matrix(const Matrix& p) -> Result<Matrix>;

// The matrix M of mean first-passage times: M(i, j) is the expected number of steps to
// first reach state j starting from state i (i != j), and the diagonal M(j, j) = 1/pi_j
// is the mean recurrence time of state j. From the fundamental matrix,
// M(i, j) = (Z(j, j) - Z(i, j)) / pi_j. EXACT over Q. Requires an ergodic chain with a
// stationary distribution (domain_error otherwise).
[[nodiscard]] auto mean_first_passage_times(const Matrix& p) -> Result<Matrix>;

// The stationary (space) average sum_i pi_i f(i) of a state function f, given as one
// rational value per state. By the ergodic theorem this is the almost-sure limit of the
// time average (1/T) sum_t f(X_t) for an irreducible aperiodic chain. EXACT over Q.
// `values` must have one entry per state (domain_error otherwise), and pi must exist.
[[nodiscard]] auto ergodic_mean(const Matrix& p, std::span<const Rational> values)
    -> Result<Rational>;

// ===========================================================================
// Continuous-time Markov chains (EXACT over Q).
// ===========================================================================

// True iff Q is a valid CTMC generator over Q: square, every off-diagonal entry >= 0, and
// every row summing EXACTLY to 0 (so each diagonal entry is minus the off-diagonal row
// sum). A non-square matrix yields false. Propagates overflow from the exact row sums.
[[nodiscard]] auto is_generator(const Matrix& q) -> Result<bool>;

// The stationary distribution pi of a continuous-time chain: the probability row vector
// with pi Q = 0 and sum_i pi_i = 1. Solved EXACTLY as the left null space of Q with the
// last equation replaced by the normalisation, over Q. Fails with domain_error when Q is
// not a generator or the system is singular.
[[nodiscard]] auto ctmc_stationary_distribution(const Matrix& q) -> Result<std::vector<Rational>>;

// ===========================================================================
// Absorbing chains, random walks, the resolvent, birth-death (EXACT over Q).
// ===========================================================================

// The exact canonical-form analysis of an absorbing Markov chain. A state i is ABSORBING
// iff P(i, i) = 1 (row-stochasticity then forces the rest of that row to 0); every other
// state is TRANSIENT. `absorbing` and `transient` list the original state indices in each
// class (ascending). Relabelling the transient states first exposes the canonical blocks
// P = [[Q, R], [0, I]]: `fundamental` is N = (I - Q)^{-1} (t x t, rows/cols indexed by
// `transient`), `expected_steps[a]` = (N 1)_a is the expected number of steps to
// absorption starting from transient state `transient[a]`, and `absorption_probabilities`
// is B = N R (t x r, rows indexed by `transient`, columns by `absorbing`) whose (a, c)
// entry is the probability of being absorbed in `absorbing[c]` starting from
// `transient[a]`. All EXACT over Q.
struct AbsorbingChain {
    std::vector<std::size_t> transient;    // original indices of the transient states
    std::vector<std::size_t> absorbing;    // original indices of the absorbing states
    Matrix fundamental;                    // N = (I - Q)^{-1}
    std::vector<Rational> expected_steps;  // t = N 1
    Matrix absorption_probabilities;       // B = N R
};

// The absorbing-chain analysis of a row-stochastic P (see AbsorbingChain). EXACT over Q via
// Matrix::inverse. Fails with domain_error when P is not row-stochastic, has no absorbing
// state (not an absorbing chain), or when I - Q is singular (a transient class that never
// reaches absorption -- no finite expected absorption time).
[[nodiscard]] auto absorbing_analysis(const Matrix& p) -> Result<AbsorbingChain>;

// The resolvent (s I - Q)^{-1} evaluated EXACTLY at a given rational s. Q is any square
// rational matrix (a CTMC generator, or the transient block of an absorbing chain). Fails
// with domain_error when Q is not square, or when s I - Q is singular (s is an eigenvalue
// of Q -- the resolvent has a pole there). This is the numeric resolvent at a point; the
// fully symbolic (s I - Q)^{-1} as a matrix of rational functions of s is not formed here.
// This is resolvent(Q, s) of nimblecas.semigroup.
[[nodiscard]] auto markov_resolvent(const Matrix& q, const Rational& s) -> Result<Matrix>;

// The EXACT ruin probability of a simple biased random walk on the states {0, 1, ..., n}
// with up-probability p (down-probability 1 - p): starting from state k, the probability of
// reaching the absorbing barrier 0 before the absorbing barrier n. For p != 1/2 with
// r = (1 - p)/p, it is (r^k - r^n)/(1 - r^n); for p = 1/2 it is the limit (n - k)/n. EXACT
// over Q. Boundaries: k = 0 gives 1, k = n gives 0. Fails with domain_error when n = 0,
// k > n, or p is not strictly inside (0, 1).
[[nodiscard]] auto gamblers_ruin_probability(std::size_t n, std::size_t k, const Rational& p)
    -> Result<Rational>;

// The EXACT expected duration (mean number of steps to absorption at 0 or n) of the same
// biased random walk started from state k. For p = 1/2 it is k(n - k); for p != 1/2 with
// r = (1 - p)/p and q = 1 - p it is (1/(q - p)) [k - n (1 - r^k)/(1 - r^n)]. EXACT over Q.
// Boundaries k = 0 and k = n give 0. Fails with domain_error as gamblers_ruin_probability.
[[nodiscard]] auto gamblers_ruin_duration(std::size_t n, std::size_t k, const Rational& p)
    -> Result<Rational>;

// The EXACT stationary distribution of a birth-death chain on states {0, ..., n-1} from its
// birth rates lambda_0..lambda_{n-2} (`birth[i]` = rate i -> i+1) and death rates
// mu_1..mu_{n-1} (`death[i]` = rate (i+1) -> i). By detailed balance pi_i is proportional to
// prod_{j=1}^{i} lambda_{j-1}/mu_j (pi_0 proportional to 1), normalised to sum 1. `birth`
// and `death` must have equal length L (= n - 1); an empty pair is the single state
// pi = [1]. EXACT over Q. Fails with domain_error on unequal lengths or a negative rate, and
// with division_by_zero if an interior death rate is 0.
[[nodiscard]] auto birth_death_stationary(std::span<const Rational> birth,
                                          std::span<const Rational> death)
    -> Result<std::vector<Rational>>;

// ===========================================================================
// Wide-sense-stationary (WSS) sample analysis (EXACT over Q; is_wss is diagnostic).
// ===========================================================================

// The exact autocovariance at a single lag of a finite rational record:
// R(tau) = (1/D) sum_{t} (x_t - xbar)(x_{t+tau} - xbar), where the sum runs over the
// N - tau overlapping pairs and D = N (biased) or D = N - tau (unbiased). R(0) with the
// biased normalisation is exactly the population variance. Fails with domain_error when
// the record is empty or lag >= N (too short for even one lagged product).
[[nodiscard]] auto autocovariance_at(std::span<const Rational> x, std::size_t lag, bool biased)
    -> Result<Rational>;

// The autocovariance sequence R(0), R(1), ..., R(max_lag) (exact). See autocovariance_at
// for the normalisation; fails if max_lag >= N.
[[nodiscard]] auto autocovariance(std::span<const Rational> x, std::size_t max_lag, bool biased)
    -> Result<std::vector<Rational>>;

// The autocorrelation sequence rho(tau) = R(tau) / R(0), tau = 0..max_lag (exact); always
// rho(0) = 1. Fails with division_by_zero for a constant record (R(0) = 0), or
// domain_error if max_lag >= N.
[[nodiscard]] auto autocorrelation(std::span<const Rational> x, std::size_t max_lag, bool biased)
    -> Result<std::vector<Rational>>;

// The exact cross-covariance at a single (signed) lag of two equal-length records:
// R_xy(lag) = (1/D) sum_t (x_t - xbar)(y_{t+lag} - ybar), with the sum over the |N - lag|
// overlapping pairs and D = N (biased) or D = N - |lag| (unbiased). Positive lag leads y;
// negative lag leads x. Fails with domain_error on unequal lengths, an empty record, or
// |lag| >= N. (A normalised cross-correlation coefficient needs sqrt(var_x var_y) and is
// therefore NOT exact over Q; this exact routine returns the cross-COVARIANCE.)
[[nodiscard]] auto cross_covariance_at(std::span<const Rational> x, std::span<const Rational> y,
                                       std::int64_t lag, bool biased) -> Result<Rational>;

// The cross-covariance sequence R_xy(0..max_lag) (exact, non-negative lags). Fails as
// cross_covariance_at.
[[nodiscard]] auto cross_covariance(std::span<const Rational> x, std::span<const Rational> y,
                                    std::size_t max_lag, bool biased)
    -> Result<std::vector<Rational>>;

// A finite-record WSS DIAGNOSTIC: split the record into two equal halves and return true
// iff their means agree EXACTLY and their biased autocovariances agree EXACTLY at every
// lag 0..max_lag. This checks the two defining features of wide-sense stationarity -- a
// constant mean and a lag-only autocovariance -- on the record in hand. It is a
// diagnostic of the SAMPLE, NOT a proof of the process law (an infinite-ensemble
// statement a finite record cannot certify). Fails with domain_error when a half is empty
// or max_lag is too large for a half.
[[nodiscard]] auto is_wss(std::span<const Rational> x, std::size_t max_lag) -> Result<bool>;

// ===========================================================================
// AR / MA / ARMA processes (autocorrelation & autocovariance EXACT over Q).
// ===========================================================================

// The verdict of a root-location test against the unit circle, with an honest third state
// for the case where irrational/complex roots cannot be enumerated exactly over Q.
enum class StabilityCertificate : std::uint8_t {
    stable,        // every root proven strictly outside the unit circle
    unstable,      // a rational root found on or inside the unit circle
    indeterminate  // no inside/on-circle rational root found, but roots remain unenumerated
};

// The largest number of lags or of frequencies that the functions below give; more is a domain_error.
inline constexpr std::size_t kMaxLag = 10'000'000;

// The autocorrelation sequence rho(0..max_lag) of an AR(p) process x_t = sum_k phi_k
// x_{t-k} + w_t, from the Yule-Walker equations. rho(1..p) solve the EXACT p x p rational
// linear system rho(k) = sum_j phi_j rho(|k-j|) (with rho(0) = 1), and rho(k) for k > p is
// continued by the same recursion. EXACT over Q; rho(0) = 1. `ar` holds phi_1..phi_p (an
// empty span is white noise: rho = [1, 0, 0, ...]). Fails with domain_error if the
// Yule-Walker system is singular (a non-stationary parameterisation).
[[nodiscard]] auto yule_walker_autocorrelation(std::span<const Rational> ar, std::size_t max_lag)
    -> Result<std::vector<Rational>>;

// The theoretical autocovariance gamma(0..max_lag) of an AR(p) process with white-noise
// variance sigma^2. gamma(0) = sigma^2 / (1 - sum_j phi_j rho(j)) is the process variance,
// and gamma(k) = gamma(0) rho(k). EXACT over Q. Fails as yule_walker_autocorrelation, or
// with division_by_zero if the variance denominator vanishes.
[[nodiscard]] auto ar_autocovariance(std::span<const Rational> ar, const Rational& sigma2,
                                     std::size_t max_lag) -> Result<std::vector<Rational>>;

// The theoretical autocovariance gamma(0..max_lag) of an MA(q) process
// x_t = w_t + sum_{k=1}^q theta_k w_{t-k} with white-noise variance sigma^2:
// gamma(tau) = sigma^2 sum_{k=0}^{q-tau} theta_k theta_{k+tau} (theta_0 = 1) for
// 0 <= tau <= q, and gamma(tau) = 0 for tau > q. EXACT over Q. `ma` holds theta_1..theta_q.
[[nodiscard]] auto ma_autocovariance(std::span<const Rational> ma, const Rational& sigma2,
                                     std::size_t max_lag) -> Result<std::vector<Rational>>;

// Stationarity of an AR(p) process, decided from the roots of Phi(z) = 1 - sum_k phi_k z^k:
// the process is stationary iff every root lies strictly OUTSIDE the unit circle. Rational
// roots are found exactly and tested (|num| vs den); if every root of Phi is rational the
// verdict is definitive (stable/unstable), otherwise unenumerated irrational/complex roots
// make it `indeterminate` (unless a rational root already proves it unstable). `ar` holds
// phi_1..phi_p (empty => white noise => stable).
[[nodiscard]] auto ar_is_stationary(std::span<const Rational> ar) -> Result<StabilityCertificate>;

// Invertibility of an MA(q) process, decided from the roots of Theta(z) = 1 + sum_k
// theta_k z^k against the unit circle, with the same exact-rational / indeterminate
// contract as ar_is_stationary. `ma` holds theta_1..theta_q.
[[nodiscard]] auto ma_is_invertible(std::span<const Rational> ma) -> Result<StabilityCertificate>;

// ===========================================================================
// ARIMA differencing & partial autocorrelation (EXACT over Q).
// ===========================================================================

// The d-th backshift difference nabla^d x of a rational series (EXACT). One difference maps
// x_0..x_{N-1} to (x_1 - x_0), ..., (x_{N-1} - x_{N-2}) (length N - 1); nabla^d applies this
// d times, shortening the series by d. nabla^0 x is a copy. Fails with domain_error if a
// difference is requested of an empty series (d > N).
[[nodiscard]] auto difference(std::span<const Rational> x, std::size_t d)
    -> Result<std::vector<Rational>>;

// The EXACT inverse of nabla^d: integrate (cumulatively sum) the d-th difference `y` back to
// the original series, using the d constants of integration `initial` = [x_0, (nabla x)_0,
// ..., (nabla^{d-1} x)_0] -- the leading value dropped at each differencing level, outermost
// first. Reconstructs a series of length y.size() + d. With initial = difference-level
// leading values, integrate(difference(x, d), initial) == x. An empty `initial` (d = 0) is a
// copy of y. Fails only with overflow from the running sums.
[[nodiscard]] auto integrate(std::span<const Rational> y, std::span<const Rational> initial)
    -> Result<std::vector<Rational>>;

// The EXACT partial autocorrelation sequence (PACF) phi_{1,1}, ..., phi_{m,m} from the
// autocovariances gamma(0..m) via the Durbin-Levinson recursion (m = autocov.size() - 1).
// phi_{k,k} is the correlation between x_t and x_{t+k} with the intervening k-1 lags
// regressed out; each is a rational function of the (rational) autocovariances, hence EXACT
// over Q. Because the recursion uses only ratios, feeding a rational autocorrelation
// sequence (gamma(0) = 1, e.g. from yule_walker_autocorrelation) yields the same PACF. An
// AR(p) process has phi_{k,k} = 0 for k > p. Returns an empty sequence when only gamma(0) is
// supplied. Fails with domain_error on an empty input, and with division_by_zero when
// gamma(0) = 0 or a prediction-error variance vanishes (a deterministic partial correlation
// of magnitude 1).
[[nodiscard]] auto partial_autocorrelation(std::span<const Rational> autocov)
    -> Result<std::vector<Rational>>;

// ===========================================================================
// Power spectral density (NUMERICAL, double -- the Fourier boundary).
// ===========================================================================

// A sampled spectrum: value[k] is the spectral density at frequency[k] (cycles/sample,
// one-sided over [0, 1/2]).
struct PowerSpectrum {
    std::vector<double> frequencies;
    std::vector<double> values;
};

// Convert exact rational values to double (num/den). The point at which exact analysis
// hands off to the NUMERICAL spectral routines.
[[nodiscard]] auto to_doubles(std::span<const Rational> xs) -> std::vector<double>;

// The power spectral density by Wiener-Khinchin from a one-sided autocovariance
// R(0..m): S(f) = R(0) + 2 sum_{tau=1}^m R(tau) cos(2 pi f tau), sampled at num_points
// frequencies on the one-sided grid f_k = (1/2) k/(num_points - 1). NUMERICAL. For white
// noise (R = [sigma^2, 0, ...]) S is flat at sigma^2. Fails with domain_error if the
// autocovariance is empty or num_points < 2.
[[nodiscard]] auto power_spectral_density(std::span<const double> autocov_onesided,
                                          std::size_t num_points) -> Result<PowerSpectrum>;

// Convenience overload taking an exact rational autocovariance and evaluating S(f)
// numerically (see to_doubles / the double overload).
[[nodiscard]] auto power_spectral_density(std::span<const Rational> autocov_onesided,
                                          std::size_t num_points) -> Result<PowerSpectrum>;

// The closed-form ARMA spectral density, evaluated NUMERICALLY:
// S(f) = sigma^2 |Theta(e^{-iw})|^2 / |Phi(e^{-iw})|^2, w = 2 pi f, with
// Phi(x) = 1 - sum_k phi_k x^k (AR) and Theta(x) = 1 + sum_k theta_k x^k (MA). Sampled on
// the one-sided grid as power_spectral_density. `ar`/`ma` may be empty (pure MA / pure AR
// / white noise). Fails with domain_error if num_points < 2, or not_implemented if Phi
// vanishes on the grid (a root on the unit circle -- a non-stationary AR part).
[[nodiscard]] auto arma_spectral_density(std::span<const Rational> ar, std::span<const Rational> ma,
                                         double sigma2, std::size_t num_points) -> Result<PowerSpectrum>;

}  // namespace nimblecas
