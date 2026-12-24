// NimbleCAS discrete hidden Markov models, exact over Q (ROADMAP §7.8 slice).
// @author Olumuyiwa Oluwasanmi
//
// This module is the DISCRETE-EMISSION hidden Markov model (HMM) core. A model has N
// hidden states and M observation symbols and is specified by three EXACT rational
// objects: an initial state distribution pi (length N), a row-stochastic transition
// matrix A (N x N, A(i, j) = P(state j at t+1 | state i at t)), and a row-stochastic
// emission matrix B (N x M, B(i, k) = P(symbol k | state i)). Validity -- correct
// dimensions and rows summing EXACTLY to 1 with non-negative entries -- is checked over Q
// (no tolerance). An observation sequence is a list of symbol indices in [0, M).
//
// It complements nimblecas.stochastic (the *structure* of a stationary Markov chain: its
// stationary law, spectrum, hitting times). Here the chain is HIDDEN: we never see the
// state, only a symbol emitted from it, and the deliverables are the classical HMM
// inference algorithms.
//
//   FORWARD.   alpha_t(i) = P(o_0..o_t, X_t = i) by the sum-product recursion, and the
//              observation likelihood P(O | model) = sum_i alpha_{T-1}(i). EXACT over Q
//              (a sum of products of rationals). For long sequences the exact numerators
//              underflow nothing -- there is no rounding -- but the int64 magnitudes can
//              overflow; forward_scaled() is the NUMERICAL underflow-safe alternative,
//              carrying double alpha-hat rescaled to sum 1 each step and returning
//              log P(O) as the sum of the log scaling constants.
//   BACKWARD.  beta_t(i) = P(o_{t+1}..o_{T-1} | X_t = i). EXACT over Q. The two agree:
//              P(O) = sum_i alpha_t(i) beta_t(i) for every t.
//   POSTERIORS (smoothing). gamma_t(i) = P(X_t = i | O) = alpha_t(i) beta_t(i) / P(O) and
//              xi_t(i, j) = P(X_t = i, X_{t+1} = j | O). EXACT rational ratios. P(O) = 0
//              (an impossible observation under the model) is guarded as domain_error
//              rather than divided by zero.
//   VITERBI.   The single most likely state path by max-product dynamic programming with
//              backpointers. EXACT over Q -- the argmax is an exact rational comparison,
//              so NO floating point is needed at all -- returning the path and its exact
//              rational probability. Ties are broken deterministically toward the SMALLEST
//              state index.
//   BAUM-WELCH (EM). Re-estimate pi, A, B from one or more observation sequences by the
//              expected-count ratios (Rabiner's formulae). Each M-step is EXACT over Q:
//              the re-estimated rows are exact rational ratios that sum to 1 by
//              construction, so the new model is exactly stochastic. HONESTY: EM only
//              converges to a LOCAL optimum and the result depends on the initial model;
//              each individual step is exact, but iterating and *stopping* is a numerical
//              decision. Here we iterate a fixed number of steps and report the exact
//              per-iteration likelihood, which is provably non-decreasing.
//
// HONESTY BOUNDARY (documented and true). EXACT over Q: model validity, forward alpha and
// P(O), backward beta, the smoothing gamma/xi posteriors, Viterbi (path AND probability --
// no floating point), one Baum-Welch M-step, and path_probability. NUMERICAL (double):
// forward_scaled / log_likelihood, the underflow-safe log-domain forward for long
// sequences. LOCAL-OPTIMUM / THRESHOLD (documented): Baum-Welch iteration converges only
// to a local optimum and its termination (iteration count) is a numerical choice.
// OUT OF SCOPE: continuous-emission HMMs (e.g. Gaussian mixtures) are not modelled here --
// this is the discrete-emission exact core. P(O) = 0 is a domain_error, never a divide.
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return types,
// no owning raw pointers, std::expected railway error handling via make_error (no
// exceptions), [[nodiscard]] throughout, exact overflow-checked Rational arithmetic.

export module nimblecas.hmm;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// HiddenMarkovModel — N hidden states, M observation symbols, all exact over Q.
// ---------------------------------------------------------------------------
// Constructed only through make(), which performs the validity check (dimensions +
// row-stochasticity over Q). The stored pi/A/B are therefore always a valid model.
class HiddenMarkovModel {
public:
    // Build and VALIDATE a model. `initial` is pi (length N >= 1), `transition` is A
    // (N x N), `emission` is B (N x M, M >= 1). Fails with domain_error on a dimension
    // mismatch, a non-probability pi (an entry < 0 or a sum != 1), or a non-row-stochastic
    // A or B. Propagates overflow from the exact row sums.
    [[nodiscard]] static auto make(std::vector<Rational> initial, Matrix transition,
                                   Matrix emission) -> Result<HiddenMarkovModel>;

    [[nodiscard]] auto num_states() const noexcept -> std::size_t { return pi_.size(); }
    [[nodiscard]] auto num_symbols() const noexcept -> std::size_t { return b_.cols(); }
    [[nodiscard]] auto initial() const noexcept -> std::span<const Rational> { return pi_; }
    [[nodiscard]] auto transition() const noexcept -> const Matrix& { return a_; }
    [[nodiscard]] auto emission() const noexcept -> const Matrix& { return b_; }

private:
    HiddenMarkovModel(std::vector<Rational> pi, Matrix a, Matrix b)
        : pi_(std::move(pi)), a_(std::move(a)), b_(std::move(b)) {}

    std::vector<Rational> pi_;  // length N
    Matrix a_;                  // N x N, row-stochastic
    Matrix b_;                  // N x M, row-stochastic
};

// The forward table (EXACT). `alpha[t][i]` = P(o_0..o_t, X_t = i); `likelihood` = P(O).
struct ForwardTable {
    std::vector<std::vector<Rational>> alpha;  // T rows, N columns
    Rational likelihood;                       // sum_i alpha[T-1][i]
};

// The smoothing posteriors (EXACT). `gamma[t][i]` = P(X_t = i | O) (T x N); `xi[t][i][j]`
// = P(X_t = i, X_{t+1} = j | O) for t = 0..T-2 ((T-1) x N x N).
struct Posteriors {
    std::vector<std::vector<Rational>> gamma;
    std::vector<std::vector<std::vector<Rational>>> xi;
};

// The Viterbi decoding (EXACT). `states` is the most likely hidden path (length T) and
// `probability` its exact joint probability P(path, O). Ties favour the smallest index.
struct ViterbiPath {
    std::vector<std::size_t> states;
    Rational probability;
};

// The numerical, underflow-safe log-domain forward. `alpha_hat[t]` is the forward vector
// at time t rescaled to sum to 1; `log_likelihood` = log P(O) = sum_t log(scale_t).
struct ScaledForward {
    std::vector<std::vector<double>> alpha_hat;  // T rows, N columns (each row sums to 1)
    double log_likelihood{};
};

// ---------------------------------------------------------------------------
// Inference (EXACT over Q unless noted).
// ---------------------------------------------------------------------------

// The forward algorithm: the full alpha table and the observation likelihood P(O), EXACT
// over Q. Fails with domain_error on an empty sequence or a symbol index >= M; propagates
// overflow from the exact sum-product.
[[nodiscard]] auto forward(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<ForwardTable>;

// The observation likelihood P(O | model) = sum_i alpha_{T-1}(i), EXACT over Q (a
// convenience wrapper over forward()).
[[nodiscard]] auto observation_likelihood(const HiddenMarkovModel& model,
                                          std::span<const std::size_t> obs) -> Result<Rational>;

// The backward algorithm: beta_t(i) = P(o_{t+1}..o_{T-1} | X_t = i), with beta_{T-1} = 1,
// EXACT over Q. Same domain/overflow contract as forward().
[[nodiscard]] auto backward(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<std::vector<std::vector<Rational>>>;

// The smoothing posteriors gamma and xi, EXACT over Q. Fails with domain_error when P(O)
// = 0 (an impossible observation -- the ratios would divide by zero), and otherwise as
// forward()/backward().
[[nodiscard]] auto posteriors(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<Posteriors>;

// Viterbi decoding by exact max-product DP with backpointer traceback: the single most
// likely hidden state path and its EXACT rational probability. No floating point is used;
// the argmax is an exact rational comparison and ties break toward the smallest state
// index. Same domain/overflow contract as forward().
[[nodiscard]] auto viterbi(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<ViterbiPath>;

// The exact joint probability P(states, O) of a specific state path and observation
// sequence: pi_{s0} B(s0, o0) prod_t A(s_{t-1}, s_t) B(s_t, o_t). Fails with domain_error
// on length mismatch, an empty sequence, or an out-of-range state / symbol index.
[[nodiscard]] auto path_probability(const HiddenMarkovModel& model,
                                    std::span<const std::size_t> states,
                                    std::span<const std::size_t> obs) -> Result<Rational>;

// The re-estimated model and per-iteration likelihoods from Baum-Welch (EM).
struct BaumWelchResult {
    HiddenMarkovModel model;
    std::vector<Rational> likelihoods;  // size max_iterations + 1, non-decreasing (EXACT)
};

// Baum-Welch (EM) parameter re-estimation from one or more observation sequences. Runs
// `max_iterations` EXACT M-steps; each re-estimates pi/A/B by expected-count ratios that
// sum to 1 by construction, so every intermediate model is exactly row-stochastic.
// `likelihoods[k]` is the EXACT joint likelihood (product over the independent sequences)
// of the model at the start of iteration k, with a final entry after the last update, so
// the sequence has max_iterations + 1 entries and is provably non-decreasing. HONESTY: EM
// converges only to a LOCAL optimum and the result depends on the initial model; the fixed
// iteration count is a numerical/threshold decision even though each step is exact. Fails
// with domain_error on an empty sequence set or an impossible observation (P(O) = 0), and
// with division_by_zero when a state accrues zero expected visits (its row is
// unidentifiable from the data). INT64 CEILING: the exact per-iteration re-estimation and
// its per-iteration likelihood are rational, and their denominators blow up quickly, so at
// this precision Baum-Welch is practical only for small models / short sequences — a case
// that exceeds the int64 range surfaces honestly as MathError::overflow (a BigRational-backed
// re-estimation would lift the ceiling).
// More than 10000 iterations is not_implemented.
[[nodiscard]] auto baum_welch(const HiddenMarkovModel& model,
                              std::span<const std::vector<std::size_t>> sequences,
                              std::size_t max_iterations) -> Result<BaumWelchResult>;

// The numerical, underflow-safe log-domain forward (double). Rescales the forward vector
// to sum to 1 at each step and returns the rescaled table together with log P(O). This is
// the NUMERICAL alternative to the exact forward() for long sequences. Fails with
// domain_error on an empty sequence, a symbol index >= M, or an impossible observation
// (a zero scaling constant, i.e. P(O) = 0).
[[nodiscard]] auto forward_scaled(const HiddenMarkovModel& model,
                                  std::span<const std::size_t> obs) -> Result<ScaledForward>;

// The log-likelihood log P(O | model), computed by the underflow-safe scaled forward
// (NUMERICAL, double). Same failure contract as forward_scaled().
[[nodiscard]] auto log_likelihood(const HiddenMarkovModel& model,
                                  std::span<const std::size_t> obs) -> Result<double>;

}  // namespace nimblecas
