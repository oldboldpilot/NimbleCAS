# `nimblecas.hmm` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/hmm/hmm.cppm`, `src/hmm/hmm.cpp`

Discrete-emission **hidden Markov models**, exact over the rationals (ROADMAP §7.8).
It complements [`stochastic.md`](stochastic.md) (the *structure* of an observed
Markov chain — stationary law, spectrum, hitting times); here the chain is
**hidden**: we never see the state, only a symbol emitted from it, and the
deliverables are the classical HMM inference algorithms.

## The model

A `HiddenMarkovModel` over `N` hidden states and `M` observation symbols is three
**exact rational** objects:

- `pi` — the initial state distribution (length `N`);
- `A` — the row-stochastic transition matrix (`N×N`, `A(i,j) = P(state j at t+1 | state i at t)`);
- `B` — the row-stochastic emission matrix (`N×M`, `B(i,k) = P(symbol k | state i)`).

Validity — correct dimensions, non-negative entries, and rows summing **exactly**
to `1` — is checked over `Q` with **no tolerance**. An observation sequence is a
list of symbol indices in `[0, M)`.

## Public API (namespace `nimblecas`)

- `forward(model, obs)` — `α_t(i) = P(o_0..o_t, X_t = i)` by the sum–product
  recursion, and the likelihood `P(O | model) = Σ_i α_{T-1}(i)`. **Exact over Q.**
- `backward(model, obs)` — `β_t(i) = P(o_{t+1}..o_{T-1} | X_t = i)`. Exact; the two
  agree: `P(O) = Σ_i α_t(i) β_t(i)` for every `t`.
- `posteriors(model, obs)` — smoothing: `γ_t(i) = P(X_t = i | O)` and
  `ξ_t(i,j) = P(X_t = i, X_{t+1} = j | O)`, exact rational ratios.
- `viterbi(model, obs)` — the single most likely state path by max–product dynamic
  programming.
- `baum_welch(model, obs, …)` — Baum–Welch (EM) parameter re-estimation, exact over `Q`.
- `forward_scaled(model, obs)` — the **numerical** underflow/overflow-safe
  alternative to `forward`: `double` `α̂` rescaled to sum `1` each step, returning
  `log P(O)` as the sum of log scaling constants.

## Types and model members

| Name | Meaning |
| :--- | :--- |
| `HiddenMarkovModel::make(initial, transition, emission)` | Builds and validates a model. `initial` is pi (length N >= 1), `transition` is A (N x N), `emission` is B (N x M, M >= 1). Domain error on a dimension mismatch or a value that is not a probability. |
| `HiddenMarkovModel::num_states()`, `num_symbols()` | N, the number of hidden states, and M, the number of observation symbols. |
| `ForwardTable` | `alpha[t][i]` = P(o_0 .. o_t, X_t = i), exact; and `likelihood` = P(O). |
| `Posteriors` | `gamma[t][i]` = P(X_t = i given O), a T by N table; `xi[t][i][j]` = P(X_t = i, X_{t+1} = j given O), for t = 0 to T - 2. Exact. |
| `ViterbiPath` | `states`, the most likely hidden path (length T), and `probability`, its exact joint probability with O. Ties go to the smallest index. |
| `ScaledForward` | `alpha_hat[t]`, the forward vector at time t rescaled to sum to 1, and `log_likelihood` = log P(O). Numerical. |
| `BaumWelchResult` | `model` (the re-estimated model) and `likelihoods` (one per iteration, non-decreasing, exact; `max_iterations` + 1 values). |
| `observation_likelihood(model, obs)` | P(O given the model), exact. The same as the likelihood of `forward`. |
| `path_probability(model, states, obs)` | The exact joint probability of a state path and an observation sequence: pi(s_0) B(s_0, o_0) times the product over t of A(s_{t-1}, s_t) B(s_t, o_t). Domain error on a length mismatch, an empty sequence, or an out-of-range state or symbol index. |
| `log_likelihood(model, obs)` | log P(O given the model), by the scaled forward. Numerical, in double. Same failure contract as `forward_scaled`. |

## Example

Copied from `tests/hmm_tests.cpp`, test `forward_likelihood_exact`, with the helpers it uses:

```cpp
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value();
}
[[nodiscard]] auto mat(std::vector<std::vector<Rational>> rows) -> Matrix {
    return Matrix::from_rows(std::move(rows)).value();
}
[[nodiscard]] auto build_model() -> HiddenMarkovModel {
    std::vector<Rational> pi{rat(1, 2), rat(1, 2)};
    const auto a = mat({{rat(7, 10), rat(3, 10)}, {rat(2, 5), rat(3, 5)}});
    const auto b = mat({{rat(9, 10), rat(1, 10)}, {rat(1, 5), rat(4, 5)}});
    return HiddenMarkovModel::make(std::move(pi), a, b).value();
}

const auto model = build_model();
const std::vector<std::size_t> obs{0, 1, 0};
const std::span<const std::size_t> o{obs};
const auto fwd = nimblecas::forward(model, o).value();
// fwd.likelihood == rat(159, 1600)
const auto lik = nimblecas::observation_likelihood(model, o).value();
// lik == rat(159, 1600)
```

The model has pi = [1/2, 1/2], A = [[7/10, 3/10], [2/5, 3/5]] and B = [[9/10, 1/10], [1/5, 4/5]]. For the observations 0, 1, 0 the exact likelihood is 159/1600, and both calls give it.

## Honesty boundary

- The exact algorithms (`forward`, `backward`, `posteriors`, `viterbi`) are exact
  rational arithmetic — sums of products of rationals, **no rounding**.
- **int64 ceiling.** The exact numerators/denominators can grow fast: a long
  sequence, or Baum–Welch's per-iteration re-estimation (which blows up
  denominators), can exceed `int64` and returns `MathError::overflow` — honestly,
  rather than silently wrapping. `forward_scaled` is the practical route for long
  sequences (numerical, with a documented log-likelihood).
- `P(O) = 0` — an observation impossible under the model — is guarded as
  `domain_error` rather than divided by zero in the posteriors.
- A `BigRational` backing would lift the int64 ceiling for the exact path; the
  current core is `int64`-precision by design.

## See also

- [`stochastic.md`](stochastic.md) — observed Markov chains (stationary distribution, WSS, PSD).
- [`smc.md`](smc.md) — numerical sequential Monte Carlo / particle filters for continuous state.
- [`mcmc.md`](mcmc.md) — Metropolis–Hastings sampling.

## Limits

`baum_welch` with more than 10000 iterations is `not_implemented`.
