# `nimblecas.numerical_limits` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/numerical_limits/numerical_limits.cppm`, `src/numerical_limits/numerical_limits.cpp`

Infinite sums and products, limits and derivatives of functions given as code. Each function returns
its value with an error estimate, or refuses.

```cpp
import nimblecas.numerical_limits;
```

Depends on [`core`](core.md) and [`extrapolation`](extrapolation.md).

## Choosing a function

| Function | Use it for | Method |
|---|---|---|
| `infinite_sum` | the sum of `term(k)` for `k = first, first + 1, ...` | the epsilon algorithm on consecutive partial sums; Sidi's W algorithm on partial sums at 2^k terms |
| `infinite_product` | the product of `factor(k)` for `k = first, first + 1, ...` | the same, applied to the sum of logarithms |
| `sequence_limit` | the limit of `element(n)` for `n` to infinity | the epsilon algorithm on samples at geometrically spaced `n` |
| `function_limit` | the limit of `f(x)` for `x` to a point, which may be infinite | the epsilon algorithm on samples at geometrically spaced arguments |
| `numerical_derivative` | `f'(point)` | Richardson extrapolation of central differences at distances `scale / 2^k` |

The error estimate compares two extrapolations that use different data. It is reliable for terms
that behave regularly from some index on.

Every function returns `Result<LimitEstimate>`:

```cpp
auto infinite_sum(const TermFunction& term, std::uint64_t first = 0, const LimitOptions& options = {}) -> Result<LimitEstimate>;
auto infinite_product(const TermFunction& factor, std::uint64_t first = 0, const LimitOptions& options = {}) -> Result<LimitEstimate>;
auto sequence_limit(const TermFunction& element, const LimitOptions& options = {}) -> Result<LimitEstimate>;
auto function_limit(const LimitFunction& f, double point, LimitSide side = LimitSide::both, const LimitOptions& options = {}) -> Result<LimitEstimate>;
auto numerical_derivative(const LimitFunction& f, double point, const LimitOptions& options = {}) -> Result<LimitEstimate>;
```

## Options

The options are a `LimitOptions`:

| Field | Default | Meaning |
|---|---|---|
| `absolute`, `relative` | 1e-12, 1e-10 | Stop when the error is at most `max(absolute, relative * abs(value))`. |
| `max_terms` | 16384 | Of a sum or product. Between 16 and 2^20. |
| `scale` | 1.0 | The first distance from the point in `function_limit` and `numerical_derivative`. For a limit at infinity, the first `abs(x)`. Between 1e-100 and 1e100. |

## Results and types

| Name | Meaning |
|---|---|
| `LimitEstimate` | `value`, `error` (an estimate of the absolute error) and `evaluations` (the number of samples). Returned by every function. |
| `TermFunction` | `Result<double>(std::uint64_t)`. Gives a term, factor or element for an index. |
| `LimitFunction` | `double(double)`. Gives the value of `f` at an argument. |
| `LimitSide` | `both`, `left` or `right`. Chooses the side of `function_limit`. `function_limit` ignores it at an infinite point. |

`f` is never evaluated at the point itself in `function_limit`.

## Errors

| Error | When |
|---|---|
| `domain_error` | Tolerances that are negative, infinite, NaN or both 0. `max_terms` or `scale` outside its range. An argument that is NaN. An empty function. `first` above 2^62 (2^61 for `infinite_product`). A point that is infinite in `numerical_derivative`. A sampled value that is not finite. A factor that is not positive from the 17th on. |
| `not_converged` | No extrapolation met the tolerance. A sum, product or limit that does not exist ends here. |
| `overflow` | A partial sum of `infinite_sum` is not finite, or the value of `infinite_product` is not finite. |
| `undefined_value` | `function_limit` with `both` sides, when the two one-sided limits differ. |

An error returned by the caller's function is passed on unchanged.

## Limits

- The error is an estimate, not a bound. Behaviour that starts after everything that was sampled is not
  seen. A term that is large only at a large index is one example.
- `infinite_sum` samples a few terms up to index `first + 2^40` to check that they keep falling.
  Slow convergence is refused when it is slower than about k^-1.04 for terms of one sign,
  and about k^-0.04 for others.
- A series such as `1 / (k log^2 k)` converges, but it is refused because it converges too slowly.
- `sequence_limit` uses elements with 11 <= n <= 1703936. Changes that fall slower than any power of n, such as 1 / log(n), are refused.
- The test of `3 +- 1/n`, an alternating sequence that converges only as 1/n, sets `relative = 1e-6`.
- The test of `0.999^k`, a slow geometric series, checks the sum 1000.
- A product of thousands of factors keeps about 1e-10 relative accuracy, because each factor is rounded (measurement conditions not stated).
- A product that tends to 0 without a factor 0 is not_converged.
- `numerical_derivative` does not see a kink at the point itself. Central differences have a limit there.
- The rounding of `f` is part of the error. The default tolerances suit values of moderate size only.

## Example

From the `limits` test in `tests/numerical_limits_tests.cpp`. The helper `close` in that file checks a result against an expected value.

```cpp
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto close(TestContext& t, const Result<LimitEstimate>& r, double expected, std::string_view what) -> void {
    const double miss = r ? std::abs(r->value - expected) : kInf;
    t.expect(r && miss <= 1e-9 * std::max(1.0, std::abs(expected)) && miss <= r->error + 1e-15,
             std::format("{}: got {}, error {}, expected {}", what, r ? r->value : kNan, r ? r->error : kNan, expected));
}

close(t, function_limit([](double x) { return std::sin(x) / x; }, 0.0), 1.0, "sin(x)/x");
close(t, function_limit([](double x) { return (1.0 - std::cos(x)) / (x * x); }, 0.0), 0.5, "(1 - cos x)/x^2");
```

The test expects the limit of sin(x)/x at 0 to be 1, and the limit of (1 - cos x)/x^2 at 0 to be 0.5, each to within 1e-9 and within the error estimate.

The same file also checks `zeta(2)` and `e`:

```cpp
auto term(std::function<double(double)> f) -> TermFunction {
    return [f = std::move(f)](std::uint64_t k) -> Result<double> { return f(static_cast<double>(k)); };
}

// term() wraps a function of a double into a TermFunction, as in the tests.
infinite_sum(term([](double k) { return 1.0 / (k * k); }), 1);  // zeta(2) = pi^2 / 6
numerical_derivative([](double x) { return std::exp(x); }, 1.0);  // e
```

## Tests

- `tests/numerical_limits_tests.cpp`: closed forms and mpmath values at 30 digits, and the refusals of divergent sums, products, limits and derivatives.
- `tests/fuzz/numerical_limits_fuzz.cpp`: sums, products and limits with closed forms; the true error lies within the estimate, and a divergent case has no answer.
