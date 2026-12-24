# `nimblecas.railway` : Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/railway/railway.cppm`

Steps that stop at the first error, for functions that return the `Result<T>` of
[`nimblecas.core`](core.md): over a range (`try_transform`, `try_fold`,
`try_for_each`, `try_find_first`), over a state (`try_while`, `try_repeat`), and
over several results (`zip_results`, `unpacked`, `assign_to`), and the
arithmetic operators (`+`, `-`, `*`, `/`, unary `-`) on `Result<T>`. Together
with `and_then`, `transform` and `or_else` they cover the cases where an error
would otherwise be forwarded by hand.

```cpp
import nimblecas.core;
import nimblecas.railway;
```

It is a module of its own because nearly every source imports `nimblecas.core`:
a change of a helper compiles only the sources that import `nimblecas.railway`
again.

## Type aliases

| Name | Definition | Purpose |
| :--- | :--- | :--- |
| `StepResult<F, R, A...>` | `std::remove_cvref_t<std::invoke_result_t<F&, A..., std::ranges::range_reference_t<R>>>` | The type that `f` returns when applied to an element of the range `R`, after the arguments `A`. Used in helper signatures. |

## Helpers over ranges

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `try_transform` | `template <std::ranges::input_range R, typename F> [[nodiscard]] constexpr auto try_transform(R&& range, F f) -> std::expected<std::vector<typename StepResult<F, R>::value_type>, typename StepResult<F, R>::error_type>` | Applies `f` to each element. Returns a vector of values in order, or the first error. Stops at the first error; no later element is passed to `f`. Empty range returns an empty vector. |
| `try_fold` | `template <std::ranges::input_range R, typename T, typename F> [[nodiscard]] constexpr auto try_fold(R&& range, T start, F f) -> StepResult<F, R, T>` | Applies `f(f(start, x0), x1)...` to the range. `f` takes the accumulator by value and returns a `Result` of its type. Stops at the first error. For an empty range returns `start`. |
| `try_for_each` | `template <std::ranges::input_range R, typename F> constexpr auto try_for_each(R&& range, F f) -> StepResult<F, R>` | Runs `f` on each element for its effect. `f` returns `Result<void>`. Stops at the first error; no element after the error is visited. Empty range returns `Result<void>()` (success). |
| `try_find_first` | `template <std::ranges::input_range R, typename F> [[nodiscard]] constexpr auto try_find_first(R&& range, F f) -> StepResult<F, R>` | Searches for the first value where `f` returns a value. `f` returns `Result<std::optional<U>>`. Stops when it finds a value or at the first error. Returns `Result<std::optional<...>>` with an empty optional when nothing is found. |

## Helpers over state

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `try_while` | `template <typename T, std::predicate<const T&> P, typename F> [[nodiscard]] constexpr auto try_while(T state, P again, F step) -> std::remove_cvref_t<std::invoke_result_t<F&, T>>` | Iterates a state. `again` is a predicate on the state; `step` takes the state by value and returns a `Result` of the same type. Stops when the predicate fails or at the first error. |
| `try_repeat` | `template <std::predicate P, typename F> constexpr auto try_repeat(P again, F step) -> std::remove_cvref_t<std::invoke_result_t<F&>>` | Calls `step()` while `again()` holds, for its effect. `step` returns `Result<void>`. Stops at the first error. |

## Helpers over results

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `zip_results` | `template <typename E, typename... Ts> [[nodiscard]] constexpr auto zip_results(std::expected<Ts, E>... results) -> std::expected<std::tuple<Ts...>, E>` | Combines several results into one `std::tuple` of their values. If some argument holds an error, the result holds the error of the first such argument. All arguments are computed when it is called. |
| `unpacked` | `template <typename F> [[nodiscard]] constexpr auto unpacked(F f)` | Converts a tuple from `zip_results` to separate arguments. Returns a function suitable for `and_then`. |
| `assign_to` | `template <typename T> [[nodiscard]] constexpr auto assign_to(T& target)` | Stores the value in `target` and returns `Result<void>`. On error, `target` is unchanged. Use at the end of a chain. |

## Arithmetic on `Result<T>`

When `T` has members `add`, `subtract`, `multiply`, `divide`, and `negate` (each returning `T` or `Result<T>`), the following operators work on `Result<T>`:

| Operator | Signatures | Behavior |
| :--- | :--- | :--- |
| `operator+` | `const Result<T>& + const Result<T>&`, `const Result<T>& + const T&`, `const T& + const Result<T>&` | Calls `x.add(y)`. Both operands are computed; the first error from the left is the result. |
| `operator-` | `const Result<T>& - const Result<T>&`, `const Result<T>& - const T&`, `const T& - const Result<T>&` | Calls `x.subtract(y)`. Both operands are computed; the first error from the left is the result. |
| `operator*` | `const Result<T>& * const Result<T>&`, `const Result<T>& * const T&`, `const T& * const Result<T>&` | Calls `x.multiply(y)`. Both operands are computed; the first error from the left is the result. |
| `operator/` | `const Result<T>& / const Result<T>&`, `const Result<T>& / const T&`, `const T& / const Result<T>&` | Calls `x.divide(y)`. Both operands are computed; the first error from the left is the result. |
| `operator-` (unary) | `- const Result<T>&` | Calls `x.negate()`. |

At least one operand must be a `Result` for arithmetic operators. All results are `[[nodiscard]]`.

## Examples

`divide(x, y)` returns a `Result<double>`, with `MathError::division_by_zero` for `y == 0`.
`Small` holds an `int` and has the members of the arithmetic operators; `divide` drops the
remainder. Both are defined in `tests/railway_tests.cpp`.

### `try_transform` over a range

Applies a fallible function to each element and collects the results.

```cpp
auto divide(double numerator, double denominator) -> Result<double> {
    if (denominator == 0.0) {
        return nimblecas::make_error<double>(MathError::division_by_zero);
    }
    return numerator / denominator;
}

const auto inverse = [](double x) { return divide(1.0, x); };
const auto all = try_transform(std::array{1.0, 2.0, 4.0}, inverse);      // {1.0, 0.5, 0.25}
const auto stopped = try_transform(std::array{1.0, 0.0, 4.0}, inverse);  // division_by_zero
```

### `try_fold` over a range

Accumulates a value by applying a function to each element.

```cpp
const auto quotient = [](double sum, double x) { return divide(sum, x); };
const auto left = try_fold(std::array{2.0, 5.0}, 100.0, quotient);  // (100 / 2) / 5 == 10
```

### `zip_results` combining independent results

Joins several results computed independently.

```cpp
const auto both = zip_results(divide(6.0, 2.0), Result<std::string>{"a"});
// both holds std::tuple{3.0, std::string{"a"}}
```

### `try_for_each` with side effects

Runs a function on each element for its effect.

```cpp
std::vector<double> seen;
const auto keep = [&](double x) { return divide(1.0, x).transform([&](double q) { seen.push_back(q); }); };
const auto ok = try_for_each(std::array{1.0, 2.0}, keep);           // seen = {1.0, 0.5}
const auto stopped = try_for_each(std::array{4.0, 0.0, 8.0}, keep); // division_by_zero
```

### `try_find_first` searching a range

Finds the first element matching a condition.

```cpp
const auto small = [](double x) {
    return divide(12.0, x).transform([](double q) { return q < 4.0 ? std::optional{q} : std::nullopt; });
};
const auto found = try_find_first(std::array{1.0, 2.0, 6.0, 0.0}, small);  // 2.0
const auto none = try_find_first(std::array{1.0, 2.0}, small);             // std::nullopt
```

### `try_while` iterating a state

Implements iteration with a predicate and step function.

```cpp
struct Step { double x; int k; };
const auto root = try_while(Step{1.0, 0}, [](const Step& s) { return s.k < 3; },
    [](Step s) { return divide(2.0, s.x).transform([&](double q) { return Step{(s.x + q) / 2.0, s.k + 1}; }); });
// Newton's method: 1.0, 1.5, 1.4166..., 1.4142...
```

### `unpacked` converting a tuple

Uses the tuple from `zip_results` as arguments to a function.

```cpp
const auto ratio = zip_results(divide(6.0, 2.0), divide(8.0, 2.0))
    .and_then(unpacked(divide));  // 3 / 4 = 0.75
```

### `assign_to` storing a result

Stores a successful result in a variable; on error the variable is unchanged.

```cpp
double kept = 5.0;
divide(1.0, 4.0).transform(assign_to(kept));  // kept = 0.25
divide(1.0, 0.0).transform(assign_to(kept));  // an error; kept is still 0.25
```

### Arithmetic on `Result<T>`

Composes arithmetic operations when at least one operand is a `Result`.

```cpp
struct Small {
    int v{0};
    static auto make(int x) -> Result<Small> {
        return std::abs(x) > 100 ? nimblecas::make_error<Small>(MathError::overflow) : Result<Small>{Small{x}};
    }
    [[nodiscard]] auto add(const Small& o) const -> Result<Small> { return make(v + o.v); }
    [[nodiscard]] auto subtract(const Small& o) const -> Result<Small> { return make(v - o.v); }
    [[nodiscard]] auto multiply(const Small& o) const -> Result<Small> { return make(v * o.v); }
    [[nodiscard]] auto divide(const Small& o) const -> Result<Small> {
        return o.v == 0 ? nimblecas::make_error<Small>(MathError::division_by_zero) : make(v / o.v);
    }
    [[nodiscard]] auto negate() const -> Result<Small> { return make(-v); }
    auto operator==(const Small&) const -> bool = default;
};

const auto two = Small{2}, nine = Small{9};
const auto r1 = two.multiply(nine) + two;              // {20}: 2 * 9 + 2
const auto r2 = nine * (nine - two.divide(two));       // {72}: 9 * (9 - 2 / 2)
const auto r3 = -(nine.add(two) / two);                // {-5}: -(11 / 2)
```

## Which helper to use

- `and_then` runs the next step only on a value, and that step returns a
  `Result`. Use it when each step depends on the one before.
- `transform` applies a plain function that cannot fail to a value. The error
  passes through unchanged.
- `or_else` runs a fallback on an error, for example to recover a value.
- `try_transform` and `try_fold` apply a fallible step over a range and stop at
  the first error.
- `try_for_each` runs a step for its effect on each element and stops at the
  first error.
- `try_find_first` searches a range for the first value satisfying a condition
  without visiting elements after the match.
- `try_repeat` calls a step function until a condition fails or a step does.
- `try_while` iterates a state with a step function until a predicate fails or
  an error occurs.
- `zip_results` joins results that were computed independently.
- `unpacked` converts a tuple from `zip_results` back to separate arguments for
  a function that takes multiple parameters.
- `assign_to` stores the value of a successful result at the end of a chain; on
  error the target is unchanged.
- Arithmetic operators on `Result<T>` compose when at least one operand is a result, with the
  first error from the left as the result.

## Errors

The helpers make no errors of their own. They return the first error of the
functions and results that they are given.

## Tests

`tests/railway_tests.cpp` checks each helper: the values, the first error, that
nothing runs after it, and that a state is moved and not copied.
`tests/fuzz/railway_fuzz.cpp` compares each helper with a loop or a chain of
`and_then`, 400 cases each.

## See also

- [`nimblecas.core`](core.md): `Result<T>`, `MathError` and `make_error`.
