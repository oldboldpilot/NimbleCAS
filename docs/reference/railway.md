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

`StepResult<F, R, A...>` is the type that `f` returns for an element of the range
`R`, after the arguments `A`. The helpers use it in their signatures.

## Helpers over ranges and results

The examples come from `tests/railway_tests.cpp`, where `divide(n, d)` returns `Result<double>` and gives
`division_by_zero` when `d == 0`.

**`try_transform(range, f)`** applies `f` to each element. `f` returns a
`Result`. The result is a `std::vector` of the values in order, or the first
error. It stops at the first error: no later element is passed to `f`.

```cpp
const auto inverse = [](double x) { return divide(1.0, x); };
const auto all = try_transform(std::array{1.0, 2.0, 4.0}, inverse);      // {1.0, 0.5, 0.25}
const auto stopped = try_transform(std::array{1.0, 0.0, 4.0}, inverse);  // division_by_zero
```

**`try_fold(range, start, f)`** runs `f(f(start, x0), x1)...`. `f` takes the
accumulator by value and returns a `Result` of the same type. It stops at the
first error. For an empty range the result is `start`.

```cpp
const auto quotient = [](double sum, double x) { return divide(sum, x); };
const auto left = try_fold(std::array{2.0, 5.0}, 100.0, quotient);  // (100 / 2) / 5 == 10
```

**`zip_results(r0, r1, ...)`** combines several results into one
`std::tuple` of their values. If some argument holds an error, the result holds
the error of the first such argument. It does not stop early: all arguments are
already computed when it is called. Where a later step must not run after an
error, use `and_then` instead.

```cpp
const auto both = zip_results(divide(6.0, 2.0), Result<std::string>{"a"});
// both holds std::tuple{3.0, std::string{"a"}}
```

**`try_for_each(range, f)`** runs `f` on each element for its effect. `f`
returns a `Result<void>`. It stops at the first error; no element after the
error is visited.

```cpp
std::vector<double> seen;
const auto keep = [&](double x) { return divide(1.0, x).transform([&](double q) { seen.push_back(q); }); };
const auto ok = try_for_each(std::array{1.0, 2.0}, keep);           // seen = {1.0, 0.5}
const auto stopped = try_for_each(std::array{4.0, 0.0, 8.0}, keep); // division_by_zero
```

**`try_find_first(range, f)`** searches for the first value. `f` returns a
`Result<std::optional<U>>`. It stops when it finds a value or at the first
error; no element after the find or error is visited. Nothing found is not an
error.

```cpp
const auto small = [](double x) {
    return divide(12.0, x).transform([](double q) { return q < 4.0 ? std::optional{q} : std::nullopt; });
};
const auto found = try_find_first(std::array{1.0, 2.0, 6.0, 0.0}, small);  // 2.0
const auto none = try_find_first(std::array{1.0, 2.0}, small);             // std::nullopt
```

**`try_repeat(again, step)`** calls `step()` while `again()` holds, for its effect
on what both refer to, and ends with the first error. `step` returns a
`Result<void>`. It is for loops whose end does not follow from a range: a work
list, or a search until something is found.

**`try_while(state, again, step)`** iterates a state. `again` is a predicate on
the state; `step` takes the state by value and returns a `Result` of the same
type. It stops when the predicate fails or at the first error.

```cpp
struct Step { double x; int k; };
const auto root = try_while(Step{1.0, 0}, [](const Step& s) { return s.k < 3; },
    [](Step s) { return divide(2.0, s.x).transform([&](double q) { return Step{(s.x + q) / 2.0, s.k + 1}; }); });
// Newton's method: 1.0, 1.5, 1.4166..., 1.4142...
```

**`unpacked(f)`** converts a tuple from `zip_results` to separate arguments. It
returns a function suitable for `and_then`.

```cpp
const auto ratio = zip_results(divide(6.0, 2.0), divide(8.0, 2.0))
    .and_then(unpacked(divide));  // 3 / 4 = 0.75
```

**`assign_to(target)`** stores the value in `target` and returns `Result<void>`.
On error, `target` is unchanged. Use at the end of a chain.

```cpp
double kept = 5.0;
divide(1.0, 4.0).transform(assign_to(kept));  // kept = 0.25
divide(1.0, 0.0).transform(assign_to(kept));  // kept still 0.25; error propagates
```

**Arithmetic on the railway:** `operator+`, `operator-`, `operator*`,
`operator/`, and unary `operator-` on `Result<T>` compose when `T` has members
`add`, `subtract`, `multiply`, `divide`, and `negate` (each returning `T` or
`Result<T>`). At least one operand must be a `Result`. Both operands are
computed; the first error from the left is the result.

```cpp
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
- `operator+`, `operator-`, `operator*`, `operator/`, and unary `operator-` on
  `Result<T>` compose arithmetic when at least one operand is a result, with the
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
