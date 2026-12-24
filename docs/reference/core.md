# `nimblecas.core` : Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/core/core.cppm`

The foundation module. It exports the error model (`MathError`, `Result<T>`,
`make_error`, and the helpers `try_transform`, `try_fold`, `zip_results`,
`try_for_each`, `try_find_first`, `try_while`, `try_repeat`, `unpacked`, `assign_to`), the
arithmetic operators (`+`, `-`, `*`, `/`, unary `-` on `Result<T>`), the
copy-on-write pointer (`CowPtr<T>`), the `cache_line_size` alignment constant,
and four small helpers: `as`, `get_ref`, `environment_variable` and
`parse_number`. `Expr` in [`nimblecas.symbolic`](symbolic.md) holds its node in a
`CowPtr`.

```cpp
import nimblecas.core;
```

## Constants

| Name | Type | Value | Purpose |
| :--- | :--- | :--- | :--- |
| `cache_line_size` | `std::size_t` | `64` | Alignment for hot data structures (Code Policy Rules 5/42). |

## Error model (railway-oriented programming)

Fallible operations never throw. They return a `Result<T>` that holds either a
value or a `MathError` (Rule 32). Callers thread the error through with the
`std::expected` monadic surface (`has_value()`, `value()`, `error()`,
`and_then`, …).

### `enum class MathError : std::uint8_t`

| Enumerator | `to_string_view` text |
| :--- | :--- |
| `division_by_zero` | `"division by zero"` |
| `undefined_value` | `"undefined value"` |
| `overflow` | `"overflow"` |
| `domain_error` | `"domain error"` |
| `syntax_error` | `"syntax error"` |
| `not_implemented` | `"not implemented"` |
| `gpu_error` | `"gpu error"` |
| `inexact` | `"inexact (rounding mode required)"` |
| `not_converged` | `"iteration did not converge"` |
| `distributed_error` | `"distributed backend/transport error"` |

`inexact` means an exact answer exists only at a base-10 scale that needs a
rounding mode. It is kept apart from `domain_error`. `not_converged` means an
iterative procedure used up its budget before it met its tolerance.
`distributed_error` means a transport-class failure of a remote backend, not a
math failure.

```cpp
[[nodiscard]] constexpr auto to_string_view(MathError err) noexcept -> std::string_view;
```

Returns a human-readable message for an error. `constexpr` and `noexcept`;
returns `"unknown error"` for a value that is not one of the enumerators. The
`unwrap` helper in `src/bindings/bindings.cpp` passes this text to
`nb::value_error` when a `Result` holds an error.

### `Result<T>` and `make_error`

```cpp
template <typename T>
using Result = std::expected<T, MathError>;

template <typename T>
[[nodiscard]] constexpr auto make_error(MathError err) -> Result<T>;
```

`Result<T>` is the canonical fallible return type across the codebase.
`make_error<T>(err)` is a terse factory for the error branch. It wraps the
error in `std::unexpected` so call sites read fluently:

```cpp
if (denominator == 0) {
    return make_error<Expr>(MathError::division_by_zero);
}
```

### Helpers over ranges and results

The helpers are declared in `src/core/core.cppm`. The examples come from
`tests/core_tests.cpp`, where `divide(n, d)` returns `Result<double>` and gives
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

### Which helper to use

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

## Variant, environment and parsing helpers

- `as<T>(v)` returns `std::optional<std::unique_ptr<const T>>`. It holds a copy
  of the alternative when the `std::variant` `v` holds a `T`, and `std::nullopt`
  otherwise. A wrong alternative is not an error.
- `get_ref<T>(v)` returns `std::optional<std::reference_wrapper<const T>>`, the
  same test without a copy. A temporary variant is rejected at compile time (a
  deleted overload), so the reference never outlives its variant.
- `environment_variable(name)` returns `std::optional<std::string>`, or
  `std::nullopt` when the variable is not set. The source notes that it is not
  safe against a concurrent `setenv`.
- `parse_number(text, out, format...)` calls `std::from_chars` on a
  `std::string_view`. It returns a `ParsedNumber` with the `std::errc` code
  `ec` and the count of characters read, `length`. The last argument is an
  integer base or a `std::chars_format`.

## `CowPtr<T>`: copy-on-write pointer

```cpp
template <typename T>
class CowPtr;
```

A value-semantic handle wrapping a `std::shared_ptr<T>`. The payload is treated
as **logically immutable**: only `read()` / `operator*` expose it, and they hand
back a `const` view, so shared instances are never mutated in place. Copying a
`CowPtr` is an O(1) atomic refcount bump. This is what makes copying an `Expr`
cheap and what lets independent subtrees be read concurrently.

### API

| Member | Signature | Behavior |
| :--- | :--- | :--- |
| `make` | `static auto make(Args&&...) -> CowPtr` | Constructs a payload in place and returns a handle owning it. |
| `read` | `auto read() const noexcept -> const T&` | Const view of the payload. Asserts on an empty handle. |
| `write` | `auto write() -> T&` | Asserts on an empty handle. Detaches a private copy first if the payload is shared (`use_count() > 1`), then returns a mutable reference to the now-unique copy. |
| `operator*` | `auto operator*() const noexcept -> const T&` | Alias for `read()`. |
| `operator->` | `auto operator->() const noexcept -> std::shared_ptr<const T>` | A `shared_ptr` to the payload, not a raw pointer. It is empty if the handle is empty. |
| `operator bool` | `explicit operator bool() const noexcept` | `true` if the handle owns a payload. |
| `use_count` | `auto use_count() const noexcept -> long` | Number of handles sharing the payload. |
| `element_type` | type alias | `T`. |

### Why the payload is a non-`const` `T`

The `shared_ptr` deliberately owns a **non-`const`** `T`. Constructing the
object as `const T` and later `const_cast`-ing it to mutate (inside `write()`)
would be undefined behaviour (`[dcl.type.cv]`). Immutability is therefore
enforced by the API surface (the const-only read accessors), not by a `const`
dynamic type.

### Thread-safety

- Distinct `CowPtr` handles (e.g. one per thread, obtained by copy) may be read
  concurrently, and any one of them may call `write()` concurrently with reads
  of the **other** handles. The COW detach guarantees a writer never touches a
  payload another handle observes.
- A **single shared** `CowPtr` instance is **not** safe for concurrent
  `read()` + `write()`: `write()` reassigns the internal pointer, which races a
  concurrent reader of the same handle. Give each thread its own copy.

## Example

```cpp
import nimblecas.core;
using namespace nimblecas;

// Fallible construction threaded through Result.
Result<double> reciprocal = [](double x) -> Result<double> {
    if (x == 0.0) return make_error<double>(MathError::division_by_zero);
    return 1.0 / x;
}(4.0);

if (reciprocal) {
    // use *reciprocal
} else {
    std::println("error: {}", to_string_view(reciprocal.error()));
}

// Copy-on-write sharing.
auto a = CowPtr<std::vector<int>>::make(std::vector<int>{1, 2, 3});
auto b = a;                 // O(1) refcount bump; both observe {1, 2, 3}
b.write().push_back(4);     // detaches a private copy before mutating
// a still reads {1, 2, 3}; b reads {1, 2, 3, 4}
```

## See also

- [`nimblecas.symbolic`](symbolic.md): builds immutable `Expr` on `CowPtr`.
- [Architecture overview](../architecture/overview.md): the error model and data model in context.
- [Documentation hub](../Index.md)
