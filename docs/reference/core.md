# `nimblecas.core` : Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/core/core.cppm`

The foundation module. It exports the error model (`MathError`, `Result<T>`,
`make_error`), the copy-on-write pointer (`CowPtr<T>`), the `cache_line_size`
alignment constant, and four small helpers: `as`, `get_ref`, `environment_variable`
and `parse_number`. Steps that stop at the first error, such as `try_transform`,
`try_fold`, and `zip_results`, are in [`nimblecas.railway`](railway.md). `Expr` in
[`nimblecas.symbolic`](symbolic.md) holds its node in a `CowPtr`.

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

```cpp declaration
[[nodiscard]] constexpr auto to_string_view(MathError err) noexcept -> std::string_view;
```

Returns a human-readable message for an error. `constexpr` and `noexcept`;
returns `"unknown error"` for a value that is not one of the enumerators. The
`unwrap` helper in `src/bindings/bindings.cpp` passes this text to
`nb::value_error` when a `Result` holds an error.

### `Result<T>` and `make_error`

```cpp declaration
template <typename T>
using Result = std::expected<T, MathError>;

template <typename T>
[[nodiscard]] constexpr auto make_error(MathError err) -> Result<T>;
```

`Result<T>` is the canonical fallible return type across the codebase.
`make_error<T>(err)` is a terse factory for the error branch. It wraps the
error in `std::unexpected` so call sites read fluently:

```cpp
import nimblecas.rewrite;
import nimblecas.symbolic;

if (denominator == 0) {
    return make_error<Expr>(MathError::division_by_zero);
}
```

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

```cpp declaration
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

- [`nimblecas.railway`](railway.md): steps over ranges and results that stop at the first error.
- [`nimblecas.symbolic`](symbolic.md): builds immutable `Expr` on `CowPtr`.
- [Architecture overview](../architecture/overview.md): the error model and data model in context.
- [Documentation hub](../Index.md)
