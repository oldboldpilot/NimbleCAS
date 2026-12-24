# nimblecas.fuzz

The internal fuzz tester (Code Policy Rules 39 and 76). It draws arguments, checks a function
against them, shrinks a failing case and reports it as a call. It is test infrastructure: no
library module imports it. How to use it in this repository is in
[Fuzz testing](../testing/fuzzing.md).

## What it proves

A green run means that no drawn case broke the checks. It is not a proof of correctness.
`function()` checks the contract only: a wrong finite value passes it. Use `law()` for values.

## API

| Name | Purpose |
| :--- | :--- |
| `Suite(name, iterations)` | A group of fuzz tests; `run()` returns an exit code. |
| `Suite::function(name, f, domains...)` | Checks that `f` does not throw or hang, never returns NaN or infinity as a success, and repeats its answer. Without domains they come from `Arbitrary<T>`. |
| `Suite::law(name, property, domains...)` | Checks a property that returns a `Verdict`: `pass()`, `skip()` or the reason it fails. |
| `Suite::excluded(name, reason)` | Names a function that cannot be fuzzed, for the coverage gate. |
| `Domain<T>` | How to draw a `T`, and which simpler values to try when shrinking. |
| `reals`, `magnitudes`, `any_real`, `integers`, `any_string`, `complex_of`, `vectors_of` | Stock domains. |
| `mixed`, `one_of`, `mapped` | Domains made from others. A `mapped` domain does not shrink. |
| `Arbitrary<T>` | The domain of a parameter type. Specialize it for a project type. |
| `agree`, `agree_complex` | Whether two results are equal within a tolerance. An error on either side skips the case. |
| `sound` | Whether a value holds no NaN or infinity. It looks into containers, tuples and aggregates of up to four members. |

A test in which no case reached a value fails, because it checked nothing.

## Example

```cpp
import nimblecas.special;

auto main() -> int {
    return fuzz::Suite("fuzz: example")
        .function("lambert_w0", lambert_w0)
        .law("lambert_inverts", [](double x) {
            const auto w = lambert_w0(x);
            return w ? fuzz::agree(*w * std::exp(*w), x, 1e-13) : fuzz::skip();
        }, fuzz::magnitudes(-10.0, 2.0))
        .run();
}
```

## See also

- [`nimblecas.testing`](testing.md)
- [Documentation hub](../Index.md)
