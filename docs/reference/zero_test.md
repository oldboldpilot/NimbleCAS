# nimblecas.zero_test

**Author:** Olumuyiwa Oluwasanmi

Source: `src/zero_test/zero_test.cppm` · Tests: `tests/zero_test_tests.cpp`

A three-valued, exact-or-rigorous zero test for expressions, returning one of three verdicts—a proof of zero, a proof of nonzero, or an honest `undecided` with numerical evidence when the exact normal form does not apply.

```cpp
import nimblecas.zero_test;
```

Depends on [`core`](core.md) and [`symbolic`](symbolic.md).

## Honesty boundary

`decide_zero(e)` returns one of three verdicts, never a guess:

- **`zero`**: a PROOF that e is identically 0 wherever it is defined. The proof comes from an exact normal form over a tower of fields: the numeric square-root numbers of `nimblecas.square_roots`, combined with the rational, trigonometric, hyperbolic, and square-root normal form of `nimblecas.tensor_algebra::prove_zero`. The proof is strengthened by first canonicalising the radicals—pulling the rational square factor out of every square root so that two roots whose radicands differ by a rational square (like sqrt(8) and 2*sqrt(2), or sqrt((2 - x²)/2) and sqrt(2 - x²)/sqrt(2)) become the same element and cancel—and by folding integer multiple and sum angles through `rewrite::expand_trig` (so cos(2x) = cos²x - sin²x is decided).

- **`nonzero`**: a PROOF that e is not identically 0. The proof is either a refutation from the normal form at a sample point, or a rigorous enclosure of e at a rational point that excludes 0 (the enclosure rounds outward, so an excluded 0 is a genuine proof).

- **`undecided`**: neither proof was reached. The decision carries NUMERICAL EVIDENCE: the value of e at a sample point and the half-width of its rigorous enclosure there. Agreement with 0 to many digits is evidence, never a proof, and is reported as such. This outcome is honest: expressions outside the current tower—including the Risch structure theorem for independent exponentials and logarithms, and half-angles as a single element—stay `undecided`. The rigorous enclosure separates a value from 0 only down to the working precision (double here; higher precision when `nimblecas.big_elementary` is available).

The only error condition is `division_by_zero` when a denominator of e is identically zero; otherwise `decide_zero` returns a verdict.

## API

| Name | Signature | Meaning |
| :--- | :--- | :--- |
| `decide_zero` | `(const Expr& e) -> Result<ZeroDecision>` | Returns a three-valued verdict on whether e is identically zero: a proof of `zero` or `nonzero`, or an honest `undecided` with numerical evidence. Never throws; never returns a guess. |
| `is_zero_proved` | `(const Expr& e) -> bool` | Returns true only when `decide_zero` proves e is identically zero (verdict == `zero`). False otherwise, including for `undecided`. The honest three-valued `decide_zero` is the primary API; this is a convenience for callers that act only on a proof. |
| `canonical_radicals` | `(const Expr& e) -> Expr` | Canonicalises the square roots in e by pulling the rational square factor out of every radicand, so that roots proportional by a rational square share one radical. The result is an equal expression on the principal branch. This is the step that enables later exact comparison to succeed; exposed because it is part of the zero-test strategy. |
| `to_string_view` | `(ZeroVerdict v) -> std::string_view` | Returns a string representation of the verdict: "zero", "nonzero", or "undecided". |

### Enum: ZeroVerdict

| Value | Meaning |
| :--- | :--- |
| `zero` | Proved identically zero by exact normal form. |
| `nonzero` | Proved not identically zero by normal form refutation or rigorous enclosure. |
| `undecided` | Neither proved; carries numerical evidence (sample value and enclosure radius) rather than a proof. |

### Struct: ZeroDecision

The result of `decide_zero`:

| Field | Type | Meaning |
| :--- | :--- | :--- |
| `verdict` | `ZeroVerdict` | One of `zero`, `nonzero`, or `undecided`. |
| `proved` | `bool` | True exactly for `zero` and `nonzero`; false for `undecided`. |
| `sample_value` | `double` | For `nonzero` and `undecided`, a value of e at a sample point (rounded inward). For `zero`, this is 0. |
| `sample_radius` | `double` | For `nonzero` and `undecided`, the half-width of a rigorous outward-rounded enclosure at the sample point. For `zero`, this is 0. |

## Error model

| Condition | Error |
| :--- | :--- |
| A denominator of e is identically zero | `MathError::division_by_zero` |
| (all other cases) | Returns a `ZeroDecision` verdict; never fails |

## Worked examples

```cpp
import nimblecas.zero_test;
import nimblecas.reader;
using namespace nimblecas;

auto p(std::string_view s) -> Expr { 
    return parse(s).value_or(Expr::symbol("PARSE_ERROR")); 
}

// Scaled radicals recombine: sqrt(8) = 2 sqrt(2).
auto d1 = decide_zero(p("sqrt(8) - 2*sqrt(2)"));
// d1.verdict == ZeroVerdict::zero, d1.proved == true

// Pythagorean identity with expanded angles.
auto d2 = decide_zero(p("sin(x)^2 + cos(x)^2 - 1"));
// d2.verdict == ZeroVerdict::zero, d2.proved == true

// Nonzero polynomial.
auto d3 = decide_zero(p("x + 1"));
// d3.verdict == ZeroVerdict::nonzero, d3.proved == true

// Half-angle identity outside the current tower: honest undecided.
auto d4 = decide_zero(p("sin(x/2)^2 - (1 - cos(x))/2"));
// d4.verdict == ZeroVerdict::undecided, d4.proved == false
// d4.sample_value and d4.sample_radius give numerical evidence near 0

// Convenience: test for proof of zero only.
bool is_zero = is_zero_proved(p("sin(x)^2 + cos(x)^2 - 1"));  // true
bool not_zero = is_zero_proved(p("x + 1"));  // false

// Radical canonicalisation as a separate step.
auto canonical = canonical_radicals(p("sqrt(8)"));
// canonical is equivalent to 2*sqrt(2) as an expression
```

## See also

- [`nimblecas.tensor_algebra`](tensor_algebra.md) — The exact normal form for rational, trigonometric, and square-root identities.
- [`nimblecas.square_roots`](square_roots.md) — Numeric square-root numbers in the tower.
- [`nimblecas.rewrite`](rewrite.md) — Trigonometric rewriting, including angle expansion.
- [`nimblecas.reader`](reader.md) — Parsing expressions from strings.
- [Documentation hub](../Index.md)
