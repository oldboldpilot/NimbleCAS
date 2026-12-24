# nimblecas.ball_evaluation

**Author:** Olumuyiwa Oluwasanmi

The value of an expression at rational points, with a proved bound of its error and any number of bits.
The numbers are those of nimblecas.big_ball. The conventions are those of nimblecas.evalnum: a power with an exponent that is not whole needs a positive base, and inverse functions have their standard definitions (acot(x) = pi/2 - atan(x), asec(x) = acos(1/x), and likewise for the others).

## Limits

- Expressions may have at most 100,000 nodes. `not_implemented` if exceeded.
- Computation uses at most 1,000,000 bits. `not_implemented` if more bits are requested.
- The sign of a value under a square root is decided when possible; `not_converged` when the precision given is not enough.
- Functions supported are: addition, multiplication, power, exp, ln, log, log2, log10, sqrt, abs, sign, atan2, the circular functions (sin, cos, tan, cot, sec, csc), hyperbolic functions (sinh, cosh, tanh, coth, sech, csch), and their inverses (asin, acos, atan, acot, asec, acsc, asinh, acosh, atanh, acoth, asech, acsch).
- Other functions return `not_implemented`.
- A symbol in the expression that has no value at the point returns `domain_error`.

## Types and constants

| Name | Purpose |
| :--- | :--- |
| `RationalPoint` | A map from symbol name to `BigRational`, the values at which to evaluate. |
| `kMaxBallNodes` | Maximum expression size: 100,000 nodes. |
| `kMaxBallBits` | Maximum bits: 1,000,000. |
| `Separation` | The result of `separate_from_zero`: a sign, exactness, error bound, and approximate value. |

## Separation struct members

| Member | Purpose |
| :--- | :--- |
| `sign` | 1 or -1: the value is not 0. 0: nothing is proved, or `exact` is true. |
| `exact` | The value is 0 exactly. |
| `zero_bits` | When `sign` is 0: the magnitude is below 2^-zero_bits. |
| `bits` | The precision needed to get a result. |
| `value` | The midpoint of the final ball, as a double. |
| `radius` | The radius of the final ball, as a double. |

## Functions

| Name | Purpose |
| :--- | :--- |
| `evaluate_ball` | A ball holding the value of an expression at a point. |
| `evaluate_over` | A ball holding the values of an expression on an interval for one symbol. |
| `separate_from_zero` | The sign of an expression at a point, doubling the precision until certain. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A symbol has no value. The expression is not defined at the point, such as a logarithm of a negative number or a negative root. |
| `division_by_zero` | A denominator is 0 at the point. |
| `not_converged` | The sign under a square root could not be decided with the bits given. |
| `not_implemented` | An unsupported function. The expression exceeds 100,000 nodes. More than 1,000,000 bits are requested. |

## Example

These lines from the `close to 0` test check whether small expressions are 0 to high precision, and whether a famous near-miss is distinct from zero.

```cpp
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.reader;

auto p(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("not read")); }

const RationalPoint tiny{{"x", BigRational::make(BigInt::from_i64(1), BigInt::from_i64(10).pow(50)).value_or(BigRational{})}};
t.with(separate_from_zero(p("sin(x) - x"), tiny), "sin(x) - x at 10^-50", [&](const Separation& s) {
    t.expect(s.sign == -1 && std::abs(s.value / -1.66666666667e-151 - 1) < 1e-10, std::format("{} with {} bits", s.value, s.bits));
});
t.with(separate_from_zero(p("exp(pi*sqrt(163)) - 262537412640768744"), {}), "Ramanujan", [&](const Separation& s) {
    t.expect(s.sign == -1 && std::abs(s.value + 7.49927402802e-13) <= s.radius + 1e-23 && s.radius < 1e-14, std::format("{} within {}", s.value, s.radius));
});
t.with(separate_from_zero(p("sin(1)^2 + cos(1)^2 - 1"), {}, 1024), "a true 0", [&](const Separation& s) {
    t.expect(s.sign == 0 && !s.exact && s.zero_bits > 1000, "no sign, but 1000 bits of evidence");
});
```

## See also

- [elementary_tower.md](elementary_tower.md)
- [zero_test.md](zero_test.md)
- [Documentation hub](../Index.md)
