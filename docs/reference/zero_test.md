# nimblecas.zero_test

**Author:** Olumuyiwa Oluwasanmi

Is an expression identically 0? Yes and no are proofs, and the third answer carries the evidence.
Zero and nonzero are proved decisions. Undecided carries digits and points, which is evidence and no proof. Identically refers to the real points at which the expression is defined: a logarithm has a positive argument, a root and a power with a non-integer exponent have a non-negative base. A negative constant there has the principal value. So exp(log(x)) = x is true identically, sqrt(x^2) = x is false identically, and is true on (0, 1).

## Limits

- Zero is determined by reading the expression into a field where every relation of its exponentials, logarithms, circular functions, arctangents and roots is known (nimblecas.elementary_tower). Where an absolute value |s| appears, both s and -s are tried, and both have to give 0.
- Nonzero is determined by evaluating the expression at a rational point with a proved sign (nimblecas.ball_evaluation, up to 4096 bits). When no point can be evaluated, an element other than 0 of a field with proved independent generators serves as proof.
- Undecided means the expression was not proved 0 or nonzero. Then `digits` says to how many decimal digits the value was found to be 0, at `points` points. That is evidence, not a proof.
- Rational multiples of pi with a common denominator up to 120 are exact numbers. Relations of functions that are not known, of roots of roots, of logarithms of algebraic numbers, and of several numbers such as pi and exp(1) remain undecided.
- An interval given to `decide_zero_on` restricts the domain: the signs are those where the expression is proved on the interval, and an arctangent has its branch there.

## Types and enums

| Name | Purpose |
| :--- | :--- |
| `ZeroVerdict` | An enum of the three answers: zero, nonzero, undecided. |
| `ZeroDecision` | The result of `decide_zero` or `decide_zero_on`: verdict, proof status, digits, points, and approximate value. |

## ZeroVerdict enum enumerators

| Enumerator | Purpose |
| :--- | :--- |
| `zero` | The expression is identically 0. |
| `nonzero` | The expression is not identically 0: it has another value at some point. It can still be 0 at others. |
| `undecided` | Neither proof was obtained. Evidence is in digits and points. |

## ZeroDecision struct members

| Member | Purpose |
| :--- | :--- |
| `verdict` | The result: zero, nonzero, or undecided. |
| `proved` | True when `verdict` is zero or nonzero. False when `verdict` is undecided. |
| `digits` | For undecided: decimal digits to which the value was found to be 0 at each of the points. |
| `points` | For undecided: the number of points at which the value was evaluated. |
| `sample_value` | The value at the last point tested, as a double. |
| `sample_radius` | A bound of the error at that point, as a double. |

## Functions

| Name | Purpose |
| :--- | :--- |
| `to_string_view` | The string representation of a ZeroVerdict. |
| `decide_zero` | Whether an expression is identically 0. |
| `decide_zero_on` | The same, restricted to an open interval for one symbol. |
| `is_zero_proved` | Whether `decide_zero` proves that the expression is 0. |

## Errors

| Error | When |
| :--- | :--- |
| `division_by_zero` | A denominator is identically 0. |
| `domain_error` | An expression is defined nowhere, such as log(-1 - x^2). The interval is not strictly ordered (lower >= upper) for `decide_zero_on`. |

## Example

These lines from the `circular and hyperbolic functions` test prove various identities by reading them into a field where the relations are known.

```cpp
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.bigint;

auto p(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("not read")); }
auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }

auto expect = [&](TestContext& t, ZeroVerdict want, std::initializer_list<std::string_view> all) -> void {
    for (const std::string_view s : all) {
        const auto d = decide_zero(p(s));
        t.expect_that(d, [&](const ZeroDecision& z) { return z.verdict == want && z.proved == (want != ZeroVerdict::undecided); }, s);
    }
};

expect(t, ZeroVerdict::zero,
       {"sin(x)^2 + cos(x)^2 - 1", "sin(2*x) - 2*sin(x)*cos(x)", "tan(x/2) - sin(x)/(1 + cos(x))", 
        "cosh(x)^2 - sinh(x)^2 - 1", "tanh(x) - (exp(2*x) - 1)/(exp(2*x) + 1)"});

const auto on = [&](std::string_view s, const BigRational& a, const BigRational& b, ZeroVerdict want) {
    t.expect_that(decide_zero_on(p(s), "x", a, b), [&](const ZeroDecision& z) { return z.verdict == want; }, s);
};

on("sqrt(x^2) - x", q(0), q(1), ZeroVerdict::zero);
on("sqrt(x^2) + x", q(-1), q(0), ZeroVerdict::zero);
on("sqrt(x^2) - x", q(-1), q(1), ZeroVerdict::nonzero);
on("atan(x) + atan(1/x) - pi/2", q(0), q(1), ZeroVerdict::zero);
on("atan(x) + atan(1/x) + pi/2", q(-9), q(-1), ZeroVerdict::zero);
```

## See also

- [ball_evaluation.md](ball_evaluation.md)
- [elementary_tower.md](elementary_tower.md)
- [Documentation hub](../Index.md)
