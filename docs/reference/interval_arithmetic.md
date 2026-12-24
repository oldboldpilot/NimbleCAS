# `nimblecas.interval_arithmetic` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/interval_arithmetic/interval_arithmetic.cppm`, `src/interval_arithmetic/interval_arithmetic.cpp`

Intervals of real numbers with outward rounding, and derivatives over them. Every operation
returns an interval that holds the exact result for all numbers of its arguments.

```cpp
import nimblecas.interval_arithmetic;
```

Depends on [`core`](core.md) only.

## Choosing a type or function

| Name | Use it for |
|---|---|
| `RealEnclosure` | a closed interval of doubles that holds a real number |
| `enclose_square`, `enclose_power` | `x^2`, and `x^n` for an `int` exponent `n`; `x^0` is 1 |
| `enclose_sqrt`, `enclose_exp`, `enclose_log` | the square root, the exponential and the logarithm |
| `enclose_sin`, `enclose_cos`, `enclose_atan` | the sine, the cosine and the arctangent |
| `common_part`, `joined`, `disjoint_union` | the overlap, the smallest hull, and the union of intervals |
| `EnclosedJet` | a value over a box, with its partial derivatives over the same box |

The functions `enclose_square` to `enclose_atan` take a `RealEnclosure` or an `EnclosedJet`.

## Rounding

- The four operations and square roots are rounded outward, by at most the next double.
- The elementary functions add 4 units in the last place to what the C++ library returns.
- They are correct if the error of the C++ library is less than that.

## RealEnclosure

| Member | Meaning |
|---|---|
| `RealEnclosure()` | the number 0 |
| `RealEnclosure(double)` | the exact double. The conversion is implicit, so `2.0 * x` works. |
| `RealEnclosure(a, b)` | the interval from the smaller of `a` and `b` to the larger. |
| `whole()` | the whole line. |
| `around(value)` | an interval that holds the decimal number `value`, such as `0.1`. |
| `lower()`, `upper()` | the two ends. |
| `middle()` | a finite number in the interval. |
| `width()` | the width, rounded up. |
| `magnitude()` | the largest `abs(x)` in the interval. |
| `is_finite()` | true when both ends are finite. |
| `contains(double)` | true when the number lies in the interval. |
| `contains(RealEnclosure)` | true when the other interval lies in this one. |
| `contains_inside(RealEnclosure)` | true when the other lies inside, without sharing an end. An infinite end of this interval may be shared. |
| `==` | true when both ends are equal. |
| unary `-`, binary `+`, `-`, `*`, `/` | interval arithmetic. |

A NaN end gives the whole line. Two infinite ends of one sign give the numbers beyond the
largest double.

## Sets

| Function | Result |
|---|---|
| `common_part(a, b)` | the numbers in both, as a `std::optional`. It is empty when there are none. |
| `joined(a, b)` | the smallest interval that holds both. |
| `disjoint_union(parts)` | the union of the intervals, as disjoint intervals in ascending order. |

## EnclosedJet

An `EnclosedJet` has two members: `value`, a `RealEnclosure`, and `gradient`, a vector of
`RealEnclosure`. An empty `gradient` stands for a constant.

- `variable(value, index, count)` makes the variable with this `index` of `count`. A count above 2^20
  is cut to 2^20. A variable beyond the count has no derivative.
- Unary `-`, binary `+`, `-`, `*`, `/`, `EnclosedJet + double`, `EnclosedJet - double` and `double * EnclosedJet`.
- Two operands with gradients of the same size give a gradient of that size.
- An operand with an empty gradient is a constant. The gradient of the other one is used.
- Otherwise the result is the whole line, with a gradient of whole lines.

## Undefined operations

There are no error codes. An operation that is not defined on all of its argument returns the whole
line. Examples are `1 / x` on `[-1, 1]`, `sqrt(x)` on `[-1, 1]`, and `log(x)` on `[0, 1]`.
The whole line says nothing, so a test that relies on it fails safely.

## Limits

- An expression in which a variable occurs more than once is wider than the range. For `a = [-1, 2]`,
  `a * a` is `[-2, 4]`, but `enclose_square(a)` gives `[0, 4]`.
- `exp`, `log`, `sin`, `cos` and `atan` rely on the C++ library being right to 4 units in the last place.
- `sin` and `cos` give `[-1, 1]` beyond `abs(x) = 10^5`.
- `0` times the whole line is `0`.
- A double literal such as `0.1` is not the decimal number. Use `around(0.1)`.

## Example

From the `jets` test in `tests/interval_arithmetic_tests.cpp`. The helper `same` in that file checks an interval for equality.

```cpp
auto show(const RealEnclosure& x) -> std::string { return std::format("[{}, {}]", x.lower(), x.upper()); }

auto same(TestContext& t, const RealEnclosure& got, const RealEnclosure& expected, std::string_view what) -> void {
    t.expect(got == expected, std::format("{}: {}", what, show(got)));
}

const auto x = EnclosedJet::variable(2.0, 0, 2);
const auto y = EnclosedJet::variable(3.0, 1, 2);
const auto f = x * x * y - y / x + 5.0;  // 12 - 1.5 + 5; 2xy + y/x^2 = 12.75; x^2 - 1/x = 3.5
same(t, f.value, 15.5, "value");
t.expect(f.gradient == std::vector<RealEnclosure>{12.75, 3.5}, "gradient");
```

The test expects the value of f at (2, 3) to be 15.5, and its gradient to be {12.75, 3.5}.

## Tests

- `tests/interval_arithmetic_tests.cpp`: exact rational cases, and mpmath values at 25 digits, whose nearest doubles have to lie inside the results. Its suites are exact cases, rounding, sine and cosine, without a value, sets and jets.
- `tests/fuzz/interval_arithmetic_fuzz.cpp`: draws numbers from the arguments, and requires that the result, computed with 300 bits or in double-double arithmetic, lies in the interval. It also checks the gradients of jets with the mean value theorem.
