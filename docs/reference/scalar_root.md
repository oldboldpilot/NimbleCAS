# `nimblecas.scalar_root` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/scalar_root/scalar_root.cppm`

A zero of a continuous function of one variable between two points where its signs differ. The module has one
function, `bracketed_zero`. It uses Chandrupatla's method: inverse quadratic interpolation where it is safe, and
bisection elsewhere. The method is from Adv. Eng. Software 28 (1997) 145.

| Group | Name | What it is |
|---|---|---|
| Root finding | `bracketed_zero` | A zero of `f` between `lo` and `hi`. The result is an end of a bracket whose ends differ by at most 2 * 2^-52 times its size, or by `absolute`, which defaults to 0. It is the end with the smaller \|f\| |

## Limits

- `lo` and `hi` are finite, and `lo < hi`.
- `absolute` is not negative.
- `f(lo)` and `f(hi)` have different signs, or one of them is zero. An infinite value has a sign and is allowed. A NaN
  is not allowed.
- A zero at exactly 0 is approached down to the smallest numbers when `absolute` is 0, which can take a thousand
  evaluations. Otherwise about a hundred are enough even where bisection has to do the work.
- For a function that jumps, the result is a place where the sign changes. It is not a point where `f` is zero.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | An end that is not finite; `lo >= hi`; `absolute < 0`; `f(lo)` and `f(hi)` of the same sign with neither zero; `f` returns NaN. Example: `bracketed_zero` for `x` on [1, 2] |
| The error of `f` | An error that `f` returns ends the search and is returned. Example: `MathError::overflow` in the test |

## Example

The tests wrap `f` to count its calls. The lines below, with the wrapper, are copied from the `zeros` test in
`tests/scalar_root_tests.cpp`:

```cpp
int calls = 0;
const auto counted = [&](auto f) { return [&calls, f](double x) -> Result<double> { ++calls; return f(x); }; };
t.expect(std::abs(bracketed_zero(counted([](double x) { return std::cos(x) - x; }), 0, 1).value() - 0.73908513321516064) < 3e-16, "cos x = x");
t.expect(calls < 14, "interpolation");
```

The checks pass: the root of cos x = x on [0, 1] is 0.73908513321516064 to within 3e-16, found with fewer than 14 calls of `f`.

## Verification

`tests/scalar_root_tests.cpp` checks known answers: Dottie's number, the root of cos x = x, which is given to 17
digits; the zero of the cubic x^3 - 2x - 5 (Wallis's example); a triple zero; a jump; a bracket whose ends have the
same sign; and an error of `f`, which must be returned. For the cos case it also checks that the interpolation keeps
the number of calls of `f` low.

`tests/fuzz/scalar_root_fuzz.cpp` has two properties.

- `bracketed_zero` on a strictly increasing function with a chosen zero, in five shapes: linear, exponential minus
  one, cube root, a cubic with a small linear term, and an arctangent of a steep function. The result is compared
  with the chosen zero to a relative tolerance of 1e-15. A search with an absolute tolerance of 0.01 must end within
  0.0101 of that zero. The number of calls of `f` is bounded.
- `bracketed_zero` on arctan(x) minus a level, for arbitrary ends and level. The search succeeds only when the ends
  are finite, `lo < hi`, and the level lies between arctan of `lo` and arctan of `hi`. The result lies within the
  bracket. Reversed ends, a negative `absolute`, and an empty function are not accepted.
