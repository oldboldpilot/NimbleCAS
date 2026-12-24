# `nimblecas.g_expectation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/g_expectation/g_expectation.cppm`, `src/g_expectation/g_expectation.cpp`

The sublinear expectation of Peng for a variance that is known only to lie between two bounds: the G-normal law, the
G-heat equation and the formula of Ito for G-Brownian motion.

With G(a) = (upper a^+ - lower a^-) / 2, and 0 <= lower <= upper the bounds of the variance, E f(x + sqrt(t) X) is
u(t, x) for the solution of u_t = G(u_xx) with u(0, .) = f. It is the largest mean of f(x + integral of s dW) over all
adapted s with lower <= s^2 <= upper. The smallest one is - E(-f).

## The model

`VarianceRange` holds the bounds `lower` and `upper` of the variance. `Curvature` is the sign of the second derivative
of a polynomial on the whole line: `linear`, `convex`, `concave` or `mixed`.

`ProbabilityRange` holds the `smallest` and the `largest` probability. `GHeatValue` holds `value` and `difference`,
and `GHeatGrid` holds `points` (201) and `width` (8).

`GDifferential` holds the parts of the formula of Ito: `time`, `noise` and `variation`.

## Functions

### The function G

| Function | Result |
|---|---|
| `g_function` | G(a) for the bounds of the variance |

### The G-normal law

| Function | Result |
|---|---|
| `curvature` | the sign of the second derivative of a polynomial |
| `g_normal_mean` | E p(X) for a G-normal X |
| `g_normal_tail` | the smallest and the largest probability of X > c |

`g_normal_mean` is the mean for the normal law with the upper variance when p is convex, and with the lower one when p
is concave.

### The G-heat equation

| Function | Result |
|---|---|
| `solve_g_heat` | u(t, x) for the G-heat equation from f |

`solve_g_heat` uses an explicit monotone scheme on x +- width deviations. It takes one step of extrapolation
between the two runs, and reports the difference between the finer run and the value as the error estimate.
Beyond the ends f is continued by lines.

### The formula of Ito

| Function | Result |
|---|---|
| `g_ito_formula` | df(t, B) = time dt + noise dB + variation d<B>, with f_t, f_x and f_xx / 2 |

Here d<B> lies between lower dt and upper dt. The symbols of f are `time` and `path` (`t` and `x` by default).

## Signatures

Declarations as in `src/g_expectation/g_expectation.cppm`, without their comments.

```cpp
import nimblecas.symbolic;

Result<double> g_function(double a, const VarianceRange& variance);
Result<Curvature> curvature(const BigRationalPoly& p);
Result<BigRational> g_normal_mean(const BigRationalPoly& p, const BigRational& lower, const BigRational& upper);
Result<ProbabilityRange> g_normal_tail(double c, const VarianceRange& variance);
Result<GHeatValue> solve_g_heat(const std::function<double(double)>& f, const VarianceRange& variance, double t, double x, const GHeatGrid& grid);
Result<GDifferential> g_ito_formula(const Expr& f, std::string_view time = "t", std::string_view path = "x");
```

## Limits

- `g_normal_mean` returns `not_implemented` for a p of mixed curvature (its second derivative changes sign) when the
  bounds differ.
- `solve_g_heat` takes 11 .. 1001 points, a width of 2 .. 40, and t > 0.
- `solve_g_heat` continues f beyond its ends by lines. f should not grow faster than a polynomial.
- The value of `difference` is an estimate of the error, not a bound.

## Errors

| Error | When |
|---|---|
| `domain_error` | bounds that are not 0 <= lower <= upper, or not finite |
| `domain_error` | `solve_g_heat` with no f, t <= 0, t or x not finite, or a grid out of range |
| `domain_error` | a NaN for `g_function`, or a NaN c in `g_normal_tail` |
| `domain_error` | equal or empty names in `g_ito_formula` |
| `overflow` | `g_function` or `solve_g_heat`: a result that is not finite |
| `undefined_value` | a lower bound of 0 in `g_normal_tail` |
| `undefined_value` | f not finite in `solve_g_heat` |
| `not_implemented` | see Limits |

## Example

From `tests/g_expectation_tests.cpp`, in `polynomials`: with the bounds 1 and 2 for the variance, p = x^4 is convex, so its
G-normal mean uses the upper variance, 2. The helpers `n` and `poly` build the numbers and the polynomials. (Indentation is removed.)

```cpp
import nimblecas.bigrational;
import nimblecas.bigratpoly;

auto n(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto poly(std::initializer_list<std::int64_t> c) -> BigRationalPoly {
    std::vector<BigRational> out;
    std::ranges::transform(c, std::back_inserter(out), n);
    return BigRationalPoly::from_coeffs(out);
}
t.expect(g_normal_mean(poly({0, 0, 0, 0, 1}), n(1), n(2)) == n(12) && g_normal_mean(poly({0, 0, 0, 0, -1}), n(1), n(2)) == n(-3), "x^4 with either sign");
```

The check passes: the mean of x^4 is 12 and the mean of -x^4 is -3, both with the upper variance 2.
