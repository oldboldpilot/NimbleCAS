# `nimblecas.parameter_integrals` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/parameter_integrals/parameter_integrals.cppm`

Integrals that depend on a parameter `t`. The module gives Leibniz's rule for the derivative of such
an integral, closed forms for some families of integrals, and Feynman's technique.

```cpp
import nimblecas.parameter_integrals;
```

Depends on `core`, `ratpoly`, `symbolic` and `quadrature`.

## Conventions

The integral is over `x`, the variable, and `t` is the parameter. Both names are given as
`std::string` fields of `ParameterIntegral`. The limits are free of `x` and may contain `t`.

The infinite limits are `Expr::apply("inf", {})` and `Expr::apply("neg_inf", {})`, as in
`nimblecas.limits`.

## Types

- `ParameterIntegral` holds `integrand`, `variable`, `parameter`, `lower` and `upper`. It stands
  for I(t), the integral of `integrand` over `variable` from `lower` to `upper`.
- `ParameterRange` is the open interval of `t` for which a closed form is asked. It holds `lower`
  and `upper`. No `upper` means infinity.
- `LeibnizDerivative` holds `boundary` and `integral`. Together they make I'(t): `boundary` is the
  boundary part, and `integral` is the integral part.
- `IntegralAnchor` holds `parameter` and `value`. It states that I(`parameter`) = `value`. The
  parameter is a point of the range, or an end of it at which I is continuous.
- `FeynmanIntegral` holds `derivative` (I'(t)), `value` (I(t)) and `error`. `error` is the largest
  distance from the numerical integral at three points of the range.
- `IntegralIdentity` holds `integral` and `value`. It states that I(t) = `value`, with limits
  free of `t`.

## Functions

- `leibniz_derivative(integral)` returns `Result<LeibnizDerivative>`: the boundary terms and the
  integral term of I'(t), in closed symbolic form.
- `parameter_integral_at(integral, t)` returns `Result<QuadratureResult>`: I(t) as a number.
- `leibniz_derivative_at(integral, t)` returns `Result<QuadratureResult>`: I'(t) as a number.
- `parameter_integral_form(integral, range)` returns `Result<Expr>`: I(t) in closed form.
- `feynman_integral(integral, range, anchor)` returns `Result<FeynmanIntegral>`: I(t) by Feynman's
  technique. `anchor` is optional.
- `differentiate_identity(known, n)` returns `Result<IntegralIdentity>`: the n-th derivative of a
  known identity.

### Leibniz's rule

`leibniz_derivative` gives the boundary terms f(b(t), t) b'(t) - f(a(t), t) a'(t). It gives the
integral of the partial derivative of the integrand with respect to `t`.

The rule needs a partial derivative that is continuous. When the integral is improper, it needs
a dominating integrable function. The caller must know that these hold. The module does not check
them.

`leibniz_derivative` fails with these errors:

- `domain_error`: a limit contains `x`. Also when `variable` and `parameter` are empty, or when
  they are the same.

`parameter_integral_at` and `leibniz_derivative_at` evaluate the integrals numerically. They
report the errors of `integrate_adaptive`. They fail with these errors:

- `domain_error`: the integrand still holds another symbol, with no value for it.
- `not_converged`: the integrand oscillates without decay to infinity.

### Closed forms

`parameter_integral_form` returns I(t) for every `t` in the range. The result is proved in the
following cases:

- An integrand that is continuous between the limits. The closed form comes from an antiderivative
  of `nimblecas.reduction_formulae`, evaluated at the limits.
- `x^k exp(-p x^2)`, `exp(-p x^2) cos(q x)` and `x exp(-p x^2) sin(q x)`, from 0 or -infinity to
  infinity.
- `(k x^2 + c)^(-n)` and `1 / ((k x^2 + c) (m x^2 + d))`, from 0 or -infinity to infinity.
- `(p + q cos x) / (a + b cos x)`, from 0 to pi.

The coefficients `p`, `q`, `k`, `c`, `m`, `d`, `a`, `b` may contain `t`.

`parameter_integral_form` fails with these errors:

- `not_implemented`: any other integral. Also a sign that is not decided for every `t` in the
  range, and an integral that may diverge.

### Feynman's technique

`feynman_integral` differentiates I under the integral sign, integrates the result in closed form,
and fixes the constant with an anchor. Without an anchor, one is looked for:

- I = 0 at t = 0, at t = 1 or at an end of the range, where the integrand is 0 for all `x`.
- I tends to 0 for `t` to infinity, when every term has a factor `exp(-c t x)` with c, x > 0.

The differentiation under the integral sign is not proved. The result is compared with the
numerical integral at three points of the range instead. `error` holds the largest distance found.

`feynman_integral` fails with these errors:

- `not_implemented`: a step has no closed form, or no anchor is found.
- `not_converged`: the three points differ from the numerical integral by more than
  1e-6 (1 + |I|). Also
  when no numerical value is found.

### Identities

`differentiate_identity` takes I(t) = `value`, with limits free of `t`. It returns the integral of
the n-th partial derivative of the integrand, and the n-th derivative of `value`.

For `exp(-t x)` with n = 3, the value is `-6/t^4`. This is the third derivative of `1/t`.

`differentiate_identity` fails with these errors:

- `domain_error`: a limit contains `t`.
- `not_implemented`: `n` is above 20.

## Limits

- `n` in `differentiate_identity` is at most 20.
- The numerical check in `feynman_integral` uses three points and a tolerance of 1e-6.
- The numerical functions report the errors of `integrate_adaptive`.

## Example

```cpp
import nimblecas.reader;
import nimblecas.parameter_integrals;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;

auto f = [](std::string_view s) -> Expr {
    return s == "inf" ? Expr::apply("inf", {})
         : s == "-inf" ? Expr::apply("neg_inf", {})
         : parse(s).value();
};
auto r = [](std::int64_t n) { return Rational::make(n, 1).value(); };

// Gaussian: I(t) = sqrt(pi/t) for t > 0.
parameter_integral_form({f("exp(-t*x^2)"), "x", "t", f("-inf"), f("inf")}, {r(0)});

// (x^t - 1)/ln(x) from 0 to 1: I(t) = ln(t + 1), for t > 0, with an error estimate.
feynman_integral({f("(x^t - 1)/ln(x)"), "x", "t", f("0"), f("1")}, {r(0)});
```

## Tests

`tests/parameter_integrals_tests.cpp` has four groups: `leibniz`, `forms`, `feynman` and
`identities`.

The `leibniz` group checks the boundary terms and the integral term for moving limits. It also
checks a numerical value and the refused inputs: a limit with `x`, and a symbol with no value.

The `forms` group checks closed forms for the families listed above. It compares each result
with its known value at two values of `t`. It also checks the refused inputs, which are
divergent integrals.

The `feynman` group checks the classic examples. Each value is compared with the known closed form
at two values of `t`. Each example is also compared with a numerical integral. The group also
checks that a wrong anchor gives `not_converged`.

The `identities` group checks `differentiate_identity` for `x^3 exp(-t x)`, both symbolically and as
a number. It also checks that a moving limit is refused.
