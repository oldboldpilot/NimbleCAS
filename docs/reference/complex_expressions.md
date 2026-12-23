# `nimblecas.complex_expressions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/complex_expressions/complex_expressions.cppm`, `src/complex_expressions/complex_expressions.cpp`

Values, real and imaginary parts, and the Cauchy-Riemann test for expressions of a complex variable.
It also gives harmonic conjugates and the holomorphic function with a given real part.

```cpp
import nimblecas.complex_expressions;
```

Depends on [`core`](core.md), [`symbolic`](symbolic.md) and [`tensor_algebra`](tensor_algebra.md).

## Conventions

In an expression `i` is the imaginary unit, and `pi` and `e` are the constants. Multivalued
functions take their principal value, with the argument in (-pi, pi]. On their cuts, `asin`, `acos`
and `atanh` have the limit from above, and `atan` and `asinh` the limit from the right: `asin(2)` is
`pi/2 + i ln(2 + sqrt(3))`, where other programs give the opposite sign. `conj`, `re`, `im`, `arg`
and `abs` are understood besides the elementary functions.

## Values and parts

- `eval_complex(e, bindings)` returns `Result<std::complex<double>>`: the value in double precision.
  A binding for `i`, `pi` or `e` replaces that constant. `ComplexBindings` maps names to
  `std::complex<double>`.
- `complex_parts(e, z, x, y)` returns `Result<ComplexParts>`: the real and imaginary parts of `e`
  with `z` replaced by `x + i y`. Other symbols are real.
- `complex_parts(e)` returns `Result<ComplexParts>`: the same, for an expression whose symbols are
  all real. `ComplexParts` has the fields `re` and `im`.
- `cartesian_form(e)` returns `Result<Expr>`: `re + i im` for an expression whose symbols are all
  real, in one form for each value. The form is exact, but its value in double precision can lose
  all digits where the value of `e` does not: `asin(w)` for `|w|` above about 10^4 becomes the
  logarithm of a small difference.
- `real_form(e)` returns `Result<Expr>`: an equal form that is real for real symbols. Radicals of
  rational numbers are in one form, and the value is 0 when that is proved.
- `prove_complex_zero(e)` returns `Result<Proof>`: whether `e = 0` for all real values of its
  symbols. Undecided when the parts are large.

## Analytic functions

- `cauchy_riemann(u, v, x, y)` returns `Result<CauchyRiemann>`: whether `u + i v` has a complex
  derivative in `x + i y`, that is, `u_x = v_y` and `u_y = -v_x`.
- `is_holomorphic(f, z)` returns `Result<Proof>`: the same test for an expression in `z`, which
  may use `conj`, `re`, `im` and `abs`.
- `is_harmonic(u, x, y)` returns `Result<Proof>`: whether `u_xx + u_yy = 0`.
- `harmonic_conjugate(u, x, y)` returns `Result<Expr>`: a `v` with `u + i v` holomorphic, up to a
  constant. The Cauchy-Riemann equations are proved for the result.
- `holomorphic_completion(u, x, y, z)` returns `Result<Expr>`: `f(z)` with real part `u`, by the
  Milne-Thomson method, up to an imaginary constant.

`CauchyRiemann` holds `holds`, a `Proof`, and `first` and `second`, the differences `u_x - v_y`
and `u_y + v_x`. A `Proof` is `yes`, `no` or `undecided`.

## Errors

- `domain_error`: a symbol with no value, an unknown function, a pole, or a value that is not
  finite. In `complex_parts`, `z` empty or `i`, or `x` or `y`. In `harmonic_conjugate`, a `u` that
  is not harmonic.
- `division_by_zero`: a pole in `complex_parts`, `cartesian_form` and what is built on them.
- `not_implemented`: `sqrt(a)`, `ln(a)` or `asin(a)` for a real symbol `a`; a non-elementary
  function of a complex argument; an expression above about 2500 nodes; an undecided harmonicity
  test; an integral that is not found.

`holomorphic_completion` returns the errors of `harmonic_conjugate`.

## Limits

- The symbolic results hold wherever they are defined. The argument of `u + i v` is
  `2 atan(v / (sqrt(u^2 + v^2) + u))`, which is 0/0 on the cut. The parts of `ln z` and of
  powers of `z` therefore have no value there.
- `sqrt(a)` and `ln(a)` for a real symbol `a` are refused, since the sign that decides the branch
  is not known.
- Harmonic conjugates and completions exist only when the integral is found. Otherwise they are
  refused.
- `complex_parts` and `real_form` refuse expressions above about 2500 nodes.

## Example

```cpp
import nimblecas.reader;
import nimblecas.complex_expressions;

auto read = [](std::string_view s) { return parse(s).value(); };
cartesian_form(read("1/(1 + i)"));                    // 1/2 - i/2
eval_complex(read("ln(z)"), {{"z", {-1.0, -0.0}}});  // (0, pi): the cut belongs to the upper side
harmonic_conjugate(read("x^2 - y^2"), "x", "y");     // 2*x*y
```

## Tests

`tests/complex_expressions_tests.cpp` compares the values of 22 functions at `z = 0.3 + 0.7i` with
mpmath at 30 digits. The parts are checked for 21 of them, since `gamma` has none. It also checks
complex powers, small, large and thin arguments of the inverse functions, `tan` and `tanh` near
their poles, the cuts, constants in Cartesian form, the Cauchy-Riemann cases, and
harmonic conjugates derived by hand (Ahlfors, Complex Analysis, section 2.1).

`tests/fuzz/complex_expressions_fuzz.cpp` builds random expressions in `z` and `i`, and checks
`eval_complex` and `complex_parts` against the standard library on every principal branch. The
inverse functions are checked through `sin`, `cos`, `sinh` and `cosh` for arguments from `1e-9` to
`1e9`, and `tan` and `tanh` as quotients at any distance from their poles. It also checks constant forms, the Cauchy-Riemann test and harmonic conjugates on polynomials, and
`real_form` on powers of rationals.
