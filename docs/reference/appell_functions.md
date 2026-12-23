# `nimblecas.appell_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/appell_functions/appell_functions.cppm`

The Appell functions F1, F2, F3 and F4 of two variables, DLMF 16.13 to 16.16, with complex parameters and variables. The module sums the double series of each function. It also uses the transformations of DLMF 16.16.5 to 16.16.10 to reach the series. In the table, `(a)_k` is the rising factorial, `b2` is the second parameter b', and `a2`, `c2` are named the same way. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `appell_f1` | `auto appell_f1(std::complex<double> a, std::complex<double> b, std::complex<double> b2, std::complex<double> c, std::complex<double> x, std::complex<double> y) -> Result<std::complex<double>>` | sum over m, n of (a)_(m+n) (b)_m (b2)_n / ((c)_(m+n) m! n!) x^m y^n |
| `appell_f2` | `auto appell_f2(std::complex<double> a, std::complex<double> b, std::complex<double> b2, std::complex<double> c, std::complex<double> c2, std::complex<double> x, std::complex<double> y) -> Result<std::complex<double>>` | sum over m, n of (a)_(m+n) (b)_m (b2)_n / ((c)_m (c2)_n m! n!) x^m y^n |
| `appell_f3` | `auto appell_f3(std::complex<double> a, std::complex<double> a2, std::complex<double> b, std::complex<double> b2, std::complex<double> c, std::complex<double> x, std::complex<double> y) -> Result<std::complex<double>>` | sum over m, n of (a)_m (a2)_n (b)_m (b2)_n / ((c)_(m+n) m! n!) x^m y^n |
| `appell_f4` | `auto appell_f4(std::complex<double> a, std::complex<double> b, std::complex<double> c, std::complex<double> c2, std::complex<double> x, std::complex<double> y) -> Result<std::complex<double>>` | sum over m, n of (a)_(m+n) (b)_(m+n) / ((c)_m (c2)_n m! n!) x^m y^n |

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result. This holds near the zeros too.

Each function has one or more series. The terms of a series fall like r^n. The module uses a series only when r is at most 0.9. The numbers r are these:

- F1: the larger of abs(u) and abs(v), for (u, v) equal to (x, y), (x/(x-1), y/(y-1)), (x/(x-1), (y-x)/(1-x)) and (x, (x-y)/(1-y)). The last two are also used with x and y exchanged.
- F2: abs(u) + abs(v), for (u, v) equal to (x, y), (x, y)/(1-x), (x, y)/(1-y) and (x, y)/(1-x-y).
- F3: the larger of abs(x) and abs(y).
- F4: (abs(u)^(1/2) + abs(v)^(1/2))^2, for (u, v) equal to (x, y), (x/y, 1/y) and (1/x, y/x). The second is used only when y is not a positive number, and the third only when x is not: the cuts of the powers of -y and -x are there.

If none of the series has a term ratio up to 0.9, the module returns `not_implemented`. The same happens when 512 bits do not reach.

When a variable is 0, or when x = y in F1, the function is 2F1. Its values are available everywhere. A series that ends, as when a = -n, is summed for every x and y.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; a lower parameter (c or c2) is 0, -1, ... |
| `not_implemented` | none of the series has a term ratio up to 0.9, or 512 bits do not reach |
| `overflow` | the modulus is above the range of double |

## Example

From `tests/appell_functions_tests.cpp`: `appell_f1` with a = 1.5, b = 0.5, b' = 0.25, c = 2.5, x = 0.3 and y = -0.4 is 1.050187210131047516. The test checks it to a relative error of 4e-16 of the modulus.

```cpp
import nimblecas.core;
import nimblecas.appell_functions;

auto f1 = nimblecas::appell_f1({1.5, 0.0}, {0.5, 0.0}, {0.25, 0.0}, {2.5, 0.0}, {0.3, 0.0}, {-0.4, 0.0});  // Result<std::complex<double>>
```

## Tests

`tests/appell_functions_tests.cpp` checks F1, F2, F3 and F4 against reference values. These values come from separate mpmath programs, from double series and integrals, with 30 digits or more. The test also checks special values. One case is F1 with a = b = b' = 1 and c = 2, which is a logarithm. Other cases are F1 at x = y, the value 1 at the origin, and F2 and F3 with y = 0. The file checks the identity 16.16.3 for F3 and finite sums when an upper parameter is a negative integer. The refusals are checked too.

`tests/fuzz/appell_functions_fuzz.cpp` checks laws for each function. They are symmetries in the variables and parameters, and relations between neighbouring parameters. The relations hold term by term, so they are checked by a shift of one parameter. For F1 the file also checks the reduction of 16.16.1 to a power times 2F1 when c = b + b'. The harness also calls each function on arbitrary arguments.
