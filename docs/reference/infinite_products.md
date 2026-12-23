# `nimblecas.infinite_products` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/infinite_products/infinite_products.cppm`, `src/infinite_products/infinite_products.cpp`

Infinite products: closed forms for products of rational factors, values in double precision, and
the products of Euler, Weierstrass and Blaschke. The closed forms are exact. The values are not.

```cpp
import nimblecas.infinite_products;
```

Depends on [`core`](core.md) and [`symbolic`](symbolic.md).

## Results

- `ProductFactor` is `std::function<std::complex<double>(std::int64_t)>`: the factor `factor(n)`
  of a product.
- `ProductValue` has the fields `value` (`std::complex<double>`) and `error` (`double`). `error` is
  an estimate of the absolute error.
- `ElementaryProduct` has the fields `first` and `factor` (`Expr`) and `from` (`std::int64_t`). It
  stands for `f(z) = first * (the product of factor(n) for n = from, from + 1, ...)`.

## Functions

- `rational_product(f, n, from)` returns `Result<Expr>`: the product of `f(n)` for `n = from`,
  `from + 1`, ..., for a rational function `f` of `n` with rational coefficients.
- `infinite_product(factor, from)` returns `Result<ProductValue>`: the product of `factor(n)` for
  `n = from`, `from + 1`, ..., by extrapolation of the logarithms of partial products.
- `weierstrass_factor(z, p)` returns `Result<std::complex<double>>`: `E_p(z) = (1 - z) exp(z + z^2/2
  + ... + z^p/p)`. `p` is a `std::size_t`.
- `canonical_product(zero, p, z)` returns `Result<ProductValue>`: the product of `E_p(z/zero(n))`
  for `n = 1, 2, ...`. It is an entire function with these zeros.
- `blaschke_product(zeros, z)` returns `Result<std::complex<double>>`: the Blaschke product with the
  zeros in the span `zeros`, at `z`. Its factor for a zero `a` is `(|a|/a)(a - z)/(1 - conj(a) z)`,
  and for `a = 0` it is `z`.
- `elementary_product(function, z, n)` returns `Result<ElementaryProduct>`: the product form of
  `sin`, `cos`, `sinh`, `cosh` or `gamma` of the symbol `z`, with the index `n`.

## Errors

- `rational_product`: `domain_error` for another kind of `f`, for a pole at a whole `n >= from`,
  and for a product that does not converge to a number other than 0. It also refuses an empty `n`,
  `n = i`, and `|from|` above 1000000. `not_implemented` when the zeros or poles of `f` have no exact
  form. The result is 0 when a factor is 0.
- `infinite_product`: `domain_error` for a factor that is not finite, or for `|from|` above 10^12.
  `not_converged` when the estimated error stays above `1e-7` of the value, as for a product that
  diverges. The value is 0 when a factor is 0.
- `weierstrass_factor`: `domain_error` for `p > 64` or a value that is not finite.
- `canonical_product`: the zeros must grow so that the sum of `|zero(n)|^(-p - 1)` is finite.
  It gives `domain_error` for `p > 64`, for a `z` that is not finite, and for a missing `zero`.
  Otherwise the errors are those of `infinite_product`.
- `blaschke_product`: `domain_error` for `|a| >= 1` or `|z| > 1`.
- `elementary_product`: `not_implemented` for another name. `domain_error` when `z` and `n` are not
  two different names, or are `i`, `pi` or `e`.

## Limits

- `infinite_product` uses partial products of up to 65536 factors. It is made for factors
  `1 + c_2/n^2 + c_3/n^3 + ...`, and for faster ones.
- `rational_product` keeps `pi`, sines, hyperbolic sines and rational numbers where it can. It
  leaves `gamma(...)` in the result where it cannot.
- `elementary_product` names only `sin`, `cos`, `sinh`, `cosh` and `gamma`.

## Example

```cpp
import nimblecas.reader;
import nimblecas.infinite_products;

// Wallis: the product of 4 n^2/(4 n^2 - 1) for n = 1, 2, ... is pi/2.
const auto wallis = rational_product(parse("4*n^2/(4*n^2 - 1)").value(), "n", 1);

// The product of 1 + 1/n^2 for n = 1, 2, ... is sinh(pi)/pi.
const ProductFactor factor = [](std::int64_t n) {
    const double x = static_cast<double>(n);
    return std::complex<double>{1 + 1 / (x * x), 0.0};
};
const auto sinh_over_pi = infinite_product(factor, 1);
```

## Tests

`tests/infinite_products_tests.cpp` checks closed forms from Abramowitz and Stegun, sections
4.3.89 to 4.3.90, 4.5.68 to 4.5.69 and 6.1.3, and from Whittaker and Watson, sections
7.5 and 12.13. Its values were confirmed with mpmath. The file covers products that telescope,
Wallis, the sine products, gamma functions that combine, and the refusals. It checks numerical
values of `infinite_product`, the canonical product for `1/gamma`, `E_p`, and the Blaschke product.
It checks `elementary_product` for `sin`, `cos`, `sinh`, `cosh` and `gamma`.

`tests/fuzz/infinite_products_fuzz.cpp` builds rational products with a closed form and compares
them with the numerical value. It checks the sine products with a parameter, the elementary
products, `E_p` against its definition, and the canonical product against the sine. It checks the
Blaschke product for modulus 1 on the circle and for its zeros.
