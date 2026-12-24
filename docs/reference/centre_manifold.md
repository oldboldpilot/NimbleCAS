# nimblecas.centre_manifold

Centre manifold reduction and Poincare-Birkhoff normal forms of a polynomial vector field (flow) or
map at the origin, to a given order, by the parametrization method: find x = h(z) and z' = R(z)
(or z -> R(z)) with R as simple as the resonances allow. Also the first Lyapunov-type coefficients
of a two-coordinate reduction with eigenvalues +-i omega.

## Purpose

- `exact_reduction` works in exact arithmetic on `MvPoly` input and returns Gaussian rational
  coefficients.
- `numeric_reduction` does the same in double precision on a list of Taylor terms.
- `hopf_coefficients` reads c1, c2, ... of z' = i omega z + c1 z |z|^2 + c2 z |z|^4 + ... from a
  reduction with two coordinates and eigenvalues +-i omega.
- `ReductionOptions::whole_space` selects the Poincare-Birkhoff normal form (every direction kept).
  Otherwise the centre directions are kept: real part 0 for a flow, modulus 1 for a map.

## Limits

- At most 8 states (`max_reduction_dimension`) and order 2 to 7 (`max_reduction_order`); the order
  of h and R is at least 2.
- Equilibrium at the origin only. A nonzero equilibrium is a `domain_error`.
- The linear part must be diagonalizable. There are no Jordan blocks, so no Bogdanov-Takens case,
  and a parameter cannot be suspended as a state.
- Exact arithmetic needs every eigenvalue to be of the form a + b i with rational a, b (recognised
  with denominators up to 10^6). Otherwise `not_implemented`.
- Numeric arithmetic: a real or imaginary part, or a resonance denominator, within 1e-6 (relative
  to the size of the linear part) of zero counts as zero. Terms of degree 0 are not allowed.
- Polynomial input only: `MvPoly` for `exact_reduction`, `TaylorTerm` list for `numeric_reduction`.
- The sizes of the normal form coefficients depend on the scaling of the eigenvectors. Signs and
  resonances do not.

## API

| Name | Kind | Meaning |
| --- | --- | --- |
| `max_reduction_dimension` | `inline constexpr std::size_t` = 8 | largest number of states |
| `max_reduction_order` | `inline constexpr std::size_t` = 7 | largest order of h and R |
| `ReductionKind` | `enum class : std::uint8_t` | `flow`, `map` |
| `ReductionOptions` | struct | `kind` (default `flow`), `order` (default 3, at least 2), `whole_space` (default false) |
| `GaussianRational` | struct | `re`, `im` as `BigRational` |
| `ExactSeriesTerm` | struct | `component`, `exponents`, `coefficient`: the term coefficient * z^exponents of component `component` |
| `ExactReduction` | struct | `eigenvalues` (kept first, +i omega before -i omega), `kept`, `order`, `manifold` (x = h(z), component is a state index), `reduced` (R(z), component is a coordinate index) |
| `exact_reduction(equations, variables, options)` | function, `Result<ExactReduction>` | `equations[i]` is the right-hand side for `variables[i]` |
| `TaylorTerm` | struct | `component`, `exponents`, `double coefficient`: the term coefficient * x^exponents of equation `component` |
| `NumericSeriesTerm` | struct | `component`, `exponents`, `std::complex<double> coefficient` |
| `NumericReduction` | struct | `eigenvalues`, `kept`, `order`, `manifold`, `reduced` (as above, in double precision) |
| `numeric_reduction(field, dimension, options)` | function, `Result<NumericReduction>` | double-precision version of `exact_reduction` |
| `hopf_coefficients(ExactReduction)` | function, `Result<std::vector<GaussianRational>>` | c1, c2, ... for two coordinates and eigenvalues +-i omega |
| `hopf_coefficients(NumericReduction)` | function, `Result<std::vector<std::complex<double>>>` | the same in double precision |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | bad input, the origin is not at rest, nothing to reduce to (no centre), an unknown variable, order 1 |
| `not_implemented` | size or order beyond the limits, a linear part that is not diagonalizable, exact arithmetic with an eigenvalue that is not a + b i with rational a, b, a resonance between a kept and a dropped direction |
| `not_converged` | the numeric eigenvalues or eigenvectors could not be found |

## Example

Carr's example: x' = x y, y' = -y + x^2 has the centre manifold h = x^2 - 2 x^4 and the reduced
equation x' = x^3 - 2 x^5.

```cpp
import nimblecas.mvpoly;
import nimblecas.bigrational;
import nimblecas.bigint;

auto coefficient(const std::vector<ExactSeriesTerm>& terms, std::size_t component,
                 const std::vector<unsigned>& at) -> GaussianRational {
    for (const auto& t : terms) {
        if (t.component == component && t.exponents == at) {
            return t.coefficient;
        }
    }
    return {};
}

const std::vector<std::string> xy{"x", "y"};

auto x(std::size_t p = 1) -> MvPoly { return MvPoly::variable("x", p); }
auto y(std::size_t p = 1) -> MvPoly { return MvPoly::variable("y", p); }
auto q(std::int64_t num, std::int64_t den = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(num), BigInt::from_i64(den)).value_or(BigRational::from_int(-987654321));
}

// x' = x y, y' = -y + x^2: h = x^2 - 2 x^4, x' = x^3 - 2 x^5.
const std::vector<MvPoly> carr{x() * y(), x(2) - y()};
const auto r = exact_reduction(carr, xy, {.order = 5});
t.expect(r && r->kept == 1 && is(coefficient(r->manifold, 1, {2}), q(1)) &&
             is(coefficient(r->manifold, 1, {4}), q(-2)) && is(coefficient(r->reduced, 0, {3}), q(1)) &&
             is(coefficient(r->reduced, 0, {5}), q(-2)),
         "Carr's example");
```

The example uses the `xy` variable list `{"x", "y"}` and the helpers `x()`, `y()`, `q()` and
`is()`/`coefficient()` from the test file.
