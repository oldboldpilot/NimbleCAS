# `nimblecas.field_tower` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/field_tower/field_tower.cppm`

The shared algorithms for constructing splitting fields and adjoining algebraic roots, implemented as templates over the kind of number. This module factors out the common algorithmic core that [`splitfield`](splitfield.md) and [`bigsplitfield`](bigsplitfield.md) instantiate with their respective number systems (64-bit `Rational` / `BigRational` and polynomial types). The algorithms — Trager's norm-based factorisation, primitive-element search, degree-product overflow detection, and root verification — reside here, independent of the numeric substrate. Depends on [`core`](core.md).

```cpp
import nimblecas.field_tower;
```

## Template parameter `T`

The template parameter `T` names the types and operations of a numeric tier. It must provide:

| Name | Meaning |
| :--- | :--- |
| `Number` | The scalar type (e.g., `Rational` or `BigRational`). |
| `Polynomial` | Univariate polynomials over `Number` (e.g., `RationalPoly` or `BigRationalPoly`). |
| `Field` | A simple extension field (e.g., `NumberField` or `BigNumberField`). |
| `Element` | An element of `Field` (e.g., `AlgebraicNumber` or `BigAlgebraicNumber`). |
| `FieldPolynomial` | Univariate polynomials with coefficients in `Field` (e.g., `AlgebraicPoly` or `BigAlgebraicPoly`). |
| `MatrixType` | A matrix over `Number` (e.g., `Matrix` or `BigMatrix`). |
| `kTooLarge` | Error returned when a degree product overflows. |
| `element(field, number)` | Embeds a `Number` as an `Element` of `field`. |
| `resultant(p, q)` | The resultant of two `Polynomial`s, returned as `Result<Number>`. |
| `factors(p)` | Factors a `Polynomial` over its base field. |
| `minimal_polynomial(m)` | The minimal polynomial of a `MatrixType` over the base field. |
| `check_irreducible(p)` | Verifies that a `Polynomial` is irreducible; noop if already guaranteed by field construction. |

## API

| Name | Meaning |
| :--- | :--- |
| `degree_product(a, b)` | The product `a * b` for nonnegative degrees, or `std::nullopt` if overflow. |
| `alternating(k)` | The alternating sequence 0, 1, -1, 2, -2, ... (deterministic shifts). |
| `interpolate(nodes, values)` | Lagrange interpolation: a polynomial of degree less than `nodes.size()` taking the given values at the nodes. |
| `linear(field, a)` | The polynomial `x + a` over `field`. |
| `shifted(f, a)` | The composition `f(x - a)` for a polynomial `f` over `field`. |
| `mapped(x, field, image)` or `mapped(p, field, image)` | The image of an element or polynomial under the homomorphism that sends the generator of the smaller field to `image` in `field`. |
| `norm(g, degree)` | The field norm of a polynomial `g` over the rationals, reconstructed by evaluation-interpolation. |
| `factor(field, f)` | Monic `field`-irreducible factors of a squarefree polynomial `f` via Trager's norm algorithm. |
| `root_of_linear(p)` | The root `-c0 / c1` of a linear polynomial `c1 * x + c0`. |
| `linear_roots(factors)` | Roots from the degree-1 factors of a factorisation. |
| `Extension` | A simple extension: `field`, `old_generator` (image of the smaller field's generator), `root` (adjoined root). |
| `from_columns(columns)` | A matrix with the given column vectors. |
| `adjoin(field, g)` | A simple extension field containing a root of `g` via primitive-element search. |
| `ordered(polynomials, less)` | Canonical ordering of polynomials by degree, then coefficients. |
| `with_all_roots(polynomials, roots)` | Verification that each polynomial has exactly its degree of pairwise-distinct roots. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A polynomial does not live in the claimed field, is zero when nonzero is required, reconstruction fails, or roots are not pairwise distinct. |
| `not_implemented` | The primitive-element search is exhausted, Trager's shift search is exhausted, or a degree bound is exceeded. |
| `T::kTooLarge` | A degree product overflows, or the work budget of the caller's tier is exceeded. |

## Example

The following example, adapted from `tests/field_tower_tests.cpp`, constructs the degree-4 splitting field of two quadratics and verifies its structure:

```cpp
import nimblecas.splitfield;
import nimblecas.ratpoly;
import nimblecas.field_tower;

using namespace nimblecas;

auto poly = [](std::initializer_list<std::int64_t> c) -> RationalPoly {
    return RationalPoly::from_coeffs(c | std::views::transform([](std::int64_t v) { 
        return Rational::from_int(v); 
    }) | std::ranges::to<std::vector>());
};

// Splitting field of x^2 - 2 and x^2 - 3: Q(sqrt(2), sqrt(3)) of degree 4.
const std::array<RationalPoly, 2> irreducibles{poly({-2, 0, 1}), poly({-3, 0, 1})};
auto sf = splitting_field_int64(irreducibles, 12).value();

sf.field.degree() == 4;  // [Q(sqrt(2), sqrt(3)) : Q] == 4

// Each polynomial contributes exactly its degree of roots:
sf.roots[0].second.size() == 2;  // x^2 - 2 has 2 roots
sf.roots[1].second.size() == 2;  // x^2 - 3 has 2 roots

// The degree_product and alternating functions underpin the bounds:
auto degree = field_tower::degree_product(2, 2);  // deg(x^2 - 2) * deg(x^2 - 3)
degree == 4;

// The search sequence for Trager's algorithm and primitive-element adjunction:
std::array shifts{0, 1, -1, 2, -2};
for (int i = 0; i < 5; ++i) {
    shifts[i] == field_tower::alternating(i);
}
```

Most callers use [`splitfield`](splitfield.md) or [`bigsplitfield`](bigsplitfield.md) rather than instantiating `field_tower` directly with their own `Tier` struct.

## See also

- [`nimblecas.splitfield`](splitfield.md) — 64-bit instantiation of these algorithms.
- [`nimblecas.bigsplitfield`](bigsplitfield.md) — unbounded instantiation for large coefficients.
- [`nimblecas.core`](core.md) — `Result<T>`, `MathError`, and error handling.
- [Documentation hub](../Index.md)
