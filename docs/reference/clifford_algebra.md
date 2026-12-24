# `nimblecas.clifford_algebra` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/clifford_algebra/clifford_algebra.cppm`, `src/clifford_algebra/clifford_algebra.cpp`

Clifford algebras of any quadratic form over the rationals, with coefficients that are exact, double, or symbolic. Generators e₁ .. eₙ, n ≤ 12, satisfy e_i e_j + e_j e_i = 2 g_ij for a symmetric matrix g. Differs from `nimblecas.hypercomplex`: Multivector supports only diagonal forms with 1, −1, and 0 entries in up to 16 dimensions; this module supports any symmetric form in up to 12 dimensions. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`hypercomplex`](hypercomplex.md), [`symbolic`](symbolic.md).

```cpp
import nimblecas.clifford_algebra;
```

Symbolic coefficients need `import nimblecas.clifford_algebra.symbolic;`, and `as_clifford_element` and `as_multivector` are in
`nimblecas.clifford_algebra.multivector`. So only their users depend on [`nimblecas.symbolic`](symbolic.md) and
[`nimblecas.hypercomplex`](hypercomplex.md). The concept `CliffordScalar` asks `kCliffordScalar`.

## What is exact and what is not

All `BigRational` computations are exact. `Expr` coefficients are expanded. `double` computations are finite: a NaN or infinity from the caller is `domain_error`; a result out of range is `overflow`. The error of `exp()` for `double` coefficients is a few units in the last place of the exponential of the sum of the absolute values of the coefficients.

## Conventions

The product is defined by e_i e_j + e_j e_i = 2 g_ij, where g is the form matrix. For diagonal g a blade is also the product of its generators. A basis blade is represented by a bitmask: bit k−1 for generator e_k, standing for the OUTER product of its generators in increasing order. Grades, the outer product, the reverse, and complements do not depend on g. The signature is the counts (p, q, r) of positive, negative, and zero squares by Sylvester's theorem. The complement satisfies blade ∧ complement(blade) = I; the left complement satisfies left_complement(blade) ∧ blade = I. The dual is the left contraction on I⁻¹.

## API

### CliffordAlgebra

| Function or member | Type and meaning |
| :--- | :--- |
| `kMaxGenerators` | static constexpr size_t = 12; maximum number of generators |
| `make(signature)` | static; create an algebra with p positive, q negative, r zero squares; `domain_error` if p + q + r > 12 or the total overflows |
| `from_form(g)` | static; create from an n×n symmetric matrix g; `domain_error` if g is not square, not symmetric, or n > 12 |
| `generators()` const | number of generators n |
| `dimension()` const | dimension of the algebra: 2ⁿ |
| `form()` const | the quadratic form g as a const reference to vector<vector<BigRational>> |
| `is_diagonal()` const | true if g is diagonal |
| `signature()` const | tuple (p, q, r) of positive, negative, zero squares |
| `determinant()` const | determinant of g as BigRational |

### CliffordScalar

Concept: `std::same_as<S, double> \|\| std::same_as<S, BigRational> \|\| std::same_as<S, Expr>`

### CliffordElement<S>

| Function or member | Type and meaning |
| :--- | :--- |
| `kMaxInverseGenerators` | static constexpr size_t = 8; limit for `characteristic_polynomial()` and `inverse()` on general elements |
| `make(algebra, coefficients)` | static; construct from one coefficient per blade; length must be 2ⁿ; `domain_error` if lengths do not match |
| `from_terms(algebra, terms)` | static; construct from a sparse map of bitmask to coefficient |
| `scalar(algebra, value)` | static; construct from a scalar (grade 0) |
| `generator(algebra, k)` | static; construct e_k, 1 ≤ k ≤ n; `domain_error` if k < 1 or k > n |
| `vector(algebra, components)` | static; construct the sum of components[i-1] e_i; `domain_error` if length ≠ n |
| `pseudoscalar(algebra)` | static; construct I = e₁ ∧ ... ∧ eₙ |
| `algebra()` const | reference to the containing CliffordAlgebra |
| `coefficients()` const | const reference to the vector of all 2ⁿ coefficients |
| `coefficient(mask)` const | coefficient of the blade represented by mask; `domain_error` if any bit ≥ n |
| `is_zero()` const | true if all coefficients are zero |
| `to_string()` const | string such as "3 - e1 + 2 e12"; beyond 9 generators, writes e(1,10) |
| `add(o)` const | sum with another element of the same algebra; `domain_error` if algebras differ |
| `subtract(o)` const | difference; `domain_error` if algebras differ |
| `scale(s)` const | scalar multiplication |
| `negate()` const | additive inverse |
| `multiply(o)` const | Clifford product; `domain_error` if algebras differ |
| `outer(o)` const | outer (wedge) product; `domain_error` if algebras differ |
| `left_contraction(o)` const | of grades r and s: the part of the product of grade s − r; 0 if r > s |
| `right_contraction(o)` const | of grades r and s: the part of the product of grade r − s; 0 if r < s |
| `scalar_product(o)` const | grade 0 part of the product, as type S; `domain_error` if algebras differ |
| `commutator_product(o)` const | (A B − B A) / 2; for bivector A, keeps the grade of B |
| `regressive(o)` const | outer product of complements; for blades spanning the space together, their intersection; defined for every form |
| `reverse()` const | (−1)^(k(k−1)/2) on grade k |
| `grade_involution()` const | (−1)^k on grade k |
| `clifford_conjugate()` const | (−1)^(k(k+1)/2) on grade k |
| `grade(k)` const | part of grade k; 0 for k > n |
| `even_part()` const | sum of all even-grade parts |
| `grades()` const | vector of all grades with nonzero coefficients |
| `complement()` const | C such that blade ∧ C = I |
| `left_complement()` const | C such that C ∧ blade = I |
| `dual()` const | left contraction on I⁻¹; `domain_error` if det g = 0 |
| `characteristic_polynomial()` const | coefficients c₀, ..., c_N with c_N = 1 of the characteristic polynomial of x ↦ A x on a module of dimension N = 2^⌈n/2⌉; A is a root of it, and for n > 0 c₀ is the determinant of A; `not_implemented` if n > 8 |
| `inverse()` const | two-sided inverse; `division_by_zero` if none exists; for `double`, none to working precision; for `Expr`, the determinant is taken not to be 0 unless it is 0 for all values; `not_implemented` if n > 8 unless A times its reverse or Clifford conjugate is a scalar |
| `pow(exponent)` const | A^exponent; `not_implemented` if \|exponent\| > 1024 |
| `outermorphism(images)` const | linear map e_k ↦ images[k−1], extended to outer products; `domain_error` if images has the wrong length, images are from different algebras, or images are not vectors |
| `exp()` const | sum of A^k / k! (requires S = double); error a few units in last place; `not_implemented` if the sum of \|coefficients\|, times the size of the form, is above 500 |

### Free functions

| Function | Type and meaning |
| :--- | :--- |
| `as_clifford_element(multivector)` | convert a Multivector to CliffordElement<BigRational>; `domain_error` if more than 12 generators or if g is not diagonal with 1, −1, 0 (in that order) |
| `as_multivector(element)` | convert a CliffordElement<BigRational> to Multivector; `domain_error` if more than 12 generators or if g is not diagonal with 1, −1, 0 (in that order) |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A mask has a bit ≥ n; elements are from different algebras; a generator k is out of range; components vector length ≠ n; images vector length ≠ n or are not vectors; a form or number of generators that the other class does not have; det g = 0 for `dual()`; NaN or infinity in `double` coefficients |
| `division_by_zero` | `inverse()` and negative `pow()` where there is no inverse |
| `overflow` | A result of `double` computation is infinite or too large |
| `not_implemented` | `characteristic_polynomial()` or `inverse()` with n > 8 on a general element; `pow()` with \|exponent\| > 1024; `exp()` of large elements |

## Example

```cpp
import nimblecas.bigrational;

using E = CliffordElement<BigRational>;
const auto r = [](std::int64_t n) { return BigRational::from_int(n); };
const auto square = CliffordAlgebra::make({1, 3})
    .and_then([&](const CliffordAlgebra& a) {
        return E::vector(a, {r(1), r(0), r(1), r(0)})
            .and_then([&](const E& v) { return v.multiply(v); });
    });
// (e1 + e3)^2 = 1 - 1 = 0 in Cl(1, 3): square holds 0.
```
