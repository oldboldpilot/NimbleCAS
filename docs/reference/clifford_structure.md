# `nimblecas.clifford_structure` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/clifford_structure/clifford_structure.cppm`, `src/clifford_structure/clifford_structure.cpp`

Clifford algebras Cl(p, q) represented as matrix algebras over the reals, complex numbers, and quaternions, with the isomorphism in both directions through minimal left ideals of primitive idempotents. The even subalgebra and Bott periodicity are included. Exact computation with BigRational; quaternion matrices over R, C, or H with rounding in the double case. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`clifford_algebra`](clifford_algebra.md), [`hypercomplex`](hypercomplex.md), [`quaternion`](quaternion.md).

```cpp
import nimblecas.clifford_structure;
```

## What is exact and what is not

All `BigRational` computations are exact. Matrices over `double` are rounded; an entry out of range is `overflow`.

## Conventions

Cl(p, q) has p generators e_i with square +1, then q generators with square −1. For a matrix A and basis element b_j and primitive idempotent f of the ideal, column j of the matrix of A holds the coordinates of A b_j f. Products go to products: the matrix of A B is the product of the matrix of A and the matrix of B. For two copies of an algebra, the second matrix is the image under the grade involution.

## The classification

Clifford algebra type by p − q modulo 8, with n = p + q total generators:

| p − q (mod 8) | Division Ring | Matrix Size | Copies | Dimension over R |
| :--- | :--- | :--- | :--- | :--- |
| 0 | R | 2^(n/2) | 1 | 2^n |
| 1 | R | 2^((n−1)/2) | 2 | 2^n |
| 2 | R | 2^(n/2) | 1 | 2^n |
| 3 | C | 2^((n−1)/2) | 1 | 2^n |
| 4 | H | 2^((n−2)/2) | 1 | 2^n |
| 5 | H | 2^((n−3)/2) | 2 | 2^n |
| 6 | H | 2^((n−2)/2) | 1 | 2^n |
| 7 | C | 2^((n−1)/2) | 1 | 2^n |

## API

### DivisionRing

| Enumerator | Meaning |
| :--- | :--- |
| `real` | matrices over R |
| `complex` | matrices over C |
| `quaternion` | matrices over H |

### MatrixAlgebraType

| Field or member | Type and meaning |
| :--- | :--- |
| `ring` | `DivisionRing`; real, complex, or quaternion |
| `size` | `std::size_t`; matrix order |
| `copies` | `std::size_t`; number of copies of M(size, ring), always 1 or 2 |
| `dimension()` | const; total dimension over R as std::size_t |
| `to_string()` | const; string such as "M(4, R)" or "M(2, H) + M(2, H)" |

### Functions on types

| Function | Type and meaning |
| :--- | :--- |
| `clifford_type(signature)` | the type of Cl(p, q); for r > 0 that of the quotient by the ideal of the null generators; `domain_error` if p + q + r > 60 |
| `complex_clifford_type(generators)` | type of the complex algebra with n generators as M(2^(n/2), C) or two copies of M(2^((n−1)/2), C) for odd n; `domain_error` if n > 60 |
| `even_clifford_type(signature)` | type of the even subalgebra (products of an even number of vectors); `domain_error` if p = q = 0 |

### SpinorModule

| Field | Type |
| :--- | :--- |
| `idempotent` | `CliffordElement<BigRational>`; a primitive idempotent f = (1 + T_1)/2 … (1 + T_k)/2 |
| `commuting` | `std::vector<CliffordElement<BigRational>>`; blades T_1 .. T_k that commute, square to 1, and are maximal |
| `ring` | `DivisionRing`; that of the ring f Cl f |
| `ring_units` | `std::vector<CliffordElement<BigRational>>`; blades c with c f = 1, i, j, k of the ring, in order |
| `basis` | `std::vector<CliffordElement<BigRational>>`; blades b_1 .. b_m; b_1 f .. b_m f is a basis of S as a right vector space over the ring |

| Function | Type and meaning |
| :--- | :--- |
| `spinor_module(signature)` | the minimal left ideal of a primitive idempotent for Cl(p, q, r); `domain_error` if r > 0 or p + q + r > 12 |
| `primitive_idempotents(signature)` | the 2^k primitive idempotents (1 ± T_1)/2 … (1 ± T_k)/2; `domain_error` if r > 0 or p + q + r > 12 |

### QuaternionMatrix\<S\>

S is `double` or `BigRational`; numbers and complex numbers a + b i are entries without j and k:

| Member or function | Type and meaning |
| :--- | :--- |
| `rows()` const | size_t; number of rows |
| `cols()` const | size_t; number of columns |
| `entry(i, j)` const | Result\<Quaternion\<S\>\>; the entry at row i, column j; `domain_error` if i ≥ rows() or j ≥ cols() |
| `row_list()` const | const reference to std::vector\<std::vector\<Quaternion\<S\>\>\> |
| `from_rows(rows)` | static; from a vector of vectors; `domain_error` if rows have different lengths |
| `add(o)` const | Result\<QuaternionMatrix\>; sum; `domain_error` if sizes do not match |
| `multiply(o)` const | Result\<QuaternionMatrix\>; matrix product; `domain_error` if sizes do not match for multiplication |
| `conjugate_transpose()` const | QuaternionMatrix; (A B)* = B* A* |
| `is_over(ring)` const | bool; whether every entry lies in the given DivisionRing |

### CliffordRepresentation

| Member or function | Type and meaning |
| :--- | :--- |
| `make(signature)` | static; a representation for Cl(p, q, r); `domain_error` if r > 0 or p + q + r > 12 |
| `signature()` const | Signature; (p, q, r) |
| `type()` const | const MatrixAlgebraType&; the algebra type |
| `to_matrices(a)` const | template; return vector of QuaternionMatrix\<S\> for CliffordElement\<S\> a; `domain_error` if a is from a different algebra |
| `from_matrices(matrices)` const | template; return CliffordElement\<S\> for a vector of QuaternionMatrix\<S\>; `domain_error` if the number, size, or ring of matrices does not match the type |
| `to_real_matrices(a)` const | template; return vector of vector of vector of S (a 3D array representing x ↦ A x on the ideal as a real vector space); `domain_error` if a is from a different algebra |

### CliffordEmbedding

| Field | Type |
| :--- | :--- |
| `source` | `Signature`; (p, q, r) of the domain algebra |
| `target` | `Signature`; (p, q, r) of the codomain algebra |
| `images` | `std::vector<CliffordElement<BigRational>>`; images of e_1 .. e_n, where n is the number of generators in source |

| Function | Type and meaning |
| :--- | :--- |
| `even_subalgebra(signature)` | CliffordEmbedding of Cl(p, q−1, r) into Cl(p, q, r) (or Cl(0, p−1, r) into Cl(p, 0, r) if q = 0), where e_i maps to e_i e_m for the last generator e_m; `domain_error` if p = q = 0, or if p + q + r > 12 |
| `nondegenerate_extension(signature)` | CliffordEmbedding of Cl(p, q, r) into Cl(p + r, q + r), where a null generator is (e_a + e_b)/2 for a generator e_a with the square 1 and e_b with −1; `domain_error` if p + q + 2r > 12 |
| `bott_factors(signature)` | pair of CliffordEmbedding for Cl(p, q) and Cl(8, 0) into Cl(p + 8, q); their images commute and together generate the target; `domain_error` if p + q > 4 or r > 0 |
| `embed_element(embedding, a)` | embed CliffordElement\<BigRational\> a from the source algebra to the target; `domain_error` if a is from a different algebra |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A null generator where the function needs p + q = n; more generators than the limits above; an element of another algebra; matrices of another number, size or ring; an index out of range; rows of different lengths |
| `overflow` | A `double` out of range |

## Example

```cpp
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.hypercomplex.signature;
import nimblecas.railway;

using E = CliffordElement<BigRational>;
const Signature quaternions{0, 2, 0};
const auto matrices = zip_results(CliffordRepresentation::make(quaternions), CliffordAlgebra::make(quaternions)).and_then([](const auto& p) {
    return E::vector(std::get<1>(p), {BigRational::from_int(2), BigRational::from_int(3)}).and_then([&](const E& v) {
        return std::get<0>(p).to_matrices(v);
    });
});
// Cl(0, 2) is H with e1 = i and e2 = j: matrices holds one matrix of order 1 with the entry 2i + 3j.
```
