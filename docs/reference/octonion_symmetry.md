# `nimblecas.octonion_symmetry` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/octonion_symmetry/octonion_symmetry.cppm`, `src/octonion_symmetry/octonion_symmetry.cpp`

The Fano plane, the 480 multiplication tables of the octonions, automorphisms of the octonions (the group G2) and the zero divisors of the sedenions that they make. All computations are exact over the rationals. Depends on [`cayley_dickson`](cayley_dickson.md), [`cayley_dickson_laws`](cayley_dickson_laws.md), [`bigmatrix`](bigmatrix.md), [`bigrational`](bigrational.md).

```cpp
import nimblecas.octonion_symmetry;
```

## What is exact

All quantities are exact. Elements of the octonion algebra must have all gamma = -1 (every unit squares to -1); elements of any other Cayley-Dickson algebra cause `domain_error`.

## Conventions

A line is a triple (a, b, c) up to rotation; `lines()` starts each at its least index. It represents the cyclic relations e_a e_b = e_c, e_b e_c = e_a, e_c e_a = e_b, with the opposite sign when the operands are swapped.

The table of `nimblecas.quaternion` and `nimblecas.cayley_dickson`, the default, has seven lines: (1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5).

The Baez table (cyclic with index doubling) has seven lines: (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 7), (5, 6, 1), (6, 7, 2), (7, 1, 3).

## API

### FanoLine

| Member | Type | Meaning |
| :--- | :--- | :--- |
| (array element 0, 1, 2) | `std::size_t` | Indices a, b, c of the line e_a e_b = e_c |

### SignedUnit

| Field | Type | Meaning |
| :--- | :--- | :--- |
| `sign` | `int` | +1 or -1 |
| `index` | `std::size_t` | Basis index 0 to 7 |

### UnitMap

| Member | Type | Meaning |
| :--- | :--- | :--- |
| (array element 0 to 7) | `SignedUnit` | Image of e_i under the linear map |

### OctonionTable

Factory and multiplication.

| Member | Behavior |
| :--- | :--- |
| `OctonionTable()` | Construct the standard table with lines (1,2,3), (1,4,5), (1,7,6), (2,4,6), (2,5,7), (3,4,7), (3,6,5) |
| `cyclic()` | Static: construct the Baez table with lines (1,2,4), (2,3,5), (3,4,6), (4,5,7), (5,6,1), (6,7,2), (7,1,3) |
| `make(lines)` | Static: construct from seven lines; `domain_error` if each pair of 1..7 does not lie on exactly one line or if the algebra is not alternative |
| `lines()` | Return const reference to the array of seven lines in increasing order |
| `product(i, j)` | Return e_i e_j; `domain_error` if i or j exceeds 7 |
| `multiply(x, y)` | Return x y as coefficients on e_0..e_7 for x and y given as coefficient arrays |

### Fano Planes and Tables

| Function | Behavior |
| :--- | :--- |
| `fano_planes()` | Return vector of all 30 ways to place indices 1..7 on the Fano plane, each as seven lines without direction, in increasing order |
| `octonion_tables()` | Return vector of all 480 octonion multiplication tables (16 per plane) with e_0 = 1 and all products of units being units with signs, in increasing order |

### Table Conversions

| Function | Behavior |
| :--- | :--- |
| `table_conversions(from, to)` | Return all unit maps f with f(x y) = f(x) f(y) for x y by `from` and f(x) f(y) by `to`; always 1344 maps (168 collineations times 8 choices of signs when from = to) |
| `table_conversion(from, to)` | Return one such unit map: the one with the fewest minus signs, ties broken by lexicographic order |
| `convert_units(x, map)` | Apply a unit map to coefficients of e_0..e_7; `domain_error` if the map does not define a bijection on units |

### OctonionTriple

| Field | Type | Meaning |
| :--- | :--- | :--- |
| `a` | `CayleyDickson<BigRational>` | First octonion, without e_0 |
| `b` | `CayleyDickson<BigRational>` | Second octonion, without e_0 |
| `c` | `CayleyDickson<BigRational>` | Third octonion, without e_0 |

### Triple Inspection

| Function | Behavior |
| :--- | :--- |
| `is_orthogonal_triple(t)` | Whether a, b, c have no e_0 part and are orthogonal to each other, and c also to the product a b; `domain_error` if one is not an octonion |
| `is_basic_triple(t)` | Return true if the triple is orthogonal and each element has norm squared 1; `domain_error` if one is not an octonion |

### Automorphisms

| Function | Behavior |
| :--- | :--- |
| `automorphism_from_triple(t)` | Return the automorphism sending e_1 -> a, e_2 -> b, e_4 -> c as an 8×8 matrix on columns of coefficients; `domain_error` if t is not a basic triple |
| `triple_of_automorphism(map)` | Return the unique basic triple generating the automorphism; `domain_error` if the matrix is not an automorphism of the octonions |
| `conjugation_automorphism(u)` | Return the automorphism x -> u x u^(-1) as an 8×8 matrix; this is an automorphism exactly when u or u^3 is a number; `domain_error` if not, or if u = 0 |
| `map_element(map, x)` | Apply an automorphism matrix to an octonion; `domain_error` if the size of the matrix is not the dimension of x |

### Cross Product and Forms

| Function | Behavior |
| :--- | :--- |
| `octonion_cross_product(u, v)` | Return the 7-dimensional cross product, the imaginary part of u v without its e_0 component; `domain_error` if u or v has e_0 nonzero |
| `associative_form(a, b, c)` | Return <a, b ×c>, the alternating form of degree 3 preserved by G2; `domain_error` if input does not have e_0 = 0 |

### Zero Divisors of the Sedenions

| Function | Behavior |
| :--- | :--- |
| `zero_product_from_triple(t)` | Construct two sedenions x = (a, b) and y = (c, d) with x y = 0; the triple must be orthogonal, have N(a) = N(b), and no element zero; `domain_error` else |
| `triple_of_zero_product(p)` | Extract the unique octonion triple from zero divisors; `domain_error` if the pair does not have product 0 or either is 0 |

## Counts

| Quantity | Count | Notes |
| :--- | :--- | :--- |
| Fano planes | 30 | Distinct ways to place 1..7 on the plane |
| Octonion tables | 480 | 16 tables per plane, of 128 ways to direct the seven lines |
| Table conversions | 1344 | for any two tables; for from = to a group: 168 collineations, each with 8 choices of signs |
| Collineations of the plane | 168 | Automorphisms that preserve line structure |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A Cayley-Dickson element has gamma ≠ -1; an index exceeds 7; a triple or pair does not satisfy required conditions (orthogonal, basic, equal norms, nonzero); a matrix is not an automorphism; a unit map is not a bijection on units; an octonion has e_0 ≠ 0 when it should not |

## Example

```cpp
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.railway;

using E = CayleyDickson<BigRational>;
const auto product = CayleyDicksonAlgebra::standard(3).and_then([](const CayleyDicksonAlgebra& octonions) {
    return zip_results(E::basis(octonions, 1), E::basis(octonions, 2), E::basis(octonions, 4)).and_then([](const auto& e) {
        return zero_product_from_triple({std::get<0>(e), std::get<1>(e), std::get<2>(e)});
    });
});
// product holds x = e1 + e10 and y = e4 - e15, sedenions with x y = 0.
```
