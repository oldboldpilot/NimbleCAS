# nimblecas.abelian_group

Finitely generated abelian groups given by generators and relations, their homomorphisms, and
finitely generated modules over Q[x]. Namespace `nimblecas::abelian`. Everything is exact.

The Smith normal form over Z, with its transforming matrices, is
`topology::smith_normal_form` of [`nimblecas.homology`](homology.md); this module builds on it.
Hermite forms and integer linear systems are in [`nimblecas.diophantine`](diophantine.md).

## Conventions

A group is Z^n modulo the span of its relations; an element is a vector of n integers.
`coordinates` gives one residue for each invariant factor d_1 | d_2 | ..., then the free part.

## Limits

500 generators and 1000 relations for groups; 24 generators and relations, with entries of degree
at most 32, for Q[x]-modules. Above them the answer is `not_implemented`. Coefficients can grow
large in the elimination, so matrices near the limits may be slow. `elementary_divisors` of a module
factors with `bigfactor` (Kronecker's method), which already takes seconds on a quartic with
coefficients near 100.

## API

| Name | Purpose |
| :--- | :--- |
| `AbelianGroup::from_relations`, `from_orders`, `direct_sum` | Construction. |
| `invariant_factors`, `rank`, `elementary_divisors`, `order`, `exponent`, `is_finite`, `is_trivial`, `is_isomorphic_to`, `to_string` | The structure. |
| `coordinates`, `element`, `is_zero`, `equal`, `element_order`, `quotient`, `subgroup` | Elements and subgroups. |
| `Homomorphism` | `make` (checked well defined), `apply`, `preimage`, `kernel_generators`, `kernel`, `image`, `cokernel`, `is_injective`, `is_surjective`, `is_isomorphism`. |
| `PolynomialModule` | `from_relations`, `from_matrix`, `invariant_factors`, `rank`, `dimension`, `annihilator`, `elementary_divisors`, `is_isomorphic_to`. |
| `rational_canonical`, `are_similar` | Rational canonical form and similarity over Q, for `BigMatrix`. |

`frobenius` and `bigfrobenius` compute invariant factors of a matrix; `PolynomialModule` also takes
a general presentation, with free summands.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Wrong lengths; an order below 1; a map that is not well defined; the order or exponent of an infinite group; a matrix that is not square. |
| `not_implemented` | Above the size limits. |
| `not_converged` | An invariant factor that does not factor into proved primes. |

`elementary_divisors` of a module can also pass on `not_implemented` from `bigfactor`.

## Example

```cpp
const auto g = abelian::AbelianGroup::from_relations(3, {{n(2), n(4), n(4)},
                                                         {n(-6), n(6), n(12)},
                                                         {n(10), n(4), n(16)}}).value();
g.to_string();   // "Z/2 + Z/2 + Z/156"
```

(`n` makes a `BigInt`.)

## See also

- [`nimblecas.homology`](homology.md)
- [`nimblecas.bigfrobenius`](bigfrobenius.md)
- [Documentation hub](../Index.md)
