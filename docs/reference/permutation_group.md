# nimblecas.permutation_group

Permutations and permutation groups: Schreier-Sims, subgroups and series, conjugacy classes,
character tables, and Polya counting. Namespace `nimblecas::permgroup`. Everything is exact;
`approximate` is the one floating-point function.

## Conventions

Points are 0 to n-1. Products read from left to right: `a.then(b)` applies a first. `word` returns
k + 1 for generator k. A character value is a `Cyclotomic`: the coefficients of 1, z, ...,
z^(phi(e)-1) with z = exp(2 pi i / e) and e the exponent of the group, a unique form.

## Limits

| Limit | Value |
| :--- | :--- |
| Degree of a permutation | 4096 |
| Degree of a group | 128 |
| Order, for functions that list elements | 100000 |
| Conjugacy classes, for character tables | 100 |

Order, membership, orbits, stabilizers, derived and lower central series, solvability, nilpotency
and composition series of solvable groups work at any order. `word`, `elements`, `centralizer`,
`normalizer`, `center`, `conjugacy_classes`, `character_table`, `cycle_index`, the colouring counts,
`sylow_subgroup` (when p divides the order), and `is_simple` and `composition_series` for
non-solvable groups list elements and answer `not_implemented` above the limit. The stabilizer chain
costs up to the fifth power of the degree, so degrees near 128 take noticeably longer.

## API

| Name | Purpose |
| :--- | :--- |
| `Permutation` | `make`, `identity`, `from_cycles`, `then`, `inverse`, `power`, `conjugate_by`, `cycles`, `cycle_type`, `order`, `sign`, `image`, `images`, `degree`, `is_identity`, `to_string`. |
| `Group::make`, `order`, `contains`, `base`, `strong_generators`, `word` | The group and membership. `word` is a shortest word in the generators. |
| `orbit`, `orbits`, `is_transitive`, `stabilizer`, `random_element`, `elements` | The action. |
| `is_subgroup`, `is_normal`, `normal_closure`, `commutator_subgroup`, `derived_subgroup`, `derived_series`, `lower_central_series`, `is_abelian`, `is_solvable`, `is_nilpotent`, `is_simple` | Structure. |
| `composition_series`, `composition_factors`, `sylow_subgroup`, `centralizer`, `normalizer`, `center`, `conjugacy_classes` | Subgroups. A composition factor that is not abelian is reported by its order only; it is not named. |
| `character_table` | Burnside-Dixon over a prime field, lifted to exact cyclotomic values. |
| `cycle_index`, `count_colourings`, `count_colourings_with_content` | Polya counting of colourings of the points up to the group. |
| `symmetric_group`, `alternating_group`, `cyclic_group`, `dihedral_group`, `quaternion_group`, `mathieu_group`, `direct_product` | Named groups. `dihedral_group(n)` has order 2n. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Not a bijection; degrees that differ; a point or element outside; p not prime; a content that does not add up to the degree. |
| `overflow` | A size above the limits of degree, colours (1000000) or content states. |
| `not_implemented` | The group is too large for a function that lists elements, or has too many classes. |

## Example

```cpp
const auto m11 = permgroup::mathieu_group(11).value();
m11.order();                 // 7920
m11.is_simple();             // true
m11.character_table();       // degrees 1 10 10 10 11 16 16 44 45 55

permgroup::cyclic_group(6).value().count_colourings(2);    // 14 necklaces
permgroup::dihedral_group(6).value().count_colourings(2);  // 13 bracelets
```

## See also

- [`nimblecas.finite_field`](finite_field.md)
- [Documentation hub](../Index.md)
