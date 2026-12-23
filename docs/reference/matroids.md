# nimblecas.matroids

Matroids in `nimblecas::matroids`: independence in vectors, graphs and other kinds,
and the greedy algorithm. Elements are `0` to `n-1`; results are ascending lists.

### The class Matroid

| Name | Purpose |
| :--- | :--- |
| `Matroid::from_rank` | A matroid from `n` and a rank function. |
| `size`, `rank` | The number of elements; the rank of the whole matroid. |
| `rank_of`, `is_independent` | The rank of a set; whether it is independent. |
| `closure`, `basis_of` | Elements that do not raise the rank; the first basis inside the set. |
| `fundamental_circuit` | The only circuit in an independent set plus one element. |
| `dual`, `minor` | The dual; a minor, with some elements deleted and others contracted. |

### Kinds of matroids

| Name | Purpose |
| :--- | :--- |
| `uniform_matroid` | Independent: at most `r` elements. |
| `graphic_matroid` | Elements are edges; independent: no circuit. |
| `linear_matroid` | Elements are vectors over a finite field; independent: linearly. |
| `transversal_matroid` | Independent: each element can get its own set it is in. |
| `partition_matroid` | At most `limits[i]` elements of block `i`. |
| `matroid_from_bases` | A matroid from its list of bases, if the list is valid. |
| `direct_sum` | Two matroids side by side; the second follows the first. |

### Everything of a small matroid

| Name | Purpose |
| :--- | :--- |
| `is_matroid` | Whether a rank function obeys the matroid axioms. |
| `bases` | All bases, in lexicographic order. |
| `circuits` | All circuits, the least dependent sets. |
| `flats` | All closed sets. |
| `tutte_polynomial` | The coefficients of the Tutte polynomial, as `BigInt`. |

### Algorithms

| Name | Purpose |
| :--- | :--- |
| `connected_components` | The parts that no circuit connects, each as a list. |
| `heaviest_basis` | A basis of greatest weight, by the greedy rule. |
| `matroid_intersection` | A largest set independent in two matroids, with a witness. |
| `matroid_partition` | Disjoint sets, each independent in its matroid, as large as possible. |

### Types

| Name | Purpose |
| :--- | :--- |
| `Matroid` | A matroid: its size, its rank and its rank function. |
| `Elements` | `std::vector<std::size_t>`: a set of elements. |
| `CommonIndependentSet` | `set` is the common independent set; `witness` proves it is largest. |

## Limits

- At most 1024 elements; 20 for `is_matroid`, `bases`, `circuits`, `flats`, `tutte_polynomial`.
- `matroid_intersection`: at most 512 elements. `matroid_partition`: elements x matroids <= 512.
- `graphic_matroid`: at most 2^20 vertices; `transversal_matroid`: at most 1024 sets.

## Errors

| Error | When |
| :--- | :--- |
| `overflow` | A matroid of more than 1024 elements, from `from_rank` or a kind. |
| `domain_error` | `from_rank`: no rank function, or the rank of all elements above `n`. |
| `domain_error` | `rank_of`, `is_independent`, `closure`, `basis_of`: a repeat or a bad element. |
| `domain_error` | `fundamental_circuit`: the set is dependent, repeated, or has the element. |
| `domain_error` | `minor`: the lists share an element, or one is not below `n`. |
| `domain_error` | `uniform_matroid`: `r > n`. |
| `overflow` | `graphic_matroid`: more than 2^20 vertices. |
| `domain_error` | `graphic_matroid`: a vertex not below `vertices`. |
| `domain_error` | `linear_matroid`: vectors of different lengths, or a bad number. |
| `overflow` | `transversal_matroid`: more than 1024 elements or sets. |
| `domain_error` | `transversal_matroid`: an element not below `n`. |
| `domain_error` | `partition_matroid`: a bad or doubled element, or a wrong `limits` count. |
| `overflow` | `matroid_from_bases`: more than 2000 bases. |
| `domain_error` | `matroid_from_bases`: no bases, unequal sizes, a bad element, or no exchange. |
| `overflow` | `is_matroid`, `bases`, `circuits`, `flats`, `tutte_polynomial`: over 20 elements. |
| `domain_error` | `tutte_polynomial`: the rank function is not a rank function. |
| `domain_error` | `heaviest_basis`: a weight is missing for an element, or a weight is NaN. |
| `domain_error` | `matroid_intersection`: the matroids have different numbers of elements. |
| `overflow` | `matroid_intersection`: more than 512 elements. |
| `domain_error` | `matroid_partition`: no matroids, or matroids of different sizes. |
| `overflow` | `matroid_partition`: elements times matroids above 512. |

## Example

From `tests/matroids_tests.cpp`, in the `other kinds` test:

```cpp
t.expect(uniform_matroid(2, 4)->rank_of(Elements{3, 0, 1}) == 2U && !uniform_matroid(3, 2) && bases(uniform_matroid(2, 4).value())->size() == 6, "uniform");
```

The rank of {3, 0, 1} in the uniform matroid of rank 2 on 4 elements is 2, and the matroid has 6 bases.

## See also

- [table_field.md](table_field.md)
- [posets.md](posets.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
