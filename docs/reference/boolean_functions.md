# nimblecas.boolean_functions

Boolean functions as truth tables, covers, circuits and decision diagrams; families of sets; bitwise
methods. Namespace `nimblecas::boolean`. Source: Knuth, *The Art of Computer Programming*, volume 4A,
section 7.1.

## Conventions

A point is a number x whose bit i is the value of variable i. An `Operation` of two arguments is the
number whose bit 2a + b is its value for a and b. A `Bdd` or `Family` is a value that owns its nodes
in a canonical numbering, so `==` compares functions; there is no shared node table, and an operation
copies its operands first.

## Truth tables and classes

| Name | Purpose |
| :--- | :--- |
| `TruthTable` | Up to 20 variables: `make`, `parse`, `variable`, `symmetric`, `at`, `set`, `count`. |
| `combine`, `complement`, `dual`, `apply` | Pointwise operations. |
| `algebraic_normal_form` | Coefficients modulo 2; its own inverse. |
| `depends_on`, `is_monotone`, `is_symmetric`, `is_affine`, `is_self_dual`, `is_horn`, `is_krom` | Classes. |
| `threshold_form` | Integer weights and a threshold, or none; exact, by linear programming, up to 8 variables. |
| `least_model` | The least model of Horn clauses, in linear time. |

## Covers and circuits

| Name | Purpose |
| :--- | :--- |
| `prime_implicants`, `covers`, `table_of` | All prime implicants (Quine, McCluskey), up to 12 variables. |
| `minimal_cover` | Fewest cubes, then fewest literals, with optional free points; branch and bound. |
| `Chain`, `evaluate`, `optimum_chain` | Fewest gates with two inputs; exhaustive, up to 6 variables. |

`optimum_chain` is quick for functions of three variables and for up to five gates. The hardest
functions of four variables need seven gates: expect `not_converged` there.

## Diagrams

| Name | Purpose |
| :--- | :--- |
| `Bdd` | `constant`, `variable`, `from_table`, `apply`, `if_then_else`, `negated`, `restricted`, `exists`, `for_all`, `composed`, `evaluate`, `count_solutions`, `probability`, `best_solution`, `to_table`. |
| `Bdd::reordered`, `Bdd::sifted` | Another order of the variables: a given one, or a better one by Rudell's heuristic. |
| `Family` | Zero-suppressed diagram: `united`, `common`, `without`, `joined`, `met`, `divided`, `not_containing`, `not_within`, `minimal`, `maximal`, `hitting_sets`, `count`, `contains`, `sets`. |

Each exchange of two levels rebuilds the diagram, so `sifted` takes time in proportion to n^2 times
the size.

## Words of 64 bits

`magic_mask`, `ruler`, `sideways_sum`, `reversed_bits`, `delta_swap`, `gathered`, `scattered`,
`zipped`, `unzipped`, `transposed_8x8`, `next_same_weight`, `select_one`, `zero_bytes`, `less_bytes`,
and `PermutationNetwork`: any permutation of the bits by 11 delta swaps. They show the methods; for
counting and scanning, the functions of `<bit>` are machine instructions.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Operands with different variables or orders; an index out of range; a wrong number of values or weights; a string that is no table; division by the empty family; no permutation; `next_same_weight` of 0 or without a next number. |
| `overflow` | More than 20 variables in a table, 12 in `prime_implicants`, 2^22 in `least_model`, 1000 in a `Bdd`; more than 2^22 nodes in a `Bdd` or `Family`; more sets than asked for; weights beyond `int64`. |
| `not_implemented` | `threshold_form` above 8 variables, `optimum_chain` above 6. |
| `not_converged` | The budget of `minimal_cover` or `optimum_chain` is spent. |

## Example

```cpp
using namespace nimblecas::boolean;

const auto median = TruthTable::parse("00010111").value();
threshold_form(median);              // weights 1 1 1, threshold 2
prime_implicants(median)->size();    // 3
optimum_chain(median)->steps.size(); // 4
Bdd::from_table(median).size();      // 4 branch nodes

const auto edges = Family::from_sets(3, std::vector<ElementSet>{{0, 1}, {1, 2}, {0, 2}}).value();
edges.hitting_sets();                // the vertex covers {0,1}, {0,2}, {1,2}
```

## See also

- [`nimblecas.sat`](sat.md), [`nimblecas.bitset`](bitset.md)
- [Documentation hub](../Index.md)
