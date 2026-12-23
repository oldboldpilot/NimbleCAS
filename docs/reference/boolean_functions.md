# nimblecas.boolean_functions

**Author:** Olumuyiwa Oluwasanmi

Source: `src/boolean_functions/boolean_functions.cppm`, `bits.cpp`, `boolean_functions.cpp` and `diagrams.cpp`

Boolean functions as truth tables, covers, circuits and decision diagrams; families of sets; and
bitwise methods on 64-bit words. Namespace `nimblecas::boolean`. The methods follow Knuth, *The Art
of Computer Programming*, volume 4A, section 7.1.

```cpp
import nimblecas.boolean_functions;
```

## Conventions

- A point is a number x whose bit i is the value of variable i.
- An `Operation` of two arguments is a number of four bits. Its bit 2a + b is its value for arguments a and b. `apply(op, a, b)` gives that value.
- A `Bdd` or `Family` is a value that owns its nodes in a canonical numbering, so `==` compares functions. There is no shared node table: an operation copies its operands first.

## Limits

| Object | Limit |
| :--- | :--- |
| `TruthTable` | 20 variables (`kMostVariables`) |
| `prime_implicants` | 12 variables |
| `threshold_form` | 8 variables |
| `optimum_chain` | 6 variables |
| `least_model` | 2^22 variables |
| `Bdd` | 1000 variables (`kMostVariables`); 2^22 nodes (`kMostNodes`) |
| `Family` | 1000 elements; 2^22 nodes |
| `Bdd::to_table` | 20 variables |

## Types

| Name | Meaning |
| :--- | :--- |
| `Operation` | The 16 operations of two arguments. The named ones: `never`, `nor`, `less`, `greater`, `exclusive_or`, `nand`, `both`, `equal`, `implies`, `either`, `always`. |
| `TruthTable` | A function of n variables: its value at each of the 2^n points. |
| `Threshold` | Integer `weights` and a `threshold`. |
| `HornClause` | `body`: the variables that, if all true, force `head`. Without a `head`, the body must not be all true. |
| `Cube` | `care` (the variables that matter, as bits) and `value` (their values). It covers the points x with x AND `care` = `value`. |
| `Chain` | A circuit of two-input gates. Lines 0 to n-1 are the variables; line n + i is step i. Holds `variables`, `steps` (each an `op`, `first` and `second` lines), an `output` line (nothing means false) and `negated`. |
| `DiagramNode` | `variable`, `low` and `high` (the children). Nodes 0 and 1 are the constants. |
| `Bdd` | A reduced ordered binary decision diagram. Its `order()` lists the variables from the top; `nodes()` and `root()` give its structure. |
| `ElementSet` | A vector of element numbers, ascending. |
| `Family` | A family of subsets of 0 to n-1, as a zero-suppressed diagram: a node whose high child is 0 is left out. |

## API

### Truth tables

| Function | Takes and returns |
| :--- | :--- |
| `TruthTable::make(variables)` | The function that is false everywhere. Overflow above 20 variables. |
| `TruthTable::parse(bits)` | The function whose value at each point from 0 is the character `0` or `1`. Domain error for other characters, or a length that is not a power of two. |
| `TruthTable::variable(variables, i)` | The function that is the value of variable i. Domain error unless i < variables. |
| `TruthTable::symmetric(variables, values)` | The function that is true where the number of true variables is one of `values` (7.1.1). |
| `variables()`, `points()` | The number of variables; the number of points, 2^variables. |
| `at(point)` | The value at a point. False for a point that is not less than `points()`. |
| `set(point, value)` | Sets the value at a point. Returns whether there is such a point; if not, nothing changes. |
| `count()` | The number of points where the function is true. |
| `to_string()` | The values as `0` and `1` characters, from point 0. |
| `combine(op, f, g)` | The pointwise `op` of two functions. Domain error when the numbers of variables differ. |
| `complement(f)` | The negation. |
| `dual(f)` | The function that is `f` of the complemented point, complemented. |
| `algebraic_normal_form(f)` | The coefficients, modulo 2, of the polynomial with the values of `f`, as a table. Its own inverse. Entry m is the coefficient of the product of the variables in m. |
| `depends_on(f, variable)` | Whether the value changes with that variable for some point. |
| `is_monotone(f)` | Whether more true variables never make the value false. |
| `is_symmetric(f)` | Whether the value depends only on the number of true variables. |
| `is_affine(f)` | Whether the function is an exclusive or of variables, possibly with 1. |
| `is_self_dual(f)` | Whether `f` equals the dual of `f`. |
| `is_horn(f)` | Whether the true points are closed under AND, so some Horn clauses have these values. |
| `is_krom(f)` | Whether the true points are closed under the median, so some clauses of two literals have these values. |
| `threshold_form(f)` | `Result<optional<Threshold>>`: integer weights and a threshold such that f is true exactly when the weights of its true variables sum to at least the threshold. Empty if there are none. Exact, by linear programming. |
| `least_model(variables, clauses)` | The model with the fewest true variables, contained in every other model of the Horn clauses; empty if there is none. Linear time (7.1.1, Algorithm C). |

### Covers and prime implicants

| Function | Takes and returns |
| :--- | :--- |
| `covers(cube, point)` | Whether the cube contains the point. |
| `table_of(variables, cubes)` | The function that is true on the cubes. Domain error for a cube with other variables, or a value outside its care set. |
| `prime_implicants(f)` | All cubes inside `f` that lie in no greater cube inside `f`, sorted (Quine and McCluskey). Looks at all 3^n cubes. |
| `minimal_cover(f, free, budget)` | A cover of `f` by the fewest cubes, and among those the fewest literals. Points where `free` is true may be covered or not. Branch and bound; not converged after `budget` nodes (default 1000000). |
| `minimal_cover(f, budget)` | The same, with no free points. |

### Circuits

| Function | Takes and returns |
| :--- | :--- |
| `evaluate(chain)` | The function the chain computes. Domain error if a step uses a line that is not ready. |
| `optimum_chain(f, budget)` | A chain with the fewest steps that computes `f` (7.1.2). Exhaustive search: quick for three variables or up to five steps. Not converged after `budget` partial chains (default 20000000). |

### Binary decision diagrams

| Function | Takes and returns |
| :--- | :--- |
| `Bdd::constant(variables, value)` | The diagram of the constant. |
| `Bdd::variable(variables, i)` | The diagram of variable i. Domain error for an i out of range. |
| `Bdd::from_table(f)` | The diagram of a truth table, in the natural order. |
| `order()`, `nodes()`, `root()`, `variables()` | The variable order from the top; the nodes; the root node; the number of variables. |
| `size()` | The number of branch nodes (all nodes but the two constants). |
| `Bdd::apply(op, f, g)` | The diagram of the pointwise `op` of two diagrams. Domain error unless both have the same variables in the same order. |
| `Bdd::if_then_else(f, g, h)` | The diagram of "if f then g else h". |
| `negated()` | The diagram of the negation. |
| `restricted(variable, value)` | The diagram with a variable fixed to a value. Domain error for a variable out of range. |
| `exists(variables)` | The diagram with those variables eliminated by "or". Domain error for a variable out of range. |
| `for_all(variables)` | The same, eliminated by "and". |
| `composed(variable, g)` | The diagram with a variable replaced by the diagram `g`. |
| `evaluate(point)` | The value at a point, given one boolean per variable. Domain error unless there is a value for each variable. |
| `count_solutions()` | The number of points that are true, as `BigInt`. |
| `probability(p)` | The probability that the function is true when variable i is true with probability `p[i]`, independently. |
| `best_solution(weights)` | A solution with the greatest sum of the weights of its true variables; empty if there is none. Domain error for a wrong number of weights; overflow if a sum does not fit. |
| `to_table()` | The truth table. Overflow above 20 variables. |
| `reordered(order)` | The same function in another variable order, by exchanges of neighbours. Domain error unless `order` is a permutation of the variables. |
| `sifted()` | The same function in an order found by Rudell's heuristic: each variable in turn moves to its best place. Never larger than before. |

### Families of sets

| Function | Takes and returns |
| :--- | :--- |
| `Family::none(elements)` | The family with no set at all. |
| `Family::all_subsets(elements)` | The family of every subset of the elements. |
| `Family::from_sets(elements, sets)` | The family of the given sets. Domain error for an element out of range. Order and repetition do not matter. |
| `elements()`, `nodes()`, `root()`, `size()` | The number of elements; the diagram's nodes, root and branch count. |
| `count()` | The number of sets, as `BigInt`. |
| `contains(set)` | Whether the family holds the set. |
| `sets(most)` | All sets, in lexicographic order. Overflow if there are more than `most` (default 1000000). |
| `united(other)` | The sets in either family. |
| `common(other)` | The sets in both families. |
| `without(other)` | The sets of this family not in the other. |
| `joined(other)` | All unions a OR b, with a from this family and b from the other. |
| `met(other)` | All intersections a AND b. |
| `divided(other)` | The sets a, disjoint from every b of the other family, such that a OR b is in this family for every b. Domain error if the other family is empty. |
| `not_containing(other)` | The sets of this family that contain no set of the other family. |
| `not_within(other)` | The sets of this family that are contained in no set of the other family. |
| `minimal()` | The sets that contain no other set of the family. |
| `maximal()` | The sets that are contained in no other set of the family. |
| `hitting_sets()` | The minimal sets that meet every set of the family. |

Operations between two families need the same number of elements; otherwise a domain error.

### Words of 64 bits

| Function | Takes and returns |
| :--- | :--- |
| `magic_mask(k)` | Mask k, with the bits whose position has a 0 in place k of the binary number. All ones for k > 5. |
| `ruler(x)` | The number of times 2 divides x. 64 for 0. |
| `sideways_sum(x)` | The number of one bits in x, by adding in parallel. |
| `reversed_bits(x)` | The bits of x in reverse order. |
| `delta_swap(x, mask, shift)` | Exchanges bit i and bit i + shift for every i in `mask`. The mask must not overlap its shift. A shift outside 0 to 63 changes nothing. |
| `gathered(x, mask)` | The bits of x at the ones of `mask`, moved together at the low end. |
| `scattered(x, mask)` | The inverse of `gathered`: the low bits of x placed at the ones of `mask`. |
| `zipped(x)` | Bit i of the low half goes to position 2i; bit i of the high half goes to 2i + 1. |
| `unzipped(x)` | The inverse of `zipped`. |
| `transposed_8x8(x)` | Bit 8i + j moves to 8j + i. |
| `next_same_weight(x)` | The next greater number with as many one bits (Gosper). Domain error for 0, or if the next number does not fit. |
| `select_one(x, r)` | The position of the one bit with r ones below it. Empty if there is none. |
| `zero_bytes(x)` | A byte-wise mask: 0x80 in each byte that is zero, and 0 in the others. |
| `less_bytes(x, y)` | A byte-wise mask: 0x80 in each byte where x is less than y as unsigned bytes, and 0 in the others. |
| `PermutationNetwork::make(source)` | The network for a permutation: bit i of the result is bit `source[i]` of the argument. Domain error unless `source` is a permutation of 0 to 63. |
| `permuted(x)`, `inverse(x)` | Applies the permutation, or its inverse, to a word. The network uses 11 delta swaps with shifts 32, 16, ..., 2, 1, 2, ..., 32. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Operands with different variables or orders; an index out of range; a wrong number of values or weights; a string that is no table; an empty family as divisor; a list that is not a permutation; `next_same_weight` of 0, or with no next number that fits. |
| `overflow` | More than 20 variables in a table; 12 in `prime_implicants`; 2^22 in `least_model`; 1000 in a `Bdd` or `Family`; more than 2^22 nodes; more sets than asked for; weights beyond 64 bits. |
| `not_implemented` | `threshold_form` above 8 variables; `optimum_chain` above 6 variables. |
| `not_converged` | The budget of `minimal_cover` or `optimum_chain` is spent. |

## Example

From the tests in `tests/boolean_functions_tests.cpp`. The median (majority) function of three
variables has the table `00010111`.

```cpp
using namespace nimblecas::boolean;

const auto median = TruthTable::parse("00010111").value();
threshold_form(median).value();                 // weights 1 1 1, threshold 2
optimum_chain(median)->steps.size();            // 4
Bdd::from_table(median).size();                 // 4 branch nodes
algebraic_normal_form(median).to_string();      // "00010110": xy + xz + yz

const auto edges = Family::from_sets(3, std::vector<ElementSet>{{0, 1}, {1, 2}, {0, 2}}).value();
edges.hitting_sets() == edges;                  // true: the vertex covers of a triangle
```

## See also

- [`sat`](sat.md): satisfiability, which uses the same kinds of clauses.
- [`bitset`](bitset.md): sets of small numbers.
- [`combinatorial_generation`](combinatorial_generation.md): the objects these functions count.
- [Documentation hub](../Index.md)
