# nimblecas.evolutionary_trees

Trees of evolution: a tree from distances, the fewest changes on a tree, and the distance
between two trees. The functions and types are in `nimblecas::evolution`; numbers are exact.
A tree has no root. Its leaves are nodes 0 to `leaves - 1`, each with one branch.

## Functions

| Name | Purpose |
| :--- | :--- |
| `neighbour_joining` | A tree from a table of distances, by joining the nearest nodes. |
| `leaf_distances` | The sums of the lengths between all pairs of leaves of a tree. |
| `is_tree_metric` | Whether some tree without negative lengths has these distances. |
| `is_ultrametric` | Whether one place is as far from all leaves as the distances say. |
| `fewest_changes` | States for the ancestors with the fewest changes, for given leaf states. |
| `splits` | The leaf sets that a branch cuts off, without leaf 0. |
| `split_distance` | The number of splits that only one of two trees has. |

## Types

| Name | Purpose |
| :--- | :--- |
| `Distances` | A square table of `BigRational`, one row and column for each leaf. |
| `Branch` | A branch between two nodes, with its length. Compares with `==`. |
| `Tree` | The leaves, the nodes and the branches. Compares with `==`. |
| `Ancestors` | The result of `fewest_changes`. Compares with `==`. |

## Fields

| Type and field | Meaning |
| :--- | :--- |
| `Branch::first`, `second`, `length` | Two end nodes, and a length that may be negative. |
| `Tree::leaves`, `nodes` | The number of leaves, and the number of all nodes. |
| `Tree::branches` | The branches, as `std::vector<Branch>`. |
| `Ancestors::changes` | The number of branches whose ends have different states. |
| `Ancestors::states` | The state of each node, leaves included, as `std::uint64_t`. |

## Limits

- `neighbour_joining`, `is_tree_metric`, `is_ultrametric`: at most 128 leaves.
- `leaf_distances`: at most 1024 leaves and 65536 nodes.
- `fewest_changes`: at most 65536 nodes; different states times nodes is at most 2^24.
- `splits`, `split_distance`: at most 4096 nodes.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Distances: empty, not square, not symmetric, or a diagonal number not 0. |
| `overflow` | Distances: more than 128 leaves. |
| `domain_error` | Tree: no leaves, leaves over nodes, a bad branch end, or a wrong branch count. |
| `domain_error` | Tree: the branches do not join all nodes without a circle. |
| `domain_error` | Tree: a leaf without exactly one branch, or another node with under two. |
| `overflow` | `leaf_distances`: more than 1024 leaves, or more than 65536 nodes. |
| `overflow` | `fewest_changes`: more than 65536 nodes, or states times nodes above 2^24. |
| `domain_error` | `fewest_changes`: not one state for each leaf. |
| `overflow` | `splits`, `split_distance`: more than 4096 nodes. |
| `domain_error` | `split_distance`: the trees have different numbers of leaves. |

## Example

```cpp
import std;
import nimblecas.bigrational;
import nimblecas.evolutionary_trees;
using namespace nimblecas;
using namespace nimblecas::evolution;

auto number(std::int64_t x) -> BigRational { return BigRational::from_int(x); }
// Five leaves, the example that the tests use.
auto d = Distances{
    {number(0), number(5), number(9), number(9), number(8)},
    {number(5), number(0), number(10), number(10), number(9)},
    {number(9), number(10), number(0), number(8), number(7)},
    {number(9), number(10), number(8), number(0), number(3)},
    {number(8), number(9), number(7), number(3), number(0)}};

auto tree = neighbour_joining(d).value();  // tree.nodes == 8
auto back = leaf_distances(tree).value() == d;  // true
auto metric = is_tree_metric(d).value();        // true
auto ultra = is_ultrametric(d).value();         // false
```

## See also

- [multivariate.md](multivariate.md)
- [sequence_alignment.md](sequence_alignment.md)
- [graph_realization.md](graph_realization.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
