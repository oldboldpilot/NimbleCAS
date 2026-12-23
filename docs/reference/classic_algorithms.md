# nimblecas.classic_algorithms

**Author:** Olumuyiwa Oluwasanmi

Source: `src/classic_algorithms/classic_algorithms.cppm`, `classic_algorithms.cpp` and `trees.cpp`

Trees on indices, forests, Huffman codes, models of storage allocation, and some classical small
algorithms: the Josephus problem, shuffles, cycle detection, magic and Latin squares. Namespace
`nimblecas::classic`. The methods follow Knuth, *The Art of Computer Programming*, chapters 1 and 2,
section 3.1 and the introduction to chapter 7.

```cpp
import nimblecas.classic_algorithms;
```

## Conventions

- Nodes are the numbers 0 to n-1. `Index` is `std::size_t`, and `Link` is an optional index (nothing means no child).
- No tree function recurses, so deep trees are safe.
- A set of links that does not form one tree with all the nodes is a domain error.
- The storage pools (`FitPool`, `BuddyPool`) hold no storage. They are models for the study of fragmentation.

## Limits

- `magic_square`: order up to 4000.
- `orthogonal_latin_squares`: q up to 128, and q must be a prime power.
- `orthogonal_mate`: order up to 64. The search is quick up to order 7.
- `josephus_order`: up to 2^26 people.
- `perfect_shuffle`, `shuffle_order`, `shuffles_to_place`: up to 2^26 cards (`kMostCards`).
- `josephus_survivor`: n up to 2^62.
- `BuddyPool::make`: order up to 40, that is up to 2^40 words.
- `floyd_cycle`, `brent_cycle`: an evaluation budget (100000000 by default).

## Types

| Name | Meaning |
| :--- | :--- |
| `Index`, `Link`, `Indices` | `std::size_t`; an optional `Index`; a vector of `Index`. |
| `BinaryTree` | `left` and `right` (the optional children of each node), and `root`. `size()` is the number of nodes. |
| `ThreadedTree` | A binary tree whose empty links lead to the neighbours in inorder. |
| `Forest` | `roots` and `children` (the children of each node, in order). |
| `Edges` | A list of pairs of nodes: the edges of a free tree. |
| `PrefixCode` | `words` (for each symbol, its digits below the radix) and `cost` (the sum of weight times word length). |
| `FitPolicy` | `first_fit`, `next_fit`, `best_fit` or `worst_fit`. |
| `Block` | `start` and `size`. |
| `FitPool`, `BuddyPool` | The storage models. |
| `Shuffle` | `out` (the top card stays on top) or `in` (it does not). |
| `Cycle` | `start` (the first index of the cycle), `length` and `evaluations` (of the function). |
| `Square` | A vector of rows of `std::uint64_t`. |

## API

### Binary trees and forests

| Function | Takes and returns |
| :--- | :--- |
| `is_tree(tree)` | Whether the links form one tree with all the nodes. |
| `preorder(tree)`, `inorder(tree)`, `postorder(tree)` | The nodes in the order of the walk: node then left then right; left, node, right; or left, right, node. Domain error for a set of links that is not a tree. |
| `level_order(tree)` | The nodes level by level, from the root. |
| `tree_from_orders(preorder, inorder)` | The only tree with these two walks. Domain error if there is none. |
| `same_shape(a, b)` | Whether a map of the nodes keeps left and right links: the trees differ only in the names of the nodes. |
| `ThreadedTree::from(tree)` | The threaded form of a tree. |
| `size()`, `first()` | The number of nodes; the first node in inorder, or nothing. |
| `next(node)`, `previous(node)` | The neighbour in inorder, or nothing at the ends. Domain error for a node that does not exist. |
| `insert_right(node)`, `insert_left(node)` | Adds a new node, numbered `size()`, as the right or left child of `node`. The old child on that side becomes the child of the new node. In an empty tree the new node is the root, and `node` is not used. Returns the new index. |
| `to_tree()` | The plain `BinaryTree`. |
| `to_binary_tree(forest)` | The natural correspondence: the first child becomes the left link, the next sibling the right. Keeps the preorder, and the postorder of the forest is the inorder of the tree. Domain error if it is not a forest. |
| `to_forest(tree)` | The inverse of `to_binary_tree`. |
| `preorder(forest)`, `postorder(forest)` | The nodes of a forest in preorder or postorder. |
| `forest_isomorphism(a, b)` | A map of the nodes of `a` onto those of `b` that keeps roots and children, as a list indexed by node of `a`; nothing if there is none. |
| `free_tree_isomorphism(n, a, b)` | The same for trees without a root on nodes 0 to n-1, given by their n - 1 edges. Domain error if the edge lists are not trees. |

### Huffman codes

| Function | Takes and returns |
| :--- | :--- |
| `huffman_code(weights, radix)` | A prefix code of least cost for the weights, using the given radix (2 by default). Words of the same length are in the order of their symbols, shorter ones first (canonical). A single symbol gets the empty word. Domain error for no weights or a radix below 2. Overflow if the cost does not fit in 64 bits. |
| `encode(code, symbols)` | The digits of a sequence of symbols. Domain error for a symbol out of range. |
| `decode(code, digits)` | The symbols of a sequence of digits. Domain error if the digits are not a sequence of words of the code. |

A code given to `encode` or `decode` must be free of prefixes and have no empty word, or the call is a domain error.

### Storage models

| Function | Takes and returns |
| :--- | :--- |
| `FitPool(capacity, policy)` | An empty pool of `capacity` words with the given fit policy. |
| `allocate(size)` | The start of a block of `size` words, from the first hole large enough (first fit); the first one after the last allocation, wrapping round (next fit); the smallest that fits (best fit); or the largest (worst fit). Domain error for size 0; overflow if no hole is large enough. |
| `release(start)` | Frees the block that starts there, joining it with any neighbouring hole. Domain error if no block starts there. |
| `holes()`, `in_use()`, `valid()` | The holes in ascending order, none touching; the words in use; whether the pool is consistent. |
| `BuddyPool::make(order)` | A pool of 2^order words. Domain error above order 40. |
| `BuddyPool::allocate(size)` | A `Block` of the smallest power of two that holds `size`, taken from the lowest of the smallest holes that are large enough. |
| `BuddyPool::release(start)` | Frees a block; a free buddy of the same size is joined with it. |
| `BuddyPool::holes()`, `in_use()`, `valid()` | As for `FitPool`. |

### Permutations and shuffles

| Function | Takes and returns |
| :--- | :--- |
| `josephus_order(n, m)` | The order in which each m-th person leaves a circle of `n` people, numbered from 0 (1.3.2). Domain error for m = 0. Overflow above 2^26 people. |
| `josephus_survivor(n, m)` | The last person to leave. Domain error for n = 0 or m = 0. Not converged after 2^26 steps, which needs a large `m`. |
| `perfect_shuffle(cards, kind)` | The permutation of a perfect shuffle: entry i is the old place of the card now at place i. Domain error for an odd number of cards. |
| `shuffle_order(cards, kind)` | The number of shuffles that restore the deck, in time O(cards). Domain error for an odd number of cards, so 5 cards with an in-shuffle is refused. Overflow above `kMostCards`. |
| `shuffles_to_place(cards, place)` | The shuffles that bring the top card to `place` (Elmsley). Domain error unless `place` is below `cards`. |

### Cycle detection

| Function | Takes and returns |
| :--- | :--- |
| `floyd_cycle(x, f, budget)` | The `Cycle` of the sequence x, f(x), f(f(x)), ... in constant space. Two walkers move at speeds 1 and 2. Not converged if `budget` evaluations are not enough. |
| `brent_cycle(x, f, budget)` | The same, with a walker that keeps its value at the last power of two. It mostly needs fewer evaluations. |

### Squares

| Function | Takes and returns |
| :--- | :--- |
| `magic_square(n)` | A square with the numbers 1 to n^2, all rows, columns and both diagonals having the same sum. Siamese method for odd n, complements for multiples of 4, and Conway's method for the rest. Domain error for n = 0 or 2. |
| `is_magic_square(square)` | Whether a square is magic. |
| `is_latin(square)` | Whether each number from 0 to n-1 occurs once in each row and column. |
| `are_orthogonal(a, b)` | Whether every pair of numbers occurs in some cell. Domain error unless both are Latin and of the same size. |
| `orthogonal_latin_squares(q)` | q - 1 Latin squares, each orthogonal to every other, from the field of q elements. Domain error unless q is a prime power. |
| `orthogonal_mate(square, budget)` | A Latin square orthogonal to this one, by disjoint transversals (Parker); nothing if there is none. Not converged after `budget` steps. Domain error if the square is not Latin. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Links that are not one tree or forest; orders that belong to no tree; no weights, or a radix below 2; a code with prefixes or an empty word; digits that are no words; a block of size 0, or one that is not in use; m = 0 in Josephus; an odd deck for a perfect shuffle; a place outside the deck; no magic square for n = 2; a square that is not Latin; q not a prime power. |
| `overflow` | A cost beyond 64 bits; no hole large enough; sizes above the limits. |
| `not_converged` | The budget of a cycle search or of `orthogonal_mate` is used up; more than 2^26 steps in `josephus_survivor`. |

## Example

From the tests in `tests/classic_algorithms_tests.cpp`. The letter weights 45, 13, 12, 16, 9, 5
of the textbook of Cormen et al.

```cpp
using namespace nimblecas::classic;

const auto code = huffman_code(std::vector<std::uint64_t>{45, 13, 12, 16, 9, 5}).value();
code.cost;                        // 224
code.words.front();               // {0}
josephus_survivor(41, 3).value(); // 30
shuffle_order(52, Shuffle::out).value();  // 8
```

## See also

- [`graph`](graph.md): graphs, of which trees are the special case.
- [`combinatorial_generation`](combinatorial_generation.md): trees and words as lists.
- [`search_structures`](search_structures.md): trees for searching.
- [Documentation hub](../Index.md)
