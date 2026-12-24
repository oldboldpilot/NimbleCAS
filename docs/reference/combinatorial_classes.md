# nimblecas.combinatorial_classes

This module counts the objects of each size in a combinatorial class, in `nimblecas::classes`.
A class is built from atoms, the empty object, sums, products, sequences, multisets, powersets,
cycles and named equations. Counts are exact. With `Labels::with`, the atoms of an object of
size n carry the numbers 1 to n, so the objects are counted as labelled. With `Labels::without`,
the atoms are all alike.

## Functions

| Name | Purpose |
| :--- | :--- |
| `Construction::empty` | One object of the size 0. |
| `Construction::atom` | One object of the size 1. |
| `Construction::name` | The class with this name in the equations. |
| `Construction::operator+` | Either one class or the other; objects in both count twice. |
| `Construction::operator*` | An object of each, in this order. |
| `Construction::sequence` | Any number of objects, none included, in a row. |
| `Construction::multiset` | Any number of objects without order; repeats are allowed. |
| `Construction::powerset` | Any number of objects without order, each at most once. |
| `Construction::cycle` | One object or more in a circle, with a direction but no first place. |
| `Construction::sizes` | Only the objects of sizes from `least` to `most`, both included. |
| `Construction::operator==` | Equal when the parts are equal. |
| `Construction::parts` | The parts in postfix order: arguments before what they build. |
| `count_objects` (equations) | The counts of sizes 0 to `largest` of the class named first. |
| `count_objects` (construction) | The same for a construction with no names. |
| `sequence_growth` | The growth of sequences, from the number of each size. |
| `tree_growth` | The growth of plane rooted trees, with a weight for each number of branches. |

## Types

| Name | Purpose |
| :--- | :--- |
| `Construction` | A class built by the functions above. It has no public constructor. |
| `Construction::Kind` | The kinds of part, from `empty` to `sizes`. |
| `Construction::Part` | One part. Fields: `kind`, `name`, `least`, `most`. |
| `Labels` | `Labels::without` or `Labels::with`. |
| `Equation` | A class name and its construction. Fields: `name`, `construction`. |
| `Growth` | A growth rate. Fields: `constant`, `base`, `exponent`. |

## Known sequences

| Construction | Counts | OEIS |
| :--- | :--- | :--- |
| `z.sequence().sizes(1).multiset()` | partitions | A000041 |
| `z.sequence().sizes(1).powerset()` | partitions with different parts | A000009 |
| `(z + z).cycle()` | necklaces of two colours | A000031 |
| `T = z * T.multiset()` | rooted trees | A000081 |
| `T = z * T.powerset()` | rooted trees without symmetry | A004111 |
| `T = empty + z * T * T` | Catalan | A000108 |
| labelled `z.multiset().sizes(1).multiset()` | Bell | A000110 |
| labelled `z.cycle().sizes(2).powerset()` | permutations without a fixed point | A000166 |
| labelled `z.multiset().sizes(1).sequence()` | weak orders | A000670 |
| labelled `T = z * T.multiset()` | Cayley | A000169 |

## Limits

- `count_objects` takes sizes up to 256 (`largest`), and at most 128 parts in all equations.
- Equation names are unique. A name in a construction must have an equation.
- An object that contains itself without an end does not count: `A = A` has none.
- `sizes` with no `most` goes up to the largest `std::size_t`.
- The growth values are asymptotic. Their quotient with the real count goes to 1.

## Errors

Errors are `MathError` values in a `Result`.

| Error | When |
| :--- | :--- |
| `domain_error` | `count_objects`: no equation, or a name in two equations. |
| `domain_error` | `count_objects`: a name with no equation, also in the construction form. |
| `domain_error` | `count_objects`: a class has infinitely many objects of one size. |
| `domain_error` | `count_objects`: a sequence, set or cycle of a class with an object of size 0. |
| `overflow` | `count_objects`: `largest` above 256, or more than 128 parts in all equations. |
| `domain_error` | `sequence_growth`: no counts, or `counts[0]` is not 0. |
| `domain_error` | `sequence_growth`: a count is negative or not finite, or no count is above 0. |
| `domain_error` | `sequence_growth`: the sizes with a count above 0 share a divisor above 1. |
| `domain_error` | `tree_growth`: no weights, or `weights[0]` is not above 0. |
| `domain_error` | `tree_growth`: a negative or non-finite weight, or no weight above 0 at k >= 2. |
| `domain_error` | `tree_growth`: the k with a weight above 0 share a divisor above 1. |
| `overflow` | `sequence_growth`, `tree_growth`: the growth is not a finite positive number. |

## Example

Copied from `tests/combinatorial_classes_tests.cpp`, test `without labels`, with the helper `is` and the two lines that set up `z` and `t`:

```cpp
import nimblecas.bigint;

auto is(const Result<std::vector<BigInt>>& got, std::initializer_list<std::int64_t> want) -> bool {
    return got && std::ranges::equal(*got, want, {}, {}, [](std::int64_t x) { return BigInt::from_i64(x); });
}

const auto z = Construction::atom();
const auto t = Construction::name("T");
const auto partitions = z.sequence().sizes(1).multiset();
c.expect(is(count_objects(partitions, 9), {1, 1, 2, 3, 5, 7, 11, 15, 22, 30}), "A000041, partitions");
```

The sizes 0 to 9 of partitions are 1, 1, 2, 3, 5, 7, 11, 15, 22, 30, which is the test's check.

## See also

- [combinatorial_generation.md](combinatorial_generation.md)
- [bigcombinatorics.md](bigcombinatorics.md)
- [umbral.md](umbral.md)
- [recurrence.md](recurrence.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
