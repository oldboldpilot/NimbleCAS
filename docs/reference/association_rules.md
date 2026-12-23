# nimblecas.association_rules

Frequent sets, closed sets, maximal sets and association rules of baskets of items.
The functions and types are in `nimblecas::association`. Items are numbers.
Results are complete and exact, not a sample.

## Functions

| Name | Purpose |
| :--- | :--- |
| `frequent_sets` | All sets of one or more items that are in at least `least` baskets. |
| `closed_sets` | The frequent sets that no further item can join without losing baskets. |
| `maximal_sets` | The frequent sets that are in no other frequent set. |
| `association_rules` | Rules with both sides in `least` baskets and at least a confidence. |
| `Rule::confidence` | The part of the baskets with the premise that have the conclusion. |
| `Rule::lift` | How many times as frequent the conclusion is with the premise. |

## Types

| Name | Purpose |
| :--- | :--- |
| `Items` | A basket, or one side of a rule: a `std::vector` of `std::uint64_t`. |
| `ItemSet` | A set of items and its count. Compares with `==`. |
| `Rule` | A premise, a conclusion and their counts. Compares with `==`. |

## ItemSet fields

| Field | Meaning |
| :--- | :--- |
| `items` | The items, rising. |
| `count` | The number of baskets that have all of them. |

## Rule fields

| Field | Meaning |
| :--- | :--- |
| `premise` | The items of the premise, rising. Not empty. |
| `conclusion` | The items of the conclusion. Not empty, none shared with the premise. |
| `count` | The number of baskets that have both sides. |
| `premise_count` | The number of baskets that have the premise. |
| `conclusion_count` | The number of baskets that have the conclusion. |

## Limits

- At most 2^20 baskets, and at most 2^24 items in all, counted with repeats.
- At most 2^18 frequent sets, and at most 2^18 rules.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Any of the four set and rule functions: `least` is 0. |
| `overflow` | The four functions above: more than 2^20 baskets. |
| `overflow` | The four functions above: the baskets hold more than 2^24 items in all. |
| `overflow` | The four functions above: more than 2^18 frequent sets. |
| `overflow` | `association_rules`: more than 2^18 rules. |
| `division_by_zero` | `Rule::confidence`: `premise_count` is 0. |
| `division_by_zero` | `Rule::lift`: `premise_count` or `conclusion_count` is 0. |

## Example

```cpp
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.association_rules;
using namespace nimblecas;
using namespace nimblecas::association;

const std::vector<Items> baskets{{1, 3, 4}, {2, 3, 5}, {5, 1, 2, 3, 2}, {2, 5}};
const auto one = BigRational::make(BigInt::from_i64(1), BigInt::from_i64(1)).value();
auto sure = association_rules(baskets, 2, one).value();  // 5 rules; sure[0] is {1} -> {3}
auto lift = sure[0].lift(4).value();                      // 4/3
```

## See also

- [multivariate.md](multivariate.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
