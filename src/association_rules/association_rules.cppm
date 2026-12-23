// NimbleCAS association rules: which items are often together in many sets of items.
// @author Olumuyiwa Oluwasanmi
//
// A basket is a set of items, which are numbers; an item that is written twice counts once. All results
// are complete and exact, not a sample.

export module nimblecas.association_rules;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas::association {

using Items = std::vector<std::uint64_t>;

struct ItemSet {
    Items items;              // rising
    std::uint64_t count = 0;  // in how many baskets all of them are
    [[nodiscard]] auto operator==(const ItemSet&) const -> bool = default;
};
// All sets of one item or more that are in at least `least` baskets, small sets first and those of one
// size in the order of their items. domain_error for `least` 0; overflow above 2^20 baskets or 2^24
// items in all of them, or if there are more than 2^18 such sets.
[[nodiscard]] auto frequent_sets(std::span<const Items> baskets, std::uint64_t least) -> Result<std::vector<ItemSet>>;
// Of these, the ones that no further item can join without a loss of baskets: the others and their counts
// follow from them. The same errors.
[[nodiscard]] auto closed_sets(std::span<const Items> baskets, std::uint64_t least) -> Result<std::vector<ItemSet>>;
// The ones that are in no other frequent set. The same errors.
[[nodiscard]] auto maximal_sets(std::span<const Items> baskets, std::uint64_t least) -> Result<std::vector<ItemSet>>;

// Baskets with all items of the premise often have those of the conclusion too.
struct Rule {
    Items premise;  // both are not empty and have no item in common
    Items conclusion;
    std::uint64_t count = 0;             // baskets with both
    std::uint64_t premise_count = 0;     // with the premise
    std::uint64_t conclusion_count = 0;  // with the conclusion
    // The part of the baskets with the premise that have the conclusion: count / premise_count.
    // division_by_zero if there is none.
    [[nodiscard]] auto confidence() const -> Result<BigRational>;
    // How many times as frequent the conclusion is with the premise as in all `baskets` baskets: 1 if one
    // has nothing to do with the other. division_by_zero if one of them is in none.
    [[nodiscard]] auto lift(std::uint64_t baskets) const -> Result<BigRational>;
    [[nodiscard]] auto operator==(const Rule&) const -> bool = default;
};
// All rules with both sides together in at least `least` baskets and at least this confidence, in the
// order of these sets and then of the premise. The errors of frequent_sets, and overflow for more than
// 2^18 rules.
[[nodiscard]] auto association_rules(std::span<const Items> baskets, std::uint64_t least, const BigRational& least_confidence) -> Result<std::vector<Rule>>;

}  // namespace nimblecas::association
