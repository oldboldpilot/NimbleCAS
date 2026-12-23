// NimbleCAS evolutionary trees: from distances to a tree, the fewest changes on a tree, and how far two
// trees are from each other.
// @author Olumuyiwa Oluwasanmi
//
// A tree has no root here. Its leaves are the nodes 0 to leaves - 1, each with one branch, and all other
// nodes are ancestors. All numbers are exact. Clusters by mean distances (UPGMA) are in multivariate.

export module nimblecas.evolutionary_trees;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas::evolution {

using Distances = std::vector<std::vector<BigRational>>;

struct Branch {
    std::size_t first = 0;
    std::size_t second = 0;
    BigRational length;
    [[nodiscard]] auto operator==(const Branch&) const -> bool = default;
};
struct Tree {
    std::size_t leaves = 0;
    std::size_t nodes = 0;
    std::vector<Branch> branches;
    [[nodiscard]] auto operator==(const Tree&) const -> bool = default;
};
// All functions with a tree give domain_error if its branches do not join all nodes without a circle, if
// it has no leaf, a leaf that has not exactly one branch (none in a tree of one node), or another node
// with only one.

// ---- Distances ---------------------------------------------------------------------------------

// The tree that joins two nodes again and again, those that are nearest to each other against their
// distances from all others, the first such pair (Saitou and Nei). If the distances are those of a tree,
// it is that tree; if not, some lengths may be negative. The new nodes have two branches to what they join
// and one more. domain_error for an empty table, one that is not square or not symmetric, or a number
// other than 0 in the diagonal; overflow above 128 leaves.
[[nodiscard]] auto neighbour_joining(const Distances& distances) -> Result<Tree>;
// The sums of the lengths between all leaves. overflow above 1024 leaves or 65536 nodes.
[[nodiscard]] auto leaf_distances(const Tree& tree) -> Result<Distances>;
// Whether some tree without negative lengths has these distances. The errors of neighbour_joining.
[[nodiscard]] auto is_tree_metric(const Distances& distances) -> Result<bool>;
// Whether it has a place that is as far from all leaves: of the three distances between any three leaves
// the two largest are the same, and none is negative. The errors of neighbour_joining.
[[nodiscard]] auto is_ultrametric(const Distances& distances) -> Result<bool>;

// ---- Changes -----------------------------------------------------------------------------------

struct Ancestors {
    std::uint64_t changes = 0;          // branches with different states at their ends
    std::vector<std::uint64_t> states;  // of all nodes
    [[nodiscard]] auto operator==(const Ancestors&) const -> bool = default;
};
// States for the ancestors with the fewest changes, for given states of the leaves (the problem of Fitch,
// for nodes of any degree). domain_error if there is not one state for each leaf; overflow above 65536
// nodes, or if nodes times different states is above 2^24.
[[nodiscard]] auto fewest_changes(const Tree& tree, std::span<const std::uint64_t> leaf_states) -> Result<Ancestors>;

// ---- Two trees ---------------------------------------------------------------------------------

// The parts of the leaves without leaf 0 that a branch cuts off, if both sides have two leaves or more:
// rising numbers, each part once, in order. overflow above 4096 nodes.
[[nodiscard]] auto splits(const Tree& tree) -> Result<std::vector<std::vector<std::size_t>>>;
// The number of splits that only one of both trees has (Robinson and Foulds). domain_error for different
// numbers of leaves, and the errors of `splits`.
[[nodiscard]] auto split_distance(const Tree& a, const Tree& b) -> Result<std::size_t>;

}  // namespace nimblecas::evolution
