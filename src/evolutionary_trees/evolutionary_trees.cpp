// From distances to a tree, the fewest changes on a tree, and how far two trees are from each other.
// @author Olumuyiwa Oluwasanmi

module nimblecas.evolutionary_trees;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas::evolution {

namespace {

constexpr std::size_t kMostJoined = 128;
constexpr std::size_t kMostLeaves = 1024;
constexpr std::size_t kMostNodes = 65536;
constexpr std::size_t kMostCells = std::size_t{1} << 24;
constexpr std::size_t kMostSplitNodes = 4096;

auto number(std::int64_t n) -> BigRational { return BigRational::from_int(n); }
// The quotient by a positive number.
auto part(const BigRational& x, std::size_t n) -> BigRational { return x.divide(BigRational::from_bigint(BigInt::from_u64(n))).value_or(number(0)); }

struct Visit {
    std::size_t node = 0;
    std::size_t parent = 0;  // of the first node: itself
    BigRational length;      // to the parent
};
// All nodes from node 0 on, each after its parent, for a tree that is one.
auto walk(const Tree& tree, std::size_t most_nodes) -> Result<std::vector<Visit>> {
    using Out = std::vector<Visit>;
    if (tree.nodes > most_nodes) {
        return make_error<Out>(MathError::overflow);
    }
    if (tree.leaves == 0 || tree.leaves > tree.nodes || tree.branches.size() + 1 != tree.nodes) {
        return make_error<Out>(MathError::domain_error);
    }
    std::vector<std::vector<Visit>> beside(tree.nodes);  // the parent is the node itself here
    for (const Branch& b : tree.branches) {
        if (std::max(b.first, b.second) >= tree.nodes) {
            return make_error<Out>(MathError::domain_error);
        }
        beside[b.first].push_back({.node = b.second, .parent = b.first, .length = b.length});
        beside[b.second].push_back({.node = b.first, .parent = b.second, .length = b.length});
    }
    for (std::size_t i = 0; i < tree.nodes; ++i) {
        const std::size_t degree = beside[i].size();
        if (tree.nodes > 1 && (i < tree.leaves ? degree != 1 : degree < 2)) {
            return make_error<Out>(MathError::domain_error);
        }
    }
    std::vector<bool> seen(tree.nodes);
    seen.front() = true;
    Out out{Visit{}};
    for (std::size_t i = 0; i < out.size(); ++i) {
        const std::size_t here = out[i].node;
        for (const Visit& next : beside[here]) {
            if (!seen[next.node]) {
                seen[next.node] = true;
                out.push_back(next);
            }
        }
    }
    return out.size() == tree.nodes ? Result<Out>{std::move(out)} : make_error<Out>(MathError::domain_error);
}
auto check(const Distances& d) -> Result<void> {
    const std::size_t n = d.size();
    if (n > kMostJoined) {
        return make_error<void>(MathError::overflow);
    }
    bool good = n > 0 && std::ranges::all_of(d, [&](const auto& row) { return row.size() == n; });
    for (std::size_t i = 0; i < n && good; ++i) {
        good = d[i][i].sign() == 0;
        for (std::size_t j = 0; j < i && good; ++j) {
            good = d[i][j] == d[j][i];
        }
    }
    return good ? Result<void>{} : make_error<void>(MathError::domain_error);
}
auto join(Distances d) -> Tree {
    Tree out{.leaves = d.size(), .nodes = d.size(), .branches = {}};
    std::vector<std::size_t> open(d.size());  // nodes that still need a branch; d has a row for each
    std::ranges::iota(open, std::size_t{0});
    while (open.size() > 2) {
        const std::size_t others = open.size() - 2;
        std::vector<BigRational> sums;
        for (const auto& row : d) {
            sums.push_back(std::ranges::fold_left(row, number(0), [](const BigRational& a, const BigRational& b) { return a.add(b); }));
        }
        std::size_t a = 0;
        std::size_t b = 1;
        std::optional<BigRational> least;
        const BigRational times = BigRational::from_bigint(BigInt::from_u64(others));
        for (std::size_t i = 0; i < open.size(); ++i) {
            for (std::size_t j = i + 1; j < open.size(); ++j) {
                const BigRational q = times.multiply(d[i][j]).subtract(sums[i]).subtract(sums[j]);
                if (!least || q < *least) {
                    least = q;
                    a = i;
                    b = j;
                }
            }
        }
        const BigRational to_a = part(d[a][b].add(part(sums[a].subtract(sums[b]), others)), 2);
        const std::size_t made = out.nodes++;
        out.branches.push_back({.first = open[a], .second = made, .length = to_a});
        out.branches.push_back({.first = open[b], .second = made, .length = d[a][b].subtract(to_a)});
        // The new node takes the place of a, and the last one that of b.
        const BigRational between = d[a][b];
        for (std::size_t k = 0; k < open.size(); ++k) {
            const BigRational middle = k == a ? number(0) : part(d[a][k].add(d[b][k]).subtract(between), 2);
            d[a][k] = middle;
            d[k][a] = middle;
        }
        open[a] = made;
        open.erase(open.begin() + static_cast<std::ptrdiff_t>(b));
        d.erase(d.begin() + static_cast<std::ptrdiff_t>(b));
        for (auto& row : d) {
            row.erase(row.begin() + static_cast<std::ptrdiff_t>(b));
        }
    }
    if (open.size() == 2) {
        out.branches.push_back({.first = open.front(), .second = open.back(), .length = d.front().back()});
    }
    return out;
}

}  // namespace

// ---- Distances ---------------------------------------------------------------------------------

auto neighbour_joining(const Distances& distances) -> Result<Tree> {
    return check(distances).transform([&] { return join(distances); });
}
auto leaf_distances(const Tree& tree) -> Result<Distances> {
    if (tree.leaves > kMostLeaves) {
        return make_error<Distances>(MathError::overflow);
    }
    return walk(tree, kMostNodes).transform([&](const std::vector<Visit>& order) {
        // From the last node to the first: the leaves below each node, with their distances from it.
        struct Below {
            std::size_t leaf = 0;
            BigRational length;
        };
        Distances out(tree.leaves, std::vector<BigRational>(tree.leaves, number(0)));
        std::vector<std::vector<Below>> below(tree.nodes);
        for (const Visit& v : order | std::views::reverse) {
            if (v.node < tree.leaves) {
                below[v.node].push_back({.leaf = v.node, .length = number(0)});
            }
            if (v.node == 0) {
                // The first node is a leaf with one branch: all others are below it.
                for (const Below& x : below.front()) {
                    out.front()[x.leaf] = x.length;
                    out[x.leaf].front() = x.length;
                }
                break;
            }
            auto& above = below[v.parent];
            std::vector<Below> moved = std::exchange(below[v.node], {});
            for (Below& x : moved) {
                x.length = x.length.add(v.length);
                for (const Below& y : above) {
                    const BigRational sum = x.length.add(y.length);
                    out[x.leaf][y.leaf] = sum;
                    out[y.leaf][x.leaf] = sum;
                }
            }
            above.append_range(moved);
        }
        return out;
    });
}
auto is_tree_metric(const Distances& distances) -> Result<bool> {
    // Joining gives back the tree, if there is one.
    return neighbour_joining(distances).and_then([&](const Tree& tree) {
        const bool positive = std::ranges::none_of(tree.branches, [](const Branch& b) { return b.length.sign() < 0; });
        return leaf_distances(tree).transform([&](const Distances& d) { return positive && d == distances; });
    });
}
auto is_ultrametric(const Distances& distances) -> Result<bool> {
    return check(distances).transform([&] {
        const std::size_t n = distances.size();
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t k = 0; k < n; ++k) {
                    // No side is longer than the longer one of the others; with i = j no length is negative.
                    if (distances[i][j] > std::max(distances[i][k], distances[k][j])) {
                        return false;
                    }
                }
            }
        }
        return true;
    });
}

// ---- Changes -----------------------------------------------------------------------------------

auto fewest_changes(const Tree& tree, std::span<const std::uint64_t> leaf_states) -> Result<Ancestors> {
    if (leaf_states.size() != tree.leaves) {
        return make_error<Ancestors>(MathError::domain_error);
    }
    return walk(tree, kMostNodes).and_then([&](const std::vector<Visit>& order) -> Result<Ancestors> {
        const std::set<std::uint64_t> different(leaf_states.begin(), leaf_states.end());
        const std::vector<std::uint64_t> names(different.begin(), different.end());
        if (names.size() > kMostCells / tree.nodes) {
            return make_error<Ancestors>(MathError::overflow);
        }
        constexpr std::uint64_t kNever = std::uint64_t{1} << 40;
        // The fewest changes below each node, for each of its states.
        std::vector<std::vector<std::uint64_t>> cost(tree.nodes, std::vector<std::uint64_t>(names.size()));
        for (const Visit& v : order | std::views::reverse) {
            auto& own = cost[v.node];
            if (v.node < tree.leaves) {
                for (const auto& [name, c] : std::views::zip(names, own)) {
                    c += name == leaf_states[v.node] ? 0 : kNever;
                }
            }
            if (v.node != 0) {
                const std::uint64_t change = std::ranges::min(own) + 1;
                for (const auto& [c, above] : std::views::zip(own, cost[v.parent])) {
                    above += std::min(c, change);
                }
            }
        }
        Ancestors out{.changes = std::ranges::min(cost.front()), .states = std::vector<std::uint64_t>(tree.nodes)};
        std::vector<std::size_t> chosen(tree.nodes);
        for (const Visit& v : order) {
            const auto& own = cost[v.node];
            const auto best = static_cast<std::size_t>(std::ranges::min_element(own) - own.begin());
            const std::size_t same = chosen[v.parent];
            // A change is only worth it if it saves one below.
            chosen[v.node] = v.node == 0 || own[best] + 1 < own[same] ? best : same;
            const std::size_t state = chosen[v.node];
            out.states[v.node] = names[state];
        }
        return out;
    });
}

// ---- Two trees ---------------------------------------------------------------------------------

auto splits(const Tree& tree) -> Result<std::vector<std::vector<std::size_t>>> {
    using Parts = std::vector<std::vector<std::size_t>>;
    return walk(tree, kMostSplitNodes).transform([&](const std::vector<Visit>& order) {
        std::set<std::vector<std::size_t>> found;
        Parts below(tree.nodes);
        for (const Visit& v : order | std::views::reverse) {
            auto part_below = std::exchange(below[v.node], {});
            if (v.node < tree.leaves) {
                part_below.push_back(v.node);
            }
            std::ranges::sort(part_below);
            // Leaf 0 is the first node, and on the other side.
            below[v.parent].append_range(part_below);
            if (part_below.size() >= 2 && part_below.size() + 2 <= tree.leaves) {
                found.insert(std::move(part_below));
            }
        }
        return Parts(found.begin(), found.end());
    });
}
auto split_distance(const Tree& a, const Tree& b) -> Result<std::size_t> {
    return splits(a).and_then([&](const auto& of_a) {
        return splits(b).and_then([&](const auto& of_b) -> Result<std::size_t> {
            if (a.leaves != b.leaves) {
                return make_error<std::size_t>(MathError::domain_error);
            }
            std::vector<std::vector<std::size_t>> one;
            std::ranges::set_symmetric_difference(of_a, of_b, std::back_inserter(one));
            return one.size();
        });
    });
}

}  // namespace nimblecas::evolution
