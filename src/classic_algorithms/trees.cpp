// Trees and forests on indices.
// @author Olumuyiwa Oluwasanmi

module nimblecas.classic_algorithms;

import std;
import nimblecas.core;

namespace nimblecas::classic {

namespace {

// Preorder of whatever the links reach; empty if a link leads nowhere or a node is met twice.
auto walk(const BinaryTree& tree) -> std::optional<Indices> {
    const std::size_t n = tree.size();
    if (tree.right.size() != n) {
        return std::nullopt;
    }
    Indices order;
    std::vector<bool> seen(n);
    Indices waiting;
    const auto push = [&](const Link& link) {
        if (link) {
            waiting.push_back(*link);
        }
    };
    push(tree.root);
    while (!waiting.empty()) {
        const Index node = waiting.back();
        waiting.pop_back();
        if (node >= n || seen[node]) {
            return std::nullopt;
        }
        seen[node] = true;
        order.push_back(node);
        push(tree.right[node]);
        push(tree.left[node]);
    }
    return order.size() == n ? std::optional{std::move(order)} : std::nullopt;
}

// Every node once from the roots, parents before children.
auto walk(const Forest& forest) -> std::optional<Indices> {
    const std::size_t n = forest.children.size();
    Indices order;
    std::vector<bool> seen(n);
    const auto add = [&](const Indices& nodes) {
        return std::ranges::all_of(nodes, [&](Index node) {
            if (node >= n || seen[node]) {
                return false;
            }
            seen[node] = true;
            order.push_back(node);
            return true;
        });
    };
    bool good = add(forest.roots);
    for (std::size_t i = 0; good && i < order.size(); ++i) {
        good = add(forest.children[order[i]]);
    }
    return good && order.size() == n ? std::optional{std::move(order)} : std::nullopt;
}

auto or_domain_error(std::optional<Indices> order) -> Result<Indices> {
    return order ? Result<Indices>{*std::move(order)} : make_error<Indices>(MathError::domain_error);
}

}  // namespace

auto is_tree(const BinaryTree& tree) -> bool { return walk(tree).has_value(); }
auto preorder(const BinaryTree& tree) -> Result<Indices> { return or_domain_error(walk(tree)); }

auto inorder(const BinaryTree& tree) -> Result<Indices> {
    return preorder(tree).transform([&](Indices order) {
        order.clear();
        Indices waiting;
        for (Link at = tree.root; at || !waiting.empty();) {
            if (at) {
                waiting.push_back(*at);
                at = tree.left[*at];
            } else {
                order.push_back(waiting.back());
                at = tree.right[waiting.back()];
                waiting.pop_back();
            }
        }
        return order;
    });
}

auto postorder(const BinaryTree& tree) -> Result<Indices> {
    // The reverse of node, right, left; that is preorder of the mirror image.
    return preorder(BinaryTree{.left = tree.right, .right = tree.left, .root = tree.root}).transform([](Indices order) {
        std::ranges::reverse(order);
        return order;
    });
}

auto level_order(const BinaryTree& tree) -> Result<Indices> {
    return preorder(tree).transform([&](Indices order) {
        order.clear();
        if (tree.root) {
            order.push_back(*tree.root);
        }
        for (std::size_t i = 0; i < order.size(); ++i) {
            const Index node = order[i];
            for (const Link& link : {tree.left[node], tree.right[node]}) {
                if (link) {
                    order.push_back(*link);
                }
            }
        }
        return order;
    });
}

auto tree_from_orders(std::span<const Index> pre, std::span<const Index> in) -> Result<BinaryTree> {
    const std::size_t n = pre.size();
    if (in.size() != n || std::ranges::any_of(pre, [&](Index node) { return node >= n; })) {
        return make_error<BinaryTree>(MathError::domain_error);
    }
    BinaryTree tree{.left = std::vector<Link>(n), .right = std::vector<Link>(n), .root = {}};
    Indices open;  // nodes whose turn in inorder has not come
    auto turn = in.begin();
    for (const Index node : pre) {
        Link parent;  // the last node that is finished, if any
        while (!open.empty() && open.back() == *turn) {
            parent = open.back();
            open.pop_back();
            ++turn;
        }
        if (parent) {
            tree.right[*parent] = node;
        } else if (!open.empty()) {
            tree.left[open.back()] = node;
        } else {
            tree.root = node;
        }
        open.push_back(node);
    }
    // For orders of no tree the links are nonsense.
    return inorder(tree).and_then([&](const Indices& order) {
        return std::ranges::equal(order, in) ? Result<BinaryTree>{std::move(tree)} : make_error<BinaryTree>(MathError::domain_error);
    });
}

auto same_shape(const BinaryTree& a, const BinaryTree& b) -> Result<bool> {
    // In level order both walks stay side by side as long as the shapes agree.
    return level_order(a).and_then([&](const Indices& x) {
        return level_order(b).transform([&](const Indices& y) {
            return std::ranges::equal(x, y, [&](Index i, Index j) {
                return a.left[i].has_value() == b.left[j].has_value() && a.right[i].has_value() == b.right[j].has_value();
            });
        });
    });
}

// ---- Threads -----------------------------------------------------------------------------------------

auto ThreadedTree::from(const BinaryTree& tree) -> Result<ThreadedTree> {
    return inorder(tree).transform([&](const Indices& order) {
        ThreadedTree out;
        out.root_ = tree.root;
        out.nodes_.resize(order.size());
        Link before;
        for (const Index node : order) {
            out.nodes_[node].side[0] = tree.left[node] ? Side{.to = tree.left[node], .thread = false} : Side{.to = before};
            if (before && !tree.right[*before]) {
                out.nodes_[*before].side[1].to = node;
            }
            if (tree.right[node]) {
                out.nodes_[node].side[1] = {.to = tree.right[node], .thread = false};
            }
            before = node;
        }
        return out;
    });
}

auto ThreadedTree::step(Index node, std::size_t direction) const -> Result<Link> {
    if (node >= nodes_.size()) {
        return make_error<Link>(MathError::domain_error);
    }
    const Side& side = nodes_[node].side.at(direction);
    Link at = side.to;
    if (!side.thread) {
        for (const std::size_t back = 1 - direction; at && !nodes_[*at].side.at(back).thread;) {
            at = nodes_[*at].side.at(back).to;
        }
    }
    return at;
}
auto ThreadedTree::next(Index node) const -> Result<Link> { return step(node, 1); }
auto ThreadedTree::previous(Index node) const -> Result<Link> { return step(node, 0); }
auto ThreadedTree::first() const -> Link {
    Link at = root_;
    while (at && !nodes_[*at].side[0].thread) {
        at = nodes_[*at].side[0].to;
    }
    return at;
}

auto ThreadedTree::insert(Index node, std::size_t direction) -> Result<Index> {
    const Index fresh = nodes_.size();
    if (fresh == 0) {
        nodes_.emplace_back();
        root_ = fresh;
        return fresh;
    }
    return step(node, direction).transform([&](const Link& neighbour) {
        const std::size_t back = 1 - direction;
        Node added;
        added.side.at(direction) = nodes_[node].side.at(direction);
        added.side.at(back) = {.to = node, .thread = true};
        // The thread that led from the neighbour back to `node` now leads to the new one.
        if (!added.side.at(direction).thread && neighbour) {
            nodes_[*neighbour].side.at(back).to = fresh;
        }
        nodes_[node].side.at(direction) = {.to = fresh, .thread = false};
        nodes_.push_back(added);
        return fresh;
    });
}
auto ThreadedTree::insert_right(Index node) -> Result<Index> { return insert(node, 1); }
auto ThreadedTree::insert_left(Index node) -> Result<Index> { return insert(node, 0); }

auto ThreadedTree::to_tree() const -> BinaryTree {
    const auto links = [&](std::size_t direction) {
        return nodes_ | std::views::transform([=](const Node& node) {
                   const Side& side = node.side.at(direction);
                   return side.thread ? Link{} : side.to;
               }) |
               std::ranges::to<std::vector<Link>>();
    };
    return {.left = links(0), .right = links(1), .root = root_};
}

// ---- Forests -----------------------------------------------------------------------------------------

auto to_binary_tree(const Forest& forest) -> Result<BinaryTree> {
    return or_domain_error(walk(forest)).transform([&](const Indices& order) {
        BinaryTree tree{.left = std::vector<Link>(order.size()), .right = std::vector<Link>(order.size()), .root = {}};
        const auto chain = [&](const Indices& siblings) {  // returns the first one
            for (const auto& [node, next] : siblings | std::views::pairwise) {
                tree.right[node] = next;
            }
            return siblings.empty() ? Link{} : Link{siblings.front()};
        };
        tree.root = chain(forest.roots);
        for (const Index node : order) {
            tree.left[node] = chain(forest.children[node]);
        }
        return tree;
    });
}

auto to_forest(const BinaryTree& tree) -> Result<Forest> {
    return preorder(tree).transform([&](const Indices& order) {
        const auto siblings = [&](Link node) {
            Indices out;
            for (; node; node = tree.right[*node]) {
                out.push_back(*node);
            }
            return out;
        };
        Forest forest{.roots = siblings(tree.root), .children = std::vector<Indices>(order.size())};
        for (const Index node : order) {
            forest.children[node] = siblings(tree.left[node]);
        }
        return forest;
    });
}

auto preorder(const Forest& forest) -> Result<Indices> {
    return to_binary_tree(forest).and_then([](const BinaryTree& tree) { return preorder(tree); });
}
auto postorder(const Forest& forest) -> Result<Indices> {
    return to_binary_tree(forest).and_then([](const BinaryTree& tree) { return inorder(tree); });
}

namespace {

// Numbers for the classes of isomorphic trees: the sorted classes of the children decide.
class Classes {
public:
    // Sorts the children of every node by class, and returns the classes.
    auto of(Forest& forest, const Indices& order) -> Indices {
        Indices classes(order.size());
        for (const Index node : order | std::views::reverse) {
            classes[node] = sorted(forest.children[node], classes);
        }
        return classes;
    }
    auto sorted(Indices& nodes, const Indices& classes) -> Index {
        std::ranges::stable_sort(nodes, {}, [&](Index node) { return classes[node]; });
        const auto key = nodes | std::views::transform([&](Index node) { return classes[node]; }) | std::ranges::to<Indices>();
        return known_.try_emplace(key, known_.size()).first->second;
    }

private:
    std::map<Indices, Index> known_;
};

}  // namespace

auto forest_isomorphism(const Forest& a, const Forest& b) -> Result<std::optional<Indices>> {
    using Answer = std::optional<Indices>;
    return or_domain_error(walk(a)).and_then([&](const Indices& order_a) {
        return or_domain_error(walk(b)).transform([&](const Indices& order_b) -> Answer {
            Forest x = a;
            Forest y = b;
            Classes classes;
            const Indices of_x = classes.of(x, order_a);
            const Indices of_y = classes.of(y, order_b);
            if (classes.sorted(x.roots, of_x) != classes.sorted(y.roots, of_y)) {
                return std::nullopt;
            }
            // Pairs of the same class have children whose classes agree in order.
            Indices map(order_a.size());
            const auto pair_up = [&](const Indices& from, const Indices& to) {
                for (const auto& [i, j] : std::views::zip(from, to)) {
                    map[i] = j;
                }
            };
            pair_up(x.roots, y.roots);
            for (const Index node : order_a) {
                pair_up(x.children[node], y.children[map[node]]);
            }
            return map;
        });
    });
}

namespace {

// Rooted at each of its one or two centres; empty if the edges form no tree.
auto rooted_at_centres(std::size_t n, const Edges& edges) -> std::vector<Forest> {
    if (edges.size() != n - 1 || n == 0 || std::ranges::any_of(edges, [&](const auto& e) { return e.first >= n || e.second >= n || e.first == e.second; })) {
        return {};
    }
    std::vector<Indices> near(n);
    for (const auto& [a, b] : edges) {
        near[a].push_back(b);
        near[b].push_back(a);
    }
    const auto rooted = [&](Index root) {
        Forest forest{.roots = {root}, .children = near};
        Indices open{root};
        for (std::size_t met = 0; !open.empty() && met < n; ++met) {
            const Index node = open.back();
            open.pop_back();
            for (const Index child : forest.children[node]) {
                std::erase(forest.children[child], node);
                open.push_back(child);
            }
        }
        return forest;
    };
    if (!walk(rooted(0))) {
        return {};
    }
    // Take all leaves away until one or two nodes remain.
    Indices degree = near | std::views::transform([](const Indices& x) { return x.size(); }) | std::ranges::to<Indices>();
    Indices leaves = std::views::iota(Index{0}, n) | std::views::filter([&](Index i) { return degree[i] <= 1; }) | std::ranges::to<Indices>();
    for (std::size_t left = n; left > 2;) {
        left -= leaves.size();
        Indices next;
        for (const Index leaf : leaves) {
            for (const Index node : near[leaf]) {
                if (--degree[node] == 1) {
                    next.push_back(node);
                }
            }
        }
        leaves = std::move(next);
    }
    return leaves | std::views::transform(rooted) | std::ranges::to<std::vector<Forest>>();
}

}  // namespace

auto free_tree_isomorphism(std::size_t n, const Edges& a, const Edges& b) -> Result<std::optional<Indices>> {
    const auto x = rooted_at_centres(n, a);
    const auto y = rooted_at_centres(n, b);
    if (x.empty() || y.empty()) {
        return make_error<std::optional<Indices>>(MathError::domain_error);
    }
    Result<std::optional<Indices>> found = std::nullopt;
    for (const Forest& forest : y) {
        found = found.and_then([&](std::optional<Indices> map) {
            return map ? Result<std::optional<Indices>>{std::move(map)} : forest_isomorphism(x.front(), forest);
        });
    }
    return found;
}

}  // namespace nimblecas::classic
