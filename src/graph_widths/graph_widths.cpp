// NimbleCAS widths of graphs: orders of removal, heuristics, lower bounds and exact search.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_widths;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bitset;
import nimblecas.graph;

namespace nimblecas::graph_widths {
namespace {

constexpr std::size_t kMaxVertices = 2048;
constexpr std::size_t kSearched = 64;  // vertices of the exact search: a set is one word

using Order = std::vector<Vertex>;
using Rows = std::vector<Bitset>;  // the neighbours of each vertex

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto fits(const Graph& g) -> Result<void> {
    return require(!g.is_directed()).and_then([&] { return require(g.vertex_count() <= kMaxVertices, MathError::not_implemented); });
}
auto rows_of(const Graph& g) -> Rows {
    Rows at(g.vertex_count(), Bitset(g.vertex_count()));
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            at[e.from].set(e.to);
            at[e.to].set(e.from);
        }
    }
    return at;
}

// ---- Removing vertices ---------------------------------------------------------------------------------

// v goes, and its neighbours are joined.
auto remove(Rows& at, Vertex v) -> void {
    const auto around = at[v].set_bits();
    for (const Vertex w : around) {
        at[w].or_inplace(at[v]);
        at[w].reset(w);
        at[w].reset(v);
    }
    at[v].clear();
}

// How many edges removing v would add, twice.
auto missing(const Rows& at, Vertex v) -> std::size_t {
    std::size_t count = 0;
    for (const Vertex w : at[v].set_bits()) {
        Bitset others = at[v];
        others.andnot_inplace(at[w]);
        count += others.count() - 1;  // w itself
    }
    return count;
}

// Always the vertex with the fewest neighbours, or for which the fewest edges are added.
struct Heuristic {
    Order order;
    std::size_t width{};
};
auto greedy(Rows at, const Order& vertices, bool by_edges) -> Heuristic {
    Heuristic h;
    std::vector<Vertex> left = vertices;
    while (!left.empty()) {
        const auto cost = [&](Vertex v) { return std::pair{by_edges ? missing(at, v) : 0, at[v].count()}; };
        const auto best = std::ranges::min_element(left, {}, cost);
        const Vertex v = *best;
        left.erase(best);
        h.width = std::max(h.width, at[v].count());
        h.order.push_back(v);
        remove(at, v);
    }
    return h;
}

// The least degree of a minor is a lower bound: contract an edge at a vertex of least degree, to the neighbour with the
// fewest neighbours in common, and go on (Bodlaender, Koster and Wolle).
auto contraction_bound(Rows at, const Order& vertices) -> std::size_t {
    std::size_t bound = 0;
    std::vector<Vertex> left = vertices;
    while (!left.empty()) {
        const auto least = std::ranges::min_element(left, {}, [&](Vertex v) { return at[v].count(); });
        const Vertex v = *least;
        left.erase(least);
        bound = std::max(bound, at[v].count());
        const auto around = at[v].set_bits();
        if (!around.empty()) {
            const Vertex w = *std::ranges::min_element(around, {}, [&](Vertex u) {
                Bitset common = at[u];
                common.and_inplace(at[v]);
                return common.count();
            });
            for (const Vertex u : around) {
                at[u].reset(v);
                if (u != w) {
                    at[u].set(w);
                    at[w].set(u);
                }
            }
            at[v].clear();
        }
    }
    return bound;
}

// ---- Exact search on words --------------------------------------------------------------------------------

using Word = std::uint64_t;
auto bit(std::size_t i) -> Word { return Word{1} << i; }
auto size(Word w) -> std::size_t { return static_cast<std::size_t>(std::popcount(w)); }
template <class F>
auto each_bit(Word w, F use) -> void {
    for (; w != 0; w &= w - 1) {
        use(static_cast<std::size_t>(std::countr_zero(w)));
    }
}

using Words = std::vector<Word>;
auto remove(Words& at, std::size_t v) -> void {
    each_bit(at[v], [&](std::size_t w) { at[w] = (at[w] | at[v]) & ~(bit(w) | bit(v)); });
    at[v] = 0;
}
// A vertex of at most k neighbours that are all joined, but for one of them: it can go first without harm if
// the width is to be at most k (Bodlaender, Koster and van den Eijkhof).
auto harmless(const Words& at, Word rest, std::size_t k) -> std::optional<std::size_t> {
    std::optional<std::size_t> found;
    each_bit(rest, [&](std::size_t v) {
        if (found || size(at[v]) > k) {
            return;
        }
        // The neighbours that miss some other: without one of them all must be joined.
        Word missing_some = 0;
        each_bit(at[v], [&](std::size_t w) { missing_some |= (at[v] & ~at[w] & ~bit(w)) != 0 ? bit(w) : 0; });
        bool fine = missing_some == 0;
        each_bit(missing_some, [&](std::size_t out) {
            bool rest_joined = true;
            each_bit(at[v] & ~bit(out), [&](std::size_t w) { rest_joined = rest_joined && (at[v] & ~at[w] & ~bit(w) & ~bit(out)) == 0; });
            fine = fine || rest_joined;
        });
        if (fine) {
            found = v;
        }
    });
    return found;
}

// What a search says: an order, none, or that the budget is spent.
struct Verdict {
    std::optional<std::vector<std::size_t>> order;
    bool spent{};
};

auto order_of_width(const Words& start, std::size_t k, std::uint64_t budget) -> Verdict {
    struct Node {
        Words at;
        Word rest;
        std::vector<std::size_t> order;
    };
    const Word all = start.size() == kSearched ? ~Word{0} : bit(start.size()) - 1;
    std::vector<Node> stack;
    stack.push_back({.at = start, .rest = all, .order = {}});
    std::unordered_set<Word> seen;
    while (!stack.empty()) {
        Node node = std::move(stack.back());
        stack.pop_back();
        const auto take = [](Node& n, std::size_t v) {
            remove(n.at, v);
            n.rest &= ~bit(v);
            n.order.push_back(v);
        };
        while (size(node.rest) > k + 1) {
            const auto v = harmless(node.at, node.rest, k);
            if (!v) {
                break;
            }
            take(node, *v);
        }
        if (size(node.rest) <= k + 1) {
            each_bit(node.rest, [&](std::size_t v) { node.order.push_back(v); });
            return {.order = std::move(node.order), .spent = false};
        }
        std::vector<Node> next;
        each_bit(node.rest, [&](std::size_t v) {
            if (size(node.at[v]) <= k && seen.insert(node.rest & ~bit(v)).second) {
                next.push_back(node);
                take(next.back(), v);
            }
        });
        if (seen.size() > budget) {
            return {.order = std::nullopt, .spent = true};
        }
        std::ranges::move(next, std::back_inserter(stack));
    }
    return {};
}

// For a set in front of a place: how many of it have neighbours behind.
auto border(const Words& at, Word front) -> std::size_t {
    std::size_t count = 0;
    each_bit(front, [&](std::size_t v) { count += (at[v] & ~front) != 0 ? 1 : 0; });
    return count;
}
auto row_of_width(const Words& at, std::size_t k, std::uint64_t budget) -> Verdict {
    struct Node {
        Word front;
        std::vector<std::size_t> order;
    };
    const Word all = at.size() == kSearched ? ~Word{0} : bit(at.size()) - 1;
    std::vector<Node> stack{{.front = 0, .order = {}}};
    std::unordered_set<Word> seen;
    while (!stack.empty()) {
        Node node = std::move(stack.back());
        stack.pop_back();
        // A vertex that does not make the border larger can come next without harm, because the size of the
        // border is submodular.
        bool moved = true;
        while (moved && node.front != all) {
            moved = false;
            const std::size_t now = border(at, node.front);
            each_bit(all & ~node.front, [&](std::size_t v) {
                if (!moved && border(at, node.front | bit(v)) <= now) {
                    node.front |= bit(v);
                    node.order.push_back(v);
                    moved = true;
                }
            });
        }
        if (node.front == all) {
            return {.order = std::move(node.order), .spent = false};
        }
        each_bit(all & ~node.front, [&](std::size_t v) {
            const Word next = node.front | bit(v);
            if (border(at, next) <= k && seen.insert(next).second) {
                stack.push_back(node);
                stack.back().front = next;
                stack.back().order.push_back(v);
            }
        });
        if (seen.size() > budget) {
            return {.order = std::nullopt, .spent = true};
        }
    }
    return {};
}

auto words_of(const Rows& at, const Order& vertices) -> Words {
    Words out(vertices.size(), 0);
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        for (std::size_t j = 0; j < vertices.size(); ++j) {
            out[i] |= at[vertices[i]].test(vertices[j]) ? bit(j) : 0;
        }
    }
    return out;
}
auto translated(const std::vector<std::size_t>& order, const Order& vertices) -> Order {
    return order | std::views::transform([&](std::size_t i) { return vertices[i]; }) | std::ranges::to<Order>();
}

// ---- One component ------------------------------------------------------------------------------------------

struct Found {
    Order order;
    std::size_t lower{};
    std::size_t upper{};
};

// Tries one width after the other below the upper bound.
template <class Attempt>
auto tightened(Found f, Attempt attempt) -> Found {
    while (f.lower < f.upper) {
        Verdict v = attempt(f.lower);
        if (v.order) {
            f.order = std::move(*v.order);
            f.upper = f.lower;
        } else if (v.spent) {
            break;
        } else {
            ++f.lower;
        }
    }
    return f;
}

auto component_treewidth(const Rows& whole, const Order& vertices, std::uint64_t budget) -> Found {
    Heuristic best = greedy(whole, vertices, false);
    if (vertices.size() <= 512) {
        Heuristic other = greedy(whole, vertices, true);
        if (other.width < best.width) {
            best = std::move(other);
        }
    }
    Found f{.order = best.order, .lower = contraction_bound(whole, vertices), .upper = best.width};
    if (f.lower == f.upper || vertices.size() > 512) {
        return f;
    }
    // Vertices of at most `lower` neighbours that are joined but for one can go first for every width from there on.
    Rows at = whole;
    Order first;
    Order rest = vertices;
    bool moved = true;
    while (moved) {
        moved = false;
        for (auto v = rest.begin(); v != rest.end() && !moved; ++v) {
            if (at[*v].count() > f.lower) {
                continue;
            }
            const auto around = at[*v].set_bits();
            const auto joined_without = [&](std::optional<Vertex> out) {
                return std::ranges::all_of(around, [&](Vertex w) {
                    Bitset others = at[*v];
                    others.andnot_inplace(at[w]);
                    others.reset(w);
                    if (out) {
                        others.reset(*out);
                    }
                    return w == out || others.none();
                });
            };
            if (joined_without(std::nullopt) || std::ranges::any_of(around, [&](Vertex out) { return joined_without(out); })) {
                first.push_back(*v);
                remove(at, *v);
                rest.erase(v);
                moved = true;
                break;
            }
        }
    }
    if (rest.size() > kSearched) {
        return f;
    }
    const Words words = words_of(at, rest);
    return tightened(std::move(f), [&](std::size_t k) {
        Verdict v = order_of_width(words, k, budget);
        v.order = v.order.transform([&](const std::vector<std::size_t>& order) {
            Order all = first;
            all.append_range(translated(order, rest));
            return all;
        });
        return v;
    });
}

// Always the vertex that leaves the smallest border, from some starts.
auto greedy_row(const Rows& at, const Order& vertices) -> Heuristic {
    Heuristic best;
    const std::size_t starts = std::min<std::size_t>(vertices.size(), vertices.size() <= 256 ? 16 : 2);
    for (std::size_t s = 0; s < starts; ++s) {
        Heuristic h;
        std::vector<std::size_t> behind(at.size(), 0);  // neighbours that are not placed yet
        std::vector<std::uint8_t> placed(at.size(), 0);
        for (const Vertex v : vertices) {
            behind[v] = at[v].count();
        }
        std::vector<Vertex> left = vertices;
        std::size_t now = 0;
        const auto place = [&](std::vector<Vertex>::iterator where) {
            const Vertex v = *where;
            left.erase(where);
            placed[v] = 1;
            h.order.push_back(v);
            for (const Vertex w : at[v].set_bits()) {
                --behind[w];
                now -= placed[w] != 0 && behind[w] == 0 ? 1 : 0;
            }
            now += behind[v] != 0 ? 1 : 0;
            h.width = std::max(h.width, now);
        };
        place(std::next(left.begin(), static_cast<std::ptrdiff_t>(s)));
        while (!left.empty()) {
            place(std::ranges::min_element(left, {}, [&](Vertex v) {
                const auto finished = std::ranges::count_if(at[v].set_bits(), [&](Vertex w) { return placed[w] != 0 && behind[w] == 1; });
                return std::pair{(behind[v] != 0 ? 1 : 0) - finished, behind[v]};
            }));
        }
        if (s == 0 || h.width < best.width) {
            best = std::move(h);
        }
    }
    return best;
}
auto component_pathwidth(const Rows& at, const Order& vertices, std::uint64_t budget) -> Found {
    const Heuristic h = greedy_row(at, vertices);
    Found f{.order = h.order, .lower = contraction_bound(at, vertices), .upper = h.width};
    if (f.lower == f.upper || vertices.size() > kSearched) {
        return f;
    }
    const Words words = words_of(at, vertices);
    return tightened(std::move(f), [&](std::size_t k) {
        Verdict v = row_of_width(words, k, budget);
        v.order = v.order.transform([&](const std::vector<std::size_t>& order) { return translated(order, vertices); });
        return v;
    });
}

template <class OneComponent>
auto by_components(const Graph& g, OneComponent one) -> Result<WidthBounds> {
    return fits(g).and_then([&] { return connected_components(g); }).transform([&](const Components& c) {
        const Rows at = rows_of(g);
        std::vector<Order> members(c.count);
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            members[c.label[v]].push_back(v);
        }
        WidthBounds out;
        for (const Order& vertices : members) {
            const Found f = one(at, vertices);
            out.lower = std::max(out.lower, f.lower);
            out.upper = std::max(out.upper, f.upper);
            out.order.append_range(f.order);
        }
        return out;
    });
}

// The bags of an order of removal.
auto bags_of(Rows at, std::span<const Vertex> order) -> TreeDecomposition {
    TreeDecomposition d;
    std::vector<std::size_t> place(order.size(), 0);
    for (std::size_t i = 0; i < order.size(); ++i) {
        place[order[i]] = i;
    }
    std::optional<std::size_t> last_root;
    for (std::size_t i = 0; i < order.size(); ++i) {
        const Vertex v = order[i];
        auto bag = at[v].set_bits();
        if (!bag.empty()) {
            d.links.emplace_back(i, place[*std::ranges::min_element(bag, {}, [&](Vertex w) { return place[w]; })]);
        } else {
            if (last_root) {
                d.links.emplace_back(*last_root, i);
            }
            last_root = i;
        }
        bag.push_back(v);
        std::ranges::sort(bag);
        d.bags.push_back(std::move(bag));
        remove(at, v);
    }
    return d;
}

// ---- Clique width -------------------------------------------------------------------------------------------

auto kinds_of(const Rows& at, const Order& order) -> std::size_t {
    // Before each new vertex, the older ones by their neighbours among the rest. Classes only get finer backwards, so
    // each step looks at one member of each.
    std::size_t most = order.empty() ? 0 : 1;
    std::vector<Vertex> members;
    Bitset rest(at.size());
    rest.set_all();
    for (const Vertex v : order) {
        if (!members.empty()) {
            most = std::max(most, members.size() + 1);
        }
        rest.reset(v);
        members.push_back(v);
        std::vector<Vertex> kept;
        std::vector<Bitset> seen;
        for (const Vertex u : members) {
            Bitset onward = at[u];
            onward.and_inplace(rest);
            if (!std::ranges::contains(seen, onward)) {
                seen.push_back(std::move(onward));
                kept.push_back(u);
            }
        }
        members = std::move(kept);
    }
    return most;
}

// Whether two (t = 2) or three vertices have as many common neighbours: a K_(t,t).
auto has_biclique(const Rows& at, std::size_t t) -> bool {
    for (Vertex a = 0; a < at.size(); ++a) {
        for (Vertex b = a + 1; b < at.size(); ++b) {
            Bitset common = at[a];
            common.and_inplace(at[b]);
            if (common.count() < t) {
                continue;
            }
            if (t == 2) {
                return true;
            }
            for (Vertex c = b + 1; c < at.size(); ++c) {
                Bitset all = common;
                all.and_inplace(at[c]);
                if (all.count() >= t) {
                    return true;
                }
            }
        }
    }
    return false;
}

using Path = std::array<Vertex, 4>;
// The parts of a set that no edge joins, or no missing edge if `turned`.
auto parts_of(const Rows& at, const Bitset& set, bool turned) -> std::vector<Bitset> {
    std::vector<Bitset> parts;
    Bitset left = set;
    while (left.any()) {
        Bitset part(at.size());
        std::vector<Vertex> stack{left.first_set()};
        left.reset(stack.front());
        while (!stack.empty()) {
            const Vertex v = stack.back();
            stack.pop_back();
            part.set(v);
            Bitset near = left;
            turned ? near.andnot_inplace(at[v]) : near.and_inplace(at[v]);
            left.andnot_inplace(near);
            stack.append_range(near.set_bits());
        }
        parts.push_back(std::move(part));
    }
    return parts;
}
auto path_within(const Rows& at, const Bitset& set) -> std::optional<Path> {
    for (const Vertex b : set.set_bits()) {
        for (const Vertex c : at[b].set_bits()) {
            if (!set.test(c)) {
                continue;
            }
            Bitset before = at[b];
            before.andnot_inplace(at[c]);
            before.and_inplace(set);
            before.reset(c);
            Bitset after = at[c];
            after.andnot_inplace(at[b]);
            after.and_inplace(set);
            after.reset(b);
            for (const Vertex a : before.set_bits()) {
                Bitset ends = after;
                ends.andnot_inplace(at[a]);
                if (ends.any()) {
                    return Path{a, b, c, ends.first_set()};
                }
            }
        }
    }
    return std::nullopt;
}
// A graph without such a path, or its complement, falls apart, and so do the parts.
auto path_in(const Rows& at) -> std::optional<Path> {
    Bitset all(at.size());
    all.set_all();
    std::vector<Bitset> stack{all};
    while (!stack.empty()) {
        const Bitset set = std::move(stack.back());
        stack.pop_back();
        if (set.count() < 4) {
            continue;
        }
        auto parts = parts_of(at, set, false);
        if (parts.size() == 1) {
            parts = parts_of(at, set, true);
        }
        if (parts.size() == 1) {
            return path_within(at, set);
        }
        std::ranges::move(parts, std::back_inserter(stack));
    }
    return std::nullopt;
}

}  // namespace

auto TreeDecomposition::width() const -> std::size_t {
    const std::size_t largest = std::ranges::fold_left(bags, std::size_t{0}, [](std::size_t most, const auto& bag) { return std::max(most, bag.size()); });
    return largest == 0 ? 0 : largest - 1;
}

auto WidthBounds::exact() const -> std::optional<std::size_t> { return lower == upper ? std::optional{upper} : std::nullopt; }
auto CliqueWidthBounds::exact() const -> std::optional<std::size_t> { return lower == upper ? std::optional{upper} : std::nullopt; }

auto is_tree_decomposition(const Graph& g, const TreeDecomposition& d) -> Result<bool> {
    return fits(g).transform([&] {
        const std::size_t n = g.vertex_count();
        if (d.bags.empty()) {
            return n == 0 && d.links.empty();
        }
        std::vector<std::set<Vertex>> bags;
        std::vector<std::size_t> times(n, 0);
        for (const auto& bag : d.bags) {
            const auto& set = bags.emplace_back(std::from_range, bag);
            if (set.size() != bag.size() || (!set.empty() && *set.rbegin() >= n)) {
                return false;
            }
            for (const Vertex v : bag) {
                ++times[v];
            }
        }
        std::vector<Edge> links;
        for (const auto& [a, b] : d.links) {
            if (a >= bags.size() || b >= bags.size()) {
                return false;
            }
            links.push_back({a, b});
            for (const Vertex v : bags[a]) {  // the bags of a vertex have one link less than their number
                times[v] -= bags[b].contains(v) ? 1 : 0;
            }
        }
        const bool tree = links.size() + 1 == bags.size() && Graph::make(bags.size(), links).and_then(connected_components).transform([](const Components& c) { return c.count == 1; }).value_or(false);
        const bool connected = std::ranges::all_of(times, [](std::size_t k) { return k == 1; });
        return tree && connected && std::ranges::all_of(g.edges(), [&](const Edge& e) {
            return std::ranges::any_of(bags, [&](const auto& bag) { return bag.contains(e.from) && bag.contains(e.to); });
        });
    });
}

auto decomposition_of(const Graph& g, std::span<const Vertex> elimination) -> Result<TreeDecomposition> {
    return fits(g)
        .and_then([&] {
            const std::set<Vertex> all(std::from_range, elimination);
            return require(elimination.size() == g.vertex_count() && all.size() == g.vertex_count() && (all.empty() || *all.rbegin() < g.vertex_count()));
        })
        .transform([&] { return bags_of(rows_of(g), elimination); });
}

auto treewidth(const Graph& g, std::uint64_t set_budget) -> Result<WidthBounds> {
    return by_components(g, [&](const Rows& at, const Order& vertices) { return component_treewidth(at, vertices, set_budget); }).transform([&](WidthBounds w) {
        w.decomposition = bags_of(rows_of(g), w.order);
        return w;
    });
}

auto pathwidth(const Graph& g, std::uint64_t set_budget) -> Result<WidthBounds> {
    return by_components(g, [&](const Rows& at, const Order& vertices) { return component_pathwidth(at, vertices, set_budget); }).transform([&](WidthBounds w) {
        // Each bag is a new vertex and the border before it.
        const Rows at = rows_of(g);
        Bitset behind(at.size());
        behind.set_all();
        std::vector<Vertex> open;
        for (const Vertex v : w.order) {
            auto bag = open;
            bag.push_back(v);
            std::ranges::sort(bag);
            if (!w.decomposition.bags.empty()) {
                const std::size_t next = w.decomposition.bags.size();
                w.decomposition.links.emplace_back(next - 1, next);
            }
            w.decomposition.bags.push_back(std::move(bag));
            behind.reset(v);
            open.push_back(v);
            std::erase_if(open, [&](Vertex u) {
                Bitset onward = at[u];
                onward.and_inplace(behind);
                return onward.none();
            });
        }
        return w;
    });
}

auto induced_path_of_four(const Graph& g) -> Result<std::optional<Path>> {
    return fits(g).transform([&] { return path_in(rows_of(g)); });
}

auto clique_width_bounds(const Graph& g, std::uint64_t set_budget) -> Result<CliqueWidthBounds> {
    return zip_results(treewidth(g, set_budget), pathwidth(g, set_budget)).transform(unpacked([&](const WidthBounds& tree, const WidthBounds& path) {
        const Rows at = rows_of(g);
        const std::size_t n = at.size();
        if (tree.upper == 0) {  // no edges
            return CliqueWidthBounds{.lower = std::min<std::size_t>(n, 1), .upper = std::min<std::size_t>(n, 1)};
        }
        if (!path_in(at)) {
            return CliqueWidthBounds{.lower = 2, .upper = 2};
        }
        CliqueWidthBounds b{.lower = 3, .upper = n};
        for (const std::size_t t : {2, 3}) {
            if ((t == 2 || n <= 256) && !has_biclique(at, t)) {
                const std::size_t part = 3 * (t - 1);
                b.lower = std::max(b.lower, (tree.lower + part) / part);  // rounded up
                break;
            }
        }
        if (tree.upper < 40) {
            b.upper = std::min(b.upper, std::size_t{3} << (tree.upper - 1));
        }
        Order plain(std::from_range, std::views::iota(Vertex{0}, n));
        for (const Order& order : {path.order, tree.order, plain}) {
            b.upper = std::min(b.upper, kinds_of(at, order));
        }
        return b;
    }));
}

}  // namespace nimblecas::graph_widths
