// Fuzz tests for nimblecas.subgraphs (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Embeddings are compared with all functions from the pattern to the target, minors with all ways to give the
// vertices of the target to those of the pattern, and cores with all functions from the core to itself.

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.subgraphs;

using namespace nimblecas;
using namespace nimblecas::subgraphs;
using fuzz::checked;
using fuzz::GraphShape;
using fuzz::verdict;

namespace {

using Map = std::vector<Vertex>;
using Bundle = std::multiset<std::int64_t>;

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }

// The edges from u to v, by weight, or as many ones.
auto bundle(const Graph& g, Vertex u, Vertex v, bool weights) -> Bundle {
    Bundle out;
    for (const Edge& e : g.edges()) {
        if ((e.from == u && e.to == v) || (!g.is_directed() && e.from == v && e.to == u)) {
            out.insert(weights ? e.weight : 1);
        }
    }
    return out;
}

// The definition of the three kinds, pair by pair.
auto keeps(const Graph& p, const Graph& g, const Map& map, const EmbeddingOptions& o) -> bool {
    for (Vertex a = 0; a < map.size(); ++a) {
        if (!o.pattern_colours.empty() && o.pattern_colours[a] != o.target_colours[map[a]]) {
            return false;
        }
        for (Vertex b = 0; b < map.size(); ++b) {
            const Bundle need = bundle(p, a, b, o.weights);
            const Bundle have = bundle(g, map[a], map[b], o.weights);
            const bool same_place = a != b && map[a] == map[b];
            switch (o.kind) {
                case EmbeddingKind::monomorphic:
                    if (same_place || !std::ranges::includes(have, need)) {
                        return false;
                    }
                    break;
                case EmbeddingKind::induced:
                    if (same_place || have != need) {
                        return false;
                    }
                    break;
                case EmbeddingKind::homomorphic:
                    if (!std::ranges::all_of(need, [&](std::int64_t w) { return have.contains(w); })) {
                        return false;
                    }
                    break;
            }
        }
    }
    return true;
}

// All functions from k things to n, in lexicographic order.
template <class F>
auto each_function(std::size_t k, std::size_t n, F use) -> void {
    if (n == 0 && k > 0) {
        return;
    }
    Map map(k, 0);
    bool more = true;
    while (more) {
        use(map);
        more = false;
        for (Vertex& last : map | std::views::reverse) {
            if (++last < n) {
                more = true;
                break;
            }
            last = 0;
        }
    }
}

auto colours_from(std::size_t n, std::int64_t bits) -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (std::size_t v = 0; v < n && bits != 0; ++v) {
        out.push_back(index(bits) >> v & 1U);
    }
    return out;
}
auto options_of(const Graph& p, const Graph& g, std::int64_t kind, bool weights, std::int64_t bits) -> EmbeddingOptions {
    return {.kind = static_cast<EmbeddingKind>(kind), .weights = weights, .pattern_colours = colours_from(p.vertex_count(), bits), .target_colours = colours_from(g.vertex_count(), bits == 0 ? 0 : bits % 11 + 1)};
}

auto complete(const Graph& p, const Graph& g, std::int64_t kind, bool weights, std::int64_t bits) -> fuzz::Verdict {
    const auto o = options_of(p, g, kind, weights, bits);
    if (p.is_directed() != g.is_directed()) {
        return verdict(embeddings(p, g, o) == std::unexpected(MathError::domain_error), "directed with undirected");
    }
    std::vector<Map> expected;
    each_function(p.vertex_count(), g.vertex_count(), [&](const Map& map) {
        if (keeps(p, g, map, o)) {
            expected.push_back(map);
        }
    });
    return checked([&](const Embeddings& all, const BigInt& count, const std::optional<Map>& one, const Embeddings& half) -> fuzz::Verdict {
        if (!all.all || all.maps != expected) {
            return std::format("{} maps and not {}", all.maps.size(), expected.size());
        }
        if (count != BigInt::from_u64(expected.size()) || one.has_value() == expected.empty() || (one && !keeps(p, g, *one, o))) {
            return "count or find differs from the list";
        }
        const std::size_t limit = expected.size() / 2;
        return verdict(half.maps == std::vector<Map>(std::from_range, expected | std::views::take(limit)) && half.all == (limit == expected.size()), "the first half");
    }, embeddings(p, g, o), embedding_count(p, g, o), find_embedding(p, g, o), embeddings(p, g, o, expected.size() / 2));
}

// The images of the maps, as sets of pairs that are used with their number of edges, are the copies.
auto distinct(const Graph& p, const Graph& g, bool induced) -> fuzz::Verdict {
    if (p.is_directed() != g.is_directed()) {
        return fuzz::skip();
    }
    const EmbeddingOptions o{.kind = induced ? EmbeddingKind::induced : EmbeddingKind::monomorphic};
    std::set<std::pair<std::set<Vertex>, std::multiset<std::pair<Vertex, Vertex>>>> images;
    each_function(p.vertex_count(), g.vertex_count(), [&](const Map& map) {
        if (keeps(p, g, map, o)) {
            std::multiset<std::pair<Vertex, Vertex>> edges;
            for (const Edge& e : p.edges()) {
                const auto u = map[e.from];
                const auto v = map[e.to];
                edges.insert(p.is_directed() || u < v ? std::pair{u, v} : std::pair{v, u});
            }
            images.emplace(std::set<Vertex>(std::from_range, map), std::move(edges));
        }
    });
    return checked([&](const BigInt& count) { return verdict(count == BigInt::from_u64(images.size()), "not the number of images"); }, copy_count(p, g, o));
}

auto cores(const Graph& g) -> fuzz::Verdict {
    const EmbeddingOptions o{.kind = EmbeddingKind::homomorphic};
    return checked([&](const GraphCore& core) -> fuzz::Verdict {
        if (core.image.size() != g.vertex_count() || !keeps(g, g, core.image, o)) {
            return "the map is no homomorphism";
        }
        const std::set<Vertex> used(std::from_range, core.image);
        if (!std::ranges::equal(used, core.vertices) || !std::ranges::all_of(core.vertices, [&](Vertex v) { return core.image[v] == v; })) {
            return "not onto the core, or the core is moved";
        }
        bool least = true;
        each_function(core.vertices.size(), core.vertices.size(), [&](const Map& map) {
            const bool smaller = std::set<Vertex>(std::from_range, map).size() < map.size();
            if (least && smaller) {
                const auto place = [&](Vertex v) { return core.vertices[v]; };
                bool fine = true;
                for (Vertex a = 0; a < map.size() && fine; ++a) {
                    for (Vertex b = 0; b < map.size() && fine; ++b) {
                        fine = bundle(g, place(a), place(b), false).empty() || !bundle(g, place(map[a]), place(map[b]), false).empty();
                    }
                }
                least = !fine;
            }
        });
        return verdict(least, "the core can be mapped to a part of it");
    }, graph_core(g));
}

// parts[i] is a connected set for each i, all disjoint, with edges where the pattern has them.
auto is_model(const Graph& p, const Graph& g, const std::vector<std::vector<Vertex>>& parts) -> bool {
    std::vector<std::optional<std::size_t>> owner(g.vertex_count());
    for (std::size_t i = 0; i < parts.size(); ++i) {
        for (const Vertex v : parts[i]) {
            if (owner.at(v)) {
                return false;
            }
            owner[v] = i;
        }
        std::set<Vertex> reached;
        if (!parts[i].empty()) {
            reached.insert(parts[i].front());
        }
        for (std::size_t round = 0; round < parts[i].size(); ++round) {
            for (const Edge& e : g.edges()) {
                if (std::ranges::contains(parts[i], e.from) && std::ranges::contains(parts[i], e.to) && (reached.contains(e.from) || reached.contains(e.to))) {
                    reached.insert({e.from, e.to});
                }
            }
        }
        if (parts[i].empty() || reached.size() != parts[i].size()) {
            return false;
        }
    }
    return parts.size() == p.vertex_count() && std::ranges::all_of(p.edges(), [&](const Edge& e) {
        return e.from == e.to || std::ranges::any_of(g.edges(), [&](const Edge& f) { return (owner[f.from] == e.from && owner[f.to] == e.to) || (owner[f.to] == e.from && owner[f.from] == e.to); });
    });
}
auto minors(const Graph& p, const Graph& g) -> fuzz::Verdict {
    return checked([&](const std::optional<std::vector<std::vector<Vertex>>>& found) -> fuzz::Verdict {
        if (found) {
            return verdict(is_model(p, g, *found), "not a model of the pattern");
        }
        // Each vertex goes to one of the pattern or to none.
        bool exists = false;
        each_function(g.vertex_count(), p.vertex_count() + 1, [&](const Map& to) {
            if (!exists) {
                std::vector<std::vector<Vertex>> parts(p.vertex_count());
                for (Vertex v = 0; v < to.size(); ++v) {
                    if (to[v] < parts.size()) {
                        parts[to[v]].push_back(v);
                    }
                }
                exists = is_model(p, g, parts);
            }
        });
        return verdict(!exists, "there is a minor");
    }, find_minor(p, g));
}

// K5 and K3,3 against the test of planarity.
auto planar(const Graph& g) -> fuzz::Verdict {
    const Graph k5 = fuzz::built(complete_graph(5));
    const Graph k33 = fuzz::built(Graph::make(6, {{0, 3}, {0, 4}, {0, 5}, {1, 3}, {1, 4}, {1, 5}, {2, 3}, {2, 4}, {2, 5}}));
    return checked([](const auto& five, const auto& six, const Planarity& p) { return verdict(p.planar == (!five && !six), "Wagner's theorem"); }, find_minor(k5, g), find_minor(k33, g), planarity(g));
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto flags = fuzz::one_of(std::vector<bool>{false, true});
    const auto patterns = fuzz::graphs({.most_vertices = 4, .most_edges = 5, .shape = GraphShape::either, .weights = integers(1, 2), .fewest_vertices = 0});
    const auto targets = fuzz::graphs({.most_vertices = 5, .most_edges = 12, .shape = GraphShape::either, .weights = integers(1, 2), .fewest_vertices = 0});
    const auto kinds = integers(0, 2);
    const auto budget = integers(0, 200);
    const auto bits = fuzz::mixed(integers(0, 0), integers(0, 15), 0.4);
    const auto with_budget = [](EmbeddingOptions o, std::int64_t b) {
        o.node_budget = index(b);
        return o;
    };
    return fuzz::Suite("nimblecas.subgraphs", 300)
        .function("find_embedding", [=](const Graph& p, const Graph& g, std::int64_t k, bool w, std::int64_t b) { return find_embedding(p, g, with_budget(options_of(p, g, k, w, 0), b)); }, patterns, targets, kinds, flags, budget)
        .function("embeddings", [=](const Graph& p, const Graph& g, std::int64_t k, bool w, std::int64_t b) { return embeddings(p, g, with_budget(options_of(p, g, k, w, 0), b), index(b % 7)); }, patterns, targets, kinds, flags, budget)
        .function("embedding_count", [=](const Graph& p, const Graph& g, std::int64_t k, bool w, std::int64_t b) { return embedding_count(p, g, with_budget(options_of(p, g, k, w, 0), b)); }, patterns, targets, kinds, flags, budget)
        .function("copy_count", [=](const Graph& p, const Graph& g, std::int64_t k, bool w, std::int64_t b) { return copy_count(p, g, with_budget(options_of(p, g, k, w, 0), b)); }, patterns, targets, kinds, flags, budget)
        .function("graph_core", [](const Graph& g, std::int64_t b) { return graph_core(g, index(b)); }, targets, budget)
        .function("find_minor", [](const Graph& p, const Graph& g, std::int64_t b) { return find_minor(p, g, index(b)); }, patterns, targets, integers(0, 9))
        .law("complete", complete, patterns, targets, kinds, flags, bits)
        .law("distinct", distinct, patterns, targets, flags)
        .law("cores", cores, targets)
        .law("minors", minors, fuzz::graphs({.most_vertices = 4, .most_edges = 7, .fewest_vertices = 0}), fuzz::graphs({.most_vertices = 6, .most_edges = 12}))
        .law("planar", planar, fuzz::graphs({.most_vertices = 8, .most_edges = 18}))
        .run();
}
