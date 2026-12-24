// NimbleCAS patterns in graphs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.subgraphs;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bitset;
import nimblecas.graph;
import nimblecas.graph_operations;
import nimblecas.graph_symmetry;

namespace nimblecas::subgraphs {
namespace {

using Map = std::vector<Vertex>;
using Weights = std::vector<std::int64_t>;  // of the edges from one vertex to another, ascending

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}

// The weights of the edges between each ordered pair of vertices that is joined.
using Bundles = std::map<std::pair<Vertex, Vertex>, Weights>;
auto bundles(const Graph& g, const EmbeddingOptions& options) -> Bundles {
    Bundles out;
    for (const Edge& e : g.edges()) {
        const std::int64_t w = options.weights ? e.weight : 1;
        out[{e.from, e.to}].push_back(w);
        if (!g.is_directed() && e.from != e.to) {
            out[{e.to, e.from}].push_back(w);
        }
    }
    for (Weights& w : out | std::views::values) {
        std::ranges::sort(w);
        if (options.kind == EmbeddingKind::homomorphic) {
            const auto rest = std::ranges::unique(w);
            w.erase(rest.begin(), rest.end());
        }
    }
    return out;
}

// Whether edges with the weights `have` can take those with the weights `need`.
auto enough(const Weights& need, const Weights& have, EmbeddingKind kind) -> bool {
    return kind == EmbeddingKind::induced ? need == have : std::ranges::includes(have, need);
}

// The vertices of the target that fit, for each kind of tie in the pattern and each place of its other end.
struct Fits {
    std::vector<Bitset> after;   // [x]: those y with fitting edges from x to y
    std::vector<Bitset> before;  // and from y to x
};

struct Problem {
    std::vector<Bitset> domains;
    std::vector<Fits> fits;                                       // for each kind of bundle
    std::vector<std::vector<std::pair<Vertex, std::size_t>>> ties;  // of each vertex: the other one and the kind
    bool injective{};
};

auto degrees(std::size_t n, const Bundles& all) -> std::vector<std::size_t> {
    std::vector<std::size_t> out(n, 0);
    for (const auto& [u, v] : all | std::views::keys) {
        out[u] += u != v ? 1 : 0;
    }
    return out;
}

auto problem_of(const Graph& pattern, const Graph& target, const EmbeddingOptions& options) -> Result<Problem> {
    const std::size_t k = pattern.vertex_count();
    const std::size_t n = target.vertex_count();
    const bool plain = options.pattern_colours.empty() && options.target_colours.empty();
    const bool coloured = options.pattern_colours.size() == k && options.target_colours.size() == n;
    return require(pattern.is_directed() == target.is_directed() && (plain || coloured))
        .and_then([&] { return require(k <= 512 && n <= 4096, MathError::not_implemented); })
        .and_then([&]() -> Result<Problem> {
            const Bundles need = bundles(pattern, options);
            const Bundles have = bundles(target, options);
            const Weights nothing;
            const auto between = [&nothing](const Bundles& all, Vertex u, Vertex v) -> const Weights& {
                const auto at = all.find({u, v});
                return at == all.end() ? nothing : at->second;
            };
            const bool induced = options.kind == EmbeddingKind::induced;
            Problem p;
            p.injective = options.kind != EmbeddingKind::homomorphic;
            p.ties.resize(k);

            std::map<Weights, std::size_t> kinds;
            for (Vertex a = 0; a < k; ++a) {
                for (Vertex b = 0; b < k; ++b) {
                    const Weights& w = between(need, a, b);
                    if (a != b && (induced || !w.empty())) {
                        p.ties[a].emplace_back(b, kinds.try_emplace(w, kinds.size()).first->second);
                    }
                }
            }
            if (kinds.size() * n * n > std::size_t{1} << 30U) {  // twice: after and before
                return std::unexpected(MathError::not_implemented);
            }
            p.fits.resize(kinds.size());
            for (const auto& [w, kind] : kinds) {
                Fits& f = p.fits[kind];
                // An empty bundle fits everywhere but where there are edges, others only at edges.
                Bitset start(n);
                if (w.empty()) {
                    start.set_all();
                }
                f.after.assign(n, start);
                f.before.assign(n, start);
                for (const auto& [ends, weights] : have) {
                    const auto [x, y] = ends;
                    if (enough(w, weights, options.kind)) {
                        f.after[x].set(y);
                        f.before[y].set(x);
                    } else {
                        f.after[x].reset(y);
                        f.before[y].reset(x);
                    }
                }
            }

            const auto pattern_degree = degrees(k, need);
            const auto target_degree = degrees(n, have);
            for (Vertex a = 0; a < k; ++a) {
                Bitset domain(n);
                for (Vertex x = 0; x < n; ++x) {
                    const bool colour = plain || options.pattern_colours[a] == options.target_colours[x];
                    const bool degree = !p.injective || pattern_degree[a] <= target_degree[x];
                    if (colour && degree && enough(between(need, a, a), between(have, x, x), options.kind)) {
                        domain.set(x);
                    }
                }
                p.domains.push_back(std::move(domain));
            }
            return p;
        });
}

// Puts one vertex of the pattern after the other somewhere, and calls `found` with each complete map; the
// search goes on while it returns true.
class Search {
public:
    Search(const Problem& p, std::uint64_t budget) : p_(p), left_(budget), image_(p.domains.size(), 0), placed_(p.domains.size(), 0), failures_(p.domains.size(), 1) {}

    // In lexicographic order of the maps if `ordered`, otherwise in the order that is the fastest.
    template <class Found>
    [[nodiscard]] auto run(bool ordered, Found found) -> Result<void> {
        if (p_.domains.empty()) {
            found(image_);
            return {};
        }
        levels_.push_back(level_of(p_.domains, ordered));
        while (!levels_.empty()) {
            Level& here = levels_.back();
            const std::size_t x = here.untried.first_set();
            if (x >= here.untried.capacity()) {
                placed_[here.vertex] = 0;
                levels_.pop_back();
                continue;
            }
            here.untried.reset(x);
            if (left_ == 0) {
                return std::unexpected(MathError::not_converged);
            }
            --left_;
            image_[here.vertex] = x;
            placed_[here.vertex] = 1;
            if (levels_.size() == p_.domains.size()) {
                if (!found(image_)) {
                    return {};
                }
                continue;
            }
            auto domains = here.domains;
            if (narrow(domains, here.vertex, x)) {
                levels_.push_back(level_of(std::move(domains), ordered));
            }
        }
        return {};
    }

private:
    struct Level {
        std::vector<Bitset> domains;  // of the vertices that have no place yet
        Vertex vertex;
        Bitset untried;
    };

    [[nodiscard]] auto level_of(std::vector<Bitset> domains, bool ordered) const -> Level {
        // The fewest places for the failures seen: what often had no place left is put somewhere early
        // (Boussemart, Hemery, Lecoutre and Sais, "Boosting systematic search by weighting constraints").
        std::optional<Vertex> best;
        double least = 0.0;
        for (Vertex a = 0; a < domains.size(); ++a) {
            if (placed_[a] != 0) {
                continue;
            }
            const double value = ordered ? static_cast<double>(a) : static_cast<double>(domains[a].count()) / static_cast<double>(failures_[a]);
            if (!best || value < least) {
                best = a;
                least = value;
            }
        }
        const Vertex a = best.value_or(0);
        Bitset untried = domains[a];
        return {.domains = std::move(domains), .vertex = a, .untried = std::move(untried)};
    }

    // What is left for the others when a goes to x; false if there is nothing left for one of them.
    [[nodiscard]] auto narrow(std::vector<Bitset>& domains, Vertex a, Vertex x) -> bool {
        if (p_.injective) {
            for (Vertex b = 0; b < domains.size(); ++b) {
                if (placed_[b] == 0) {
                    domains[b].reset(x);
                }
            }
        }
        for (const auto& [b, kind] : p_.ties[a]) {
            if (placed_[b] == 0) {
                domains[b].and_inplace(p_.fits[kind].after[x]);
            }
        }
        for (Vertex b = 0; b < domains.size(); ++b) {
            if (placed_[b] != 0) {
                continue;
            }
            for (const auto& [c, kind] : p_.ties[b]) {
                if (c == a) {
                    domains[b].and_inplace(p_.fits[kind].before[x]);
                }
            }
            if (domains[b].none()) {
                ++failures_[b];
                return false;
            }
        }
        return true;
    }

    const Problem& p_;
    std::uint64_t left_;
    Map image_;
    std::vector<std::uint8_t> placed_;
    std::vector<std::uint64_t> failures_;  // how often there was no place left for each, and 1
    std::vector<Level> levels_;
};

auto map_of(const Problem& p, std::uint64_t budget) -> Result<std::optional<Map>> {
    std::optional<Map> first;
    return Search(p, budget)
        .run(false, [&](const Map& map) {
            first = map;
            return false;
        })
        .transform([&] { return std::move(first); });
}

// ---- Minors ----------------------------------------------------------------------------------------

// A simple graph whose vertices stand for sets of vertices of the target.
struct Contracted {
    Graph graph;
    std::vector<std::vector<Vertex>> sets;
};

auto least_degree(const Graph& g) -> std::size_t {
    std::vector<std::size_t> degree(g.vertex_count(), 0);
    for (const Edge& e : g.edges()) {
        ++degree[e.from];
        ++degree[e.to];
    }
    return degree.empty() ? 0 : std::ranges::min(degree);
}

auto merged(const Contracted& c, EdgeId edge) -> Result<Contracted> {
    return graph_operations::contracted_graph(c.graph, std::vector<EdgeId>{edge}).and_then([&](const graph_operations::Contraction& q) {
        return graph_operations::simple_graph(q.graph).transform([&](Graph g) {
            Contracted out{.graph = std::move(g), .sets = {}};
            out.sets.resize(out.graph.vertex_count());
            for (Vertex v = 0; v < c.sets.size(); ++v) {
                out.sets[q.image[v]].append_range(c.sets[v]);
            }
            return out;
        });
    });
}
auto without(const Contracted& c, Vertex v) -> Result<Contracted> {
    return graph_operations::without_vertices(c.graph, std::vector<Vertex>{v}).transform([&](graph_operations::GraphPart part) {
        Contracted out{.graph = std::move(part.graph), .sets = {}};
        for (const Vertex old : part.vertices) {
            out.sets.push_back(c.sets[old]);
        }
        return out;
    });
}

// Vertices that no part needs: with fewer than two neighbours if all in the pattern have two, and with two
// if all have three, where one of the edges can as well be contracted.
auto reduced(Contracted start, std::size_t least) -> Result<Contracted> {
    struct State {
        Contracted graph;
        bool done{};
    };
    return try_while(State{.graph = std::move(start), .done = false}, [](const State& s) { return !s.done; }, [least](State s) -> Result<State> {
               const Graph& g = s.graph.graph;
               std::vector<std::size_t> degree(g.vertex_count(), 0);
               std::vector<EdgeId> last(g.vertex_count(), 0);
               for (EdgeId e = 0; e < g.edge_count(); ++e) {
                   const Edge& edge = g.edges()[e];
                   for (const Vertex v : {edge.from, edge.to}) {
                       ++degree[v];
                       last[v] = e;
                   }
               }
               for (Vertex v = 0; v < g.vertex_count(); ++v) {
                   if (least >= 1 && degree[v] < std::min<std::size_t>(least, 2)) {
                       return without(s.graph, v).transform([](Contracted c) { return State{.graph = std::move(c), .done = false}; });
                   }
                   if (least >= 3 && degree[v] == 2) {
                       return merged(s.graph, last[v]).transform([](Contracted c) { return State{.graph = std::move(c), .done = false}; });
                   }
               }
               s.done = true;
               return s;
           })
        .transform([](State s) { return std::move(s.graph); });
}

using Parts = std::optional<std::vector<std::vector<Vertex>>>;

class MinorSearch {
public:
    MinorSearch(Graph pattern, std::uint64_t budget) : pattern_(std::move(pattern)), least_(least_degree(pattern_)), left_(budget) {}

    [[nodiscard]] auto run(Graph target) -> Result<Parts> {
        Contracted start{.graph = std::move(target), .sets = {}};
        for (Vertex v = 0; v < start.graph.vertex_count(); ++v) {
            start.sets.push_back({v});
        }
        return visit(std::move(start)).and_then([&](Parts parts) {
            struct State {
                Parts found;
                bool done;
            };
            return try_while(State{.found = std::move(parts), .done = false}, [](const State& s) { return !s.done && !s.found; }, [&](State) -> Result<State> {
                       if (waiting_.empty()) {
                           return State{.found = std::nullopt, .done = true};
                       }
                       const Contracted next = std::move(waiting_.back());
                       waiting_.pop_back();
                       return contractions_of(next).transform([](Parts p) { return State{.found = std::move(p), .done = false}; });
                   })
                .transform([](State s) { return std::move(s.found); });
        });
    }

private:
    [[nodiscard]] auto contractions_of(const Contracted& c) -> Result<Parts> {
        return try_find_first(std::views::iota(EdgeId{0}, c.graph.edge_count()), [&](EdgeId e) {
            return merged(c, e).and_then([&](Contracted next) { return visit(std::move(next)); });
        });
    }

    // Looks for the pattern in a graph that has not been seen, and keeps it for later.
    [[nodiscard]] auto visit(Contracted c) -> Result<Parts> {
        return reduced(std::move(c), least_).and_then([&](Contracted now) -> Result<Parts> {
            if (now.graph.vertex_count() < pattern_.vertex_count() || now.graph.edge_count() < pattern_.edge_count()) {
                return Parts{};
            }
            return graph_symmetry::canonical_form(now.graph).and_then([&](const graph_symmetry::CanonicalForm& form) -> Result<Parts> {
                std::vector<std::pair<Vertex, Vertex>> key{{now.graph.vertex_count(), 0}};
                for (const Edge& e : form.graph.edges()) {
                    key.emplace_back(e.from, e.to);
                }
                if (!seen_.insert(std::move(key)).second) {
                    return Parts{};
                }
                if (left_ == 0) {
                    return std::unexpected(MathError::not_converged);
                }
                --left_;
                return find_embedding(pattern_, now.graph).transform([&](const std::optional<Map>& map) {
                    const Parts parts = map.transform([&](const Map& image) {
                        std::vector<std::vector<Vertex>> sets;
                        for (const Vertex v : image) {
                            sets.push_back(now.sets[v]);
                            std::ranges::sort(sets.back());
                        }
                        return sets;
                    });
                    if (!parts && now.graph.vertex_count() > pattern_.vertex_count()) {
                        waiting_.push_back(std::move(now));
                    }
                    return parts;
                });
            });
        });
    }

    Graph pattern_;
    std::size_t least_;
    std::uint64_t left_;
    std::set<std::vector<std::pair<Vertex, Vertex>>> seen_;
    std::vector<Contracted> waiting_;
};

}  // namespace

auto find_embedding(const Graph& pattern, const Graph& target, const EmbeddingOptions& options) -> Result<std::optional<Map>> {
    return problem_of(pattern, target, options).and_then([&](const Problem& p) { return map_of(p, options.node_budget); });
}

auto embeddings(const Graph& pattern, const Graph& target, const EmbeddingOptions& options, std::size_t limit) -> Result<Embeddings> {
    return problem_of(pattern, target, options).and_then([&](const Problem& p) {
        Embeddings out;
        return Search(p, options.node_budget)
            .run(true, [&](const Map& map) {
                out.all = out.maps.size() < limit;
                if (out.all) {
                    out.maps.push_back(map);
                }
                return out.all;
            })
            .transform([&] { return std::move(out); });
    });
}

auto embedding_count(const Graph& pattern, const Graph& target, const EmbeddingOptions& options) -> Result<BigInt> {
    return problem_of(pattern, target, options).and_then([&](const Problem& p) {
        std::uint64_t count = 0;  // at most the budget
        return Search(p, options.node_budget)
            .run(false, [&](const Map&) {
                ++count;
                return true;
            })
            .transform([&] { return BigInt::from_u64(count); });
    });
}

auto copy_count(const Graph& pattern, const Graph& target, const EmbeddingOptions& options) -> Result<BigInt> {
    const graph_symmetry::SymmetryOptions kept{.weights = options.weights, .colours = options.pattern_colours, .node_budget = options.node_budget};
    return require(options.kind != EmbeddingKind::homomorphic)
        .and_then([&] { return embedding_count(pattern, target, options); })
        .and_then([&](const BigInt& maps) {
            return graph_symmetry::automorphisms(pattern, kept).and_then([&](const graph_symmetry::Symmetries& s) { return maps.divide(s.order); });
        });
}

auto graph_core(const Graph& g, std::uint64_t node_budget) -> Result<GraphCore> {
    struct State {
        GraphCore core;
        bool least{};
    };
    State start;
    start.core.vertices.assign_range(std::views::iota(Vertex{0}, g.vertex_count()));
    start.core.image = start.core.vertices;
    const EmbeddingOptions options{.kind = EmbeddingKind::homomorphic, .weights = false, .pattern_colours = {}, .target_colours = {}, .node_budget = node_budget};
    // A part that is not a core has a homomorphism that leaves out one of its vertices.
    return try_while(std::move(start), [](const State& s) { return !s.least; }, [&](State s) {
               return graph_operations::induced_subgraph(g, s.core.vertices)
                   .and_then([&](const graph_operations::GraphPart& part) {
                       return problem_of(part.graph, part.graph, options);
                   })
                   .and_then([&](const Problem& whole) {
                       return try_find_first(std::views::iota(std::size_t{0}, s.core.vertices.size()), [&](std::size_t left_out) {
                           Problem p = whole;
                           for (Bitset& domain : p.domains) {
                               domain.reset(left_out);
                           }
                           return map_of(p, node_budget);
                       });
                   })
                   .transform([&](const std::optional<Map>& smaller) {
                       if (!smaller) {
                           s.least = true;
                           return std::move(s);
                       }
                       std::vector<std::size_t> place(g.vertex_count(), 0);
                       for (std::size_t i = 0; i < s.core.vertices.size(); ++i) {
                           place[s.core.vertices[i]] = i;
                       }
                       std::set<Vertex> kept;
                       Map onward(g.vertex_count(), 0);
                       for (const Vertex v : s.core.vertices) {
                           const std::size_t image = (*smaller)[place[v]];
                           onward[v] = s.core.vertices[image];
                           kept.insert(onward[v]);
                       }
                       for (Vertex& v : s.core.image) {
                           v = onward[v];
                       }
                       s.core.vertices.assign_range(kept);
                       return std::move(s);
                   });
           })
        .transform([](State s) {
            // The image of the core is itself, but perhaps moved about: turn it back.
            GraphCore core = std::move(s.core);
            std::map<Vertex, Vertex> back;
            for (const Vertex v : core.vertices) {
                back[core.image[v]] = v;
            }
            for (Vertex& v : core.image) {
                v = back[v];
            }
            return core;
        });
}

auto find_minor(const Graph& pattern, const Graph& target, std::uint64_t graph_budget) -> Result<Parts> {
    return require(!pattern.is_directed() && !target.is_directed())
        .and_then([&] { return require(pattern.vertex_count() <= 16 && target.vertex_count() <= 4096, MathError::not_implemented); })
        .and_then([&] { return zip_results(graph_operations::simple_graph(pattern), graph_operations::simple_graph(target)); })
        .and_then(unpacked([&](Graph small, Graph large) { return MinorSearch(std::move(small), graph_budget).run(std::move(large)); }));
}

}  // namespace nimblecas::subgraphs
