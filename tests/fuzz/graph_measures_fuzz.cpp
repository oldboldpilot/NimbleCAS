// Fuzz tests for nimblecas.graph_measures (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Distances are compared with those of Floyd and Warshall, edges with a list of all shortest routes, groups with all sets of
// vertices, the shares of links with the balance of the walk.

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_measures;
import nimblecas.graph_operations;

using namespace nimblecas;
using namespace nimblecas::graph_measures;
using fuzz::checked;
using fuzz::GraphShape;
using fuzz::verdict;

namespace {

using Groups = std::vector<std::vector<Vertex>>;

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }
auto near(double a, double b) -> bool { return std::abs(a - b) <= 1e-12 * (1.0 + std::abs(b)); }
auto has(std::size_t set, Vertex v) -> bool { return (set >> v & 1U) != 0; }
auto members_of(std::size_t set) -> std::vector<Vertex> {
    std::vector<Vertex> out;
    for (std::size_t rest = set; rest != 0; rest &= rest - 1) {
        out.push_back(static_cast<Vertex>(std::countr_zero(rest)));
    }
    return out;
}
auto lengths_of(const Graph& g, bool weights) -> Graph {
    std::vector<Edge> edges(std::from_range, g.edges());
    for (Edge& e : edges) {
        e.weight = weights ? e.weight : 1;
    }
    return fuzz::built(Graph::make(g.vertex_count(), std::move(edges), fuzz::direction_of(g)));
}
// The mean of 1 / distance over ordered pairs, by definition.
auto mean_inverse(const Graph& lengths) -> Result<double> {
    return floyd_warshall(lengths).transform([&](const AllPairsPaths& all) {
        double sum = 0.0;
        for (Vertex u = 0; u < lengths.vertex_count(); ++u) {
            for (Vertex v = 0; v < lengths.vertex_count(); ++v) {
                sum += u != v && all.distance[u][v] ? 1.0 / static_cast<double>(all.distance[u][v].value_or(1)) : 0.0;
            }
        }
        const auto n = static_cast<double>(lengths.vertex_count());
        return n < 2 ? 0.0 : sum / n / (n - 1.0);
    });
}

auto distances(const Graph& g, bool weights) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const RouteLength by = weights ? RouteLength::weights : RouteLength::hops;
    const Graph lengths = lengths_of(g, weights);
    const auto radial = radiality_centrality(g, by);
    return checked([&](const DistanceSummary& s, const AllPairsPaths& all, const std::vector<double>& harmonic, const Efficiency& e, double mean) -> fuzz::Verdict {
        std::int64_t total = 0;
        std::uint64_t pairs = 0;
        std::vector<std::int64_t> known;
        double local = 0.0;
        for (Vertex u = 0; u < n; ++u) {
            std::int64_t greatest = 0;
            std::int64_t sum = 0;
            std::size_t reached = 0;
            double inverse = 0.0;
            for (Vertex v = 0; v < n; ++v) {
                if (const auto d = all.distance[u][v]) {
                    greatest = std::max(greatest, *d);
                    sum += *d;
                    ++reached;
                    inverse += u == v ? 0.0 : 1.0 / static_cast<double>(*d);
                }
            }
            total += sum;
            pairs += reached - 1;
            const bool complete = reached == n;
            if (s.eccentricity[u] != (complete ? std::optional{greatest} : std::nullopt) || s.status[u] != (complete ? std::optional{sum} : std::nullopt)) {
                return "eccentricity or status";
            }
            if (complete) {
                known.push_back(greatest);
            }
            if (!near(harmonic[u], n < 2 ? 0.0 : inverse / static_cast<double>(n - 1))) {
                return "harmonic";
            }
            std::set<Vertex> around;
            for (const Edge& edge : g.edges()) {
                if (edge.from == u) {
                    around.insert(edge.to);
                }
                if (!g.is_directed() && edge.to == u) {
                    around.insert(edge.from);
                }
            }
            around.erase(u);
            local += graph_operations::induced_subgraph(lengths, std::vector<Vertex>(std::from_range, around)).and_then([](const graph_operations::GraphPart& p) { return mean_inverse(p.graph); }).value_or(1e9) / static_cast<double>(n);
        }
        const auto radius = known.empty() ? std::nullopt : std::optional{std::ranges::min(known)};
        const auto diameter = known.size() == n ? std::optional{std::ranges::max(known)} : std::nullopt;
        if (s.radius != radius || s.diameter != diameter || s.total != BigInt::from_i64(total) || s.pairs != pairs || !near(s.mean, pairs == 0 ? 0.0 : static_cast<double>(total) / static_cast<double>(pairs))) {
            return "radius, diameter or total";
        }
        for (Vertex v = 0; v < n; ++v) {
            if (std::ranges::contains(s.centre, v) != (radius && s.eccentricity[v] == radius) || std::ranges::contains(s.periphery, v) != (diameter && s.eccentricity[v] == diameter)) {
                return "centre or periphery";
            }
        }
        if (radial.has_value() != diameter.has_value()) {
            return "radiality needs a diameter";
        }
        const bool same = radial.transform([&](const std::vector<double>& r) {
            return std::ranges::all_of(std::views::iota(Vertex{0}, n), [&](Vertex v) { return near(r[v], n < 2 ? 0.0 : static_cast<double>(diameter.value_or(0)) + 1.0 - static_cast<double>(s.status[v].value_or(0)) / static_cast<double>(n - 1)); });
        }).value_or(true);
        return verdict(same && near(e.global, mean) && near(e.local, local), "radiality or efficiency");
    }, distance_summary(g, by), floyd_warshall(lengths), harmonic_centrality(g, by), efficiency(g, by), mean_inverse(lengths));
}

auto between(const Graph& g, bool weights) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const Graph lengths = lengths_of(g, weights);
    return checked([&](const std::vector<double>& found, const AllPairsPaths& all) {
        std::vector<double> expected(g.edge_count(), 0.0);
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = 0; v < n; ++v) {
                if (u == v || !all.distance[u][v]) {
                    continue;
                }
                std::vector<std::size_t> uses(g.edge_count(), 0);
                std::size_t routes = 0;
                std::vector<EdgeId> way;
                const auto walk = [&](const auto& self, Vertex at, std::int64_t left) -> void {
                    if (at == v && left == 0) {
                        ++routes;
                        for (const EdgeId id : way) {
                            ++uses[id];
                        }
                        return;
                    }
                    for (EdgeId id = 0; id < g.edge_count(); ++id) {
                        const Edge& e = lengths.edges()[id];
                        const bool along = e.from == at;
                        if (e.from != e.to && (along || (!g.is_directed() && e.to == at)) && e.weight <= left) {
                            const Vertex next = along ? e.to : e.from;
                            if (all.distance[next][v] == left - e.weight) {
                                way.push_back(id);
                                self(self, next, left - e.weight);
                                way.pop_back();
                            }
                        }
                    }
                };
                walk(walk, u, all.distance[u][v].value_or(0));
                for (EdgeId id = 0; id < g.edge_count(); ++id) {
                    expected[id] += static_cast<double>(uses[id]) / static_cast<double>(routes) / (g.is_directed() ? 1.0 : 2.0);
                }
            }
        }
        return verdict(std::ranges::equal(found, expected, near), "not the share of the routes");
    }, edge_betweenness(g, weights ? RouteLength::weights : RouteLength::hops), floyd_warshall(lengths));
}

// What arrives at a vertex over links and from anywhere is its share of the time.
auto links(const Graph& g, double damping) -> fuzz::Verdict {
    const PowerOptions exact{.tolerance = 1e-14, .iterations = 1'000'000};
    return checked([&](const std::vector<double>& link, const std::vector<double>& rank) {
        const std::size_t n = g.vertex_count();
        const double all = std::ranges::fold_left(link, 0.0, std::plus{});
        bool same = true;
        if (g.is_directed()) {
            std::vector<double> arriving(n, (1.0 - all) / static_cast<double>(n));
            for (const auto& [e, x] : std::views::zip(g.edges(), link)) {
                arriving[e.to] += x;
            }
            same = std::ranges::equal(arriving, rank, [](double a, double b) { return std::abs(a - b) < 1e-9; });
        }
        double leaving = 0.0;
        for (Vertex v = 0; v < n; ++v) {
            const bool out = std::ranges::any_of(g.edges(), [&](const Edge& e) { return e.weight > 0 && (e.from == v || (!g.is_directed() && e.to == v)); });
            leaving += out ? damping * rank[v] : 0.0;
        }
        return verdict(same && std::abs(all - leaving) < 1e-9, "the balance of the walk");
    }, link_rank(g, damping, exact), page_rank(g, damping, exact));
}

auto mixed(const Graph& g, const std::vector<double>& numbers) -> fuzz::Verdict {
    const std::span<const double> values(std::span(numbers).first(g.vertex_count()));
    // By the matrix of the mean products, not by the edges.
    return checked([&](const std::optional<double>& found, const std::optional<double>& by_degree, const graph_operations::IntegerRows& a) -> fuzz::Verdict {
        const std::size_t n = g.vertex_count();
        const auto correlation = [&](const std::vector<double>& x, const std::vector<double>& y) -> std::optional<double> {
            double count = 0;
            double sx = 0;
            double sy = 0;
            double sxx = 0;
            double syy = 0;
            double sxy = 0;
            for (Vertex u = 0; u < n; ++u) {
                for (Vertex v = 0; v < n; ++v) {
                    const double w = static_cast<double>(a[u][v]) * (u == v && !g.is_directed() ? 2.0 : 1.0);
                    count += w;
                    sx += w * x[u];
                    sy += w * y[v];
                    sxx += w * x[u] * x[u];
                    syy += w * y[v] * y[v];
                    sxy += w * x[u] * y[v];
                }
            }
            const double scale = (count * sxx - sx * sx) * (count * syy - sy * sy);
            return scale < 1e-9 ? std::nullopt : std::optional{(count * sxy - sx * sy) / std::sqrt(scale)};
        };
        const auto same = [](const std::optional<double>& x, const std::optional<double>& y) { return x.has_value() == y.has_value() && std::abs(x.value_or(0) - y.value_or(0)) < 1e-9; };
        std::vector<double> out(n, 0.0);
        std::vector<double> in(n, 0.0);
        for (const Edge& e : g.edges()) {
            out[e.from] += 1;
            in[e.to] += 1;
        }
        if (!g.is_directed()) {
            for (Vertex v = 0; v < n; ++v) {
                out[v] += in[v];
            }
            in = out;
        }
        const std::vector<double> x(std::from_range, values);
        return verdict(same(found, correlation(x, x)) && same(by_degree, correlation(out, in)), "not the correlation");
    }, assortativity(g, values), degree_assortativity(g), graph_operations::adjacency_matrix(g));
}

auto neighbours(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    std::vector<std::set<Vertex>> at(n);
    for (const Edge& e : g.edges()) {
        at[e.from].insert(e.to);
        if (!g.is_directed()) {
            at[e.to].insert(e.from);
        }
    }
    using enum NeighbourSimilarity;
    const auto table = [&](NeighbourSimilarity kind) { return vertex_similarity(g, kind); };
    return checked([&](const auto& common, const auto& jaccard_of, const auto& dice_of, const auto& cosine_of, const auto& correlation_of, const auto& adamic) -> fuzz::Verdict {
        for (Vertex u = 0; u < n; ++u) {
            for (Vertex v = 0; v < n; ++v) {
                double both = 0;
                double either = 0;
                double logs = 0;
                double xy = 0;
                double xx = 0;
                double yy = 0;
                const double a = static_cast<double>(at[u].size());
                const double b = static_cast<double>(at[v].size());
                for (Vertex w = 0; w < n; ++w) {
                    const bool x = at[u].contains(w);
                    const bool y = at[v].contains(w);
                    both += x && y ? 1 : 0;
                    either += x || y ? 1 : 0;
                    logs += x && y && at[w].size() > 1 ? 1.0 / std::log(static_cast<double>(at[w].size())) : 0.0;
                    const double dx = (x ? 1.0 : 0.0) - a / static_cast<double>(n);
                    const double dy = (y ? 1.0 : 0.0) - b / static_cast<double>(n);
                    xy += dx * dy;
                    xx += dx * dx;
                    yy += dy * dy;
                }
                const bool constant = a == 0 || b == 0 || at[u].size() == n || at[v].size() == n;
                const bool right = near(common[u][v], both) && near(jaccard_of[u][v], either == 0 ? 0 : both / either) && near(dice_of[u][v], a + b == 0 ? 0 : 2 * both / (a + b)) && near(cosine_of[u][v], a * b == 0 ? 0 : both / std::sqrt(a * b)) &&
                                   std::abs(correlation_of[u][v] - (constant ? 0 : xy / std::sqrt(xx * yy))) < 1e-12 && near(adamic[u][v], logs);
                if (!right) {
                    return "not by the definition";
                }
            }
        }
        return fuzz::pass();
    }, table(common_neighbours), table(jaccard), table(dice), table(cosine), table(correlation), table(adamic_adar));
}

auto degrees_around(const Graph& g) -> fuzz::Verdict {
    const auto degrees = vertex_degrees(g).out;
    std::vector<std::vector<double>> around(g.vertex_count());
    std::set<std::pair<Vertex, Vertex>> pairs;
    double back = 0;
    double all = 0;
    for (const Edge& e : g.edges()) {
        around[e.from].push_back(static_cast<double>(degrees[e.to]));
        if (!g.is_directed()) {
            around[e.to].push_back(static_cast<double>(degrees[e.from]));
        }
        pairs.emplace(e.from, e.to);
        all += e.from != e.to ? 1 : 0;
    }
    for (const Edge& e : g.edges()) {
        back += e.from != e.to && pairs.contains({e.to, e.from}) ? 1 : 0;
    }
    const auto mean = [](const std::vector<double>& v) { return v.empty() ? 0.0 : std::ranges::fold_left(v, 0.0, std::plus{}) / static_cast<double>(v.size()); };
    const auto found = mean_neighbour_degrees(g);
    std::map<std::size_t, std::vector<double>> by_degree;
    for (Vertex v = 0; v < g.vertex_count(); ++v) {
        if (!near(found[v], mean(around[v]))) {
            return "the mean degree of the neighbours";
        }
        by_degree[degrees[v]].push_back(mean(around[v]));
    }
    const auto connectivity = degree_connectivity(g);
    const bool same = std::ranges::equal(connectivity, by_degree, [&](const auto& a, const auto& b) { return a.first == b.first && near(a.second, mean(b.second)); });
    const auto both_ways = reciprocity(g);
    const bool right = !g.is_directed() ? both_ways == std::unexpected(MathError::domain_error) : both_ways.transform([&](const std::optional<double>& r) { return r.has_value() == (all > 0) && near(r.value_or(0), all == 0 ? 0 : back / all); }).value_or(false);
    return verdict(same && right, "by degree, or both ways");
}

// The sets that are good and in no other good one.
template <class Good>
auto greatest(std::size_t n, Good good) -> Groups {
    std::vector<std::size_t> found;
    for (std::size_t set = (std::size_t{1} << n) - 1; set != 0; --set) {
        if (good(set) && std::ranges::none_of(found, [&](std::size_t larger) { return (set & ~larger) == 0; })) {
            found.push_back(set);
        }
    }
    Groups out;
    for (const std::size_t set : found) {
        out.push_back(members_of(set));
    }
    std::ranges::sort(out);
    return out;
}
auto groups(const Graph& g, std::int64_t distance) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const std::size_t k = index(distance);
    std::vector<std::size_t> near_of(n, 0);
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            near_of[e.from] |= std::size_t{1} << e.to;
            near_of[e.to] |= std::size_t{1} << e.from;
        }
    }
    // The greatest distance between members over vertices of `inside`; more than any k if there is no way.
    const auto width = [&](std::size_t set, std::size_t inside) {
        std::size_t most = 0;
        for (const Vertex u : members_of(set)) {
            std::size_t seen = std::size_t{1} << u;
            std::size_t steps = 0;
            for (; (set & ~seen) != 0 && steps < n; ++steps) {
                std::size_t next = seen;
                for (const Vertex w : members_of(seen)) {
                    next |= near_of[w] & inside;
                }
                seen = next;
            }
            most = std::max(most, (set & ~seen) == 0 ? steps : std::size_t{1000});
        }
        return most;
    };
    const std::size_t all = (std::size_t{1} << n) - 1;
    const auto cliques = greatest(n, [&](std::size_t set) { return width(set, all) <= k; });
    Groups clans;
    for (const auto& c : cliques) {
        const std::size_t set = std::ranges::fold_left(c, std::size_t{0}, [](std::size_t m, Vertex v) { return m | std::size_t{1} << v; });
        if (width(set, set) <= k) {
            clans.push_back(c);
        }
    }
    const auto clubs = greatest(n, [&](std::size_t set) { return width(set, set) <= k; });
    const auto plexes = greatest(n, [&](std::size_t set) { return std::ranges::all_of(members_of(set), [&](Vertex v) { return static_cast<std::size_t>(std::popcount(set & ~near_of[v])) <= k; }); });
    return verdict(cohesive_groups(g, k, CohesiveGroup::distance_clique) == cliques && cohesive_groups(g, k, CohesiveGroup::clan) == clans && cohesive_groups(g, k, CohesiveGroup::club) == clubs && cohesive_groups(g, k, CohesiveGroup::plex) == plexes, "not the sets by definition");
}
auto closed(const Graph& g) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    std::vector<std::int64_t> outside(std::size_t{1} << n, 0);
    for (std::size_t set = 0; set < outside.size(); ++set) {
        for (const Edge& e : g.edges()) {
            outside[set] += has(set, e.from) != has(set, e.to) ? e.weight : 0;
        }
    }
    Groups expected;
    for (std::size_t set = 1; set + 1 < outside.size(); ++set) {
        bool good = std::popcount(set) > 1;
        for (std::size_t part = (set - 1) & set; part != 0 && good; part = (part - 1) & set) {
            good = outside[part] > outside[set];
        }
        if (good) {
            expected.push_back(members_of(set));
        }
    }
    std::ranges::sort(expected);
    return verdict(closed_groups(g) == expected, "not the sets by definition");
}
auto percolated(const Graph& g, std::int64_t size) -> fuzz::Verdict {
    const std::size_t n = g.vertex_count();
    const std::size_t k = index(size);
    std::vector<std::size_t> near_of(n, 0);
    for (const Edge& e : g.edges()) {
        near_of[e.from] |= std::size_t{1} << e.to;
        near_of[e.to] |= std::size_t{1} << e.from;
    }
    // All cliques of k vertices, joined as the definition says.
    std::vector<std::size_t> cliques;
    for (std::size_t set = 1; set < std::size_t{1} << n; ++set) {
        if (std::cmp_equal(std::popcount(set), k) && std::ranges::all_of(members_of(set), [&](Vertex v) { return (set & ~near_of[v] & ~(std::size_t{1} << v)) == 0; })) {
            cliques.push_back(set);
        }
    }
    std::vector<Edge> joined;
    for (std::size_t i = 0; i < cliques.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (std::cmp_equal(std::popcount(cliques[i] & cliques[j]), k - 1)) {
                joined.push_back({i, j});
            }
        }
    }
    return checked([&](const Components& c, const Groups& found) {
        std::vector<std::size_t> united(c.count, 0);
        for (std::size_t i = 0; i < cliques.size(); ++i) {
            united[c.label[i]] |= cliques[i];
        }
        Groups expected;
        for (const std::size_t set : united) {
            expected.push_back(members_of(set));
        }
        std::ranges::sort(expected);
        return verdict(found == expected, "not the communities by definition");
    }, Graph::make(cliques.size(), std::move(joined)).and_then(connected_components), percolation_communities(g, k));
}
auto divided(const Graph& g) -> fuzz::Verdict {
    if (g.edge_count() == 0) {
        return fuzz::skip();
    }
    // The parts are connected, and as good as leaving all as it is, at least.
    return checked([&](const Communities& c, const Components& whole, double undivided, double again) {
        std::vector<Edge> inner(std::from_range, g.edges());
        std::erase_if(inner, [&](const Edge& e) { return c.parts.label[e.from] != c.parts.label[e.to]; });
        const bool connected = Graph::make(g.vertex_count(), std::move(inner)).and_then(connected_components) == c.parts;
        return verdict(connected && c.parts.count >= whole.count && c.modularity >= undivided && near(c.modularity, again), "parts or modularity");
    }, divisive_communities(g), connected_components(g), connected_components(g).and_then([&](const Components& c) { return modularity(g, c.label); }), divisive_communities(g).and_then([&](const Communities& c) { return modularity(g, c.parts.label); }));
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto wild = fuzz::mixed(integers(1, 9), fuzz::one_of(std::vector<std::int64_t>{0, -1, std::numeric_limits<std::int64_t>::min(), kMaxTotalWeight, kMaxTotalWeight / 3}), 0.05);
    const auto any = fuzz::graphs({.most_vertices = 7, .most_edges = 12, .shape = GraphShape::either, .weights = wild, .fewest_vertices = 0});
    const auto plain = fuzz::graphs({.most_vertices = 7, .most_edges = 12, .shape = GraphShape::either, .weights = integers(1, 4)});
    const auto undirected = fuzz::graphs({.most_vertices = 8, .most_edges = 15});
    const auto by = fuzz::one_of(std::vector<RouteLength>{RouteLength::hops, RouteLength::weights});
    const auto flags = fuzz::one_of(std::vector<bool>{false, true});
    const auto small = fuzz::mapped(integers(0, 5), index);
    const auto numbers = fuzz::vectors_of(fuzz::mapped(integers(-5, 5), [](std::int64_t v) { return static_cast<double>(v) / 2; }), 7, 7);
    return fuzz::Suite("nimblecas.graph_measures", 150)
        .function("distance_summary", [](const Graph& g, RouteLength b) { return distance_summary(g, b).transform([](const DistanceSummary& s) { return std::tuple{s.eccentricity, s.status, s.mean, s.pairs}; }); }, any, by)
        .function("harmonic_centrality", harmonic_centrality, any, by)
        .function("radiality_centrality", radiality_centrality, any, by)
        .function("efficiency", [](const Graph& g, RouteLength b) { return efficiency(g, b).transform([](const Efficiency& e) { return std::pair{e.global, e.local}; }); }, any, by)
        .function("edge_betweenness", edge_betweenness, any, by)
        .function("link_rank", [](const Graph& g, double damping) { return link_rank(g, damping); }, any, fuzz::mixed(fuzz::reals(0, 1), fuzz::any_real(), 0.1))
        .function("assortativity", [](const Graph& g, const std::vector<double>& v) { return assortativity(g, v); }, fuzz::graphs({.most_vertices = 3, .most_edges = 5, .shape = GraphShape::either}), fuzz::vectors_of(fuzz::any_real(), 0, 3))
        .function("degree_assortativity", degree_assortativity, any)
        .function("reciprocity", reciprocity, any)
        .function("mean_neighbour_degrees", mean_neighbour_degrees, any)
        .function("degree_connectivity", degree_connectivity, any)
        .function("vertex_similarity", [](const Graph& g, std::int64_t k) { return vertex_similarity(g, static_cast<NeighbourSimilarity>(k)); }, any, integers(0, 6))
        .function("divisive_communities", [](const Graph& g) { return divisive_communities(g).transform([](const Communities& c) { return std::pair{c.parts, c.modularity}; }); }, any)
        .function("percolation_communities", percolation_communities, any, small)
        .function("cohesive_groups", [](const Graph& g, std::size_t k, std::int64_t kind, std::size_t limit) { return cohesive_groups(g, k, static_cast<CohesiveGroup>(kind), limit); }, any, small, integers(0, 3), small)
        .function("closed_groups", closed_groups, any)
        .law("distances", distances, plain, flags)
        .law("between", between, plain, flags)
        .law("links", links, plain, fuzz::reals(0.0, 0.95))
        .law("mixed", mixed, plain, numbers)
        .law("neighbours", neighbours, plain)
        .law("degrees_around", degrees_around, plain)
        .law("groups", groups, undirected, integers(1, 3))
        .law("closed", closed, fuzz::graphs({.most_vertices = 7, .most_edges = 14, .weights = integers(0, 3), .fewest_vertices = 2}))
        .law("percolated", percolated, undirected, integers(2, 4))
        .law("divided", divided, undirected)
        .run();
}
