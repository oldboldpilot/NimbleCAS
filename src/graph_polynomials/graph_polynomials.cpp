// NimbleCAS polynomials of graphs, edge by edge along a narrow band.
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_polynomials;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.graph;

namespace nimblecas::graph_polynomials {
namespace {

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto whole(std::size_t v) -> BigInt { return BigInt::from_u64(v); }
auto fits(const Graph& g) -> Result<void> {
    return require(!g.is_directed()).and_then([&] { return require(g.vertex_count() <= 4096 && g.edge_count() <= 4096, MathError::not_implemented); });
}

// The edges in an order that keeps the vertices with some but not all of their edges few.
struct Step {
    Vertex from;
    Vertex to;
    std::vector<Vertex> last;  // these have no more edges
};
auto band(const Graph& g) -> std::vector<Step> {
    const std::size_t n = g.vertex_count();
    std::vector<std::vector<EdgeId>> at(n);
    for (EdgeId e = 0; e < g.edge_count(); ++e) {
        at[g.edges()[e].from].push_back(e);
        if (g.edges()[e].from != g.edges()[e].to) {
            at[g.edges()[e].to].push_back(e);
        }
    }
    const auto other = [&](EdgeId e, Vertex v) { return g.edges()[e].from == v ? g.edges()[e].to : g.edges()[e].from; };
    std::vector<std::uint8_t> done(n, 0);    // all edges taken
    std::vector<std::uint8_t> taken(g.edge_count(), 0);
    std::vector<std::uint8_t> open(n, 0);
    std::vector<std::size_t> left(n, 0);
    for (Vertex v = 0; v < n; ++v) {
        left[v] = at[v].size();
    }
    std::vector<Step> steps;
    std::set<Vertex> border;
    // Each time the vertex whose edges add the fewest new vertices is finished; one of the border if there is any.
    const auto added = [&](Vertex v) {
        std::set<Vertex> fresh;
        for (const EdgeId e : at[v]) {
            if (taken[e] == 0 && open[other(e, v)] == 0) {
                fresh.insert(other(e, v));
            }
        }
        return fresh.size();
    };
    Vertex next = 0;
    while (true) {
        std::optional<Vertex> best;
        std::size_t fewest = 0;
        const auto look = [&](Vertex v) {
            const std::size_t count = added(v);
            if (!best || count < fewest) {
                best = v;
                fewest = count;
            }
        };
        std::ranges::for_each(border, look);
        if (!best) {  // a new component: from a vertex with few edges
            for (; next < n && (done[next] != 0 || at[next].empty()); ++next) {
            }
            for (Vertex v = next; v < n; ++v) {
                if (done[v] == 0 && !at[v].empty()) {
                    look(v);
                }
            }
        }
        if (!best) {
            return steps;
        }
        const Vertex v = *best;
        open[v] = 1;
        for (const EdgeId e : at[v]) {
            if (std::exchange(taken[e], std::uint8_t{1}) != 0) {
                continue;
            }
            const Vertex w = other(e, v);
            Step step{.from = v, .to = w, .last = {}};
            open[w] = 1;
            border.insert(w);
            for (const Vertex end : std::set<Vertex>{v, w}) {
                if (--left[end] == 0) {
                    step.last.push_back(end);
                    done[end] = 1;
                    border.erase(end);
                }
            }
            steps.push_back(std::move(step));
        }
        border.erase(v);
        done[v] = 1;
    }
}

auto add_to(Coefficients& sum, const Coefficients& more, std::size_t shift, bool negative = false) -> void {
    if (sum.size() < more.size() + shift) {
        sum.resize(more.size() + shift);
    }
    for (const auto& [entry, term] : std::views::zip(sum | std::views::drop(shift), more)) {
        entry = negative ? entry.subtract(term) : entry.add(term);
    }
}

// Takes the edges along the band. For the open vertices, in the order of `open`, a key says what matters of the
// choices so far, and a value sums over these. `appear(next, key, value)` is called for a vertex that is new, the last
// one of the key from then on; `cross(next, key, value, a, b, places)` for an edge between the places a and b, after
// which the vertices at `places` are finished. Both add what becomes of it to `next`.
struct Places {
    std::vector<std::size_t> gone;
    template <class Key>
    [[nodiscard]] auto rest_of(const Key& key) const -> Key {
        Key rest;
        for (std::size_t i = 0; i < key.size(); ++i) {
            if (!std::ranges::contains(gone, i)) {
                rest.push_back(key[i]);
            }
        }
        return rest;
    }
};
template <class Key, class Value, class Appear, class Cross>
auto sweep(const Graph& g, std::uint64_t budget, Value one, Appear appear, Cross cross) -> Result<std::map<Key, Value>> {
    struct State {
        std::map<Key, Value> values;
        std::vector<Vertex> open;
        std::uint64_t met{};
    };
    State start;
    start.values.emplace(Key{}, std::move(one));
    return fits(g)
        .and_then([&] {
            return try_fold(band(g), std::move(start), [&](State s, const Step& step) -> Result<State> {
                for (const Vertex v : {step.from, step.to}) {
                    if (!std::ranges::contains(s.open, v)) {
                        s.open.push_back(v);
                        std::map<Key, Value> grown;
                        for (const auto& [key, value] : s.values) {
                            appear(grown, key, value);
                        }
                        s.values = std::move(grown);
                    }
                }
                const auto place = [&](Vertex v) { return static_cast<std::size_t>(std::ranges::distance(s.open.begin(), std::ranges::find(s.open, v))); };
                const Places places{.gone = step.last | std::views::transform(place) | std::ranges::to<std::vector<std::size_t>>()};
                std::map<Key, Value> next;
                for (const auto& [key, value] : s.values) {
                    cross(next, key, value, place(step.from), place(step.to), places);
                }
                std::erase_if(s.open, [&](Vertex v) { return std::ranges::contains(step.last, v); });
                s.values = std::move(next);
                s.met += s.values.size();
                return require(s.met <= budget, MathError::not_converged).transform([&] { return std::move(s); });
            });
        })
        .transform([](State s) { return std::move(s.values); });
}

auto without_edges(const Graph& g) -> std::size_t {
    std::vector<std::uint8_t> touched(g.vertex_count(), 0);
    for (const Edge& e : g.edges()) {
        touched[e.from] = 1;
        touched[e.to] = 1;
    }
    return static_cast<std::size_t>(std::ranges::count(touched, std::uint8_t{0}));
}

// ---- Sets of edges and their components ----------------------------------------------------------------

// What an edge in the set multiplies with: v is kept as a second variable, or it is -1 or -q.
enum class EdgeFactor : std::uint8_t { variable, minus_one, minus_q };

// The states are the ways in which the open vertices are connected: the number of the block of each, blocks
// numbered as they appear. The value is a polynomial: [i] belongs to q^i, and has the powers of v or one entry.
using Blocks = std::vector<std::uint16_t>;
auto numbered(Blocks blocks) -> Blocks {
    std::map<std::uint16_t, std::uint16_t> name;
    for (std::uint16_t& b : blocks) {
        b = name.try_emplace(b, static_cast<std::uint16_t>(name.size())).first->second;
    }
    return blocks;
}
auto add_plane(PlaneCoefficients& sum, const PlaneCoefficients& more, std::size_t q, std::size_t v, bool negative) -> void {
    if (sum.size() < more.size() + q) {
        sum.resize(more.size() + q);
    }
    for (const auto& [entry, term] : std::views::zip(sum | std::views::drop(q), more)) {
        add_to(entry, term, v, negative);
    }
}

auto components_sum(const Graph& g, EdgeFactor factor, std::uint64_t budget) -> Result<PlaneCoefficients> {
    using Values = std::map<Blocks, PlaneCoefficients>;
    const auto appear = [](Values& next, const Blocks& blocks, const PlaneCoefficients& value) {
        Blocks more = blocks;
        more.push_back(std::numeric_limits<std::uint16_t>::max());  // a block of its own
        next.emplace(numbered(std::move(more)), value);
    };
    const auto cross = [factor](Values& next, const Blocks& blocks, const PlaneCoefficients& value, std::size_t a, std::size_t b, const Places& places) {
        const auto put = [&](const Blocks& now, bool with_edge) {
            // A block whose last open vertex goes is a component: a factor q.
            Blocks rest = places.rest_of(now);
            std::set<std::uint16_t> closed;
            for (const std::size_t i : places.gone) {
                if (!std::ranges::contains(rest, now[i])) {
                    closed.insert(now[i]);
                }
            }
            const std::size_t q = closed.size() + (with_edge && factor == EdgeFactor::minus_q ? 1 : 0);
            const std::size_t v = with_edge && factor == EdgeFactor::variable ? 1 : 0;
            add_plane(next[numbered(std::move(rest))], value, q, v, with_edge && factor != EdgeFactor::variable);
        };
        put(blocks, false);
        Blocks merged = blocks;
        const std::uint16_t old = merged[b];
        std::ranges::replace(merged, old, blocks[a]);
        put(merged, true);
    };
    return sweep<Blocks>(g, budget, PlaneCoefficients{{whole(1)}}, appear, cross).transform([&](const Values& values) {
        PlaneCoefficients all;
        for (const PlaneCoefficients& value : values | std::views::values) {
            add_plane(all, value, without_edges(g), 0, false);
        }
        return all;
    });
}

// One entry for each power of q, as long as asked.
auto flattened(const PlaneCoefficients& p, std::size_t skipped, std::size_t size) -> Coefficients {
    Coefficients out;
    for (const Coefficients& entry : p | std::views::drop(skipped)) {
        out.push_back(entry.empty() ? BigInt{} : entry.front());
    }
    out.resize(size);
    return out;
}

// (x - 1)^0, ..., (x - 1)^k, each with k + 1 coefficients.
auto powers_of_less_one(std::size_t k) -> std::vector<Coefficients> {
    std::vector<Coefficients> out{{whole(1)}};
    for (std::size_t i = 0; i < k; ++i) {
        Coefficients next;
        add_to(next, out.back(), 1);
        add_to(next, out.back(), 0, true);
        out.push_back(std::move(next));
    }
    return out;
}

// ---- Marks at the vertices: matchings and independent sets -----------------------------------------------

using Marks = std::vector<std::uint8_t>;  // of the open vertices

auto marked_sum(const Graph& g, bool edges_chosen, std::uint64_t budget) -> Result<Coefficients> {
    using Values = std::map<Marks, Coefficients>;
    const auto with = [](Marks marks, std::uint8_t mark) {
        marks.push_back(mark);
        return marks;
    };
    const auto appear = [&](Values& next, const Marks& marks, const Coefficients& value) {
        next.emplace(with(marks, 0), value);
        if (!edges_chosen) {  // the vertex is in the set, or not
            add_to(next[with(marks, 1)], value, 1);
        }
    };
    const auto cross = [&](Values& next, const Marks& marks, const Coefficients& value, std::size_t a, std::size_t b, const Places& places) {
        const bool both = marks[a] != 0 && marks[b] != 0;
        const bool neither = marks[a] == 0 && marks[b] == 0;
        if (edges_chosen || !both) {
            add_to(next[places.rest_of(marks)], value, 0);
        }
        if (edges_chosen && neither && a != b) {
            Marks matched = marks;
            matched[a] = 1;
            matched[b] = 1;
            add_to(next[places.rest_of(matched)], value, 1);
        }
    };
    return sweep<Marks>(g, budget, Coefficients{whole(1)}, appear, cross).transform([](const Values& values) {
        Coefficients all;
        for (const Coefficients& value : values | std::views::values) {
            add_to(all, value, 0);
        }
        return all;
    });
}

}  // namespace

auto component_polynomial(const Graph& g, std::uint64_t state_budget) -> Result<PlaneCoefficients> {
    return components_sum(g, EdgeFactor::variable, state_budget).transform([&](PlaneCoefficients p) {
        p.resize(g.vertex_count() + 1);
        for (Coefficients& entry : p) {
            entry.resize(g.edge_count() + 1);
        }
        return p;
    });
}

auto tutte_polynomial(const Graph& g, std::uint64_t state_budget) -> Result<PlaneCoefficients> {
    const std::size_t n = g.vertex_count();
    return zip_results(components_sum(g, EdgeFactor::variable, state_budget), connected_components(g)).transform(unpacked([&](const PlaneCoefficients& p, const Components& c) {
        // The set A of j edges with i components gives (x - 1)^(i - c) (y - 1)^(i + j - n).
        const std::size_t rank = n - c.count;
        const std::size_t nullity = g.edge_count() - rank;
        const auto xs = powers_of_less_one(rank);
        const auto ys = powers_of_less_one(nullity);
        PlaneCoefficients out(rank + 1, Coefficients(nullity + 1));
        for (std::size_t k = 0; k <= rank; ++k) {
            // For each power of x - 1 a polynomial in y first.
            Coefficients in_y(nullity + 1);
            const std::size_t i = c.count + k;
            if (i >= p.size()) {
                continue;
            }
            for (std::size_t j = 0; j < p[i].size(); ++j) {
                if (!p[i][j].is_zero()) {
                    const std::size_t excess = i + j - n;  // j edges leave at least n - j components
                    for (const auto& [entry, factor] : std::views::zip(in_y, ys[excess])) {
                        entry = entry.add(factor.multiply(p[i][j]));
                    }
                }
            }
            for (const auto& [row, factor] : std::views::zip(out, xs[k])) {
                for (const auto& [entry, term] : std::views::zip(row, in_y)) {
                    entry = entry.add(term.multiply(factor));
                }
            }
        }
        return out;
    }));
}

auto value_at(const Coefficients& p, const BigInt& x) -> BigInt {
    return std::ranges::fold_left(p | std::views::reverse, BigInt{}, [&](const BigInt& sum, const BigInt& c) { return sum.multiply(x).add(c); });
}
auto value_at(const PlaneCoefficients& p, const BigInt& x, const BigInt& y) -> BigInt {
    return std::ranges::fold_left(p | std::views::reverse, BigInt{}, [&](const BigInt& sum, const Coefficients& row) { return sum.multiply(x).add(value_at(row, y)); });
}

auto chromatic_polynomial(const Graph& g, std::uint64_t state_budget) -> Result<Coefficients> {
    return components_sum(g, EdgeFactor::minus_one, state_budget).transform([&](const PlaneCoefficients& p) { return flattened(p, 0, g.vertex_count() + 1); });
}

auto flow_polynomial(const Graph& g, std::uint64_t state_budget) -> Result<Coefficients> {
    // The sum over A of (-1)^(|E| - |A|) q^(|A| - n + k(A)).
    return zip_results(components_sum(g, EdgeFactor::minus_q, state_budget), connected_components(g)).transform(unpacked([&](const PlaneCoefficients& p, const Components& c) {
        Coefficients out = flattened(p, g.vertex_count(), g.edge_count() + c.count + 1 - g.vertex_count());
        if (g.edge_count() % 2 == 1) {
            for (BigInt& entry : out) {
                entry = entry.negate();
            }
        }
        return out;
    }));
}

auto reliability_polynomial(const Graph& g, std::uint64_t state_budget) -> Result<Coefficients> {
    return require(g.vertex_count() > 0).and_then([&] { return component_polynomial(g, state_budget); }).transform([&](const PlaneCoefficients& p) {
        // The sum over the sets of j edges that connect everything of p^j (1 - p)^(|E| - j).
        Coefficients out(g.edge_count() + 1);
        Coefficients others{whole(1)};  // (1 - p)^(|E| - j), for j from |E| down
        const std::span<const BigInt> connected(p[1]);
        for (std::size_t missing = 0; missing <= g.edge_count(); ++missing) {
            const std::size_t j = g.edge_count() - missing;
            for (const auto& [entry, factor] : std::views::zip(out | std::views::drop(j), others)) {
                entry = entry.add(factor.multiply(connected[j]));
            }
            Coefficients next;
            add_to(next, others, 0);
            add_to(next, others, 1, true);
            others = std::move(next);
        }
        return out;
    });
}

auto matching_counts(const Graph& g, std::uint64_t state_budget) -> Result<Coefficients> {
    return marked_sum(g, true, state_budget).transform([&](Coefficients p) {
        p.resize(g.vertex_count() / 2 + 1);
        return p;
    });
}

auto matching_polynomial(const Graph& g, std::uint64_t state_budget) -> Result<Coefficients> {
    return matching_counts(g, state_budget).transform([&](const Coefficients& counts) {
        Coefficients out(g.vertex_count() + 1);
        for (std::size_t k = 0; k < counts.size(); ++k) {
            const std::size_t power = g.vertex_count() - 2 * k;
            out[power] = k % 2 == 0 ? counts[k] : counts[k].negate();
        }
        return out;
    });
}

auto independence_polynomial(const Graph& g, std::uint64_t state_budget) -> Result<Coefficients> {
    return marked_sum(g, false, state_budget).transform([&](Coefficients p) {
        // A vertex without edges is in the set or not: a factor 1 + x.
        for (std::size_t i = 0; i < without_edges(g); ++i) {
            const Coefficients old = p;
            add_to(p, old, 1);
        }
        p.resize(g.vertex_count() + 1);
        return p;
    });
}

}  // namespace nimblecas::graph_polynomials
