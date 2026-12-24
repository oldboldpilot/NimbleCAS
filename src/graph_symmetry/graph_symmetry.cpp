// NimbleCAS symmetry of graphs: individualization and refinement.
//
// B. D. McKay and A. Piperno, "Practical graph isomorphism, II", J. Symbolic Computation 60 (2014).
// @author Olumuyiwa Oluwasanmi

module nimblecas.graph_symmetry;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.graph;
import nimblecas.permutation_group;

namespace nimblecas::graph_symmetry {
namespace {

using Number = std::uint32_t;
constexpr std::size_t kMaxVertices = 4096;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}

// What joins a vertex to another one: the edges in both directions, as a number that only depends
// on the kinds that occur in the graph.
struct Tie {
    Number to;
    Number kind;
    [[nodiscard]] auto operator<=>(const Tie&) const = default;
};
using Ties = std::vector<std::vector<Tie>>;  // sorted

// A graph with colours 0, 1, ... for the vertices and ties between them.
struct Structure {
    Ties ties;
    std::vector<Number> colour;
};

using Weights = std::vector<std::int64_t>;

// The rank of each key among the different ones.
template <class Key>
auto ranks(const std::vector<Key>& keys) -> std::vector<Number> {
    std::map<Key, Number> rank;
    for (const Key& k : keys) {
        rank.emplace(k, 0);
    }
    Number next = 0;
    for (Number& r : rank | std::views::values) {
        r = next++;
    }
    std::vector<Number> out;
    for (const Key& k : keys) {
        out.push_back(rank.at(k));
    }
    return out;
}

auto structure_of(const Graph& g, const SymmetryOptions& options) -> Structure {
    const std::size_t n = g.vertex_count();
    std::vector<Weights> loops(n);
    std::map<std::pair<Vertex, Vertex>, std::pair<Weights, Weights>> between;  // out and in
    for (const Edge& e : g.edges()) {
        const std::int64_t w = options.weights ? e.weight : 1;
        if (e.from == e.to) {
            loops[e.from].push_back(w);
            continue;
        }
        between[{e.from, e.to}].first.push_back(w);
        between[{e.to, e.from}].second.push_back(w);
        if (!g.is_directed()) {
            between[{e.from, e.to}].second.push_back(w);
            between[{e.to, e.from}].first.push_back(w);
        }
    }
    std::vector<std::pair<Weights, Weights>> kinds;
    for (auto& [out, in] : between | std::views::values) {
        std::ranges::sort(out);
        std::ranges::sort(in);
        kinds.emplace_back(out, in);
    }
    Structure s;
    s.ties.resize(n);
    for (const auto& [ends, kind] : std::views::zip(between | std::views::keys, ranks(kinds))) {
        s.ties[ends.first].push_back({static_cast<Number>(ends.second), kind});
    }
    std::vector<std::pair<std::size_t, Weights>> colours;
    for (Vertex v = 0; v < n; ++v) {
        std::ranges::sort(loops[v]);
        colours.emplace_back(options.colours.empty() ? 0 : options.colours[v], loops[v]);
    }
    s.colour = ranks(colours);
    return s;
}

// Vertices with the same ties to all others can be exchanged. They are replaced by one of them,
// which has their number as a part of its colour.
struct Condensed {
    Structure structure;
    std::vector<std::vector<Vertex>> members;  // of each of its vertices
};
auto condense(const Structure& s) -> Condensed {
    const std::size_t n = s.ties.size();
    std::vector<std::optional<std::size_t>> group(n);
    std::vector<std::vector<Vertex>> members;
    std::vector<Number> relation;  // inside a class: 0 none, otherwise the kind + 1
    const auto collect = [&](const auto& classes, Number inside) {
        for (const auto& vertices : classes | std::views::values) {
            if (vertices.size() > 1) {
                for (const Vertex v : vertices) {
                    group[v] = members.size();
                }
                members.push_back(vertices);
                relation.push_back(inside);
            }
        }
    };
    using Key = std::pair<Number, std::vector<Tie>>;
    std::map<Key, std::vector<Vertex>> apart;
    std::map<Number, std::map<Key, std::vector<Vertex>>> tied;
    for (Vertex v = 0; v < n; ++v) {
        apart[{s.colour[v], s.ties[v]}].push_back(v);
        std::set<Number> kinds;
        for (const Tie& t : s.ties[v]) {
            kinds.insert(t.kind);
        }
        // Long lists of kinds make this quadratic, and such vertices have hardly any equals.
        if (kinds.size() > 4) {
            continue;
        }
        for (const Number kind : kinds) {
            auto closed = s.ties[v];
            const Tie self{static_cast<Number>(v), kind};
            closed.insert(std::ranges::lower_bound(closed, self), self);
            tied[kind][{s.colour[v], std::move(closed)}].push_back(v);
        }
    }
    collect(apart, 0);
    for (const auto& [kind, classes] : tied) {
        collect(classes, kind + 1);
    }
    for (Vertex v = 0; v < n; ++v) {
        if (!group[v]) {
            group[v] = members.size();
            members.push_back({v});
            relation.push_back(0);
        }
    }
    Condensed c;
    std::vector<std::tuple<Number, Number, std::size_t>> colours;
    c.structure.ties.resize(members.size());
    for (std::size_t i = 0; i < members.size(); ++i) {
        const Vertex v = members[i].front();
        colours.emplace_back(s.colour[v], relation[i], members[i].size());
        for (const Tie& t : s.ties[v]) {
            const std::size_t j = *group[t.to];
            if (j != i && members[j].front() == t.to) {
                c.structure.ties[i].push_back({static_cast<Number>(j), t.kind});
            }
        }
        std::ranges::sort(c.structure.ties[i]);
    }
    c.structure.colour = ranks(colours);
    c.members = std::move(members);
    return c;
}

auto mix(std::uint64_t h, std::uint64_t x) -> std::uint64_t {
    h ^= x + 0x9e3779b97f4a7c15U + (h << 6U) + (h >> 2U);
    h *= 0xbf58476d1ce4e5b9U;
    return h ^ (h >> 31U);
}

// Cells of vertices in an order; a cell has the name of its first place.
struct Partition {
    std::vector<Number> order;
    std::vector<Number> place;   // of each vertex
    std::vector<Number> cell;    // of each vertex
    std::vector<Number> length;  // of the cell that begins at a place
    std::size_t cells{};

    [[nodiscard]] auto is_discrete() const -> bool { return cells == order.size(); }
    [[nodiscard]] auto members(Number start) const -> std::span<const Number> {
        return std::span<const Number>(order).subspan(start, length[start]);
    }
};

class Refiner {
public:
    explicit Refiner(const Structure& s) : s_(s), signature_(s.ties.size()), waiting_(s.ties.size(), 0) {}

    [[nodiscard]] auto begin() -> std::pair<Partition, std::uint64_t> {
        const std::size_t n = s_.ties.size();
        Partition p;
        p.order.resize(n);
        p.place.resize(n);
        p.cell.resize(n);
        p.length.resize(n);
        std::ranges::iota(p.order, Number{0});
        std::ranges::stable_sort(p.order, {}, [&](Number v) { return s_.colour[v]; });
        std::deque<Number> queue;
        std::uint64_t trace = n;
        for (Number at = 0; at < n;) {
            Number end = at;
            const Number colour = s_.colour[p.order[at]];
            while (end < n && s_.colour[p.order[end]] == colour) {
                p.place[p.order[end]] = end;
                p.cell[p.order[end]] = at;
                ++end;
            }
            p.length[at] = end - at;
            ++p.cells;
            push(queue, at);
            trace = mix(trace, at);
            at = end;
        }
        trace = refine(p, std::move(queue), trace);
        return {std::move(p), trace};
    }

    // v alone in front of the rest of its cell.
    auto separate(Partition& p, Number v) -> std::uint64_t {
        const Number start = p.cell[v];
        const Number first = p.order[start];
        const Number old = p.place[v];
        std::swap(p.order[start], p.order[old]);
        p.place[v] = start;
        p.place[first] = old;
        const Number rest = start + 1;
        p.length[rest] = p.length[start] - 1;
        p.length[start] = 1;
        for (const Number u : p.members(rest)) {
            p.cell[u] = rest;
        }
        ++p.cells;
        std::deque<Number> queue;
        push(queue, start);
        return refine(p, std::move(queue), mix(start, p.length[rest]));
    }

private:
    auto push(std::deque<Number>& queue, Number start) -> void {
        if (std::exchange(waiting_[start], std::uint8_t{1}) == 0) {
            queue.push_back(start);
        }
    }

    // Splits cells until all vertices of a cell have the same ties to every cell. The value depends
    // only on the shape of what happens, not on the names of the vertices.
    auto refine(Partition& p, std::deque<Number> queue, std::uint64_t trace) -> std::uint64_t {
        std::vector<Number> touched;
        while (!queue.empty()) {
            const Number splitter = queue.front();
            queue.pop_front();
            waiting_[splitter] = 0;
            if (p.is_discrete()) {
                continue;  // to leave no marks; the certificate compares the rest
            }
            touched.clear();
            for (const Number w : p.members(splitter)) {
                for (const Tie& t : s_.ties[w]) {
                    if (signature_[t.to].empty()) {
                        touched.push_back(t.to);
                    }
                    signature_[t.to].push_back(t.kind);
                }
            }
            std::set<Number> cells;
            for (const Number v : touched) {
                std::ranges::sort(signature_[v]);
                cells.insert(p.cell[v]);
            }
            for (const Number c : cells) {
                trace = split(p, c, queue, mix(trace, c));
            }
            for (const Number v : touched) {
                signature_[v].clear();
            }
        }
        return trace;
    }

    auto split(Partition& p, Number start, std::deque<Number>& queue, std::uint64_t trace) -> std::uint64_t {
        const auto hash = [&](Number v) {
            return std::ranges::fold_left(signature_[v], std::uint64_t{signature_[v].size()}, [](std::uint64_t h, Number k) { return mix(h, k); });
        };
        const Number size = p.length[start];
        if (size == 1) {
            return mix(trace, hash(p.order[start]));
        }
        const auto members = std::span(p.order).subspan(start, size);
        const auto& signs = signature_;
        std::ranges::sort(members, [&](Number a, Number b) { return signs[a] < signs[b]; });
        std::vector<Number> starts;
        Number before = members.front();
        for (Number at = 0; at < size; ++at) {
            const Number v = members[at];
            if (at == 0 || signs[v] != signs[before]) {
                starts.push_back(start + at);
                trace = mix(mix(trace, at), hash(v));
            }
            before = v;
            p.place[v] = start + at;
            p.cell[v] = starts.back();
        }
        if (starts.size() == 1) {
            return trace;
        }
        p.cells += starts.size() - 1;
        Number end = start + size;
        Number largest = starts.front();
        for (const Number at : starts | std::views::reverse) {
            p.length[at] = end - at;
            end = at;
        }
        for (const Number at : starts) {
            largest = p.length[at] > p.length[largest] ? at : largest;
        }
        // One part need not be looked at if the whole has been, or will be.
        const bool pending = waiting_[start] != 0;
        for (const Number at : starts) {
            if (pending || at != largest) {
                push(queue, at);
            }
        }
        return trace;
    }

    const Structure& s_;
    std::vector<std::vector<Number>> signature_;
    std::vector<std::uint8_t> waiting_;
};

class Orbits {
public:
    explicit Orbits(std::size_t n) : up_(n), size_(n, 1) { std::ranges::iota(up_, std::size_t{0}); }
    [[nodiscard]] auto root(std::size_t v) -> std::size_t {
        while (up_[v] != v) {
            up_[v] = up_[up_[v]];
            v = up_[v];
        }
        return v;
    }
    // The root is the least of the orbit.
    auto join(std::size_t a, std::size_t b) -> void {
        a = root(a);
        b = root(b);
        if (a != b) {
            const auto [low, high] = std::minmax(a, b);
            up_[high] = low;
            size_[low] += size_[high];
        }
    }
    template <class Images>
    auto join_images(const Images& images) -> void {
        for (std::size_t v = 0; v < images.size(); ++v) {
            join(v, images[v]);
        }
    }
    [[nodiscard]] auto size(std::size_t v) -> std::size_t { return size_[root(v)]; }

private:
    std::vector<std::size_t> up_;
    std::vector<std::size_t> size_;
};

using Map = std::vector<Number>;

struct Found {
    std::vector<Number> order;  // the canonical order of the vertices
    std::vector<Map> generators;
    BigInt order_of_group = BigInt::from_i64(1);
};

class Search {
public:
    Search(const Structure& s, std::uint64_t budget, std::uint64_t cost)
        : s_(s), refiner_(s), orbits_(s.ties.size()), budget_(std::min(budget, (std::uint64_t{1} << 36U) / std::max<std::uint64_t>(cost, 1))) {}

    [[nodiscard]] auto run() -> Result<Found> {
        auto [root, trace] = refiner_.begin();
        levels_.push_back(level_of(std::move(root), 0, trace));
        while (!levels_.empty()) {
            const std::size_t depth = levels_.size() - 1;
            Level& here = levels_.back();
            if (here.partition.is_discrete()) {
                leaf(depth);
                continue;
            }
            const auto next = choose(here, depth);
            if (!next) {
                if (depth <= with_first_) {
                    found_.order_of_group = found_.order_of_group.multiply(BigInt::from_i64(static_cast<std::int64_t>(orbits_.size(first_path_[depth]))));
                    with_first_ = depth;
                }
                with_best_ = std::min(with_best_, depth);
                levels_.pop_back();
                continue;
            }
            if (++nodes_ > budget_) {
                return std::unexpected(MathError::not_converged);
            }
            Partition finer = here.partition;
            const std::uint64_t mark = refiner_.separate(finer, *next);
            path_.resize(depth);
            path_.push_back(*next);
            with_first_ = std::min(with_first_, depth);
            with_best_ = std::min(with_best_, depth);
            Level level = level_of(std::move(finer), depth + 1, mark);
            level.like_first = here.like_first && (!first_ || same(first_traces_, depth + 1, mark));
            level.against_best = here.against_best;
            if (first_ && level.against_best == 0) {
                level.against_best = compare_best(depth + 1, mark);
            }
            if (level.like_first || level.against_best >= 0) {
                levels_.push_back(std::move(level));
            }
        }
        found_.order = std::move(best_order_);
        return std::move(found_);
    }

private:
    struct Level {
        Partition partition;
        std::vector<Number> cell;     // to choose from
        std::vector<Number> tried;
        std::uint64_t trace{};
        bool like_first{true};        // the traces so far are those of the first path
        int against_best{0};          // and how they compare with those of the best one
    };
    using Certificate = std::vector<std::vector<Tie>>;

    [[nodiscard]] auto level_of(Partition p, std::size_t depth, std::uint64_t trace) -> Level {
        Level level;
        level.trace = trace;
        traces_.resize(depth);
        traces_.push_back(trace);
        // The first of the smallest cells with more than one vertex.
        std::optional<Number> target;
        for (Number at = 0; at < p.order.size(); at += p.length[at]) {
            if (p.length[at] > 1 && (!target || p.length[at] < p.length[*target])) {
                target = at;
            }
        }
        if (target) {
            level.cell.assign_range(p.members(*target));
            std::ranges::sort(level.cell);
        }
        level.partition = std::move(p);
        return level;
    }

    [[nodiscard]] static auto same(const std::vector<std::uint64_t>& traces, std::size_t depth, std::uint64_t mark) -> bool {
        return depth < traces.size() && traces[depth] == mark;
    }
    [[nodiscard]] auto compare_best(std::size_t depth, std::uint64_t mark) const -> int {
        if (depth >= best_traces_.size()) {
            return 1;
        }
        return mark == best_traces_[depth] ? 0 : (mark > best_traces_[depth] ? 1 : -1);
    }

    // A vertex of the cell that no known automorphism takes to one that was tried, among the
    // automorphisms that keep the vertices above.
    [[nodiscard]] auto choose(Level& here, std::size_t depth) -> std::optional<Number> {
        std::optional<Orbits> own;
        if (first_ && depth > with_first_) {
            own.emplace(s_.ties.size());
            const auto above = std::span(path_).first(depth);
            for (const Map& g : found_.generators) {
                if (std::ranges::all_of(above, [&](Number v) { return g[v] == v; })) {
                    own->join_images(g);
                }
            }
        }
        Orbits& orbits = own ? *own : orbits_;
        std::set<std::size_t> done;
        for (const Number v : here.tried) {
            done.insert(orbits.root(v));
        }
        for (const Number v : here.cell) {
            if (!done.contains(orbits.root(v))) {
                here.tried.push_back(v);
                return v;
            }
        }
        return std::nullopt;
    }

    [[nodiscard]] auto certificate(const Partition& p) const -> Certificate {
        Certificate out;
        out.reserve(p.order.size());
        for (const Number v : p.order) {
            auto& row = out.emplace_back(s_.ties[v]);
            for (Tie& t : row) {
                t.to = p.place[t.to];
            }
            std::ranges::sort(row);
        }
        return out;
    }

    auto add_generator(const std::vector<Number>& from, const std::vector<Number>& to) -> void {
        Map g(from.size());
        for (const auto& [a, b] : std::views::zip(from, to)) {
            g[a] = b;
        }
        orbits_.join_images(g);
        found_.generators.push_back(std::move(g));
    }

    auto leaf(std::size_t depth) -> void {
        const Level level = std::move(levels_.back());
        const auto& order = level.partition.order;
        auto now = certificate(level.partition);
        if (!first_) {
            first_ = true;
            first_path_ = best_path_ = path_;
            first_traces_ = best_traces_ = traces_;
            first_order_ = best_order_ = order;
            best_certificate_ = first_certificate_ = std::move(now);
            with_first_ = with_best_ = depth == 0 ? 0 : depth - 1;
            levels_.pop_back();
            return;
        }
        if (level.like_first && depth + 1 == first_traces_.size() && now == first_certificate_) {
            add_generator(first_order_, order);
            levels_.resize(with_first_ + 1);
            return;
        }
        int against = level.against_best;
        if (against == 0) {
            against = depth + 1 < best_traces_.size() ? -1 : (now > best_certificate_ ? 1 : (now < best_certificate_ ? -1 : 0));
        }
        if (against == 0) {
            add_generator(best_order_, order);
            levels_.resize(with_best_ + 1);
            return;
        }
        levels_.pop_back();
        if (against > 0) {
            best_path_ = path_;
            best_traces_ = traces_;
            best_order_ = order;
            best_certificate_ = std::move(now);
            with_best_ = depth == 0 ? 0 : depth - 1;
            for (Level& above : levels_) {
                above.against_best = 0;
            }
        }
    }

    const Structure& s_;
    Refiner refiner_;
    Orbits orbits_;  // of all automorphisms found; those found below the first path keep it
    std::uint64_t budget_;
    std::uint64_t nodes_{};
    std::vector<Level> levels_;
    std::vector<Number> path_;           // the vertices singled out
    std::vector<std::uint64_t> traces_;  // one more than those
    bool first_{false};
    std::size_t with_first_{};  // the depth where the first path and the current one part
    std::size_t with_best_{};
    std::vector<Number> first_path_;
    std::vector<Number> best_path_;
    std::vector<std::uint64_t> first_traces_;
    std::vector<std::uint64_t> best_traces_;
    std::vector<Number> first_order_;
    std::vector<Number> best_order_;
    Certificate first_certificate_;
    Certificate best_certificate_;
    Found found_;
};

struct Solved {
    std::vector<Vertex> order;
    std::vector<std::vector<Vertex>> generators;
    BigInt group_order;
};

auto solve(const Graph& g, const SymmetryOptions& options) -> Result<Solved> {
    const std::size_t n = g.vertex_count();
    return require(n <= kMaxVertices, MathError::not_implemented)
        .and_then([&] { return require(options.colours.empty() || options.colours.size() == n); })
        .and_then([&]() -> Result<Solved> {
            if (n == 0) {
                return Solved{.order = {}, .generators = {}, .group_order = BigInt::from_i64(1)};
            }
            const Condensed c = condense(structure_of(g, options));
            return Search(c.structure, options.node_budget, n + g.edge_count()).run().transform([&](Found f) {
                Solved out{.order = {}, .generators = {}, .group_order = std::move(f.order_of_group)};
                for (const Number i : f.order) {
                    out.order.append_range(c.members[i]);
                }
                const std::vector<Vertex> identity(std::from_range, std::views::iota(Vertex{0}, n));
                for (const auto& members : c.members) {
                    for (std::size_t i = 1; i < members.size(); ++i) {
                        auto swapped = identity;
                        const std::size_t before = i - 1;
                        std::swap(swapped[members[before]], swapped[members[i]]);
                        out.generators.push_back(std::move(swapped));
                        out.group_order = out.group_order.multiply(BigInt::from_i64(static_cast<std::int64_t>(i + 1)));
                    }
                }
                for (const Map& map : f.generators) {
                    auto lifted = identity;
                    for (std::size_t i = 0; i < map.size(); ++i) {
                        for (const auto& [a, b] : std::views::zip(c.members[i], c.members[map[i]])) {
                            lifted[a] = b;
                        }
                    }
                    out.generators.push_back(std::move(lifted));
                }
                return out;
            });
        });
}

auto edge_key(const Graph& g, Vertex u, Vertex v) -> std::pair<Vertex, Vertex> {
    return g.is_directed() || u <= v ? std::pair{u, v} : std::pair{v, u};
}

}  // namespace

auto canonical_form(const Graph& g, const SymmetryOptions& options) -> Result<CanonicalForm> {
    return solve(g, options).and_then([&](const Solved& s) {
        CanonicalForm c;
        c.name.resize(g.vertex_count());
        for (std::size_t i = 0; i < s.order.size(); ++i) {
            c.name[s.order[i]] = i;
            if (!options.colours.empty()) {
                c.colours.push_back(options.colours[s.order[i]]);
            }
        }
        std::vector<Edge> edges;
        for (const Edge& e : g.edges()) {
            const auto [u, v] = edge_key(g, c.name[e.from], c.name[e.to]);
            edges.push_back({u, v, options.weights ? e.weight : 1});
        }
        std::ranges::sort(edges, {}, [](const Edge& e) { return std::tuple{e.from, e.to, e.weight}; });
        return Graph::make(g.vertex_count(), std::move(edges), g.is_directed() ? Directedness::directed : Directedness::undirected).transform([&](Graph h) {
            c.graph = std::move(h);
            return std::move(c);
        });
    });
}

auto isomorphism(const Graph& g, const Graph& h, const SymmetryOptions& options, std::span<const std::size_t> colours_of_h) -> Result<std::optional<std::vector<Vertex>>> {
    using Answer = std::optional<std::vector<Vertex>>;
    SymmetryOptions other = options;
    other.colours.assign_range(colours_of_h);
    return require(g.is_directed() == h.is_directed() && options.colours.empty() == colours_of_h.empty() && (colours_of_h.empty() || (options.colours.size() == g.vertex_count() && colours_of_h.size() == h.vertex_count())))
        .and_then([&] { return require(std::max(g.vertex_count(), h.vertex_count()) <= kMaxVertices, MathError::not_implemented); })
        .and_then([&]() -> Result<Answer> {
            if (g.vertex_count() != h.vertex_count() || g.edge_count() != h.edge_count()) {
                return Answer{};
            }
            return canonical_form(g, options).and_then([&](const CanonicalForm& a) {
                return canonical_form(h, other).transform([&](const CanonicalForm& b) -> Answer {
                    if (a.graph != b.graph || a.colours != b.colours) {
                        return std::nullopt;
                    }
                    std::vector<Vertex> old(b.name.size());
                    for (Vertex v = 0; v < b.name.size(); ++v) {
                        old[b.name[v]] = v;
                    }
                    std::vector<Vertex> image;
                    for (const Vertex v : a.name) {
                        image.push_back(old[v]);
                    }
                    return image;
                });
            });
        });
}

auto automorphisms(const Graph& g, const SymmetryOptions& options) -> Result<Symmetries> {
    return solve(g, options).transform([&](Solved s) {
        Orbits orbits(g.vertex_count());
        for (const auto& map : s.generators) {
            orbits.join_images(map);
        }
        Symmetries out{.generators = std::move(s.generators), .order = std::move(s.group_order), .orbit = {}};
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            out.orbit.push_back(orbits.root(v));
        }
        return out;
    });
}

auto automorphism_group(const Graph& g, const SymmetryOptions& options) -> Result<permgroup::Group> {
    return require(g.vertex_count() <= permgroup::kMaxGroupPoints, MathError::overflow)
        .and_then([&] { return automorphisms(g, options); })
        .and_then([](const Symmetries& s) {
            return try_transform(s.generators, [](const std::vector<Vertex>& map) {
                return permgroup::Permutation::make({std::from_range, map | std::views::transform([](Vertex v) { return static_cast<permgroup::Point>(v); })});
            });
        })
        .and_then([&](std::vector<permgroup::Permutation> generators) { return permgroup::Group::make(g.vertex_count(), std::move(generators)); });
}

auto edge_orbits(const Graph& g, const SymmetryOptions& options) -> Result<std::vector<EdgeId>> {
    return automorphisms(g, options).transform([&](const Symmetries& s) {
        // Edges with the same ends and the same weight can be exchanged; those with other weights cannot, if
        // weights count.
        std::map<std::tuple<Vertex, Vertex, std::int64_t>, EdgeId> first;
        const auto key = [&](Vertex u, Vertex v, std::int64_t weight) {
            const auto [a, b] = edge_key(g, u, v);
            return std::tuple{a, b, options.weights ? weight : 1};
        };
        Orbits orbits(g.edge_count());
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            const Edge& e = g.edges()[id];
            orbits.join(id, first.try_emplace(key(e.from, e.to, e.weight), id).first->second);
        }
        for (const auto& map : s.generators) {
            for (EdgeId id = 0; id < g.edge_count(); ++id) {
                const Edge& e = g.edges()[id];
                orbits.join(id, first.at(key(map[e.from], map[e.to], e.weight)));
            }
        }
        std::vector<EdgeId> out;
        for (EdgeId id = 0; id < g.edge_count(); ++id) {
            out.push_back(orbits.root(id));
        }
        return out;
    });
}

auto transitivity(const Graph& g, const SymmetryOptions& options) -> Result<Transitivity> {
    const std::size_t n = g.vertex_count();
    return require(n <= 512, MathError::not_implemented).and_then([&] { return automorphisms(g, options); }).and_then([&](const Symmetries& s) {
        return edge_orbits(g, options).transform([&](const std::vector<EdgeId>& edges) {
            Transitivity t;
            const auto zero = [](std::size_t root) { return root == 0; };
            t.vertices = std::ranges::all_of(s.orbit, zero);
            t.edges = std::ranges::all_of(edges, zero);

            Orbits pairs(n * n);
            const auto pair = [n](Vertex u, Vertex v) { return u * n + v; };
            for (const auto& map : s.generators) {
                for (Vertex u = 0; u < n; ++u) {
                    for (Vertex v = 0; v < n; ++v) {
                        pairs.join(pair(u, v), pair(map[u], map[v]));
                    }
                }
            }
            // The multiset of weights of the edges is the same in an orbit of pairs, so an edge-transitive
            // graph has equal weights where they count.
            std::set<std::size_t> arcs;
            for (const Edge& e : g.edges()) {
                arcs.insert(pairs.root(pair(e.from, e.to)));
                if (!g.is_directed()) {
                    arcs.insert(pairs.root(pair(e.to, e.from)));
                }
            }
            t.arcs = arcs.size() <= 1 && t.edges;

            std::vector<std::vector<Vertex>> onward(n);
            for (const Edge& e : g.edges()) {
                onward[e.from].push_back(e.to);
                if (!g.is_directed()) {
                    onward[e.to].push_back(e.from);
                }
            }
            std::map<std::size_t, std::set<std::size_t>> roots;  // by distance; n: no way
            for (Vertex u = 0; u < n; ++u) {
                std::vector<std::size_t> distance(n, n);
                distance[u] = 0;
                std::vector<Vertex> reached{u};
                for (std::size_t i = 0; i < reached.size(); ++i) {
                    const Vertex v = reached[i];
                    for (const Vertex w : onward[v]) {
                        if (distance[w] == n) {
                            distance[w] = distance[v] + 1;
                            reached.push_back(w);
                        }
                    }
                }
                for (Vertex v = 0; v < n; ++v) {
                    roots[distance[v]].insert(pairs.root(pair(u, v)));
                }
            }
            t.distances = std::ranges::all_of(roots | std::views::values, [](const auto& r) { return r.size() == 1; });
            return t;
        });
    });
}

auto cayley_graph(const permgroup::Group& group, std::span<const permgroup::Permutation> steps) -> Result<Graph> {
    const std::set<permgroup::Permutation> different(std::from_range, steps);
    const bool fine = different.size() == steps.size() && std::ranges::all_of(steps, [&](const auto& s) { return group.contains(s) && !s.is_identity(); });
    const bool both = std::ranges::all_of(steps, [&](const auto& s) { return different.contains(s.inverse()); });
    return require(fine).and_then([&] { return group.elements(); }).and_then([&](const std::vector<permgroup::Permutation>& all) {
        std::vector<Edge> edges;
        const auto add_steps_from = [&](std::size_t i) {
            return try_for_each(std::views::iota(std::size_t{0}, steps.size()), [&](std::size_t k) {
                       return all[i].then(steps[k]).transform([&](const permgroup::Permutation& product) {
                           const auto j = static_cast<std::size_t>(std::ranges::distance(all.begin(), std::ranges::lower_bound(all, product)));
                           if (!both) {
                               edges.push_back({i, j, static_cast<std::int64_t>(k + 1)});
                           } else if (i < j) {
                               edges.push_back({i, j});
                           }
                       });
                   })
                .and_then([&] { return require(edges.size() <= Graph::kMaxEdges, MathError::not_implemented); });
        };
        return try_for_each(std::views::iota(std::size_t{0}, all.size()), add_steps_from).and_then([&] {
            return Graph::make(all.size(), std::move(edges), both ? Directedness::undirected : Directedness::directed);
        });
    });
}

}  // namespace nimblecas::graph_symmetry
