// NimbleCAS planar graphs: faces, duals, triangulation and straight-line drawings.
// @author Olumuyiwa Oluwasanmi

module nimblecas.planar_graphs;

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.sparse_solvers;
import nimblecas.stationary;

namespace nimblecas::planar_graphs {
namespace {

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}

// Half of an edge: dart 2 e leaves edge e at `from`, dart 2 e + 1 at `to`.
using Dart = std::size_t;
auto twin(Dart d) -> Dart { return d ^ 1U; }

// A rotation as linked rings of darts, so that edges can be put in at a corner.
class Embedding {
public:
    static auto make(const Graph& g, const Rotation& rotation) -> Result<Embedding> {
        Embedding m;
        m.first_.resize(g.vertex_count());
        for (const Edge& e : g.edges()) {
            m.origin_.push_back(e.from);
            m.origin_.push_back(e.to);
        }
        m.clockwise_.resize(m.origin_.size());
        m.back_.resize(m.origin_.size());
        std::vector<std::uint8_t> seen(m.origin_.size(), 0);
        if (g.is_directed() || rotation.size() != g.vertex_count()) {
            return std::unexpected(MathError::domain_error);
        }
        std::size_t placed = 0;
        for (Vertex v = 0; v < rotation.size(); ++v) {
            for (const EdgeId e : rotation[v]) {
                if (e >= g.edge_count()) {
                    return std::unexpected(MathError::domain_error);
                }
                Dart d = 2 * e;
                if (m.origin_[d] != v || seen[d] != 0) {
                    d = twin(d);  // the other end, or the second end of a loop
                }
                if (m.origin_[d] != v || seen[d] != 0) {
                    return std::unexpected(MathError::domain_error);
                }
                seen[d] = 1;
                ++placed;
                m.append(v, d);
            }
        }
        return require(placed == m.origin_.size()).transform([&] { return std::move(m); });
    }

    [[nodiscard]] auto darts() const -> std::size_t { return origin_.size(); }
    [[nodiscard]] auto origin(Dart d) const -> Vertex { return origin_[d]; }
    [[nodiscard]] auto head(Dart d) const -> Vertex { return origin_[twin(d)]; }
    [[nodiscard]] auto clockwise(Dart d) const -> Dart { return clockwise_[d]; }
    // The dart after d around the face on its left.
    [[nodiscard]] auto next(Dart d) const -> Dart { return clockwise_[twin(d)]; }
    [[nodiscard]] auto first(Vertex v) const -> std::optional<Dart> { return first_[v]; }

    // The darts around each face, faces and walks beginning with the smallest dart.
    [[nodiscard]] auto face_darts() const -> std::vector<std::vector<Dart>> {
        std::vector<std::vector<Dart>> out;
        std::vector<std::uint8_t> seen(darts(), 0);
        for (Dart start = 0; start < darts(); ++start) {
            if (seen[start] == 0) {
                out.emplace_back();
                for (Dart d = start; seen[d] == 0; d = next(d)) {
                    seen[d] = 1;
                    out.back().push_back(d);
                }
            }
        }
        return out;
    }

    // With b = next(a): an edge from the head of b to the origin of a that cuts off the corner
    // between them. Its dart follows b now; the twin takes the place of a, b in the rest of the face.
    auto cut_corner(Dart a, Dart b) -> Dart {
        const Dart c = fresh(head(b), origin(a));
        insert_after(twin(b), c);
        insert_after(back_[a], twin(c));
        return c;
    }
    // An edge between two components.
    auto bridge(Vertex u, Vertex v) -> void {
        const Dart d = fresh(u, v);
        append(u, d);
        append(v, twin(d));
    }

private:
    auto fresh(Vertex u, Vertex v) -> Dart {
        const Dart d = darts();
        origin_.push_back(u);
        origin_.push_back(v);
        clockwise_.resize(d + 2);
        back_.resize(d + 2);
        return d;
    }
    auto insert_after(Dart at, Dart d) -> void {
        const Dart after = clockwise_[at];
        clockwise_[at] = d;
        back_[d] = at;
        clockwise_[d] = after;
        back_[after] = d;
    }
    auto append(Vertex v, Dart d) -> void {
        if (first_[v]) {
            insert_after(back_[*first_[v]], d);
        } else {
            first_[v] = d;
            clockwise_[d] = d;
            back_[d] = d;
        }
    }

    std::vector<Vertex> origin_;
    std::vector<Dart> clockwise_;
    std::vector<Dart> back_;
    std::vector<std::optional<Dart>> first_;
};

using Pairs = std::set<std::pair<Vertex, Vertex>>;
auto pair_of(Vertex u, Vertex v) -> std::pair<Vertex, Vertex> { return {std::min(u, v), std::max(u, v)}; }

// One edge for each pair of joined vertices.
auto without_repetitions(const Graph& g) -> Result<Graph> {
    Pairs seen;
    std::vector<Edge> edges;
    for (const Edge& e : g.edges()) {
        if (e.from != e.to && seen.insert(pair_of(e.from, e.to)).second) {
            edges.push_back(e);
        }
    }
    return Graph::make(g.vertex_count(), std::move(edges));
}

// The embedding of a simple planar graph; the darts of new edges come after those of the graph.
auto embedding_of(const Graph& simple) -> Result<Embedding> {
    return planarity(simple).and_then([&](const Planarity& p) {
        return require(p.planar).and_then([&] { return Embedding::make(simple, p.rotation); });
    });
}

// Adds edges until every face is a triangle, for at least three vertices, and returns a dart that
// was on the longest face.
auto triangulate(Embedding& m, const Components& components) -> Dart {
    std::vector<std::uint8_t> joined(components.count, 0);
    std::optional<Vertex> last;
    for (Vertex v = 0; v < components.label.size(); ++v) {
        if (std::exchange(joined[components.label[v]], std::uint8_t{1}) == 0) {
            if (last) {
                m.bridge(*last, v);
            }
            last = v;
        }
    }
    Pairs pairs;
    for (Dart d = 0; d < m.darts(); d += 2) {
        pairs.insert(pair_of(m.origin(d), m.head(d)));
    }
    const auto cut = [&](Dart a, Dart b) {
        pairs.insert(pair_of(m.origin(a), m.head(b)));
        return twin(m.cut_corner(a, b));
    };
    const auto all = m.face_darts();
    const Dart longest = std::ranges::max_element(all, {}, &std::vector<Dart>::size)->front();
    std::vector<std::size_t> visited(components.label.size(), all.size());
    for (std::size_t face = 0; face < all.size(); ++face) {
        // A vertex that the walk meets again separates the vertices before and after it, which are
        // therefore not joined yet.
        const Dart start = all[face].front();
        visited[m.origin(start)] = face;
        Dart a = start;
        for (Dart b = m.next(a); b != start; b = m.next(a)) {
            a = std::exchange(visited[m.origin(b)], face) == face ? cut(a, b) : b;
        }
        // Now the vertices of the walk differ. Of two chords that cross inside, at most one can be
        // an edge outside.
        a = start;
        Dart b = m.next(a);
        while (m.next(m.next(b)) != a) {
            a = pairs.contains(pair_of(m.origin(a), m.head(b))) ? b : cut(a, b);
            b = m.next(a);
        }
    }
    return longest;
}

// The vertices of a triangulation from the third on, each with its neighbours among those before
// it, from left to right: they are a path of the outer face of what was there before.
struct Added {
    Vertex vertex;
    std::vector<Vertex> below;
};
auto canonical_order(const Embedding& m, std::size_t n, Dart outer) -> std::vector<Added> {
    // Around the outer face: right, left, top.
    const Vertex right = m.origin(outer);
    const Vertex left = m.head(outer);
    const Vertex top = m.head(m.next(outer));
    enum class Status : std::uint8_t { inside, contour, removed };
    std::vector<Status> status(n, Status::inside);
    std::vector<Vertex> before(n, left);
    std::vector<Vertex> after(n, right);
    std::vector<Dart> onward(n, 0);  // for each vertex of the contour the dart to the one after it
    std::vector<std::size_t> chords(n, 0);
    status[left] = status[right] = status[top] = Status::contour;
    after[left] = top;
    before[right] = top;
    onward[left] = m.next(outer);
    onward[top] = m.next(onward[left]);
    std::vector<Vertex> ready{top};
    std::vector<Added> out;
    const auto look = [&](Vertex v) {
        if (v != left && v != right && status[v] == Status::contour && chords[v] == 0) {
            ready.push_back(v);
        }
    };
    while (!ready.empty()) {
        const Vertex v = ready.back();
        ready.pop_back();
        if (status[v] != Status::contour || chords[v] != 0) {
            continue;
        }
        status[v] = Status::removed;
        const Vertex l = before[v];
        const Vertex r = after[v];
        std::vector<Dart> spokes{onward[v]};  // clockwise from r to l, through the inside
        while (m.head(spokes.back()) != l) {
            spokes.push_back(m.clockwise(spokes.back()));
        }
        std::ranges::reverse(spokes);
        Added added{.vertex = v, .below = {}};
        for (const Dart d : spokes) {
            added.below.push_back(m.head(d));
        }
        // The walk v -> w -> u around the triangle of two spokes has it on the left.
        for (const auto& [d, w, u] : std::views::zip(spokes, added.below, added.below | std::views::drop(1))) {
            after[w] = u;
            before[u] = w;
            onward[w] = m.next(d);
        }
        const std::span<const Vertex> fresh = std::span<const Vertex>(added.below).subspan(1, added.below.size() - 2);
        if (fresh.empty()) {  // the chord between l and r is on the contour now
            for (const Vertex u : {l, r}) {
                chords[u] -= std::min<std::size_t>(chords[u], 1);
            }
        }
        for (const Vertex u : fresh) {
            status[u] = Status::contour;
        }
        for (const Vertex u : fresh) {
            Dart d = onward[u];
            do {
                const Vertex w = m.head(d);
                if (status[w] == Status::contour && w != before[u] && w != after[u]) {
                    ++chords[u];
                    if (!std::ranges::contains(fresh, w)) {  // otherwise it is met from both ends
                        ++chords[w];
                    }
                }
                d = m.clockwise(d);
            } while (d != onward[u]);
        }
        look(l);
        look(r);
        std::ranges::for_each(fresh, look);
        out.push_back(std::move(added));
    }
    std::ranges::reverse(out);
    return out;
}

auto shift(const std::vector<Added>& order, Vertex left, Vertex right, std::size_t n) -> std::vector<GridPoint> {
    std::vector<GridPoint> at(n);
    std::vector<std::int64_t> offset(n, 0);  // from the one before on the contour, or from the parent
    std::vector<std::optional<Vertex>> under(n);
    std::vector<std::optional<Vertex>> onward(n);
    onward[left] = right;
    for (const auto& [v, below] : order) {
        const std::span<const Vertex> path(below);
        const Vertex first = path.front();
        const Vertex last = path.back();
        const auto rest = path.subspan(1);
        const Vertex second = rest.front();
        ++offset[second];
        ++offset[last];
        std::int64_t width = 0;
        for (const Vertex w : rest) {
            width += offset[w];
        }
        offset[v] = (width + at[last].y - at[first].y) / 2;
        at[v].y = (width + at[last].y + at[first].y) / 2;
        offset[last] = width - offset[v];
        if (rest.size() > 1) {
            offset[second] -= offset[v];
            under[v] = second;
            onward[*std::next(path.rbegin())].reset();
        }
        onward[first] = v;
        onward[v] = last;
    }
    std::vector<Vertex> stack{left};
    while (!stack.empty()) {
        const Vertex v = stack.back();
        stack.pop_back();
        for (const auto& child : {under[v], onward[v]}) {
            if (child) {
                at[*child].x = at[v].x + offset[*child];
                stack.push_back(*child);
            }
        }
    }
    return at;
}

struct Triangulation {
    Embedding embedding;
    Dart outer;
};
auto triangulation(const Graph& simple) -> Result<Triangulation> {
    return embedding_of(simple).and_then([&](Embedding m) {
        return connected_components(simple).transform([&](const Components& components) {
            const Dart outer = triangulate(m, components);
            return Triangulation{.embedding = std::move(m), .outer = outer};
        });
    });
}

using Places = std::vector<std::pair<double, double>>;

auto strictly_convex(const FaceWalk& face, const Places& at) -> bool {
    const std::size_t k = face.vertices.size();
    double turning = 0.0;
    for (std::size_t i = 0; i < k; ++i) {
        const std::size_t j = (i + 1) % k;
        const std::size_t l = (i + 2) % k;
        const auto [ax, ay] = at[face.vertices[i]];
        const auto [bx, by] = at[face.vertices[j]];
        const auto [cx, cy] = at[face.vertices[l]];
        const double cross = (bx - ax) * (cy - by) - (by - ay) * (cx - bx);
        const double dot = (bx - ax) * (cx - bx) + (by - ay) * (cy - by);
        const double sizes = std::hypot(bx - ax, by - ay) * std::hypot(cx - bx, cy - by);
        if (cross <= 1e-9 * sizes || sizes <= 0.0) {
            return false;
        }
        turning += std::atan2(cross, dot);
    }
    return turning < 7.0;  // once around, not twice
}

auto barycentres(const Graph& g, const FaceWalk& outer) -> Result<Places> {
    const std::size_t n = g.vertex_count();
    Places at(n);
    std::vector<std::uint8_t> fixed(n, 0);
    const double step = 2.0 * std::numbers::pi / static_cast<double>(outer.vertices.size());
    for (std::size_t i = 0; i < outer.vertices.size(); ++i) {
        // The walk has the outer face on its left, so it runs clockwise.
        const double angle = std::numbers::pi / 2 - step * static_cast<double>(i);
        at[outer.vertices[i]] = {std::cos(angle), std::sin(angle)};
        fixed[outer.vertices[i]] = 1;
    }
    std::vector<std::size_t> unknown(n, 0);
    std::size_t count = 0;
    for (Vertex v = 0; v < n; ++v) {
        if (fixed[v] == 0) {
            unknown[v] = count++;
        }
    }
    if (count == 0) {
        return at;
    }
    std::vector<MatrixEntry> entries;
    std::vector<double> x(count, 0.0);
    std::vector<double> y(count, 0.0);
    for (const Edge& e : g.edges()) {
        for (const auto& [v, w] : {std::pair{e.from, e.to}, std::pair{e.to, e.from}}) {
            if (fixed[v] != 0) {
                continue;
            }
            const std::size_t row = unknown[v];
            entries.push_back({row, row, 1.0});
            if (fixed[w] != 0) {
                x[row] += at[w].first;
                y[row] += at[w].second;
            } else {
                entries.push_back({row, unknown[w], -1.0});
            }
        }
    }
    return assemble_rows(count, count, entries)
        .and_then([](const SparseRows& a) { return SparseLu::factorize(a); })
        .and_then([&](const SparseLu& lu) {
            return lu.solve(x).and_then([&](const std::vector<double>& xs) {
                return lu.solve(y).transform([&](const std::vector<double>& ys) {
                    for (Vertex v = 0; v < n; ++v) {
                        if (fixed[v] == 0) {
                            at[v] = {xs[unknown[v]], ys[unknown[v]]};
                        }
                    }
                    return at;
                });
            });
        });
}

}  // namespace

auto faces(const Graph& g, const Rotation& rotation) -> Result<std::vector<FaceWalk>> {
    return Embedding::make(g, rotation).transform([&](const Embedding& m) {
        std::vector<FaceWalk> out;
        for (const auto& walk : m.face_darts()) {
            FaceWalk& face = out.emplace_back();
            for (const Dart d : walk) {
                face.vertices.push_back(m.origin(d));
                face.edges.push_back(d / 2);
            }
        }
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            if (!m.first(v)) {
                out.push_back({.vertices = {v}, .edges = {}});
            }
        }
        return out;
    });
}

auto rotation_genus(const Graph& g, const Rotation& rotation) -> Result<std::size_t> {
    return faces(g, rotation).and_then([&](const std::vector<FaceWalk>& all) {
        return connected_components(g).transform([&](const Components& c) {
            // V - E + F = 2 C - 2 genus
            return (2 * c.count + g.edge_count() - g.vertex_count() - all.size()) / 2;
        });
    });
}

auto dual_graph(const Graph& g, const Rotation& rotation) -> Result<DualGraph> {
    return Embedding::make(g, rotation).and_then([&](const Embedding& m) {
        return connected_components(g)
            .and_then([](const Components& c) { return require(c.count == 1); })
            .and_then([&] { return faces(g, rotation); })
            .and_then([&](std::vector<FaceWalk> all) {
                const auto walks = m.face_darts();
                std::vector<std::size_t> face_of(m.darts(), 0);
                Rotation around(all.size());
                for (std::size_t f = 0; f < walks.size(); ++f) {
                    for (const Dart d : walks[f]) {
                        face_of[d] = f;
                        around[f].push_back(d / 2);
                    }
                    std::ranges::reverse(around[f]);  // the walk is counter-clockwise
                }
                std::vector<Edge> edges;
                for (EdgeId e = 0; e < g.edge_count(); ++e) {
                    const Dart d = 2 * e;
                    edges.push_back({face_of[d], face_of[twin(d)], g.edges()[e].weight});
                }
                return Graph::make(all.size(), std::move(edges)).transform([&](Graph dual) {
                    return DualGraph{.graph = std::move(dual), .rotation = std::move(around), .faces = std::move(all)};
                });
            });
    });
}

auto planar_drawing(const Graph& g) -> Result<std::vector<GridPoint>> {
    const std::size_t n = g.vertex_count();
    return require(!g.is_directed())
        .and_then([&] { return without_repetitions(g); })
        .and_then([&](const Graph& simple) -> Result<std::vector<GridPoint>> {
            if (n < 3) {
                std::vector<GridPoint> at(n);
                for (std::size_t i = 0; i < n; ++i) {
                    at[i].x = static_cast<std::int64_t>(i);
                }
                return at;
            }
            return triangulation(simple).transform([n](const Triangulation& t) {
                const Embedding& m = t.embedding;
                return shift(canonical_order(m, n, t.outer), m.head(t.outer), m.origin(t.outer), n);
            });
        });
}

auto convex_drawing(const Graph& g, std::optional<std::size_t> outer) -> Result<Places> {
    return require(!g.is_directed() && g.vertex_count() >= 3)
        .and_then([&] { return require(g.vertex_count() <= 4096, MathError::not_implemented); })
        .and_then([&] { return without_repetitions(g); })
        .and_then([&](const Graph& simple) { return require(simple.edge_count() == g.edge_count()); })
        .and_then([&] { return connected_components(g); })
        .and_then([](const Components& c) { return require(c.count == 1); })
        .and_then([&] { return planarity(g); })
        .and_then([&](const Planarity& p) {
            return require(p.planar).and_then([&] { return faces(g, p.rotation); });
        })
        .and_then([&](const std::vector<FaceWalk>& all) -> Result<Places> {
            if (outer && *outer >= all.size()) {
                return std::unexpected(MathError::domain_error);
            }
            std::size_t chosen = outer.value_or(0);
            for (std::size_t f = 0; f < all.size() && !outer; ++f) {
                if (all[f].edges.size() > all[chosen].edges.size()) {
                    chosen = f;
                }
            }
            const std::set<Vertex> different(std::from_range, all[chosen].vertices);
            if (different.size() != all[chosen].vertices.size()) {
                return std::unexpected(MathError::not_implemented);
            }
            return barycentres(g, all[chosen]).and_then([&](Places at) {
                bool convex = true;
                for (std::size_t f = 0; f < all.size(); ++f) {
                    convex = convex && (f == chosen || strictly_convex(all[f], at));
                }
                return require(convex, MathError::not_implemented).transform([&] { return std::move(at); });
            });
        });
}

auto triangulated(const Graph& g) -> Result<Graph> {
    return require(!g.is_directed() && g.vertex_count() >= 3)
        .and_then([&] { return without_repetitions(g); })
        .and_then([](const Graph& simple) {
            return triangulation(simple).and_then([&](const Triangulation& t) {
                std::vector<Edge> edges(std::from_range, simple.edges());
                for (Dart d = 2 * edges.size(); d < t.embedding.darts(); d += 2) {
                    edges.push_back({t.embedding.origin(d), t.embedding.head(d)});
                }
                return Graph::make(simple.vertex_count(), std::move(edges));
            });
        });
}

auto outerplanar_order(const Graph& g) -> Result<std::optional<std::vector<Vertex>>> {
    using Order = std::optional<std::vector<Vertex>>;
    // One more vertex joined to all others can be drawn too if they are all on the outer face, and
    // then its edges show the order there.
    return require(!g.is_directed())
        .and_then([&] { return without_repetitions(g); })
        .and_then([](const Graph& simple) {
            const std::size_t n = simple.vertex_count();
            std::vector<Edge> edges(std::from_range, simple.edges());
            for (Vertex v = 0; v < n; ++v) {
                edges.push_back({v, n});
            }
            return Graph::make(n + 1, std::move(edges))
                .and_then([](const Graph& wheel) { return planarity(wheel); })
                .transform([&](const Planarity& p) -> Order {
                    if (!p.planar) {
                        return std::nullopt;
                    }
                    std::vector<Vertex> order;
                    for (const EdgeId e : p.rotation.back()) {
                        order.push_back(e - simple.edge_count());
                    }
                    return order;
                });
        });
}

namespace {

struct Spot {
    double x{0.0};
    double y{0.0};
};
auto minus(Spot a, Spot b) -> Spot { return {a.x - b.x, a.y - b.y}; }
auto plus(Spot a, Spot b, double t) -> Spot { return {a.x + t * b.x, a.y + t * b.y}; }
auto length_of(Spot a) -> double { return std::sqrt(a.x * a.x + a.y * a.y); }

// The way from the nearest point of the segment from a to b to p, and whether that point lies between the ends.
struct Away {
    Spot way;
    bool inside{false};
};
auto away_from(Spot p, Spot a, Spot b) -> Away {
    const Spot d = minus(b, a);
    const Spot q = minus(p, a);
    const double square = d.x * d.x + d.y * d.y;
    const double t = square > 0.0 ? (q.x * d.x + q.y * d.y) / square : 0.0;
    return {minus(p, plus(a, d, std::clamp(t, 0.0, 1.0))), t > 0.0 && t < 1.0};
}

}  // namespace

auto relaxed_drawing(const Graph& g, const Places& places, const Relaxation& how) -> Result<Places> {
    const std::size_t count = g.vertex_count();
    const bool good = places.size() == count && how.length >= 1e-6 && how.length <= 1e6 && how.rounds >= 0 &&
                      std::ranges::all_of(places, [](const auto& p) { return std::abs(p.first) <= 1e9 && std::abs(p.second) <= 1e9; });
    if (!good) {
        return make_error<Places>(MathError::domain_error);
    }
    std::vector<std::pair<Vertex, Vertex>> edges;
    for (const Edge& e : g.edges()) {
        if (e.from != e.to) {
            edges.emplace_back(e.from, e.to);
        }
    }
    std::vector<Spot> at;
    std::ranges::transform(places, std::back_inserter(at), [](const auto& p) { return Spot{p.first, p.second}; });
    const auto pairs = [](const std::vector<Spot>& spots) { return spots | std::views::transform([](Spot p) { return std::pair{p.x, p.y}; }) | std::ranges::to<Places>(); };
    // Of a force only a part is followed, less at vertices with many edges, or the places would swing around where the forces are 0.
    std::vector<double> calm(count, 3.0);
    for (const auto& [a, b] : edges) {
        calm[a] += 1.0;
        calm[b] += 1.0;
    }
    std::ranges::for_each(calm, [](double& c) { c = 0.25 / c; });
    const double ideal = how.length;
    const auto work = static_cast<double>(count * (count + edges.size()) + 1);
    const int rounds = std::min(how.rounds, static_cast<int>(std::clamp(2e8 / work, 20.0, 1e6)));
    for (int round = 0; round < rounds; ++round) {
        std::vector<Spot> push(count);
        std::vector<double> most(count, ideal * (1.0 - static_cast<double>(round) / rounds) + 0.006 * ideal);
        for (std::size_t i = 0; i < count; ++i) {
            for (std::size_t j = i + 1; j < count; ++j) {
                const Spot d = minus(at[i], at[j]);
                const double f = ideal * ideal / std::max(d.x * d.x + d.y * d.y, 1e-10 * ideal * ideal);
                push[i] = plus(push[i], d, f);
                push[j] = plus(push[j], d, -f);
            }
        }
        for (const auto& [a, b] : edges) {
            const Spot d = minus(at[b], at[a]);
            const double f = length_of(d) / ideal;
            push[a] = plus(push[a], d, f);
            push[b] = plus(push[b], d, -f);
        }
        if (how.more) {
            Places force(count);
            how.more(pairs(at), force);
            force.resize(count);
            std::ranges::transform(push, force, push.begin(), [](Spot p, const auto& f) { return Spot{p.x + f.first, p.y + f.second}; });
        }
        // For a vertex and an edge at distance d, neither moves by more than d / 3, so the vertex stays on its side.
        for (std::size_t v = 0; v < count; ++v) {
            for (const auto& [a, b] : edges) {
                if (v == a || v == b) {
                    continue;
                }
                const Away d = away_from(at[v], at[a], at[b]);
                const double far = length_of(d.way);
                for (const std::size_t who : {v, a, b}) {
                    most[who] = std::min(most[who], far / 3.0);
                }
                if (d.inside && far > 0.0 && far < ideal) {
                    const double f = (ideal - far) * (ideal - far) / far / far;
                    push[v] = plus(push[v], d.way, f);
                    push[a] = plus(push[a], d.way, -0.5 * f);
                    push[b] = plus(push[b], d.way, -0.5 * f);
                }
            }
        }
        for (std::size_t v = 0; v < count; ++v) {
            const double size = length_of(push[v]);
            if (size > 0.0 && std::isfinite(size)) {
                at[v] = plus(at[v], push[v], std::min(calm[v], most[v] / size));
            }
        }
    }
    return pairs(at);
}

}  // namespace nimblecas::planar_graphs
