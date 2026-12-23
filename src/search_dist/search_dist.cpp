// The implementation of nimblecas.search_dist.
// @author Olumuyiwa Oluwasanmi

module nimblecas.search_dist;

import std;
import nimblecas.core;
import nimblecas.byte_stream;
import nimblecas.search;
import nimblecas.taskdag;

namespace nimblecas::search_dist {

namespace {

constexpr std::uint64_t slice_magic = 0x4e43535f534c4331ULL;     // "NCS_SLC1"
constexpr std::uint64_t frontier_magic = 0x4e43535f46524e31ULL;  // "NCS_FRN1"
constexpr std::uint64_t proposal_magic = 0x4e43535f50525031ULL;  // "NCS_PRP1"
constexpr std::uint64_t tabu_magic = 0x4e43535f54425531ULL;      // "NCS_TBU1"
constexpr std::uint64_t dls_magic = 0x4e43535f444c5331ULL;       // "NCS_DLS1"
constexpr std::uint64_t fw_magic = 0x4e43535f46574b31ULL;        // "NCS_FWK1"
constexpr std::uint64_t tri_magic = 0x4e43535f54524931ULL;       // "NCS_TRI1"
constexpr std::uint64_t mst_magic = 0x4e43535f4d535431ULL;       // "NCS_MST1"

// Distances are never negative, so a negative slot is free to mean "no path" in the
// Floyd-Warshall matrix on the wire. That is cheaper and less error-prone than a parallel array
// of presence flags, and it cannot collide with a real value.
constexpr std::int64_t fw_absent = -1;

[[nodiscard]] auto is_node(const WireGraph& g, std::int64_t v) -> bool {
    return v >= 0 && std::cmp_less(v, g.adjacency.size());
}

// Checked addition of a path cost. `true` on overflow, matching the convention in
// nimblecas.search so the two modules read the same way.
[[nodiscard]] auto add_overflows(std::int64_t a, std::int64_t b, std::int64_t& out) noexcept -> bool {
    return __builtin_add_overflow(a, b, &out);
}

// ---------------------------------------------------------------------------
// Slice payloads.
// ---------------------------------------------------------------------------

// A decoded slice: the adjacency of nodes [first, first + adjacency.size()), plus the graph-wide
// node count and this slice's heuristic values.
struct Slice {
    std::uint64_t node_count{0};
    std::uint64_t first{0};
    std::vector<std::vector<Edge>> adjacency;
    std::vector<std::int64_t> heuristic;  // empty == uniformly zero
};

// A payload comes from another process. What a slice says about the graph is checked here once, so that
// every operation may use a target as an index.
[[nodiscard]] auto decode_slice(std::span<const std::byte> bytes) -> Result<Slice> {
    ByteReader in{bytes, slice_magic};
    Slice s;
    s.node_count = in.u64();
    s.first = in.u64();
    s.adjacency.resize(in.count(8));  // each node has at least the number of its edges
    in.require(std::in_range<std::int64_t>(s.node_count) && s.first <= s.node_count && s.adjacency.size() <= s.node_count - s.first);
    for (std::vector<Edge>& row : s.adjacency) {
        row.resize(in.count(16));
        for (Edge& e : row) {
            e.target = in.i64();
            e.cost = in.i64();
            in.require(std::cmp_greater_equal(e.target, 0) && std::cmp_less(e.target, s.node_count) && e.cost >= 0);
        }
    }
    s.heuristic = in.i64s();
    in.require(s.heuristic.empty() || s.heuristic.size() == s.adjacency.size());
    return in.finish(std::move(s));
}

// The slice of an operation that needs the whole graph.
[[nodiscard]] auto decode_graph(std::span<const std::byte> bytes) -> Result<Slice> {
    return decode_slice(bytes).and_then([](Slice s) {
        return s.first == 0 && s.adjacency.size() == s.node_count ? Result<Slice>{std::move(s)} : make_error<Slice>(MathError::syntax_error);
    });
}

// ---------------------------------------------------------------------------
// Frontier payloads.
// ---------------------------------------------------------------------------

struct Frontier {
    std::int64_t bound{std::numeric_limits<std::int64_t>::max()};
    // The heuristic weight as an exact rational. 1/1 is plain A*; a larger ratio prunes harder
    // and buys speed for a bounded loss of optimality. No floating point ever enters the
    // comparison, so the same graph prunes identically on every machine.
    std::int64_t weight_num{1};
    std::int64_t weight_den{1};
    Semiring semiring{Semiring::min_plus};
    std::vector<FrontierEntry> entries;
};

[[nodiscard]] auto decode_frontier(std::span<const std::byte> bytes) -> Result<Frontier> {
    ByteReader in{bytes, frontier_magic};
    Frontier f;
    f.bound = in.i64();
    f.weight_num = in.i64();
    f.weight_den = in.i64();
    const std::uint64_t ring = in.u64();
    in.require(ring <= 1 && f.weight_den > 0 && f.weight_num >= f.weight_den);
    f.semiring = ring == 0 ? Semiring::min_plus : Semiring::max_min;
    f.entries.resize(in.count(16));
    for (FrontierEntry& fe : f.entries) {
        fe.node = in.i64();
        fe.distance = in.i64();
    }
    return in.finish(std::move(f));
}

[[nodiscard]] auto encode_proposals(std::span<const Proposal> ps) -> Payload {
    Payload out;
    out.reserve(16 + ps.size() * 24);
    append_u64(out, proposal_magic);
    append_u64(out, ps.size());
    for (const Proposal& p : ps) {
        append_i64s(out, std::array{p.target, p.distance, p.parent});
    }
    return out;
}

// ---------------------------------------------------------------------------
// The relax operation — this is what a worker runs.
// ---------------------------------------------------------------------------

// The place of node v in the slice, if it is there.
[[nodiscard]] auto place_in(const Slice& slice, std::int64_t v) -> std::optional<std::size_t> {
    const std::uint64_t place = static_cast<std::uint64_t>(v) - slice.first;  // below 0 it wraps around to a large one
    return v >= 0 && place < slice.adjacency.size() ? std::optional{static_cast<std::size_t>(place)} : std::nullopt;
}

// Admissible-heuristic pruning. The bound is the best goal distance the coordinator has seen; a proposal
// that cannot beat it cannot lie on a better goal path.
//
// Compared in SCALED integers: den*(g + w*h) > den*bound becomes den*g + num*h > den*bound, with no
// division and no floating point, so the pruning decision is exact and identical on every machine. If any
// of those products overflows, the proposal is KEPT. Pruning is an optimisation and never pruning is
// always correct, so an arithmetic edge case costs time rather than answers -- the one direction in which
// it is safe to be wrong.
[[nodiscard]] auto cannot_improve(const Slice& slice, const Frontier& frontier, std::int64_t target, std::int64_t distance) -> bool {
    if (frontier.bound == std::numeric_limits<std::int64_t>::max()) {
        return false;
    }
    const auto place = slice.heuristic.empty() ? std::nullopt : place_in(slice, target);
    const std::int64_t h = place ? slice.heuristic[*place] : 0;
    std::int64_t lhs = 0;
    std::int64_t rhs = 0;
    std::int64_t term_g = 0;
    std::int64_t term_h = 0;
    const bool exact = !__builtin_mul_overflow(frontier.weight_den, distance, &term_g) &&
                       !__builtin_mul_overflow(frontier.weight_num, h, &term_h) && !add_overflows(term_g, term_h, lhs) &&
                       !__builtin_mul_overflow(frontier.weight_den, frontier.bound, &rhs);
    return exact && lhs > rhs;
}

// Relaxes every out-edge of every frontier node that falls in this shard's slice.
//
// Nodes outside the slice are IGNORED rather than rejected: the coordinator partitions the
// frontier by slice, so a stray node means a coordinator bug, and silently dropping it here would
// hide that. It is dropped anyway — the shard has no adjacency for it and inventing one would be
// worse — but the partitioning is asserted coordinator-side where it can be tested.
[[nodiscard]] auto relaxed(const Slice& slice, const Frontier& frontier) -> Result<Payload> {
    std::vector<Proposal> proposals;
    for (const FrontierEntry& fe : frontier.entries) {
        const auto place = place_in(slice, fe.node);
        if (!place) {
            continue;
        }
        for (const Edge& e : slice.adjacency[*place]) {
            std::int64_t nd = 0;
            if (frontier.semiring == Semiring::min_plus) {
                if (add_overflows(fe.distance, e.cost, nd)) {
                    return make_error<Payload>(MathError::overflow);
                }
            } else {
                // max_min: the value of a route is its NARROWEST edge, so extending a route can
                // only ever narrow it. Nothing is summed, so nothing can overflow.
                nd = std::min(fe.distance, e.cost);
            }
            if (!cannot_improve(slice, frontier, e.target, nd)) {
                proposals.push_back(Proposal{.target = e.target, .distance = nd, .parent = fe.node});
            }
        }
    }
    return encode_proposals(proposals);
}

[[nodiscard]] auto relax_shard(std::span<const Payload> args) -> Result<Payload> {
    if (args.size() != 2) {
        return make_error<Payload>(MathError::domain_error);
    }
    return decode_slice(args[0]).and_then([&](const Slice& slice) {
        return decode_frontier(args[1]).and_then([&](const Frontier& frontier) { return relaxed(slice, frontier); });
    });
}

// ---------------------------------------------------------------------------
// The tabu operation.
// ---------------------------------------------------------------------------

struct TabuArgs {
    std::int64_t start{0};
    std::int64_t tenure{0};
    std::int64_t iterations{0};
};
[[nodiscard]] auto decode_tabu_args(std::span<const std::byte> bytes, std::uint64_t node_count) -> Result<TabuArgs> {
    ByteReader in{bytes, tabu_magic};
    TabuArgs args;
    args.start = in.i64();
    args.tenure = in.i64();
    args.iterations = in.i64();
    in.require(args.start >= 0 && std::cmp_less(args.start, node_count) && args.tenure >= 0 && args.iterations >= 0);
    return in.finish(args);
}

// Runs one tabu search over the slice's landscape. The slice for a tabu task is the WHOLE graph:
// a local search walks wherever the landscape leads it, so restricting it to a node range would
// change the answer rather than merely distribute it.
[[nodiscard]] auto tabu_on(const Slice& slice, const TabuArgs& args) -> Result<Payload> {
    // The landscape rides in the slice's heuristic field: one value per node, and the tabu entry
    // point refuses a graph without one, so an empty vector here is a corrupt payload.
    if (slice.heuristic.size() != slice.adjacency.size()) {
        return make_error<Payload>(MathError::syntax_error);
    }
    // Every state is one node of the graph: the start and the targets were checked.
    const auto node = [](const TabuState& s) { return static_cast<std::size_t>(s.front()); };
    const auto neighbours = [&](const TabuState& s) {
        return slice.adjacency[node(s)] | std::views::transform([](const Edge& e) { return TabuState{e.target}; }) | std::ranges::to<std::vector>();
    };
    const auto objective = [&](const TabuState& s) { return slice.heuristic[node(s)]; };
    return tabu_search(TabuState{args.start}, neighbours, objective, args.tenure, args.iterations).transform([](const auto& best) {
        const auto& [state, value] = best;
        Payload out;
        append_u64(out, tabu_magic);
        append_u64(out, state.size());
        append_i64s(out, state);
        append_i64(out, value);
        return out;
    });
}

[[nodiscard]] auto tabu_run(std::span<const Payload> args) -> Result<Payload> {
    if (args.size() != 2) {
        return make_error<Payload>(MathError::domain_error);
    }
    return decode_graph(args[0]).and_then([&](const Slice& graph) {
        return decode_tabu_args(args[1], graph.node_count).and_then([&](const TabuArgs& run) { return tabu_on(graph, run); });
    });
}

[[nodiscard]] auto decode_tabu_result(std::span<const std::byte> bytes, const WireGraph& g)
    -> Result<std::pair<TabuState, std::int64_t>> {
    ByteReader in{bytes, tabu_magic};
    TabuState state = in.i64s();
    const std::int64_t value = in.i64();
    in.require(state.size() == 1 && is_node(g, state.front()));
    return in.finish(std::pair{std::move(state), value});
}

// ---------------------------------------------------------------------------
// Coordinator helpers.
// ---------------------------------------------------------------------------

// Slice boundaries: contiguous ranges over `n` nodes, the first of them one node longer where it does not
// divide evenly. More shards than nodes would only add empty ones, so there are at most n of them, and one for
// an empty graph. Returns start offsets with a trailing sentinel, so slice i is [bounds[i], bounds[i+1]).
[[nodiscard]] auto slice_bounds(std::size_t n, std::size_t shard_count) -> std::vector<std::size_t> {
    const std::size_t shards = std::min(shard_count, std::max(n, std::size_t{1}));
    const std::size_t base = n / shards;
    const std::size_t extra = n % shards;
    return std::views::iota(std::size_t{0}, shards + 1) | std::views::transform([=](std::size_t i) { return i * base + std::min(i, extra); }) |
           std::ranges::to<std::vector>();
}

// Reconstructs start -> goal from a parent table. `parent[goal]` must be set unless goal == start.
[[nodiscard]] auto rebuild_path(const std::vector<std::optional<std::int64_t>>& parent,
                                std::int64_t start, std::int64_t goal)
    -> Result<std::vector<std::int64_t>> {
    std::vector<std::int64_t> rev;
    std::int64_t at = goal;
    // The rounds give no node itself as an ancestor; the bound is a guard against a table made
    // from corrupt payloads rather than an expected outcome.
    for ([[maybe_unused]] const std::size_t hop : std::views::iota(std::size_t{0}, parent.size() + 1)) {
        rev.push_back(at);
        if (at == start) {
            std::ranges::reverse(rev);
            return rev;
        }
        if (at < 0 || static_cast<std::size_t>(at) >= parent.size()) {
            return make_error<std::vector<std::int64_t>>(MathError::undefined_value);
        }
        const std::optional<std::int64_t>& p = parent[static_cast<std::size_t>(at)];
        if (!p.has_value()) {
            return make_error<std::vector<std::int64_t>>(MathError::undefined_value);
        }
        at = *p;
    }
    return make_error<std::vector<std::int64_t>>(MathError::not_converged);
}

// The shared round loop behind every shortest-path entry point.
//
// `goal` is the node whose distance bounds the A* pruning, or nullopt for a plain SSSP run in
// which nothing is pruned and every distance comes out final.
struct RoundOutcome {
    std::vector<std::optional<std::int64_t>> dist;
    std::vector<std::optional<std::int64_t>> parent;
};

[[nodiscard]] auto run_rounds(const TaskRegistry& reg, const WireGraph& g, std::int64_t start,
                              std::optional<std::int64_t> goal, std::int64_t weight_num,
                              std::int64_t weight_den, std::size_t shard_count, Executor& exec)
    -> Result<RoundOutcome>;

// Runs exactly ONE round and hands back the raw proposals.
//
// The peeling algorithms -- topological ordering and k-core -- are not relaxations at all: they
// COUNT how many edges arrive at each node from the current level. A proposal happens to be one
// per traversed edge, which is exactly that count, so they reuse the sharded round rather than
// pretending to be shortest-path searches.
[[nodiscard]] auto run_one_round(const TaskRegistry& reg, const WireGraph& g,
                                 std::span<const FrontierEntry> frontier, std::size_t shard_count,
                                 Executor& exec) -> Result<std::vector<Proposal>>;

}  // namespace

// ---------------------------------------------------------------------------
// Validation and adaptation.
// ---------------------------------------------------------------------------

auto validate(const WireGraph& g) -> Result<void> {
    const std::size_t n = g.adjacency.size();
    for (const std::vector<Edge>& edges : g.adjacency) {
        for (const Edge& e : edges) {
            if (e.cost < 0) {
                return make_error<void>(MathError::domain_error);
            }
            if (e.target < 0 || static_cast<std::size_t>(e.target) >= n) {
                return make_error<void>(MathError::domain_error);
            }
        }
    }
    if (!g.heuristic.empty()) {
        if (g.heuristic.size() != n) {
            return make_error<void>(MathError::domain_error);
        }
        for (const std::int64_t h : g.heuristic) {
            if (h < 0) {
                return make_error<void>(MathError::domain_error);
            }
        }
    }
    if (!g.landscape.empty() && g.landscape.size() != n) {
        return make_error<void>(MathError::domain_error);
    }
    return {};
}

auto successors_of(const WireGraph& g) -> SuccessorFn {
    return [g](std::int64_t u) -> std::vector<std::int64_t> {
        std::vector<std::int64_t> out;
        if (u < 0 || static_cast<std::size_t>(u) >= g.adjacency.size()) {
            return out;
        }
        const std::vector<Edge>& edges = g.adjacency[static_cast<std::size_t>(u)];
        out.reserve(edges.size());
        for (const Edge& e : edges) {
            out.push_back(e.target);
        }
        return out;
    };
}

auto cost_of(const WireGraph& g) -> CostFn {
    return [g](std::int64_t u, std::int64_t v) -> std::int64_t {
        if (u < 0 || static_cast<std::size_t>(u) >= g.adjacency.size()) {
            return 0;
        }
        // PARALLEL EDGES COLLAPSE TO THEIR MINIMUM. A CostFn can express only one cost per
        // (u, v) pair, so a graph holding two edges u -> v of different cost has no faithful
        // callback view -- and the minimum is the only collapse that leaves every shortest path
        // unchanged, because no route would ever choose the dearer of two identical hops.
        // Returning the first-listed cost instead would silently disagree with the distributed
        // search, which relaxes each parallel edge at its own cost.
        const auto& edges = g.adjacency[static_cast<std::size_t>(u)];
        auto matching =
            edges | std::views::filter([v](const Edge& e) { return e.target == v; }) |
            std::views::transform(&Edge::cost);
        const auto cheapest = std::ranges::min_element(matching);
        if (cheapest == std::ranges::end(matching)) {
            return 0;
        }
        return *cheapest;
    };
}

auto heuristic_of(const WireGraph& g) -> HeuristicFn {
    return [g](std::int64_t u) -> std::int64_t {
        if (g.heuristic.empty() || u < 0 ||
            static_cast<std::size_t>(u) >= g.heuristic.size()) {
            return 0;
        }
        return g.heuristic[static_cast<std::size_t>(u)];
    };
}

// ---------------------------------------------------------------------------
// Wire format.
// ---------------------------------------------------------------------------

auto encode_slice(const WireGraph& g, std::size_t first, std::size_t count) -> Result<Payload> {
    if (first > g.adjacency.size() || count > g.adjacency.size() - first) {
        return make_error<Payload>(MathError::domain_error);
    }
    Payload out;
    append_u64(out, slice_magic);
    append_u64(out, g.adjacency.size());
    append_u64(out, first);
    append_u64(out, count);
    for (const std::vector<Edge>& edges :
         g.adjacency | std::views::drop(first) | std::views::take(count)) {
        append_u64(out, edges.size());
        for (const Edge& e : edges) {
            append_i64(out, e.target);
            append_i64(out, e.cost);
        }
    }
    const auto heuristic = g.heuristic | std::views::drop(first) | std::views::take(count);
    append_u64(out, heuristic.size());
    append_i64s(out, heuristic);
    return out;
}

// The weighted form every round builder uses. `encode_frontier` is the exported 1/1 case: plain
// A*, where the heuristic is taken at face value.
auto encode_frontier_weighted(std::span<const FrontierEntry> frontier, std::int64_t bound,
                              std::int64_t weight_num, std::int64_t weight_den,
                              Semiring ring = Semiring::min_plus) -> Payload {
    Payload out;
    out.reserve(48 + frontier.size() * 16);
    append_u64(out, frontier_magic);
    append_i64s(out, std::array{bound, weight_num, weight_den});
    append_u64(out, ring == Semiring::min_plus ? 0ULL : 1ULL);
    append_u64(out, frontier.size());
    for (const FrontierEntry& fe : frontier) {
        append_i64(out, fe.node);
        append_i64(out, fe.distance);
    }
    return out;
}

auto encode_frontier(std::span<const FrontierEntry> frontier, std::int64_t bound)
    -> Result<Payload> {
    return encode_frontier_weighted(frontier, bound, 1, 1);
}

auto decode_proposals(std::span<const std::byte> bytes) -> Result<std::vector<Proposal>> {
    ByteReader in{bytes, proposal_magic};
    std::vector<Proposal> ps(in.count(24));
    for (Proposal& p : ps) {
        p.target = in.i64();
        p.distance = in.i64();
        p.parent = in.i64();
    }
    return in.finish(std::move(ps));
}

// ---------------------------------------------------------------------------
// The depth-limited probe — one root branch of an iterative-deepening pass.
// ---------------------------------------------------------------------------

// What a probe found: the shallowest goal path within its limit, and whether the limit CUT OFF
// unexplored nodes. The cut-off flag is what lets the coordinator tell "no goal exists" from "no
// goal yet, go deeper" -- without it a search that ran out of depth would be indistinguishable
// from one that exhausted the graph, and reporting the wrong one of those is exactly the kind of
// plausible-looking wrong answer the honesty invariant rules out.
struct ProbeResult {
    bool found{false};
    bool cut_off{false};
    std::vector<std::int64_t> path;
};

[[nodiscard]] auto encode_probe(const ProbeResult& r) -> Payload {
    Payload out;
    append_u64(out, dls_magic);
    append_u64(out, r.found ? 1ULL : 0ULL);
    append_u64(out, r.cut_off ? 1ULL : 0ULL);
    append_u64(out, r.path.size());
    append_i64s(out, r.path);
    return out;
}

[[nodiscard]] auto decode_probe(std::span<const std::byte> bytes, const WireGraph& g) -> Result<ProbeResult> {
    ByteReader in{bytes, dls_magic};
    ProbeResult r;
    r.found = in.u64() != 0;
    r.cut_off = in.u64() != 0;
    r.path = in.i64s();
    in.require(r.found != r.path.empty() && std::ranges::all_of(r.path, [&](std::int64_t v) { return is_node(g, v); }));
    return in.finish(std::move(r));
}

namespace {

// Runs one depth-limited probe. Literals are [whole-graph slice, probe arguments].
//
// Cycles are broken with an ON-PATH ancestor check rather than a global visited set, matching
// `iterative_deepening_dfs`: a node reachable by two routes of different length must stay
// reachable by the shorter one, and a global visited set would close it off after the first.
struct ProbeArgs {
    std::int64_t root{0};
    std::int64_t limit{0};
    std::vector<std::int64_t> goals;
};
[[nodiscard]] auto decode_probe_args(std::span<const std::byte> bytes, std::uint64_t node_count) -> Result<ProbeArgs> {
    ByteReader in{bytes, dls_magic};
    ProbeArgs args;
    args.root = in.i64();
    args.limit = in.i64();
    args.goals = in.i64s();
    in.require(args.root >= 0 && std::cmp_less(args.root, node_count));
    return in.finish(std::move(args));
}

[[nodiscard]] auto probed(const Slice& slice, const ProbeArgs& args) -> ProbeResult {
    // The edges out of a node, which is in the graph: the root and the targets were checked.
    const auto edges_of = [&](std::int64_t u) { return std::span{slice.adjacency[static_cast<std::size_t>(u)]}; };

    ProbeResult result;
    std::vector<std::int64_t> on_path;

    // Explicit stack rather than recursion: the probe limit is caller-supplied, and a deep limit
    // must not become a stack overflow inside a worker process. A frame is entered when it is made.
    struct Frame {
        std::int64_t depth{0};
        std::span<const Edge> rest;  // the edges not followed yet
    };
    std::vector<Frame> stack;
    // Whether u is a goal. If not, its edges are next, or are cut off.
    const auto enter = [&](std::int64_t u, std::int64_t depth) {
        if (std::ranges::contains(args.goals, u)) {
            on_path.push_back(u);
            return true;
        }
        if (depth >= args.limit) {
            // Successors exist that we are not allowed to look at, so "not found" here is
            // provisional and the coordinator has to be told so.
            result.cut_off = result.cut_off || !edges_of(u).empty();
            return false;
        }
        on_path.push_back(u);
        stack.push_back({.depth = depth, .rest = edges_of(u)});
        return false;
    };

    bool found = enter(args.root, 0);
    while (!found && !stack.empty()) {
        Frame& f = stack.back();
        if (f.rest.empty()) {
            on_path.pop_back();
            stack.pop_back();
            continue;
        }
        const std::int64_t next = f.rest.front().target;
        f.rest = f.rest.subspan(1);
        // An ancestor could only lengthen the path.
        found = !std::ranges::contains(on_path, next) && enter(next, f.depth + 1);
    }
    result.found = found;
    if (found) {
        result.path = std::move(on_path);
    }
    return result;
}

}  // namespace

[[nodiscard]] auto depth_limited_probe(std::span<const Payload> args) -> Result<Payload> {
    if (args.size() != 2) {
        return make_error<Payload>(MathError::domain_error);
    }
    return decode_graph(args[0]).and_then([&](const Slice& graph) {
        return decode_probe_args(args[1], graph.node_count).transform([&](const ProbeArgs& probe) { return encode_probe(probed(graph, probe)); });
    });
}

// ---------------------------------------------------------------------------
// The Floyd-Warshall row-block update.
// ---------------------------------------------------------------------------

// Literals are [block payload, pivot row payload]. The block carries the rows this shard owns;
// the pivot row is row k, which every shard needs and none owns exclusively.
namespace {

// Rows of the distance matrix, one after the other, and the pivot row.
struct FloydBlock {
    std::uint64_t first{0};
    std::size_t rows{0};
    std::size_t pivot{0};
    std::vector<std::int64_t> pivot_row;
    std::vector<std::int64_t> entries;
};
[[nodiscard]] auto decode_block(std::span<const std::byte> bytes, std::vector<std::int64_t> pivot_row) -> Result<FloydBlock> {
    const std::size_t n = pivot_row.size();
    FloydBlock block{.pivot_row = std::move(pivot_row)};
    ByteReader in{bytes, fw_magic};
    in.require(in.u64() == n && n > 0);
    block.first = in.u64();
    block.rows = in.count(8 * n);  // n numbers were read, so 8 n is no more than there are bytes
    const std::uint64_t pivot = in.u64();
    in.require(pivot < n && block.first <= n && block.rows <= n - block.first);
    block.pivot = static_cast<std::size_t>(pivot);
    if (in.good()) {
        block.entries.resize(block.rows * n);
        in.read(block.entries);
    }
    return in.finish(std::move(block));
}

// Shortens the entries by the way over the pivot.
[[nodiscard]] auto shortened(FloydBlock block) -> Result<FloydBlock> {
    const std::size_t n = block.pivot_row.size();
    for (const std::size_t r : std::views::iota(std::size_t{0}, block.rows)) {
        const auto row = std::span{block.entries}.subspan(r * n, n);
        const std::int64_t to_pivot = row[block.pivot];
        if (to_pivot == fw_absent) {
            continue;  // this row cannot reach the pivot, so the pivot cannot shorten it
        }
        for (const auto& [entry, from_pivot] : std::views::zip(row, block.pivot_row)) {
            if (from_pivot == fw_absent) {
                continue;
            }
            std::int64_t through = 0;
            if (add_overflows(to_pivot, from_pivot, through)) {
                return make_error<FloydBlock>(MathError::overflow);
            }
            if (entry == fw_absent || through < entry) {
                entry = through;
            }
        }
    }
    return block;
}

}  // namespace

[[nodiscard]] auto floyd_block(std::span<const Payload> args) -> Result<Payload> {
    if (args.size() != 2) {
        return make_error<Payload>(MathError::domain_error);
    }
    ByteReader pivot{args[1], fw_magic};
    std::vector<std::int64_t> pivot_row = pivot.i64s();
    return pivot.finish(std::move(pivot_row))
        .and_then([&](std::vector<std::int64_t> row) { return decode_block(args[0], std::move(row)); })
        .and_then(shortened)
        .transform([](const FloydBlock& block) {
            Payload out;
            out.reserve(24 + 8 * block.entries.size());
            append_u64(out, fw_magic);
            append_u64(out, block.first);
            append_u64(out, block.rows);
            append_i64s(out, block.entries);
            return out;
        });
}

// ---------------------------------------------------------------------------
// Triangle counting — one shard counts the triangles at its own nodes.
// ---------------------------------------------------------------------------

namespace {

// Literals are [whole undirected graph, range payload]. The WHOLE graph travels because closing a
// triangle at u needs the neighbourhood of u's neighbours, which live anywhere; only the nodes
// COUNTED AT are restricted to the shard's range, and that is what makes the shards disjoint.
struct NodeRange {
    std::size_t first{0};
    std::size_t count{0};
};
// A range of the n nodes.
[[nodiscard]] auto take_range(ByteReader& in, std::size_t n) -> NodeRange {
    const std::uint64_t first = in.u64();
    const std::uint64_t count = in.u64();
    in.require(first <= n && count <= n - first);
    return in.good() ? NodeRange{.first = static_cast<std::size_t>(first), .count = static_cast<std::size_t>(count)} : NodeRange{};
}

// The triangles at u. The adjacency arrives sorted by target (the undirected view is built from an ordered
// map), so membership is a binary search rather than a scan. A self-loop closes nothing.
[[nodiscard]] auto triangles_at(const Slice& graph, std::size_t u) -> std::int64_t {
    const auto itself = [u](std::int64_t v) { return std::cmp_equal(v, u); };
    std::int64_t count = 0;
    for (std::span<const Edge> rest{graph.adjacency[u]}; !rest.empty();) {
        const std::int64_t v = rest.front().target;
        rest = rest.subspan(1);
        if (itself(v)) {
            continue;
        }
        const std::span<const Edge> beyond{graph.adjacency[static_cast<std::size_t>(v)]};
        count += std::ranges::count_if(rest, [&](const Edge& e) { return !itself(e.target) && std::ranges::binary_search(beyond, e.target, {}, &Edge::target); });
    }
    return count;
}

[[nodiscard]] auto triangles_on(const Slice& graph, std::span<const std::byte> bytes) -> Result<Payload> {
    ByteReader in{bytes, tri_magic};
    const NodeRange range = take_range(in, graph.adjacency.size());
    return in.finish(range).transform([&](const NodeRange& mine) {
        Payload out;
        append_u64(out, tri_magic);
        append_u64(out, mine.first);
        append_u64(out, mine.count);
        for (const std::size_t u : std::views::iota(mine.first, mine.first + mine.count)) {
            append_i64(out, triangles_at(graph, u));
        }
        return out;
    });
}

}  // namespace

[[nodiscard]] auto triangle_shard(std::span<const Payload> args) -> Result<Payload> {
    if (args.size() != 2) {
        return make_error<Payload>(MathError::domain_error);
    }
    return decode_graph(args[0]).and_then([&](const Slice& graph) { return triangles_on(graph, args[1]); });
}

// ---------------------------------------------------------------------------
// Boruvka — one shard finds the cheapest edge leaving each component it touches.
// ---------------------------------------------------------------------------

// One candidate: the cheapest edge leaving `component`, as (weight, u, v).
struct Candidate {
    std::int64_t component{0};
    std::int64_t weight{0};
    std::int64_t u{0};
    std::int64_t v{0};

    // A STRICT TOTAL ORDER on edges, and it is what makes Boruvka safe here. With ties broken
    // arbitrarily, two components can each pick a different edge of the same weight between them
    // and the merge closes a cycle. Ordering by (weight, u, v) makes the cheapest outgoing edge
    // UNIQUE, so the classic tie-breaking hazard cannot arise -- and it makes the result
    // reproducible, which a distributed run needs anyway.
    [[nodiscard]] auto better_than(const Candidate& other) const noexcept -> bool {
        return std::tie(weight, u, v) < std::tie(other.weight, other.u, other.v);
    }
};

namespace {

// Keeps the better edge of each component.
auto keep_better(std::map<std::int64_t, Candidate>& best, const Candidate& c) -> void {
    const auto [at, added] = best.try_emplace(c.component, c);
    if (!added && c.better_than(at->second)) {
        at->second = c;
    }
}

[[nodiscard]] auto cheapest_edges(const Slice& slice, std::span<const std::byte> bytes) -> Result<Payload> {
    ByteReader in{bytes, mst_magic};
    std::vector<std::int64_t> labels = in.i64s();
    in.require(labels.size() == slice.node_count);
    return in.finish(std::move(labels)).transform([&](const std::vector<std::int64_t>& component) {
        std::map<std::int64_t, Candidate> best;
        const auto own = std::span{component}.subspan(static_cast<std::size_t>(slice.first), slice.adjacency.size());
        for (auto u = static_cast<std::int64_t>(slice.first); const auto& [cu, edges] : std::views::zip(own, slice.adjacency)) {
            for (const Edge& e : edges) {
                if (cu == component[static_cast<std::size_t>(e.target)]) {
                    continue;  // inside the component: taking it would close a cycle
                }
                keep_better(best, {.component = cu, .weight = e.cost, .u = u, .v = e.target});
            }
            ++u;
        }
        Payload out;
        append_u64(out, mst_magic);
        append_u64(out, best.size());
        for (const Candidate& c : best | std::views::values) {
            append_i64s(out, std::array{c.component, c.weight, c.u, c.v});
        }
        return out;
    });
}

}  // namespace

[[nodiscard]] auto boruvka_shard(std::span<const Payload> args) -> Result<Payload> {
    if (args.size() != 2) {
        return make_error<Payload>(MathError::domain_error);
    }
    return decode_slice(args[0]).and_then([&](const Slice& slice) { return cheapest_edges(slice, args[1]); });
}

[[nodiscard]] auto decode_candidates(std::span<const std::byte> bytes, const WireGraph& g) -> Result<std::vector<Candidate>> {
    ByteReader in{bytes, mst_magic};
    std::vector<Candidate> cs(in.count(32));
    for (Candidate& c : cs) {
        c.component = in.i64();
        c.weight = in.i64();
        c.u = in.i64();
        c.v = in.i64();
        in.require(is_node(g, c.u) && is_node(g, c.v));
    }
    return in.finish(std::move(cs));
}

// ---------------------------------------------------------------------------
// Running.
// ---------------------------------------------------------------------------

auto register_ops(TaskRegistry& reg) -> Result<void> {
    // All of them or none: a registry holding half would let a graph build and then fail in a
    // worker, which is the failure this whole registration step exists to move earlier.
    const std::array<std::pair<std::string_view, TaskFn>, 6> ops{{
        {relax_op_id, relax_shard},
        {tabu_op_id, tabu_run},
        {dls_op_id, depth_limited_probe},
        {fw_op_id, floyd_block},
        {tri_op_id, triangle_shard},
        {mst_op_id, boruvka_shard},
    }};
    return try_for_each(ops, [&](const auto& op) { return reg.register_op(OpId{op.first}, op.second); });
}

namespace {

[[nodiscard]] auto add_task(TaskGraph& graph, const TaskRegistry& reg, std::string_view op, std::vector<Payload> args) -> Result<void> {
    return graph.add_named_task(reg, OpId{op}, std::move(args)).transform([](const auto&) {});
}

// Runs the graph and hands the payload of each task, in order, to consume, which returns a Result<void>.
template <typename Consume>
[[nodiscard]] auto run_tasks(const TaskGraph& graph, Executor& exec, const Consume& consume) -> Result<void> {
    return exec.run(graph).and_then([&](const TaskRunResult& run) {
        return try_for_each(run.outputs, [&](const Result<Payload>& outcome) { return outcome.and_then(consume); });
    });
}

// What f returns for a registry with the operations of this module.
template <typename F>
[[nodiscard]] auto with_ops(const F& f) -> std::invoke_result_t<const F&, const TaskRegistry&> {
    TaskRegistry reg;
    return register_ops(reg).and_then([&] { return f(std::as_const(reg)); });
}

// The graph has to be valid and the other arguments `good`.
[[nodiscard]] auto admitted(const WireGraph& g, bool good) -> Result<void> {
    return validate(g).and_then([good] { return good ? Result<void>{} : make_error<void>(MathError::domain_error); });
}

}  // namespace

auto build_round_graph_weighted(const TaskRegistry& reg, const WireGraph& g,
                                std::span<const FrontierEntry> frontier, std::int64_t bound,
                                std::int64_t weight_num, std::int64_t weight_den, Semiring ring,
                                std::size_t shard_count) -> Result<TaskGraph> {
    if (shard_count == 0) {
        return make_error<TaskGraph>(MathError::domain_error);
    }
    TaskGraph graph;
    const auto add_shard = [&](std::size_t first, std::size_t last) {
        // Only the frontier nodes this shard owns are shipped to it. Partitioning here rather
        // than shard-side is what makes the split testable: a node in the wrong shard is a
        // coordinator bug, and a coordinator bug belongs in coordinator tests.
        std::vector<FrontierEntry> mine;
        for (const FrontierEntry& fe : frontier) {
            if (fe.node < 0) {
                continue;
            }
            const auto u = static_cast<std::size_t>(fe.node);
            if (u >= first && u < last) {
                mine.push_back(fe);
            }
        }
        return encode_slice(g, first, last - first).and_then([&](Payload slice) {
            Payload front = encode_frontier_weighted(mine, bound, weight_num, weight_den, ring);
            return add_task(graph, reg, relax_op_id, {std::move(slice), std::move(front)});
        });
    };
    return validate(g)
        .and_then([&] {
            const std::vector<std::size_t> bounds = slice_bounds(g.adjacency.size(), shard_count);
            return try_for_each(bounds | std::views::adjacent<2>, [&](const auto& range) { return add_shard(std::get<0>(range), std::get<1>(range)); });
        })
        .transform([&] { return std::move(graph); });
}

// The exported unweighted form: plain A* / Dijkstra rounds, the heuristic taken at face value.
auto build_round_graph(const TaskRegistry& reg, const WireGraph& g,
                       std::span<const FrontierEntry> frontier, std::int64_t bound,
                       std::size_t shard_count) -> Result<TaskGraph> {
    return build_round_graph_weighted(reg, g, frontier, bound, 1, 1, Semiring::min_plus,
                                      shard_count);
}

namespace {

// The round loop, seeded with whatever initial values the caller has.
//
// A single-source search seeds one node at 0. LABEL PROPAGATION seeds EVERY node with its own id
// and puts them all in the first frontier, and connected components falls straight out of that:
// over a zero-weighted undirected graph the min_plus semiring propagates the smallest id in each
// component. That is the same loop, not a similar one, which is the point of separating the
// seeding from the iteration.
auto run_rounds_seeded(const TaskRegistry& reg, const WireGraph& g,
                       std::vector<std::optional<std::int64_t>> initial,
                       std::vector<FrontierEntry> frontier, std::optional<std::int64_t> goal,
                       std::int64_t weight_num, std::int64_t weight_den, Semiring ring,
                       std::size_t shard_count, Executor& exec) -> Result<RoundOutcome> {
    const std::size_t n = g.adjacency.size();
    RoundOutcome out;
    out.dist = std::move(initial);
    out.parent.assign(n, std::nullopt);

    // The value of the goal bounds the search once it is known. Every caller validates the goal
    // against the node count; the bounds check here does not depend on that.
    const auto goal_bound = [&] {
        const bool bounded = ring == Semiring::min_plus && goal.has_value() && is_node(g, *goal);
        const auto known = bounded ? out.dist[static_cast<std::size_t>(*goal)] : std::nullopt;
        return known.value_or(std::numeric_limits<std::int64_t>::max());
    };
    // Improvements are collected per node so a node that improves several times in one round
    // enters the next frontier once, at its best distance.
    using Improved = std::map<std::int64_t, FrontierEntry>;
    const auto merge = [&](Improved& improved, const Proposal& p) -> Result<void> {
        if (!is_node(g, p.target) || !is_node(g, p.parent)) {
            return make_error<void>(MathError::syntax_error);
        }
        const auto t = static_cast<std::size_t>(p.target);
        std::optional<std::int64_t>& d = out.dist[t];
        // "Better" is the semiring's ordering: smaller for min_plus, larger for max_min.
        const auto beats = [&](const std::optional<std::int64_t>& x, const std::optional<std::int64_t>& y) {
            return x && (!y || (ring == Semiring::min_plus ? *x < *y : *x > *y));
        };
        const bool better = beats(p.distance, d);
        // Equal distance, lower parent id: the same tie-break `dijkstra` applies when it
        // relaxes, so an optimal path that is unique comes out identical. Like there, only a parent
        // that is itself strictly better takes part: nodes of equal value on a cycle could otherwise
        // become each other's parents, and the route would never come back to the start.
        const auto& cur_parent = out.parent[t];
        const bool same_but_lower_parent = d == p.distance && cur_parent && p.parent < *cur_parent &&
                                           beats(out.dist[static_cast<std::size_t>(p.parent)], d);
        if (better || same_but_lower_parent) {
            d = p.distance;
            out.parent[t] = p.parent;
            if (better) {
                improved[p.target] = FrontierEntry{.node = p.target, .distance = p.distance};
            }
        }
        return {};
    };
    const auto relax = [&](const std::vector<FrontierEntry>& now) {
        Improved improved;
        return build_round_graph_weighted(reg, g, now, goal_bound(), weight_num, weight_den, ring, shard_count)
            .and_then([&](const TaskGraph& graph) {
                return run_tasks(graph, exec, [&](const Payload& payload) {
                    return decode_proposals(payload).and_then([&](const std::vector<Proposal>& ps) {
                        return try_for_each(ps, [&](const Proposal& p) { return merge(improved, p); });
                    });
                });
            })
            .transform([&] { return std::ranges::to<std::vector<FrontierEntry>>(improved | std::views::values); });
    };

    // One round per node is the worst case: a shortest path has at most n-1 edges, and each round
    // finalises at least one more edge of it. Exceeding the bound means the invariant broke, and
    // saying not_converged is the honest response to that.
    struct Round {
        std::vector<FrontierEntry> frontier;
        std::size_t number;
    };
    return try_while(Round{std::move(frontier), 0}, [n](const Round& r) { return !r.frontier.empty() || r.number > n; },
                     [&](const Round& r) {
                         return r.number > n ? make_error<Round>(MathError::not_converged)
                                             : relax(r.frontier).transform([&](std::vector<FrontierEntry> next) { return Round{std::move(next), r.number + 1}; });
                     })
        .transform([&](const Round&) { return std::move(out); });
}

auto run_rounds(const TaskRegistry& reg, const WireGraph& g, std::int64_t start,
                std::optional<std::int64_t> goal, std::int64_t weight_num,
                std::int64_t weight_den, std::size_t shard_count, Executor& exec)
    -> Result<RoundOutcome> {
    std::vector<std::optional<std::int64_t>> initial(g.adjacency.size(), std::nullopt);
    initial[static_cast<std::size_t>(start)] = 0;
    std::vector<FrontierEntry> frontier{FrontierEntry{.node = start, .distance = 0}};
    return run_rounds_seeded(reg, g, std::move(initial), std::move(frontier), goal, weight_num,
                             weight_den, Semiring::min_plus, shard_count, exec);
}

auto run_one_round(const TaskRegistry& reg, const WireGraph& g,
                   std::span<const FrontierEntry> frontier, std::size_t shard_count,
                   Executor& exec) -> Result<std::vector<Proposal>> {
    std::vector<Proposal> all;
    return build_round_graph_weighted(reg, g, frontier, std::numeric_limits<std::int64_t>::max(), 1, 1,
                                      Semiring::min_plus, shard_count)
        .and_then([&](const TaskGraph& graph) {
            return run_tasks(graph, exec, [&](const Payload& payload) {
                return decode_proposals(payload).transform([&](const std::vector<Proposal>& ps) { all.insert(all.end(), ps.begin(), ps.end()); });
            });
        })
        .transform([&] { return std::move(all); });
}

// The undirected view: every edge also runs backwards, and parallel edges collapse to the
// cheapest. Connected components, k-core, triangles and the spanning forest are all properties of
// the UNDIRECTED graph, so building this view once -- and saying so -- is better than each of them
// quietly assuming the caller already symmetrised.
[[nodiscard]] auto undirected_view(const WireGraph& g, bool unit_weights) -> WireGraph {
    const std::size_t n = g.adjacency.size();
    std::vector<std::map<std::int64_t, std::int64_t>> best(n);
    for (const std::size_t u : std::views::iota(std::size_t{0}, n)) {
        for (const Edge& e : g.adjacency[u]) {
            const auto v = static_cast<std::size_t>(e.target);
            const std::int64_t w = unit_weights ? 1 : e.cost;
            for (const auto& [from, to] : {std::pair{u, v}, std::pair{v, u}}) {
                const auto it = best[from].find(static_cast<std::int64_t>(to));
                if (it == best[from].end() || w < it->second) {
                    best[from][static_cast<std::int64_t>(to)] = w;
                }
            }
        }
    }
    WireGraph out;
    out.adjacency.resize(n);
    for (const std::size_t u : std::views::iota(std::size_t{0}, n)) {
        for (const auto& [v, w] : best[u]) {
            out.adjacency[u].push_back(Edge{.target = v, .cost = w});
        }
    }
    return out;
}

}  // namespace

namespace {

using PathCost = std::pair<std::vector<std::int64_t>, std::int64_t>;

// The route from start to goal in the outcome of the rounds, with its value; undefined_value when
// the goal was not reached.
[[nodiscard]] auto route_in(const RoundOutcome& rounds, std::int64_t start, std::int64_t goal) -> Result<PathCost> {
    const std::optional<std::int64_t>& d = rounds.dist[static_cast<std::size_t>(goal)];
    if (!d) {
        return make_error<PathCost>(MathError::undefined_value);
    }
    return rebuild_path(rounds.parent, start, goal).transform([&](std::vector<std::int64_t> path) { return PathCost{std::move(path), *d}; });
}

// The simple undirected view: parallel edges once, self-loops not at all.
[[nodiscard]] auto simple_view(const WireGraph& g) -> WireGraph {
    WireGraph view = undirected_view(g, true);
    for (const std::size_t u : std::views::iota(std::size_t{0}, view.adjacency.size())) {
        std::erase_if(view.adjacency[u],
                      [u](const Edge& e) { return e.target == static_cast<std::int64_t>(u); });
    }
    return view;
}

// Peels a graph: a round shows step the proposals of the present level, one per traversed edge, and
// step returns the next level. Ends with an empty level, or after one round more than there are nodes.
template <typename Step>
[[nodiscard]] auto peel(const TaskRegistry& reg, const WireGraph& g, std::vector<FrontierEntry> level, std::size_t shard_count,
                        Executor& exec, const Step& step) -> Result<void> {
    std::size_t rounds = 0;
    return try_while(std::move(level), [&](const auto& now) { return !now.empty() && rounds <= g.adjacency.size(); },
                     [&](const std::vector<FrontierEntry>& now) {
                         ++rounds;
                         return run_one_round(reg, g, now, shard_count, exec).and_then([&](const std::vector<Proposal>& proposals) {
                             return std::ranges::all_of(proposals, [&](const Proposal& p) { return is_node(g, p.target); })
                                        ? Result<std::vector<FrontierEntry>>{step(proposals)}
                                        : make_error<std::vector<FrontierEntry>>(MathError::syntax_error);
                         });
                     })
        .transform([](const auto&) {});
}

}  // namespace

auto distributed_sssp(const WireGraph& g, std::int64_t start, std::size_t shard_count,
                      Executor& exec) -> Result<std::vector<std::optional<std::int64_t>>> {
    return admitted(g, shard_count > 0 && is_node(g, start))
        .and_then([&] {
            return with_ops([&](const TaskRegistry& reg) { return run_rounds(reg, g, start, std::nullopt, 1, 1, shard_count, exec); });
        })
        .transform([](RoundOutcome rounds) { return std::move(rounds.dist); });
}

namespace {

[[nodiscard]] auto path_from_rounds(const WireGraph& g, std::int64_t start, std::int64_t goal_node,
                                    std::size_t shard_count, Executor& exec, bool use_heuristic,
                                    std::int64_t weight_num = 1, std::int64_t weight_den = 1)
    -> Result<PathCost> {
    return admitted(g, shard_count > 0 && is_node(g, start) && is_node(g, goal_node)).and_then([&]() -> Result<PathCost> {
        if (start == goal_node) {
            return PathCost{std::vector<std::int64_t>{start}, 0};
        }
        const std::optional<std::int64_t> goal =
            use_heuristic ? std::optional<std::int64_t>{goal_node} : std::nullopt;
        return with_ops([&](const TaskRegistry& reg) {
            return run_rounds(reg, g, start, goal, weight_num, weight_den, shard_count, exec);
        }).and_then([&](const RoundOutcome& rounds) { return route_in(rounds, start, goal_node); });
    });
}

}  // namespace

auto distributed_shortest_path(const WireGraph& g, std::int64_t start, std::int64_t goal_node,
                               std::size_t shard_count, Executor& exec)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>> {
    return path_from_rounds(g, start, goal_node, shard_count, exec, false);
}

auto distributed_a_star(const WireGraph& g, std::int64_t start, std::int64_t goal_node,
                        std::size_t shard_count, Executor& exec)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>> {
    return path_from_rounds(g, start, goal_node, shard_count, exec, true);
}

auto distributed_multistart_tabu(const WireGraph& g, std::span<const std::int64_t> starts,
                                 std::int64_t tabu_tenure, std::int64_t max_iters, Executor& exec)
    -> Result<std::pair<TabuState, std::int64_t>> {
    using Best = std::pair<TabuState, std::int64_t>;
    const std::size_t n = g.adjacency.size();
    // One task for each start; the slice is the whole graph with the landscape.
    const auto fan_out = [&](const TaskRegistry& reg, const Payload& slice) {
        TaskGraph graph;
        return try_for_each(starts, [&](std::int64_t s) {
            Payload args;
            append_u64(args, tabu_magic);
            append_i64(args, s);
            append_i64(args, tabu_tenure);
            append_i64(args, max_iters);
            return add_task(graph, reg, tabu_op_id, {slice, std::move(args)});
        }).transform([&] { return std::move(graph); });
    };
    std::optional<Best> best;
    // The same deterministic reduction parallel_multistart_tabu uses, so the two agree.
    const auto keep_lower = [&](Best one) {
        const auto& [state, val] = one;
        if (!best || val < best->second || (val == best->second && state < best->first)) {
            best = std::move(one);
        }
    };
    return admitted(g, !starts.empty() && tabu_tenure >= 0 && max_iters >= 0 && g.landscape.size() == n &&
                           std::ranges::all_of(starts, [&](std::int64_t s) { return is_node(g, s); }))
        .and_then([&] {
            // The tabu op reads the landscape out of the slice's heuristic field: one payload shape, and
            // the graph shipped whole because a local search is not confined to a node range.
            WireGraph shipped = g;
            shipped.heuristic = g.landscape;
            return encode_slice(shipped, 0, n);
        })
        .and_then([&](const Payload& slice) { return with_ops([&](const TaskRegistry& reg) { return fan_out(reg, slice); }); })
        .and_then([&](const TaskGraph& graph) {
            return run_tasks(graph, exec, [&](const Payload& payload) { return decode_tabu_result(payload, g).transform(keep_lower); });
        })
        .transform([&] { return best.value_or(Best{}); });  // there is at least one start
}

namespace {

// A copy of `g` with every edge weighted 1. BFS and reachability are the round loop over this
// graph: with unit weights the round index IS the hop count, so no second mechanism is needed and
// the two searches share every line of the one that is already tested.
[[nodiscard]] auto unit_weighted(const WireGraph& g) -> WireGraph {
    WireGraph u = g;
    for (std::vector<Edge>& row : u.adjacency) {
        for (Edge& e : row) {
            e.cost = 1;
        }
    }
    u.heuristic.clear();
    return u;
}

}  // namespace

auto distributed_bfs(const WireGraph& g, std::int64_t start, std::span<const std::int64_t> goals,
                     std::size_t shard_count, Executor& exec) -> Result<std::vector<std::int64_t>> {
    using Path = std::vector<std::int64_t>;
    // Fewest hops wins; among goals tied at that depth the lowest node id wins, which is a rule
    // that does not depend on which worker answered first.
    const auto nearest = [&](const RoundOutcome& rounds) {
        std::optional<std::pair<std::int64_t, std::int64_t>> best;  // hops, goal
        for (const std::int64_t gnode : goals) {
            const std::optional<std::int64_t>& d = rounds.dist[static_cast<std::size_t>(gnode)];
            if (d && (!best || std::pair{*d, gnode} < *best)) {
                best = {*d, gnode};
            }
        }
        return best;
    };
    return admitted(g, shard_count > 0 && is_node(g, start) && !goals.empty() &&
                           std::ranges::all_of(goals, [&](std::int64_t v) { return is_node(g, v); }))
        .and_then([&]() -> Result<Path> {
            if (std::ranges::contains(goals, start)) {
                return Path{start};
            }
            return with_ops([&](const TaskRegistry& reg) {
                return run_rounds(reg, unit_weighted(g), start, std::nullopt, 1, 1, shard_count, exec);
            }).and_then([&](const RoundOutcome& rounds) {
                const auto best = nearest(rounds);
                return best ? rebuild_path(rounds.parent, start, best->second) : make_error<Path>(MathError::undefined_value);
            });
        });
}

auto distributed_reachable_set(const WireGraph& g, std::int64_t start, std::size_t shard_count,
                               Executor& exec) -> Result<std::vector<std::int64_t>> {
    return admitted(g, shard_count > 0 && is_node(g, start))
        .and_then([&] {
            return with_ops([&](const TaskRegistry& reg) {
                return run_rounds(reg, unit_weighted(g), start, std::nullopt, 1, 1, shard_count, exec);
            });
        })
        .transform([](const RoundOutcome& rounds) {
            std::vector<std::int64_t> reachable;
            for (const std::size_t v : std::views::iota(std::size_t{0}, rounds.dist.size())) {
                if (rounds.dist[v].has_value()) {
                    reachable.push_back(static_cast<std::int64_t>(v));
                }
            }
            return reachable;
        });
}

auto distributed_iterative_deepening(const WireGraph& g, std::int64_t start,
                                     std::span<const std::int64_t> goals, std::int64_t max_depth,
                                     std::size_t shard_count, Executor& exec)
    -> Result<std::vector<std::int64_t>> {
    using Path = std::vector<std::int64_t>;
    using Found = std::optional<Path>;
    // One task for each edge out of start, which looks `depth` further edges ahead.
    const auto fan_out = [&](const TaskRegistry& reg, const Payload& whole, std::int64_t depth) {
        TaskGraph graph;
        return try_for_each(g.adjacency[static_cast<std::size_t>(start)], [&](const Edge& e) {
            Payload args;
            append_u64(args, dls_magic);
            append_i64(args, e.target);
            append_i64(args, depth);
            append_u64(args, goals.size());
            append_i64s(args, goals);
            return add_task(graph, reg, dls_op_id, {whole, std::move(args)});
        }).transform([&] { return std::move(graph); });
    };
    // The best route with at most depth + 1 edges; empty when there may be one further down.
    const auto at_depth = [&](const TaskRegistry& reg, const Payload& whole, std::int64_t depth) {
        Found best;
        bool any_cut_off = false;
        const auto collect = [&](const ProbeResult& probe) {
            any_cut_off = any_cut_off || probe.cut_off;
            if (!probe.found) {
                return;
            }
            Path candidate;
            candidate.push_back(start);
            candidate.insert(candidate.end(), probe.path.begin(), probe.path.end());
            // Shortest wins; equal-length ties break to the lexicographically smaller path, so
            // the answer does not depend on the order the branches finished in.
            if (!best || candidate.size() < best->size() ||
                (candidate.size() == best->size() && candidate < *best)) {
                best = std::move(candidate);
            }
        };
        return fan_out(reg, whole, depth)
            .and_then([&](const TaskGraph& graph) {
                return run_tasks(graph, exec, [&](const Payload& payload) { return decode_probe(payload, g).transform(collect); });
            })
            .and_then([&] {
                // Without a cut every branch ran to exhaustion inside this limit and found nothing, so no
                // deeper limit can find anything either.
                return best || any_cut_off ? Result<Found>{std::move(best)} : make_error<Found>(MathError::undefined_value);
            });
    };
    return admitted(g, shard_count > 0 && max_depth >= 0 && is_node(g, start) && !goals.empty() &&
                           std::ranges::all_of(goals, [&](std::int64_t v) { return is_node(g, v); }))
        .and_then([&]() -> Result<Path> {
            if (std::ranges::contains(goals, start)) {
                return Path{start};
            }
            if (g.adjacency[static_cast<std::size_t>(start)].empty()) {
                // Nothing to fan out and `start` is not a goal, so the reachable graph is exhausted at
                // depth 0. That is genuinely "no such goal", not "not deep enough".
                return make_error<Path>(MathError::undefined_value);
            }
            // Depth limits grow one at a time, and the FIRST limit at which any branch reports a goal
            // gives the fewest-hops answer -- that is the whole reason iterative deepening exists, and
            // stopping at the first success is what preserves it.
            return encode_slice(g, 0, g.adjacency.size())
                .and_then([&](const Payload& whole) {
                    return with_ops([&](const TaskRegistry& reg) {
                        return try_find_first(std::views::iota(std::int64_t{0}, max_depth),
                                              [&](std::int64_t depth) { return at_depth(reg, whole, depth); });
                    });
                })
                .and_then([](Found found) {
                    // The budget ran out with unexplored nodes still below the limit. Saying so is the honest
                    // answer; returning the best partial path found so far would be a wrong answer wearing the
                    // shape of a right one.
                    return found ? Result<Path>{*std::move(found)} : make_error<Path>(MathError::not_converged);
                });
        });
}

auto distributed_weighted_a_star(const WireGraph& g, std::int64_t start, std::int64_t goal_node,
                                 std::int64_t weight_num, std::int64_t weight_den,
                                 std::size_t shard_count, Executor& exec)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>> {
    using PathCost = std::pair<std::vector<std::int64_t>, std::int64_t>;
    if (weight_den <= 0 || weight_num < weight_den) {
        return make_error<PathCost>(MathError::domain_error);
    }
    return path_from_rounds(g, start, goal_node, shard_count, exec, true, weight_num, weight_den);
}

namespace {

// Writes a block of rows that a worker returned into the n x n matrix dist.
[[nodiscard]] auto store_rows(std::span<const std::byte> bytes, std::size_t n, std::vector<std::int64_t>& dist) -> Result<void> {
    ByteReader in{bytes, fw_magic};
    const NodeRange rows = take_range(in, n);
    in.read(std::span{dist}.subspan(rows.first * n, rows.count * n));
    return in.finish(rows).transform([](const auto&) {});
}

// The rounds of Floyd-Warshall over the n x n matrix dist, one pivot at a time.
[[nodiscard]] auto shorten_by_pivots(const TaskRegistry& reg, std::size_t n, std::vector<std::int64_t>& dist, std::size_t shard_count,
                                     Executor& exec) -> Result<void> {
    const std::vector<std::size_t> bounds = slice_bounds(n, shard_count);
    return try_for_each(std::views::iota(std::size_t{0}, n), [&](std::size_t k) {
        const auto rows_of = [&](std::size_t first, std::size_t rows) { return std::span<const std::int64_t>{dist}.subspan(first * n, rows * n); };
        Payload pivot_row;
        append_u64(pivot_row, fw_magic);
        append_u64(pivot_row, n);
        append_i64s(pivot_row, rows_of(k, 1));
        TaskGraph graph;
        return try_for_each(bounds | std::views::adjacent<2>, [&](const auto& range) {
            const auto& [first, last] = range;
            const std::size_t rows = last - first;
            Payload block;
            block.reserve(40 + 8 * rows * n);
            append_u64(block, fw_magic);
            append_u64(block, n);
            append_u64(block, first);
            append_u64(block, rows);
            append_i64(block, static_cast<std::int64_t>(k));
            append_i64s(block, rows_of(first, rows));
            return add_task(graph, reg, fw_op_id, {std::move(block), pivot_row});
        }).and_then([&] { return run_tasks(graph, exec, [&](const Payload& payload) { return store_rows(payload, n, dist); }); });
    });
}

}  // namespace

auto distributed_floyd_warshall(const WireGraph& g, std::size_t shard_count, Executor& exec)
    -> Result<std::vector<std::vector<std::optional<std::int64_t>>>> {
    using Matrix = std::vector<std::vector<std::optional<std::int64_t>>>;
    const std::size_t n = g.adjacency.size();
    return admitted(g, shard_count > 0).and_then([&]() -> Result<Matrix> {
        if (n == 0) {
            return Matrix{};
        }
        // Row-major, `fw_absent` for "no path known yet". A self-distance is 0 whether or not the
        // graph has a self-loop, and parallel edges collapse to the cheapest, both of which are
        // properties of shortest paths rather than of the adjacency list.
        std::vector<std::int64_t> dist(n * n, fw_absent);
        for (const std::size_t u : std::views::iota(std::size_t{0}, n)) {
            const auto row = std::span{dist}.subspan(u * n, n);
            row[u] = 0;
            for (const Edge& e : g.adjacency[u]) {
                std::int64_t& cur = row[static_cast<std::size_t>(e.target)];
                if (cur == fw_absent || e.cost < cur) {
                    cur = e.cost;
                }
            }
        }
        return with_ops([&](const TaskRegistry& reg) { return shorten_by_pivots(reg, n, dist, shard_count, exec); }).transform([&] {
            Matrix out(n, std::vector<std::optional<std::int64_t>>(n, std::nullopt));
            for (const std::size_t i : std::views::iota(std::size_t{0}, n)) {
                const auto row = std::span{dist}.subspan(i * n, n);
                std::ranges::transform(row, out[i].begin(), [](std::int64_t v) { return v == fw_absent ? std::nullopt : std::optional{v}; });
            }
            return out;
        });
    });
}

auto distributed_connected_components(const WireGraph& g, std::size_t shard_count, Executor& exec)
    -> Result<std::vector<std::int64_t>> {
    using Labels = std::vector<std::int64_t>;
    const std::size_t n = g.adjacency.size();
    return admitted(g, shard_count > 0).and_then([&]() -> Result<Labels> {
        if (n == 0) {
            return Labels{};
        }
        // Zero-weighted, so a proposal carries the propagating LABEL rather than a distance: under
        // min_plus with cost 0, relaxing u across an edge proposes exactly label(u).
        WireGraph zero = undirected_view(g, false);
        for (std::vector<Edge>& row : zero.adjacency) {
            for (Edge& e : row) {
                e.cost = 0;
            }
        }

        std::vector<std::optional<std::int64_t>> initial(n);
        std::vector<FrontierEntry> frontier;
        frontier.reserve(n);
        for (const std::size_t u : std::views::iota(std::size_t{0}, n)) {
            const auto id = static_cast<std::int64_t>(u);
            initial[u] = id;
            frontier.push_back(FrontierEntry{.node = id, .distance = id});
        }
        return with_ops([&](const TaskRegistry& reg) {
            return run_rounds_seeded(reg, zero, std::move(initial), std::move(frontier),
                                     std::nullopt, 1, 1, Semiring::min_plus, shard_count, exec);
        }).and_then([](const RoundOutcome& rounds) {
            // Every node was seeded, so an absent label means the loop lost one.
            return try_transform(rounds.dist, [](const std::optional<std::int64_t>& label) {
                return label ? Result<std::int64_t>{*label} : make_error<std::int64_t>(MathError::not_converged);
            });
        });
    });
}

auto distributed_strongly_connected_components(const WireGraph& g, std::size_t shard_count,
                                               Executor& exec) -> Result<std::vector<std::int64_t>> {
    return distributed_floyd_warshall(g, shard_count, exec).transform([](const auto& reach) {
        const std::size_t n = reach.size();
        std::vector<std::int64_t> labels(n, 0);
        for (const std::size_t u : std::views::iota(std::size_t{0}, n)) {
            std::int64_t smallest = static_cast<std::int64_t>(u);
            for (const std::size_t v : std::views::iota(std::size_t{0}, u)) {
                // Mutual reachability, which is the definition of the relation -- one direction alone
                // says only that v is downstream of u.
                if (reach[u][v].has_value() && reach[v][u].has_value()) {
                    smallest = static_cast<std::int64_t>(v);
                    break;  // v ascends, so the first match is the smallest
                }
            }
            labels[u] = smallest;
        }
        return labels;
    });
}

auto distributed_topological_order(const WireGraph& g, std::size_t shard_count, Executor& exec)
    -> Result<std::vector<std::int64_t>> {
    using Order = std::vector<std::int64_t>;
    const std::size_t n = g.adjacency.size();
    return admitted(g, shard_count > 0).and_then([&]() -> Result<Order> {
        if (n == 0) {
            return Order{};
        }
        // In-degree counts every edge, parallel ones included: two edges u -> v are two dependencies,
        // and the rounds below emit one proposal per edge, so both sides must count the same way.
        std::vector<std::int64_t> indegree(n, 0);
        for (const std::vector<Edge>& row : g.adjacency) {
            for (const Edge& e : row) {
                ++indegree[static_cast<std::size_t>(e.target)];
            }
        }

        Order order;
        order.reserve(n);
        std::vector<FrontierEntry> level;
        for (const std::size_t u : std::views::iota(std::size_t{0}, n)) {
            if (indegree[u] == 0) {
                level.push_back(FrontierEntry{.node = static_cast<std::int64_t>(u), .distance = 0});
                order.push_back(static_cast<std::int64_t>(u));
            }
        }
        const auto next_level = [&](const std::vector<Proposal>& proposals) {
            for (const Proposal& p : proposals) {
                --indegree[static_cast<std::size_t>(p.target)];
            }
            std::vector<FrontierEntry> next;
            for (const Proposal& p : proposals) {
                const auto t = static_cast<std::size_t>(p.target);
                if (indegree[t] == 0) {
                    // Guard against emitting a node twice when several edges into it drop to zero in
                    // the same round: only the transition to zero enqueues, so mark it as taken.
                    indegree[t] = -1;
                    next.push_back(FrontierEntry{.node = p.target, .distance = 0});
                }
            }
            std::ranges::sort(next, {}, &FrontierEntry::node);
            for (const FrontierEntry& fe : next) {
                order.push_back(fe.node);
            }
            return next;
        };
        return with_ops([&](const TaskRegistry& reg) { return peel(reg, g, std::move(level), shard_count, exec, next_level); })
            .and_then([&] {
                // Nodes that remain with a non-zero in-degree lie on a cycle or behind one.
                return order.size() == n ? Result<Order>{std::move(order)} : make_error<Order>(MathError::undefined_value);
            });
    });
}

auto distributed_k_core(const WireGraph& g, std::int64_t k, std::size_t shard_count, Executor& exec)
    -> Result<std::vector<std::int64_t>> {
    using Nodes = std::vector<std::int64_t>;
    const std::size_t n = g.adjacency.size();
    return admitted(g, shard_count > 0 && k >= 0).and_then([&]() -> Result<Nodes> {
        if (n == 0) {
            return Nodes{};
        }
        // Without parallel edges and self-loops, which is what makes "degree at least k" mean what a
        // reader expects.
        const WireGraph view = simple_view(g);
        std::vector<std::int64_t> degree(n, 0);
        std::vector<bool> removed(n, false);
        std::vector<FrontierEntry> wave;
        for (const std::size_t u : std::views::iota(std::size_t{0}, n)) {
            degree[u] = static_cast<std::int64_t>(view.adjacency[u].size());
            if (degree[u] < k) {
                removed[u] = true;
                wave.push_back(FrontierEntry{.node = static_cast<std::int64_t>(u), .distance = 0});
            }
        }
        const auto next_wave = [&](const std::vector<Proposal>& proposals) {
            std::vector<FrontierEntry> next;
            for (const Proposal& p : proposals) {
                const auto t = static_cast<std::size_t>(p.target);
                if (removed[t]) {
                    continue;  // already gone; its own edges were accounted for when it went
                }
                --degree[t];
                if (degree[t] < k) {
                    removed[t] = true;
                    next.push_back(FrontierEntry{.node = p.target, .distance = 0});
                }
            }
            std::ranges::sort(next, {}, &FrontierEntry::node);
            return next;
        };
        return with_ops([&](const TaskRegistry& reg) { return peel(reg, view, std::move(wave), shard_count, exec, next_wave); })
            .transform([&] {
                Nodes core;
                for (const std::size_t u : std::views::iota(std::size_t{0}, n)) {
                    if (!removed[u]) {
                        core.push_back(static_cast<std::int64_t>(u));
                    }
                }
                return core;
            });
    });
}

namespace {

// Writes the counts that a worker returned for a range of nodes into counts.
[[nodiscard]] auto store_counts(std::span<const std::byte> bytes, std::vector<std::int64_t>& counts) -> Result<void> {
    ByteReader in{bytes, tri_magic};
    const NodeRange range = take_range(in, counts.size());
    in.read(std::span{counts}.subspan(range.first, range.count));
    return in.finish(range).transform([](const auto&) {});
}

}  // namespace

auto distributed_triangle_counts(const WireGraph& g, std::size_t shard_count, Executor& exec)
    -> Result<std::vector<std::int64_t>> {
    using Counts = std::vector<std::int64_t>;
    const std::size_t n = g.adjacency.size();
    // One task for each range of nodes, all with the whole graph.
    const auto fan_out = [&](const TaskRegistry& reg, const Payload& whole) {
        const std::vector<std::size_t> bounds = slice_bounds(n, shard_count);
        TaskGraph graph;
        return try_for_each(bounds | std::views::adjacent<2>, [&](const auto& range) {
            const auto& [first, last] = range;
            Payload args;
            append_u64(args, tri_magic);
            append_u64(args, first);
            append_u64(args, last - first);
            return add_task(graph, reg, tri_op_id, {whole, std::move(args)});
        }).transform([&] { return std::move(graph); });
    };
    return admitted(g, shard_count > 0).and_then([&]() -> Result<Counts> {
        if (n == 0) {
            return Counts{};
        }
        Counts counts(n, 0);
        return encode_slice(simple_view(g), 0, n)
            .and_then([&](const Payload& whole) { return with_ops([&](const TaskRegistry& reg) { return fan_out(reg, whole); }); })
            .and_then([&](const TaskGraph& graph) {
                return run_tasks(graph, exec, [&](const Payload& payload) { return store_counts(payload, counts); });
            })
            .transform([&] { return std::move(counts); });
    });
}

auto distributed_widest_path(const WireGraph& g, std::int64_t start, std::int64_t goal_node,
                             std::size_t shard_count, Executor& exec)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>> {
    constexpr std::int64_t unlimited = std::numeric_limits<std::int64_t>::max();
    return admitted(g, shard_count > 0 && is_node(g, start) && is_node(g, goal_node)).and_then([&]() -> Result<PathCost> {
        if (start == goal_node) {
            // An empty route has no narrow edge to limit it.
            return PathCost{std::vector<std::int64_t>{start}, unlimited};
        }
        std::vector<std::optional<std::int64_t>> initial(g.adjacency.size(), std::nullopt);
        initial[static_cast<std::size_t>(start)] = unlimited;
        std::vector<FrontierEntry> frontier{FrontierEntry{.node = start, .distance = unlimited}};
        return with_ops([&](const TaskRegistry& reg) {
            return run_rounds_seeded(reg, g, std::move(initial), std::move(frontier), std::nullopt,
                                     1, 1, Semiring::max_min, shard_count, exec);
        }).and_then([&](const RoundOutcome& rounds) { return route_in(rounds, start, goal_node); });
    });
}

namespace {

// Boruvka's rounds: the components as a union-find on the coordinator. The shards only ever READ
// the labels, so the merge stays in one place and cannot race.
class ForestBuilder {
public:
    ForestBuilder(const WireGraph& view, std::size_t shard_count, Executor& exec)
        : view_(view), exec_(exec), bounds_(slice_bounds(view.adjacency.size(), shard_count)), parent_(view.adjacency.size()) {
        std::iota(parent_.begin(), parent_.end(), std::int64_t{0});
    }

    // Components at least halve each round, so log2(n) + 1 rounds suffice; the limit keeps a
    // broken invariant from spinning.
    [[nodiscard]] auto run(const TaskRegistry& reg) -> Result<void> {
        return try_find_first(std::views::iota(std::size_t{0}, parent_.size() + 1), [&](std::size_t) {
            return cheapest_edges_out(reg).and_then([&](const Edges& best) { return merge(best); }).transform([](bool merged) {
                return merged ? std::nullopt : std::optional{true};
            });
        }).transform([](const auto&) {});
    }

    [[nodiscard]] auto forest() -> std::pair<std::vector<MstEdge>, std::int64_t> {
        std::ranges::sort(chosen_, [](const MstEdge& a, const MstEdge& b) {
            return std::tie(a.u, a.v) < std::tie(b.u, b.v);
        });
        return {std::move(chosen_), total_};
    }

private:
    using Edges = std::map<std::int64_t, Candidate>;  // by component

    [[nodiscard]] auto find(std::int64_t x) -> std::int64_t {
        const auto up = [this](std::int64_t v) -> std::int64_t& { return parent_[static_cast<std::size_t>(v)]; };
        while (up(x) != x) {
            up(x) = up(up(x));
            x = up(x);
        }
        return x;
    }

    [[nodiscard]] auto label_payload() -> Payload {
        Payload out;
        append_u64(out, mst_magic);
        append_u64(out, parent_.size());
        for (const std::size_t u : std::views::iota(std::size_t{0}, parent_.size())) {
            append_i64(out, find(static_cast<std::int64_t>(u)));
        }
        return out;
    }

    // The cheapest edge that leaves each component; none for a complete forest.
    [[nodiscard]] auto cheapest_edges_out(const TaskRegistry& reg) -> Result<Edges> {
        const Payload labels = label_payload();
        TaskGraph graph;
        Edges best;
        const auto keep_cheapest = [&](const std::vector<Candidate>& candidates) {
            std::ranges::for_each(candidates, [&](const Candidate& c) { keep_better(best, c); });
        };
        return try_for_each(bounds_ | std::views::adjacent<2>, [&](const auto& range) {
            const auto& [first, last] = range;
            return encode_slice(view_, first, last - first).and_then([&](Payload slice) {
                return add_task(graph, reg, mst_op_id, {std::move(slice), labels});
            });
        }).and_then([&] {
            return run_tasks(graph, exec_, [&](const Payload& payload) { return decode_candidates(payload, view_).transform(keep_cheapest); });
        }).transform([&] { return std::move(best); });
    }

    // Takes the edges into the forest: whether any joined two components.
    [[nodiscard]] auto merge(const Edges& best) -> Result<bool> {
        bool merged_any = false;
        for (const auto& [comp, cand] : best) {
            const std::int64_t ru = find(cand.u);
            const std::int64_t rv = find(cand.v);
            if (ru == rv) {
                continue;  // the other end of this edge already merged us this round
            }
            parent_[static_cast<std::size_t>(ru)] = rv;
            if (add_overflows(total_, cand.weight, total_)) {
                return make_error<bool>(MathError::overflow);
            }
            chosen_.push_back(MstEdge{.u = std::min(cand.u, cand.v),
                                      .v = std::max(cand.u, cand.v),
                                      .weight = cand.weight});
            merged_any = true;
        }
        return merged_any;
    }

    const WireGraph& view_;
    Executor& exec_;
    std::vector<std::size_t> bounds_;
    std::vector<std::int64_t> parent_;
    std::vector<MstEdge> chosen_;
    std::int64_t total_{0};
};

}  // namespace

auto distributed_minimum_spanning_forest(const WireGraph& g, std::size_t shard_count,
                                         Executor& exec)
    -> Result<std::pair<std::vector<MstEdge>, std::int64_t>> {
    using Forest = std::pair<std::vector<MstEdge>, std::int64_t>;
    return admitted(g, shard_count > 0).and_then([&]() -> Result<Forest> {
        if (g.adjacency.empty()) {
            return Forest{};
        }
        const WireGraph view = undirected_view(g, false);
        ForestBuilder builder(view, shard_count, exec);
        return with_ops([&](const TaskRegistry& reg) { return builder.run(reg); }).transform([&] { return builder.forest(); });
    });
}
}  // namespace nimblecas::search_dist
