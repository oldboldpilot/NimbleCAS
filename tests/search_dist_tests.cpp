// Tests for nimblecas.search_dist: graph search decomposed into per-round task graphs and run
// over an Executor -- serial, local-parallel, or (unchanged) a distributed one over a broker.
// @author Olumuyiwa Oluwasanmi
//
// The contract under test is agreement with the in-process algorithms in nimblecas.search. Every
// graph here is built once as a WireGraph and driven BOTH ways -- through the distributed entry
// point and through `dijkstra` / `a_star` over the same graph's callbacks -- so the comparison is
// against the trusted implementation on identical input rather than against a hand-copied number.
//
// The round-based relaxation this module uses is a different algorithm from Dijkstra, not a
// parallelisation of it, so the agreement is a real property worth testing and not a tautology.

import std;
import nimblecas.core;
import nimblecas.search;
import nimblecas.search_dist;
import nimblecas.taskdag;
import nimblecas.taskdag_sgee;
import nimblecas.testing;

using nimblecas::a_star;
using nimblecas::bfs;
using nimblecas::iterative_deepening_dfs;
using nimblecas::dijkstra;
using nimblecas::local_parallel_executor;
using nimblecas::MathError;
using nimblecas::parallel_multistart_tabu;
using nimblecas::Payload;
using nimblecas::serial_executor;
using nimblecas::TabuState;
using nimblecas::TaskRegistry;
using nimblecas::FakeBrokerPort;
using nimblecas::InMemoryResultChannel;
using nimblecas::SgeeDistributedExecutor;
using nimblecas::SgeeExecutorConfig;
using nimblecas::search_dist::decode_proposals;
using nimblecas::search_dist::distributed_a_star;
using nimblecas::search_dist::distributed_bfs;
using nimblecas::search_dist::distributed_floyd_warshall;
using nimblecas::search_dist::distributed_iterative_deepening;
using nimblecas::search_dist::distributed_reachable_set;
using nimblecas::search_dist::distributed_weighted_a_star;
using nimblecas::search_dist::distributed_multistart_tabu;
using nimblecas::search_dist::distributed_shortest_path;
using nimblecas::search_dist::distributed_sssp;
using nimblecas::search_dist::Edge;
using nimblecas::search_dist::encode_frontier;
using nimblecas::search_dist::encode_slice;
using nimblecas::search_dist::FrontierEntry;
using nimblecas::search_dist::Proposal;
using nimblecas::search_dist::WireGraph;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// A 6-node graph with two routes to node 5 of DIFFERENT cost, so the optimum is unique and paths
// can be compared as well as costs.
//
//   0 -1-> 1 -2-> 2 -1-> 5      (total 4)
//   0 -7-> 3 -1-> 4 -1-> 5      (total 9)
//   1 -9-> 4
[[nodiscard]] auto diamond_graph() -> WireGraph {
    WireGraph g;
    g.adjacency = {
        {Edge{.target = 1, .cost = 1}, Edge{.target = 3, .cost = 7}},
        {Edge{.target = 2, .cost = 2}, Edge{.target = 4, .cost = 9}},
        {Edge{.target = 5, .cost = 1}},
        {Edge{.target = 4, .cost = 1}},
        {Edge{.target = 5, .cost = 1}},
        {},
    };
    return g;
}

// A 10-node line 0 -> 1 -> ... -> 9, every edge cost 2. A path of nine edges needs nine rounds,
// which is what exercises the round loop rather than a single fan-out.
[[nodiscard]] auto line_graph(std::int64_t n, std::int64_t w) -> WireGraph {
    WireGraph g;
    g.adjacency.resize(static_cast<std::size_t>(n));
    for (std::int64_t i = 0; i + 1 < n; ++i) {
        g.adjacency[static_cast<std::size_t>(i)].push_back(Edge{.target = i + 1, .cost = w});
    }
    return g;
}

// Manhattan distance to the bottom-right corner of a rows x cols grid, which is admissible when
// every edge costs at least 1.
[[nodiscard]] auto grid_graph(std::int64_t rows, std::int64_t cols, std::int64_t w) -> WireGraph {
    WireGraph g;
    const auto n = static_cast<std::size_t>(rows * cols);
    g.adjacency.resize(n);
    g.heuristic.resize(n);
    for (std::int64_t r = 0; r < rows; ++r) {
        for (std::int64_t c = 0; c < cols; ++c) {
            const std::int64_t id = r * cols + c;
            if (c + 1 < cols) {
                g.adjacency[static_cast<std::size_t>(id)].push_back(
                    Edge{.target = id + 1, .cost = w});
            }
            if (r + 1 < rows) {
                g.adjacency[static_cast<std::size_t>(id)].push_back(
                    Edge{.target = id + cols, .cost = w});
            }
            g.heuristic[static_cast<std::size_t>(id)] = ((rows - 1 - r) + (cols - 1 - c)) * w;
        }
    }
    return g;
}

// The serial oracle over the same graph, so both sides see identical input.
[[nodiscard]] auto serial_path(const WireGraph& g, std::int64_t start, std::int64_t goal)
    -> nimblecas::Result<std::pair<std::vector<std::int64_t>, std::int64_t>> {
    return dijkstra(
        start, [goal](std::int64_t u) -> bool { return u == goal; },
        nimblecas::search_dist::successors_of(g), nimblecas::search_dist::cost_of(g));
}

[[nodiscard]] auto serial_astar(const WireGraph& g, std::int64_t start, std::int64_t goal)
    -> nimblecas::Result<std::pair<std::vector<std::int64_t>, std::int64_t>> {
    return a_star(
        start, [goal](std::int64_t u) -> bool { return u == goal; },
        nimblecas::search_dist::successors_of(g), nimblecas::search_dist::cost_of(g),
        nimblecas::search_dist::heuristic_of(g));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.search_dist")
        .test("validate_accepts_a_well_formed_graph",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  t.expect(nimblecas::search_dist::validate(g).has_value(),
                           "a graph with in-range targets and non-negative costs validates");
              })
        .test("validate_rejects_a_negative_edge_cost",
              [](TestContext& t) {
                  WireGraph g = diamond_graph();
                  g.adjacency[0][0].cost = -1;
                  auto r = nimblecas::search_dist::validate(g);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::domain_error),
                           "a negative edge cost is a domain_error");
              })
        .test("validate_rejects_an_out_of_range_edge_target",
              [](TestContext& t) {
                  WireGraph g = diamond_graph();
                  g.adjacency[0][0].target = 99;
                  auto r = nimblecas::search_dist::validate(g);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::domain_error),
                           "an edge pointing outside the graph is a domain_error");
              })
        .test("validate_rejects_a_heuristic_of_the_wrong_length",
              [](TestContext& t) {
                  WireGraph g = diamond_graph();
                  g.heuristic = {0, 0};
                  auto r = nimblecas::search_dist::validate(g);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::domain_error),
                           "a heuristic with one entry per node is required when present");
              })
        .test("validate_rejects_a_negative_heuristic_value",
              [](TestContext& t) {
                  WireGraph g = diamond_graph();
                  g.heuristic = {0, 0, 0, 0, 0, -1};
                  auto r = nimblecas::search_dist::validate(g);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::domain_error),
                           "a negative heuristic value is a domain_error");
              })
        .test("successors_and_cost_adapters_reproduce_the_graph",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  const auto succ = nimblecas::search_dist::successors_of(g);
                  const auto cost = nimblecas::search_dist::cost_of(g);
                  const std::vector<std::int64_t> from_zero{1, 3};
                  t.expect(succ(0) == from_zero, "node 0's successors are exactly {1, 3}");
                  t.expect(cost(0, 1) == 1, "edge 0->1 costs 1");
                  t.expect(cost(0, 3) == 7, "edge 0->3 costs 7");
                  t.expect(succ(5).empty(), "node 5 is a sink with no successors");
                  t.expect(succ(99).empty(), "a node outside the graph has no successors");
              })
        .test("slice_payload_round_trips_through_a_relax_task",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  TaskRegistry reg;
                  t.expect(nimblecas::search_dist::register_ops(reg).has_value(),
                           "both operations register on a fresh registry");
                  const std::vector<FrontierEntry> front{FrontierEntry{.node = 0, .distance = 0}};
                  auto graph = nimblecas::search_dist::build_round_graph(
                      reg, g, front, std::numeric_limits<std::int64_t>::max(), 1);
                  t.expect(graph.has_value(), "a one-shard round graph builds");
                  if (!graph.has_value()) {
                      return;
                  }
                  t.expect(graph->size() == 1, "one shard yields exactly one task");
                  auto exec = serial_executor();
                  auto run = exec->run(*graph);
                  t.expect(run.has_value(), "the round runs");
                  if (!run.has_value() || run->outputs.size() != 1 || !run->outputs[0]) {
                      return;
                  }
                  auto ps = decode_proposals(*run->outputs[0]);
                  t.expect(ps.has_value(), "the shard's proposals decode");
                  if (!ps.has_value() || ps->size() != 2) {
                      return;
                  }
                  const Proposal a{.target = 1, .distance = 1, .parent = 0};
                  const Proposal b{.target = 3, .distance = 7, .parent = 0};
                  t.expect((*ps)[0] == a, "relaxing node 0 proposes node 1 at distance 1");
                  t.expect((*ps)[1] == b, "relaxing node 0 proposes node 3 at distance 7");
              })
        .test("a_shard_count_beyond_the_nodes_counts_as_the_number_of_nodes",
              [](TestContext& t) {
                  constexpr std::size_t many = std::numeric_limits<std::size_t>::max();
                  const WireGraph g = line_graph(10, 2);
                  auto exec = serial_executor();
                  t.expect(distributed_sssp(g, 0, many, *exec) == distributed_sssp(g, 0, 1, *exec), "shortest distances");
                  t.expect(distributed_floyd_warshall(g, many, *exec) == distributed_floyd_warshall(g, 1, *exec), "all distances");
                  t.expect(nimblecas::search_dist::distributed_triangle_counts(g, many, *exec) == std::vector<std::int64_t>(10, 0), "triangles");
                  t.expect(nimblecas::search_dist::distributed_minimum_spanning_forest(g, many, *exec) ==
                               nimblecas::search_dist::distributed_minimum_spanning_forest(g, 1, *exec),
                           "the spanning forest");
              })
        .test("nodes_of_equal_value_on_a_cycle_are_not_each_others_parents",
              [](TestContext& t) {
                  using Route = std::pair<std::vector<std::int64_t>, std::int64_t>;
                  auto exec = serial_executor();
                  // 1 -> 0, and a loop at 0 that costs nothing.
                  const WireGraph loop{.adjacency = {{{.target = 0, .cost = 0}}, {{.target = 0, .cost = 0}}}, .heuristic = {}, .landscape = {}};
                  t.expect(distributed_shortest_path(loop, 1, 0, 1, *exec) == Route{{1, 0}, 0}, "the loop is not taken");
                  // 3 -> 2, and the cycle 2 -> 1 -> 0 -> 2, all of width 5.
                  const WireGraph cycle{.adjacency = {{{.target = 2, .cost = 5}}, {{.target = 0, .cost = 5}}, {{.target = 1, .cost = 5}}, {{.target = 2, .cost = 5}}},
                                        .heuristic = {},
                                        .landscape = {}};
                  t.expect(nimblecas::search_dist::distributed_widest_path(cycle, 3, 0, 1, *exec) == Route{{3, 2, 1, 0}, 5}, "the cycle is left where it is");
              })
        .test("a_payload_that_names_a_node_outside_the_graph_is_a_syntax_error",
              [](TestContext& t) {
                  using nimblecas::OpId;
                  using nimblecas::TaskGraph;
                  constexpr std::uint64_t mark = 0x4e43535f54524931ULL;  // of the range of nodes for triangles
                  TaskRegistry reg;
                  t.expect(nimblecas::search_dist::register_ops(reg).has_value(), "operations register");
                  Payload range;
                  for (const std::uint64_t v : {mark, std::uint64_t{0}, std::uint64_t{2}}) {
                      range.append_range(std::bit_cast<std::array<std::byte, 8>>(v));
                  }
                  // encode_slice does not check the targets: 5'000'000 is not one of the two nodes.
                  for (const std::int64_t target : {std::int64_t{1}, std::int64_t{5'000'000}, std::int64_t{-1}}) {
                      const WireGraph g{.adjacency = {{{.target = target, .cost = 1}, {.target = target, .cost = 1}}, {}}, .heuristic = {}, .landscape = {}};
                      const auto counted = encode_slice(g, 0, 2).and_then([&](Payload slice) {
                          TaskGraph graph;
                          return graph.add_named_task(reg, OpId{nimblecas::search_dist::tri_op_id}, {std::move(slice), range})
                              .and_then([&](const auto&) { return serial_executor()->run(graph); })
                              .and_then([](const auto& run) { return run.outputs.front(); });
                      });
                      if (target == 1) {
                          t.expect(counted.has_value(), "a target in the graph");
                      } else {
                          t.expect_error(counted, MathError::syntax_error, "a target outside");
                      }
                  }
              })
        .test("build_round_graph_makes_one_task_per_shard",
              [](TestContext& t) {
                  const WireGraph g = line_graph(10, 2);
                  TaskRegistry reg;
                  t.expect(nimblecas::search_dist::register_ops(reg).has_value(),
                           "operations register");
                  const std::vector<FrontierEntry> front{FrontierEntry{.node = 0, .distance = 0}};
                  for (const std::size_t shards : {std::size_t{1}, std::size_t{3},
                                                   std::size_t{4}, std::size_t{10}}) {
                      auto graph = nimblecas::search_dist::build_round_graph(
                          reg, g, front, std::numeric_limits<std::int64_t>::max(), shards);
                      t.expect(graph.has_value() && graph->size() == shards,
                               "the round graph has exactly one task per requested shard");
                  }
              })
        .test("build_round_graph_rejects_zero_shards",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  TaskRegistry reg;
                  t.expect(nimblecas::search_dist::register_ops(reg).has_value(),
                           "operations register");
                  const std::vector<FrontierEntry> front{FrontierEntry{.node = 0, .distance = 0}};
                  auto r = nimblecas::search_dist::build_round_graph(reg, g, front, 0, 0);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::domain_error),
                           "zero shards is a domain_error");
              })
        .test("register_ops_twice_on_one_registry_is_a_domain_error",
              [](TestContext& t) {
                  TaskRegistry reg;
                  t.expect(nimblecas::search_dist::register_ops(reg).has_value(),
                           "the first registration succeeds");
                  auto second = nimblecas::search_dist::register_ops(reg);
                  t.expect(!second.has_value() && second == std::unexpected(MathError::domain_error),
                           "registering the same operation again is a domain_error");
              })
        .test("decode_proposals_rejects_bytes_it_did_not_write",
              [](TestContext& t) {
                  const Payload empty;
                  auto r0 = decode_proposals(empty);
                  t.expect(!r0.has_value() && r0 == std::unexpected(MathError::syntax_error),
                           "empty bytes are a syntax_error, not an empty proposal list");
                  Payload garbage;
                  for (const char c : std::string_view{"not a proposal payload at all"}) {
                      garbage.push_back(static_cast<std::byte>(c));
                  }
                  auto r1 = decode_proposals(garbage);
                  t.expect(!r1.has_value() && r1 == std::unexpected(MathError::syntax_error),
                           "arbitrary bytes are a syntax_error");
              })
        .test("decode_proposals_rejects_a_truncated_payload",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  TaskRegistry reg;
                  if (!nimblecas::search_dist::register_ops(reg)) {
                      return;
                  }
                  const std::vector<FrontierEntry> front{FrontierEntry{.node = 0, .distance = 0}};
                  auto graph = nimblecas::search_dist::build_round_graph(
                      reg, g, front, std::numeric_limits<std::int64_t>::max(), 1);
                  if (!graph.has_value()) {
                      return;
                  }
                  auto exec = serial_executor();
                  auto run = exec->run(*graph);
                  if (!run.has_value() || run->outputs.size() != 1 || !run->outputs[0]) {
                      return;
                  }
                  Payload good = *run->outputs[0];
                  t.expect(decode_proposals(good).has_value(), "the intact payload decodes");
                  good.pop_back();
                  auto r = decode_proposals(good);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::syntax_error),
                           "a payload one byte short is a syntax_error, never a short list");
              })
        .test("encode_slice_rejects_a_range_outside_the_graph",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  auto r = encode_slice(g, 4, 9);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::domain_error),
                           "a slice running past the last node is a domain_error");
                  const auto ok = encode_slice(g, 4, 2);
                  t.expect(ok.has_value(), "a slice ending exactly at the last node is accepted");
              })
        .test("distributed_sssp_matches_dijkstra_on_every_node_of_the_diamond",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  auto exec = serial_executor();
                  auto d = distributed_sssp(g, 0, 3, *exec);
                  t.expect(d.has_value(), "the distributed sssp succeeds");
                  if (!d.has_value() || d->size() != 6) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 1, 3, 7, 8, 4};
                  for (std::size_t i = 0; i < expected.size(); ++i) {
                      const auto oracle = serial_path(g, 0, static_cast<std::int64_t>(i));
                      t.expect((*d)[i].has_value() && *(*d)[i] == expected[i],
                               "the distributed distance equals the hand-computed distance");
                      t.expect(oracle.has_value() && oracle->second == expected[i],
                               "dijkstra agrees with the same hand-computed distance");
                  }
              })
        .test("distributed_sssp_reports_unreachable_nodes_as_nullopt",
              [](TestContext& t) {
                  WireGraph g = diamond_graph();
                  g.adjacency.push_back({});               // node 6, isolated
                  g.adjacency.push_back({Edge{.target = 6, .cost = 1}});  // node 7 -> 6 only
                  auto exec = serial_executor();
                  auto d = distributed_sssp(g, 0, 2, *exec);
                  t.expect(d.has_value(), "the sssp succeeds on a graph with an unreachable part");
                  if (!d.has_value() || d->size() != 8) {
                      return;
                  }
                  t.expect(!(*d)[6].has_value(), "an unreachable node has no distance");
                  t.expect(!(*d)[7].has_value(), "a node reaching only unreachable nodes has none");
                  t.expect((*d)[0].has_value() && *(*d)[0] == 0, "the source is at distance 0");
              })
        .test("distributed_sssp_is_identical_for_every_shard_count",
              [](TestContext& t) {
                  const WireGraph g = grid_graph(4, 4, 3);
                  auto exec = serial_executor();
                  auto baseline = distributed_sssp(g, 0, 1, *exec);
                  t.expect(baseline.has_value(), "the one-shard run succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }
                  for (const std::size_t shards : {std::size_t{2}, std::size_t{3},
                                                   std::size_t{5}, std::size_t{16},
                                                   std::size_t{64}}) {
                      auto d = distributed_sssp(g, 0, shards, *exec);
                      t.expect(d.has_value() && *d == *baseline,
                               "the partition into shards does not change a single distance");
                  }
              })
        .test("distributed_sssp_is_identical_on_both_executors",
              [](TestContext& t) {
                  const WireGraph g = grid_graph(5, 5, 2);
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  auto a = distributed_sssp(g, 0, 4, *ser);
                  t.expect(a.has_value(), "the serial executor succeeds");
                  if (!a.has_value()) {
                      return;
                  }
                  // Repeated so a scheduling dependence shows up as a flake, which is exactly
                  // what this assertion exists to catch.
                  for (int attempt = 0; attempt < 8; ++attempt) {
                      auto b = distributed_sssp(g, 0, 4, *par);
                      t.expect(b.has_value() && *b == *a,
                               "the parallel executor gives byte-for-byte the same distances");
                  }
              })
        .test("distributed_shortest_path_matches_dijkstra_path_and_cost_on_the_diamond",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  auto exec = serial_executor();
                  auto d = distributed_shortest_path(g, 0, 5, 3, *exec);
                  const auto oracle = serial_path(g, 0, 5);
                  t.expect(d.has_value(), "the distributed path search succeeds");
                  t.expect(oracle.has_value(), "dijkstra succeeds on the same graph");
                  if (!d.has_value() || !oracle.has_value()) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 1, 2, 5};
                  t.expect(d->second == 4, "the optimal cost is exactly 4");
                  t.expect(d->second == oracle->second, "the cost equals dijkstra's cost");
                  t.expect(d->first == expected, "the path is exactly {0, 1, 2, 5}");
                  t.expect(d->first == oracle->first,
                           "the path equals dijkstra's path where the optimum is unique");
              })
        .test("distributed_shortest_path_matches_dijkstra_across_a_long_line",
              [](TestContext& t) {
                  const WireGraph g = line_graph(12, 5);
                  auto exec = local_parallel_executor();
                  auto d = distributed_shortest_path(g, 0, 11, 3, *exec);
                  const auto oracle = serial_path(g, 0, 11);
                  t.expect(d.has_value() && oracle.has_value(), "both searches succeed");
                  if (!d.has_value() || !oracle.has_value()) {
                      return;
                  }
                  t.expect(d->second == 55, "eleven edges of cost 5 total exactly 55");
                  t.expect(d->second == oracle->second, "the cost equals dijkstra's");
                  t.expect(d->first.size() == 12, "the path visits all twelve nodes");
                  t.expect(d->first == oracle->first, "the path equals dijkstra's path");
              })
        .test("distributed_shortest_path_from_a_node_to_itself_is_the_single_node_at_cost_zero",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  auto exec = serial_executor();
                  auto d = distributed_shortest_path(g, 3, 3, 2, *exec);
                  t.expect(d.has_value(), "start == goal succeeds");
                  if (!d.has_value()) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{3};
                  t.expect(d->first == expected, "the path is exactly {3}");
                  t.expect(d->second == 0, "the cost is exactly 0");
              })
        .test("distributed_shortest_path_to_an_unreachable_goal_is_undefined_value",
              [](TestContext& t) {
                  WireGraph g = diamond_graph();
                  g.adjacency.push_back({});  // node 6, unreachable from 0
                  auto exec = serial_executor();
                  auto d = distributed_shortest_path(g, 0, 6, 2, *exec);
                  t.expect(!d.has_value() && d == std::unexpected(MathError::undefined_value),
                           "an unreachable goal is undefined_value, never a partial path");
                  const auto oracle = serial_path(g, 0, 6);
                  t.expect(!oracle.has_value() && oracle == std::unexpected(MathError::undefined_value),
                           "dijkstra reports the same error on the same graph");
              })
        .test("distributed_shortest_path_rejects_out_of_range_endpoints_and_zero_shards",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  auto exec = serial_executor();
                  auto a = distributed_shortest_path(g, -1, 5, 2, *exec);
                  t.expect(!a.has_value() && a == std::unexpected(MathError::domain_error),
                           "a negative start is a domain_error");
                  auto b = distributed_shortest_path(g, 0, 99, 2, *exec);
                  t.expect(!b.has_value() && b == std::unexpected(MathError::domain_error),
                           "a goal outside the graph is a domain_error");
                  auto c = distributed_shortest_path(g, 0, 5, 0, *exec);
                  t.expect(!c.has_value() && c == std::unexpected(MathError::domain_error),
                           "zero shards is a domain_error");
              })
        .test("distributed_a_star_matches_a_star_cost_on_a_grid",
              [](TestContext& t) {
                  const WireGraph g = grid_graph(5, 5, 3);
                  auto exec = serial_executor();
                  auto d = distributed_a_star(g, 0, 24, 4, *exec);
                  const auto oracle = serial_astar(g, 0, 24);
                  t.expect(d.has_value() && oracle.has_value(), "both searches succeed");
                  if (!d.has_value() || !oracle.has_value()) {
                      return;
                  }
                  t.expect(d->second == 24, "eight grid steps of cost 3 total exactly 24");
                  t.expect(d->second == oracle->second, "the cost equals a_star's cost");
              })
        .test("distributed_a_star_cost_equals_distributed_shortest_path_cost",
              [](TestContext& t) {
                  const WireGraph g = grid_graph(4, 6, 2);
                  auto exec = local_parallel_executor();
                  auto with_h = distributed_a_star(g, 0, 23, 3, *exec);
                  auto without_h = distributed_shortest_path(g, 0, 23, 3, *exec);
                  t.expect(with_h.has_value() && without_h.has_value(), "both searches succeed");
                  if (!with_h.has_value() || !without_h.has_value()) {
                      return;
                  }
                  t.expect(with_h->second == without_h->second,
                           "heuristic pruning does not change the optimal cost");
                  t.expect(with_h->first == without_h->first,
                           "heuristic pruning does not change the chosen optimal path");
              })
        .test("distributed_a_star_with_a_zero_heuristic_equals_dijkstra",
              [](TestContext& t) {
                  WireGraph g = grid_graph(4, 4, 5);
                  g.heuristic.assign(g.adjacency.size(), 0);
                  auto exec = serial_executor();
                  auto d = distributed_a_star(g, 0, 15, 2, *exec);
                  const auto oracle = serial_path(g, 0, 15);
                  t.expect(d.has_value() && oracle.has_value(), "both searches succeed");
                  if (!d.has_value() || !oracle.has_value()) {
                      return;
                  }
                  t.expect(d->second == oracle->second,
                           "a zero heuristic makes the search agree with dijkstra's cost");
                  t.expect(d->first == oracle->first, "and with dijkstra's path");
              })
        .test("distributed_a_star_on_an_unreachable_goal_is_undefined_value",
              [](TestContext& t) {
                  WireGraph g = grid_graph(3, 3, 1);
                  g.adjacency.push_back({});      // node 9, unreachable
                  g.heuristic.push_back(0);
                  auto exec = serial_executor();
                  auto d = distributed_a_star(g, 0, 9, 2, *exec);
                  t.expect(!d.has_value() && d == std::unexpected(MathError::undefined_value),
                           "an unreachable goal is undefined_value under pruning too");
              })
        .test("a_zero_cost_edge_does_not_break_the_distances",
              [](TestContext& t) {
                  // Zero-weight edges are the case a settle-once scheme gets wrong, because two
                  // nodes at the same key can still improve each other.
                  WireGraph g;
                  g.adjacency = {
                      {Edge{.target = 1, .cost = 0}, Edge{.target = 2, .cost = 5}},
                      {Edge{.target = 2, .cost = 0}},
                      {Edge{.target = 3, .cost = 1}},
                      {},
                  };
                  auto exec = serial_executor();
                  auto d = distributed_sssp(g, 0, 4, *exec);
                  t.expect(d.has_value(), "the sssp succeeds with zero-cost edges");
                  if (!d.has_value() || d->size() != 4) {
                      return;
                  }
                  t.expect((*d)[1].has_value() && *(*d)[1] == 0, "node 1 is reached at cost 0");
                  t.expect((*d)[2].has_value() && *(*d)[2] == 0,
                           "node 2 is reached at cost 0 through the zero-cost chain, not 5");
                  t.expect((*d)[3].has_value() && *(*d)[3] == 1, "node 3 is reached at cost 1");
                  const auto oracle = serial_path(g, 0, 3);
                  t.expect(oracle.has_value() && oracle->second == 1,
                           "dijkstra agrees the cost to node 3 is 1");
              })
        .test("a_cycle_does_not_prevent_termination",
              [](TestContext& t) {
                  WireGraph g;
                  g.adjacency = {
                      {Edge{.target = 1, .cost = 1}},
                      {Edge{.target = 2, .cost = 1}},
                      {Edge{.target = 0, .cost = 1}, Edge{.target = 3, .cost = 4}},
                      {},
                  };
                  auto exec = serial_executor();
                  auto d = distributed_sssp(g, 0, 2, *exec);
                  t.expect(d.has_value(), "a cyclic graph terminates rather than looping");
                  if (!d.has_value() || d->size() != 4) {
                      return;
                  }
                  t.expect((*d)[0].has_value() && *(*d)[0] == 0, "the source stays at 0");
                  t.expect((*d)[3].has_value() && *(*d)[3] == 6, "node 3 is reached at cost 6");
              })
        .test("a_path_cost_that_would_overflow_is_reported_as_overflow",
              [](TestContext& t) {
                  constexpr std::int64_t big = std::numeric_limits<std::int64_t>::max() - 1;
                  WireGraph g;
                  g.adjacency = {
                      {Edge{.target = 1, .cost = big}},
                      {Edge{.target = 2, .cost = big}},
                      {},
                  };
                  auto exec = serial_executor();
                  auto d = distributed_sssp(g, 0, 2, *exec);
                  t.expect(!d.has_value() && d == std::unexpected(MathError::overflow),
                           "a path cost past int64 is overflow, never a wrapped-around distance");
              })
        .test("distributed_multistart_tabu_with_one_start_matches_the_serial_tabu_search",
              [](TestContext& t) {
                  WireGraph g = line_graph(8, 1);
                  // Make it walkable in both directions so the local search has somewhere to go.
                  for (std::int64_t i = 1; i < 8; ++i) {
                      g.adjacency[static_cast<std::size_t>(i)].push_back(
                          Edge{.target = i - 1, .cost = 1});
                  }
                  g.landscape = {9, 7, 5, 3, 1, 4, 6, 8};
                  auto exec = serial_executor();
                  const std::vector<std::int64_t> starts{0};
                  auto d = distributed_multistart_tabu(g, starts, 2, 20, *exec);
                  t.expect(d.has_value(), "the distributed tabu search succeeds");
                  if (!d.has_value()) {
                      return;
                  }
                  const std::vector<TabuState> serial_starts{TabuState{0}};
                  const auto succ = nimblecas::search_dist::successors_of(g);
                  const std::vector<std::int64_t> land = g.landscape;
                  auto oracle = parallel_multistart_tabu(
                      serial_starts,
                      [succ](const TabuState& s) -> std::vector<TabuState> {
                          std::vector<TabuState> out;
                          if (s.size() != 1) {
                              return out;
                          }
                          for (const std::int64_t v : succ(s[0])) {
                              out.push_back(TabuState{v});
                          }
                          return out;
                      },
                      [land](const TabuState& s) -> std::int64_t {
                          if (s.size() != 1 || s[0] < 0 ||
                              static_cast<std::size_t>(s[0]) >= land.size()) {
                              return std::numeric_limits<std::int64_t>::max();
                          }
                          return land[static_cast<std::size_t>(s[0])];
                      },
                      2, 20);
                  t.expect(oracle.has_value(), "the serial multistart tabu succeeds");
                  if (!oracle.has_value()) {
                      return;
                  }
                  t.expect(d->second == oracle->second,
                           "the distributed objective equals the serial objective");
                  t.expect(d->first == oracle->first,
                           "the distributed state equals the serial state");
                  t.expect(d->second == 1, "the minimum of the landscape is exactly 1");
              })
        .test("distributed_multistart_tabu_takes_the_best_across_starts",
              [](TestContext& t) {
                  WireGraph g;
                  // Two disjoint chains, so each start can only reach its own basin: the reduction
                  // is what picks between them, and that is the thing under test.
                  g.adjacency = {
                      {Edge{.target = 1, .cost = 1}},
                      {},
                      {Edge{.target = 3, .cost = 1}},
                      {},
                  };
                  g.landscape = {50, 40, 30, 10};
                  auto exec = local_parallel_executor();
                  const std::vector<std::int64_t> both{0, 2};
                  auto d = distributed_multistart_tabu(g, both, 1, 10, *exec);
                  t.expect(d.has_value(), "the two-start run succeeds");
                  if (!d.has_value()) {
                      return;
                  }
                  const TabuState expected{3};
                  t.expect(d->second == 10, "the best objective across both basins is exactly 10");
                  t.expect(d->first == expected, "the winning state is node 3");

                  const std::vector<std::int64_t> only_first{0};
                  auto worse = distributed_multistart_tabu(g, only_first, 1, 10, *exec);
                  t.expect(worse.has_value() && worse->second == 40,
                           "starting only in the first basin cannot find the better one");
              })
        .test("distributed_multistart_tabu_guards_its_arguments",
              [](TestContext& t) {
                  WireGraph g = line_graph(4, 1);
                  g.landscape = {4, 3, 2, 1};
                  auto exec = serial_executor();
                  const std::vector<std::int64_t> none;
                  auto a = distributed_multistart_tabu(g, none, 1, 5, *exec);
                  t.expect(!a.has_value() && a == std::unexpected(MathError::domain_error),
                           "an empty starts list is a domain_error");
                  const std::vector<std::int64_t> outside{99};
                  auto b = distributed_multistart_tabu(g, outside, 1, 5, *exec);
                  t.expect(!b.has_value() && b == std::unexpected(MathError::domain_error),
                           "a start outside the graph is a domain_error");
                  const std::vector<std::int64_t> ok{0};
                  auto c = distributed_multistart_tabu(g, ok, -1, 5, *exec);
                  t.expect(!c.has_value() && c == std::unexpected(MathError::domain_error),
                           "a negative tenure is a domain_error");
                  auto d = distributed_multistart_tabu(g, ok, 1, -5, *exec);
                  t.expect(!d.has_value() && d == std::unexpected(MathError::domain_error),
                           "a negative iteration count is a domain_error");
                  WireGraph no_land = line_graph(4, 1);
                  auto e = distributed_multistart_tabu(no_land, ok, 1, 5, *exec);
                  t.expect(!e.has_value() && e == std::unexpected(MathError::domain_error),
                           "a graph with no landscape is a domain_error, not a zero objective");
              })
        .test("distributed_multistart_tabu_is_identical_on_both_executors",
              [](TestContext& t) {
                  WireGraph g = line_graph(10, 1);
                  for (std::int64_t i = 1; i < 10; ++i) {
                      g.adjacency[static_cast<std::size_t>(i)].push_back(
                          Edge{.target = i - 1, .cost = 1});
                  }
                  g.landscape = {20, 15, 11, 8, 6, 5, 7, 9, 12, 16};
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  const std::vector<std::int64_t> starts{0, 3, 9};
                  auto a = distributed_multistart_tabu(g, starts, 2, 25, *ser);
                  t.expect(a.has_value(), "the serial executor succeeds");
                  if (!a.has_value()) {
                      return;
                  }
                  for (int attempt = 0; attempt < 8; ++attempt) {
                      auto b = distributed_multistart_tabu(g, starts, 2, 25, *par);
                      t.expect(b.has_value() && b->first == a->first && b->second == a->second,
                               "the parallel executor gives exactly the same best state and value");
                  }
              })
        .test("an_empty_frontier_ends_the_run_without_a_round",
              [](TestContext& t) {
                  // A single isolated node: the first round relaxes nothing, so the loop must
                  // finish rather than spin to its round budget.
                  WireGraph g;
                  g.adjacency = {{}};
                  auto exec = serial_executor();
                  auto d = distributed_sssp(g, 0, 1, *exec);
                  t.expect(d.has_value(), "a single-node graph succeeds");
                  if (!d.has_value() || d->size() != 1) {
                      return;
                  }
                  t.expect((*d)[0].has_value() && *(*d)[0] == 0, "the only node is at distance 0");
              })
        .test("randomised_graphs_agree_with_dijkstra_on_every_node",
              [](TestContext& t) {
                  // The hand-built graphs above test the cases their author thought of. This one
                  // tests the cases nobody thought of: 40 pseudo-random graphs, every node's
                  // distance compared against dijkstra. The seed is fixed, so a failure here is
                  // reproducible rather than a once-seen flake.
                  std::mt19937_64 rng(0x5eed1234u);
                  auto exec = serial_executor();
                  int graphs_checked = 0;
                  int nodes_checked = 0;
                  for (int trial = 0; trial < 40; ++trial) {
                      const auto n = static_cast<std::size_t>(3 + (rng() % 12));
                      WireGraph g;
                      g.adjacency.resize(n);
                      for (std::size_t u = 0; u < n; ++u) {
                          const std::size_t deg = rng() % 4;
                          for (std::size_t e = 0; e < deg; ++e) {
                              g.adjacency[u].push_back(
                                  Edge{.target = static_cast<std::int64_t>(rng() % n),
                                       .cost = static_cast<std::int64_t>(rng() % 10)});
                          }
                      }
                      const auto shards = static_cast<std::size_t>(1 + (rng() % 5));
                      auto d = distributed_sssp(g, 0, shards, *exec);
                      if (!d.has_value() || d->size() != n) {
                          t.expect(false, "every randomised sssp run succeeds");
                          continue;
                      }
                      ++graphs_checked;
                      bool all_match = true;
                      for (std::size_t v = 0; v < n; ++v) {
                          const auto oracle = serial_path(g, 0, static_cast<std::int64_t>(v));
                          const bool reachable = oracle.has_value();
                          if (reachable != (*d)[v].has_value()) {
                              all_match = false;
                              break;
                          }
                          if (reachable && oracle->second != *(*d)[v]) {
                              all_match = false;
                              break;
                          }
                          ++nodes_checked;
                      }
                      t.expect(all_match,
                               "the distributed distances match dijkstra for every node");
                  }
                  t.expect(graphs_checked == 40, "all forty randomised graphs were checked");
                  t.expect(nodes_checked > 200,
                           "the sweep covered a substantial number of nodes, not a handful");
              })
        .test("encode_frontier_and_slice_carry_int64_extremes_intact",
              [](TestContext& t) {
                  // A distance is a two's-complement bit pattern on the wire, so the extremes are
                  // where a sign-handling mistake would show up first.
                  constexpr std::int64_t lo = std::numeric_limits<std::int64_t>::min();
                  const std::vector<FrontierEntry> front{
                      FrontierEntry{.node = 0, .distance = lo}};
                  auto p = encode_frontier(front, std::numeric_limits<std::int64_t>::max());
                  t.expect(p.has_value(), "a frontier holding INT64_MIN encodes");
                  if (!p.has_value()) {
                      return;
                  }
                  t.expect(p->size() == 8 + 8 + 8 + 8 + 8 + 8 + 16,
                           "the payload is magic + bound + weight pair + semiring + count "
                           "+ one 16-byte entry");
                  WireGraph g;
                  g.adjacency = {{Edge{.target = 0, .cost = 0}}};
                  const auto s = encode_slice(g, 0, 1);
                  t.expect(s.has_value(), "a one-node slice encodes");
              })
        .test("distributed_bfs_finds_the_fewest_hop_path_and_matches_bfs_hop_count",
              [](TestContext& t) {
                  // Two routes to node 5: three hops the cheap way, two hops the dear way. BFS
                  // must take the SHORTER-IN-HOPS one, which is the dearer -- the case that
                  // separates it from the shortest-cost searches above.
                  WireGraph g;
                  g.adjacency = {
                      {Edge{.target = 1, .cost = 1}, Edge{.target = 4, .cost = 100}},
                      {Edge{.target = 2, .cost = 1}},
                      {Edge{.target = 5, .cost = 1}},
                      {},
                      {Edge{.target = 5, .cost = 100}},
                      {},
                  };
                  auto exec = serial_executor();
                  const std::vector<std::int64_t> goals{5};
                  auto d = distributed_bfs(g, 0, goals, 2, *exec);
                  t.expect(d.has_value(), "the distributed bfs succeeds");
                  if (!d.has_value()) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 4, 5};
                  t.expect(*d == expected, "the path is exactly {0, 4, 5} -- two hops, not three");
                  auto oracle = bfs(0, [](std::int64_t u) { return u == 5; },
                                    nimblecas::search_dist::successors_of(g));
                  t.expect(oracle.has_value(), "serial bfs succeeds on the same graph");
                  if (!oracle.has_value()) {
                      return;
                  }
                  t.expect(d->size() == oracle->size(),
                           "the distributed hop count equals the serial bfs hop count");
              })
        .test("distributed_bfs_matches_serial_bfs_hop_count_on_a_grid",
              [](TestContext& t) {
                  const WireGraph g = grid_graph(4, 5, 7);
                  auto exec = local_parallel_executor();
                  const std::vector<std::int64_t> goals{19};
                  auto d = distributed_bfs(g, 0, goals, 3, *exec);
                  auto oracle = bfs(0, [](std::int64_t u) { return u == 19; },
                                    nimblecas::search_dist::successors_of(g));
                  t.expect(d.has_value() && oracle.has_value(), "both searches succeed");
                  if (!d.has_value() || !oracle.has_value()) {
                      return;
                  }
                  t.expect(d->size() == 8, "the corner of a 4x5 grid is seven hops away");
                  t.expect(d->size() == oracle->size(), "the hop counts agree");
                  t.expect(d->front() == 0 && d->back() == 19,
                           "the path runs from the start to the goal");
              })
        .test("distributed_bfs_on_the_start_node_returns_the_single_node_path",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  auto exec = serial_executor();
                  const std::vector<std::int64_t> goals{2, 0};
                  auto d = distributed_bfs(g, 0, goals, 2, *exec);
                  t.expect(d.has_value(), "a start that is already a goal succeeds");
                  if (!d.has_value()) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0};
                  t.expect(*d == expected, "the path is exactly {0}");
              })
        .test("distributed_bfs_reports_an_unreachable_goal_and_guards_its_arguments",
              [](TestContext& t) {
                  WireGraph g = diamond_graph();
                  g.adjacency.push_back({});
                  auto exec = serial_executor();
                  const std::vector<std::int64_t> unreachable{6};
                  auto a = distributed_bfs(g, 0, unreachable, 2, *exec);
                  t.expect(!a.has_value() && a == std::unexpected(MathError::undefined_value),
                           "an unreachable goal is undefined_value");
                  const std::vector<std::int64_t> none;
                  auto b = distributed_bfs(g, 0, none, 2, *exec);
                  t.expect(!b.has_value() && b == std::unexpected(MathError::domain_error),
                           "an empty goal list is a domain_error");
                  const std::vector<std::int64_t> outside{99};
                  auto c = distributed_bfs(g, 0, outside, 2, *exec);
                  t.expect(!c.has_value() && c == std::unexpected(MathError::domain_error),
                           "a goal outside the graph is a domain_error");
              })
        .test("distributed_reachable_set_equals_the_nodes_a_serial_traversal_visits",
              [](TestContext& t) {
                  WireGraph g = diamond_graph();
                  g.adjacency.push_back({});                             // 6, isolated
                  g.adjacency.push_back({Edge{.target = 6, .cost = 1}}); // 7 -> 6 only
                  auto exec = serial_executor();
                  auto r = distributed_reachable_set(g, 0, 3, *exec);
                  t.expect(r.has_value(), "the reachable set is computed");
                  if (!r.has_value()) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 1, 2, 3, 4, 5};
                  t.expect(*r == expected,
                           "exactly nodes 0..5 are reachable, in ascending order");
                  // Cross-check against the serial traversals: every node in the set is reachable
                  // by bfs, and no node outside it is.
                  for (std::int64_t v = 0; v < 8; ++v) {
                      const bool in_set = std::ranges::find(*r, v) != r->end();
                      const auto path = bfs(0, [v](std::int64_t u) { return u == v; },
                                      nimblecas::search_dist::successors_of(g));
                      t.expect(in_set == path.has_value(),
                               "membership of the reachable set matches what bfs can reach");
                  }
              })
        .test("distributed_reachable_set_from_an_isolated_node_is_just_that_node",
              [](TestContext& t) {
                  WireGraph g = diamond_graph();
                  g.adjacency.push_back({});
                  auto exec = local_parallel_executor();
                  auto r = distributed_reachable_set(g, 6, 2, *exec);
                  t.expect(r.has_value(), "the reachable set of an isolated node is computed");
                  if (!r.has_value()) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{6};
                  t.expect(*r == expected, "only the node itself is reachable");
              })
        .test("distributed_iterative_deepening_matches_the_serial_hop_count",
              [](TestContext& t) {
                  WireGraph g;
                  g.adjacency = {
                      {Edge{.target = 1, .cost = 1}, Edge{.target = 3, .cost = 1}},
                      {Edge{.target = 2, .cost = 1}},
                      {Edge{.target = 5, .cost = 1}},
                      {Edge{.target = 4, .cost = 1}},
                      {Edge{.target = 5, .cost = 1}},
                      {},
                  };
                  auto exec = serial_executor();
                  const std::vector<std::int64_t> goals{5};
                  auto d = distributed_iterative_deepening(g, 0, goals, 10, 2, *exec);
                  auto oracle = iterative_deepening_dfs(
                      0, [](std::int64_t u) { return u == 5; },
                      nimblecas::search_dist::successors_of(g), 10);
                  t.expect(d.has_value() && oracle.has_value(), "both searches succeed");
                  if (!d.has_value() || !oracle.has_value()) {
                      return;
                  }
                  t.expect(d->size() == 4, "the shallowest goal is three hops away");
                  t.expect(d->size() == oracle->size(),
                           "the distributed hop count equals the serial one");
                  t.expect(d->front() == 0 && d->back() == 5,
                           "the path runs from the start to the goal");
              })
        .test("distributed_iterative_deepening_returns_not_converged_when_the_depth_runs_out",
              [](TestContext& t) {
                  const WireGraph g = line_graph(8, 1);
                  auto exec = serial_executor();
                  const std::vector<std::int64_t> goals{7};
                  auto shallow = distributed_iterative_deepening(g, 0, goals, 3, 2, *exec);
                  t.expect(!shallow.has_value() && shallow == std::unexpected(MathError::not_converged),
                           "too small a depth budget is not_converged, never a wrong path");
                  auto deep = distributed_iterative_deepening(g, 0, goals, 7, 2, *exec);
                  t.expect(deep.has_value(), "a sufficient depth budget finds the goal");
                  if (!deep.has_value()) {
                      return;
                  }
                  t.expect(deep->size() == 8, "the path is the whole eight-node line");
                  t.expect(distributed_iterative_deepening(g, 0, goals, std::numeric_limits<std::int64_t>::max(), 2, *exec) == deep,
                           "the largest depth budget is a depth budget");
              })
        .test("distributed_iterative_deepening_reports_an_exhausted_graph_as_undefined_value",
              [](TestContext& t) {
                  WireGraph g;
                  g.adjacency = {
                      {Edge{.target = 1, .cost = 1}},
                      {},
                      {},
                  };
                  auto exec = serial_executor();
                  const std::vector<std::int64_t> goals{2};
                  auto d = distributed_iterative_deepening(g, 0, goals, 10, 2, *exec);
                  t.expect(!d.has_value() && d == std::unexpected(MathError::undefined_value),
                           "a goal that no depth could reach is undefined_value, not "
                           "not_converged -- the two mean different things");
              })
        .test("distributed_iterative_deepening_terminates_on_a_cycle",
              [](TestContext& t) {
                  // The on-path ancestor check, not a global visited set: a node reachable by two
                  // routes of different length must stay reachable by the shorter one.
                  WireGraph g;
                  g.adjacency = {
                      {Edge{.target = 1, .cost = 1}},
                      {Edge{.target = 0, .cost = 1}, Edge{.target = 2, .cost = 1}},
                      {Edge{.target = 1, .cost = 1}, Edge{.target = 3, .cost = 1}},
                      {},
                  };
                  auto exec = local_parallel_executor();
                  const std::vector<std::int64_t> goals{3};
                  auto d = distributed_iterative_deepening(g, 0, goals, 8, 2, *exec);
                  t.expect(d.has_value(), "a cyclic graph terminates");
                  if (!d.has_value()) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 1, 2, 3};
                  t.expect(*d == expected, "the path is exactly {0, 1, 2, 3}");
              })
        .test("distributed_weighted_a_star_at_weight_one_equals_distributed_a_star",
              [](TestContext& t) {
                  const WireGraph g = grid_graph(4, 4, 3);
                  auto exec = serial_executor();
                  auto w1 = distributed_weighted_a_star(g, 0, 15, 1, 1, 3, *exec);
                  auto plain = distributed_a_star(g, 0, 15, 3, *exec);
                  t.expect(w1.has_value() && plain.has_value(), "both searches succeed");
                  if (!w1.has_value() || !plain.has_value()) {
                      return;
                  }
                  t.expect(w1->second == plain->second, "weight 1/1 gives the same cost");
                  t.expect(w1->first == plain->first, "weight 1/1 gives the same path");
              })
        .test("distributed_weighted_a_star_respects_its_suboptimality_bound",
              [](TestContext& t) {
                  const WireGraph g = grid_graph(5, 5, 2);
                  auto exec = local_parallel_executor();
                  auto optimal = distributed_shortest_path(g, 0, 24, 3, *exec);
                  t.expect(optimal.has_value(), "the optimum is computed");
                  if (!optimal.has_value()) {
                      return;
                  }
                  // The only promise weighted A* makes is cost <= w * optimum. Asserting exactly
                  // that, and not optimality, is the difference between a test and a wish.
                  for (const std::int64_t num : {std::int64_t{3}, std::int64_t{5}}) {
                      auto w = distributed_weighted_a_star(g, 0, 24, num, 2, 3, *exec);
                      t.expect(w.has_value(), "the weighted search succeeds");
                      if (!w.has_value()) {
                          continue;
                      }
                      t.expect(2 * w->second <= num * optimal->second,
                               "the returned cost is within w times the optimum");
                  }
              })
        .test("distributed_weighted_a_star_rejects_a_weight_below_one",
              [](TestContext& t) {
                  const WireGraph g = grid_graph(3, 3, 1);
                  auto exec = serial_executor();
                  auto a = distributed_weighted_a_star(g, 0, 8, 1, 2, 2, *exec);
                  t.expect(!a.has_value() && a == std::unexpected(MathError::domain_error),
                           "a weight below 1 is a domain_error -- it would prune better paths");
                  auto b = distributed_weighted_a_star(g, 0, 8, 3, 0, 2, *exec);
                  t.expect(!b.has_value() && b == std::unexpected(MathError::domain_error),
                           "a zero denominator is a domain_error");
                  auto c = distributed_weighted_a_star(g, 0, 8, -1, 1, 2, *exec);
                  t.expect(!c.has_value() && c == std::unexpected(MathError::domain_error),
                           "a negative weight is a domain_error");
              })
        .test("distributed_floyd_warshall_matches_dijkstra_from_every_source",
              [](TestContext& t) {
                  const WireGraph g = diamond_graph();
                  auto exec = serial_executor();
                  auto m = distributed_floyd_warshall(g, 3, *exec);
                  t.expect(m.has_value(), "the all-pairs matrix is computed");
                  if (!m.has_value() || m->size() != 6) {
                      return;
                  }
                  for (std::int64_t i = 0; i < 6; ++i) {
                      const auto& row = (*m)[static_cast<std::size_t>(i)];
                      if (row.size() != 6) {
                          t.expect(false, "every row has one entry per node");
                          continue;
                      }
                      t.expect(row[static_cast<std::size_t>(i)].has_value() &&
                                   *row[static_cast<std::size_t>(i)] == 0,
                               "the distance from a node to itself is exactly 0");
                      for (std::int64_t j = 0; j < 6; ++j) {
                          if (i == j) {
                              continue;
                          }
                          const auto oracle = serial_path(g, i, j);
                          const auto& cell = row[static_cast<std::size_t>(j)];
                          t.expect(cell.has_value() == oracle.has_value(),
                                   "reachability agrees with dijkstra for this pair");
                          if (cell.has_value() && oracle.has_value()) {
                              t.expect(*cell == oracle->second,
                                       "the all-pairs distance equals dijkstra's distance");
                          }
                      }
                  }
              })
        .test("distributed_floyd_warshall_is_identical_for_every_shard_count_and_executor",
              [](TestContext& t) {
                  const WireGraph g = grid_graph(4, 4, 2);
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  auto baseline = distributed_floyd_warshall(g, 1, *ser);
                  t.expect(baseline.has_value(), "the one-shard run succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }
                  for (const std::size_t shards : {std::size_t{2}, std::size_t{3},
                                                   std::size_t{5}, std::size_t{32}}) {
                      auto a = distributed_floyd_warshall(g, shards, *ser);
                      t.expect(a.has_value() && *a == *baseline,
                               "the row-block partition does not change a single entry");
                      auto b = distributed_floyd_warshall(g, shards, *par);
                      t.expect(b.has_value() && *b == *baseline,
                               "the parallel executor gives byte-for-byte the same matrix");
                  }
              })
        .test("distributed_floyd_warshall_collapses_parallel_edges_and_ignores_self_loops",
              [](TestContext& t) {
                  WireGraph g;
                  g.adjacency = {
                      {Edge{.target = 1, .cost = 9}, Edge{.target = 1, .cost = 4},
                       Edge{.target = 0, .cost = 5}},
                      {},
                  };
                  auto exec = serial_executor();
                  auto m = distributed_floyd_warshall(g, 2, *exec);
                  t.expect(m.has_value(), "the matrix is computed");
                  if (!m.has_value() || m->size() != 2 || (*m)[0].size() != 2) {
                      return;
                  }
                  t.expect((*m)[0][1].has_value() && *(*m)[0][1] == 4,
                           "two edges 0->1 collapse to the cheaper, exactly 4");
                  t.expect((*m)[0][0].has_value() && *(*m)[0][0] == 0,
                           "a cost-5 self-loop does not make the self-distance 5");
                  t.expect(!(*m)[1][0].has_value(), "node 0 is not reachable from node 1");
              })
        .test("distributed_floyd_warshall_on_an_empty_graph_is_an_empty_matrix",
              [](TestContext& t) {
                  const WireGraph g;
                  auto exec = serial_executor();
                  auto m = distributed_floyd_warshall(g, 2, *exec);
                  t.expect(m.has_value() && m->empty(),
                           "a graph with no nodes gives an empty matrix, not an error");
                  auto bad = distributed_floyd_warshall(g, 0, *exec);
                  t.expect(!bad.has_value() && bad == std::unexpected(MathError::domain_error),
                           "zero shards is still a domain_error");
              })
        .test("randomised_all_pairs_agree_with_dijkstra_from_every_source",
              [](TestContext& t) {
                  // The same adversarial sweep as the sssp one, against the all-pairs algorithm.
                  // Floyd-Warshall reaches its answer by a completely different route from
                  // Dijkstra, so agreement across random graphs is real evidence rather than a
                  // restatement of the implementation.
                  std::mt19937_64 rng(0xa11a17e5u);
                  auto exec = serial_executor();
                  int graphs_checked = 0;
                  for (int trial = 0; trial < 20; ++trial) {
                      const auto n = static_cast<std::size_t>(2 + (rng() % 7));
                      WireGraph g;
                      g.adjacency.resize(n);
                      for (std::size_t u = 0; u < n; ++u) {
                          const std::size_t deg = rng() % 4;
                          for (std::size_t e = 0; e < deg; ++e) {
                              g.adjacency[u].push_back(
                                  Edge{.target = static_cast<std::int64_t>(rng() % n),
                                       .cost = static_cast<std::int64_t>(rng() % 8)});
                          }
                      }
                      const auto shards = static_cast<std::size_t>(1 + (rng() % 4));
                      auto m = distributed_floyd_warshall(g, shards, *exec);
                      if (!m.has_value() || m->size() != n) {
                          t.expect(false, "every randomised all-pairs run succeeds");
                          continue;
                      }
                      ++graphs_checked;
                      bool all_match = true;
                      for (std::size_t i = 0; i < n && all_match; ++i) {
                          for (std::size_t j = 0; j < n; ++j) {
                              const auto& cell = (*m)[i][j];
                              if (i == j) {
                                  if (!cell.has_value() || *cell != 0) {
                                      all_match = false;
                                      break;
                                  }
                                  continue;
                              }
                              const auto oracle = serial_path(g, static_cast<std::int64_t>(i),
                                                              static_cast<std::int64_t>(j));
                              if (cell.has_value() != oracle.has_value()) {
                                  all_match = false;
                                  break;
                              }
                              if (cell.has_value() && *cell != oracle->second) {
                                  all_match = false;
                                  break;
                              }
                          }
                      }
                      t.expect(all_match,
                               "every all-pairs entry matches dijkstra from that source");
                  }
                  t.expect(graphs_checked == 20, "all twenty randomised graphs were checked");
              })
        .test("distributed_connected_components_is_identical_for_all_shard_counts_and_executors",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_connected_components;
                  const auto make_test_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(12);
                      const auto add_undirected = [&g](std::int64_t u, std::int64_t v) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                          g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = 1});
                      };
                      add_undirected(0, 1);
                      add_undirected(1, 2);
                      add_undirected(2, 3);
                      add_undirected(3, 4);
                      add_undirected(4, 0);

                      add_undirected(5, 6);
                      add_undirected(5, 7);
                      add_undirected(5, 8);

                      add_undirected(9, 10);
                      add_undirected(10, 11);
                      return g;
                  };

                  const WireGraph g = make_test_graph();
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  auto baseline = distributed_connected_components(g, 1, *ser);
                  t.expect(baseline.has_value(), "connected components 1-shard baseline succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }
                  t.expect(baseline->size() == 12, "baseline has one label per node");
                  if (baseline->size() != 12) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 0, 0, 0, 0, 5, 5, 5, 5, 9, 9, 9};
                  t.expect(*baseline == expected, "baseline labels match exact component roots");

                  for (const std::size_t shards : {std::size_t{2}, std::size_t{3}, std::size_t{5}, std::size_t{16}}) {
                      auto r_ser = distributed_connected_components(g, shards, *ser);
                      t.expect(r_ser.has_value() && *r_ser == *baseline,
                               "serial executor matches baseline across shard partitions");
                      for ([[maybe_unused]] const int rep : std::views::iota(0, 5)) {
                          auto r_par = distributed_connected_components(g, shards, *par);
                          t.expect(r_par.has_value() && *r_par == *baseline,
                                   "parallel executor matches baseline across repeats without flakes");
                      }
                  }
              })
        .test("distributed_strongly_connected_components_is_identical_for_all_shard_counts_and_executors",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_strongly_connected_components;
                  const auto make_test_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(8);
                      const auto add_directed = [&g](std::int64_t u, std::int64_t v) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                      };
                      add_directed(0, 1);
                      add_directed(1, 2);
                      add_directed(2, 0);
                      add_directed(2, 3);
                      add_directed(3, 4);
                      add_directed(4, 5);
                      add_directed(5, 6);
                      add_directed(6, 4);
                      add_directed(6, 7);
                      return g;
                  };

                  const WireGraph g = make_test_graph();
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  auto baseline = distributed_strongly_connected_components(g, 1, *ser);
                  t.expect(baseline.has_value(), "strongly connected components baseline succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }
                  t.expect(baseline->size() == 8, "baseline has one label per node");
                  if (baseline->size() != 8) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 0, 0, 3, 4, 4, 4, 7};
                  t.expect(*baseline == expected, "baseline SCC labels match exact components");

                  for (const std::size_t shards : {std::size_t{2}, std::size_t{3}, std::size_t{5}, std::size_t{16}}) {
                      auto r_ser = distributed_strongly_connected_components(g, shards, *ser);
                      t.expect(r_ser.has_value() && *r_ser == *baseline,
                               "strongly connected components serial executor matches baseline");
                      for ([[maybe_unused]] const int rep : std::views::iota(0, 5)) {
                          auto r_par = distributed_strongly_connected_components(g, shards, *par);
                          t.expect(r_par.has_value() && *r_par == *baseline,
                                   "strongly connected components parallel executor matches baseline across repeats");
                      }
                  }
              })
        .test("distributed_topological_order_is_identical_for_all_shard_counts_and_executors",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_topological_order;
                  const auto make_test_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(7);
                      const auto add_directed = [&g](std::int64_t u, std::int64_t v) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                      };
                      add_directed(0, 2);
                      add_directed(0, 3);
                      add_directed(1, 3);
                      add_directed(1, 4);
                      add_directed(2, 5);
                      add_directed(3, 5);
                      add_directed(4, 6);
                      add_directed(5, 6);
                      return g;
                  };

                  const WireGraph g = make_test_graph();
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  auto baseline = distributed_topological_order(g, 1, *ser);
                  t.expect(baseline.has_value(), "topological order baseline succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }
                  t.expect(baseline->size() == 7, "topological order contains all 7 nodes");

                  for (const std::size_t shards : {std::size_t{2}, std::size_t{3}, std::size_t{5}, std::size_t{16}}) {
                      auto r_ser = distributed_topological_order(g, shards, *ser);
                      t.expect(r_ser.has_value() && *r_ser == *baseline,
                               "topological order serial executor matches baseline for all shard counts");
                      for ([[maybe_unused]] const int rep : std::views::iota(0, 5)) {
                          auto r_par = distributed_topological_order(g, shards, *par);
                          t.expect(r_par.has_value() && *r_par == *baseline,
                                   "topological order parallel executor matches baseline across repeats");
                      }
                  }
              })
        .test("distributed_k_core_is_identical_for_all_shard_counts_and_executors",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_k_core;
                  const auto make_test_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(10);
                      const auto add_undirected = [&g](std::int64_t u, std::int64_t v) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                          g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = 1});
                      };
                      for (std::int64_t i = 0; i < 4; ++i) {
                          for (std::int64_t j = i + 1; j < 4; ++j) {
                              add_undirected(i, j);
                          }
                      }
                      add_undirected(4, 5);
                      add_undirected(5, 6);
                      add_undirected(6, 4);
                      add_undirected(3, 4);
                      add_undirected(6, 7);
                      add_undirected(7, 8);
                      add_undirected(8, 9);
                      return g;
                  };

                  const WireGraph g = make_test_graph();
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  auto baseline = distributed_k_core(g, 2, 1, *ser);
                  t.expect(baseline.has_value(), "k-core baseline succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 1, 2, 3, 4, 5, 6};
                  t.expect(*baseline == expected, "k-core baseline nodes match expected 2-core");

                  for (const std::size_t shards : {std::size_t{2}, std::size_t{3}, std::size_t{5}, std::size_t{16}}) {
                      auto r_ser = distributed_k_core(g, 2, shards, *ser);
                      t.expect(r_ser.has_value() && *r_ser == *baseline,
                               "k-core serial executor matches baseline for all shard counts");
                      for ([[maybe_unused]] const int rep : std::views::iota(0, 5)) {
                          auto r_par = distributed_k_core(g, 2, shards, *par);
                          t.expect(r_par.has_value() && *r_par == *baseline,
                                   "k-core parallel executor matches baseline across repeats");
                      }
                  }
              })
        .test("distributed_triangle_counts_is_identical_for_all_shard_counts_and_executors",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_triangle_counts;
                  const auto make_test_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(8);
                      const auto add_undirected = [&g](std::int64_t u, std::int64_t v) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                          g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = 1});
                      };
                      for (std::int64_t i = 0; i < 4; ++i) {
                          for (std::int64_t j = i + 1; j < 4; ++j) {
                              add_undirected(i, j);
                          }
                      }
                      add_undirected(3, 4);
                      add_undirected(4, 5);
                      add_undirected(5, 3);
                      add_undirected(5, 6);
                      add_undirected(6, 7);
                      add_undirected(7, 5);
                      return g;
                  };

                  const WireGraph g = make_test_graph();
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  auto baseline = distributed_triangle_counts(g, 1, *ser);
                  t.expect(baseline.has_value(), "triangle counts baseline succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }
                  t.expect(baseline->size() == 8, "triangle counts vector has size 8");
                  if (baseline->size() != 8) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{3, 3, 3, 4, 1, 2, 1, 1};
                  t.expect(*baseline == expected, "baseline triangle counts match exact counts");

                  for (const std::size_t shards : {std::size_t{2}, std::size_t{3}, std::size_t{5}, std::size_t{16}}) {
                      auto r_ser = distributed_triangle_counts(g, shards, *ser);
                      t.expect(r_ser.has_value() && *r_ser == *baseline,
                               "triangle counts serial executor matches baseline for all shard counts");
                      for ([[maybe_unused]] const int rep : std::views::iota(0, 5)) {
                          auto r_par = distributed_triangle_counts(g, shards, *par);
                          t.expect(r_par.has_value() && *r_par == *baseline,
                                   "triangle counts parallel executor matches baseline across repeats");
                      }
                  }
              })
        .test("distributed_widest_path_is_identical_for_all_shard_counts_and_executors",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_widest_path;
                  const WireGraph g = diamond_graph();
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  auto baseline = distributed_widest_path(g, 0, 5, 1, *ser);
                  t.expect(baseline.has_value(), "widest path baseline succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }

                  for (const std::size_t shards : {std::size_t{2}, std::size_t{3}, std::size_t{5}, std::size_t{16}}) {
                      auto r_ser = distributed_widest_path(g, 0, 5, shards, *ser);
                      t.expect(r_ser.has_value() && *r_ser == *baseline,
                               "widest path serial executor matches baseline for all shard counts");
                      for ([[maybe_unused]] const int rep : std::views::iota(0, 5)) {
                          auto r_par = distributed_widest_path(g, 0, 5, shards, *par);
                          t.expect(r_par.has_value() && *r_par == *baseline,
                                   "widest path parallel executor matches baseline across repeats");
                      }
                  }
              })
        .test("distributed_minimum_spanning_forest_is_identical_for_all_shard_counts_and_executors",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_minimum_spanning_forest;
                  using nimblecas::search_dist::MstEdge;
                  const auto make_test_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(6);
                      const auto add_undirected = [&g](std::int64_t u, std::int64_t v, std::int64_t w) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = w});
                          g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = w});
                      };
                      add_undirected(0, 1, 4);
                      add_undirected(0, 2, 2);
                      add_undirected(1, 2, 1);
                      add_undirected(1, 3, 5);
                      add_undirected(2, 3, 8);
                      add_undirected(2, 4, 10);
                      add_undirected(3, 4, 2);
                      add_undirected(3, 5, 6);
                      add_undirected(4, 5, 3);
                      return g;
                  };

                  const WireGraph g = make_test_graph();
                  auto ser = serial_executor();
                  auto par = local_parallel_executor();
                  auto baseline = distributed_minimum_spanning_forest(g, 1, *ser);
                  t.expect(baseline.has_value(), "minimum spanning forest baseline succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }

                  for (const std::size_t shards : {std::size_t{2}, std::size_t{3}, std::size_t{5}, std::size_t{16}}) {
                      auto r_ser = distributed_minimum_spanning_forest(g, shards, *ser);
                      t.expect(r_ser.has_value() && *r_ser == *baseline,
                               "minimum spanning forest serial executor matches baseline for all shard counts");
                      for ([[maybe_unused]] const int rep : std::views::iota(0, 5)) {
                          auto r_par = distributed_minimum_spanning_forest(g, shards, *par);
                          t.expect(r_par.has_value() && *r_par == *baseline,
                                   "minimum spanning forest parallel executor matches baseline across repeats");
                      }
                  }
              })
        .test("connected_components_on_two_disjoint_triangles_has_exact_labels",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_connected_components;
                  const auto make_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(6);
                      const auto add_undirected = [&g](std::int64_t u, std::int64_t v) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                          g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = 1});
                      };
                      add_undirected(0, 1);
                      add_undirected(1, 2);
                      add_undirected(2, 0);

                      add_undirected(3, 4);
                      add_undirected(4, 5);
                      add_undirected(5, 3);
                      return g;
                  };

                  const WireGraph g = make_graph();
                  auto exec = serial_executor();
                  auto r = distributed_connected_components(g, 2, *exec);
                  t.expect(r.has_value(), "connected components on two disjoint triangles succeeds");
                  if (!r.has_value()) {
                      return;
                  }
                  t.expect(r->size() == 6, "has 6 component labels");
                  if (r->size() != 6) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 0, 0, 3, 3, 3};
                  t.expect(*r == expected, "labels are exactly 0 for first triangle and 3 for second triangle");
              })
        .test("connected_components_cross_checked_against_serial_path_reachability",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_connected_components;
                  const auto make_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(6);
                      const auto add_undirected = [&g](std::int64_t u, std::int64_t v) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                          g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = 1});
                      };
                      add_undirected(0, 1);
                      add_undirected(1, 2);
                      add_undirected(3, 4);
                      return g;
                  };

                  const WireGraph g = make_graph();
                  auto exec = serial_executor();
                  auto r = distributed_connected_components(g, 2, *exec);
                  t.expect(r.has_value(), "connected components succeeds");
                  if (!r.has_value()) {
                      return;
                  }
                  t.expect(r->size() == 6, "all 6 nodes labeled");
                  if (r->size() != 6) {
                      return;
                  }
                  const std::vector<std::int64_t>& labels = *r;
                  for (std::int64_t u = 0; u < 6; ++u) {
                      for (std::int64_t v = 0; v < 6; ++v) {
                          const auto oracle = serial_path(g, u, v);
                          const bool reachable = oracle.has_value();
                          const bool same_label =
                              labels[static_cast<std::size_t>(u)] == labels[static_cast<std::size_t>(v)];
                          t.expect(reachable == same_label,
                                   "nodes share component label iff mutually reachable in undirected graph");
                      }
                  }
              })
        .test("strongly_connected_components_on_directed_cycle_and_dag_have_exact_labels",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_strongly_connected_components;
                  auto exec = serial_executor();

                  WireGraph cycle_g;
                  cycle_g.adjacency.resize(3);
                  cycle_g.adjacency[0].push_back(Edge{.target = 1, .cost = 1});
                  cycle_g.adjacency[1].push_back(Edge{.target = 2, .cost = 1});
                  cycle_g.adjacency[2].push_back(Edge{.target = 0, .cost = 1});

                  auto r_cycle = distributed_strongly_connected_components(cycle_g, 2, *exec);
                  t.expect(r_cycle.has_value(), "SCC on directed cycle succeeds");
                  if (r_cycle.has_value()) {
                      const std::vector<std::int64_t> expected_cycle{0, 0, 0};
                      t.expect(*r_cycle == expected_cycle, "all nodes in directed cycle share smallest label 0");
                  }

                  WireGraph dag_g;
                  dag_g.adjacency.resize(3);
                  dag_g.adjacency[0].push_back(Edge{.target = 1, .cost = 1});
                  dag_g.adjacency[1].push_back(Edge{.target = 2, .cost = 1});

                  auto r_dag = distributed_strongly_connected_components(dag_g, 2, *exec);
                  t.expect(r_dag.has_value(), "SCC on DAG succeeds");
                  if (r_dag.has_value()) {
                      const std::vector<std::int64_t> expected_dag{0, 1, 2};
                      t.expect(*r_dag == expected_dag, "each node in a DAG is its own SCC label");
                  }
              })
        .test("strongly_connected_components_on_multi_scc_graph_has_exact_labels",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_strongly_connected_components;
                  WireGraph g;
                  g.adjacency.resize(6);
                  const auto add_edge = [&g](std::int64_t u, std::int64_t v) -> void {
                      g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                  };
                  add_edge(0, 1);
                  add_edge(1, 0);

                  add_edge(1, 2);

                  add_edge(2, 3);
                  add_edge(3, 4);
                  add_edge(4, 2);

                  add_edge(4, 5);

                  auto exec = serial_executor();
                  auto r = distributed_strongly_connected_components(g, 2, *exec);
                  t.expect(r.has_value(), "SCC on multi-component graph succeeds");
                  if (!r.has_value()) {
                      return;
                  }
                  t.expect(r->size() == 6, "size is 6");
                  if (r->size() != 6) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 0, 2, 2, 2, 5};
                  t.expect(*r == expected, "labels match exact SCC smallest node IDs");
              })
        .test("topological_order_of_small_dag_has_exact_level_and_tie_breaking_order",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_topological_order;
                  WireGraph g;
                  g.adjacency.resize(5);
                  const auto add_edge = [&g](std::int64_t u, std::int64_t v) -> void {
                      g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                  };
                  add_edge(1, 0);
                  add_edge(1, 2);
                  add_edge(3, 2);
                  add_edge(3, 4);
                  add_edge(0, 4);

                  auto exec = serial_executor();
                  auto r = distributed_topological_order(g, 2, *exec);
                  t.expect(r.has_value(), "topological order on small DAG succeeds");
                  if (!r.has_value()) {
                      return;
                  }
                  t.expect(r->size() == 5, "topological order contains all 5 nodes");
                  if (r->size() != 5) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{1, 3, 0, 2, 4};
                  t.expect(*r == expected, "topological order matches exact level order with ascending tie breaking");
              })
        .test("topological_order_on_disconnected_dag_components_has_exact_order",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_topological_order;
                  WireGraph g;
                  g.adjacency.resize(5);
                  g.adjacency[0].push_back(Edge{.target = 1, .cost = 1});
                  g.adjacency[1].push_back(Edge{.target = 2, .cost = 1});
                  g.adjacency[3].push_back(Edge{.target = 4, .cost = 1});

                  auto exec = serial_executor();
                  auto r = distributed_topological_order(g, 2, *exec);
                  t.expect(r.has_value(), "topological order on disconnected DAG succeeds");
                  if (!r.has_value()) {
                      return;
                  }
                  t.expect(r->size() == 5, "topological order contains 5 nodes");
                  if (r->size() != 5) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 3, 1, 4, 2};
                  t.expect(*r == expected, "order matches exact inter-component level progression");
              })
        .test("topological_order_on_dag_validates_every_edge_direction",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_topological_order;
                  WireGraph g;
                  g.adjacency.resize(6);
                  const auto add_edge = [&g](std::int64_t u, std::int64_t v) -> void {
                      g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                  };
                  add_edge(0, 1);
                  add_edge(0, 2);
                  add_edge(1, 3);
                  add_edge(1, 4);
                  add_edge(2, 4);
                  add_edge(3, 5);
                  add_edge(4, 5);

                  auto exec = serial_executor();
                  auto r = distributed_topological_order(g, 2, *exec);
                  t.expect(r.has_value(), "topological order succeeds on complex DAG");
                  if (!r.has_value()) {
                      return;
                  }
                  t.expect(r->size() == 6, "all 6 nodes present in order");
                  if (r->size() != 6) {
                      return;
                  }

                  std::vector<std::size_t> pos(6, 0);
                  for (std::size_t i = 0; i < r->size(); ++i) {
                      pos[static_cast<std::size_t>((*r)[i])] = i;
                  }

                  for (std::size_t u = 0; u < 6; ++u) {
                      for (const Edge& e : g.adjacency[u]) {
                          const auto v = static_cast<std::size_t>(e.target);
                          t.expect(pos[u] < pos[v], "every edge has its source earlier than its target in the order");
                      }
                  }
              })
        .test("topological_order_detects_cycle_and_self_loop_as_undefined_value",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_topological_order;
                  auto exec = serial_executor();

                  WireGraph cycle_g;
                  cycle_g.adjacency.resize(3);
                  cycle_g.adjacency[0].push_back(Edge{.target = 1, .cost = 1});
                  cycle_g.adjacency[1].push_back(Edge{.target = 2, .cost = 1});
                  cycle_g.adjacency[2].push_back(Edge{.target = 0, .cost = 1});

                  auto r_cycle = distributed_topological_order(cycle_g, 2, *exec);
                  t.expect(!r_cycle.has_value() && r_cycle == std::unexpected(MathError::undefined_value),
                           "cycle causes undefined_value error");

                  WireGraph loop_g;
                  loop_g.adjacency.resize(1);
                  loop_g.adjacency[0].push_back(Edge{.target = 0, .cost = 1});

                  auto r_loop = distributed_topological_order(loop_g, 2, *exec);
                  t.expect(!r_loop.has_value() && r_loop == std::unexpected(MathError::undefined_value),
                           "self-loop causes undefined_value error");

                  WireGraph emb_g;
                  emb_g.adjacency.resize(4);
                  emb_g.adjacency[0].push_back(Edge{.target = 1, .cost = 1});
                  emb_g.adjacency[0].push_back(Edge{.target = 3, .cost = 1});
                  emb_g.adjacency[1].push_back(Edge{.target = 2, .cost = 1});
                  emb_g.adjacency[2].push_back(Edge{.target = 1, .cost = 1});

                  auto r_emb = distributed_topological_order(emb_g, 2, *exec);
                  t.expect(!r_emb.has_value() && r_emb == std::unexpected(MathError::undefined_value),
                           "embedded cycle in larger graph causes undefined_value error");
              })
        .test("triangle_counts_on_single_triangle_and_four_clique_are_exact",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_triangle_counts;
                  auto exec = serial_executor();

                  WireGraph tri_g;
                  tri_g.adjacency.resize(3);
                  const auto add_undirected = [](WireGraph& gr, std::int64_t u, std::int64_t v) -> void {
                      gr.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                      gr.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = 1});
                  };
                  add_undirected(tri_g, 0, 1);
                  add_undirected(tri_g, 1, 2);
                  add_undirected(tri_g, 2, 0);

                  auto r_tri = distributed_triangle_counts(tri_g, 2, *exec);
                  t.expect(r_tri.has_value(), "triangle counts on 3-node triangle succeeds");
                  if (r_tri.has_value()) {
                      const std::vector<std::int64_t> expected_tri{1, 1, 1};
                      t.expect(*r_tri == expected_tri, "each node in a triangle has count 1");
                  }

                  WireGraph clique_g;
                  clique_g.adjacency.resize(4);
                  for (std::int64_t i = 0; i < 4; ++i) {
                      for (std::int64_t j = i + 1; j < 4; ++j) {
                          add_undirected(clique_g, i, j);
                      }
                  }

                  auto r_clique = distributed_triangle_counts(clique_g, 2, *exec);
                  t.expect(r_clique.has_value(), "triangle counts on 4-clique succeeds");
                  if (r_clique.has_value()) {
                      const std::vector<std::int64_t> expected_clique{3, 3, 3, 3};
                      t.expect(*r_clique == expected_clique, "each node in a 4-clique has count 3");
                      std::int64_t total = 0;
                      for (const std::int64_t c : *r_clique) {
                          total += c;
                      }
                      t.expect(total / 3 == 4, "total distinct triangles equals sum / 3 = 4");
                  }
              })
        .test("triangle_counts_on_house_graph_is_exact",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_triangle_counts;
                  WireGraph g;
                  g.adjacency.resize(5);
                  const auto add_undirected = [&g](std::int64_t u, std::int64_t v) -> void {
                      g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                      g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = 1});
                  };
                  add_undirected(0, 1);
                  add_undirected(1, 2);
                  add_undirected(2, 3);
                  add_undirected(3, 0);
                  add_undirected(2, 4);
                  add_undirected(3, 4);

                  auto exec = serial_executor();
                  auto r = distributed_triangle_counts(g, 2, *exec);
                  t.expect(r.has_value(), "triangle counts on house graph succeeds");
                  if (!r.has_value()) {
                      return;
                  }
                  t.expect(r->size() == 5, "all 5 nodes have counts");
                  if (r->size() != 5) {
                      return;
                  }
                  const std::vector<std::int64_t> expected{0, 0, 1, 1, 1};
                  t.expect(*r == expected, "only the roof triangle (2, 3, 4) produces counts");
              })
        .test("k_core_for_k_zero_returns_all_nodes_and_for_large_k_returns_empty",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_k_core;
                  const WireGraph g = diamond_graph();
                  auto exec = serial_executor();
                  auto r_zero = distributed_k_core(g, 0, 2, *exec);
                  t.expect(r_zero.has_value(), "k-core with k=0 succeeds");
                  if (r_zero.has_value()) {
                      const std::vector<std::int64_t> all_nodes{0, 1, 2, 3, 4, 5};
                      t.expect(*r_zero == all_nodes, "k=0 returns all 6 nodes of the graph in ascending order");
                  }
                  auto r_large = distributed_k_core(g, 100, 2, *exec);
                  t.expect(r_large.has_value(), "k-core with large k succeeds");
                  if (r_large.has_value()) {
                      const std::vector<std::int64_t> empty_nodes{};
                      t.expect(*r_large == empty_nodes, "k=100 returns exactly an empty vector, not an error");
                  }
              })
        .test("k_core_clique_survives_and_pendant_node_peels",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_k_core;
                  const auto add_undirected = [](WireGraph& gr, std::int64_t u, std::int64_t v) -> void {
                      gr.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                      gr.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = 1});
                  };

                  auto exec = serial_executor();

                  WireGraph clique_g;
                  clique_g.adjacency.resize(4);
                  for (std::int64_t i = 0; i < 4; ++i) {
                      for (std::int64_t j = i + 1; j < 4; ++j) {
                          add_undirected(clique_g, i, j);
                      }
                  }
                  auto r_clique = distributed_k_core(clique_g, 3, 2, *exec);
                  t.expect(r_clique.has_value(), "k=3 on 4-clique succeeds");
                  if (r_clique.has_value()) {
                      const std::vector<std::int64_t> expected_clique{0, 1, 2, 3};
                      t.expect(*r_clique == expected_clique, "all 4 nodes in 4-clique survive at k=3");
                  }

                  WireGraph g;
                  g.adjacency.resize(5);
                  for (std::int64_t i = 0; i < 4; ++i) {
                      for (std::int64_t j = i + 1; j < 4; ++j) {
                          add_undirected(g, i, j);
                      }
                  }
                  add_undirected(g, 0, 4);

                  auto r_pendant = distributed_k_core(g, 3, 2, *exec);
                  t.expect(r_pendant.has_value(), "k=3 on clique with pendant succeeds");
                  if (r_pendant.has_value()) {
                      const std::vector<std::int64_t> expected_survivors{0, 1, 2, 3};
                      t.expect(*r_pendant == expected_survivors, "pendant node 4 peels and clique {0, 1, 2, 3} survives");
                  }
              })
        .test("k_core_peeling_cascades_along_a_chain",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_k_core;
                  auto exec = serial_executor();

                  WireGraph g;
                  g.adjacency.resize(6);
                  const auto add_undirected = [&g](std::int64_t u, std::int64_t v) -> void {
                      g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = 1});
                      g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = 1});
                  };
                  add_undirected(0, 1);
                  add_undirected(1, 2);
                  add_undirected(2, 0);

                  add_undirected(2, 3);
                  add_undirected(3, 4);
                  add_undirected(4, 5);

                  auto r = distributed_k_core(g, 2, 2, *exec);
                  t.expect(r.has_value(), "k-core cascading peel succeeds");
                  if (r.has_value()) {
                      const std::vector<std::int64_t> expected{0, 1, 2};
                      t.expect(*r == expected, "peeling 5 cascades through 4 and 3, preserving 2-core {0, 1, 2}");
                  }

                  WireGraph line_g;
                  line_g.adjacency.resize(5);
                  for (std::int64_t i = 0; i < 4; ++i) {
                      line_g.adjacency[static_cast<std::size_t>(i)].push_back(Edge{.target = i + 1, .cost = 1});
                      line_g.adjacency[static_cast<std::size_t>(i + 1)].push_back(Edge{.target = i, .cost = 1});
                  }
                  auto r_line = distributed_k_core(line_g, 2, 2, *exec);
                  t.expect(r_line.has_value(), "k-core on line graph succeeds");
                  if (r_line.has_value()) {
                      const std::vector<std::int64_t> empty_nodes{};
                      t.expect(*r_line == empty_nodes, "peeling cascades from both ends, leaving empty 2-core");
                  }
              })
        .test("widest_path_exact_route_differs_from_shortest_path",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_widest_path;
                  WireGraph g;
                  g.adjacency.resize(4);
                  const auto add_edge = [&g](std::int64_t u, std::int64_t v, std::int64_t w) -> void {
                      g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = w});
                  };
                  add_edge(0, 1, 1);
                  add_edge(1, 3, 1);

                  add_edge(0, 2, 10);
                  add_edge(2, 3, 10);

                  auto exec = serial_executor();
                  auto widest = distributed_widest_path(g, 0, 3, 2, *exec);
                  auto shortest = serial_path(g, 0, 3);

                  t.expect(widest.has_value(), "widest path query succeeds");
                  t.expect(shortest.has_value(), "shortest path query succeeds");
                  if (widest.has_value() && shortest.has_value()) {
                      const std::vector<std::int64_t> expected_widest{0, 2, 3};
                      const std::vector<std::int64_t> expected_shortest{0, 1, 3};
                      t.expect(widest->first == expected_widest, "widest path chooses high-capacity route {0, 2, 3}");
                      t.expect(widest->second == 10, "widest path bottleneck is 10");
                      t.expect(shortest->first == expected_shortest, "shortest path chooses minimum sum route {0, 1, 3}");
                      t.expect(shortest->second == 2, "shortest path sum is 2");
                      t.expect(widest->first != shortest->first, "widest path route is strictly different from shortest route");
                  }
              })
        .test("widest_path_width_agrees_with_minimum_edge_on_returned_path",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_widest_path;
                  const auto make_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(6);
                      const auto add_edge = [&g](std::int64_t u, std::int64_t v, std::int64_t w) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = w});
                      };
                      add_edge(0, 1, 15);
                      add_edge(1, 2, 7);
                      add_edge(2, 5, 12);

                      add_edge(0, 3, 8);
                      add_edge(3, 4, 9);
                      add_edge(4, 5, 8);
                      return g;
                  };

                  const WireGraph g = make_graph();
                  auto exec = serial_executor();
                  auto r = distributed_widest_path(g, 0, 5, 2, *exec);
                  t.expect(r.has_value(), "widest path query succeeds");
                  if (!r.has_value()) {
                      return;
                  }
                  const auto& path = r->first;
                  t.expect(path.size() >= 2, "path contains at least 2 nodes");
                  if (path.size() < 2) {
                      return;
                  }

                  std::int64_t min_edge = std::numeric_limits<std::int64_t>::max();
                  for (std::size_t i = 0; i + 1 < path.size(); ++i) {
                      const auto u = static_cast<std::size_t>(path[i]);
                      const std::int64_t target = path[i + 1];
                      std::int64_t edge_cost = -1;
                      for (const Edge& e : g.adjacency[u]) {
                          if (e.target == target) {
                              edge_cost = e.cost;
                              break;
                          }
                      }
                      t.expect(edge_cost >= 0, "path traverses genuine edge in graph");
                      min_edge = std::min(min_edge, edge_cost);
                  }
                  t.expect(r->second == min_edge, "returned width equals minimum edge cost along the returned path");
              })
        .test("widest_path_start_equals_goal_and_unreachable_node",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_widest_path;
                  const WireGraph g = diamond_graph();
                  auto exec = serial_executor();
                  auto r_same = distributed_widest_path(g, 2, 2, 2, *exec);
                  t.expect(r_same.has_value(), "widest path from node to itself succeeds");
                  if (r_same.has_value()) {
                      const std::vector<std::int64_t> expected_path{2};
                      t.expect(r_same->first == expected_path, "path from node to itself is {start}");
                      t.expect(r_same->second == std::numeric_limits<std::int64_t>::max(),
                               "width from node to itself is INT64_MAX");
                  }
                  auto r_unreachable = distributed_widest_path(g, 5, 0, 2, *exec);
                  t.expect(!r_unreachable.has_value() && r_unreachable == std::unexpected(MathError::undefined_value),
                           "unreachable goal returns undefined_value");
              })
        .test("minimum_spanning_forest_exact_edges_and_total_weight",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_minimum_spanning_forest;
                  using nimblecas::search_dist::MstEdge;
                  WireGraph g;
                  g.adjacency.resize(4);
                  const auto add_undirected = [&g](std::int64_t u, std::int64_t v, std::int64_t w) -> void {
                      g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = w});
                      g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = w});
                  };
                  add_undirected(0, 1, 1);
                  add_undirected(1, 2, 2);
                  add_undirected(2, 3, 3);
                  add_undirected(0, 2, 4);
                  add_undirected(1, 3, 5);
                  add_undirected(0, 3, 10);

                  auto exec = serial_executor();
                  auto r = distributed_minimum_spanning_forest(g, 2, *exec);
                  t.expect(r.has_value(), "MST on 4-node weighted graph succeeds");
                  if (!r.has_value()) {
                      return;
                  }
                  t.expect(r->first.size() == 3, "MST contains exactly n - 1 = 3 edges");
                  if (r->first.size() != 3) {
                      return;
                  }
                  const std::vector<MstEdge> expected_edges{
                      MstEdge{.u = 0, .v = 1, .weight = 1},
                      MstEdge{.u = 1, .v = 2, .weight = 2},
                      MstEdge{.u = 2, .v = 3, .weight = 3},
                  };
                  t.expect(r->first == expected_edges, "exact edges match hand-computed MST in (u, v) ascending order");
                  t.expect(r->second == 6, "total weight is exactly 1 + 2 + 3 = 6");
              })
        .test("minimum_spanning_forest_deterministic_tie_breaking_for_equal_weights",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_minimum_spanning_forest;
                  using nimblecas::search_dist::MstEdge;
                  WireGraph g;
                  g.adjacency.resize(4);
                  const auto add_undirected = [&g](std::int64_t u, std::int64_t v, std::int64_t w) -> void {
                      g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = w});
                      g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = w});
                  };
                  add_undirected(0, 1, 5);
                  add_undirected(1, 2, 5);
                  add_undirected(2, 3, 5);
                  add_undirected(3, 0, 5);

                  auto exec = serial_executor();
                  auto r = distributed_minimum_spanning_forest(g, 2, *exec);
                  t.expect(r.has_value(), "MST with equal weights succeeds");
                  if (!r.has_value()) {
                      return;
                  }
                  t.expect(r->first.size() == 3, "spanning tree has exactly 3 edges");
                  if (r->first.size() != 3) {
                      return;
                  }
                  const std::vector<MstEdge> expected_edges{
                      MstEdge{.u = 0, .v = 1, .weight = 5},
                      MstEdge{.u = 0, .v = 3, .weight = 5},
                      MstEdge{.u = 1, .v = 2, .weight = 5},
                  };
                  t.expect(r->first == expected_edges, "deterministic tie breaking selects exact edges according to (weight, u, v)");
                  t.expect(r->second == 15, "total weight is 15");
              })
        .test("minimum_spanning_forest_on_disconnected_graph_spans_each_component",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_minimum_spanning_forest;
                  using nimblecas::search_dist::MstEdge;
                  const auto make_test_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(6);
                      const auto add_undirected = [&g](std::int64_t u, std::int64_t v, std::int64_t w) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = w});
                          g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = w});
                      };
                      add_undirected(0, 1, 2);
                      add_undirected(0, 2, 3);
                      add_undirected(1, 2, 4);
                      add_undirected(3, 4, 7);
                      return g;
                  };

                  const WireGraph g = make_test_graph();
                  auto exec = serial_executor();
                  auto forest = distributed_minimum_spanning_forest(g, 2, *exec);
                  t.expect(forest.has_value(), "spanning forest on disconnected graph succeeds");
                  if (!forest.has_value()) {
                      return;
                  }
                  t.expect(forest->first.size() == 3, "forest has exactly n - c = 6 - 3 = 3 edges");
                  if (forest->first.size() != 3) {
                      return;
                  }
                  const std::vector<MstEdge> expected_edges{
                      MstEdge{.u = 0, .v = 1, .weight = 2},
                      MstEdge{.u = 0, .v = 2, .weight = 3},
                      MstEdge{.u = 3, .v = 4, .weight = 7},
                  };
                  t.expect(forest->first == expected_edges, "edges match exact expected spanning forest");
                  t.expect(forest->second == 12, "total weight is exactly 2 + 3 + 7 = 12");
              })
        .test("minimum_spanning_forest_cross_check_edge_count_and_weight_sum",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_connected_components;
                  using nimblecas::search_dist::distributed_minimum_spanning_forest;
                  using nimblecas::search_dist::MstEdge;
                  const auto make_test_graph = [] -> WireGraph {
                      WireGraph g;
                      g.adjacency.resize(9);
                      const auto add_undirected = [&g](std::int64_t u, std::int64_t v, std::int64_t w) -> void {
                          g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = w});
                          g.adjacency[static_cast<std::size_t>(v)].push_back(Edge{.target = u, .cost = w});
                      };
                      add_undirected(0, 1, 3);
                      add_undirected(1, 2, 4);
                      add_undirected(2, 3, 2);
                      add_undirected(3, 4, 5);
                      add_undirected(4, 0, 6);
                      add_undirected(0, 2, 8);

                      add_undirected(5, 6, 1);
                      add_undirected(6, 7, 7);
                      add_undirected(7, 8, 3);
                      add_undirected(8, 5, 2);
                      add_undirected(5, 7, 4);
                      return g;
                  };

                  const WireGraph g = make_test_graph();
                  auto exec = serial_executor();
                  auto components = distributed_connected_components(g, 2, *exec);
                  auto forest = distributed_minimum_spanning_forest(g, 2, *exec);
                  t.expect(components.has_value(), "connected components succeeds for cross-check");
                  t.expect(forest.has_value(), "spanning forest succeeds for cross-check");
                  if (!components.has_value() || !forest.has_value()) {
                      return;
                  }

                  const std::set<std::int64_t> unique_components(components->begin(), components->end());
                  const std::size_t c = unique_components.size();
                  const std::size_t n = g.adjacency.size();
                  t.expect(c == 2, "graph has exactly 2 components");
                  t.expect(forest->first.size() == n - c, "forest edge count equals n - c exactly");

                  std::int64_t sum_weights = 0;
                  for (const MstEdge& e : forest->first) {
                      sum_weights += e.weight;
                  }
                  t.expect(forest->second == sum_weights, "total weight equals sum of returned edge weights");
              })
        .test("minimum_spanning_forest_overflow_guard_returns_overflow_error",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_minimum_spanning_forest;
                  WireGraph g;
                  g.adjacency.resize(3);
                  const std::int64_t huge_weight = (std::numeric_limits<std::int64_t>::max() / 2) + 10;
                  g.adjacency[0].push_back(Edge{.target = 1, .cost = huge_weight});
                  g.adjacency[1].push_back(Edge{.target = 0, .cost = huge_weight});
                  g.adjacency[1].push_back(Edge{.target = 2, .cost = huge_weight});
                  g.adjacency[2].push_back(Edge{.target = 1, .cost = huge_weight});

                  auto exec = serial_executor();
                  auto r = distributed_minimum_spanning_forest(g, 2, *exec);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::overflow),
                           "total weight overflow returns MathError::overflow");
              })
        .test("domain_error_on_negative_k_zero_shards_and_malformed_graph",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_connected_components;
                  using nimblecas::search_dist::distributed_strongly_connected_components;
                  using nimblecas::search_dist::distributed_topological_order;
                  using nimblecas::search_dist::distributed_k_core;
                  using nimblecas::search_dist::distributed_triangle_counts;
                  using nimblecas::search_dist::distributed_widest_path;
                  using nimblecas::search_dist::distributed_minimum_spanning_forest;

                  const WireGraph g = diamond_graph();
                  auto exec = serial_executor();

                  auto r_cc_0 = distributed_connected_components(g, 0, *exec);
                  t.expect(!r_cc_0.has_value() && r_cc_0 == std::unexpected(MathError::domain_error),
                           "zero shards in connected components is domain_error");
                  auto r_scc_0 = distributed_strongly_connected_components(g, 0, *exec);
                  t.expect(!r_scc_0.has_value() && r_scc_0 == std::unexpected(MathError::domain_error),
                           "zero shards in strongly connected components is domain_error");
                  auto r_topo_0 = distributed_topological_order(g, 0, *exec);
                  t.expect(!r_topo_0.has_value() && r_topo_0 == std::unexpected(MathError::domain_error),
                           "zero shards in topological order is domain_error");
                  auto r_k_0 = distributed_k_core(g, 2, 0, *exec);
                  t.expect(!r_k_0.has_value() && r_k_0 == std::unexpected(MathError::domain_error),
                           "zero shards in k-core is domain_error");
                  auto r_tri_0 = distributed_triangle_counts(g, 0, *exec);
                  t.expect(!r_tri_0.has_value() && r_tri_0 == std::unexpected(MathError::domain_error),
                           "zero shards in triangle counts is domain_error");
                  auto r_wp_0 = distributed_widest_path(g, 0, 5, 0, *exec);
                  t.expect(!r_wp_0.has_value() && r_wp_0 == std::unexpected(MathError::domain_error),
                           "zero shards in widest path is domain_error");
                  auto r_mst_0 = distributed_minimum_spanning_forest(g, 0, *exec);
                  t.expect(!r_mst_0.has_value() && r_mst_0 == std::unexpected(MathError::domain_error),
                           "zero shards in MST is domain_error");

                  auto r_neg_k = distributed_k_core(g, -1, 2, *exec);
                  t.expect(!r_neg_k.has_value() && r_neg_k == std::unexpected(MathError::domain_error),
                           "negative k is domain_error");

                  auto r_neg_start = distributed_widest_path(g, -1, 5, 2, *exec);
                  t.expect(!r_neg_start.has_value() && r_neg_start == std::unexpected(MathError::domain_error),
                           "negative start in widest path is domain_error");
                  auto r_oor_goal = distributed_widest_path(g, 0, 99, 2, *exec);
                  t.expect(!r_oor_goal.has_value() && r_oor_goal == std::unexpected(MathError::domain_error),
                           "out of range goal in widest path is domain_error");

                  WireGraph bad_g = diamond_graph();
                  bad_g.adjacency[0][0].cost = -5;
                  auto r_bad_cc = distributed_connected_components(bad_g, 2, *exec);
                  t.expect(!r_bad_cc.has_value() && r_bad_cc == std::unexpected(MathError::domain_error),
                           "malformed graph in connected components is domain_error");
                  auto r_bad_topo = distributed_topological_order(bad_g, 2, *exec);
                  t.expect(!r_bad_topo.has_value() && r_bad_topo == std::unexpected(MathError::domain_error),
                           "malformed graph in topological order is domain_error");
                  auto r_bad_tri = distributed_triangle_counts(bad_g, 2, *exec);
                  t.expect(!r_bad_tri.has_value() && r_bad_tri == std::unexpected(MathError::domain_error),
                           "malformed graph in triangle counts is domain_error");
                  auto r_bad_mst = distributed_minimum_spanning_forest(bad_g, 2, *exec);
                  t.expect(!r_bad_mst.has_value() && r_bad_mst == std::unexpected(MathError::domain_error),
                           "malformed graph in MST is domain_error");
              })
        .test("empty_graph_produces_successful_empty_result_for_all_algorithms",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_connected_components;
                  using nimblecas::search_dist::distributed_strongly_connected_components;
                  using nimblecas::search_dist::distributed_topological_order;
                  using nimblecas::search_dist::distributed_k_core;
                  using nimblecas::search_dist::distributed_triangle_counts;
                  using nimblecas::search_dist::distributed_minimum_spanning_forest;
                  using nimblecas::search_dist::MstEdge;

                  const WireGraph empty_g;
                  auto exec = serial_executor();

                  auto r_cc = distributed_connected_components(empty_g, 2, *exec);
                  t.expect(r_cc.has_value(), "connected components on empty graph succeeds");
                  if (r_cc.has_value()) {
                      const std::vector<std::int64_t> expected{};
                      t.expect(*r_cc == expected, "empty graph gives empty component labels");
                  }

                  auto r_scc = distributed_strongly_connected_components(empty_g, 2, *exec);
                  t.expect(r_scc.has_value(), "strongly connected components on empty graph succeeds");
                  if (r_scc.has_value()) {
                      const std::vector<std::int64_t> expected{};
                      t.expect(*r_scc == expected, "empty graph gives empty SCC labels");
                  }

                  auto r_topo = distributed_topological_order(empty_g, 2, *exec);
                  t.expect(r_topo.has_value(), "topological order on empty graph succeeds");
                  if (r_topo.has_value()) {
                      const std::vector<std::int64_t> expected{};
                      t.expect(*r_topo == expected, "empty graph gives empty topological order");
                  }

                  auto r_k = distributed_k_core(empty_g, 2, 2, *exec);
                  t.expect(r_k.has_value(), "k-core on empty graph succeeds");
                  if (r_k.has_value()) {
                      const std::vector<std::int64_t> expected{};
                      t.expect(*r_k == expected, "empty graph gives empty k-core");
                  }

                  auto r_tri = distributed_triangle_counts(empty_g, 2, *exec);
                  t.expect(r_tri.has_value(), "triangle counts on empty graph succeeds");
                  if (r_tri.has_value()) {
                      const std::vector<std::int64_t> expected{};
                      t.expect(*r_tri == expected, "empty graph gives empty triangle counts");
                  }

                  auto r_mst = distributed_minimum_spanning_forest(empty_g, 2, *exec);
                  t.expect(r_mst.has_value(), "minimum spanning forest on empty graph succeeds");
                  if (r_mst.has_value()) {
                      const std::vector<MstEdge> expected_edges{};
                      t.expect(r_mst->first == expected_edges && r_mst->second == 0,
                               "empty graph gives empty spanning forest with 0 total weight");
                  }
              })
        .test("self_loops_and_parallel_edges_do_not_distort_graph_algorithms",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_k_core;
                  using nimblecas::search_dist::distributed_minimum_spanning_forest;
                  using nimblecas::search_dist::distributed_triangle_counts;
                  using nimblecas::search_dist::MstEdge;

                  WireGraph g;
                  g.adjacency.resize(2);
                  g.adjacency[0].push_back(Edge{.target = 1, .cost = 10});
                  g.adjacency[0].push_back(Edge{.target = 1, .cost = 4});
                  g.adjacency[0].push_back(Edge{.target = 0, .cost = 99});
                  g.adjacency[1].push_back(Edge{.target = 1, .cost = 50});
                  g.adjacency[1].push_back(Edge{.target = 0, .cost = 6});

                  auto exec = serial_executor();

                  auto r_tri = distributed_triangle_counts(g, 2, *exec);
                  t.expect(r_tri.has_value(), "triangle counts succeeds with self-loops and parallel edges");
                  if (r_tri.has_value()) {
                      const std::vector<std::int64_t> expected_tri{0, 0};
                      t.expect(*r_tri == expected_tri, "no triangles are counted from self-loops or parallel edges");
                  }

                  auto r_k1 = distributed_k_core(g, 1, 2, *exec);
                  t.expect(r_k1.has_value(), "k-core k=1 succeeds");
                  if (r_k1.has_value()) {
                      const std::vector<std::int64_t> expected_k1{0, 1};
                      t.expect(*r_k1 == expected_k1, "both nodes survive at k=1");
                  }
                  auto r_k2 = distributed_k_core(g, 2, 2, *exec);
                  t.expect(r_k2.has_value(), "k-core k=2 succeeds");
                  if (r_k2.has_value()) {
                      const std::vector<std::int64_t> expected_k2{};
                      t.expect(*r_k2 == expected_k2, "parallel edges and self-loops do not inflate degree to survive k=2");
                  }

                  auto r_mst = distributed_minimum_spanning_forest(g, 2, *exec);
                  t.expect(r_mst.has_value(), "MST succeeds with self-loops and parallel edges");
                  if (r_mst.has_value()) {
                      const std::vector<MstEdge> expected_edges{MstEdge{.u = 0, .v = 1, .weight = 4}};
                      t.expect(r_mst->first == expected_edges, "MST picks only the cheapest edge between 0 and 1");
                      t.expect(r_mst->second == 4, "total MST weight is 4");
                  }
              })
        .test("widest_path_multi_hop_bottleneck_evaluation",
              [](TestContext& t) -> void {
                  using nimblecas::search_dist::distributed_widest_path;
                  WireGraph g;
                  g.adjacency.resize(6);
                  const auto add_edge = [&g](std::int64_t u, std::int64_t v, std::int64_t w) -> void {
                      g.adjacency[static_cast<std::size_t>(u)].push_back(Edge{.target = v, .cost = w});
                  };
                  add_edge(0, 1, 10);
                  add_edge(1, 2, 2);
                  add_edge(2, 5, 10);

                  add_edge(0, 3, 4);
                  add_edge(3, 5, 4);

                  add_edge(0, 4, 3);
                  add_edge(4, 5, 8);

                  auto exec = serial_executor();
                  auto r = distributed_widest_path(g, 0, 5, 2, *exec);
                  t.expect(r.has_value(), "multi-hop widest path succeeds");
                  if (r.has_value()) {
                      const std::vector<std::int64_t> expected_path{0, 3, 5};
                      t.expect(r->first == expected_path, "widest path selects Route 2 with maximum bottleneck width");
                      t.expect(r->second == 4, "bottleneck width is exactly 4");
                  }
              })
        .test("every_algorithm_gives_the_same_answer_over_the_sgee_distributed_executor",
              [](TestContext& t) {
                  // THE CLAIM THIS MODULE IS BUILT ON. Everything above runs over the serial and
                  // local-parallel executors, which share this process's memory; SGEE does not.
                  // It ships an op id and bytes to a worker, which looks the op up in ITS OWN
                  // registry and runs it with no access to anything the coordinator holds.
                  //
                  // That is why `register_ops` is exported: the caller fills the registry the
                  // executor was configured with, and the coordinator's graph and the worker's
                  // lookup then agree by construction. Until this test existed, "any Executor,
                  // including a distributed one" was a design intention rather than a fact.
                  TaskRegistry reg;
                  t.expect(nimblecas::search_dist::register_ops(reg).has_value(),
                           "the module's operations register into the executor's registry");
                  FakeBrokerPort port;
                  InMemoryResultChannel results;
                  SgeeExecutorConfig cfg;
                  cfg.registry = reg;
                  cfg.num_workers = 4;
                  cfg.poll_interval_ms = 1;
                  SgeeDistributedExecutor sgee(cfg, port, results);
                  t.expect(sgee.name() == "sgee_distributed",
                           "the executor under test really is the distributed one");

                  auto ser = serial_executor();
                  const WireGraph grid = grid_graph(4, 4, 3);
                  const WireGraph dia = diamond_graph();

                  auto a_ser = distributed_sssp(grid, 0, 3, *ser);
                  auto a_sgee = distributed_sssp(grid, 0, 3, sgee);
                  t.expect(a_ser.has_value() && a_sgee.has_value(),
                           "the shortest-path rounds run over SGEE");
                  if (a_ser.has_value() && a_sgee.has_value()) {
                      t.expect(*a_ser == *a_sgee,
                               "every distance is identical to the serial executor's");
                  }

                  auto p_ser = distributed_shortest_path(grid, 0, 15, 3, *ser);
                  auto p_sgee = distributed_shortest_path(grid, 0, 15, 3, sgee);
                  t.expect(p_ser.has_value() && p_sgee.has_value(), "the path search runs");
                  if (p_ser.has_value() && p_sgee.has_value()) {
                      t.expect(p_ser->first == p_sgee->first && p_ser->second == p_sgee->second,
                               "the path and the cost are both identical");
                  }

                  auto f_ser = distributed_floyd_warshall(dia, 3, *ser);
                  auto f_sgee = distributed_floyd_warshall(dia, 3, sgee);
                  t.expect(f_ser.has_value() && f_sgee.has_value(), "all-pairs runs over SGEE");
                  if (f_ser.has_value() && f_sgee.has_value()) {
                      t.expect(*f_ser == *f_sgee, "the whole matrix is identical");
                  }
              })
        .test("the_operations_needing_their_own_task_kinds_also_run_over_sgee",
              [](TestContext& t) {
                  // The round-based algorithms all ship the SAME op. These four ship different
                  // ones -- a depth-limited probe, a Floyd row block, a triangle count and a
                  // Boruvka step -- so this checks that every registered op survives the trip,
                  // not merely the one that happens to be exercised most.
                  TaskRegistry reg;
                  if (!nimblecas::search_dist::register_ops(reg)) {
                      t.expect(false, "operations register");
                      return;
                  }
                  FakeBrokerPort port;
                  InMemoryResultChannel results;
                  SgeeExecutorConfig cfg;
                  cfg.registry = reg;
                  cfg.num_workers = 3;
                  cfg.poll_interval_ms = 1;
                  SgeeDistributedExecutor sgee(cfg, port, results);
                  auto ser = serial_executor();

                  WireGraph g;
                  g.adjacency = {
                      {Edge{.target = 1, .cost = 4}, Edge{.target = 2, .cost = 1}},
                      {Edge{.target = 2, .cost = 2}, Edge{.target = 3, .cost = 5}},
                      {Edge{.target = 3, .cost = 8}},
                      {Edge{.target = 0, .cost = 3}},
                  };
                  g.landscape = {7, 3, 9, 1};

                  auto tri_ser = distributed_triangle_counts(g, 2, *ser);
                  auto tri_sgee = distributed_triangle_counts(g, 2, sgee);
                  t.expect(tri_ser.has_value() && tri_sgee.has_value(), "triangle counting runs");
                  if (tri_ser.has_value() && tri_sgee.has_value()) {
                      t.expect(*tri_ser == *tri_sgee, "the per-node counts are identical");
                  }

                  auto mst_ser = distributed_minimum_spanning_forest(g, 2, *ser);
                  auto mst_sgee = distributed_minimum_spanning_forest(g, 2, sgee);
                  t.expect(mst_ser.has_value() && mst_sgee.has_value(),
                           "the spanning forest runs");
                  if (mst_ser.has_value() && mst_sgee.has_value()) {
                      t.expect(mst_ser->first == mst_sgee->first &&
                                   mst_ser->second == mst_sgee->second,
                               "the same edges and the same total weight");
                  }

                  const std::vector<std::int64_t> goals{3};
                  auto idd_ser = distributed_iterative_deepening(g, 0, goals, 6, 2, *ser);
                  auto idd_sgee = distributed_iterative_deepening(g, 0, goals, 6, 2, sgee);
                  t.expect(idd_ser.has_value() && idd_sgee.has_value(),
                           "iterative deepening runs over SGEE");
                  if (idd_ser.has_value() && idd_sgee.has_value()) {
                      t.expect(*idd_ser == *idd_sgee, "the same path comes back");
                  }

                  const std::vector<std::int64_t> starts{0, 2};
                  auto tabu_ser = distributed_multistart_tabu(g, starts, 1, 12, *ser);
                  auto tabu_sgee = distributed_multistart_tabu(g, starts, 1, 12, sgee);
                  t.expect(tabu_ser.has_value() && tabu_sgee.has_value(), "tabu runs over SGEE");
                  if (tabu_ser.has_value() && tabu_sgee.has_value()) {
                      t.expect(tabu_ser->first == tabu_sgee->first &&
                                   tabu_ser->second == tabu_sgee->second,
                               "the same best state and value");
                  }
              })
        .test("sgee_results_do_not_change_with_the_worker_count",
              [](TestContext& t) {
                  // A distributed run whose answer moved with the worker count would be far
                  // harder to trust than a slow one, so the count is varied deliberately.
                  const WireGraph g = grid_graph(5, 4, 2);
                  auto ser = serial_executor();
                  auto baseline = distributed_sssp(g, 0, 4, *ser);
                  t.expect(baseline.has_value(), "the serial baseline succeeds");
                  if (!baseline.has_value()) {
                      return;
                  }
                  for (const std::size_t workers : {std::size_t{1}, std::size_t{2},
                                                    std::size_t{5}, std::size_t{8}}) {
                      TaskRegistry reg;
                      if (!nimblecas::search_dist::register_ops(reg)) {
                          t.expect(false, "operations register");
                          return;
                      }
                      FakeBrokerPort port;
                      InMemoryResultChannel results;
                      SgeeExecutorConfig cfg;
                      cfg.registry = reg;
                      cfg.num_workers = workers;
                      cfg.poll_interval_ms = 1;
                      SgeeDistributedExecutor sgee(cfg, port, results);
                      auto r = distributed_sssp(g, 0, 4, sgee);
                      t.expect(r.has_value() && *r == *baseline,
                               "the answer is identical however many workers ran it");
                  }
              })
        .run();
}
