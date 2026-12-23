// Tests for nimblecas.maxsat with optima that are known by hand or by a counting argument.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.maxsat;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr std::uint64_t kBudget = 1'000'000;

// Every complete solver proves this optimum with a model that costs it.
auto expect_optimum(TestContext& t, const MaxSatInstance& instance, std::int64_t cost,
                    std::string_view what) -> void {
    for (const auto& result :
         {maxsat_core_guided(instance, kBudget), maxsat_linear_search(instance, kBudget),
          maxsat_branch_and_bound(instance, kBudget)}) {
        t.expect(result && result->verdict == MaxSatVerdict::optimal && result->cost == cost &&
                     result->lower_bound == cost && maxsat_cost(instance, result->model) == cost,
                 what);
    }
}
auto expect_infeasible(TestContext& t, const MaxSatInstance& instance, std::string_view what) -> void {
    for (const auto& result :
         {maxsat_core_guided(instance, kBudget), maxsat_linear_search(instance, kBudget),
          maxsat_branch_and_bound(instance, kBudget)}) {
        t.expect(result && result->verdict == MaxSatVerdict::infeasible && result->model.empty(), what);
    }
}

// Pigeons in holes: one variable for each pair. Each pigeon softly wants a hole, and no hole
// takes two, so `pigeons - holes` of them must go without.
auto pigeonhole(std::int64_t pigeons, std::int64_t holes) -> MaxSatInstance {
    const auto in = [holes](std::int64_t p, std::int64_t h) { return p * holes + h + 1; };
    MaxSatInstance out{static_cast<std::size_t>(pigeons * holes), {}, {}};
    for (std::int64_t p = 0; p < pigeons; ++p) {
        std::vector<std::int64_t> some;
        for (std::int64_t h = 0; h < holes; ++h) {
            some.push_back(in(p, h));
            for (std::int64_t q = 0; q < p; ++q) {
                out.hard.push_back({-in(p, h), -in(q, h)});
            }
        }
        out.soft.push_back({some, 1});
    }
    return out;
}

// Minimum vertex cover: an edge needs an end, and each vertex taken costs its weight.
auto vertex_cover(std::size_t n, const std::vector<std::pair<std::int64_t, std::int64_t>>& edges,
                  const std::vector<std::int64_t>& weights) -> MaxSatInstance {
    MaxSatInstance out{n, {}, {}};
    for (const auto& [a, b] : edges) {
        out.hard.push_back({a, b});
    }
    for (const auto [v, w] : std::views::zip(std::views::iota(std::int64_t{1}), weights)) {
        out.soft.push_back({{-v}, w});
    }
    return out;
}

auto textbook(TestContext& t) -> void {
    expect_optimum(t, {2, {}, {{{1}, 1}, {{-1}, 1}, {{2}, 1}}}, 1, "x and not x: one is lost");
    expect_optimum(t, {2, {}, {{{1, 2}, 1}, {{1, -2}, 1}, {{-1, 2}, 1}, {{-1, -2}, 1}}}, 1,
                   "all four clauses on two variables: every assignment violates exactly one");
    expect_optimum(t, {1, {}, {{{1}, 7}, {{-1}, 3}}}, 3, "the lighter side of a contradiction");
    expect_optimum(t, {1, {{-1}}, {{{1}, 7}, {{-1}, 3}}}, 7, "unless a hard clause forbids it");
    expect_optimum(t, {3, {{1, 2}, {-1, 3}}, {}}, 0, "no soft clauses");
    expect_optimum(t, {1, {}, {{{}, 5}, {{1, -1}, 9}, {{1, 1}, 2}}}, 5,
                   "an empty soft clause is always lost, a tautology never");
}
auto counting(TestContext& t) -> void {
    expect_optimum(t, pigeonhole(4, 3), 1, "4 pigeons, 3 holes");
    expect_optimum(t, pigeonhole(5, 2), 3, "5 pigeons, 2 holes");
    expect_optimum(t, pigeonhole(3, 3), 0, "3 pigeons, 3 holes");
}
auto covers(TestContext& t) -> void {
    // The Petersen graph has independence number 4, so its smallest cover has 6 vertices.
    const std::vector<std::pair<std::int64_t, std::int64_t>> petersen{
        {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 1}, {1, 6}, {2, 7}, {3, 8},
        {4, 9}, {5, 10}, {6, 8}, {8, 10}, {10, 7}, {7, 9}, {9, 6}};
    expect_optimum(t, vertex_cover(10, petersen, std::vector<std::int64_t>(10, 1)), 6,
                   "vertex cover of the Petersen graph");
    expect_optimum(t, vertex_cover(4, {{1, 2}, {1, 3}, {1, 4}}, {10, 2, 3, 4}), 9,
                   "a star whose centre costs more than its leaves");
}
auto infeasible_instances(TestContext& t) -> void {
    expect_infeasible(t, {1, {{1}, {-1}}, {{{1}, 1}}}, "contradictory hard clauses");
    expect_infeasible(t, {1, {{}}, {{{1}, 1}}}, "an empty hard clause");
    const auto local = maxsat_local_search({1, {{1}, {-1}}, {}}, 1000, 1);
    t.expect(local && local->verdict == MaxSatVerdict::unknown, "local search does not claim it");
}
auto large_weights(TestContext& t) -> void {
    constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
    expect_optimum(t, {1, {}, {{{1}, kMax - 1}, {{-1}, 1}}}, 1, "weights that sum to the maximum");
    expect_optimum(t, {2, {{-1, -2}}, {{{1}, kMax / 2}, {{2}, kMax / 2}}}, kMax / 2, "two halves");
    const MaxSatInstance over{1, {}, {{{1}, kMax}, {{-1}, 1}}};
    for (const auto& result : {maxsat_core_guided(over, 1), maxsat_linear_search(over, 1),
                               maxsat_branch_and_bound(over, 1), maxsat_local_search(over, 1, 1)}) {
        t.expect(!result && result == std::unexpected(MathError::overflow), "one more is refused");
    }
}
auto refusals(TestContext& t) -> void {
    for (const MaxSatInstance& bad :
         {MaxSatInstance{0, {}, {}}, MaxSatInstance{1, {{0}}, {}}, MaxSatInstance{1, {{2}}, {}},
          MaxSatInstance{1, {}, {{{-2}, 1}}}, MaxSatInstance{1, {}, {{{1}, 0}}},
          MaxSatInstance{1, {{std::numeric_limits<std::int64_t>::min()}}, {}}}) {
        const auto result = maxsat_core_guided(bad, 1);
        t.expect(!result && result == std::unexpected(MathError::domain_error), "malformed instance");
    }
    const MaxSatInstance good{2, {{1}}, {{{2}, 4}}};
    t.expect(maxsat_cost(good, {true, false}) == 4, "cost of a model");
    t.expect(!maxsat_cost(good, {false, true}) && !maxsat_cost(good, {true}),
             "a model that breaks a hard clause or has the wrong size");
}
auto budgets(TestContext& t) -> void {
    const auto instance = pigeonhole(6, 5);
    for (const auto& result :
         {maxsat_core_guided(instance, 1), maxsat_linear_search(instance, 1),
          maxsat_branch_and_bound(instance, 40)}) {
        t.expect(result && result->verdict != MaxSatVerdict::optimal &&
                     result->verdict != MaxSatVerdict::infeasible && result->lower_bound <= 1,
                 "a spent budget is reported");
        t.expect(result && (result->verdict == MaxSatVerdict::unknown || result->cost >= 1),
                 "and the bounds enclose the optimum");
    }
}
auto local_search(TestContext& t) -> void {
    const auto found = maxsat_local_search(pigeonhole(5, 4), 20'000, 7);
    t.expect(found && found->verdict == MaxSatVerdict::feasible && found->cost == 1 &&
                 found->lower_bound == 0,
             "finds the optimum and does not claim to have proved it");
    const auto exact = maxsat_local_search(pigeonhole(3, 3), 20'000, 7);
    t.expect(exact && exact->verdict == MaxSatVerdict::optimal && exact->cost == 0,
             "cost 0 needs no proof");
}
auto wcnf(TestContext& t) -> void {
    const auto old_format = parse_wcnf("c comment\np wcnf 3 3 10\n10 1 -2 0\n4 3 0\n 6 -1 0\r\n");
    t.expect(old_format && old_format->num_vars == 3 && old_format->hard.size() == 1 &&
                 old_format->soft.size() == 2 && old_format->soft.back().weight == 6,
             "the older format");
    const auto new_format = parse_wcnf("c x\nh 1 -2 0\n4 3 0\n6 -1 0\n");
    t.expect(new_format && new_format->num_vars == 3 && new_format->hard == old_format->hard,
             "the current format");
    t.expect(to_wcnf(*new_format) == "p wcnf 3 3 11\n11 1 -2 0\n4 3 0\n6 -1 0\n", "written");
    for (const std::string_view bad :
         {"", "h 1", "h 1 0 2 0", "x 1 0", "0 1 0", "-3 1 0", "3 1a 0", "p wcnf 1 2 5\n1 1 0",
          "p wcnf 1 1 5\n1 2 0", "p cnf 1 1\n1 0", "1 1 0\np wcnf 1 1 5", "p wcnf 1 1 5\nh 1 0",
          "99999999999999999999 1 0"}) {
        const auto parsed = parse_wcnf(bad);
        t.expect(!parsed && parsed == std::unexpected(MathError::syntax_error), bad);
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.maxsat")
        .test("textbook", textbook)
        .test("counting", counting)
        .test("covers", covers)
        .test("infeasible_instances", infeasible_instances)
        .test("large_weights", large_weights)
        .test("refusals", refusals)
        .test("budgets", budgets)
        .test("local_search", local_search)
        .test("wcnf", wcnf)
        .run();
}
