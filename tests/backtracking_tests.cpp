// Known answers for nimblecas.backtracking. Sources: OEIS A000170 (queens), A004003 (domino
// tilings of a 2n x 2n board) and A107739 (sudoku grids); D. Knuth, Dancing Links (the example of
// section 1 and the pentominoes in a 3 x 20 box, 2 tilings up to symmetry); the sudoku of the
// Wikipedia article; TSPLIB burma14 (optimum 3323); the Petersen graph is not Hamiltonian; no
// closed knight's tour exists on an odd board; and hand derivations.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.backtracking;
import nimblecas.graph;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Longs = std::vector<std::int64_t>;
using Sizes = std::vector<std::size_t>;
using Cells = std::vector<LatticeCell>;

template <class T>
auto refused(const Result<T>& r, MathError error) -> bool {
    return !r && r.error() == error;
}

// Permutations of 1 .. n as a tree of choices.
auto permutations(std::int64_t n) -> BacktrackProblem {
    return {.choices =
                [n](const PartialSolution& p) {
                    Longs left;
                    for (std::int64_t v = 1; v <= n; ++v) {
                        if (!std::ranges::contains(p, v)) {
                            left.push_back(v);
                        }
                    }
                    return left;
                },
            .accepts = [n](const PartialSolution& p) { return std::ssize(p) == n; }};
}

auto general(TestContext& t) -> void {
    const auto all = backtrack(permutations(3)).value();
    t.expect_eq(all.solutions, std::vector<Longs>{{1, 2, 3}, {1, 3, 2}, {2, 1, 3}, {2, 3, 1}, {3, 1, 2}, {3, 2, 1}},
                "permutations in order");
    t.expect(all.stop == SearchStop::exhausted && all.nodes == 16, "1 + 3 + 6 + 6 nodes");
    const auto first = backtrack(permutations(30), {.solutions = 1}).value();
    t.expect(first.count == 1 && first.stop == SearchStop::limit_reached && first.nodes == 31,
             "the first of 30!");
    const auto cut = backtrack(permutations(3), {.nodes = 15}).value();
    t.expect(cut.stop == SearchStop::budget_spent && cut.count == 5, "one node short");
    t.expect(backtrack(permutations(3), {.nodes = 16})->stop == SearchStop::exhausted, "just enough");
    const auto counted = backtrack(permutations(7), {.keep = false}).value();
    t.expect(counted.count == 5040 && counted.solutions.empty(), "counting only");
    t.expect(refused(backtrack({}), MathError::domain_error), "no problem");

    // 3 1 2 departs from the first choice once (3 for 1); 3 2 1 twice.
    auto wanted = permutations(3);
    wanted.accepts = [](const PartialSolution& p) { return p == Longs{3, 2, 1}; };
    const auto found = limited_discrepancy_search(wanted, 5).value();
    t.expect(found.solution == Longs{3, 2, 1} && found.discrepancies == 2, "two discrepancies");
    t.expect(limited_discrepancy_search(wanted, 1)->stop == SearchStop::limit_reached, "one is not enough");
    wanted.accepts = [](const PartialSolution&) { return false; };
    t.expect(limited_discrepancy_search(wanted, 5)->stop == SearchStop::exhausted, "there is none");
    t.expect(limited_discrepancy_search(wanted, 5, 9)->stop == SearchStop::budget_spent, "or unknown");
}

// Choose one number from each row, all in different columns, of least sum: 1 + 2 + 2 = 5.
auto bounds(TestContext& t) -> void {
    const std::vector<Longs> table{{4, 1, 3}, {2, 0, 5}, {3, 2, 2}};
    const auto cost = [&](const PartialSolution& p) {
        std::int64_t sum = 0;
        for (std::size_t i = 0; i < p.size(); ++i) {
            sum += table[i][static_cast<std::size_t>(p[i])];
        }
        return sum;
    };
    const BranchProblem problem{
        .choices =
            [](const PartialSolution& p) {
                Longs left;
                for (std::int64_t c = 0; c < 3; ++c) {
                    if (p.size() < 3 && !std::ranges::contains(p, c)) {
                        left.push_back(c);
                    }
                }
                return left;
            },
        .accepts = [](const PartialSolution& p) { return p.size() == 3; },
        .cost = cost,
        .bound = cost};
    for (const auto& r : {branch_and_bound_depth_first(problem), branch_and_bound_best_first(problem)}) {
        t.expect(r->solution == Longs{1, 0, 2} && r->cost == 5 && r->lower_bound == 5, "5");
    }
    const auto none = branch_and_bound_best_first(problem, {.below = 5}).value();
    t.expect(!none.solution && none.stop == SearchStop::exhausted, "nothing below 5");
    const auto early = branch_and_bound_best_first(problem, {.nodes = 4}).value();
    t.expect(!early.solution && early.stop == SearchStop::budget_spent && early.lower_bound == 1,
             "a spent budget leaves a bound");
}

// Stamps of 1, 5 and 8 for an amount: 10 = 5 + 5, where the greedy choice 8 needs three.
auto states(TestContext& t) -> void {
    const StateProblem stamps{
        .final_cost = [](const SearchState& s) -> std::optional<std::int64_t> {
            return s.front() == 0 ? std::optional<std::int64_t>{0} : std::nullopt;
        },
        .steps =
            [](const SearchState& s) {
                std::vector<StateStep> steps;
                for (const std::int64_t v : {1, 5, 8}) {
                    if (v <= s.front()) {
                        steps.push_back({.next = {s.front() - v}, .label = v, .cost = 1});
                    }
                }
                return steps;
            }};
    const auto plan = memoised_search(stamps, {10}).value();
    t.expect(plan && plan->cost == 2 && plan->labels == Longs{5, 5}, "10 = 5 + 5");
    // Compositions of 10 into 1, 5, 8: 1 + 6 + 1 + 3, by the number of fives and eights.
    t.expect_eq(memoised_path_count(stamps, {10}).value(), 11U, "11 orders");
    t.expect(refused(memoised_path_count(stamps, {10}, 10), MathError::not_converged), "11 states");
    t.expect_eq(memoised_path_count(stamps, {10}, 11).value(), 11U, "just enough");
    t.expect(refused(memoised_path_count(stamps, {1000}), MathError::overflow), "too many ways");
    StateProblem circle = stamps;
    circle.steps = [](const SearchState& s) {
        return std::vector<StateStep>{{.next = {3 - s.front()}, .label = 0, .cost = 0}};
    };
    t.expect(refused(memoised_search(circle, {1}), MathError::domain_error), "a cycle");
}

auto covers(TestContext& t) -> void {
    // Items A .. G; options CEF, ADG, BCF, AD, BG, DEG.
    const ExactCoverProblem knuth{
        .primary = 7,
        .options = {{2, 4, 5}, {0, 3, 6}, {1, 2, 5}, {0, 3}, {1, 6}, {3, 4, 6}}};
    t.expect_eq(exact_cover(knuth)->solutions, std::vector<Sizes>{{0, 3, 4}}, "Knuth's example");
    const ExactCoverProblem loose{.primary = 1, .secondary = 1, .options = {{0, 1}, {0}, {1}}};
    t.expect_eq(exact_cover(loose)->solutions, std::vector<Sizes>{{0}, {1}}, "a secondary item");
    t.expect_eq(exact_cover({})->solutions, std::vector<Sizes>{{}}, "nothing to cover");
    t.expect(refused(exact_cover({.primary = 1, .options = {{1}}}), MathError::domain_error), "no item 1");
    t.expect(refused(exact_cover({.primary = 1, .options = {{0, 0}}}), MathError::domain_error), "twice");

    const std::array<std::uint64_t, 11> queens{1, 1, 0, 0, 2, 10, 4, 40, 92, 352, 724};
    for (std::size_t n = 0; n < queens.size(); ++n) {
        t.expect_eq(n_queens(n, {.keep = false})->count, queens[n], std::format("{} queens", n));
    }
    t.expect_eq(n_queens(30, {.solutions = 1})->count, 1U, "30 queens");
}

auto grids(TestContext& t) -> void {
    const Longs puzzle{5, 3, 0, 0, 7, 0, 0, 0, 0, 6, 0, 0, 1, 9, 5, 0, 0, 0, 0, 9, 8, 0, 0, 0, 0, 6, 0,
                       8, 0, 0, 0, 6, 0, 0, 0, 3, 4, 0, 0, 8, 0, 3, 0, 0, 1, 7, 0, 0, 0, 2, 0, 0, 0, 6,
                       0, 6, 0, 0, 0, 0, 2, 8, 0, 0, 0, 0, 4, 1, 9, 0, 0, 5, 0, 0, 0, 0, 8, 0, 0, 7, 9};
    const Longs answer{5, 3, 4, 6, 7, 8, 9, 1, 2, 6, 7, 2, 1, 9, 5, 3, 4, 8, 1, 9, 8, 3, 4, 2, 5, 6, 7,
                       8, 5, 9, 7, 6, 1, 4, 2, 3, 4, 2, 6, 8, 5, 3, 7, 9, 1, 7, 1, 3, 9, 2, 4, 8, 5, 6,
                       9, 6, 1, 5, 3, 7, 2, 8, 4, 2, 8, 7, 4, 1, 9, 6, 3, 5, 3, 4, 5, 2, 8, 6, 1, 7, 9};
    const auto solved = sudoku(puzzle).value();
    t.expect(solved.solutions == std::vector<Longs>{answer} && solved.stop == SearchStop::exhausted,
             "one solution");
    Longs wrong = puzzle;
    wrong[2] = 5;
    t.expect(sudoku(wrong)->count == 0, "two fives in a row");
    t.expect_eq(sudoku(Longs(16, 0), 2, 2, {.keep = false})->count, 288U, "4 x 4 grids");
    t.expect(refused(sudoku(Longs(80, 0)), MathError::domain_error), "80 cells");
    wrong[2] = 10;
    t.expect(refused(sudoku(wrong), MathError::domain_error), "a clue of 10");
}

auto board(std::int64_t rows, std::int64_t columns) -> Cells {
    Cells cells;
    for (std::int64_t r = 0; r < rows; ++r) {
        for (std::int64_t c = 0; c < columns; ++c) {
            cells.push_back({r, c});
        }
    }
    return cells;
}

auto tilings(TestContext& t) -> void {
    const std::vector<TilingPiece> domino{{.cells = {{0, 0}, {0, 1}}, .use = PieceUse::any_number}};
    const auto count = [&](const Cells& region) {
        return polyomino_tilings(region, domino, {.keep = false})->count;
    };
    t.expect_eq(count(board(2, 2)), 2U, "2 x 2");
    t.expect_eq(count(board(4, 4)), 36U, "4 x 4");
    t.expect_eq(count(board(6, 6)), 6728U, "6 x 6");
    Cells mutilated = board(4, 4);
    std::erase_if(mutilated, [](const LatticeCell& c) {
        return c == LatticeCell{0, 0} || c == LatticeCell{3, 3};
    });
    t.expect_eq(count(mutilated), 0U, "two corners of one colour missing");

    std::vector<TilingPiece> pentominoes;
    for (const std::vector<std::string_view>& picture : std::initializer_list<std::vector<std::string_view>>{
             {".XX", "XX.", ".X."}, {"XXXXX"}, {"XXXX", "X..."}, {"XX..", ".XXX"}, {"XXX", "XX."},
             {"XXX", ".X.", ".X."}, {"X.X", "XXX"}, {"X..", "X..", "XXX"}, {"X..", "XX.", ".XX"},
             {".X.", "XXX", ".X."}, {"XXXX", ".X.."}, {"XX.", ".X.", ".XX"}}) {
        TilingPiece piece;
        std::int64_t row = 0;
        for (const std::string_view line : picture) {
            for (std::size_t c = 0; c < line.size(); ++c) {
                if (line[c] == 'X') {
                    piece.cells.push_back({row, static_cast<std::int64_t>(c)});
                }
            }
            ++row;
        }
        pentominoes.push_back(std::move(piece));
    }
    const auto box = polyomino_tilings(board(3, 20), pentominoes).value();
    t.expect(box.count == 8 && box.stop == SearchStop::exhausted, "2 tilings, 4 symmetries each");
    // The L tetromino without reflections or rotations has one placement in a 3 x 2 box.
    const TilingPiece ell{.cells = {{0, 0}, {1, 0}, {2, 0}, {2, 1}}, .rotations = false, .reflections = false};
    const Cells region{{0, 0}, {1, 0}, {2, 0}, {2, 1}};
    t.expect_eq(polyomino_tilings(region, std::array{ell})->solutions.front().front().cells, region, "itself");
    // Found by fuzzing: without rotations the piece used to be turned all the same.
    const TilingPiece bar{.cells = {{0, 0}, {0, 1}}, .use = PieceUse::any_number, .rotations = false};
    t.expect_eq(polyomino_tilings(board(1, 2), std::array{bar})->count, 1U, "a flat bar lies flat");
    t.expect_eq(polyomino_tilings(board(2, 1), std::array{bar})->count, 0U, "and does not stand");
    t.expect(refused(polyomino_tilings(region, std::array{TilingPiece{}}), MathError::domain_error), "empty");
}

auto subsets(TestContext& t) -> void {
    const auto found = subset_sum(Longs{3, 34, 4, 12, 5, 2}, 9).value();
    t.expect_eq(found.solutions, std::vector<Sizes>{{0, 2, 5}, {2, 4}}, "3 + 4 + 2 and 4 + 5");
    t.expect(subset_sum(Longs{3, 34, 4, 12, 5, 2}, 30)->count == 0, "30 is not a sum");
    t.expect_eq(subset_sum(Longs{-1, 1, 0}, 0)->count, 4U, "negative values and zero");
    constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
    t.expect(refused(subset_sum(Longs{kMax, 1}, 0), MathError::overflow), "the sums do not fit");

    // The greedy choice takes the largest set first and needs three.
    const std::vector<Sizes> sets{{0, 1, 2, 3}, {0, 1, 4}, {2, 3, 5}};
    const auto cover = minimum_set_cover(6, sets, Longs{1, 1, 1}).value();
    t.expect(cover.solution == Longs{1, 2} && cover.cost == 2, "two sets");
    t.expect(!minimum_set_cover(7, sets, Longs{1, 1, 1})->solution, "element 6 is in no set");
    t.expect(minimum_set_cover(0, {}, {})->solution == Longs{}, "nothing to cover");
}

auto knights(std::int64_t rows, std::int64_t columns) -> Graph {
    std::vector<Edge> edges;
    for (const LatticeCell& a : board(rows, columns)) {
        for (const auto& [dr, dc] : {std::pair{1, 2}, std::pair{1, -2}, std::pair{2, 1}, std::pair{2, -1}}) {
            const LatticeCell b{a.row + dr, a.column + dc};
            if (b.row < rows && b.column >= 0 && b.column < columns) {
                edges.push_back({static_cast<Vertex>(a.row * columns + a.column),
                                 static_cast<Vertex>(b.row * columns + b.column)});
            }
        }
    }
    return Graph::make(static_cast<std::size_t>(rows * columns), std::move(edges)).value();
}

auto hamiltonian(TestContext& t) -> void {
    const Graph petersen = petersen_graph().value();
    t.expect_eq(hamiltonian_path(petersen)->order.size(), 10U, "Petersen has a path");
    const auto none = hamiltonian_cycle(petersen).value();
    t.expect(none.order.empty() && none.stop == SearchStop::exhausted, "but no cycle");
    t.expect(hamiltonian_cycle(petersen, 5)->stop == SearchStop::budget_spent, "unknown after 5 nodes");
    t.expect_eq(hamiltonian_path(knights(5, 5), 0)->order.size(), 25U, "5 x 5 knight's tour");
    const auto odd = hamiltonian_path(knights(5, 5), 1).value();
    t.expect(odd.order.empty() && odd.stop == SearchStop::exhausted, "never from the minority colour");
    t.expect_eq(hamiltonian_cycle(knights(6, 6))->order.size(), 36U, "6 x 6 closed tour");
    t.expect_eq(hamiltonian_cycle(complete_graph(1).value())->order.size(), 1U, "K1");
    t.expect(hamiltonian_cycle(complete_graph(2).value())->order.empty(), "K2");
    const auto one_way = Graph::make(3, {{0, 1}, {1, 2}}, Directedness::directed).value();
    t.expect_eq(hamiltonian_path(one_way)->order, std::vector<Vertex>{0, 1, 2}, "one way");
    t.expect(hamiltonian_path(one_way, 2)->order.empty(), "not backwards");
}

auto burma14() -> std::vector<Longs> {
    constexpr std::array<std::pair<double, double>, 14> kPlaces{
        {{16.47, 96.10}, {16.47, 94.44}, {20.09, 92.54}, {22.39, 93.37}, {25.23, 97.24}, {22.00, 96.05},
         {20.47, 97.02}, {17.20, 96.29}, {16.30, 97.38}, {14.05, 98.12}, {16.53, 97.38}, {21.52, 95.59},
         {19.41, 97.13}, {20.09, 94.55}}};
    // TSPLIB's geographical distance, with its value of pi. Coordinates are degrees.minutes.
    const auto radians = [](double x) {
        const double degrees = std::trunc(x);
        return 3.141592 * (degrees + 5.0 * (x - degrees) / 3.0) / 180.0;
    };
    std::vector<Longs> cost;
    for (const auto& [x1, y1] : kPlaces) {
        cost.emplace_back();
        for (const auto& [x2, y2] : kPlaces) {
            const double q1 = std::cos(radians(y1) - radians(y2));
            const double q2 = std::cos(radians(x1) - radians(x2));
            const double q3 = std::cos(radians(x1) + radians(x2));
            cost.back().push_back(static_cast<std::int64_t>(
                6378.388 * std::acos(0.5 * ((1.0 + q1) * q2 - (1.0 - q1) * q3)) + 1.0));
        }
    }
    return cost;
}

auto salesman(TestContext& t) -> void {
    const auto burma = burma14();
    const auto program = travelling_salesman_held_karp(burma).value();
    const auto branch = travelling_salesman_branch_and_bound(burma).value();
    t.expect_eq(program.cost, 3323, "burma14 by dynamic programming");
    t.expect(branch.cost == 3323 && branch.lower_bound == 3323 && branch.stop == SearchStop::exhausted,
             "burma14 by branch and bound");
    // Going round costs 3, every other way more; the reverse direction costs 30.
    const std::vector<Longs> circle{{0, 1, 10}, {10, 0, 1}, {1, 10, 0}};
    t.expect_eq(travelling_salesman_held_karp(circle)->tour, Sizes{0, 1, 2}, "one way round");
    t.expect_eq(travelling_salesman_branch_and_bound(circle)->cost, 3, "one way round");
    t.expect_eq(travelling_salesman_held_karp(std::vector<Longs>{{7}})->cost, 0, "one city");
    t.expect(refused(travelling_salesman_held_karp(std::vector<Longs>{{0, 1}}), MathError::domain_error),
             "not square");
    // 30 cities on a circle, in a shuffled order: the best tour of points in convex position is
    // their order around it.
    constexpr std::size_t kCities = 30;
    const auto angle = [](std::size_t k) {
        return static_cast<double>(k * k % 1009) + 0.01 * static_cast<double>(k);  // degrees, irregular
    };
    std::vector<Longs> round(kCities, Longs(kCities));
    for (std::size_t i = 0; i < kCities; ++i) {
        for (std::size_t j = 0; j < kCities; ++j) {
            const double half = (angle(i) - angle(j)) * std::numbers::pi / 360.0;
            round[i][j] = std::llround(1e6 * std::abs(std::sin(half)));
        }
    }
    Sizes order(kCities);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::sort(order, {}, [&](std::size_t k) { return std::fmod(angle(k), 360.0); });
    std::int64_t perimeter = round[order.back()][order.front()];
    for (const auto [a, b] : order | std::views::adjacent<2>) {
        perimeter += round[a][b];
    }
    const auto ring = travelling_salesman_branch_and_bound(round).value();
    t.expect(ring.cost == perimeter && ring.lower_bound == perimeter, "30 cities on a circle");
    const auto stopped = travelling_salesman_branch_and_bound(round, 0).value();
    t.expect(stopped.stop == SearchStop::budget_spent || stopped.lower_bound == stopped.cost,
             "without a budget only the certificate speaks");
}

}  // namespace

auto main() -> int {
    return TestSuite("backtracking")
        .test("general", general)
        .test("bounds", bounds)
        .test("states", states)
        .test("covers", covers)
        .test("grids", grids)
        .test("tilings", tilings)
        .test("subsets", subsets)
        .test("hamiltonian", hamiltonian)
        .test("salesman", salesman)
        .run();
}
