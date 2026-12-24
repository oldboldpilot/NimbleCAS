// Fuzz tests for nimblecas.backtracking (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every search is compared with a plain enumeration written here: recursion over a random tree,
// all subsets of the options, all orders of the cities. A spent budget must never look like an
// answer, so each search is also run with budgets too small for it.

import std;
import nimblecas.core;
import nimblecas.backtracking;
import nimblecas.fuzz;
import nimblecas.graph;

using namespace nimblecas;

namespace {

using Longs = std::vector<std::int64_t>;
using Sizes = std::vector<std::size_t>;
using Table = std::vector<Longs>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto unsigned_of(std::int64_t v) -> std::uint64_t { return static_cast<std::uint64_t>(v); }

// --- Random trees of choices ----------------------------------------------------------

auto hash(std::int64_t seed, const PartialSolution& p) -> std::uint64_t {
    std::uint64_t h = unsigned_of(seed) * 0x9E3779B97F4A7C15ULL + 1;
    for (const std::int64_t v : p) {
        h = (h ^ (unsigned_of(v) + 17)) * 0xBF58476D1CE4E5B9ULL;
        h ^= h >> 29U;
    }
    return h;
}
auto choices_at(std::int64_t seed, std::int64_t depth, const PartialSolution& p) -> Longs {
    const auto count = std::ssize(p) >= depth ? 0 : static_cast<std::int64_t>(hash(seed, p) % 4);
    return Longs(std::from_range, std::views::iota(std::int64_t{0}, count));
}
auto accepted(std::int64_t seed, const PartialSolution& p) -> bool {
    return (hash(seed, p) >> 8U) % 5 == 0;
}
auto cost_of(std::int64_t seed, const PartialSolution& p) -> std::int64_t {
    return static_cast<std::int64_t>((hash(seed, p) >> 16U) % 41) - 20;
}

// The accepted partial solutions in the order of the search.
auto all_of(std::int64_t seed, std::int64_t depth, const PartialSolution& p, std::vector<Longs>& out)
    -> void {
    if (accepted(seed, p)) {
        out.push_back(p);
    }
    for (const std::int64_t c : choices_at(seed, depth, p)) {
        PartialSolution next = p;
        next.push_back(c);
        all_of(seed, depth, next, out);
    }
}
auto listed(std::int64_t seed, std::int64_t depth, const PartialSolution& p = {}) -> std::vector<Longs> {
    std::vector<Longs> out;
    all_of(seed, depth, p, out);
    return out;
}
auto tree(std::int64_t seed, std::int64_t depth, bool prune) -> BacktrackProblem {
    BacktrackProblem problem{
        .choices = [=](const PartialSolution& p) { return choices_at(seed, depth, p); },
        .accepts = [=](const PartialSolution& p) { return accepted(seed, p); }};
    if (prune) {
        problem.promising = [=](const PartialSolution& p) { return !listed(seed, depth, p).empty(); };
    }
    return problem;
}

auto enumerates(std::int64_t seed, std::int64_t depth, bool prune, std::int64_t wanted,
                std::int64_t budget) -> fuzz::Verdict {
    const auto expected = listed(seed, depth);
    const auto problem = tree(seed, depth, prune);
    const auto full = backtrack(problem);
    if (!full || full->solutions != expected || full->count != expected.size() ||
        full->stop != SearchStop::exhausted) {
        return "not all solutions";
    }
    const auto part = backtrack(problem, {.solutions = unsigned_of(wanted), .nodes = unsigned_of(budget)});
    if (!part || !std::ranges::equal(part->solutions, expected | std::views::take(part->count))) {
        return "not the first solutions";
    }
    switch (part->stop) {
        case SearchStop::exhausted: return holds(part->count == expected.size(), "claims to be complete");
        case SearchStop::limit_reached: return holds(part->count == unsigned_of(wanted), "not the limit");
        case SearchStop::budget_spent:
            return holds(part->nodes == unsigned_of(budget) && full->nodes > part->nodes, "budget left");
    }
    return "no reason to stop";
}

auto departures(const PartialSolution& p) -> std::size_t {
    return static_cast<std::size_t>(std::ranges::count_if(p, [](std::int64_t c) { return c != 0; }));
}
auto fewest_discrepancies(std::int64_t seed, std::int64_t depth, std::int64_t allowed,
                          std::int64_t budget) -> fuzz::Verdict {
    const auto solutions = listed(seed, depth);
    const auto r = limited_discrepancy_search(tree(seed, depth, false), unsigned_of(allowed),
                                              unsigned_of(budget));
    if (!r) {
        return "failed";
    }
    if (r->stop == SearchStop::budget_spent) {
        return holds(!r->solution && r->nodes == unsigned_of(budget), "budget left");
    }
    std::optional<std::size_t> least;
    for (const auto& s : solutions) {
        least = std::min(least.value_or(departures(s)), departures(s));
    }
    if (r->solution) {
        return holds(least == r->discrepancies && departures(*r->solution) == *least &&
                         std::ranges::contains(solutions, *r->solution),
                     "not a solution of fewest discrepancies");
    }
    return holds(r->stop == SearchStop::exhausted ? !least : !least || *least > unsigned_of(allowed),
                 "a solution was missed");
}

// The bound is the true least cost below the node, made looser by a random amount.
auto branching(std::int64_t seed, std::int64_t depth) -> BranchProblem {
    return {.choices = [=](const PartialSolution& p) { return choices_at(seed, depth, p); },
            .accepts = [=](const PartialSolution& p) { return accepted(seed, p); },
            .cost = [=](const PartialSolution& p) { return cost_of(seed, p); },
            .bound =
                [=](const PartialSolution& p) {
                    std::int64_t least = 100;
                    for (const auto& s : listed(seed, depth, p)) {
                        least = std::min(least, cost_of(seed, s));
                    }
                    return least - static_cast<std::int64_t>((hash(seed, p) >> 24U) % 8);
                }};
}
auto least_cost(std::int64_t seed, std::int64_t depth, std::int64_t below, std::int64_t budget)
    -> fuzz::Verdict {
    std::optional<std::int64_t> least;
    for (const auto& s : listed(seed, depth)) {
        if (cost_of(seed, s) < below) {
            least = std::min(least.value_or(cost_of(seed, s)), cost_of(seed, s));
        }
    }
    const auto problem = branching(seed, depth);
    for (const bool tight : {false, true}) {
        const BranchLimits limits{.nodes = tight ? unsigned_of(budget) : 1'000'000, .below = below};
        for (const auto& r : {branch_and_bound_depth_first(problem, limits),
                              branch_and_bound_best_first(problem, limits)}) {
            if (!r) {
                return "failed";
            }
            if (r->solution && (!accepted(seed, *r->solution) || cost_of(seed, *r->solution) != r->cost ||
                                r->cost < *least)) {
                return "not a solution of that cost";
            }
            if (r->stop == SearchStop::exhausted) {
                if (r->solution.has_value() != least.has_value() || (least && r->cost != *least) ||
                    r->lower_bound != least) {
                    return "not the least cost";
                }
            } else if (!tight || (r->lower_bound && least && *r->lower_bound > *least)) {
                return "a wrong lower bound";
            }
        }
    }
    return fuzz::pass();
}

// --- States: layers of four places, steps to later layers -------------------------------

auto layered(std::int64_t seed, std::int64_t layers) -> StateProblem {
    return {.final_cost = [=](const SearchState& s) -> std::optional<std::int64_t> {
                return accepted(seed, s) ? std::optional{cost_of(seed, s)} : std::nullopt;
            },
            .steps =
                [=](const SearchState& s) {
                    std::vector<StateStep> steps;
                    for (const std::int64_t c : choices_at(seed, 100, s)) {
                        SearchState edge = s;
                        edge.push_back(c);
                        const std::uint64_t h = hash(seed + 1, edge);
                        const std::int64_t layer = s.front() + 1 + static_cast<std::int64_t>(h % 2);
                        if (layer <= layers) {
                            steps.push_back({.next = {layer, static_cast<std::int64_t>((h >> 9U) % 4)},
                                             .label = c,
                                             .cost = static_cast<std::int64_t>((h >> 20U) % 21) - 10});
                        }
                    }
                    return steps;
                }};
}
struct Walks {
    std::optional<std::int64_t> least;
    std::uint64_t count{};
};
auto walks(const StateProblem& problem, const SearchState& s) -> Walks {
    if (const auto end = problem.final_cost(s)) {
        return {.least = *end, .count = 1};
    }
    Walks w;
    for (const StateStep& step : problem.steps(s)) {
        const Walks rest = walks(problem, step.next);
        w.count += rest.count;
        if (rest.least) {
            w.least = std::min(w.least.value_or(*rest.least + step.cost), *rest.least + step.cost);
        }
    }
    return w;
}
auto memoised(std::int64_t seed, std::int64_t layers) -> fuzz::Verdict {
    const auto problem = layered(seed, layers);
    const SearchState start{0, 0};
    const Walks expected = walks(problem, start);
    const auto plan = memoised_search(problem, start);
    const auto count = memoised_path_count(problem, start);
    if (!plan || !count || *count != expected.count || plan->has_value() != expected.least.has_value()) {
        return "not the number of walks";
    }
    if (!*plan) {
        return fuzz::pass();
    }
    if ((*plan)->cost != *expected.least) {
        return "not the least cost";
    }
    SearchState at = start;
    std::int64_t total = 0;
    for (const std::int64_t label : (*plan)->labels) {
        const auto steps = problem.steps(at);
        const auto step = std::ranges::find(steps, label, &StateStep::label);
        if (step == steps.end()) {
            return "not a step";
        }
        total += step->cost;
        at = step->next;
    }
    return holds(problem.final_cost(at) == std::optional{*expected.least - total}, "the plan costs more");
}

// --- Exact cover ---------------------------------------------------------------------------

auto covers(std::size_t primary, std::size_t items, const std::vector<Sizes>& options)
    -> std::vector<Sizes> {
    std::vector<Sizes> found;
    for (std::uint32_t mask = 0; mask < (1U << options.size()); ++mask) {
        Sizes chosen;
        Sizes times(items, 0);
        bool useful = true;
        for (std::size_t o = 0; o < options.size(); ++o) {
            if (((mask >> o) & 1U) != 0) {
                chosen.push_back(o);
                useful = useful && std::ranges::any_of(options[o], [&](std::size_t i) { return i < primary; });
                for (const std::size_t i : options[o]) {
                    ++times[i];
                }
            }
        }
        bool good = useful;
        for (std::size_t i = 0; i < items; ++i) {
            good = good && times[i] <= 1 && (i >= primary || times[i] == 1);
        }
        if (good) {
            found.push_back(chosen);
        }
    }
    std::ranges::sort(found);
    return found;
}
auto problem_of(std::int64_t primary, std::int64_t secondary, const Longs& masks) -> ExactCoverProblem {
    ExactCoverProblem problem{.primary = unsigned_of(primary), .secondary = unsigned_of(secondary), .options = {}};
    for (const std::int64_t m : masks) {
        Sizes option;
        for (std::size_t i = 0; i < unsigned_of(primary + secondary); ++i) {
            if (((m >> i) & 1) != 0) {
                option.push_back(i);
            }
        }
        problem.options.push_back(std::move(option));
    }
    return problem;
}
auto exact_covers(std::int64_t primary, std::int64_t secondary, const Longs& masks, std::int64_t budget)
    -> fuzz::Verdict {
    const auto problem = problem_of(primary, secondary, masks);
    const auto expected = covers(problem.primary, problem.primary + problem.secondary, problem.options);
    auto full = exact_cover(problem);
    if (!full || full->count != expected.size() || full->stop != SearchStop::exhausted) {
        return "not the number of covers";
    }
    std::ranges::sort(full->solutions);
    if (full->solutions != expected) {
        return "not the covers";
    }
    const auto part = exact_cover(problem, {.nodes = unsigned_of(budget)});
    const bool enough = full->nodes <= unsigned_of(budget);
    return holds(part && (part->stop == SearchStop::exhausted) == enough &&
                     (enough || part->stop == SearchStop::budget_spent),
                 "the budget is misreported");
}

auto queens(std::int64_t n) -> fuzz::Verdict {
    const auto r = n_queens(unsigned_of(n));
    std::vector<std::int64_t> column(unsigned_of(n));
    std::iota(column.begin(), column.end(), 0);
    std::uint64_t count = 0;
    do {
        bool peaceful = true;
        for (std::size_t i = 0; i < column.size(); ++i) {
            for (std::size_t j = i + 1; j < column.size(); ++j) {
                peaceful = peaceful && std::abs(column[i] - column[j]) != static_cast<std::int64_t>(j - i);
            }
        }
        if (peaceful) {
            ++count;
            if (!std::ranges::contains(r->solutions, Sizes(column.begin(), column.end()))) {
                return "a placement is missing";
            }
        }
    } while (std::ranges::next_permutation(column).found);
    return holds(r->count == count, "not the number of placements");
}

// Grids of 2 x 2 boxes, or 1 x n latin squares, filled cell by cell.
auto fill(Longs& grid, std::size_t at, std::size_t rows, std::size_t columns, std::vector<Longs>& out) -> void {
    const std::size_t n = rows * columns;
    if (at == grid.size()) {
        out.push_back(grid);
        return;
    }
    if (grid[at] != 0) {
        fill(grid, at + 1, rows, columns, out);
        return;
    }
    for (std::int64_t v = 1; v <= std::ssize(grid) / static_cast<std::int64_t>(n); ++v) {
        bool free = true;
        for (std::size_t k = 0; k < grid.size(); ++k) {
            const bool together = k / n == at / n || k % n == at % n ||
                                  (k / n / rows == at / n / rows && k % n / columns == at % n / columns);
            free = free && !(k != at && together && grid[k] == v);
        }
        if (free) {
            grid[at] = v;
            fill(grid, at + 1, rows, columns, out);
            grid[at] = 0;
        }
    }
}
auto sudokus(const Longs& clues, std::int64_t shape) -> fuzz::Verdict {
    const std::size_t rows = shape == 0 ? 2 : 1;
    const std::size_t columns = shape == 0 ? 2 : 3;
    const std::size_t n = rows * columns;
    Longs grid(clues.begin(), std::next(clues.begin(), static_cast<std::ptrdiff_t>(n * n)));
    std::ranges::for_each(grid, [&](std::int64_t& v) { v = v > static_cast<std::int64_t>(n) ? 0 : v; });
    auto found = sudoku(grid, rows, columns);
    // The filler above trusts the clues, so clashing ones are looked for here.
    std::vector<Longs> expected;
    Longs work = grid;
    fill(work, 0, rows, columns, expected);
    std::erase_if(expected, [&](const Longs& g) {
        for (std::size_t a = 0; a < g.size(); ++a) {
            for (std::size_t b = a + 1; b < g.size(); ++b) {
                const bool together = a / n == b / n || a % n == b % n ||
                                      (a / n / rows == b / n / rows && a % n / columns == b % n / columns);
                if (together && g[a] == g[b]) {
                    return true;
                }
            }
        }
        return false;
    });
    if (!found) {
        return "failed";
    }
    std::ranges::sort(found->solutions);
    std::ranges::sort(expected);
    return holds(found->solutions == expected, "not the completions");
}

// --- Tilings: fill the first empty cell in every way ------------------------------------------

using Cells = std::vector<LatticeCell>;
using Oriented = std::vector<std::set<Cells>>;

auto oriented(const std::vector<TilingPiece>& pieces) -> Oriented {
    Oriented all;
    for (const TilingPiece& p : pieces) {
        all.emplace_back();
        for (int k = 0; k < 8; ++k) {
            if ((k % 4 != 0 && !p.rotations) || (k >= 4 && !p.reflections)) {
                continue;
            }
            Cells cells = p.cells;
            for (LatticeCell& c : cells) {
                c.column = k >= 4 ? -c.column : c.column;
                for (int turn = 0; turn < k % 4; ++turn) {
                    c = {-c.column, c.row};
                }
            }
            std::ranges::sort(cells);
            const LatticeCell corner = cells.front();
            for (LatticeCell& c : cells) {
                c = {c.row - corner.row, c.column - corner.column};
            }
            all.back().insert(cells);
        }
    }
    return all;
}
auto count_tilings(std::set<LatticeCell> open, const std::vector<TilingPiece>& pieces, Longs used,
                   const Oriented& shapes) -> std::uint64_t {
    if (open.empty()) {
        for (std::size_t p = 0; p < pieces.size(); ++p) {
            if (pieces[p].use == PieceUse::exactly_once && used[p] != 1) {
                return 0;
            }
        }
        return 1;
    }
    const LatticeCell first = *open.begin();
    std::uint64_t total = 0;
    for (std::size_t p = 0; p < pieces.size(); ++p) {
        if (pieces[p].use != PieceUse::any_number && used[p] > 0) {
            continue;
        }
        for (const Cells& shape : shapes[p]) {  // its first cell must cover the first open one
            std::set<LatticeCell> rest = open;
            const bool fits = std::ranges::all_of(shape, [&](const LatticeCell& c) {
                return rest.erase({c.row + first.row, c.column + first.column}) == 1;
            });
            if (fits) {
                Longs more = used;
                ++more[p];
                total += count_tilings(std::move(rest), pieces, std::move(more), shapes);
            }
        }
    }
    return total;
}
auto cells_of(std::int64_t mask, std::int64_t width) -> Cells {
    Cells cells;
    for (std::int64_t i = 0; i < 16; ++i) {
        if (((mask >> i) & 1) != 0) {
            cells.push_back({i / width, i % width});
        }
    }
    return cells;
}
auto pieces_of(const Longs& codes) -> std::vector<TilingPiece> {
    std::vector<TilingPiece> pieces;
    for (const std::int64_t code : codes) {
        const std::int64_t mask = code % 32;
        pieces.push_back({.cells = cells_of(mask == 0 ? 1 : mask, 3),
                          .use = static_cast<PieceUse>(code / 32 % 3),
                          .rotations = code / 96 % 2 == 0,
                          .reflections = code / 192 % 2 == 0});
    }
    return pieces;
}
auto tilings(std::int64_t region, const Longs& codes) -> fuzz::Verdict {
    const Cells cells = cells_of(region, 4);
    const auto pieces = pieces_of(codes);
    const auto found = polyomino_tilings(cells, pieces, {.solutions = 3000});
    if (found && found->stop == SearchStop::limit_reached) {
        return fuzz::skip();  // single cells in several pieces: millions of tilings
    }
    const auto expected = count_tilings(std::set<LatticeCell>(cells.begin(), cells.end()), pieces,
                                        Longs(pieces.size(), 0), oriented(pieces));
    if (!found || found->count != expected) {
        return std::format("{} tilings, expected {}", found ? found->count : 0, expected);
    }
    for (const auto& tiling : found->solutions) {
        Cells covered;
        for (const PiecePlacement& p : tiling) {
            std::ranges::copy(p.cells, std::back_inserter(covered));
        }
        std::ranges::sort(covered);
        if (covered != cells) {
            return "not a tiling";
        }
    }
    return fuzz::pass();
}

// --- Subsets ------------------------------------------------------------------------------------

auto subset_sums(const Longs& values, std::int64_t target) -> fuzz::Verdict {
    std::vector<Sizes> expected;
    for (std::uint32_t mask = 0; mask < (1U << values.size()); ++mask) {
        Sizes chosen;
        std::int64_t sum = 0;
        for (std::size_t i = 0; i < values.size(); ++i) {
            if (((mask >> i) & 1U) != 0) {
                chosen.push_back(i);
                sum += values[i];
            }
        }
        if (sum == target) {
            expected.push_back(chosen);
        }
    }
    std::ranges::sort(expected);
    const auto found = subset_sum(values, target);
    return holds(found && found->solutions == expected, "not the subsets, in order");
}

auto sets_of(const Longs& masks) -> std::vector<Sizes> { return problem_of(7, 0, masks).options; }
auto set_covers(std::int64_t universe, const Longs& masks, const Longs& prices, std::int64_t budget)
    -> fuzz::Verdict {
    const std::int64_t whole = (std::int64_t{1} << universe) - 1;
    Longs inside = masks;
    std::ranges::for_each(inside, [&](std::int64_t& m) { m &= whole; });
    const Longs costs(prices.begin(), std::next(prices.begin(), std::ssize(masks)));
    std::optional<std::int64_t> least;
    for (std::uint32_t chosen = 0; chosen < (1U << masks.size()); ++chosen) {
        std::int64_t covered = 0;
        std::int64_t cost = 0;
        for (std::size_t s = 0; s < masks.size(); ++s) {
            if (((chosen >> s) & 1U) != 0) {
                covered |= inside[s];
                cost += costs[s];
            }
        }
        if (covered == whole) {
            least = std::min(least.value_or(cost), cost);
        }
    }
    const auto r = minimum_set_cover(unsigned_of(universe), sets_of(inside), costs);
    if (!r || r->stop != SearchStop::exhausted || r->solution.has_value() != least.has_value() ||
        (least && r->cost != *least)) {
        return "not the cheapest cover";
    }
    if (r->solution) {
        std::int64_t covered = 0;
        std::int64_t cost = 0;
        for (const std::int64_t s : *r->solution) {
            covered |= inside.at(static_cast<std::size_t>(s));
            cost += costs.at(static_cast<std::size_t>(s));
        }
        if (covered != whole || cost != r->cost) {
            return "not a cover of that cost";
        }
    }
    const auto part = minimum_set_cover(unsigned_of(universe), sets_of(inside), costs, unsigned_of(budget));
    return holds(part && (!least || !part->lower_bound || *part->lower_bound <= *least), "a wrong bound");
}

// --- Paths ------------------------------------------------------------------------------------------

auto graph_of(std::int64_t n, const Longs& codes, bool directed) -> Graph {
    std::vector<Edge> edges;
    for (const std::int64_t c : codes) {
        edges.push_back({unsigned_of(c % n), unsigned_of(c / n % n)});
    }
    return Graph::make(unsigned_of(n), std::move(edges), directed ? Directedness::directed : Directedness::undirected).transform([&](const auto& value) -> Graph { return value; }).value_or(Graph{});
}
auto edge_between(const Graph& g, Vertex a, Vertex b) -> bool {
    return std::ranges::any_of(g.edges(), [&](const Edge& e) {
        return (e.from == a && e.to == b) || (!g.is_directed() && e.from == b && e.to == a);
    });
}
auto hamiltonian(std::int64_t n, const Longs& codes, bool directed, std::int64_t from, std::int64_t to,
                 std::int64_t budget) -> fuzz::Verdict {
    const Graph g = graph_of(n, codes, directed);
    const auto end = [&](std::int64_t v) { return v < n ? std::optional{unsigned_of(v)} : std::nullopt; };
    bool path = false;
    bool cycle = n == 1;
    std::vector<Vertex> order(unsigned_of(n));
    std::iota(order.begin(), order.end(), Vertex{0});
    do {
        const bool walk = std::ranges::all_of(order | std::views::adjacent<2>, [&](const auto& step) {
            return edge_between(g, std::get<0>(step), std::get<1>(step));
        });
        path = path || (walk && end(from).value_or(order.front()) == order.front() &&
                        end(to).value_or(order.back()) == order.back());
        const auto parallel = std::ranges::count_if(g.edges(), [](const Edge& e) { return e.from != e.to; });
        cycle = cycle || (n > 1 && walk && edge_between(g, order.back(), order.front()) &&
                          (n > 2 || directed || parallel > 1));
    } while (std::ranges::next_permutation(order).found);

    const auto valid = [&](const HamiltonianResult& r, bool closed) {
        auto sorted = r.order;
        std::ranges::sort(sorted);
        return std::ranges::equal(sorted, std::views::iota(std::size_t{0}, g.vertex_count())) &&
               std::ranges::all_of(r.order | std::views::adjacent<2>, [&](const auto& step) {
                   return edge_between(g, std::get<0>(step), std::get<1>(step));
               }) &&
               (!closed || n == 1 || edge_between(g, r.order.back(), r.order.front()));
    };
    const auto p = hamiltonian_path(g, end(from), end(to));
    const auto c = hamiltonian_cycle(g);
    if (!p || p->order.empty() == path || (path && !valid(*p, false)) || p->stop != SearchStop::exhausted) {
        return path ? "a path was missed" : "a path that is not one";
    }
    if (!c || c->order.empty() == cycle || (cycle && !valid(*c, true))) {
        return cycle ? "a cycle was missed" : "a cycle that is not one";
    }
    const auto part = hamiltonian_path(g, end(from), end(to), unsigned_of(budget));
    return holds(part && (!part->order.empty() || !path || part->stop == SearchStop::budget_spent),
                 "a spent budget called an absence");
}

auto prices(std::int64_t n, const Longs& flat, bool symmetric) -> Table {
    Table table(unsigned_of(n));
    auto next = flat.begin();
    for (std::size_t i = 0; i < table.size(); ++i) {
        for (std::size_t j = 0; j < table.size(); ++j) {
            table[i].push_back(symmetric && j < i ? table[j][i] : *next++);
        }
    }
    return table;
}
// The certificate, checked with Kruskal's algorithm.
auto certified(const Table& cost, const TourCertificate& c) -> bool {
    const std::size_t n = cost.size();
    std::vector<std::tuple<std::int64_t, std::size_t, std::size_t>> lengths;
    Longs at_zero;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const std::int64_t length = TourCertificate::scale * std::min(cost[i][j], cost[j][i]) +
                                        c.potential.at(i) + c.potential.at(j);
            if (i == 0) {
                at_zero.push_back(length);
            } else {
                lengths.emplace_back(length, i, j);
            }
        }
    }
    std::ranges::sort(lengths);
    std::ranges::sort(at_zero);
    std::int64_t weight = at_zero.at(0) + at_zero.at(1);
    Sizes group(n);
    std::iota(group.begin(), group.end(), std::size_t{0});
    for (const auto& [length, i, j] : lengths) {
        const std::size_t a = group[i];
        const std::size_t b = group[j];
        if (a != b) {
            weight += length;
            std::ranges::replace(group, a, b);
        }
    }
    for (const std::int64_t p : c.potential) {
        weight -= 2 * p;
    }
    return (c.bound - 1) * TourCertificate::scale < weight && weight <= c.bound * TourCertificate::scale;
}
auto price(const Table& cost, const Sizes& tour) -> std::int64_t {
    std::int64_t total = 0;
    for (std::size_t i = 0; i < tour.size() && tour.size() > 1; ++i) {
        const std::size_t next = i + 1 == tour.size() ? 0 : i + 1;
        total += cost[tour[i]][tour[next]];
    }
    return total;
}
auto tour_checks(const Table& cost, const TourResult& r) -> bool {
    Sizes sorted = r.tour;
    std::ranges::sort(sorted);
    return r.tour.front() == 0 && std::ranges::equal(sorted, std::views::iota(std::size_t{0}, cost.size())) &&
           price(cost, r.tour) == r.cost;
}
auto salesman(std::int64_t n, const Longs& flat, bool symmetric, std::int64_t budget) -> fuzz::Verdict {
    const Table cost = prices(n, flat, symmetric);
    const auto program = travelling_salesman_held_karp(cost);
    const auto branch = travelling_salesman_branch_and_bound(cost);
    const auto part = travelling_salesman_branch_and_bound(cost, unsigned_of(budget));
    if (!program || !branch || !part || !tour_checks(cost, *program) || !tour_checks(cost, *branch) ||
        !tour_checks(cost, *part)) {
        return "not a tour of that cost";
    }
    if (n <= 7) {
        Sizes order(unsigned_of(n));
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::int64_t least = price(cost, order);
        while (std::ranges::next_permutation(order).found && order.front() == 0) {
            least = std::min(least, price(cost, order));
        }
        if (program->cost != least) {
            return "dynamic programming misses the best tour";
        }
    }
    if (branch->cost != program->cost || branch->lower_bound != branch->cost) {
        return std::format("branch and bound {}, dynamic programming {}", branch->cost, program->cost);
    }
    if (part->lower_bound > program->cost ||
        (part->stop == SearchStop::exhausted) != (part->lower_bound == part->cost)) {
        if (part->lower_bound > program->cost || part->stop == SearchStop::exhausted) {
            return "a wrong bound";
        }
    }
    return holds(n < 3 || (branch->certificate && certified(cost, *branch->certificate) &&
                           branch->certificate->bound <= program->cost),
                 "the certificate does not hold");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::vectors_of;
    const auto seeds = integers(0, 1'000'000);
    const auto flags = fuzz::one_of(std::vector<bool>{false, true});
    const auto depths = integers(0, 5);
    const auto wild = fuzz::Arbitrary<std::int64_t>::make();
    const auto masks = vectors_of(integers(0, 127), 0, 9);
    const auto edges = vectors_of(integers(0, 1000), 0, 16);
    const auto small_limits = SearchLimits{.solutions = 50, .nodes = 2000};
    return fuzz::Suite("backtracking_fuzz", 400)
        .function("backtrack",
                  [](std::int64_t s, std::int64_t d, std::int64_t b) {
                      return backtrack(tree(s, d, false), {.nodes = unsigned_of(b)});
                  },
                  seeds, depths, integers(0, 60))
        .function("limited_discrepancy_search",
                  [](std::int64_t s, std::int64_t d, std::int64_t b) {
                      return limited_discrepancy_search(tree(s, d, false), 3, unsigned_of(b));
                  },
                  seeds, depths, integers(0, 60))
        .function("branch_and_bound_depth_first",
                  [](std::int64_t s, std::int64_t d) { return branch_and_bound_depth_first(branching(s, d)); },
                  seeds, depths)
        .function("branch_and_bound_best_first",
                  [](std::int64_t s, std::int64_t d) { return branch_and_bound_best_first(branching(s, d)); },
                  seeds, depths)
        .function("memoised_search",
                  [](std::int64_t s, std::int64_t b) {
                      return memoised_search(layered(s, 6), {0, 0}, unsigned_of(b))
                          .transform([](const auto& plan) { return plan ? plan->cost : 0; });
                  },
                  seeds, integers(0, 40))
        .function("memoised_path_count",
                  [](std::int64_t s, std::int64_t b) {
                      return memoised_path_count(layered(s, 6), {0, 0}, unsigned_of(b));
                  },
                  seeds, integers(0, 40))
        .function("exact_cover",
                  [=](std::int64_t p, std::int64_t s, const std::vector<Sizes>& options) {
                      return exact_cover({unsigned_of(p), unsigned_of(s), options}, small_limits);
                  },
                  integers(0, 4), integers(0, 4),
                  vectors_of(fuzz::mapped(vectors_of(integers(0, 9), 0, 4),
                                          [](const Longs& v) { return Sizes(v.begin(), v.end()); }),
                             0, 8))
        .function("n_queens", [=](std::int64_t n) { return n_queens(unsigned_of(n), small_limits); },
                  fuzz::mixed(integers(0, 20), integers(1001, 1'000'000), 0.1))
        .function("sudoku",
                  [=](const Longs& cells, std::int64_t r, std::int64_t c) {
                      return sudoku(cells, unsigned_of(r), unsigned_of(c), small_limits);
                  },
                  vectors_of(fuzz::mixed(integers(0, 0), integers(-1, 5), 0.1), 15, 16),
                  fuzz::mixed(integers(2, 2), integers(0, 40), 0.3),
                  fuzz::mixed(integers(2, 2), integers(0, 40), 0.3))
        .function("polyomino_tilings",
                  [=](const Longs& rows, const Longs& codes) {
                      Cells region;
                      for (const std::int64_t r : rows) {
                          region.push_back({r, 0});
                      }
                      return polyomino_tilings(region, pieces_of(codes), small_limits);
                  },
                  vectors_of(wild, 0, 5), vectors_of(integers(0, 383), 0, 4))
        .function("subset_sum",
                  [=](const Longs& v, std::int64_t target) { return subset_sum(v, target, small_limits); },
                  vectors_of(wild, 0, 12), wild)
        .function("minimum_set_cover",
                  [](std::int64_t universe, const Longs& m, const Longs& costs) {
                      return minimum_set_cover(unsigned_of(universe), sets_of(m), costs, 2000);
                  },
                  integers(0, 8), vectors_of(integers(0, 127), 2, 4), vectors_of(wild, 2, 4))
        .function("hamiltonian_path",
                  [](std::int64_t n, const Longs& e, bool d, std::int64_t from) {
                      return hamiltonian_path(graph_of(n, e, d), unsigned_of(from), std::nullopt, 500);
                  },
                  integers(1, 12), edges, flags, integers(0, 12))
        .function("hamiltonian_cycle",
                  [](std::int64_t n, const Longs& e, bool d) { return hamiltonian_cycle(graph_of(n, e, d), 500); },
                  integers(1, 12), edges, flags)
        .function("travelling_salesman_held_karp",
                  [](std::int64_t n, const Longs& flat) {
                      return travelling_salesman_held_karp(prices(n, flat, false));
                  },
                  integers(0, 7), vectors_of(wild, 49, 49))
        .function("travelling_salesman_branch_and_bound",
                  [](std::int64_t n, const Longs& flat) {
                      return travelling_salesman_branch_and_bound(prices(n, flat, false), 500);
                  },
                  integers(0, 7), vectors_of(fuzz::mixed(wild, integers(-(std::int64_t{1} << 41), std::int64_t{1} << 41), 0.1), 49, 49))
        .law("enumerates", enumerates, seeds, depths, flags, integers(0, 9), integers(0, 80))
        .law("fewest_discrepancies", fewest_discrepancies, seeds, depths, integers(0, 4), integers(0, 200))
        .law("least_cost", least_cost, seeds, integers(0, 4), integers(-20, 25), integers(0, 40))
        .law("memoised", memoised, seeds, integers(0, 8))
        .law("exact_covers", exact_covers, integers(0, 5), integers(0, 2), masks, integers(0, 20))
        .law("queens", queens, integers(0, 6))
        .law("sudokus", sudokus,
             vectors_of(fuzz::mixed(integers(0, 0), integers(1, 4), 0.25), 16, 16), integers(0, 1))
        .law("tilings", tilings, integers(0, 65535), vectors_of(integers(0, 383), 1, 4))
        .law("subset_sums", subset_sums, vectors_of(integers(-6, 9), 0, 10), integers(-10, 20))
        .law("set_covers", set_covers, integers(0, 7), masks, vectors_of(integers(0, 9), 9, 9), integers(0, 30))
        .law("hamiltonian", hamiltonian, integers(1, 6), edges, flags, integers(0, 12), integers(0, 12),
             integers(0, 20))
        .law("salesman", salesman, integers(1, 9), vectors_of(integers(-5, 30), 81, 81), flags, integers(0, 60))
        .law("salesman_flat", salesman, integers(3, 8), vectors_of(integers(1, 2), 64, 64), flags,
             integers(0, 60))
        .run();
}
