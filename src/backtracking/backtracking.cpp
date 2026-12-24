// NimbleCAS backtracking: the general searches, and those problems that use them as they are.
// @author Olumuyiwa Oluwasanmi

module nimblecas.backtracking;

import std;
import nimblecas.core;
import nimblecas.railway;

namespace nimblecas {
namespace {

constexpr auto kMost = std::numeric_limits<std::int64_t>::max();
constexpr auto kLeast = std::numeric_limits<std::int64_t>::min();

auto sum_of(std::int64_t a, std::int64_t b) -> Result<std::int64_t> {
    return (b > 0 && a > kMost - b) || (b < 0 && a < kLeast - b)
               ? make_error<std::int64_t>(MathError::overflow)
               : Result<std::int64_t>{a + b};
}

// The choices at one node of the tree, and how many of them were taken.
struct Fork {
    std::vector<std::int64_t> choices;
    std::size_t taken{};
    std::size_t discrepancies{};  // of the path that leads here
};

// Walks the tree of `problem` depth first. `visit(partial, discrepancies)` answers whether to go
// on; branches with more than `allowed` discrepancies are cut and reported in `cut`.
struct Walk {
    bool cut{};
    std::uint64_t nodes{};
    SearchStop stop{SearchStop::exhausted};
};

template <class Visit>
auto walk(const BacktrackProblem& problem, std::uint64_t budget, std::uint64_t nodes,
          std::size_t allowed, Visit visit) -> Walk {
    Walk w{.nodes = nodes};
    PartialSolution partial;
    std::vector<Fork> forks;
    // Counts the node, reports it, and opens it unless it is pruned. false: the walk is over.
    const auto enter = [&](std::size_t discrepancies) {
        if (w.nodes >= budget) {
            w.stop = SearchStop::budget_spent;
            return false;
        }
        ++w.nodes;
        Fork fork{.choices = {}, .taken = 0, .discrepancies = discrepancies};
        if (!problem.promising || problem.promising(partial)) {
            if (problem.accepts(partial) && !visit(partial, discrepancies)) {
                w.stop = SearchStop::limit_reached;
                return false;
            }
            fork.choices = problem.choices(partial);
        }
        forks.push_back(std::move(fork));
        return true;
    };
    if (!enter(0)) {
        return w;
    }
    while (!forks.empty()) {
        Fork& fork = forks.back();
        const std::size_t next = fork.discrepancies + (fork.taken > 0 ? 1 : 0);
        const bool too_many = fork.taken < fork.choices.size() && next > allowed;
        w.cut = w.cut || too_many;
        if (fork.taken == fork.choices.size() || too_many) {
            forks.pop_back();
            if (!partial.empty()) {
                partial.pop_back();
            }
            continue;
        }
        partial.push_back(fork.choices[fork.taken]);
        ++fork.taken;
        if (!enter(next)) {
            return w;
        }
    }
    return w;
}

// --- Branch and bound ----------------------------------------------------------------

struct Branch {
    PartialSolution partial;
    std::int64_t bound{};
};

// What the two orders of search share: the best solution so far and what it rules out.
class Incumbent {
public:
    Incumbent(const BranchProblem& problem, const BranchLimits& limits)
        : problem_(problem), budget_(limits.nodes), below_(limits.below) {}

    [[nodiscard]] auto useful(std::int64_t bound) const -> bool { return !below_ || bound < *below_; }

    // The bound of the root.
    [[nodiscard]] auto root() -> std::optional<Branch> {
        return spend() ? std::optional{Branch{{}, problem_.bound({})}} : std::nullopt;
    }

    // Takes the node as a solution if it is a better one, and returns its useful children, least
    // bound first; nullopt when the budget is spent.
    [[nodiscard]] auto expand(const Branch& node) -> std::optional<std::vector<Branch>> {
        if (problem_.accepts(node.partial)) {
            if (const std::int64_t cost = problem_.cost(node.partial); useful(cost)) {
                best_ = node.partial;
                below_ = cost;
            }
        }
        std::vector<Branch> children;
        for (const std::int64_t choice : problem_.choices(node.partial)) {
            if (!spend()) {
                return std::nullopt;
            }
            Branch child{.partial = node.partial, .bound = 0};
            child.partial.push_back(choice);
            // A child cannot be better than its parent, whatever its own bound says.
            child.bound = std::max(problem_.bound(child.partial), node.bound);
            if (useful(child.bound)) {
                children.push_back(std::move(child));
            }
        }
        std::ranges::stable_sort(children, {}, &Branch::bound);
        return children;
    }

    // `open`: the least bound among the nodes left, if any.
    [[nodiscard]] auto finish(SearchStop stop, std::optional<std::int64_t> open) const -> Optimum {
        Optimum result{.solution = best_, .stop = stop, .nodes = nodes_};
        if (best_) {
            result.cost = *below_;
            result.lower_bound = *below_;
        }
        if (stop == SearchStop::budget_spent && open) {
            result.lower_bound = std::min(*open, below_.value_or(*open));
        }
        return result;
    }

private:
    auto spend() -> bool {
        if (nodes_ >= budget_) {
            return false;
        }
        ++nodes_;
        return true;
    }

    const BranchProblem& problem_;
    std::uint64_t budget_;
    std::uint64_t nodes_{};
    std::optional<std::int64_t> below_;
    std::optional<PartialSolution> best_;
};

auto complete(const BranchProblem& p) -> bool {
    return p.choices && p.accepts && p.cost && p.bound;
}

// Least bound first; among equals the longer partial solution, then the older node.
struct Waiting {
    Branch branch;
    std::uint64_t born{};
};
struct WaitsLonger {
    auto operator()(const Waiting& a, const Waiting& b) const -> bool {
        return std::tuple{a.branch.bound, b.branch.partial.size(), a.born} >
               std::tuple{b.branch.bound, a.branch.partial.size(), b.born};
    }
};

// --- States ---------------------------------------------------------------------------

struct StateHash {
    auto operator()(const SearchState& state) const noexcept -> std::size_t {
        std::uint64_t h = state.size();
        for (const std::int64_t word : state) {
            h = (h ^ static_cast<std::uint64_t>(word)) * 0x9E3779B97F4A7C15ULL;
            h ^= h >> 32U;
        }
        return static_cast<std::size_t>(h);
    }
};
template <class Value>
using StateTable = std::unordered_map<SearchState, std::optional<Value>, StateHash>;

// Evaluates every state reachable from `start` after its successors. `last` gives the value of
// a final state, and `join(value, step, value of step.next)` adds a step to a value that starts
// as Value{}.
template <class Value, class Last, class Join>
auto evaluate(const StateProblem& problem, const SearchState& start, std::size_t budget, Last last,
              Join join) -> Result<StateTable<Value>> {
    struct Frame {
        SearchState state;
        std::vector<StateStep> steps;
        std::size_t next{};
        Value value{};
    };
    if (!problem.final_cost || !problem.steps) {
        return std::unexpected(MathError::domain_error);
    }
    StateTable<Value> table;  // nullopt: on the stack, so meeting it again closes a cycle
    std::vector<Frame> stack;
    const auto open = [&](const SearchState& state) -> Result<void> {
        if (table.size() >= budget) {
            return std::unexpected(MathError::not_converged);
        }
        if (const auto final_cost = problem.final_cost(state)) {
            table.emplace(state, last(*final_cost));
        } else {
            table.emplace(state, std::nullopt);
            stack.push_back({.state = state, .steps = problem.steps(state)});
        }
        return {};
    };
    auto status = open(start);
    while (status && !stack.empty()) {
        Frame& top = stack.back();
        if (top.next == top.steps.size()) {
            table[top.state] = std::move(top.value);
            stack.pop_back();
            continue;
        }
        const StateStep& step = top.steps[top.next];
        const auto known = table.find(step.next);
        if (known == table.end()) {
            status = open(SearchState(step.next));
        } else if (!known->second) {
            status = std::unexpected(MathError::domain_error);
        } else {
            status = join(top.value, step, *known->second).transform([&](Value v) {
                top.value = std::move(v);
                ++top.next;
            });
        }
    }
    return status.transform([&] { return std::move(table); });
}

// The cost to go, if a final state can be reached, and the step to take.
struct ToGo {
    std::optional<std::int64_t> cost;
    std::optional<StateStep> step;
};

}  // namespace

auto backtrack(const BacktrackProblem& problem, const SearchLimits& limits)
    -> Result<Enumeration<PartialSolution>> {
    if (!problem.choices || !problem.accepts) {
        return std::unexpected(MathError::domain_error);
    }
    Enumeration<PartialSolution> found;
    if (limits.solutions == 0) {
        found.stop = SearchStop::limit_reached;
        return found;
    }
    const Walk w = walk(problem, limits.nodes, 0, std::numeric_limits<std::size_t>::max(),
                        [&](const PartialSolution& partial, std::size_t) {
                            if (limits.keep) {
                                found.solutions.push_back(partial);
                            }
                            return ++found.count < limits.solutions;
                        });
    found.stop = w.stop;
    found.nodes = w.nodes;
    return found;
}

auto limited_discrepancy_search(const BacktrackProblem& problem, std::size_t max_discrepancies,
                                std::uint64_t node_budget) -> Result<DiscrepancyResult> {
    if (!problem.choices || !problem.accepts) {
        return std::unexpected(MathError::domain_error);
    }
    DiscrepancyResult result;
    for (std::size_t allowed = 0;; ++allowed) {
        // Solutions with fewer discrepancies would have been found by the walk before.
        const Walk w = walk(problem, node_budget, result.nodes, allowed,
                            [&](const PartialSolution& partial, std::size_t used) {
                                if (used == allowed) {
                                    result.solution = partial;
                                }
                                return used != allowed;
                            });
        result.nodes = w.nodes;
        result.discrepancies = allowed;
        result.stop = w.stop;
        if (w.stop != SearchStop::exhausted || !w.cut) {
            return result;
        }
        if (allowed == max_discrepancies) {
            result.stop = SearchStop::limit_reached;
            return result;
        }
    }
}

auto branch_and_bound_depth_first(const BranchProblem& problem, const BranchLimits& limits)
    -> Result<Optimum> {
    if (!complete(problem)) {
        return std::unexpected(MathError::domain_error);
    }
    Incumbent incumbent(problem, limits);
    auto root = incumbent.root();
    if (!root) {
        return incumbent.finish(SearchStop::budget_spent, std::nullopt);
    }
    // The last of `open` is next, so that children are visited least bound first.
    std::vector<Branch> open{*std::move(root)};
    while (!open.empty()) {
        const Branch node = std::move(open.back());
        open.pop_back();
        if (!incumbent.useful(node.bound)) {
            continue;
        }
        auto children = incumbent.expand(node);
        if (!children) {
            const std::int64_t least = std::ranges::fold_left(
                open | std::views::transform(&Branch::bound), node.bound, std::ranges::min);
            return incumbent.finish(SearchStop::budget_spent, least);
        }
        std::ranges::move(*children | std::views::reverse, std::back_inserter(open));
    }
    return incumbent.finish(SearchStop::exhausted, std::nullopt);
}

auto branch_and_bound_best_first(const BranchProblem& problem, const BranchLimits& limits)
    -> Result<Optimum> {
    if (!complete(problem)) {
        return std::unexpected(MathError::domain_error);
    }
    Incumbent incumbent(problem, limits);
    auto root = incumbent.root();
    if (!root) {
        return incumbent.finish(SearchStop::budget_spent, std::nullopt);
    }
    std::uint64_t born = 0;
    std::priority_queue<Waiting, std::vector<Waiting>, WaitsLonger> open;
    open.push({.branch = *std::move(root), .born = born});
    while (!open.empty() && incumbent.useful(open.top().branch.bound)) {
        const Branch node = open.top().branch;
        open.pop();
        auto children = incumbent.expand(node);
        if (!children) {
            return incumbent.finish(SearchStop::budget_spent, node.bound);
        }
        for (Branch& child : *children) {
            open.push({.branch = std::move(child), .born = ++born});
        }
    }
    return incumbent.finish(SearchStop::exhausted, std::nullopt);
}

auto memoised_search(const StateProblem& problem, const SearchState& start,
                     std::size_t state_budget) -> Result<std::optional<StatePlan>> {
    const auto join = [](const ToGo& best, const StateStep& step, const ToGo& next) -> Result<ToGo> {
        if (!next.cost) {
            return best;
        }
        return sum_of(step.cost, *next.cost).transform([&](std::int64_t cost) {
            return !best.cost || cost < *best.cost ? ToGo{.cost = cost, .step = step} : best;
        });
    };
    return evaluate<ToGo>(problem, start, state_budget,
                          [](std::int64_t cost) { return ToGo{.cost = cost, .step = {}}; }, join)
        .transform([&](const StateTable<ToGo>& table) -> std::optional<StatePlan> {
            const auto& first = table.find(start)->second;  // the evaluation covers the start
            if (!first->cost) {
                return std::nullopt;
            }
            StatePlan plan{.cost = *first->cost, .labels = {}};
            for (auto at = table.find(start); at->second->step;
                 at = table.find(at->second->step->next)) {
                plan.labels.push_back(at->second->step->label);
            }
            return plan;
        });
}

auto memoised_path_count(const StateProblem& problem, const SearchState& start,
                         std::size_t state_budget) -> Result<std::uint64_t> {
    const auto join = [](std::uint64_t total, const StateStep&,
                         std::uint64_t more) -> Result<std::uint64_t> {
        return total > std::numeric_limits<std::uint64_t>::max() - more
                   ? make_error<std::uint64_t>(MathError::overflow)
                   : Result<std::uint64_t>{total + more};
    };
    return evaluate<std::uint64_t>(problem, start, state_budget,
                                   [](std::int64_t) { return std::uint64_t{1}; }, join)
        .transform([&](const StateTable<std::uint64_t>& table) {
            return table.find(start)->second.value_or(0);
        });
}

// --- Subsets ------------------------------------------------------------------------------

namespace {

// The least and the greatest sum that the values from each position on can give.
struct Reach {
    std::vector<std::int64_t> least;
    std::vector<std::int64_t> greatest;
};

auto reach_of(std::span<const std::int64_t> values) -> Result<Reach> {
    Reach reach{.least = {0}, .greatest = {0}};
    return try_for_each(values | std::views::reverse, [&](const std::int64_t v) -> Result<void> {
        return sum_of(reach.least.back(), std::min<std::int64_t>(v, 0))
                              .and_then([&](std::int64_t low) {
                                  reach.least.push_back(low);
                                  return sum_of(reach.greatest.back(), std::max<std::int64_t>(v, 0));
                              })
                              .transform([&](std::int64_t high) { reach.greatest.push_back(high); });
    }).and_then([&]() -> Result<Reach> {
        std::ranges::reverse(reach.least);
        std::ranges::reverse(reach.greatest);
        return std::move(reach);
    });
}

// The state of a set cover after some sets were chosen.
class Covering {
public:
    Covering(std::size_t universe, std::span<const std::vector<std::size_t>> sets,
             std::span<const std::int64_t> costs)
        : sets_(sets), costs_(costs), containing_(universe) {
        for (std::size_t s = 0; s < sets.size(); ++s) {
            for (const std::size_t e : sets[s]) {
                if (containing_[e].empty() || containing_[e].back() != s) {
                    containing_[e].push_back(s);
                }
            }
        }
    }

    [[nodiscard]] auto cost(const PartialSolution& chosen) const -> std::int64_t {
        std::int64_t total = 0;  // the caller has checked that all costs together fit
        for (const std::int64_t s : chosen) {
            total += costs_[static_cast<std::size_t>(s)];
        }
        return total;
    }

    // The sets that contain the open element with the fewest sets; none if all is covered.
    [[nodiscard]] auto branches(const PartialSolution& chosen) const -> std::vector<std::int64_t> {
        const auto open = uncovered(chosen);
        const auto scarcest = std::ranges::min_element(
            open, {}, [&](std::size_t e) { return containing_[e].size(); });
        return scarcest == open.end() ? std::vector<std::int64_t>{}
                                      : std::vector<std::int64_t>(containing_[*scarcest].begin(),
                                                                  containing_[*scarcest].end());
    }
    [[nodiscard]] auto done(const PartialSolution& chosen) const -> bool {
        return uncovered(chosen).empty();
    }

    // Open elements no two of which share a set each need a set of their own.
    [[nodiscard]] auto bound(const PartialSolution& chosen) const -> std::int64_t {
        std::int64_t total = cost(chosen);
        std::vector<std::uint8_t> used(sets_.size(), 0);
        for (const std::size_t e : uncovered(chosen)) {
            const auto& sets = containing_[e];
            if (sets.empty() || std::ranges::any_of(sets, [&](std::size_t s) { return used[s] != 0; })) {
                continue;
            }
            std::int64_t least = kMost;
            for (const std::size_t s : sets) {
                used[s] = 1;
                least = std::min(least, costs_[s]);
            }
            total += least;  // of a set not counted before
        }
        return total;
    }

private:
    [[nodiscard]] auto uncovered(const PartialSolution& chosen) const -> std::vector<std::size_t> {
        std::vector<std::uint8_t> covered(containing_.size(), 0);
        for (const std::int64_t s : chosen) {
            for (const std::size_t e : sets_[static_cast<std::size_t>(s)]) {
                covered[e] = 1;
            }
        }
        std::vector<std::size_t> open;
        for (std::size_t e = 0; e < covered.size(); ++e) {
            if (covered[e] == 0) {
                open.push_back(e);
            }
        }
        return open;
    }

    std::span<const std::vector<std::size_t>> sets_;
    std::span<const std::int64_t> costs_;
    std::vector<std::vector<std::size_t>> containing_;
};

}  // namespace

auto subset_sum(std::span<const std::int64_t> values, std::int64_t target,
                const SearchLimits& limits) -> Result<Enumeration<std::vector<std::size_t>>> {
    return reach_of(values).and_then([&](const Reach& reach) {
        const auto sum = [&](const PartialSolution& chosen) {
            std::int64_t total = 0;  // between the least and the greatest sum of all
            for (const std::int64_t i : chosen) {
                total += values[static_cast<std::size_t>(i)];
            }
            return total;
        };
        const auto after = [](const PartialSolution& chosen) {
            return chosen.empty() ? 0 : chosen.back() + 1;
        };
        const BacktrackProblem problem{
            .choices =
                [&](const PartialSolution& chosen) {
                    return std::vector<std::int64_t>(
                        std::from_range, std::views::iota(after(chosen), std::ssize(values)));
                },
            .accepts = [&](const PartialSolution& chosen) { return sum(chosen) == target; },
            .promising =
                [&](const PartialSolution& chosen) {
                    const auto next = static_cast<std::size_t>(after(chosen));
                    const std::int64_t s = sum(chosen);
                    return s + reach.least[next] <= target && target <= s + reach.greatest[next];
                }};
        return backtrack(problem, limits).transform([](const Enumeration<PartialSolution>& found) {
            Enumeration<std::vector<std::size_t>> subsets{
                .solutions = {}, .count = found.count, .stop = found.stop, .nodes = found.nodes};
            for (const PartialSolution& s : found.solutions) {
                subsets.solutions.emplace_back(s.begin(), s.end());
            }
            return subsets;
        });
    });
}

auto minimum_set_cover(std::size_t universe, std::span<const std::vector<std::size_t>> sets,
                       std::span<const std::int64_t> costs, std::uint64_t node_budget)
    -> Result<Optimum> {
    const auto stray = [&](const std::vector<std::size_t>& set) {
        return std::ranges::any_of(set, [&](std::size_t e) { return e >= universe; });
    };
    if (costs.size() != sets.size() || std::ranges::any_of(sets, stray) ||
        std::ranges::any_of(costs, [](std::int64_t c) { return c < 0; })) {
        return std::unexpected(MathError::domain_error);
    }
    std::int64_t total = 0;
    for (const std::int64_t c : costs) {
        if (c > kMost - total) {
            return std::unexpected(MathError::overflow);
        }
        total += c;
    }
    const std::size_t listed = std::ranges::fold_left(
        sets | std::views::transform([](const auto& s) { return s.size(); }), std::size_t{0},
        std::plus{});
    if (universe > listed) {
        return Optimum{};  // more elements than places in the sets
    }
    const Covering covering(universe, sets, costs);
    const BranchProblem problem{
        .choices = [&](const PartialSolution& c) { return covering.branches(c); },
        .accepts = [&](const PartialSolution& c) { return covering.done(c); },
        .cost = [&](const PartialSolution& c) { return covering.cost(c); },
        .bound = [&](const PartialSolution& c) { return covering.bound(c); }};
    return branch_and_bound_depth_first(problem, {.nodes = node_budget}).transform([](Optimum best) {
        if (best.solution) {
            std::ranges::sort(*best.solution);
        }
        return best;
    });
}

}  // namespace nimblecas
