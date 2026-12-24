// The solvers of nimblecas.maxsat.
// @author Olumuyiwa Oluwasanmi

module nimblecas.maxsat;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.sat;

namespace nimblecas {

namespace {

using Clause = std::vector<std::int64_t>;
constexpr std::int64_t kMaxWeight = std::numeric_limits<std::int64_t>::max();

// The place of a literal's variable in a model.
auto index_of(std::int64_t lit) -> std::size_t { return static_cast<std::size_t>(std::abs(lit) - 1); }

// The instance without what cannot matter: repeated literals, clauses that always hold, and
// empty soft clauses, whose weight is `constant`.
struct Prepared {
    std::size_t num_vars = 0;
    std::vector<Clause> hard;
    std::vector<SoftClause> soft;
    std::int64_t constant = 0;
};

// Sorted without repetitions, or nothing for a clause that always holds.
auto normalised(Clause clause) -> std::optional<Clause> {
    std::ranges::sort(clause);
    clause.erase(std::ranges::unique(clause).begin(), clause.end());
    const bool tautology = std::ranges::any_of(
        clause, [&](std::int64_t l) { return l > 0 && std::ranges::binary_search(clause, -l); });
    return tautology ? std::nullopt : std::optional{std::move(clause)};
}

auto prepare(const MaxSatInstance& instance) -> Result<Prepared> {
    const auto n = static_cast<std::int64_t>(instance.num_vars);
    const auto valid = [n](const Clause& clause) {
        return std::ranges::all_of(clause,
                                   [n](std::int64_t l) { return l != 0 && l >= -n && l <= n; });
    };
    if (n < 1 || !std::ranges::all_of(instance.hard, valid) ||
        !std::ranges::all_of(instance.soft, [&](const SoftClause& s) {
            return s.weight > 0 && valid(s.literals);
        })) {
        return make_error<Prepared>(MathError::domain_error);
    }
    Prepared out{.num_vars = instance.num_vars};
    std::int64_t total = 0;
    for (const auto& soft : instance.soft) {
        if (soft.weight > kMaxWeight - total) {
            return make_error<Prepared>(MathError::overflow);
        }
        total += soft.weight;
        if (soft.literals.empty()) {
            out.constant += soft.weight;
        } else if (auto clause = normalised(soft.literals)) {
            out.soft.push_back({std::move(*clause), soft.weight});
        }
    }
    for (const auto& hard : instance.hard) {
        if (auto clause = normalised(hard)) {
            out.hard.push_back(std::move(*clause));
        }
    }
    return out;
}

auto holds(const Clause& clause, const std::vector<bool>& model) -> bool {
    return std::ranges::any_of(clause, [&](std::int64_t lit) {
        return model[index_of(lit)] == (lit > 0);
    });
}

// The cost, or nothing when a hard clause fails.
auto cost_of(const Prepared& problem, const std::vector<bool>& model) -> std::optional<std::int64_t> {
    if (!std::ranges::all_of(problem.hard, [&](const Clause& c) { return holds(c, model); })) {
        return std::nullopt;
    }
    std::int64_t cost = problem.constant;
    for (const auto& soft : problem.soft) {
        cost += holds(soft.literals, model) ? 0 : soft.weight;
    }
    return cost;
}

struct Incumbent {
    std::vector<bool> model;
    std::int64_t cost;
};

auto optimal(const Incumbent& best) -> MaxSatResult {
    return {MaxSatVerdict::optimal, best.model, best.cost, best.cost};
}
auto infeasible() -> MaxSatResult { return {MaxSatVerdict::infeasible, {}, 0, 0}; }

// What is known when the budget is spent.
auto unfinished(const std::optional<Incumbent>& best, std::int64_t lower_bound) -> MaxSatResult {
    if (!best) {
        return {MaxSatVerdict::unknown, {}, 0, lower_bound};
    }
    if (best->cost == lower_bound) {
        return optimal(*best);
    }
    return {MaxSatVerdict::feasible, best->model, best->cost, lower_bound};
}

// The SAT solver with the hard clauses, one budget for all calls, and circuit building. The
// clauses built here use valid literals only, so adding them cannot fail.
class Engine {
public:
    Engine(const Prepared& problem, std::uint64_t max_conflicts)
        : problem_(problem), solver_(problem.num_vars), budget_(max_conflicts) {
        for (const auto& clause : problem.hard) {
            add(clause);
        }
    }

    auto add(const Clause& clause) -> void { sound_ = solver_.add_clause(clause) && sound_; }
    auto fresh() -> std::int64_t { return solver_.new_variable(); }

    auto solve(const Clause& assumptions) -> Result<AssumptionResult> {
        auto answer = solver_.solve(assumptions, budget_);
        if (!sound_ || !answer) {
            return make_error<AssumptionResult>(MathError::undefined_value);
        }
        budget_ -= answer->conflicts;
        return answer;
    }

    // The part of a SAT model that belongs to the instance, checked against it.
    [[nodiscard]] auto incumbent(std::vector<bool> model) const -> Result<Incumbent> {
        model.resize(problem_.num_vars);
        const auto cost = cost_of(problem_, model);
        return cost ? Result<Incumbent>{Incumbent{std::move(model), *cost}}
                    : make_error<Incumbent>(MathError::undefined_value);
    }

    // A literal whose truth forces the clause to hold.
    auto witness(const Clause& clause) -> std::int64_t {
        if (clause.size() == 1) {
            return clause.front();
        }
        const std::int64_t w = fresh();
        Clause extended = clause;
        extended.push_back(-w);
        add(extended);
        return w;
    }

private:
    const Prepared& problem_;
    IncrementalSat solver_;
    std::uint64_t budget_;
    bool sound_ = true;
};

// A totalizer: outputs in unary, where output k (from 0) is forced true when more than k of the
// inputs are. Assuming that an output is false therefore limits the inputs.
auto merge_counts(Engine& engine, const Clause& a, const Clause& b) -> Clause {
    Clause out;
    for (std::size_t k = 0; k < a.size() + b.size(); ++k) {
        out.push_back(engine.fresh());
    }
    for (const auto& side : {std::cref(a), std::cref(b)}) {
        for (const auto [x, o] : std::views::zip(side.get(), out)) {
            engine.add({-x, o});
        }
    }
    for (const auto [i, x] : std::views::enumerate(a)) {
        for (const auto [y, o] : std::views::zip(b, out | std::views::drop(i + 1))) {
            engine.add({-x, -y, o});
        }
    }
    for (const auto [low, high] : out | std::views::adjacent<2>) {
        engine.add({-high, low});
    }
    return out;
}
auto totalizer(Engine& engine, const Clause& inputs) -> Clause {
    std::deque<Clause> parts;
    for (const std::int64_t x : inputs) {
        parts.push_back({x});
    }
    while (parts.size() > 1) {
        const Clause a = std::move(parts.front());
        parts.pop_front();
        const Clause b = std::move(parts.front());
        parts.pop_front();
        parts.push_back(merge_counts(engine, a, b));
    }
    return parts.front();
}

// out = a xor b xor c and carry = at least two of them; {sum, carry}.
auto full_adder(Engine& engine, std::int64_t a, std::int64_t b, std::int64_t c)
    -> std::pair<std::int64_t, std::int64_t> {
    const std::int64_t sum = engine.fresh();
    const std::int64_t carry = engine.fresh();
    for (const std::int64_t x : {a, -a}) {
        for (const std::int64_t y : {b, -b}) {
            for (const std::int64_t z : {c, -c}) {
                const int ones = (x == a ? 1 : 0) + (y == b ? 1 : 0) + (z == c ? 1 : 0);
                engine.add({-x, -y, -z, ones % 2 == 1 ? sum : -sum});
            }
        }
    }
    for (const auto& [x, y] : {std::pair{a, b}, std::pair{a, c}, std::pair{b, c}}) {
        engine.add({-x, -y, carry});
        engine.add({x, y, -carry});
    }
    return {sum, carry};
}
auto half_adder(Engine& engine, std::int64_t a, std::int64_t b)
    -> std::pair<std::int64_t, std::int64_t> {
    const std::int64_t sum = engine.fresh();
    const std::int64_t carry = engine.fresh();
    engine.add({-a, -b, -sum});
    engine.add({a, b, -sum});
    engine.add({-a, b, sum});
    engine.add({a, -b, sum});
    engine.add({-a, -b, carry});
    engine.add({a, -carry});
    engine.add({b, -carry});
    return {sum, carry};
}

// The binary digits, lowest first, of the sum of the weights whose literal is true. A digit with
// no contribution has no literal.
auto weighted_sum(Engine& engine, std::vector<std::pair<std::int64_t, std::int64_t>> terms)
    -> std::vector<std::optional<std::int64_t>> {
    std::vector<std::optional<std::int64_t>> digits;
    std::deque<std::int64_t> column;
    while (!column.empty() || !terms.empty()) {
        for (auto& [literal, weight] : terms) {
            if (weight % 2 == 1) {
                column.push_back(literal);
            }
            weight /= 2;
        }
        std::erase_if(terms, [](const auto& term) { return term.second == 0; });
        std::deque<std::int64_t> carries;
        const auto take = [&column] {
            const std::int64_t x = column.front();
            column.pop_front();
            return x;
        };
        while (column.size() > 1) {
            const std::int64_t a = take();
            const std::int64_t b = take();
            const auto [sum, carry] =
                column.empty() ? half_adder(engine, a, b) : full_adder(engine, a, b, take());
            column.push_back(sum);
            carries.push_back(carry);
        }
        digits.push_back(column.empty() ? std::nullopt : std::optional{column.front()});
        column = std::move(carries);
    }
    return digits;
}

// Limits the number with these digits to at most `bound`. From the top: where the bound has a 0
// the number may have a 1 only if it already has a 0 at a higher place where the bound has a 1.
auto limit(Engine& engine, const std::vector<std::optional<std::int64_t>>& digits,
           std::int64_t bound) -> void {
    std::vector<bool> bits;
    for (std::size_t k = 0; k < digits.size(); ++k) {
        bits.push_back(bound % 2 == 1);
        bound /= 2;
    }
    // A bound with more digits than the number is no restriction.
    if (bound > 0) {
        return;
    }
    Clause smaller_above;
    bool certainly_smaller = false;
    for (const auto [digit, bit] : std::views::zip(digits, bits) | std::views::reverse) {
        if (certainly_smaller) {
            return;
        }
        if (bit && digit) {
            smaller_above.push_back(-*digit);
        } else if (bit) {
            certainly_smaller = true;
        } else if (digit) {
            Clause clause = smaller_above;
            clause.push_back(-*digit);
            engine.add(clause);
        }
    }
}

// The clauses of the instance with the places where each literal occurs. Weight 0 marks a hard
// clause.
struct Occurrences {
    explicit Occurrences(const Prepared& problem) : places(2 * problem.num_vars) {
        for (const auto& hard : problem.hard) {
            clauses.push_back({hard, 0});
        }
        clauses.append_range(problem.soft);
        for (const auto& [id, clause] : std::views::enumerate(clauses)) {
            for (const std::int64_t lit : clause.literals) {
                places[slot(lit)].push_back(static_cast<std::size_t>(id));
            }
        }
    }
    static auto slot(std::int64_t lit) -> std::size_t {
        const std::size_t v = 2 * index_of(lit);
        return lit > 0 ? v : v + 1;
    }
    [[nodiscard]] auto of(std::int64_t lit) const -> const std::vector<std::size_t>& {
        return places[slot(lit)];
    }

    std::vector<SoftClause> clauses;
    std::vector<std::vector<std::size_t>> places;
};

// A set of clause numbers with constant-time insertion, removal and choice.
class IndexSet {
public:
    explicit IndexSet(std::size_t universe) : position_(universe) {}
    [[nodiscard]] auto members() const -> const std::vector<std::size_t>& { return members_; }
    auto insert(std::size_t x) -> void {
        position_[x] = members_.size();
        members_.push_back(x);
    }
    auto erase(std::size_t x) -> void {
        const std::size_t hole = position_[x];
        members_[hole] = members_.back();
        position_[members_.back()] = hole;
        members_.pop_back();
    }

private:
    std::vector<std::size_t> members_;
    std::vector<std::size_t> position_;
};

// A decimal integer that fits in int64.
auto parse_integer(std::string_view text) -> std::optional<std::int64_t> {
    const bool negative = text.starts_with('-');
    if (negative) {
        text.remove_prefix(1);
    }
    std::int64_t value = 0;
    for (const char c : text) {
        const std::int64_t digit = c - '0';
        if (digit < 0 || digit > 9 || value > (kMaxWeight - digit) / 10) {
            return std::nullopt;
        }
        value = 10 * value + digit;
    }
    return text.empty() ? std::nullopt : std::optional{negative ? -value : value};
}

auto words_of(std::string_view line) -> std::vector<std::string_view> {
    constexpr std::string_view kBlank = " \t\r\v\f";
    std::vector<std::string_view> words;
    for (auto start = line.find_first_not_of(kBlank); start != std::string_view::npos;
         start = line.find_first_not_of(kBlank)) {
        line.remove_prefix(start);
        const auto end = std::min(line.find_first_of(kBlank), line.size());
        words.push_back(line.substr(0, end));
        line.remove_prefix(end);
    }
    return words;
}

struct WcnfHeader {
    std::int64_t variables;
    std::int64_t clauses;
    std::int64_t top;  // a clause of at least this weight is hard
};

auto parse_header(std::span<const std::string_view> words) -> std::optional<WcnfHeader> {
    if ((words.size() != 4 && words.size() != 5) || words[1] != "wcnf") {
        return std::nullopt;
    }
    const auto variables = parse_integer(words[2]);
    const auto clauses = parse_integer(words[3]);
    const auto top = words.size() == 5 ? parse_integer(words[4]) : std::nullopt;
    if (!variables || !clauses || *variables < 1 || *clauses < 0 ||
        (words.size() == 5 && (!top || *top < 1))) {
        return std::nullopt;
    }
    // Without a top weight every clause is soft, which 0 stands for.
    return WcnfHeader{*variables, *clauses, top.value_or(0)};
}

}  // namespace

auto maxsat_cost(const MaxSatInstance& instance, const std::vector<bool>& model)
    -> Result<std::int64_t> {
    return prepare(instance).and_then([&](const auto& problem) -> Result<std::int64_t> {
        const auto cost =
            model.size() == instance.num_vars ? cost_of(problem, model) : std::optional<std::int64_t>{};
        return cost ? Result<std::int64_t>{*cost} : make_error<std::int64_t>(MathError::domain_error);
    });
}

auto maxsat_core_guided(const MaxSatInstance& instance, std::uint64_t max_conflicts)
    -> Result<MaxSatResult> {
    return prepare(instance).and_then([&](const auto& problem) -> Result<MaxSatResult> {
        Engine engine(problem, max_conflicts);
        std::int64_t lower_bound = problem.constant;
        std::optional<Incumbent> best;

        // The hard clauses alone: whether there is a model at all.
        return engine.solve({}).and_then([&](const auto& first) -> Result<MaxSatResult> {
            if (first.verdict == SatVerdict::unsatisfiable) {
                return infeasible();
            }
            return (first.verdict == SatVerdict::satisfiable ? engine.incumbent(first.model).transform(assign_to(best)) : Result<void>{}).and_then([&]() -> Result<MaxSatResult> {

                // What is assumed, and the weight that is lost if it is given up.
                std::map<std::int64_t, std::int64_t> assumed;
                // "at most k violated" to "at most k + 1 violated", for the counters built so far.
                std::map<std::int64_t, std::int64_t> weaker;
                for (const auto& soft : problem.soft) {
                    assumed[engine.witness(soft.literals)] += soft.weight;
                }
                while (best && best->cost > lower_bound) {
                    const auto answer = engine.solve(assumed | std::views::keys | std::ranges::to<Clause>());
                    if (!answer) {
                        return make_error<MaxSatResult>(answer.error());
                    }
                    if (answer->verdict == SatVerdict::unknown) {
                        break;
                    }
                    if (answer->verdict == SatVerdict::satisfiable) {
                        const auto found = engine.incumbent(answer->model);
                        // Nothing given up beyond the bound: the model must reach it.
                        if (!found || found->cost != lower_bound) {
                            return make_error<MaxSatResult>(MathError::undefined_value);
                        }
                        return optimal(*found);
                    }
                    const Clause& core = answer->core;
                    if (core.empty()) {
                        return make_error<MaxSatResult>(MathError::undefined_value);
                    }
                    // Every model violates part of the core, and loses at least its smallest weight.
                    const std::int64_t loss =
                        std::ranges::min(core | std::views::transform([&](auto lit) { return assumed[lit]; }));
                    lower_bound += loss;
                    Clause violated;
                    for (const std::int64_t lit : core) {
                        violated.push_back(-lit);
                        if ((assumed[lit] -= loss) == 0) {
                            assumed.erase(lit);
                        }
                        if (const auto next = weaker.find(lit); next != weaker.end()) {
                            assumed[next->second] += loss;
                        }
                    }
                    engine.add(violated);
                    if (violated.size() > 1) {
                        const Clause count = totalizer(engine, violated);
                        assumed[-count[1]] += loss;
                        for (const auto [fewer, more] : count | std::views::drop(1) | std::views::adjacent<2>) {
                            weaker.emplace(-fewer, -more);
                        }
                    }
                }
                return unfinished(best, lower_bound);
            });
        });
    });
}

auto maxsat_linear_search(const MaxSatInstance& instance, std::uint64_t max_conflicts)
    -> Result<MaxSatResult> {
    return prepare(instance).and_then([&](const auto& problem) -> Result<MaxSatResult> {
        Engine engine(problem, max_conflicts);
        std::vector<std::pair<std::int64_t, std::int64_t>> violations;
        for (const auto& soft : problem.soft) {
            violations.emplace_back(-engine.witness(soft.literals), soft.weight);
        }
        const auto digits = weighted_sum(engine, std::move(violations));
        std::optional<Incumbent> best;
        std::optional<MaxSatResult> decided;
        return try_repeat([&] { return !decided && (!best || best->cost > problem.constant); }, [&] {
            return engine.solve({}).and_then([&](const auto& answer) -> Result<void> {
                if (answer.verdict == SatVerdict::unknown) {
                    decided = unfinished(best, problem.constant);
                    return {};
                }
                if (answer.verdict == SatVerdict::unsatisfiable) {
                    decided = best ? optimal(*best) : infeasible();
                    return {};
                }
                const auto found = engine.incumbent(answer.model);
                if (!found || (best && found->cost >= best->cost)) {
                    return make_error<void>(MathError::undefined_value);
                }
                best = *found;
                if (best->cost > problem.constant) {
                    limit(engine, digits, best->cost - problem.constant - 1);
                }
                return {};
            });
        }).transform([&] { return decided ? *std::move(decided) : unfinished(best, problem.constant); });
    });
}

auto maxsat_branch_and_bound(const MaxSatInstance& instance, std::uint64_t max_nodes)
    -> Result<MaxSatResult> {
    return prepare(instance).and_then([&](const auto& problem) -> Result<MaxSatResult> {
        const Occurrences occurrences(problem);
        const auto& clauses = occurrences.clauses;
        // An empty hard clause is false before any choice.
        if (std::ranges::any_of(problem.hard, &Clause::empty)) {
            return infeasible();
        }

        // The busiest variables first, each with its more frequent literal first.
        std::vector<std::int64_t> order;
        for (std::int64_t v = 1; v <= static_cast<std::int64_t>(problem.num_vars); ++v) {
            order.push_back(occurrences.of(v).size() >= occurrences.of(-v).size() ? v : -v);
        }
        std::ranges::stable_sort(order, std::greater{}, [&](std::int64_t lit) {
            return occurrences.of(lit).size() + occurrences.of(-lit).size();
        });

        std::vector<std::size_t> false_literals(clauses.size(), 0);
        std::size_t broken_hard = 0;
        std::int64_t cost = problem.constant;
        // A clause is lost when its last literal becomes false.
        const auto choose = [&](std::int64_t lit) {
            for (const std::size_t id : occurrences.of(-lit)) {
                if (++false_literals[id] == clauses[id].literals.size()) {
                    cost += clauses[id].weight;
                    broken_hard += clauses[id].weight == 0 ? 1 : 0;
                }
            }
        };
        const auto retract = [&](std::int64_t lit) {
            for (const std::size_t id : occurrences.of(-lit)) {
                if (false_literals[id]-- == clauses[id].literals.size()) {
                    cost -= clauses[id].weight;
                    broken_hard -= clauses[id].weight == 0 ? 1 : 0;
                }
            }
        };

        struct Choice {
            std::int64_t literal;
            bool second;  // the other value has been tried
        };
        std::vector<Choice> path;
        std::optional<Incumbent> best;
        std::uint64_t nodes = 0;
        while (true) {
            const bool cut = broken_hard > 0 || (best && cost >= best->cost);
            if (!cut && path.size() < order.size()) {
                if (nodes == max_nodes) {
                    return unfinished(best, problem.constant);
                }
                ++nodes;
                path.push_back({order[path.size()], false});
                choose(path.back().literal);
                continue;
            }
            if (!cut) {
                Incumbent found{std::vector<bool>(problem.num_vars), cost};
                for (const auto& choice : path) {
                    found.model[index_of(choice.literal)] = choice.literal > 0;
                }
                best = std::move(found);
            }
            while (!path.empty() && path.back().second) {
                retract(path.back().literal);
                path.pop_back();
            }
            if (path.empty()) {
                return best ? optimal(*best) : infeasible();
            }
            if (nodes == max_nodes) {
                return unfinished(best, problem.constant);
            }
            ++nodes;
            retract(path.back().literal);
            path.back() = {-path.back().literal, true};
            choose(path.back().literal);
        }
    });
}

auto maxsat_local_search(const MaxSatInstance& instance, std::uint64_t max_flips, std::uint64_t seed)
    -> Result<MaxSatResult> {
    return prepare(instance).and_then([&](const auto& problem) -> Result<MaxSatResult> {
        if (std::ranges::any_of(problem.hard, &Clause::empty)) {
            return unfinished(std::nullopt, problem.constant);
        }
        const Occurrences occurrences(problem);
        const auto& clauses = occurrences.clauses;
        std::mt19937_64 random(seed);
        const auto pick = [&random](const auto& items) {
            const std::size_t k = random() % items.size();
            return items[k];
        };

        std::vector<bool> model(problem.num_vars);
        for (auto&& value : model) {
            value = random() % 2 == 1;
        }
        const auto is_true = [&model](std::int64_t lit) {
            return model[index_of(lit)] == (lit > 0);
        };
        std::vector<std::size_t> true_literals(clauses.size(), 0);
        IndexSet broken_hard(clauses.size());
        IndexSet broken_soft(clauses.size());
        std::int64_t cost = problem.constant;
        const auto broken = [&](std::size_t id) -> IndexSet& {
            return clauses[id].weight == 0 ? broken_hard : broken_soft;
        };
        for (const auto& [index, clause] : std::views::enumerate(clauses)) {
            const auto id = static_cast<std::size_t>(index);
            true_literals[id] = static_cast<std::size_t>(std::ranges::count_if(clause.literals, is_true));
            if (true_literals[id] == 0) {
                broken(id).insert(id);
                cost += clause.weight;
            }
        }

        // The change in {broken hard clauses, cost} when the false literal `lit` becomes true.
        const auto change = [&](std::int64_t lit) {
            std::pair<std::int64_t, std::int64_t> delta{0, 0};
            const auto count = [&](std::size_t id, std::int64_t sign) {
                delta.first += clauses[id].weight == 0 ? sign : 0;
                delta.second += sign * clauses[id].weight;
            };
            for (const std::size_t id : occurrences.of(lit)) {
                count(id, true_literals[id] == 0 ? -1 : 0);
            }
            for (const std::size_t id : occurrences.of(-lit)) {
                count(id, true_literals[id] == 1 ? 1 : 0);
            }
            return delta;
        };
        const auto make_true = [&](std::int64_t lit) {
            model[index_of(lit)] = lit > 0;
            for (const std::size_t id : occurrences.of(lit)) {
                if (true_literals[id]++ == 0) {
                    broken(id).erase(id);
                    cost -= clauses[id].weight;
                }
            }
            for (const std::size_t id : occurrences.of(-lit)) {
                if (--true_literals[id] == 0) {
                    broken(id).insert(id);
                    cost += clauses[id].weight;
                }
            }
        };

        constexpr std::uint64_t kNoise = 10;  // one flip in this many is random
        std::optional<Incumbent> best;
        for (std::uint64_t flip = 0;; ++flip) {
            if (broken_hard.members().empty() && (!best || cost < best->cost)) {
                best = Incumbent{model, cost};
            }
            const auto& candidates =
                broken_hard.members().empty() ? broken_soft.members() : broken_hard.members();
            if (candidates.empty() || flip == max_flips) {
                return unfinished(best, problem.constant);
            }
            const Clause& clause = clauses[pick(candidates)].literals;
            make_true(random() % kNoise == 0 ? pick(clause) : std::ranges::min(clause, {}, change));
        }
    });
}

auto parse_wcnf(std::string_view text) -> Result<MaxSatInstance> {
    const auto bad = make_error<MaxSatInstance>(MathError::syntax_error);
    MaxSatInstance out{};
    std::optional<WcnfHeader> header;
    std::int64_t clauses = 0;
    std::int64_t largest = 0;
    return try_find_first(text | std::views::split('\n'), [&](const auto part) -> Result<std::optional<MaxSatInstance>> {
        const auto words = words_of(std::string_view{part});
        if (words.empty() || words.front().starts_with('c')) {
            return {};
        }
        if (words.front() == "p") {
            header = header || clauses > 0 ? std::nullopt : parse_header(words);
            if (!header) {
                return bad;
            }
            return {};
        }
        Clause literals;
        return try_find_first(words | std::views::drop(1), [&](const auto word) -> Result<std::optional<std::optional<MaxSatInstance>>> {
            const auto lit = parse_integer(word);
            if (!lit) {
                return bad;
            }
            literals.push_back(*lit);
            return {};
        }).and_then([&](auto settled) -> Result<std::optional<MaxSatInstance>> {
            if (settled) {
                return *std::move(settled);
            }
            // One 0, at the end.
            if (literals.empty() || std::ranges::find(literals, 0) != std::prev(literals.end())) {
                return bad;
            }
            literals.pop_back();
            for (const std::int64_t lit : literals) {
                largest = std::max(largest, std::abs(lit));
            }
            ++clauses;
            if (!header && words.front() == "h") {
                out.hard.push_back(std::move(literals));
                return {};
            }
            const auto weight = parse_integer(words.front());
            if (!weight || *weight < 1) {
                return bad;
            }
            if (header && header->top > 0 && *weight >= header->top) {
                out.hard.push_back(std::move(literals));
            } else {
                out.soft.push_back({std::move(literals), *weight});
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<MaxSatInstance> {
        if (decided) {
            return *std::move(decided);
        }
        if (header ? clauses != header->clauses || largest > header->variables : largest == 0) {
            return bad;
        }
        out.num_vars = static_cast<std::size_t>(header ? header->variables : largest);
        return std::move(out);
    });
}

auto to_wcnf(const MaxSatInstance& instance) -> Result<std::string> {
    return prepare(instance).and_then([&](const auto&) -> Result<std::string> {
        std::int64_t top = 0;
        for (const auto& soft : instance.soft) {
            top += soft.weight;
        }
        if (top == kMaxWeight) {
            return make_error<std::string>(MathError::overflow);
        }
        ++top;
        std::string out = std::format("p wcnf {} {} {}\n", instance.num_vars,
                                      instance.hard.size() + instance.soft.size(), top);
        const auto write = [&out](std::int64_t weight, const Clause& literals) {
            out += std::to_string(weight);
            for (const std::int64_t lit : literals) {
                out += std::format(" {}", lit);
            }
            out += " 0\n";
        };
        for (const auto& hard : instance.hard) {
            write(top, hard);
        }
        for (const auto& soft : instance.soft) {
            write(soft.weight, soft.literals);
        }
        return std::move(out);
    });
}

}  // namespace nimblecas
