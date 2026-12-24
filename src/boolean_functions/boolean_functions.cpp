// Truth tables, classes of functions, covers and chains.
// @author Olumuyiwa Oluwasanmi

module nimblecas.boolean_functions;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.lp;

namespace nimblecas::boolean {

namespace {

auto bit(std::size_t i) -> std::size_t { return std::size_t{1} << i; }

}  // namespace

// ---- Truth tables ------------------------------------------------------------------------------

auto TruthTable::make(std::size_t variables) -> Result<TruthTable> {
    return variables > kMostVariables ? make_error<TruthTable>(MathError::overflow)
                                      : Result<TruthTable>{TruthTable{variables}};
}

auto TruthTable::parse(std::string_view bits) -> Result<TruthTable> {
    if (!std::has_single_bit(bits.size()) || bits.find_first_not_of("01") != std::string_view::npos) {
        return make_error<TruthTable>(MathError::domain_error);
    }
    return make(static_cast<std::size_t>(std::countr_zero(bits.size()))).transform([&](TruthTable t) {
        for (std::size_t x = 0; x < bits.size(); ++x) {
            t.set(x, bits[x] == '1');
        }
        return t;
    });
}

auto TruthTable::variable(std::size_t variables, std::size_t i) -> Result<TruthTable> {
    if (i >= variables) {
        return make_error<TruthTable>(MathError::domain_error);
    }
    return make(variables).transform([&](TruthTable t) {
        for (std::size_t x = 0; x < t.points(); ++x) {
            t.set(x, (x & bit(i)) != 0);
        }
        return t;
    });
}

auto TruthTable::symmetric(std::size_t variables, std::span<const std::size_t> values)
    -> Result<TruthTable> {
    return make(variables).transform([&](TruthTable t) {
        for (std::size_t x = 0; x < t.points(); ++x) {
            t.set(x, std::ranges::contains(values, static_cast<std::size_t>(std::popcount(x))));
        }
        return t;
    });
}

auto TruthTable::to_string() const -> std::string {
    return bits_ | std::views::transform([](bool b) { return b ? '1' : '0'; }) | std::ranges::to<std::string>();
}

auto combine(Operation op, const TruthTable& f, const TruthTable& g) -> Result<TruthTable> {
    if (f.variables() != g.variables()) {
        return make_error<TruthTable>(MathError::domain_error);
    }
    TruthTable out = f;
    for (std::size_t x = 0; x < f.points(); ++x) {
        out.set(x, apply(op, f.at(x), g.at(x)));
    }
    return out;
}

auto complement(const TruthTable& f) -> TruthTable {
    TruthTable out = f;
    for (std::size_t x = 0; x < f.points(); ++x) {
        out.set(x, !f.at(x));
    }
    return out;
}

auto dual(const TruthTable& f) -> TruthTable {
    TruthTable out = f;
    for (std::size_t x = 0; x < f.points(); ++x) {
        out.set(x, !f.at(f.points() - 1 - x));
    }
    return out;
}

auto algebraic_normal_form(const TruthTable& f) -> TruthTable {
    TruthTable out = f;
    for (std::size_t i = 0; i < f.variables(); ++i) {
        for (std::size_t x = 0; x < f.points(); ++x) {
            if ((x & bit(i)) != 0) {
                out.set(x, out.at(x) != out.at(x ^ bit(i)));
            }
        }
    }
    return out;
}

auto depends_on(const TruthTable& f, std::size_t variable) -> bool {
    return variable < f.variables() &&
           std::ranges::any_of(std::views::iota(std::size_t{0}, f.points()),
                               [&](std::size_t x) { return f.at(x) != f.at(x ^ bit(variable)); });
}

// ---- Classes -----------------------------------------------------------------------------------

namespace {

// Whether f can go from false to true, and from true to false, when the variable becomes true.
struct Slopes {
    bool up = false;
    bool down = false;
};
auto slopes(const TruthTable& f, std::size_t variable) -> Slopes {
    Slopes s;
    for (std::size_t x = 0; x < f.points(); ++x) {
        if ((x & bit(variable)) == 0 && f.at(x) != f.at(x | bit(variable))) {
            (f.at(x) ? s.down : s.up) = true;
        }
    }
    return s;
}

}  // namespace

auto is_monotone(const TruthTable& f) -> bool {
    return std::ranges::none_of(std::views::iota(std::size_t{0}, f.variables()),
                                [&](std::size_t i) { return slopes(f, i).down; });
}

auto is_symmetric(const TruthTable& f) -> bool {
    return std::ranges::all_of(std::views::iota(std::size_t{0}, f.points()), [&](std::size_t x) {
        return f.at(x) == f.at(bit(static_cast<std::size_t>(std::popcount(x))) - 1);
    });
}

auto is_affine(const TruthTable& f) -> bool {
    const TruthTable terms = algebraic_normal_form(f);
    return std::ranges::none_of(std::views::iota(std::size_t{0}, f.points()),
                                [&](std::size_t m) { return terms.at(m) && std::popcount(m) > 1; });
}

auto is_self_dual(const TruthTable& f) -> bool { return dual(f) == f; }

auto is_horn(const TruthTable& f) -> bool {
    // meet[x]: the intersection of all true points that contain x, or all ones and one more.
    std::vector<std::size_t> meet(f.points());
    for (std::size_t x = f.points(); x-- > 0;) {
        std::size_t m = f.at(x) ? x : 2 * f.points() - 1;
        for (std::size_t i = 0; i < f.variables(); ++i) {
            m &= (x & bit(i)) == 0 ? meet.at(x | bit(i)) : m;
        }
        meet[x] = m;
        if (m == x && !f.at(x)) {
            return false;
        }
    }
    return true;
}

auto is_krom(const TruthTable& f) -> bool {
    if (f.count() == 0) {
        return true;
    }
    // The strongest candidate allows the pairs of values that some true point has.
    const std::size_t n = f.variables();
    std::vector<std::array<bool, 4>> seen(n * n);
    const auto each_pair = [&](std::size_t x, auto visit) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                if (!visit(seen.at(i * n + j).at((x >> i & 1) * 2 + (x >> j & 1)))) {
                    return false;
                }
            }
        }
        return true;
    };
    for (std::size_t x = 0; x < f.points(); ++x) {
        if (f.at(x)) {
            each_pair(x, [](bool& s) { return s = true; });
        }
    }
    return std::ranges::all_of(std::views::iota(std::size_t{0}, f.points()), [&](std::size_t x) {
        return f.at(x) || !each_pair(x, [](bool s) { return s; });
    });
}

auto threshold_form(const TruthTable& f) -> Result<std::optional<Threshold>> {
    const std::size_t n = f.variables();
    if (n > 8) {
        return make_error<std::optional<Threshold>>(MathError::not_implemented);
    }
    // Complementing the variables that pull down makes the function monotone, or it has no weights.
    std::size_t flipped = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const Slopes s = slopes(f, i);
        if (s.up && s.down) {
            return std::optional<Threshold>{};
        }
        flipped |= s.down ? bit(i) : 0;
    }
    const auto value = [&](std::size_t x) { return f.at(x ^ flipped); };
    // Unknowns: the weights, the threshold t and the gap g, with w.x >= t at the minimal true points,
    // w.x <= t - g at the maximal false ones, no weight above 1, and g <= 1 as great as possible.
    std::vector<std::vector<Rational>> rows;
    std::vector<Rational> bounds;
    const auto constrain = [&](std::size_t x, std::int64_t sign, std::int64_t t, std::int64_t g, std::int64_t bound) {
        std::vector<Rational> row;
        for (std::size_t i = 0; i < n; ++i) {
            row.push_back(Rational::from_int((x & bit(i)) != 0 ? sign : 0));
        }
        row.push_back(Rational::from_int(t));
        row.push_back(Rational::from_int(g));
        rows.push_back(std::move(row));
        bounds.push_back(Rational::from_int(bound));
    };
    const auto variables = std::views::iota(std::size_t{0}, n);
    for (std::size_t x = 0; x < f.points(); ++x) {
        if (value(x)) {
            if (std::ranges::none_of(variables, [&](std::size_t i) { return (x & bit(i)) != 0 && value(x ^ bit(i)); })) {
                constrain(x, -1, 1, 0, 0);
            }
        } else if (std::ranges::all_of(variables, [&](std::size_t i) { return (x & bit(i)) != 0 || value(x | bit(i)); })) {
            constrain(x, 1, -1, 1, 0);
        }
    }
    for (const std::size_t i : variables) {
        constrain(bit(i), 1, 0, 0, 1);
    }
    constrain(0, 0, 0, 1, 1);
    std::vector<Rational> goal(n + 2, Rational::from_int(0));
    goal.back() = Rational::from_int(1);
    return maximize(rows, bounds, goal).and_then([&](const LpSolution& best) -> Result<std::optional<Threshold>> {
        if (best.value.numerator() <= 0) {
            return std::optional<Threshold>{};
        }
        constexpr std::int64_t kMost = std::int64_t{1} << 53;
        std::int64_t scale = 1;
        for (const Rational& r : best.solution) {
            const std::int64_t factor = r.denominator() / std::gcd(scale, r.denominator());
            if (scale > kMost / factor) {
                return make_error<std::optional<Threshold>>(MathError::overflow);
            }
            scale *= factor;
        }
        const auto whole = [&](const Rational& r) { return r.numerator() * (scale / r.denominator()); };
        // No scaled weight is above the scale; the threshold is at most the sum of the weights, but
        // for a function that is false everywhere.
        Threshold out;
        std::int64_t sum = 0;
        for (std::size_t i = 0; i < n; ++i) {
            out.weights.push_back(whole(best.solution.at(i)));
            sum += out.weights.back();
        }
        out.threshold = f.count() == 0 ? sum + 1 : whole(best.solution.at(n));
        for (std::size_t i = 0; i < n; ++i) {
            if ((flipped & bit(i)) != 0) {  // w (1 - x)
                out.threshold -= out.weights[i];
                out.weights[i] = -out.weights[i];
            }
        }
        const std::int64_t common = std::ranges::fold_left(out.weights, out.threshold, [](std::int64_t a, std::int64_t b) { return std::gcd(a, b); });
        if (common > 1) {
            out.threshold /= common;
            std::ranges::for_each(out.weights, [&](std::int64_t& w) { w /= common; });
        }
        return std::optional{std::move(out)};
    });
}

auto least_model(std::size_t variables, std::span<const HornClause> clauses)
    -> Result<std::optional<std::vector<bool>>> {
    if (variables > std::size_t{1} << 22) {
        return make_error<std::optional<std::vector<bool>>>(MathError::overflow);
    }
    std::vector<std::size_t> missing;                         // unproved propositions in each body
    std::vector<std::vector<std::size_t>> uses(variables);    // the clauses with it in the body
    std::vector<bool> known(variables);
    std::vector<std::size_t> agenda;
    bool contradiction = false;
    const auto conclude = [&](const HornClause& c) {
        if (!c.head) {
            contradiction = true;
        } else if (!known.at(*c.head)) {
            known.at(*c.head) = true;
            agenda.push_back(*c.head);
        }
    };
    for (std::size_t c = 0; c < clauses.size(); ++c) {
        const auto& [body, head] = clauses[c];
        if (std::ranges::any_of(body, [&](std::size_t v) { return v >= variables; }) || (head && *head >= variables)) {
            return make_error<std::optional<std::vector<bool>>>(MathError::domain_error);
        }
        for (const std::size_t v : body) {
            uses.at(v).push_back(c);
        }
        missing.push_back(body.size());
        if (body.empty()) {
            conclude(clauses[c]);
        }
    }
    while (!agenda.empty() && !contradiction) {
        const std::size_t v = agenda.back();
        agenda.pop_back();
        for (const std::size_t c : uses.at(v)) {
            if (--missing.at(c) == 0) {
                conclude(clauses[c]);
            }
        }
    }
    return contradiction ? std::optional<std::vector<bool>>{} : std::optional{std::move(known)};
}

// ---- Covers ------------------------------------------------------------------------------------

auto table_of(std::size_t variables, std::span<const Cube> cubes) -> Result<TruthTable> {
    return TruthTable::make(variables).and_then([&](TruthTable t) -> Result<TruthTable> {
        for (const Cube& c : cubes) {
            if (c.care >= t.points() || (c.value & ~c.care) != 0) {
                return make_error<TruthTable>(MathError::domain_error);
            }
        }
        for (std::size_t x = 0; x < t.points(); ++x) {
            t.set(x, std::ranges::any_of(cubes, [&](const Cube& c) { return covers(c, x); }));
        }
        return t;
    });
}

auto prime_implicants(const TruthTable& f) -> Result<std::vector<Cube>> {
    const std::size_t n = f.variables();
    if (n > 12) {
        return make_error<std::vector<Cube>>(MathError::overflow);
    }
    // A cube is a number in base 3 with the digit 2 for a free variable.
    std::vector<std::size_t> power(n + 1, 1);
    for (std::size_t i = 1; i <= n; ++i) {
        power[i] = 3 * power.at(i - 1);
    }
    std::vector<bool> inside(power[n]);
    std::vector<Cube> primes;
    for (std::size_t c = 0; c < inside.size(); ++c) {
        Cube cube;
        std::optional<std::size_t> free;
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t digit = c / power[i] % 3;
            cube.care |= digit < 2 ? 1U << i : 0;
            cube.value |= digit == 1 ? 1U << i : 0;
            free = digit == 2 ? std::optional{power[i]} : free;
        }
        inside[c] = free ? inside.at(c - *free) && inside.at(c - 2 * *free) : f.at(cube.value);
        if (inside[c]) {
            primes.push_back(cube);
        }
    }
    std::erase_if(primes, [&](const Cube& cube) {  // those that stay inside with one variable less
        std::size_t c = 0;
        for (std::size_t i = 0; i < n; ++i) {
            c += power[i] * ((cube.care >> i & 1) == 0 ? 2 : cube.value >> i & 1);
        }
        return std::ranges::any_of(std::views::iota(std::size_t{0}, n), [&](std::size_t i) {
            return (cube.care >> i & 1) != 0 && inside.at(c + power[i] * (2 - (cube.value >> i & 1)));
        });
    });
    std::ranges::sort(primes);
    return primes;
}

namespace {

// Branch and bound for a cheapest set of cubes that covers all points.
class CoverSearch {
public:
    CoverSearch(std::vector<Cube> cubes, const std::vector<std::size_t>& points, std::size_t budget)
        : cubes_(std::move(cubes)), at_point_(points.size()), in_cube_(cubes_.size()),
          covered_(points.size()), banned_(cubes_.size()), budget_(budget) {
        for (std::size_t c = 0; c < cubes_.size(); ++c) {
            for (std::size_t p = 0; p < points.size(); ++p) {
                if (covers(cubes_[c], points[p])) {
                    at_point_[p].push_back(c);
                    in_cube_[c].push_back(p);
                }
            }
        }
    }
    auto run() -> Result<std::vector<Cube>> {
        descend({0, 0});
        if (budget_ == 0) {
            return make_error<std::vector<Cube>>(MathError::not_converged);
        }
        auto out = best_ | std::views::transform([&](std::size_t c) { return cubes_.at(c); }) | std::ranges::to<std::vector<Cube>>();
        std::ranges::sort(out);
        return out;
    }

private:
    using Cost = std::pair<std::size_t, std::size_t>;  // cubes, literals
    [[nodiscard]] auto allowed(std::size_t point) const -> std::vector<std::size_t> {
        return at_point_.at(point) | std::views::filter([&](std::size_t c) { return !banned_.at(c); }) |
               std::ranges::to<std::vector<std::size_t>>();
    }
    auto descend(Cost cost) -> void {
        if (budget_ == 0 || --budget_ == 0) {
            return;
        }
        // Points no two of which share a cube need a cube each. The point with the fewest cubes is
        // where to branch.
        std::vector<bool> touched(cubes_.size());
        std::size_t separate = 0;
        std::optional<std::size_t> branch;
        std::size_t fewest = std::numeric_limits<std::size_t>::max();
        for (std::size_t p = 0; p < covered_.size(); ++p) {
            if (covered_[p] > 0) {
                continue;
            }
            const auto open = allowed(p);
            if (open.size() < fewest) {
                fewest = open.size();
                branch = p;
            }
            if (std::ranges::none_of(open, [&](std::size_t c) { return touched.at(c); })) {
                ++separate;
                std::ranges::for_each(open, [&](std::size_t c) { touched.at(c) = true; });
            }
        }
        if (cost_ && Cost{cost.first + separate, cost.second} >= *cost_) {
            return;
        }
        if (!branch) {
            cost_ = cost;
            best_ = chosen_;
            return;
        }
        std::vector<std::size_t> open = allowed(*branch);
        std::ranges::stable_sort(open, std::greater{}, [&](std::size_t c) {
            return std::ranges::count_if(in_cube_.at(c), [&](std::size_t p) { return covered_.at(p) == 0; });
        });
        for (const std::size_t c : open) {
            chosen_.push_back(c);
            std::ranges::for_each(in_cube_[c], [&](std::size_t p) { ++covered_.at(p); });
            descend({cost.first + 1, cost.second + static_cast<std::size_t>(std::popcount(cubes_[c].care))});
            std::ranges::for_each(in_cube_[c], [&](std::size_t p) { --covered_.at(p); });
            chosen_.pop_back();
            banned_[c] = true;  // the covers with it have been seen
        }
        std::ranges::for_each(open, [&](std::size_t c) { banned_.at(c) = false; });
    }

    std::vector<Cube> cubes_;
    std::vector<std::vector<std::size_t>> at_point_;
    std::vector<std::vector<std::size_t>> in_cube_;
    std::vector<std::size_t> covered_;
    std::vector<bool> banned_;
    std::size_t budget_;
    std::vector<std::size_t> chosen_;
    std::vector<std::size_t> best_;
    std::optional<Cost> cost_;
};

}  // namespace

auto minimal_cover(const TruthTable& f, const TruthTable& free, std::size_t budget) -> Result<std::vector<Cube>> {
    return combine(Operation::either, f, free).and_then(prime_implicants).and_then([&](std::vector<Cube> primes) {
        const auto points = std::views::iota(std::size_t{0}, f.points()) |
                            std::views::filter([&](std::size_t x) { return f.at(x) && !free.at(x); }) |
                            std::ranges::to<std::vector<std::size_t>>();
        return CoverSearch(std::move(primes), points, budget).run();
    });
}
auto minimal_cover(const TruthTable& f, std::size_t budget) -> Result<std::vector<Cube>> {
    return TruthTable::make(f.variables()).and_then([&](const TruthTable& none) { return minimal_cover(f, none, budget); });
}

// ---- Chains ------------------------------------------------------------------------------------

auto evaluate(const Chain& chain) -> Result<TruthTable> {
    const std::size_t n = chain.variables;
    return TruthTable::make(n).and_then([&](TruthTable t) -> Result<TruthTable> {
        for (std::size_t i = 0; i < chain.steps.size(); ++i) {
            if (std::max(chain.steps[i].first, chain.steps[i].second) >= n + i) {
                return make_error<TruthTable>(MathError::domain_error);
            }
        }
        if (chain.output && *chain.output >= n + chain.steps.size()) {
            return make_error<TruthTable>(MathError::domain_error);
        }
        for (std::size_t x = 0; x < t.points(); ++x) {
            std::vector<bool> line;
            for (std::size_t i = 0; i < n; ++i) {
                line.push_back((x & bit(i)) != 0);
            }
            for (const auto& [op, first, second] : chain.steps) {
                line.push_back(apply(op, line.at(first), line.at(second)));
            }
            t.set(x, chain.negated != (chain.output && line.at(*chain.output)));
        }
        return t;
    });
}

namespace {

// Chains of functions that are false at 0: that is enough, because a gate can complement its inputs
// itself. Steps that do not use the one before them come in ascending order.
class ChainSearch {
public:
    ChainSearch(const TruthTable& f, std::uint64_t goal, std::uint64_t all, std::size_t budget)
        : goal_(goal), all_(all), budget_(budget) {
        for (std::size_t i = 0; i < f.variables(); ++i) {
            if (depends_on(f, i)) {
                std::uint64_t value = 0;
                for (std::size_t x = 0; x < f.points(); ++x) {
                    value |= (x & bit(i)) != 0 ? std::uint64_t{1} << x : 0;
                }
                lines_.push_back({.value = value, .number = i});
            }
        }
        unused_ = lines_.size();
        next_ = f.variables();
    }
    // The steps, once `length` is enough.
    auto run() -> Result<std::vector<Chain::Step>> {
        for (std::size_t length = lines_.size() - 1;; ++length) {
            if (extend(length, {})) {
                return steps_;
            }
            if (budget_ == 0) {
                return make_error<std::vector<Chain::Step>>(MathError::not_converged);
            }
        }
    }

private:
    struct Line {
        std::uint64_t value{};
        std::size_t number{};
        std::size_t uses = 0;
    };
    using Key = std::tuple<std::size_t, std::size_t, std::size_t>;

    auto extend(std::size_t length, Key last) -> bool {
        using enum Operation;
        constexpr std::array kGates{both, greater, less, exclusive_or, either};
        if (length == 0) {
            return lines_.back().value == goal_;
        }
        const std::size_t count = lines_.size();
        for (std::size_t j = 1; j < count; ++j) {
            const bool fresh = !steps_.empty() && j + 1 == count;  // uses the step before
            for (std::size_t i = 0; i < j; ++i) {
                // Every line but the last has to be used, and a step uses at most two of them.
                const std::size_t unused = unused_ + 1 - (lines_[i].uses == 0 ? 1 : 0) - (lines_[j].uses == 0 ? 1 : 0);
                if (unused > length) {
                    continue;
                }
                const std::uint64_t a = lines_[i].value;
                const std::uint64_t b = lines_[j].value;
                const std::array<std::uint64_t, 5> values{a & b, a & ~b & all_, ~a & b & all_, a ^ b, a | b};
                for (std::size_t g = 0; g < kGates.size(); ++g) {
                    const Key key{j, i, g};
                    if ((!fresh && key < last) || (length == 1 && values[g] != goal_)) {
                        continue;
                    }
                    if (budget_ == 0 || --budget_ == 0) {
                        return false;
                    }
                    if (values[g] == 0 || std::ranges::contains(lines_, values[g], &Line::value)) {
                        continue;
                    }
                    steps_.push_back({.op = kGates[g], .first = lines_[i].number, .second = lines_[j].number});
                    const std::size_t old = std::exchange(unused_, unused);
                    ++lines_[i].uses;
                    ++lines_[j].uses;
                    lines_.push_back({.value = values[g], .number = next_++});
                    if (extend(length - 1, key)) {
                        return true;
                    }
                    lines_.pop_back();
                    --next_;
                    --lines_[i].uses;
                    --lines_[j].uses;
                    unused_ = old;
                    steps_.pop_back();
                }
            }
        }
        return false;
    }

    std::uint64_t goal_;
    std::uint64_t all_;
    std::size_t budget_;
    std::vector<Line> lines_;
    std::vector<Chain::Step> steps_;
    std::size_t unused_ = 0;  // lines without a use
    std::size_t next_ = 0;
};

}  // namespace

auto optimum_chain(const TruthTable& f, std::size_t budget) -> Result<Chain> {
    const std::size_t n = f.variables();
    if (n > 6) {
        return make_error<Chain>(MathError::not_implemented);
    }
    const std::uint64_t all = ~std::uint64_t{0} >> (64 - f.points());
    std::uint64_t goal = 0;
    for (std::size_t x = 0; x < f.points(); ++x) {
        goal |= f.at(x) ? std::uint64_t{1} << x : 0;
    }
    Chain chain{.variables = n, .steps = {}, .output = std::nullopt, .negated = f.at(0)};
    goal ^= chain.negated ? all : 0;
    if (goal == 0) {
        return chain;
    }
    return ChainSearch(f, goal, all, budget).run().transform([&](std::vector<Chain::Step> steps) {
        const auto variables = std::views::iota(std::size_t{0}, n);
        chain.output = steps.empty() ? *std::ranges::find_if(variables, [&](std::size_t i) { return depends_on(f, i); })
                                     : n + steps.size() - 1;
        chain.steps = std::move(steps);
        return chain;
    });
}

}  // namespace nimblecas::boolean
