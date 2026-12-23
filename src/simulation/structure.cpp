// Structural analysis: matching, Pantelides index reduction, dummy derivatives, block lower
// triangular form and tearing.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simulation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.tape;
import nimblecas.graph;

namespace nimblecas::sim {

namespace {

using detail::fail;
using detail::symbols;
using detail::Values;

auto order_of(const std::string& symbol) -> std::size_t {
    return symbol.size() - std::min(symbol.find('\''), symbol.size());
}

auto base_of(const std::string& symbol) -> std::string {
    return symbol.substr(0, symbol.find('\''));
}

auto primed(const std::string& base, std::size_t order) -> std::string {
    return base + std::string(order, '\'');
}

// Kuhn's augmenting path: gives equation e a variable of its own, moving others as needed.
auto augment(std::size_t e, const std::vector<std::vector<std::size_t>>& uses,
             std::vector<std::optional<std::size_t>>& owner, std::vector<char>& seen_variable,
             std::vector<char>& seen_equation) -> bool {
    seen_equation.at(e) = 1;
    for (const std::size_t v : uses.at(e)) {
        if (seen_variable.at(v) != 0) {
            continue;
        }
        seen_variable[v] = 1;
        if (!owner.at(v) || augment(*owner[v], uses, owner, seen_variable, seen_equation)) {
            owner[v] = e;
            return true;
        }
    }
    return false;
}

auto time_derivative(const Expr& e, const std::set<std::string>& variables) -> Result<Expr> {
    std::set<std::string> used;
    symbols(e, used);
    std::vector<Expr> terms;
    return detail::each(used,
                        [&](const std::string& s) -> Result<void> {
                            const bool moving = variables.contains(base_of(s));
                            if (!moving && s != "time") {
                                return {};
                            }
                            return differentiate(e, s).transform([&](const Expr& d) {
                                terms.push_back(moving ? d.mul(Expr::symbol(s + "'")) : d);
                            });
                        })
        .and_then([&] { return simplify(Expr::sum(std::move(terms))); });
}

using detail::about;
using detail::each;

// The equations with the derivatives taken so far, and what each one uses.
struct Reduction {
    std::vector<std::string> names;  // sorted
    std::set<std::string> moving;
    std::unordered_map<std::string, std::size_t> variable;
    std::size_t originals = 0;
    std::vector<Equation> equations;
    std::vector<std::map<std::size_t, std::size_t>> appears;  // variable -> highest order
    std::vector<std::size_t> highest;
    std::vector<std::optional<std::size_t>> next_of;  // the derivative of an equation
    std::vector<std::optional<std::size_t>> owner;    // the equation matched to a variable
    std::size_t budget = 0;
    std::vector<std::vector<std::size_t>> chains;  // each original equation and its derivatives
    std::vector<std::size_t> dummies;
    std::vector<Choice> choices;  // the equations still numbered as here
};

auto note(Reduction& r, std::size_t e) -> void {
    std::set<std::string> used;
    symbols(r.equations.at(e).residual, used);
    for (const auto& s : used) {
        const auto found = r.variable.find(base_of(s));
        if (found != r.variable.end()) {
            auto& order = r.appears.at(e)[found->second];
            order = std::max(order, order_of(s));
        }
    }
}

auto start(const FlatModel& flat) -> Reduction {
    Reduction r;
    r.names = flat.variables;
    std::ranges::sort(r.names);
    r.moving.insert(r.names.begin(), r.names.end());
    for (std::size_t i = 0; i < r.names.size(); ++i) {
        r.variable.emplace(r.names[i], i);
    }
    r.originals = flat.equations.size();
    r.equations = flat.equations;
    r.appears.resize(r.originals);
    r.highest.assign(r.names.size(), 0);
    r.next_of.resize(r.originals);
    r.owner.resize(r.names.size());
    r.budget = 6 * r.originals + 20;
    r.dummies.assign(r.names.size(), 0);
    for (std::size_t e = 0; e < r.originals; ++e) {
        note(r, e);
        for (const auto& [v, order] : r.appears[e]) {
            r.highest[v] = std::max(r.highest[v], order);
        }
    }
    return r;
}

// Every equation must be able to have a variable of its own, whatever the derivative.
auto square(const Reduction& r) -> Checked<void> {
    const std::size_t n = r.names.size();
    std::vector<std::vector<std::size_t>> uses(r.originals);
    for (std::size_t e = 0; e < r.originals; ++e) {
        for (const auto& [v, order] : r.appears[e]) {
            uses[e].push_back(v);
        }
    }
    std::vector<std::optional<std::size_t>> owner(n);
    for (std::size_t e = 0; e < r.originals; ++e) {
        std::vector<char> seen_v(n, 0);
        std::vector<char> seen_e(r.originals, 0);
        if (!augment(e, uses, owner, seen_v, seen_e)) {
            return fail(MathError::domain_error,
                        "overdetermined: no variable is left for an equation of " +
                            r.equations[e].origin);
        }
    }
    for (std::size_t v = 0; v < n; ++v) {
        if (!owner[v]) {
            return fail(MathError::domain_error,
                        "underdetermined: nothing determines " + r.names[v]);
        }
    }
    return {};
}

auto differentiate_equation(Reduction& r, std::size_t i, std::size_t cause) -> Checked<void> {
    if (r.budget == 0) {
        return fail(MathError::domain_error,
                    "structurally singular: the equations of " + r.equations[cause].origin +
                        " cannot be made to determine their variables");
    }
    --r.budget;
    return time_derivative(r.equations[i].residual, r.moving)
        .transform_error(about("cannot differentiate an equation of " + r.equations[i].origin))
        .transform([&](Expr d) {
            r.next_of.at(i) = r.equations.size();
            r.equations.push_back({.residual = std::move(d), .origin = r.equations[i].origin});
            r.appears.emplace_back();
            r.next_of.emplace_back();
            note(r, r.equations.size() - 1);
        });
}

// Pantelides for one equation: match it to a highest derivative, differentiating until it can be.
auto place(Reduction& r, std::size_t first) -> Checked<void> {
    const std::size_t n = r.names.size();
    std::size_t e = first;
    Checked<void> grown;
    while (grown) {
        std::vector<std::vector<std::size_t>> uses(r.equations.size());
        for (std::size_t i = 0; i < r.equations.size(); ++i) {
            for (const auto& [v, order] : r.appears[i]) {
                if (order == r.highest[v]) {
                    uses[i].push_back(v);
                }
            }
        }
        std::vector<char> seen_v(n, 0);
        std::vector<char> seen_e(r.equations.size(), 0);
        if (augment(e, uses, r.owner, seen_v, seen_e)) {
            return {};
        }
        for (std::size_t v = 0; v < n; ++v) {
            r.highest[v] += seen_v[v] != 0 ? 1 : 0;
        }
        std::vector<std::size_t> coloured;
        for (std::size_t i = 0; i < seen_e.size(); ++i) {
            if (seen_e[i] != 0) {
                coloured.push_back(i);
            }
        }
        grown = each(coloured, [&](std::size_t i) { return differentiate_equation(r, i, first); })
                    .transform([&] {
                        for (std::size_t v = 0; v < n; ++v) {
                            if (seen_v[v] != 0 && r.owner[v]) {
                                r.owner[v] = r.next_of.at(*r.owner[v]);
                            }
                        }
                        e = *r.next_of.at(e);
                    });
    }
    return grown;
}

// Values at which the dummy derivatives are chosen.
auto trial_values(const FlatModel& flat, const Reduction& r, const std::optional<Values>& current)
    -> Values {
    // During a run every value is known, and finding first values again costs much.
    auto at = current ? *current : detail::first_values(flat);
    for (std::size_t v = 0; v < r.names.size(); ++v) {
        for (std::size_t k = 0; k <= r.highest[v]; ++k) {
            at.emplace(primed(r.names[v], k), 0.0);
        }
    }
    return at;
}

// The columns of the largest pivots.
auto largest(std::vector<std::vector<double>> jacobian) -> std::vector<std::size_t> {
    const std::size_t rows = jacobian.size();
    std::vector<std::size_t> chosen;
    std::vector<char> used(rows, 0);
    while (chosen.size() < rows) {
        std::size_t pivot = rows;
        std::size_t column = 0;
        double best = 1e-12;
        for (std::size_t r = 0; r < rows; ++r) {
            if (used[r] != 0) {
                continue;
            }
            std::size_t c = 0;
            for (const double v : jacobian[r]) {
                if (std::abs(v) > best) {
                    best = std::abs(v);
                    pivot = r;
                    column = c;
                }
                ++c;
            }
        }
        if (pivot == rows) {
            break;
        }
        used[pivot] = 1;
        chosen.push_back(column);
        for (std::size_t r = 0; r < rows; ++r) {
            if (used[r] == 0) {
                const double f = jacobian[r].at(column) / jacobian[pivot].at(column);
                std::ranges::transform(jacobian[r], jacobian[pivot], jacobian[r].begin(),
                                       [f](double a, double b) { return a - f * b; });
            }
        }
    }
    return chosen;
}

// Columns of the Jacobian that are independent, in the order of preference.
auto independent(std::vector<std::vector<double>> jacobian, std::size_t columns)
    -> std::vector<std::size_t> {
    const std::size_t rows = jacobian.size();
    std::vector<std::size_t> chosen;
    std::vector<char> used(rows, 0);
    for (std::size_t c = 0; c < columns && chosen.size() < rows; ++c) {
        std::size_t pivot = rows;
        double best = 1e-9;
        for (std::size_t r = 0; r < rows; ++r) {
            if (used[r] == 0 && std::abs(jacobian[r].at(c)) > best) {
                best = std::abs(jacobian[r].at(c));
                pivot = r;
            }
        }
        if (pivot == rows) {
            continue;
        }
        used[pivot] = 1;
        chosen.push_back(c);
        for (std::size_t r = 0; r < rows; ++r) {
            if (used[r] == 0) {
                const double f = jacobian[r].at(c) / jacobian[pivot].at(c);
                std::ranges::transform(jacobian[r], jacobian[pivot], jacobian[r].begin(),
                                       [f](double a, double b) { return a - f * b; });
            }
        }
    }
    return chosen;
}

// Dummy derivatives, level by level from the most differentiated equations.
auto choose_dummies(const FlatModel& flat, Reduction& r, const std::optional<Values>& current)
    -> Checked<void> {
    for (std::size_t e = 0; e < r.originals; ++e) {
        std::vector<std::size_t> chain{e};
        while (r.next_of.at(chain.back())) {
            chain.push_back(*r.next_of.at(chain.back()));
        }
        r.chains.push_back(std::move(chain));
    }
    const auto at_values = trial_values(flat, r, current);
    const auto& at = at_values;
    std::set<std::string> wanted;  // variables with initial conditions: kept as states if possible
    for (const auto& [k, v] : flat.initial) {
        wanted.insert(k);
    }
    std::vector<std::size_t> candidates(r.names.size());
    std::ranges::iota(candidates, std::size_t{0});
    std::vector<std::string> symbols_known;
    std::vector<double> in;
    for (const auto& [name, value] : at) {
        symbols_known.push_back(name);
        in.push_back(value);
    }
    tape::Builder builder(symbols_known);
    Checked<void> out;
    for (std::size_t level = 0; out; ++level) {
        std::vector<std::size_t> rows;  // equations differentiated more than `level` times
        for (const auto& chain : r.chains) {
            if (chain.size() > level + 1) {
                rows.push_back(chain.at(chain.size() - 1 - level));
            }
        }
        if (rows.empty()) {
            break;
        }
        std::vector<std::size_t> columns;
        std::ranges::copy_if(candidates, std::back_inserter(columns),
                             [&](std::size_t v) { return r.highest[v] > level; });
        // Variables without an initial condition first.
        std::ranges::stable_sort(columns, {}, [&](std::size_t v) {
            return wanted.contains(primed(r.names[v], r.highest[v] - level - 1)) ? 1 : 0;
        });
        std::vector<std::vector<double>> jacobian;
        // Derivatives on the compiled form: the symbolic ones cost much more.
        out = each(rows, [&](std::size_t row) {
            std::vector<double> line;
            const auto what =
                about("cannot differentiate an equation of " + r.equations[row].origin);
            return builder.compile(r.equations[row].residual)
                .transform_error(what)
                .and_then([&](tape::Node residual) {
                    return each(columns, [&](std::size_t v) {
                        return builder.named(primed(r.names[v], r.highest[v] - level))
                            .and_then([&](tape::Node by) {
                                return builder.derivative(residual, by);
                            })
                            .transform_error(what)
                            .transform([&](tape::Node d) {
                                line.push_back(builder.evaluate(d, in).value_or(0.0));
                            });
                    });
                })
                .transform([&] { jacobian.push_back(std::move(line)); });
        });
        out = std::move(out).and_then([&]() -> Checked<void> {
            const auto picked = current
                                    ? largest(std::move(jacobian))
                                    : independent(std::move(jacobian), columns.size());
            if (picked.size() != rows.size()) {
                return fail(MathError::domain_error, "singular at the start: the constraints of " +
                                                         r.equations[rows.front()].origin +
                                                         " do not determine enough derivatives");
            }
            Choice choice{.equations = rows, .candidates = {}, .chosen = {}};
            for (const std::size_t v : columns) {
                choice.candidates.push_back(primed(r.names[v], r.highest[v] - level));
            }
            for (const std::size_t c : picked) {
                choice.chosen.push_back(choice.candidates.at(c));
            }
            r.choices.push_back(std::move(choice));
            candidates.clear();
            for (const std::size_t c : picked) {
                candidates.push_back(columns[c]);
                ++r.dummies[columns[c]];
            }
            return {};
        });
    }
    return out;
}

// States, unknowns and the system of equations.
auto assemble(const Reduction& r) -> Checked<Structure> {
    Structure out;
    std::unordered_map<std::size_t, std::size_t> position;
    for (const auto& chain : r.chains) {
        out.differentiations.push_back(chain.size() - 1);
        out.index = std::max(out.index, chain.size());
        for (const std::size_t e : chain) {
            position.emplace(e, out.system.size());
            out.system.push_back(r.equations[e]);
        }
    }
    out.choices = r.choices;
    for (auto& choice : out.choices) {
        for (auto& e : choice.equations) {
            e = position.at(e);
        }
    }
    if (std::ranges::all_of(out.differentiations, [](std::size_t c) { return c == 0; })) {
        // Index 1 when some equation holds no derivative.
        out.index = std::ranges::all_of(r.appears,
                                        [](const auto& m) {
                                            return std::ranges::any_of(
                                                m, [](const auto& p) { return p.second > 0; });
                                        })
                        ? 0
                        : 1;
    }
    for (std::size_t v = 0; v < r.names.size(); ++v) {
        const std::size_t states = r.highest[v] - r.dummies[v];
        for (std::size_t k = 0; k <= r.highest[v]; ++k) {
            (k < states ? out.states : out.unknowns).push_back(primed(r.names[v], k));
        }
    }
    if (out.system.size() != out.unknowns.size()) {
        return fail(MathError::domain_error, "the reduced system is not square");
    }
    return out;
}

// Whatever has one unknown left is solved; when nothing has, the busiest unknown is torn.
auto tear(const Structure& s, Block& block) -> void {
    std::set<std::string> open(block.unknowns.begin(), block.unknowns.end());
    std::vector<std::set<std::string>> left;
    for (const std::size_t e : block.equations) {
        std::set<std::string> used;
        symbols(s.system[e].residual, used);
        std::set<std::string> mine;
        std::ranges::set_intersection(used, open, std::inserter(mine, mine.end()));
        left.push_back(std::move(mine));
    }
    const auto know = [&](const std::string& v) {
        open.erase(v);
        for (auto& l : left) {
            l.erase(v);
        }
    };
    while (!open.empty()) {
        const auto one = std::ranges::find_if(left, [](const auto& l) { return l.size() == 1; });
        if (one != left.end()) {
            const auto v = *one->begin();
            left.erase(one);
            know(v);
            continue;
        }
        const auto busiest = std::ranges::max_element(open, {}, [&](const std::string& v) {
            return std::ranges::count_if(left, [&](const auto& l) { return l.contains(v); });
        });
        const auto v = *busiest;
        block.tearing.push_back(v);
        know(v);
    }
}

// Block lower triangular form: match, then strongly connected components.
auto order(Structure out) -> Checked<Structure> {
    const std::size_t size = out.system.size();
    std::unordered_map<std::string, std::size_t> column;
    for (std::size_t i = 0; i < size; ++i) {
        column.emplace(out.unknowns[i], i);
    }
    std::vector<std::vector<std::size_t>> uses(size);
    for (std::size_t e = 0; e < size; ++e) {
        std::set<std::string> used;
        symbols(out.system[e].residual, used);
        for (const auto& s : used) {
            const auto found = column.find(s);
            if (found != column.end()) {
                uses[e].push_back(found->second);
            }
        }
    }
    std::vector<std::optional<std::size_t>> solved_by(size);
    for (std::size_t e = 0; e < size; ++e) {
        std::vector<char> seen_v(size, 0);
        std::vector<char> seen_e(size, 0);
        if (!augment(e, uses, solved_by, seen_v, seen_e)) {
            return fail(MathError::domain_error,
                        "structurally singular at an equation of " + out.system[e].origin);
        }
    }
    std::vector<std::size_t> unknown_of(size);
    for (std::size_t v = 0; v < size; ++v) {
        unknown_of.at(*solved_by[v]) = v;  // every unknown is matched: square and all placed
    }
    std::vector<Edge> edges;
    for (std::size_t e = 0; e < size; ++e) {
        for (const std::size_t v : uses[e]) {
            if (*solved_by[v] != e) {
                edges.push_back({.from = *solved_by[v], .to = e});
            }
        }
    }
    return Graph::make(size, std::move(edges), Directedness::directed)
        .and_then([](const Graph& g) { return strongly_connected_components(g); })
        .transform_error(about("the model is too large"))
        .transform([&](const Components& parts) {
            out.blocks.resize(parts.count);
            for (std::size_t e = 0; e < size; ++e) {
                auto& block = out.blocks.at(parts.label[e]);
                block.equations.push_back(e);
                block.unknowns.push_back(out.unknowns[unknown_of[e]]);
            }
            for (auto& block : out.blocks) {
                tear(out, block);
            }
            return std::move(out);
        });
}

}  // namespace

namespace detail {

auto first_values(const FlatModel& flat) -> Values {
    Values at{{"time", 0.0}};
    const auto put = [&](const std::vector<std::pair<std::string, double>>& list) {
        for (const auto& [k, v] : list) {
            at.insert_or_assign(k, v);
        }
    };
    put(flat.parameters);
    put(flat.discrete);
    put(flat.guesses);
    put(flat.initial);
    std::vector<std::set<std::string>> open;
    for (const auto& equation : flat.equations) {
        std::set<std::string> used;
        symbols(equation.residual, used);
        open.push_back(std::move(used));
    }
    bool moved = true;
    while (moved) {
        moved = false;
        auto equation = flat.equations.begin();
        for (auto& used : open) {
            std::erase_if(used, [&](const std::string& n) { return at.contains(n); });
            const auto& residual = (equation++)->residual;
            if (used.size() != 1) {
                continue;
            }
            const auto name = *used.begin();
            // In place: a copy of all the values for every equation costs much.
            const auto value_with = [&](double x) {
                at.insert_or_assign(name, x);
                return eval_double(residual, at);
            };
            const auto zero = value_with(0.0);
            const auto one = value_with(1.0);
            const auto two = value_with(2.0);
            at.erase(name);
            if (!zero || !one || !two) {
                continue;
            }
            const double slope = *one - *zero;
            if (std::abs(slope) < 1e-9 || std::abs(*two - *one - slope) > 1e-9 * std::abs(slope)) {
                continue;
            }
            at.emplace(name, -*zero / slope);
            moved = true;
        }
    }
    return at;
}

auto volume(std::vector<std::vector<double>> rows) -> double {
    double product = 1.0;
    std::vector<char> used(rows.size(), 0);
    const auto picked = largest(rows);
    if (picked.size() != rows.size()) {
        return 0.0;
    }
    for (const std::size_t column : picked) {
        std::size_t pivot = rows.size();
        for (std::size_t r = 0; r < rows.size(); ++r) {
            if (used[r] == 0 && (pivot == rows.size() ||
                                 std::abs(rows[r].at(column)) > std::abs(rows[pivot].at(column)))) {
                pivot = r;
            }
        }
        used.at(pivot) = 1;
        product *= std::abs(rows[pivot].at(column));
        for (std::size_t r = 0; r < rows.size(); ++r) {
            if (used[r] == 0) {
                const double f = rows[r].at(column) / rows[pivot].at(column);
                std::ranges::transform(rows[r], rows[pivot], rows[r].begin(),
                                       [f](double a, double b) { return a - f * b; });
            }
        }
    }
    return product;
}

auto analyze_at(const FlatModel& flat, const std::optional<Values>& current)
    -> Checked<Structure> {
    auto r = start(flat);
    return square(r)
        .and_then([&] {
            return each(std::views::iota(std::size_t{0}, r.originals),
                        [&](std::size_t e) { return place(r, e); });
        })
        .and_then([&] { return choose_dummies(flat, r, current); })
        .and_then([&] { return assemble(r); })
        .and_then([](Structure s) { return order(std::move(s)); });
}

}  // namespace detail

auto analyze(const FlatModel& flat) -> Checked<Structure> {
    return detail::analyze_at(flat, std::nullopt);
}

}  // namespace nimblecas::sim
