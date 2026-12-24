// Fuzz tests for nimblecas.boolean_functions (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Functions are drawn as truth tables, so that everything can be checked point by point; families
// of sets run beside std::set.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.fuzz;
import nimblecas.boolean_functions;

using namespace nimblecas;
using namespace nimblecas::boolean;

namespace {

using i64 = std::int64_t;
using Bits = std::vector<i64>;
using Indices = std::vector<std::size_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
// A function of `n` variables whose values repeat the bits.
auto table(i64 n, const Bits& bits) -> Result<TruthTable> {
    return TruthTable::make(static_cast<std::size_t>(n)).and_then([&](auto f) -> Result<TruthTable> {
        for (std::size_t x = 0; x < f.points() && !bits.empty(); ++x) {
            f.set(x, bits.at(x % bits.size()) == 1);
        }
        return f;
    });
}
auto points(const TruthTable& f) { return std::views::iota(std::size_t{0}, f.points()); }
auto every(const TruthTable& f, auto condition) -> bool { return std::ranges::all_of(points(f), condition); }
auto to_index(i64 n) -> std::size_t { return static_cast<std::size_t>(n); }

// ---- Tables and classes ------------------------------------------------------------------------

auto tables(i64 n, const Bits& a, const Bits& b, i64 op_code) -> fuzz::Verdict {
    const auto f = table(n, a);
    const auto g = table(n, b);
    if (!f || !g) { return "table gives an error"; }
    const auto op = static_cast<Operation>(op_code);
    const auto h = combine(op, *f, *g);
    if (!h) { return "combine gives an error"; }
    if (!every(*f, [&](std::size_t x) { return h->at(x) == ((op_code >> (2 * int{f->at(x)} + int{g->at(x)}) & 1) == 1) && apply(op, f->at(x), g->at(x)) == h->at(x); })) {
        return "combine";
    }
    const auto terms = algebraic_normal_form(*f);
    if (algebraic_normal_form(terms) != *f || !every(*f, [&](std::size_t x) {
            return std::ranges::count_if(points(*f), [&](std::size_t m) { return (m & x) == m && terms.at(m); }) % 2 == int{f->at(x)};
        })) {
        return "normal form";
    }
    if (TruthTable::parse(f->to_string()) != *f || complement(complement(*f)) != *f || complement(*f).count() + f->count() != f->points() || dual(dual(*f)) != *f) {
        return "text, complement or dual";
    }
    // The dual exchanges and and or.
    return zip_results(combine(Operation::both, *f, *g), table(n + 1, b)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(dual(first) == combine(Operation::either, dual(*f), dual(*g)) &&
                     !combine(op, *f, second), "De Morgan"); })).value_or(fuzz::Verdict{"combine or table gives an error"});
}
auto classes(i64 n, const Bits& bits) -> fuzz::Verdict {
    const auto f = table(n, bits);
    if (!f) { return "table gives an error"; }
    const auto pairs = [&](auto condition) { return every(*f, [&](std::size_t x) { return every(*f, [&](std::size_t y) { return condition(x, y); }); }); };
    if (is_monotone(*f) != pairs([&](std::size_t x, std::size_t y) { return (x & y) != x || f->at(x) <= f->at(y); })) {
        return "monotone";
    }
    if (is_symmetric(*f) != pairs([&](std::size_t x, std::size_t y) { return std::popcount(x) != std::popcount(y) || f->at(x) == f->at(y); })) {
        return "symmetric";
    }
    if (is_affine(*f) != pairs([&](std::size_t x, std::size_t y) { return (f->at(x) != f->at(y)) == (f->at(x ^ y) != f->at(0)); })) {
        return "affine";
    }
    if (is_horn(*f) != pairs([&](std::size_t x, std::size_t y) { return !f->at(x) || !f->at(y) || f->at(x & y); })) {
        return "Horn";
    }
    if (is_krom(*f) != pairs([&](std::size_t x, std::size_t y) {
            return !f->at(x) || !f->at(y) || every(*f, [&](std::size_t z) { return !f->at(z) || f->at((x & y) | (x & z) | (y & z)); });
        })) {
        return "Krom";
    }
    if (is_self_dual(*f) != every(*f, [&](std::size_t x) { return f->at(x) != f->at(f->points() - 1 - x); })) {
        return "self-dual";
    }
    for (std::size_t i = 0; i < f->variables(); ++i) {
        if (depends_on(*f, i) != !every(*f, [&](std::size_t x) { return f->at(x) == f->at(x ^ (std::size_t{1} << i)); })) {
            return "dependence";
        }
    }
    return holds(!depends_on(*f, f->variables()), "dependence on no variable");
}
auto symmetric(i64 n, const Bits& values) -> fuzz::Verdict {
    const auto f = TruthTable::symmetric(to_index(n), values | std::views::transform(to_index) | std::ranges::to<Indices>());
    if (!f) { return "symmetric gives an error"; }
    return holds(is_symmetric(*f) && every(*f, [&](std::size_t x) { return f->at(x) == std::ranges::contains(values, i64{std::popcount(x)}); }), "values");
}
auto weighs(const Threshold& form, const TruthTable& f) -> bool {
    return form.weights.size() == f.variables() && every(f, [&](std::size_t x) {
        i64 sum = 0;
        for (std::size_t i = 0; i < f.variables(); ++i) {
            sum += (x >> i & 1) != 0 ? form.weights.at(i) : 0;
        }
        return f.at(x) == (sum >= form.threshold);
    });
}
auto threshold(const std::vector<i64>& weights, i64 bound) -> fuzz::Verdict {
    auto f = TruthTable::make(weights.size());
    if (!f) { return "make gives an error"; }
    for (const std::size_t x : points(*f)) {
        i64 sum = 0;
        for (std::size_t i = 0; i < weights.size(); ++i) {
            sum += (x >> i & 1) != 0 ? weights[i] : 0;
        }
        f->set(x, sum >= bound);
    }
    const auto form = threshold_form(*f);
    return holds(form && *form && weighs(**form, *f), "a threshold function without weights");
}
// If f is no threshold function then some equal numbers of true and false points, with repetitions,
// have the same sum; for up to four variables two of each are enough.
auto no_threshold(i64 n, const Bits& bits) -> fuzz::Verdict {
    const auto f = table(n, bits);
    if (!f) { return "table gives an error"; }
    const auto form = threshold_form(*f);
    if (!form) { return "threshold_form gives an error"; }
    if (*form) {
        return holds(weighs(**form, *f), "wrong weights");
    }
    std::set<std::pair<std::size_t, std::size_t>> sums;
    const auto sum = [](std::size_t x, std::size_t y) { return std::pair{x & y, x | y}; };
    for (const std::size_t x : points(*f)) {
        for (const std::size_t y : points(*f)) {
            if (f->at(x) && f->at(y)) {
                sums.insert(sum(x, y));
            }
        }
    }
    return holds(!every(*f, [&](std::size_t x) { return every(*f, [&](std::size_t y) { return f->at(x) || f->at(y) || !sums.contains(sum(x, y)); }); }),
                 "weights not found");
}
auto horn_model(const std::vector<std::vector<i64>>& raw) -> fuzz::Verdict {
    constexpr std::size_t kVariables = 5;
    std::vector<HornClause> clauses;
    for (const auto& c : raw) {
        HornClause clause;
        for (const i64 v : c | std::views::drop(1)) {
            clause.body.push_back(to_index(v));
        }
        if (!c.empty() && c.front() < 5) {
            clause.head = to_index(c.front());
        }
        clauses.push_back(clause);
    }
    std::optional<std::size_t> meet;
    for (std::size_t x = 0; x < 1U << kVariables; ++x) {
        const auto is_true = [&](std::size_t v) { return (x >> v & 1) != 0; };
        if (std::ranges::all_of(clauses, [&](const HornClause& c) { return !std::ranges::all_of(c.body, is_true) || (c.head && is_true(*c.head)); })) {
            meet = meet.value_or(x) & x;
        }
    }
    const auto model = least_model(kVariables, clauses);
    if (!model) { return "least_model gives an error"; }
    const auto want = meet.transform([](std::size_t x) {
        std::vector<bool> bits;
        for (std::size_t v = 0; v < kVariables; ++v) {
            bits.push_back((x >> v & 1) != 0);
        }
        return bits;
    });
    return holds(*model == want, "not the intersection of the models");
}

// ---- Covers and chains -------------------------------------------------------------------------

auto primes(i64 n, const Bits& bits) -> fuzz::Verdict {
    const auto f = table(n, bits);
    if (!f) { return "table gives an error"; }
    std::vector<Cube> inside;
    for (std::uint32_t care = 0; care < f->points(); ++care) {
        for (std::uint32_t value = 0; value < f->points(); ++value) {
            const Cube c{.care = care, .value = value};
            if ((value & ~care) == 0 && every(*f, [&](std::size_t x) { return !covers(c, x) || f->at(x); })) {
                inside.push_back(c);
            }
        }
    }
    std::vector<Cube> want;
    std::ranges::copy_if(inside, std::back_inserter(want), [&](const Cube& c) {
        return std::ranges::none_of(inside, [&](const Cube& d) { return d != c && (d.care & c.care) == d.care && (c.value & d.care) == d.value; });
    });
    return holds(prime_implicants(*f) == want && table_of(f->variables(), want) == *f, "not the prime implicants");
}
auto cover(i64 n, const Bits& bits, const Bits& free_bits) -> fuzz::Verdict {
    const auto f = table(n, bits);
    const auto free = table(n, free_bits);
    if (!f || !free) { return "table gives an error"; }
    const auto best = minimal_cover(*f, *free);
    if (!best) {
        return "no answer";
    }
    const auto literals = [](const std::vector<Cube>& cubes) {
        return std::ranges::fold_left(cubes, 0, [](int sum, const Cube& c) { return sum + std::popcount(c.care); });
    };
    const auto fits = [&](const std::vector<Cube>& cubes) {
        return table_of(f->variables(), cubes).transform([&](const TruthTable& g) {
            return every(*f, [&](std::size_t x) { return free->at(x) || g.at(x) == f->at(x); });
        }).value_or(false);
    };
    if (!fits(*best)) {
        return "no cover";
    }
    // All smaller sets of primes, and those of the same size.
    const auto candidates = combine(Operation::either, *f, *free).and_then([&](const auto& value) { return prime_implicants(value); });
    if (!candidates) { return "combine gives an error"; }
    std::vector<Cube> chosen;
    const auto cheaper = [&](const auto& self, std::size_t from) -> bool {
        if (fits(chosen) && std::pair{chosen.size(), literals(chosen)} < std::pair{best->size(), literals(*best)}) {
            return true;
        }
        for (std::size_t i = from; i < candidates->size() && chosen.size() < best->size(); ++i) {
            chosen.push_back((*candidates)[i]);
            const bool found = self(self, i + 1);
            chosen.pop_back();
            if (found) {
                return true;
            }
        }
        return false;
    };
    return holds(!cheaper(cheaper, 0), "a cheaper cover exists");
}
auto chains(const Bits& bits, const std::vector<i64>& gates) -> fuzz::Verdict {
    // A random chain of up to four gates is a bound on the optimum of its function.
    Chain chain{.variables = 4, .steps = {}, .output = std::nullopt, .negated = !bits.empty()};
    for (const i64 g : gates) {
        const std::size_t lines = 4 + chain.steps.size();
        chain.steps.push_back({.op = static_cast<Operation>(g % 16), .first = to_index(g / 16) % lines, .second = to_index(g / 1600) % lines});
        chain.output = lines;
    }
    const auto f = evaluate(chain);
    if (!f) { return "evaluate gives an error"; }
    const auto best = optimum_chain(*f);
    if (!best || evaluate(*best) != *f || best->steps.size() > chain.steps.size()) {
        return "longer than a known chain, or another function";
    }
    std::size_t support = 0;
    for (std::size_t i = 0; i < 4; ++i) {
        support += depends_on(*f, i) ? 1 : 0;
    }
    if (best->steps.size() + 1 < support) {
        return "too short to use all variables";
    }
    chain.output = 4 + chain.steps.size();
    return holds(!evaluate(chain), "accepted a line that does not exist");
}

// ---- Decision diagrams -------------------------------------------------------------------------

auto sound(const Bdd& f) -> bool {
    std::set<std::tuple<std::size_t, std::size_t, std::size_t>> seen;
    std::vector<bool> used(f.nodes().size());
    used.at(f.root()) = true;
    const auto place = [&](std::size_t at) {
        return at < 2 ? f.variables() : static_cast<std::size_t>(std::ranges::find(f.order(), f.nodes()[at].variable) - f.order().begin());
    };
    for (std::size_t i = f.nodes().size(); i-- > 2;) {
        const auto node = f.nodes()[i];
        if (!used.at(i) || node.low == node.high || std::max(node.low, node.high) >= i || !seen.insert({node.variable, node.low, node.high}).second ||
            place(i) >= std::min(place(node.low), place(node.high))) {
            return false;
        }
        used.at(node.low) = used.at(node.high) = true;
    }
    return f.root() < 2 || f.root() + 1 == f.nodes().size();
}
auto diagrams(i64 n, const Bits& a, const Bits& b, const Bits& c, i64 op_code) -> fuzz::Verdict {
    const auto f = table(n, a);
    const auto g = table(n, b);
    const auto h = table(n, c);
    if (!f || !g || !h) { return "table gives an error"; }
    const auto op = static_cast<Operation>(op_code);
    const Bdd df = Bdd::from_table(*f);
    const Bdd dg = Bdd::from_table(*g);
    const Bdd dh = Bdd::from_table(*h);
    if (!sound(df) || df.to_table() != *f || df.size() + 2 != df.nodes().size()) {
        return "from_table";
    }
    const auto both = Bdd::apply(op, df, dg);
    if (!both || !sound(*both)) {
        return "apply";
    }
    const auto combine_result = combine(op, *f, *g);
    if (!combine_result) { return "combine gives an error"; }
    if (*both != Bdd::from_table(*combine_result)) {
        return "apply";
    }
    if (!sound(df.negated()) || df.negated() != Bdd::from_table(complement(*f))) {
        return "negated";
    }
    auto chosen = *f;
    for (const std::size_t x : points(*f)) {
        chosen.set(x, f->at(x) ? g->at(x) : h->at(x));
    }
    if (Bdd::if_then_else(df, dg, dh) != Bdd::from_table(chosen)) {
        return "if_then_else";
    }
    if (df.count_solutions() != BigInt::from_u64(f->count()) || (df == dg) != (*f == *g)) {
        return "count or equality";
    }
    return Bdd::constant(f->variables() + 1, true).transform([&](const auto& value) -> fuzz::Verdict { return holds(!Bdd::apply(op, df, value) && Bdd::constant(f->variables(), true)->root() == 1, "variables differ"); }).value_or(fuzz::Verdict{"constant gives an error"});
}
auto substitutions(i64 n, const Bits& a, const Bits& b, i64 raw, i64 set) -> fuzz::Verdict {
    const auto f = table(n, a);
    const auto g = table(n, b);
    if (!f || !g) { return "table gives an error"; }
    const auto i = to_index(raw);
    const Bdd df = Bdd::from_table(*f);
    const std::size_t mask = std::size_t{1} << i;
    if (i >= f->variables()) {
        return holds(!df.restricted(i, true) && !df.composed(i, df) && !df.exists(Indices{i}) && !Bdd::variable(f->variables(), i), "accepted no variable");
    }
    const auto changed = [&](auto value) {
        auto out = *f;
        for (const std::size_t x : points(*f)) {
            out.set(x, value(x));
        }
        return Bdd::from_table(out);
    };
    if (df.restricted(i, true) != changed([&](std::size_t x) { return f->at(x | mask); }) || df.restricted(i, false) != changed([&](std::size_t x) { return f->at(x & ~mask); })) {
        return "restricted";
    }
    if (df.composed(i, Bdd::from_table(*g)) != changed([&](std::size_t x) { return g->at(x) ? f->at(x | mask) : f->at(x & ~mask); })) {
        return "composed";
    }
    if (Bdd::variable(f->variables(), i) != changed([&](std::size_t x) { return (x & mask) != 0; })) {
        return "variable";
    }
    Indices bound;
    std::size_t bound_mask = 0;
    for (std::size_t v = 0; v < f->variables(); ++v) {
        if ((set >> v & 1) != 0) {
            bound.push_back(v);
            bound_mask |= std::size_t{1} << v;
        }
    }
    const auto same = [&](std::size_t x, std::size_t y) { return ((x ^ y) & ~bound_mask) == 0; };
    return holds(df.exists(bound) == changed([&](std::size_t x) { return !every(*f, [&](std::size_t y) { return !same(x, y) || !f->at(y); }); }) &&
                     df.for_all(bound) == changed([&](std::size_t x) { return every(*f, [&](std::size_t y) { return !same(x, y) || f->at(y); }); }), "quantifiers");
}
auto orders(i64 n, const Bits& bits, std::uint64_t seed) -> fuzz::Verdict {
    const auto f = table(n, bits);
    if (!f) { return "table gives an error"; }
    const Bdd natural = Bdd::from_table(*f);
    Indices order = natural.order() | std::ranges::to<Indices>();
    std::ranges::shuffle(order, std::mt19937_64{seed});
    const auto other = natural.reordered(order);
    if (!other || !sound(*other) || other->to_table() != *f || !std::ranges::equal(other->order(), order)) {
        return "reordered";
    }
    // The least size for a level is the number of different subfunctions that depend on it.
    if (other->reordered(natural.order()) != natural || other->count_solutions() != BigInt::from_u64(f->count())) {
        return "back again, or the count";
    }
    const Bdd sifted = other->sifted();
    return holds(sound(sifted) && sifted.to_table() == *f && sifted.size() <= other->size(), "sifted");
}
auto sums(i64 n, const Bits& bits, const std::vector<i64>& raw) -> fuzz::Verdict {
    const auto f = table(n, bits);
    if (!f) { return "table gives an error"; }
    std::vector<i64> weights = raw;
    weights.resize(f->variables(), -1);
    std::vector<double> p;
    for (const i64 w : weights) {
        p.push_back(static_cast<double>(w + 20) / 40);
    }
    std::optional<i64> best;
    double chance = 0;
    const auto weigh = [&](std::size_t x) {
        i64 sum = 0;
        for (std::size_t i = 0; i < weights.size(); ++i) {
            sum += (x >> i & 1) != 0 ? weights[i] : 0;
        }
        return sum;
    };
    const Bdd df = Bdd::from_table(*f).sifted();
    for (const std::size_t x : points(*f)) {
        std::vector<bool> point;
        double q = 1;
        for (std::size_t i = 0; i < weights.size(); ++i) {
            point.push_back((x >> i & 1) != 0);
            q *= point.back() ? p[i] : 1 - p[i];
        }
        if (df.evaluate(point) != f->at(x)) {
            return "evaluate";
        }
        if (f->at(x)) {
            best = std::max(best, std::optional{weigh(x)});
            chance += q;
        }
    }
    const auto solution = df.best_solution(weights);
    if (!solution) { return "best_solution gives an error"; }
    std::size_t at = 0;
    for (std::size_t i = 0; *solution && i < weights.size(); ++i) {
        at |= (*solution)->at(i) ? std::size_t{1} << i : 0;
    }
    return df.probability(p).transform([&](const auto& value) -> fuzz::Verdict { return holds(solution->has_value() == best.has_value() && (!best || (f->at(at) && weigh(at) == *best)) && std::abs(value - chance) < 1e-12 &&
                     !df.evaluate(std::vector<bool>(weights.size() + 1)) && !df.probability(std::vector<double>(weights.size() + 1)) &&
                     !df.best_solution(std::vector<i64>(weights.size() + 1)), "best solution or probability"); }).value_or(fuzz::Verdict{"probability gives an error"});
}

// ---- Families ----------------------------------------------------------------------------------

using Model = std::set<ElementSet>;
constexpr std::size_t kElements = 5;

auto model_of(const std::vector<i64>& masks) -> Model {
    Model m;
    for (const i64 mask : masks) {
        ElementSet s;
        for (std::size_t v = 0; v < kElements; ++v) {
            if ((mask >> v & 1) != 0) {
                s.push_back(v);
            }
        }
        m.insert(s);
    }
    return m;
}
auto family_of(const Model& m) -> Result<Family> {
    return Family::from_sets(kElements, std::vector<ElementSet>(m.begin(), m.end()));
}
auto within(const ElementSet& a, const ElementSet& b) -> bool { return std::ranges::includes(b, a); }
auto families(const std::vector<i64>& a, const std::vector<i64>& b) -> fuzz::Verdict {
    const Model f = model_of(a);
    const Model g = model_of(b);
    const auto df = family_of(f);
    const auto dg = family_of(g);
    if (!df || !dg) { return "family_of gives an error"; }
    const auto sets_result = df->sets();
    if (!sets_result) { return "sets gives an error"; }
    if (!std::ranges::equal(*sets_result, f) || df->count() != BigInt::from_u64(f.size()) || df->elements() != kElements) {
        return "sets";
    }
    // A canonical diagram: whatever has the right sets has the right nodes.
    std::set<std::tuple<std::size_t, std::size_t, std::size_t>> seen;
    for (std::size_t i = 2; i < df->nodes().size(); ++i) {
        const auto node = df->nodes()[i];
        if (node.high == 0 || std::max(node.low, node.high) >= i || !seen.insert({node.variable, node.low, node.high}).second) {
            return "nodes";
        }
    }
    if (df->size() != seen.size() || df->root() >= df->nodes().size()) {
        return "size";
    }
    const Model all = model_of(std::views::iota(i64{0}, i64{1} << kElements) | std::ranges::to<std::vector<i64>>());
    const auto check = [&](const Result<Family>& got, auto member) {
        Model want;
        std::ranges::copy_if(all, std::inserter(want, want.end()), member);
        return got && *got == family_of(want);
    };
    for (const ElementSet& s : all) {
        if (df->contains(s) != f.contains(s)) {
            return "contains";
        }
    }
    const auto some = [](const Model& m, auto condition) { return std::ranges::any_of(m, condition); };
    const auto combined = [](const ElementSet& x, const ElementSet& y, bool unite) {
        ElementSet out;
        if (unite) {
            std::ranges::set_union(x, y, std::back_inserter(out));
        } else {
            std::ranges::set_intersection(x, y, std::back_inserter(out));
        }
        return out;
    };
    if (!check(df->united(*dg), [&](const auto& s) { return f.contains(s) || g.contains(s); }) || !check(df->common(*dg), [&](const auto& s) { return f.contains(s) && g.contains(s); }) ||
        !check(df->without(*dg), [&](const auto& s) { return f.contains(s) && !g.contains(s); })) {
        return "set operations";
    }
    Model joins;
    Model meets;
    for (const auto& x : f) {
        for (const auto& y : g) {
            joins.insert(combined(x, y, true));
            meets.insert(combined(x, y, false));
        }
    }
    if (df->joined(*dg) != family_of(joins) || df->met(*dg) != family_of(meets)) {
        return "join or meet";
    }
    const auto quotient = df->divided(*dg);
    if (g.empty() ? quotient.has_value() : !check(quotient, [&](const auto& s) {
            return std::ranges::all_of(g, [&](const auto& y) { return combined(s, y, false).empty() && f.contains(combined(s, y, true)); });
        })) {
        return "quotient";
    }
    if (!check(df->not_containing(*dg), [&](const auto& s) { return f.contains(s) && !some(g, [&](const auto& y) { return within(y, s); }); }) ||
        !check(df->not_within(*dg), [&](const auto& s) { return f.contains(s) && !some(g, [&](const auto& y) { return within(s, y); }); })) {
        return "containment";
    }
    const auto hits = [&](const ElementSet& s) { return std::ranges::none_of(f, [&](const auto& x) { return combined(s, x, false).empty(); }); };
    return family_of(all).transform([&](const auto& value) -> fuzz::Verdict { return holds(check(df->minimal(), [&](const auto& s) { return f.contains(s) && !some(f, [&](const auto& y) { return y != s && within(y, s); }); }) &&
                     check(df->maximal(), [&](const auto& s) { return f.contains(s) && !some(f, [&](const auto& y) { return y != s && within(s, y); }); }) &&
                     check(df->hitting_sets(), [&](const auto& s) { return hits(s) && !some(all, [&](const auto& y) { return y != s && within(y, s) && hits(y); }); }) &&
                     Family::all_subsets(kElements) == value && Family::none(kElements) == family_of({}), "minimal, maximal or hitting sets"); }).value_or(fuzz::Verdict{"family_of gives an error"});
}

// ---- Words -------------------------------------------------------------------------------------

auto words(std::uint64_t x, std::uint64_t mask) -> fuzz::Verdict {
    const auto one = [](int i) { return std::uint64_t{1} << i; };
    std::uint64_t reversed = 0;
    std::uint64_t zipped_bits = 0;
    std::uint64_t transposed = 0;
    std::uint64_t low = 0;
    int seen = 0;
    for (int i = 0; i < 64; ++i) {
        const bool here = (x & one(i)) != 0;
        reversed |= here ? one(63 - i) : 0;
        zipped_bits |= here ? one(i < 32 ? 2 * i : 2 * (i - 32) + 1) : 0;
        transposed |= here ? one(8 * (i % 8) + i / 8) : 0;
        if ((mask & one(i)) != 0) {
            low |= here ? one(seen) : 0;
            if (select_one(mask, seen) != i) {
                return "select";
            }
            ++seen;
        }
    }
    if (reversed_bits(x) != reversed || zipped(x) != zipped_bits || unzipped(zipped_bits) != x || transposed_8x8(x) != transposed) {
        return "moves";
    }
    if (gathered(x, mask) != low || scattered(low, mask) != (x & mask) || select_one(mask, seen) || select_one(mask, -1)) {
        return "gather, scatter or select";
    }
    if (ruler(x) != std::countr_zero(x) || sideways_sum(x) != std::popcount(x)) {
        return "counts";
    }
    const auto next = next_same_weight(x);
    if (next && (*next <= x || std::popcount(*next) != std::popcount(x))) {
        return "next of the same weight";
    }
    std::uint64_t zero = 0;
    std::uint64_t less = 0;
    for (int i = 0; i < 64; i += 8) {
        zero |= (x >> i & 255) == 0 ? one(i + 7) : 0;
        less |= (x >> i & 255) < (mask >> i & 255) ? one(i + 7) : 0;
    }
    return holds(zero_bytes(x) == zero && less_bytes(x, mask) == less, "bytes");
}
auto small_words(i64 x) -> fuzz::Verdict {
    const auto u = static_cast<std::uint64_t>(x);
    std::uint64_t next = u + 1;
    while (std::popcount(next) != std::popcount(u)) {
        ++next;
    }
    return holds(next_same_weight(u) == next, "not the next one");
}
auto swaps(std::uint64_t x, std::uint64_t mask, i64 k) -> fuzz::Verdict {
    const int shift = 1 << k;
    const std::uint64_t m = mask & magic_mask(to_index(k));
    const std::uint64_t kept = ~(m | m << shift);
    return holds(delta_swap(x, m, shift) == ((x & kept) | (x & m) << shift | (x >> shift & m)) && std::popcount(magic_mask(to_index(k))) == 32, "exchange");
}
auto outside_the_word(std::uint64_t x, std::uint64_t mask, i64 k) -> fuzz::Verdict {
    const int shift = static_cast<int>(k);
    return holds(magic_mask(to_index(k)) == ~std::uint64_t{0} && delta_swap(x, mask, shift) == x &&
                     delta_swap(x, mask, -shift) == x,
                 "a place or a shift outside the word");
}
auto network(std::uint64_t x, std::uint64_t seed, i64 repeat) -> fuzz::Verdict {
    Indices source = std::views::iota(std::size_t{0}, std::size_t{64}) | std::ranges::to<Indices>();
    std::ranges::shuffle(source, std::mt19937_64{seed});
    const auto permute = PermutationNetwork::make(source);
    std::uint64_t want = 0;
    for (std::size_t i = 0; i < 64; ++i) {
        want |= (x >> source[i] & 1) << i;
    }
    source.at(to_index(repeat)) = source.at(to_index(63 - repeat));
    return holds(permute && permute->permuted(x) == want && permute->inverse(want) == x && !PermutationNetwork::make(source), "permutation");
}

// ---- Arguments of any size -----------------------------------------------------------------------

auto any_size(std::uint64_t raw, std::uint64_t other) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(raw);
    const auto i = static_cast<std::size_t>(other);
    auto f = table(static_cast<i64>(raw % 6), Bits{1, 0, 1});
    if (!f) { return "table gives an error"; }
    const auto before = *f;
    const bool inside = i < f->points();
    const bool was = f->at(i);
    if (f->set(i, !was) != inside || f->at(i) != (inside && !was) || (*f == before) == inside || (was && !inside)) {
        return "a point outside";
    }
    if (TruthTable::make(n).has_value() != (n <= TruthTable::kMostVariables) || TruthTable::variable(n, i).has_value() != (n <= TruthTable::kMostVariables && i < n) ||
        depends_on(before, i) != (i < before.variables() && depends_on(before, i % 64))) {
        return "tables";
    }
    const bool fits = n <= Bdd::kMostVariables;
    const std::vector<ElementSet> one{{i}};
    return Family::all_subsets(3).transform([&](const auto& value) -> fuzz::Verdict { return holds(Bdd::constant(n, true).has_value() == fits && Bdd::variable(n, i).has_value() == (fits && i < n) &&
                     Family::none(n).has_value() == fits && Family::all_subsets(n).has_value() == fits &&
                     Family::from_sets(n, one).has_value() == (fits && i < n) && !value.contains({i | 4}) &&
                     least_model(n, std::vector<HornClause>{{.body = {}, .head = i}}).has_value() == (n <= std::size_t{1} << 22 && i < n), "sizes"); }).value_or(fuzz::Verdict{"all_subsets gives an error"});
}

}  // namespace

auto main() -> int {
    const auto n = fuzz::integers(0, 5);
    const auto n4 = fuzz::integers(0, 4);
    const auto bits = fuzz::vectors_of(fuzz::integers(0, 1), 0, 32);
    const auto op = fuzz::integers(0, 15);
    const auto word = fuzz::mixed(fuzz::Arbitrary<std::uint64_t>::make(),
                                  fuzz::mapped(fuzz::vectors_of(fuzz::one_of(std::vector<i64>{0, 1, 127, 128, 255}), 8, 8),
                                               [](const std::vector<i64>& b) { return std::ranges::fold_left(b, std::uint64_t{0}, [](std::uint64_t w, i64 x) { return w << 8 | static_cast<std::uint64_t>(x); }); }), 0.4);
    const auto size = fuzz::mixed(fuzz::Arbitrary<std::uint64_t>::make(), fuzz::mapped(fuzz::integers(0, 1100), [](i64 v) { return static_cast<std::uint64_t>(v); }), 0.6);
    const auto masks = fuzz::vectors_of(fuzz::integers(0, 31), 0, 12);
    return fuzz::Suite("fuzz: nimblecas.boolean_functions", 600)
        .function("apply", tables, n, bits, bits, op)
        .function("combine", tables, n, bits, bits, op)
        .function("complement", tables, n, bits, bits, op)
        .function("dual", tables, n, bits, bits, op)
        .function("algebraic_normal_form", tables, n, bits, bits, op)
        .function("depends_on", classes, n4, bits)
        .function("is_monotone", classes, n4, bits)
        .function("is_symmetric", classes, n4, bits)
        .function("is_affine", classes, n4, bits)
        .function("is_self_dual", classes, n4, bits)
        .function("is_horn", classes, n4, bits)
        .function("is_krom", classes, n4, bits)
        .law("symmetric", symmetric, n, fuzz::vectors_of(fuzz::integers(0, 7), 0, 4))
        .function("threshold_form", threshold, fuzz::vectors_of(fuzz::integers(-9, 9), 0, 6), fuzz::integers(-12, 12))
        .law("no_threshold", no_threshold, n4, bits)
        .function("least_model", horn_model, fuzz::vectors_of(fuzz::vectors_of(fuzz::integers(0, 4), 1, 4), 0, 9))
        .law("least_model_goals", horn_model, fuzz::vectors_of(fuzz::mapped(fuzz::vectors_of(fuzz::integers(0, 4), 1, 4), [](std::vector<i64> c) { c.front() += c.back() == 0 ? 5 : 0; return c; }), 0, 9))
        .function("covers", primes, n4, bits)
        .function("table_of", primes, n4, bits)
        .function("prime_implicants", primes, n4, bits)
        .function("minimal_cover", cover, fuzz::integers(0, 4), bits, fuzz::vectors_of(fuzz::integers(0, 1), 0, 7))
        .function("evaluate", chains, fuzz::vectors_of(fuzz::integers(0, 1), 0, 1), fuzz::vectors_of(fuzz::integers(0, 25599), 0, 4))
        .function("optimum_chain", chains, fuzz::vectors_of(fuzz::integers(0, 1), 0, 1), fuzz::vectors_of(fuzz::integers(0, 25599), 0, 4))
        .law("Bdd", diagrams, n, bits, bits, bits, op)
        .law("substitutions", substitutions, n, bits, bits, fuzz::integers(0, 5), fuzz::integers(0, 31))
        .law("orders", orders, fuzz::integers(0, 6), bits, fuzz::Arbitrary<std::uint64_t>::make())
        .law("sums", sums, n, bits, fuzz::vectors_of(fuzz::integers(-20, 20), 0, 5))
        .law("Family", families, masks, masks)
        .function("magic_mask", swaps, word, word, fuzz::integers(0, 5))
        .law("outside_the_word", outside_the_word, word, word, fuzz::integers(64, 100'000))
        .function("delta_swap", swaps, word, word, fuzz::integers(0, 5))
        .function("ruler", words, word, word)
        .function("sideways_sum", words, word, word)
        .function("reversed_bits", words, word, word)
        .function("gathered", words, word, word)
        .function("scattered", words, word, word)
        .function("zipped", words, word, word)
        .function("unzipped", words, word, word)
        .function("transposed_8x8", words, word, word)
        .function("next_same_weight", small_words, fuzz::integers(1, 1 << 16))
        .function("select_one", words, word, word)
        .function("zero_bytes", words, word, word)
        .function("less_bytes", words, word, word)
        .law("PermutationNetwork", network, word, fuzz::Arbitrary<std::uint64_t>::make(), fuzz::integers(0, 63))
        .law("any_size", any_size, size, size)
        .run();
}
