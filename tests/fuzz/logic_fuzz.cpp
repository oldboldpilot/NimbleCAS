// Fuzz tests for nimblecas.logic.
// @author Olumuyiwa Oluwasanmi
//
// Terms are built from lists of codes. Unification is checked by applying its answer, the
// arithmetic of is/2 against arbitrary precision, and resolution against reachability in a graph.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.logic;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::int64_t>;

// Reads codes in turn; 1 after the last.
struct Reader {
    Codes codes;
    std::size_t at{0};
    auto next(std::int64_t bound) -> std::int64_t {
        const std::int64_t code = at < codes.size() ? codes.at(at++) : 1;
        return code % bound;
    }
};

constexpr std::int64_t kLow = std::numeric_limits<std::int64_t>::min();
constexpr std::int64_t kHigh = std::numeric_limits<std::int64_t>::max();

auto term(Reader& r, int depth) -> Term {
    switch (r.next(depth > 0 ? 6 : 4)) {
        case 0:
            return make_var(std::string(1, static_cast<char>('X' + r.next(3))));
        case 1: {
            const std::array<std::int64_t, 5> ints{0, 1, -1, kLow, kHigh};
            return make_int(ints.at(static_cast<std::size_t>(r.next(5))));
        }
        case 2:
        case 3:
            return make_atom(std::string(1, static_cast<char>('a' + r.next(3))));
        case 4: {
            std::vector<Term> args;
            const std::int64_t arity = 1 + r.next(3);
            for (std::int64_t i = 0; i < arity; ++i) {
                args.push_back(term(r, depth - 1));
            }
            return make_compound(std::string(1, static_cast<char>('f' + r.next(2))),
                                 std::move(args));
        }
        default: {
            std::vector<Term> items;
            const std::int64_t length = r.next(3);
            for (std::int64_t i = 0; i < length; ++i) {
                items.push_back(term(r, depth - 1));
            }
            return make_list(std::move(items));
        }
    }
}

[[nodiscard]] auto from(const Codes& codes) -> Term {
    Reader r{codes};
    return term(r, 3);
}

[[nodiscard]] auto text(const Result<std::optional<Substitution>>& s) -> std::string {
    if (!s) {
        return "error";
    }
    if (!*s) {
        return "no";
    }
    std::string out;
    for (const auto& [key, value] : **s) {
        out += key.name + std::to_string(key.generation) + "=" + to_string(value) + ";";
    }
    return out;
}

[[nodiscard]] auto texts(const Result<std::vector<Substitution>>& r)
    -> Result<std::vector<std::string>> {
    return r.transform([](const std::vector<Substitution>& all) {
        std::vector<std::string> out;
        for (const Substitution& s : all) {
            out.push_back(text(std::optional{s}));
        }
        return out;
    });
}

auto unification(const Codes& x, const Codes& y, const Codes& values) -> fuzz::Verdict {
    const Term a = from(x);
    const Term b = from(y);
    const auto ab = unify(a, b, {});
    const auto ba = unify(b, a, {});
    if (!ab || !ba || ab->has_value() != ba->has_value()) {
        return "not symmetric";
    }
    if (*ab && !(apply_substitution(**ab, a) == apply_substitution(**ab, b))) {
        return "the answer does not make them equal: " + to_string(a) + " " + to_string(b);
    }
    if (is_ground(a) && is_ground(b) && ab->has_value() != (a == b)) {
        return "ground terms";
    }
    // A ground instance of a unifies with a.
    Reader r{values};
    Substitution ground;
    for (const char name : {'X', 'Y', 'Z'}) {
        Term value = term(r, 2);
        if (!is_ground(value)) {
            value = make_atom("v");
        }
        ground.emplace_back(VarKey{std::string(1, name), 0}, std::move(value));
    }
    const Term instance = apply_substitution(ground, a);
    const auto match = unify(a, instance, {});
    if (!is_ground(instance) || !match || !*match ||
        !(apply_substitution(**match, a) == instance)) {
        return "an instance does not unify: " + to_string(a);
    }
    return fuzz::pass();
}

auto ordering(const Codes& x, const Codes& y, const Codes& z) -> fuzz::Verdict {
    const Term a = from(x);
    const Term b = from(y);
    const Term c = from(z);
    const int ab = compare_terms(a, b);
    if (ab != -compare_terms(b, a) || (ab == 0) != (a == b) || (a != b) == (a == b)) {
        return "comparison";
    }
    if (ab <= 0 && compare_terms(b, c) <= 0 && compare_terms(a, c) > 0) {
        return "not transitive: " + to_string(a) + " " + to_string(b) + " " + to_string(c);
    }
    return fuzz::pass();
}

// ---- arithmetic -----------------------------------------------------------------------------

struct Sum {
    Term expression;
    std::optional<std::int64_t> value;  // empty where the evaluation must fail
};

[[nodiscard]] auto narrow(const BigInt& v) -> std::optional<std::int64_t> {
    if (v < BigInt::from_i64(kLow) || v > BigInt::from_i64(kHigh)) {
        return std::nullopt;
    }
    return std::stoll(v.to_string());
}

[[nodiscard]] auto apply_op(std::int64_t op, std::int64_t a, std::int64_t b)
    -> std::optional<std::int64_t> {
    const BigInt x = BigInt::from_i64(a);
    const BigInt y = BigInt::from_i64(b);
    const BigInt zero = BigInt::from_i64(0);
    const BigInt one = BigInt::from_i64(1);
    // Truncated quotient and its remainder, then the floored pair.
    const auto quotient = [&]() -> std::pair<BigInt, BigInt> {
        const auto qr = x.divmod(y);
        return qr ? *qr : std::pair{zero, zero};
    };
    switch (op) {
        case 0:
            return narrow(x.add(y));
        case 1:
            return narrow(x.subtract(y));
        case 2:
            return narrow(x.multiply(y));
        case 3:
        case 4:
        case 5: {
            if (b == 0) {
                return std::nullopt;
            }
            const auto [q, rem] = quotient();
            if (op == 3) {
                return narrow(q);  // //
            }
            if (op == 4) {
                return narrow(rem);  // rem
            }
            const bool differ = !(rem == zero) && ((a < 0) != (b < 0));
            return narrow(differ ? rem.add(y) : rem);  // mod
        }
        case 6: {
            if (b == 0) {
                return std::nullopt;
            }
            const auto [q, rem] = quotient();
            const bool differ = !(rem == zero) && ((a < 0) != (b < 0));
            return narrow(differ ? q.subtract(one) : q);  // div
        }
        case 7:
            return std::min(a, b);
        case 8:
            return std::max(a, b);
        case 9: {
            BigInt p = a < 0 ? zero.subtract(x) : x;
            BigInt q = b < 0 ? zero.subtract(y) : y;
            while (!(q == zero)) {
                const auto next = p.divmod(q);
                if (!next) {
                    return std::nullopt;
                }
                p = q;
                q = next->second;
            }
            return narrow(p);
        }
        default: {  // ^
            if (a == 1) {
                return 1;
            }
            if (a == -1) {
                return b % 2 == 0 ? 1 : -1;
            }
            if (b < 0) {
                return std::nullopt;
            }
            if (a == 0) {
                return b == 0 ? 1 : 0;
            }
            if (b > 64) {
                return std::nullopt;
            }
            BigInt p = one;
            for (std::int64_t i = 0; i < b; ++i) {
                p = p.multiply(x);
            }
            return narrow(p);
        }
    }
}

auto sum(Reader& r, int depth) -> Sum {
    const std::array<std::string_view, 11> names{"+",   "-",   "*",   "//",  "rem", "mod",
                                                 "div", "min", "max", "gcd", "^"};
    if (depth == 0 || r.next(3) == 0) {
        const std::array<std::int64_t, 12> values{0,  1,        -1,   2,    3,        -3,
                                                  63, 1 << 20, kLow, kHigh, kLow + 1, 1000000007};
        const std::int64_t v = values.at(static_cast<std::size_t>(r.next(12)));
        return {make_int(v), v};
    }
    const std::int64_t op = r.next(14);
    const Sum a = sum(r, depth - 1);
    if (op >= 11) {
        const std::array<std::string_view, 3> unary{"-", "abs", "sign"};
        std::optional<std::int64_t> v;
        if (a.value) {
            v = op == 13 ? std::optional<std::int64_t>{(*a.value > 0) - (*a.value < 0)}
                         : (op == 11 || *a.value < 0
                                ? narrow(BigInt::from_i64(0).subtract(BigInt::from_i64(*a.value)))
                                : a.value);
        }
        return {make_compound(std::string(unary.at(static_cast<std::size_t>(op - 11))),
                              {a.expression}),
                v};
    }
    const Sum b = sum(r, depth - 1);
    std::optional<std::int64_t> v;
    if (a.value && b.value) {
        v = apply_op(op, *a.value, *b.value);
    }
    return {make_compound(std::string(names.at(static_cast<std::size_t>(op))),
                          {a.expression, b.expression}),
            v};
}

auto arithmetic(const Codes& codes) -> fuzz::Verdict {
    Reader r{codes};
    const Sum s = sum(r, 3);
    const Term result = make_var("R");
    const auto got = solve_first({}, {make_compound("is", {result, s.expression})});
    if (!s.value) {
        return !got ? fuzz::pass()
                    : fuzz::Verdict{"a value where there is none: " + to_string(s.expression)};
    }
    if (!got || !*got) {
        return "refused " + to_string(s.expression);
    }
    const Term value = apply_substitution(**got, result);
    return is_int(value) && int_of(value).value == *s.value
               ? fuzz::pass()
               : fuzz::Verdict{to_string(s.expression) + " gave " + to_string(value)};
}

// ---- resolution -----------------------------------------------------------------------------

[[nodiscard]] auto node(std::int64_t i) -> Term {
    return make_atom(std::format("n{}", i));
}

// Edges only upward, so the graph has no cycle.
[[nodiscard]] auto graph(const Codes& codes) -> Program {
    Program p;
    Reader r{codes};
    for (std::size_t i = 0; i + 1 < codes.size(); i += 2) {
        const std::int64_t a = r.next(5);
        const std::int64_t b = r.next(5);
        if (a < b) {
            p.push_back({make_compound("edge", {node(a), node(b)}), {}});
        }
    }
    p.push_back({make_compound("edge", {node(5), node(6)}), {}});
    const Term x = make_var("X");
    const Term y = make_var("Y");
    const Term z = make_var("Z");
    p.push_back({make_compound("path", {x, y}), {make_compound("edge", {x, y})}});
    p.push_back({make_compound("path", {x, y}),
                 {make_compound("edge", {x, z}), make_compound("path", {z, y})}});
    return p;
}

auto resolution(const Codes& codes) -> fuzz::Verdict {
    const Program program = graph(codes);
    const Term where = make_var("W");
    const std::vector<Term> query{make_compound("path", {node(0), where})};
    std::set<std::string> reachable{"n0"};
    for (int round = 0; round < 7; ++round) {
        for (const Clause& c : program) {
            if (c.body.empty() &&
                reachable.contains(to_string(compound_of(c.head).args.at(0)))) {
                reachable.insert(to_string(compound_of(c.head).args.at(1)));
            }
        }
    }
    reachable.erase("n0");
    const auto all = solve(program, query, 0);
    if (!all) {
        return "refused";
    }
    std::set<std::string> found;
    for (const Substitution& s : *all) {
        found.insert(to_string(apply_substitution(s, where)));
    }
    if (found != reachable) {
        return "not the reachable nodes";
    }
    const auto expected = texts(all);
    Database db = Database::from(program);
    Machine machine = Machine::from(program);
    if (texts(solve_in(db, query, 0)) != expected ||
        texts(machine.solve(query, 0)) != expected ||
        texts(solve_or_parallel(program, query, 0)) != expected) {
        return "the solvers disagree";
    }
    std::vector<std::string> joined;
    for (std::size_t i = 0; i < program.size(); ++i) {
        const auto branch = texts(solve_clause_branch(program, query, i, 0));
        if (!branch) {
            return "a branch failed";
        }
        joined.insert(joined.end(), branch->begin(), branch->end());
    }
    const auto first = solve_first(program, query);
    const auto again = machine.solve_first(query);
    if (!expected || joined != *expected || !first || !again ||
        first->has_value() != !all->empty() || text(*first) != text(*again)) {
        return "branches or first solution";
    }
    const auto two = solve(program, query, 2);
    return two && two->size() == std::min<std::size_t>(2, all->size())
               ? fuzz::pass()
               : fuzz::Verdict{"solution limit"};
}

// A database is its clauses in order: asserta in front, assertz behind.
auto database(const Codes& ops) -> fuzz::Verdict {
    Database db;
    std::deque<std::string> model;
    Database copied;
    for (const std::int64_t op : ops) {
        const Clause clause{make_compound("p", {make_int(op)}), {}};
        const auto done = op % 2 == 0 ? db.asserta(clause) : db.assertz(clause);
        if (!done) {
            return "assert";
        }
        op % 2 == 0 ? model.push_front(to_string(clause.head))
                    : model.push_back(to_string(clause.head));
        copied = copied.with_clause(clause);
    }
    std::vector<std::string> held;
    for (const Clause& c : db.clauses()) {
        held.push_back(to_string(c.head));
    }
    return std::ranges::equal(held, model) && db.size() == ops.size() &&
                   copied.size() == ops.size() && db.is_defined("p/1") == !ops.empty() &&
                   !db.is_defined("p/2") && !db.assertz({make_int(1), {}}) &&
                   !db.asserta({make_var("X"), {}})
               ? fuzz::pass()
               : fuzz::Verdict{"database"};
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 1'000'000), 0, 30);
    const auto edges = fuzz::vectors_of(fuzz::integers(0, 1'000'000), 0, 16);
    const auto ops = fuzz::vectors_of(fuzz::integers(0, 20), 0, 6);
    const auto terms = fuzz::mapped(codes, from);
    const auto names = fuzz::one_of(std::vector<std::string>{
        "p", "is", "=", "atom", "findall", "", "a/b", "\\+", "true", "assert"});
    const auto arity = fuzz::mapped(fuzz::integers(0, 5), [](std::int64_t v) {
        return static_cast<std::size_t>(v);
    });
    const auto limit = fuzz::mapped(fuzz::integers(0, 3), [](std::int64_t v) {
        return static_cast<std::uint64_t>(v);
    });
    const auto shown = [](const Term& t) { return to_string(t); };

    return fuzz::Suite("fuzz: nimblecas.logic", 200)
        .function("is_var", [](const Term& t) { return is_var(t); }, terms)
        .function("is_atom", [](const Term& t) { return is_atom(t); }, terms)
        .function("is_int", [](const Term& t) { return is_int(t); }, terms)
        .function("is_compound", [](const Term& t) { return is_compound(t); }, terms)
        .function("is_callable", [](const Term& t) { return is_callable(t); }, terms)
        .function("is_cons", [](const Term& t) { return is_cons(t); }, terms)
        .function("is_nil", [](const Term& t) { return is_nil(t); }, terms)
        .function("is_negation", [](const Term& t) { return is_negation(t); }, terms)
        .function("is_ground", [](const Term& t) { return is_ground(t); }, terms)
        .function("var_of",
                  [](const std::string& n) { return var_of(make_var(n, 3)).name; }, names)
        .function("atom_of",
                  [](const std::string& n) { return atom_of(make_atom(n)).name; }, names)
        .function("int_of", [](std::int64_t v) { return int_of(make_int(v)).value; },
                  fuzz::integers(kLow, kHigh))
        .function("compound_of",
                  [shown](const Term& t) {
                      return compound_of(make_compound("f", {t})).args.size() + shown(t).size();
                  },
                  terms)
        .function("make_var",
                  [shown](const std::string& n) { return shown(make_var(n, 2)); }, names)
        .function("make_atom",
                  [shown](const std::string& n) { return shown(make_atom(n)); }, names)
        .function("make_int", [shown](std::int64_t v) { return shown(make_int(v)); },
                  fuzz::integers(kLow, kHigh))
        .function("make_compound",
                  [shown](const std::string& n, const Term& t) {
                      return shown(make_compound(n, {t, t}));
                  },
                  names, terms)
        .function("make_nil", [shown](std::int64_t) { return shown(make_nil()); },
                  fuzz::integers(0, 1))
        .function("make_list",
                  [shown](const Term& a, const Term& b) { return shown(make_list({a, b})); },
                  terms, terms)
        .function("make_not", [shown](const Term& t) { return shown(make_not(t)); }, terms)
        .function("operator==", [](const Term& a, const Term& b) { return a == b; }, terms,
                  terms)
        .function("operator!=", [](const Term& a, const Term& b) { return a != b; }, terms,
                  terms)
        .function("to_string", [](const Term& t) { return to_string(t); }, terms)
        .function("key_of",
                  [](const std::string& n) {
                      const VarKey k = key_of(make_var(n, 7));
                      return k == VarKey{n, 7};
                  },
                  names)
        .function("node",
                  [](const Term& t) { return t.node().value.index(); }, terms)
        .function("indicator",
                  [](const std::string& n, std::size_t a) { return indicator(n, a); }, names,
                  arity)
        .function("indicator_of",
                  [](const Term& t) { return indicator_of(t).value_or("none"); }, terms)
        .function("is_builtin",
                  [](const std::string& n, std::size_t a) { return is_builtin(n, a); }, names,
                  arity)
        .function("builtin_indicators",
                  [](std::int64_t) { return builtin_indicators(); }, fuzz::integers(0, 1))
        .function("compare_terms",
                  [](const Term& a, const Term& b) { return compare_terms(a, b); }, terms,
                  terms)
        .function("unify",
                  [](const Term& a, const Term& b) { return text(unify(a, b, {})); }, terms,
                  terms)
        .function("apply_substitution",
                  [](const Term& a, const Term& b) {
                      return to_string(
                          apply_substitution({{VarKey{"X", 0}, b}}, a));
                  },
                  terms, terms)
        .function("solve",
                  [](const Term& goal, std::uint64_t n) { return texts(solve({}, {goal}, n)); },
                  terms, limit)
        .function("solve_first",
                  [](const Term& goal) { return text(solve_first({}, {goal})); }, terms)
        .function("solve_in",
                  [](const Term& goal) {
                      Database db;
                      return texts(solve_in(db, {goal}, 0));
                  },
                  terms)
        .function("solve_clause_branch",
                  [](const Term& goal, std::size_t i) {
                      return texts(solve_clause_branch({{goal, {}}}, {goal}, i, 0));
                  },
                  terms, arity)
        .function("solve_or_parallel",
                  [](const Term& goal) {
                      return texts(solve_or_parallel({{goal, {}}}, {goal}, 0));
                  },
                  terms)
        .function("from",
                  [](const Term& t) { return Database::from({{t, {}}}).size(); }, terms)
        .function("with_clause",
                  [](const Term& t) {
                      return Database{}.with_clause({t, {}}).size() +
                             Machine::create().with_clause({t, {}}).database().size();
                  },
                  terms)
        .function("assertz",
                  [](const Term& t) {
                      Database db;
                      return db.assertz({t, {}}).transform([] { return true; });
                  },
                  terms)
        .function("asserta",
                  [](const Term& t) {
                      Database db;
                      return db.asserta({t, {}}).transform([] { return true; });
                  },
                  terms)
        .function("clauses",
                  [](const Term& t) { return Database::from({{t, {}}}).clauses().size(); },
                  terms)
        .function("size",
                  [](const Term& t) { return Database::from({{t, {}}}).size(); }, terms)
        .function("is_defined",
                  [](const Term& t, const std::string& n) {
                      return Database::from({{t, {}}}).is_defined(n);
                  },
                  terms, names)
        .function("create",
                  [](std::int64_t) { return Machine::create().database().size(); },
                  fuzz::integers(0, 1))
        .function("consult",
                  [](const Term& t) {
                      Machine m = Machine::create();
                      return m.consult({{t, {}}}).transform([] { return true; });
                  },
                  terms)
        .function("database",
                  [](const Term& t) { return Machine::from({{t, {}}}).database().size(); },
                  terms)
        .law("unification", unification, codes, codes, codes)
        .law("ordering", ordering, codes, codes, codes)
        .law("arithmetic", arithmetic, codes)
        .law("resolution", resolution, edges)
        .law("database_order", database, ops)
        .run();
}
