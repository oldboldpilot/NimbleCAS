// Fuzz tests for nimblecas.logic_parser.
// @author Olumuyiwa Oluwasanmi
//
// What is written is read back as the same term, whatever its atoms and operators.

import std;
import nimblecas.core;
import nimblecas.logic;
import nimblecas.logic_parser;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::logic_parser;

namespace {

using Codes = std::vector<std::int64_t>;

struct Reader {
    Codes codes;
    std::size_t at{0};
    auto next(std::int64_t bound) -> std::int64_t {
        const std::int64_t code = at < codes.size() ? codes.at(at++) : 1;
        return code % bound;
    }
};

[[nodiscard]] auto names() -> std::vector<std::string> {
    return {"a",    "f",   "foo_1", "A b", "Upper", "_u",  "",    "[]",  "{}",   "!",
            ";",    ",",   "|",     "+",   "-",     "*",   "/",   "^",   "=",    "==",
            ":-",   "?-",  "-->",   "->",  "\\+",   "\\",  "is",  "mod", "rem",  "div",
            "<",    ">",   "=<",    ">=",  "=..",   "@<",  "**",  "//",  "<<",   ">>",
            "'",    "\"",  "\n",    " ",   "%",     "/*",  "*/",  ".",   "(",    ")",
            "a.b",  "1",   "+a",    "\t",  "[",     "]",   "{",   "}",   ". ",   "dynamic",
            "$",    "#",   "&",     "?",   ":",     "@",   "~",   "`",   "é",    "."};
}

[[nodiscard]] auto atom_name(Reader& r) -> std::string {
    const std::vector<std::string> all = names();
    return all.at(static_cast<std::size_t>(r.next(static_cast<std::int64_t>(all.size()))));
}

auto term(Reader& r, int depth) -> Term {
    switch (r.next(depth > 0 ? 8 : 3)) {
        case 0: {
            const std::array<std::string_view, 4> vars{"X", "Y", "_Z", "Abc_1"};
            return make_var(std::string(vars.at(static_cast<std::size_t>(r.next(4)))));
        }
        case 1: {
            const std::array<std::int64_t, 7> ints{0,
                                                   1,
                                                   -1,
                                                   42,
                                                   -7,
                                                   std::numeric_limits<std::int64_t>::min(),
                                                   std::numeric_limits<std::int64_t>::max()};
            return make_int(ints.at(static_cast<std::size_t>(r.next(7))));
        }
        case 2:
            return make_atom(atom_name(r));
        case 3: {
            const std::string name = atom_name(r);
            return make_compound(name, {term(r, depth - 1)});
        }
        case 4:
        case 5: {
            const std::string name = atom_name(r);
            Term left = term(r, depth - 1);
            Term right = term(r, depth - 1);
            return make_compound(name, {std::move(left), std::move(right)});
        }
        case 6: {
            std::vector<Term> items;
            const std::int64_t length = r.next(3);
            for (std::int64_t i = 0; i < length; ++i) {
                items.push_back(term(r, depth - 1));
            }
            return make_list(std::move(items));
        }
        default: {
            const std::string name = atom_name(r);
            Term first = term(r, depth - 1);
            if (r.next(2) == 0) {
                Term second = term(r, depth - 1);
                return make_compound(".", {std::move(first), std::move(second)});
            }
            Term second = term(r, depth - 1);
            Term third = term(r, depth - 1);
            return make_compound(name, {std::move(first), std::move(second), std::move(third)});
        }
    }
}

[[nodiscard]] auto from(const Codes& codes) -> Term {
    Reader r{codes};
    return term(r, 3);
}

[[nodiscard]] auto clause_of(const Codes& codes) -> Clause {
    Reader r{codes};
    Term head = make_compound("h", {term(r, 2)});
    if (r.next(3) == 0) {
        head = make_atom(atom_name(r));
    }
    std::vector<Term> body;
    const std::int64_t goals = r.next(3);
    for (std::int64_t i = 0; i < goals; ++i) {
        Term goal = term(r, 2);
        // A conjunction or `true` as one goal is the same source as two goals or none.
        if (!is_callable(goal) || (is_compound(goal) && compound_of(goal).functor == ",") ||
            goal == make_atom("true")) {
            goal = make_compound("g", {goal});
        }
        body.push_back(std::move(goal));
    }
    return {std::move(head), std::move(body)};
}

[[nodiscard]] auto same(const Clause& a, const Clause& b) -> bool {
    return a.head == b.head && a.body == b.body;
}

auto term_round_trip(const Codes& codes) -> fuzz::Verdict {
    const Term t = from(codes);
    const std::string source = to_source(t);
    const auto back = parse_term(source);
    if (!back) {
        return "not readable: " + source;
    }
    return *back == t ? fuzz::pass()
                      : fuzz::Verdict{source + " read as " + to_source(*back) + " from " +
                                      to_string(t)};
}

// A clause whose body is a single conjunction or whose head is a control construct is not a
// clause the reader can give back, so only the written form of what parses is compared.
auto clause_round_trip(const Codes& codes) -> fuzz::Verdict {
    const Clause c = clause_of(codes);
    const std::string source = to_source(c);
    const auto back = parse_clause(source);
    if (!back) {
        // Heads that are operators of the clause syntax are refused.
        const std::string& head = is_atom(c.head) ? atom_of(c.head).name : std::string{};
        return head == ":-" || head == "," || head == ";" || head == "->" || head == "[]"
                   ? fuzz::skip()
                   : fuzz::Verdict{"not readable: " + source};
    }
    const auto whole = parse_program(source);
    if (!whole || whole->size() != 1 || !same(whole->front(), *back)) {
        return "parse_program disagrees: " + source;
    }
    return to_source(*back) == source ? fuzz::pass()
                                      : fuzz::Verdict{source + " became " + to_source(*back)};
}

auto atoms(const std::string& name) -> fuzz::Verdict {
    const std::string written = atom_needs_quotes(name) ? quote_atom(name) : name;
    const auto back = parse_term(written);
    return back && is_atom(*back) && atom_of(*back).name == name
               ? fuzz::pass()
               : fuzz::Verdict{"atom not read back: " + written};
}

// Deep nesting is refused, not followed.
auto deep(std::size_t levels, std::int64_t which) -> fuzz::Verdict {
    const std::array<std::pair<std::string_view, std::string_view>, 5> wraps{
        {{"(", ")"}, {"[", "]"}, {"{", "}"}, {"f(", ")"}, {"- ", ""}}};
    const auto& [open, close] = wraps.at(static_cast<std::size_t>(which));
    std::string source;
    for (std::size_t i = 0; i < levels; ++i) {
        source += open;
    }
    source += "a";
    for (std::size_t i = 0; i < levels; ++i) {
        source += close;
    }
    return !parse_term(source) && !parse_query(source) ? fuzz::pass()
                                                        : fuzz::Verdict{"followed the nesting"};
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 1'000'000), 0, 30);
    const auto name = fuzz::one_of(names());
    const auto pieces = fuzz::one_of(std::vector<std::string>{
        "a", "B", "_", "1", "99999999999999999999", "-", "+", "*", "(", ")", "[", "]", "|",
        ",", ".", " ", "'", "\"", "\\", ":-", "%", "/*", "*/", "{", "}", "0'", "0x", "\n"});
    const auto soup = fuzz::mapped(fuzz::vectors_of(pieces, 0, 14),
                                   [](const std::vector<std::string>& v) {
                                       std::string out;
                                       for (const std::string& s : v) {
                                           out += s;
                                       }
                                       return out;
                                   });
    const auto priority = fuzz::mapped(fuzz::integers(0, 1300), [](std::int64_t v) {
        return static_cast<std::uint32_t>(v);
    });
    const auto types = fuzz::integers(0, 6);
    const auto terms_of = [](const Result<Term>& t) {
        return t.transform([](const Term& x) { return to_string(x); });
    };
    const auto clause_text = [](const Clause& c) {
        std::string out = to_string(c.head);
        for (const Term& g : c.body) {
            out += " " + to_string(g);
        }
        return out;
    };
    const auto program_text = [clause_text](const Result<Program>& p) {
        return p.transform([clause_text](const Program& all) {
            std::string out;
            for (const Clause& c : all) {
                out += clause_text(c) + ";";
            }
            return out;
        });
    };
    const auto shown = [](const OperatorTable& t) {
        std::string out;
        for (const OpDef& d : t.definitions()) {
            out += std::format("{}:{}:{};", d.name, d.priority, static_cast<int>(d.type));
        }
        return out;
    };

    return fuzz::Suite("fuzz: nimblecas.logic_parser", 400)
        .function("standard",
                  [shown](std::int64_t) { return shown(OperatorTable::standard()); },
                  fuzz::integers(0, 1))
        .function("empty", [shown](std::int64_t) { return shown(OperatorTable::empty()); },
                  fuzz::integers(0, 1))
        .function("with_op",
                  [shown](std::uint32_t p, std::int64_t t, const std::string& n) {
                      return shown(
                          OperatorTable::standard().with_op(p, static_cast<OpType>(t), n));
                  },
                  priority, types, name)
        .function("without_op",
                  [shown](const std::string& n, std::int64_t t) {
                      return shown(
                          OperatorTable::standard().without_op(n, static_cast<OpType>(t)));
                  },
                  name, types)
        .function("definitions",
                  [](std::int64_t) { return OperatorTable::standard().definitions().size(); },
                  fuzz::integers(0, 1))
        .function("parse_term",
                  [terms_of](const std::string& s) {
                      return std::pair{terms_of(parse_term(s)),
                                       terms_of(parse_term(s, OperatorTable::empty()))};
                  },
                  soup)
        .function("parse_clause",
                  [clause_text](const std::string& s) {
                      const auto a = parse_clause(s);
                      const auto b = parse_clause(s, OperatorTable::empty());
                      return std::pair{a.transform(clause_text), b.transform(clause_text)};
                  },
                  soup)
        .function("parse_program",
                  [program_text](const std::string& s) {
                      return std::pair{program_text(parse_program(s)),
                                       program_text(parse_program(s, OperatorTable::empty()))};
                  },
                  soup)
        .function("parse_query",
                  [](const std::string& s) {
                      const auto goals = [](const Result<std::vector<Term>>& q) {
                          return q.transform(
                              [](const std::vector<Term>& v) { return v.size(); });
                      };
                      return std::pair{goals(parse_query(s)),
                                       goals(parse_query(s, OperatorTable::empty()))};
                  },
                  soup)
        .function("to_source",
                  [](const Codes& c) {
                      const Term t = from(c);
                      const Clause clause = clause_of(c);
                      return to_source(t) + to_source(t, OperatorTable::empty()) +
                             to_source(clause) + to_source(clause, OperatorTable::standard());
                  },
                  codes)
        .function("atom_needs_quotes",
                  [](const std::string& s) { return atom_needs_quotes(s); }, soup)
        .function("quote_atom", [](const std::string& s) { return quote_atom(s); }, soup)
        .law("term_round_trip", term_round_trip, codes)
        .law("canonical_round_trip",
             [](const Codes& c) -> fuzz::Verdict {
                 const Term t = from(c);
                 const std::string source = to_source(t, OperatorTable::empty());
                 const auto back = parse_term(source, OperatorTable::empty());
                 return back && *back == t ? fuzz::pass() : fuzz::Verdict{"canonical: " + source};
             },
             codes)
        .law("clause_round_trip", clause_round_trip, codes)
        .law("atoms", atoms, name)
        .law("any_atom", atoms, soup)
        .law("deep", deep,
             fuzz::one_of(std::vector<std::size_t>{1100, 5000, 100000}), fuzz::integers(0, 4))
        .run();
}
