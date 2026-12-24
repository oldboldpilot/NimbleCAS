// Fuzz tests for nimblecas.logic_dist.
// @author Olumuyiwa Oluwasanmi
//
// The wire forms give back exactly what went in, whatever the names, and distributing a query
// gives the answers of solving it in one place.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.logic;
import nimblecas.logic_dist;
import nimblecas.taskdag;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::logic_dist;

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

[[nodiscard]] auto shown(const Clause& c) -> std::string {
    std::string out = to_string(c.head);
    for (const Term& g : c.body) {
        out += " " + to_string(g);
    }
    return out;
}

[[nodiscard]] auto shown(const std::vector<Substitution>& all) -> std::string {
    std::string out;
    for (const Substitution& s : all) {
        for (const auto& [key, value] : s) {
            out += key.name + std::to_string(key.generation) + "=" + to_string(value) + ",";
        }
        out += ";";
    }
    return out;
}

[[nodiscard]] auto shard_of(const Codes& codes, std::uint64_t index, std::uint64_t limit) -> Shard {
    Reader r{codes};
    Shard s;
    s.clause_index = static_cast<std::size_t>(index);
    s.max_solutions = limit;
    s.goals.push_back(term(r, 2));
    s.program.push_back({make_compound("h", {term(r, 2)}), {term(r, 2), term(r, 1)}});
    s.program.push_back({make_atom(atom_name(r)), {}});
    return s;
}

auto wire(const Codes& codes, std::uint64_t index, std::uint64_t limit) -> fuzz::Verdict {
    const Shard s = shard_of(codes, index, limit);
    const auto bytes = encode_shard(s);
    constexpr auto kLast = static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max());
    if (limit > kLast || index > kLast) {
        return !bytes ? fuzz::pass() : fuzz::Verdict{"encoded a count that does not fit"};
    }
    if (!bytes) {
        return "encode";
    }
    const auto back = decode_shard(*bytes);
    if (!back) {
        return "not decoded: " + to_string(s.goals.front()) + " " + shown(s.program.front());
    }
    if (back->clause_index != s.clause_index || back->max_solutions != s.max_solutions ||
        back->goals != s.goals || back->program.size() != s.program.size()) {
        return "shard changed";
    }
    for (std::size_t i = 0; i < s.program.size(); ++i) {
        if (shown(back->program.at(i)) != shown(s.program.at(i))) {
            return "clause changed";
        }
    }
    Reader r{codes};
    const std::vector<Substitution> answers{
        {{VarKey{"X", limit % 7}, term(r, 3)}, {VarKey{atom_name(r), 0}, term(r, 2)}}, {}};
    const auto packed = encode_answers(answers);
    if (!packed) {
        return "encode answers";
    }
    const auto unpacked = decode_answers(*packed);
    return unpacked && shown(*unpacked) == shown(answers)
               ? fuzz::pass()
               : fuzz::Verdict{"answers changed: " + shown(answers)};
}

auto distributed(const Codes& codes, std::uint64_t limit) -> fuzz::Verdict {
    const Program program = graph(codes);
    const std::vector<Term> query{make_compound("path", {node(0), make_var("W")})};
    const auto here = solve(program, query, limit);
    const auto serial = serial_executor();
    const auto parallel = local_parallel_executor();
    const auto one = solve_distributed(program, query, limit, *serial);
    const auto many = solve_distributed(program, query, limit, *parallel);
    if (!here || !one || !many) {
        return "refused";
    }
    if (shown(*one) != shown(*here) || shown(*many) != shown(*here)) {
        return "distribution changed the answers";
    }
    TaskRegistry registry;
    if (!register_ops(registry)) {
        return "register";
    }
    const auto shards = build_shard_graph(registry, program, query, limit);
    return shards && shards->size() == program.size() && is_distributable(program, query)
               ? fuzz::pass()
               : fuzz::Verdict{"one shard for each clause"};
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 1'000'000), 0, 24);
    const auto edges = fuzz::vectors_of(fuzz::integers(0, 1'000'000), 0, 12);
    const auto counts = fuzz::one_of(std::vector<std::uint64_t>{
        0, 1, 2, 5, std::uint64_t{1} << 62U, std::numeric_limits<std::uint64_t>::max()});
    const auto limit = fuzz::mapped(fuzz::integers(0, 4), [](std::int64_t v) {
        return static_cast<std::uint64_t>(v);
    });
    const auto bytes = fuzz::mapped(codes, [](const Codes& v) {
        auto p = encode_shard(shard_of(v, 1, 2)).value_or(Payload{std::byte{0}});
        if (v.size() > 2 && v.at(0) % 2 == 0) {
            p.at(static_cast<std::size_t>(v.at(1)) % p.size()) =
                static_cast<std::byte>(v.at(2) % 256);
        }
        return p;
    });
    const auto answer_bytes = fuzz::mapped(codes, [](const Codes& v) {
        auto p = encode_answers({{{VarKey{"X", 0}, from(v)}}}).value_or(Payload{std::byte{0}});
        if (v.size() > 2 && v.at(0) % 2 == 0) {
            p.at(static_cast<std::size_t>(v.at(1)) % p.size()) =
                static_cast<std::byte>(v.at(2) % 256);
        }
        return p;
    });

    return fuzz::Suite("fuzz: nimblecas.logic_dist", 100)
        .function("encode_shard",
                  [](const Codes& c, std::uint64_t i, std::uint64_t n) {
                      return encode_shard(shard_of(c, i, n));
                  },
                  codes, counts, counts)
        .function("decode_shard",
                  [](const Payload& p) {
                      return decode_shard(p).transform(
                          [](const Shard& s) { return s.goals.size() + s.program.size(); });
                  },
                  bytes)
        .function("encode_answers",
                  [](const Codes& c) {
                      return encode_answers({{{VarKey{"X", 0}, from(c)}}});
                  },
                  codes)
        .function("decode_answers",
                  [](const Payload& p) {
                      return decode_answers(p).transform(
                          [](const std::vector<Substitution>& s) { return shown(s); });
                  },
                  answer_bytes)
        .function("register_ops",
                  [](bool twice) {
                      TaskRegistry r;
                      auto done = register_ops(r);
                      if (twice) {
                          done = register_ops(r);
                      }
                      return done.transform([] { return true; });
                  },
                  fuzz::Arbitrary<bool>::make())
        .function("is_distributable",
                  [](const Codes& c) { return is_distributable(graph(c), {from(c)}); }, edges)
        .function("build_shard_graph",
                  [](const Codes& c, std::uint64_t n) {
                      TaskRegistry r;
                      return register_ops(r).and_then([&] {
                          return build_shard_graph(r, graph(c), {from(c)}, n).transform(
                              [](const TaskGraph& g) { return g.size(); });
                      });
                  },
                  edges, counts)
        .function("solve_distributed",
                  [](const Codes& c, std::uint64_t n) {
                      const auto e = serial_executor();
                      return solve_distributed(
                                 graph(c), {make_compound("path", {node(0), make_var("W")})}, n, *e)
                          .transform(
                              [](const std::vector<Substitution>& s) { return shown(s); });
                  },
                  edges, limit)
        .law("wire", wire, codes, counts, counts)
        .law("distributed", distributed, edges, limit)
        .run();
}
