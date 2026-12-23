// Fuzz tests for nimblecas.logic_index.
// @author Olumuyiwa Oluwasanmi
//
// Every probe path is compared bit for bit with the definition, and the filter must never drop
// a clause head that unifies with the goal.

import std;
import nimblecas.core;
import nimblecas.logic;
import nimblecas.logic_index;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::logic_index;

namespace {

using Keys = std::vector<std::uint64_t>;

[[nodiscard]] auto term(std::int64_t code) -> Term {
    const std::int64_t n = code / 6;
    switch (code % 6) {
        case 0:
            return make_var("X");
        case 1:
            return make_atom(std::to_string(n % 4));
        case 2:
            return make_int(n % 4);
        case 3:
            return make_compound(std::to_string(n % 3), {make_atom("a")});
        case 4:
            return make_compound(std::to_string(n % 3), {make_atom("a"), make_var("Y")});
        default:
            return make_int(std::numeric_limits<std::int64_t>::min() + n % 2);
    }
}

// Few distinct keys, 0 among them, so that rows have both matches and misses.
[[nodiscard]] auto keys(const std::vector<std::int64_t>& v) -> Keys {
    Keys out;
    for (const std::int64_t x : v) {
        out.push_back(static_cast<std::uint64_t>(x));
    }
    return out;
}

[[nodiscard]] auto expected(const Keys& clauses, const Keys& goals) -> Keys {
    const std::size_t words = probe_row_words(clauses.size());
    Keys out(goals.size() * words, 0);
    for (std::size_t g = 0; g < goals.size(); ++g) {
        for (std::size_t c = 0; c < clauses.size(); ++c) {
            if (goals.at(g) == 0 || clauses.at(c) == 0 || goals.at(g) == clauses.at(c)) {
                out.at(g * words + c / 64) |= std::uint64_t{1} << (c % 64);
            }
        }
    }
    return out;
}

auto probes(const Keys& clauses, const Keys& goals) -> fuzz::Verdict {
    const Keys want = expected(clauses, goals);
    Keys got(want.size(), ~std::uint64_t{0});
    if (!index_probe_batch(clauses, goals, got) || got != want) {
        return "the probe differs from the definition";
    }
    for (const ProbeIsa isa : {ProbeIsa::scalar, ProbeIsa::avx2, ProbeIsa::avx512}) {
        Keys other(want.size(), ~std::uint64_t{0});
        const auto done = index_probe_batch_with(isa, clauses, goals, other);
        const bool runs = static_cast<int>(isa) <= static_cast<int>(detect_probe_isa());
        if (done.has_value() != runs || (runs && other != want)) {
            return std::string{"path "} + std::string{to_string_view(isa)};
        }
    }
    if (goals.empty()) {
        return fuzz::pass();
    }
    const std::size_t words = probe_row_words(clauses.size());
    const std::vector<std::size_t> picked =
        decode_candidates(std::span{want}.first(words), clauses.size());
    std::vector<std::size_t> direct;
    for (std::size_t c = 0; c < clauses.size(); ++c) {
        if (goals.front() == 0 || clauses.at(c) == 0 || goals.front() == clauses.at(c)) {
            direct.push_back(c);
        }
    }
    Keys wrong(want.size() + 1);
    return picked == direct && !index_probe_batch(clauses, goals, wrong)
               ? fuzz::pass()
               : fuzz::Verdict{"candidates or size check"};
}

auto filter(std::int64_t x, std::int64_t y) -> fuzz::Verdict {
    const Term goal = term(x);
    const Term head = term(y);
    const std::uint64_t a = first_arg_key(goal);
    const std::uint64_t b = first_arg_key(head);
    if ((a == 0) != is_var(goal)) {
        return "0 is the key of a variable only";
    }
    const auto unified = unify(goal, head, {});
    if (unified && *unified && a != 0 && b != 0 && a != b) {
        return "dropped " + to_string(head) + " for " + to_string(goal);
    }
    const Program program{{make_compound("p", {head}), {}}, {make_atom("q"), {}}};
    return clause_index_keys(program) == Keys{b, 0} ? fuzz::pass()
                                                    : fuzz::Verdict{"clause keys"};
}

}  // namespace

auto main() -> int {
    // Past one and two words of 64 clauses.
    const auto clauses = fuzz::mapped(fuzz::vectors_of(fuzz::integers(0, 4), 0, 150), keys);
    const auto goals = fuzz::mapped(fuzz::vectors_of(fuzz::integers(0, 4), 0, 5), keys);
    const auto code = fuzz::integers(0, 1000);
    const auto terms = fuzz::mapped(code, term);
    const auto isas = fuzz::integers(0, 2);
    const auto count = fuzz::mapped(fuzz::integers(0, 200), [](std::int64_t v) {
        return static_cast<std::size_t>(v);
    });

    return fuzz::Suite("fuzz: nimblecas.logic_index", 300)
        .function("to_string_view",
                  [](std::int64_t v) {
                      return std::string{to_string_view(static_cast<ProbeIsa>(v))};
                  },
                  isas)
        .function("detect_probe_isa",
                  [](std::int64_t) { return static_cast<int>(detect_probe_isa()); },
                  fuzz::integers(0, 1))
        .function("first_arg_key", [](const Term& t) { return first_arg_key(t); }, terms)
        .function("clause_index_keys",
                  [](const Term& t) {
                      return clause_index_keys({{make_compound("p", {t}), {}}});
                  },
                  terms)
        .function("probe_row_words", [](std::size_t n) { return probe_row_words(n); }, count)
        .function("index_probe_batch",
                  [](const Keys& c, const Keys& g, std::size_t n) {
                      Keys out(n, 0);
                      return index_probe_batch(c, g, out).transform([&] { return out; });
                  },
                  clauses, goals, count)
        .function("index_probe_batch_with",
                  [](std::int64_t isa, const Keys& c, const Keys& g) {
                      Keys out(g.size() * probe_row_words(c.size()), 0);
                      return index_probe_batch_with(static_cast<ProbeIsa>(isa), c, g, out)
                          .transform([&] { return out; });
                  },
                  isas, clauses, goals)
        .function("decode_candidates",
                  [](const Keys& row, std::size_t n) { return decode_candidates(row, n); }, goals,
                  count)
        .law("probes", probes, clauses, goals)
        .law("filter", filter, code, code)
        .run();
}
