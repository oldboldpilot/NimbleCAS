// Fuzz tests for nimblecas.automata (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Languages over two or three symbols, compared on all short words. Expressions have a second
// meaning here: the set of their short words, put together from the parts.

import std;
import nimblecas.core;
import nimblecas.automata;
import nimblecas.bigint;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::automata;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using States = std::vector<std::size_t>;
using Words = std::set<std::string>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }
constexpr std::size_t kLongest = 5;

auto words(std::string_view alphabet, std::size_t longest = kLongest) -> std::vector<std::string> {
    std::vector<std::string> out{""};
    for (std::size_t i = 0; i < out.size(); ++i) {
        for (const char c : out[i].size() < longest ? alphabet : std::string_view{}) {
            out.push_back(out[i] + c);
        }
    }
    return out;
}
auto language(const auto& a, std::string_view alphabet = "ab") -> Words {
    return words(alphabet) | std::views::filter([&](const std::string& w) { return a.accepts(w); }) | std::ranges::to<Words>();
}
// An automaton over ab: one number for each state holds both ways and whether it accepts.
auto dfa_of(const Numbers& raw) -> Dfa {
    std::vector<States> next;
    States accepting;
    for (std::size_t s = 0; s < raw.size(); ++s) {
        next.push_back({size(raw[s] / 2) % raw.size(), size(raw[s] / 32) % raw.size()});
        if (raw[s] % 2 == 1) {
            accepting.push_back(s);
        }
    }
    return *Dfa::make("ab", next, 0, accepting);
}
auto nfa_of(i64 states, const Numbers& raw, i64 accepting) -> Nfa {
    std::vector<Arrow> arrows;
    for (const i64 r : raw) {
        const i64 kind = r % 5;
        arrows.push_back({.from = size(r / 5 % states), .symbol = kind == 0 ? std::nullopt : std::optional{kind < 3 ? 'a' : 'b'}, .to = size(r / 64 % states)});
    }
    States good;
    for (std::size_t s = 0; s < size(states); ++s) {
        if ((accepting >> s & 1) != 0) {
            good.push_back(s);
        }
    }
    return *Nfa::make(size(states), arrows, 0, good);
}

auto deterministic(const Numbers& raw, const Numbers& other) -> fuzz::Verdict {
    const Dfa a = dfa_of(raw);
    const Dfa b = dfa_of(other);
    const Words x = language(a);
    const Words y = language(b);
    const Dfa least = a.minimal();
    if (language(least) != x || least.minimal() != least || least.size() > a.size() || are_equivalent(a, least) != true) {
        return "minimal";
    }
    // States can be told apart by words shorter than their number.
    std::set<Words> kinds;
    const auto short_words = words("ab", least.size());
    for (std::size_t s = 0; s < least.size(); ++s) {
        Words kind;
        for (const std::string& w : short_words) {
            if (least.is_accepting(std::ranges::fold_left(w, s, [&](std::size_t q, char c) { return *least.step(q, c); }))) {
                kind.insert(w);
            }
        }
        kinds.insert(std::move(kind));
    }
    if (kinds.size() != least.size() || (are_equivalent(a, b) == true) != (least == b.minimal())) {
        return "not the least";
    }
    Words both;
    Words all = x;
    Words only;
    std::ranges::set_intersection(x, y, std::inserter(both, both.end()));
    std::ranges::set_difference(x, y, std::inserter(only, only.end()));
    all.insert(y.begin(), y.end());
    Words one;
    std::ranges::set_symmetric_difference(x, y, std::inserter(one, one.end()));
    if (language(*combine(a, b, SetOperation::unite)) != all || language(*combine(a, b, SetOperation::intersect)) != both || language(*combine(a, b, SetOperation::subtract)) != only || language(*combine(a, b, SetOperation::differ)) != one) {
        return "combine";
    }
    if (language(a.complement()).size() + x.size() != words("ab").size()) {
        return "complement";
    }
    // By length and then by the alphabet; at most five states mean that five symbols are enough.
    std::optional<std::string> shortest;
    for (const std::string& w : words("ab")) {
        if (!shortest && x.contains(w)) {
            shortest = w;
        }
    }
    if (a.shortest_word() != shortest || a.is_empty() != !shortest) {
        return "shortest word";
    }
    // Infinitely many words: some word with n to 2n - 1 symbols is accepted.
    const auto counts = a.count_words(2 * raw.size());
    const bool endless = std::ranges::any_of(std::views::iota(raw.size(), 2 * raw.size()), [&](std::size_t n) { return !counts->at(n).is_zero(); });
    if (a.is_finite() == endless) {
        return "finite";
    }
    for (std::size_t n = 0; n <= std::min(kLongest, 2 * raw.size()); ++n) {
        if (counts->at(n) != BigInt::from_i64(std::ranges::count_if(x, [&](const std::string& w) { return w.size() == n; }))) {
            return "how many";
        }
    }
    const auto text = to_regular_expression(a);
    if (!text || text->has_value() != shortest.has_value()) {
        return "no expression";
    }
    return holds(!*text || are_equivalent(*regular_expression(**text)->determinize("ab"), a) == true, "another expression");
}
// More states, against the plain method: classes are split by the classes of the next states until
// nothing changes.
auto least_of_many(const Numbers& raw) -> fuzz::Verdict {
    const Dfa a = dfa_of(raw);
    std::vector<std::size_t> met{0};
    for (std::size_t i = 0; i < met.size(); ++i) {
        for (const char c : {'a', 'b'}) {
            if (!std::ranges::contains(met, *a.step(met[i], c))) {
                met.push_back(*a.step(met[i], c));
            }
        }
    }
    std::vector<std::size_t> kind(a.size());
    std::ranges::transform(std::views::iota(std::size_t{0}, a.size()), kind.begin(), [&](std::size_t s) { return a.is_accepting(s) ? 1U : 0U; });
    std::size_t classes = 0;
    for (bool more = true; more;) {
        std::map<std::array<std::size_t, 3>, std::size_t> number;
        std::vector<std::size_t> next(a.size());
        for (const std::size_t s : met) {
            next[s] = number.try_emplace({kind[s], kind.at(*a.step(s, 'a')), kind.at(*a.step(s, 'b'))}, number.size()).first->second;
        }
        more = number.size() != classes;
        classes = number.size();
        kind = std::move(next);
    }
    const Dfa least = a.minimal();
    return holds(least.size() == classes && are_equivalent(a, least) == true, std::format("{} classes, {} states", classes, least.size()));
}
auto any_dfa(const Numbers& next, i64 rows, i64 start, i64 accepting, i64 symbols) -> fuzz::Verdict {
    const std::string alphabet = std::string{"cab"}.substr(0, size(symbols)) + (symbols == 4 ? "a" : "");
    std::vector<States> table(size(rows));
    // Rows that fit, or whatever comes.
    for (std::size_t i = 0; rows > 0 && i < (next.size() % 2 == 1 ? size(rows * std::min<i64>(symbols, 3)) : next.size()); ++i) {
        table.at(i % table.size()).push_back(size(next.at(i % next.size()) % (next.size() % 3 == 1 ? rows : 4)));
    }
    const auto a = Dfa::make(alphabet, table, size(start), States{size(accepting)});
    const bool good = start < rows && accepting < rows && symbols < 4 && std::ranges::all_of(table, [&](const States& row) { return row.size() == size(symbols) && std::ranges::all_of(row, [&](std::size_t s) { return s < table.size(); }); });
    if (a.has_value() != good) {
        return "which automata";
    }
    if (a) {
        for (std::size_t i = 0; i < alphabet.size(); ++i) {
            if (a->step(0, alphabet[i]) != table[0][i]) {
                return "the order of the symbols";
            }
        }
    }
    return holds(!a || (a->is_accepting(size(accepting)) && a->start() == size(start) && !a->is_accepting(99) && language(*a, "abcd") == language(a->minimal(), "abcd") && std::ranges::is_sorted(a->alphabet())), "automaton");
}
auto choices(i64 states, const Numbers& raw, i64 accepting) -> fuzz::Verdict {
    const Nfa a = nfa_of(states, raw, accepting);
    // Reachability in the graph of states and places in the word.
    const auto reads = [&](const std::string& w) {
        std::set<std::pair<std::size_t, std::size_t>> seen{{0, 0}};
        std::vector<std::pair<std::size_t, std::size_t>> todo{{0, 0}};
        while (!todo.empty()) {
            const auto [s, i] = todo.back();
            todo.pop_back();
            for (const Arrow& x : a.arrows()) {
                if (x.from == s && (!x.symbol || (i < w.size() && w[i] == *x.symbol))) {
                    const std::pair to{x.to, i + (x.symbol ? 1 : 0)};
                    if (seen.insert(to).second) {
                        todo.push_back(to);
                    }
                }
            }
        }
        return std::ranges::any_of(seen, [&](const auto& p) { return p.second == w.size() && (accepting >> p.first & 1) != 0; });
    };
    const Words all = language(a);
    for (const std::string& w : words("ab")) {
        if (reads(w) != all.contains(w)) {
            return "accepts";
        }
    }
    Words backwards;
    for (std::string w : all) {
        std::ranges::reverse(w);
        backwards.insert(w);
    }
    const auto d = a.determinize("b");
    return holds(language(*d) == all && d->alphabet().contains('b') && language(a.reversed()) == backwards && language(Nfa::from_dfa(*d)) == all && a.size() == size(states) && !Nfa::make(size(states), {{size(states), 'a', 0}}, 0, {}), "other automata");
}
// A random expression with its short words. The numbers say what comes next.
struct Meaning {
    std::string text;
    Words words;
    int strength = 2;
};
auto joined(const Words& a, const Words& b) -> Words {
    Words out;
    for (const std::string& x : a) {
        for (const std::string& y : b) {
            if (x.size() + y.size() <= kLongest) {
                out.insert(x + y);
            }
        }
    }
    return out;
}
auto expression(const Numbers& raw) -> Meaning {
    std::vector<Meaning> parts{{.text = "a", .words = {"a"}}, {.text = "", .words = {""}}, {.text = "b", .words = {"b"}}};
    const auto wrap = [](const Meaning& m, int strength) { return m.strength < strength || m.text.empty() ? "(" + m.text + ")" : m.text; };
    for (const i64 r : raw) {
        const Meaning x = parts.at(size(r / 8) % parts.size());
        const Meaning y = parts.back();
        Meaning z;
        switch (r % 8) {
            case 0:
            case 1:
                z = {.text = x.text + "|" + y.text, .words = x.words, .strength = 0};
                z.words.insert(y.words.begin(), y.words.end());
                break;
            case 2:
            case 3:
            case 4:
                z = {.text = wrap(x, 1) + wrap(y, 1), .words = joined(x.words, y.words), .strength = 1};
                break;
            case 5: {
                z = {.text = wrap(y, 2) + "*", .words = {""}, .strength = 2};
                for (std::size_t before = 0; before != z.words.size();) {
                    before = z.words.size();
                    z.words.merge(joined(z.words, y.words));
                }
                break;
            }
            case 6: {
                z = {.text = wrap(y, 2) + "+", .words = y.words, .strength = 2};
                for (std::size_t before = 0; before != z.words.size();) {
                    before = z.words.size();
                    z.words.merge(joined(z.words, y.words));
                }
                break;
            }
            default:
                z = {.text = wrap(y, 2) + "?", .words = y.words, .strength = 2};
                z.words.insert("");
        }
        if (z.text.size() < 200) {
            parts.push_back(std::move(z));
        }
    }
    return parts.back();
}
auto regular(const Numbers& raw) -> fuzz::Verdict {
    const Meaning m = expression(raw);
    const auto a = regular_expression(m.text);
    return holds(a.has_value() && language(*a) == m.words && language(*a->determinize()) == m.words, m.text);
}
auto any_text(const Numbers& raw) -> fuzz::Verdict {
    const std::string signs = "ab|*+?().\\";
    const std::string text = raw | std::views::transform([&](i64 r) { return signs.at(size(r)); }) | std::ranges::to<std::string>();
    // A judge that only counts: brackets match, and signs for repetition have something before them.
    int depth = 0;
    bool good = true;
    char before = '|';
    for (std::size_t i = 0; i < text.size(); ++i) {
        const char c = text[i];
        depth += c == '(' ? 1 : c == ')' ? -1 : 0;
        good = good && depth >= 0 && !(std::string_view{"*+?"}.contains(c) && (before == '|' || before == '('));
        before = c;
        if (c == '\\') {
            good = good && ++i < text.size();
            before = 'a';
        }
    }
    const auto a = regular_expression(text, "ab");
    return holds(a.has_value() == (good && depth == 0) && (a || a.error() != MathError::overflow), text);
}

// Grammars with the variables S, T, U: each production is one number. The meaning is found by
// derivation: the least sets of short words that satisfy all productions.
auto grammar_of(const Numbers& raw) -> std::vector<Production> {
    const std::string parts = "STUabSab";
    std::vector<Production> out;
    for (i64 r : raw) {
        Production p{.from = std::string_view{"STU"}.at(size(r % 3)), .to = {}};
        r /= 3;
        for (i64 length = r % 4; length > 0; --length) {
            r /= 4;
            p.to.push_back(parts.at(size(r % 8)));
            r /= 2;
        }
        out.push_back(p);
    }
    return out;
}
auto derivation(const Numbers& raw) -> fuzz::Verdict {
    const auto productions = grammar_of(raw);
    const auto g = Grammar::make('S', productions);
    if (!std::ranges::contains(productions, 'S', &Production::from)) {
        return holds(!g, "accepted");
    }
    const std::set<char> variables(std::from_range, productions | std::views::transform(&Production::from));
    std::map<char, Words> meaning;
    std::map<char, bool> some;
    for (bool more = true; more;) {
        more = false;
        for (const Production& p : productions) {
            Words out{""};
            bool fruitful = true;
            for (const char c : p.to) {
                out = joined(out, variables.contains(c) ? meaning[c] : Words{std::string(1, c)});
                fruitful = fruitful && (!variables.contains(c) || some[c]);
            }
            const std::size_t before = meaning[p.from].size();
            meaning[p.from].insert(out.begin(), out.end());
            more = more || meaning[p.from].size() != before || (fruitful && !some[p.from]);
            some[p.from] = some[p.from] || fruitful;
        }
    }
    if (g->is_empty() == some['S'] || g->start() != 'S' || std::set<Production>(std::from_range, productions) != std::set<Production>(std::from_range, g->productions()) || !std::ranges::is_sorted(g->productions())) {
        return "empty";
    }
    // Symbols without productions are symbols of words, so words over all of them are asked for.
    for (const std::string& w : words("abTU", 3)) {
        if (g->derives(w) != meaning['S'].contains(w)) {
            return std::format("derives {}", w);
        }
        const auto count = g->count_parses(w);
        if (count ? (count->is_zero() == meaning['S'].contains(w)) : count != std::unexpected(MathError::undefined_value)) {
            return "count and membership";
        }
    }
    return fuzz::pass();
}
// Trees of at most a given height, counted one height after another; when nothing more is added the
// number is final, and when the height is above the number of variables times parts it never ends.
auto trees(const Numbers& raw, const Numbers& letters) -> fuzz::Verdict {
    auto productions = grammar_of(raw);
    std::ranges::sort(productions);
    productions.erase(std::ranges::unique(productions).begin(), productions.end());
    const auto g = Grammar::make('S', productions);
    if (!g) {
        return fuzz::skip();
    }
    const std::string word = letters | std::views::transform([](i64 x) { return x == 0 ? 'a' : 'b'; }) | std::ranges::to<std::string>();
    const std::size_t n = word.size();
    const std::set<char> variables(std::from_range, productions | std::views::transform(&Production::from));
    using Table = std::map<std::tuple<char, std::size_t, std::size_t>, double>;
    Table now;
    bool settled = false;
    for (std::size_t height = 0; height < 3 * (n + 1) * (n + 2) / 2 + 2 && !settled; ++height) {
        Table next;
        for (const Production& p : productions) {
            for (std::size_t i = 0; i <= n; ++i) {
                std::vector<double> ways(n + 1);
                ways[i] = 1;
                for (const char c : p.to) {
                    std::vector<double> further(n + 1);
                    for (std::size_t k = i; k <= n; ++k) {
                        for (std::size_t j = k; ways[k] > 0 && j <= n; ++j) {
                            const auto known = now.find({c, k, j});
                            further[j] += ways[k] * (variables.contains(c) ? (known == now.end() ? 0 : known->second) : (j == k + 1 && word[k] == c ? 1 : 0));
                        }
                    }
                    ways = further;
                }
                for (std::size_t j = i; j <= n; ++j) {
                    if (ways[j] > 0) {
                        next[{p.from, i, j}] += std::min(ways[j], 1e200);
                    }
                }
            }
        }
        settled = next == now;
        now = std::move(next);
    }
    const auto got = g->count_parses(word);
    const auto want = now.find({'S', 0, n});
    if (got) {
        // Another variable can go round in a circle that has nothing to do with this word.
        const double value = want == now.end() ? 0 : want->second;
        return holds(value > 1e15 || std::format("{:.0f}", value) == got->to_string(), "number of trees");
    }
    return holds(!settled && want != now.end(), "said to be endless");
}
auto turing(const Numbers& raw, const Numbers& letters, i64 budget) -> fuzz::Verdict {
    std::vector<TuringRule> rules;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        const i64 r = raw[i];
        rules.push_back({.state = i / 3, .read = std::string_view{"_ab"}.at(i % 3), .write = std::string_view{"_ab"}.at(size(r % 3)), .move = static_cast<std::int8_t>(r / 3 % 3 - 1), .next = size(r / 9 % 5)});
    }
    const std::string input = letters | std::views::transform([](i64 x) { return std::string_view{"ab_"}.at(size(x)); }) | std::ranges::to<std::string>();
    const auto got = TuringMachine::make(rules)->run(input, static_cast<std::uint64_t>(budget));
    std::map<i64, char> tape;
    for (std::size_t i = 0; i < input.size(); ++i) {
        tape[static_cast<i64>(i)] = input[i];
    }
    TuringResult want;
    while (true) {
        const char c = tape.try_emplace(want.head, '_').first->second;
        const auto rule = std::ranges::find_if(rules, [&](const TuringRule& r) { return r.state == want.state && r.read == c; });
        want.halted = rule == rules.end();
        if (want.halted || want.steps == static_cast<std::uint64_t>(budget)) {
            break;
        }
        ++want.steps;
        tape[want.head] = rule->write;
        want.head += rule->move;
        want.state = rule->next;
    }
    for (const auto& [place, c] : tape) {
        want.tape.push_back(c);
    }
    want.tape.erase(0, std::min(want.tape.find_first_not_of('_'), want.tape.size()));
    want.tape.erase(want.tape.find_last_not_of('_') + 1);
    return holds(got == want, "run");
}
auto any_size(std::uint64_t a, std::uint64_t b, const std::string& text) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    std::size_t some = 0;
    const auto use = [&](const auto& r) { some += r.has_value() ? 1U : 0U; };
    const Dfa d = dfa_of({1, 3, 70});
    if (n > 100000 || n < 500) {
        use(d.count_words(n));
    }
    use(d.step(n, 'a'));
    use(Nfa::make(n, {{n, 'a', static_cast<std::size_t>(b)}}, static_cast<std::size_t>(b), {}));
    use(TuringMachine::make(std::vector<TuringRule>{{0, '_', 'a', 1, 0}})->run(text, a > 100000 && a <= std::uint64_t{1} << 28 ? 1000 : a));
    use(regular_expression(text, text));
    use(Grammar::make('a', {{'a', text}, {'b', text + text}}).and_then([&](const Grammar& g) { return g.count_parses(text); }));
    use(Grammar::make('a', {{'a', text}, {'b', text + text}}).and_then([&](const Grammar& g) { return g.derives(std::string(n % 100, 'x')); }));
    return holds(some < 100 && d.accepts("") == d.is_accepting(0), "never");
}

}  // namespace

auto main() -> int {
    const auto states = fuzz::vectors_of(fuzz::integers(0, 1023), 1, 5);
    const auto few = fuzz::vectors_of(fuzz::integers(0, 12287), 1, 6);
    const auto sizes = fuzz::mapped(fuzz::mixed(fuzz::integers(0, 100000), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.4), [](i64 x) { return static_cast<std::uint64_t>(x); });
    return fuzz::Suite("fuzz: nimblecas.automata", 500)
        .law("Dfa", deterministic, states, states)
        .law("Dfa_least", least_of_many, fuzz::vectors_of(fuzz::mixed(fuzz::integers(0, 1023), fuzz::integers(0, 511), 0.5), 6, 16))
        .law("Dfa_make", any_dfa, fuzz::vectors_of(fuzz::integers(0, 3), 0, 9), fuzz::integers(0, 3), fuzz::integers(0, 3), fuzz::integers(0, 3), fuzz::integers(0, 4))
        .function("combine", deterministic, states, states)
        .function("are_equivalent", deterministic, fuzz::vectors_of(fuzz::integers(0, 127), 1, 3), fuzz::vectors_of(fuzz::integers(0, 127), 1, 3))
        .law("Nfa", choices, fuzz::integers(1, 5), fuzz::vectors_of(fuzz::integers(0, 1023), 0, 12), fuzz::integers(0, 31))
        .function("regular_expression", regular, fuzz::vectors_of(fuzz::integers(0, 159), 0, 12))
        .law("any_text", any_text, fuzz::vectors_of(fuzz::integers(0, 9), 0, 9))
        .function("to_regular_expression", deterministic, states, fuzz::vectors_of(fuzz::integers(0, 1023), 1, 1))
        .law("Grammar", derivation, few)
        .law("Grammar_trees", trees, few, fuzz::vectors_of(fuzz::integers(0, 1), 0, 3))
        .law("TuringMachine", turing, fuzz::vectors_of(fuzz::integers(0, 44), 0, 12), fuzz::vectors_of(fuzz::integers(0, 2), 0, 6), fuzz::integers(0, 200))
        .law("any_size", any_size, sizes, sizes, fuzz::any_string(20))
        .run();
}
