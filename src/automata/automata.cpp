// Finite automata, regular expressions, context-free grammars, Turing machines.
// @author Olumuyiwa Oluwasanmi

module nimblecas.automata;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas::automata {

namespace {

constexpr std::size_t kMostStates = 65536;
constexpr std::size_t kMostText = 20000;
constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

auto symbols_of(std::string_view text) -> std::string {
    const std::set<char> all(text.begin(), text.end());
    return {all.begin(), all.end()};
}
auto byte(char c) -> std::size_t { return static_cast<unsigned char>(c); }

}  // namespace

// ---- Deterministic automata --------------------------------------------------------------------

auto Dfa::make(std::string_view alphabet, const std::vector<std::vector<std::size_t>>& next, std::size_t start, std::span<const std::size_t> accepting) -> Result<Dfa> {
    const std::size_t n = next.size();
    if (n > kMostStates) {
        return make_error<Dfa>(MathError::overflow);
    }
    Dfa out;
    out.alphabet_ = symbols_of(alphabet);
    const auto known = [&](std::size_t s) { return s < n; };
    if (!known(start) || !std::ranges::all_of(accepting, known) || out.alphabet_.size() != alphabet.size() ||
        !std::ranges::all_of(next, [&](const auto& row) { return row.size() == alphabet.size() && std::ranges::all_of(row, known); })) {
        return make_error<Dfa>(MathError::domain_error);
    }
    for (const auto& row : next) {
        out.next_.push_back(out.alphabet_ | std::views::transform([&](char c) { return row.at(alphabet.find(c)); }) | std::ranges::to<std::vector<std::size_t>>());
    }
    out.start_ = start;
    out.accepting_.resize(n);
    std::ranges::for_each(accepting, [&](std::size_t s) { out.accepting_[s] = true; });
    return out;
}
auto Dfa::step(std::size_t state, char symbol) const -> Result<std::size_t> {
    const auto i = alphabet_.find(symbol);
    return state >= size() || i == std::string::npos ? make_error<std::size_t>(MathError::domain_error) : Result<std::size_t>{next_[state].at(i)};
}
auto Dfa::accepts(std::string_view word) const -> bool {
    Result<std::size_t> state = start_;
    for (const char c : word) {
        state = state.and_then([&](std::size_t s) { return step(s, c); });
    }
    return state.transform([&](std::size_t s) { return is_accepting(s); }).value_or(false);
}
auto Dfa::met() const -> std::vector<std::size_t> {
    std::vector<std::size_t> order{start_};
    std::vector<bool> seen(size());
    seen.at(start_) = true;
    for (std::size_t i = 0; i < order.size(); ++i) {
        for (const std::size_t to : next_[order[i]]) {
            if (!seen[to]) {
                seen[to] = true;
                order.push_back(to);
            }
        }
    }
    return order;
}
auto Dfa::minimal() const -> Dfa {
    const auto states = met();
    const std::size_t symbols = alphabet_.size();
    // The states before each one, by symbol.
    std::vector<std::vector<std::vector<std::size_t>>> before(symbols, std::vector<std::vector<std::size_t>>(size()));
    for (const std::size_t s : states) {
        for (std::size_t c = 0; c < symbols; ++c) {
            before[c].at(next_[s][c]).push_back(s);
        }
    }
    // Blocks of states that have not been told apart; a block that was split is looked at again, or
    // the smaller half of it.
    std::vector<std::vector<std::size_t>> blocks(1);
    std::vector<std::size_t> block_of(size());
    std::vector<std::size_t> waiting;
    std::vector<bool> waits;
    const auto split_off = [&](std::size_t from, std::vector<std::size_t> part) {
        std::ranges::for_each(part, [&](std::size_t s) { block_of[s] = blocks.size(); });
        std::erase_if(blocks[from], [&](std::size_t s) { return block_of[s] != from; });
        blocks.push_back(std::move(part));
        waits.push_back(false);
        const std::size_t again = waits[from] || blocks.back().size() <= blocks[from].size() ? blocks.size() - 1 : from;
        waits[again] = true;
        waiting.push_back(again);
    };
    blocks.front() = states;
    waits.push_back(false);
    auto good = states | std::views::filter([&](std::size_t s) { return accepting_[s]; }) | std::ranges::to<std::vector<std::size_t>>();
    if (!good.empty() && good.size() < states.size()) {
        split_off(0, std::move(good));
    }
    while (!waiting.empty()) {
        const std::size_t w = waiting.back();
        waiting.pop_back();
        waits[w] = false;
        const auto splitter = blocks[w];
        for (std::size_t c = 0; c < symbols; ++c) {
            std::map<std::size_t, std::vector<std::size_t>> hit;
            for (const std::size_t s : splitter) {
                for (const std::size_t from : before[c][s]) {
                    hit[block_of[from]].push_back(from);
                }
            }
            for (auto& [b, part] : hit) {
                if (part.size() < blocks[b].size()) {
                    split_off(b, std::move(part));
                }
            }
        }
    }
    // One state for each block, in the order of the first look at it.
    Dfa out;
    out.alphabet_ = alphabet_;
    for (const auto& b : blocks) {
        const std::size_t s = b.front();
        out.next_.push_back(next_[s] | std::views::transform([&](std::size_t to) { return block_of[to]; }) | std::ranges::to<std::vector<std::size_t>>());
        out.accepting_.push_back(accepting_[s]);
    }
    out.start_ = block_of[start_];
    const auto order = out.met();
    Dfa numbered = out;
    std::vector<std::size_t> number(order.size());
    for (std::size_t i = 0; i < order.size(); ++i) {
        number.at(order[i]) = i;
    }
    for (std::size_t i = 0; i < order.size(); ++i) {
        numbered.accepting_[i] = out.accepting_[order[i]];
        std::ranges::transform(out.next_[order[i]], numbered.next_[i].begin(), [&](std::size_t to) { return number.at(to); });
    }
    numbered.start_ = 0;
    return numbered;
}
auto Dfa::complement() const -> Dfa {
    Dfa out = *this;
    out.accepting_.flip();
    return out;
}
auto Dfa::is_empty() const -> bool {
    return std::ranges::none_of(met(), [&](std::size_t s) { return accepting_[s]; });
}
auto Dfa::is_finite() const -> bool {
    // In the least automaton all states but the one without hope lead to accepted words: a circle
    // among them means infinitely many. States without a way back in are taken off one by one.
    const Dfa least = minimal();
    const auto hopeless = [&](std::size_t s) { return !least.accepting_[s] && std::ranges::all_of(least.next_[s], [&](std::size_t to) { return to == s; }); };
    std::vector<std::size_t> into(least.size());
    std::size_t left = 0;
    for (std::size_t s = 0; s < least.size(); ++s) {
        if (!hopeless(s)) {
            ++left;
            std::ranges::for_each(least.next_[s], [&](std::size_t to) { ++into.at(to); });
        }
    }
    std::vector<std::size_t> ready;
    for (std::size_t s = 0; s < least.size(); ++s) {
        if (into[s] == 0 && !hopeless(s)) {
            ready.push_back(s);
        }
    }
    for (; !ready.empty(); --left) {
        const std::size_t s = ready.back();
        ready.pop_back();
        for (const std::size_t to : least.next_[s]) {
            if (--into.at(to) == 0 && !hopeless(to)) {
                ready.push_back(to);
            }
        }
    }
    return left == 0;
}
auto Dfa::shortest_word() const -> std::optional<std::string> {
    std::vector<std::pair<std::size_t, char>> came(size(), {kNone, 0});
    const auto order = met();
    for (const std::size_t s : order) {
        for (const auto& [c, to] : std::views::zip(alphabet_, next_[s])) {
            if (came[to].first == kNone && to != start_) {
                came[to] = {s, c};
            }
        }
    }
    const auto found = std::ranges::find_if(order, [&](std::size_t s) { return accepting_[s]; });
    if (found == order.end()) {
        return std::nullopt;
    }
    std::string word;
    for (std::size_t s = *found; s != start_; s = came[s].first) {
        word.push_back(came[s].second);
    }
    std::ranges::reverse(word);
    return word;
}
auto Dfa::count_words(std::size_t n) const -> Result<std::vector<BigInt>> {
    if (n >= (std::size_t{1} << 26) / (size() * (alphabet_.size() + 1))) {
        return make_error<std::vector<BigInt>>(MathError::overflow);
    }
    const BigInt zero = BigInt::from_u64(0);
    std::vector<BigInt> ways(size(), zero);
    ways[start_] = BigInt::from_u64(1);
    std::vector<BigInt> out;
    for (std::size_t length = 0; length <= n; ++length) {
        BigInt sum = zero;
        std::vector<BigInt> next(size(), zero);
        for (std::size_t s = 0; s < size(); ++s) {
            if (ways[s].is_zero()) {
                continue;
            }
            sum = accepting_[s] ? sum + ways[s] : sum;
            for (const std::size_t to : next_[s]) {
                next[to] = next[to] + ways[s];
            }
        }
        out.push_back(std::move(sum));
        ways = std::move(next);
    }
    return out;
}

auto combine(const Dfa& a, const Dfa& b, SetOperation operation) -> Result<Dfa> {
    Dfa out;
    out.alphabet_ = symbols_of(a.alphabet_ + b.alphabet_);
    // State size() of an automaton is the one for words with symbols that it does not know.
    using Both = std::pair<std::size_t, std::size_t>;
    std::map<Both, std::size_t> number{{{a.start_, b.start_}, 0}};
    std::vector<Both> states{{a.start_, b.start_}};
    for (std::size_t i = 0; i < states.size(); ++i) {
        const auto [s, t] = states[i];
        const bool x = a.is_accepting(s);
        const bool y = b.is_accepting(t);
        out.accepting_.push_back(operation == SetOperation::unite ? x || y : operation == SetOperation::intersect ? x && y : operation == SetOperation::subtract ? x && !y : x != y);
        out.next_.emplace_back();
        for (const char c : out.alphabet_) {
            const Both to{a.step(s, c).value_or(a.size()), b.step(t, c).value_or(b.size())};
            const auto [place, fresh] = number.try_emplace(to, states.size());
            if (fresh) {
                if (states.size() == kMostStates) {
                    return make_error<Dfa>(MathError::overflow);
                }
                states.push_back(to);
            }
            out.next_.back().push_back(place->second);
        }
    }
    return out;
}
auto are_equivalent(const Dfa& a, const Dfa& b) -> Result<bool> {
    return combine(a, b, SetOperation::differ).transform([](const Dfa& d) { return d.is_empty(); });
}

// ---- Automata with a choice --------------------------------------------------------------------

auto Nfa::make(std::size_t states, std::vector<Arrow> arrows, std::size_t start, std::span<const std::size_t> accepting) -> Result<Nfa> {
    if (states > kMostStates) {
        return make_error<Nfa>(MathError::overflow);
    }
    const auto known = [&](std::size_t s) { return s < states; };
    if (!known(start) || !std::ranges::all_of(accepting, known) || !std::ranges::all_of(arrows, [&](const Arrow& a) { return known(a.from) && known(a.to); })) {
        return make_error<Nfa>(MathError::domain_error);
    }
    Nfa out;
    std::ranges::sort(arrows);
    arrows.erase(std::ranges::unique(arrows).begin(), arrows.end());
    out.arrows_ = std::move(arrows);
    for (std::size_t s = 0; s <= states; ++s) {
        out.first_.push_back(static_cast<std::size_t>(std::ranges::lower_bound(out.arrows_, s, {}, &Arrow::from) - out.arrows_.begin()));
    }
    out.accepting_.resize(states);
    std::ranges::for_each(accepting, [&](std::size_t s) { out.accepting_[s] = true; });
    out.start_ = start;
    return out;
}
auto Nfa::from_dfa(const Dfa& a) -> Nfa {
    std::vector<Arrow> arrows;
    std::vector<std::size_t> accepting;
    for (std::size_t s = 0; s < a.size(); ++s) {
        for (const auto& [c, to] : std::views::zip(a.alphabet_, a.next_[s])) {
            arrows.push_back({.from = s, .symbol = c, .to = to});
        }
        if (a.accepting_[s]) {
            accepting.push_back(s);
        }
    }
    return *make(a.size(), std::move(arrows), a.start_, accepting);  // the states are those of an automaton
}
auto Nfa::closed(States states) const -> States {
    std::set<std::size_t> seen(states.begin(), states.end());
    for (std::size_t i = 0; i < states.size(); ++i) {
        const std::size_t s = states[i];
        for (const Arrow& a : std::span(arrows_).subspan(first_.at(s), first_.at(s + 1) - first_.at(s))) {
            if (!a.symbol && seen.insert(a.to).second) {
                states.push_back(a.to);
            }
        }
    }
    return {seen.begin(), seen.end()};
}
auto Nfa::after(const States& states, char symbol) const -> States {
    States out;
    for (const std::size_t s : states) {
        for (const Arrow& a : std::span(arrows_).subspan(first_.at(s), first_.at(s + 1) - first_.at(s))) {
            if (a.symbol == symbol) {
                out.push_back(a.to);
            }
        }
    }
    return closed(std::move(out));
}
auto Nfa::accepts(std::string_view word) const -> bool {
    States states = closed({start_});
    for (const char c : word) {
        states = after(states, c);
    }
    return std::ranges::any_of(states, [&](std::size_t s) { return accepting_[s]; });
}
auto Nfa::reversed() const -> Nfa {
    Nfa out;
    std::vector<Arrow> arrows;
    for (const Arrow& a : arrows_) {
        arrows.push_back({.from = a.to, .symbol = a.symbol, .to = a.from});
    }
    for (std::size_t s = 0; s < size(); ++s) {
        if (accepting_[s]) {
            arrows.push_back({.from = size(), .symbol = std::nullopt, .to = s});
        }
    }
    std::ranges::sort(arrows);
    out.arrows_ = std::move(arrows);
    for (std::size_t s = 0; s <= size() + 1; ++s) {
        out.first_.push_back(static_cast<std::size_t>(std::ranges::lower_bound(out.arrows_, s, {}, &Arrow::from) - out.arrows_.begin()));
    }
    out.accepting_.resize(size() + 1);
    out.accepting_[start_] = true;
    out.start_ = size();
    return out;
}
auto Nfa::determinize(std::string_view more_symbols) const -> Result<Dfa> {
    std::string symbols(more_symbols);
    for (const Arrow& a : arrows_) {
        if (a.symbol) {
            symbols.push_back(*a.symbol);
        }
    }
    Dfa out;
    out.alphabet_ = symbols_of(symbols);
    std::vector<States> sets{closed({start_})};
    std::map<States, std::size_t> number{{sets.front(), 0}};
    for (std::size_t i = 0; i < sets.size(); ++i) {
        out.accepting_.push_back(std::ranges::any_of(sets[i], [&](std::size_t s) { return accepting_[s]; }));
        out.next_.emplace_back();
        for (const char c : out.alphabet_) {
            States to = after(sets[i], c);
            const auto [place, fresh] = number.try_emplace(std::move(to), sets.size());
            if (fresh) {
                if (sets.size() == kMostStates) {
                    return make_error<Dfa>(MathError::overflow);
                }
                sets.push_back(place->first);
            }
            out.next_.back().push_back(place->second);
        }
    }
    return out;
}

// ---- Regular expressions -----------------------------------------------------------------------

auto regular_expression(std::string_view text, std::string_view alphabet) -> Result<Nfa> {
    if (text.size() > kMostText) {
        return make_error<Nfa>(MathError::overflow);
    }
    // Every part of an expression goes from one state to another (Thompson). A group is open until its
    // bracket closes; `last` begins the part that a sign for repetition belongs to.
    struct Group {
        std::size_t in;
        std::size_t out;
        std::size_t now;
        std::size_t last;
    };
    std::vector<Arrow> arrows;
    std::size_t states = 0;
    const auto empty = [&](std::size_t from, std::size_t to) { arrows.push_back({.from = from, .symbol = std::nullopt, .to = to}); };
    const auto open = [&] {
        states += 2;
        return Group{.in = states - 2, .out = states - 1, .now = states - 2, .last = kNone};
    };
    std::vector<Group> groups{open()};
    const auto follow = [&](std::size_t in, std::size_t out) {
        Group& g = groups.back();
        empty(g.now, in);
        g.last = in;
        g.now = out;
    };
    for (std::size_t i = 0; i < text.size(); ++i) {
        const char c = text[i];
        if (c == '(') {
            groups.push_back(open());
        } else if (c == ')') {
            const Group g = groups.back();
            groups.pop_back();
            if (groups.empty()) {
                return make_error<Nfa>(MathError::syntax_error);
            }
            empty(g.now, g.out);
            follow(g.in, g.out);
        } else if (c == '|') {
            Group& g = groups.back();
            empty(g.now, g.out);
            g.now = g.in;
            g.last = kNone;
        } else if (c == '*' || c == '+' || c == '?') {
            const Group& g = groups.back();
            if (g.last == kNone) {
                return make_error<Nfa>(MathError::syntax_error);
            }
            if (c != '+') {
                empty(g.last, g.now);
            }
            if (c != '?') {
                empty(g.now, g.last);
            }
        } else {
            std::string read(1, c);
            if (c == '.') {
                read = symbols_of(alphabet);
            } else if (c == '\\') {
                ++i;
                read = i < text.size() ? std::string(1, text[i]) : std::string{};
            }
            if (read.empty()) {
                return make_error<Nfa>(MathError::syntax_error);
            }
            states += 2;
            for (const char symbol : read) {
                arrows.push_back({.from = states - 2, .symbol = symbol, .to = states - 1});
            }
            follow(states - 2, states - 1);
        }
    }
    if (groups.size() != 1) {
        return make_error<Nfa>(MathError::syntax_error);
    }
    empty(groups.front().now, groups.front().out);
    return Nfa::make(states, std::move(arrows), groups.front().in, std::array{groups.front().out});
}

namespace {

// An expression with the weakest sign outside brackets: 0 for |, 1 for a sequence, 2 for one part.
struct Expression {
    std::string text;
    int strength = 2;
};
using Maybe = std::optional<Expression>;

auto bracketed(const Expression& e, int strength) -> std::string { return e.strength < strength ? "(" + e.text + ")" : e.text; }
auto either(const Maybe& a, const Maybe& b) -> Maybe {
    if (!a || !b || a->text == b->text) {
        return a ? a : b;
    }
    return Expression{.text = a->text + "|" + b->text, .strength = 0};
}
auto sequence(const Maybe& a, const Maybe& b) -> Maybe {
    if (!a || !b) {
        return std::nullopt;
    }
    if (a->text.empty() || b->text.empty()) {
        return a->text.empty() ? b : a;
    }
    return Expression{.text = bracketed(*a, 1) + bracketed(*b, 1), .strength = 1};
}
auto repeated(const Maybe& a) -> Maybe {
    return !a || a->text.empty() ? Expression{} : Expression{.text = bracketed(*a, 2) + "*", .strength = 1};
}

}  // namespace

auto to_regular_expression(const Dfa& a) -> Result<std::optional<std::string>> {
    using Out = std::optional<std::string>;
    const Dfa least = a.minimal();
    const std::size_t n = least.size();
    if (n > 200) {
        return make_error<Out>(MathError::overflow);
    }
    // ways[i][j]: the words that lead from i to j through states that are gone. n is a new start, n + 1
    // a new end.
    std::vector<std::vector<Maybe>> ways(n + 2, std::vector<Maybe>(n + 2));
    ways[n].at(least.start()) = Expression{};
    for (std::size_t s = 0; s < n; ++s) {
        if (least.is_accepting(s)) {
            ways[s].at(n + 1) = Expression{};
        }
        for (const char c : least.alphabet()) {
            const std::string text = std::string_view{"|*+?().\\"}.contains(c) ? std::string{'\\', c} : std::string(1, c);
            auto& way = ways[s].at(*least.step(s, c));  // s and c are of the automaton
            way = either(way, Expression{.text = text});
        }
    }
    for (std::size_t gone = n; gone-- > 0;) {
        const Maybe loop = repeated(ways[gone][gone]);
        for (std::size_t i = 0; i < n + 2; ++i) {
            for (std::size_t j = 0; j < n + 2; ++j) {
                if ((i >= gone && i != n) || (j >= gone && j != n + 1) || !ways[i][gone] || !ways[gone][j]) {
                    continue;
                }
                ways[i][j] = either(ways[i][j], sequence(sequence(ways[i][gone], loop), ways[gone][j]));
                if (ways[i][j]->text.size() > kMostText) {
                    return make_error<Out>(MathError::overflow);
                }
            }
        }
    }
    return ways[n].at(n + 1).transform([](const Expression& e) { return e.text; });
}

// ---- Context-free grammars ---------------------------------------------------------------------

auto Grammar::make(char start, std::vector<Production> productions) -> Result<Grammar> {
    const std::size_t length = std::ranges::fold_left(productions, productions.size(), [](std::size_t sum, const Production& p) { return sum + p.to.size(); });
    if (length > 10000) {
        return make_error<Grammar>(MathError::overflow);
    }
    if (!std::ranges::contains(productions, start, &Production::from)) {
        return make_error<Grammar>(MathError::domain_error);
    }
    Grammar out;
    out.start_ = start;
    std::ranges::sort(productions);
    productions.erase(std::ranges::unique(productions).begin(), productions.end());
    out.productions_ = std::move(productions);
    std::map<char, std::size_t> variable{{start, 0}};
    for (const Production& p : out.productions_) {
        variable.emplace(p.from, variable.size());
    }
    out.variables_ = variable.size();
    for (const Production& p : out.productions_) {
        // A symbol c is the number of c behind all numbers that a variable can have.
        const auto part = [&](char c) { return variable.contains(c) ? variable.at(c) : 20000 + byte(c); };
        std::size_t from = variable.at(p.from);
        std::string_view rest = p.to;
        for (; rest.size() > 2; rest.remove_prefix(1)) {
            out.rules_.push_back({.from = from, .to = {part(rest.front()), out.variables_}});
            from = out.variables_++;
        }
        out.rules_.push_back({.from = from, .to = rest | std::views::transform(part) | std::ranges::to<std::vector<std::size_t>>()});
    }
    return out;
}
auto Grammar::is_empty() const -> bool {
    std::vector<bool> fruitful(variables_);
    for (bool more = true; more;) {
        more = false;
        for (const Rule& r : rules_) {
            if (!fruitful[r.from] && std::ranges::all_of(r.to, [&](std::size_t p) { return p >= variables_ || fruitful[p]; })) {
                fruitful[r.from] = more = true;
            }
        }
    }
    return !fruitful.front();
}

class Grammar::Chart {
public:
    explicit Chart(std::string_view word, std::size_t variables) : word_(word), derived_((word.size() + 1) * (word.size() + 2) / 2, std::vector<bool>(variables)) {}
    // Whether a part of a rule derives the symbols from i to before j.
    [[nodiscard]] auto derives(std::size_t part, std::size_t i, std::size_t j) const -> bool {
        const auto& all = derived_.at(place(i, j));
        return part < all.size() ? all[part] : j == i + 1 && 20000 + byte(word_.at(i)) == part;
    }
    auto add(std::size_t variable, std::size_t i, std::size_t j) -> void { derived_.at(place(i, j))[variable] = true; }
    [[nodiscard]] static auto place(std::size_t i, std::size_t j) -> std::size_t { return j * (j + 1) / 2 + i; }

private:
    std::string_view word_;
    std::vector<std::vector<bool>> derived_;
};

namespace {
constexpr std::uint64_t kMostSteps = std::uint64_t{1} << 28;
}  // namespace

auto Grammar::chart(std::string_view word) const -> Result<Chart> {
    const std::size_t n = word.size();
    if (n > 10000 || (n + 1) * (n + 1) * (variables_ + 64) > kMostSteps) {
        return make_error<Chart>(MathError::overflow);
    }
    Chart out(word, variables_);
    std::uint64_t steps = 0;
    for (std::size_t length = 0; length <= n; ++length) {
        for (std::size_t i = 0; i + length <= n; ++i) {
            const std::size_t j = i + length;
            // Parts that derive less than all of it are known. The others may follow from each other.
            bool more = true;
            for (bool first = true; more; first = false) {
                more = false;
                for (const Rule& r : rules_) {
                    if (++steps > kMostSteps) {
                        return make_error<Chart>(MathError::overflow);
                    }
                    if (out.derives(r.from, i, j)) {
                        continue;
                    }
                    bool now = r.to.empty() ? length == 0 : r.to.size() == 1 && out.derives(r.to.front(), i, j);
                    if (r.to.size() == 2) {
                        const auto cut = [&](std::size_t k) { return out.derives(r.to.front(), i, k) && out.derives(r.to.back(), k, j); };
                        now = cut(i) || cut(j);
                        for (std::size_t k = i + 1; first && !now && k < j; ++k) {
                            now = cut(k);
                            ++steps;
                        }
                    }
                    if (now) {
                        out.add(r.from, i, j);
                        more = true;
                    }
                }
            }
        }
    }
    return out;
}
auto Grammar::derives(std::string_view word) const -> Result<bool> {
    return chart(word).transform([&](const Chart& c) { return c.derives(0, 0, word.size()); });
}
auto Grammar::count_parses(std::string_view word) const -> Result<BigInt> {
    return chart(word).and_then([&](const Chart& known) -> Result<BigInt> {
        const std::size_t n = word.size();
        // For each part of the word and each variable the number of trees, or nothing for infinitely many.
        using Count = std::optional<BigInt>;
        const BigInt zero = BigInt::from_u64(0);
        std::vector<std::vector<Count>> trees(Chart::place(n, n) + 1, std::vector<Count>(variables_, zero));
        std::vector<std::vector<std::size_t>> rules_of(variables_);
        for (std::size_t r = 0; r < rules_.size(); ++r) {
            rules_of[rules_[r].from].push_back(r);
        }
        std::uint64_t steps = 0;
        for (std::size_t length = 0; length <= n; ++length) {
            for (std::size_t i = 0; i + length <= n; ++i) {
                const std::size_t j = i + length;
                auto& here = trees.at(Chart::place(i, j));
                // For each rule the ways to cut, as far as something is derived.
                const auto cuts = [&](const Rule& r) {
                    std::vector<std::size_t> out;
                    for (std::size_t k = i; k <= j; ++k) {
                        if (known.derives(r.to.front(), i, k) && known.derives(r.to.back(), k, j)) {
                            out.push_back(k);
                        }
                    }
                    steps += length + 1;
                    return out;
                };
                // A variable waits for those that derive the same part of the word in one of its rules.
                std::vector<std::vector<std::size_t>> wanted_by(variables_);
                std::vector<std::size_t> waits_for(variables_);
                std::vector<std::size_t> ready;
                for (std::size_t v = 0; v < variables_; ++v) {
                    if (!known.derives(v, i, j)) {
                        continue;
                    }
                    const auto wait = [&](std::size_t part) {
                        if (part < variables_) {
                            wanted_by[part].push_back(v);
                            ++waits_for[v];
                        }
                    };
                    for (const std::size_t r : rules_of[v]) {
                        const auto& to = rules_[r].to;
                        if (to.size() == 1 && known.derives(to.front(), i, j)) {
                            wait(to.front());
                        }
                        for (const std::size_t k : to.size() == 2 ? cuts(rules_[r]) : std::vector<std::size_t>{}) {
                            if (k == j) {
                                wait(to.front());
                            }
                            if (k == i) {
                                wait(to.back());
                            }
                        }
                    }
                    if (waits_for[v] == 0) {
                        ready.push_back(v);
                    }
                    here[v] = std::nullopt;  // what is never ready goes round in a circle, or needs such a one
                }
                if (steps += variables_ + rules_.size(); steps > kMostSteps) {
                    return make_error<BigInt>(MathError::overflow);
                }
                const auto count = [&](std::size_t part, std::size_t from, std::size_t to) -> Count {
                    return part < variables_ ? trees.at(Chart::place(from, to))[part] : BigInt::from_u64(1);
                };
                while (!ready.empty()) {
                    const std::size_t v = ready.back();
                    ready.pop_back();
                    Count sum = zero;
                    const auto add = [&](const Count& c) { sum = sum && c ? Count{*sum + *c} : std::nullopt; };
                    for (const std::size_t r : rules_of[v]) {
                        const auto& to = rules_[r].to;
                        if (to.empty() && length == 0) {
                            add(BigInt::from_u64(1));
                        } else if (to.size() == 1 && known.derives(to.front(), i, j)) {
                            add(count(to.front(), i, j));
                        }
                        for (const std::size_t k : to.size() == 2 ? cuts(rules_[r]) : std::vector<std::size_t>{}) {
                            const Count left = count(to.front(), i, k);
                            const Count right = count(to.back(), k, j);
                            add(left && right ? Count{*left * *right} : std::nullopt);
                        }
                    }
                    here[v] = sum;
                    for (const std::size_t w : wanted_by[v]) {
                        if (--waits_for[w] == 0) {
                            ready.push_back(w);
                        }
                    }
                }
            }
        }
        const Count& all = trees.at(Chart::place(0, n)).front();
        return all ? Result<BigInt>{*all} : make_error<BigInt>(MathError::undefined_value);
    });
}

// ---- Turing machines ---------------------------------------------------------------------------

auto TuringMachine::make(std::span<const TuringRule> rules, char blank) -> Result<TuringMachine> {
    TuringMachine out;
    out.blank_ = blank;
    for (const TuringRule& r : rules) {
        if (r.move < -1 || r.move > 1 || !out.rules_.emplace(std::pair{r.state, r.read}, r).second) {
            return make_error<TuringMachine>(MathError::domain_error);
        }
    }
    return out;
}
auto TuringMachine::run(std::string_view input, std::uint64_t budget) const -> Result<TuringResult> {
    if (budget > std::uint64_t{1} << 28) {
        return make_error<TuringResult>(MathError::overflow);
    }
    // The cells left of the head, the nearest last; the one under it; those right of it, the nearest last.
    std::string left;
    std::string right(input);
    std::ranges::reverse(right);
    const auto take = [&](std::string& side) {
        if (side.empty()) {
            return blank_;
        }
        const char c = side.back();
        side.pop_back();
        return c;
    };
    char cell = take(right);
    TuringResult out;
    while (true) {
        const auto rule = rules_.find({out.state, cell});
        if (rule == rules_.end()) {
            out.halted = true;
            break;
        }
        if (out.steps == budget) {
            break;
        }
        ++out.steps;
        const TuringRule& r = rule->second;
        cell = r.write;
        out.state = r.next;
        out.head += r.move;
        if (r.move > 0) {
            left.push_back(cell);
            cell = take(right);
        } else if (r.move < 0) {
            right.push_back(cell);
            cell = take(left);
        }
    }
    std::ranges::reverse(right);
    const std::string tape = left + cell + right;
    const auto first = tape.find_first_not_of(blank_);
    out.tape = first == std::string::npos ? std::string{} : tape.substr(first, tape.find_last_not_of(blank_) - first + 1);
    return out;
}

}  // namespace nimblecas::automata
