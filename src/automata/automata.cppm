// NimbleCAS automata: finite automata, regular expressions, context-free grammars, Turing machines.
// @author Olumuyiwa Oluwasanmi
//
// Symbols are characters. States are 0, 1, ... An alphabet is a string of different characters; it is
// kept in ascending order. Automata have at most 65536 states (overflow).

export module nimblecas.automata;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::automata {

// ---- Deterministic automata --------------------------------------------------------------------

enum class SetOperation : std::uint8_t { unite, intersect, subtract, differ };

// A complete automaton: from each state exactly one way on for each symbol.
class Dfa {
public:
    // next[state][i] is the state after the symbol i of the alphabet as it is given. domain_error for
    // no states, an unknown state, rows of the wrong length, or a symbol twice.
    [[nodiscard]] static auto make(std::string_view alphabet, const std::vector<std::vector<std::size_t>>& next, std::size_t start,
                                   std::span<const std::size_t> accepting) -> Result<Dfa>;
    [[nodiscard]] auto alphabet() const -> const std::string& { return alphabet_; }
    [[nodiscard]] auto size() const -> std::size_t { return next_.size(); }
    [[nodiscard]] auto start() const -> std::size_t { return start_; }
    [[nodiscard]] auto is_accepting(std::size_t state) const -> bool { return state < size() && accepting_[state]; }
    // The state after a symbol; domain_error for an unknown state or symbol.
    [[nodiscard]] auto step(std::size_t state, char symbol) const -> Result<std::size_t>;
    // A word with other symbols is not accepted.
    [[nodiscard]] auto accepts(std::string_view word) const -> bool;

    // The least automaton for the same words over the same alphabet (Hopcroft). States are numbered as
    // a search in breadth meets them, so that equal languages give equal results.
    [[nodiscard]] auto minimal() const -> Dfa;
    [[nodiscard]] auto complement() const -> Dfa;  // the other words over the alphabet
    // Whether no word, or only finitely many, are accepted.
    [[nodiscard]] auto is_empty() const -> bool;
    [[nodiscard]] auto is_finite() const -> bool;
    // The first accepted word by length and then by the alphabet; nullopt if there is none.
    [[nodiscard]] auto shortest_word() const -> std::optional<std::string>;
    // The number of accepted words of length 0, 1, ..., n. overflow if n times the ways of the automaton
    // is above 2^26.
    [[nodiscard]] auto count_words(std::size_t n) const -> Result<std::vector<BigInt>>;
    [[nodiscard]] auto operator==(const Dfa&) const -> bool = default;

private:
    friend class Nfa;
    friend auto combine(const Dfa& a, const Dfa& b, SetOperation operation) -> Result<Dfa>;
    Dfa() = default;
    [[nodiscard]] auto met() const -> std::vector<std::size_t>;  // states in the order of a search in breadth
    std::string alphabet_;
    std::vector<std::vector<std::size_t>> next_;
    std::vector<bool> accepting_;
    std::size_t start_ = 0;
};

// The words in one or both, in both, only in the first, in exactly one. Over the alphabets of both
// together; a word with a symbol that one automaton does not know is not accepted by it.
// overflow when the product automaton would have more than 65536 states. are_equivalent is built on combine.
[[nodiscard]] auto combine(const Dfa& a, const Dfa& b, SetOperation operation) -> Result<Dfa>;
[[nodiscard]] auto are_equivalent(const Dfa& a, const Dfa& b) -> Result<bool>;

// ---- Automata with a choice --------------------------------------------------------------------

struct Arrow {
    std::size_t from{};
    std::optional<char> symbol;  // without a symbol nothing is read
    std::size_t to{};
    auto operator<=>(const Arrow&) const = default;
};
class Nfa {
public:
    // domain_error for no states or an unknown one; overflow above 65536 states.
    [[nodiscard]] static auto make(std::size_t states, std::vector<Arrow> arrows, std::size_t start, std::span<const std::size_t> accepting) -> Result<Nfa>;
    [[nodiscard]] static auto from_dfa(const Dfa& a) -> Nfa;
    [[nodiscard]] auto size() const -> std::size_t { return accepting_.size(); }
    [[nodiscard]] auto arrows() const -> const std::vector<Arrow>& { return arrows_; }
    [[nodiscard]] auto accepts(std::string_view word) const -> bool;
    [[nodiscard]] auto reversed() const -> Nfa;  // the words backwards, with one more state
    // The construction of the reachable sets of states (Rabin and Scott), over the symbols of the
    // arrows and these ones. overflow above 65536 sets.
    [[nodiscard]] auto determinize(std::string_view more_symbols = {}) const -> Result<Dfa>;

private:
    Nfa() = default;
    using States = std::vector<std::size_t>;
    [[nodiscard]] auto closed(States states) const -> States;
    [[nodiscard]] auto after(const States& states, char symbol) const -> States;
    std::vector<Arrow> arrows_;           // sorted
    std::vector<std::size_t> first_;      // of the arrows from each state, and one more
    std::vector<bool> accepting_;
    std::size_t start_ = 0;
};

// ---- Regular expressions -----------------------------------------------------------------------

// An expression has symbols, (groups), a|b, and x*, x+, x? for repetition. A dot is any symbol of the
// alphabet; a backslash makes the next character a symbol. An empty alternative is the empty word.
// syntax_error for a wrong expression, or a dot without an alphabet; overflow above 20000 characters.
[[nodiscard]] auto regular_expression(std::string_view text, std::string_view alphabet = {}) -> Result<Nfa>;
// An expression for the words of an automaton, by removing one state after another (Brzozowski and
// McCluskey); nullopt if there are none. overflow when it gets longer than 20000 characters, or for more than
// 200 states.
[[nodiscard]] auto to_regular_expression(const Dfa& a) -> Result<std::optional<std::string>>;

// ---- Context-free grammars ---------------------------------------------------------------------

struct Production {
    char from{};
    std::string to;  // may be empty
    auto operator<=>(const Production&) const = default;
};
// The variables are the characters on left sides; all others are symbols of the words.
class Grammar {
public:
    // domain_error if no production begins with `start`; overflow for more than 10000 characters.
    [[nodiscard]] static auto make(char start, std::vector<Production> productions) -> Result<Grammar>;
    [[nodiscard]] auto start() const -> char { return start_; }
    [[nodiscard]] auto productions() const -> const std::vector<Production>& { return productions_; }
    [[nodiscard]] auto is_empty() const -> bool;  // no word can be derived
    // Membership by Cocke, Younger and Kasami, with any right sides. Both are an overflow when they need
    // more than 2^28 steps.
    [[nodiscard]] auto derives(std::string_view word) const -> Result<bool>;
    // The number of parse trees. undefined_value if it is not finite.
    [[nodiscard]] auto count_parses(std::string_view word) const -> Result<BigInt>;

private:
    Grammar() = default;
    char start_ = 0;
    std::vector<Production> productions_;  // sorted, each once
    // The same with at most two parts on each right side; the first variables are those of the grammar.
    struct Rule {
        std::size_t from;
        std::vector<std::size_t> to;  // of variables below variables_, and symbols above
    };
    std::vector<Rule> rules_;
    std::size_t variables_ = 0;
    // For the part of the word from i to j the parts of rules that derive it.
    class Chart;
    [[nodiscard]] auto chart(std::string_view word) const -> Result<Chart>;
};

// ---- Turing machines ---------------------------------------------------------------------------

struct TuringRule {
    std::size_t state{};
    char read{};
    char write{};
    std::int8_t move{};  // -1, 0 or 1
    std::size_t next{};
    auto operator==(const TuringRule&) const -> bool = default;
};
struct TuringResult {
    bool halted = false;  // false: `budget` steps were made
    std::size_t state = 0;
    std::uint64_t steps = 0;
    std::string tape;       // from the first to the last cell that is not blank
    std::int64_t head = 0;  // relative to the start of the input
    auto operator==(const TuringResult&) const -> bool = default;
};
// One tape without ends, state 0 first and the head on the first symbol of the input. The machine halts
// when no rule fits. domain_error for two rules for the same state and symbol, or another move.
class TuringMachine {
public:
    [[nodiscard]] static auto make(std::span<const TuringRule> rules, char blank = '_') -> Result<TuringMachine>;
    // overflow for a budget above 2^28.
    [[nodiscard]] auto run(std::string_view input, std::uint64_t budget = 1'000'000) const -> Result<TuringResult>;

private:
    TuringMachine() = default;
    std::map<std::pair<std::size_t, char>, TuringRule> rules_;
    char blank_ = '_';
};

}  // namespace nimblecas::automata
