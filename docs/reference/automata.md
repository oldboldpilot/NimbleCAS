# nimblecas.automata

Finite automata, regular expressions, context-free grammars and Turing machines.
They are in `nimblecas::automata`. Symbols are characters; states are 0, 1, 2, and so on.

### Deterministic automata

| Name | Purpose |
| :--- | :--- |
| `Dfa` | A complete automaton, with one way on for each symbol. Compares with `==`. |
| `Dfa::make` | Builds one from an alphabet, a `next` table, a start and accepting states. |
| `alphabet`, `size`, `start`, `is_accepting` | The symbols, the states, the start, accepting. |
| `step`, `accepts` | The state after a symbol; whether a word is accepted. |
| `minimal`, `complement` | The least automaton for the same words; the other words. |
| `is_empty`, `is_finite`, `shortest_word` | No word, or finitely many, accepted; the first word. |
| `count_words` | The number of accepted words of each length from 0 to `n`. |
| `SetOperation`, `combine` | Joins two automata by `unite`, `intersect`, `subtract` or `differ`. |
| `are_equivalent` | Whether two automata accept the same words. |

### Automata with a choice

| Name | Purpose |
| :--- | :--- |
| `Arrow` | A move: `from`, an optional `symbol` (none reads nothing), and `to`. |
| `Nfa::make` | Builds one from a state count, arrows, a start and accepting states. |
| `size`, `arrows` | The number of states; the arrows, sorted. |
| `accepts`, `reversed` | Whether a path accepts the word; the automaton read backwards. |
| `determinize` | A `Dfa` for the same words, with optional extra symbols. |
| `from_dfa` | An `Nfa` for the words of a `Dfa`. |

### Regular expressions

| Name | Purpose |
| :--- | :--- |
| `regular_expression` | An `Nfa` for an expression; a dot stands for any symbol of the alphabet. |
| `to_regular_expression` | An expression for the words of a `Dfa`; `nullopt` if there are none. |
| `(` `)` | A group. |
| `\|` | Either side. |
| `*`, `+`, `?` | Zero or more, one or more, zero or one. |
| `.`, `\` | Any symbol of the alphabet; `\` makes the next character a symbol. |

### Context-free grammars

| Name | Purpose |
| :--- | :--- |
| `Production` | A rule: `from`, a variable, and `to`, a string that may be empty. |
| `Grammar::make` | Builds one from a start variable and productions. |
| `start`, `productions` | The start variable; the productions, sorted, each once. |
| `is_empty`, `derives` | Whether no word, or a word, can be derived (Cocke, Younger, Kasami). |
| `count_parses` | The number of parse trees of a word. |

### Turing machines

| Name | Purpose |
| :--- | :--- |
| `TuringRule` | `state`, `read`, `write`, `move` (-1, 0 or 1) and `next`. |
| `TuringMachine::make` | Builds one from rules and a blank symbol (default `_`). |
| `run` | Runs until no rule fits, or for `budget` steps (default 1,000,000). |
| `TuringResult` | `halted`, `state`, `steps`, `tape` and `head`. |

## Limits

- Automata have at most 65536 states. Regular expressions have at most 20000 characters.
- `to_regular_expression` takes at most 200 states. Grammar right sides total at most 10000.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `Dfa::make`: no states, an unknown state, a row of wrong size, or a repeat. |
| `domain_error` | `Dfa::step`: an unknown state, or a symbol not in the alphabet. |
| `domain_error` | `Nfa::make`: no states, or an unknown start, accepting or arrow state. |
| `domain_error` | `Grammar::make`: no production begins with the start variable. |
| `domain_error` | `TuringMachine::make`: a repeated state and symbol, or a move not -1, 0 or 1. |
| `overflow` | `Dfa::make`, `Nfa::make`, `combine`, `are_equivalent`: more than 65536 states. |
| `overflow` | `Nfa::determinize`: more than 65536 sets of states. |
| `overflow` | `Dfa::count_words`: `n` times the ways of the automaton is above 2^26. |
| `overflow` | `regular_expression`: more than 20000 characters. |
| `overflow` | `to_regular_expression`: over 200 states, or an expression over 20000 characters. |
| `overflow` | `Grammar::make`: right sides with more than 10000 characters in all. |
| `overflow` | `Grammar::derives`, `count_parses`: a word over 10000 characters, or 2^28 steps. |
| `overflow` | `TuringMachine::run`: a budget above 2^28. |
| `syntax_error` | `regular_expression`: an unmatched bracket, or a sign with nothing before it. |
| `syntax_error` | `regular_expression`: a `\` at the end, or a `.` with an empty alphabet. |
| `undefined_value` | `Grammar::count_parses`: the number of parse trees is not finite. |

## Example

From `tests/automata_tests.cpp`, in the `grammars` test:

```cpp
import nimblecas.bigint;

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }

const auto sums = Grammar::make('E', {{'E', "E+E"}, {'E', "x"}}).value();
t.expect(sums.count_parses("x+x+x+x+x") == big(14) && sums.count_parses("x+") == big(0) && !sums.is_empty(), "sums in any order");
```

The word x+x+x+x+x has 14 parse trees in this grammar, and x+ has none.

## See also

- [string_search.md](string_search.md)
- [discrete-coverage.md](discrete-coverage.md)
- [taocp-coverage.md](taocp-coverage.md)
- [Documentation hub](../Index.md)
