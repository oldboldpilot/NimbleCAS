// Hybrid automata: modes with their own differential equations, transitions with guards and resets,
// composition of automata that share labels, runs in time, and the same automaton as a part of a model.
// @author Olumuyiwa Oluwasanmi
//
// Runs are double precision and approximate. Transitions are urgent: the first one in the list whose guards
// all hold is taken at once, so a run is determined by the automaton.

export module nimblecas.hybrid_automata;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;

export namespace nimblecas::sim {

// Expressions use the names of variables, parameters and inputs, and "time".
struct ContinuousMode {
    std::string name;
    std::vector<std::pair<std::string, Expr>> rates;  // the derivatives; a variable without one stays as it is
    std::vector<Expr> invariants = {};                // not negative while the mode lasts
};
struct ModeTransition {
    std::string from;
    std::string to;
    std::vector<Expr> guards;                             // it can be taken where none is negative
    std::vector<std::pair<std::string, Expr>> resets = {};  // from the values before; the others stay
    std::string label = {};                               // automata that share it take it together
};
struct HybridAutomaton {
    std::vector<std::pair<std::string, double>> variables;  // with their initial values
    std::vector<ContinuousMode> modes;
    std::vector<ModeTransition> transitions;
    std::string initial;  // the first mode
    std::vector<std::pair<std::string, double>> parameters = {};
    std::vector<std::string> inputs = {};  // signals from outside; only for automaton_component
};
// Whether names are unique, modes and variables exist where they are named, and expressions use nothing
// unknown; the error says what is wrong. The functions below check this themselves.
[[nodiscard]] auto validate(const HybridAutomaton& automaton) -> Checked<void>;

struct ModeInterval {
    std::string mode;
    double from = 0.0;
    double to = 0.0;  // may equal from
    std::vector<DensePiece> pieces;  // of the variables in the order of the automaton; empty when to = from
    std::vector<double> start;       // the values where the mode begins
};
struct HybridRun {
    std::vector<std::string> variables;
    std::vector<ModeInterval> intervals;
    std::vector<std::size_t> taken;  // the transition that ends each interval but the last, as its place in the list
};
struct HybridOptions {
    double relative = 1e-9;
    double absolute = 1e-11;
    std::size_t max_transitions = 10'000;
};
// From time 0 to end. domain_error for an automaton with inputs, and, naming the mode, when an invariant ends
// and no transition can be taken; not_converged when more than max_transitions are taken, or 1000 at one
// time: a Zeno run ends there.
[[nodiscard]] auto run_automaton(const HybridAutomaton& automaton, double end, const HybridOptions& options = {})
    -> Checked<HybridRun>;
// The variables at a time of the run, to 10 times its tolerances. At a transition, the values after it, or
// with `before` those ahead of it.
[[nodiscard]] auto values_at(const HybridRun& run, double time, bool before = false) -> Result<std::vector<double>>;
[[nodiscard]] auto mode_at(const HybridRun& run, double time, bool before = false) -> Result<std::string>;

// Both at once: a mode "a|b" for each pair. A transition with a label that both automata use happens in both
// together, with the guards and resets of both; any other in one alone. Each may read the variables of the
// other as an input of that name. domain_error for a variable of both, and for parameters of one name with
// different values.
[[nodiscard]] auto compose(const HybridAutomaton& a, const HybridAutomaton& b) -> Checked<HybridAutomaton>;

// The automaton as a component: its variables, an input pin for each input, an output pin for each variable
// and for the number of the mode, "mode", counted from 0. A transition acts when its guards come to hold. One
// that can be taken where its mode is entered waits until its guards fail and hold again: run_automaton takes
// it at once. The rates of all modes must have values everywhere, since those of the others are multiplied
// by 0. Invariants are not checked.
[[nodiscard]] auto automaton_component(std::string name, const HybridAutomaton& automaton) -> Checked<Component>;

}  // namespace nimblecas::sim
