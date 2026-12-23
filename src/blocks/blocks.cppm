// Block diagram parts on nimblecas.simulation: lookup tables, fixed point, state machines, enabled
// and triggered subsystems, models from text, parameter sweeps and optimisation.
// @author Olumuyiwa Oluwasanmi
//
// Several rates need nothing here: every sampled part of nimblecas.simulation has its own period
// and offset. A signal counts as high when it is above 1/2. One that starts at exactly 1/2 and
// rises from there is not seen as an edge.

export module nimblecas.blocks;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.linear_systems;
import nimblecas.simulation;

export namespace nimblecas::sim {

// --- Tables and number formats -------------------------------------------------------------

// Piecewise linear through (points, values), held at the end values outside. domain_error unless
// there are 2 to 1000 points, finite and strictly increasing, with as many finite values.
[[nodiscard]] auto lookup(const std::vector<double>& points, const std::vector<double>& values,
                          const Expr& x) -> Result<Expr>;
// Input u, output y = lookup of u.
[[nodiscard]] auto lookup_block(std::string name, const std::vector<double>& points,
                                const std::vector<double>& values) -> Result<Component>;

// Bilinear through the points (x[i], y[j]) with values[i][j], held at the edges outside.
// domain_error unless both point lists are as for lookup and values has a finite entry for each
// pair, at most 10000.
[[nodiscard]] auto lookup_2d(const std::vector<double>& x_points,
                             const std::vector<double>& y_points,
                             const std::vector<std::vector<double>>& values, const Expr& x,
                             const Expr& y) -> Result<Expr>;
// Inputs u1, u2, output y = lookup_2d of them.
[[nodiscard]] auto lookup_2d_block(std::string name, const std::vector<double>& x_points,
                                   const std::vector<double>& y_points,
                                   const std::vector<std::vector<double>>& values)
    -> Result<Component>;

enum class Rounding : std::uint8_t { down, nearest };  // nearest: halves go up
enum class Overflow : std::uint8_t { saturate, wrap };

struct FixedFormat {
    unsigned bits = 16;  // 1 ... 52, two's complement when signed
    int fraction = 8;    // -52 ... 52: the value of the lowest bit is 2^-fraction
    bool is_signed = true;
    Rounding rounding = Rounding::nearest;
    Overflow overflow = Overflow::saturate;
};

// The value the format holds for v. domain_error for a bad format or v not finite, and overflow
// when wrapping and |v 2^fraction| is 2^52 or more.
[[nodiscard]] auto quantize(double v, const FixedFormat& format) -> Result<double>;
// The same as an expression in u, which the caller keeps below 2^52 in |u 2^fraction| to wrap.
[[nodiscard]] auto quantized(const Expr& u, const FixedFormat& format) -> Result<Expr>;
// Input u, output y: u quantised at every period.
[[nodiscard]] auto quantizer(std::string name, const FixedFormat& format, double period)
    -> Result<Component>;

// --- Sampled systems and discontinuities ------------------------------------------------------

// A discrete system (system.dt > 0, no delay) run at offset + k dt, from a zero state:
// y = C x + D u held, then x becomes A x + B u. Inputs u1.. and outputs y1.., or u and y where
// there is one; 1 to 64 of each. A transfer function or a controller in z comes here through
// lti::to_state_space. An output without feedthrough (its row of D zero) is ready before other
// parts sample at the same instant; one with it is computed after what it reads through D, and a
// loop back to that input is a domain_error.
// domain_error for another system or an offset that is negative or not finite.
[[nodiscard]] auto discrete_block(std::string name, const lti::StateSpace& system,
                                  double offset = 0.0) -> Result<Component>;
// y follows u at the rate (u - y) / time, but no faster than `rising` upward and `falling`
// downward: a first-order lag of that time constant where the limits are not reached.
// domain_error unless the three are positive and finite, and y0 finite.
[[nodiscard]] auto rate_limiter(std::string name, double rising, double falling, double time,
                                double y0 = 0.0) -> Result<Component>;
// Play of the given width, looked at every period: y stays until u - width/2 or u + width/2
// reaches it. Exact at the looks for an input monotone between them. domain_error unless
// width >= 0, period > 0 and all finite.
[[nodiscard]] auto backlash(std::string name, double width, double period, double y0 = 0.0)
    -> Result<Component>;
// y' = u between the limits; at a limit y is held until u turns back, located by events.
// domain_error unless low < y0 < high, all finite.
[[nodiscard]] auto limited_integrator(std::string name, double low, double high, double y0)
    -> Result<Component>;

// y' = u, with y set to the input `to` whenever the input `reset` rises through 1/2. With limits
// (low < y0 < high, either may be infinite) y is held at a limit as limited_integrator holds it,
// and a value to reset to beyond a limit is brought to it. What u, reset and to are just before
// the instant decides what happens. domain_error for limits that do not contain y0.
[[nodiscard]] auto reset_integrator(std::string name, double y0 = 0.0,
                                    double low = -std::numeric_limits<double>::infinity(),
                                    double high = std::numeric_limits<double>::infinity())
    -> Result<Component>;
// A PID controller with its output limited and the integral drawn back while it is (back
// calculation): with e the input u,
//     v = kp e + i + kd filter (e - w),   w' = filter (e - w),
//     y = min(max(v, low), high),         i' = ki e + (y - v) / tracking.
// Zero state. The instants at which v meets a limit are located. domain_error unless low < high,
// filter > 0, tracking > 0, kd >= 0 and all but the limits finite.
struct AntiWindupPid {
    double kp = 1.0;
    double ki = 0.0;
    double kd = 0.0;
    double filter = 100.0;
    double low = -std::numeric_limits<double>::infinity();
    double high = std::numeric_limits<double>::infinity();
    double tracking = 1.0;
};
[[nodiscard]] auto anti_windup_pid(std::string name, const AntiWindupPid& pid) -> Result<Component>;

// --- State machines and subsystems ---------------------------------------------------------

constexpr std::size_t no_state = std::numeric_limits<std::size_t>::max();

// A memory name and the value it is given, in the input, memory and region names and time.
using Action = std::pair<std::string, Expr>;

struct ChartState {
    std::string name;
    std::size_t parent = no_state;   // an earlier state, or none
    std::size_t initial = no_state;  // of a state with children: the child entered by default
    std::vector<Action> entry = {};
    std::vector<Action> during = {};
    std::vector<Action> exit = {};
};

// From a state (which may have children) to a state, when the guard is positive.
struct ChartTransition {
    std::size_t from = 0;
    std::size_t to = 0;
    Expr guard;
    std::vector<Action> actions = {};
};

struct Region {
    std::string name;  // its output pin: the number of the active state without children
    std::vector<ChartState> states;
    std::size_t initial = 0;  // a state without parent
    std::vector<ChartTransition> transitions;
};

// Regions act side by side.
struct Chart {
    std::vector<std::string> inputs;                     // input pins
    std::vector<std::pair<std::string, double>> memory;  // held values, output pins
    std::vector<Region> regions;                         // in the order they act
};

// A hierarchical and parallel state machine run every `period` from `offset`. The first run
// enters the initial states. At each later run the regions act one after another, each seeing
// what the earlier ones did. A region takes at most one transition: transitions from outer states
// come first, then those from states further in, and among equals the order listed; the first
// whose guard is positive is taken. Then the states left run their exit actions, innermost first,
// the transition its actions, and the states entered their entry actions, outermost first. A
// transition leaves every state up to the nearest state that contains both `from` and `to` and is
// neither, so a transition of a state to itself leaves it and enters it again. With no
// transition, the active states run their during actions, outermost first. Actions run one after
// another in the order written. No history states, no events other than the guards.
// domain_error for unusable or repeated names (those starting with chart_ are reserved), a parent that is not earlier, a state with
// children and no child as initial, an action on a name that is not memory, and more than 64
// states or 256 transitions in a region or 8 regions.
[[nodiscard]] auto chart_block(std::string name, const Chart& chart, double period,
                               double offset = 0.0) -> Result<Component>;

// Taken when the machine is in `from` and `guard`, in the input names and time, crosses zero
// upward. A guard already positive on entering `from` does not fire. Actions set memory names,
// with values computed before any is stored.
struct Transition {
    std::size_t from = 0;
    std::size_t to = 0;
    Expr guard;
    std::vector<std::pair<std::string, Expr>> actions;
};

struct Machine {
    std::size_t states = 2;  // 2 ... 16, numbered from 0
    std::size_t initial = 0;
    std::vector<std::string> inputs;                     // input pins
    std::vector<std::pair<std::string, double>> memory;  // held values, output pins
    std::vector<Transition> transitions;
};

// Output y is the state. When two transitions fire at one instant both act, in their order, so
// guards that can coincide should exclude each other. domain_error for a state out of range, a
// repeated or unusable name, or an action on a name that is not memory.
[[nodiscard]] auto state_machine(std::string name, const Machine& machine) -> Result<Component>;

struct SignalState {
    std::string name;
    Expr rate;
    double initial = 0.0;
};

struct Subsystem {
    std::vector<std::string> inputs;
    std::vector<SignalState> states;
    std::vector<std::pair<std::string, Expr>> outputs;  // in inputs, states and time
};

// The subsystem with an input pin enable: its states move only while enable is high. Outputs
// follow the states and inputs throughout.
[[nodiscard]] auto enabled_subsystem(std::string name, const Subsystem& system)
    -> Result<Component>;
// An input pin trigger: at each rising edge the outputs take the values of their expressions, and
// hold them, zero before the first. domain_error if the subsystem has states.
[[nodiscard]] auto triggered_subsystem(std::string name, const Subsystem& system)
    -> Result<Component>;

// --- Models from text ----------------------------------------------------------------------

// One item per line, '#' starting a comment:
//     resistor r 100            (kind, name, numbers)
//     voltage_source s 5*sin(time)     (the rest of the line is one expression)
//     connect s.p r.p
//     open tip.x
// Kinds: resistor capacitor inductor voltage_source current_source ground ideal_diode mass spring
// damper fixed_point force inertia torsion_spring torsion_damper torque heat_capacitor
// thermal_conductor heat_source temperature_source source gain sum product integrator function.
// The error names the line.
[[nodiscard]] auto parse_model(std::string_view text) -> Checked<Model>;

// --- Sweeps and optimisation ---------------------------------------------------------------

// The model with the parameter "component.name" set. domain_error when there is none.
[[nodiscard]] auto with_parameter(Model model, std::string_view parameter, double value)
    -> Checked<Model>;
// The variable at time `end` for each value of the parameter.
[[nodiscard]] auto sweep(const Model& model, std::string_view parameter,
                         std::span<const double> values, double end, std::string_view variable)
    -> Checked<std::vector<double>>;

struct Optimum {
    std::vector<double> x;
    double cost = 0.0;
    bool converged = false;
};

// Nelder-Mead over the parameters from `start`: a local minimum of the cost of the trajectory,
// not a global one, after at most 30 (parameters + 1) steps: converged says whether the costs
// had settled. Parameter values at which the simulation fails count as infinitely costly.
[[nodiscard]] auto optimize_parameters(const Model& model,
                                       const std::vector<std::string>& parameters,
                                       const std::vector<double>& start, double end,
                                       const std::function<double(const Trajectory&)>& cost)
    -> Checked<Optimum>;

}  // namespace nimblecas::sim
