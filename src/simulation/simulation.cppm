// Hierarchical simulation models: components with connectors that generate equations, causal
// blocks with signal ports, flattening to a differential-algebraic system of nimblecas::Expr,
// structural analysis, simulation with events and sampled parts, and linearization.
// @author Olumuyiwa Oluwasanmi
//
// Simulation is double precision and approximate. Every failure says what is wrong and names the
// component.

export module nimblecas.simulation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.linear_systems;

export namespace nimblecas::sim {

struct ModelError {
    MathError code = MathError::domain_error;
    std::string message;
};
template <class T>
using Checked = std::expected<T, ModelError>;

}  // namespace nimblecas::sim

// Internal: what SteppedSimulation holds. simulate.cpp has the one implementation.
namespace nimblecas::sim::detail {
struct SteppedRun {
    virtual ~SteppedRun() = default;
    [[nodiscard]] virtual auto time() const -> double = 0;
    [[nodiscard]] virtual auto value(std::string_view name) const -> Result<double> = 0;
    [[nodiscard]] virtual auto advanced(double to, std::span<const std::vector<double>> inputs) const
        -> Checked<std::shared_ptr<const SteppedRun>> = 0;
};
}  // namespace nimblecas::sim::detail

export namespace nimblecas::sim {

// --- Components --------------------------------------------------------------------------

// The derivative in time of a variable: the symbol with a prime appended. u must be a symbol.
[[nodiscard]] auto der(const Expr& u) -> Expr;
// The symbol "time".
[[nodiscard]] auto time_symbol() -> Expr;

enum class Domain : std::uint8_t {
    electrical,     // across voltage, through current
    translational,  // across position, through force
    rotational,     // across angle, through torque
    thermal,        // across temperature, through heat flow
    fluid,          // across pressure, through volume flow
    input,          // a signal read by the component
    output,         // a signal the component sets
    magnetic,       // across magnetomotive force, through rate of flux
    pneumatic,      // across absolute pressure, through mass flow
    chemical,       // across concentration, through molar flow
};

// across and through are names of variables of the component; through flows into it. A signal pin
// has only across.
struct Pin {
    std::string name;
    Domain domain = Domain::electrical;
    std::string across;
    std::string through;
};

// When `when` crosses zero in the direction (+1 upward, -1 downward, 0 both), the assignments are
// made at once, each value computed before any is stored. A target is a discrete variable or a
// state.
struct Event {
    Expr when;
    int direction = 0;
    std::vector<std::pair<std::string, Expr>> assign;
};

// At offset + k period the assignments are made to discrete variables, which hold between. At one
// instant the samplers act in stages 0, 1 and 2 (any other is a domain_error). Within a stage a
// sampler that reads, through the equations, a value that another one sets acts after it, so
// that direct feedthrough takes no time; the others see the same values. A loop of such readings
// is a domain_error that names the parts, unless the samplers have one period and offsets that
// never meet. A part's direct reading of its own discrete variables is its memory and no loop. A
// sequential sampler acts after the others of its stage and makes its assignments one after
// another, each seeing those before.
struct Sampler {
    double period = 0.0;
    double offset = 0.0;
    std::vector<std::pair<std::string, Expr>> assign;
    std::uint8_t stage = 1;
    bool sequential = false;
};

// variable(t) = input(t - tau), tau > 0, and `history` while t < tau. The variable is declared
// by this entry and is known to the equations, which makes it no unknown of theirs. The input is
// kept as pieces of polynomials of degree 8 within the simulation's tolerances, no step is
// longer than tau, and the instants at which the input can jump or bend (the start, events and
// sampling instants) are met again tau later, and so on through further delays to the eighth
// order.
struct Delay {
    std::string variable;
    Expr input;
    double tau = 0.0;
    double history = 0.0;
};

// Equations are expressions that equal zero, in the component's own names, their derivatives
// (der) and time.
struct Component {
    std::string name;  // unique in its model, without '.' and primes
    std::vector<std::string> variables;
    std::vector<std::pair<std::string, double>> parameters;
    std::vector<std::pair<std::string, double>> discrete;  // with initial values
    std::vector<Expr> equations;
    std::vector<Pin> pins;
    std::vector<std::pair<std::string, double>> initial;  // conditions that must hold at the start
    std::vector<std::pair<std::string, double>> guesses;  // first guesses, nothing more
    std::vector<Event> events;
    std::vector<Sampler> samplers;
    Expr stored = Expr::integer(0);  // energy held
    Expr loss = Expr::integer(0);    // power that leaves the model here
    Expr supply = Expr::integer(0);  // power that a source puts in
    std::vector<Delay> delays = {};
};

struct Model {
    std::vector<Component> components;
    std::vector<std::pair<std::string, std::string>> connections;  // "component.pin"
    std::vector<std::string> open;  // pins left unconnected on purpose: nothing flows
};

// The model with the parts of `part` added under "prefix_": hierarchy by composition.
[[nodiscard]] auto include(Model model, const Model& part, std::string_view prefix) -> Model;

// --- Libraries -----------------------------------------------------------------------------

// Two-pin electrical parts have pins p and n, v = v(p) - v(n), i into p.
[[nodiscard]] auto resistor(std::string name, double resistance) -> Component;
[[nodiscard]] auto capacitor(std::string name, double capacitance, double v0 = 0.0) -> Component;
[[nodiscard]] auto inductor(std::string name, double inductance, double i0 = 0.0) -> Component;
// The value may use time.
[[nodiscard]] auto voltage_source(std::string name, const Expr& value) -> Component;
[[nodiscard]] auto current_source(std::string name, const Expr& value) -> Component;  // p to n inside
[[nodiscard]] auto signal_voltage_source(std::string name) -> Component;  // input pin u
[[nodiscard]] auto voltage_sensor(std::string name) -> Component;         // output pin y
[[nodiscard]] auto ground(std::string name) -> Component;                 // pin p
// i = saturation (exp(v / thermal) - 1)
[[nodiscard]] auto diode(std::string name, double saturation, double thermal) -> Component;
// Ideal: a short while it conducts, open otherwise, switched by events.
[[nodiscard]] auto ideal_diode(std::string name) -> Component;
// Ideal: open before t = closes_at and a short after.
[[nodiscard]] auto ideal_switch(std::string name, double closes_at) -> Component;
// Pins p1 n1 p2 n2: v1 = ratio v2, ratio i1 + i2 = 0.
[[nodiscard]] auto transformer(std::string name, double ratio) -> Component;
// Controlled sources, pins p1 n1 (the control) and p2 n2 (the output), v = v(p) - v(n), i into p.
// The voltage controlled ones draw no control current: v2 = gain v1, and i2 = conductance v1.
// The current controlled ones have no control voltage: v2 = resistance i1, and i2 = gain i1.
[[nodiscard]] auto voltage_controlled_voltage_source(std::string name, double gain) -> Component;
[[nodiscard]] auto voltage_controlled_current_source(std::string name, double conductance)
    -> Component;
[[nodiscard]] auto current_controlled_voltage_source(std::string name, double resistance)
    -> Component;
[[nodiscard]] auto current_controlled_current_source(std::string name, double gain) -> Component;
// Ideal op-amp, pins plus, minus, out: v(plus) = v(minus), no input current.
[[nodiscard]] auto op_amp(std::string name) -> Component;
// Pins p, n and the rotational flange shaft: v = r i + l i' + k phi', torque on the load k i.
[[nodiscard]] auto dc_motor(std::string name, double resistance, double inductance, double constant)
    -> Component;

// Translational parts: pins a and b, or one pin flange; positions along one axis.
[[nodiscard]] auto mass(std::string name, double m, double s0 = 0.0, double v0 = 0.0) -> Component;
// Force stiffness (s(b) - s(a) - length) pulls the ends together.
[[nodiscard]] auto spring(std::string name, double stiffness, double length = 0.0) -> Component;
[[nodiscard]] auto damper(std::string name, double coefficient) -> Component;
[[nodiscard]] auto fixed_point(std::string name, double position = 0.0) -> Component;  // flange
[[nodiscard]] auto force(std::string name, const Expr& value) -> Component;            // flange
// Against the ground: viscous v + coulomb tanh(v / smoothing).
[[nodiscard]] auto friction(std::string name, double viscous, double coulomb, double smoothing)
    -> Component;

[[nodiscard]] auto inertia(std::string name, double j, double phi0 = 0.0, double w0 = 0.0)
    -> Component;
[[nodiscard]] auto torsion_spring(std::string name, double stiffness, double angle = 0.0)
    -> Component;
[[nodiscard]] auto torsion_damper(std::string name, double coefficient) -> Component;
[[nodiscard]] auto fixed_angle(std::string name, double angle = 0.0) -> Component;
[[nodiscard]] auto torque(std::string name, const Expr& value) -> Component;
// Pins a, b: phi(a) = ratio phi(b), no loss.
[[nodiscard]] auto gear(std::string name, double ratio) -> Component;

// Thermal parts. Temperatures are absolute where radiation is used.
[[nodiscard]] auto heat_capacitor(std::string name, double capacity, double t0) -> Component;
[[nodiscard]] auto thermal_conductor(std::string name, double conductance) -> Component;  // a, b
[[nodiscard]] auto convection(std::string name, double coefficient, double area) -> Component;
// emissivity sigma area (Ta^4 - Tb^4), sigma the Stefan-Boltzmann constant.
[[nodiscard]] auto radiation(std::string name, double emissivity, double area) -> Component;
[[nodiscard]] auto heat_source(std::string name, const Expr& value) -> Component;  // port
[[nodiscard]] auto temperature_source(std::string name, const Expr& value) -> Component;  // port

// Fluid parts, incompressible. A tank is open: its port pressure is density gravity level.
[[nodiscard]] auto tank(std::string name, double area, double density, double gravity, double h0)
    -> Component;
[[nodiscard]] auto pipe(std::string name, double resistance) -> Component;  // a, b
[[nodiscard]] auto pump(std::string name, const Expr& pressure_rise) -> Component;  // a to b
[[nodiscard]] auto reservoir(std::string name, double pressure) -> Component;       // port

// Causal blocks. Inputs u (u1, u2), output y.
[[nodiscard]] auto source(std::string name, const Expr& value) -> Component;
[[nodiscard]] auto gain(std::string name, double k) -> Component;
[[nodiscard]] auto sum_block(std::string name, double k1, double k2) -> Component;
[[nodiscard]] auto product_block(std::string name) -> Component;
[[nodiscard]] auto integrator(std::string name, double y0 = 0.0) -> Component;
[[nodiscard]] auto function_block(std::string name, const Expr& of_u) -> Component;  // in "u"
// y holds of_u (an expression in u) sampled at offset + k period.
[[nodiscard]] auto sampled_block(std::string name, const Expr& of_u, double period,
                                 double offset = 0.0) -> Component;
// y is the sample of u one period before.
[[nodiscard]] auto unit_delay(std::string name, double period, double y0 = 0.0) -> Component;
// y(t) = u(t - tau) exactly, `history` while t < tau: a Delay. It is not linearized and no code
// is generated for it. tau that is not positive and finite is refused by flatten.
[[nodiscard]] auto transport_delay(std::string name, double tau, double history = 0.0)
    -> Component;
// The static map y = K u: inputs u1.. and outputs y1.. (u and y where there is one). It does the
// work of a multiplexer, a selector or a sum of vector signals. domain_error for an empty matrix,
// an entry that is not finite or more than 64 rows or columns.
[[nodiscard]] auto matrix_gain(std::string name, const lti::RealMatrix& k) -> Result<Component>;
// The connections of a vector signal: from1 to to1, ..., fromN to toN. A vector signal is that
// many scalar ones; nothing checks here that the pins exist, flatten does.
[[nodiscard]] auto bus(std::string_view from, std::string_view to, std::size_t width)
    -> std::vector<std::pair<std::string, std::string>>;
// A continuous model from a zero state, x' = A x + B u, y = C x + D u, with inputs u1.. and
// outputs y1.., or u and y where there is one. domain_error unless it is a model without delay
// and dt = 0, with 1 to 64 inputs and outputs.
[[nodiscard]] auto linear_block(std::string name, const lti::StateSpace& system)
    -> Result<Component>;

// --- Flattening and analysis --------------------------------------------------------------

struct Equation {
    Expr residual;
    std::string origin;  // the component, or the connection
};

struct FlatModel {
    std::vector<std::string> variables;  // "component.variable"
    std::vector<Equation> equations;
    std::vector<std::pair<std::string, double>> parameters;
    std::vector<std::pair<std::string, double>> discrete;
    std::vector<std::pair<std::string, double>> initial;
    std::vector<std::pair<std::string, double>> guesses;
    std::vector<Delay> delays;  // their variables are among `discrete`
    std::vector<Event> events;
    std::vector<std::string> event_origins;
    std::vector<Sampler> samplers;
    Expr stored = Expr::integer(0);
    Expr loss = Expr::integer(0);
    Expr supply = Expr::integer(0);
};

[[nodiscard]] auto flatten(const Model& model) -> Checked<FlatModel>;

struct Block {
    std::vector<std::size_t> equations;  // positions in Structure::system
    std::vector<std::string> unknowns;
    std::vector<std::string> tearing;  // a set that leaves the rest solvable one by one
};

// One level of the choice of dummy derivatives: of the candidates, as many as there are equations
// are solved for instead of integrated.
struct Choice {
    std::vector<std::size_t> equations;  // positions in Structure::system
    std::vector<std::string> candidates;
    std::vector<std::string> chosen;
};

struct Structure {
    std::vector<Choice> choices;
    std::vector<std::size_t> differentiations;  // of each equation of the flat model
    std::size_t index = 0;  // 1 + the largest of those, 0 for a pure differential system
    std::vector<std::string> states;    // integrated
    std::vector<std::string> unknowns;  // solved for at every instant
    std::vector<Equation> system;       // the equations and their derivatives used
    std::vector<Block> blocks;          // in the order of solution
};

// Matching, Pantelides index reduction, choice of dummy derivatives at the initial values, block
// lower triangular form and tearing. Over- and underdetermined and structurally singular models
// are refused. The dummy derivatives are those of the initial values; simulate chooses again
// when their pivots become small.
[[nodiscard]] auto analyze(const FlatModel& flat) -> Checked<Structure>;

// --- Simulation ----------------------------------------------------------------------------

// The tolerances of the integration. `absolute` is in the units of each state: states much
// smaller than 1, such as the flux of a small core, need it smaller in proportion.
struct SimulationOptions {
    double relative = 1e-8;
    double absolute = 1e-10;
    std::size_t samples = 101;
    std::size_t max_events = 1000;
    // The longest step of the integration, or 0 for what the inputs ask for: a quarter period
    // of sin, cos and tan of a t + b, half a unit of floor of it, half the width of a Gaussian
    // exp of a quadratic in t while within 7 widths of its peak, and a stop wherever the argument
    // of sign or abs, or the difference in min or max, crosses zero linearly in t; each also one
    // delay later, to the third delay. An input whose scale is not of these forms (a chirp, a
    // Lorentzian, a function of the states) can be stepped over, and so can an event that such a
    // function makes: give max_step then. A value above 0 limits the steps besides.
    double max_step = 0.0;
    // Keep the solution between the samples too, for values_between.
    bool dense = false;
};

struct EventRecord {
    double time = 0.0;
    std::string origin;
};

// All variables over [from, to], where nothing jumps: their values at the 9 Chebyshev points
// (from + to)/2 + (to - from)/2 cos((2 i + 1) pi/18), i = 0 .. 8, by point and then by name.
struct DensePiece {
    double from = 0.0;
    double to = 0.0;
    std::array<std::vector<double>, 9> values;
};

struct Trajectory {
    std::vector<double> times;
    std::vector<std::string> names;           // every variable and derivative, discrete ones too
    std::vector<std::vector<double>> values;  // one row per time
    std::vector<double> stored;               // energy held
    std::vector<double> supplied;             // energy put in by sources so far
    std::vector<double> lost;                 // energy lost so far
    // Energy that left in jumps, at events and samples, so far: stored(t) - stored(0) =
    // supplied - lost - jumped.
    std::vector<double> jumped;
    std::size_t reselections = 0;  // times the states were chosen again
    std::vector<EventRecord> events;
    Structure structure;
    std::vector<DensePiece> pieces;  // with SimulationOptions::dense, in the order of time
};

// From time 0 to end. Chattering (more than max_events events, or events that pile up at one
// time) is not_converged and names the component.
[[nodiscard]] auto simulate(const Model& model, double end, const SimulationOptions& options = {})
    -> Checked<Trajectory>;
// The values of one variable.
[[nodiscard]] auto series(const Trajectory& trajectory, std::string_view name)
    -> Result<std::vector<double>>;
// Every variable, in the order of Trajectory::names, at any time from 0 to the end of a simulation
// with SimulationOptions::dense; domain_error without it and at other times. Between the steps the
// solver's own interpolation is followed to 10 times its tolerances; derivatives of states, which
// that interpolation has with fewer digits, as closely as it gives them. Where a variable jumps,
// `before` chooses the value ahead of the jump.
[[nodiscard]] auto values_between(const Trajectory& trajectory, double time, bool before = false)
    -> Result<std::vector<double>>;

// The same model simulated again and again with other values of some of its parameters
// ("component.name", in the order in which each call gives the values): flattened, analyzed and
// compiled once, here. A call gives what simulate would give for the model with those values,
// except that the choices of which unknowns to solve for are those made for the model's own
// values: where one of them vanishes for other values, a call fails that simulate would not.
// domain_error for a parameter that the model does not have, and in a call for another number
// of values or one that is not finite.
using Repeated = std::function<Checked<Trajectory>(std::span<const double>)>;
[[nodiscard]] auto repeated_simulation(const Model& model,
                                       std::span<const std::string> parameters, double end,
                                       const SimulationOptions& options = {}) -> Checked<Repeated>;

// A model simulated in pieces, with inputs that the caller sets for each piece. A value of this
// type is one state of the simulation: advanced() gives another and leaves this one as it was, so
// that a piece can be done again.
class SteppedSimulation {
public:
    // The inputs are parameters ("component.name"). `horizon` is a time that no piece goes beyond;
    // the options as for simulate, without samples. The simulation starts with the parameters'
    // own values.
    [[nodiscard]] static auto start(const Model& model, std::span<const std::string> inputs,
                                    double horizon, const SimulationOptions& options = {})
        -> Checked<SteppedSimulation>;
    [[nodiscard]] auto time() const -> double;
    // The state at `to`, from time() on. inputs holds for each input the coefficients of a polynomial
    // in t - time(), the constant first, 1 to 4 of them. An input that jumps at time() can cause
    // events, and with to = time() that is all that happens. domain_error for another number of
    // inputs or a time out of range.
    [[nodiscard]] auto advanced(double to, std::span<const std::vector<double>> inputs) const
        -> Checked<SteppedSimulation>;
    // A variable, derivative or parameter at time(); domain_error for another name.
    [[nodiscard]] auto value(std::string_view name) const -> Result<double>;

private:
    explicit SteppedSimulation(std::shared_ptr<const detail::SteppedRun> run)
        : run_(std::move(run)) {}
    std::shared_ptr<const detail::SteppedRun> run_;
};

// x' = A x + B u, y = C x + D u about the initial point: x the states, u the named parameters,
// y the named variables.
[[nodiscard]] auto linearize(const Model& model, std::span<const std::string> inputs,
                             std::span<const std::string> outputs) -> Checked<lti::StateSpace>;
// The same with the named states at the given values, time 0.
[[nodiscard]] auto linearize_at(const Model& model,
                                std::span<const std::pair<std::string, double>> point,
                                std::span<const std::string> inputs,
                                std::span<const std::string> outputs) -> Checked<lti::StateSpace>;

struct OperatingPoint {
    std::vector<std::pair<std::string, double>> states;
    lti::StateSpace linear;  // about that point
};

// A rest point, x' = 0 at time 0, by Newton's method from the initial values; which one depends on
// them. not_converged when it is not found in 50 steps, and an error when the linearisation there
// is singular.
[[nodiscard]] auto operating_point(const Model& model, std::span<const std::string> inputs,
                                   std::span<const std::string> outputs)
    -> Checked<OperatingPoint>;

// C++23 source of `void <name>_rates(double time, std::span<const double, S> x,
// std::span<double, S> dx)` and `void <name>_step(double time, double dt,
// std::span<double, S> x)`, one classical Runge-Kutta step, with the states in the order
// <name>_states and their start in <name>_start. Parameters are compiled in. It needs <algorithm>,
// <array>, <cmath>, <numbers>, <span> and <string_view>, or import std. not_implemented for a
// model with events, samplers, delays or equations solved by iteration: model_source does those.
[[nodiscard]] auto step_source(const Model& model, std::string_view name) -> Checked<std::string>;

// C++23 source of a model with events and samplers: `struct <name>_model` holding the time and
// every variable, `<name>_names` for them, `<name>_model <name>_init()`, and
// `bool <name>_advance(<name>_model&, double dt)`. States are advanced by classical Runge-Kutta
// steps no longer than dt that end on the sampling instants; an event is found by halving the step
// in which its condition changes sign, so two changes within one step are missed, and dt has to
// be short against that. advance returns false after 1000 events in one call, or when a value is
// not finite. Equations that need iteration are solved by Newton's method from the last solution,
// and make all values NaN where it fails. A delayed input is kept as one cubic piece for each step, and steps
// also end one delay after each jump, up to 5 delays later; then the model holds a std::vector and is
// not for places without a heap. It needs what step_source needs, <cstdint> and <limits>, with
// delays also <utility> and <vector>.
[[nodiscard]] auto model_source(const Model& model, std::string_view name) -> Checked<std::string>;

}  // namespace nimblecas::sim

// Internal, shared by the implementation units.
namespace nimblecas::sim::detail {

// What the functions of time in a model ask of the integration.
struct Window {
    double from = 0.0;
    double to = 0.0;
    double step = 0.0;
};
struct InputScales {
    double step = 0.0;  // everywhere, or 0
    std::vector<Window> windows;
    std::set<double> stops;
};
auto input_scales(const FlatModel& flat, double end) -> InputScales;

using Values = std::unordered_map<std::string, double>;

auto fail(MathError code, std::string message) -> std::unexpected<ModelError>;
// Of each sampler, its place among those of its stage: 0 for one that reads nothing that another
// of them is about to set, else one more than the greatest it reads. domain_error, naming the
// parts, for a loop.
auto sample_order(const FlatModel& flat, const Structure& structure)
    -> Checked<std::vector<std::size_t>>;
// For transform_error: a numerical error with what it was about.
inline auto about(std::string message) {
    return [message = std::move(message)](MathError code) {
        return ModelError{.code = code, .message = message};
    };
}
// step on each item in turn, up to the first error.
template <class Range, class Step>
auto each(Range&& range, Step step) {
    std::invoke_result_t<Step&, std::ranges::range_reference_t<Range>> out{};
    for (auto&& item : range) {
        out = std::move(out).and_then([&] { return step(item); });
        if (!out) {
            break;
        }
    }
    return out;
}
auto symbols(const Expr& e, std::set<std::string>& into) -> void;
auto rename(const Expr& e, const std::unordered_map<std::string, std::string>& names) -> Expr;

// analyze, choosing the dummy derivatives by the largest pivots at the given values if any.
auto analyze_at(const FlatModel& flat, const std::optional<Values>& current) -> Checked<Structure>;
// First values of the variables: the parameters, initial conditions and guesses, and what follows
// from them by equations with one unknown left that enters linearly, as connections do.
auto first_values(const FlatModel& flat) -> Values;
// The product of the pivots of elimination with full pivoting: how far from dependent rows are.
auto volume(std::vector<std::vector<double>> rows) -> double;

struct Solver;  // in the internal partition :solver
// The blocks as programs: what can be solved by assignment is, so that aliases cost nothing, and
// Newton's method runs over tearing variables only.
auto prepare(const FlatModel& flat, const Structure& s) -> Checked<Solver>;
// Solves for the unknowns in `values`, one per slot.
// At most `limit` Newton steps in each stage.
auto solve(const Solver& solver, std::vector<double>& values, std::vector<double>& work,
           int limit = 200) -> Checked<void>;

}  // namespace nimblecas::sim::detail
