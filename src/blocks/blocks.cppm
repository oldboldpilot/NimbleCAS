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

// --- State machines and subsystems ---------------------------------------------------------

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
// not a global one, after at most 60 (parameters + 1) steps: converged says whether the costs
// had settled. Parameter values at which the simulation fails count as infinitely costly.
[[nodiscard]] auto optimize_parameters(const Model& model,
                                       const std::vector<std::string>& parameters,
                                       const std::vector<double>& start, double end,
                                       const std::function<double(const Trajectory&)>& cost)
    -> Checked<Optimum>;

}  // namespace nimblecas::sim
