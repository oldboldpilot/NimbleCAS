// Co-simulation: units that each solve their own equations and exchange signals at communication points.
// @author Olumuyiwa Oluwasanmi
//
// A unit is a model of nimblecas.simulation or anything else that can be advanced from a state over a piece
// of time with given inputs. States are values: a step that is refused is done again from the state before.
// Double precision and approximate: besides the errors of the units there is that of the coupling.

export module nimblecas.cosimulation;

import std;
import nimblecas.core;
import nimblecas.simulation;

export namespace nimblecas::sim {

struct UnitStep {
    std::any state;
    std::vector<double> outputs;
};
struct CosimulationUnit {
    std::string name;  // without '.'
    std::vector<std::string> inputs;
    std::vector<std::string> outputs;
    std::any start;  // the state at time 0
    // The state and the outputs at `to`, from the state at `from` <= to. Each input is a polynomial in
    // t - from, the constant first, of 1 to 4 coefficients. With to = from only the outputs that depend on
    // the inputs without delay, and events that these cause, change. The state given is left as it was.
    std::function<Checked<UnitStep>(const std::any& state, double from, double to,
                                    std::span<const std::vector<double>> inputs)>
        advance;
};

// A model with parameters ("component.name") as inputs and variables as outputs, up to the time `horizon`.
[[nodiscard]] auto model_unit(std::string name, const Model& model, std::span<const std::string> inputs,
                              std::span<const std::string> outputs, double horizon,
                              const SimulationOptions& options = {}) -> Checked<CosimulationUnit>;

// An output "unit.name" read by an input "unit.name". An output can go to many inputs.
struct SignalLink {
    std::string from;
    std::string to;
};

enum class Coupling : std::uint8_t {
    jacobi,        // every unit takes the step with inputs extrapolated from the last points
    gauss_seidel,  // in the order of the list, with the new outputs of the units before it
    iterated,      // until the inputs at the new point are the outputs there, by Broyden's method
};
struct CosimulationOptions {
    Coupling coupling = Coupling::jacobi;
    double step = 1e-2;  // between communication points; the longest with a tolerance
    // The degree of the polynomials for the inputs, 0 to 3: an error of the coupling of order degree + 1 in
    // the step. The first steps are repeated until their inputs have the full degree too.
    std::size_t degree = 1;
    // With a value above 0 the step is chosen, at most `step`, such that the inputs used and the outputs that
    // they stand for differ by about tolerance (1 + |value|), as one step against two half steps shows; the
    // half steps are kept. Where a signal jumps, the step is so short that the jump does as little harm.
    double tolerance = 0.0;
    double iteration_tolerance = 1e-10;  // of iterated coupling, and of the loops without delay at the start
    std::size_t max_iterations = 50;
};
struct CosimulationResult {
    std::vector<double> times;             // the communication points, 0 first
    std::vector<std::string> names;        // "unit.output"
    std::vector<std::vector<double>> values;  // one row per time
    std::size_t rejected = 0;    // steps done again with a shorter one
    std::size_t iterations = 0;  // of the coupling, over all steps
};
// From time 0 to end. `fixed` gives constant values to inputs that no link reaches. At the start the
// outputs and the inputs of loops without delay are solved for together; at later points jacobi and
// gauss_seidel give each unit the outputs of the others once more, in order, so that such a loop is closed
// only up to one pass. domain_error names an input with no source or with two, or a name that does not
// exist; not_converged a loop that Broyden's method does not close, or a step below 1e-12 of the end.
[[nodiscard]] auto cosimulate(std::span<const CosimulationUnit> units, std::span<const SignalLink> links,
                              std::span<const std::pair<std::string, double>> fixed, double end,
                              const CosimulationOptions& options = {}) -> Checked<CosimulationResult>;
// The values of one output.
[[nodiscard]] auto series(const CosimulationResult& result, std::string_view name) -> Result<std::vector<double>>;

}  // namespace nimblecas::sim
