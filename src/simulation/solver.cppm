// Internal partition of nimblecas.simulation: the compiled equations, which simulate.cpp makes and codegen.cpp writes as
// source. Users of the interface do not depend on nimblecas.tape.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simulation:solver;

import std;
import nimblecas.tape;

namespace nimblecas::sim::detail {

// A straight-line program over the slots. It assigns `assigned`; when `torn` is not empty it is
// first solved for them by Newton's method.
struct Stage {
    tape::Tape program;  // the assigned values, then the residuals, then their Jacobian by rows
    std::vector<std::size_t> assigned;
    std::vector<std::size_t> torn;
    std::string origins;
    bool linear = false;  // in the torn unknowns: one Newton step solves it
};

struct Solver {
    std::vector<std::string> names;  // the slots: time, parameters, discrete, variables
    std::unordered_map<std::string, std::size_t> slot;
    std::vector<Stage> stages;
};

}  // namespace nimblecas::sim::detail
