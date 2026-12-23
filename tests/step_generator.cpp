// Writes the step of tests/step_model.inc to plant_step.inc in the working directory.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;

#include "step_model.inc"

auto main() -> int {
    const auto source = nimblecas::sim::step_source(step_model(), "plant");
    if (!source) {
        std::println("{}", source.error().message);
        return 1;
    }
    std::ofstream out("plant_step.inc", std::ios::binary);
    out << *source;
    return out ? 0 : 1;
}
