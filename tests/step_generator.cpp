// Writes the code of the models in tests/step_model.inc to plant_step.inc, plant_hybrid.inc and plant_loop.inc
// in the working directory.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.blocks;

#include "step_model.inc"

auto main() -> int {
    const auto source = nimblecas::sim::step_source(step_model(), "plant");
    if (!source) {
        std::println("{}", source.error().message);
        return 1;
    }
    const auto hybrid = nimblecas::sim::model_source(event_model(), "hybrid");
    if (!hybrid) {
        std::println("{}", hybrid.error().message);
        return 1;
    }
    const auto loop = nimblecas::sim::model_source(loop_model(), "loops");
    if (!loop) {
        std::println("{}", loop.error().message);
        return 1;
    }
    std::ofstream out("plant_step.inc", std::ios::binary);
    out << *source;
    std::ofstream second("plant_hybrid.inc", std::ios::binary);
    second << *hybrid;
    std::ofstream third("plant_loop.inc", std::ios::binary);
    third << *loop;
    return out && second && third ? 0 : 1;
}
