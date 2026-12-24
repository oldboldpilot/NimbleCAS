// Diagrams of simulation models: their components and how they are connected.
// @author Olumuyiwa Oluwasanmi
//
// A model of signal blocks alone is drawn as a block diagram, with the signal from left to right. Where physical components are connected,
// each is a node; a line without an arrow joins their pins, and an arrow is a signal. The parts of an included model stand under their
// names with the prefix.
//
// Errors: domain_error for two components of one name, a connection to a pin that does not exist, or between a signal and a physical pin;
// not_implemented over the limits of nimblecas.diagram.

export module nimblecas.model_diagrams;

import std;
import nimblecas.core;
import nimblecas.diagram;
import nimblecas.graphics;
import nimblecas.simulation;

export namespace nimblecas::model_diagrams {

struct ModelOptions {
    std::string title{};
    bool dark{false};
    bool parameters{false};  // with the numbers of each component, as in "r (R = 100)"
};

// One node for each component in its order. The signals of an output go to every input that is connected with it, also through other
// inputs; physical connections stay as they are, with the names of the pins where a component has more than two.
[[nodiscard]] auto model_network(const sim::Model& model, bool parameters = false) -> Result<diagram::Network>;

[[nodiscard]] auto model_diagram(const sim::Model& model, const ModelOptions& options = {}) -> Result<graphics::Scene>;
// The same for a model in the text form of blocks::parse_model, whose message says what is wrong with a text that is refused here.
[[nodiscard]] auto model_diagram(std::string_view text, const ModelOptions& options = {}) -> Result<graphics::Scene>;

}  // namespace nimblecas::model_diagrams
