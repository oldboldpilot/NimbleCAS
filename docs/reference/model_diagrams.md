# nimblecas.model_diagrams

Diagrams of simulation models: their components and how they are connected. A model of signal blocks alone draws as a block diagram with signals left to right. When physical components are connected, each is a node; lines without arrows join their pins, and arrows are signals. Parts of included models stand under their names with the prefix.

## Guarantees and limits

| Property | Details |
| :--- | :--- |
| Signals alone | A block diagram, with the signal from left to right and feedback below the blocks. |
| Physical components | Each component is a node, and a line without an arrow joins two pins. A model without signals is drawn without crossings where that is possible. |
| Signal routing | An output reaches every input connected to it, also through intermediate inputs. Physical connections stay as they are. |
| Pin naming | Names shown where a component has more than two pins. |

## API

| Name | Purpose |
| :--- | :--- |
| `ModelOptions` | Input struct for rendering. Contains: `title` (string), `dark` (boolean), `parameters` (show component numbers, e.g. "r (R = 100)"). |
| `model_network(model, parameters)` | The model as a `diagram::Network`: a node for each component in its order, an edge for each physical connection, and one from each output to each input that its signal reaches. |
| `model_diagram(model, options)` | The picture of a `sim::Model`. |
| `model_diagram(text, options)` | The same for a model in the text form of `blocks::parse_model`. For a text that is refused, `blocks::parse_model` itself says which line is wrong. |

## From text: model_diagrams.model_diagram

The command takes the model as text, one item in a line, and the options by name:

```text
model_diagrams.model_diagram("source r time\ngain k 4\nintegrator y\nconnect r.y k.u\nconnect k.y y.u", title = "signals")
```

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Two components of one name, a connection to a pin that does not exist, or one between a signal and a physical pin. |
| `not_implemented` | The limits of [`diagram`](diagram.md) are passed. |

For a text the code of the error of `blocks::parse_model` is passed on.

## Example

This C++ example from the test `networks` creates a feedback loop and verifies the network structure:

```cpp
import nimblecas.simulation;
import nimblecas.diagram;

auto loop() -> sim::Model {
    return {.components = {sim::source("r", sim::time_symbol()), sim::sum_block("difference", 1.0, -1.0), sim::gain("k", 4.0), sim::integrator("y")},
            .connections = {{"r.y", "difference.u1"}, {"difference.y", "k.u"}, {"k.y", "y.u"}, {"y.y", "difference.u2"}},
            .open = {}};
}
t.with(model_network(loop()), "the loop", [&](const diagram::Network& n) {
    t.expect(n.nodes.size() == 4 && n.nodes[1].label == "difference" && n.nodes[1].shape == diagram::Shape::box, "four blocks");
    const std::vector<diagram::Edge> expected{{0, 1, "u1"}, {1, 2}, {2, 3}, {3, 1, "u2"}};
    t.expect(std::ranges::is_permutation(n.edges, expected), "the way of the signal");
});
```

## Tests

Tests are in `tests/model_diagrams_tests.cpp`, laws in `tests/fuzz/model_diagrams_fuzz.cpp`.

| Test | What it checks |
| :--- | :--- |
| `networks` | Feedback loop has four blocks (source, sum, gain, integrator) in correct order. Output reaches second input through the first. Numbers shown with `parameters = true`. Signal lines go from outputs to inputs. Physical connections have no arrows. |
| `refused` | Duplicate component names are rejected. Connections to nonexistent components or pins are rejected. Signals cannot connect to physical pins. Text without required numbers is rejected. |
| `golden` | Rendered models (feedback loop, resonant circuit with physical components, motor drive system) as SVG and PNG match golden references. |
| law `model_network` | The edges are those that follow from the connections, found pin by pin. |
| law `model_diagram` | The pictures are sound as SVG and PNG, with every label on the page. |
| `model_diagram: text` | Any text is drawn or refused. |

## See also

- [`nimblecas.simulation`](simulation.md)
- [`nimblecas.diagram`](diagram.md)
- [`nimblecas.graphics`](graphics.md)
- [`nimblecas.blocks`](blocks.md)
- [Knots, phases and models](../guides/gallery.md#knots-phases-and-models)
- [Documentation hub](../Index.md)
