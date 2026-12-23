# nimblecas.diagram

Diagrams as `graphics::Scene` values, so available as SVG, PNG, PDF and TikZ through
[`nimblecas.graphics`](graphics.md), and graphs as Graphviz DOT or Mermaid text. The same input
gives the same scene.

## What is guaranteed and what is not

| | |
| :--- | :--- |
| Guaranteed | In every layout of a network no two node boxes overlap, and every edge starts and ends on the outlines of its nodes. Wires of a block diagram never pass through a block. Labels lie on the page. |
| Heuristic | The number of crossings. Edges may pass behind nodes (force, circular, grid, curved edges). Edge labels avoid nodes and each other only where one of a few places on the edge is free. |
| Platforms | The force layout uses only addition, multiplication, division and square roots and rounds to whole pixels; a compiler that fuses these differently could still move a node. |

## API

| Name | Purpose |
| :--- | :--- |
| `place`, `draw` | A `Network` under a `Layout`: `layered` (Sugiyama), `force` (Fruchterman-Reingold, fixed start), `tree` (Reingold-Tilford), `circular`, `grid`. |
| `network_of`, `expression_tree` | Networks of a `Graph` and of an `Expr`. |
| `to_dot`, `to_mermaid` | Text for Graphviz and Mermaid, with labels escaped. |
| `state_machine`, `commutative_diagram`, `block_diagram` | Automata, diagrams on a lattice, blocks with ports. |
| `feynman_diagram`, `circuit_diagram` | Particle lines and circuit symbols at given positions. |
| `venn`, `gantt`, `treemap`, `sankey` | Sets (two or three; areas not to scale), schedules, squarified tree maps, flows. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A reference to a missing node, state, port or set; a `tree` layout of a graph that is not a forest; a cycle of flows; a number that is not finite or is negative where a size is meant; a part of length zero. |
| `not_implemented` | Over `kMaxNodes` or `kMaxEdges`, a force layout of more than 400 nodes, or the stated limits of a figure. |

## Example

```cpp
const Network n{.nodes = {{"a\"b", Shape::box}, {"c", Shape::diamond}}, .edges = {{0, 1, "x|y"}}};
const auto dot = to_dot(n);          // digraph { n0 [label="a\"b", shape=box]; ... }
const auto scene = draw(n, Layout::layered);
```

Not implemented: planar layouts, knot and phase diagrams, animation.

## See also

- [`nimblecas.graph`](graph.md), [`nimblecas.plot`](plot.md)
- [Documentation hub](../Index.md)
