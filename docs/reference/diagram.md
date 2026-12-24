# nimblecas.diagram

Diagrams as `graphics::Scene` values, so available as SVG, PNG, PDF and TikZ through
[`nimblecas.graphics`](graphics.md). Graphs can also be written as Graphviz DOT or Mermaid text.
The same input gives the same scene.

The module draws graphs in six layouts (ways of placing the nodes), expression trees, state
machines, commutative diagrams (objects joined by arrows), block diagrams, Feynman diagrams, circuit
diagrams, Venn diagrams, Gantt charts (task schedules), tree maps and Sankey charts (flows).

## What is guaranteed and what is not

| | |
| :--- | :--- |
| Guaranteed | In every layout of a network no two node boxes overlap. In the layout `planar` no two edges cross, and none touches a node that is not its end. Every edge starts on the outline of its first node and ends on the outline of its second. The wires of a block diagram never pass through a block. The same input gives the same scene. |
| Heuristic | The number of crossings between edges. Edges may pass behind nodes that are not their ends (force, circular and grid layouts, and curved edges). Edge labels may touch each other. |

## API

### Constants and types

| Name | Purpose |
| :--- | :--- |
| `kMaxNodes` | 2000: the most nodes of a network, states or objects in a figure. |
| `kMaxEdges` | 4000: the most edges of a network. |
| `Shape` | The outline of a node: `box`, `rounded`, `ellipse`, `circle`, `double_circle`, `diamond` or `plain`. |
| `Dash` | The line style of an edge: `solid`, `dashed` or `dotted`. |
| `Node` | A node with a `label` and a `shape` (default `rounded`). |
| `Edge` | An edge from node index `from` to node index `to`, with a `label`, a `dash` style, and `arrow` (default true): false for a line without a direction in a directed network. |
| `Network` | Nodes, edges, and `directed` (default true). |
| `Layout` | The placement method: `layered`, `force`, `tree`, `circular`, `grid` or `planar`. |
| `Placement` | The result of `place`: the `centres` of the nodes, their `sizes` (width and height), a polyline `routes` for each edge, and the `width` and `height` of the drawing. |
| `Options` | A `title` (default none) and `dark` (default false). Used by all the figures. |
| `Transition` | A state machine arrow: `from` state, `to` state, and `label`. |
| `Object` | An object of a commutative diagram: its `label`, `row` and `column`. |
| `Block` | A block with a `label`, `inputs` and `outputs` (each default 1). |
| `Wire` | A wire from output `output` of block `from` to input `input` of block `to`. |
| `Propagator` | The kind of a Feynman line: `fermion`, `antifermion`, `photon`, `gluon`, `scalar` or `ghost`. |
| `Line` | A Feynman line between vertices `from` and `to`, with a `kind`, a `label`, and `bend`. |
| `Component` | A circuit part: `wire`, `resistor`, `capacitor`, `inductor`, `voltage_source`, `current_source`, `diode`, `toggle` or `ground`. |
| `Part` | A circuit part from point `a` to point `b`, with a `label`. Grid units, with y up. The points of a ground are ignored. |
| `Task` | A Gantt task with a `name`, a `start` and a `duration`. |
| `Flow` | A Sankey flow from name index `from` to name index `to`, with a `value`. |

### Functions

| Name | Purpose |
| :--- | :--- |
| `place(network, layout)` | Positions of a network, as a `Placement`. `layered` is Sugiyama's method: cycles are reversed, nodes are put in layers along the edges, dummy nodes are added on long edges, and nodes are ordered by barycentre. `force` is Fruchterman-Reingold, from a fixed start, then spread until nothing overlaps. `tree` is the Reingold-Tilford tidy tree. `circular` and `grid` place nodes in node order. `planar` draws a graph that can be drawn without crossings in that way, with bends in parallel edges and loops; any other is a `domain_error`. |
| `draw(network, layout, options)` | The `Scene` of a network in a layout. Default layout `layered`. A drawing over 4096 pixels is scaled down to fit. |
| `network_of(graph)` | A `Network` of a `Graph`: the vertices `0` to `n-1` as circles. Weights are shown as labels when some weight is not 1. |
| `expression_tree(expr)` | The tree of an `Expr`, with children in order. |
| `to_dot(network)` | The network as Graphviz DOT text, with labels escaped. |
| `to_mermaid(network)` | The network as Mermaid flowchart text, with labels escaped. |
| `state_machine(states, transitions, start, accepting, options)` | States as circles, accepting states drawn doubled, and an arrow into the `start` state. `start` and `accepting` are state indices. |
| `commutative_diagram(objects, arrows, options)` | Objects placed on a lattice of `row` and `column` (at most 12 by 12, one object to a place), with arrows between distinct objects. `arrows` are `Edge` values; `from` and `to` are object indices. |
| `block_diagram(blocks, wires, options)` | Blocks in columns along the signal. Feedback and long wires run below the blocks. |
| `feynman_diagram(vertices, lines, options)` | Vertices at given positions (x to the right, y up, in any unit) joined by particle lines. `bend` is a sideways bow as a part of the length, from -2 to 2. |
| `circuit_diagram(parts, options)` | Circuit symbols between grid points. A dot is drawn where three or more ends meet. |
| `venn(names, regions, options)` | A Venn diagram of two or three sets. `regions` holds the text of each part, indexed by membership bits minus one (A = 1, B = 2, C = 4): 3 texts for two sets, 7 for three. Areas are not to scale. |
| `gantt(tasks, options)` | A Gantt chart: one bar per task, from `start` for `duration`. |
| `treemap(values, names, options)` | A squarified tree map. Each area is in proportion to its value. Values must not be negative. |
| `sankey(names, flows, options)` | A Sankey chart. Each flow's width is in proportion to its value. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A reference to a missing node, state, object, block, port, vertex or set. A `tree` layout of a graph that is not a forest. A flow cycle in `sankey`. A number that is not finite, or outside the range the figure takes. A part of length zero other than ground. A Feynman line that joins a vertex to itself, or to a vertex at the same point, or a `bend` outside -2 to 2. A `venn` with other than 2 sets and 3 texts, or 3 sets and 7 texts. An empty list, or all values zero in `treemap`. A `gantt` task with a negative duration. |
| `not_implemented` | Over the limits below. |

Limits:

| Figure | Most |
| :--- | :--- |
| Network (`place`, `draw`) | `kMaxNodes` nodes, `kMaxEdges` edges. A `force` layout of more than 400 nodes. |
| `expression_tree` | `kMaxNodes` nodes. |
| `state_machine` | fewer than `kMaxNodes` states and fewer than `kMaxEdges` transitions. |
| `commutative_diagram` | 144 objects (12 by 12) and 300 arrows. |
| `block_diagram` | 100 blocks, 16 inputs or outputs per block, 300 wires. |
| `feynman_diagram` | 100 vertices, 200 lines. |
| `circuit_diagram` | 300 parts. |
| `gantt` | 150 tasks. |
| `treemap` | 1000 values. |
| `sankey` | 100 names, 300 flows. |

A `circuit_diagram` refuses a point more than 1000 in magnitude. A `feynman_diagram` refuses a vertex
more than 1e9 in magnitude. Both give `domain_error`.

## Example

This is the test `text_forms` in `tests/diagram_tests.cpp`.

```cpp
const Network n{.nodes = {{"a\"b", Shape::box}, {"c", Shape::diamond}}, .edges = {{0, 1, "x|y"}}};
const auto dot = to_dot(n);
// dot is:
// digraph {
//   n0 [label="a\"b", shape=box];
//   n1 [label="c", shape=diamond];
//   n0 -> n1 [label="x|y"];
// }
const auto mermaid = to_mermaid(n);
// mermaid is: flowchart TD, n0["a#34;b"], n1{"c"}, n0 -->|"x#124;y"| n1
```

## See also

- [`nimblecas.graphics`](graphics.md), [`nimblecas.plot`](plot.md), [`nimblecas.graph`](graph.md)
- [Documentation hub](../Index.md)
