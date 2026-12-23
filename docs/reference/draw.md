# nimblecas.draw

Plots and diagrams with plain arguments, so that text can ask for them: in `evaluate` of the MCP
server (the result comes back as a PNG image), in a cell of an executed document (inline SVG) and
through `standard_library()`. The drawings are made by [`nimblecas.plot`](plot.md) and
[`nimblecas.diagram`](diagram.md), with their guarantees and limits.

An expression may use only the variables given with it (and `pi`, `e`). Where it has no real value
the plot has a gap.

## API

| Name | Arguments |
| :--- | :--- |
| `plot` | `f, x, a, b`, or a list of up to 16 functions |
| `log_log_plot` | `f, x, a, b` |
| `parametric_plot`, `polar_curve_plot` | `fx, fy, t, a, b`; `r, t, a, b` |
| `contour_plot`, `filled_contour_plot`, `density_plot`, `implicit_plot`, `surface_graph` | `f, x, x0, x1, y, y0, y1` |
| `vector_field_plot`, `phase_portrait` | `u, v, x, x0, x1, y, y0, y1` |
| `domain_plot` | `f, z, re0, re1, im0, im1`; `i` is the imaginary unit |
| `line_plot`, `scatter_plot` | `xs, ys` |
| `bar_chart`, `histogram_plot`, `box_plot`, `pie_plot`, `treemap_plot` | values, and names where wanted |
| `graph_plot`, `tree_plot` | an adjacency matrix; an expression |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A symbol that is no variable, one name given for two variables, data or a range that cannot be plotted. |
| `not_implemented` | An expression of more than 2000 parts, a function `domain_plot` has no complex value for, a graph of more than 200 vertices. |

## Example

````markdown
```nimblecas
f = sin(x)/x
plot(f, x, -20, 20)
```
````

## See also

- [`nimblecas.execdoc`](execdoc.md), [`nimblecas.mcp`](mcp.md)
- [Documentation hub](../Index.md)
