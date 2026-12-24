# nimblecas.draw

Plots and diagrams made from plain arguments: expressions, variable names, numbers and lists. Each
function returns a `graphics::Scene`. The pictures are made by [`nimblecas.plot`](plot.md) and
[`nimblecas.diagram`](diagram.md), so they have the guarantees and limits of those modules.
Each function is also bound in the standard library under the name `draw`.

An expression may use only the variables given with it, plus the constants `pi` and `e`. Where an
expression has no real value, the plot has a gap at that point.

## API

Every function returns `Result<graphics::Scene>`. `Expr` is a symbolic expression. `x`, `y`, `t` and `z` are the names of its variables. Every function has a last parameter `options` (of type `plot::Options` for most, `space_plot::Options3` for `surface_graph`, and `diagram::Options` for `treemap_plot`, `graph_plot` and `tree_plot`), which can be left out. The axes have the names of the variables unless the options name them.

| Function | Arguments | Draws |
| :--- | :--- | :--- |
| `plot(f, x, a, b)` | an expression `f` of `x`, and the interval `[a, b]` | the graph of `f`. |
| `plot(fs, x, a, b)` | a list `fs` of 1 to 16 expressions, `x`, `[a, b]` | the graphs on the same axes, each named in the legend. |
| `log_log_plot(f, x, a, b)` | as `plot`, with `a` greater than 0 | the graph on logarithmic axes; only positive values show. |
| `parametric_plot(fx, fy, t, a, b)` | `fx` and `fy` of `t`, and `[a, b]` | the curve (fx(t), fy(t)). |
| `polar_curve_plot(r, t, a, b)` | `r` of `t`, and `[a, b]` | the curve r(t) in polar coordinates. |
| `contour_plot(f, x, x0, x1, y, y0, y1)` | `f` of `x` and `y`, and the rectangle `[x0, x1] x [y0, y1]` | contour lines of `f`. |
| `filled_contour_plot(f, x, x0, x1, y, y0, y1)` | as `contour_plot` | contour bands of `f`, filled. |
| `density_plot(f, x, x0, x1, y, y0, y1)` | as `contour_plot` | `f` as a heat map. |
| `implicit_plot(f, x, x0, x1, y, y0, y1)` | as `contour_plot` | the curve `f = 0`. |
| `surface_graph(f, x, x0, x1, y, y0, y1)` | as `contour_plot` | the surface `z = f(x, y)`. |
| `vector_field_plot(u, v, x, x0, x1, y, y0, y1)` | `u` and `v` of `x` and `y`, and the rectangle | the field `(u, v)` as arrows. |
| `phase_portrait(u, v, x, x0, x1, y, y0, y1)` | as `vector_field_plot` | the field as streamlines: the phase portrait of x' = u, y' = v. |
| `domain_plot(f, z, re0, re1, im0, im1)` | `f` of the complex variable `z`, and the rectangle of real and imaginary parts | domain colouring: the hue is the argument, and the bands are doublings of the modulus. The symbol `i` is the imaginary unit. `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh`, `exp`, `log`, `sqrt` and `abs` are understood; others are refused. |
| `line_plot(xs, ys)` | two lists of numbers of equal length | a line through the points. |
| `scatter_plot(xs, ys)` | as `line_plot` | the points alone. |
| `bar_chart(values)` | a list of numbers | bars, numbered 1, 2, and so on. |
| `bar_chart(values, names)` | a list of numbers and a list of names of equal length | bars with the names as labels. |
| `histogram_plot(values)` | a list of numbers | a histogram, with bins by Sturges' rule. |
| `box_plot(groups)` | a list of groups of numbers | one box plot for each group. |
| `pie_plot(values, names)` | values and names of equal length | a pie chart. |
| `treemap_plot(values, names)` | values and names of equal length | a tree map. |
| `graph_plot(adjacency)` | a square matrix of at most 200 rows | the graph with an edge `i`-`j` for every non-zero entry. It is undirected when the matrix is symmetric. The entry is the label when it is not 1. |
| `graph_plot(g)` | a [`Graph`](graph.md) of at most 200 vertices | the graph, with the weights that are not 1. |
| `tree_plot(e)` | an expression | the tree of the expression. |

`draw.overlay([figure, ...], options by name)` puts figures of `plot`, or of `space_plot`, on one page. It exists in text only: see [the gallery](../guides/gallery.md).

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A symbol that is not one of the variables given (a `pi` or `e` is allowed). A variable name that is empty, or given twice. An empty or reversed interval. A list of functions that is empty or has more than 16 entries. Data or a range that cannot be plotted. A matrix that is not square. |
| `not_implemented` | An expression of more than 2000 parts. A function that `domain_plot` cannot evaluate, such as `gamma`. A plot that sampling breaks into too many pieces, such as an oscillation too fast to draw. A graph of more than 200 vertices. |

## Example

This is the test `every_drawing_is_made` in `tests/draw_tests.cpp`, and the test
`unknown_symbols_and_functions_are_refused` for the refusal.

```cpp
import nimblecas.reader;

const auto picture = draw::plot(parse("sin(x)/x").value(), "x", -10, 10);
// picture has a value: its SVG and PNG are well formed.
const auto unknown = draw::plot(parse("a*x").value(), "x", 0, 1);
// unknown == std::unexpected(MathError::domain_error): a has no value.
```

## See also

- [`nimblecas.plot`](plot.md), [`nimblecas.diagram`](diagram.md), [`nimblecas.graphics`](graphics.md)
- [Documentation hub](../Index.md)
