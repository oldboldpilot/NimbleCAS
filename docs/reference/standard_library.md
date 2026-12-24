# `nimblecas.standard_library` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/standard_library/standard_library.cppm`, `src/standard_library/standard_library.cpp`;
generated: `src/standard_library/bind_*.cpp`, `bindings.cpp`, `sources.cmake`

Every function of NimbleCAS that text can call, as one [`Library`](library.md).

```cpp
import nimblecas.standard_library;
standard_library().evaluate("stats.mean([1, 2, 4])");                  // 7/3
standard_library().evaluate("bigcombinatorics.partition_count(100)");  // 190569292
standard_library().evaluate("diff.differentiate(x^3, x)");             // (3 * x^2)
```

Use [`catalog`](catalog.md) to find a function; its name here is `module.function`.

## What is bound

`python scripts/bindings.py write` generates the registrations from the module interfaces, and the test
`bindings_check` fails when they are out of date. A free function is bound when each parameter can be
read from a `Value` and the result can be made into one:

- numbers, text, expressions, polynomials, matrices, lists and records, as in [`library`](library.md);
- an enumeration, by the name of its value: `half_even` or `"half_even"`;
- a result that is a struct of public data, as a record of its members; a result of a class with
  `to_string()`, as text;
- the objects and functions of the next two sections.

A parameter with a default may be left out.

## Objects as arguments

| Object | Written as |
| :--- | :--- |
| `Graph` | `{edges: [[0, 1], [1, 2, 5]], vertices: 4, directed: true}`: an edge has its ends and, if it is not 1, its weight. Without `vertices` there is one more than the largest number used. Or a square matrix of weights with 0 for no edge, directed unless it is symmetric. Or what a function returned. |
| `units::Quantity`, `units::Unit` | `"12.5 km/h"`, `"km/h"`, as [`units`](units.md) reads them. A number is a quantity without a unit. |
| `finance::Date` | `"2026-12-23"` or `[2026, 12, 23]` |
| `pricing::OptionSpec`, `futures::FuturesSpec`, `futures::FuturesLeg` | A record of the members that differ from their defaults: `{spot: 100, strike: 105, type: put}` |
| `PlotOptions` of [`svgplot`](svgplot.md) | A record such as `{width: 400, title: "payoff"}`. The functions that take it, such as `pricing.payoff_diagram_svg`, give the text of an SVG file and not a figure. |
| `RealMatrix`, `lti::RealMatrix` | A list of rows |
| `lti::TransferFunction` | An expression in `s`, which is reduced to lowest terms, or `{num: [1], den: [2, 1], dt: 0, delay: 0}` with the constant terms first |
| `lti::StateSpace`, `lti::ZeroPoleGain`, `Metric`, `ClusterMerge` | A record of their members |
| `Tensor` | `{coordinates: [t, x], positions: [up, down], components: [[1, 2], [3, 4]]}` |
| `RootSum` | `1/2 + sqrt(5)/2` |
| points, lines, circles and planes of `geometry` | A list or a record of their members, in exact numbers or sums of square roots |
| `geometry::Polyhedron` | The name of a uniform solid, such as `icosahedron`, or a record of `corners` and `faces` |
| `charts::Interval` | `[0, 1]`, `[0, infinity]` or `[0, 1, false, true]`, where the last two say whether the ends belong to it |
| `graphics::Color` | `red`, `"#1f77b4"`, `[31, 119, 180]` or with a fourth number for the opacity |

A struct is given as a list of its members in their order, or as a record of them by name. The code that
reads and writes these types is in a small module for each area, see [Argument readers](argument_readers.md).

## Functions as arguments

| Function of | Written as |
| :--- | :--- |
| one real variable | An expression with at most one symbol besides `pi` and `e` |
| two real variables | An expression in `x` and `y`; or in `u` and `v`, `theta` and `phi`, `s` and `t`. Or the record that `plot.sample_grid` returns: then it is linear between the points and has no value outside. |
| a point in space | An expression in `x`, `y` and `z`, or the record that `space_plot.sample_volume` returns |
| one or two variables or a point, with a point as its value | A list of three expressions |
| a complex variable | An expression in `z`, with `i` for the imaginary unit |
| a condition | Text such as `"(x < y or x > 1) and x^2 + y^2 <= 4"`, or an expression that is positive where the condition holds |

Where an expression has no value the function returns a NaN, and a condition does not hold. Functions of more than one
variable, of a complex variable and conditions are read by the drawing modules only.

## Figures

The functions of `plot`, `charts`, `field_plots`, `space_plot`, `diagram`, `control_plots` and `draw` take each parameter that has a default
by its name, and the options of the page and of the figure by theirs. Numbers such as `2*pi` may be written as they are. A
member function of `Plot` or `Plot3` that adds a layer is bound under the name of the module, as `plot.line` or `space_plot.surface`: it gives a
figure of its own, and `draw.overlay([figure, figure], title = "both")` puts several on one page. The guide
[A gallery of figures](../guides/gallery.md) explains the syntax and has an example of every figure function.

`draw.animate(figure, variable, from, to, frames = 24, periodic = false, seconds = 2, loop = true, back_and_forth = false)` draws a figure for
many values of a variable: `draw.animate(plot.function(sin(x + t), 0, 6), t, 0, 1)`. Its first two arguments are taken as text, and the figure is
evaluated anew for each frame, with the names that hold where the call stands. See [`animation`](animation.md).

The interface `nimblecas.standard_library.figures` has what these layers need, for a builder of your own: `LayerForm<Builder>` says which
parameters a member function takes, how many are needed, and how it reads them and adds the layer; `add_layer<Builder, Page>(library, module,
class, name, form, kinds, options)` registers it, where `Page` is the struct of options that the builder is made from; `bind_overlay(library)`
registers `draw.overlay`, and `bind_animate(library)` registers `draw.animate`. The test `layers` in `tests/standard_library_tests.cpp` has a small builder.

## Limits

- `python scripts/bindings.py missing` lists the functions that are not bound, and why. Most take or return an
  object for which there is no text yet.
- Member functions, except the layers of figures, and templates are not bound.
- Modules that act outside the program (files, network, devices, threads, plugins, compilers) are
  left out on purpose; `EXCLUDED` in the script names them.
- Time and memory are not limited. Some functions take exponential time in their arguments.

## Example

These are from the tests `objects` and `functions` in `tests/standard_library_tests.cpp`:

```text
graph.minimum_spanning_forest({edges: [[0, 1, 4], [1, 2, 3], [0, 2, 5]]})   {edges: [0, 1], weight: 7}
quantities.evaluate_quantities(m*a, {m: "2 kg", a: "3 m/s^2"})              "6 kg m s^-2"
finance.year_fraction("2026-01-01", "2026-07-01", actual_360)               181/360
polyhedra.polyhedron_volume(cube)                                           8
plot.sample_grid(x - y, 0, 1, 0, 2, columns = 2, rows = 2)                  {x0: 0, x1: 1, y0: 0, y1: 2, columns: 2, rows: 2, values: [0, 1, -2, -1]}
```

## Tests

`tests/fuzz/standard_library_fuzz.cpp` calls the bound functions with drawn arguments; a crash, an
exception or a hang is a defect of the function called.
