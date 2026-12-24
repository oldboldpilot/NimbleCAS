# nimblecas.knot_diagrams

Drawings of knots and links from their diagrams. The crossings, the edges and the faces of a diagram become circles that touch where their parts do, and the strands run through these circles.

## Guarantees and limits

| Property | Details |
| :--- | :--- |
| Circles | Each piece of a strand stays in its own circle, and the circles have no common points inside. |
| The link | The drawing has exactly the crossings of the diagram. Seen with y upwards it is the diagram and not its mirror image, and it can be read back. |
| Curls within curls | There the circles would get very small. Then forces even the picture out, and the result is taken only if its lines meet once at each crossing and nowhere else. |
| Limits | `kMaxDrawnCrossings` is 60. |
| Coordinates | Pixels from the top left. Crossings are at least 18 pixels apart. |

## API

| Name | Purpose |
| :--- | :--- |
| `kMaxDrawnCrossings` | The most crossings, and the most free loops, that are drawn: 60. |
| `LinkDrawing` | `components`: each a closed line in the direction of the link; `crossings`: their places in the order of `Link::pd()`; `arcs`: what is drawn, the pieces of a component from one place where it passes below to the next; `width` and `height` in pixels. |
| `place_link(link)` | The `LinkDrawing` of a `topology::Link`. |
| `LinkOptions` | `title`, `dark`, `arrows` (the direction of each component; on by default) and `crossings` (the number of each crossing, from 1 in the order of the code). |
| `knot_diagram(link, options)` | The picture, a `graphics::Scene`. Each component has its colour. |

## From text: knot_diagrams.knot_diagram

The command `knot_diagrams.knot_diagram` accepts a knot or link (by name, planar diagram code, or braid) and optional `title`, `dark`, `arrows`, and `crossings` arguments:

```text
knot_diagrams.knot_diagram(borromean_rings, title = "Borromean rings")
knot_diagrams.knot_diagram({braid: [1, -2, 1, -2], strands: 3}, crossings = true, title = "figure eight")
```

## Errors

| Error | When |
| :--- | :--- |
| `not_implemented` | More than `kMaxDrawnCrossings` crossings or free loops. |
| `not_converged` | The circles do not close, and no other picture of the diagram was found. |


## Example

This C++ example from the test `places` draws the trefoil and verifies it has three equally-spaced crossings:

```cpp
import nimblecas.library;

auto link_of(std::string_view text) -> Result<Link> {
    const auto read = Library{}.evaluate(text).transform([](const Value& v) { return Conversion<Link>::from(v); }).value_or(std::nullopt);
    return read ? Result<Link>{*read} : make_error<Link>(MathError::domain_error);
}

t.with(link_of("trefoil").and_then(place_link), "the trefoil", [&](const LinkDrawing& d) {
    t.expect(d.components.size() == 1 && d.crossings.size() == 3 && d.arcs.size() == 3, "three arcs of one line");
    const auto side = [&](std::size_t i, std::size_t j) {
        return std::hypot(d.crossings.at(i).x - d.crossings.at(j).x, d.crossings.at(i).y - d.crossings.at(j).y);
    };
    t.expect(std::abs(side(0, 1) - side(1, 2)) < 1e-3 && std::abs(side(0, 1) - side(0, 2)) < 1e-3, "three equal sides");
});
```

## Tests

Tests are in `tests/knot_diagrams_tests.cpp`, laws in `tests/fuzz/knot_diagrams_fuzz.cpp`.

| Test | What it checks |
| :--- | :--- |
| `names` | Known links (unknot, trefoil, figure eight, Hopf link, Whitehead link, Solomon link, cinquefoil, Borromean rings) have the correct crossing counts, component counts and determinants. |
| `places` | The trefoil has three equally-spaced crossings. A link with a free loop draws correctly. Curls nested deeply still fit within bounds. |
| `golden` | Rendered scenes as SVG and PNG match golden references. |
| law `place_link` | A drawing is read back as a planar diagram code. The link of that code has the same writhe, components, Jones polynomial and signature. |
| law `place_link_has_room` | All points lie on the page, and crossings are at least 18 pixels apart. |
| law `knot_diagram` | The picture is sound as SVG and PNG, with every label on the page. |

## See also

- [`nimblecas.knots`](knots.md)
- [`nimblecas.graphics`](graphics.md)
- [Argument readers](argument_readers.md): how text gives a link
- [Knots, phases and models](../guides/gallery.md#knots-phases-and-models)
- [Documentation hub](../Index.md)
