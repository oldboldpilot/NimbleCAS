# nimblecas.animation

Moving pictures: a figure that depends on a parameter, drawn for many values of it, and written as animated SVG or animated PNG. Each frame is a `graphics::Scene`, so everything that NimbleCAS draws can move. The same animation gives the same bytes on every platform.

## Guarantees and limits

| Property | Details |
| :--- | :--- |
| SVG | It moves by SMIL, without a script. Where that is not supported the first frame is seen. What all frames begin and end with is written once. |
| Animated PNG | It has for each frame the rectangle that changed. RGB when every frame has an opaque background, else RGBA. The times are in whole milliseconds, rounded so that the round keeps its length. A reader that does not know the format shows the first frame. |
| Frames | All of one size, each shown for the same time, from a millisecond to a minute. |
| Limits | `kMaxFrames` is 1000; `kMaxSvgBytes` is 67108864, counted before the shared parts are taken out; `kMaxShownPixels` is 1073741824, the pixels of a page times the frames shown in a round. |
| Axes | They follow what is drawn. Give the figure fixed ranges, such as `y_min` and `y_max`, to keep them still. |

## API

| Name | Purpose |
| :--- | :--- |
| `Animation` | A sequence of `Scene` frames with `Timing` control. |
| `Scene` | Imported from `graphics`. A drawable page. |
| `Timing` | From `graphics`: `seconds` (of one run through the frames, 2 by default), `loop` (true by default), `back_and_forth` (after the last frame the others in reverse order; false by default). |
| `kMaxFrames`, `kMaxSvgBytes`, `kMaxShownPixels` | The limits above. |
| `of_frames` | Build an `Animation` from a span of `Scene` objects and optional `Timing`. |
| `frame_values` | Generate evenly spaced parameter values from `from` to `to` (inclusive). With `periodic = true`, the endpoint is omitted. |
| `animate` | Generate an `Animation` by evaluating a figure function at evenly spaced parameter values. |
| `play_order` | The numbers of the frames in the order in which one round shows them; with `back_and_forth` most of them twice. |
| `frame_at` | The frame that is seen a number of seconds after the start. Without `loop` the last one of the round stays. Frame 0 for a time before the start or that is not finite. |
| `to_svg` | Generate animated SVG with SMIL. |
| `to_apng` | Generate animated PNG with optional `scale` (as in `graphics::rasterize`). |
| `sheet` | Arrange up to `most` frames (1–100, default 9) evenly chosen on one page, with first and last always included. |

## From text: draw.animate

The command `draw.animate` accepts a figure and a variable:

```text
draw.animate(figure, variable, from, to)
```

By name, add `frames` (integer, default 24), `periodic` (boolean, default false), `seconds` (duration of playback), `loop` (default true), and `back_and_forth` (default false). In a document the animation moves; the MCP server displays a sheet of nine frames. Fix axis ranges in the figure to prevent them from adjusting as frames change.

Example from text:

```text
draw.animate(plot.function(sin(x - t), 0, 10, y_range = [-1.2, 1.2]), t, 0, 2*pi, periodic = true)
```

The command `animation.of_frames` builds an animation from a list of figures:

```text
animation.of_frames([figure1, figure2, figure3], seconds = 3)
```

The command `animation.sheet` renders a selection of frames on one page:

```text
animation.sheet(animation.of_frames([...]))
```

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | No frames, frames of different sizes, a frame shown for less than a millisecond or more than a minute, `from` or `to` that is not finite, a `scale` outside 0.1 to 8, `most` outside 1 to 100, and what [`graphics`](graphics.md) refuses in a scene. |
| `not_implemented` | One of the limits above is passed. |

`animate` passes on the error of a figure.

## Example

This C++ example from the test `golden` draws a travelling wave over one period:

```cpp
import nimblecas.plot;

const auto wave = [](double phase) {
    plot::Options o;
    o.width = 320;
    o.height = 200;
    o.title = "a travelling wave";
    o.y_min = -1.2;
    o.y_max = 1.2;
    return plot::Plot(o).function([phase](double x) { return std::sin(x - phase); }, 0.0, 10.0).render();
};
const auto a = animate(wave, 0.0, 2.0 * std::numbers::pi, 12, true);
const auto svg = a.and_then([](const Animation& x) { return to_svg(x); });
const auto png = a.and_then([](const Animation& x) { return to_apng(x); });
```

## Tests

The tests are in `tests/animation_tests.cpp`, the laws in `tests/fuzz/animation_fuzz.cpp`.

| Test | What it checks |
| :--- | :--- |
| `values_and_order` | Frame generation and playback order with loops and back-and-forth modes. |
| `svg` | SMIL animation structure, visibility toggling, shared elements, and static fallback. |
| `apng` | Each frame pixel by pixel, its time, and that only what changes is stored. |
| `refused` | Error handling for empty input, size mismatches, timing out of range, and figure errors. |
| `golden` | Byte-for-byte comparison of SVG, APNG, and sheet outputs against reference files. |
| law `to_apng` | Read by an independent reader, each frame of the file is the scene drawn alone, and the round has its length. |
| law `to_svg` | The parts that are visible at a time make up the still picture of that time. |
| law `frame_at` | The frame of any time is the one that the order and the timing say. |
| laws `animate`, `frame_values` | The figure is asked for exactly the values between the ends. |
| law `sheet` | The page has the number of frames asked for. |

## See also

- [`nimblecas.graphics`](graphics.md)
- [`nimblecas.plot`](plot.md)
- [Figures that move](../guides/gallery.md#figures-that-move)
- [Documentation hub](../Index.md)
