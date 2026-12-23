# nimblecas.graphics

A two-dimensional scene of primitives, written as SVG, PNG, PDF or TikZ with no external library.
It is the drawing layer under the plots, the diagrams and the pictures of executable documents.

A `Scene` is a page in pixels (1 px = 1 pt in PDF and TikZ) with the origin at the top left and y
downwards. Its elements are `Line`, `Polygon`, `Circle`, `Path` (lines and cubic curves), `Text`,
`Image` (pixels) and `Group` (an `Affine` transform and a clip).

## Guarantees and limits

- `flatten` makes one display list for all four backends. Every coordinate in it is finite, inside
  the page and inside the clips, and rounded to hundredths. A label anchored off the page is not
  drawn; a label anchored on it may extend past an edge.
- The same scene gives the same bytes on every platform. No output depends on the locale, on hash
  order or on installed fonts.
- Text is measured with the advance widths of Helvetica. Latin letters with accents have the width
  of the plain letter; other characters outside ASCII have an assumed width.
- PNG glyphs are stroke glyphs of this module (ASCII, accented Latin-1 drawn as the plain letter,
  the common Greek letters and a few signs); any other character is a crossed box. PDF uses the
  fonts Helvetica and Symbol, which viewers supply, and writes `?` for what neither has. TikZ uses
  the fonts of the LaTeX document, so label widths there are not guaranteed.
- PNG is 8-bit RGB or RGBA, compressed with one fixed-Huffman deflate block.
- A dash pattern so fine that a line would have more than 20000 dashes is drawn solid in PNG.
- Limits: a page side from 1 to 4096, numbers up to 1e9 in magnitude, `kMaxElements`,
  `kMaxPoints`, `kMaxTextLength`, `kMaxImagePixels`, `kMaxBitmapPixels`, groups 32 deep.

## API

| Name | Purpose |
| :--- | :--- |
| `Scene::add` | Appends an element. |
| `Style::filled`, `Style::stroked` | The two common styles. |
| `Path::move_to`, `line_to`, `cubic_to`, `quad_to`, `arc`, `close` | Builds a path. |
| `Affine::translate`, `scale`, `rotate`, `after`, `apply` | Transforms. |
| `flatten` | The `DisplayList`: clipped, transformed, rounded. |
| `to_svg`, `to_pdf`, `to_tikz` | The vector outputs. |
| `to_png`, `rasterize` | The raster outputs, at 0.1 to 8 pixels per page pixel. |
| `encode_png`, `zlib_compress`, `base64` | The encoders used by the above. |
| `text_width`, `advance_width`, `fit_text`, `text_bounds` | Measuring labels. |
| `decode_text`, `encode_utf8` | The code points of a label; bad bytes become U+FFFD. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A number that is not finite or too large, a negative radius or width, a page side outside its range, a clip or image under a transform that turns it, a wrong pixel count, a scale outside [0.1, 8]. |
| `not_implemented` | Beyond a size limit; an image of more than 65536 pixels in TikZ. |

## Example

```cpp
Scene scene{.width = 240, .height = 160, .background = kWhite, .title = "a square", .elements = {}};
scene.add(Polygon{.points = {{10, 10}, {90, 10}, {90, 90}, {10, 90}}, .style = Style::filled({0, 114, 178, 255})});
scene.add(Text{.at = {120, 100}, .text = "label", .anchor = Anchor::middle});
const auto svg = to_svg(scene);
const auto png = to_png(scene, 2.0);
```

## See also

- [Documentation hub](../Index.md)
