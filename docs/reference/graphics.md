# nimblecas.graphics

Draws two-dimensional pictures. A picture is a `Scene` of shapes. A scene can be written as SVG, PNG,
PDF or TikZ (a LaTeX drawing language), with no external library.
This module is the drawing layer under [`nimblecas.plot`](plot.md) and the pictures of executable documents.

A `Scene` is a page in pixels (1 px = 1 pt in PDF and TikZ). The origin is at the top left, and y
grows downwards. Its elements are `Line`, `Polygon`, `Circle`, `Path` (straight lines and cubic
curves, which have two control points each), `Text`, `Image` (a grid of pixels) and `Group`.
A `Group` applies an `Affine` transform (a move, scale or rotation of coordinates) and an optional
clip (a rectangle outside which nothing is drawn).

## Guarantees and limits

- `flatten` makes one display list for all four formats. The display list is the scene after its
  transforms and clips are applied. Every coordinate in it is finite, lies on the page and inside
  the clips, and is rounded to hundredths of a pixel. A label whose anchor point is off the page is
  not drawn. A label anchored on the page may extend past an edge.
- The same scene gives the same bytes on every platform. No output depends on the locale, on hash
  order or on installed fonts.
- Text width is measured with the advance widths of Helvetica (the space a character takes along
  the line). A Latin letter with an accent has the width of the plain letter. Other characters
  outside ASCII have an assumed width.
- PNG draws its own stroke glyphs (letters made of lines). It covers ASCII, Latin-1 letters with
  accents (drawn as the plain letter), the common Greek letters and a few signs. Any other character
  is drawn as a crossed box.
- PDF names the base-14 fonts Helvetica and Symbol, which the viewer supplies. A character that
  neither font has is written as `?`.
- TikZ uses the fonts of the LaTeX document, so the width of a label is not guaranteed there.
- PNG is 8-bit RGB, or RGBA when the picture has transparency. It is compressed with one DEFLATE
  block (a compression format) that uses fixed Huffman codes.
- A dash pattern that would need more than 20000 dashes along a line is drawn as a solid line in PNG.
- Limits:
  - a page side is from 1 to 4096 pixels;
  - a number has a magnitude of at most 1e9;
  - `kMaxElements` is 200000 elements in a scene;
  - `kMaxPoints` is 2000000 path steps in all;
  - `kMaxTextLength` is 4096 bytes for one label, and also for the title;
  - `kMaxImagePixels` is 1048576 pixels in all images of a scene;
  - `kMaxBitmapPixels` is 16777216 pixels in a rasterized picture, and an image in TikZ has at most 65536 pixels;
  - a group can be nested up to 32 levels deep.

## API

| Name | Purpose |
| :--- | :--- |
| `kBlack`, `kWhite` | The colours black and white, opaque. |
| `kMaxElements`, `kMaxPoints`, `kMaxTextLength`, `kMaxImagePixels`, `kMaxBitmapPixels` | The size limits above. |
| `Color` | Red, green, blue and alpha (opacity), each from 0 to 255. Alpha 255 is opaque. |
| `Point` | A point with `x` and `y` in pixels. |
| `Rect` | A rectangle with `x`, `y` for its top left corner, and `width` and `height`. |
| `Affine` | A transform that sends (x, y) to (a x + c y + e, b x + d y + f). |
| `Affine::translate(dx, dy)` | A move by `dx` across and `dy` down. |
| `Affine::scale(sx, sy)` | A scale by `sx` across and `sy` down. |
| `Affine::rotate(radians)` | A rotation by an angle in radians. |
| `Affine::after(inner)` | The transform that applies `inner` first, then this one. |
| `Affine::apply(p)` | The point `p` after the transform. |
| `Style` | The fill colour, the stroke colour, the stroke `width`, the `dash` lengths (dashes and gaps, all positive) and `even_odd` (the fill rule). An empty `dash` means a solid line. |
| `Style::filled(c)` | A style that fills with `c` and does not stroke. |
| `Style::stroked(c, w)` | A style that strokes with `c` and width `w` (default 1) and does not fill. |
| `Line` | A segment `from` one point `to` another, with a `style`. |
| `Polygon` | A list of `points` with a `style`. `closed` is true by default. When it is false the shape is a polyline, which is filled as if it were closed. |
| `Circle` | A circle with `centre`, `radius` and a `style`. |
| `Step` | The kind of a path step: `move`, `line`, `cubic` or `close`. |
| `PathStep` | One path step: its `kind`, its end point `to`, and two control points `first` and `second`, which are used by a cubic only. |
| `Path` | A list of `steps` with a `style`. Its builder methods return the path, so calls can be chained. |
| `Path::move_to(p)` | Starts a new sub-path at `p`. |
| `Path::line_to(p)` | A straight line to `p`. |
| `Path::cubic_to(first, second, to)` | A cubic Bezier curve to `to`, with two control points. |
| `Path::quad_to(control, to)` | A quadratic curve to `to` with one control point. Call it after `move_to`. |
| `Path::close()` | Closes the sub-path with a line back to its start. |
| `Path::arc(centre, radius, from, to)` | A circular arc from angle `from` to angle `to`, in radians. Positive angles run clockwise on the page. The arc is joined to the current point by a line when there is one. |
| `Anchor` | Where a label starts from: `start`, `middle` or `end`. |
| `Text` | A label with `at` (a point on the baseline), `text` (UTF-8), `size` (default 12), `color`, `anchor`, and `angle` in degrees, counterclockwise. |
| `Image` | A grid of `columns` by `rows` colours, read row by row from the top, drawn into `box`. |
| `Group` | A list of `elements`, with a `transform` and an optional `clip` in the coordinates inside the transform. |
| `Element` | One element: one of the shapes above. |
| `Scene` | A page with `width`, `height`, an optional `background`, a `title` (the accessible name; not drawn) and `elements`. |
| `Scene::add(shape)` | Appends a shape, a group or any element. Returns the scene. |
| `Timing`, `Animation` | Scenes of one size that are shown one after the other, and how: the `seconds` of one run, `loop`, `back_and_forth`. [`nimblecas.animation`](animation.md) makes and writes them. |
| `Spot` | A point in hundredths of a pixel, as integers `x` and `y`. |
| `FlatStep` | One step of a flattened path, with its end and control points as `Spot` values. |
| `PathItem` | A flattened path: its `steps` (the first one is a move) and its `style`, with width and dashes in page pixels. |
| `TextItem` | A flattened label: its position, its text as code points, size, colour, anchor and angle. |
| `ImageItem` | A flattened image: its `corner`, `extent`, `columns`, `rows` and `pixels`. |
| `Item` | A variant of `PathItem`, `TextItem` and `ImageItem`. |
| `DisplayList` | The page `width` and `height` in hundredths, the `background`, the `title` and the list of `items`. |
| `flatten(scene)` | Makes the `DisplayList` of a scene. |
| `decode_text(text)` | The code points of a UTF-8 string. A byte that is not valid UTF-8, or a control character, becomes U+FFFD. |
| `encode_utf8(text)` | The UTF-8 bytes of a string of code points. |
| `text_width(text, size)` | The width in pixels of a label of the given size. |
| `advance_width(c)` | The advance width of one character, in thousandths of the size. |
| `fit_text(text, size, room)` | The text, cut and ended with `...` when it is wider than `room`. Empty when not even `...` fits. |
| `text_bounds(text)` | The box around the glyphs of a label: 0.75 of the size above the baseline and 0.25 below it. |
| `Bitmap` | A raster picture with `width`, `height` and `pixels` read row by row from the top. |
| `to_svg(scene)` | The scene as an SVG document. |
| `to_tikz(scene)` | The scene as a `tikzpicture` environment. |
| `to_pdf(scene)` | The scene as a one-page PDF file (binary). |
| `rasterize(scene, scale)` | The scene as a `Bitmap`. `scale` is the number of bitmap pixels for each page pixel, from 0.1 to 8 (default 1). Without a background the picture is transparent. |
| `to_png(scene, scale)` | The scene as PNG file bytes, with the same `scale` as `rasterize`. |
| `encode_png(bitmap)` | PNG file bytes for a `Bitmap`. |
| `png_rows(bitmap, alpha)`, `png_chunk(type, data)` | The parts of a PNG file, for formats made of them: the compressed rows, RGBA or without `alpha` RGB, and a chunk with its length and check sum. |
| `zlib_compress(bytes)` | A zlib stream (RFC 1950) of one DEFLATE block with fixed Huffman codes. |
| `base64(bytes)` | The base-64 text of the bytes. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A number is not finite or has a magnitude above 1e9. A radius or a stroke width is negative. A dash length is not positive. A page side is outside 1 to 4096. A clip or an image is under a transform that turns it. An image has a pixel count that does not match its columns and rows. `rasterize` or `to_png` is given a scale outside 0.1 to 8. `encode_png` is given a side of 0. |
| `not_implemented` | A limit above is passed: too many elements or path steps, a label or title of more than 4096 bytes, more than 1048576 image pixels, groups nested deeper than 32, a bitmap of more than 16777216 pixels, or an image of more than 65536 pixels in TikZ. |

A label with a size of 0, with empty text, or with its anchor point off the page is skipped. It is
not an error.

## Example

This is the test `pixels_of_a_square` in `tests/graphics_tests.cpp`. It draws a 4 by 4 page with a
black square from (1, 1) to (2.5, 3).

```cpp
Scene scene{.width = 4, .height = 4, .background = kWhite, .title = "", .elements = {}};
scene.add(Polygon{.points = {{1, 1}, {2.5, 1}, {2.5, 3}, {1, 3}}, .style = Style::filled(kBlack)});
const auto image = rasterize(scene);
// image->pixels has 16 entries. pixels[5] is kBlack, pixels[6] is about half grey, pixels[7] is kWhite.
```

## See also

- [Documentation hub](../Index.md)
- [nimblecas.plot](plot.md), which builds scenes from data
