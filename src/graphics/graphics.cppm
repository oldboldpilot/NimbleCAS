// A two-dimensional scene of primitives, written as SVG, PNG, PDF or TikZ without a library.
// @author Olumuyiwa Oluwasanmi
//
// A Scene is a page in pixels (1 px = 1 pt in PDF and TikZ), the origin top left and y downwards.
// Every backend draws the same display list, made by flatten(): transforms applied, everything
// clipped to the page and to group clips, coordinates rounded to hundredths. So the four outputs
// agree, every coordinate is finite and inside the page, and the same scene gives the same bytes
// on every platform: nothing depends on the locale, on hash order or on installed fonts.
//
// Text is measured with the advance widths of Helvetica, embedded here. The PNG rasterizer draws
// its own stroke glyphs scaled to those widths; SVG names Helvetica and fixes each string's length;
// PDF uses the base-14 fonts Helvetica and Symbol; TikZ uses the fonts of the LaTeX document, so
// there alone the width of a label is not guaranteed.
//
// Errors: domain_error for a number that is not finite or is beyond 1e9, a page side outside
// [1, 4096], a clip or image under a transform that does not keep it upright, and an image whose
// pixel count does not match; not_implemented beyond the size limits below.

export module nimblecas.graphics;

import std;
import nimblecas.core;

export namespace nimblecas::graphics {

inline constexpr std::size_t kMaxElements = 200'000;
inline constexpr std::size_t kMaxPoints = 2'000'000;
inline constexpr std::size_t kMaxTextLength = 4'096;  // bytes of one label
inline constexpr std::size_t kMaxImagePixels = 1'048'576;
inline constexpr std::size_t kMaxBitmapPixels = 16'777'216;

struct Color {
    std::uint8_t r{0};
    std::uint8_t g{0};
    std::uint8_t b{0};
    std::uint8_t a{255};
    [[nodiscard]] auto operator==(const Color&) const -> bool = default;
};

inline constexpr Color kBlack{0, 0, 0, 255};
inline constexpr Color kWhite{255, 255, 255, 255};

struct Point {
    double x{0.0};
    double y{0.0};
    [[nodiscard]] auto operator==(const Point&) const -> bool = default;
};

struct Rect {
    double x{0.0};
    double y{0.0};
    double width{0.0};
    double height{0.0};
    [[nodiscard]] auto operator==(const Rect&) const -> bool = default;
};

// (x, y) -> (a x + c y + e, b x + d y + f), as in SVG and PDF.
struct Affine {
    double a{1.0};
    double b{0.0};
    double c{0.0};
    double d{1.0};
    double e{0.0};
    double f{0.0};

    [[nodiscard]] static auto translate(double dx, double dy) -> Affine;
    [[nodiscard]] static auto scale(double sx, double sy) -> Affine;
    [[nodiscard]] static auto rotate(double radians) -> Affine;
    [[nodiscard]] auto after(const Affine& inner) const -> Affine;  // inner first, then this
    [[nodiscard]] auto apply(Point p) const -> Point;
    [[nodiscard]] auto operator==(const Affine&) const -> bool = default;
};

struct Style {
    std::optional<Color> fill;
    std::optional<Color> stroke;
    double width{1.0};
    std::vector<double> dash;  // lengths of dashes and gaps; empty: a solid line
    bool even_odd{false};

    [[nodiscard]] static auto filled(Color c) -> Style { return {.fill = c, .stroke = {}, .dash = {}}; }
    [[nodiscard]] static auto stroked(Color c, double w = 1.0) -> Style {
        return {.fill = {}, .stroke = c, .width = w, .dash = {}};
    }
    [[nodiscard]] auto operator==(const Style&) const -> bool = default;
};

struct Line {
    Point from;
    Point to;
    Style style;
    [[nodiscard]] auto operator==(const Line&) const -> bool = default;
};

struct Polygon {
    std::vector<Point> points;
    Style style;
    bool closed{true};  // false: a polyline, filled as if closed
    [[nodiscard]] auto operator==(const Polygon&) const -> bool = default;
};

struct Circle {
    Point centre;
    double radius{0.0};
    Style style;
    [[nodiscard]] auto operator==(const Circle&) const -> bool = default;
};

enum class Step : std::uint8_t { move, line, cubic, close };

struct PathStep {
    Step kind{Step::move};
    Point to;  // the end of the step; unused by close
    Point first;   // the control points of a cubic
    Point second;
    [[nodiscard]] auto operator==(const PathStep&) const -> bool = default;
};

// Straight lines and cubic Bezier curves. A step before any move_to starts at its own end.
struct Path {
    std::vector<PathStep> steps;
    Style style;

    auto move_to(Point p) -> Path&;
    auto line_to(Point p) -> Path&;
    auto cubic_to(Point first, Point second, Point to) -> Path&;
    auto quad_to(Point control, Point to) -> Path&;  // after a move_to
    auto close() -> Path&;
    // A circular arc from angle `from` to `to` (radians, clockwise on the page), joined to the
    // current point by a line when there is one.
    auto arc(Point centre, double radius, double from, double to) -> Path&;
    [[nodiscard]] auto operator==(const Path&) const -> bool = default;
};

enum class Anchor : std::uint8_t { start, middle, end };

struct Text {
    Point at;  // on the baseline
    std::string text;  // UTF-8; a byte that is not, or a control character, becomes U+FFFD
    double size{12.0};
    Color color{kBlack};
    Anchor anchor{Anchor::start};
    double angle{0.0};  // degrees, counterclockwise as seen on the page
    [[nodiscard]] auto operator==(const Text&) const -> bool = default;
};

struct Image {
    Rect box;
    std::size_t columns{0};
    std::size_t rows{0};
    std::vector<Color> pixels;  // row by row from the top
    [[nodiscard]] auto operator==(const Image&) const -> bool = default;
};

struct Element;

struct Group {
    std::vector<Element> elements;
    Affine transform;
    std::optional<Rect> clip;  // in the coordinates inside the transform
    [[nodiscard]] auto operator==(const Group& other) const -> bool;
};

struct Element {
    std::variant<Line, Polygon, Circle, Path, Text, Image, Group> shape;
    [[nodiscard]] auto operator==(const Element&) const -> bool = default;
};

struct Scene {
    double width{640.0};
    double height{480.0};
    std::optional<Color> background;
    std::string title;  // the accessible name; not drawn
    std::vector<Element> elements;

    template <class Shape>
    auto add(Shape shape) -> Scene& {
        elements.push_back(Element{std::move(shape)});
        return *this;
    }
    [[nodiscard]] auto operator==(const Scene&) const -> bool = default;
};

// Pages shown one after the other, all of one size. nimblecas.animation makes and writes them.
struct Timing {
    double seconds{2.0};         // of one run through the frames
    bool loop{true};
    bool back_and_forth{false};  // the frames also in the reverse order, the first and the last once
    [[nodiscard]] auto operator==(const Timing&) const -> bool = default;
};
struct Animation {
    std::vector<Scene> frames;
    Timing timing;
    [[nodiscard]] auto operator==(const Animation&) const -> bool = default;
};

// --- The display list --------------------------------------------------------

// Hundredths of a pixel.
struct Spot {
    std::int64_t x{0};
    std::int64_t y{0};
    [[nodiscard]] auto operator==(const Spot&) const -> bool = default;
};
struct FlatStep {
    Step kind{Step::move};
    Spot to;
    Spot first;
    Spot second;
    [[nodiscard]] auto operator==(const FlatStep&) const -> bool = default;
};
struct PathItem {
    std::vector<FlatStep> steps;  // starts with a move
    Style style;                  // width and dash in page pixels
};
struct TextItem {
    Spot at;
    std::u32string text;
    double size{12.0};
    Color color;
    Anchor anchor{Anchor::start};
    double angle{0.0};
};
struct ImageItem {
    Spot corner;
    Spot extent;
    std::size_t columns{0};
    std::size_t rows{0};
    std::vector<Color> pixels;
};
using Item = std::variant<PathItem, TextItem, ImageItem>;

struct DisplayList {
    std::int64_t width{0};
    std::int64_t height{0};
    std::optional<Color> background;
    std::string title;
    std::vector<Item> items;
};

[[nodiscard]] auto flatten(const Scene& scene) -> Result<DisplayList>;

// --- Text --------------------------------------------------------------------

// The code points of a label, with U+FFFD for what is not UTF-8 or cannot stand in XML.
[[nodiscard]] auto decode_text(std::string_view text) -> std::u32string;
[[nodiscard]] auto encode_utf8(std::u32string_view text) -> std::string;
[[nodiscard]] auto text_width(std::string_view text, double size) -> double;
[[nodiscard]] auto advance_width(char32_t c) -> double;  // thousandths of the size
// The text, cut and ended with "..." when it is wider than `room`; empty when not even that fits.
[[nodiscard]] auto fit_text(std::string_view text, double size, double room) -> std::string;
// The box around the glyphs of a label, ascent 0.75 and descent 0.25 of the size.
[[nodiscard]] auto text_bounds(const Text& text) -> Rect;

// --- Output ------------------------------------------------------------------

struct Bitmap {
    std::size_t width{0};
    std::size_t height{0};
    std::vector<Color> pixels;
    [[nodiscard]] auto operator==(const Bitmap&) const -> bool = default;
};

[[nodiscard]] auto to_svg(const Scene& scene) -> Result<std::string>;
[[nodiscard]] auto to_tikz(const Scene& scene) -> Result<std::string>;  // a tikzpicture
[[nodiscard]] auto to_pdf(const Scene& scene) -> Result<std::string>;   // one page, binary
// `scale` pixels to a page pixel, in [0.1, 8]. Without a background the page is transparent.
[[nodiscard]] auto rasterize(const Scene& scene, double scale = 1.0) -> Result<Bitmap>;
[[nodiscard]] auto to_png(const Scene& scene, double scale = 1.0) -> Result<std::string>;
// domain_error when the pixel count does not match the sides, or a side is 0.
[[nodiscard]] auto encode_png(const Bitmap& bitmap) -> Result<std::string>;
// The parts of a PNG file, for formats that are made of them: a chunk with its length and check sum, and the compressed rows of a
// bitmap, RGBA or, without `alpha`, RGB. The errors are those of encode_png.
[[nodiscard]] auto png_chunk(std::string_view type, std::string_view data) -> std::string;
[[nodiscard]] auto png_rows(const Bitmap& bitmap, bool alpha) -> Result<std::string>;
// A zlib stream (RFC 1950) of one deflate block with fixed Huffman codes.
[[nodiscard]] auto zlib_compress(std::string_view bytes) -> std::string;
[[nodiscard]] auto base64(std::string_view bytes) -> std::string;

}  // namespace nimblecas::graphics

namespace nimblecas::graphics {

// Shared by the implementation units.
[[nodiscard]] auto quantize(double v) -> std::int64_t;  // hundredths, |v| <= 1e12
[[nodiscard]] auto decimal(std::int64_t hundredths) -> std::string;
[[nodiscard]] auto glyph_strokes(char32_t c) -> std::string_view;

}  // namespace nimblecas::graphics
