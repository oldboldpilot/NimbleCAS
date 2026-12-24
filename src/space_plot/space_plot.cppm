// Plots and charts in space as scenes of nimblecas.graphics.
// @author Olumuyiwa Oluwasanmi
//
// A Plot3 collects layers in one box with axes. render() gives a scene; to_bitmap() gives pixels.
//
// Hidden surfaces. With HiddenSurfaces::sorted the faces and lines are painted from the back to the
// front, and a face is cut where faces cross or cover each other in a ring, so the picture is right
// for any arrangement and stays a drawing of lines and areas in SVG, PDF and TikZ. With
// HiddenSurfaces::buffered each sample of each pixel keeps the nearest surface, faces are shaded
// smoothly, and the plot is an image inside the scene; axes and labels stay as they are. Both show the
// same surfaces, up to 0.05 pixels in depth for faces and about a pixel for lines, which are drawn on
// top of a surface they lie on. Text is never hidden.
//
// What is drawn is what was sampled: a surface is the net of its sample points, an isosurface is made by
// marching tetrahedra on a grid, and features narrower than the grid can be missed. A value that is not
// finite, and one that is not positive on a logarithmic axis, is a hole. The automatic range of a
// function's height leaves out extreme values near poles.
//
// The same input gives the same scene on every platform, as far as the functions plotted do.
//
// Errors: a layer that cannot be made is reported by render(), to_bitmap() and project(), the first one
// counting: domain_error for data of mismatched or no length, a range that is empty, a value beyond
// 1e300 where one is needed, an index that is no vertex and an unknown colour map; not_implemented
// beyond the size limits below.

export module nimblecas.space_plot;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.polyhedra;

export namespace nimblecas::space_plot {

inline constexpr std::size_t kMaxSortedPieces = 60'000;  // faces and pieces of lines, before cutting
inline constexpr std::size_t kMaxBufferedPieces = 1'000'000;
inline constexpr std::size_t kMaxSide = 401;                // grid points along a side of a surface
inline constexpr std::size_t kMaxVolumePoints = 2'200'000;  // of a grid in space
inline constexpr std::size_t kMaxFaceCorners = 64;

struct Vec3 {
    double x{0.0};
    double y{0.0};
    double z{0.0};
    [[nodiscard]] auto operator+(const Vec3& o) const -> Vec3 { return {x + o.x, y + o.y, z + o.z}; }
    [[nodiscard]] auto operator-(const Vec3& o) const -> Vec3 { return {x - o.x, y - o.y, z - o.z}; }
    [[nodiscard]] auto operator*(double s) const -> Vec3 { return {x * s, y * s, z * s}; }
    [[nodiscard]] auto operator==(const Vec3&) const -> bool = default;
};

using Scalar3 = std::function<double(Vec3)>;
using VectorField3 = std::function<Vec3(Vec3)>;
using Curve3 = std::function<Vec3(double)>;
using Patch3 = std::function<Vec3(double, double)>;

struct Box3 {
    Vec3 lo{-1.0, -1.0, -1.0};
    Vec3 hi{1.0, 1.0, 1.0};
    [[nodiscard]] auto operator==(const Box3&) const -> bool = default;
};

// --- Data in space ---------------------------------------------------------------------------------

// Values on a grid that fills the box, x running fastest, then y.
struct Volume {
    Box3 box;
    std::array<std::size_t, 3> counts{};  // points along x, y and z, at least 2 each
    std::vector<double> values;
    [[nodiscard]] auto point(std::size_t i, std::size_t j, std::size_t k) const -> Vec3;
    [[nodiscard]] auto at(std::size_t i, std::size_t j, std::size_t k) const -> double;  // NaN off the grid
    // Trilinear between the points, NaN outside of the box.
    [[nodiscard]] auto between(Vec3 p) const -> double;
    [[nodiscard]] auto operator==(const Volume&) const -> bool = default;
};
[[nodiscard]] auto sample_volume(const Scalar3& f, const Box3& box, std::size_t nx, std::size_t ny, std::size_t nz)
    -> Result<Volume>;
// The field with the given vectors on such a grid, trilinear between them.
[[nodiscard]] auto sampled_field(const Box3& box, std::array<std::size_t, 3> counts, const std::vector<Vec3>& vectors)
    -> Result<VectorField3>;

// Faces with straight sides, each a flat polygon without holes; one that is not flat or not convex is
// cut into triangles.
struct Mesh {
    std::vector<Vec3> vertices;
    std::vector<std::vector<std::size_t>> faces;
    std::vector<double> values;       // for the colour map: none, or one to a vertex
    std::vector<double> face_values;  // none, or one to a face, which then counts
    [[nodiscard]] auto operator==(const Mesh&) const -> bool = default;
};
// Nothing when the mesh can be drawn; domain_error for a wrong index, a face with fewer than 3 corners
// or a count of values that does not fit, not_implemented for more than kMaxFaceCorners.
[[nodiscard]] auto mesh_problem(const Mesh& mesh) -> std::optional<MathError>;

// The surface where the values, taken as linear in tetrahedra, are `level`; cells with a value that is
// not finite are left out. domain_error for a volume whose count of values is wrong.
[[nodiscard]] auto isosurface_mesh(const Volume& volume, double level) -> Result<Mesh>;
// The lines on the faces where the values at the vertices, linear in triangles, are `level`.
[[nodiscard]] auto level_lines(const Mesh& mesh, double level) -> Result<std::vector<std::array<Vec3, 2>>>;
// The mesh cut along the levels, which ascend: each face lies between two of them, or beyond the first
// or last, and has its band as its face value: the middle, or for the outer bands the level itself.
[[nodiscard]] auto level_bands(const Mesh& mesh, std::span<const double> levels) -> Result<Mesh>;

// Solids. Round ones have `sides` flat sides around, 3 to 200. domain_error for a size that is not
// positive, and for two ends that are equal.
[[nodiscard]] auto cuboid_mesh(Vec3 lo, Vec3 hi) -> Result<Mesh>;
[[nodiscard]] auto ellipsoid_mesh(Vec3 centre, Vec3 radii, std::size_t sides = 32) -> Result<Mesh>;
[[nodiscard]] auto sphere_mesh(Vec3 centre, double radius, std::size_t sides = 32) -> Result<Mesh>;
[[nodiscard]] auto cylinder_mesh(Vec3 from, Vec3 to, double radius, std::size_t sides = 32) -> Result<Mesh>;
[[nodiscard]] auto cone_mesh(Vec3 base, Vec3 apex, double radius, std::size_t sides = 32) -> Result<Mesh>;
// Around the vertical axis through the centre; thickness is the radius of the ring itself.
[[nodiscard]] auto torus_mesh(Vec3 centre, double radius, double thickness, std::size_t sides = 48) -> Result<Mesh>;
// A pipe along a line of 2 to 10000 points; closed when the last point is the first.
[[nodiscard]] auto tube_mesh(std::span<const Vec3> line, double radius, std::size_t sides = 24) -> Result<Mesh>;
// A slice of a pie, or of a ring when inner > 0, from angle `from` to `to` in radians, at most a turn.
[[nodiscard]] auto sector_mesh(Vec3 centre, double inner, double outer, double from, double to, double height)
    -> Result<Mesh>;
[[nodiscard]] auto polyhedron_mesh(const geometry::Polyhedron& solid) -> Result<Mesh>;
// The Delaunay triangles of 3 to 20000 points as seen from above, equal places taken once. domain_error
// for points on one line. The places count as rounded to 2^-28 of their range.
[[nodiscard]] auto triangulated_mesh(std::span<const Vec3> points) -> Result<Mesh>;

// --- View and style --------------------------------------------------------------------------------

struct Camera {
    double azimuth{-60.0};    // degrees about the vertical axis, 0 from the side of large x
    double elevation{30.0};   // degrees above the floor, -90 to 90
    double roll{0.0};         // degrees the picture is turned, counterclockwise
    bool perspective{false};  // else orthographic: parallel lines stay parallel
    double distance{4.0};     // of the eye from the centre, in half diagonals of the box, 1.2 to 1000
};

struct Light {
    bool on{true};                   // off: plain colours
    Vec3 direction{-0.4, 0.5, 0.8};  // towards the lamp: to the right, up, and towards the viewer
    double ambient{0.42};
    double diffuse{0.58};
    double specular{0.12};
};

enum class HiddenSurfaces : std::uint8_t { sorted, buffered };

struct Options3 {
    double width{640.0};
    double height{480.0};
    std::string title;
    std::string x_label{"x"};
    std::string y_label{"y"};
    std::string z_label{"z"};
    plot::ScaleKind x_scale{plot::ScaleKind::linear};
    plot::ScaleKind y_scale{plot::ScaleKind::linear};
    plot::ScaleKind z_scale{plot::ScaleKind::linear};
    // What is outside of these is cut off.
    std::optional<double> x_min;
    std::optional<double> x_max;
    std::optional<double> y_min;
    std::optional<double> y_max;
    std::optional<double> z_min;
    std::optional<double> z_max;
    std::optional<double> color_min;
    std::optional<double> color_max;
    Camera camera;
    Light light;
    std::optional<Vec3> proportions;  // the sides of the box to each other; none: 1, 1, 0.7
    bool true_shape{false};           // a unit is equally long on each axis: spheres look round
    bool axes{true};
    bool walls{true};      // the grid on the far sides
    bool full_box{false};  // also the edges in front
    bool color_bar{true};  // when a layer uses the colour map
    bool steady{false};    // one scale for all directions of view, for a turning picture
    bool dark{false};
    std::string colormap{"viridis"};
    HiddenSurfaces hidden{HiddenSurfaces::sorted};
    std::size_t samples{3};  // of the buffer along a side of a pixel, 1 to 6
    double resolution{1.0};  // pixels of a buffered picture to a pixel of the page, 0.1 to 8
};

struct Look {
    std::optional<graphics::Color> color;  // none: the colour map, or the next colour of the series
    double opacity{1.0};                   // 0 for a net that is seen through
    // Every n-th line of a surface's net is drawn, 0: none. For a mesh or a solid 1 stands for its borders
    // and the sides where faces meet at more than 18 degrees, 2 for all sides. none: 1, but 0 for level
    // sets, slices and mists.
    std::optional<std::size_t> mesh;
    bool fill{true};                       // false: the net alone, with what is behind it hidden
    double width{1.6};                     // of lines, in pixels
    double size{3.5};                      // the radius of points, in pixels
    std::string label;                     // in the legend
    Scalar3 color_by;                      // what the colour map shows at a point; none: the height
};

// Where a point is on the page. A larger depth, in pixels, is nearer to the viewer.
struct Projected {
    double x{0.0};
    double y{0.0};
    double depth{0.0};
    [[nodiscard]] auto operator==(const Projected&) const -> bool = default;
};

// --- Slices ----------------------------------------------------------------------------------------

enum class Axis3 : std::uint8_t { x, y, z };
struct AxisSlice {  // the plane where one coordinate has a value
    Axis3 axis{Axis3::z};
    double at{0.0};
};
struct PlaneSlice {  // normal . p = offset
    Vec3 normal{0.0, 0.0, 1.0};
    double offset{0.0};
};
struct PatchSlice {  // a surface at(u, v)
    Patch3 at;
    double u0{0.0};
    double u1{1.0};
    double v0{0.0};
    double v1{1.0};
};
using Slice = std::variant<AxisSlice, PlaneSlice, PatchSlice>;
// The three planes through the middle of a box.
[[nodiscard]] auto centre_slices(const Box3& box) -> std::vector<Slice>;
// The part of a slice inside of the box, as a net of n x n places (2 to 200). Empty when they do not meet.
[[nodiscard]] auto slice_mesh(const Slice& slice, const Box3& box, std::size_t n = 40) -> Result<Mesh>;

struct StreamOptions {
    std::vector<Vec3> seeds;  // none: a grid of them
    std::size_t per_side{4};  // of that grid, 1 to 12
    double length{1.5};       // of a line each way, in sides of the box, at most 20
    bool arrows{true};
};

// Where the lines of a contour() layer are.
enum class ContourPlace : std::uint8_t { surface, floor };

}  // namespace nimblecas::space_plot

namespace nimblecas::space_plot {

// The layers, in the coordinates of the data. For the implementation units.
struct Facet {
    std::vector<std::size_t> corners;
    std::vector<bool> sides;  // whether the side from corner k on is drawn; empty: all are
    std::optional<double> value;
    std::optional<graphics::Color> color;
};
struct Body {
    std::vector<Vec3> vertices;
    std::vector<Facet> facets;
    std::vector<double> values;  // empty: the height
    Look look;
    std::optional<graphics::Color> color;  // none: the colour map
    bool robust{false};                    // the range leaves out poles
    bool on_floor{false};
    bool lit{true};
};
struct Strands {
    std::vector<std::vector<Vec3>> lines;
    std::vector<std::vector<double>> values;  // empty, or as the points
    Look look;
    std::optional<graphics::Color> color;
    bool on_floor{false};
};
struct Dots {
    std::vector<Vec3> at;
    std::vector<double> values;  // empty, or one each
    std::vector<double> radii;   // in 1/480 of the smaller side of the page; empty: as the look says
    Look look;
    std::optional<graphics::Color> color;
};
struct Arrows {
    std::vector<std::array<Vec3, 2>> spans;
    std::vector<double> values;
    bool shafts{true};  // false: heads alone, at the ends
    Look look;
    std::optional<graphics::Color> color;
};
struct Words {
    Vec3 at;
    std::string text;
};
using Layer3 = std::variant<Body, Strands, Dots, Arrows, Words>;

struct Stage3 {
    Options3 options;
    std::vector<Layer3> layers;
    std::vector<plot::LegendEntry> legend;
    std::vector<std::string> x_names;  // of a chart, at 1, 2, ...
    std::vector<std::string> y_names;
    std::optional<MathError> problem;
    std::size_t series{0};
};

}  // namespace nimblecas::space_plot

export namespace nimblecas::space_plot {

class Plot3 {
public:
    explicit Plot3(Options3 options = {}) { stage_.options = std::move(options); }

    // Surfaces, with `points` along a side of the net. A height field: from a grid, or a function.
    auto surface(const plot::Grid& grid, const Look& look = {}) -> Plot3&;
    auto surface(const plot::Field& f, double x0, double x1, double y0, double y1, const Look& look = {},
                 std::size_t points = 41) -> Plot3&;
    auto parametric(const Patch3& f, double u0, double u1, double v0, double v1, const Look& look = {},
                    std::size_t nu = 49, std::size_t nv = 49) -> Plot3&;
    // The distance r(theta, phi) from the origin: theta from the vertical axis, phi around it, radians.
    auto spherical(const plot::Field& r, double theta0, double theta1, double phi0, double phi1,
                   const Look& look = {}, std::size_t points = 49) -> Plot3&;
    // The curve (r(t), z(t)) turned about the vertical axis from angle0 to angle1.
    auto revolution(const plot::Function& r, const plot::Function& z, double t0, double t1, double angle0 = 0.0,
                    double angle1 = 2.0 * std::numbers::pi, const Look& look = {}, std::size_t points = 49) -> Plot3&;
    // In one colour, unless the mesh has values or the look has color_by.
    auto mesh(const Mesh& mesh, const Look& look = {}) -> Plot3&;
    // The part of the plane normal . p = offset in the box.
    auto plane(Vec3 normal, double offset, const Box3& box, const Look& look = {}) -> Plot3&;
    // The height |f(z)| over the complex plane, the colour the argument of f(z).
    auto complex_surface(const plot::ComplexFunction& f, double re0, double re1, double im0, double im1,
                         std::size_t points = 61) -> Plot3&;

    // Level sets of values in space, one surface to a level.
    auto isosurface(const Volume& volume, std::span<const double> levels, const Look& look = {}) -> Plot3&;
    auto isosurface(const Scalar3& f, const Box3& box, double level = 0.0, const Look& look = {},
                    std::size_t cells = 24) -> Plot3&;
    // The solid of the points that are inside, closed where it meets the box.
    auto region(const std::function<bool(Vec3)>& inside, const Box3& box, const Look& look = {},
                std::size_t cells = 24) -> Plot3&;
    auto slice_density(const Scalar3& f, const Box3& box, const std::vector<Slice>& slices, const Look& look = {})
        -> Plot3&;
    // Bands between levels, and the lines between them. No levels: chosen as ticks.
    auto slice_contour(const Scalar3& f, const Box3& box, const std::vector<Slice>& slices,
                       std::vector<double> levels = {}, const Look& look = {}) -> Plot3&;
    // A mist, thicker where the values are large: 24 layers of 24 x 24 places across the view, each as
    // opaque as `opacity` (0 to 1) times the place of the value in its range.
    auto density(const Volume& volume, double opacity = 0.12) -> Plot3&;
    // A block for every value that is finite and not 0; the blocks fill the box.
    auto voxels(const Volume& volume, const Look& look = {}) -> Plot3&;
    // Contours of a height field, on it or on the floor. No levels: chosen as ticks.
    auto contour(const plot::Grid& grid, std::vector<double> levels = {}, ContourPlace place = ContourPlace::surface,
                 const Look& look = {}) -> Plot3&;
    // The values of a grid as colours on the floor.
    auto floor_map(const plot::Grid& grid) -> Plot3&;

    // Fields. Arrows on n^3 places (n from 2 to 20) or n^2 on each slice are as long as fit, the lengths to
    // each other as those of the field, and their colour shows |f|; vectors() has them in true length.
    auto vector_field(const VectorField3& f, const Box3& box, std::size_t n = 7, const Look& look = {}) -> Plot3&;
    auto vectors(const std::vector<Vec3>& at, const std::vector<Vec3>& arrows, const Look& look = {}) -> Plot3&;
    auto slice_vectors(const VectorField3& f, const Box3& box, const std::vector<Slice>& slices, std::size_t n = 9,
                       const Look& look = {}) -> Plot3&;
    auto streamlines(const VectorField3& f, const Box3& box, const StreamOptions& options = {}, const Look& look = {})
        -> Plot3&;
    // The sides of the box moved by `scale` times f, coloured by |f|, and the edges of the box itself.
    auto displacement(const VectorField3& f, const Box3& box, double scale = 1.0, std::size_t n = 12,
                      const Look& look = {}) -> Plot3&;

    // Points and lines.
    auto scatter(const std::vector<Vec3>& points, const Look& look = {}) -> Plot3&;
    auto line(const std::vector<Vec3>& points, const Look& look = {}) -> Plot3&;
    auto curve(const Curve3& f, double t0, double t1, const Look& look = {}, std::size_t points = 201) -> Plot3&;
    // Points whose areas are as `sizes`, at least 0; the largest has a radius of 1/16 of the page.
    auto bubbles(const std::vector<Vec3>& points, const std::vector<double>& sizes, const Look& look = {}) -> Plot3&;
    auto stems(const std::vector<Vec3>& points, double base = 0.0, const Look& look = {}) -> Plot3&;
    // Half lengths of the bars along x, y and z.
    auto error_bars(const std::vector<Vec3>& points, const std::vector<Vec3>& errors, const Look& look = {})
        -> Plot3&;
    auto arrow(Vec3 from, Vec3 to, const Look& look = {}) -> Plot3&;
    auto label(Vec3 at, std::string text) -> Plot3&;
    // The triangulated points as a surface.
    auto triangulated(const std::vector<Vec3>& points, const Look& look = {}) -> Plot3&;
    // The polynomial in x and y of a total degree of 0 to 5 with the least squares of the distances in z,
    // as a surface over the range of the points. domain_error for fewer points than coefficients.
    auto fitted(const std::vector<Vec3>& points, std::size_t degree = 1, const Look& look = {}) -> Plot3&;
    // A row of curtains: the area under each line z = lines[k], at y = k + 1.
    auto ribbons(const std::vector<double>& xs, const std::vector<std::vector<double>>& lines,
                 std::vector<std::string> names = {}) -> Plot3&;

    // Charts. heights[j][i] stands at x = i + 1, y = j + 1; the rows are equally long.
    auto bars(const std::vector<std::vector<double>>& heights, std::vector<std::string> x_names = {},
              std::vector<std::string> y_names = {}, const Look& look = {}) -> Plot3&;
    auto histogram(const std::vector<double>& xs, const std::vector<double>& ys, std::size_t x_bins = 10,
                   std::size_t y_bins = 10, const Look& look = {}) -> Plot3&;
    // The density of the points by a product of Gaussian kernels with Silverman's widths.
    auto smooth_histogram(const std::vector<double>& xs, const std::vector<double>& ys, const Look& look = {},
                          std::size_t points = 41) -> Plot3&;
    // Blocks side by side with the widths x, depths y and heights z of `sizes`.
    auto rectangles(const std::vector<Vec3>& sizes, const std::vector<std::string>& names = {}) -> Plot3&;
    // Slices with angles as the values, outer radius 1 and height 1/2; a ring when inner > 0.
    auto pie(const std::vector<double>& values, const std::vector<std::string>& names = {}, double inner = 0.0)
        -> Plot3&;
    // Slices with angles as x, radius y and height z.
    auto sectors(const std::vector<Vec3>& slices, const std::vector<std::string>& names = {}) -> Plot3&;

    [[nodiscard]] auto render() const -> Result<graphics::Scene>;
    // `scale` pixels to a pixel of the page, 0.1 to 8; always with the depth buffer.
    [[nodiscard]] auto to_bitmap(double scale = 1.0) const -> Result<graphics::Bitmap>;
    // domain_error for a point outside of the box.
    [[nodiscard]] auto project(Vec3 p) const -> Result<Projected>;

private:
    auto ring(const std::vector<Vec3>& slices, const std::vector<std::string>& names, double inner) -> Plot3&;
    Stage3 stage_;
};

}  // namespace nimblecas::space_plot

namespace nimblecas::space_plot {

// A corner on the page, y downwards. q is the depth in pixels, made so that it is linear on the page
// for a flat face in either projection.
struct Corner {
    double x{0.0};
    double y{0.0};
    double q{0.0};
    double value{0.0};  // 0 to 1, for the colour map
    Vec3 normal;        // in the frame of the camera
    bool side{false};   // the side to the next corner is drawn
};
struct Paint {
    bool mapped{false};
    graphics::Color color;
    bool lit{true};
    graphics::Color line;
    double line_width{0.5};
};
// One corner: a dot. Two: a line. More: a convex polygon, with the inside where the cross product of a
// side and the way to a point is positive.
struct Piece {
    std::vector<Corner> corners;
    double a{0.0};  // q = a x + b y + c on a polygon
    double b{0.0};
    double c{0.0};
    double low{0.0};
    double high{0.0};
    double radius{0.0};  // of a dot; half the width of a line
    std::size_t paint{0};
    std::size_t layer{0};
    std::size_t order{0};
};
struct Picture {
    graphics::Scene under;
    graphics::Scene over;
    std::vector<Piece> pieces;
    std::vector<Paint> paints;
    std::vector<graphics::Color> map;  // 256 colours
    Light light;
    std::size_t samples{3};
};

[[nodiscard]] auto dot(const Vec3& a, const Vec3& b) -> double;
[[nodiscard]] auto cross(const Vec3& a, const Vec3& b) -> Vec3;
[[nodiscard]] auto length(const Vec3& a) -> double;
[[nodiscard]] auto unit_of(const Vec3& a) -> Vec3;  // 0 for 0
[[nodiscard]] auto usable(double v) -> bool;        // finite and at most 1e300 in magnitude
[[nodiscard]] auto usable(const Vec3& a) -> bool;
[[nodiscard]] auto good_box(const Box3& box) -> bool;
[[nodiscard]] auto ascending(double a, double b) -> bool;  // both usable, a < b

// A corner of a polygon in space that is cut.
struct Marked {
    Vec3 at;
    double value{0.0};
    bool side{false};
};
// The part of a convex polygon where g, linear along its sides, is at least 0.
[[nodiscard]] auto cut_marked(const std::vector<Marked>& polygon, const std::function<double(const Marked&)>& g)
    -> std::vector<Marked>;
[[nodiscard]] auto cut_to_box(std::vector<Marked> polygon, const Box3& box) -> std::vector<Marked>;
// Ears of a flat polygon that is not convex.
[[nodiscard]] auto triangles_of(std::span<const Vec3> polygon) -> std::vector<std::array<std::size_t, 3>>;

// The surface of the points that are inside, closed on the sides of the box.
[[nodiscard]] auto solid_region(const std::function<bool(Vec3)>& inside, const Box3& box, std::size_t cells) -> Mesh;

[[nodiscard]] auto volume_problem(const Volume& v) -> std::optional<MathError>;

// The first problem of a plot counts.
auto fail(Stage3& s, MathError e) -> void;
auto settle(Stage3& s, const Result<void>& done) -> void;  // notes the error at the end of a chain
auto next_color(Stage3& s, const Look& look) -> graphics::Color;
auto name_layer(Stage3& s, const Look& look, const std::optional<graphics::Color>& color) -> void;
// With the sides that `lines` says, as Look::mesh does for a mesh.
auto add_mesh(Stage3& s, const Mesh& m, const Look& look, std::optional<graphics::Color> color, std::size_t lines)
    -> void;

[[nodiscard]] auto make_picture(const Stage3& stage, bool buffered) -> Result<Picture>;
[[nodiscard]] auto locate(const Stage3& stage, Vec3 p) -> Result<Projected>;

// The parts of a polygon where g = a x + b y + c is negative and positive.
[[nodiscard]] auto split(const Piece& piece, double a, double b, double c) -> std::array<Piece, 2>;
auto finish(Piece& piece) -> void;  // turns a polygon the right way; sets its plane and the depths
[[nodiscard]] auto page_area(const Piece& piece) -> double;
[[nodiscard]] auto arrange(std::vector<Piece> pieces, double width, double height) -> Result<std::vector<Piece>>;

[[nodiscard]] auto shade(graphics::Color color, Vec3 normal, const Light& light) -> graphics::Color;
[[nodiscard]] auto paint_sorted(Picture picture) -> Result<graphics::Scene>;
// The pieces alone, `scale` pixels to a pixel of the page.
[[nodiscard]] auto paint_buffered(const Picture& picture, double scale) -> Result<graphics::Bitmap>;

}  // namespace nimblecas::space_plot
