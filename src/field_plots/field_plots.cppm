// Plots of vector fields in the plane and of functions of a complex variable.
// @author Olumuyiwa Oluwasanmi
//
// The scenes have the axes of nimblecas.plot, whose options hold: titles, limits, colours and the colour map.
// With Options::true_shape directions and angles are seen as they are.
//
// What is drawn is what was sampled: arrows stand on a grid of places, stream lines are integrated with steps
// of 3 pixels, contour lines are those of a grid of 121 x 121 places, and features between the samples can
// be missed. Where a function has no finite value the picture has a hole. The same input gives the same
// scene on every platform, as far as the functions plotted do.
//
// Errors: domain_error for an empty function or data, a range that is empty or beyond 1e300, data of
// mismatched count and an unknown colour map; not_implemented beyond the limits given below.

export module nimblecas.field_plots;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;

export namespace nimblecas::field_plots {

using graphics::Scene;
using plot::ComplexFunction;
using plot::Field;
using plot::Options;

struct Area {
    double x0{-1.0};
    double x1{1.0};
    double y0{-1.0};
    double y1{1.0};
};
struct PlaneField {
    Field u;  // to the right
    Field v;  // up
};

// The values of a grid between its points: linear along each axis, NaN outside of it.
[[nodiscard]] auto sampled_field2(const plot::Grid& grid) -> Result<Field>;
// The field whose parts are given on two grids. For the plots of lists of vectors.
[[nodiscard]] auto sampled_plane_field(const plot::Grid& u, const plot::Grid& v) -> Result<PlaneField>;
// (Re f(z), Im f(z)) at z = x + i y.
[[nodiscard]] auto plane_field_of(const ComplexFunction& f) -> Result<PlaneField>;

// --- Vector fields ------------------------------------------------------------------------------------------

struct FieldLook {
    bool streams{false};    // stream lines, else arrows, whose lengths grow with the square root of |f|
    bool density{false};    // the scalar as colours below them
    bool coloured{false};   // the scalar as the colour of the arrows or lines
    Field scalar{};         // none: |f|; near a pole it is shown as the largest value of the rest
};
[[nodiscard]] auto field_plot(const PlaneField& f, const Area& area, const FieldLook& look = {}, const Options& options = {})
    -> Result<Scene>;

struct ConvolutionOptions {
    double length{20.0};      // of the streaks, each way, in cells of the picture: 1 to 100
    std::size_t columns{360};  // of the picture, 16 to 720; the rows follow from the shape of the page
    std::uint64_t seed{1};
    bool coloured{true};       // by the scalar, else grey
    Field scalar{};            // none: |f|
};
// Noise drawn out along the lines of the field (Cabral and Leedom, 1993): the streaks show the direction
// everywhere, not its sense. Grey levels are stretched; they have no meaning of their own.
[[nodiscard]] auto convolution_plot(const PlaneField& f, const Area& area, const ConvolutionOptions& how = {},
                                    const Options& options = {}) -> Result<Scene>;

// The area as a net of n x n places (2 to 100) moved by scale times f, coloured by |f|, and its border as it was.
[[nodiscard]] auto displacement_plot(const PlaneField& f, const Area& area, double scale = 1.0, std::size_t n = 21,
                                     const Options& options = {}) -> Result<Scene>;

// Triangles in the plane, as from nimblecas.finite_elements, with a value at each corner: each triangle in the
// colour of the mean of its values. Corners move by scale times their displacement when there are any. At most
// 100000 triangles; the sides are drawn up to 3000.
struct PlaneMesh {
    std::vector<graphics::Point> points;
    std::vector<std::array<std::size_t, 3>> triangles;
    std::vector<double> values{};                  // one to a point, or none
    std::vector<graphics::Point> displacements{};  // one to a point, or none
};
[[nodiscard]] auto plane_mesh_plot(const PlaneMesh& mesh, double scale = 1.0, const Options& options = {}) -> Result<Scene>;

// --- Functions of a complex variable -------------------------------------------------------------------------

enum class ComplexPart : std::uint8_t { real, imaginary, modulus, argument, log_modulus };

struct ComplexSeries {
    std::string label;
    std::vector<std::complex<double>> values;
    bool joined{false};
};
// Numbers as points of the plane, with the axes through 0 and, on request, the unit circle.
[[nodiscard]] auto complex_list_plot(std::span<const ComplexSeries> series, bool unit_circle = false,
                                     const Options& options = {}) -> Result<Scene>;
// A cell to each number, the first row at the top, in the colours of Plot::domain_colouring. At most 1000 a side.
[[nodiscard]] auto complex_array_plot(std::span<const std::vector<std::complex<double>>> rows, const Options& options = {})
    -> Result<Scene>;
// Lines or bands of equal real part, modulus, ... No levels: chosen as ticks. The lines of an argument leave out
// the jump from -pi to pi.
[[nodiscard]] auto complex_contour_plot(const ComplexFunction& f, const Area& area, ComplexPart part = ComplexPart::modulus,
                                        std::vector<double> levels = {}, bool filled = false, const Options& options = {})
    -> Result<Scene>;
// The lines of equal real and of equal imaginary part, which cross at right angles where f is analytic and f' is
// not 0: the picture of f as a map.
[[nodiscard]] auto conformal_net_plot(const ComplexFunction& f, const Area& area, std::size_t lines = 12,
                                      const Options& options = {}) -> Result<Scene>;
// The images of the lines Re z = c and Im z = c of the area, n (2 to 60) of each.
[[nodiscard]] auto conformal_map_plot(const ComplexFunction& f, const Area& area, std::size_t n = 13,
                                      const Options& options = {}) -> Result<Scene>;
[[nodiscard]] auto complex_region_plot(const std::function<bool(std::complex<double>)>& inside, const Area& area,
                                       const Options& options = {}) -> Result<Scene>;

using ComplexCurve = std::function<std::complex<double>(double)>;
// The real and the imaginary part over a real variable.
[[nodiscard]] auto re_im_plot(const ComplexCurve& f, double a, double b, const Options& options = {}) -> Result<Scene>;
// The modulus over a real variable, the area below in the colour of the argument.
[[nodiscard]] auto abs_arg_plot(const ComplexCurve& f, double a, double b, const Options& options = {}) -> Result<Scene>;

// --- Sets of iterated maps -----------------------------------------------------------------------------------

struct IterationOptions {
    std::size_t iterations{200};  // 1 to 10000
    std::size_t columns{320};     // of the picture, 16 to 1000
};
// The colour tells after how many steps of z -> z^2 + c a point is shown to leave, black that it was not (within the
// given steps; near the border that is no proof). By the verdicts of nimblecas.fractals. columns x rows x iterations is
// at most 2e8.
[[nodiscard]] auto mandelbrot_plot(const Area& area = {-2.2, 0.8, -1.25, 1.25}, const IterationOptions& how = {},
                                   const Options& options = {}) -> Result<Scene>;
[[nodiscard]] auto julia_plot(std::complex<double> c, const Area& area = {-1.7, 1.7, -1.25, 1.25},
                              const IterationOptions& how = {}, const Options& options = {}) -> Result<Scene>;

}  // namespace nimblecas::field_plots

namespace nimblecas::field_plots {

[[nodiscard]] auto part_of(ComplexPart part, std::complex<double> z) -> double;
[[nodiscard]] auto sound_area(const Area& a) -> Result<void>;
[[nodiscard]] auto require_that(bool right, MathError error = MathError::domain_error) -> Result<void>;
// The lines where the argument of f is one of the levels.
[[nodiscard]] auto argument_lines(const ComplexFunction& f, const Area& area, std::span<const double> levels, const Options& options)
    -> Result<Scene>;
// The range of the values that a map of colours or levels shows: without the heights near poles.
[[nodiscard]] auto usual_range(std::span<const double> values) -> std::optional<std::array<double, 2>>;
[[nodiscard]] auto rows_for(const Area& area, const Options& options, std::size_t columns) -> std::size_t;

}  // namespace nimblecas::field_plots
