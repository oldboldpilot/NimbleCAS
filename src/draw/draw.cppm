// @author Olumuyiwa Oluwasanmi
//
// Plots and diagrams with plain arguments, so that text can ask for them: expressions, names of
// variables, numbers and lists. Each returns a graphics::Scene made by nimblecas.plot or
// nimblecas.diagram, with their guarantees and their limits.
//
// Every function of an expression refuses, with domain_error, a symbol other than the variables
// it is given. Where an expression has no real value the plot has a gap. The axes have the names of the variables
// unless the options name them.

export module nimblecas.draw;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.matrix;
import nimblecas.graph;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.space_plot;
import nimblecas.diagram;

export namespace nimblecas::draw {

using graphics::Scene;

// y = f(x) for x in [a, b].
[[nodiscard]] auto plot(const Expr& f, std::string_view x, double a, double b, const plot::Options& options = {})
    -> Result<Scene>;
// Several functions on the same axes, at most 16, each named in the legend.
[[nodiscard]] auto plot(const std::vector<Expr>& fs, std::string_view x, double a, double b, const plot::Options& options = {})
    -> Result<Scene>;
// The same on logarithmic axes; a > 0, and only positive values show.
[[nodiscard]] auto log_log_plot(const Expr& f, std::string_view x, double a, double b, const plot::Options& options = {})
    -> Result<Scene>;
// The curve (fx(t), fy(t)).
[[nodiscard]] auto parametric_plot(const Expr& fx, const Expr& fy, std::string_view t, double a, double b, const plot::Options& options = {})
    -> Result<Scene>;
// The curve r(t) in polar coordinates.
[[nodiscard]] auto polar_curve_plot(const Expr& r, std::string_view t, double a, double b, const plot::Options& options = {})
    -> Result<Scene>;

// Plots of f(x, y) over [x0, x1] x [y0, y1].
[[nodiscard]] auto contour_plot(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto filled_contour_plot(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto density_plot(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options = {})
    -> Result<Scene>;
// The curve f = 0.
[[nodiscard]] auto implicit_plot(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto surface_graph(const Expr& f, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const space_plot::Options3& options = {})
    -> Result<Scene>;
// The field (u, v) as arrows, and as streamlines: the phase portrait of x' = u, y' = v.
[[nodiscard]] auto vector_field_plot(const Expr& u, const Expr& v, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto phase_portrait(const Expr& u, const Expr& v, std::string_view x, double x0, double x1, std::string_view y, double y0, double y1, const plot::Options& options = {})
    -> Result<Scene>;
// Domain colouring of a function of the complex variable z over a rectangle: hue is the
// argument, the bands are doublings of the modulus. The symbol i is the imaginary unit, pi and e
// the constants; sin cos tan sinh cosh tanh exp log sqrt abs are understood, others are
// not_implemented.
[[nodiscard]] auto domain_plot(const Expr& f, std::string_view z, double re0, double re1, double im0, double im1, const plot::Options& options = {})
    -> Result<Scene>;

// Data.
[[nodiscard]] auto line_plot(const std::vector<double>& xs, const std::vector<double>& ys, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto scatter_plot(const std::vector<double>& xs, const std::vector<double>& ys, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto bar_chart(const std::vector<double>& values, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto bar_chart(const std::vector<double>& values, const std::vector<std::string>& names, const plot::Options& options = {})
    -> Result<Scene>;
// Bins by Sturges' rule.
[[nodiscard]] auto histogram_plot(const std::vector<double>& values, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto box_plot(const std::vector<std::vector<double>>& groups, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto pie_plot(const std::vector<double>& values, const std::vector<std::string>& names, const plot::Options& options = {})
    -> Result<Scene>;
[[nodiscard]] auto treemap_plot(const std::vector<double>& values, const std::vector<std::string>& names, const diagram::Options& options = {})
    -> Result<Scene>;

// The graph with an edge i-j for every non-zero entry: undirected when the matrix is symmetric,
// with the entry as its label when it is not 1. Square, at most 200 rows.
[[nodiscard]] auto graph_plot(const Matrix& adjacency, const diagram::Options& options = {})
    -> Result<Scene>;
// A graph of at most 200 vertices, with the weights that are not 1.
[[nodiscard]] auto graph_plot(const Graph& g, const diagram::Options& options = {}) -> Result<Scene>;
// The tree of an expression.
[[nodiscard]] auto tree_plot(const Expr& e, const diagram::Options& options = {})
    -> Result<Scene>;

}  // namespace nimblecas::draw
