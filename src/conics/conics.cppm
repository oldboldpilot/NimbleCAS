// Exact conics of the plane: kinds, centres, axes, foci, tangents, poles and intersections.
// @author Olumuyiwa Oluwasanmi
//
// Coefficients are in Q or have roots, comparisons are exact. Every function of a conic that can fail
// gives a domain_error if the quadratic part is 0. A result that needs the root of a number with roots which is no sum
// of roots (such as the foci of a turned ellipse, often) is not_implemented, and one with more than 6
// independent roots an overflow. The equation as an MvPoly and its rational points are in
// nimblecas.algebraic_geometry.

export module nimblecas.conics;

import std;
import nimblecas.core;
import nimblecas.plane_geometry;
import nimblecas.root_sums;

export namespace nimblecas::geometry {

// The points with a x^2 + b x y + c y^2 + d x + e y + f = 0.
struct PlaneConic {
    RootSum a;
    RootSum b;
    RootSum c;
    RootSum d;
    RootSum e;
    RootSum f;
};
enum class ConicKind : std::uint8_t {
    ellipse,
    circle,
    hyperbola,
    parabola,
    crossing_lines,
    parallel_lines,
    double_line,
    point,              // two lines that are not real cross there
    no_real_point,      // an ellipse
    no_real_line        // two parallel lines
};

// ---- Making conics -----------------------------------------------------------------------------

// domain_error unless exactly one conic goes through them: for equal points and for four on a line.
[[nodiscard]] auto conic_through(const std::array<PlanePoint, 5>& points) -> Result<PlaneConic>;
[[nodiscard]] auto conic_of_circle(const PlaneCircle& k) -> PlaneConic;
// The product of the two equations.
[[nodiscard]] auto conic_of_lines(const PlaneLine& l, const PlaneLine& m) -> PlaneConic;
// The points whose distances from the focus and from the line have the ratio of this root (for the
// square 1 a parabola). domain_error for a focus on the line and for a square that is not positive.
[[nodiscard]] auto conic_of_focus(const PlanePoint& focus, const PlaneLine& directrix, const RootSum& squared_eccentricity) -> Result<PlaneConic>;

// ---- What kind of conic ------------------------------------------------------------------------

// The left side of the equation at a point.
[[nodiscard]] auto conic_value(const PlaneConic& k, const PlanePoint& p) -> RootSum;
// Turning and moving the plane leaves these three numbers as they are.
struct ConicInvariants {
    RootSum trace;        // a + c
    RootSum minor;        // a c - b^2 / 4
    RootSum determinant;  // of the 3 x 3 matrix with a, c, f and the halves of b, d, e
};
[[nodiscard]] auto conic_invariants(const PlaneConic& k) -> ConicInvariants;
[[nodiscard]] auto conic_kind(const PlaneConic& k) -> Result<ConicKind>;
// The lines of which it consists, two or one; none for a point and no_real_line. domain_error for a
// conic that is not made of lines.
[[nodiscard]] auto conic_lines(const PlaneConic& k) -> Result<std::vector<PlaneLine>>;

// ---- Centre, axes, foci ------------------------------------------------------------------------

// domain_error for a parabola and for parallel lines.
[[nodiscard]] auto conic_centre(const PlaneConic& k) -> Result<PlanePoint>;
// Of an ellipse, circle or hyperbola; domain_error for another conic.
struct ConicAxes {
    PlaneLine major;  // the one with the foci
    PlaneLine minor;
    RootSum squared_semi_major;
    RootSum squared_semi_minor;  // above 0 also for the hyperbola x^2 / A - y^2 / B = 1, there B
};
[[nodiscard]] auto conic_axes(const PlaneConic& k) -> Result<ConicAxes>;
// 0 for a circle, 1 for a parabola. domain_error for a conic without foci.
[[nodiscard]] auto squared_eccentricity(const PlaneConic& k) -> Result<RootSum>;
// Two for an ellipse and a hyperbola, the least first (by x, then y), one for a circle and a parabola;
// domain_error for another conic. The directrix of a focus is its polar line.
[[nodiscard]] auto conic_foci(const PlaneConic& k) -> Result<std::vector<PlanePoint>>;
// domain_error for another conic than a parabola.
[[nodiscard]] auto parabola_vertex(const PlaneConic& k) -> Result<PlanePoint>;
// Of an ellipse or a circle, divided by pi; domain_error for another conic.
[[nodiscard]] auto ellipse_area_over_pi(const PlaneConic& k) -> Result<RootSum>;

// ---- Lines and points --------------------------------------------------------------------------

// Up to two points, the least first. domain_error for a line that is part of the conic.
[[nodiscard]] auto line_meets_conic(const PlaneLine& l, const PlaneConic& k) -> Result<std::vector<PlanePoint>>;
// domain_error where the polar line is not a line: for the centre.
[[nodiscard]] auto conic_polar(const PlaneConic& k, const PlanePoint& p) -> Result<PlaneLine>;
// domain_error for a conic made of lines or a point, and for a line through the centre.
[[nodiscard]] auto conic_pole(const PlaneConic& k, const PlaneLine& l) -> Result<PlanePoint>;
// The lines through p that touch the conic at a point (not the asymptotes): none to two. domain_error
// for a conic with the determinant 0.
[[nodiscard]] auto conic_tangents(const PlaneConic& k, const PlanePoint& p) -> Result<std::vector<PlaneLine>>;
// None to four points, by x, then y. domain_error if there are infinitely many. Some k + t m with a
// rational t must be made of lines, or m itself: then the points are those of these lines. There are up to
// three such t, the roots of a cubic; not_implemented if none is rational, or a coefficient of the cubic
// is not.
[[nodiscard]] auto conic_meets_conic(const PlaneConic& k, const PlaneConic& m) -> Result<std::vector<PlanePoint>>;

}  // namespace nimblecas::geometry
