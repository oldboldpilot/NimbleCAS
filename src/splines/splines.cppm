// NimbleCAS exact splines & Bezier / B-spline / NURBS curves over the rationals (ROADMAP 7).
// @author Olumuyiwa Oluwasanmi
//
// Piecewise-polynomial geometry done EXACTLY over the field Q. For rational knots,
// values, control points, weights and a rational parameter, every construction below is
// exact — there is no floating point and no tolerance anywhere in this module. Failure is
// reported only on the railway (Result<T> / MathError); nothing throws.
//
// Four families:
//
//   * CUBIC SPLINE interpolation. The C^2-continuity conditions on the second derivatives
//     (the "moments" M_i = S''(x_i)) form a TRIDIAGONAL linear system. It is assembled and
//     solved EXACTLY over Q by the Thomas algorithm in nimblecas.bandsolve
//     (solve_tridiagonal). Three boundary conditions are supported:
//       - NATURAL  : S''=0 at both ends (M_0 = M_n = 0), interior moments solved.
//       - CLAMPED  : given end first-derivatives S'(x_0), S'(x_n); all moments solved.
//       - PERIODIC : S, S', S'' wrap around (requires y_0 == y_n). The wrap makes the
//                    system CYCLIC-tridiagonal; it is reduced to two ordinary tridiagonal
//                    Thomas solves by the exact Sherman-Morrison correction — still exact
//                    over Q.
//     The result is a piecewise cubic: one RationalPoly per interval (in absolute x) plus
//     the moment array. evaluate(x) locates the interval and evaluates the exact cubic.
//
//   * HermiteSpline — a piecewise cubic Hermite (C^1) curve. from_slopes(x,y,d) is the
//     EXACT interpolant matching value y_i and slope d_i at each knot. pchip() derives the
//     slopes by the Fritsch-Carlson shape-preserving (monotonicity-tending) rule. HONESTY:
//     every PCHIP arithmetic step is exact over Q, but the SLOPE CHOICE itself is a
//     heuristic (a shape decision), not the unique slope forced by an interpolation
//     condition — documented here and reproducible bit-for-bit over Q.
//
//   * BEZIER curves in the Bernstein basis over rational control points. De Casteljau
//     evaluation (repeated convex combinations) is exact at a rational t in [0,1]; degree
//     elevation, de Casteljau subdivision (split at t), and the exact Bezier<->power-basis
//     (RationalPoly) conversions are provided. Scalar (1-D) and 2-D (Point2) control data.
//
//   * B-SPLINES via the Cox-de Boor recursion for the basis functions N_{i,p}(u), exact
//     over Q; curve evaluation C(u) = sum_i N_{i,p}(u) P_i. Open/clamped knot vectors are
//     supported (the endpoint special case makes a clamped curve interpolate its end
//     control points and gives partition of unity sum_i N_{i,p}(u) == 1 exactly).
//
//   * NURBS — rational B-splines with rational weights w_i:
//     C(u) = (sum_i w_i N_{i,p}(u) P_i) / (sum_i w_i N_{i,p}(u)), evaluated exactly over Q.
//     HONESTY: the exact-rational core covers the RATIONAL-WEIGHT case. Some classical
//     shapes need irrational data (an exact circle needs weight cos(theta) at a corner),
//     which lies outside the rational core and is deliberately not represented here.
//
// HONESTY BOUNDARY. Everything above is EXACT over Q for rational data: evaluation at a
// rational parameter is the exact rational value, with no numerical error to report.
// Conditioning and shape (Runge-like oscillation of a high-degree interpolant, the shape of
// a spline for badly spaced knots) are properties of the DATA/KNOTS, not errors introduced
// here. Curves requiring irrational data are outside this rational core. Degenerate inputs —
// unsorted/duplicate knots where strict monotonicity is required, mismatched sizes, a
// parameter t outside [0,1] or u outside the knot domain, too few points, or a non-periodic
// (y_0 != y_n) periodic request — are rejected with MathError::domain_error. Any int64
// boundary inside a Rational step propagates as MathError::overflow (Rule 32).

export module nimblecas.splines;

import std;
import nimblecas.core;
import nimblecas.ratpoly;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// A 2-D point with exact rational coordinates (for 2-D Bezier control data).
// ---------------------------------------------------------------------------
struct Point2 {
    Rational x;
    Rational y;
    [[nodiscard]] auto operator==(const Point2& o) const noexcept -> bool {
        return x == o.x && y == o.y;
    }
};

// ---------------------------------------------------------------------------
// Cubic spline interpolation (moment / tridiagonal method), exact over Q.
// ---------------------------------------------------------------------------

// Which boundary condition a CubicSpline was built with.
enum class SplineBoundary : std::uint8_t { natural, clamped, periodic };

// A C^2 interpolating cubic spline through knots (x_i, y_i). Holds the knots, values, the
// moment array M_i = S''(x_i), and one cubic RationalPoly per interval (expressed in the
// absolute variable x). evaluate(x) is exact for a rational x in [x_0, x_n].
class CubicSpline {
public:
    // NATURAL spline: S''(x_0) = S''(x_n) = 0. Requires >= 2 strictly increasing knots and a
    // matching value count, else domain_error.
    [[nodiscard]] static auto natural(std::span<const Rational> xs, std::span<const Rational> ys)
        -> Result<CubicSpline>;

    // CLAMPED spline: prescribed end slopes S'(x_0) = deriv_left, S'(x_n) = deriv_right.
    // Requires >= 2 strictly increasing knots and a matching value count, else domain_error.
    [[nodiscard]] static auto clamped(std::span<const Rational> xs, std::span<const Rational> ys,
                                      const Rational& deriv_left, const Rational& deriv_right)
        -> Result<CubicSpline>;

    // PERIODIC spline: S, S', S'' agree at the two ends. Requires >= 3 strictly increasing
    // knots, a matching value count, and y_0 == y_n (else domain_error).
    [[nodiscard]] static auto periodic(std::span<const Rational> xs, std::span<const Rational> ys)
        -> Result<CubicSpline>;

    [[nodiscard]] auto knots() const noexcept -> std::span<const Rational> { return xs_; }
    [[nodiscard]] auto values() const noexcept -> std::span<const Rational> { return ys_; }
    // The moment array M_i = S''(x_i) (n+1 entries).
    [[nodiscard]] auto moments() const noexcept -> std::span<const Rational> { return moments_; }
    [[nodiscard]] auto boundary() const noexcept -> SplineBoundary { return boundary_; }
    [[nodiscard]] auto piece_count() const noexcept -> std::size_t { return pieces_.size(); }
    // The cubic on interval [x_i, x_{i+1}] as a RationalPoly in absolute x (i < piece_count()).
    [[nodiscard]] auto piece(std::size_t i) const -> const RationalPoly& { return pieces_[i]; }
    [[nodiscard]] auto pieces() const noexcept -> std::span<const RationalPoly> { return pieces_; }

    // Exact evaluation at a rational x in [x_0, x_n]; x outside that range is domain_error.
    [[nodiscard]] auto evaluate(const Rational& x) const -> Result<Rational>;

private:
    CubicSpline() = default;
    // The spline with these moments; h are the spacings of xs.
    [[nodiscard]] static auto with_moments(std::span<const Rational> xs, std::span<const Rational> ys, std::vector<Rational> moments,
                                           std::span<const Rational> h, SplineBoundary boundary) -> Result<CubicSpline>;
    std::vector<Rational> xs_;
    std::vector<Rational> ys_;
    std::vector<Rational> moments_;
    std::vector<RationalPoly> pieces_;
    SplineBoundary boundary_{SplineBoundary::natural};
};

// ---------------------------------------------------------------------------
// Piecewise cubic Hermite spline (C^1) — exact given slopes; PCHIP shape slopes.
// ---------------------------------------------------------------------------
class HermiteSpline {
public:
    // EXACT interpolant matching value ys[i] and first-derivative slopes[i] at every knot.
    // Requires >= 2 strictly increasing knots and equal-length ys / slopes, else domain_error.
    [[nodiscard]] static auto from_slopes(std::span<const Rational> xs,
                                          std::span<const Rational> ys,
                                          std::span<const Rational> slopes)
        -> Result<HermiteSpline>;

    // PCHIP: derive shape-preserving (monotonicity-tending) slopes by the Fritsch-Carlson
    // rule, then build the exact Hermite interpolant. The arithmetic is exact over Q; the
    // slope CHOICE is a documented heuristic, not a unique interpolation condition.
    [[nodiscard]] static auto pchip(std::span<const Rational> xs, std::span<const Rational> ys)
        -> Result<HermiteSpline>;

    [[nodiscard]] auto knots() const noexcept -> std::span<const Rational> { return xs_; }
    [[nodiscard]] auto values() const noexcept -> std::span<const Rational> { return ys_; }
    [[nodiscard]] auto slopes() const noexcept -> std::span<const Rational> { return slopes_; }
    [[nodiscard]] auto piece_count() const noexcept -> std::size_t { return pieces_.size(); }
    [[nodiscard]] auto piece(std::size_t i) const -> const RationalPoly& { return pieces_[i]; }
    [[nodiscard]] auto pieces() const noexcept -> std::span<const RationalPoly> { return pieces_; }

    [[nodiscard]] auto evaluate(const Rational& x) const -> Result<Rational>;

private:
    HermiteSpline() = default;
    std::vector<Rational> xs_;
    std::vector<Rational> ys_;
    std::vector<Rational> slopes_;
    std::vector<RationalPoly> pieces_;
};

// ---------------------------------------------------------------------------
// Bezier curves (scalar / 1-D control values), Bernstein basis over Q.
// ---------------------------------------------------------------------------
inline constexpr std::size_t kMaxBezierDegree = 1'000'000;

class BezierCurve {
public:
    // Build from control points b_0..b_n (n = degree). At least one control point is
    // required (else domain_error).
    [[nodiscard]] static auto make(std::vector<Rational> control_points) -> Result<BezierCurve>;

    [[nodiscard]] auto degree() const noexcept -> std::size_t { return control_.size() - 1; }
    [[nodiscard]] auto control_points() const noexcept -> std::span<const Rational> {
        return control_;
    }

    // De Casteljau evaluation at rational t in [0,1] (t outside -> domain_error). Exact.
    [[nodiscard]] auto evaluate(const Rational& t) const -> Result<Rational>;

    // Bernstein-basis evaluation sum_i C(n,i) t^i (1-t)^{n-i} b_i at t in [0,1]. Equal to
    // evaluate() mathematically; provided so the two forms can be cross-checked exactly.
    [[nodiscard]] auto evaluate_bernstein(const Rational& t) const -> Result<Rational>;

    // Degree elevation: an equal-shape curve of degree+1.
    [[nodiscard]] auto elevate() const -> Result<BezierCurve>;

    // The power-basis polynomial B(t) = sum_j c_j t^j (a RationalPoly in t). Exact.
    [[nodiscard]] auto to_power_basis() const -> Result<RationalPoly>;

    // The degree-`degree` Bezier whose power-basis polynomial is `p` (deg(p) <= degree).
    // Inverse of to_power_basis(); fails with domain_error if deg(p) > degree or degree > kMaxBezierDegree.
    [[nodiscard]] static auto from_power_basis(const RationalPoly& p, std::size_t degree)
        -> Result<BezierCurve>;

private:
    BezierCurve() = default;
    explicit BezierCurve(std::vector<Rational> c) : control_(std::move(c)) {}
    std::vector<Rational> control_;  // b_0..b_n, always non-empty
};

// De Casteljau split of a Bezier at t: the left [0,t] and right [t,1] sub-curves, each a
// Bezier of the same degree; together they reproduce the original.
struct BezierSplit {
    BezierCurve left;
    BezierCurve right;
};

// Subdivide `curve` at t in [0,1] into its left and right halves (exact). t out of range
// -> domain_error.
[[nodiscard]] auto bezier_subdivide(const BezierCurve& curve, const Rational& t)
    -> Result<BezierSplit>;

// ---------------------------------------------------------------------------
// Bezier curves with 2-D control points (pairs of rationals).
// ---------------------------------------------------------------------------
// Every Bezier operation is affine in the control coordinates, so a 2-D curve is exactly a
// pair of independent scalar curves (one per coordinate). This class is that pair.
class BezierCurve2 {
public:
    [[nodiscard]] static auto make(const std::vector<Point2>& control_points) -> Result<BezierCurve2>;

    [[nodiscard]] auto degree() const noexcept -> std::size_t { return x_.degree(); }
    [[nodiscard]] auto control_points() const -> std::vector<Point2>;

    [[nodiscard]] auto evaluate(const Rational& t) const -> Result<Point2>;
    [[nodiscard]] auto elevate() const -> Result<BezierCurve2>;

private:
    BezierCurve2(BezierCurve x, BezierCurve y) : x_(std::move(x)), y_(std::move(y)) {}
    BezierCurve x_;
    BezierCurve y_;
};

// ---------------------------------------------------------------------------
// B-splines (Cox-de Boor), exact over Q.
// ---------------------------------------------------------------------------
class BSpline {
public:
    // Build from a non-decreasing knot vector U, control points P, and degree p. Requires
    // p >= 1, at least one control point, and the size relation U.size() == P.size() + p + 1.
    // A strictly-decreasing step in U (unsorted), a size-relation violation, or an empty
    // control set is domain_error.
    [[nodiscard]] static auto make(std::vector<Rational> knots,
                                   std::vector<Rational> control_points, std::size_t degree)
        -> Result<BSpline>;

    [[nodiscard]] auto degree() const noexcept -> std::size_t { return degree_; }
    [[nodiscard]] auto knots() const noexcept -> std::span<const Rational> { return knots_; }
    [[nodiscard]] auto control_points() const noexcept -> std::span<const Rational> {
        return control_;
    }
    // The valid parameter domain [u_min, u_max] = [U_p, U_{m-p}].
    [[nodiscard]] auto domain_min() const -> Rational { return knots_[degree_]; }
    [[nodiscard]] auto domain_max() const -> Rational {
        return knots_[knots_.size() - 1 - degree_];
    }

    // The basis function N_{i,p}(u) via Cox-de Boor, exact over Q. i must index a control
    // point (i < control_points().size()), else domain_error.
    [[nodiscard]] auto basis_function(std::size_t i, const Rational& u) const -> Result<Rational>;

    // Curve evaluation C(u) = sum_i N_{i,p}(u) P_i, exact; u outside the domain -> domain_error.
    [[nodiscard]] auto evaluate(const Rational& u) const -> Result<Rational>;

private:
    BSpline() = default;
    std::vector<Rational> knots_;
    std::vector<Rational> control_;
    std::size_t degree_{1};
};

// ---------------------------------------------------------------------------
// NURBS — rational B-splines with rational weights, exact over Q.
// ---------------------------------------------------------------------------
class NurbsCurve {
public:
    // Build from knots U, control points P, rational weights w (one per control point), and
    // degree p. Same structural requirements as BSpline; additionally weights must match the
    // control-point count and every weight must be nonzero (a zero weight is domain_error).
    [[nodiscard]] static auto make(std::vector<Rational> knots,
                                   std::vector<Rational> control_points,
                                   std::vector<Rational> weights, std::size_t degree)
        -> Result<NurbsCurve>;

    [[nodiscard]] auto degree() const noexcept -> std::size_t { return spline_.degree(); }
    [[nodiscard]] auto knots() const noexcept -> std::span<const Rational> {
        return spline_.knots();
    }
    [[nodiscard]] auto control_points() const noexcept -> std::span<const Rational> {
        return spline_.control_points();
    }
    [[nodiscard]] auto weights() const noexcept -> std::span<const Rational> { return weights_; }

    // C(u) = (sum_i w_i N_{i,p}(u) P_i) / (sum_i w_i N_{i,p}(u)), exact over Q. u outside the
    // domain, or a zero denominator, is domain_error.
    [[nodiscard]] auto evaluate(const Rational& u) const -> Result<Rational>;

private:
    NurbsCurve(BSpline s, std::vector<Rational> w) : spline_(std::move(s)), weights_(std::move(w)) {}
    BSpline spline_;
    std::vector<Rational> weights_;
};

}  // namespace nimblecas
