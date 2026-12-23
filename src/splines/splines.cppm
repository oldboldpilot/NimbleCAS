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
import nimblecas.bandsolve;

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
    // Inverse of to_power_basis(); fails with domain_error if deg(p) > degree.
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

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {
namespace {

// --- small rational conveniences -------------------------------------------

[[nodiscard]] auto rat_zero() -> Rational { return Rational{}; }
[[nodiscard]] auto rat_one() -> Rational { return Rational::from_int(1); }
[[nodiscard]] auto ri(std::int64_t v) -> Rational { return Rational::from_int(v); }

// -1, 0, +1 sign of a Rational (denominator is always > 0, so the numerator decides).
[[nodiscard]] auto rat_sign(const Rational& r) -> int {
    if (r.is_zero()) {
        return 0;
    }
    return r.numerator() > 0 ? 1 : -1;
}

// Exact three-way comparison of two Rationals; overflow in the difference propagates.
[[nodiscard]] auto rat_cmp(const Rational& a, const Rational& b) -> Result<int> {
    return a.subtract(b).transform(rat_sign);
}

// C(n, k) as an exact Rational (an integer value, kept as a fraction for uniform arithmetic).
// Built multiplicatively so every intermediate stays reduced; overflow propagates.
[[nodiscard]] auto binomial(std::size_t n, std::size_t k) -> Result<Rational> {
    if (k > n) {
        return rat_zero();
    }
    if (k > n - k) {
        k = n - k;
    }
    return try_fold(std::views::iota(0UZ, k), rat_one(), [&](const Rational& result, std::size_t i) {
        // result *= (n - k + 1 + i) / (i + 1)
        return result * ri(static_cast<std::int64_t>(n - k + 1 + i)).divide(ri(static_cast<std::int64_t>(i + 1)));
    });
}

// Horner evaluation of a RationalPoly at a rational point (exact).
[[nodiscard]] auto poly_eval(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    return try_fold(p.coefficients() | std::views::reverse, rat_zero(),
                    [&](const Rational& acc, const Rational& c) { return acc.multiply(x) + c; });
}

// Exact linear interpolation a + t*(b - a) over Q (the de Casteljau / de Boor blend
// step). Overflow in any intermediate propagates as MathError::overflow.
[[nodiscard]] auto lerp(const Rational& a, const Rational& b, const Rational& t)
    -> Result<Rational> {
    return a + b.subtract(a) * t;
}

// p * factor, for a p on the railway.
[[nodiscard]] auto scaled(const Result<RationalPoly>& p, const Rational& factor) -> Result<RationalPoly> {
    return p.and_then([&](const RationalPoly& q) { return q.scale(factor); });
}

// --- validation helpers -----------------------------------------------------

// Are the knots strictly increasing? Overflow in a comparison propagates as overflow.
// domain_error unless the knots are strictly increasing, or for `ties` non-decreasing (equal
// entries, e.g. B-spline multiplicities). Overflow in a comparison propagates as overflow.
[[nodiscard]] auto require_increasing(std::span<const Rational> xs, bool ties) -> Result<void> {
    return try_for_each(xs | std::views::adjacent<2>, [ties](const auto& pair) {
        const auto& [before, after] = pair;
        return rat_cmp(before, after).and_then([ties](int order) {
            return order < 0 || (ties && order == 0) ? Result<void>{} : make_error<void>(MathError::domain_error);
        });
    });
}

// domain_error unless lo <= x <= hi.
[[nodiscard]] auto require_between(const Rational& x, const Rational& lo, const Rational& hi) -> Result<void> {
    return zip_results(rat_cmp(x, lo), rat_cmp(x, hi)).and_then(unpacked([](int from_lo, int from_hi) {
        return from_lo >= 0 && from_hi <= 0 ? Result<void>{} : make_error<void>(MathError::domain_error);
    }));
}

// Are the knots non-decreasing (equal entries allowed, e.g. B-spline multiplicities)?

// Interval spacings h_i = x_{i+1} - x_i (all > 0 for strictly increasing knots).
[[nodiscard]] auto spacings(std::span<const Rational> xs) -> Result<std::vector<Rational>> {
    return try_transform(xs | std::views::adjacent<2>, [](const auto& pair) {
        const auto& [before, after] = pair;
        return after.subtract(before);
    });
}

// Secant slopes delta_i = (y_{i+1} - y_i) / h_i.
[[nodiscard]] auto secants(std::span<const Rational> ys, std::span<const Rational> h)
    -> Result<std::vector<Rational>> {
    return try_transform(std::views::iota(0UZ, h.size()), [&](std::size_t i) { return ys[i + 1].subtract(ys[i]) / h[i]; });  // h_i != 0
}

// The spacings and the secant slopes of the data of a spline.
struct Intervals {
    std::vector<Rational> h;
    std::vector<Rational> delta;
};

[[nodiscard]] auto intervals_of(std::span<const Rational> xs, std::span<const Rational> ys) -> Result<Intervals> {
    return require_increasing(xs, false).and_then([&] { return spacings(xs); }).and_then([&](std::vector<Rational> h) {
        return secants(ys, h).transform([&](std::vector<Rational> delta) { return Intervals{std::move(h), std::move(delta)}; });
    });
}

// Locate the interval index i with xs[i] <= x <= xs[i+1] for a strictly increasing xs of at
// least two entries. domain_error if x lies outside [xs.front(), xs.back()].
[[nodiscard]] auto find_interval(std::span<const Rational> xs, const Rational& x)
    -> Result<std::size_t> {
    return require_between(x, xs.front(), xs.back())
        .and_then([&] {
            return try_find_first(std::views::iota(0UZ, xs.size() - 2), [&](std::size_t i) {
                return rat_cmp(x, xs[i + 1]).transform([i](int order) { return order <= 0 ? std::optional{i} : std::nullopt; });
            });
        })
        .transform([&](const std::optional<std::size_t>& found) { return found.value_or(xs.size() - 2); });  // the last covers x == xs.back()
}

// Evaluate a piecewise polynomial given its knots and per-interval pieces (in absolute x).
[[nodiscard]] auto eval_piecewise(std::span<const Rational> xs,
                                  std::span<const RationalPoly> pieces, const Rational& x)
    -> Result<Rational> {
    return find_interval(xs, x).and_then([&](std::size_t i) { return poly_eval(pieces[i], x); });
}

// --- piecewise-cubic assembly ----------------------------------------------

// The cubic on [x_i, x_{i+1}] from the moment (second-derivative) endpoints, in absolute x:
//   S(x) = M_i (x_{i+1}-x)^3/(6h) + M_{i+1}(x-x_i)^3/(6h)
//        + (y_i    - M_i    h^2/6)(x_{i+1}-x)/h
//        + (y_{i+1} - M_{i+1}h^2/6)(x-x_i)/h,   h = x_{i+1}-x_i.
[[nodiscard]] auto moment_piece(const Rational& xi, const Rational& xi1, const Rational& yi,
                                const Rational& yi1, const Rational& mi, const Rational& mi1,
                                const Rational& h) -> Result<RationalPoly> {
    // S = c3i*A^3 + c3j*B^3 + lin_i*A + lin_j*B with A = (x_{i+1} - x), B = (x - x_i).
    const auto combine = [](const RationalPoly& a, const RationalPoly& b, const Rational& c3i, const Rational& c3j,
                            const Rational& lin_i, const Rational& lin_j) {
        const auto a2 = a.multiply(a);
        const auto b2 = b.multiply(b);
        const auto a3 = a2 * a;
        const auto b3 = b2 * b;
        const auto ta3 = scaled(a3, c3i);
        const auto tb3 = scaled(b3, c3j);
        return ta3 + tb3 + a.scale(lin_i) + b.scale(lin_j);
    };
    return xi.negate().and_then([&](const Rational& negxi) {
        const RationalPoly a = RationalPoly::from_coeffs({xi1, ri(-1)});
        const RationalPoly b = RationalPoly::from_coeffs({negxi, ri(1)});
        // Cubic coefficients c3i = M_i/(6h), c3j = M_{i+1}/(6h), and linear coefficients
        // lin_i = y_i/h - M_i h/6, lin_j = y_{i+1}/h - M_{i+1} h/6.
        const auto six_h = h.multiply(ri(6));
        return zip_results(mi / six_h, mi1 / six_h, yi.divide(h) - mi.multiply(h) / ri(6), yi1.divide(h) - mi1.multiply(h) / ri(6))
            .and_then(unpacked([&](const Rational& c3i, const Rational& c3j, const Rational& lin_i, const Rational& lin_j) {
                return combine(a, b, c3i, c3j, lin_i, lin_j);
            }));
    });
}

// The cubic Hermite piece on [x_i, x_{i+1}] with values y_i,y_{i+1} and slopes d_i,d_{i+1}
// (in absolute x). Uses the Hermite basis with t = (x - x_i)/h:
//   H = h00(t) y_i + h10(t) (h d_i) + h01(t) y_{i+1} + h11(t) (h d_{i+1}),
//   h00 = 2t^3-3t^2+1, h10 = t^3-2t^2+t, h01 = -2t^3+3t^2, h11 = t^3-t^2.
[[nodiscard]] auto hermite_piece(const Rational& xi, const Rational& yi,
                                 const Rational& yi1, const Rational& di, const Rational& di1,
                                 const Rational& h) -> Result<RationalPoly> {
    // H from t = (x - x_i)/h, t^2 and t^3.
    const auto combine = [&](const RationalPoly& t, const RationalPoly& t2, const RationalPoly& t3, const Rational& hdi, const Rational& hdi1) {
        const auto three_t2 = t2.scale(ri(3));
        const auto h00 = t3.scale(ri(2)) - three_t2 + RationalPoly::constant(rat_one());  // 2t^3 - 3t^2 + 1
        const auto h10 = t3 - t2.scale(ri(2)) + t;                                       // t^3 - 2t^2 + t
        const auto h01 = t3.scale(ri(-2)) + three_t2;                                    // -2t^3 + 3t^2
        const auto h11 = t3.subtract(t2);                                                // t^3 - t^2
        // H = y_i*h00 + (h d_i)*h10 + y_{i+1}*h01 + (h d_{i+1})*h11.
        return scaled(h00, yi) + scaled(h10, hdi) + scaled(h01, yi1) + scaled(h11, hdi1);
    };
    const auto inv_h = rat_one().divide(h);  // h != 0
    return zip_results(inv_h, xi.negate() * inv_h, h.multiply(di), h.multiply(di1))
        .and_then(unpacked([&](const Rational& slope, const Rational& c0, const Rational& hdi, const Rational& hdi1) {
            const RationalPoly t = RationalPoly::from_coeffs({c0, slope});  // (x - x_i)/h
            return t.multiply(t).and_then([&](const RationalPoly& t2) {
                return t2.multiply(t).and_then([&](const RationalPoly& t3) { return combine(t, t2, t3, hdi, hdi1); });
            });
        }));
}

// Assemble every moment_piece for a solved spline.
[[nodiscard]] auto build_moment_pieces(std::span<const Rational> xs, std::span<const Rational> ys,
                                       std::span<const Rational> moments,
                                       std::span<const Rational> h)
    -> Result<std::vector<RationalPoly>> {
    return try_transform(std::views::iota(0UZ, h.size()), [&](std::size_t i) {
        return moment_piece(xs[i], xs[i + 1], ys[i], ys[i + 1], moments[i], moments[i + 1], h[i]);
    });
}

// The equation h0 M_{i-1} + 2 (h0 + h1) M_i + h1 M_{i+1} = 6 (d1 - d0) of a knot between two
// intervals: writes its diagonal entry and its right-hand side.
[[nodiscard]] auto moment_row(const Rational& h0, const Rational& h1, const Rational& d0, const Rational& d1,
                              Rational& diagonal, Rational& right) -> Result<void> {
    return (h0.add(h1) * ri(2)).transform(assign_to(diagonal)).and_then([&] { return (d1.subtract(d0) * ri(6)).transform(assign_to(right)); });
}

// The tridiagonal system of the moments of a spline.
struct MomentSystem {
    std::vector<Rational> sub;
    std::vector<Rational> diag;
    std::vector<Rational> super;
    std::vector<Rational> rhs;

    explicit MomentSystem(std::size_t size) : sub(size - 1), diag(size), super(size - 1), rhs(size) {}
    [[nodiscard]] auto solve() const -> Result<std::vector<Rational>> { return solve_tridiagonal(sub, diag, super, rhs); }
};

// The moments at the interior knots, with zero moments at both ends (natural).
[[nodiscard]] auto natural_moments(const Intervals& data) -> Result<std::vector<Rational>> {
    const auto& [h, delta] = data;
    const std::size_t knots = h.size() + 1;
    if (knots == 2) {
        return std::vector<Rational>(2, rat_zero());
    }
    const std::size_t s = knots - 2;  // interior unknowns M_1..M_{n-1}
    MomentSystem system(s);
    return try_for_each(std::views::iota(0UZ, s), [&](std::size_t r) {
        const std::size_t i = r + 1;  // interior knot index
        if (r > 0) {
            system.sub[r - 1] = h[r];  // coefficient of M_{i-1}
        }
        if (i < s) {
            system.super[r] = h[i];  // coefficient of M_{i+1}
        }
        return moment_row(h[r], h[i], delta[r], delta[i], system.diag[r], system.rhs[r]);
    }).and_then([&] {
        return system.solve();
    }).transform([&](const std::vector<Rational>& interior) {
        std::vector<Rational> moments(knots, rat_zero());  // M_0 = M_n = 0
        std::ranges::copy(interior, moments.begin() + 1);
        return moments;
    });
}

// The moments with the first derivatives given at both ends.
[[nodiscard]] auto clamped_moments(const Intervals& data, const Rational& deriv_left, const Rational& deriv_right)
    -> Result<std::vector<Rational>> {
    const auto& [h, delta] = data;
    const std::size_t n = h.size();  // intervals; unknowns M_0..M_n
    MomentSystem system(n + 1);
    std::ranges::copy(h, system.sub.begin());
    std::ranges::copy(h, system.super.begin());
    const Rational none = rat_zero();
    // Row 0: 2 h_0 M_0 + h_0 M_1 = 6(delta_0 - deriv_left).
    return moment_row(none, h.front(), deriv_left, delta.front(), system.diag.front(), system.rhs.front())
        .and_then([&] {
            return try_for_each(std::views::iota(1UZ, n), [&](std::size_t i) {
                const std::size_t before = i - 1;
                return moment_row(h[before], h[i], delta[before], delta[i], system.diag[i], system.rhs[i]);
            });
        })
        // Row n: h_{n-1} M_{n-1} + 2 h_{n-1} M_n = 6(deriv_right - delta_{n-1}).
        .and_then([&] { return moment_row(h.back(), none, delta.back(), deriv_right, system.diag.back(), system.rhs.back()); })
        .and_then([&] { return system.solve(); });
}

// The moments of a periodic spline: a cyclic tridiagonal system, solved by Sherman-Morrison.
[[nodiscard]] auto periodic_moments(const Intervals& data) -> Result<std::vector<Rational>> {
    const auto& [h, delta] = data;
    const std::size_t nn = h.size();  // intervals; unknowns M_0..M_{nn-1}, M_nn == M_0
    // Cyclic-tridiagonal rows i = 0..nn-1 (indices mod nn):
    //   a_i M_{i-1} + b_i M_i + c_i M_{i+1} = d_i,
    //   a_i = h_{i-1}, b_i = 2(h_{i-1}+h_i), c_i = h_i,
    //   d_i = 6(delta_i - delta_{i-1}),   h_{-1}=h_{nn-1}, delta_{-1}=delta_{nn-1}.
    // A = T + u v^T with the two corner entries alpha = A[nn-1][0] = c_{nn-1} and
    // beta = A[0][nn-1] = a_0 folded into u v^T. gamma = -b_0 (nonzero, b_0 > 0).
    const Rational alpha = h.back();
    const Rational beta = h.back();
    MomentSystem system(nn);
    for (std::size_t i = 1; i < nn; ++i) {
        system.sub[i - 1] = h[i - 1];
        system.super[i - 1] = h[i - 1];
    }
    const auto cyclic_row = [&](std::size_t i) {
        const std::size_t before = i == 0 ? nn - 1 : i - 1;
        return moment_row(h[before], h[i], delta[before], delta[i], system.diag[i], system.rhs[i]);
    };
    // T: the band of A with diag[0] -= gamma and diag[nn-1] -= alpha*beta/gamma.
    const auto remove_corners = [&](const Rational& gamma) {
        return system.diag.front().subtract(gamma).transform(assign_to(system.diag.front())).and_then([&] {
            return (system.diag.back() - alpha.multiply(beta) / gamma).transform(assign_to(system.diag.back()));
        });
    };
    // v = e_0 + (beta/gamma) e_{nn-1}. fact = (v.y)/(1 + v.z); x = y - fact z.
    const auto corrected = [&](const Rational& gamma, const std::vector<Rational>& y, const std::vector<Rational>& z) {
        const auto along_v = [&](const std::vector<Rational>& w) { return w.front() + w.back() * beta.divide(gamma); };
        return zip_results(along_v(y), along_v(z) + rat_one())
            .and_then(unpacked([](const Rational& vy, const Rational& denom) {
                return denom.is_zero() ? make_error<Rational>(MathError::domain_error)  // singular periodic system
                                       : vy.divide(denom);
            }))
            .and_then([&](const Rational& fact) {
                return try_transform(std::views::zip(y, z), [&](const auto& pair) {
                    const auto& [yi, zi] = pair;
                    return yi - fact.multiply(zi);
                });
            });
    };
    return try_for_each(std::views::iota(0UZ, nn), cyclic_row)
        .and_then([&] { return system.diag.front().negate(); })
        .and_then([&](const Rational& gamma) {
            return remove_corners(gamma).and_then([&] { return system.solve(); }).and_then([&](const std::vector<Rational>& y) {
                // T y = d and T z = u with u = gamma e_0 + alpha e_{nn-1}.
                std::ranges::fill(system.rhs, rat_zero());
                system.rhs.front() = gamma;
                system.rhs.back() = alpha;
                return system.solve().and_then([&](const std::vector<Rational>& z) { return corrected(gamma, y, z); });
            });
        })
        .transform([](std::vector<Rational> moments) {
            const Rational first = moments.front();
            moments.push_back(first);  // M_n == M_0 (periodicity)
            return moments;
        });
}

}  // namespace

// --- CubicSpline::natural ---------------------------------------------------

auto CubicSpline::with_moments(std::span<const Rational> xs, std::span<const Rational> ys, std::vector<Rational> moments,
                               std::span<const Rational> h, SplineBoundary boundary) -> Result<CubicSpline> {
    return build_moment_pieces(xs, ys, moments, h).transform([&](std::vector<RationalPoly> pieces) {
        CubicSpline out;
        out.xs_.assign(xs.begin(), xs.end());
        out.ys_.assign(ys.begin(), ys.end());
        out.moments_ = std::move(moments);
        out.pieces_ = std::move(pieces);
        out.boundary_ = boundary;
        return out;
    });
}

auto CubicSpline::natural(std::span<const Rational> xs, std::span<const Rational> ys)
    -> Result<CubicSpline> {
    if (xs.size() != ys.size() || xs.size() < 2) {
        return make_error<CubicSpline>(MathError::domain_error);
    }
    return intervals_of(xs, ys).and_then([&](const Intervals& data) {
        return natural_moments(data).and_then([&](std::vector<Rational> moments) {
            return with_moments(xs, ys, std::move(moments), data.h, SplineBoundary::natural);
        });
    });
}

// --- CubicSpline::clamped ---------------------------------------------------

auto CubicSpline::clamped(std::span<const Rational> xs, std::span<const Rational> ys,
                          const Rational& deriv_left, const Rational& deriv_right)
    -> Result<CubicSpline> {
    if (xs.size() != ys.size() || xs.size() < 2) {
        return make_error<CubicSpline>(MathError::domain_error);
    }
    return intervals_of(xs, ys).and_then([&](const Intervals& data) {
        return clamped_moments(data, deriv_left, deriv_right).and_then([&](std::vector<Rational> moments) {
            return with_moments(xs, ys, std::move(moments), data.h, SplineBoundary::clamped);
        });
    });
}

// --- CubicSpline::periodic (cyclic tridiagonal via Sherman-Morrison) --------

auto CubicSpline::periodic(std::span<const Rational> xs, std::span<const Rational> ys)
    -> Result<CubicSpline> {
    if (xs.size() != ys.size() || xs.size() < 3) {
        return make_error<CubicSpline>(MathError::domain_error);
    }
    return require_increasing(xs, false)
        .and_then([&] {
            // Periodicity requires y_0 == y_n.
            return ys.front() == ys.back() ? intervals_of(xs, ys) : make_error<Intervals>(MathError::domain_error);
        })
        .and_then([&](const Intervals& data) {
            return periodic_moments(data).and_then([&](std::vector<Rational> moments) {
                return with_moments(xs, ys, std::move(moments), data.h, SplineBoundary::periodic);
            });
        });
}

auto CubicSpline::evaluate(const Rational& x) const -> Result<Rational> {
    return eval_piecewise(xs_, pieces_, x);
}

// --- HermiteSpline ----------------------------------------------------------

auto HermiteSpline::from_slopes(std::span<const Rational> xs, std::span<const Rational> ys,
                                std::span<const Rational> slopes) -> Result<HermiteSpline> {
    if (xs.size() != ys.size() || xs.size() != slopes.size() || xs.size() < 2) {
        return make_error<HermiteSpline>(MathError::domain_error);
    }
    return require_increasing(xs, false)
        .and_then([&] { return spacings(xs); })
        .and_then([&](const std::vector<Rational>& h) {
            return try_transform(std::views::iota(0UZ, h.size()), [&](std::size_t i) {
                return hermite_piece(xs[i], ys[i], ys[i + 1], slopes[i], slopes[i + 1], h[i]);
            });
        })
        .transform([&](std::vector<RationalPoly> pieces) {
            HermiteSpline out;
            out.xs_.assign(xs.begin(), xs.end());
            out.ys_.assign(ys.begin(), ys.end());
            out.slopes_.assign(slopes.begin(), slopes.end());
            out.pieces_ = std::move(pieces);
            return out;
        });
}

namespace {

// Fritsch-Carlson shape-preserving limit for a one-sided endpoint slope d, given the
// adjacent secant delta_end and the next secant delta_next. Keeps the endpoint from
// introducing a spurious extremum: zero it if it opposes delta_end, else clamp its magnitude
// to 3|delta_end| when the two adjacent secants disagree in sign. Exact over Q.
[[nodiscard]] auto limit_endpoint(const Rational& d, const Rational& delta_end,
                                  const Rational& delta_next) -> Result<Rational> {
    const int sd = rat_sign(d);
    if (sd == 0) {
        return d;
    }
    const int se = rat_sign(delta_end);
    if (sd != se) {
        return rat_zero();
    }
    if (se == rat_sign(delta_next)) {
        return d;
    }
    return delta_end.multiply(ri(3)).and_then([&](const Rational& three) {
        // same sign as delta_end: clamp |d| down to |3 delta_end| when it exceeds it.
        return rat_cmp(d, three).transform([&](int order) { return order == se ? three : d; });
    });
}

// The endpoint slope: the non-centered three-point formula
// ((2 h_0 + h_1) delta_0 - h_0 delta_1) / (h_0 + h_1), then shape-limited; 0 is the end interval.
[[nodiscard]] auto pchip_endpoint_slope(const Rational& h0, const Rational& h1, const Rational& d0, const Rational& d1)
    -> Result<Rational> {
    const auto three_point = ((h0.multiply(ri(2)) + h1) * d0 - h0.multiply(d1)) / h0.add(h1);
    return three_point.and_then([&](const Rational& d) { return limit_endpoint(d, d0, d1); });
}

// The PCHIP interior slope at knot i (weighted harmonic mean of the two adjacent secants),
// or 0 where the data is not locally monotone. Exact over Q.
[[nodiscard]] auto pchip_interior_slope(const Rational& hL, const Rational& hR,
                                        const Rational& dL, const Rational& dR)
    -> Result<Rational> {
    const int sL = rat_sign(dL);
    const int sR = rat_sign(dR);
    if (sL == 0 || sR == 0 || sL != sR) {
        return rat_zero();  // local extremum / flat: zero slope preserves monotonicity
    }
    // w1 = 2 hR + hL, w2 = hR + 2 hL; d = (w1 + w2) / (w1/dL + w2/dR). The last divisor is not 0:
    // both of its terms have the sign of dL and dR.
    const auto w1 = hR.multiply(ri(2)) + hL;
    const auto w2 = hR + hL.multiply(ri(2));
    return (w1 + w2) / (w1 / dL + w2 / dR);
}

[[nodiscard]] auto pchip_slopes(const Intervals& data) -> Result<std::vector<Rational>> {
    const auto& [h, delta] = data;
    const std::size_t n = h.size();
    if (n == 1) {
        // Two points: the unique monotone choice is the linear slope at both ends.
        return std::vector<Rational>(2, delta[0]);
    }
    std::vector<Rational> slopes(n + 1);
    return try_for_each(std::views::iota(1UZ, n), [&](std::size_t i) {
        const std::size_t before = i - 1;
        return pchip_interior_slope(h[before], h[i], delta[before], delta[i]).transform(assign_to(slopes[i]));
    }).and_then([&] {
        return pchip_endpoint_slope(h[0], h[1], delta[0], delta[1]).transform(assign_to(slopes.front()));
    }).and_then([&] {
        const std::size_t last = n - 1;
        const std::size_t before = n - 2;
        return pchip_endpoint_slope(h[last], h[before], delta[last], delta[before]).transform(assign_to(slopes.back()));
    }).transform([&] { return std::move(slopes); });
}

}  // namespace

auto HermiteSpline::pchip(std::span<const Rational> xs, std::span<const Rational> ys)
    -> Result<HermiteSpline> {
    if (xs.size() != ys.size() || xs.size() < 2) {
        return make_error<HermiteSpline>(MathError::domain_error);
    }
    return intervals_of(xs, ys).and_then(pchip_slopes).and_then([&](const std::vector<Rational>& slopes) { return from_slopes(xs, ys, slopes); });
}

auto HermiteSpline::evaluate(const Rational& x) const -> Result<Rational> {
    return eval_piecewise(xs_, pieces_, x);
}

// --- BezierCurve ------------------------------------------------------------

namespace {

// Step r of de Casteljau's algorithm: b_i <- (1 - t) b_i + t b_{i+1} for the i with i + r < size.
[[nodiscard]] auto de_casteljau_step(std::vector<Rational>& b, std::size_t r, const Rational& t) -> Result<void> {
    return try_for_each(std::views::iota(0UZ, b.size() - r), [&](std::size_t i) { return lerp(b[i], b[i + 1], t).transform(assign_to(b[i])); });
}

// 1, x, ..., x^n and the same for y. The two are independent, and the processor computes them
// side by side when they alternate.
using Powers = std::array<std::vector<Rational>, 2>;
[[nodiscard]] auto powers_of(const Rational& x, const Rational& y, std::size_t n) -> Result<Powers> {
    std::vector<Rational> xs(n + 1, rat_one());
    std::vector<Rational> ys(n + 1, rat_one());
    return try_for_each(std::views::iota(1UZ, n + 1), [&](std::size_t i) {
        const std::size_t before = i - 1;
        return xs[before].multiply(x).transform(assign_to(xs[i])).and_then([&] { return ys[before].multiply(y).transform(assign_to(ys[i])); });
    }).transform([&] { return Powers{std::move(xs), std::move(ys)}; });
}

}  // namespace

auto BezierCurve::make(std::vector<Rational> control_points) -> Result<BezierCurve> {
    if (control_points.empty()) {
        return make_error<BezierCurve>(MathError::domain_error);
    }
    return BezierCurve{std::move(control_points)};
}

auto BezierCurve::evaluate(const Rational& t) const -> Result<Rational> {
    std::vector<Rational> b(control_.begin(), control_.end());
    return require_between(t, rat_zero(), rat_one())
        .and_then([&] { return try_for_each(std::views::iota(1UZ, b.size()), [&](std::size_t r) { return de_casteljau_step(b, r, t); }); })
        .transform([&] { return b.front(); });
}

auto BezierCurve::evaluate_bernstein(const Rational& t) const -> Result<Rational> {
    const std::size_t n = degree();
    const auto sum = [&](const Powers& powers) {
        const auto& [tp, op] = powers;
        return try_fold(std::views::iota(0UZ, n + 1), rat_zero(), [&](const Rational& acc, std::size_t i) {
            return acc + binomial(n, i) * tp[i] * op[n - i] * control_[i];
        });
    };
    return require_between(t, rat_zero(), rat_one())
        .and_then([&] { return rat_one().subtract(t); })
        .and_then([&](const Rational& omt) { return powers_of(t, omt, n); })
        .and_then(sum);
}

auto BezierCurve::elevate() const -> Result<BezierCurve> {
    const std::size_t n = degree();
    std::vector<Rational> out(n + 2);
    out[0] = control_[0];
    out[n + 1] = control_[n];
    return try_for_each(std::views::iota(1UZ, n + 1), [&](std::size_t i) {
        // out[i] = (i/(n+1)) b[i-1] + (1 - i/(n+1)) b[i].
        return ri(static_cast<std::int64_t>(i)).divide(ri(static_cast<std::int64_t>(n + 1))).and_then([&](const Rational& frac) {
            return (frac.multiply(control_[i - 1]) + rat_one().subtract(frac) * control_[i]).transform(assign_to(out[i]));
        });
    }).transform([&] { return BezierCurve{std::move(out)}; });
}

auto BezierCurve::to_power_basis() const -> Result<RationalPoly> {
    const std::size_t n = degree();
    return try_transform(std::views::iota(0UZ, n + 1), [&](std::size_t j) {
        // c_j = C(n,j) * sum_{i=0}^{j} (-1)^{j-i} C(j,i) b_i.
        const auto inner = try_fold(std::views::iota(0UZ, j + 1), rat_zero(), [&](const Rational& sum, std::size_t i) {
            const auto term = binomial(j, i) * control_[i];
            return sum + ((j - i) % 2 != 0 ? -term : term);
        });
        return inner.and_then([&](const Rational& sum) { return binomial(n, j) * sum; });
    }).transform([](std::vector<Rational> coeffs) { return RationalPoly::from_coeffs(std::move(coeffs)); });
}

auto BezierCurve::from_power_basis(const RationalPoly& p, std::size_t degree)
    -> Result<BezierCurve> {
    if (p.degree() > static_cast<std::int64_t>(degree)) {
        return make_error<BezierCurve>(MathError::domain_error);
    }
    const std::size_t n = degree;
    return try_transform(std::views::iota(0UZ, n + 1), [&](std::size_t i) {
        // b_i = sum_{j=0}^{i} (C(i,j)/C(n,j)) c_j; C(n,j) != 0 for j <= n.
        return try_fold(std::views::iota(0UZ, i + 1), rat_zero(),
                        [&](const Rational& sum, std::size_t j) { return sum + binomial(i, j) / binomial(n, j) * p.coefficient(j); });
    }).transform([](std::vector<Rational> b) { return BezierCurve{std::move(b)}; });
}

auto bezier_subdivide(const BezierCurve& curve, const Rational& t) -> Result<BezierSplit> {
    const std::span<const Rational> cp = curve.control_points();
    const std::size_t n = cp.size() - 1;
    std::vector<Rational> work(cp.begin(), cp.end());
    std::vector<Rational> left(n + 1);
    std::vector<Rational> right(n + 1);  // from the apex back to the original endpoint
    left.front() = work.front();
    right.back() = work.back();
    return require_between(t, rat_zero(), rat_one())
        .and_then([&] {
            return try_for_each(std::views::iota(1UZ, n + 1), [&](std::size_t r) {
                return de_casteljau_step(work, r, t).transform([&] {
                    const std::size_t rest = n - r;
                    left[r] = work.front();
                    right[rest] = work[rest];
                });
            });
        })
        .and_then([&] { return zip_results(BezierCurve::make(std::move(left)), BezierCurve::make(std::move(right))); })
        .transform(unpacked([](BezierCurve l, BezierCurve r) { return BezierSplit{.left = std::move(l), .right = std::move(r)}; }));
}

// --- BezierCurve2 -----------------------------------------------------------

auto BezierCurve2::make(const std::vector<Point2>& control_points) -> Result<BezierCurve2> {
    // An empty list has no curve in either coordinate: domain_error.
    std::vector<Rational> xs;
    std::vector<Rational> ys;
    xs.reserve(control_points.size());
    ys.reserve(control_points.size());
    for (const Point2& p : control_points) {
        xs.push_back(p.x);
        ys.push_back(p.y);
    }
    return zip_results(BezierCurve::make(std::move(xs)), BezierCurve::make(std::move(ys)))
        .transform(unpacked([](BezierCurve cx, BezierCurve cy) { return BezierCurve2{std::move(cx), std::move(cy)}; }));
}

auto BezierCurve2::control_points() const -> std::vector<Point2> {
    const std::span<const Rational> xs = x_.control_points();
    const std::span<const Rational> ys = y_.control_points();
    std::vector<Point2> out(xs.size());
    for (std::size_t i = 0; i < xs.size(); ++i) {
        out[i] = Point2{.x = xs[i], .y = ys[i]};
    }
    return out;
}

auto BezierCurve2::evaluate(const Rational& t) const -> Result<Point2> {
    return zip_results(x_.evaluate(t), y_.evaluate(t)).transform(unpacked([](const Rational& px, const Rational& py) {
        return Point2{.x = px, .y = py};
    }));
}

auto BezierCurve2::elevate() const -> Result<BezierCurve2> {
    return zip_results(x_.elevate(), y_.elevate())
        .transform(unpacked([](BezierCurve ex, BezierCurve ey) { return BezierCurve2{std::move(ex), std::move(ey)}; }));
}

// --- B-spline Cox-de Boor ---------------------------------------------------

namespace {

// N_{i,p}(u) by the Cox-de Boor recursion (The NURBS Book, Algorithm A2.4 "OneBasisFun"),
// exact over Q. U is the full knot vector (indices 0..m), p the degree, i the basis index
// (0..m-p-1). Divisions with a zero denominator correspond to zero basis contributions and
// are skipped (the 0/0 := 0 convention), so no division_by_zero can escape.
// The Cox-de Boor table for N_{i,p}(u) at a u inside the support [U_i, U_{i+p+1}).
[[nodiscard]] auto cox_de_boor(std::span<const Rational> U, std::size_t p, std::size_t i, const Rational& u) -> Result<Rational> {
    const auto knots = U.subspan(i, p + 2);
    // Zeroth-degree functions over the p+1 relevant spans.
    const auto indicator = [&](std::size_t j) {
        return zip_results(rat_cmp(u, knots[j]), rat_cmp(u, knots[j + 1])).transform(unpacked([](int from_left, int from_right) {
            return from_left >= 0 && from_right < 0 ? rat_one() : rat_zero();
        }));
    };
    return try_transform(std::views::iota(0UZ, p + 1), indicator).and_then([&](std::vector<Rational> N) {
        // N_{j,k} from N_{j,k-1} and N_{j+1,k-1}; `saved` is the part of the first, which was
        // computed along with the entry before. Returns the part for the next entry.
        const auto entry = [&](const Rational& saved, std::size_t j, std::size_t k) -> Result<Rational> {
            const std::size_t next = j + 1;
            if (N[next].is_zero()) {
                N[j] = saved;
                return rat_zero();
            }
            const Rational& u_left = knots[next];
            const Rational& u_right = knots[next + k];
            return (N[next] / u_right.subtract(u_left)).and_then([&](const Rational& temp) {  // the divisor is not 0 when N[j+1] != 0
                return (saved + u_right.subtract(u) * temp).transform(assign_to(N[j])).and_then([&] { return u.subtract(u_left) * temp; });
            });
        };
        // Triangular table up to degree p.
        return try_for_each(std::views::iota(1UZ, p + 1), [&](std::size_t k) {
            // N[0] != 0 => nonempty span, so the divisor is not 0.
            const auto first = N[0].is_zero() ? Result<Rational>{rat_zero()}
                                              : u.subtract(knots[0]) * N[0] / knots[k].subtract(knots[0]);
            return first
                .and_then([&](const Rational& start) {
                    return try_fold(std::views::iota(0UZ, p - k + 1), start, [&](const Rational& saved, std::size_t j) { return entry(saved, j, k); });
                })
                .transform([](const Rational&) {});
        }).transform([&] { return N[0]; });
    });
}

[[nodiscard]] auto one_basis(std::span<const Rational> U, std::size_t p, std::size_t i,
                             const Rational& u) -> Result<Rational> {
    const std::size_t m = U.size() - 1;
    const std::size_t last = m - p - 1;  // last basis / control-point index
    // Endpoint special cases. A CLAMPED end (U[0]==U[p] on the left, U[m]==U[m-p] on the
    // right) makes the curve interpolate that end control point, with N==1 exactly there.
    // This shortcut is ONLY valid for a clamped end: for an OPEN (non-clamped) knot vector
    // the true value at U[0]/U[m] follows from the local-support recursion below, so we must
    // not short-circuit. Unconditionally returning 1 was wrong for open vectors, e.g.
    // U={0,1,2,3,4}, p=1: N_{0,1}(0) is 0 (the (u-U0)/(U1-U0) factor vanishes), not 1.
    const bool left_clamped = (U[0] == U[p]);
    const bool right_clamped = (U[m] == U[m - p]);
    if ((i == 0 && left_clamped && u == U[0]) ||
        (i == last && right_clamped && u == U[m])) {
        return rat_one();
    }
    // Local support: N_{i,p}(u) = 0 outside [U_i, U_{i+p+1}).
    return zip_results(rat_cmp(u, U[i]), rat_cmp(u, U[i + p + 1])).and_then(unpacked([&](int from_start, int from_end) {
        return from_start < 0 || from_end >= 0 ? Result<Rational>{rat_zero()} : cox_de_boor(U, p, i, u);
    }));
}

}  // namespace

auto BSpline::make(std::vector<Rational> knots, std::vector<Rational> control_points,
                   std::size_t degree) -> Result<BSpline> {
    // U.size() == P.size() + p + 1; the first test keeps the sum from wrapping around.
    if (degree < 1 || control_points.empty() || degree >= knots.size() ||
        knots.size() != control_points.size() + degree + 1) {
        return make_error<BSpline>(MathError::domain_error);
    }
    return require_increasing(knots, true).transform([&] {
        BSpline out;
        out.knots_ = std::move(knots);
        out.control_ = std::move(control_points);
        out.degree_ = degree;
        return out;
    });
}

auto BSpline::basis_function(std::size_t i, const Rational& u) const -> Result<Rational> {
    if (i >= control_.size()) {
        return make_error<Rational>(MathError::domain_error);
    }
    return one_basis(knots_, degree_, i, u);
}

auto BSpline::evaluate(const Rational& u) const -> Result<Rational> {
    // Domain check: u in [U_p, U_{m-p}].
    return require_between(u, domain_min(), domain_max()).and_then([&] {
        return try_fold(std::views::iota(0UZ, control_.size()), rat_zero(), [&](const Rational& acc, std::size_t i) {
            return acc + one_basis(knots_, degree_, i, u) * control_[i];
        });
    });
}

// --- NURBS ------------------------------------------------------------------

auto NurbsCurve::make(std::vector<Rational> knots, std::vector<Rational> control_points,
                      std::vector<Rational> weights, std::size_t degree) -> Result<NurbsCurve> {
    // A zero weight is ill-posed.
    if (weights.size() != control_points.size() || std::ranges::any_of(weights, &Rational::is_zero)) {
        return make_error<NurbsCurve>(MathError::domain_error);
    }
    return BSpline::make(std::move(knots), std::move(control_points), degree).transform([&](BSpline s) {
        return NurbsCurve{std::move(s), std::move(weights)};
    });
}

auto NurbsCurve::evaluate(const Rational& u) const -> Result<Rational> {
    const std::span<const Rational> cp = spline_.control_points();
    const std::span<const Rational> kn = spline_.knots();
    struct Sums {
        Rational denom;  // of w_i N_i
        Rational numer;  // of w_i N_i P_i
    };
    const auto add = [&](const Sums& sums, std::size_t i) {
        return (weights_[i] * one_basis(kn, spline_.degree(), i, u)).and_then([&](const Rational& wn) {
            return zip_results(sums.denom.add(wn), sums.numer + wn.multiply(cp[i])).transform(unpacked([](const Rational& denom, const Rational& numer) {
                return Sums{denom, numer};
            }));
        });
    };
    // Domain check via the underlying B-spline domain.
    return require_between(u, spline_.domain_min(), spline_.domain_max())
        .and_then([&] { return try_fold(std::views::iota(0UZ, cp.size()), Sums{}, add); })
        .and_then([](const Sums& sums) {
            return sums.denom.is_zero() ? make_error<Rational>(MathError::domain_error) : sums.numer.divide(sums.denom);
        });
}

}  // namespace nimblecas
