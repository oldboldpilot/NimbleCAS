// NimbleCAS differential geometry of parametrized curves and surfaces over Expr.
// @author Olumuyiwa Oluwasanmi
//
// The symbolic functions return expressions valid at regular points. A curve or surface that is
// proved regular nowhere is refused (domain_error); at a single point, use curve_at or
// surface_at, which refuse a point that cannot be certified regular. Predicates answer Proof
// (nimblecas.tensor_algebra).

export module nimblecas.diffgeom;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.tensor;
import nimblecas.tensor_algebra.zero;
import nimblecas.quadrature;

export namespace nimblecas {

// --- Curves -------------------------------------------------------------------

// Two components for a plane curve, three for a space curve (domain_error otherwise).
struct ParametricCurve {
    std::string parameter;
    std::vector<Expr> components;
};

[[nodiscard]] auto speed(const ParametricCurve& c) -> Result<Expr>;  // the arc length integrand
[[nodiscard]] auto unit_tangent(const ParametricCurve& c) -> Result<std::vector<Expr>>;
// >= 0. In the plane |x'y'' - y'x''| / speed^3.
[[nodiscard]] auto curvature(const ParametricCurve& c) -> Result<Expr>;
// Plane curves only: positive where the curve turns anticlockwise.
[[nodiscard]] auto signed_curvature(const ParametricCurve& c) -> Result<Expr>;
// The unit normal towards the centre of curvature. domain_error where the curvature is proved 0.
[[nodiscard]] auto principal_normal(const ParametricCurve& c) -> Result<std::vector<Expr>>;
// Space curves only; domain_error where the curvature is proved 0.
[[nodiscard]] auto binormal(const ParametricCurve& c) -> Result<std::vector<Expr>>;
[[nodiscard]] auto torsion(const ParametricCurve& c) -> Result<Expr>;
// Plane curves only: the locus of centres of curvature. domain_error for a straight line.
[[nodiscard]] auto evolute(const ParametricCurve& c) -> Result<std::vector<Expr>>;

struct OsculatingCircle {
    std::vector<Expr> centre;
    Expr radius;
};

[[nodiscard]] auto osculating_circle(const ParametricCurve& c) -> Result<OsculatingCircle>;

// The integral of the speed from a to b, with numeric values for the other symbols. Errors are
// those of integrate_adaptive; domain_error when the speed cannot be evaluated.
[[nodiscard]] auto arc_length(const ParametricCurve& c, double a, double b,
                              const Bindings& parameters = {}) -> Result<QuadratureResult>;

struct CurvePoint {
    std::vector<double> position;
    std::vector<double> tangent;  // unit
    double speed;
    double curvature;
    std::optional<double> torsion;  // space curves, where the curvature is certainly not 0
};

// The invariants at parameter value t. domain_error outside the domain or where the speed
// cannot be told from 0 within rounding.
[[nodiscard]] auto curve_at(const ParametricCurve& c, double t, const Bindings& parameters = {})
    -> Result<CurvePoint>;

// --- Surfaces -----------------------------------------------------------------

// r(u, v) in space: two distinct parameter names and three components (domain_error otherwise).
struct ParametricSurface {
    std::string u;
    std::string v;
    std::vector<Expr> components;
};

struct FirstForm {
    Expr e;
    Expr f;
    Expr g;
};

struct SecondForm {
    Expr l;
    Expr m;
    Expr n;
};

// The unit normal r_u x r_v / |r_u x r_v|; the signs of L, M, N and H follow it.
[[nodiscard]] auto unit_normal(const ParametricSurface& s) -> Result<std::vector<Expr>>;
[[nodiscard]] auto first_form(const ParametricSurface& s) -> Result<FirstForm>;
// The first form as a Metric in (u, v), for nimblecas.tensor.
[[nodiscard]] auto induced_metric(const ParametricSurface& s) -> Result<Metric>;
[[nodiscard]] auto second_form(const ParametricSurface& s) -> Result<SecondForm>;
[[nodiscard]] auto area_element(const ParametricSurface& s) -> Result<Expr>;  // sqrt(EG - F^2)
// The matrix of the shape operator in the basis r_u, r_v: I^-1 II.
[[nodiscard]] auto shape_operator(const ParametricSurface& s) -> Result<ExprMatrix>;
[[nodiscard]] auto gaussian_curvature(const ParametricSurface& s) -> Result<Expr>;
[[nodiscard]] auto mean_curvature(const ParametricSurface& s) -> Result<Expr>;
// H + sqrt(H^2 - K), H - sqrt(H^2 - K).
[[nodiscard]] auto principal_curvatures(const ParametricSurface& s) -> Result<std::vector<Expr>>;
// K from the second form against half the scalar curvature of the first form alone.
[[nodiscard]] auto theorema_egregium(const ParametricSurface& s) -> Result<Proof>;
// The two Codazzi-Mainardi equations as left side minus right side; both are 0.
[[nodiscard]] auto codazzi_residuals(const ParametricSurface& s) -> Result<std::vector<Expr>>;
[[nodiscard]] auto is_minimal(const ParametricSurface& s) -> Result<Proof>;  // H = 0

// A curve (u(t), v(t)) in the parameter domain; unknown functions such as u(t) are allowed.
struct SurfaceCurve {
    std::string parameter;
    Expr u;
    Expr v;
};

// u'' + Gamma^u_ij x'^i x'^j and the same for v; both are 0 on a geodesic with constant speed.
[[nodiscard]] auto geodesic_equations(const ParametricSurface& s, const SurfaceCurve& c)
    -> Result<std::vector<Expr>>;
// n . (g' x g'') / |g'|^3 for g(t) = r(u(t), v(t)). domain_error when g' is proved 0.
[[nodiscard]] auto geodesic_curvature(const ParametricSurface& s, const SurfaceCurve& c)
    -> Result<Expr>;

// (radius(u) cos v, radius(u) sin v, height(u)). domain_error when the names coincide or the
// profile depends on the angle.
[[nodiscard]] auto surface_of_revolution(const Expr& radius, const Expr& height,
                                         std::string profile_parameter, std::string angle_parameter)
    -> Result<ParametricSurface>;

struct SurfacePoint {
    std::vector<double> position;
    std::vector<double> normal;
    double e, f, g;  // first form
    double l, m, n;  // second form
    double gaussian;
    double mean;
    double k1, k2;  // principal curvatures, k1 >= k2
};

// domain_error outside the domain or where r_u x r_v cannot be told from 0 within rounding.
[[nodiscard]] auto surface_at(const ParametricSurface& s, double u, double v,
                              const Bindings& parameters = {}) -> Result<SurfacePoint>;

}  // namespace nimblecas
