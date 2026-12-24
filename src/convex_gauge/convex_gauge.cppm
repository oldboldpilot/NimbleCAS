// The Minkowski gauge of a convex set, its support function and its polar set, exact.
// @author Olumuyiwa Oluwasanmi
//
// Every set K is closed, convex and contains 0. The gauge is min {t >= 0 : x in t K}, which is a norm when K is
// bounded, symmetric and has 0 in its interior; the support function is max {x . y : x in K}, which is the
// gauge of the polar set {y : x . y <= 1 for all x in K}.

export module nimblecas.convex_gauge;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;

export namespace nimblecas {

using RationalVector = std::vector<Rational>;

struct HalfSpaces {  // {x : rows[i] . x <= bounds[i]}, every bound >= 0; it may be unbounded
    std::vector<RationalVector> rows;
    RationalVector bounds;
};
struct PointHull {  // the convex hull of 0 and the points
    std::vector<RationalVector> points;
};
struct QuadricBody {  // {x : x^T form x <= 1}, form symmetric and positive definite: an ellipsoid
    Matrix form;
};
struct NormBall {  // {x : ||x||_p <= 1}
    std::size_t dimension;
    std::optional<Rational> exponent;  // p >= 1; nothing for the maximum norm
};
using ConvexBody = std::variant<HalfSpaces, PointHull, QuadricBody, NormBall>;

// Values are exact numbers; nothing stands for infinity: x is in no multiple of K, or x . y has no bound on K.
//
// All functions: domain_error for an empty or ragged list, a dimension of 0 or one that does not match, a bound
// below 0, an exponent below 1 and a form that is not symmetric positive definite; overflow when a number does not
// fit; not_implemented past the budget of nimblecas.lp.
[[nodiscard]] auto minkowski_gauge(const ConvexBody& body, const RationalVector& x) -> Result<std::optional<Expr>>;
[[nodiscard]] auto support_value(const ConvexBody& body, const RationalVector& y) -> Result<std::optional<Expr>>;

// The polar set. not_implemented for half spaces with a bound 0, whose polar set is unbounded and has no form here.
[[nodiscard]] auto polar_body(const ConvexBody& body) -> Result<ConvexBody>;

// The corners of a bounded polytope in ascending order. domain_error when it is unbounded; not_implemented when more
// than 20000 choices of rows have to be tried.
[[nodiscard]] auto polytope_corners(const HalfSpaces& body) -> Result<std::vector<RationalVector>>;
// The facets of the hull, each as normal . x <= 1. domain_error unless 0 is an interior point.
[[nodiscard]] auto hull_facets(const PointHull& body) -> Result<HalfSpaces>;

// Whether the gauge is a norm.
[[nodiscard]] auto is_norm_gauge(const ConvexBody& body) -> Result<bool>;

struct GaugeBounds {
    double lower;
    double upper;
};
// The gauge of a convex set that is given by a test for membership, by bisection: lower <= gauge <= upper with
// upper - lower <= 1e-12 upper as far as the test is right. lower = 0 and upper = 1e-12 when 1e12 x is in the set.
// domain_error when 0 is not in the set, or x is empty or not finite; not_converged when 1e-12 x is not in it.
[[nodiscard]] auto gauge_from_membership(const std::function<bool(std::span<const double>)>& contains, std::span<const double> x)
    -> Result<GaugeBounds>;

}  // namespace nimblecas
