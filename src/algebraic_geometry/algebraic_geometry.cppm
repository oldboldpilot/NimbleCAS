// NimbleCAS algebraic geometry: plane curves and elliptic curves, exact over Q and F_p.
// @author Olumuyiwa Oluwasanmi
//
// A plane curve is a polynomial in two named variables (three, homogeneous, for a projective
// curve). A polynomial that uses another variable, or two equal variable names, is domain_error.
// Points are exact: only points with rational coordinates are listed, and where others exist the
// count over the algebraic closure says so.

export module nimblecas.algebraic_geometry;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.groebner;

export namespace nimblecas {

struct PlanePoint {
    BigRational x;
    BigRational y;
    auto operator==(const PlanePoint&) const -> bool = default;
};

// (x : y : z), scaled so that the last nonzero coordinate is 1.
struct ProjectivePoint {
    BigRational x;
    BigRational y;
    BigRational z;
    auto operator==(const ProjectivePoint&) const -> bool = default;
};

// f made homogeneous of its total degree with the new variable z. z must not occur in f.
[[nodiscard]] auto homogenize(const MvPoly& f, const std::string& z) -> Result<MvPoly>;
// F at z = 1.
[[nodiscard]] auto dehomogenize(const MvPoly& f, const std::string& z) -> MvPoly;

// The singular points of a curve: the common zeros of F and its partial derivatives.
template <class Point>
struct SingularPoints {
    std::vector<MvPoly> ideal;  // <F, partial derivatives>, as given to the solver
    bool finite{true};          // false: a repeated component, infinitely many singular points
    std::size_t distinct{0};    // over the algebraic closure, when finite
    std::vector<Point> rational;  // every rational one, when finite
};

// The affine singular points of f(x, y) = 0. The zero polynomial is domain_error.
[[nodiscard]] auto singular_points(const MvPoly& f, const std::string& x, const std::string& y,
                                   Limits limits = {}) -> Result<SingularPoints<PlanePoint>>;

// The singular points of the projective curve F(x, y, z) = 0. F must be homogeneous and not zero.
[[nodiscard]] auto projective_singular_points(const MvPoly& f, const std::string& x,
                                              const std::string& y, const std::string& z,
                                              Limits limits = {})
    -> Result<SingularPoints<ProjectivePoint>>;

struct LocalCurveData {
    std::size_t multiplicity{0};  // 0: the point is not on the curve
    // The lowest nonzero homogeneous part of f at the point, written in x and y: its zeros are
    // the tangent lines there. The constant f(point) off the curve.
    MvPoly tangent_cone;
};

// Multiplicity and tangent cone of f = 0 at a rational point. The zero polynomial is domain_error.
[[nodiscard]] auto local_data(const MvPoly& f, const std::string& x, const std::string& y,
                              const PlanePoint& at) -> Result<LocalCurveData>;

// The tangent line at a smooth point of the curve; domain_error off the curve or at a singular
// point.
[[nodiscard]] auto tangent_line(const MvPoly& f, const std::string& x, const std::string& y,
                                const PlanePoint& at) -> Result<MvPoly>;

// The intersection multiplicity of f = 0 and g = 0 at a rational point (Fulton's algorithm), 0
// when the point is not on both. A common component through the point makes it infinite:
// undefined_value. A spent step budget is not_converged.
[[nodiscard]] auto intersection_multiplicity(const MvPoly& f, const MvPoly& g,
                                             const std::string& x, const std::string& y,
                                             const PlanePoint& at, Limits limits = {})
    -> Result<std::size_t>;

// Bezout's theorem: the number of intersections of the projective closures, counted with
// multiplicity over the algebraic closure, deg f * deg g. A zero polynomial or a common
// component is domain_error.
[[nodiscard]] auto bezout_number(const MvPoly& f, const MvPoly& g, const std::string& x,
                                 const std::string& y) -> Result<std::size_t>;

struct Intersection {
    ProjectivePoint point;
    std::size_t multiplicity{0};
};

struct Intersections {
    std::size_t bezout{0};
    // The rational intersection points of the projective closures, those at infinity included.
    // Their multiplicities add up to `bezout` exactly when every intersection is rational.
    std::vector<Intersection> rational;
};

// Errors as bezout_number.
[[nodiscard]] auto rational_intersections(const MvPoly& f, const MvPoly& g, const std::string& x,
                                          const std::string& y, Limits limits = {})
    -> Result<Intersections>;

// The genus (d - 1)(d - 2) / 2 of a curve of degree d >= 1 whose projective closure is smooth
// over the algebraic closure. Singular curves are not_implemented: their genus needs a
// resolution of the singularities. Constants are domain_error.
[[nodiscard]] auto genus_of_smooth_curve(const MvPoly& f, const std::string& x,
                                         const std::string& y, Limits limits = {})
    -> Result<std::size_t>;

// x = x_numerator(t) / denominator(t), y = y_numerator(t) / denominator(t).
struct ConicParametrization {
    MvPoly x_numerator;
    MvPoly y_numerator;
    MvPoly denominator;
};

// A rational parametrization of a non-degenerate conic by the lines of slope t through one of its
// rational points. The values of t cover every point but finitely many. A degree other than 2, a
// degenerate conic (a pair of lines) or a point off the curve is domain_error.
[[nodiscard]] auto parametrize_conic(const MvPoly& f, const std::string& x, const std::string& y,
                                     const PlanePoint& through, const std::string& t)
    -> Result<ConicParametrization>;

// --- Elliptic curves over Q ------------------------------------------------------------------

struct EllipticPoint {
    bool infinity{true};
    BigRational x;
    BigRational y;

    [[nodiscard]] static auto at(BigRational x, BigRational y) -> EllipticPoint {
        return {false, std::move(x), std::move(y)};
    }
    // Infinity is one point, whatever x and y hold.
    [[nodiscard]] auto operator==(const EllipticPoint& o) const -> bool {
        return infinity == o.infinity && (infinity || (x == o.x && y == o.y));
    }
};

// y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6, non-singular. The group operations take points
// of the curve and are domain_error otherwise.
class EllipticCurve {
public:
    // A zero discriminant is domain_error.
    [[nodiscard]] static auto make(BigRational a1, BigRational a2, BigRational a3, BigRational a4,
                                   BigRational a6) -> Result<EllipticCurve>;
    // y^2 = x^3 + a x + b.
    [[nodiscard]] static auto short_weierstrass(BigRational a, BigRational b)
        -> Result<EllipticCurve>;

    // a1, a2, a3, a4, a6.
    [[nodiscard]] auto coefficients() const -> std::vector<BigRational>;
    [[nodiscard]] auto discriminant() const -> BigRational;
    [[nodiscard]] auto j_invariant() const -> Result<BigRational>;
    [[nodiscard]] auto contains(const EllipticPoint& p) const -> bool;
    [[nodiscard]] auto negate(const EllipticPoint& p) const -> Result<EllipticPoint>;
    [[nodiscard]] auto add(const EllipticPoint& p, const EllipticPoint& q) const
        -> Result<EllipticPoint>;
    // n p. The coordinates of a point of infinite order grow with n squared: for such a point
    // |n| > 128 is overflow.
    [[nodiscard]] auto multiply(const EllipticPoint& p, std::int64_t n) const
        -> Result<EllipticPoint>;
    // The order of a torsion point, or no value for infinite order. By Mazur's theorem an order
    // over Q is at most 12.
    [[nodiscard]] auto torsion_order(const EllipticPoint& p) const
        -> Result<std::optional<int>>;

    // The isomorphic curve y^2 = x^3 - (c4 / 48) x - c6 / 864, with the same discriminant, and
    // the change of coordinates x' = x + b2 / 12, y' = y + (a1 x + a3) / 2 and its inverse.
    [[nodiscard]] auto to_short_form() const -> Result<EllipticCurve>;
    [[nodiscard]] auto to_short_point(const EllipticPoint& p) const -> Result<EllipticPoint>;
    [[nodiscard]] auto from_short_point(const EllipticPoint& p) const -> Result<EllipticPoint>;

private:
    EllipticCurve(BigRational a1, BigRational a2, BigRational a3, BigRational a4, BigRational a6)
        : a1_(std::move(a1)), a2_(std::move(a2)), a3_(std::move(a3)), a4_(std::move(a4)),
          a6_(std::move(a6)) {}
    [[nodiscard]] auto sum(const EllipticPoint& p, const EllipticPoint& q) const
        -> Result<EllipticPoint>;

    BigRational a1_;
    BigRational a2_;
    BigRational a3_;
    BigRational a4_;
    BigRational a6_;
};

// --- Elliptic curves over F_p ----------------------------------------------------------------

struct FpPoint {
    bool infinity{true};
    std::uint64_t x{0};
    std::uint64_t y{0};

    [[nodiscard]] static auto at(std::uint64_t x, std::uint64_t y) -> FpPoint {
        return {false, x, y};
    }
    // Infinity is one point, whatever x and y hold.
    [[nodiscard]] auto operator==(const FpPoint& o) const -> bool {
        return infinity == o.infinity && (infinity || (x == o.x && y == o.y));
    }
};

// The general Weierstrass curve over F_p, p a prime up to 1000000, so p = 2 and 3 included.
class FiniteEllipticCurve {
public:
    static constexpr std::uint64_t max_prime = 1'000'000;
    static constexpr std::uint64_t max_listed_prime = 10'000;

    // The coefficients are reduced modulo p. p composite or below 2, or a curve singular modulo
    // p, is domain_error; p above max_prime is not_implemented.
    [[nodiscard]] static auto make(std::int64_t p, std::int64_t a1, std::int64_t a2,
                                   std::int64_t a3, std::int64_t a4, std::int64_t a6)
        -> Result<FiniteEllipticCurve>;

    [[nodiscard]] auto prime() const noexcept -> std::uint64_t { return p_; }
    // Coordinates must be reduced: below p.
    [[nodiscard]] auto contains(const FpPoint& point) const -> bool;
    [[nodiscard]] auto negate(const FpPoint& point) const -> Result<FpPoint>;
    [[nodiscard]] auto add(const FpPoint& first, const FpPoint& second) const -> Result<FpPoint>;
    [[nodiscard]] auto multiply(const FpPoint& point, std::int64_t n) const -> Result<FpPoint>;
    // The number of points, the one at infinity included.
    [[nodiscard]] auto count() const -> std::uint64_t;
    // All the points, infinity first. p above max_listed_prime is not_implemented.
    [[nodiscard]] auto points() const -> Result<std::vector<FpPoint>>;

private:
    FiniteEllipticCurve() = default;
    [[nodiscard]] auto sum(const FpPoint& first, const FpPoint& second) const -> FpPoint;
    [[nodiscard]] auto left(std::uint64_t x, std::uint64_t y) const -> std::uint64_t;
    [[nodiscard]] auto right(std::uint64_t x) const -> std::uint64_t;

    std::uint64_t p_{2};
    std::uint64_t a1_{0};
    std::uint64_t a2_{0};
    std::uint64_t a3_{0};
    std::uint64_t a4_{0};
    std::uint64_t a6_{0};
};

}  // namespace nimblecas
