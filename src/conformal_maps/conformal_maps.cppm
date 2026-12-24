// Moebius maps and the Riemann sphere in exact arithmetic over Q(i), and the maps of Joukowski and of
// Schwarz and Christoffel in double precision.
// @author Olumuyiwa Oluwasanmi
//
// The exact functions work with 64-bit fractions and return overflow when a number leaves them.

export module nimblecas.conformal_maps;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.complex;
import nimblecas.symbolic;

export namespace nimblecas {

// A point of the Riemann sphere: nothing stands for infinity.
using SpherePoint = std::optional<Complex>;

// The point (x, y, z) of the unit sphere from which the line through (0, 0, 1) meets the plane in the point.
struct SphereCoordinates {
    Rational x;
    Rational y;
    Rational z;
    [[nodiscard]] auto operator==(const SphereCoordinates&) const -> bool = default;
};
[[nodiscard]] auto to_sphere(const SpherePoint& point) -> Result<SphereCoordinates>;
// domain_error when x^2 + y^2 + z^2 is not 1.
[[nodiscard]] auto from_sphere(const SphereCoordinates& p) -> Result<SpherePoint>;
// The square of the straight distance of two points on the sphere, from 0 to 4.
[[nodiscard]] auto chordal_distance_squared(const SpherePoint& p, const SpherePoint& q) -> Result<Rational>;

// (z1 - z3)(z2 - z4) / ((z2 - z3)(z1 - z4)): the image of z1 under the map that takes z2, z3, z4 to 1, 0,
// infinity. domain_error when three of the points are equal.
[[nodiscard]] auto cross_ratio(const SpherePoint& z1, const SpherePoint& z2, const SpherePoint& z3, const SpherePoint& z4)
    -> Result<SpherePoint>;

// The points with a |z|^2 + 2 Re(conj(b) z) + c = 0: a circle, or a line when a = 0.
struct CircleOrLine {
    Rational a;
    Complex b;
    Rational c;
};

// identity; parabolic: one fixed point; elliptic: like a rotation; hyperbolic: like a stretching by a
// positive factor; loxodromic: every other map.
enum class MoebiusKind : std::uint8_t { identity, parabolic, elliptic, hyperbolic, loxodromic };
[[nodiscard]] auto to_string(MoebiusKind kind) -> std::string_view;

// z -> (a z + b) / (c z + d) with a d - b c not 0.
class MoebiusMap {
public:
    // domain_error when a d - b c = 0.
    [[nodiscard]] static auto make(const Complex& a, const Complex& b, const Complex& c, const Complex& d) -> Result<MoebiusMap>;
    // The only map that takes from[k] to to[k]. domain_error when two points of one triple are equal.
    [[nodiscard]] static auto through(const std::array<SpherePoint, 3>& from, const std::array<SpherePoint, 3>& to) -> Result<MoebiusMap>;

    [[nodiscard]] auto coefficients() const -> std::array<Complex, 4>;  // a, b, c, d
    [[nodiscard]] auto apply(const SpherePoint& z) const -> Result<SpherePoint>;
    [[nodiscard]] auto compose(const MoebiusMap& inner) const -> Result<MoebiusMap>;  // this after inner
    [[nodiscard]] auto inverse() const -> Result<MoebiusMap>;
    // Equal as maps: the coefficients are proportional.
    [[nodiscard]] auto same_map(const MoebiusMap& other) const -> Result<bool>;

    // From (a + d)^2 / (a d - b c), which decides.
    [[nodiscard]] auto kind() const -> Result<MoebiusKind>;
    // One or two fixed points as exact expressions with i for the unit, nothing for infinity; an empty list for
    // the identity, which fixes every point.
    [[nodiscard]] auto fixed_points() const -> Result<std::vector<std::optional<Expr>>>;
    // The derivative at the first fixed point, by the local coordinate 1/z at infinity. The other one has
    // the reciprocal. 1 for a parabolic map and for the identity.
    [[nodiscard]] auto multiplier() const -> Result<std::complex<double>>;
    // The image of a circle or line. domain_error when it has no point: |b|^2 <= a c.
    [[nodiscard]] auto image(const CircleOrLine& circle) const -> Result<CircleOrLine>;

private:
    MoebiusMap(const Complex& a, const Complex& b, const Complex& c, const Complex& d) : a_(a), b_(b), c_(c), d_(d) {}
    Complex a_;
    Complex b_;
    Complex c_;
    Complex d_;
};

// --- Joukowski's map: double precision ----------------------------------------------------

// z + c^2 / z. domain_error at 0 and for values that are not finite.
[[nodiscard]] auto joukowski(std::complex<double> z, double c = 1.0) -> Result<std::complex<double>>;
// The z with |z| >= |c| and joukowski(z, c) = w. On the segment from -2c to 2c both solutions have |z| = |c|,
// and the one with Im z >= 0 is returned.
[[nodiscard]] auto joukowski_inverse(std::complex<double> w, double c = 1.0) -> Result<std::complex<double>>;
// n points of the profile that is the image of the circle through c around `centre`, from its trailing edge
// 2 c on. domain_error for n < 3, c <= 0, or a circle that does not hold -c inside or on it.
[[nodiscard]] auto joukowski_profile(std::complex<double> centre, double c, std::size_t n) -> Result<std::vector<std::complex<double>>>;

// --- The map of Schwarz and Christoffel: double precision ------------------------------------

// The conformal map of the unit disc onto the inside of a polygon,
//   f(z) = centre + scale * the integral from 0 to z of the product of (1 - t / z_k)^(angle_k / pi - 1) dt,
// with the points z_k on the circle found by Newton's method.
class SchwarzChristoffel {
public:
    // The vertices of a simple polygon, counter-clockwise, 3 to 12 of them, no angle of 0 or 2 pi; the last
    // three are the images of 3 fixed points of the circle. domain_error for another polygon;
    // not_converged when the points are not found, as for long thin polygons, whose points crowd together.
    [[nodiscard]] static auto make(std::span<const std::complex<double>> vertices) -> Result<SchwarzChristoffel>;

    [[nodiscard]] auto prevertices() const -> std::span<const std::complex<double>>;
    // The largest distance of a vertex from its image: the error of the map is about that.
    [[nodiscard]] auto accuracy() const -> double;
    // |z| <= 1 (domain_error otherwise).
    [[nodiscard]] auto map(std::complex<double> z) const -> Result<std::complex<double>>;
    // The derivative, for |z| < 1.
    [[nodiscard]] auto derivative(std::complex<double> z) const -> Result<std::complex<double>>;
    // The z with |z| < 1 and map(z) = w to 1e-10 of the size of the polygon. not_converged when it is not
    // found, as for every w outside.
    [[nodiscard]] auto inverse(std::complex<double> w) const -> Result<std::complex<double>>;

private:
    SchwarzChristoffel() = default;
    struct Rule {
        std::vector<double> nodes;
        std::vector<double> weights;
    };
    [[nodiscard]] auto integral(std::complex<double> from, std::optional<std::size_t> corner, std::complex<double> to) const -> std::complex<double>;
    [[nodiscard]] auto product(std::complex<double> z, std::optional<std::size_t> without) const -> std::complex<double>;

    std::vector<std::complex<double>> vertices_;
    std::vector<std::complex<double>> prevertices_;
    std::vector<double> powers_;  // angle / pi - 1
    std::vector<Rule> rules_;     // of Gauss and Jacobi for each corner, and the one of Legendre
    std::complex<double> centre_;
    std::complex<double> scale_;
    double accuracy_ = 0.0;
};

}  // namespace nimblecas
