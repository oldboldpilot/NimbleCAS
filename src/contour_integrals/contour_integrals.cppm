// Integrals along paths in the complex plane, in double precision and by the residue theorem, and
// what follows from them: winding numbers, the argument principle, Rouche's theorem and real
// integrals in closed form.
// @author Olumuyiwa Oluwasanmi
//
// A Contour is a chain of straight and circular pieces. The functions that take an expression give
// exact results; see nimblecas.singularities for what they understand and for the errors that they
// pass on. The functions that take a C++ function sample it: their error estimates and counts are
// evidence, not proofs.

export module nimblecas.contour_integrals;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.quadrature;

export namespace nimblecas {

using PlaneFunction = std::function<std::complex<double>(std::complex<double>)>;

class Contour {
public:
    // A straight piece from `from` to `to`, or, with a radius above 0, the arc centre + radius exp(i t)
    // for t from `start` to `start + sweep`.
    struct Piece {
        std::complex<double> from;
        std::complex<double> to;
        std::complex<double> centre;
        double radius;
        double start;
        double sweep;
        [[nodiscard]] auto at(double s) const -> std::complex<double>;          // 0 <= s <= 1
        [[nodiscard]] auto derivative(double s) const -> std::complex<double>;  // by s
    };

    // domain_error for coordinates that are not finite, pieces of length 0, a radius below
    // 1e-300, an arc of more than 100 turns, or a chain with a gap.
    [[nodiscard]] static auto line(std::complex<double> from, std::complex<double> to) -> Result<Contour>;
    [[nodiscard]] static auto arc(std::complex<double> centre, double radius, double start, double sweep) -> Result<Contour>;
    // Counter-clockwise from centre + radius.
    [[nodiscard]] static auto circle(std::complex<double> centre, double radius) -> Result<Contour>;
    // Closed, through the vertices in their order; at least 3.
    [[nodiscard]] static auto polygon(std::span<const std::complex<double>> vertices) -> Result<Contour>;
    // From -radius to radius and back over the upper half plane.
    [[nodiscard]] static auto upper_semicircle(double radius) -> Result<Contour>;
    // Round the positive axis at the angle `gap`: out above it, round the circle of radius `outer`, back
    // below it, and clockwise round the circle of radius `inner`. 0 < inner < outer, 0 < gap < pi.
    [[nodiscard]] static auto keyhole(double inner, double outer, double gap) -> Result<Contour>;

    // This path, then `next`, which starts where this one ends (to 1e-9 of their size).
    [[nodiscard]] auto then(const Contour& next) const -> Result<Contour>;
    [[nodiscard]] auto reversed() const -> Contour;
    [[nodiscard]] auto pieces() const -> std::span<const Piece>;
    [[nodiscard]] auto is_closed() const -> bool;
    [[nodiscard]] auto length() const -> double;

private:
    explicit Contour(std::vector<Piece> pieces) : pieces_(std::move(pieces)) {}
    std::vector<Piece> pieces_;
};

// How often a closed contour turns round the point, counter-clockwise. Computed from the geometry of the
// pieces. domain_error when the contour is open or the point lies on it (to 1e-12 of its size).
[[nodiscard]] auto winding_about(const Contour& contour, std::complex<double> point) -> Result<int>;

struct ContourIntegral {
    std::complex<double> value;
    double error;  // estimated, absolute
};
// The integral of f(z) dz, piece by piece with integrate_adaptive, whose errors it passes on.
[[nodiscard]] auto integrate_along(const PlaneFunction& f, const Contour& contour, const QuadratureOptions& options = {})
    -> Result<ContourIntegral>;

// c_n for n = from, ..., to with f(z) = sum of c_n (z - centre)^n near the circle, on which f has to be
// analytic; c_(-1) is the residue at the only singular point inside. By the trapezoidal rule with up to 8192
// points, doubled until the change is below 1e-11 of the largest |f|; not_converged when that is not
// reached. errors holds the last change over radius^n. domain_error unless -512 <= from <= to <= 512.
struct NumericalLaurent {
    std::vector<std::complex<double>> coefficients;
    std::vector<double> errors;
};
[[nodiscard]] auto numerical_laurent(const PlaneFunction& f, std::complex<double> centre, double radius, int from, int to)
    -> Result<NumericalLaurent>;

// The zeros less the poles of f inside a closed contour, each counted with its multiplicity and the winding
// number of the contour round it: the turns of f(z) along the contour. Two samplings, refined until f
// turns by less than 0.7 between points, have to agree. not_converged beyond 400000 evaluations;
// domain_error for an open contour, or a value that is 0 or not finite on it.
[[nodiscard]] auto zeros_minus_poles(const PlaneFunction& f, const Contour& contour) -> Result<int>;

// Rouche's theorem for f and f + g on a closed contour: when |g| < |f| on it, both have the same number of
// zeros less poles inside.
struct RoucheTest {
    double margin;  // the least sampled (|f| - |g|) / |f|; the theorem applies when it is positive
    int of_f;
    int of_sum;  // equal to of_f when margin > 0
};
[[nodiscard]] auto rouche_test(const PlaneFunction& f, const PlaneFunction& g, const Contour& contour) -> Result<RoucheTest>;

// Exact: the number k of zeros of p in |z| < radius, when |a_k| radius^k is more than the sum of the other
// |a_j| radius^j; nothing when no term is. domain_error for p = 0 or a radius that is not positive.
[[nodiscard]] auto dominated_zero_count(const BigRationalPoly& p, const BigRational& radius) -> Result<std::optional<std::size_t>>;

// The integral of f dz round a closed contour: 2 pi i times the sum of the residues inside, with winding
// numbers. domain_error for an open contour or a singular point on it.
[[nodiscard]] auto residue_theorem(const Expr& f, std::string_view z, const Contour& contour) -> Result<Expr>;

// --- Real integrals in closed form ------------------------------------------------------
// f is a rational function of x with constant coefficients (domain_error otherwise). An integral that
// diverges is a domain_error; so is a pole on the way, except a simple one with principal_value.

enum class RealPoles : std::uint8_t { refuse, principal_value };

// From -inf to inf. f falls at least like 1/x^2.
[[nodiscard]] auto real_line_integral(const Expr& f, std::string_view x, RealPoles poles = RealPoles::refuse) -> Result<Expr>;
// The integral of f(x) exp(i frequency x) from -inf to inf, by Jordan's lemma: f falls at least like 1/x.
// The frequency is a nonzero real constant, or a symbol, which then stands for a positive number. The
// real and the imaginary part are the integrals with cos and sin, for a real f.
[[nodiscard]] auto fourier_integral(const Expr& f, std::string_view x, const Expr& frequency, RealPoles poles = RealPoles::refuse)
    -> Result<Expr>;
// From 0 to inf, by a keyhole contour with a logarithm.
[[nodiscard]] auto half_line_integral(const Expr& f, std::string_view x) -> Result<Expr>;
// The integral of f(x) ln(x) from 0 to inf.
[[nodiscard]] auto half_line_log_integral(const Expr& f, std::string_view x) -> Result<Expr>;
// The integral of x^(s - 1) f(x) from 0 to inf for a rational number s, by a keyhole contour.
[[nodiscard]] auto mellin_integral(const Expr& f, std::string_view x, const Expr& s) -> Result<Expr>;
// The integral from 0 to 2 pi of a rational function of sin(k x) and cos(k x) with whole k. (This f is
// not a rational function of x, unlike those above.)
[[nodiscard]] auto full_period_integral(const Expr& f, std::string_view x) -> Result<Expr>;

}  // namespace nimblecas
