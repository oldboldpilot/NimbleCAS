// NimbleCAS potential theory in the plane: single and double layers, the representation formula, and boundary integral equations on smooth curves.
// @author Olumuyiwa Oluwasanmi
//
// Convention: (-Delta + sigma) u = 0 inside or outside of a closed curve with the unit normal n outward from its inside, and F the kernel in all of the plane as in
// nimblecas.free_green, outgoing for exp(-i w t), sigma = -k^2.
//   single layer  S q(x) = integral of F(x - y) q(y) ds(y):        continuous, dS/dn jumps by -q from inside to outside
//   double layer  D q(x) = integral of dF(x - y)/dn(y) q(y) ds(y): jumps by +q from inside to outside
//   inside:  u = S(du/dn) - D(u);   outside, for fields that fall or go out:  u = D(u) - S(du/dn)
//
// Method: Nystroem's with the trapezoidal rule and the weights of Kussmaul and Martensen for the logarithm (Kress, Linear Integral Equations, 3rd ed.,
// chapter 12; Colton and Kress, Inverse Acoustic and Electromagnetic Scattering Theory, 3.6). The error falls faster than any power of the number of points for smooth
// curves and data, and `change` tells it from a second solution with half of them. Corners are not smooth: for polygons see nimblecas.planar_green.
//
// Errors: domain_error for a number of points for CurveSolution and curve_green that is no multiple of 4 from 16 to 512, or for the layers outside 8 to 20000, a curve that
// stands still or is clockwise, data that are not finite, points on the wrong side, and where the equation has no unique solution to 11 digits, as at an eigenvalue; not_converged for a point too close to the curve (nearer than about 1/3000 of
// its length); not_implemented for |sigma|^(1/2) times a distance above 100000.

export module nimblecas.layer_potentials;

import std;
import nimblecas.core;
import nimblecas.product_green;

export namespace nimblecas::green {

using PlaneVector = std::array<double, 2>;
// A closed curve without double points, counterclockwise for t from 0 to 2 pi, with its derivatives, all of period 2 pi.
struct ClosedCurve {
    std::function<PlaneVector(double)> point;
    std::function<PlaneVector(double)> velocity;
    std::function<PlaneVector(double)> acceleration;
};
[[nodiscard]] auto ellipse_curve(PlaneVector centre, double a, double b) -> Result<ClosedCurve>;
// r(t) = radius (1 + sum of amplitudes[k] cos((k + 1) t)) around the centre; the amplitudes have to add up to less than 1 in magnitude.
[[nodiscard]] auto star_curve(PlaneVector centre, double radius, std::span<const double> amplitudes) -> Result<ClosedCurve>;
[[nodiscard]] auto encloses(const ClosedCurve& curve, PlaneVector x) -> Result<bool>;

// Functions on the curve as functions of its parameter t.
using CurveFunction = std::function<std::complex<double>(double)>;
// At x not on the curve. `points` are the least number that is used; more are taken close to the curve.
[[nodiscard]] auto single_layer(const ClosedCurve& curve, std::complex<double> sigma, const CurveFunction& q, PlaneVector x, std::size_t points = 128) -> Result<std::complex<double>>;
[[nodiscard]] auto double_layer(const ClosedCurve& curve, std::complex<double> sigma, const CurveFunction& q, PlaneVector x, std::size_t points = 128) -> Result<std::complex<double>>;
// The field at x on either side from its values and its derivative along the normal on the curve; 0 is what it gives on the other side.
[[nodiscard]] auto from_cauchy_data(const ClosedCurve& curve, std::complex<double> sigma, bool outside, const CurveFunction& u, const CurveFunction& normal_derivative, PlaneVector x, std::size_t points = 128) -> Result<std::complex<double>>;

// Inside: u = g, or du/dn + film u = g. Outside with n still outward from the inside: u = g, or -du/dn + film u = g, so that the normal of the condition is outward
// from the domain in both cases.
struct CurveProblem {
    ClosedCurve curve;
    std::complex<double> sigma;
    bool outside = false;
    DomainEnd condition;
    CurveFunction data;
};
// Outside for sigma = 0 the solution stays bounded for the kind value; for slope and film it is -q log(r) / (2 pi) + O(1 / r) far away, with the total density q, and for slope
// that is the flux through the curve. Inside for sigma = 0 with du/dn = g the integral of g has to be 0: `defect` is that integral, and u has the mean 0 on the curve after
// g is made to have none.
// Outside with slope or film for waves the equation fails at the eigenvalues of the inside with u = 0 too (domain_error next to them).
class CurveSolution {
public:
    [[nodiscard]] static auto make(const CurveProblem& problem, std::size_t points = 128) -> Result<CurveSolution>;
    [[nodiscard]] auto at(PlaneVector x) const -> Result<std::complex<double>>;
    [[nodiscard]] auto defect() const -> std::complex<double> { return defect_; }
    // The greatest difference of the densities, relative to them, from that with half of the points.
    [[nodiscard]] auto change() const -> double { return change_; }

private:
    CurveSolution() = default;
    ClosedCurve curve_;
    std::complex<double> sigma_;
    bool outside_ = false;
    std::vector<std::complex<double>> density_;
    std::complex<double> single_;    // weights of the layers of the density, and of its integral
    std::complex<double> double_;
    std::complex<double> constant_;
    std::complex<double> shift_;     // added to all values
    std::complex<double> defect_;
    double change_ = 0.0;
};
// (-Delta + sigma) G = delta(x - s) with the condition of a CurveProblem for the data 0: the kernel in the plane plus the solution for its values there. Outside for sigma = 0
// it is the bounded one. not_implemented for sigma = 0 with the kind slope, where the flux of the source cannot leave, and outside with a film.
[[nodiscard]] auto curve_green(const ClosedCurve& curve, std::complex<double> sigma, bool outside, const DomainEnd& condition, PlaneVector x, PlaneVector s, std::size_t points = 128) -> Result<std::complex<double>>;

}  // namespace nimblecas::green
