# nimblecas.layer_potentials

Potential theory in the plane: single and double layers, the representation formula, and boundary integral equations on smooth curves. The functions are in `nimblecas::green`.

## Convention

(-Delta + sigma) u = 0 inside or outside of a closed curve with the unit normal n outward from its inside, and F the kernel in all of the plane as in `free_green`, outgoing for
exp(-i w t) with sigma = -k^2.

- Single layer: S q(x) = the integral of F(x - y) q(y) ds(y). It is continuous, and dS/dn jumps by -q from inside to outside.
- Double layer: D q(x) = the integral of dF(x - y)/dn(y) q(y) ds(y). It jumps by +q from inside to outside.
- Inside u = S(du/dn) - D(u); outside, for fields that fall or go out, u = D(u) - S(du/dn).

## Method

Nystroem's with the trapezoidal rule and the weights of Kussmaul and Martensen for the logarithm. The error falls faster than any power of the number of points for smooth curves and data, and `change` tells it from a second solution with half of them. Corners are not smooth; for polygons see nimblecas.planar_green.

### Curves

| Name | Purpose |
| :--- | :--- |
| `ClosedCurve` | A closed curve without double points, counterclockwise for t from 0 to 2 pi, with `point`, `velocity`, and `acceleration` as functions of period 2 pi. |
| `ellipse_curve` | A ClosedCurve as an ellipse with centre and half axes a and b. |
| `star_curve` | A ClosedCurve with r(t) = radius (1 + sum of amplitudes[k] cos((k + 1) t)) around the centre. The amplitudes have to add up to less than 1 in magnitude. |
| `encloses` | Whether a point is inside the curve. |

### Layers and representation

| Name | Purpose |
| :--- | :--- |
| `CurveFunction` | A function on the curve as a function of its parameter t. |
| `PlaneVector` | A point of the plane. |
| `single_layer` | S q(x) at x not on the curve. `points` is the least number used; more are taken close to the curve. |
| `double_layer` | D q(x) at x not on the curve. |
| `from_cauchy_data` | The field at x on either side from its values and its derivative along the normal on the curve; 0 is what it gives on the other side. |

### Solving boundary problems

| Name | Purpose |
| :--- | :--- |
| `CurveProblem` | The curve, sigma, the side, the condition and its data g: u = g or du/dn + film u = g inside, u = g or -du/dn + film u = g outside with n still outward from the inside. |
| `CurveSolution::make` | The solution of a CurveProblem by layer potentials. |
| `CurveSolution::at` | The value of the solution at x. |
| `CurveSolution::defect` | Inside for sigma = 0 with du/dn = g the integral of g, which has to be 0. The solution then belongs to g less its mean and has the mean 0 on the curve. 0 in all other cases. |
| `CurveSolution::change` | The greatest difference of the densities, relative to them, from that with half of the points. |

### Green's functions with boundary conditions

| Name | Purpose |
| :--- | :--- |
| `curve_green` | (-Delta + sigma) G = delta(x - s) with the condition of a CurveProblem for the data 0: the kernel in the plane plus the solution for its values there. Outside for sigma = 0 it is the bounded one. |

## Signatures

The declarations from `src/layer_potentials/layer_potentials.cppm`, in the namespace `nimblecas::green`. The types are in the tables above.

```cpp declaration
struct ClosedCurve {
    std::function<PlaneVector(double)> point;
    std::function<PlaneVector(double)> velocity;
    std::function<PlaneVector(double)> acceleration;
};
[[nodiscard]] auto ellipse_curve(PlaneVector centre, double a, double b) -> Result<ClosedCurve>;
[[nodiscard]] auto star_curve(PlaneVector centre, double radius, std::span<const double> amplitudes) -> Result<ClosedCurve>;
[[nodiscard]] auto encloses(const ClosedCurve& curve, PlaneVector x) -> Result<bool>;
[[nodiscard]] auto single_layer(const ClosedCurve& curve, std::complex<double> sigma, const CurveFunction& q, PlaneVector x, std::size_t points = 128) -> Result<std::complex<double>>;
[[nodiscard]] auto double_layer(const ClosedCurve& curve, std::complex<double> sigma, const CurveFunction& q, PlaneVector x, std::size_t points = 128) -> Result<std::complex<double>>;
[[nodiscard]] auto from_cauchy_data(const ClosedCurve& curve, std::complex<double> sigma, bool outside, const CurveFunction& u, const CurveFunction& normal_derivative, PlaneVector x, std::size_t points = 128) -> Result<std::complex<double>>;
struct CurveProblem {
    ClosedCurve curve;
    std::complex<double> sigma;
    bool outside = false;
    DomainEnd condition;
    CurveFunction data;
};
[[nodiscard]] static auto CurveSolution::make(const CurveProblem& problem, std::size_t points = 128) -> Result<CurveSolution>;
[[nodiscard]] auto CurveSolution::at(PlaneVector x) const -> Result<std::complex<double>>;
[[nodiscard]] auto CurveSolution::defect() const -> std::complex<double>;
[[nodiscard]] auto CurveSolution::change() const -> double;
[[nodiscard]] auto curve_green(const ClosedCurve& curve, std::complex<double> sigma, bool outside, const DomainEnd& condition, PlaneVector x, PlaneVector s, std::size_t points = 128) -> Result<std::complex<double>>;
```

## Limits

- The curves are smooth, closed, without double points and counterclockwise; corners are for `planar_green`.
- `CurveSolution` and `curve_green` take a multiple of 4 points from 16 to 512, the layers 8 to 20000.
- Points nearer to the curve than about 1/3000 of its length are not converged.
- Outside for sigma = 0 with slope or film the solution grows like the logarithm of the distance times the total density.
- Outside with slope or film for waves the equation fails also at the eigenvalues of the inside with u = 0.
- For sigma = 0 `curve_green` is not implemented for the kind slope, nor outside for a film.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Another number of points, a curve that stands still or is clockwise, data that are not finite, points on the wrong side, and equations without a unique solution to 11 digits, as at an eigenvalue. |
| `not_converged` | A point too close to the curve. |
| `not_implemented` | \|sigma\|^(1/2) times a distance above 100000, and the cases of `curve_green` named above. |
| `overflow` | A value beyond `double`. |

## Example

The lines below are from the `inside` test in `tests/layer_potentials_tests.cpp`. They show creating a star-shaped curve, defining a problem, and solving for the boundary values.

```cpp
using Z = std::complex<double>;

auto near(const Result<Z>& got, Z want, double error = 1e-12) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(1e-2, std::abs(want)); }) == true; }

auto circle(double r) -> ClosedCurve { return ellipse_curve({0.0, 0.0}, r, r).value_or(ClosedCurve{}); }

const ClosedCurve star = star_curve({0.2, 0.0}, 1, std::array{0.0, 0.1, 0.2}).value_or(circle(1));
const auto at = [&](double a) { const PlaneVector p = star.point(a); return Z{p.front(), p.back()}; };
const auto value = CurveSolution::make({.curve = star, .data = [&](double a) { return Z{std::pow(at(a), 3).real()}; }}, 256);
const Z x{0.3, 0.4};
const double want = std::pow(x, 3).real();
t.expect(near(value.and_then([](const CurveSolution& s) { return s.at({0.3, 0.4}); }), want, 1e-10) && value.transform([](const CurveSolution& s) { return s.change() < 1e-6 && s.defect() == 0.0; }) == true, "values");
```

## See also

- [free_green.md](free_green.md)
- [planar_green.md](planar_green.md)
- [round_green.md](round_green.md)
- [product_green.md](product_green.md)
- [finite_elements.md](finite_elements.md)
- [Documentation hub](../Index.md)
