# nimblecas.conics

Exact conics in the plane. A conic is the set of points with `a x^2 + b x y + c y^2 + d x + e y + f = 0`, where the six coefficients are `RootSum`s.
The functions give the kind of a conic, its centre, axes and foci, and its lines, tangents, poles and intersections.
Points and lines are the types of `nimblecas.plane_geometry`. Comparisons are exact.
The functions are in `nimblecas::geometry`.

### Types

| Name | Purpose |
| :--- | :--- |
| `PlaneConic` | The conic with `a`, `b`, `c`, `d`, `e` and `f` as `RootSum`. |
| `ConicKind` | The kind of a conic. The values are listed below. |
| `ConicInvariants` | `trace`, `minor` and `determinant` as `RootSum`. They do not change when the plane is turned or moved. |
| `ConicAxes` | `major` and `minor` as `PlaneLine`, and `squared_semi_major` and `squared_semi_minor` as `RootSum`. |

### Making conics

| Name | Purpose |
| :--- | :--- |
| `conic_through` | The conic through five points. `Result<PlaneConic>`. |
| `conic_of_circle` | The conic of a `PlaneCircle`. |
| `conic_of_lines` | The conic of two lines: the product of their equations. |
| `conic_of_focus` | The points whose distances from a focus and from a line have a fixed ratio. The argument `squared_eccentricity` is the square of that ratio. `Result<PlaneConic>`. |

### What kind of conic

| Name | Purpose |
| :--- | :--- |
| `conic_value` | The left side of the equation at a point. |
| `conic_invariants` | The `ConicInvariants` of a conic. |
| `conic_kind` | The `ConicKind` of a conic. `Result<ConicKind>`. |
| `conic_lines` | The lines of a conic made of lines: two, or one. `Result<std::vector<PlaneLine>>`. |

### Centre, axes, foci

| Name | Purpose |
| :--- | :--- |
| `conic_centre` | The centre of a conic. `Result<PlanePoint>`. |
| `conic_axes` | The `ConicAxes` of an ellipse, a circle or a hyperbola. `Result<ConicAxes>`. |
| `squared_eccentricity` | 0 for a circle, 1 for a parabola, and the squared eccentricity of the other conics with foci. `Result<RootSum>`. |
| `conic_foci` | The foci of an ellipse, a hyperbola, a circle or a parabola. `Result<std::vector<PlanePoint>>`. |
| `parabola_vertex` | The vertex of a parabola. `Result<PlanePoint>`. |
| `ellipse_area_over_pi` | The area of an ellipse or a circle, divided by pi. `Result<RootSum>`. |

### Lines and points

| Name | Purpose |
| :--- | :--- |
| `line_meets_conic` | The points where a line meets the conic: up to two. `Result<std::vector<PlanePoint>>`. |
| `conic_polar` | The polar line of a point. `Result<PlaneLine>`. |
| `conic_pole` | The pole of a line. `Result<PlanePoint>`. |
| `conic_tangents` | The lines through a point that touch the conic: none to two. `Result<std::vector<PlaneLine>>`. |
| `conic_meets_conic` | The points where two conics meet: none to four. `Result<std::vector<PlanePoint>>`. |

### Kinds

The values of `ConicKind`:

- `ellipse`: an ellipse.
- `circle`: a circle.
- `hyperbola`: a hyperbola.
- `parabola`: a parabola.
- `crossing_lines`: two real lines that cross.
- `parallel_lines`: two real parallel lines.
- `double_line`: one line, counted twice.
- `point`: a single point, where two lines that are not real cross. For example, `x^2 + y^2 - 2 x + 1 = 0`.
- `no_real_point`: an ellipse with no real point. For example, `x^2 + 2 y^2 + 1 = 0`.
- `no_real_line`: two parallel lines that are not real. For example, `y^2 + 1 = 0`.

## Signatures

The declarations from `src/conics/conics.cppm`, in the namespace `nimblecas::geometry`. Comments are left out. The prose above covers them.

```cpp declaration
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
    point,
    no_real_point,
    no_real_line
};

[[nodiscard]] auto conic_through(const std::array<PlanePoint, 5>& points) -> Result<PlaneConic>;
[[nodiscard]] auto conic_of_circle(const PlaneCircle& k) -> PlaneConic;
[[nodiscard]] auto conic_of_lines(const PlaneLine& l, const PlaneLine& m) -> PlaneConic;
[[nodiscard]] auto conic_of_focus(const PlanePoint& focus, const PlaneLine& directrix, const RootSum& squared_eccentricity) -> Result<PlaneConic>;

[[nodiscard]] auto conic_value(const PlaneConic& k, const PlanePoint& p) -> RootSum;
struct ConicInvariants {
    RootSum trace;
    RootSum minor;
    RootSum determinant;
};
[[nodiscard]] auto conic_invariants(const PlaneConic& k) -> ConicInvariants;
[[nodiscard]] auto conic_kind(const PlaneConic& k) -> Result<ConicKind>;
[[nodiscard]] auto conic_lines(const PlaneConic& k) -> Result<std::vector<PlaneLine>>;

[[nodiscard]] auto conic_centre(const PlaneConic& k) -> Result<PlanePoint>;
struct ConicAxes {
    PlaneLine major;
    PlaneLine minor;
    RootSum squared_semi_major;
    RootSum squared_semi_minor;
};
[[nodiscard]] auto conic_axes(const PlaneConic& k) -> Result<ConicAxes>;
[[nodiscard]] auto squared_eccentricity(const PlaneConic& k) -> Result<RootSum>;
[[nodiscard]] auto conic_foci(const PlaneConic& k) -> Result<std::vector<PlanePoint>>;
[[nodiscard]] auto parabola_vertex(const PlaneConic& k) -> Result<PlanePoint>;
[[nodiscard]] auto ellipse_area_over_pi(const PlaneConic& k) -> Result<RootSum>;

[[nodiscard]] auto line_meets_conic(const PlaneLine& l, const PlaneConic& k) -> Result<std::vector<PlanePoint>>;
[[nodiscard]] auto conic_polar(const PlaneConic& k, const PlanePoint& p) -> Result<PlaneLine>;
[[nodiscard]] auto conic_pole(const PlaneConic& k, const PlaneLine& l) -> Result<PlanePoint>;
[[nodiscard]] auto conic_tangents(const PlaneConic& k, const PlanePoint& p) -> Result<std::vector<PlaneLine>>;
[[nodiscard]] auto conic_meets_conic(const PlaneConic& k, const PlaneConic& m) -> Result<std::vector<PlanePoint>>;
```

## Limits

- Coefficients are rationals or have roots. Comparisons are exact.
- A result that needs the root of a number with roots is `not_implemented` when that root is not a sum of roots. For example, `conic_foci` of `2 x^2 + 2 x y + y^2 = 1` is `not_implemented`.
- More than 6 independent roots at once is an `overflow`.
- A function that takes a `PlaneConic` and returns a `Result` gives `domain_error` for a conic whose `a`, `b` and `c` are all 0. For example, `conic_kind` of `x + y + 1 = 0` is `domain_error`.
- An empty list means that there is no such line or point. It is not an error. For example, `line_meets_conic` of a line that misses the conic gives an empty list.
- `line_meets_conic` gives its points least first. `conic_meets_conic` gives its points by x, then y. `conic_foci` gives its foci least first, by x, then y.
- `conic_meets_conic` needs a combination `k + t m` with a rational `t` that is made of lines, or an `m` that is made of lines. There are up to three such `t`, the roots of a cubic. If none is rational, or the cubic has a coefficient that is not rational, the result is `not_implemented`.
- `conic_tangents` gives the lines that touch the conic at a point. The asymptotes are not included.
- The directrix of a focus is its polar line.
- `squared_semi_minor` is above 0 also for a hyperbola. In `x^2 / A - y^2 / B = 1` it is `B`.
- `conic_invariants` gives the same `trace`, `minor` and `determinant` when the plane is turned or moved.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `conic_through`: the points do not determine exactly one conic. That is so for equal points, and for four points on a line. |
| `domain_error` | `conic_of_focus`: the focus is on the directrix, or the squared eccentricity is not positive. |
| `domain_error` | Each function that takes a `PlaneConic` and returns a `Result`: a conic with `a`, `b` and `c` all 0. |
| `domain_error` | `conic_lines`: a conic that is not made of lines. |
| `domain_error` | `conic_centre`: a parabola, or parallel lines. |
| `domain_error` | `conic_axes`: a conic that is not an ellipse, a circle or a hyperbola. |
| `domain_error` | `squared_eccentricity`: a conic without foci. |
| `domain_error` | `conic_foci`: a conic that is not an ellipse, a hyperbola, a circle or a parabola. |
| `domain_error` | `parabola_vertex`: a conic that is not a parabola. |
| `domain_error` | `ellipse_area_over_pi`: a conic that is not an ellipse or a circle. |
| `domain_error` | `line_meets_conic`: a line that is part of the conic. |
| `domain_error` | `conic_polar`: the centre, where the polar line is not a line. |
| `domain_error` | `conic_pole`: a conic made of lines or a point, or a line through the centre. |
| `domain_error` | `conic_tangents`: a conic whose `determinant` is 0. |
| `domain_error` | `conic_meets_conic`: the conics have infinitely many points in common. |
| `not_implemented` | `conic_meets_conic`: no rational combination of the two conics is made of lines, or the cubic for it has a coefficient that is not rational. |
| `not_implemented` | A result needs the root of a number with roots, and this root is not a sum of roots. |
| `overflow` | More than 6 independent roots at once. |

## Example

In the test file `circle` is the conic `x^2 + y^2 - 25 = 0`.
These lines from `conics_tests.cpp` check the two tangents from `(7, 1)`, which touch the circle at `(3, 4)` and `(4, -3)`. They also check that the polar line of `(7, 1)` is `7 x + y - 25 = 0`, and that its pole is `(7, 1)`.

```cpp
import nimblecas.plane_geometry;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.root_sums;

constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto conic(std::array<std::int64_t, 6> k) -> PlaneConic { return {.a = z(k[0]), .b = z(k[1]), .c = z(k[2]), .d = z(k[3]), .e = z(k[4]), .f = z(k[5])}; }

auto at(std::int64_t x, std::int64_t y) -> PlanePoint { return plane_point(q(x), q(y)); }
auto line(std::int64_t a, std::int64_t b, std::int64_t c) -> PlaneLine { return {.a = z(a), .b = z(b), .c = z(c)}; }

                  const auto tangents = conic_tangents(circle, at(7, 1)).value();
                  t.expect(tangents.size() == 2 && same_line(tangents[0], line(3, 4, -25)) == true && same_line(tangents[1], line(4, -3, -25)) == true && conic_tangents(circle, at(1, 1))->empty() && conic_tangents(circle, at(0, 0))->empty() && same_line(conic_tangents(circle, at(3, 4))->front(), line(3, 4, -25)) == true, "tangents");
                  t.expect(same_line(*conic_polar(circle, at(7, 1)), line(7, 1, -25)) == true && conic_pole(circle, line(7, 1, -25)) == at(7, 1) && refused(conic_polar(circle, at(0, 0))) && conic_pole(circle, line(1, 1, 0)) == kDomain && refused(conic_tangents(conic({1, 0, -1, 0, 0, 0}), at(1, 2))), "poles");
```

## See also

- [plane_geometry.md](plane_geometry.md)
- [algebraic_geometry.md](algebraic_geometry.md)
- [root_sums.md](root_sums.md)
- [Documentation hub](../Index.md)
