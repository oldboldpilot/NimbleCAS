# nimblecas.numerical_green

Green functions of linear ordinary differential equations and systems with variable coefficients, in double precision. The functions are in `nimblecas::green`.

## Convention

For a scalar equation L u = delta(x - s) where L = c_n D^n + ... + c_0 is the operator as given, L G(x, s) = delta(x - s). For a system y' = A(t) y + f, the convention is G' = A G + delta(t - s) I, so that G jumps by the unit matrix at t = s. The value at x = s is taken for x > s.

## Method

The interval is cut into panels on which 25 Chebyshev points resolve the solutions and where no solution grows by more than about 10000 (multiple shooting, Ascher, Mattheij and Russell, chapter 4). Problems with fast growing and decaying solutions are safe as long as the problem itself is. The relative error is about 1e-12 times the condition of the problem, for coefficients that are smooth between the breaks; that is an experience with the tests and no bound. The functions are not evaluated at the ends and the breaks.

### Differential Equations

| Name | Purpose |
| :--- | :--- |
| `NumericalProblem` | An equation of order n with point conditions and smoothness breaks. |
| `PointCondition` | A linear condition at a point: sum of weights[j][k] u^(k)(points[j]) = value. |
| `NumericalGreen` | The Green function and solution for a problem. |
| `NumericalSolution` | A solution u of L u = f with the given conditions. |
| `sturm_liouville_operator` | Converts a Sturm-Liouville problem to a numerical problem. |
| `mode_green` | Green function expanded in eigenfunctions. |

### Systems

| Name | Purpose |
| :--- | :--- |
| `SystemProblem` | A first-order system y' = A(t) y + f with initial, final, two-point, multipoint or periodic conditions. |
| `NumericalSystemGreen` | The Green matrix and solution for a system. |
| `NumericalCurve` | A solution on all of [from, to]. |

### Members

| Name | Purpose |
| :--- | :--- |
| `VectorOfTime` | The load f(t) of a system. |
| `NumericalSystemGreen::make`, `NumericalGreen::make` | Cuts the interval into panels and solves for the states between them. |
| `NumericalSystemGreen::value`, `NumericalGreen::value` | G(t, s) as a matrix; G(x, s) or its derivative in x of an order below n. |
| `NumericalSystemGreen::solve`, `NumericalGreen::solve` | The solution for a load and the values of the conditions. The panels are cut further where the load needs it; `breaks` are points where it is not smooth. |
| `NumericalSystemGreen::panels` | The number of panels. |
| `NumericalSystemGreen::condition`, `NumericalGreen::condition` | An estimate of how much a relative change of the data can grow. |
| `NumericalGreen::make_generalized` | For a problem whose homogeneous form has solutions v_i, orthonormal, with w_i for the adjoint problem: L G = delta(x - s) - sum w_i(x) conj(w_i(s)), and G is orthogonal to the v_i. |
| `NumericalGreen::null_count`, `NumericalGreen::null_function`, `NumericalGreen::adjoint_null_function` | How many of them there are, and their values. |
| `NumericalCurve::at`, `NumericalSolution::at` | The solution at a point; for an equation also its derivatives of an order below n. |
| `NumericalSolution::defect` | For a generalized Green function the norm of the part of f that has no solution and is left out, 0 otherwise. |
| `ModeSum` | The sum of `mode_green`, the magnitude of its last term, and how many terms were left out because their value is closer to lambda than `gap`. |

## Signatures

The declarations from `src/numerical_green/numerical_green.cppm`, in the namespace `nimblecas::green`.

```cpp declaration
using VectorOfTime = std::function<Result<ComplexVector>(double)>;

struct SystemProblem {
    MatrixOfTime a;
    std::size_t dimension = 1;
    double from = 0.0;
    double to = 1.0;
    std::vector<double> points;
    std::vector<ZMatrix> weights;
    std::vector<double> breaks;
};

class NumericalCurve {
public:
    [[nodiscard]] auto at(double t) const -> Result<ComplexVector>;
};

class NumericalSystemGreen {
public:
    [[nodiscard]] static auto make(SystemProblem problem) -> Result<NumericalSystemGreen>;
    [[nodiscard]] auto value(double t, double s) const -> Result<ZMatrix>;
    [[nodiscard]] auto solve(const VectorOfTime& f, const ComplexVector& c, std::vector<double> breaks = {}) const -> Result<NumericalCurve>;
    [[nodiscard]] auto panels() const -> std::size_t;
    [[nodiscard]] auto condition() const -> double;
};

struct PointCondition {
    std::vector<ComplexVector> weights;
    ComplexDouble value = {};
};

struct NumericalProblem {
    DifferentialOperator op;
    double from = 0.0;
    double to = 1.0;
    std::vector<double> points;
    std::vector<PointCondition> conditions;
    std::vector<double> breaks;
};

[[nodiscard]] auto sturm_liouville_operator(const SturmLiouville& problem, ComplexDouble lambda = {}) -> Result<NumericalProblem>;

class NumericalSolution {
public:
    [[nodiscard]] auto at(double x, std::size_t order = 0) const -> Result<ComplexDouble>;
    [[nodiscard]] auto defect() const -> double;
};

class NumericalGreen {
public:
    [[nodiscard]] static auto make(const NumericalProblem& problem) -> Result<NumericalGreen>;
    [[nodiscard]] static auto make_generalized(const NumericalProblem& problem) -> Result<NumericalGreen>;
    [[nodiscard]] auto value(double x, double s, std::size_t order = 0) const -> Result<ComplexDouble>;
    [[nodiscard]] auto solve(const Coefficient& f, std::vector<double> breaks = {}) const -> Result<NumericalSolution>;
    [[nodiscard]] auto null_count() const -> std::size_t;
    [[nodiscard]] auto null_function(std::size_t index, double x) const -> Result<ComplexDouble>;
    [[nodiscard]] auto adjoint_null_function(std::size_t index, double x) const -> Result<ComplexDouble>;
    [[nodiscard]] auto condition() const -> double;
};

struct ModeSum {
    ComplexDouble value;
    double last = 0.0;
    std::size_t omitted = 0;
};

[[nodiscard]] auto mode_green(std::span<const SturmLiouvilleMode> modes, ComplexDouble lambda, double x, double s, double gap = 1e-9) -> Result<ModeSum>;
```

## Members

### Systems

| Name | Purpose |
| :--- | :--- |
| `VectorOfTime` | A function of time returning a vector, for the inhomogeneity f. |
| `NumericalSystemGreen::make` | Construct the Green matrix for a system problem. |
| `NumericalSystemGreen::value` | The value G(t, s) of the Green matrix. |
| `NumericalSystemGreen::solve` | Solve y' = A y + f with the values of the conditions. |
| `NumericalSystemGreen::panels` | The number of multiple shooting panels. |
| `NumericalSystemGreen::condition` | An estimate of how much a relative change of the data can grow. |
| `NumericalCurve::at` | Evaluate the solution at a time t. |

### Differential Equations

| Name | Purpose |
| :--- | :--- |
| `NumericalGreen::make` | Construct the Green function for a problem. |
| `NumericalGreen::make_generalized` | Construct the generalized Green function when the homogeneous problem has solutions. |
| `NumericalGreen::value` | The value G(x, s) or its derivative in x. |
| `NumericalGreen::solve` | Solve L u = f with the values of the conditions. |
| `NumericalGreen::null_count` | The number of solutions of the homogeneous problem. |
| `NumericalGreen::null_function` | The null function at an index and point x. |
| `NumericalGreen::adjoint_null_function` | The adjoint null function at an index and point x. |
| `NumericalGreen::condition` | An estimate of how much a relative change of the data can grow. |
| `NumericalSolution::at` | Evaluate the solution or its derivative at a point x. |
| `NumericalSolution::defect` | The norm of the part of f that has no solution, for a generalized Green function. |

## Limits

- For conditions at the two ends of the interval the relative error of G(x, s), against the size of the state (u, u', .., scaled) at x, is about 1e-12 times the condition of the problem, however small the value is, down to 1e-300; for coefficients smooth between the breaks. This is an experience with the tests and no bound. The tests have values down to 1e-221 on both sides of the source.
- Conditions that couple points, periodic and multipoint ones, add a solution without a source: there the error is relative to the larger one of the two.
- Multiple shooting panels grow no solution by more than about 10000.
- Equations up to the order 8, systems of up to 24 functions.
- Functions are not evaluated at the ends and the breaks.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `NumericalGreen::make`, `NumericalGreen::make_generalized`, `NumericalSystemGreen::make`: sizes that do not agree, an order above 8 or a system of more than 24 functions, points that do not increase or lie outside [from, to], values that are not finite, or conditions that do not determine the solution to about 11 digits. |
| `not_converged` | `NumericalGreen::make`, `NumericalGreen::make_generalized`, `NumericalSystemGreen::make`: 512 numbers for the states at the ends of the panels do not suffice, as with a singular coefficient at an end. |
| `overflow` | `NumericalGreen::make`, `NumericalGreen::make_generalized`, `NumericalSystemGreen::make`: a result beyond double. |
| `domain_error` | `NumericalCurve::at`, `NumericalGreen::value`: point outside [from, to]. |
| `domain_error` | `NumericalGreen::null_function`, `NumericalGreen::adjoint_null_function`: index not below null_count(). |

## Example

The test named "two points" in `tests/numerical_green_tests.cpp` solves the equation -u'' = delta(x - s) on (0, 1) with u = 0 at the ends, and checks the value at several points.

```cpp
import nimblecas.collocation;
import nimblecas.dense_matrix;

auto near(const Result<Z>& got, Z want, double error = 1e-12) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(1e-3, std::abs(want)); }) == true; }

using Z = std::complex<double>;

auto two_ends(DifferentialOperator op, double a, double b, ComplexVector left, ComplexVector right) -> NumericalProblem {
    return {.op = std::move(op), .from = a, .to = b, .points = {a, b}, .conditions = {{.weights = {std::move(left), {}}}, {.weights = {{}, std::move(right)}}}, .breaks = {}};
}
auto at(const Result<NumericalGreen>& g, double x, double s, std::size_t order = 0) -> Result<Z> { return g.and_then([&](const NumericalGreen& k) { return k.value(x, s, order); }); }

auto dirichlet(DifferentialOperator op, double a, double b) -> NumericalProblem { return two_ends(std::move(op), a, b, {1.0}, {1.0}); }

auto number(Z z) -> Coefficient { return [z](double) { return z; }; }

const auto string = NumericalGreen::make(dirichlet({{}, {}, number(-1.0)}, 0, 1));
t.expect(near(at(string, 0.3, 0.8), 0.06) && near(at(string, 0.9, 0.8), 0.08) && near(at(string, 0.3, 0.8, 1), 0.2) && near(at(string, 0.9, 0.8, 1), -0.8) && near(at(string, 1, 0.5), 0.0), "x< (1 - x>)");
```

## See also

- [exact_green.md](exact_green.md)
- [singular_green.md](singular_green.md)
- [collocation.md](collocation.md)
- [pde_separation.md](pde_separation.md)
- [Documentation hub](../Index.md)
