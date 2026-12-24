// NimbleCAS Green functions of linear ordinary differential equations and systems with variable coefficients, in double precision.
// @author Olumuyiwa Oluwasanmi
//
// Convention: L G(x, s) = delta(x - s) with L = c_n D^n + ... + c_0 as it is given, as in nimblecas.exact_green; for a system
// y' = A(t) y + f it is G' = A G + delta(t - s) I, so that G jumps by the unit matrix. At x = s the value is that for x > s.
//
// Method: the interval is cut into panels on which 25 Chebyshev points resolve the solutions and where none grows by more than 100 in either direction. The
// solutions that obey the conditions on the left and those that obey the ones on the right are carried over the panels with orthonormal bases, each in the
// direction in which it is stable (Ascher, Mattheij and Russell, chapters 4 and 7), and G is a product of small matrices. So for conditions at the two
// ends of the interval the relative error of G(x, s), against the size of the state (u, u', .., scaled) at x, is about 1e-12 times the condition of the problem,
// however small the value is, down to 1e-300; for coefficients that are smooth between the `breaks`. That is an experience with the tests and no bound.
// Conditions that couple points, periodic and multipoint ones, add a solution without a source: there the error is relative to the larger one of the two. The
// functions are not evaluated at the ends and the breaks.
//
// Errors: domain_error for sizes that do not agree, an order above 8 or a system of more than 24 functions, points that do not increase or lie outside, values that
// are not finite, and for conditions that do not determine the solution to about 11 digits; not_converged when 4096 numbers for the states at the
// ends of the panels do not suffice (512 for a generalized Green function), as with a singular coefficient at an end; overflow for a result beyond double.

export module nimblecas.numerical_green;

import std;
import nimblecas.core;
import nimblecas.collocation;
import nimblecas.eigensolve;
import nimblecas.matrix_functions;
import nimblecas.pde_separation;

namespace nimblecas::green {
struct Mesh;
struct Curve;
}  // namespace nimblecas::green

export namespace nimblecas::green {

// ---- Systems ------------------------------------------------------------------------------------------------------------------

using VectorOfTime = std::function<Result<ComplexVector>(double)>;

// y' = A(t) y + f on [from, to] with the sum of weights[j] y(points[j]) = c: initial, final, two-point, multipoint and periodic conditions.
struct SystemProblem {
    MatrixOfTime a;
    std::size_t dimension = 1;
    double from = 0.0;
    double to = 1.0;
    std::vector<double> points;  // increasing
    std::vector<ZMatrix> weights;
    std::vector<double> breaks;  // where A is not smooth
};

// A solution on all of [from, to].
class NumericalCurve {
public:
    // domain_error outside.
    [[nodiscard]] auto at(double t) const -> Result<ComplexVector>;

private:
    friend class NumericalSystemGreen;
    explicit NumericalCurve(std::shared_ptr<const Curve> curve) : curve_{std::move(curve)} {}
    std::shared_ptr<const Curve> curve_;
};

class NumericalSystemGreen {
public:
    [[nodiscard]] static auto make(SystemProblem problem) -> Result<NumericalSystemGreen>;
    [[nodiscard]] auto value(double t, double s) const -> Result<ZMatrix>;
    // The solution for f and c. The panels are cut further where f needs it; `breaks` are points where f is not smooth.
    [[nodiscard]] auto solve(const VectorOfTime& f, const ComplexVector& c, std::vector<double> breaks = {}) const -> Result<NumericalCurve>;
    [[nodiscard]] auto panels() const -> std::size_t;
    // An estimate of how much a relative change of the data can grow.
    [[nodiscard]] auto condition() const -> double;

private:
    explicit NumericalSystemGreen(std::shared_ptr<const Mesh> mesh) : mesh_{std::move(mesh)} {}
    std::shared_ptr<const Mesh> mesh_;
};

// ---- Equations of order n --------------------------------------------------------------------------------------------------------------

// The sum over points j and orders k < n of weights[j][k] u^(k)(points[j]) = value.
struct PointCondition {
    std::vector<ComplexVector> weights;
    ComplexDouble value = {};
};
struct NumericalProblem {
    DifferentialOperator op;  // c_0, .., c_n; an empty function is 0. c_n must not vanish
    double from = 0.0;
    double to = 1.0;
    std::vector<double> points;
    std::vector<PointCondition> conditions;  // n
    std::vector<double> breaks;
};
// -(p u')' + q u - lambda w u with the conditions of a problem of Sturm and Liouville; the derivative of p is taken exactly.
[[nodiscard]] auto sturm_liouville_operator(const SturmLiouville& problem, ComplexDouble lambda = {}) -> Result<NumericalProblem>;

class NumericalSolution {
public:
    // The derivative of an order below n.
    [[nodiscard]] auto at(double x, std::size_t order = 0) const -> Result<ComplexDouble>;
    // For a generalized Green function: the norm of the part of f that has no solution, and is left out. 0 otherwise.
    [[nodiscard]] auto defect() const -> double { return defect_; }

private:
    friend class NumericalGreen;
    NumericalSolution(NumericalCurve curve, std::vector<double> rate_powers, double defect) : curve_{std::move(curve)}, rate_powers_{std::move(rate_powers)}, defect_{defect} {}
    NumericalCurve curve_;
    std::vector<double> rate_powers_;
    double defect_;
};

class NumericalGreen {
public:
    [[nodiscard]] static auto make(const NumericalProblem& problem) -> Result<NumericalGreen>;
    // For a problem whose homogeneous form has solutions v_i, orthonormal, with w_i for the adjoint problem:
    // L G = delta(x - s) - sum w_i(x) conj(w_i(s)), G is orthogonal to the v_i. domain_error when there is none.
    [[nodiscard]] static auto make_generalized(const NumericalProblem& problem) -> Result<NumericalGreen>;

    // The derivative in x of an order below n.
    [[nodiscard]] auto value(double x, double s, std::size_t order = 0) const -> Result<ComplexDouble>;
    // L u = f with the values of the conditions of the problem.
    [[nodiscard]] auto solve(const Coefficient& f, std::vector<double> breaks = {}) const -> Result<NumericalSolution>;

    [[nodiscard]] auto null_count() const -> std::size_t { return null_.size(); }
    // domain_error for an index that is not below null_count().
    [[nodiscard]] auto null_function(std::size_t index, double x) const -> Result<ComplexDouble>;
    [[nodiscard]] auto adjoint_null_function(std::size_t index, double x) const -> Result<ComplexDouble>;
    [[nodiscard]] auto condition() const -> double { return system_.condition(); }

private:
    NumericalGreen(NumericalSystemGreen system, const NumericalProblem& problem, double rate);
    NumericalSystemGreen system_;
    std::vector<double> rate_powers_;  // the function k of the system is the derivative k over the power k of a rate
    Coefficient leading_;
    std::size_t order_;
    double from_;
    double to_;
    ComplexVector values_;  // of the conditions of the system
    std::vector<std::function<Result<ComplexDouble>(double)>> null_;
    std::vector<std::function<Result<ComplexDouble>(double)>> adjoint_null_;
};

// ---- Expansion in eigenfunctions ----------------------------------------------------------------------------------------------------------

// G for -(p u')' + q u - lambda w u = delta(x - s): the sum over the modes of y(x) y(s) / (value - lambda), from sturm_liouville_modes.
// Terms with |value - lambda| <= gap are left out: with an eigenvalue for lambda this is the generalized Green function for the weight w.
// The error is that of the rest of the series, which falls like 1 / modes for x = s only.
struct ModeSum {
    ComplexDouble value;
    double last = 0.0;         // the magnitude of the last term
    std::size_t omitted = 0;
};
[[nodiscard]] auto mode_green(std::span<const SturmLiouvilleMode> modes, ComplexDouble lambda, double x, double s, double gap = 1e-9) -> Result<ModeSum>;

}  // namespace nimblecas::green
