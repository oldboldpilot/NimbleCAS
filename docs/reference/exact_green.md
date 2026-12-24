# nimblecas.exact_green

Green functions of linear ordinary differential equations, exactly. The functions are in
`nimblecas::green`. Solutions of L u = 0 are found for constant coefficients, Euler's equation, equations of the first order, and those of Airy and Bessel (any argument k x); for others they are given by the caller. What is returned was put into the equation, the jump and the conditions, and the zero test proved it, or the answer is not_implemented. Parameters are generic: a determinant that is not proved to be 0 is taken as different from 0, and it is returned.

## Convention

L G(x, s) = delta(x - s) with L = c_n D^n + ... + c_0 as it is given, the sign of c_n included. Derivatives of G up to the order n - 2 are continuous at x = s, and the one of order n - 1 jumps by +1 / c_n(s). For -u'', the slope jumps by -1. The solution of L u = f with homogeneous conditions is the integral of G(x, s) f(s) ds.

### Operators

| Name | Purpose |
| :--- | :--- |
| `LinearOperator` | A linear differential operator: coefficients from degree 0 to n, and the variable. |
| `apply_linear` | The result of applying the operator to an expression. |
| `adjoint_linear` | The adjoint operator L* such that v L u - u L* v is a derivative. |
| `is_formally_self_adjoint` | Whether L equals its adjoint. |
| `sturm_liouville_form` | For order 2: the form -(p u')' + q u = w f. |

### Solutions

| Name | Purpose |
| :--- | :--- |
| `FundamentalSet` | n independent solutions of L u = 0, with their Wronskian. |
| `homogeneous_solutions` | The fundamental set for constant coefficients, Euler's equation, first order, Airy, and Bessel. |
| `fundamental_set` | Verification that the given functions are n independent solutions. |

### Boundary conditions

| Name | Purpose |
| :--- | :--- |
| `BoundaryForm` | A linear combination of u and its derivatives at points. |
| `BoundaryProblem` | An operator, points where conditions are given, and the conditions. |
| `initial_problem` | u and its derivatives below n vanish at one point. |
| `periodic_problem` | u^(k)(b) = u^(k)(a) for all k < n. |
| `separated_problem` | For order 2: left[0] u + left[1] u' = 0 at a, and right at b. |

### Green functions

| Name | Purpose |
| :--- | :--- |
| `GreenPiece` | Expressions for x < s and x > s, and boundaries (empty for no boundary). |
| `OdeGreen` | A Green function: pieces, responses to conditions, determinant, and null functions if generalized. |
| `ode_green` | A Green function for a boundary problem. For one point, sources before it get the backward solution. |
| `generalized_green` | A Green function when the homogeneous problem has solutions: G has all conditions in x and is orthogonal to them. |
| `SplitGreen` | A Green function where an end is infinite or singular: G below in the span of solutions admitted at the left, above at the right. |
| `split_green` | A Green function for infinite or singular ends. |
| `causal_green` | 0 for x < s. |
| `anticausal_green` | 0 for x > s. |

### Verification

| Name | Purpose |
| :--- | :--- |
| `verify_ode_green` | The equation on both sides of x = s, the jump and the conditions, for all pieces. With null functions also orthogonality. |
| `verify_split_green` | Verification of a split Green function. |
| `is_symmetric_green` | Whether G(x, s) = G(s, x), as for a self-adjoint problem. |
| `ode_green_value` | The value with numbers for x, s and the parameters. |
| `verify_ode_solution` | Whether u solves the problem. |

### Solving

| Name | Purpose |
| :--- | :--- |
| `solve_with_green` | L u = f with the values of the conditions: the integral of G(x, s) f(s) ds and the responses. For f a sum of products of powers, exponentials, sines and cosines of linear functions, or of powers and logarithms, with solutions of the same kind. |

### Systems of first order

| Name | Purpose |
| :--- | :--- |
| `SystemGreen` | A Green function for a system: matrices a, first and last of conditions, length of the interval, pieces in x and s, responses, and determinant. |
| `system_green` | A Green function for y' = A y + f on [0, length] with first y(0) + last y(length) = c. G' = A G + delta(x - s) I: G jumps by the unit matrix. A has 1 to 4 rows whose characteristic polynomial has factors of degree 1 and 2 only. |
| `verify_system_green` | Verification of a system Green function. |

## Constants

kMostOrder = 6

## Signatures

The declarations from `src/exact_green/exact_green.cppm`, in the namespace `nimblecas::green`. The types are in the tables above.

```cpp declaration
inline constexpr std::size_t kMostOrder = 6;

struct LinearOperator {
    std::vector<Expr> coefficients;
    std::string variable = "x";
};
[[nodiscard]] auto apply_linear(const LinearOperator& op, const Expr& u) -> Result<Expr>;
[[nodiscard]] auto adjoint_linear(const LinearOperator& op) -> Result<LinearOperator>;
[[nodiscard]] auto is_formally_self_adjoint(const LinearOperator& op) -> Result<Proof>;
[[nodiscard]] auto sturm_liouville_form(const LinearOperator& op) -> Result<SturmLiouville>;

struct FundamentalSet {
    std::vector<Expr> functions;
    Expr wronskian = Expr::integer(1);
};
[[nodiscard]] auto homogeneous_solutions(const LinearOperator& op) -> Result<FundamentalSet>;
[[nodiscard]] auto fundamental_set(const LinearOperator& op, std::vector<Expr> functions) -> Result<FundamentalSet>;

struct BoundaryForm {
    std::vector<std::vector<Expr>> weights;
    Expr value = Expr::integer(0);
};
struct BoundaryProblem {
    LinearOperator op;
    std::vector<Expr> points;
    std::vector<BoundaryForm> conditions;
};
[[nodiscard]] auto initial_problem(LinearOperator op, Expr point) -> BoundaryProblem;
[[nodiscard]] auto periodic_problem(LinearOperator op, Expr a, Expr b) -> BoundaryProblem;
[[nodiscard]] auto separated_problem(LinearOperator op, Expr a, Expr b, std::array<Expr, 2> left, std::array<Expr, 2> right) -> BoundaryProblem;

struct GreenPiece {
    std::optional<Expr> from;
    std::optional<Expr> to;
    Expr below = Expr::integer(0);
    Expr above = Expr::integer(0);
};
struct OdeGreen {
    BoundaryProblem problem;
    std::string source = "s";
    std::vector<GreenPiece> pieces;
    std::vector<Expr> responses;
    Expr determinant = Expr::integer(1);
    std::vector<Expr> null_functions;
    std::vector<Expr> adjoint_null_functions;
};
[[nodiscard]] auto ode_green(const BoundaryProblem& problem, const std::optional<FundamentalSet>& solutions = std::nullopt, std::string source = "s") -> Result<OdeGreen>;
[[nodiscard]] auto generalized_green(const BoundaryProblem& problem, const std::optional<FundamentalSet>& solutions = std::nullopt, std::string source = "s") -> Result<OdeGreen>;

struct SplitGreen {
    LinearOperator op;
    std::string source = "s";
    Expr below = Expr::integer(0);
    Expr above = Expr::integer(0);
};
[[nodiscard]] auto split_green(const LinearOperator& op, const std::vector<Expr>& left, const std::vector<Expr>& right, std::string source = "s") -> Result<SplitGreen>;
[[nodiscard]] auto causal_green(const LinearOperator& op, std::string source = "s") -> Result<SplitGreen>;
[[nodiscard]] auto anticausal_green(const LinearOperator& op, std::string source = "s") -> Result<SplitGreen>;

[[nodiscard]] auto verify_ode_green(const OdeGreen& g) -> Result<Proof>;
[[nodiscard]] auto verify_split_green(const SplitGreen& g) -> Result<Proof>;
[[nodiscard]] auto is_symmetric_green(const OdeGreen& g) -> Result<Proof>;
[[nodiscard]] auto ode_green_value(const OdeGreen& g, const Bindings& at) -> Result<double>;
[[nodiscard]] auto solve_with_green(const OdeGreen& g, const Expr& f) -> Result<Expr>;
[[nodiscard]] auto verify_ode_solution(const BoundaryProblem& problem, const Expr& f, const Expr& u) -> Result<Proof>;

using ExprMatrix = std::vector<std::vector<Expr>>;
struct SystemGreen {
    Matrix a;
    Matrix first;
    Matrix last;
    Expr length = Expr::integer(1);
    ExprMatrix below;
    ExprMatrix above;
    ExprMatrix responses;
    Expr determinant = Expr::integer(1);
};
[[nodiscard]] auto system_green(const Matrix& a, const Matrix& first, const Matrix& last, const Expr& length) -> Result<SystemGreen>;
[[nodiscard]] auto verify_system_green(const SystemGreen& g) -> Result<Proof>;
```

## Limits

- Operators have an order of 1 to 6, conditions stand at 1 to 10 points, systems have 1 to 4 equations with factors of degree 1 and 2 only in the characteristic polynomial.
- Solutions of L u = 0 are found for constant coefficients, Euler's equation, equations of the first order, and those of Airy and Bessel for any argument k x. Others are given by the caller.
- Parameters are generic: a determinant that is not proved to be 0 is taken as different from 0. It is returned as `determinant`.
- That the points increase is not checked.
- `ode_green_value` works for functions that `eval_double` knows, which leaves out those of Airy and Bessel.
- `solve_with_green` takes f as a sum of products of powers, exponentials, sines and cosines of linear functions, or of powers and logarithms, with solutions of the same kind. Values of
  conditions are not possible with a generalized Green function.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Sizes that do not agree, an operator without a leading coefficient or of an order outside 1 to 6, names that are used twice, points that depend on the variable. `fundamental_set`: a function is proved to be no solution, or the determinant of Wronski is proved to be 0. `ode_green`, `system_green`: the determinant is proved to be 0. `generalized_green`: there is no solution with all conditions, or the conditions depend on each other. `split_green`: another number of solutions than the order. `is_symmetric_green`: more than one piece. `ode_green_value`: a source outside of all pieces. `solve_with_green`: f is proved not to be orthogonal to the adjoint null functions. |
| `not_implemented` | Solutions, integrals or proofs that are out of reach; values of conditions with a generalized Green function. |

The functions `verify_...` and `is_...` answer `yes`, `no` or `undecided` as a `Proof`: that something does not hold is no error.

## Example

The test below, from `two points` in `tests/exact_green_tests.cpp`, constructs the Green function of u'' + k^2 u on [0, L] with u(0) = 0 and u(L) = 0, checks that it is symmetric, and evaluates it at x = 0.4, s = 1.5, k = 1.3, L = 2.0.

```cpp
import nimblecas.tensor_algebra.zero;
import nimblecas.symbolic;
import nimblecas.reader;

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("unread")); }

auto all(std::initializer_list<std::string_view> texts) -> std::vector<Expr> { return texts | std::views::transform(e) | std::ranges::to<std::vector<Expr>>(); }
auto dirichlet(LinearOperator l, std::string_view a, std::string_view b) -> BoundaryProblem { return separated_problem(std::move(l), e(a), e(b), {e("1"), e("0")}, {e("1"), e("0")}); }

auto op(std::initializer_list<std::string_view> c) -> LinearOperator { return {.coefficients = all(c)}; }
auto near(const Result<double>& got, double want) -> bool { return got.transform([&](double v) { return std::abs(v - want) < 1e-14; }) == true; }

t.with(ode_green(dirichlet(op({"k^2", "0", "1"}), "0", "L")), "waves", [&](const OdeGreen& g) {
    t.expect(is_symmetric_green(g) == Proof::yes && near(ode_green_value(g, {{"k", 1.3}, {"L", 2.0}, {"x", 0.4}, {"s", 1.5}}), -std::sin(1.3 * 0.4) * std::sin(1.3 * 0.5) / (1.3 * std::sin(2.6))), "-sin(k x) sin(k (L - s)) / (k sin(k L))");
});
```

## See also

- [numerical_green.md](numerical_green.md)
- [singular_green.md](singular_green.md)
- [operator_method.md](operator_method.md)
- [pde_separation.md](pde_separation.md)
- [Documentation hub](../Index.md)
