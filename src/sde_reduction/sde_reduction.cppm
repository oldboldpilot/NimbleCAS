// Nonlinear stochastic differential equations in one dimension that a change of the variable makes
// linear, and their solutions.
// @author Olumuyiwa Oluwasanmi
//
// Conventions of nimblecas.stochastic_calculus; the results are for the equation in the sense of Ito that
// it stands for. The criteria are those of Kloeden and Platen, "Numerical Solution of Stochastic
// Differential Equations", section 4.3. Solutions hold until the process reaches a point where the
// transform or a coefficient is singular. In a transform, ln(u) stands for ln|u|.

export module nimblecas.sde_reduction;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.stochastic_calculus;

export namespace nimblecas {

// dY = (drift_slope Y + drift_level) dt + (noise_slope Y + noise_level) dW, of Ito. The four do not
// depend on the state; they may depend on the time.
struct LinearSde {
    Expr drift_slope;
    Expr drift_level;
    Expr noise_slope;
    Expr noise_level;
};

enum class Reducibility : std::uint8_t {
    reducible,    // proved
    irreducible,  // proved: the condition fails at a point
    undecided,
};

// dX = a(x) dt + b(x) dW, with coefficients free of time. With A = a / b - b' / 2 it is reducible to
// a linear equation with constant coefficients exactly when A' = 0 or ((b A')' / A')' = 0.
[[nodiscard]] auto autonomous_reducibility(const Sde& sde) -> Result<Reducibility>;
// dX = a(t, x) dt + b(t, x) dW. It is reducible to dY = alpha(t) dt + beta(t) dW exactly when
// b (b_t / b^2 - (a / b)_x + b_xx / 2) is free of x.
[[nodiscard]] auto additive_reducibility(const Sde& sde) -> Result<Reducibility>;

struct SdeReduction {
    Expr transform;    // Y = U(t, x)
    LinearSde linear;  // the equation of Y
};
// The two reductions. domain_error for a process that is not one-dimensional with one Brownian motion,
// without jumps and with noise, or (autonomous) one whose coefficients depend on the time; undefined_value when it
// is proved irreducible; not_implemented when that is undecided or an integral is not known here.
[[nodiscard]] auto reduce_autonomous(const Sde& sde) -> Result<SdeReduction>;
[[nodiscard]] auto reduce_to_additive(const Sde& sde) -> Result<SdeReduction>;

// The x with f(x) = value, for an f in which x occurs once, below sums, products, constant powers and
// elementary functions. The principal branch of each inverse is taken. not_implemented otherwise;
// domain_error when f is free of x.
[[nodiscard]] auto invert_expression(const Expr& f, std::string_view variable, const Expr& value) -> Result<Expr>;

// X(t) as a function of t and W(t) with X(0) = x0, by reduce_autonomous. not_implemented when the
// linear equation has no such solution (it is then an integral over the path of W), when the transform is
// not inverted, or when the branch found does not start in x0.
[[nodiscard]] auto closed_form_solution(const Sde& sde, const Expr& x0, std::string_view brownian = "W") -> Result<Expr>;

}  // namespace nimblecas
