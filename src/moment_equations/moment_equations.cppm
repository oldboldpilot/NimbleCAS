// The equations of the moments E[x_1^p_1 .. x_n^p_n] of a stochastic differential equation, exact
// where they close and with a stated closure where they do not.
// @author Olumuyiwa Oluwasanmi
//
// For a process with polynomial coefficients (after the rewriting for Ito) the generator maps a
// monomial to a polynomial, and d/dt E[x^p] = E[L x^p] is a linear combination of moments. The
// coefficients may contain parameters and the time. As in nimblecas.stochastic_calculus the results are formal:
// that the moments exist is not checked.

export module nimblecas.moment_equations;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.stochastic_calculus;

export namespace nimblecas {

// How the moments above the order that is kept are replaced. The closed equations are then an
// approximation, unless the process happens to have the property.
enum class MomentClosure : std::uint8_t {
    none,              // not at all: undefined_value if one is needed
    zero_moments,      // by 0
    zero_cumulants,    // by the value for which all cumulants above the order are 0; order 2 is
                       // the Gaussian closure, order 1 replaces E[f(x)] by f(E[x])
    lognormal,         // by the moments of the lognormal law with the same moments of order 1 and 2;
                       // for order 2 only
};

using MomentIndex = std::vector<std::size_t>;  // the powers p, one for each variable

struct MomentSystem {
    std::vector<MomentIndex> moments;  // by increasing order, 1 up to the order that was asked for
    std::vector<std::string> names;    // the symbol of each moment in the equations
    ExprRow derivatives;               // d/dt of each, in these symbols
    bool closed = false;               // no closure was used, so the equations are exact
};

// The name of the symbol for a moment: "m_2_0" for the powers 2 and 0.
[[nodiscard]] auto moment_name(const MomentIndex& powers) -> std::string;

// All moments of total order 1 to `order`. domain_error for an equation that check_sde refuses, one
// whose generator does not map polynomials to polynomials, an order outside 1 .. 12, or the lognormal
// closure with an order other than 2; not_implemented for more than 500 moments; undefined_value when
// higher moments are needed and the closure is none.
[[nodiscard]] auto moment_equations(const Sde& sde, std::size_t order, MomentClosure closure = MomentClosure::none)
    -> Result<MomentSystem>;

// m' = A m + b for a system that is linear in the moments, as it is without a closure. domain_error
// when it is not linear.
struct LinearMoments {
    std::vector<ExprRow> matrix;
    ExprRow constant;
};
[[nodiscard]] auto linear_moments(const MomentSystem& system) -> Result<LinearMoments>;

// The cumulant with these powers as a polynomial in the moments up to the same order, and the moment
// as a polynomial in the cumulants, whose symbols are named "k_2_0". domain_error for the powers 0 or
// a total order above 12; not_implemented when the product of the powers, each plus 1, is above 64, which also
// limits the closure zero_cumulants.
[[nodiscard]] auto cumulant_from_moments(const MomentIndex& powers) -> Result<Expr>;
[[nodiscard]] auto moment_from_cumulants(const MomentIndex& powers) -> Result<Expr>;

}  // namespace nimblecas
