// Analytic continuation of the solutions of P(z) w'' + Q(z) w' + R(z) w = 0 with polynomial coefficients, by
// Taylor series in 512 bits. For the functions that DLMF defines by such an equation (28 to 31).
// @author Olumuyiwa Oluwasanmi

export module nimblecas.wide_linear_ode;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

export namespace nimblecas {

// Coefficients from the constant term up. The zeros of P are the singular points; the caller knows them.
struct WideLinearOde {
    std::vector<WideComplex> p;
    std::vector<WideComplex> q;
    std::vector<WideComplex> r;
    std::vector<WideComplex> singular;
};

struct BallJet {
    WideBall value;
    WideBall derivative;
};

// The solution with the given value and derivative at `from`, continued along the straight line to `to`. No step
// is longer than `longest`, which should be of the order of the distance in which a solution changes by a factor
// of e^30. The errors include the growth of the error of the start by the transfer matrices.
//
// domain_error when an argument is undefined, when P is empty or longest is not positive, and when a singular
// point lies on the line, to 480 bits. not_implemented when more than 250 steps are needed, because a singular point is
// close to the line or because `to` is far away. A failure of the start is kept.
[[nodiscard]] auto ode_continued(const WideLinearOde& ode, const WideComplex& from, const BallJet& start, const WideComplex& to, double longest) -> Result<BallJet>;

}  // namespace nimblecas
