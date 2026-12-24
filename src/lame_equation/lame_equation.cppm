// Lame's equation w'' + (h - nu(nu+1) k^2 sn^2(z, k)) w = 0 in 512 bits: continuation of a solution along a straight line in the
// complex plane. For the modules of the functions of DLMF 29.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.lame_equation;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

export namespace nimblecas {

struct LameEquation {
    WideReal h;
    WideReal kappa;  // nu (nu + 1) k^2
    WideReal k2;     // 0 < k^2 < 1
};
struct LameJet {
    WideBall value;
    WideBall derivative;
};

// K and K', with a relative error below 2^-480.
struct QuarterPeriods {
    WideReal real;
    WideReal imaginary;
};
[[nodiscard]] auto wide_quarter_periods(const WideReal& k2) -> QuarterPeriods;
// sn(z, k) + i cn(z, k) for real z, with an absolute error below 2^-470 max(1, |z|).
[[nodiscard]] auto wide_jacobi_phase(const WideReal& z, const WideReal& k2) -> WideComplex;

// The solution with the given value and derivative at `from`, at `to`. The singular points are 2 p K + (2 q + 1) i K'. A step is a third
// of the distance to the nearest one at most. domain_error for an undefined argument, for k^2 outside of (0, 1), and at a singular
// point; not_implemented when more than `most` steps are needed, as for a line that passes a singular point closely.
[[nodiscard]] auto lame_continued(const LameEquation& equation, const WideComplex& from, const LameJet& start, const WideComplex& to, int most) -> Result<LameJet>;

// Along the lines between the points, from the first one, each with at most `most` steps.
[[nodiscard]] auto lame_along(const LameEquation& equation, const LameJet& start, std::initializer_list<WideComplex> points, int most) -> Result<LameJet>;
// The middle (2 p + 1) K between the two columns of singular points beside the real x. A way that goes up there and then across meets
// no singular point closely unless its end is close to one.
[[nodiscard]] auto lame_middle(const QuarterPeriods& periods, const WideReal& x) -> WideReal;

}  // namespace nimblecas
