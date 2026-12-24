// NimbleCAS exact delay differential equations via the method of steps.
// @author Olumuyiwa Oluwasanmi
//
// This module solves the scalar delay differential equation (DDE)
//
//     u'(t) = f(t, u(t), u(t - tau)),    u(t) = history(t) on [-tau, 0],
//
// EXACTLY over Q by the classical METHOD OF STEPS. The delay tau > 0 partitions the
// forward axis into intervals I_k = [k*tau, (k+1)*tau]. On I_k the delayed argument
// t - tau lands in the PREVIOUS interval I_{k-1} (or in the history for k = 0), where the
// solution is ALREADY KNOWN. The delayed term is therefore a known function of t and the
// DDE collapses, on each interval, to an ordinary initial value problem
//
//     u'(s) = f(u(s), u_delayed(s), s),   u(0) = <value carried over from the previous
//                                                 interval at its right endpoint>,
//
// written in the LOCAL variable s = t - k*tau in [0, tau]. Each such ODE is solved by the
// exact graded power-series (Picard) recursion of nimblecas.powerseries: the fixed point
// of u = u(0) + L^{-1}[ f(u, u_delayed, s) ] where L^{-1} = PowerSeries::integrate. Since
// each integration lifts the correctly-resolved degree by one, `order` sweeps of the
// Picard map pin down all `order` coefficients of the interval's series.
//
// RE-CENTERING (the crux). Represent the solution as one PowerSeries per interval,
// expanded in that interval's own local s. The delayed term on interval k, expressed in
// local s, is simply the PREVIOUS piece read at the SAME local coordinate s: for t in
// [k*tau, (k+1)*tau] we have t - tau in [(k-1)*tau, k*tau], whose local coordinate is
// (t - tau) - (k-1)*tau = t - k*tau = s. So no shifting of coefficients is needed —
// u_delayed_local IS pieces[k-1] verbatim. The history plays the role of "piece -1": the
// caller supplies it already expressed in that local coordinate (history_local(s) =
// history(s - tau), s in [0, tau]), so on interval 0 the delayed term is history_local and
// the initial value u(0) is history_local evaluated at s = tau (= history(0)). The same
// rule — initial value = previous piece at s = tau — then threads continuity through every
// interval uniformly.
//
// HONESTY. For polynomial/rational history and f this is EXACT over Q: a DDE with
// polynomial history is piecewise polynomial, and each piece is recovered exactly up to
// the truncation order (terms of degree >= order are discarded, an implicit O(s^order)
// tail per interval). Nothing is claimed beyond that truncation, and no floating point is
// used anywhere. Rule 32 railway: every powerseries/Rational Result error is propagated;
// bad arguments (tau <= 0, order 0, num_intervals 0) are MathError::domain_error.

export module nimblecas.dde;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.powerseries;

export namespace nimblecas {

// The right-hand side f of u'(t) = f(t, u(t), u(t - tau)), presented in the LOCAL frame of
// the current interval: it receives the current solution series u_local(s), the delayed
// solution series u_delayed_local(s) (the previous piece at the same local s), and the
// local independent variable s = PowerSeries::variable(order), and returns f(...) as the
// series u'(s). All three arguments share the working order and f must preserve it. E.g.
//   u' = -u(t-tau):   (u, ud, s) -> ud.scale(-1)
//   u' =  u(t-tau):   (u, ud, s) -> ud
//   u' =  s*u(t-tau): (u, ud, s) -> s.multiply(ud)
using DdeOperator = std::function<Result<PowerSeries>(
    const PowerSeries& u_local, const PowerSeries& u_delayed_local, const PowerSeries& s)>;

// The piecewise solution: pieces[k] is the solution on interval [k*tau, (k+1)*tau]
// expanded in the local variable s = t - k*tau (s in [0, tau]). tau is the (positive)
// delay shared by every interval.
struct DdeSolution {
    std::vector<PowerSeries> pieces;
    Rational tau;
};

// Exact truncated value of a power series at a rational point: sum_{i} c_i * s^i over the
// retained coefficients, by Horner over Q. Never fails on the series itself (only on a
// Rational overflow along the way).
[[nodiscard]] auto evaluate_series(const PowerSeries& series, const Rational& s)
    -> Result<Rational>;

// Solve u'(t) = f(t, u(t), u(t - tau)) on [0, num_intervals*tau] by the method of steps,
// returning one order-`order` PowerSeries per interval in local coordinates.
// `history_on_first_interval` is the history already expressed in interval 0's local frame
// (history_local(s) = history(s - tau) for s in [0, tau]); it is normalised to the working
// `order`. domain_error if tau <= 0, order == 0, or num_intervals == 0; not_implemented when
// num_intervals passes 100000 or num_intervals * order^3, the work of the sweeps, passes 2^24; any powerseries or Rational
// error raised while solving is propagated.
[[nodiscard]] auto solve_method_of_steps(const DdeOperator& f,
                                         const PowerSeries& history_on_first_interval, Rational tau,
                                         std::size_t num_intervals, std::size_t order)
    -> Result<DdeSolution>;

// Evaluate the piecewise solution at a rational time t in [0, num_intervals*tau]: locate
// the interval k = floor(t / tau) and return pieces[k] at the local s = t - k*tau (the
// right endpoint t = num_intervals*tau is served by the last piece at s = tau). t < 0 or
// t beyond the solved range is a domain_error, as is an empty solution.
[[nodiscard]] auto evaluate(const DdeSolution& sol, const Rational& t) -> Result<Rational>;

}  // namespace nimblecas
