// NimbleCAS: the zeta and gamma functions of Barnes of any order with any periods, and the multiple sine functions, for a complex argument with any
// number of digits and a proved bound of the error.
// @author Olumuyiwa Oluwasanmi
//
// For periods p_1, .., p_r > 0:
//   zeta_r(s, w | p) = the sum of (w + n_1 p_1 + .. + n_r p_r)^-s over all whole n_j >= 0, continued from Re s > r to all s but 1, .., r,
//   Gamma_r(w | p) = exp(the derivative of zeta_r in s at 0),
//   S_r(w | p) = Gamma_r(w | p)^-1 Gamma_r(p_1 + .. + p_r - w | p)^((-1)^r),
// as in Narukawa, The modular properties and the integral representations of the multiple elliptic gamma functions (arXiv:math/0306164), section 4. The
// constants of Barnes and of nimblecas.multiple_gamma differ from this by a factor: Gamma_1(w | 1) = gamma(w) / sqrt(2 pi), and S_1(w | 1) = 2 sin(pi w).
//
// The argument is moved to the right by zeta_r(s, w) - zeta_r(s, w + p_r) = zeta_(r-1)(s, w), where p_r is taken from the periods, and there
// the asymptotic series in 1 / w is used. Its remainder: with G(t) the product of p_j t / (1 - exp(-p_j t)), G less its first K Taylor terms is at most
// (K + 1) 12^r (t / R)^K for all t > 0, R = 5.5 / the largest period, by the maximum principle for t <= R and by x / (1 - exp(-x)) <= 1 + x beyond.
//
// The logarithm of Gamma_r is real for w > 0 and continuous but for the cut (-inf, 0]. A pole w = -(n_1 p_1 + ..) is domain_error where
// the numbers tell it exactly, and not_converged where a period is known only within a radius.

export module nimblecas.barnes_functions;

import std;
import nimblecas.core;
import nimblecas.big_ball;
import nimblecas.big_complex;

export namespace nimblecas::balls {

// Computed once, with the bits of `a`. A failure domain_error for no period or one that is not above 0; not_implemented for more than 8 periods, more than 6000
// bits, and more than 300000 terms: with N = 0.13 bits there are about N^(r - 1) / (r - 1)! of them, and N^r / r! for zeta_r.
[[nodiscard]] auto log_multiple_gamma(const ComplexArithmetic& a, const ComplexBall& w, const std::vector<Ball>& periods) -> ComplexBall;
// domain_error at the poles s = 1, .., r. For s = 0, -1, .. a polynomial in w.
[[nodiscard]] auto multiple_zeta(const ComplexArithmetic& a, const ComplexBall& s, const ComplexBall& w, const std::vector<Ball>& periods) -> ComplexBall;
// domain_error also where the other factor has a pole: at w = p_1 + .. + p_r + n_1 p_1 + ..
[[nodiscard]] auto multiple_sine(const ComplexArithmetic& a, const ComplexBall& w, const std::vector<Ball>& periods) -> ComplexBall;

}  // namespace nimblecas::balls

export namespace nimblecas {

// With `prec` bits, as to_precision of nimblecas.big_zeta gives them, and with its errors.
[[nodiscard]] auto big_log_multiple_gamma(const balls::ComplexBall& w, const std::vector<balls::Ball>& periods, std::int64_t prec) -> Result<balls::ComplexBounded>;
[[nodiscard]] auto big_multiple_gamma(const balls::ComplexBall& w, const std::vector<balls::Ball>& periods, std::int64_t prec) -> Result<balls::ComplexBounded>;
[[nodiscard]] auto big_multiple_zeta(const balls::ComplexBall& s, const balls::ComplexBall& w, const std::vector<balls::Ball>& periods, std::int64_t prec)
    -> Result<balls::ComplexBounded>;
[[nodiscard]] auto big_multiple_sine(const balls::ComplexBall& w, const std::vector<balls::Ball>& periods, std::int64_t prec) -> Result<balls::ComplexBounded>;

}  // namespace nimblecas
