// A zero of a continuous function of one variable between two points where its signs differ.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.scalar_root;

import std;
import nimblecas.core;

export namespace nimblecas {

// Chandrupatla's method (Adv. Eng. Software 28 (1997) 145): inverse quadratic interpolation where it is safe, bisection
// elsewhere. The result is an end of a bracket whose ends differ by at most 2 * 2^-52 times its size, or by
// `absolute`, and it is the end with the smaller |f|. An error of f ends the search and is returned.
// A zero at exactly 0 is approached down to the smallest numbers when `absolute` is 0, which can take a thousand evaluations;
// otherwise about a hundred are enough even where bisection has to do the work.
// domain_error when an end is not finite, lo >= hi, absolute < 0, f(lo) and f(hi) have the same sign and neither is zero, or
// f is NaN; an infinite value has a sign and is allowed. For a function that jumps the result is a place where it changes sign.
[[nodiscard]] auto bracketed_zero(const std::function<Result<double>(double)>& f, double lo, double hi, double absolute = 0.0) -> Result<double>;

}  // namespace nimblecas
