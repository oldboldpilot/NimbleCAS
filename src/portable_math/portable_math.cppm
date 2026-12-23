// NimbleCAS elementary functions that give the same bits on every platform.
// @author Olumuyiwa Oluwasanmi
//
// std::log and std::exp differ in the last bit between C libraries, and one such bit sends a
// randomized search down another path. These versions use only operations that IEEE 754 defines
// exactly (+ - * /, square root, scaling, floor), with contraction to fused operations switched off, so a
// seed means the same run everywhere. They are meant for that purpose: std::log is faster.

export module nimblecas.portable_math;

import std;
import nimblecas.core;
import nimblecas.rng;

export namespace nimblecas {

// The natural logarithm, with a relative error below 1e-15. domain_error unless x is positive
// and finite.
[[nodiscard]] auto portable_log(double x) -> Result<double>;

// e^x, with a relative error below 1e-15 where the result is a normal number; 0 below the
// smallest subnormal. domain_error for NaN and infinities, overflow above the largest double.
[[nodiscard]] auto portable_exp(double x) -> Result<double>;

// base^exponent for base >= 0, as exp(exponent log base): the relative error grows with
// |exponent log base| and is below 1e-12 for every result in range. 0^0 is 1. domain_error for a
// negative base, a negative power of zero, and arguments that are not finite; overflow.
[[nodiscard]] auto portable_pow(double base, double exponent) -> Result<double>;

// A standard normal variate (Marsaglia's polar method). It takes as many draws as it needs.
[[nodiscard]] auto portable_normal(Rng& rng) -> double;

// A gamma variate of unit scale (Marsaglia and Tsang). domain_error unless 1 <= shape <= 1e15.
[[nodiscard]] auto portable_gamma(double shape, Rng& rng) -> Result<double>;

}  // namespace nimblecas
