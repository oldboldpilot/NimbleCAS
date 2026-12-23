// Double-double exponential, logarithm and reciprocal Gamma function, private to
// nimblecas.fractional.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fractional:gamma;

import std;
import nimblecas.core;
import nimblecas.doubledouble;

namespace nimblecas::dd {

// A value known through its sign (0 for zero) and the logarithm of its modulus.
struct Signed {
    int sign{};
    DoubleDouble log_abs{};
};

// e^a; 0 below the normal range and +inf above it.
auto exp(DoubleDouble a) -> DoubleDouble;
// ln a for finite a > 0.
auto log(DoubleDouble a) -> DoubleDouble;
// 1 / Gamma(z) for finite z >= -1000; zero exactly at the poles of Gamma.
auto reciprocal_gamma(DoubleDouble z) -> Signed;

}  // namespace nimblecas::dd
