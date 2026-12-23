// NimbleCAS elementary functions that give the same bits on every platform.
// @author Olumuyiwa Oluwasanmi

module nimblecas.portable_math;

import std;
import nimblecas.core;
import nimblecas.rng;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas {
namespace {

// ln 2 as a head whose product with any exponent is exact, and a tail.
constexpr double kLn2Head = 0x1.62e42feep-1;
constexpr double kLn2Tail = 0x1.a39ef35793c76p-33;
constexpr double kLn2 = 0x1.62e42fefa39efp-1;

// For x positive and finite.
auto log_of(double x) -> double {
    int exponent = std::ilogb(x);
    double m = std::scalbn(x, -exponent);  // exact, in [1, 2)
    if (m > 0x1.6a09e667f3bcdp0) {         // keep m in [sqrt(1/2), sqrt(2)]
        m *= 0.5;
        ++exponent;
    }
    // log m = f - s (f - r), with f = m - 1, s = f / (2 + f) and r = 2 (s^2/3 + s^4/5 + ...):
    // f is exact, so the only sizeable term carries no rounding error.
    const double f = m - 1.0;
    const double s = f / (2.0 + f);
    const double z = s * s;
    double r = 0.0;
    for (int k = 25; k >= 3; k -= 2) {
        r = (r + 1.0 / k) * z;
    }
    r *= 2.0;
    const double e = exponent;
    return e * kLn2Head + (f - (s * (f - r) - e * kLn2Tail));
}

// For x in [-746, 710].
auto exp_of(double x) -> double {
    const double k = std::floor(x / kLn2 + 0.5);
    const double r = (x - k * kLn2Head) - k * kLn2Tail;
    double tail = 0.0;  // r^2/2! + r^3/3! + ...
    for (int n = 15; n >= 2; --n) {
        tail = (tail + 1.0) * r / n;
    }
    return std::ldexp(1.0 + (r + r * tail), static_cast<int>(k));
}

}  // namespace

auto portable_log(double x) -> Result<double> {
    if (!(x > 0.0) || !std::isfinite(x)) {
        return make_error<double>(MathError::domain_error);
    }
    return log_of(x);
}

auto portable_exp(double x) -> Result<double> {
    if (!std::isfinite(x)) {
        return make_error<double>(MathError::domain_error);
    }
    if (x > 710.0) {
        return make_error<double>(MathError::overflow);
    }
    if (x < -746.0) {
        return 0.0;
    }
    const double value = exp_of(x);
    return std::isfinite(value) ? Result<double>{value} : make_error<double>(MathError::overflow);
}

auto portable_pow(double base, double exponent) -> Result<double> {
    if (!std::isfinite(base) || !std::isfinite(exponent) || base < 0.0 ||
        (base == 0.0 && exponent < 0.0)) {
        return make_error<double>(MathError::domain_error);
    }
    if (exponent == 0.0 || base == 1.0) {
        return 1.0;
    }
    if (base == 0.0) {
        return 0.0;
    }
    return portable_log(base).and_then([&](double l) {
        // The product may leave the range of double; any bound past exp's own range will do.
        return portable_exp(std::clamp(exponent * l, -1000.0, 1000.0));
    });
}

auto portable_normal(Rng& rng) -> double {
    while (true) {
        const double u = 2.0 * rng.next_unit() - 1.0;
        const double v = 2.0 * rng.next_unit() - 1.0;
        const double s = u * u + v * v;
        if (s > 0.0 && s < 1.0) {
            return u * std::sqrt(-2.0 * log_of(s) / s);  // sqrt is correctly rounded
        }
    }
}

auto portable_gamma(double shape, Rng& rng) -> Result<double> {
    if (!(shape >= 1.0 && shape <= 1e15)) {
        return make_error<double>(MathError::domain_error);
    }
    const double d = shape - 1.0 / 3.0;
    const double c = 1.0 / std::sqrt(9.0 * d);
    while (true) {
        const double x = portable_normal(rng);
        const double t = 1.0 + c * x;
        const double v = t * t * t;
        const double u = 1.0 - rng.next_unit();  // in (0, 1]
        if (t > 0.0 && log_of(u) < 0.5 * x * x + d * (1.0 - v + log_of(v))) {
            return d * v;
        }
    }
}

}  // namespace nimblecas
