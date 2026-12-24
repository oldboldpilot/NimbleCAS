// The expansions of Mittag-Leffler: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mittag_leffler;

import std;
import nimblecas.core;

namespace nimblecas {
namespace {

using C = std::complex<double>;
constexpr double kPi = std::numbers::pi;
constexpr int kTerms = 4000;

auto finite(C z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }


// sum over n >= 1 of 2z sign(n) / (z^2 - n^2): the body of the cot and csc expansions. sign is +1 (cot) or alternates (csc, alternate = true).
// The tail from N is done by the midpoint integral of 2z / (z^2 - t^2).
auto paired_sum(C z, bool alternate) -> C {
    C sum{0.0, 0.0};
    const C z2 = z * z;
    for (int n = 1; n < kTerms; ++n) {
        const double sign = alternate && n % 2 == 1 ? -1.0 : 1.0;
        sum += sign * 2.0 * z / (z2 - static_cast<double>(n) * static_cast<double>(n));
    }
    if (alternate) {
        // The alternating tail is close to half of the first term left out (the average of the last two partial sums).
        const double sign = kTerms % 2 == 1 ? -1.0 : 1.0;
        sum += 0.5 * sign * 2.0 * z / (z2 - static_cast<double>(kTerms) * static_cast<double>(kTerms));
    } else {
        // The non-alternating tail: integral from N - 1/2 of 2z / (z^2 - t^2) = log((t - z)/(t + z)) evaluated there.
        const double edge = static_cast<double>(kTerms) - 0.5;
        sum += std::log((edge - z) / (edge + z));
    }
    return sum;
}

}  // namespace

auto cotangent_expansion(C z) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    if (std::abs(z.imag()) < 1e-12 && std::abs(z.real() - std::round(z.real())) < 1e-12) {
        return make_error<C>(MathError::domain_error);
    }
    return 1.0 / z + paired_sum(z, false);
}

auto cosecant_expansion(C z) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    if (std::abs(z.imag()) < 1e-12 && std::abs(z.real() - std::round(z.real())) < 1e-12) {
        return make_error<C>(MathError::domain_error);
    }
    return 1.0 / z + paired_sum(z, true);
}

auto tangent_expansion(C z) -> Result<C> {
    // pi tan(pi z) = -pi cot(pi (z - 1/2)): shift to the cotangent, whose poles are at the half-integers.
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    if (std::abs(z.imag()) < 1e-12 && std::abs(z.real() - std::round(z.real() - 0.5) - 0.5) < 1e-12) {
        return make_error<C>(MathError::domain_error);
    }
    return cotangent_expansion(z - 0.5).transform([](C v) { return -v; });
}

auto secant_expansion(C z) -> Result<C> {
    // pi / cos(pi z) = pi / sin(pi (z + 1/2)).
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    if (std::abs(z.imag()) < 1e-12 && std::abs(z.real() - std::round(z.real() - 0.5) - 0.5) < 1e-12) {
        return make_error<C>(MathError::domain_error);
    }
    return cosecant_expansion(z + 0.5);
}

auto digamma_expansion(C z) -> Result<C> {
    constexpr double kEuler = 0.57721566490153286060651209008240243104;
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    if (std::abs(z.imag()) < 1e-12 && z.real() <= 0.5 && std::abs(z.real() - std::round(z.real())) < 1e-12) {
        return make_error<C>(MathError::domain_error);
    }
    C sum{-kEuler, 0.0};
    for (int n = 0; n < kTerms; ++n) {
        sum += 1.0 / (static_cast<double>(n) + 1.0) - 1.0 / (static_cast<double>(n) + z);
    }
    // The tail from N: integral from N - 1/2 of (1/(t+1) - 1/(t+z)) = log((t+1)/(t+z)) at the lower edge, with the opposite sign.
    const double edge = static_cast<double>(kTerms) - 0.5;
    sum += std::log((edge + z) / (edge + 1.0));
    return sum;
}

auto partial_fraction(std::span<const SimplePole> poles, C z, std::size_t genus) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    C sum{0.0, 0.0};
    for (const SimplePole& pole : poles) {
        if (std::abs(z - pole.location) < 1e-12) {
            return make_error<C>(MathError::domain_error);
        }
        sum += pole.residue / (z - pole.location);
        if (genus > 0 && std::abs(pole.location) < 1e-12) {
            return make_error<C>(MathError::domain_error);
        }
        C power = 1.0 / pole.location;  // 1 / a^(j+1)
        C z_power{1.0, 0.0};             // z^j
        for (std::size_t j = 0; j < genus; ++j) {
            sum += pole.residue * z_power * power;
            z_power *= z;
            power /= pole.location;
        }
    }
    return finite(sum) ? Result<C>{sum} : make_error<C>(MathError::domain_error);
}

auto mittag_leffler(std::span<const Pole> poles, C z) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    C sum{0.0, 0.0};
    for (const Pole& pole : poles) {
        if (pole.coefficients.empty()) {
            return make_error<C>(MathError::domain_error);
        }
        if (std::abs(z - pole.location) < 1e-12) {
            return make_error<C>(MathError::domain_error);
        }
        const C inverse = 1.0 / (z - pole.location);
        C power = inverse;
        for (const C& coefficient : pole.coefficients) {
            sum += coefficient * power;
            power *= inverse;
        }
    }
    return finite(sum) ? Result<C>{sum} : make_error<C>(MathError::domain_error);
}

}  // namespace nimblecas
