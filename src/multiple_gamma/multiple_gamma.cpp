// The Barnes G function and its relatives: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.multiple_gamma;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;

namespace nimblecas {
namespace {

using C = std::complex<double>;
constexpr double kPi = std::numbers::pi;

auto finite(C z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto finite(double z) -> bool { return std::isfinite(z); }

auto is_non_positive_integer(C z) -> bool {
    return std::abs(z.imag()) < 1e-12 && z.real() <= 0.5 && std::abs(z.real() - std::round(z.real())) < 1e-12;
}

// log A, with A the constant of Glaisher and Kinkelin: the Euler-Maclaurin match of the sum of j log j, which gives -zeta'(-1), plus 1/12.
auto log_glaisher() -> double {
    static const double value = [] {
        constexpr int n = 40;
        double sum = 0.0;
        for (int j = 2; j <= n; ++j) {
            sum += static_cast<double>(j) * std::log(static_cast<double>(j));
        }
        const double x = n;
        const double logn = std::log(x);
        const double asymptotic = x * x / 2.0 * logn - x * x / 4.0 + x * logn / 2.0 + logn / 12.0 + 1.0 / 12.0 + 1.0 / (720.0 * x * x) - 1.0 / (5040.0 * std::pow(x, 4));
        return sum - asymptotic + 1.0 / 12.0;
    }();
    return value;
}

// log G(z + 1) for a large Re(z), the asymptotic of DLMF 5.17.5 with the first Bernoulli terms.
auto log_barnes_g_shifted(C z) -> C {
    // zeta'(-1) = 1/12 - log A.
    const double zeta_prime = 1.0 / 12.0 - log_glaisher();
    C sum = (z * z / 2.0 - 1.0 / 12.0) * std::log(z) - 3.0 * z * z / 4.0 + z / 2.0 * std::log(2.0 * kPi) + zeta_prime;
    // B_{2n+2} / (4 n (n+1)) z^{-2n}, n = 1 .. 5: -1/240, 1/1008, -1/1440, 5/4224, -691/65520.
    static constexpr std::array<double, 5> kTerms{-1.0 / 240.0, 1.0 / 1008.0, -1.0 / 1440.0, 5.0 / 4224.0, -691.0 / 65520.0};
    const C z2 = z * z;
    C power = z2;
    for (const double t : kTerms) {
        sum += t / power;
        power *= z2;
    }
    return sum;
}

}  // namespace

auto log_barnes_g(C z) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    if (is_non_positive_integer(z)) {
        return make_error<C>(MathError::domain_error);
    }
    // log G(w) = log G(w + 1) - log Gamma(w); push the argument up to a large real part.
    C sum{0.0, 0.0};
    C w = z;
    while (w.real() < 24.0) {
        const auto term = complex_log_gamma(w);
        if (!term) {
            return term;
        }
        sum -= *term;
        w += 1.0;
    }
    const C value = log_barnes_g_shifted(w - 1.0) + sum;
    return finite(value) ? Result<C>{value} : make_error<C>(MathError::overflow);
}

auto barnes_g(C z) -> Result<C> {
    return log_barnes_g(z).and_then([](C logarithm) {
        const C value = std::exp(logarithm);
        return finite(value) ? Result<C>{value} : make_error<C>(MathError::overflow);
    });
}

auto log_hyperfactorial(C z) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    return zip_results(complex_log_gamma(z), log_barnes_g(z)).transform([&](const auto& parts) {
        const auto& [log_gamma, log_g] = parts;
        return (z - 1.0) * log_gamma - log_g;
    });
}

auto hyperfactorial(C z) -> Result<C> {
    return log_hyperfactorial(z).and_then([](C logarithm) {
        const C value = std::exp(logarithm);
        return finite(value) ? Result<C>{value} : make_error<C>(MathError::overflow);
    });
}

auto double_sine(C z) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    if (std::abs(z.imag()) < 1e-12 && std::abs(z.real() - std::round(z.real())) < 1e-12) {
        return make_error<C>(MathError::domain_error);
    }
    return zip_results(log_barnes_g(2.0 - z), log_barnes_g(z)).and_then([&](const auto& parts) -> Result<C> {
        const auto& [top, bottom] = parts;
        const C value = std::exp((z - 1.0) * std::log(2.0 * kPi) + top - bottom);
        return finite(value) ? Result<C>{value} : make_error<C>(MathError::overflow);
    });
}

auto multiple_sine(std::int64_t r, C z) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    if (r == 1) {
        const C value = 2.0 * std::sin(kPi * z);
        return finite(value) ? Result<C>{value} : make_error<C>(MathError::overflow);
    }
    return r == 2 ? double_sine(z) : make_error<C>(MathError::not_implemented);
}

auto barnes_zeta(double s, double w, double a, double b) -> Result<double> {
    if (!finite(s) || !finite(w) || !finite(a) || !finite(b) || s <= 2.0 || w <= 0.0 || a <= 0.0 || b <= 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    // zeta_2 = sum over m >= 0 of g(m), g(m) = b^(-s) zeta(s, (w + a m) / b). Add terms directly, then Euler and Maclaurin for the tail.
    const auto g = [&](double m) { return hurwitz_zeta(s, (w + a * m) / b).transform([&](double z) { return std::pow(b, -s) * z; }); };
    constexpr int kDirect = 24;
    double total = 0.0;
    for (int m = 0; m < kDirect; ++m) {
        const auto term = g(m);
        if (!term) {
            return term;
        }
        total += *term;
    }
    // The tail from m = kDirect: integral + half the first term + the Bernoulli corrections of g, whose derivatives follow from
    // d/dm zeta(s, (w + a m) / b) = -s (a / b) zeta(s + 1, (w + a m) / b).
    const double m0 = kDirect;
    const double base = (w + a * m0) / b;
    // integral from m0: b^(-s) (b / a) zeta(s - 1, base) / (s - 1).
    return zip_results(hurwitz_zeta(s - 1.0, base), g(m0), hurwitz_zeta(s + 1.0, base), hurwitz_zeta(s + 3.0, base)).transform([&](const auto& parts) {
        const auto& [tail_integral, first, next, third_arg] = parts;
        const double ratio = a / b;
        const double integral = std::pow(b, -s) * (b / a) * tail_integral / (s - 1.0);
        const double derivative = std::pow(b, -s) * (-s) * ratio * next;                                              // g'(m0)
        const double third = std::pow(b, -s) * (-s) * (s + 1.0) * (s + 2.0) * ratio * ratio * ratio * third_arg;       // g'''(m0)
        return total + integral + 0.5 * first - derivative / 12.0 + third / 720.0;
    });
}

auto glaisher_kinkelin() -> double { return std::exp(log_glaisher()); }

}  // namespace nimblecas
