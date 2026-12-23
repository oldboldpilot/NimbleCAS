// Fuzz tests for nimblecas.legendre_general (Code Policy Rule 76).
// The laws are recurrences, Wronskians and connection formulas of DLMF 14.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.legendre_general;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

[[maybe_unused]] constexpr Complex kI{0.0, 1.0};
[[maybe_unused]] constexpr double kPi = std::numbers::pi;
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }
// The terms add up to 0, relative to the largest; without a value of one of them there is nothing to compare.
auto cancels(std::initializer_list<Complex> terms, double tolerance, std::string_view what) -> fuzz::Verdict {
    const Complex sum = std::ranges::fold_left(terms, Complex{}, std::plus{});
    const double scale = std::ranges::fold_left(terms, 0.0, [](double m, Complex v) { return std::max(m, std::abs(v)); });
    if (!std::isfinite(std::abs(sum)) || scale > 1e290 || scale < 1e-280) {
        return fuzz::skip();
    }
    return std::abs(sum) <= tolerance * scale ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} for terms of {}", what, std::abs(sum), scale)};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
[[maybe_unused]] auto reciprocal_gamma(Complex z) -> Complex { return value(ball_reciprocal_gamma(WideComplex{z}).rounded()); }
// z^a with the values from above on the cut.
[[maybe_unused]] auto power(Complex z, Complex a) -> Complex { return value(ball_pow(WideComplex{z}, WideComplex{a}).rounded()); }

auto ferrers(Complex nu, Complex mu, double x) -> fuzz::Verdict {
    const double root = std::sqrt((1.0 - x) * (1.0 + x));
    const auto law = [&](auto f, std::string_view what) {
        const auto at = [&](double n, double m) { return value(f(nu + n, mu + m, x)); };
        // 14.10.1 and 14.10.3.
        return both(cancels({at(0.0, 2.0), 2.0 * (mu + 1.0) * x / root * at(0.0, 1.0), (nu - mu) * (nu + mu + 1.0) * at(0.0, 0.0)}, 1e-14, what),
                    cancels({(nu - mu + 2.0) * at(2.0, 0.0), -(2.0 * nu + 3.0) * x * at(1.0, 0.0), (nu + mu + 1.0) * at(0.0, 0.0)}, 1e-14, what));
    };
    const auto cross = [&]() {
        // 14.2.5.
        const Complex right = reciprocal_gamma(nu - mu + 2.0) / reciprocal_gamma(nu + mu + 1.0);
        return cancels({value(ferrers_p(nu + 1.0, mu, x)) * value(ferrers_q(nu, mu, x)), -value(ferrers_p(nu, mu, x)) * value(ferrers_q(nu + 1.0, mu, x)), -right}, 1e-14, "the cross product");
    };
    return both(both(law(ferrers_p, "P"), law(ferrers_q, "Q")), cross());
}
auto associated(Complex nu, Complex mu, Complex z) -> fuzz::Verdict {
    if (z.imag() == 0.0 && z.real() <= 1.0) {
        return fuzz::skip();
    }
    const Complex root = std::sqrt(z - 1.0) * std::sqrt(z + 1.0);
    const auto law = [&](auto f, std::string_view what) {
        const auto at = [&](double n, double m) { return value(f(nu + n, mu + m, z)); };
        // 14.10.6 and 14.10.3.
        return both(cancels({at(0.0, 2.0), 2.0 * (mu + 1.0) * z / root * at(0.0, 1.0), -(nu - mu) * (nu + mu + 1.0) * at(0.0, 0.0)}, 1e-14, what),
                    cancels({(nu - mu + 2.0) * at(2.0, 0.0), -(2.0 * nu + 3.0) * z * at(1.0, 0.0), (nu + mu + 1.0) * at(0.0, 0.0)}, 1e-14, what));
    };
    // 14.2.11 divided by exp(mu pi i) Gamma(nu + mu + 1), and the degree -nu - 1.
    const Complex cross = value(legendre_p_general(nu + 1.0, mu, z)) * value(legendre_q_olver(nu, mu, z));
    const Complex other = (nu + mu + 1.0) * value(legendre_p_general(nu, mu, z)) * value(legendre_q_olver(nu + 1.0, mu, z));
    return both(both(law(legendre_p_general, "P"), law(legendre_q_general, "Q")),
                both(cancels({cross, -other, -reciprocal_gamma(nu - mu + 2.0)}, 1e-14, "the cross product"),
                     cancels({value(legendre_p_general(-nu - 1.0, mu, z)), -value(legendre_p_general(nu, mu, z))}, 1e-15, "the degree -nu - 1")));
}
auto conical(double mu, double tau, double x) -> fuzz::Verdict {
    const double p = conical_p(mu, tau, x).value_or(std::nan(""));
    // 14.20.3.
    const double s = std::sin(kPi * mu);
    const double c = std::cos(kPi * mu);
    const double sinh = std::sinh(kPi * tau);
    const double below = 2.0 * (sinh * sinh + c * c);
    const double decay = std::exp(-kPi * tau);
    if (below < 1e-6) {
        return fuzz::skip();
    }
    const double q = conical_q(mu, tau, x).value_or(std::nan(""));
    const auto connection = cancels({q, -kPi * decay * s * sinh / below * p, -kPi * (decay * c * c + sinh) / below * conical_p(mu, tau, -x).value_or(std::nan(""))}, 1e-13 * (1.0 + std::abs(mu)) / std::min(1.0, below), "14.20.3");
    return both(connection, cancels({p, -value(ferrers_p({-0.5, -tau}, -mu, x))}, 1e-15, "the degree -1/2 - i tau"));
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto x = fuzz::mapped(fuzz::integers(-63, 63), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto z = fuzz::mixed(fuzz::complex_of(grid(200), grid(200)), fuzz::complex_of(fuzz::reals(1.0, 30.0), zero), 0.4);
    const auto small = fuzz::reals(0.0, 5.0);
    return fuzz::Suite("fuzz: nimblecas.legendre_general", 40)
        .function("ferrers_p", ferrers, order, order, x)
        .function("ferrers_q", ferrers, order, order, x)
        .function("legendre_p_general", associated, order, order, z)
        .function("legendre_q_olver", associated, order, order, z)
        .function("legendre_q_general", associated, order, order, z)
        .function("conical_p", conical, grid(300), small, x)
        .function("conical_q", conical, grid(300), small, x)
        .function("ferrers_p", ferrers_p, fuzz::mixed(order, any, 0.3), fuzz::mixed(order, any, 0.3), fuzz::mixed(x, fuzz::any_real(), 0.3))
        .function("ferrers_q", ferrers_q, fuzz::mixed(order, any, 0.3), fuzz::mixed(order, any, 0.3), fuzz::mixed(x, fuzz::any_real(), 0.3))
        .function("legendre_p_general", legendre_p_general, fuzz::mixed(order, any, 0.3), fuzz::mixed(order, any, 0.3), fuzz::mixed(z, any, 0.3))
        .function("legendre_q_olver", legendre_q_olver, fuzz::mixed(order, any, 0.3), fuzz::mixed(order, any, 0.3), fuzz::mixed(z, any, 0.3))
        .function("legendre_q_general", legendre_q_general, fuzz::mixed(order, any, 0.3), fuzz::mixed(order, any, 0.3), fuzz::mixed(z, any, 0.3))
        .function("conical_p", conical_p, fuzz::mixed(small, fuzz::any_real(), 0.3), fuzz::mixed(small, fuzz::any_real(), 0.3), fuzz::mixed(fuzz::reals(-1.0, 9.0), fuzz::any_real(), 0.3))
        .function("conical_q", conical_q, fuzz::mixed(small, fuzz::any_real(), 0.3), fuzz::mixed(small, fuzz::any_real(), 0.3), fuzz::mixed(fuzz::reals(-1.0, 9.0), fuzz::any_real(), 0.3))
        .run();
}
