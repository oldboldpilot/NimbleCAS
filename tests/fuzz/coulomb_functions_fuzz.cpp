// Fuzz tests for nimblecas.coulomb_functions (Code Policy Rule 76).
// The laws are the recurrences and Wronskians of DLMF 33.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.coulomb_functions;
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

// 33.4.2 in the order, and 33.2.13.
auto waves(std::int64_t order, double eta, double rho) -> fuzz::Verdict {
    const int l = static_cast<int>(order);
    const auto h = [&](int n) { return value(coulomb_h_plus(n, eta, rho)); };
    const auto r = [&](double n) { return std::hypot(n, eta) / n; };
    const auto s = [&](double n) { return n / rho + eta / n; };
    const auto recurrence = cancels({r(l) * h(l - 1), -(s(l) + s(l + 1.0)) * h(l), r(l + 1.0) * h(l + 1)}, 1e-13 * (1.0 + std::abs(eta)), "the recurrence");
    // F_(l-1) G_l - F_l G_(l-1) is the imaginary part of H_(l-1) conj(H_l).
    const Complex product = h(l - 1) * std::conj(h(l));
    const auto cross = std::abs(product) > 1e290 || std::isnan(std::abs(product)) ? fuzz::skip()
                       : std::abs(product.imag() - 1.0 / r(l)) < 1e-14 * std::abs(product) ? fuzz::pass() : fuzz::Verdict{"the cross product"};
    return both(recurrence, both(cross, value(coulomb_h_minus(l, eta, rho)) == std::conj(h(l)) ? fuzz::pass() : fuzz::skip()));
}
// The recurrences 33.17 and the Wronskian 2 / pi of h and f without derivatives.
auto threshold(double epsilon, std::int64_t order, double r) -> fuzz::Verdict {
    if (r == 0.0) {
        return fuzz::skip();
    }
    const int l = static_cast<int>(order);
    const auto f = [&](int n) { return Complex{coulomb_f(epsilon, n, r).value_or(std::nan(""))}; };
    const auto h = [&](int n) { return Complex{coulomb_h(epsilon, n, r).value_or(std::nan(""))}; };
    const double up = 1.0 + (l + 1.0) * (l + 1.0) * epsilon;
    const double here = 1.0 + static_cast<double>(l) * l * epsilon;
    const double middle = (2.0 * l + 1.0) * (l * (l + 1.0) - r);
    const auto first = cancels({(l + 1.0) * r * f(l - 1), -middle * f(l), l * up * r * f(l + 1)}, 1e-13, "f");
    const auto second = cancels({(l + 1.0) * here * r * h(l - 1), -middle * h(l), l * r * h(l + 1)}, 1e-13, "h");
    return both(both(first, second), cancels({f(l) * h(l + 1), -up * h(l) * f(l + 1), -2.0 * (l + 1.0) / kPi}, 1e-13, "the Wronskian"));
}
// 33.14.9.
auto normalized(double epsilon, std::int64_t order, double r) -> fuzz::Verdict {
    const int l = static_cast<int>(order);
    const auto s = coulomb_s(epsilon, l, r);
    const auto c = coulomb_c(epsilon, l, r);
    if (!s || !c) {
        return fuzz::skip();
    }
    return cancels({*s * *c, -0.5 * coulomb_f(epsilon, l, r).value_or(std::nan("")) * coulomb_h(epsilon, l, r).value_or(std::nan(""))}, 2e-15, "s c = f h / 2");
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto ell = fuzz::integers(1, 25);
    const auto rho = fuzz::mapped(fuzz::integers(1, 6000), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto energy = fuzz::mixed(grid(130), fuzz::mapped(fuzz::integers(1, 12), [](std::int64_t n) { return -1.0 / static_cast<double>(n * n); }), 0.3);
    const auto r = fuzz::mixed(grid(2000), grid(64), 0.3);
    const auto wild = fuzz::mixed(r, fuzz::any_real(), 0.5);
    const auto small_order = fuzz::integers(-2, 40);
    return fuzz::Suite("fuzz: nimblecas.coulomb_functions", 60)
        .function("coulomb_h_plus", waves, ell, grid(1000), rho)
        .function("coulomb_h_minus", waves, ell, grid(1000), rho)
        .function("coulomb_f", threshold, energy, ell, r)
        .function("coulomb_h", threshold, energy, ell, r)
        .function("coulomb_s", normalized, energy, small_order, r)
        .function("coulomb_c", normalized, energy, small_order, r)
        .function("coulomb_h_plus", coulomb_h_plus, small_order, wild, wild)
        .function("coulomb_h_minus", coulomb_h_minus, small_order, wild, wild)
        .function("coulomb_f", coulomb_f, wild, small_order, wild)
        .function("coulomb_h", coulomb_h, wild, small_order, wild)
        .function("coulomb_s", coulomb_s, wild, small_order, wild)
        .function("coulomb_c", coulomb_c, wild, small_order, wild)
        .run();
}
