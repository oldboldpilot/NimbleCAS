// Fuzz tests for nimblecas.appell_functions (Code Policy Rule 76).
// The laws are relations between neighbouring parameters, symmetries and reductions of DLMF 16.13 to
// 16.16.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.appell_functions;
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

auto near(Complex a, Complex b, double tolerance, std::string_view what) -> fuzz::Verdict {
    if (!std::isfinite(std::abs(a)) || !std::isfinite(std::abs(b)) || !std::isfinite(tolerance)) {
        return fuzz::skip();
    }
    return std::abs(a - b) <= tolerance ? fuzz::pass() : fuzz::Verdict{std::format("{}: ({}, {}) and ({}, {})", what, a.real(), a.imag(), b.real(), b.imag())};
}
// The relations between neighbouring parameters hold term by term: a -> a + 1 multiplies a term by (a + m + n) / a.
auto first(Complex a, Complex b, Complex b2, Complex c, Complex x, Complex y) -> fuzz::Verdict {
    const auto f = [&](Complex p, Complex q, Complex r, Complex s) { return value(appell_f1(p, q, r, s, x, y)); };
    const Complex here = f(a, b, b2, c);
    const auto symmetric = near(value(appell_f1(a, b2, b, c, y, x)), here, 5e-16 * std::abs(here), "the symmetry");
    const auto upper = cancels({(a - b - b2) * here, -a * f(a + 1.0, b, b2, c), b * f(a, b + 1.0, b2, c), b2 * f(a, b, b2 + 1.0, c)}, 1e-14, "a, b and b'");
    const auto lower = cancels({(c - 1.0) * f(a, b, b2, c - 1.0), -a * f(a + 1.0, b, b2, c), -(c - 1.0 - a) * here}, 1e-14, "a and c");
    // 16.16.1: F1 with c = b + b' is a power times 2F1.
    const Complex reduced = power(1.0 - y, -a) * value(olver_f(a, b, b + b2, (x - y) / (1.0 - y))) / reciprocal_gamma(b + b2);
    const auto single = std::abs(1.0 - y) < 0.05 || std::abs(1.0 - x) < 0.05 || x.imag() * y.imag() < 0.0 ? fuzz::skip() : cancels({f(a, b, b2, b + b2), -reduced}, 1e-12, "16.16.1");
    return both(both(symmetric, single), both(upper, lower));
}
auto second(Complex a, Complex b, Complex b2, Complex c, Complex c2, Complex x, Complex y) -> fuzz::Verdict {
    const auto f = [&](Complex p, Complex q, Complex r, Complex s) { return value(appell_f2(p, q, r, s, c2, x, y)); };
    const Complex here = f(a, b, b2, c);
    const auto symmetric = near(value(appell_f2(a, b2, b, c2, c, y, x)), here, 5e-16 * std::abs(here), "the symmetry");
    const auto upper = cancels({(a - b - b2) * here, -a * f(a + 1.0, b, b2, c), b * f(a, b + 1.0, b2, c), b2 * f(a, b, b2 + 1.0, c)}, 1e-14, "a, b and b'");
    const auto lower = cancels({(c - 1.0) * f(a, b, b2, c - 1.0), -b * f(a, b + 1.0, b2, c), -(c - 1.0 - b) * here}, 1e-14, "b and c");
    return both(symmetric, both(upper, lower));
}
auto third(Complex a, Complex a2, Complex b, Complex b2, Complex c, Complex x, Complex y) -> fuzz::Verdict {
    const auto f = [&](Complex p, Complex q, Complex r) { return value(appell_f3(p, q, b, b2, r, x, y)); };
    const Complex here = f(a, a2, c);
    const auto symmetric = near(value(appell_f3(a2, a, b2, b, c, y, x)), here, 5e-16 * std::abs(here), "the symmetry");
    return both(symmetric, cancels({(c - 1.0) * f(a, a2, c - 1.0), -a * f(a + 1.0, a2, c), -a2 * f(a, a2 + 1.0, c), -(c - 1.0 - a - a2) * here}, 1e-14, "a, a' and c"));
}
auto fourth(Complex a, Complex b, Complex c, Complex c2, Complex x, Complex y) -> fuzz::Verdict {
    const auto f = [&](Complex p, Complex q, Complex r, Complex s) { return value(appell_f4(p, q, r, s, x, y)); };
    const Complex here = f(a, b, c, c2);
    const auto symmetric = both(near(value(appell_f4(a, b, c2, c, y, x)), here, 5e-16 * std::abs(here), "x and y"), near(value(appell_f4(b, a, c, c2, x, y)), here, 5e-16 * std::abs(here), "a and b"));
    const auto upper = cancels({(a - b) * here, -a * f(a + 1.0, b, c, c2), b * f(a, b + 1.0, c, c2)}, 1e-14, "a and b");
    const auto lower = cancels({(c - 1.0) * f(a, b, c - 1.0, c2), (c2 - 1.0) * f(a, b, c, c2 - 1.0), -a * f(a + 1.0, b, c, c2), -(c + c2 - 2.0 - a) * here}, 1e-14, "a, c and c'");
    return both(symmetric, both(upper, lower));
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto parameter = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(200), zero), fuzz::complex_of(grid(200), grid(100)), 0.4), whole, 0.3);
    const auto wide_range = fuzz::complex_of(grid(400), fuzz::mixed(grid(300), zero, 0.4));
    const auto x = fuzz::mixed(fuzz::complex_of(grid(50), fuzz::mixed(grid(30), zero, 0.4)), wide_range, 0.4);
    const auto inner = fuzz::complex_of(grid(24), fuzz::mixed(grid(16), zero, 0.4));
    const auto small = fuzz::complex_of(grid(10), fuzz::mixed(grid(8), zero, 0.4));
    const auto wild = fuzz::mixed(parameter, any, 0.1);
    return fuzz::Suite("fuzz: nimblecas.appell_functions", 60)
        .function("appell_f1", first, parameter, parameter, parameter, parameter, x, x)
        .function("appell_f2", second, parameter, parameter, parameter, parameter, parameter, fuzz::mixed(inner, x, 0.4), inner)
        .function("appell_f3", third, parameter, parameter, parameter, parameter, parameter, x, inner)
        .function("appell_f4", fourth, parameter, parameter, parameter, parameter, fuzz::mixed(small, wide_range, 0.4), small)
        .function("appell_f1", appell_f1, wild, wild, wild, wild, wild, wild)
        .function("appell_f2", appell_f2, wild, wild, wild, wild, wild, wild, wild)
        .function("appell_f3", appell_f3, wild, wild, wild, wild, wild, wild, wild)
        .function("appell_f4", appell_f4, wild, wild, wild, wild, wild, wild)
        .run();
}
