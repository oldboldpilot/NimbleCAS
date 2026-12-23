// Fuzz tests for nimblecas.parabolic_cylinder_w (Code Policy Rule 76).
// The laws are the Wronskian, the differential equation and the recurrence of DLMF 12.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.parabolic_cylinder_w;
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

auto w_function(double a, double x) -> fuzz::Verdict {
    const auto f = [&](double y) { return parabolic_cylinder_w(a, y).value_or(std::nan("")); };
    const auto g = [&](double y) { return parabolic_cylinder_w_prime(a, y).value_or(std::nan("")); };
    // The Wronskian 12.14.3 of W(a, x) and W(a, -x) is 1.
    const auto wronskian = cancels({f(x) * g(-x), g(x) * f(-x), 1.0}, 1e-14, "the Wronskian");
    // W(x + h) by the Taylor series of the differential equation, for h exact.
    constexpr double kStep = 0.0625;
    const double y = x + kStep;
    std::array<double, 40> c{f(x), g(x)};
    double sum = c.front() + kStep * c.at(1);
    double size = std::abs(c.front()) + std::abs(c.at(1));
    double p = kStep;
    // (n+2)(n+1) c_(n+2) = (a - x^2/4) c_n - (x/2) c_(n-1) - c_(n-2) / 4.
    double before = 0.0;
    double earlier = 0.0;
    for (int n = 0; n + 2 < 40; ++n) {
        const auto at = c.begin() + n;
        const double next = ((a - 0.25 * x * x) * *at - 0.5 * x * before - 0.25 * earlier) / ((n + 2.0) * (n + 1.0));
        *(at + 2) = next;
        earlier = before;
        before = *at;
        p *= kStep;
        sum += p * next;
        size = std::max(size, p * std::abs(next));
    }
    if (!std::isfinite(sum + size)) {
        return wronskian;
    }
    return both(wronskian, std::abs(sum - f(y)) < 1e-13 * (size + std::abs(sum)) * (1.0 + std::abs(x)) ? fuzz::pass() : fuzz::Verdict{"the differential equation"});
}
auto u_bar(double a, double x) -> fuzz::Verdict {
    const auto f = [&](double b) { return parabolic_cylinder_u_bar(b, x).value_or(std::nan("")); };
    // The recurrence 12.8.1 of U, which Gamma(1/2 - a) V(a, x) satisfies too.
    return cancels({x * f(a), -f(a - 1.0), (a + 0.5) * f(a + 1.0)}, 1e-14, "the recurrence");
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    return fuzz::Suite("fuzz: nimblecas.parabolic_cylinder_w", 100)
        .function("parabolic_cylinder_w", w_function, fuzz::reals(-20.0, 20.0), fuzz::mixed(fuzz::reals(-9.0, 9.0), fuzz::reals(-40.0, 40.0), 0.3))
        .function("parabolic_cylinder_w_prime", w_function, fuzz::reals(-20.0, 20.0), fuzz::mixed(fuzz::reals(-9.0, 9.0), fuzz::reals(-40.0, 40.0), 0.3))
        .function("parabolic_cylinder_u_bar", u_bar, fuzz::mixed(grid(900), fuzz::mapped(fuzz::integers(-20, 6), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), 0.3), fuzz::reals(-9.0, 9.0))
        .function("parabolic_cylinder_w", parabolic_cylinder_w, fuzz::any_real(), fuzz::any_real())
        .function("parabolic_cylinder_w_prime", parabolic_cylinder_w_prime, fuzz::any_real(), fuzz::any_real())
        .function("parabolic_cylinder_u_bar", parabolic_cylinder_u_bar, fuzz::any_real(), fuzz::any_real())
        .run();
}
