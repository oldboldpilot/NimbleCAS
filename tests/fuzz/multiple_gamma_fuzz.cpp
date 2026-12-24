// Fuzz tests for nimblecas.multiple_gamma (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// G is pinned by its recurrence and the reflection of the double sine; the Barnes zeta against its direct sum.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.fuzz;
import nimblecas.multiple_gamma;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
constexpr double kPi = std::numbers::pi;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto close(const Result<C>& a, C b, double tolerance) -> bool {
    return a.transform([&](C v) { return std::abs(v - b) <= tolerance * (1.0 + std::abs(b)); }).value_or(false);
}

auto recurrence(double x, double y) -> fuzz::Verdict {
    const C z{x, y};
    // Gamma and G are singular at the non-positive integers; the recurrence relates singular values there.
    if (std::abs(y) < 1e-9 && x <= 0.5 && std::abs(x - std::round(x)) < 1e-9) {
        return fuzz::skip();
    }
    // G(z + 1) = Gamma(z) G(z).
    const auto left = barnes_g(z + 1.0);
    const auto right = zip_results(complex_gamma(z), barnes_g(z)).transform([](const auto& p) { return std::get<0>(p) * std::get<1>(p); });
    if (!left || !right) {
        return holds(left.has_value() == right.has_value(), "both are defined or neither");
    }
    if (!close(left, *right, 1e-8)) {
        return "the recurrence G(z + 1) = Gamma(z) G(z)";
    }
    // K(z) = Gamma(z)^(z - 1) / G(z).
    const auto k = hyperfactorial(z);
    const auto by_gamma = zip_results(complex_log_gamma(z), log_barnes_g(z)).transform([&](const auto& p) { return (z - 1.0) * std::get<0>(p) - std::get<1>(p); });
    return holds(zip_results(log_hyperfactorial(z), by_gamma).transform([&](const auto& p) { return std::abs(std::get<0>(p) - std::get<1>(p)) < 1e-7 * (1.0 + std::abs(std::get<1>(p))); }).value_or(!by_gamma.has_value()), "the hyperfactorial");
}

auto sine(double x, double y) -> fuzz::Verdict {
    const C z{x, y};
    // Near the integers S_2 has a zero or pole; for a large imaginary part the two sides of the reflection over- and underflow.
    if ((std::abs(y) < 0.05 && std::abs(x - std::round(x)) < 0.05) || std::abs(y) > 1.8) {
        return fuzz::skip();
    }
    const auto s = double_sine(z);
    if (!s) {
        return holds(double_sine(2.0 - z).has_value() == s.has_value(), "defined on both sides");
    }
    // Reflection and the ladder.
    if (!double_sine(2.0 - z).transform([&](C r) { return std::abs(*s * r - 1.0) < 1e-8; }).value_or(false)) {
        return "the reflection S_2(z) S_2(2 - z) = 1";
    }
    if (!double_sine(z + 1.0).transform([&](C up) { return std::abs(up - 2.0 * std::sin(kPi * z) * *s) < 1e-7 * (1.0 + std::abs(up)); }).value_or(false)) {
        return "the ladder S_2(z + 1) = 2 sin(pi z) S_2(z)";
    }
    return holds(close(multiple_sine(2, z), *s, 1e-12) && close(multiple_sine(1, z), 2.0 * std::sin(kPi * z), 1e-10), "the multiple sine of order 1 and 2");
}

auto zeta(double s, double w, double a) -> fuzz::Verdict {
    const double b = 1.0 + std::abs(a) / 2.0;
    const int rows = 4000;
    const auto value = barnes_zeta(s, w, a, b);
    if (!value) {
        return holds(s <= 2.0 || w <= 0.0, "when it is defined");
    }
    // Compare to the outer sum of b^(-s) zeta(s, (w + a m) / b) added directly, with no acceleration: it converges like m^(1 - s).
    double sum = 0.0;
    for (int m = 0; m < rows; ++m) {
        const auto term = hurwitz_zeta(s, (w + a * static_cast<double>(m)) / b);
        if (!term) {
            return "a term of the reference";
        }
        sum += std::pow(b, -s) * *term;
    }
    // The tail from m = rows, with zeta(s, x) ~ x^(1 - s) / (s - 1) for large x.
    const double edge = w + a * static_cast<double>(rows);
    const double tail = std::pow(edge, 2.0 - s) / (b * (s - 1.0) * (s - 2.0) * a);
    return holds(std::abs(*value - sum) < tail + 1e-6, "the direct sum");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.multiple_gamma", 60)
        .law("barnes_g", recurrence, fuzz::reals(-3.0, 6.0), fuzz::reals(-4.0, 4.0))
        .law("log_barnes_g", recurrence, fuzz::reals(-3.0, 6.0), fuzz::reals(-4.0, 4.0))
        .law("hyperfactorial", recurrence, fuzz::reals(-3.0, 6.0), fuzz::reals(-4.0, 4.0))
        .law("log_hyperfactorial", recurrence, fuzz::reals(-3.0, 6.0), fuzz::reals(-4.0, 4.0))
        .law("double_sine", sine, fuzz::reals(-2.0, 4.0), fuzz::reals(-2.5, 2.5))
        .law("multiple_sine", sine, fuzz::reals(-2.0, 4.0), fuzz::reals(-2.5, 2.5))
        .law("barnes_zeta", zeta, fuzz::reals(3.0, 7.0), fuzz::reals(0.3, 4.0), fuzz::reals(0.3, 3.0))
        .excluded("glaisher_kinkelin", "a constant, in the known-answer test")
        .run();
}
