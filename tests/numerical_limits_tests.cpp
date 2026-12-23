// Tests for nimblecas.numerical_limits against closed forms; the values of zeta(1.1), the Kepler-Bouwkamp
// product and the sum of cos(k)/k are from mpmath at 30 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.numerical_limits;
import nimblecas.testing;

using namespace nimblecas;
using std::numbers::e;
using std::numbers::ln2;
using std::numbers::pi;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto close(TestContext& t, const Result<LimitEstimate>& r, double expected, std::string_view what) -> void {
    const double miss = r ? std::abs(r->value - expected) : kInf;
    t.expect(r && miss <= 1e-9 * std::max(1.0, std::abs(expected)) && miss <= r->error + 1e-15,
             std::format("{}: got {}, error {}, expected {}", what, r ? r->value : kNan, r ? r->error : kNan, expected));
}
auto refused(TestContext& t, const Result<LimitEstimate>& r, MathError error, std::string_view what) -> void {
    t.expect(r == std::unexpected(error), r ? std::format("{}: accepted as {}", what, r->value) : std::string{what});
}

// A term given as a function of a double.
auto term(std::function<double(double)> f) -> TermFunction {
    return [f = std::move(f)](std::uint64_t k) -> Result<double> { return f(static_cast<double>(k)); };
}
auto alternating(std::uint64_t k) -> double { return k % 2 == 0 ? 1.0 : -1.0; }

auto sums(TestContext& t) -> void {
    close(t, infinite_sum(term([](double k) { return 1.0 / (k * k); }), 1), pi * pi / 6.0, "zeta(2)");
    close(t, infinite_sum(term([](double k) { return 1.0 / (k * k); }), 1, {.max_terms = 512}), pi * pi / 6.0,
          "zeta(2) from at most 512 terms");
    close(t, infinite_sum(term([](double k) { return std::pow(k, -1.5); }), 1), 2.6123753486854883, "zeta(3/2)");
    close(t, infinite_sum(term([](double k) { return std::pow(k, -1.1); }), 1, {.relative = 1e-9}), 10.584448464950809,
          "zeta(1.1)");
    close(t, infinite_sum(term([](double k) { return 1.0 / ((k + 1.0) * (k + 2.0)); })), 1.0, "a telescoping sum");
    close(t, infinite_sum(term([](double k) { return std::pow(0.5, k); })), 2.0, "a geometric series");
    close(t, infinite_sum(term([](double k) { return std::pow(0.999, k); })), 1000.0, "a slow geometric series");
    close(t, infinite_sum(term([](double k) { return std::exp(-std::lgamma(k + 1.0)); })), e, "e");
    close(t, infinite_sum([](std::uint64_t k) -> Result<double> { return alternating(k) / static_cast<double>(k + 1); }),
          ln2, "1 - 1/2 + 1/3 - ..");
    close(t, infinite_sum([](std::uint64_t k) -> Result<double> {
              return alternating(k) / std::sqrt(static_cast<double>(k + 1)); }), 0.6048986434216303, "eta(1/2)");
    close(t, infinite_sum(term([](double k) { return std::cos(k) / k; }), 1), 0.042019505825368963, "cos(k)/k");
    close(t, infinite_sum(term([](double) { return 0.0; })), 0.0, "zeros");
}
auto divergent_sums(TestContext& t) -> void {
    const auto nothing = MathError::not_converged;
    refused(t, infinite_sum(term([](double k) { return 1.0 / k; }), 1), nothing, "the harmonic series");
    refused(t, infinite_sum(term([](double k) { return 1.0 / (k * std::log(k)); }), 2), nothing, "1/(k log k)");
    refused(t, infinite_sum(term([](double k) { return 1.0 / (k * std::pow(std::log(k), 2)); }), 2), nothing,
            "1/(k log^2 k), which converges to 2.11 but too slowly");
    refused(t, infinite_sum([](std::uint64_t k) -> Result<double> { return alternating(k); }), nothing, "1 - 1 + 1 - ..");
    refused(t, infinite_sum([](std::uint64_t k) -> Result<double> {
                return alternating(k) * (1.0 + 10.0 / static_cast<double>(k + 1)); }), nothing, "terms that tend to 1");
    refused(t, infinite_sum(term([](double) { return 1.0; })), nothing, "ones");
    refused(t, infinite_sum(term([](double k) { return std::cos(k); })), nothing, "cos(k)");
    refused(t, infinite_sum(term([](double k) { return k < 5000.0 ? 1.0 / (k * k) : 1e-3; }), 1), nothing,
            "terms that stop falling");
    refused(t, infinite_sum(term([](double k) { return 1.0 / k; }), 0), MathError::domain_error, "an infinite term");
    refused(t, infinite_sum([](std::uint64_t) -> Result<double> { return make_error<double>(MathError::overflow); }),
            MathError::overflow, "the error of a term");
}
auto products(TestContext& t) -> void {
    close(t, infinite_product(term([](double k) { return 1.0 - 1.0 / (k * k); }), 2), 0.5, "1 - 1/k^2");
    close(t, infinite_product(term([](double k) { return 4.0 * k * k / (4.0 * k * k - 1.0); }), 1), pi / 2.0, "Wallis");
    close(t, infinite_product(term([](double k) { return std::cos(pi / k); }), 3), 0.11494204485329620, "Kepler-Bouwkamp");
    close(t, infinite_product(term([](double k) { return 1.0 - 6.25 / (k * k); }), 1),
          std::sin(2.5 * pi) / (2.5 * pi), "two negative factors");
    close(t, infinite_product(term([](double k) { return 1.0 - 9.0 / (k * k); }), 1), 0.0, "a factor 0");
    refused(t, infinite_product(term([](double k) { return 1.0 - 1.0 / k; }), 2), MathError::not_converged, "to 0");
    refused(t, infinite_product(term([](double k) { return 20.5 - k; })), MathError::domain_error, "late sign changes");
}
auto limits(TestContext& t) -> void {
    close(t, sequence_limit(term([](double n) { return std::pow(1.0 + 1.0 / n, n); })), e, "(1 + 1/n)^n");
    close(t, sequence_limit([](std::uint64_t n) -> Result<double> { return 3.0 + alternating(n) / static_cast<double>(n); },
                            {.relative = 1e-6}), 3.0, "3 +- 1/n");
    refused(t, sequence_limit([](std::uint64_t n) -> Result<double> { return alternating(n); }), MathError::not_converged,
            "+-1");
    refused(t, sequence_limit(term([](double n) { return std::log(n); })), MathError::not_converged, "log n");

    close(t, function_limit([](double x) { return std::sin(x) / x; }, 0.0), 1.0, "sin(x)/x");
    close(t, function_limit([](double x) { return (1.0 - std::cos(x)) / (x * x); }, 0.0), 0.5, "(1 - cos x)/x^2");
    close(t, function_limit([](double x) { return std::sqrt(x) * std::log(x); }, 0.0, LimitSide::right), 0.0,
          "sqrt(x) log x");
    close(t, function_limit([](double x) { return std::sqrt(x * x + x) - x; }, kInf), 0.5, "sqrt(x^2 + x) - x");
    close(t, function_limit([](double x) { return std::atan(x); }, -kInf), -pi / 2.0, "atan at -inf");
    close(t, function_limit([](double x) { return x / std::abs(x); }, 0.0, LimitSide::left), -1.0, "a step, left");
    refused(t, function_limit([](double x) { return x / std::abs(x); }, 0.0), MathError::undefined_value, "a step");
    refused(t, function_limit([](double x) { return std::sin(1.0 / x); }, 0.0), MathError::not_converged, "sin(1/x)");
    refused(t, function_limit([](double x) { return 1.0 / x; }, 0.0, LimitSide::right), MathError::not_converged, "a pole");
    refused(t, function_limit([](double x) { return x; }, kNan), MathError::domain_error, "NaN");
}
auto derivatives(TestContext& t) -> void {
    close(t, numerical_derivative([](double x) { return std::exp(x); }, 1.0), e, "exp");
    close(t, numerical_derivative([](double x) { return std::sin(1e4 * x); }, 0.3, {.scale = 1e-4}), 1e4 * std::cos(3e3),
          "a fast wave with its scale");
    close(t, numerical_derivative([](double x) { return x * x; }, 1e6, {.scale = 1e6}), 2e6, "a large argument");
    close(t, numerical_derivative([](double x) { return std::abs(x - 0.1); }, 0.0), -1.0, "a kink near by");
    refused(t, numerical_derivative([](double x) { return std::floor(x); }, 0.0), MathError::not_converged, "a jump");
    refused(t, numerical_derivative([](double x) { return std::sin(x); }, 1e20), MathError::not_converged,
            "steps lost in the point");
    refused(t, numerical_derivative([](double x) { return std::sqrt(x); }, 0.0), MathError::domain_error, "outside the domain");
    refused(t, numerical_derivative([](double x) { return x; }, 0.0, {.scale = 0.0}), MathError::domain_error, "no scale");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.numerical_limits")
        .test("sums", sums)
        .test("divergent sums", divergent_sums)
        .test("products", products)
        .test("limits", limits)
        .test("derivatives", derivatives)
        .run();
}
