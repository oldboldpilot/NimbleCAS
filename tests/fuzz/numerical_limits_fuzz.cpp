// Fuzz tests for nimblecas.numerical_limits (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Sums, products and limits with a closed form in drawn parameters: an answer is within its own
// error estimate, and what diverges has no answer.

import std;
import nimblecas.core;
import nimblecas.numerical_limits;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

// `scale` is the size of what cancels, whose rounding the caller's function already has. Refusing is
// allowed only where the law says so.
auto right(const Result<LimitEstimate>& r, double expected, double scale, bool may_refuse = false,
           const LimitOptions& options = {}) -> fuzz::Verdict {
    if (!r) {
        return may_refuse && r == std::unexpected(MathError::not_converged) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    if (r->error > std::max(options.absolute, options.relative * std::abs(r->value))) {
        return "accepted above the tolerance";
    }
    const double miss = std::abs(r->value - expected);
    if (miss <= r->error + 1e-14 * scale) {
        return fuzz::pass();
    }
    return std::format("got {}, expected {}, claimed error {}", r->value, expected, r->error);
}
auto no_value(const Result<LimitEstimate>& r) -> fuzz::Verdict {
    return r ? std::format("a divergent case has the value {}", r->value) : fuzz::pass();
}
auto sign(std::uint64_t k) -> double { return k % 2 == 0 ? 1.0 : -1.0; }

// (k + a)^-p - (k + a + 1)^-p telescopes to a^-p. The terms fall as k^-(p + 1).
auto telescoping(double a, double p) -> fuzz::Verdict {
    const auto term = [=](std::uint64_t k) -> Result<double> {
        const double x = static_cast<double>(k) + a;
        return -std::pow(x, -p) * std::expm1(-p * std::log1p(1.0 / x));
    };
    return right(infinite_sum(term), std::pow(a, -p), std::pow(a, -p), p < 0.3);
}
// r^k cos(k t), with 1 / (1 - r e^(it)).
auto geometric(double r, double t) -> fuzz::Verdict {
    const auto term = [=](std::uint64_t k) -> Result<double> {
        const double n = static_cast<double>(k);
        return std::pow(r, n) * std::cos(n * t);
    };
    const double expected = (1.0 / (1.0 - std::polar(1.0, t) * r)).real();
    return right(infinite_sum(term), expected, 1.0 / (1.0 - std::abs(r)), std::abs(r) > 0.99);
}
// Alternating pairs: (-1)^k ((k + a)^-p + (k + a + 1)^-p) telescopes to a^-p.
auto alternating(double a, double p) -> fuzz::Verdict {
    const auto term = [=](std::uint64_t k) -> Result<double> {
        const double x = static_cast<double>(k) + a;
        return sign(k) * (std::pow(x, -p) + std::pow(x + 1.0, -p));
    };
    return right(infinite_sum(term), std::pow(a, -p), 2.0 * std::pow(a, -p), p < 0.1);
}
auto divergent(double p, double log_power, std::int64_t kind) -> fuzz::Verdict {
    // k^-p log(k)^m with p <= 1, or (-1)^k k^(1 - p) log(k)^|m|.
    if (kind == 1) {
        log_power = std::abs(log_power);
    }
    const auto size = [=](std::uint64_t k) {
        const double x = static_cast<double>(k);
        return std::pow(x, -p) * std::pow(std::log(x), log_power);
    };
    if (kind == 0) {
        return no_value(infinite_sum([=](std::uint64_t k) -> Result<double> { return size(k); }, 2));
    }
    return no_value(infinite_sum(
        [=](std::uint64_t k) -> Result<double> { return sign(k) * size(k) * std::pow(static_cast<double>(k), 1.0); }, 2));
}
// sin(pi x) / (pi x) and sinh(pi x) / (pi x).
auto sine_product(double x) -> fuzz::Verdict {
    const auto factor = [x](double s) {
        return [=](std::uint64_t k) -> Result<double> {
            const double u = x / static_cast<double>(k);
            return 1.0 + s * u * u;
        };
    };
    const double y = std::numbers::pi * x;
    const double sine = y == 0.0 ? 1.0 : std::sin(y) / y;
    const double sinh = y == 0.0 ? 1.0 : std::sinh(y) / y;
    const double scale = 100.0 * (1.0 + x * x);
    // The rounding of the factors is 1e-16 each, of thousands of them.
    const LimitOptions options{.relative = 2e-9};
    if (auto bad = right(infinite_product(factor(-1.0), 1, options), sine, scale, false, options)) {
        return bad;
    }
    return right(infinite_product(factor(1.0), 1, options), sinh, scale * sinh, false, options);
}
// limit + size n^-p, and the same with alternating signs, which only a fast fall lets through.
auto power_sequence(double limit, double size, double p) -> fuzz::Verdict {
    const double scale = std::abs(limit) + std::abs(size);
    const LimitOptions options{.absolute = 1e-9 * (1.0 + scale)};
    const auto at = [=](double s, std::uint64_t n) { return limit + s * size * std::pow(static_cast<double>(n), -p); };
    if (auto bad = right(sequence_limit([&](std::uint64_t n) -> Result<double> { return at(1.0, n); }, options), limit,
                         scale, p < 0.2, options)) {
        return bad;
    }
    return right(sequence_limit([&](std::uint64_t n) -> Result<double> { return at(sign(n), n); }, options), limit,
                 scale, p < 2.0, options);
}
auto oscillating_sequence(double limit, double size, double frequency) -> fuzz::Verdict {
    // The even and the odd elements differ by at least a tenth of the size.
    return no_value(sequence_limit([=](std::uint64_t n) -> Result<double> {
        return limit + size * (sign(n) + 0.5 * std::cos(frequency * static_cast<double>(n)));
    }));
}
// limit + x^p (size + slope x) at 0 from the right, and with 1/x at infinity.
auto power_limit(double limit, double size, double slope, double p) -> fuzz::Verdict {
    const double scale = 1.0 + std::abs(limit) + std::abs(size) + std::abs(slope);
    const LimitOptions options{.absolute = 1e-9 * scale};
    const auto f = [=](double x) { return limit + std::pow(x, p) * (size + slope * x); };
    if (auto bad = right(function_limit(f, 0.0, LimitSide::right, options), limit, scale, p < 0.3, options)) {
        return bad;
    }
    return right(function_limit([&](double x) { return f(1.0 / x); }, kInf, LimitSide::both, options), limit, scale,
                 p < 0.3, options);
}
// (exp(r (x - c)) - 1) / (x - c) at c, from both sides.
auto removable(double centre, double rate) -> fuzz::Verdict {
    const LimitOptions options{.absolute = 1e-8, .relative = 1e-8};
    return right(function_limit(
                     [=](double x) {
                         const double u = x - centre;
                         return std::expm1(rate * u) / u;
                     },
                     centre, LimitSide::both, options),
                 rate, 10.0 * (1.0 + std::abs(rate)), false, options);
}
auto jump(double centre, double low, double height) -> fuzz::Verdict {
    const auto r = function_limit([=](double x) { return x < centre ? low : low + height; }, centre);
    return r == std::unexpected(MathError::undefined_value) ? fuzz::pass() : fuzz::Verdict{"not undefined_value"};
}
auto derivative(double rate, double frequency, double phase, double x) -> fuzz::Verdict {
    const auto f = [=](double u) { return std::exp(rate * u) * std::sin(frequency * u + phase); };
    const double expected = std::exp(rate * x) * (rate * std::sin(frequency * x + phase) +
                                                  frequency * std::cos(frequency * x + phase));
    const double size = std::exp(std::abs(rate) * (std::abs(x) + 1.0)) * (1.0 + std::abs(rate) + std::abs(frequency));
    const LimitOptions options{.absolute = 1e-9 * size, .scale = 1.0 / (1.0 + std::abs(rate) + std::abs(frequency))};
    return right(numerical_derivative(f, x, options), expected, size, false, options);
}
// Any arguments at all: a value or an error, and no hang.
auto contract(double absolute, double relative, double scale, double point) -> fuzz::Verdict {
    const LimitOptions options{.absolute = absolute, .relative = relative, .max_terms = 256, .scale = scale};
    const auto sound = [](const Result<LimitEstimate>& r) {
        return !r || (std::isfinite(r->value) && std::isfinite(r->error));
    };
    const auto f = [](double x) { return std::exp(-x) + x * x; };
    const auto term = [&](std::uint64_t k) -> Result<double> { return f(point * static_cast<double>(k)); };
    const bool ok = sound(infinite_sum(term, 0, options)) && sound(infinite_product(term, 0, options)) &&
                    sound(sequence_limit(term, options)) && sound(function_limit(f, point, LimitSide::both, options)) &&
                    sound(function_limit(f, point, LimitSide::left, options)) &&
                    sound(numerical_derivative(f, point, options));
    return ok ? fuzz::pass() : fuzz::Verdict{"a value that is not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    return fuzz::Suite("fuzz: nimblecas.numerical_limits", 200)
        .law("infinite_sum_telescoping", telescoping, reals(0.5, 5.0), reals(0.05, 5.0))
        .law("infinite_sum_geometric", geometric, reals(-0.999, 0.999), reals(0.0, 3.2))
        .law("infinite_sum_alternating", alternating, reals(0.5, 5.0), reals(0.02, 4.0))
        .law("infinite_sum_divergent", divergent, reals(-1.0, 1.0), reals(-0.99, 2.0), integers(0, 1))
        .law("infinite_product", sine_product, reals(-6.0, 6.0))
        .law("sequence_limit", power_sequence, reals(-10.0, 10.0), reals(-10.0, 10.0), reals(0.05, 5.0))
        .law("sequence_limit_oscillating", oscillating_sequence, reals(-10.0, 10.0), reals(0.1, 10.0), reals(0.0, 3.0))
        .law("function_limit", power_limit, reals(-10.0, 10.0), reals(-10.0, 10.0), reals(-3.0, 3.0), reals(0.05, 4.0))
        .law("function_limit_removable", removable, reals(-10.0, 10.0), reals(-3.0, 3.0))
        .law("function_limit_jump", jump, reals(-10.0, 10.0), reals(-10.0, 10.0), reals(0.01, 10.0))
        .law("numerical_derivative", derivative, reals(-2.0, 2.0), reals(-20.0, 20.0), reals(-3.0, 3.0), reals(-5.0, 5.0))
        .law("contract", contract, fuzz::any_real(), fuzz::any_real(), fuzz::any_real(), fuzz::any_real())
        .run();
}
