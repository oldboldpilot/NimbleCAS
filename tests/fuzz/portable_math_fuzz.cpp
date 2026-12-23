// Fuzz tests for nimblecas.portable_math (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The C library is the reference: it need not give the same bits, but it is as accurate.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.portable_math;
import nimblecas.rng;

using namespace nimblecas;

namespace {

auto log_agrees(double x) -> fuzz::Verdict {
    // Next to 1 the result is small and still accurate relative to itself.
    return fuzz::agree(portable_log(x), Result<double>{std::log(x)}, 1e-15);
}
auto exp_agrees(double x) -> fuzz::Verdict {
    const double expected = std::exp(x);
    if (!std::isfinite(expected)) {
        return portable_exp(x) ? fuzz::Verdict{"should overflow"} : fuzz::pass();
    }
    // One unit of the smallest subnormal is allowed below the normal numbers.
    const auto r = portable_exp(x);
    return r && std::abs(*r - expected) <= 1e-15 * expected + 0x1p-1074
               ? fuzz::pass()
               : fuzz::Verdict{"far from std::exp"};
}
auto pow_agrees(double x, double y) -> fuzz::Verdict {
    const double expected = std::pow(x, y);
    if (!std::isfinite(expected) || expected < 1e-300) {
        return fuzz::skip();
    }
    return fuzz::agree(portable_pow(x, y), Result<double>{expected}, 1e-12);
}
auto round_trip(double x) -> fuzz::Verdict {
    return fuzz::agree(portable_exp(x).and_then(portable_log), Result<double>{x}, 1e-15,
                       std::max(1.0, std::abs(x)));
}
auto normal(std::int64_t seed) -> double {
    Rng rng = Rng::seeded(static_cast<std::uint64_t>(seed));
    return portable_normal(rng);
}
auto gamma(double shape, std::int64_t seed) -> Result<double> {
    Rng rng = Rng::seeded(static_cast<std::uint64_t>(seed));
    return portable_gamma(shape, rng);
}
// The mean of 400 variates, within eight standard errors.
auto gamma_mean(double shape, std::int64_t seed) -> fuzz::Verdict {
    Rng rng = Rng::seeded(static_cast<std::uint64_t>(seed));
    double sum = 0.0;
    for (int i = 0; i < 400; ++i) {
        const auto g = portable_gamma(shape, rng);
        if (!g || !(*g > 0.0)) {
            return "not a positive variate";
        }
        sum += *g;
    }
    return std::abs(sum / 400.0 - shape) < 8.0 * std::sqrt(shape / 400.0)
               ? fuzz::pass()
               : fuzz::Verdict{"the mean is not the shape"};
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::integers(0, 1'000'000);
    return fuzz::Suite("portable_math_fuzz", 2000)
        .function("portable_log", portable_log)
        .function("portable_exp", portable_exp)
        .function("portable_pow", portable_pow)
        .function("portable_normal", normal, seeds)
        .function("portable_gamma", gamma, fuzz::any_real(), seeds)
        .law("log_agrees", log_agrees, fuzz::magnitudes(-307, 308))
        .law("log_agrees_near_1", log_agrees, fuzz::reals(0.25, 4.0))
        .law("exp_agrees", exp_agrees, fuzz::reals(-760.0, 720.0))
        .law("exp_agrees_small", exp_agrees, fuzz::magnitudes(-20, 1, true))
        .law("pow_agrees", pow_agrees, fuzz::magnitudes(-20, 20), fuzz::reals(-20.0, 20.0))
        .law("round_trip", round_trip, fuzz::reals(-700.0, 700.0))
        .law("gamma_mean", gamma_mean, fuzz::reals(1.0, 50.0), seeds)
        .run();
}
