// Fuzz tests for nimblecas.montecarlo.
// @author Olumuyiwa Oluwasanmi
//
// A constant integrand integrates exactly regardless of sample count; a uniform-density
// rejection sampler returns only points in range; sample_mean/sample_variance are checked
// against a direct exact formula.

import std;
import nimblecas.core;
import nimblecas.montecarlo;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Doubles = std::vector<double>;

auto constant_law(double c, double a, double width, std::uint64_t samples, std::uint64_t seed)
    -> fuzz::Verdict {
    const double b = a + width;
    const std::function<double(double)> f = [c](double) { return c; };
    const auto serial = integrate(f, a, b, samples, seed);
    const auto parallel = integrate_parallel(f, a, b, samples, seed);
    if (!serial || !parallel) {
        return fuzz::skip();
    }
    const double want = c * width;
    const double tol = 1e-9 * (1.0 + std::abs(want));
    if (std::abs(*serial - want) > tol) {
        return std::format("serial: {} and {}", *serial, want);
    }
    if (std::abs(*parallel - want) > tol) {
        return std::format("parallel: {} and {}", *parallel, want);
    }
    if (*serial != *parallel) {
        return "serial and parallel differ on a constant integrand";
    }
    return fuzz::pass();
}

auto pi_law(std::uint64_t samples, std::uint64_t seed) -> fuzz::Verdict {
    const auto serial = estimate_pi(samples, seed);
    const auto parallel = estimate_pi_parallel(samples, seed);
    if (!serial || !parallel) {
        return fuzz::skip();
    }
    if (*serial != *parallel) {
        return "serial and parallel estimates differ for the same seed";
    }
    if (*serial < 0.0 || *serial > 4.0) {
        return "outside [0, 4]";
    }
    if (samples >= 20000 && std::abs(*serial - std::numbers::pi) > 0.1) {
        return std::format("{} is far from pi at {} samples", *serial, samples);
    }
    return fuzz::pass();
}

auto rejection_law(double a, double width, double bound, std::uint64_t want,
                   std::uint64_t seed) -> fuzz::Verdict {
    const double b = a + width;
    const std::function<double(double)> uniform = [](double) { return 1.0; };
    const auto got = rejection_sample(uniform, a, b, bound, want, seed, 1'000'000);
    if (!got) {
        return fuzz::skip();
    }
    if (got->size() > want) {
        return "accepted more than asked";
    }
    for (const double x : *got) {
        if (x < a || x > b) {
            return "a sample is outside [a, b]";
        }
    }
    // A bound of 1 never rejects a uniform density on [a, b]: every trial is accepted.
    if (bound >= 1.0 && width > 0.0 && want <= 1'000'000 && got->size() != want) {
        return "a sufficient bound still rejected";
    }
    return fuzz::pass();
}

auto moments_law(const Doubles& data, std::int64_t use_sample) -> fuzz::Verdict {
    const auto mean = sample_mean(data);
    const auto variance = sample_variance(data, use_sample != 0);
    if (data.empty()) {
        return mean == std::unexpected(MathError::domain_error) &&
                       variance == std::unexpected(MathError::domain_error)
                   ? fuzz::pass()
                   : fuzz::Verdict{"empty should refuse"};
    }
    if (!mean) {
        return fuzz::skip();
    }
    double sum = 0.0;
    for (const double x : data) {
        sum += x;
    }
    const auto n = static_cast<double>(data.size());
    const double want_mean = sum / n;
    if (!(std::abs(*mean - want_mean) <= 1e-9 * (1.0 + std::abs(want_mean)))) {
        return "mean";
    }
    if (use_sample != 0 && data.size() < 2) {
        return variance == std::unexpected(MathError::domain_error)
                   ? fuzz::pass()
                   : fuzz::Verdict{"sample variance needs 2 points"};
    }
    if (!variance) {
        return fuzz::skip();
    }
    double sq = 0.0;
    for (const double x : data) {
        sq += (x - want_mean) * (x - want_mean);
    }
    const double dof = use_sample != 0 ? n - 1.0 : n;
    const double want_var = sq / dof;
    return std::abs(*variance - want_var) <= 1e-7 * (1.0 + std::abs(want_var))
               ? fuzz::pass()
               : fuzz::Verdict{"variance"};
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(
        fuzz::reals(-1e6, 1e6),
        fuzz::one_of(Doubles{0.0, 1e300, -1e300, std::numeric_limits<double>::infinity(),
                             -std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()}),
        0.2);
    // Small counts actually run real samples; the "above_cap" domain exists only to check
    // refusal, so it must stay well clear of anything the harness would actually try to run.
    const auto counts = fuzz::one_of(std::vector<std::uint64_t>{0, 1, 100, 20000});
    const auto above_cap = fuzz::one_of(std::vector<std::uint64_t>{
        (std::uint64_t{1} << 40U) + 1, std::uint64_t{1} << 63U,
        std::numeric_limits<std::uint64_t>::max()});
    const auto any_count = fuzz::mixed(counts, above_cap, 0.3);
    const auto seeds = fuzz::integers(0, std::numeric_limits<std::int64_t>::max());

    return fuzz::Suite("fuzz: nimblecas.montecarlo", 300)
        .function("integrate",
                  [](double a, double b, std::uint64_t n, std::uint64_t s) {
                      const std::function<double(double)> id = [](double x) { return x; };
                      return integrate(id, a, b, n, s);
                  },
                  wild, wild, any_count, seeds)
        .function("integrate_parallel",
                  [](double a, double b, std::uint64_t n, std::uint64_t s) {
                      const std::function<double(double)> id = [](double x) { return x; };
                      return integrate_parallel(id, a, b, n, s);
                  },
                  wild, wild, any_count, seeds)
        .function("estimate_pi", [](std::uint64_t n, std::uint64_t s) { return estimate_pi(n, s); },
                  any_count, seeds)
        .function("estimate_pi_parallel",
                  [](std::uint64_t n, std::uint64_t s) { return estimate_pi_parallel(n, s); },
                  any_count, seeds)
        .function("rejection_sample",
                  [](double a, double b, double m, std::uint64_t want, std::uint64_t s,
                     std::uint64_t trials) {
                      const std::function<double(double)> uniform = [](double) { return 0.5; };
                      return rejection_sample(uniform, a, b, m, want, s, trials)
                          .transform([](const Doubles& v) { return v.size(); });
                  },
                  wild, wild, wild, counts, seeds, any_count)
        .function("sample_mean", [](const Doubles& d) { return sample_mean(d); },
                  fuzz::vectors_of(wild, 0, 10))
        .function("sample_variance",
                  [](const Doubles& d, std::int64_t s) { return sample_variance(d, s != 0); },
                  fuzz::vectors_of(wild, 0, 10), fuzz::integers(0, 1))
        .law("constant", constant_law, fuzz::reals(-100.0, 100.0), fuzz::reals(-1000.0, 1000.0),
             fuzz::reals(0.0, 1000.0), fuzz::integers(1, 50000), seeds)
        .law("pi", pi_law, fuzz::one_of(std::vector<std::uint64_t>{1, 100, 20000, 50000}), seeds)
        .law("rejection", rejection_law, fuzz::reals(-50.0, 50.0), fuzz::reals(0.0, 50.0),
             fuzz::reals(0.1, 5.0), fuzz::integers(0, 2000), seeds)
        .law("moments", moments_law, fuzz::vectors_of(fuzz::reals(-1000.0, 1000.0), 0, 20),
             fuzz::integers(0, 1))
        .run();
}
