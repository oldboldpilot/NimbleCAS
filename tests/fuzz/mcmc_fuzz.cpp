// Fuzz tests for nimblecas.mcmc.
// @author Olumuyiwa Oluwasanmi
//
// A uniform target gives a chain that stays inside its support and moves by less than a step,
// and the moments are those of the textbook formulas.

import std;
import nimblecas.core;
import nimblecas.mcmc;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Doubles = std::vector<double>;

[[nodiscard]] auto box(double half) -> std::function<double(double)> {
    return [half](double x) {
        return std::abs(x) <= half ? 0.0 : -std::numeric_limits<double>::infinity();
    };
}

auto chain_law(double step, std::int64_t samples, std::int64_t burn, std::int64_t seed,
               std::int64_t chains) -> fuzz::Verdict {
    const auto n = static_cast<std::uint64_t>(samples);
    const auto b = static_cast<std::uint64_t>(burn);
    const auto s = static_cast<std::uint64_t>(seed);
    const auto got = run_parallel_chains(box(1.0), 0.0, step, n, b, s,
                                         static_cast<std::uint64_t>(chains));
    const auto again = run_parallel_chains(box(1.0), 0.0, step, n, b, s, 1);
    if (!got || !again || got->size() != static_cast<std::size_t>(chains)) {
        return "refused";
    }
    if (got->front().chain != again->front().chain) {
        return "the first chain depends on how many there are";
    }
    for (const McmcResult& r : *got) {
        if (r.chain.size() != n || r.proposed != n + b || r.accepted > r.proposed) {
            return "counts";
        }
        double before = r.chain.front();
        for (const double x : r.chain) {
            if (std::abs(x) > 1.0 || std::abs(x - before) > step) {
                return "left the support or jumped";
            }
            before = x;
        }
    }
    return fuzz::pass();
}

auto moments(const Doubles& v) -> fuzz::Verdict {
    const auto mean = chain_mean(v);
    const auto variance = chain_variance(v);
    if (v.empty()) {
        return mean == std::unexpected(MathError::domain_error) &&
                       variance == std::unexpected(MathError::domain_error)
                   ? fuzz::pass()
                   : fuzz::Verdict{"empty"};
    }
    if (!mean || !variance) {
        return "refused";
    }
    double sum = 0.0;
    double squares = 0.0;
    for (const double x : v) {
        sum += x;
        squares += x * x;
    }
    const auto n = static_cast<double>(v.size());
    return std::abs(*mean - sum / n) <= 1e-12 * 100.0 &&
                   std::abs(*variance - (squares / n - (sum / n) * (sum / n))) <= 1e-9
               ? fuzz::pass()
               : fuzz::Verdict{"moments"};
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(
        fuzz::reals(-10.0, 10.0),
        fuzz::one_of(Doubles{0.0, 1e308, -1e308, std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()}),
        0.3);
    const auto counts = fuzz::one_of(std::vector<std::uint64_t>{
        0, 1, 2, 17, std::uint64_t{1} << 27U, std::uint64_t{1} << 62U,
        std::numeric_limits<std::uint64_t>::max()});

    return fuzz::Suite("fuzz: nimblecas.mcmc", 300)
        .function("metropolis_hastings",
                  [](double x, double step, std::uint64_t n, std::uint64_t b) {
                      return metropolis_hastings(box(1.0), x, step, n, b, 7)
                          .transform([](const McmcResult& r) { return r.chain.size(); });
                  },
                  wild, wild, counts, counts)
        .function("run_parallel_chains",
                  [](double step, std::uint64_t n, std::uint64_t b, std::uint64_t chains) {
                      return run_parallel_chains(box(1.0), 0.0, step, n, b, 7, chains)
                          .transform([](const auto& r) { return r.size(); });
                  },
                  wild, counts, counts, counts)
        .function("chain_mean", [](const Doubles& v) { return chain_mean(v); },
                  fuzz::vectors_of(wild, 0, 10))
        .function("chain_variance", [](const Doubles& v) { return chain_variance(v); },
                  fuzz::vectors_of(wild, 0, 10))
        .law("chains", chain_law, fuzz::reals(0.01, 3.0), fuzz::integers(1, 200),
             fuzz::integers(0, 50), fuzz::integers(0, 1'000'000), fuzz::integers(1, 4))
        .law("moments", moments, fuzz::vectors_of(fuzz::reals(-10.0, 10.0), 0, 30))
        .run();
}
