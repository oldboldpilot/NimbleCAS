// Fuzz tests for nimblecas.matsubara_sums (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The exact sums have the values of nimblecas.spectral_green for random poles, which that module checks against the definition.

import std;
import nimblecas.core;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.matsubara_sums;
import nimblecas.railway;
import nimblecas.spectral_green;
import nimblecas.symbolic;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }

auto same_values(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Statistics kind = s.below(2) == 0 ? Statistics::fermi : Statistics::bose;
    const double temperature = 0.4 + unit(s);
    const double tau = (0.05 + 0.9 * unit(s)) / temperature;
    std::unordered_map<std::string, double> numbers{{"T", temperature}, {"tau", tau}};
    std::vector<SymbolicPole> exact;
    std::vector<GreenPole> poles;
    const std::uint64_t count = 1 + s.below(3);
    for (const std::uint64_t i : std::views::iota(std::uint64_t{0}, count)) {
        const double energy = (0.3 + unit(s)) * (s.below(2) == 0 ? -1 : 1);
        const double weight = 2 * unit(s) - 1;
        const int order = 1 + static_cast<int>(s.below(4));
        numbers.emplace(std::format("e{}", i), energy);
        numbers.emplace(std::format("c{}", i), weight);
        exact.push_back({.energy = Expr::symbol(std::format("e{}", i)), .weight = Expr::symbol(std::format("c{}", i)), .order = order});
        poles.push_back({.energy = energy, .weight = weight, .order = order});
    }
    const auto number = [&](const Expr& e) { return eval_double(e, numbers); };
    const Expr t = Expr::symbol("T");
    return zip_results(matsubara_sum_exact(exact, kind, t).and_then(number), matsubara_time_exact(exact, kind, t, Expr::symbol("tau")).and_then(number), matsubara_sum(poles, kind, temperature), matsubara_time(poles, kind, temperature, tau))
        .transform(unpacked([](double sum, double time, std::complex<double> a, std::complex<double> b) {
            const bool same = std::abs(sum - a) <= 1e-9 * (1 + std::abs(a)) && std::abs(time - b) <= 1e-9 * (1 + std::abs(b));
            return same ? fuzz::pass() : fuzz::Verdict{std::format("{} and {}, {} and {}", sum, a.real(), time, b.real())};
        }))
        .value_or(fuzz::Verdict{"no value"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto small = fuzz::integers(-2, 13);
    const auto poles = [](std::int64_t e, std::int64_t order) { return std::vector<SymbolicPole>{{.energy = Expr::integer(e), .order = static_cast<int>(order)}}; };
    return fuzz::Suite("nimblecas.matsubara_sums", 30)
        .function("matsubara_sum_exact", [=](std::int64_t e, std::int64_t order, std::int64_t t) { return matsubara_sum_exact(poles(e, order), Statistics::fermi, Expr::integer(t)); }, small, fuzz::integers(-1, 6), small)
        .function("matsubara_time_exact", [=](std::int64_t e, std::int64_t order, std::int64_t t) { return matsubara_time_exact(poles(e, order), Statistics::bose, Expr::integer(t), Expr::symbol("tau")); }, small, fuzz::integers(-1, 6), small)
        .law("same_values", same_values, seeds)
        .run();
}
