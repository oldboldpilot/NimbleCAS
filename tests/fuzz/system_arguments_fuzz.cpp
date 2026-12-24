// Fuzz tests for nimblecas.system_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A transfer function is the same after it was written, and as an expression in s.

import std;
import nimblecas.core;
import nimblecas.linear_systems;
import nimblecas.library;
import nimblecas.system_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"num", "den", "dt", "delay", "1/(s + 1)", "s", "1/x", "sin(s)", "(s + 1)/(s^2 + 1)", "0", "1/(s - s)", "1/(s + pi)"});

auto rows_of(fuzz::Source& s) -> std::vector<std::vector<double>> {
    const std::size_t columns = 1 + s.below(4);
    std::vector<std::vector<double>> rows(1 + s.below(4), std::vector<double>(columns));
    for (double& v : rows | std::views::join) {
        v = (s.unit() - 0.5) * (s.chance(0.2) ? 1e200 : 10.0);
    }
    return rows;
}

auto same(const lti::TransferFunction& a, const lti::TransferFunction& b) -> bool {
    return a.num == b.num && a.den == b.den && a.dt == b.dt && a.delay == b.delay;
}
auto matrices(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    return lti::from_rows(rows_of(s))
        .transform([](const lti::RealMatrix& m) {
            return Conversion<lti::RealMatrix>::from(read_again(Conversion<lti::RealMatrix>::to(m))) == m ? fuzz::pass() : fuzz::Verdict{"another matrix"};
        })
        .value_or("no matrix");
}
auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    std::vector<int> fourths(1 + s.below(4));
    std::ranges::generate(fourths, [&] { return static_cast<int>(s.below(19)) - 9; });
    fourths.back() = 4;
    std::string text;
    std::vector<double> den;
    for (const int c : fourths) {
        text += std::format("{}({}/4)*s^{}", den.empty() ? "" : " + ", c, den.size());
        den.push_back(c / 4.0);
    }
    const auto system = lti::make_transfer({1.0}, den);
    const auto read = system.transform([](const auto& g) { return Conversion<lti::TransferFunction>::from(read_again(Conversion<lti::TransferFunction>::to(g))); }).value_or(std::nullopt);
    const auto written = Conversion<lti::TransferFunction>::from(Library{}.evaluate("1/(" + text + ")").value_or(Value{}));
    if (!read || read->num != std::vector{1.0} || read->den != den || !written || written->den.size() != den.size()) {
        return "a transfer function: " + text;
    }
    // Both sides may have a common factor.
    const bool equal = std::ranges::equal(written->den, den, [&](double a, double b) { return std::abs(a / written->num.front() - b) <= 1e-12; });
    return equal ? fuzz::pass() : fuzz::Verdict{"as an expression: " + text};
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<lti::TransferFunction>(seed, kWords, same); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.system_arguments", 600)
        .law("reads_back", reads_back, seeds)
        .law("matrices", matrices, seeds)
        .law("anything", anything, seeds)
        .run();
}
