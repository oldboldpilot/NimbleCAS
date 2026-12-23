// Fuzz tests for nimblecas.port.linear_solver (Code Policy Rule 76): what every implementation owes, tested on the one that
// service<ILinearSolver>() finds.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.linear_solver;
import nimblecas.fuzz;

using namespace nimblecas;
using ports::ILinearSolver;
using ports::LinearSolution;

namespace {

auto solve(std::span<const double> a, std::span<const double> b) -> Result<LinearSolution> {
    return service<ILinearSolver>().and_then([&](const std::shared_ptr<ILinearSolver>& s) { return s->solve(a, b); });
}

// a x = b for a chosen x, and an a whose diagonal dominates, so that x is determined well.
auto finds(const std::vector<double>& x, const std::vector<double>& elements, double unit) -> fuzz::Verdict {
    const std::size_t n = x.size();
    std::vector<double> a;
    std::vector<double> b;
    for (std::size_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            const double element = elements.at((3 * i + 5 * j) % elements.size()) + (i == j ? 6.0 * static_cast<double>(n) : 0.0);
            a.push_back(unit * element);
            sum += a.back() * x.at(j);
        }
        b.push_back(sum);
    }
    const auto off = [&](const std::vector<double>& found) {
        return std::transform_reduce(found.begin(), found.end(), x.begin(), 0.0, [](double m, double v) { return std::max(m, v); },
                                     [](double u, double v) { return std::abs(u - v); });
    };
    const auto distance = solve(a, b).and_then(&LinearSolution::unless_singular).transform(off);
    return distance.value_or(1.0) <= 1e-13 * static_cast<double>(n) ? fuzz::pass() : fuzz::Verdict{"not the solution"};
}
// The last row is a combination of the others, which are far from depending on each other: singular, exactly or up to
// rounding.
auto refuses(const std::vector<double>& elements, std::int64_t order) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(order);
    std::vector<double> a;
    for (std::size_t i = 0; i < n * (n - 1); ++i) {
        const bool diagonal = i % (n + 1) == 0;
        a.push_back(elements.at(i % elements.size()) + (diagonal ? 6.0 * static_cast<double>(n) : 0.0));
    }
    std::vector<double> last(n, 0.0);
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const auto row = std::span<const double>{a}.subspan(i * n, n);
        std::ranges::transform(last, row, last.begin(), [i](double s, double v) { return s + v / static_cast<double>(i + 2); });
    }
    a.append_range(last);
    const auto x = solve(a, std::vector<double>(n, 1.0)).and_then(&LinearSolution::unless_singular);
    return x == std::unexpected(MathError::domain_error) ? fuzz::pass() : fuzz::Verdict{"solved a singular system"};
}
// Any numbers in any sizes: a finite solution of the right length, or an error.
auto contract(const std::vector<double>& a, const std::vector<double>& b) -> fuzz::Verdict {
    const bool fits = !b.empty() && a.size() == b.size() * b.size();
    const auto sound = solve(a, b).transform([&](const LinearSolution& s) {
        return fits && s.x.size() == b.size() && std::ranges::all_of(s.x, [](double v) { return std::isfinite(v); }) && s.smallest_pivot > 0.0;
    });
    return sound.value_or(true) ? fuzz::pass() : fuzz::Verdict{"not a solution"};
}

}  // namespace

auto main() -> int {
    using fuzz::reals;
    using fuzz::vectors_of;
    const auto elements = vectors_of(reals(-5.0, 5.0), 1, 40);
    return fuzz::Suite("fuzz: nimblecas.port.linear_solver", 300)
        .function("ILinearSolver::solve", finds, vectors_of(reals(-1.0, 1.0), 1, 20), elements, fuzz::magnitudes(-100.0, 100.0))
        .function("LinearSolution::unless_singular", refuses, elements, fuzz::integers(2, 15))
        .law("contract", contract, vectors_of(fuzz::any_real(), 0, 9), vectors_of(fuzz::any_real(), 0, 3))
        .run();
}
