// Fuzz tests for nimblecas.stationary (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The matrix is drawn with a known solution. Diagonal dominance guarantees that Jacobi and
// Gauss-Seidel converge; symmetry with it guarantees that SOR does for every 0 < omega < 2.

import std;
import nimblecas.core;
import nimblecas.stationary;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

struct System {
    SparseRows a;
    std::vector<double> b;
    std::vector<double> solution;
};
// Symmetric, with each diagonal entry `excess` above the sum of the others in its row.
auto draw(std::uint64_t seed, std::int64_t size, double excess) -> System {
    fuzz::Source source(seed);
    const auto n = static_cast<std::size_t>(size);
    System s{{std::vector<std::vector<SparseRows::Entry>>(n)}, std::vector<double>(n, 0.0), {}};
    std::vector<double> weight(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        s.solution.push_back(20.0 * source.unit() - 10.0);
        for (std::size_t j = 0; j < i; ++j) {
            if (source.chance(0.5)) {
                const double v = 2.0 * source.unit() - 1.0;
                s.a.rows[i].push_back({j, v});
                s.a.rows[j].push_back({i, v});
                weight[i] += std::abs(v);
                weight[j] += std::abs(v);
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        // In two parts: repeated entries add up.
        s.a.rows[i].push_back({i, weight[i]});
        s.a.rows[i].push_back({i, excess});
        for (const auto& [column, value] : s.a.rows[i]) {
            s.b[i] += value * s.solution[column];
        }
    }
    return s;
}
// For a dominant matrix the error is at most the residual divided by the excess.
auto right(const System& s, const Result<StationaryResult>& r, double excess) -> fuzz::Verdict {
    if (!r) {
        return "did not converge";
    }
    double miss = 0.0;
    for (const auto [x, y] : std::views::zip(r->x, s.solution)) {
        miss = std::max(miss, std::abs(x - y));
    }
    return holds(r->x.size() == s.solution.size() && miss <= 1.01 * r->residual / excess + 1e-11,
                 "not the solution");
}
auto jacobi(std::uint64_t seed, std::int64_t n, double excess, double weight) -> fuzz::Verdict {
    const auto s = draw(seed, n, excess);
    return right(s, jacobi_iteration(s.a, s.b, {}, weight), excess);
}
auto seidel(std::uint64_t seed, std::int64_t n, double excess) -> fuzz::Verdict {
    const auto s = draw(seed, n, excess);
    return right(s, gauss_seidel(s.a, s.b), excess);
}
auto over(std::uint64_t seed, std::int64_t n, double excess, double omega) -> fuzz::Verdict {
    const auto s = draw(seed, n, excess);
    return right(s, sor(s.a, s.b, omega), excess);
}
auto symmetric(std::uint64_t seed, std::int64_t n, double excess, double omega) -> fuzz::Verdict {
    const auto s = draw(seed, n, excess);
    return right(s, ssor(s.a, s.b, omega), excess);
}
// omega satisfies rho^2 omega^2 = 4 (omega - 1), which defines it.
auto best_weight(double rho) -> fuzz::Verdict {
    const auto w = optimal_sor_weight(rho);
    if (!(rho >= 0.0 && rho < 1.0)) {
        return holds(!w && w == std::unexpected(MathError::domain_error), "accepted a bad radius");
    }
    return holds(w && *w >= 1.0 && *w < 2.0 && std::abs(rho * rho * *w * *w - 4.0 * (*w - 1.0)) < 1e-14,
                 "not the root of its equation");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.stationary", 1000)
        .function("jacobi_iteration", jacobi, seeds, integers(1, 12), reals(0.1, 5.0), reals(0.2, 1.0))
        .function("gauss_seidel", seidel, seeds, integers(1, 12), reals(0.1, 5.0))
        .function("sor", over, seeds, integers(1, 12), reals(0.1, 5.0), reals(0.1, 1.9))
        .function("ssor", symmetric, seeds, integers(1, 12), reals(0.1, 5.0), reals(0.1, 1.9))
        .function("optimal_sor_weight", best_weight, fuzz::mixed(reals(0.0, 1.0), fuzz::any_real(), 0.3))
        .run();
}
