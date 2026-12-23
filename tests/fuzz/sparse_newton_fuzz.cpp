// Fuzz tests for nimblecas.sparse_newton (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Quadratic systems on drawn patterns: the pattern and the Jacobian are known, and so is a zero.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.sparse_newton;
import nimblecas.stationary;

using namespace nimblecas;

namespace {

using In = std::span<const double>;
using Out = std::span<double>;

// Row i uses the columns j where a drawn number says so, with the coefficient 1 + (i + 2 j) mod 5.
struct System {
    SparsityPattern pattern;
    std::vector<double> zero;
};
auto coefficient(std::size_t i, std::size_t j) -> double { return static_cast<double>(1 + (i + 2 * j) % 5); }
auto drawn_system(const std::vector<std::int64_t>& bits, std::size_t rows, std::size_t columns, bool diagonal) -> System {
    System s;
    for (std::size_t i = 0; i < rows; ++i) {
        s.pattern.emplace_back();
        for (std::size_t j = 0; j < columns; ++j) {
            if (bits.at((i * columns + j) % bits.size()) == 0 || (diagonal && i == j)) {
                s.pattern.back().push_back(j);
            }
        }
    }
    for (std::size_t j = 0; j < columns; ++j) {
        s.zero.push_back(static_cast<double>(j % 7) * 0.25 - 0.5);
    }
    return s;
}
// f_i = sum of c_ij g(x_j) with g = x^2 / 2 + 3 x; with `heavy` the diagonal outweighs the rest of its row.
auto value_of(const System& s, In x, Out f, bool heavy) -> void {
    for (const auto& [i, row] : s.pattern | std::views::enumerate) {
        const auto k = static_cast<std::size_t>(i);
        double sum = 0.0;
        for (const std::size_t j : row) {
            const double weight = heavy && j == k ? 10.0 * static_cast<double>(row.size()) : 1.0;
            sum += weight * coefficient(k, j) * (0.5 * x[j] * x[j] + 3.0 * x[j]);
        }
        f[k] = sum;
    }
}

auto jacobian(const std::vector<std::int64_t>& bits, std::int64_t rows, std::int64_t columns) -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(rows);
    const auto n = static_cast<std::size_t>(columns);
    const System s = drawn_system(bits, m, n, false);
    std::size_t calls = 0;
    const SparseField f = [&](In x, Out fx) -> Result<void> {
        ++calls;
        value_of(s, x, fx, false);
        return {};
    };
    if (find_pattern(f, s.zero, m) != Result<SparsityPattern>{s.pattern}) {
        return "another pattern";
    }
    const auto j = SparseJacobian::make(s.pattern, n);
    if (!j) {
        return "refused";
    }
    const std::size_t widest = std::ranges::max(s.pattern | std::views::transform([](const auto& row) { return row.size(); }));
    if (j->groups() < widest || j->groups() > n) {
        return "too few or too many groups";
    }
    std::vector<double> fx(m);
    value_of(s, s.zero, fx, false);
    calls = 0;
    const auto a = j->evaluate(f, s.zero, fx, 1.0);
    if (!a || calls != j->groups()) {
        return "refused, or another number of calls";
    }
    for (const auto& [i, row] : a->rows | std::views::enumerate) {
        for (const auto& [column, value] : row) {
            const double expected = coefficient(static_cast<std::size_t>(i), column) * (s.zero.at(column) + 3.0);
            if (std::abs(value - expected) > 1e-5) {
                return std::format("{} instead of {}", value, expected);
            }
        }
    }
    return fuzz::pass();
}
auto zero(const std::vector<std::int64_t>& bits, std::int64_t size, double off) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(size);
    const System s = drawn_system(bits, n, n, true);
    std::vector<double> right(n);
    value_of(s, s.zero, right, true);
    const SparseField f = [&](In x, Out fx) -> Result<void> {
        value_of(s, x, fx, true);
        for (auto [v, r] : std::views::zip(fx, right)) {
            v -= r;
        }
        return {};
    };
    std::vector<double> start = s.zero;
    for (double& v : start) {
        v += off;
    }
    const auto r = solve_sparse_newton(f, start, s.pattern, {});
    if (!r) {
        return "refused";
    }
    for (const auto [x, expected] : std::views::zip(r->x, s.zero)) {
        if (std::abs(x - expected) > r->error + 1e-13) {
            return std::format("{} instead of {}, error {}", x, expected, r->error);
        }
    }
    return fuzz::pass();
}
auto band(std::int64_t size, std::int64_t below, std::int64_t above) -> fuzz::Verdict {
    const auto p = banded_pattern(static_cast<std::size_t>(size), static_cast<std::size_t>(below), static_cast<std::size_t>(above));
    if (size == 0) {
        return p ? fuzz::Verdict{"an empty band"} : fuzz::pass();
    }
    if (!p || p->size() != static_cast<std::size_t>(size)) {
        return "refused";
    }
    for (std::int64_t i = 0; i < size; ++i) {
        std::vector<std::size_t> expected;
        for (std::int64_t j = std::max<std::int64_t>(0, i - below); j < std::min(size, i + above + 1); ++j) {
            expected.push_back(static_cast<std::size_t>(j));
        }
        if (p->at(static_cast<std::size_t>(i)) != expected) {
            return "a wrong row";
        }
    }
    const auto groups = SparseJacobian::make(*p, static_cast<std::size_t>(size))->groups();
    return groups == static_cast<std::size_t>(std::min(size, below + above + 1)) ? fuzz::pass() : fuzz::Verdict{"not the least number of groups"};
}
auto contract(const std::vector<double>& start, double tolerance, double typical, double c) -> fuzz::Verdict {
    const SparseField f = [&](In x, Out fx) -> Result<void> {
        for (const auto [i, v] : x | std::views::enumerate) {
            fx[static_cast<std::size_t>(i)] = v * v * v - c * v + x.front();
        }
        return {};
    };
    const auto pattern = find_pattern(f, start, start.size());
    if (!pattern) {
        return fuzz::pass();
    }
    const auto r = solve_sparse_newton(f, start, *pattern, {.tolerance = tolerance, .typical = typical});
    return !r || std::ranges::all_of(r->x, [](double v) { return std::isfinite(v); }) ? fuzz::pass() : fuzz::Verdict{"not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::vectors_of;
    const auto bits = vectors_of(integers(0, 3), 1, 60);
    return fuzz::Suite("fuzz: nimblecas.sparse_newton", 300)
        .law("jacobian", jacobian, bits, integers(1, 20), integers(1, 20))
        .law("zero", zero, bits, integers(1, 30), fuzz::reals(-0.5, 0.5))
        .law("band", band, integers(0, 30), integers(0, 40), integers(0, 40))
        .law("contract", contract, vectors_of(fuzz::any_real(), 0, 4), fuzz::any_real(), fuzz::any_real(), fuzz::any_real())
        .excluded("banded_pattern", "band")
        .excluded("find_pattern", "jacobian, contract")
        .excluded("solve_sparse_newton", "zero, contract")
        .run();
}
