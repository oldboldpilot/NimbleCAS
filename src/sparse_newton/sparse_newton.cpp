// Groups of columns, differences, and the damped iteration.
// @author Olumuyiwa Oluwasanmi

module nimblecas.sparse_newton;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.sparse_solvers;
import nimblecas.stationary;

namespace nimblecas {

namespace {

auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
auto largest(std::span<const double> x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
}
auto length(std::span<const double> x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double m, double v) { return std::hypot(m, v); });
}

}  // namespace

auto banded_pattern(std::size_t n, std::size_t below, std::size_t above) -> Result<SparsityPattern> {
    if (n == 0) {
        return make_error<SparsityPattern>(MathError::domain_error);
    }
    SparsityPattern pattern;
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t last = above < n - i ? i + above + 1 : n;
        pattern.push_back(std::views::iota(i - std::min(i, below), last) | std::ranges::to<std::vector>());
    }
    return pattern;
}

auto find_pattern(const SparseField& f, std::span<const double> x, std::size_t rows) -> Result<SparsityPattern> {
    std::vector<double> values(rows);
    if (rows == 0 || x.empty() || !finite(x)) {
        return make_error<SparsityPattern>(MathError::domain_error);
    }
    SparsityPattern pattern(rows);
    std::vector<double> probe(x.begin(), x.end());
    return f(x, values).and_then([&] { return finite(values) ? Result<void>{} : make_error<void>(MathError::domain_error); }).and_then([&] { return try_for_each(probe | std::views::enumerate, [&](const auto entry) -> Result<void> {
        const auto [j, v] = entry;
        const double kept = std::exchange(v, std::numeric_limits<double>::quiet_NaN());
        const auto done = f(probe, values);
        v = kept;
        return done.transform([&] {
            for (auto [row, value] : std::views::zip(pattern, values)) {
                if (!std::isfinite(value)) {
                    row.push_back(static_cast<std::size_t>(j));
                }
            }
        });
    }); }).and_then([&]() -> Result<SparsityPattern> { return std::move(pattern); });
}

auto SparseJacobian::make(SparsityPattern pattern, std::size_t columns) -> Result<SparseJacobian> {
    const auto ordered = [columns](const std::vector<std::size_t>& row) {
        return (row.empty() || row.back() < columns) && std::ranges::adjacent_find(row, std::greater_equal{}) == row.end();
    };
    if (pattern.empty() || columns == 0 || !std::ranges::all_of(pattern, ordered)) {
        return make_error<SparseJacobian>(MathError::domain_error);
    }
    SparseJacobian j;
    std::vector<std::vector<std::size_t>> rows_of(columns);
    for (const auto [i, row] : pattern | std::views::enumerate) {
        for (const std::size_t column : row) {
            rows_of[column].push_back(static_cast<std::size_t>(i));
        }
    }
    // Each column into the first group that has no column in common with its rows. The columns that share a row
    // are met through the rows, so the work is that of the products of their lengths.
    j.group_of_.assign(columns, columns);
    std::vector<std::size_t> taken_by;  // for each group the last column that it was closed to, plus 1
    for (std::size_t column = 0; column < columns; ++column) {
        for (const std::size_t i : rows_of[column]) {
            for (const std::size_t other : pattern[i]) {
                if (j.group_of_[other] < columns) {
                    taken_by[j.group_of_[other]] = column + 1;
                }
            }
        }
        const auto open = std::ranges::find_if(taken_by, [column](std::size_t by) { return by != column + 1; });
        const auto group = static_cast<std::size_t>(open - taken_by.begin());
        if (open == taken_by.end()) {
            taken_by.push_back(0);
            j.groups_.emplace_back();
        }
        j.group_of_[column] = group;
        j.groups_[group].push_back(column);
    }
    j.pattern_ = std::move(pattern);
    j.columns_ = columns;
    return j;
}

auto SparseJacobian::evaluate(const SparseField& f, std::span<const double> x, std::span<const double> fx, double typical) const
    -> Result<SparseRows> {
    if (x.size() != columns_ || fx.size() != pattern_.size() || !finite(x) || !finite(fx) || !(typical > 0.0 && std::isfinite(typical))) {
        return make_error<SparseRows>(MathError::domain_error);
    }
    std::vector<double> steps;
    std::vector<double> moved(x.begin(), x.end());
    for (const double v : x) {
        // Exactly the difference of two doubles.
        const double there = v + std::copysign(1.5e-8 * std::max(std::abs(v), typical), v);
        steps.push_back(there - v);
    }
    std::vector<std::vector<double>> values;
    return try_for_each(groups_, [&](const auto& group) -> Result<void> {
        for (const std::size_t j : group) {
            moved[j] = x[j] + steps[j];
        }
        values.emplace_back(fx.size());
        const auto done = f(moved, values.back());
        for (const std::size_t j : group) {
            moved[j] = x[j];
        }
        return done.and_then([&]() -> Result<void> {
            if (!finite(values.back())) {
                return make_error<void>(MathError::domain_error);
            }
            return {};
        });
    }).and_then([&]() -> Result<SparseRows> {
        SparseRows a;
        for (const auto [i, row] : pattern_ | std::views::enumerate) {
            const auto k = static_cast<std::size_t>(i);
            a.rows.push_back(row | std::views::transform([&](std::size_t j) {
                                 return SparseRows::Entry{j, (values[group_of_[j]][k] - fx[k]) / steps[j]};
                             }) |
                             std::ranges::to<std::vector>());
        }
        return std::move(a);
    });
}

auto solve_sparse_newton(const SparseField& f, std::span<const double> start, const SparsityPattern& pattern, const SparseNewtonOptions& options)
    -> Result<SparseNewtonResult> {
    using Answer = Result<SparseNewtonResult>;
    const std::size_t n = start.size();
    if (n == 0 || pattern.size() != n || !finite(start) || !(options.tolerance > 0.0) || !(options.typical > 0.0)) {
        return Answer{std::unexpect, MathError::domain_error};
    }
    const auto differences = SparseJacobian::make(pattern, n);
    if (!differences) {
        return Answer{std::unexpect, differences.error()};
    }
    SparseNewtonResult s{.x = std::vector<double>(start.begin(), start.end())};
    std::vector<double> fx(n);
    ++s.evaluations;
    if (const auto done = f(s.x, fx); !done || !finite(fx)) {
        return Answer{std::unexpect, done ? MathError::domain_error : done.error()};
    }
    for (; s.iterations < options.max_iterations; ++s.iterations) {
        const auto jacobian = options.jacobian ? options.jacobian(s.x) : differences->evaluate(f, s.x, fx, options.typical);
        s.evaluations += options.jacobian ? 0 : differences->groups();
        const auto step = jacobian.and_then([](const SparseRows& a) { return SparseLu::factorize(a); }).and_then([&](const SparseLu& lu) {
            return lu.solve(fx);
        });
        if (!step) {
            return Answer{std::unexpect, step.error()};
        }
        const double size = largest(*step);
        const double limit = options.tolerance * std::max(largest(s.x), options.typical);
        s.residual = largest(fx);
        if (size <= limit) {
            s.error = size;
            return s;
        }
        const double here = length(fx);
        double part = 1.0;
        std::vector<double> next(n);
        std::vector<double> value(n);
        bool falls = false;
        for (int halving = 0; halving < 40 && !falls; ++halving, part *= 0.5) {
            std::ranges::transform(s.x, *step, next.begin(), [part](double x, double d) { return x - part * d; });
            ++s.evaluations;
            falls = f(next, value).has_value() && finite(value) && length(value) <= (1.0 - 1e-4 * part) * here;
        }
        if (!falls) {
            return Answer{std::unexpect, MathError::not_converged};
        }
        s.x = std::move(next);
        fx = std::move(value);
    }
    return Answer{std::unexpect, MathError::not_converged};
}

}  // namespace nimblecas
