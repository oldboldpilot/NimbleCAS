// The iterations of nimblecas.stationary.
// @author Olumuyiwa Oluwasanmi

module nimblecas.stationary;

import std;
import nimblecas.core;

namespace nimblecas {

namespace {

auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
auto max_norm(std::span<const double> v) -> double {
    return std::ranges::fold_left(v, 0.0, [](double m, double x) { return std::max(m, std::abs(x)); });
}
auto dot(const std::vector<SparseRows::Entry>& row, std::span<const double> x) -> double {
    double sum = 0.0;
    for (const auto& [column, value] : row) {
        sum += value * x[column];
    }
    return sum;
}

// The diagonal, or why the system is refused.
auto checked_diagonal(const SparseRows& a, std::span<const double> b, const StationaryOptions& options)
    -> Result<std::vector<double>> {
    const std::size_t n = a.rows.size();
    if (b.size() != n || !finite(b) || !(options.tolerance >= 0.0) || !finite(options.start) ||
        (!options.start.empty() && options.start.size() != n)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> diagonal(n, 0.0);
    for (const auto [d, row, i] : std::views::zip(diagonal, a.rows, std::views::iota(std::size_t{0}))) {
        for (const auto& [column, value] : row) {
            if (column >= n || !std::isfinite(value)) {
                return make_error<std::vector<double>>(MathError::domain_error);
            }
            d += column == i ? value : 0.0;
        }
    }
    if (std::ranges::contains(diagonal, 0.0)) {
        return make_error<std::vector<double>>(MathError::division_by_zero);
    }
    return diagonal;
}

// Repeats `sweep(x, diagonal)` until the true residual is small.
template <class Sweep>
auto iterate(const SparseRows& a, std::span<const double> b, const StationaryOptions& options,
             const Sweep& sweep) -> Result<StationaryResult> {
    return checked_diagonal(a, b, options).and_then([&](const auto& diagonal) -> Result<StationaryResult> {
        StationaryResult r{options.start, 0, 0.0};
        r.x.resize(b.size(), 0.0);
        const double target = options.tolerance * max_norm(b);
        while (true) {
            r.residual = 0.0;
            for (const auto [row, value] : std::views::zip(a.rows, b)) {
                const double miss = std::abs(value - dot(row, r.x));
                // Written so that NaN counts as a failure.
                r.residual = miss <= r.residual ? r.residual : miss;
            }
            if (r.residual <= target) {
                return std::move(r);
            }
            if (r.iterations == options.max_iterations || !std::isfinite(r.residual)) {
                return make_error<StationaryResult>(MathError::not_converged);
            }
            sweep(r.x, diagonal);
            ++r.iterations;
        }
    });
}

auto valid_weight(double omega) -> bool { return omega > 0.0 && omega < 2.0; }

// One pass over the unknowns in the order of `indices`.
template <class Indices>
auto relax(const SparseRows& a, std::span<const double> b, double omega, std::vector<double>& x,
           const std::vector<double>& diagonal, const Indices& indices) -> void {
    for (const std::size_t i : indices) {
        x[i] += omega * (b[i] - dot(a.rows[i], x)) / diagonal[i];
    }
}

}  // namespace

auto jacobi_iteration(const SparseRows& a, std::span<const double> b, const StationaryOptions& options,
                      double weight) -> Result<StationaryResult> {
    if (!(weight > 0.0 && weight <= 1.0)) {
        return make_error<StationaryResult>(MathError::domain_error);
    }
    return iterate(a, b, options, [&](std::vector<double>& x, const std::vector<double>& diagonal) {
        std::vector<double> next = x;
        for (const auto [value, row, right, d] : std::views::zip(next, a.rows, b, diagonal)) {
            value += weight * (right - dot(row, x)) / d;
        }
        x = std::move(next);
    });
}

auto sor(const SparseRows& a, std::span<const double> b, double omega, const StationaryOptions& options)
    -> Result<StationaryResult> {
    if (!valid_weight(omega)) {
        return make_error<StationaryResult>(MathError::domain_error);
    }
    return iterate(a, b, options, [&](std::vector<double>& x, const std::vector<double>& diagonal) {
        relax(a, b, omega, x, diagonal, std::views::iota(std::size_t{0}, x.size()));
    });
}
auto gauss_seidel(const SparseRows& a, std::span<const double> b, const StationaryOptions& options)
    -> Result<StationaryResult> {
    return sor(a, b, 1.0, options);
}
auto ssor(const SparseRows& a, std::span<const double> b, double omega, const StationaryOptions& options)
    -> Result<StationaryResult> {
    if (!valid_weight(omega)) {
        return make_error<StationaryResult>(MathError::domain_error);
    }
    return iterate(a, b, options, [&](std::vector<double>& x, const std::vector<double>& diagonal) {
        const auto forward = std::views::iota(std::size_t{0}, x.size());
        relax(a, b, omega, x, diagonal, forward);
        relax(a, b, omega, x, diagonal, forward | std::views::reverse);
    });
}

auto optimal_sor_weight(double rho) -> Result<double> {
    if (!(rho >= 0.0 && rho < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    return 2.0 / (1.0 + std::sqrt((1.0 - rho) * (1.0 + rho)));
}

}  // namespace nimblecas
