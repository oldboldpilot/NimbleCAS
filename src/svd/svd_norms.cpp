// NimbleCAS svd -- implementation unit: matrix norms from the singular values (BL-002d).
// @author Olumuyiwa Oluwasanmi
//
// Every norm here is a reduction of svd()'s singular values; none computes its own
// decomposition (Code Policy Rule 64, DRY). NUMERIC, accurate to svd()'s tolerance.

module nimblecas.svd;

import std;
import nimblecas.core;

namespace nimblecas {
namespace {

// The singular values of the row-major rows x cols matrix, descending (svd()'s order).
[[nodiscard]] auto singular_values(std::span<const double> a, std::size_t rows, std::size_t cols)
    -> Result<std::vector<double>> {
    auto d = svd(a, rows, cols);
    if (!d) {
        return make_error<std::vector<double>>(d.error());
    }
    return std::move(d->singular_values);
}

[[nodiscard]] auto finite_or_overflow(double v) -> Result<double> {
    if (!std::isfinite(v)) {
        return make_error<double>(MathError::overflow);
    }
    return v;
}

}  // namespace

auto matrix_norm_2(std::span<const double> a, std::size_t rows, std::size_t cols)
    -> Result<double> {
    return schatten_norm(a, rows, cols, std::numeric_limits<double>::infinity());
}

auto nuclear_norm(std::span<const double> a, std::size_t rows, std::size_t cols)
    -> Result<double> {
    return schatten_norm(a, rows, cols, 1.0);
}

auto schatten_norm(std::span<const double> a, std::size_t rows, std::size_t cols, double p)
    -> Result<double> {
    if (std::isnan(p) || p < 1.0) {
        return make_error<double>(MathError::domain_error);
    }
    return singular_values(a, rows, cols).and_then([p](const std::vector<double>& s)
                                                       -> Result<double> {
        if (s.empty()) {
            return 0.0;
        }
        // Descending order: the first value is sigma_max.
        const double smax = s.front();
        if (smax == 0.0 || std::isinf(p)) {
            return smax;
        }
        // Scale by sigma_max so no power overflows or underflows to a wrong total:
        // ||A||_p = sigma_max * (sum (sigma_i / sigma_max)^p)^(1/p).
        double acc = 0.0;
        for (const double si : s) {
            acc += std::pow(si / smax, p);
        }
        return finite_or_overflow(smax * std::pow(acc, 1.0 / p));
    });
}

}  // namespace nimblecas
