// Robust, quantile and penalized regression.
// @author Olumuyiwa Oluwasanmi
module nimblecas.regression;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.rng;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

[[nodiscard]] auto finite_values(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double e) { return std::isfinite(e); });
}

[[nodiscard]] auto dot(std::span<const double> a, std::span<const double> b) -> double {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

[[nodiscard]] auto residuals_of(const RealMatrix& x, std::span<const double> y,
                                std::span<const double> beta) -> Values {
    Values r(y.size());
    for (std::size_t i = 0; i < y.size(); ++i) {
        r[i] = y[i] - dot(x.row(i), beta);
    }
    return r;
}

[[nodiscard]] auto psi_weight(RobustLoss loss, double u, double c) -> double {
    const double a = std::abs(u);
    if (loss == RobustLoss::huber) {
        return a <= c ? 1.0 : c / a;
    }
    const double t = u / c;
    return a < c ? (1.0 - t * t) * (1.0 - t * t) : 0.0;
}

[[nodiscard]] auto psi_slope(RobustLoss loss, double u, double c) -> double {
    if (loss == RobustLoss::huber) {
        return std::abs(u) <= c ? 1.0 : 0.0;
    }
    const double t = u / c;
    return std::abs(u) < c ? (1.0 - t * t) * (1.0 - 5.0 * t * t) : 0.0;
}

// Median absolute residual about zero, scaled to the standard deviation of a normal.
[[nodiscard]] auto mad_scale(std::span<const double> r, double size_of_data) -> Result<double> {
    Values a(r.size());
    std::ranges::transform(r, a.begin(), [](double e) { return std::abs(e); });
    const auto m = sample_median(a);
    if (!m) {
        return make_error<double>(MathError::overflow);
    }
    if (!(*m > 1e-13 * size_of_data)) {
        return make_error<double>(MathError::undefined_value);
    }
    return *m / 0.6744897501960817;
}

struct Estimate {
    Values beta;
    Values weights;
    double scale{};
    int iterations{};
};

[[nodiscard]] auto reweight(const RealMatrix& x, std::span<const double> y, RobustLoss loss,
                            double c, Values beta) -> Result<Estimate> {
    double data_size = 0.0;
    for (const double v : y) {
        data_size = std::max(data_size, std::abs(v));
    }
    Estimate e{std::move(beta), Values(y.size(), 1.0)};
    return try_find_first(std::views::iota(1, 2000 + 1), [&](int iteration) -> Result<std::optional<Estimate>> {
        const Values r = residuals_of(x, y, e.beta);
        return mad_scale(r, data_size).and_then([&](const auto& scale) -> Result<std::optional<Estimate>> {
            RealMatrix a = x;
            Values b(y.size());
            for (std::size_t i = 0; i < y.size(); ++i) {
                e.weights[i] = psi_weight(loss, r[i] / scale, c);
                const double root = std::sqrt(e.weights[i]);
                for (double& v : a.row(i)) {
                    v *= root;
                }
                b[i] = root * r[i];
            }
            const auto step = householder_least_squares(a, b);
            if (!step) {
                return make_error<std::optional<Estimate>>(iteration == 1 ? step.error() : MathError::not_converged);
            }
            double size = 0.0;
            for (std::size_t j = 0; j < e.beta.size(); ++j) {
                e.beta[j] += step->coefficients[j];
                size = std::max(size, std::abs(step->coefficients[j]) /
                                          (std::sqrt(step->unscaled_covariance.at(j, j)) * scale));
            }
            e.scale = scale;
            e.iterations = iteration;
            if (size <= 1e-10) {
                return std::move(e);
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<Estimate> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<Estimate>(MathError::not_converged);
    });
}

// Solves a square system by elimination with partial pivoting; nullopt when singular.
[[nodiscard]] auto solve_square(RealMatrix a, Values b) -> std::optional<Values> {
    const std::size_t n = a.rows();
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    double size = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (const double v : a.row(i)) {
            size = std::max(size, std::abs(v));
        }
    }
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t best = k;
        for (std::size_t r = k + 1; r < n; ++r) {
            if (std::abs(a.at(order[r], k)) > std::abs(a.at(order[best], k))) {
                best = r;
            }
        }
        std::swap(order[k], order[best]);
        const double pivot = a.at(order[k], k);
        if (!(std::abs(pivot) > 1e-13 * size)) {
            return std::nullopt;
        }
        for (std::size_t r = k + 1; r < n; ++r) {
            const double f = a.at(order[r], k) / pivot;
            const auto row = a.row(order[r]);
            const auto lead = a.row(order[k]);
            for (std::size_t j = k; j < n; ++j) {
                row[j] -= f * lead[j];
            }
            b[order[r]] -= f * b[order[k]];
        }
    }
    Values out(n, 0.0);
    for (std::size_t i = n; i-- > 0;) {
        const auto row = a.row(order[i]);
        double s = b[order[i]];
        for (std::size_t j = i + 1; j < n; ++j) {
            s -= row[j] * out[j];
        }
        out[i] = s / row[i];
    }
    return out;
}

// p rows of x that are linearly independent, preferring those nearest the least squares fit.
[[nodiscard]] auto starting_basis(const RealMatrix& x, std::span<const double> residual)
    -> std::vector<std::size_t> {
    const std::size_t p = x.cols();
    std::vector<std::size_t> order(x.rows());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::stable_sort(order, {}, [&](std::size_t i) { return std::abs(residual[i]); });
    std::vector<std::size_t> basis;
    std::vector<Values> q;
    for (const std::size_t i : order) {
        Values v(x.row(i).begin(), x.row(i).end());
        const double whole = std::sqrt(dot(v, v));
        for (const Values& u : q) {
            const double f = dot(u, v);
            for (std::size_t j = 0; j < p; ++j) {
                v[j] -= f * u[j];
            }
        }
        const double norm = std::sqrt(dot(v, v));
        if (norm > 1e-9 * whole) {
            for (double& e : v) {
                e /= norm;
            }
            q.push_back(std::move(v));
            basis.push_back(i);
            if (basis.size() == p) {
                break;
            }
        }
    }
    return basis;
}

[[nodiscard]] auto pairs_median(Values& v) -> double {
    return sample_median(v).value_or(std::numeric_limits<double>::quiet_NaN());
}

[[nodiscard]] auto soft_threshold(double z, double t) -> double {
    return z > t ? z - t : (z < -t ? z + t : 0.0);
}

struct Centred {
    RealMatrix columns;  // row j is column j of x, less its mean when an intercept is fitted
    Values y;
    Values means;
    double y_mean{};
};

[[nodiscard]] auto centre(const RealMatrix& x, std::span<const double> y, bool intercept)
    -> Result<Centred> {
    if (x.rows() == 0 || x.cols() == 0 || y.size() != x.rows() || !x.finite() ||
        !finite_values(y)) {
        return make_error<Centred>(MathError::domain_error);
    }
    Centred c{real_transpose(x), Values(y.begin(), y.end()), Values(x.cols(), 0.0)};
    if (intercept) {
        c.y_mean = *real_mean(y);
        for (double& v : c.y) {
            v -= c.y_mean;
        }
        for (std::size_t j = 0; j < x.cols(); ++j) {
            const auto column = c.columns.row(j);
            c.means[j] = *real_mean(column);
            for (double& v : column) {
                v -= c.means[j];
            }
        }
    }
    return c;
}

}  // namespace

auto robust_regression(const RealMatrix& x, std::span<const double> y, RobustLoss loss,
                       double tuning) -> Result<RobustFit> {
    if (x.rows() <= x.cols() || std::isnan(tuning) || std::isinf(tuning)) {
        return make_error<RobustFit>(MathError::domain_error);
    }
    return householder_least_squares(x, y).and_then([&](const auto& ls) -> Result<RobustFit> {
        const double huber_c = tuning > 0.0 && loss == RobustLoss::huber ? tuning : 1.345;
        auto e = reweight(x, y, RobustLoss::huber, huber_c, ls.coefficients);
        const double c = tuning > 0.0 ? tuning : (loss == RobustLoss::huber ? 1.345 : 4.685);
        if (loss == RobustLoss::bisquare && e) {
            e = reweight(x, y, loss, c, e->beta);
        }
        return e.and_then([&](const auto& e) -> Result<RobustFit> {
            const Values r = residuals_of(x, y, e.beta);
            const double n = static_cast<double>(x.rows());
            const double p = static_cast<double>(x.cols());
            double squares = 0.0;
            double mean_slope = 0.0;
            double mean_slope_square = 0.0;
            for (const double v : r) {
                const double u = v / e.scale;
                const double psi = u * psi_weight(loss, u, c);
                const double slope = psi_slope(loss, u, c);
                squares += psi * psi;
                mean_slope += slope / n;
                mean_slope_square += slope * slope / n;
            }
            if (!(mean_slope > 0.0)) {
                return make_error<RobustFit>(MathError::undefined_value);
            }
            const double correction =
                1.0 + p / n * (mean_slope_square - mean_slope * mean_slope) / (mean_slope * mean_slope);
            const double factor = correction * e.scale * std::sqrt(squares / (n - p)) / mean_slope;
            RobustFit fit{e.beta, {}, e.weights, e.scale, e.iterations};
            for (std::size_t j = 0; j < x.cols(); ++j) {
                fit.standard_errors.push_back(factor * std::sqrt(ls.unscaled_covariance.at(j, j)));
            }
            if (!finite_values(fit.coefficients) || !finite_values(fit.standard_errors)) {
                return make_error<RobustFit>(MathError::overflow);
            }
            return std::move(fit);
        });
    });
}

auto quantile_regression(const RealMatrix& x, std::span<const double> y, double tau)
    -> Result<QuantileFit> {
    const std::size_t n = x.rows();
    const std::size_t p = x.cols();
    if (!(tau > 0.0 && tau < 1.0)) {
        return make_error<QuantileFit>(MathError::domain_error);
    }
    return householder_least_squares(x, y).and_then([&](const auto& ls) -> Result<QuantileFit> {
        double data_size = 0.0;
        for (const double v : y) {
            data_size = std::max(data_size, std::abs(v));
        }
        if (data_size == 0.0) {
            data_size = 1.0;  // a zero response still needs its ties broken
        }
        // A tiny fixed perturbation makes every vertex non-degenerate, so the exchange cannot cycle.
        // The solution is then recomputed from the data as given and certified against them.
        Values shifted(y.begin(), y.end());
        for (std::size_t i = 0; i < n; ++i) {
            shifted[i] += 1e-11 * data_size * (uniform_unit(splitmix64(i)) - 0.5);
        }
        std::vector<std::size_t> basis = starting_basis(x, residuals_of(x, y, ls.coefficients));
        if (basis.size() != p) {
            return make_error<QuantileFit>(MathError::domain_error);
        }
        const auto basis_matrix = [&] {
            RealMatrix a(p, p);
            for (std::size_t k = 0; k < p; ++k) {
                std::ranges::copy(x.row(basis[k]), a.row(k).begin());
            }
            return a;
        };
        const auto basis_values = [&](std::span<const double> from) {
            Values b(p);
            for (std::size_t k = 0; k < p; ++k) {
                b[k] = from[basis[k]];
            }
            return b;
        };
        const std::size_t limit = 100 + 20 * (n + p);
        for (std::size_t iteration = 0; iteration < limit; ++iteration) {
            const RealMatrix a = basis_matrix();
            const auto beta = solve_square(a, basis_values(shifted));
            if (!beta) {
                return make_error<QuantileFit>(MathError::not_converged);
            }
            Values r = residuals_of(x, shifted, *beta);
            std::vector<bool> basic(n, false);
            for (const std::size_t i : basis) {
                basic[i] = true;
            }
            Values dual(n, 0.0);
            Values gradient(p, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                if (basic[i]) {
                    continue;
                }
                dual[i] = r[i] < 0.0 ? tau - 1.0 : tau;
                for (std::size_t j = 0; j < p; ++j) {
                    gradient[j] -= dual[i] * x.at(i, j);
                }
            }
            const auto d = solve_square(real_transpose(a), gradient);
            if (!d) {
                return make_error<QuantileFit>(MathError::not_converged);
            }
            std::size_t out = p;
            double violation = 1e-10;
            for (std::size_t k = 0; k < p; ++k) {
                const double v = std::max((*d)[k] - tau, tau - 1.0 - (*d)[k]);
                if (v > violation) {
                    violation = v;
                    out = k;
                }
            }
            std::size_t in = n;
            if (out < p) {
                const double side = (*d)[out] > tau ? 1.0 : -1.0;
                Values unit(p, 0.0);
                unit[out] = -side;
                const auto direction = solve_square(a, unit);
                if (!direction) {
                    return make_error<QuantileFit>(MathError::not_converged);
                }
                double slope = (side > 0.0 ? tau : 1.0 - tau) - side * (*d)[out];
                std::vector<std::tuple<double, double, std::size_t>> breaks;
                for (std::size_t i = 0; i < n; ++i) {
                    if (basic[i]) {
                        continue;
                    }
                    const double rate = dot(x.row(i), *direction);
                    if (rate != 0.0 && r[i] / rate > 0.0) {
                        breaks.emplace_back(r[i] / rate, std::abs(rate), i);
                    }
                }
                std::ranges::sort(breaks);
                for (const auto& [at, rate, i] : breaks) {
                    slope += rate;
                    if (slope >= 0.0) {
                        in = i;
                        break;
                    }
                }
                if (in == n) {
                    return make_error<QuantileFit>(MathError::not_converged);
                }
                basis[out] = in;
                continue;
            }
            // Optimal for the perturbed data. The dual point does not depend on y.
            const auto exact = solve_square(a, basis_values(y));
            if (!exact) {
                return make_error<QuantileFit>(MathError::not_converged);
            }
            for (std::size_t k = 0; k < p; ++k) {
                dual[basis[k]] = std::clamp((*d)[k], tau - 1.0, tau);
            }
            const Values residual = residuals_of(x, y, *exact);
            QuantileFit fit{*exact, 0.0, 0.0, static_cast<int>(iteration)};
            double gap = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                const double loss = residual[i] * (residual[i] < 0.0 ? tau - 1.0 : tau);
                fit.objective += loss;
                gap += loss - residual[i] * dual[i];
            }
            fit.duality_gap = std::max(gap, 0.0);
            if (!finite_values(fit.coefficients) || !std::isfinite(fit.objective) ||
                !std::isfinite(gap)) {
                return make_error<QuantileFit>(MathError::overflow);
            }
            if (fit.duality_gap > 1e-8 * (fit.objective + data_size)) {
                return make_error<QuantileFit>(MathError::not_converged);
            }
            return fit;
        }
        return make_error<QuantileFit>(MathError::not_converged);
    });
}

auto least_absolute_deviations(const RealMatrix& x, std::span<const double> y)
    -> Result<QuantileFit> {
    return quantile_regression(x, y, 0.5);
}

auto theil_sen(std::span<const double> x, std::span<const double> y) -> Result<TheilSenFit> {
    const std::size_t n = x.size();
    if (n < 2 || n > 5000 || y.size() != n || !finite_values(x) || !finite_values(y)) {
        return make_error<TheilSenFit>(MathError::domain_error);
    }
    Values slopes;
    slopes.reserve(n * (n - 1) / 2);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            if (x[i] != x[j]) {
                const double s = (y[j] - y[i]) / (x[j] - x[i]);
                if (!std::isfinite(s)) {
                    return make_error<TheilSenFit>(MathError::overflow);
                }
                slopes.push_back(s);
            }
        }
    }
    if (slopes.empty()) {
        return make_error<TheilSenFit>(MathError::domain_error);
    }
    TheilSenFit fit{pairs_median(slopes)};
    Values offsets(n);
    for (std::size_t i = 0; i < n; ++i) {
        offsets[i] = y[i] - fit.slope * x[i];
    }
    fit.intercept = pairs_median(offsets);
    if (!std::isfinite(fit.slope) || !std::isfinite(fit.intercept)) {
        return make_error<TheilSenFit>(MathError::overflow);
    }
    return fit;
}

auto elastic_net_lambda_max(const RealMatrix& x, std::span<const double> y, double alpha,
                            bool fit_intercept) -> Result<double> {
    if (!(alpha > 0.0 && alpha <= 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    return centre(x, y, fit_intercept).and_then([&](const auto& c) -> Result<double> {
        double largest = 0.0;
        for (std::size_t j = 0; j < x.cols(); ++j) {
            largest = std::max(largest, std::abs(dot(c.columns.row(j), c.y)));
        }
        const double out = largest / (static_cast<double>(x.rows()) * alpha);
        if (!std::isfinite(out)) {
            return make_error<double>(MathError::overflow);
        }
        return out;
    });
}

auto elastic_net(const RealMatrix& x, std::span<const double> y, double lambda, double alpha,
                 bool fit_intercept, double tolerance) -> Result<ElasticNetFit> {
    if (!(lambda > 0.0 && std::isfinite(lambda)) || !(alpha > 0.0 && alpha <= 1.0) ||
        !(tolerance > 0.0 && tolerance < 1.0)) {
        return make_error<ElasticNetFit>(MathError::domain_error);
    }
    return centre(x, y, fit_intercept).and_then([&](const auto& c) -> Result<ElasticNetFit> {
        const std::size_t p = x.cols();
        const double n = static_cast<double>(x.rows());
        const double l1 = lambda * alpha;
        const double l2 = lambda * (1.0 - alpha);
        Values column_square(p);
        for (std::size_t j = 0; j < p; ++j) {
            column_square[j] = dot(c.columns.row(j), c.columns.row(j)) / n;
        }
        const double total = dot(c.y, c.y) / (2.0 * n);
        if (!std::isfinite(total) || !finite_values(column_square)) {
            return make_error<ElasticNetFit>(MathError::overflow);
        }
        Values b(p, 0.0);
        Values r = c.y;
        for (int sweep = 0; sweep <= 100000; ++sweep) {
            // The dual point is the residual scaled into the feasible region.
            double violation = 0.0;
            double b_square = 0.0;
            double b_one = 0.0;
            for (std::size_t j = 0; j < p; ++j) {
                violation = std::max(violation,
                                     std::abs(dot(c.columns.row(j), r) / n - l2 * b[j]));
                b_square += b[j] * b[j];
                b_one += std::abs(b[j]);
            }
            const double scale = violation > l1 ? l1 / violation : 1.0;
            const double r_square = dot(r, r);
            const double primal = r_square / (2.0 * n) + l1 * b_one + 0.5 * l2 * b_square;
            const double dual = scale * dot(c.y, r) / n -
                                scale * scale * (r_square / (2.0 * n) + 0.5 * l2 * b_square);
            const double gap = std::max(primal - dual, 0.0);
            if (!std::isfinite(gap)) {
                return make_error<ElasticNetFit>(MathError::overflow);
            }
            if (gap <= tolerance * total) {
                ElasticNetFit fit{c.y_mean - dot(c.means, b), b, primal, gap, sweep};
                if (!std::isfinite(fit.intercept) || !std::isfinite(primal) || !finite_values(b)) {
                    return make_error<ElasticNetFit>(MathError::overflow);
                }
                return fit;
            }
            for (std::size_t j = 0; j < p; ++j) {
                const auto column = c.columns.row(j);
                if (column_square[j] == 0.0) {
                    continue;
                }
                const double rho = dot(column, r) / n + column_square[j] * b[j];
                const double next = soft_threshold(rho, l1) / (column_square[j] + l2);
                const double change = next - b[j];
                if (change != 0.0) {
                    for (std::size_t i = 0; i < r.size(); ++i) {
                        r[i] -= change * column[i];
                    }
                    b[j] = next;
                }
            }
        }
        return make_error<ElasticNetFit>(MathError::not_converged);
    });
}

}  // namespace nimblecas
