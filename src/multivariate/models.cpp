// Components, factors, canonical correlation, discriminants and tests on mean vectors.
// @author Olumuyiwa Oluwasanmi
module nimblecas.multivariate;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

[[nodiscard]] auto dot(std::span<const double> a, std::span<const double> b) -> double {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

// x' A x
[[nodiscard]] auto quadratic_form(const RealMatrix& a, std::span<const double> x) -> double {
    double total = 0.0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        total += x[i] * dot(a.row(i), x);
    }
    return total;
}

[[nodiscard]] auto standard_deviations(const RealMatrix& covariance, std::span<const double> means)
    -> Result<Values> {
    Values out;
    for (std::size_t j = 0; j < covariance.rows(); ++j) {
        const double v = covariance.at(j, j);
        // A variance that is only rounding of the mean is a constant variable.
        if (!(v > 1e-28 * means[j] * means[j])) {
            return make_error<Values>(MathError::undefined_value);
        }
        out.push_back(std::sqrt(v));
    }
    return out;
}

[[nodiscard]] auto correlation_of(const CovarianceSummary& s) -> Result<RealMatrix> {
    return standard_deviations(s.covariance, s.means).and_then([&](const auto& sd) -> Result<RealMatrix> {
        RealMatrix r = s.covariance;
        for (std::size_t i = 0; i < r.rows(); ++i) {
            for (std::size_t j = 0; j < r.cols(); ++j) {
                r.set(i, j, i == j ? 1.0 : r.at(i, j) / (sd[i] * sd[j]));
            }
        }
        return std::move(r);
    });
}

// L^-1 b for lower triangular L, column by column.
[[nodiscard]] auto forward(const RealMatrix& l, const RealMatrix& b) -> RealMatrix {
    RealMatrix x = b;
    for (std::size_t c = 0; c < b.cols(); ++c) {
        for (std::size_t i = 0; i < l.rows(); ++i) {
            double s = x.at(i, c);
            for (std::size_t k = 0; k < i; ++k) {
                s -= l.at(i, k) * x.at(k, c);
            }
            x.set(i, c, s / l.at(i, i));
        }
    }
    return x;
}

// L'^-1 b.
[[nodiscard]] auto backward(const RealMatrix& l, const RealMatrix& b) -> RealMatrix {
    RealMatrix x = b;
    for (std::size_t c = 0; c < b.cols(); ++c) {
        for (std::size_t i = l.rows(); i-- > 0;) {
            double s = x.at(i, c);
            for (std::size_t k = i + 1; k < l.rows(); ++k) {
                s -= l.at(k, i) * x.at(k, c);
            }
            x.set(i, c, s / l.at(i, i));
        }
    }
    return x;
}

[[nodiscard]] auto f_test(double statistic, double f, double df1, double df2)
    -> Result<MultivariateTest> {
    const auto p = f_sf(std::max(f, 0.0), df1, df2);
    if (!p || !std::isfinite(f)) {
        return make_error<MultivariateTest>(p ? MathError::overflow : p.error());
    }
    return MultivariateTest{statistic, f, df1, df2, *p};
}

// Rao's approximation for Wilks' lambda with p variables, q hypothesis and v error degrees of
// freedom.
[[nodiscard]] auto rao(double lambda, double p, double q, double v) -> Result<MultivariateTest> {
    const double denominator = p * p + q * q - 5.0;
    const double s =
        denominator > 0.0 ? std::sqrt((p * p * q * q - 4.0) / denominator) : 1.0;
    const double m = v - (p - q + 1.0) / 2.0;
    const double df1 = p * q;
    const double df2 = m * s - (p * q - 2.0) / 2.0;
    if (!(df2 > 0.0)) {
        return make_error<MultivariateTest>(MathError::domain_error);
    }
    const double root = std::pow(lambda, 1.0 / s);
    return f_test(lambda, (1.0 - root) / root * df2 / df1, df1, df2);
}

[[nodiscard]] auto sum_of_products(const RealMatrix& data, std::span<const double> means)
    -> RealMatrix {
    const std::size_t p = data.cols();
    RealMatrix s(p, p);
    Values d(p);
    for (std::size_t i = 0; i < data.rows(); ++i) {
        for (std::size_t j = 0; j < p; ++j) {
            d[j] = data.at(i, j) - means[j];
        }
        for (std::size_t a = 0; a < p; ++a) {
            const auto row = s.row(a);
            for (std::size_t b = 0; b < p; ++b) {
                row[b] += d[a] * d[b];
            }
        }
    }
    return s;
}

[[nodiscard]] auto column_means(const RealMatrix& data) -> Values {
    const double n = static_cast<double>(data.rows());
    Values means(data.cols(), 0.0);
    for (std::size_t i = 0; i < data.rows(); ++i) {
        for (std::size_t j = 0; j < data.cols(); ++j) {
            means[j] += data.at(i, j) / n;
        }
    }
    return means;
}

// Mean deviation from `means`, which are rounded.
[[nodiscard]] auto mean_deviations(const RealMatrix& data, std::span<const double> means) -> Values {
    const double n = static_cast<double>(data.rows());
    Values out(data.cols(), 0.0);
    for (std::size_t i = 0; i < data.rows(); ++i) {
        for (std::size_t j = 0; j < data.cols(); ++j) {
            out[j] += (data.at(i, j) - means[j]) / n;
        }
    }
    return out;
}

// The rows less one common row. A large level would cost the digits of the differences of means.
[[nodiscard]] auto measured_from(const RealMatrix& data, std::span<const double> origin)
    -> RealMatrix {
    RealMatrix out = data;
    for (std::size_t i = 0; i < out.rows(); ++i) {
        std::ranges::transform(data.row(i), origin, out.row(i).begin(), std::minus{});
    }
    return out;
}

[[nodiscard]] auto scaled(RealMatrix m, double factor) -> RealMatrix {
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (double& v : m.row(i)) {
            v *= factor;
        }
    }
    return m;
}

}  // namespace

auto covariance_summary(const RealMatrix& data, std::size_t ddof) -> Result<CovarianceSummary> {
    const std::size_t n = data.rows();
    if (data.cols() == 0 || n <= ddof || n == 0 || !data.finite()) {
        return make_error<CovarianceSummary>(MathError::domain_error);
    }
    CovarianceSummary out;
    out.means = column_means(data);
    out.covariance =
        scaled(sum_of_products(data, out.means), 1.0 / static_cast<double>(n - ddof));
    const Values rest = mean_deviations(data, out.means);
    const double weight = static_cast<double>(n) / static_cast<double>(n - ddof);
    for (std::size_t i = 0; i < rest.size(); ++i) {
        for (std::size_t j = 0; j < rest.size(); ++j) {
            out.covariance.set(i, j, out.covariance.at(i, j) - weight * rest[i] * rest[j]);
        }
    }
    if (!out.covariance.finite()) {
        return make_error<CovarianceSummary>(MathError::overflow);
    }
    return out;
}

auto principal_components(const RealMatrix& data, bool standardize)
    -> Result<PrincipalComponents> {
    using Out = PrincipalComponents;
    return covariance_summary(data).and_then([&](const auto& s) -> Result<Out> {
        const std::size_t p = data.cols();
        Out out;
        out.means = s.means;
        out.scales = Values(p, 1.0);
        RealMatrix matrix = s.covariance;
        if (standardize) {
            const auto sd = standard_deviations(s.covariance, s.means);
            const auto r = correlation_of(s);
            if (!sd || !r) {
                return make_error<Out>(MathError::undefined_value);
            }
            out.scales = *sd;
            matrix = *r;
        }
        return symmetric_eigen(matrix).and_then([&](const auto& e) -> Result<Out> {
            double total = 0.0;
            for (const double v : e.values) {
                out.variances.push_back(std::max(v, 0.0));
                total += out.variances.back();
            }
            if (!(total > 0.0)) {
                return make_error<Out>(MathError::undefined_value);
            }
            for (const double v : out.variances) {
                out.explained.push_back(v / total);
            }
            out.components = e.vectors;
            RealMatrix centred(data.rows(), p);
            for (std::size_t i = 0; i < data.rows(); ++i) {
                for (std::size_t j = 0; j < p; ++j) {
                    centred.set(i, j, (data.at(i, j) - out.means[j]) / out.scales[j]);
                }
            }
            return real_product(centred, out.components).and_then([&](const auto& scores) -> Result<Out> {
                out.scores = scores;
                return std::move(out);
            });
        });
    });
}

auto varimax(const RealMatrix& loadings) -> Result<RealMatrix> {
    const std::size_t p = loadings.rows();
    const std::size_t k = loadings.cols();
    if (p == 0 || k == 0 || !loadings.finite()) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    Values length(p, 1.0);
    RealMatrix a = loadings;
    for (std::size_t i = 0; i < p; ++i) {
        const double h = std::sqrt(dot(a.row(i), a.row(i)));
        if (h > 0.0) {
            length[i] = h;
            for (double& v : a.row(i)) {
                v /= h;
            }
        }
    }
    // Kaiser's pairwise rotations: the angle that maximizes the criterion for two factors.
    const double n = static_cast<double>(p);
    bool done = k < 2;
    for (int sweep = 0; sweep < 1000 && !done; ++sweep) {
        done = true;
        for (std::size_t x = 0; x + 1 < k; ++x) {
            for (std::size_t y = x + 1; y < k; ++y) {
                double su = 0.0;
                double sv = 0.0;
                double sc = 0.0;
                double sd = 0.0;
                for (std::size_t i = 0; i < p; ++i) {
                    const double u = a.at(i, x) * a.at(i, x) - a.at(i, y) * a.at(i, y);
                    const double v = 2.0 * a.at(i, x) * a.at(i, y);
                    su += u;
                    sv += v;
                    sc += u * u - v * v;
                    sd += 2.0 * u * v;
                }
                const double numerator = sd - 2.0 * su * sv / n;
                const double denominator = sc - (su * su - sv * sv) / n;
                const double angle = 0.25 * std::atan2(numerator, denominator);
                if (std::abs(angle) < 1e-10 ||
                    std::hypot(numerator, denominator) < 1e-12) {
                    continue;
                }
                done = false;
                const double c = std::cos(angle);
                const double s = std::sin(angle);
                for (std::size_t i = 0; i < p; ++i) {
                    const auto row = a.row(i);
                    const double u = c * row[x] + s * row[y];
                    row[y] = -s * row[x] + c * row[y];
                    row[x] = u;
                }
            }
        }
    }
    if (!done) {
        return make_error<RealMatrix>(MathError::not_converged);
    }
    for (std::size_t i = 0; i < p; ++i) {
        for (double& v : a.row(i)) {
            v *= length[i];
        }
    }
    return a;
}

auto factor_analysis(const RealMatrix& data, std::size_t factors, bool rotate)
    -> Result<FactorModel> {
    using Out = FactorModel;
    const std::size_t p = data.cols();
    const auto s = covariance_summary(data);
    if (!s || factors == 0 || factors >= p || data.rows() <= p) {
        return make_error<Out>(s ? MathError::domain_error : s.error());
    }
    const double dp = static_cast<double>(p);
    const double dk = static_cast<double>(factors);
    const double df = ((dp - dk) * (dp - dk) - dp - dk) / 2.0;
    if (df < 0.0) {
        return make_error<Out>(MathError::domain_error);
    }
    return correlation_of(*s).and_then([&](const auto& r) -> Result<Out> {
        const auto inverse = spd_inverse(r);
        const auto log_r = spd_log_determinant(r);
        if (!inverse || !log_r) {
            return make_error<Out>(MathError::domain_error);
        }
        Values psi(p);
        for (std::size_t i = 0; i < p; ++i) {
            psi[i] = (1.0 - 0.5 * dk / dp) / inverse->at(i, i);
        }
        RealMatrix loadings(p, factors);
        // For given uniquenesses the best loadings come from the eigen-decomposition of
        // Psi^-1/2 R Psi^-1/2; the EM step of Rubin and Thayer then raises the likelihood.
        const auto loadings_for = [&](const Values& u) -> Result<Values> {
            RealMatrix w(p, p);
            for (std::size_t i = 0; i < p; ++i) {
                for (std::size_t j = 0; j < p; ++j) {
                    w.set(i, j, r.at(i, j) / std::sqrt(u[i] * u[j]));
                }
            }
            return symmetric_eigen(w).and_then([&](const auto& e) -> Result<Values> {
                for (std::size_t j = 0; j < factors; ++j) {
                    const double size = std::sqrt(std::max(e.values[j] - 1.0, 0.0));
                    for (std::size_t i = 0; i < p; ++i) {
                        loadings.set(i, j, std::sqrt(u[i]) * e.vectors.at(i, j) * size);
                    }
                }
                Values next(p);
                for (std::size_t i = 0; i < p; ++i) {
                    next[i] = 1.0 - dot(loadings.row(i), loadings.row(i));
                }
                return std::move(next);
            });
        };
        Out out;
        bool done = false;
        // The fixed point psi = diag(R - L(psi) L(psi)'), with Aitken extrapolation.
        Values previous = psi;
        int iteration = 1;
        return try_repeat([&] { return iteration <= 20000 && !done; }, [&]() -> Result<void> {
            return loadings_for(psi).and_then([&](const auto& first) -> Result<void> {
                if (std::ranges::any_of(first, [](double v) { return !(v > 1e-6); })) {
                    return make_error<void>(MathError::undefined_value);
                }
                double change = 0.0;
                for (std::size_t i = 0; i < p; ++i) {
                    change = std::max(change, std::abs(first[i] - psi[i]));
                }
                done = change < 1e-11;
                Values next = first;
                if (iteration % 8 == 0) {
                    double top = 0.0;
                    double bottom = 0.0;
                    for (std::size_t i = 0; i < p; ++i) {
                        top += (first[i] - psi[i]) * (psi[i] - previous[i]);
                        bottom += (psi[i] - previous[i]) * (psi[i] - previous[i]);
                    }
                    const double ratio = bottom > 0.0 ? top / bottom : 0.0;
                    if (ratio > 0.0 && ratio < 0.999) {
                        for (std::size_t i = 0; i < p; ++i) {
                            const double jump =
                                first[i] + (first[i] - psi[i]) * ratio / (1.0 - ratio);
                            next[i] = jump > 1e-6 && jump < 1.0 ? jump : first[i];
                        }
                    }
                }
                previous = psi;
                psi = next;
                out.iterations = iteration;
                ++iteration;
                return {};
            });
        }).and_then([&]() -> Result<Out> {
            if (!done) {
                return make_error<Out>(MathError::not_converged);
            }
            return loadings_for(psi).and_then([&](const auto&) -> Result<Out> {
                out.uniquenesses = psi;
                RealMatrix model(p, p);
                for (std::size_t i = 0; i < p; ++i) {
                    for (std::size_t j = 0; j < p; ++j) {
                        model.set(i, j, dot(loadings.row(i), loadings.row(j)) + (i == j ? psi[i] : 0.0));
                    }
                }
                const auto model_inverse = spd_inverse(model);
                const auto log_model = spd_log_determinant(model);
                if (!model_inverse || !log_model) {
                    return make_error<Out>(MathError::undefined_value);
                }
                double trace = 0.0;
                for (std::size_t i = 0; i < p; ++i) {
                    for (std::size_t j = 0; j < p; ++j) {
                        trace += model_inverse->at(i, j) * r.at(j, i);
                    }
                }
                out.discrepancy = std::max(*log_model + trace - *log_r - dp, 0.0);
                out.df = df;
                const double multiplier =
                    static_cast<double>(data.rows()) - 1.0 - (2.0 * dp + 5.0) / 6.0 - 2.0 * dk / 3.0;
                out.chi_square = std::max(multiplier, 0.0) * out.discrepancy;
                out.p_value = 1.0;
                return (df > 0.0 ? chi_square_sf(out.chi_square, df).transform(assign_to(out.p_value)) : Result<void>{}).and_then([&]() -> Result<Out> {
                    const auto branch = [&]() -> Result<void> {
                        if (rotate) {
                            return varimax(loadings).transform(assign_to(out.loadings));
                        } else {
                            out.loadings = loadings;
                        }
                        return {};
                    };
                    return branch().and_then([&]() -> Result<Out> { return std::move(out); });
                });
            });
        });
    });
}

namespace {

// The centred combination of the columns, with norm 1.
[[nodiscard]] auto unit_variate(const RealMatrix& data, std::span<const double> means,
                                std::span<const double> weights) -> Values {
    Values out;
    for (std::size_t i = 0; i < data.rows(); ++i) {
        double total = 0.0;
        for (const auto& [value, mean, weight] : std::views::zip(data.row(i), means, weights)) {
            total += (value - mean) * weight;
        }
        out.push_back(total);
    }
    const double centre =
        std::accumulate(out.begin(), out.end(), 0.0) / static_cast<double>(out.size());
    double norm = 0.0;
    for (double& v : out) {
        v -= centre;
        norm = std::hypot(norm, v);
    }
    for (double& v : out) {
        v /= norm;
    }
    return out;
}

}  // namespace

auto canonical_correlation(const RealMatrix& x, const RealMatrix& y)
    -> Result<CanonicalCorrelation> {
    using Out = CanonicalCorrelation;
    const std::size_t n = x.rows();
    const std::size_t p = x.cols();
    const std::size_t q = y.cols();
    if (y.rows() != n || p == 0 || q == 0 || n <= p + q) {
        return make_error<Out>(MathError::domain_error);
    }
    RealMatrix both(n, p + q);
    for (std::size_t i = 0; i < n; ++i) {
        std::ranges::copy(x.row(i), both.row(i).begin());
        std::ranges::copy(y.row(i), both.row(i).subspan(p).begin());
    }
    return covariance_summary(both).and_then([&](const auto& s) -> Result<Out> {
        RealMatrix sxx(p, p);
        RealMatrix syy(q, q);
        RealMatrix sxy(p, q);
        for (std::size_t i = 0; i < p + q; ++i) {
            for (std::size_t j = 0; j < p + q; ++j) {
                const double v = s.covariance.at(i, j);
                if (i < p && j < p) {
                    sxx.set(i, j, v);
                } else if (i >= p && j >= p) {
                    syy.set(i - p, j - p, v);
                } else if (i < p) {
                    sxy.set(i, j - p, v);
                }
            }
        }
        const auto lx = spd_cholesky(sxx);
        const auto ly = spd_cholesky(syy);
        if (!lx || !ly) {
            return make_error<Out>(MathError::domain_error);
        }
        // The singular values of Lx^-1 Sxy Ly^-T are the canonical correlations.
        const RealMatrix half = forward(*lx, sxy);
        const RealMatrix k = real_transpose(forward(*ly, real_transpose(half)));
        const bool x_smaller = p <= q;
        const RealMatrix small = x_smaller ? k : real_transpose(k);
        return real_product(small, real_transpose(small)).and_then([&](const auto& gram) { return symmetric_eigen(gram); }).and_then([&](const auto& e) -> Result<Out> {
            const std::size_t m = std::min(p, q);
            Out out;
            for (const double v : e.values) {
                out.correlations.push_back(std::sqrt(std::clamp(v, 0.0, 1.0)));
            }
            // The other side's singular vectors are K' u / r.
            RealMatrix other(std::max(p, q), m);
            return real_product(real_transpose(small), e.vectors).and_then([&](const auto& image) -> Result<Out> {
                for (std::size_t j = 0; j < m; ++j) {
                    if (!(out.correlations[j] > 1e-7)) {
                        // A zero correlation leaves the paired direction undetermined.
                        return make_error<Out>(MathError::undefined_value);
                    }
                    double norm = 0.0;
                    for (std::size_t i = 0; i < other.rows(); ++i) {
                        norm = std::hypot(norm, image.at(i, j));
                    }
                    for (std::size_t i = 0; i < other.rows(); ++i) {
                        other.set(i, j, image.at(i, j) / norm);
                    }
                }
                out.x_weights = backward(*lx, x_smaller ? e.vectors : other);
                out.y_weights = backward(*ly, x_smaller ? other : e.vectors);
                // The variates themselves tell how far a correlation is from 1.
                Values unexplained;
                for (std::size_t j = 0; j < m; ++j) {
                    const Values u = unit_variate(x, std::span(s.means).first(p), out.x_weights.column(j));
                    const Values v = unit_variate(y, std::span(s.means).subspan(p), out.y_weights.column(j));
                    double square = 0.0;
                    for (const auto& [a, b] : std::views::zip(u, v)) {
                        square += (a - b) * (a - b);
                    }
                    // Below this the distance is rounding.
                    if (!(square > 1e-26)) {
                        return make_error<Out>(MathError::undefined_value);
                    }
                    // |u - v|^2 = 2 (1 - r)
                    if (square < 0.1) {
                        out.correlations[j] = 1.0 - 0.5 * square;
                        unexplained.push_back(square * (1.0 - 0.25 * square));
                    } else {
                        unexplained.push_back(1.0 - out.correlations[j] * out.correlations[j]);
                    }
                }
                return try_for_each(std::views::iota(0UZ, m), [&](std::size_t j) -> Result<void> {
                    double lambda = 1.0;
                    for (std::size_t i = j; i < m; ++i) {
                        lambda *= unexplained[i];
                    }
                    const double a = static_cast<double>(p - j);
                    const double b = static_cast<double>(q - j);
                    // Error degrees of freedom that make Rao's multiplier n - 1 - (p + q + 1) / 2 for every j.
                    const double error = static_cast<double>(n) - 1.0 -
                                         (static_cast<double>(p) + static_cast<double>(q) + 1.0) / 2.0 +
                                         (a - b + 1.0) / 2.0;
                    return rao(lambda, a, b, error).transform([&](const auto& test) {
                        out.wilks_lambda.push_back(lambda);
                        out.p_values.push_back(test.p_value);
                    });
                }).and_then([&]() -> Result<Out> { return std::move(out); });
            });
        });
    });
}

auto fit_discriminant(const RealMatrix& data, std::span<const std::size_t> labels,
                      DiscriminantKind kind, std::span<const double> priors)
    -> Result<DiscriminantModel> {
    using Out = DiscriminantModel;
    const auto bad = [] { return make_error<Out>(MathError::domain_error); };
    const std::size_t n = data.rows();
    const std::size_t p = data.cols();
    if (n == 0 || p == 0 || labels.size() != n || !data.finite()) {
        return bad();
    }
    const std::size_t k = std::ranges::max(labels) + 1;
    if (k < 2 || k > n || (!priors.empty() && priors.size() != k)) {
        return bad();
    }
    std::vector<std::vector<std::size_t>> members(k);
    for (std::size_t i = 0; i < n; ++i) {
        members[labels[i]].push_back(i);
    }
    Out out;
    out.kind = kind;
    out.means = RealMatrix(k, p);
    RealMatrix pooled(p, p);
    std::vector<RealMatrix> scatter;
    double prior_total = 0.0;
    for (std::size_t c = 0; c < k; ++c) {
        if (members[c].empty()) {
            return bad();
        }
        RealMatrix sample(members[c].size(), p);
        for (std::size_t i = 0; i < members[c].size(); ++i) {
            std::ranges::copy(data.row(members[c][i]), sample.row(i).begin());
        }
        const Values mean = column_means(sample);
        std::ranges::copy(mean, out.means.row(c).begin());
        scatter.push_back(sum_of_products(sample, mean));
        for (std::size_t i = 0; i < p; ++i) {
            for (std::size_t j = 0; j < p; ++j) {
                pooled.set(i, j, pooled.at(i, j) + scatter.back().at(i, j));
            }
        }
        const double prior = priors.empty() ? static_cast<double>(members[c].size()) /
                                                  static_cast<double>(n)
                                            : priors[c];
        if (!(prior > 0.0)) {
            return bad();
        }
        out.priors.push_back(prior);
        prior_total += prior;
    }
    if (std::abs(prior_total - 1.0) > 1e-9) {
        return bad();
    }
    const auto add = [&out](const RealMatrix& covariance) {
        const auto inverse = spd_inverse(covariance);
        const auto determinant = spd_log_determinant(covariance);
        if (!inverse || !determinant) {
            return false;
        }
        out.precisions.push_back(*inverse);
        out.log_determinants.push_back(*determinant);
        return true;
    };
    if (kind == DiscriminantKind::linear) {
        if (n <= k + p - 1 || !add(scaled(pooled, 1.0 / static_cast<double>(n - k)))) {
            return bad();
        }
        return out;
    }
    for (std::size_t c = 0; c < k; ++c) {
        if (members[c].size() <= p ||
            !add(scaled(scatter[c], 1.0 / static_cast<double>(members[c].size() - 1)))) {
            return bad();
        }
    }
    return out;
}

auto classify_discriminant(const DiscriminantModel& model, const RealMatrix& data) -> Result<Classification> {
    const std::size_t k = model.priors.size();
    const std::size_t p = model.means.cols();
    const std::size_t shared = model.kind == DiscriminantKind::linear ? 1 : k;
    const auto square = [p](const RealMatrix& m) { return m.rows() == p && m.cols() == p; };
    if (k < 2 || p == 0 || model.means.rows() != k || data.cols() != p || !data.finite() ||
        model.precisions.size() != shared || model.log_determinants.size() != shared ||
        !std::ranges::all_of(model.precisions, square)) {
        return make_error<Classification>(MathError::domain_error);
    }
    Classification out;
    out.probabilities = RealMatrix(data.rows(), k);
    Values d(p);
    Values score(k);
    for (std::size_t i = 0; i < data.rows(); ++i) {
        for (std::size_t c = 0; c < k; ++c) {
            for (std::size_t j = 0; j < p; ++j) {
                d[j] = data.at(i, j) - model.means.at(c, j);
            }
            const std::size_t which = shared == 1 ? 0 : c;
            score[c] = std::log(model.priors[c]) - 0.5 * model.log_determinants[which] -
                       0.5 * quadratic_form(model.precisions[which], d);
        }
        const auto best = std::ranges::max_element(score);
        const double top = *best;
        double total = 0.0;
        for (const double s : score) {
            total += std::exp(s - top);
        }
        if (!std::isfinite(top) || !std::isfinite(total)) {
            return make_error<Classification>(MathError::overflow);
        }
        out.labels.push_back(static_cast<std::size_t>(best - score.begin()));
        for (std::size_t c = 0; c < k; ++c) {
            out.probabilities.set(i, c, std::exp(score[c] - top) / total);
        }
    }
    return out;
}

namespace {

[[nodiscard]] auto hotelling(double t_square, double p, double error_df)
    -> Result<HotellingResult> {
    HotellingResult out{t_square, 0.0, p, error_df - p + 1.0, 0.0};
    out.f = t_square * out.df2 / (error_df * p);
    const auto tail = f_sf(out.f, out.df1, out.df2);
    if (!tail || !std::isfinite(t_square)) {
        return make_error<HotellingResult>(tail ? MathError::overflow : tail.error());
    }
    out.p_value = *tail;
    return out;
}

}  // namespace

auto hotelling_one_sample(const RealMatrix& data, std::span<const double> mean)
    -> Result<HotellingResult> {
    const auto s = covariance_summary(data);
    if (!s || mean.size() != data.cols() || data.rows() <= data.cols() ||
        !std::ranges::all_of(mean, [](double v) { return std::isfinite(v); })) {
        return make_error<HotellingResult>(MathError::domain_error);
    }
    Values d = s->means;
    for (std::size_t j = 0; j < d.size(); ++j) {
        d[j] -= mean[j];
    }
    return spd_solve(s->covariance, d).and_then([&](const auto& solved) -> Result<HotellingResult> {
        const double n = static_cast<double>(data.rows());
        return hotelling(n * dot(d, solved), static_cast<double>(d.size()), n - 1.0);
    });
}

auto hotelling_two_sample(const RealMatrix& first, const RealMatrix& second)
    -> Result<HotellingResult> {
    const std::size_t p = first.cols();
    if (p == 0 || second.cols() != p || first.rows() < 1 || second.rows() < 1 ||
        first.rows() + second.rows() <= p + 1 || !first.finite() || !second.finite()) {
        return make_error<HotellingResult>(MathError::domain_error);
    }
    const RealMatrix x = measured_from(first, first.row(0));
    const RealMatrix y = measured_from(second, first.row(0));
    const Values mx = column_means(x);
    const Values my = column_means(y);
    const RealMatrix sx = sum_of_products(x, mx);
    const RealMatrix sy = sum_of_products(y, my);
    const double n = static_cast<double>(x.rows());
    const double m = static_cast<double>(y.rows());
    RealMatrix pooled(p, p);
    Values d(p);
    for (std::size_t i = 0; i < p; ++i) {
        d[i] = mx[i] - my[i];
        for (std::size_t j = 0; j < p; ++j) {
            pooled.set(i, j, (sx.at(i, j) + sy.at(i, j)) / (n + m - 2.0));
        }
    }
    return spd_solve(pooled, d).and_then([&](const auto& solved) -> Result<HotellingResult> { return hotelling(n * m / (n + m) * dot(d, solved), static_cast<double>(p), n + m - 2.0); });
}

auto manova(const std::vector<RealMatrix>& samples) -> Result<ManovaResult> {
    using Out = ManovaResult;
    const auto bad = [] { return make_error<Out>(MathError::domain_error); };
    if (samples.size() < 2 || samples.front().cols() == 0 || samples.front().rows() == 0) {
        return bad();
    }
    std::vector<RealMatrix> groups;
    for (const auto& g : samples) {
        if (g.cols() != samples.front().cols()) {
            return bad();
        }
        groups.push_back(measured_from(g, samples.front().row(0)));
    }
    const std::size_t p = groups.front().cols();
    std::size_t n = 0;
    Values grand(p, 0.0);
    std::vector<Values> means;
    for (const auto& g : groups) {
        if (g.cols() != p || g.rows() == 0 || !g.finite()) {
            return bad();
        }
        means.push_back(column_means(g));
        n += g.rows();
        for (std::size_t j = 0; j < p; ++j) {
            grand[j] += means.back()[j] * static_cast<double>(g.rows());
        }
    }
    const std::size_t k = groups.size();
    if (n < k + p) {
        return bad();
    }
    for (double& v : grand) {
        v /= static_cast<double>(n);
    }
    RealMatrix error(p, p);
    RealMatrix hypothesis(p, p);
    for (std::size_t g = 0; g < k; ++g) {
        const RealMatrix within = sum_of_products(groups[g], means[g]);
        const double size = static_cast<double>(groups[g].rows());
        for (std::size_t i = 0; i < p; ++i) {
            for (std::size_t j = 0; j < p; ++j) {
                error.set(i, j, error.at(i, j) + within.at(i, j));
                hypothesis.set(i, j, hypothesis.at(i, j) + size * (means[g][i] - grand[i]) *
                                                                (means[g][j] - grand[j]));
            }
        }
    }
    const auto l = spd_cholesky(error);
    if (!l) {
        return bad();
    }
    // L^-1 H L^-T has the eigenvalues of E^-1 H.
    const RealMatrix half = forward(*l, hypothesis);
    const RealMatrix symmetric = forward(*l, real_transpose(half));
    return symmetric_eigen(symmetric).and_then([&](const auto& e) -> Result<Out> {
        Out out;
        double wilks = 1.0;
        double pillai = 0.0;
        double lawley = 0.0;
        for (const double v : e.values) {
            const double value = std::max(v, 0.0);
            out.eigenvalues.push_back(value);
            wilks /= 1.0 + value;
            pillai += value / (1.0 + value);
            lawley += value;
        }
        const double dp = static_cast<double>(p);
        const double q = static_cast<double>(k - 1);
        const double v = static_cast<double>(n - k);
        const double s = std::min(dp, q);
        const double m = (std::abs(dp - q) - 1.0) / 2.0;
        const double half_v = (v - dp - 1.0) / 2.0;
        const auto w = rao(wilks, dp, q, v);
        const auto pt = f_test(pillai,
                               (2.0 * half_v + s + 1.0) / (2.0 * m + s + 1.0) * pillai / (s - pillai),
                               s * (2.0 * m + s + 1.0), s * (2.0 * half_v + s + 1.0));
        const auto hl = f_test(lawley,
                               2.0 * (s * half_v + 1.0) * lawley / (s * s * (2.0 * m + s + 1.0)),
                               s * (2.0 * m + s + 1.0), 2.0 * (s * half_v + 1.0));
        const double r = std::max(dp, q);
        const auto roy =
            f_test(out.eigenvalues.front(), out.eigenvalues.front() * (v - r + q) / r, r, v - r + q);
        if (!w || !pt || !hl || !roy) {
            return bad();
        }
        out.wilks = *w;
        out.pillai = *pt;
        out.hotelling_lawley = *hl;
        out.roy = *roy;
        return std::move(out);
    });
}

}  // namespace nimblecas
