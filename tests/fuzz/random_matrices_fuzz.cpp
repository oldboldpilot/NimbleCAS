// Fuzz tests for nimblecas.random_matrices (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws: a density is the slope of its distribution function, a quantile is its inverse, samples have the algebra and the
// invariants of their ensemble, and the moments of large samples are those of the limits.

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.fuzz;
import nimblecas.railway;
import nimblecas.random_matrices;
import nimblecas.rng;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance; }

// f(b) - f(a) is the integral of the density by a Gauss rule of 4 points on 4 parts.
template <class Law>
auto integral(Law law, double a, double b) -> Result<double> {
    constexpr std::array<double, 2> kNodes{0.3399810435848562648, 0.8611363115940525752};
    constexpr std::array<double, 2> kWeights{0.6521451548625461426, 0.3478548451374538574};
    const double half = (b - a) / 8.0;
    double sum = 0.0;
    return try_for_each(std::views::iota(0, 16),
                        [&](int k) {
                            const double center = a + half * (2.0 * (k / 4) + 1.0);
                            const auto pair = static_cast<std::size_t>(k % 2);
                            const double sign = k % 4 < 2 ? 1.0 : -1.0;
                            return law(center + sign * half * kNodes[pair]).transform([&](double density) { sum += half * kWeights[pair] * density; });
                        })
        .transform([&] { return sum; });
}
constexpr std::array<int, 3> kBetas{1, 2, 4};

// The density by the rule of Simpson on a short interval, and P(beta 4) = (P(1) + P(2) / P(1)) / 2.
auto edges(std::size_t which, double s) -> fuzz::Verdict {
    const int beta = kBetas[which];
    const double step = 0.01 / (1.0 + s * s / 4.0);
    return zip_results(tracy_widom_law(beta, s), tracy_widom_law(beta, s + step), tracy_widom_law(beta, s + 2.0 * step))
        .transform(unpacked([&](const EdgeLaw& a, const EdgeLaw& m, const EdgeLaw& b) {
            const double area = step / 3.0 * (a.density + 4.0 * m.density + b.density);
            return holds((b.cdf < 0.5 ? near(b.cdf - a.cdf, area, 1e-8 * b.cdf) : near(a.survival - b.survival, area, 1e-8 * a.survival)) && near(a.cdf + a.survival, 1.0, 1e-14), "the slope of the distribution");
        }))
        .value_or("an error");
}
auto three_betas(double u) -> fuzz::Verdict {
    return zip_results(tracy_widom_law(1, u), tracy_widom_law(2, u), tracy_widom_law(4, u / std::numbers::sqrt2))
        .transform(unpacked([](const EdgeLaw& one, const EdgeLaw& two, const EdgeLaw& four) {
            const double want = 0.5 * (one.cdf + two.cdf / one.cdf);
            return holds(near(four.cdf, want, 1e-11 * want), "the relation of the three");
        }))
        .value_or("an error");
}
auto edge_quantiles(std::size_t which, double logit) -> fuzz::Verdict {
    const int beta = kBetas[which];
    const double p = 1.0 / (1.0 + std::exp(-logit));
    return tracy_widom_quantile(beta, p)
        .and_then([&](double s) { return tracy_widom_law(beta, s); })
        .transform([&](const EdgeLaw& l) { return holds(near(l.cdf, p, 1e-11 * p) || near(l.survival, 1.0 - p, 1e-11 * (1.0 - p)), "the inverse"); })
        .value_or("an error");
}
// The gap falls at the rate 1 - cdf, and the cdf grows at the rate of the density, by the rule of Simpson.
auto spacing(std::size_t which, double s) -> fuzz::Verdict {
    const int beta = kBetas[which];
    const double from = beta == 4 ? 0.45 * s : s;
    const double step = 0.01;
    return zip_results(level_spacing_law(beta, from), level_spacing_law(beta, from + step), level_spacing_law(beta, from + 2.0 * step))
        .transform(unpacked([&](const SpacingLaw& a, const SpacingLaw& m, const SpacingLaw& b) {
            const double area = step / 3.0 * (a.density + 4.0 * m.density + b.density);
            const double gap = step / 3.0 * (6.0 - a.cdf - 4.0 * m.cdf - b.cdf);
            return holds(near(b.cdf - a.cdf, area, 1e-7 * b.cdf + 1e-9) && near(a.gap - b.gap, gap, 1e-7 * a.gap + 1e-15) && near(a.density, wigner_surmise(beta, from).value_or(9.0), 0.02), "the slopes, and the surmise");
        }))
        .value_or("an error");
}
auto spectra(double p, double ratio, double variance) -> fuzz::Verdict {
    const double at = 4.0 * variance;
    return zip_results(semicircle_quantile(p, variance).and_then([&](double x) { return semicircle_law(x, variance); }),
                       marchenko_pastur_quantile(p, ratio, variance).and_then([&](double x) { return marchenko_pastur_law(x, ratio, variance); }),
                       marchenko_pastur_law(p * at, ratio, variance), marchenko_pastur_law(p * at / ratio, 1.0 / ratio, variance))
        .transform(unpacked([&](const SpectralLaw& a, const SpectralLaw& b, const SpectralLaw& c, const SpectralLaw& d) {
            if (!near(a.cdf, p, 2e-14) || !(near(b.cdf, p, 1e-13) || (ratio > 1.0 && p <= 1.0 - 1.0 / ratio))) {
                return fuzz::Verdict{"the inverses"};
            }
            // The eigenvalues of X^T X and of X X^T differ by zeros only.
            return holds(near(1.0 - c.cdf, (1.0 - d.cdf) / ratio, 1e-12 * (1.0 + 1.0 / ratio)), "the transposed matrix");
        }))
        .value_or("an error");
}
auto spectral_slopes(double u, double ratio) -> fuzz::Verdict {
    const double q = std::sqrt(ratio);
    const double low = (1.0 - q) * (1.0 - q);
    const double x = low + (0.1 + 0.6 * u) * 4.0 * q;
    const double y = x + 0.04 * q;
    const auto mp = [&](double v) { return marchenko_pastur_law(v, ratio).transform([](const SpectralLaw& l) { return l.density; }); };
    const auto disc = [&](double v) { return semicircle_law(v).transform([](const SpectralLaw& l) { return l.density; }); };
    const double a = 3.0 * u - 1.6;
    return zip_results(marchenko_pastur_law(x, ratio), marchenko_pastur_law(y, ratio), integral(mp, x, y), semicircle_law(a), semicircle_law(a + 0.1), integral(disc, a, a + 0.1))
        .transform(unpacked([&](const SpectralLaw& m, const SpectralLaw& n, double area, const SpectralLaw& v, const SpectralLaw& w, double part) {
            return holds(near(n.cdf - m.cdf, area, 1e-11) && near(w.cdf - v.cdf, part, 1e-11), "the slopes");
        }))
        .value_or("an error");
}
// The integral of the density over the line is n, and its second moment n^2.
auto finite_size(std::size_t n) -> fuzz::Verdict {
    const double edge = 2.0 * std::sqrt(static_cast<double>(n)) + 12.0;
    const double size = static_cast<double>(n);
    constexpr int kSteps = 1200;
    double total = 0.0;
    double second = 0.0;
    for (int k = 0; k <= kSteps; ++k) {
        const double x = edge * (2.0 * k / kSteps - 1.0);
        const double f = gaussian_unitary_density(n, x).value_or(std::numeric_limits<double>::infinity()) * 2.0 * edge / kSteps;
        total += f;
        second += f * x * x;
    }
    return holds(near(total, size, 1e-9 * size) && near(second, size * size, 1e-9 * size * size), "the moments");
}
template <class T>
auto distance_from_identity(const RowMatrix<T>& q) -> double {
    const RowMatrix<T> rest = q.times(q.adjoint()).plus(RowMatrix<T>::identity(q.rows()), -1.0);
    return std::ranges::fold_left(rest.entries(), 0.0, [](double m, T v) { return std::max(m, std::abs(v)); });
}
auto groups(std::uint64_t seed, std::size_t n) -> fuzz::Verdict {
    Rng rng = Rng::seeded(seed);
    const auto orthogonal = random_orthogonal_matrix(n, rng);
    const auto unitary = random_unitary_matrix(n, rng);
    return zip_results(orthogonal, unitary)
        .transform(unpacked([&](const RealMatrix& q, const DenseMatrix& u) { return holds(distance_from_identity(q) < 1e-13 && distance_from_identity(u) < 1e-13, "orthonormal rows"); }))
        .value_or("an error");
}
// Means over matrices, within six standard errors: E tr H^2 = n^2 + (2 / beta - 1) n, E |u_00|^2 = 1 / n and E |u_00|^4 =
// 3 / (n (n + 2)) or 2 / (n (n + 1)).
auto moments(std::uint64_t seed, std::size_t n) -> fuzz::Verdict {
    constexpr int kDraws = 300;
    Rng rng = Rng::seeded(seed);
    const double size = static_cast<double>(n);
    std::array<double, 7> mean{};
    const auto squares = [](const auto& entries) { return std::ranges::fold_left(entries, 0.0, [](double sum, auto v) { return sum + std::norm(v); }); };
    for (int k = 0; k < kDraws; ++k) {
        const std::array<Result<double>, 7> draws{gaussian_orthogonal_matrix(n, rng).transform([&](const RealMatrix& m) { return squares(m.entries()); }),
                                                  gaussian_unitary_matrix(n, rng).transform([&](const DenseMatrix& m) { return squares(m.entries()); }),
                                                  beta_hermite_eigenvalues(n, 0.5, rng).transform([&](const Values& v) { return squares(v); }),
                                                  random_orthogonal_matrix(n, rng).transform([](const RealMatrix& m) { return std::norm(m(0, 0)); }),
                                                  random_unitary_matrix(n, rng).transform([](const DenseMatrix& m) { return std::norm(m(0, 0)); }),
                                                  random_orthogonal_matrix(n, rng).transform([](const RealMatrix& m) { return std::pow(m(0, 0), 4); }),
                                                  random_unitary_matrix(n, rng).transform([](const DenseMatrix& m) { return std::pow(std::norm(m(0, 0)), 2); })};
        std::ranges::transform(mean, draws, mean.begin(), [](double sum, const Result<double>& v) { return sum + v.value_or(1e9) / kDraws; });
    }
    const std::array<double, 7> want{size * (size + 1.0), size * size, size * size + 3.0 * size, 1.0 / size, 1.0 / size, 3.0 / (size * (size + 2.0)), 2.0 / (size * (size + 1.0))};
    // Variances of the sums of squares: 4 n (n + 1) and 2 n^2 for beta = 1 and 2, and at most 40 n^2 for 1/2.
    const std::array<double, 7> spread{2.0 * size + 2.0, 1.5 * size, 7.0 * size, 1.5 / size, 1.0 / size, 10.0 / (size * size), 5.0 / (size * size)};
    for (std::size_t i = 0; i < want.size(); ++i) {
        if (!near(mean[i], want[i], 6.0 * spread[i] / std::sqrt(static_cast<double>(kDraws)))) {
            return std::format("mean {}: {} for {}", i, mean[i], want[i]);
        }
    }
    return fuzz::pass();
}
auto wisharts(std::uint64_t seed, std::size_t n, double more) -> fuzz::Verdict {
    constexpr int kDraws = 400;
    Rng rng = Rng::seeded(seed);
    const double degrees = static_cast<double>(n) - 1.0 + more;
    RealMatrix scale = RealMatrix::identity(n);
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const std::size_t next = i + 1;
        scale(i, next) = 0.4;
        scale(next, i) = 0.4;
        scale(i, i) = 1.0 + static_cast<double>(i);
    }
    RealMatrix mean(n, n);
    double trace = 0.0;
    for (int k = 0; k < kDraws; ++k) {
        const auto w = wishart_matrix(degrees, scale, rng);
        if (!w.transform([&](const RealMatrix& m) {
                mean = mean.plus(m, 1.0 / kDraws);
                return m == m.transposed();
            }).value_or(false)) {
            return "an error, or not symmetric";
        }
        trace += beta_laguerre_eigenvalues(n, degrees, 0.7, rng).transform([](const Values& v) { return std::ranges::fold_left(v, 0.0, std::plus{}); }).value_or(1e9) / kDraws;
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const double spread = std::sqrt(degrees * (scale(i, j) * scale(i, j) + scale(i, i) * scale(j, j)) / kDraws);
            if (!near(mean(i, j), degrees * scale(i, j), 6.0 * spread)) {
                return "the mean, which is the scale times the degrees";
            }
        }
    }
    const double want = 0.7 * degrees * static_cast<double>(n);
    return holds(near(trace, want, 6.0 * std::sqrt(2.0 * want / kDraws)), "the mean trace of beta_laguerre_eigenvalues");
}
// The mean of the surmise is 1 and so is its integral.
auto surmise(double beta) -> fuzz::Verdict {
    double total = 0.0;
    double mean = 0.0;
    constexpr int kSteps = 6000;
    for (int k = 1; k <= kSteps; ++k) {
        // s = z^2 makes the integrand smooth at 0 for each beta.
        const double z = 3.5 * k / kSteps;
        const double f = wigner_surmise(beta, z * z).value_or(9.0) * 2.0 * z * 3.5 / kSteps;
        total += f;
        mean += f * z * z;
    }
    return holds(near(total, 1.0, 1e-6) && near(mean, 1.0, 1e-6), "the moments");
}
// The ratio does not change with the unit of the levels, and lies in [0, 1].
auto ratios(const Values& x, double factor) -> fuzz::Verdict {
    Values scaled = x;
    std::ranges::reverse(scaled);
    std::ranges::transform(scaled, scaled.begin(), [&](double v) { return factor * v; });
    return zip_results(mean_spacing_ratio(x), mean_spacing_ratio(scaled))
        .transform(unpacked([](double a, double b) { return holds(a >= 0.0 && a <= 1.0 && near(a, b, 1e-9), "the unit"); }))
        .value_or(fuzz::skip());
}
auto noise(double u, std::size_t rows, std::size_t columns, double variance) -> fuzz::Verdict {
    const double at = u * static_cast<double>(rows + columns) * variance;
    return zip_results(largest_eigenvalue_test(at, rows, columns, variance), largest_eigenvalue_test(1.5 * at, rows, columns, variance), largest_eigenvalue_test(at / variance, rows, columns))
        .transform(unpacked([](const LargestEigenvalueTest& a, const LargestEigenvalueTest& b, const LargestEigenvalueTest& c) {
            return holds(b.p_value <= a.p_value && a.p_value >= 0.0 && a.p_value <= 1.0 && near(a.statistic, c.statistic, 1e-9 * (1.0 + std::abs(a.statistic))), "order and unit");
        }))
        .value_or("an error");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto size = fuzz::mapped(fuzz::integers(1, 9), [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto which = fuzz::mapped(fuzz::integers(0, 2), [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto beta = fuzz::mapped(fuzz::integers(0, 5), [](std::int64_t v) { return static_cast<int>(v); });
    const auto any = fuzz::any_real();
    const auto share = fuzz::mixed(fuzz::reals(0.0, 1.0), any, 0.2);
    const auto sampled = [](auto f) {
        return [f](std::uint64_t seed, std::size_t n) {
            Rng rng = Rng::seeded(seed);
            return f(n, rng);
        };
    };
    return fuzz::Suite("fuzz: nimblecas.random_matrices", 40)
        .function("tracy_widom_law", edges, which, fuzz::reals(-17.0, 12.0))
        .function("tracy_widom_quantile", edge_quantiles, which, fuzz::reals(-5.0, 30.0))
        .law("three_betas", three_betas, fuzz::reals(-17.0, 12.0))
        .function("level_spacing_law", spacing, which, fuzz::reals(0.0, 5.0))
        .function("semicircle_quantile", spectra, fuzz::reals(0.0, 1.0), fuzz::reals(0.01, 20.0), fuzz::reals(0.1, 9.0))
        .function("marchenko_pastur_quantile", spectra, fuzz::reals(0.0, 1.0), fuzz::reals(1e-6, 0.1), fuzz::reals(0.1, 9.0))
        .function("semicircle_law", spectral_slopes, fuzz::reals(0.0, 1.0), fuzz::reals(0.001, 1.0))
        .function("marchenko_pastur_law", spectral_slopes, fuzz::reals(0.0, 1.0), fuzz::reals(0.001, 1.0))
        .function("gaussian_unitary_density", finite_size, fuzz::mapped(fuzz::integers(1, 60), [](std::int64_t v) { return static_cast<std::size_t>(v); }))
        .function("random_orthogonal_matrix", groups, seeds, size)
        .function("random_unitary_matrix", groups, seeds, size)
        .function("gaussian_orthogonal_matrix", moments, seeds, size)
        .function("gaussian_unitary_matrix", moments, seeds, size)
        .function("beta_hermite_eigenvalues", moments, seeds, size)
        .function("wishart_matrix", wisharts, seeds, size, fuzz::reals(0.05, 6.0))
        .function("beta_laguerre_eigenvalues", wisharts, seeds, size, fuzz::reals(0.05, 6.0))
        .function("wigner_surmise", surmise, fuzz::reals(0.1, 60.0))
        .function("mean_spacing_ratio", ratios, fuzz::vectors_of(fuzz::reals(-9.0, 9.0), 3, 20), fuzz::reals(-5.0, 5.0))
        .function("largest_eigenvalue_test", noise, fuzz::reals(0.0, 4.0), fuzz::mapped(fuzz::integers(2, 80), [](std::int64_t v) { return static_cast<std::size_t>(v); }), size, fuzz::reals(0.1, 9.0))
        .function("tracy_widom_law", tracy_widom_law, beta, fuzz::any_real())
        .function("tracy_widom_quantile", tracy_widom_quantile, beta, share)
        .function("level_spacing_law", level_spacing_law, beta, fuzz::any_real())
        .function("edge_variable", edge_variable)
        .function("wigner_surmise", wigner_surmise)
        .function("semicircle_law", semicircle_law)
        .function("semicircle_quantile", semicircle_quantile, share, any)
        .function("marchenko_pastur_law", marchenko_pastur_law)
        .function("marchenko_pastur_quantile", marchenko_pastur_quantile, share, any, any)
        .function("gaussian_unitary_density", gaussian_unitary_density)
        .function("largest_eigenvalue_test", largest_eigenvalue_test)
        .function("mean_spacing_ratio", mean_spacing_ratio)
        .function("gaussian_orthogonal_matrix", sampled(gaussian_orthogonal_matrix), seeds, size)
        .function("gaussian_unitary_matrix", sampled(gaussian_unitary_matrix), seeds, size)
        .run();
}
