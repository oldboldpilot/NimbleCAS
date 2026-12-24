// Variograms and kriging for nimblecas.spatial_statistics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.spatial_statistics;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.dense_solvers;
import nimblecas.railway;

namespace nimblecas {
namespace {

using Values = std::vector<double>;
constexpr std::size_t kMostPoints = 20'000;
constexpr std::size_t kMostKriged = 3000;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }
auto all_finite(std::span<const double> x) -> bool { return std::ranges::all_of(x, [](double v) { return std::isfinite(v); }); }

auto distance(std::span<const double> a, std::span<const double> b) -> double {
    double sum = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        sum += (a[i] - b[i]) * (a[i] - b[i]);
    }
    return std::sqrt(sum);
}

auto shape(VariogramKind kind, double u) -> double {
    switch (kind) {
        case VariogramKind::spherical: return u < 1.0 ? 0.5 * u * (3.0 - u * u) : 1.0;
        case VariogramKind::exponential: return -std::expm1(-u);
        case VariogramKind::gaussian: return -std::expm1(-u * u);
        case VariogramKind::matern: {
            const double v = std::numbers::sqrt3 * u;
            return v > 800.0 ? 1.0 : -std::expm1(-v) - v * std::exp(-v);
        }
        case VariogramKind::linear: return u;
    }
    return 0.0;
}
auto known_kind(VariogramKind kind) -> bool { return kind >= VariogramKind::spherical && kind <= VariogramKind::linear; }
auto valid(const Variogram& m) -> bool {
    return known_kind(m.kind) && std::isfinite(m.nugget) && std::isfinite(m.sill) && std::isfinite(m.range) && m.nugget >= 0.0 && m.sill >= 0.0 && m.range > 0.0;
}
auto semivariance(const Variogram& m, double h) -> double { return h == 0.0 ? 0.0 : m.nugget + m.sill * shape(m.kind, h / m.range); }

}  // namespace

auto empirical_variogram(const RealMatrix& points, std::span<const double> values, std::span<const double> edges, VariogramEstimator estimator) -> Result<std::vector<VariogramBin>> {
    const std::size_t n = points.rows();
    if (n < 2 || points.cols() == 0 || values.size() != n || !points.finite() || !all_finite(values) || !all_finite(edges) || edges.size() < 2 || edges.front() < 0.0 ||
        !std::ranges::is_sorted(edges, std::ranges::less_equal{}) || (estimator != VariogramEstimator::matheron && estimator != VariogramEstimator::cressie_hawkins)) {
        return fail<std::vector<VariogramBin>>();
    }
    if (n > kMostPoints) {
        return fail<std::vector<VariogramBin>>(MathError::not_implemented);
    }
    const bool robust = estimator == VariogramEstimator::cressie_hawkins;
    std::vector<VariogramBin> all(edges.size() - 1);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            const double h = distance(points.row(i), points.row(j));
            const auto place = static_cast<std::size_t>(std::ranges::lower_bound(edges, h) - edges.begin());
            if (place == 0 || place == edges.size()) {
                continue;
            }
            const double d = std::abs(values[i] - values[j]);
            VariogramBin& bin = all[place - 1];
            bin.distance += h;
            bin.semivariance += robust ? std::sqrt(d) : d * d;
            ++bin.pairs;
        }
    }
    std::erase_if(all, [](const VariogramBin& b) { return b.pairs == 0; });
    return try_transform(all, [&](VariogramBin b) {
        const double pairs = static_cast<double>(b.pairs);
        const double mean = b.semivariance / pairs;
        b.distance /= pairs;
        b.semivariance = robust ? mean * mean * mean * mean / (0.914 + 0.988 / pairs) : 0.5 * mean;
        return std::isfinite(b.distance) && std::isfinite(b.semivariance) ? Result<VariogramBin>{b} : fail<VariogramBin>(MathError::overflow);
    });
}

auto variogram_value(const Variogram& model, double h) -> Result<double> {
    if (!valid(model) || !(h >= 0.0) || !std::isfinite(h)) {
        return fail<double>();
    }
    const double value = semivariance(model, h);
    return std::isfinite(value) ? Result<double>{value} : fail<double>(MathError::overflow);
}

auto fit_variogram(std::span<const VariogramBin> bins, VariogramKind kind) -> Result<VariogramFit> {
    if (!known_kind(kind) || bins.size() < 3 ||
        !std::ranges::all_of(bins, [](const VariogramBin& b) { return b.distance > 0.0 && std::isfinite(b.distance) && b.semivariance >= 0.0 && std::isfinite(b.semivariance) && b.pairs > 0; })) {
        return fail<VariogramFit>();
    }
    const auto [nearest, farthest] = std::ranges::minmax(bins | std::views::transform(&VariogramBin::distance));
    const double unit = std::ranges::max(bins | std::views::transform(&VariogramBin::semivariance));
    if (unit == 0.0) {
        return fail<VariogramFit>(MathError::undefined_value);
    }
    // For one range the nugget and the sill, neither below 0, by linear least squares. Distances are in units of the largest one.
    const auto best_for = [&](double range) {
        double weights = 0.0;
        double mean_shape = 0.0;
        double mean_value = 0.0;
        const auto each = [&](auto visit) {
            for (const VariogramBin& b : bins) {
                const double u = b.distance / farthest;
                visit(static_cast<double>(b.pairs) / (u * u), shape(kind, u / range), b.semivariance / unit);
            }
        };
        each([&](double w, double f, double g) {
            weights += w;
            mean_shape += (f - mean_shape) * w / weights;
            mean_value += (g - mean_value) * w / weights;
        });
        double ff = 0.0;
        double fg = 0.0;
        each([&](double w, double f, double g) {
            ff += w * (f - mean_shape) * (f - mean_shape);
            fg += w * (f - mean_shape) * (g - mean_value);
        });
        double sill = ff > 0.0 ? std::max(fg / ff, 0.0) : 0.0;
        double nugget = mean_value - sill * mean_shape;
        if (nugget < 0.0) {
            nugget = 0.0;
            sill = (fg + weights * mean_shape * mean_value) / (ff + weights * mean_shape * mean_shape);
        }
        double squares = 0.0;
        each([&](double w, double f, double g) { squares += w * (nugget + sill * f - g) * (nugget + sill * f - g); });
        return VariogramFit{.model = {.kind = kind, .nugget = nugget * unit, .sill = sill * unit, .range = range * farthest}, .squares = squares * unit * unit / (farthest * farthest)};
    };
    const auto checked = [](const VariogramFit& f) { return valid(f.model) && std::isfinite(f.squares) ? Result<VariogramFit>{f} : fail<VariogramFit>(MathError::overflow); };
    if (kind == VariogramKind::linear) {
        return checked(best_for(1.0));
    }
    // The best of a fine grid in the logarithm of the range, and golden sections around it.
    constexpr int kSteps = 400;
    const double first = std::log(0.1 * (nearest / farthest));
    const double width = (std::log(10.0) - first) / kSteps;
    const auto at = [&](double logarithm) { return best_for(std::exp(logarithm)); };
    VariogramFit best = at(first);
    double place = first;
    const auto offer = [&](double logarithm) {
        const VariogramFit f = at(logarithm);
        if (f.squares < best.squares) {
            best = f;
            place = logarithm;
        }
        return f.squares;
    };
    for (int k = 1; k <= kSteps; ++k) {
        offer(first + width * k);
    }
    double low = std::max(place - width, first);
    double high = std::min(place + width, first + width * kSteps);
    constexpr double kGolden = 1.0 / std::numbers::phi;
    while (high - low > 1e-9) {
        const double left = high - kGolden * (high - low);
        const double right = low + kGolden * (high - low);
        const double left_squares = offer(left);
        const bool lower = left_squares < offer(right);
        (lower ? high : low) = lower ? right : left;
    }
    return checked(best);
}

// The system for the weights: with G the semivariances of the points and F the terms of the trend, (G F; F^T 0)(w, m) = (g, f).
// For a known mean it is C w = c with the covariances nugget + sill - gamma.
struct Kriging::System {
    RealMatrix points;
    Values values;  // less the mean, when that is known
    Variogram model;
    KrigingTrend trend{};
    double mean{};
    Values center;  // of the coordinates in the trend, and their unit
    double unit = 1.0;
    std::optional<SymmetricFactors> factors;
    std::vector<KrigingPrediction> left_out;

    [[nodiscard]] auto entry(double h) const -> double {
        const double g = semivariance(model, h);
        return trend == KrigingTrend::known ? (h == 0.0 ? model.nugget + model.sill : model.sill * (1.0 - shape(model.kind, h / model.range))) : g;
    }
    // The terms of the trend at a place.
    [[nodiscard]] auto terms(std::span<const double> place) const -> Values {
        Values out;
        if (trend != KrigingTrend::known) {
            out.push_back(1.0);
        }
        if (trend == KrigingTrend::linear) {
            for (std::size_t j = 0; j < place.size(); ++j) {
                out.push_back((place[j] - center[j]) / unit);
            }
        }
        return out;
    }
};

Kriging::Kriging(std::shared_ptr<const System> system) : system_(std::move(system)) {}

auto Kriging::make(RealMatrix points, std::vector<double> values, const Variogram& model, KrigingTrend trend, double mean) -> Result<Kriging> {
    const std::size_t n = points.rows();
    const std::size_t d = points.cols();
    const bool known = trend == KrigingTrend::known;
    if (n == 0 || d == 0 || values.size() != n || !points.finite() || !all_finite(values) || !valid(model) || !std::isfinite(mean) || trend < KrigingTrend::known ||
        trend > KrigingTrend::linear || (known && model.kind == VariogramKind::linear) || (d > 3 && model.kind == VariogramKind::spherical)) {
        return fail<Kriging>();
    }
    if (n > kMostKriged) {
        return fail<Kriging>(MathError::not_implemented);
    }
    if (model.nugget + model.sill == 0.0) {
        return fail<Kriging>(MathError::undefined_value);
    }
    auto system = std::make_shared<System>();
    system->center.assign(d, 0.0);
    system->unit = 0.0;
    for (std::size_t j = 0; j < d; ++j) {
        const Values column = points.column(j);
        const auto [low, high] = std::ranges::minmax(column);
        system->center[j] = 0.5 * low + 0.5 * high;
        system->unit = std::max(system->unit, high - low);
    }
    system->unit = system->unit > 0.0 ? system->unit : 1.0;
    system->trend = trend;
    system->model = model;
    system->mean = known ? mean : 0.0;
    std::ranges::transform(values, values.begin(), [&](double v) { return v - system->mean; });

    const std::size_t extra = system->terms(points.row(0)).size();
    RealMatrix a(n + extra, n + extra);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            a(i, j) = system->entry(distance(points.row(i), points.row(j)));
            a(j, i) = a(i, j);
        }
        const Values terms = system->terms(points.row(i));
        for (std::size_t j = 0; j < extra; ++j) {
            const std::size_t place = n + j;
            a(i, place) = terms[j];
            a(place, i) = terms[j];
        }
    }
    if (!a.finite() || !all_finite(values)) {
        return fail<Kriging>(MathError::overflow);
    }
    Values right = values;
    right.resize(n + extra);
    const auto undefined = [](MathError e) { return e == MathError::domain_error ? MathError::undefined_value : e; };
    return SymmetricFactors::factorize(std::move(a))
        .and_then([&](SymmetricFactors f) { return zip_results(f.solve(right), f.inverse_diagonal()).transform(unpacked([&](const DenseSolution& w, const Values& diagonal) {
            // Without point i the prediction for it is z_i - w_i / m_i with m the diagonal of the inverse, and has the variance 1 / |m_i|.
            const double smallest = 1e-12 / (model.nugget + model.sill);
            for (std::size_t i = 0; i < n; ++i) {
                const double m = known ? diagonal[i] : -diagonal[i];
                if (!(m > smallest)) {
                    system->left_out.clear();
                    break;
                }
                system->left_out.push_back({.value = system->mean + values[i] - w.x[i] / diagonal[i], .variance = 1.0 / m});
            }
            system->factors = std::move(f);
        })); })
        .transform([&] {
            system->points = std::move(points);
            system->values = std::move(values);
            return Kriging(std::move(system));
        })
        .transform_error(undefined);
}

auto Kriging::at(std::span<const double> place) const -> Result<KrigingPrediction> {
    const System& s = *system_;
    const std::size_t n = s.points.rows();
    if (place.size() != s.points.cols() || !all_finite(place)) {
        return fail<KrigingPrediction>();
    }
    Values right(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double h = distance(s.points.row(i), place);
        if (h == 0.0) {
            return KrigingPrediction{.value = s.mean + s.values[i], .variance = 0.0};
        }
        right[i] = s.entry(h);
    }
    right.append_range(s.terms(place));
    if (!all_finite(right)) {
        return fail<KrigingPrediction>(MathError::overflow);
    }
    return s.factors->solve(right).and_then([&](const DenseSolution& w) {
        const double value = s.mean + std::inner_product(s.values.begin(), s.values.end(), w.x.begin(), 0.0);
        const double product = std::inner_product(right.begin(), right.end(), w.x.begin(), 0.0);
        const double variance = s.trend == KrigingTrend::known ? s.model.nugget + s.model.sill - product : product;
        return std::isfinite(value) && std::isfinite(variance) ? Result<KrigingPrediction>{KrigingPrediction{.value = value, .variance = std::max(variance, 0.0)}}
                                                               : fail<KrigingPrediction>(MathError::overflow);
    });
}
auto Kriging::left_out() const -> const std::vector<KrigingPrediction>& { return system_->left_out; }

}  // namespace nimblecas
