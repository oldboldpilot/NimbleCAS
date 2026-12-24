// Spatial weights and autocorrelation for nimblecas.spatial_statistics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.spatial_statistics;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.railway;
import nimblecas.spatial_index;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using spatial::KdTree;
using spatial::Neighbour;
using spatial::Point;
using Values = std::vector<double>;
constexpr std::size_t kMostLinks = 100'000'000;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }

auto tree_of(const RealMatrix& points) -> Result<KdTree> {
    if (points.rows() < 2 || points.cols() == 0 || !points.finite()) {
        return fail<KdTree>();
    }
    std::vector<Point> all;
    all.reserve(points.rows());
    for (std::size_t i = 0; i < points.rows(); ++i) {
        const auto row = points.row(i);
        all.emplace_back(row.begin(), row.end());
    }
    return KdTree::make(std::move(all));
}
// The weights with `chosen(tree, i)` as the numbers of the points to which i is linked.
template <class Chosen>
auto weights_of(const RealMatrix& points, bool standardized, Chosen chosen) -> Result<SpatialWeights> {
    return tree_of(points).and_then([&](const KdTree& tree) {
        SpatialWeights out{.size = points.rows(), .links = {}};
        return try_for_each(std::views::iota(std::size_t{0}, points.rows()),
                            [&](std::size_t i) {
                                return chosen(tree, i).and_then([&](std::vector<std::size_t> others) {
                                    std::ranges::sort(others);
                                    const double weight = standardized ? 1.0 / static_cast<double>(others.size()) : 1.0;
                                    std::ranges::transform(others, std::back_inserter(out.links), [&](std::size_t j) { return SpatialLink{.from = i, .to = j, .weight = weight}; });
                                    return out.links.size() > kMostLinks ? fail<void>(MathError::not_implemented) : Result<void>{};
                                });
                            })
            .transform([&] { return std::move(out); });
    });
}

// The deviations d from the mean, over the largest of them, and what the tests need of them.
struct Deviations {
    Values d;
    double unit{};
    double square{};    // the mean of d^2
    double kurtosis{};  // the mean of d^4 over that squared
};
auto deviations(std::span<const double> values) -> Result<Deviations> {
    return real_mean(values).and_then([&](double mean) {
        Deviations out{.d = Values(values.begin(), values.end())};
        std::ranges::transform(out.d, out.d.begin(), [&](double v) { return v - mean; });
        out.unit = std::ranges::fold_left(out.d, 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
        if (out.unit == 0.0 || !std::isfinite(out.unit)) {
            return fail<Deviations>(out.unit == 0.0 ? MathError::undefined_value : MathError::overflow);
        }
        double fourth = 0.0;
        for (double& v : out.d) {
            v /= out.unit;
            out.square += v * v / static_cast<double>(values.size());
            fourth += v * v * v * v / static_cast<double>(values.size());
        }
        out.kurtosis = fourth / (out.square * out.square);
        return Result<Deviations>{std::move(out)};
    });
}

// Sums over the weights, which are divided by the largest one.
struct WeightSums {
    std::vector<SpatialLink> links;
    double all{};         // S0
    double pairs{};       // S1 = sum over i < j of (w_ij + w_ji)^2
    double points{};      // S2 = sum over i of (row sum + column sum)^2
    Values row;           // sums
    Values row_squares;
};
auto weight_sums(std::span<const double> values, const SpatialWeights& weights, std::size_t least) -> Result<WeightSums> {
    const std::size_t n = weights.size;
    if (n < least || values.size() != n || !std::ranges::all_of(values, [](double v) { return std::isfinite(v); }) || !std::ranges::all_of(weights.links, [&](const SpatialLink& l) {
            return l.from < n && l.to < n && l.from != l.to && l.weight >= 0.0 && std::isfinite(l.weight);
        })) {
        return fail<WeightSums>();
    }
    WeightSums out{.links = weights.links, .row = Values(n), .row_squares = Values(n)};
    const double unit = std::ranges::fold_left(out.links, 0.0, [](double m, const SpatialLink& l) { return std::max(m, l.weight); });
    if (unit == 0.0) {
        return fail<WeightSums>(MathError::undefined_value);
    }
    Values column(n);
    for (SpatialLink& l : out.links) {
        l.weight /= unit;
        out.all += l.weight;
        out.row[l.from] += l.weight;
        out.row_squares[l.from] += l.weight * l.weight;
        column[l.to] += l.weight;
    }
    for (std::size_t i = 0; i < n; ++i) {
        out.points += (out.row[i] + column[i]) * (out.row[i] + column[i]);
    }
    // Links with the same ends in any direction stand together.
    const auto ends = [](const SpatialLink& l) { return std::tuple{std::min(l.from, l.to), std::max(l.from, l.to), l.from}; };
    std::ranges::sort(out.links, {}, ends);
    for (std::size_t k = 0; k < out.links.size();) {
        const std::size_t next = k + 1;
        const bool both = next < out.links.size() && out.links[next].from == out.links[k].to && out.links[next].to == out.links[k].from;
        if (next < out.links.size() && ends(out.links[next]) == ends(out.links[k])) {
            return fail<WeightSums>();
        }
        const double sum = out.links[k].weight + (both ? out.links[next].weight : 0.0);
        out.pairs += sum * sum;
        k += both ? 2 : 1;
    }
    return out;
}

auto tested(double statistic, double expected, double variance) -> Result<AutocorrelationTest> {
    // A variance of 0 up to rounding: the statistic does not depend on the order.
    if (!(variance > 1e-14 * (1.0 + expected * expected))) {
        return AutocorrelationTest{.statistic = statistic, .expected = expected, .variance = 0.0, .z = 0.0, .p_value = 1.0};
    }
    const double z = (statistic - expected) / std::sqrt(variance);
    return normal_two_sided(z).transform([&](double p) { return AutocorrelationTest{.statistic = statistic, .expected = expected, .variance = variance, .z = z, .p_value = p}; });
}

}  // namespace

auto distance_weights(const RealMatrix& points, double radius, bool standardized) -> Result<SpatialWeights> {
    if (!(radius > 0.0) || !std::isfinite(radius)) {
        return fail<SpatialWeights>();
    }
    return weights_of(points, standardized, [&](const KdTree& tree, std::size_t i) {
        const auto row = points.row(i);
        return tree.within_distance(Point(row.begin(), row.end()), radius).transform([&](auto found) {
            std::vector<std::size_t> out(found.begin(), found.end());
            std::erase(out, i);
            return out;
        });
    });
}
auto neighbour_weights(const RealMatrix& points, std::size_t k, bool standardized) -> Result<SpatialWeights> {
    if (k == 0 || k >= points.rows()) {
        return fail<SpatialWeights>();
    }
    return weights_of(points, standardized, [&](const KdTree& tree, std::size_t i) {
        const auto row = points.row(i);
        return tree.nearest(Point(row.begin(), row.end()), k + 1).transform([&](const std::vector<Neighbour>& found) {
            auto out = found | std::views::transform(&Neighbour::index) | std::ranges::to<std::vector<std::size_t>>();
            std::erase(out, i);
            out.resize(k);  // the point itself is missing when more than k others are at its place
            return out;
        });
    });
}

auto moran_test(std::span<const double> values, const SpatialWeights& weights) -> Result<AutocorrelationTest> {
    return weight_sums(values, weights, 4).and_then([&](const WeightSums& w) {
        return deviations(values).and_then([&](const Deviations& x) {
            const double n = static_cast<double>(values.size());
            const double cross = std::ranges::fold_left(w.links, 0.0, [&](double sum, const SpatialLink& l) { return sum + l.weight * x.d[l.from] * x.d[l.to]; });
            const double expected = -1.0 / (n - 1.0);
            // Cliff and Ord (1981), for a random order of the values.
            const double s1 = w.pairs / (w.all * w.all);
            const double s2 = w.points / (w.all * w.all);
            const double square = (n * ((n * n - 3.0 * n + 3.0) * s1 - n * s2 + 3.0) - x.kurtosis * ((n * n - n) * s1 - 2.0 * n * s2 + 6.0)) / ((n - 1.0) * (n - 2.0) * (n - 3.0));
            return tested(cross / (w.all * x.square), expected, square - expected * expected);
        });
    });
}
auto geary_test(std::span<const double> values, const SpatialWeights& weights) -> Result<AutocorrelationTest> {
    return weight_sums(values, weights, 4).and_then([&](const WeightSums& w) {
        return deviations(values).and_then([&](const Deviations& x) {
            const double n = static_cast<double>(values.size());
            const double squares = std::ranges::fold_left(w.links, 0.0, [&](double sum, const SpatialLink& l) {
                const double d = x.d[l.from] - x.d[l.to];
                return sum + l.weight * d * d;
            });
            const double s1 = w.pairs / (w.all * w.all);
            const double s2 = w.points / (w.all * w.all);
            const double k = x.kurtosis;
            const double variance = ((n - 1.0) * s1 * (n * n - 3.0 * n + 3.0 - (n - 1.0) * k) - 0.25 * (n - 1.0) * s2 * (n * n + 3.0 * n - 6.0 - (n * n - n + 2.0) * k) +
                                     n * n - 3.0 - (n - 1.0) * (n - 1.0) * k) /
                                    (n * (n - 2.0) * (n - 3.0));
            return tested((n - 1.0) / n * squares / (2.0 * w.all * x.square), 1.0, variance);
        });
    });
}

auto local_moran(std::span<const double> values, const SpatialWeights& weights) -> Result<std::vector<AutocorrelationTest>> {
    return weight_sums(values, weights, 3).and_then([&](const WeightSums& w) {
        return deviations(values).and_then([&](const Deviations& x) {
            // The statistics are those of the weights as given, whose unit was divided out.
            const double unit = std::ranges::fold_left(weights.links, 0.0, [](double m, const SpatialLink& l) { return std::max(m, l.weight); });
            const double n = static_cast<double>(values.size());
            Values lag(values.size());
            for (const SpatialLink& l : w.links) {
                lag[l.from] += l.weight * x.d[l.to];
            }
            return try_transform(std::views::iota(std::size_t{0}, values.size()), [&](std::size_t i) {
                // E d_i^2 d_j^2 and E d_i^2 d_j d_k for a random order, over (mean d^2)^2.
                const double expected = -w.row[i] / (n - 1.0);
                const double equal = (n - x.kurtosis) / (n - 1.0);
                const double different = (2.0 * x.kurtosis - n) / ((n - 1.0) * (n - 2.0));
                const double variance = w.row_squares[i] * equal + (w.row[i] * w.row[i] - w.row_squares[i]) * different - expected * expected;
                return tested(x.d[i] * lag[i] / x.square, expected, variance).and_then([&](AutocorrelationTest t) {
                    t.statistic *= unit;
                    t.expected *= unit;
                    t.variance *= unit * unit;
                    return std::isfinite(t.statistic) && std::isfinite(t.variance) ? Result<AutocorrelationTest>{t} : fail<AutocorrelationTest>(MathError::overflow);
                });
            });
        });
    });
}

auto hot_spots(std::span<const double> values, const SpatialWeights& weights, double own) -> Result<std::vector<HotSpot>> {
    if (!(own >= 0.0) || !std::isfinite(own)) {
        return fail<std::vector<HotSpot>>();
    }
    return weight_sums(values, weights, 3).and_then([&](const WeightSums& w) {
        return deviations(values).and_then([&](const Deviations& x) {
            const double unit = std::ranges::fold_left(weights.links, 0.0, [](double m, const SpatialLink& l) { return std::max(m, l.weight); });
            const double self = own / unit;
            const double n = static_cast<double>(values.size());
            Values lag(values.size());
            for (const SpatialLink& l : w.links) {
                lag[l.from] += l.weight * x.d[l.to];
            }
            return try_transform(std::views::iota(std::size_t{0}, values.size()), [&](std::size_t i) {
                const double sum = w.row[i] + self;
                const double squares = w.row_squares[i] + self * self;
                const double variance = x.square * (n * squares - sum * sum) / (n - 1.0);
                if (!std::isfinite(variance)) {
                    return fail<HotSpot>(MathError::overflow);
                }
                const double z = variance > 1e-14 * squares ? (lag[i] + self * x.d[i]) / std::sqrt(variance) : 0.0;
                return normal_two_sided(z).transform([&](double p) { return HotSpot{.z = z, .p_value = p}; });
            });
        });
    });
}

}  // namespace nimblecas
