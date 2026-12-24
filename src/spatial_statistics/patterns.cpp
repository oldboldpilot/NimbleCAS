// Point patterns in a rectangle for nimblecas.spatial_statistics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.spatial_statistics;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.distributions;
import nimblecas.railway;
import nimblecas.rng;
import nimblecas.spatial_index;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using spatial::KdTree;
using spatial::Neighbour;
using spatial::Point;
using Values = std::vector<double>;
constexpr double kPi = std::numbers::pi;
constexpr std::size_t kMostPoints = 20'000;
constexpr double kMostDrawn = 1e7;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }

struct Sides {
    double width{};
    double height{};
    double area{};
};
auto sides(const Window& w) -> Result<Sides> {
    const Sides s{.width = w.right - w.left, .height = w.top - w.bottom, .area = (w.right - w.left) * (w.top - w.bottom)};
    if (!std::isfinite(w.left) || !std::isfinite(w.right) || !std::isfinite(w.bottom) || !std::isfinite(w.top) || !(s.width > 0.0) || !(s.height > 0.0)) {
        return fail<Sides>();
    }
    return std::isfinite(s.area) && s.area > 0.0 ? Result<Sides>{s} : fail<Sides>(MathError::overflow);
}
// The sides of the window, when at least `least` points lie in it.
auto checked(const RealMatrix& points, const Window& w, std::size_t least) -> Result<Sides> {
    return sides(w).and_then([&](const Sides& s) {
        if (points.rows() < least || points.cols() != 2) {
            return fail<Sides>();
        }
        for (std::size_t i = 0; i < points.rows(); ++i) {
            const auto p = points.row(i);
            if (!(p[0] >= w.left && p[0] <= w.right && p[1] >= w.bottom && p[1] <= w.top)) {
                return fail<Sides>();
            }
        }
        return points.rows() > kMostPoints ? fail<Sides>(MathError::not_implemented) : Result<Sides>{s};
    });
}

// The share of the circle of the radius d around p that lies in the window. d is below half of its diagonal, so that no arc
// outside meets both of two opposite sides.
auto share_inside(std::span<const double> p, const Window& w, double d) -> double {
    const std::array<double, 4> gaps{w.right - p[0], w.top - p[1], p[0] - w.left, p[1] - w.bottom};
    std::array<double, 4> angles{};  // half of the arc beyond each side
    std::ranges::transform(gaps, angles.begin(), [&](double gap) { return gap < d ? std::acos(gap / d) : 0.0; });
    double outside = 0.0;
    for (std::size_t k = 0; k < 4; ++k) {
        const std::size_t next = (k + 1) % 4;
        outside += 2.0 * angles[k] - std::max(angles[k] + angles[next] - 0.5 * kPi, 0.0);
    }
    return 1.0 - outside / (2.0 * kPi);
}

// K at ascending radii.
auto estimate(const RealMatrix& points, const Window& w, const Sides& s, std::span<const double> radii, EdgeCorrection correction) -> Values {
    const std::size_t n = points.rows();
    const double farthest = radii.back();
    Values sums(radii.size());
    for (std::size_t i = 0; i < n; ++i) {
        const auto a = points.row(i);
        for (std::size_t j = 0; j < i; ++j) {
            const auto b = points.row(j);
            const double dx = std::abs(a[0] - b[0]);
            const double dy = std::abs(a[1] - b[1]);
            const double d = std::sqrt(dx * dx + dy * dy);
            if (d > farthest) {
                continue;
            }
            double weight = 2.0;  // of the two ordered pairs
            if (correction == EdgeCorrection::translation) {
                weight = 2.0 / ((1.0 - dx / s.width) * (1.0 - dy / s.height));
            } else if (correction == EdgeCorrection::isotropic) {
                weight = d == 0.0 ? 2.0 : 1.0 / share_inside(a, w, d) + 1.0 / share_inside(b, w, d);
            }
            sums[static_cast<std::size_t>(std::ranges::lower_bound(radii, d) - radii.begin())] += weight;
        }
    }
    std::partial_sum(sums.begin(), sums.end(), sums.begin());
    const double count = static_cast<double>(n);
    std::ranges::transform(sums, sums.begin(), [&](double v) { return s.area * v / (count * (count - 1.0)); });
    return sums;
}
auto valid_radii(std::span<const double> radii, double limit) -> bool {
    return !radii.empty() && std::ranges::all_of(radii, [&](double r) { return r >= 0.0 && r < limit; });
}
auto deviation(const Values& k, std::span<const double> radii) -> double {
    double out = 0.0;
    for (std::size_t i = 0; i < k.size(); ++i) {
        out = std::max(out, std::abs(std::sqrt(k[i] / kPi) - radii[i]));
    }
    return out;
}

}  // namespace

auto uniform_points(const Window& window, std::size_t count, Rng& rng) -> Result<RealMatrix> {
    return sides(window).and_then([&](const Sides& s) {
        if (static_cast<double>(count) > kMostDrawn) {
            return fail<RealMatrix>(MathError::not_implemented);
        }
        RealMatrix out(count, 2);
        for (std::size_t i = 0; i < count; ++i) {
            const double x = rng.next_unit();
            const double y = rng.next_unit();
            out(i, 0) = std::min(window.left + s.width * x, window.right);
            out(i, 1) = std::min(window.bottom + s.height * y, window.top);
        }
        return Result<RealMatrix>{std::move(out)};
    });
}
auto poisson_points(const Window& window, double intensity, Rng& rng) -> Result<RealMatrix> {
    return sides(window).and_then([&](const Sides& s) {
        const double mean = intensity * s.area;
        if (!(intensity > 0.0) || !std::isfinite(intensity)) {
            return fail<RealMatrix>();
        }
        if (mean > 0.99 * kMostDrawn) {
            return fail<RealMatrix>(MathError::not_implemented);
        }
        return mean == 0.0 ? Result<RealMatrix>{RealMatrix(0, 2)}
                           : poisson_distribution(mean).and_then([&](const Distribution& law) { return law.sample(rng); }).and_then([&](double count) {
                                 return uniform_points(window, static_cast<std::size_t>(count), rng);
                             });
    });
}

auto nearest_neighbour_test(const RealMatrix& points, const Window& window) -> Result<NearestNeighbourTest> {
    return checked(points, window, 7).and_then([&](const Sides& s) {
        std::vector<Point> all;
        for (std::size_t i = 0; i < points.rows(); ++i) {
            const auto p = points.row(i);
            all.emplace_back(p.begin(), p.end());
        }
        return KdTree::make(all)
            .and_then([&](const KdTree& tree) { return try_transform(all, [&](const Point& p) { return tree.nearest(p, 2).transform([](const std::vector<Neighbour>& two) { return two.back().distance; }); }); })
            .and_then([](const Values& distances) { return real_mean(distances); })
            .and_then([&](double mean) {
                const double n = static_cast<double>(points.rows());
                const double perimeter = 2.0 * (s.width + s.height);
                const double expected = 0.5 * std::sqrt(s.area / n) + (0.0514 + 0.041 / std::sqrt(n)) * perimeter / n;
                const double error = std::sqrt(0.0703 * s.area + 0.037 * perimeter * std::sqrt(s.area / n)) / n;
                const double z = (mean - expected) / error;
                if (!std::isfinite(z)) {
                    return fail<NearestNeighbourTest>(MathError::overflow);
                }
                return normal_two_sided(z).transform([&](double p) { return NearestNeighbourTest{.ratio = mean / expected, .z = z, .p_value = p}; });
            });
    });
}

auto quadrat_test(const RealMatrix& points, const Window& window, std::size_t rows, std::size_t columns) -> Result<QuadratTest> {
    if (rows == 0 || columns == 0 || (rows == 1 && columns == 1)) {
        return fail<QuadratTest>();
    }
    if (rows > 1'000'000 / columns) {
        return fail<QuadratTest>(MathError::not_implemented);
    }
    return checked(points, window, 1).and_then([&](const Sides& s) {
        QuadratTest out{.counts = std::vector<std::size_t>(rows * columns)};
        // A point at the upper end belongs to the last cell.
        const auto cell = [](double share, std::size_t cells) { return std::min(static_cast<std::size_t>(share * static_cast<double>(cells)), cells - 1); };
        for (std::size_t i = 0; i < points.rows(); ++i) {
            const auto p = points.row(i);
            const std::size_t place = cell((p[1] - window.bottom) / s.height, rows) * columns + cell((p[0] - window.left) / s.width, columns);
            ++out.counts[place];
        }
        const double cells = static_cast<double>(out.counts.size());
        const double mean = static_cast<double>(points.rows()) / cells;
        out.statistic = std::ranges::fold_left(out.counts, 0.0, [&](double sum, std::size_t c) { return sum + (static_cast<double>(c) - mean) * (static_cast<double>(c) - mean) / mean; });
        out.degrees_of_freedom = cells - 1.0;
        out.dispersion = out.statistic / out.degrees_of_freedom;
        return gammainc_q(0.5 * out.degrees_of_freedom, 0.5 * out.statistic).transform([&](double p) {
            out.p_value = p;
            return std::move(out);
        });
    });
}

auto ripley_k(const RealMatrix& points, const Window& window, std::span<const double> radii, EdgeCorrection correction) -> Result<std::vector<double>> {
    return checked(points, window, 2).and_then([&](const Sides& s) {
        const double limit = correction == EdgeCorrection::none ? std::numeric_limits<double>::infinity()
                             : correction == EdgeCorrection::translation ? std::min(s.width, s.height)
                                                                         : 0.5 * std::sqrt(s.width * s.width + s.height * s.height);
        if (!valid_radii(radii, limit) || correction < EdgeCorrection::none || correction > EdgeCorrection::isotropic) {
            return fail<Values>();
        }
        Values sorted(radii.begin(), radii.end());
        std::ranges::sort(sorted);
        const Values k = estimate(points, window, s, sorted, correction);
        if (!std::ranges::all_of(k, [](double v) { return std::isfinite(v); })) {
            return fail<Values>(MathError::overflow);
        }
        return Result<Values>{radii | std::views::transform([&](double r) { return k[static_cast<std::size_t>(std::ranges::lower_bound(sorted, r) - sorted.begin())]; }) | std::ranges::to<Values>()};
    });
}

auto randomness_test(const RealMatrix& points, const Window& window, std::span<const double> radii, int simulations, std::uint64_t seed) -> Result<RandomnessTest> {
    return checked(points, window, 2).and_then([&](const Sides& s) {
        if (!valid_radii(radii, std::min(s.width, s.height)) || simulations < 19 || simulations > 9999) {
            return fail<RandomnessTest>();
        }
        const double n = static_cast<double>(points.rows());
        if (n * n * simulations > 1e11) {
            return fail<RandomnessTest>(MathError::not_implemented);
        }
        Values sorted(radii.begin(), radii.end());
        std::ranges::sort(sorted);
        const auto deviation_of = [&](const RealMatrix& pattern) { return deviation(estimate(pattern, window, s, sorted, EdgeCorrection::translation), sorted); };
        const double own = deviation_of(points);
        if (!std::isfinite(own)) {
            return fail<RandomnessTest>(MathError::overflow);
        }
        Rng rng = Rng::seeded(seed);
        return try_transform(std::views::iota(0, simulations), [&](int) { return uniform_points(window, points.rows(), rng).transform(deviation_of); }).transform([&](const Values& others) {
            const auto as_large = std::ranges::count_if(others, [&](double d) { return d >= own; });
            return RandomnessTest{.deviation = own, .p_value = static_cast<double>(as_large + 1) / static_cast<double>(simulations + 1)};
        });
    });
}

}  // namespace nimblecas
