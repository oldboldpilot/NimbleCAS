// The minimum covariance determinant for nimblecas.robust_statistics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.robust_statistics;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.multivariate;
import nimblecas.railway;
import nimblecas.random_sampling;
import nimblecas.rng;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;
using Rows = std::vector<std::size_t>;

constexpr std::uint64_t kAllSubsets = 20'000;
constexpr std::size_t kSampleRows = 600;  // of large data, for the random starts
constexpr std::size_t kBest = 10;         // starts that are followed to the end
constexpr double kInside = 0.975;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }

// Center, covariance, and the Cholesky factor of the covariance.
struct Shape {
    CovarianceSummary moments;
    RealMatrix factor;
    double log_determinant{};
};
struct Candidate {
    Rows rows;
    Shape shape;
};

auto selected(const RealMatrix& data, std::span<const std::size_t> rows) -> RealMatrix {
    RealMatrix out(rows.size(), data.cols());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        std::ranges::copy(data.row(rows[i]), out.row(i).begin());
    }
    return out;
}
// undefined_value for rows on a hyperplane.
auto candidate(const RealMatrix& data, Rows rows) -> Result<Candidate> {
    return covariance_summary(selected(data, rows)).and_then([&](CovarianceSummary m) {
        return spd_cholesky(m.covariance)
            .transform([&](RealMatrix factor) {
                double sum = 0.0;
                for (std::size_t i = 0; i < factor.rows(); ++i) {
                    sum += 2.0 * std::log(factor(i, i));
                }
                return Candidate{.rows = std::move(rows), .shape = {.moments = std::move(m), .factor = std::move(factor), .log_determinant = sum}};
            })
            .transform_error([](MathError e) { return e == MathError::domain_error ? MathError::undefined_value : e; });
    });
}
auto less_determinant(const Candidate& a, const Candidate& b) -> bool { return a.shape.log_determinant < b.shape.log_determinant; }

// The squared distance of each row x from the center c: |L^-1 (x - c)|^2 with L L' the covariance.
auto squared_distances(const RealMatrix& data, const Shape& s) -> Values {
    const std::size_t p = data.cols();
    Values out(data.rows());
    Values z(p);
    for (std::size_t i = 0; i < data.rows(); ++i) {
        const auto x = data.row(i);
        double sum = 0.0;
        for (std::size_t k = 0; k < p; ++k) {
            const auto l = s.factor.row(k);
            double v = x[k] - s.moments.means[k];
            for (std::size_t j = 0; j < k; ++j) {
                v -= l[j] * z[j];
            }
            z[k] = v / l[k];
            sum += z[k] * z[k];
        }
        out[i] = sum;
    }
    return out;
}
// The h rows with the smallest distances, ascending; of equal distances the first rows.
auto nearest(const Values& distances, std::size_t h) -> Rows {
    Rows order = std::views::iota(std::size_t{0}, distances.size()) | std::ranges::to<Rows>();
    const auto closer = [&](std::size_t a, std::size_t b) { return distances[a] != distances[b] ? distances[a] < distances[b] : a < b; };
    std::ranges::nth_element(order, order.begin() + static_cast<std::ptrdiff_t>(h - 1), closer);
    order.resize(h);
    std::ranges::sort(order);
    return order;
}

// The h rows nearest to the center: the determinant of their covariance is not larger (Rousseeuw and Van Driessen 1999,
// theorem 1).
auto concentrated(const RealMatrix& data, const Shape& s, std::size_t h) -> Result<Candidate> { return candidate(data, nearest(squared_distances(data, s), h)); }

struct Descent {
    Candidate best;
    bool ended = false;
    int steps = 0;
};
auto settled(const RealMatrix& data, Candidate start, std::size_t h) -> Result<Candidate> {
    return try_while(Descent{.best = std::move(start)}, [](const Descent& d) { return !d.ended && d.steps < 200; },
                     [&](Descent d) {
                         return concentrated(data, d.best.shape, h).transform([&](Candidate next) {
                             d.ended = !less_determinant(next, d.best);
                             ++d.steps;
                             if (!d.ended) {
                                 d.best = std::move(next);
                             }
                             return std::move(d);
                         });
                     })
        .transform([](Descent d) { return std::move(d.best); });
}

// --- All subsets ------------------------------------------------------------------------

// C(n, k), or a number above kAllSubsets.
auto subsets(std::uint64_t n, std::uint64_t k) -> std::uint64_t {
    std::uint64_t out = 1;
    for (std::uint64_t i = 1; i <= std::min(k, n - k) && out <= kAllSubsets; ++i) {
        out = out * (n - i + 1) / i;
    }
    return out;
}
// The next set in lexicographic order; false after the last.
auto advance_subset(Rows& rows, std::size_t n) -> bool {
    std::size_t limit = n;
    for (std::size_t i = rows.size(); i-- > 0; --limit) {
        if (rows[i] + 1 < limit) {
            std::size_t next = rows[i];
            std::ranges::generate(std::span{rows}.subspan(i), [&] { return ++next; });
            return true;
        }
    }
    return false;
}
auto best_of_all(const RealMatrix& data, std::size_t h) -> Result<Candidate> {
    Rows rows = std::views::iota(std::size_t{0}, h) | std::ranges::to<Rows>();
    return candidate(data, rows).and_then([&](Candidate best) {
        bool more = advance_subset(rows, data.rows());
        return try_repeat([&] { return more; },
                          [&] {
                              return candidate(data, rows).transform([&](Candidate next) {
                                  if (less_determinant(next, best)) {
                                      best = std::move(next);
                                  }
                                  more = advance_subset(rows, data.rows());
                              });
                          })
            .transform([&] { return std::move(best); });
    });
}

// --- Random starts ----------------------------------------------------------------------------

// The shape of `size` random rows, or of more when these lie on a hyperplane.
auto random_shape(const RealMatrix& data, std::size_t size, std::size_t h, Rng& rng) -> Result<Shape> {
    return sampling::floyd_sample(rng, data.rows(), size)
        .and_then([&](Rows rows) { return candidate(data, std::move(rows)); })
        .transform([](Candidate c) { return std::move(c.shape); })
        .or_else([&](MathError e) { return e == MathError::undefined_value && size < h ? random_shape(data, std::min(h, size + 1 + size / 4), h, rng) : fail<Shape>(e); });
}
auto best_of_random(const RealMatrix& data, std::size_t h, const RobustCovarianceOptions& options) -> Result<Candidate> {
    Rng rng = Rng::seeded(options.seed);
    const std::size_t n = data.rows();
    const std::size_t p = data.cols();
    const std::size_t small = std::min(n, kSampleRows);
    return sampling::floyd_sample(rng, n, small).and_then([&](const Rows& chosen) {
        const RealMatrix part = small == n ? data : selected(data, chosen);
        const std::size_t part_h = small == n ? h : std::max(p + 1, h * small / n);
        std::vector<Candidate> best;
        const auto keep = [&](Candidate c) {
            if (std::ranges::none_of(best, [&](const Candidate& b) { return b.rows == c.rows; })) {
                const auto place = std::ranges::upper_bound(best, c, less_determinant);
                best.insert(place, std::move(c));
                if (best.size() > kBest) {
                    best.pop_back();
                }
            }
        };
        const auto start = [&](int) {
            return random_shape(part, p + 1, part_h, rng)
                .and_then([&](const Shape& s) { return concentrated(part, s, part_h); })
                .and_then([&](const Candidate& c) { return concentrated(part, c.shape, part_h); })
                .transform(keep)
                // Of all the data, h rows on a hyperplane are the answer; of a part of it they are only a bad start.
                .or_else([&](MathError e) { return small < n && e == MathError::undefined_value ? Result<void>{} : fail<void>(e); });
        };
        return try_for_each(std::views::iota(0, options.starts), start)
            .and_then([&] {
                return try_transform(best, [&](const Candidate& c) {
                    return concentrated(data, c.shape, h).and_then([&](Candidate d) { return settled(data, std::move(d), h); });
                });
            })
            .and_then([](std::vector<Candidate> ends) {
                const auto least = std::ranges::min_element(ends, less_determinant);
                return least == ends.end() ? fail<Candidate>(MathError::undefined_value) : Result<Candidate>{std::move(*least)};
            });
    });
}

// The factor that makes the covariance of the inner share q of normal data that of all of them: q / P(chi^2_(p+2) <= c) with
// P(chi^2_p <= c) = q (Croux and Haesbroeck 1999).
auto consistency(std::size_t p, double q) -> Result<double> {
    const double k = static_cast<double>(p);
    return q >= 1.0 ? Result<double>{1.0} : chi2_quantile(k, q).and_then([&](double c) { return chi2_cdf(k + 2.0, c); }).transform([&](double inner) { return q / inner; });
}

}  // namespace

auto minimum_covariance_determinant(const RealMatrix& data, const RobustCovarianceOptions& options) -> Result<RobustCovariance> {
    const std::size_t n = data.rows();
    const std::size_t p = data.cols();
    if (p == 0 || n < p + 2 || options.starts < 1) {
        return fail<RobustCovariance>();
    }
    const std::size_t least = (n + p + 1) / 2;
    const std::size_t h = options.subset == 0 ? least : options.subset;
    if (h < least || h > n) {
        return fail<RobustCovariance>();
    }
    if (n > 100'000 || p > 50 || options.starts > 10'000) {
        return fail<RobustCovariance>(MathError::not_implemented);
    }
    const bool all = subsets(n, h) <= kAllSubsets;
    return (all ? best_of_all(data, h) : best_of_random(data, h, options)).and_then([&](const Candidate& c) {
        const double share = static_cast<double>(h) / static_cast<double>(n);
        return zip_results(consistency(p, share), consistency(p, kInside), chi2_quantile(static_cast<double>(p), kInside)).and_then(unpacked([&](double raw, double final_factor, double edge) {
            const Values first = squared_distances(data, c.shape);
            Rows inside = std::views::iota(std::size_t{0}, n) | std::views::filter([&](std::size_t i) { return first[i] <= edge * raw; }) | std::ranges::to<Rows>();
            return candidate(data, std::move(inside)).transform([&](Candidate s) {
                Values distances = squared_distances(data, s.shape);
                std::ranges::transform(distances, distances.begin(), [&](double d) { return std::sqrt(d / final_factor); });
                RealMatrix covariance = std::move(s.shape.moments.covariance);
                for (std::size_t i = 0; i < p; ++i) {
                    const auto row = covariance.row(i);
                    std::ranges::transform(row, row.begin(), [&](double v) { return v * final_factor; });
                }
                return RobustCovariance{.center = std::move(s.shape.moments.means), .covariance = std::move(covariance), .distances = std::move(distances),
                                        .subset = c.rows, .log_determinant = c.shape.log_determinant, .exact = all};
            });
        }));
    });
}

}  // namespace nimblecas
