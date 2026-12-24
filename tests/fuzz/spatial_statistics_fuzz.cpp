// Fuzz tests for nimblecas.spatial_statistics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws: sums over all pairs written out here, the mean and variance of each autocorrelation over all orders of a few values,
// a variogram found again from its own values, the equations of kriging, and what a shift, a turn and a change of units do.

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.fuzz;
import nimblecas.railway;
import nimblecas.rng;
import nimblecas.spatial_statistics;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, double b, double size, double tolerance = 1e-10) -> bool { return std::abs(a - b) <= tolerance * size; }

auto points_of(fuzz::Source& s, std::size_t n, std::size_t d) -> RealMatrix {
    RealMatrix out(n, d);
    std::ranges::generate(out.entries(), [&] { return 10.0 * s.unit(); });
    return out;
}
auto values_of(fuzz::Source& s, std::size_t n) -> Values {
    Values out(n);
    std::ranges::generate(out, [&] { return 6.0 * s.unit() - 3.0; });
    return out;
}
auto apart(const RealMatrix& p, std::size_t i, std::size_t j) -> double {
    double sum = 0.0;
    for (std::size_t k = 0; k < p.cols(); ++k) {
        sum += std::pow(p(i, k) - p(j, k), 2);
    }
    return std::sqrt(sum);
}

auto pairs(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 2 + s.below(14);
    const RealMatrix p = points_of(s, n, 1 + s.below(3));
    const Values z = values_of(s, n);
    const double first = s.unit();
    const Values edges{first, first + 2.0, first + 5.0, 30.0};
    return empirical_variogram(p, z, edges)
        .transform([&](const std::vector<VariogramBin>& bins) {
            std::size_t used = 0;
            for (std::size_t b = 0; b + 1 < edges.size(); ++b) {
                const std::size_t next = b + 1;
                double sum = 0.0;
                double count = 0.0;
                for (std::size_t i = 0; i < n; ++i) {
                    for (std::size_t j = 0; j < n; ++j) {
                        const double h = apart(p, i, j);
                        if (i != j && h > edges[b] && h <= edges[next]) {
                            sum += std::pow(z[i] - z[j], 2) / 2.0;
                            count += 1.0;
                        }
                    }
                }
                if (count > 0.0) {
                    if (used >= bins.size() || 2.0 * static_cast<double>(bins[used].pairs) != count || !near(bins[used].semivariance, sum / count, 20.0, 1e-13)) {
                        return fuzz::Verdict{"a bin"};
                    }
                    ++used;
                }
            }
            return holds(used == bins.size(), "bins without pairs");
        })
        .value_or("an error");
}
// Bins made from a model give it back.
auto refit(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Variogram model{.kind = static_cast<VariogramKind>(s.below(5)), .nugget = s.chance(0.3) ? 0.0 : s.unit(), .sill = 0.5 + 3.0 * s.unit(), .range = 1.5 + 5.0 * s.unit()};
    std::vector<VariogramBin> bins;
    for (int k = 1; k <= 10; ++k) {
        const double h = k + 0.5 * s.unit();
        bins.push_back({.distance = h, .semivariance = variogram_value(model, h).value_or(-1.0), .pairs = 10 + s.below(50)});
    }
    return fit_variogram(bins, model.kind)
        .transform([&](const VariogramFit& f) {
            const bool same = std::ranges::all_of(bins, [&](const VariogramBin& b) { return near(variogram_value(f.model, b.distance).value_or(-1.0), b.semivariance, 5.0, 1e-5); });
            return holds(same && f.squares < 1e-8, "the model");
        })
        .value_or("an error");
}

struct Field {
    RealMatrix points;
    Values values;
    Variogram model;
    KrigingTrend trend;
};
auto field_of(fuzz::Source& s) -> Field {
    const std::size_t n = 5 + s.below(12);
    Field f{.points = points_of(s, n, 1 + s.below(3)), .values = values_of(s, n), .trend = static_cast<KrigingTrend>(s.below(3))};
    f.model = {.kind = static_cast<VariogramKind>(s.below(f.trend == KrigingTrend::known ? 4 : 5)), .nugget = 0.05 + s.unit(), .sill = 0.1 + 3.0 * s.unit(), .range = 0.5 + 8.0 * s.unit()};
    return f;
}
// The variance of the error of the weights is the least one: the prediction is linear in the values, reproduces the terms of the
// trend, and agrees with the prediction from the other points at each point left out.
auto predictions(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Field f = field_of(s);
    const std::size_t n = f.points.rows();
    const std::size_t d = f.points.cols();
    const Values place = values_of(s, d);
    Values plane(n);
    double there = 1.5;
    for (std::size_t j = 0; j < d; ++j) {
        there += place[j] * (static_cast<double>(j) - 0.5);
    }
    for (std::size_t i = 0; i < n; ++i) {
        plane[i] = 1.5;
        for (std::size_t j = 0; j < d; ++j) {
            plane[i] += f.points(i, j) * (static_cast<double>(j) - 0.5);
        }
    }
    const Values trend = f.trend == KrigingTrend::linear ? plane : Values(n, 1.5);
    const double expected = f.trend == KrigingTrend::linear ? there : 1.5;
    Values sum(n);
    std::ranges::transform(f.values, trend, sum.begin(), [](double a, double b) { return 2.0 * a + b; });
    const auto predict = [&](const Values& values, double mean) { return Kriging::make(f.points, values, f.model, f.trend, mean).and_then([&](const Kriging& k) { return k.at(place); }); };
    const std::size_t out = s.below(n);
    RealMatrix fewer(n - 1, d);
    Values others;
    for (std::size_t i = 0; i < n; ++i) {
        if (i != out) {
            std::ranges::copy(f.points.row(i), fewer.row(others.size()).begin());
            others.push_back(f.values[i]);
        }
    }
    return zip_results(predict(f.values, 0.25), predict(trend, 1.5), predict(sum, 2.0), Kriging::make(f.points, f.values, f.model, f.trend, 0.25),
                       Kriging::make(fewer, others, f.model, f.trend, 0.25).and_then([&](const Kriging& k) { return k.at(f.points.row(out)); }))
        .transform(unpacked([&](const KrigingPrediction& a, const KrigingPrediction& b, const KrigingPrediction& c, const Kriging& k, const KrigingPrediction& without) {
            const double size = 100.0 * (1.0 + a.variance);
            if (!near(b.value, expected, size) || !near(c.value, 2.0 * a.value + b.value, size) || !near(a.variance, c.variance, size)) {
                return fuzz::Verdict{"linear in the values, and exact for the trend"};
            }
            if (k.left_out().size() != n || !near(k.left_out()[out].value, without.value, 100.0 * size) || !near(k.left_out()[out].variance, without.variance, 100.0 * size)) {
                return fuzz::Verdict{"without one point"};
            }
            return holds(a.variance >= f.model.nugget, "the variance");
        }))
        .value_or("an error");
}

auto weights_among(fuzz::Source& s, std::size_t n) -> SpatialWeights {
    SpatialWeights w{.size = n, .links = {}};
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i != j && s.chance(0.6)) {
                w.links.push_back({.from = i, .to = j, .weight = 0.1 + s.unit()});
            }
        }
    }
    w.links.push_back({.from = 0, .to = 1, .weight = 2.0});
    std::ranges::sort(w.links, {}, [](const SpatialLink& l) { return std::tuple{l.from, l.to, -l.weight}; });
    const auto twice = std::ranges::unique(w.links, [](const SpatialLink& a, const SpatialLink& b) { return a.from == b.from && a.to == b.to; });
    w.links.erase(twice.begin(), twice.end());
    return w;
}
// The mean and the variance of a statistic over all orders of the values.
template <class Statistic>
auto over_orders(Values z, Statistic statistic) -> std::array<double, 2> {
    std::ranges::sort(z);
    double count = 0.0;
    double mean = 0.0;
    double square = 0.0;
    do {
        const double v = statistic(z);
        count += 1.0;
        mean += v;
        square += v * v;
    } while (std::ranges::next_permutation(z).found);
    mean /= count;
    return {mean, square / count - mean * mean};
}
auto orders(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 4 + s.below(3);
    const Values z = values_of(s, n);
    const SpatialWeights w = weights_among(s, n);
    const std::size_t one = s.below(n);
    const double own = 2.0 * s.unit();
    const auto centered = [&](const Values& v) {
        const double mean = std::ranges::fold_left(v, 0.0, std::plus{}) / static_cast<double>(n);
        Values d = v;
        std::ranges::transform(d, d.begin(), [&](double x) { return x - mean; });
        return d;
    };
    const Values d0 = centered(z);
    const double squares = std::ranges::fold_left(d0, 0.0, [](double sum, double v) { return sum + v * v; });
    const double all = std::ranges::fold_left(w.links, 0.0, [](double sum, const SpatialLink& l) { return sum + l.weight; });
    const double size = static_cast<double>(n);
    const auto moran = [&](const Values& v) {
        const Values d = centered(v);
        return size / all / squares * std::ranges::fold_left(w.links, 0.0, [&](double sum, const SpatialLink& l) { return sum + l.weight * d[l.from] * d[l.to]; });
    };
    const auto geary = [&](const Values& v) { return (size - 1.0) / (2.0 * all * squares) * std::ranges::fold_left(w.links, 0.0, [&](double sum, const SpatialLink& l) { return sum + l.weight * std::pow(v[l.from] - v[l.to], 2); }); };
    const auto lag = [&](const Values& d) { return std::ranges::fold_left(w.links, 0.0, [&](double sum, const SpatialLink& l) { return sum + (l.from == one ? l.weight * d[l.to] : 0.0); }); };
    const auto local = [&](const Values& v) {
        const Values d = centered(v);
        return d[one] * lag(d) / (squares / size);
    };
    const auto spot = [&](const Values& v) {
        const Values d = centered(v);
        return lag(d) + own * d[one];
    };
    return zip_results(moran_test(z, w), geary_test(z, w), local_moran(z, w), hot_spots(z, w, own))
        .transform(unpacked([&](const AutocorrelationTest& a, const AutocorrelationTest& b, const std::vector<AutocorrelationTest>& c, const std::vector<HotSpot>& h) {
            const auto agrees = [&](const AutocorrelationTest& t, auto f) {
                const auto [mean, variance] = over_orders(z, f);
                return near(t.statistic, f(z), 10.0) && near(t.expected, mean, 10.0) && near(t.variance, variance, 100.0);
            };
            if (!agrees(a, moran) || !agrees(b, geary) || !agrees(c[one], local)) {
                return fuzz::Verdict{"over all orders"};
            }
            const auto [mean, variance] = over_orders(z, spot);
            return holds(near(mean, 0.0, 10.0) && (variance < 1e-9 || near(h[one].z, spot(z) / std::sqrt(variance), 10.0, 1e-7)), "the hot spots over all orders");
        }))
        .value_or("an error");
}
auto neighbourhoods(std::uint64_t seed, std::size_t k, double radius) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = k + 1 + s.below(20);
    RealMatrix p = points_of(s, n, 1 + s.below(3));
    if (s.chance(0.3)) {
        std::ranges::transform(p.entries(), p.entries().begin(), [](double v) { return std::round(v / 4.0); });  // points at one place
    }
    return zip_results(neighbour_weights(p, k), distance_weights(p, radius, false))
        .transform(unpacked([&](const SpatialWeights& a, const SpatialWeights& b) {
            std::vector<double> farthest(n);
            std::vector<std::size_t> count(n);
            for (const SpatialLink& l : a.links) {
                farthest[l.from] = std::max(farthest[l.from], apart(p, l.from, l.to));
                ++count[l.from];
            }
            std::size_t near_pairs = 0;
            for (std::size_t i = 0; i < n; ++i) {
                std::size_t closer = 0;
                for (std::size_t j = 0; j < n; ++j) {
                    closer += i != j && apart(p, i, j) < farthest[i] * (1.0 - 1e-12) ? 1 : 0;
                    near_pairs += i != j && apart(p, i, j) <= radius ? 1 : 0;
                }
                if (count[i] != k || closer >= k) {
                    return fuzz::Verdict{"the nearest"};
                }
            }
            return holds(near_pairs == b.links.size() && std::ranges::none_of(a.links, [](const SpatialLink& l) { return l.from == l.to; }), "the pairs");
        }))
        .value_or("an error");
}
// K does not change when the axes are exchanged or one is reflected, grows with the square of the unit, and without a correction
// it counts the pairs.
auto symmetries(std::uint64_t seed, std::size_t which) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto correction = static_cast<EdgeCorrection>(which);
    const Window w{.left = -1.0, .bottom = 2.0, .right = 5.0, .top = 6.0};
    Rng rng = Rng::seeded(seed);
    const std::size_t n = 2 + s.below(30);
    const Values radii{0.7, 3.4 * s.unit(), 2.1};
    return uniform_points(w, n, rng)
        .and_then([&](const RealMatrix& p) {
            RealMatrix q(n, 2);
            for (std::size_t i = 0; i < n; ++i) {
                q(i, 0) = 2.0 * (p(i, 1) - 2.0);
                q(i, 1) = 2.0 * (5.0 - p(i, 0));
            }
            const Values twice = radii | std::views::transform([](double r) { return 2.0 * r; }) | std::ranges::to<Values>();
            return zip_results(ripley_k(p, w, radii, correction), ripley_k(q, {.left = 0.0, .bottom = 0.0, .right = 8.0, .top = 12.0}, twice, correction)).transform(unpacked([&](const Values& a, const Values& b) {
                for (std::size_t r = 0; r < radii.size(); ++r) {
                    double count = 0.0;
                    for (std::size_t i = 0; i < n; ++i) {
                        for (std::size_t j = 0; j < n; ++j) {
                            count += i != j && apart(p, i, j) <= radii[r] ? 24.0 / static_cast<double>(n * (n - 1)) : 0.0;
                        }
                    }
                    if (!near(4.0 * a[r], b[r], 1000.0) || !(which == 0 ? near(a[r], count, 100.0) : a[r] >= count - 1e-9)) {
                        return fuzz::Verdict{"exchanged axes, or the count"};
                    }
                }
                return fuzz::pass();
            }));
        })
        .value_or("an error");
}
// Both corrections make the estimate unbiased for uniform points: the mean over many patterns is pi r^2.
auto unbiased(std::uint64_t seed) -> fuzz::Verdict {
    constexpr int kPatterns = 400;
    const Window w{.left = 0.0, .bottom = 0.0, .right = 3.0, .top = 2.0};
    Rng rng = Rng::seeded(seed);
    const Values radii{1.1};
    for (const EdgeCorrection c : {EdgeCorrection::translation, EdgeCorrection::isotropic}) {
        double mean = 0.0;
        double square = 0.0;
        for (int k = 0; k < kPatterns; ++k) {
            const double v = uniform_points(w, 12, rng).and_then([&](const RealMatrix& p) { return ripley_k(p, w, radii, c); }).transform([](const Values& k1) { return k1.front(); }).value_or(1e9);
            mean += v / kPatterns;
            square += v * v / kPatterns;
        }
        const double error = std::sqrt((square - mean * mean) / kPatterns);
        if (!near(mean, std::numbers::pi * 1.21, 6.0 * error, 1.0)) {
            return std::format("the mean {} for {}, with the standard error {}", mean, std::numbers::pi * 1.21, error);
        }
    }
    return fuzz::pass();
}
auto cells(std::uint64_t seed, std::size_t rows, std::size_t columns) -> fuzz::Verdict {
    Rng rng = Rng::seeded(seed);
    const Window w{.left = 1.0, .bottom = -1.0, .right = 2.0, .top = 4.0};
    if (rows * columns == 1) {
        return fuzz::skip();
    }
    return poisson_points(w, 9.0, rng)
        .and_then([&](const RealMatrix& p) {
            return p.rows() == 0 ? Result<fuzz::Verdict>{fuzz::skip()} : quadrat_test(p, w, rows, columns).transform([&](const QuadratTest& q) {
                const std::size_t total = std::ranges::fold_left(q.counts, std::size_t{0}, std::plus{});
                std::size_t first = 0;
                for (std::size_t i = 0; i < p.rows(); ++i) {
                    first += p(i, 0) < 1.0 + 1.0 / static_cast<double>(columns) && p(i, 1) < -1.0 + 5.0 / static_cast<double>(rows) ? 1 : 0;
                }
                return holds(total == p.rows() && first == q.counts.front() && q.p_value >= 0.0 && q.p_value <= 1.0, "the counts");
            });
        })
        .value_or("an error");
}
auto randomness(std::uint64_t seed) -> fuzz::Verdict {
    Rng rng = Rng::seeded(seed);
    const Window w{.left = 0.0, .bottom = 0.0, .right = 1.0, .top = 1.0};
    const Values radii{0.05, 0.1, 0.2};
    // Points on a tenth of the window are a cluster.
    return zip_results(uniform_points({.left = 0.4, .bottom = 0.4, .right = 0.7, .top = 0.7}, 25, rng).and_then([&](const RealMatrix& p) { return randomness_test(p, w, radii, 39, seed); }),
                       uniform_points(w, 25, rng).and_then([&](const RealMatrix& p) { return randomness_test(p, w, radii, 39, seed); }))
        .transform(unpacked([](const RandomnessTest& a, const RandomnessTest& b) { return holds(near(a.p_value, 1.0 / 40.0, 1.0) && b.p_value >= 1.0 / 40.0 && b.p_value <= 1.0, "a cluster"); }))
        .value_or("an error");
}

// Whatever the numbers are: values or an error.
auto two_columns(const Values& v) -> RealMatrix {
    RealMatrix out(v.size() / 2, 2);
    std::ranges::copy(std::span{v}.first(out.entries().size()), out.entries().begin());
    return out;
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto to_size = [](std::int64_t v) { return static_cast<std::size_t>(v); };
    const auto small = fuzz::mapped(fuzz::integers(1, 6), to_size);
    const auto any = fuzz::any_real();
    const auto many = fuzz::vectors_of(any, 0, 16);
    const auto some = fuzz::mixed(fuzz::reals(-9.0, 9.0), any, 0.03);
    const auto kind = fuzz::integers(0, 5);
    const auto model = [](std::int64_t k, double nugget, double sill, double range) { return Variogram{.kind = static_cast<VariogramKind>(k), .nugget = nugget, .sill = sill, .range = range}; };
    const auto weights = [](const Values& v) {
        SpatialWeights w{.size = v.size(), .links = {}};
        for (std::size_t i = 1; i < v.size(); ++i) {
            w.links.push_back({.from = i, .to = i - 1, .weight = std::abs(v[i])});
        }
        return w;
    };
    const auto window = [](const Values& v) { return v.size() < 4 ? Window{} : Window{.left = std::min(v[0], v[1]), .bottom = std::min(v[2], v[3]), .right = std::max(v[0], v[1]), .top = std::max(v[2], v[3])}; };
    const auto sides = fuzz::vectors_of(fuzz::mixed(fuzz::one_of(Values{0.0, 1.0}), any, 0.1), 4, 4);
    return fuzz::Suite("fuzz: nimblecas.spatial_statistics", 150)
        .function("empirical_variogram", pairs, seeds)
        .function("fit_variogram", refit, seeds)
        .law("kriging", predictions, seeds)
        .function("moran_test", orders, seeds)
        .function("geary_test", orders, seeds)
        .function("local_moran", orders, seeds)
        .function("hot_spots", orders, seeds)
        .function("neighbour_weights", neighbourhoods, seeds, small, fuzz::reals(0.1, 9.0))
        .function("distance_weights", neighbourhoods, seeds, small, fuzz::reals(0.1, 9.0))
        .function("ripley_k", symmetries, seeds, fuzz::mapped(fuzz::integers(0, 2), to_size))
        .function("uniform_points", unbiased, seeds)
        .function("quadrat_test", cells, seeds, small, small)
        .function("poisson_points", cells, seeds, small, small)
        .function("randomness_test", randomness, seeds)
        .function("variogram_value", [=](std::int64_t k, double nugget, double sill, double range, double h) { return variogram_value(model(k, nugget, sill, range), h); }, kind, any, any, any, any)
        .function("empirical_variogram", [](const Values& p, const Values& z, const Values& edges) { return empirical_variogram(two_columns(p), z, edges).transform([](const auto& b) { return b.size(); }); }, fuzz::vectors_of(some, 16, 16),
                  fuzz::vectors_of(some, 8, 8), fuzz::one_of(std::vector<Values>{{0.0, 1.0, 9.0}, {0.0, 1e200, 1e300}, {1.0, 0.0}}))
        .function("moran_test", [=](const Values& z) { return moran_test(z, weights(z)); }, many)
        .function("geary_test", [=](const Values& z) { return geary_test(z, weights(z)); }, many)
        .function("local_moran", [=](const Values& z) { return local_moran(z, weights(z)); }, many)
        .function("hot_spots", [=](const Values& z, double own) { return hot_spots(z, weights(z), own); }, many, any)
        .function("nearest_neighbour_test", [=](const Values& p, const Values& v) { return nearest_neighbour_test(two_columns(p), window(v)); }, fuzz::vectors_of(fuzz::reals(0.0, 1.0), 14, 40), sides)
        .function("ripley_k", [=](const Values& p, const Values& r, const Values& v) { return ripley_k(two_columns(p), window(v), r); }, fuzz::vectors_of(fuzz::reals(0.0, 1.0), 4, 40),
                  fuzz::vectors_of(fuzz::mixed(fuzz::reals(0.0, 0.7), any, 0.1), 1, 4), sides)
        .function("fit_variogram", [=](const Values& h, const Values& g, std::int64_t k) {
            std::vector<VariogramBin> bins;
            for (std::size_t i = 0; i < std::min(h.size(), g.size()); ++i) {
                bins.push_back({.distance = std::abs(h[i]), .semivariance = std::abs(g[i]), .pairs = 1 + i});
            }
            return fit_variogram(bins, static_cast<VariogramKind>(k)).transform([](const VariogramFit& f) { return Values{f.model.nugget, f.model.sill, f.model.range, f.squares}; });
        }, many, many, kind)
        .run();
}
