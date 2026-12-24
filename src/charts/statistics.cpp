// Charts of samples.
// @author Olumuyiwa Oluwasanmi

module nimblecas.charts;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graphics;
import nimblecas.multivariate;
import nimblecas.nonparametric;
import nimblecas.plot;
import nimblecas.special;
import nimblecas.spectra;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::charts {

namespace {

using graphics::Anchor;
using graphics::Color;
using graphics::Point;
using graphics::Style;
using plot::series_color;

auto as_vector(std::span<const double> v) -> std::vector<double> { return {v.begin(), v.end()}; }

// Mean and standard deviation (of n), both scaled so that no square overflows.
auto mean_of(std::span<const double> v) -> double {
    double mean = 0.0;
    for (const double x : v) {
        mean += x / static_cast<double>(v.size());
    }
    return mean;
}
auto deviation_of(std::span<const double> v, double mean) -> double {
    double most = 0.0;
    for (const double x : v) {
        most = std::max(most, std::abs(x - mean));
    }
    double squares = 0.0;
    for (const double x : v) {
        const double z = most > 0.0 ? (x - mean) / most : 0.0;
        squares += z * z / static_cast<double>(v.size());
    }
    return most * std::sqrt(squares);
}

auto sound_sample(std::span<const double> v, std::size_t least, std::size_t most) -> Result<void> {
    return demand(v.size() >= least && finite(v)).and_then([&] { return demand(v.size() <= most, MathError::not_implemented); });
}
auto sound_pairs(std::span<const double> xs, std::span<const double> ys) -> Result<void> {
    return demand(xs.size() == ys.size()).and_then([&] { return sound_sample(xs, 1, plot::kMaxData); }).and_then([&] {
        return demand(finite(ys));
    });
}

// Limits with a width, for one value too.
auto spread(std::span<const double> values) -> std::array<double, 2> {
    const auto [lo, hi] = range_of(values);
    const double size = std::max({std::abs(lo), std::abs(hi), 1e-200});
    return hi - lo > 1e-9 * size ? std::array{lo, hi} : std::array{lo - 0.5 * size, hi + 0.5 * size};
}

auto cell_of(double v, const std::array<double, 2>& limits, std::size_t cells) -> std::size_t {
    const auto& [lo, hi] = limits;
    const double t = std::floor((0.5 * v - 0.5 * lo) / (0.5 * hi - 0.5 * lo) * static_cast<double>(cells) + 1e-9);
    return static_cast<std::size_t>(std::clamp(t, 0.0, static_cast<double>(cells - 1)));
}

}  // namespace

// --- Many variables -----------------------------------------------------------------------------------------

auto scatter_matrix(std::span<const Series> columns, const Options& options) -> Result<Scene> {
    const std::size_t n = columns.size();
    const std::size_t count = columns.empty() ? 0 : columns.front().values.size();
    const bool good = n >= 2 && count > 0 && std::ranges::all_of(columns, [count](const Series& s) {
        return s.values.size() == count && finite(s.values);
    });
    return demand(good)
        .and_then([&] { return demand(n <= 12 && count <= plot::kMaxData / (n * n), MathError::not_implemented); })
        .and_then([&] { return sheet(options); })
        .and_then([&](Sheet page) -> Result<Scene> {
            const auto parts = static_cast<double>(n);
            const graphics::Rect area{page.room.x + 34.0, page.room.y, page.room.width - 34.0, page.room.height - 18.0};
            const double wide = area.width / parts;
            const double tall = area.height / parts;
            if (wide < 24.0 || tall < 24.0) {
                return make_error<Scene>(MathError::domain_error);
            }
            std::vector<std::array<double, 2>> limits;
            for (const Series& s : columns) {
                const auto [lo, hi] = spread(s.values);
                limits.push_back({lo - 0.06 * (hi - lo), hi + 0.06 * (hi - lo)});
            }
            const auto part = [&](std::size_t k, double v) { return (v - limits[k].front()) / (limits[k].back() - limits[k].front()); };
            // Small numbers at the lower and the left border.
            const auto number = [&](Point at, double v, Anchor anchor) {
                plot::put_label(page.scene, {.at = at, .text = plot::short_number(v, 3), .size = 9.0, .color = page.theme.ink, .anchor = anchor});
            };
            for (std::size_t row = 0; row < n; ++row) {
                for (std::size_t column = 0; column < n; ++column) {
                    const graphics::Rect cell{area.x + wide * static_cast<double>(column) + 2.0, area.y + tall * static_cast<double>(row) + 2.0,
                                              wide - 4.0, tall - 4.0};
                    const auto& across = columns[column].values;
                    if (row == column) {
                        const auto bins = plot::histogram_bins(across, plot::BinRule::sturges).value_or(plot::Bins{});
                        const double most = bins.counts.empty() ? 1.0 : static_cast<double>(std::ranges::max(bins.counts));
                        for (const auto& [edges, c] : std::views::zip(bins.edges | std::views::adjacent<2>, bins.counts)) {
                            const auto& [lo, hi] = edges;
                            // The bins of equal values are wider than the values themselves.
                            const double x0 = cell.x + cell.width * std::clamp(part(column, lo), 0.0, 1.0);
                            const double x1 = cell.x + cell.width * std::clamp(part(column, hi), 0.0, 1.0);
                            const double top = cell.y + cell.height - 0.7 * cell.height * static_cast<double>(c) / most;
                            page.scene.add(graphics::Polygon{
                                .points = {{x0, cell.y + cell.height}, {x0, top}, {x1, top}, {x1, cell.y + cell.height}},
                                .style = {.fill = faded(series_color(0), 120), .stroke = page.theme.background, .width = 0.6, .dash = {}}});
                        }
                        plot::put_label(page.scene,
                                        {.at = {cell.x + 0.5 * cell.width, cell.y + 13.0},
                                         .text = graphics::fit_text(columns[row].label.empty() ? name_of({}, row) : columns[row].label, kLabel, cell.width - 4.0),
                                         .size = kLabel, .color = page.theme.ink, .anchor = Anchor::middle});
                    } else {
                        const double radius = std::clamp(0.012 * std::min(wide, tall), 0.8, 2.5);
                        for (const auto& [u, v] : std::views::zip(across, columns[row].values)) {
                            page.scene.add(graphics::Circle{{cell.x + cell.width * part(column, u), cell.y + cell.height * (1.0 - part(row, v))},
                                                            radius, Style::filled(faded(series_color(0), 170))});
                        }
                    }
                    page.scene.add(graphics::Polygon{.points = {{cell.x, cell.y},
                                                                {cell.x + cell.width, cell.y},
                                                                {cell.x + cell.width, cell.y + cell.height},
                                                                {cell.x, cell.y + cell.height}},
                                                     .style = Style::stroked(page.theme.ink, 0.8)});
                    if (row + 1 == n && wide > 50.0) {
                        for (const plot::Tick& t : plot::linear_ticks(limits[column].front(), limits[column].back(), 5).value_or(std::vector<plot::Tick>{})) {
                            const double p = part(column, t.value);
                            if (p > 0.08 && p < 0.92) {
                                number({cell.x + cell.width * p, cell.y + cell.height + 12.0}, t.value, Anchor::middle);
                            }
                        }
                    }
                    if (column == 0 && tall > 30.0) {
                        for (const plot::Tick& t : plot::linear_ticks(limits[row].front(), limits[row].back(), 5).value_or(std::vector<plot::Tick>{})) {
                            const double p = part(row, t.value);
                            if (p > 0.08 && p < 0.92) {
                                number({cell.x - 3.0, cell.y + cell.height * (1.0 - p) + 3.0}, t.value, Anchor::end);
                            }
                        }
                    }
                }
            }
            return std::move(page.scene);
        });
}

// --- A sample and a distribution --------------------------------------------------------------------------------

auto quantile_plot(std::span<const double> sample, const Options& options) -> Result<Scene> {
    return quantile_plot(sample, [](double p) { return normal_quantile(p).value_or(std::numeric_limits<double>::quiet_NaN()); }, options);
}

auto quantile_plot(std::span<const double> sample, const std::function<double(double)>& quantile, const Options& options)
    -> Result<Scene> {
    return demand(static_cast<bool>(quantile))
        .and_then([&] { return sound_sample(sample, 2, plot::kMaxData); })
        .and_then([&] {
            std::vector<double> sorted = as_vector(sample);
            std::ranges::sort(sorted);
            const auto n = static_cast<double>(sorted.size());
            std::vector<double> expected;
            std::vector<double> found;
            double i = 0.5;
            for (const double v : sorted) {
                const double q = quantile(i / n);
                if (finite(q)) {
                    expected.push_back(q);
                    found.push_back(v);
                }
                i += 1.0;
            }
            const double q1 = quantile(0.25);
            const double q3 = quantile(0.75);
            return demand(!expected.empty() && finite(q1) && finite(q3) && q1 < q3)
                .and_then([&] { return plot::box_stats(sorted); })
                .and_then([&](const plot::BoxStats& box) {
                    const double slope = (box.third_quartile - box.first_quartile) / (q3 - q1);
                    const auto line = [&](double q) { return box.first_quartile + slope * (q - q1); };
                    const auto [from, to] = range_of(expected);
                    Options o = options;
                    o.x_label = o.x_label.empty() ? "expected" : o.x_label;
                    o.y_label = o.y_label.empty() ? "sample" : o.y_label;
                    return plot::Plot(o)
                        .scatter(expected, found)
                        .line({from, to}, {line(from), line(to)})
                        .render();
                });
        });
}

auto probability_plot(std::span<const double> sample, const Options& options) -> Result<Scene> {
    return sound_sample(sample, 2, plot::kMaxData).and_then([&] {
        const double mean = mean_of(sample);
        const double deviation = deviation_of(sample, mean);
        return demand(deviation > 0.0).and_then([&] {
            return probability_plot(
                sample, [&](double x) { return normal_cdf((x - mean) / deviation).value_or(std::numeric_limits<double>::quiet_NaN()); }, options);
        });
    });
}

auto probability_plot(std::span<const double> sample, const std::function<double(double)>& distribution, const Options& options)
    -> Result<Scene> {
    return demand(static_cast<bool>(distribution))
        .and_then([&] { return sound_sample(sample, 1, plot::kMaxData); })
        .and_then([&] {
            std::vector<double> sorted = as_vector(sample);
            std::ranges::sort(sorted);
            std::vector<double> places;
            std::vector<double> values;
            double i = 0.5;
            for (const double v : sorted) {
                places.push_back(i / static_cast<double>(sorted.size()));
                values.push_back(distribution(v));
                i += 1.0;
            }
            Options o = options;
            o.x_label = o.x_label.empty() ? "part of the sample" : o.x_label;
            o.y_label = o.y_label.empty() ? "distribution" : o.y_label;
            return demand(std::ranges::all_of(values, [](double p) { return p >= -1e-9 && p <= 1.0 + 1e-9; })).and_then([&] {
                return plot::Plot(o).scatter(places, values).line({0.0, 1.0}, {0.0, 1.0}).render();
            });
        });
}

auto cumulative_plot(std::span<const double> sample, double confidence, const Options& options) -> Result<Scene> {
    return sound_sample(sample, 1, plot::kMaxData)
        .and_then([&] { return demand(confidence > 0.0 && confidence < 1.0); })
        .and_then([&] { return empirical_distribution(sample, confidence); })
        .and_then([&](const EmpiricalDistribution& f) {
            const auto [lo, hi] = spread(f.points);
            const double room = 0.05 * (hi - lo);
            // Stairs from 0 before the least value to 1 after the greatest.
            const auto stairs = [&, left = lo - room, right = hi + room](const std::vector<double>& levels, double before) {
                plot::Points out{{left, before}};
                double level = before;
                for (const auto& [x, y] : std::views::zip(f.points, levels)) {
                    out.push_back({x, level});
                    out.push_back({x, y});
                    level = y;
                }
                out.push_back({right, level});
                return out;
            };
            Board board{options, {}};
            const double width = std::min(f.half_width, 1.0);
            plot::Points band = stairs(f.upper, width);
            const plot::Points low = stairs(f.lower, 0.0);
            band.insert(band.end(), low.rbegin(), low.rend());
            board.polygon(std::move(band), Style::filled(faded(series_color(0), 50)));
            board.polygon(stairs(f.cdf, 0.0), Style::stroked(series_color(0), 1.8), false);
            preset(board.options.x_min, lo - room);
            preset(board.options.x_max, hi + room);
            return board.render();
        });
}

auto density_line(std::span<const double> sample) -> Result<plot::Points> {
    const auto [lo, hi] = spread(sample);
    const double width = kernel_bandwidth(sample, BandwidthRule::silverman).value_or(0.0);
    const double w = width > 0.0 ? width : 0.1 * (hi - lo);
    std::vector<double> at;
    for (int k = 0; k <= 160; ++k) {
        at.push_back(std::lerp(lo - 3.0 * w, hi + 3.0 * w, k / 160.0));
    }
    return kernel_density(sample, at, w).transform([&](const std::vector<double>& density) {
        plot::Points line;
        for (const auto& [x, y] : std::views::zip(at, density)) {
            line.push_back({x, y});
        }
        return line;
    });
}

auto paired_smooth_histogram(const Series& left, const Series& right, const Options& options) -> Result<Scene> {
    return sound_sample(left.values, 1, 20'000)
        .and_then([&] { return sound_sample(right.values, 1, 20'000); })
        .and_then([&] { return zip_results(density_line(left.values), density_line(right.values)); })
        .and_then(unpacked([&](const plot::Points& first, const plot::Points& second) {
            Board board{options, {}};
            const auto side = [&](const plot::Points& line, double sign, Color color) {
                plot::Points outline;
                std::ranges::transform(line, std::back_inserter(outline), [sign](Point p) { return Point{sign * p.y, p.x}; });
                plot::Points area = outline;
                area.push_back({0.0, line.back().x});
                area.push_back({0.0, line.front().x});
                board.polygon(std::move(area), Style::filled(faded(color, 110)));
                board.polygon(std::move(outline), Style::stroked(color, 1.8), false);
            };
            side(first, -1.0, series_color(0));
            side(second, 1.0, series_color(1));
            board.name(left.label, series_color(0));
            board.name(right.label, series_color(1));
            const double low = std::min(first.front().x, second.front().x);
            const double high = std::max(first.back().x, second.back().x);
            board.line({0.0, low}, {0.0, high}, Style::stroked(board.page().ink, 1.0));
            set_two_sides(board.options, std::max(std::ranges::max(first, {}, &Point::y).y, std::ranges::max(second, {}, &Point::y).y));
            return board.render();
        }));
}

auto smooth_histogram(std::span<const Series> samples, const Options& options) -> Result<Scene> {
    return demand(!samples.empty())
        .and_then([&] { return demand(samples.size() <= kMaxChartSeries, MathError::not_implemented); })
        .and_then([&] { return try_for_each(samples, [](const Series& s) { return sound_sample(s.values, 1, 20'000); }); })
        .and_then([&] {
            Board board{options, {}};
            double from = std::numeric_limits<double>::infinity();
            double to = -from;
            std::size_t i = 0;
            const auto draw = [&](const Series& s) {
                const Color color = series_color(i++);
                return density_line(s.values).transform([&](plot::Points line) {
                    from = std::min(from, line.front().x);
                    to = std::max(to, line.back().x);
                    plot::Points area = line;
                    area.push_back({line.back().x, 0.0});
                    area.push_back({line.front().x, 0.0});
                    board.polygon(std::move(area), Style::filled(faded(color, 70)));
                    board.polygon(std::move(line), Style::stroked(color, 1.8), false);
                    board.name(s.label, color);
                });
            };
            return try_for_each(samples, draw).and_then([&] {
                preset(board.options.x_min, from);
                preset(board.options.x_max, to);
                return board.render();
            });
        });
}

// --- Two variables -----------------------------------------------------------------------------------------------

auto density_histogram(std::span<const double> xs, std::span<const double> ys, std::size_t columns, std::size_t rows,
                       const Options& options) -> Result<Scene> {
    return sound_pairs(xs, ys)
        .and_then([&] { return demand(columns >= 1 && rows >= 1); })
        .and_then([&] { return demand(columns <= 200 && rows <= 200, MathError::not_implemented); })
        .and_then([&] {
            const auto across = spread(xs);
            const auto along = spread(ys);
            std::map<std::pair<std::size_t, std::size_t>, double> counts;
            double most = 0.0;
            for (const auto& [x, y] : std::views::zip(xs, ys)) {
                double& c = counts[{cell_of(y, along, rows), cell_of(x, across, columns)}];
                c += 1.0;
                most = std::max(most, c);
            }
            plot::DataImage image{across.front(), across.back(), along.front(), along.back(), columns, rows, {}};
            for (std::size_t j = rows; j-- > 0;) {
                for (std::size_t i = 0; i < columns; ++i) {
                    const auto found = counts.find({j, i});
                    image.pixels.push_back(found == counts.end() ? Color{0, 0, 0, 0} : mapped(options, found->second / most));
                }
            }
            Board board{options, {}};
            board.layer.shapes.emplace_back(std::move(image));
            board.layer.values = {0.0, most};
            board.layer.tight = true;
            return board.render();
        });
}

auto hexagon_histogram(std::span<const double> xs, std::span<const double> ys, std::size_t across, const Options& options)
    -> Result<Scene> {
    return sound_pairs(xs, ys)
        .and_then([&] { return demand(across >= 2); })
        .and_then([&] { return demand(across <= 100, MathError::not_implemented); })
        .and_then([&] {
            const auto x_limits = spread(xs);
            const auto y_limits = spread(ys);
            const double wide = (x_limits.back() - x_limits.front()) / static_cast<double>(across);
            // Hexagons with a corner at the top that are regular on a square area.
            const double tall = (y_limits.back() - y_limits.front()) / static_cast<double>(across) * 1.1547005383792515;
            // Two lattices of rows 3/2 sides of a hexagon apart; the nearer centre has the point.
            const double step = 1.5 * tall;
            std::map<std::pair<std::int64_t, std::int64_t>, double> counts;  // in half steps
            double most = 0.0;
            for (const auto& [x, y] : std::views::zip(xs, ys)) {
                const double u = (x - x_limits.front()) / wide;
                const double v = (y - y_limits.front()) / step;
                const std::array<std::int64_t, 2> whole{std::llround(u), std::llround(v)};
                const std::array<std::int64_t, 2> half{static_cast<std::int64_t>(std::floor(u)), static_cast<std::int64_t>(std::floor(v))};
                const auto far = [](double a, double b) { return a * a + 3.0 * b * b; };
                const double first = far(u - static_cast<double>(whole[0]), v - static_cast<double>(whole[1]));
                const double second = far(u - static_cast<double>(half[0]) - 0.5, v - static_cast<double>(half[1]) - 0.5);
                double& c = first <= second * (1.0 + 1e-9) ? counts[{2 * whole[1], 2 * whole[0]}] : counts[{2 * half[1] + 1, 2 * half[0] + 1}];
                c += 1.0;
                most = std::max(most, c);
            }
            Board board{options, {}};
            for (const auto& [place, c] : counts) {
                const auto& [j, i] = place;
                const double x = x_limits.front() + 0.5 * wide * static_cast<double>(i);
                const double y = y_limits.front() + 0.5 * step * static_cast<double>(j);
                const double h = 0.25 * tall;
                board.polygon({{x, y + 2.0 * h},
                               {x + 0.5 * wide, y + h},
                               {x + 0.5 * wide, y - h},
                               {x, y - 2.0 * h},
                               {x - 0.5 * wide, y - h},
                               {x - 0.5 * wide, y + h}},
                              Style::filled(mapped(options, c / most)));
            }
            board.layer.values = {0.0, most};
            return board.render();
        });
}

// --- A series against itself --------------------------------------------------------------------------------------

auto lag_plot(std::span<const double> values, std::size_t lag, const Options& options) -> Result<Scene> {
    return sound_sample(values, 2, plot::kMaxData).and_then([&] { return demand(lag >= 1 && lag < values.size()); }).and_then([&] {
        Options o = options;
        o.x_label = o.x_label.empty() ? "x(t)" : o.x_label;
        o.y_label = o.y_label.empty() ? std::format("x(t+{})", lag) : o.y_label;
        return plot::Plot(o).scatter(as_vector(values.first(values.size() - lag)), as_vector(values.subspan(lag))).render();
    });
}

auto correlogram(std::span<const double> values, std::size_t lags, const Options& options) -> Result<Scene> {
    return sound_sample(values, 2, plot::kMaxData)
        .and_then([&] { return demand(lags >= 1 && lags < values.size()); })
        .and_then([&] { return demand(lags <= 1000, MathError::not_implemented); })
        .and_then([&] {
            const double mean = mean_of(values);
            const double deviation = deviation_of(values, mean);
            std::vector<double> centred;
            for (const double v : values) {
                centred.push_back(deviation > 0.0 ? (v - mean) / deviation : 0.0);
            }
            return demand(deviation > 0.0).and_then([&] { return spectra::autocorrelation(centred, lags); });
        })
        .and_then([&](const std::vector<double>& r) {
            std::vector<double> places;
            std::vector<double> heights;
            for (const double v : r) {
                places.push_back(static_cast<double>(places.size()));
                heights.push_back(v / r.front());
            }
            const double bound = 1.96 / std::sqrt(static_cast<double>(values.size()));
            const double end = static_cast<double>(lags) + 0.5;
            Options o = options;
            o.x_label = o.x_label.empty() ? "lag" : o.x_label;
            preset(o.x_min, -0.5);
            preset(o.x_max, end);
            return band_layer(std::array{-0.5, end}, std::array{-bound, -bound}, std::array{bound, bound}, faded(series_color(1), 60))
                .and_then([&](plot::ShapeLayer band) {
                    return plot::Plot(o).shapes(std::move(band)).stem(places, heights).render();
                });
        });
}

// --- Trees and tables -----------------------------------------------------------------------------------------------

auto dendrogram_chart(std::span<const ClusterMerge> merges, std::span<const std::string> names, const Options& options)
    -> Result<Scene> {
    const std::size_t n = merges.size() + 1;
    std::vector<bool> used(n + merges.size(), false);
    bool good = !merges.empty() && (names.empty() || names.size() == n);
    std::size_t made = n;
    for (const ClusterMerge& m : merges) {
        good = good && m.first < made && m.second < made && m.first != m.second && finite(m.distance) && m.distance >= 0.0 &&
               !used.at(m.first) && !used.at(m.second);
        if (good) {
            used.at(m.first) = true;
            used.at(m.second) = true;
        }
        ++made;
    }
    return demand(good).and_then([&] { return demand(n <= 500, MathError::not_implemented); }).and_then([&] {
        // The leaves from left to right, by a walk from the last merge.
        std::vector<double> place(n + merges.size(), 0.0);
        std::vector<plot::Tick> ticks;
        std::vector<std::size_t> open{n + merges.size() - 1};
        while (!open.empty()) {
            const std::size_t node = open.back();
            open.pop_back();
            if (node < n) {
                place.at(node) = static_cast<double>(ticks.size()) + 1.0;
                ticks.push_back({place.at(node), name_of(names, node)});
            } else {
                const ClusterMerge& m = merges.subspan(node - n).front();
                open.push_back(m.second);
                open.push_back(m.first);
            }
        }
        Board board{options, {}};
        std::vector<double> height(n + merges.size(), 0.0);
        std::size_t node = n;
        for (const ClusterMerge& m : merges) {
            const double a = place.at(m.first);
            const double b = place.at(m.second);
            place.at(node) = 0.5 * a + 0.5 * b;
            height.at(node) = m.distance;
            board.polygon({{a, height.at(m.first)}, {a, m.distance}, {b, m.distance}, {b, height.at(m.second)}},
                          Style::stroked(series_color(0), 1.5), false);
            ++node;
        }
        preset(board.options.x_ticks, std::move(ticks));
        preset(board.options.x_min, 0.4);
        preset(board.options.x_max, static_cast<double>(n) + 0.6);
        preset(board.options.y_min, 0.0);
        return board.render();
    });
}

auto matrix_plot(std::span<const std::vector<double>> rows, const MatrixNames& names, const Options& options) -> Result<Scene> {
    const std::size_t height = rows.size();
    const std::size_t width = rows.empty() ? 0 : rows.front().size();
    std::vector<double> values;
    for (const double v : rows | std::views::join) {
        if (finite(v)) {
            values.push_back(v);
        }
    }
    const bool good = width > 0 && std::ranges::all_of(rows, [width](const auto& r) { return r.size() == width; }) &&
                      (names.rows.empty() || names.rows.size() == height) && (names.columns.empty() || names.columns.size() == width);
    return demand(good && !values.empty())
        .and_then([&] { return demand(width <= 400 && height <= 400, MathError::not_implemented); })
        .and_then([&] {
            const auto limits = spread(values);
            const auto& [lo, hi] = limits;
            Board board{options, {}};
            plot::DataImage image{0.5, static_cast<double>(width) + 0.5, 0.5, static_cast<double>(height) + 0.5, width, height, {}};
            for (const double v : rows | std::views::join) {
                image.pixels.push_back(finite(v) ? mapped(options, (0.5 * v - 0.5 * lo) / (0.5 * hi - 0.5 * lo)) : Color{0, 0, 0, 0});
            }
            if (names.numbers && width <= 40 && height <= 60) {
                double y = static_cast<double>(height);
                auto color = image.pixels.begin();
                for (const auto& row : rows) {
                    double x = 1.0;
                    for (const double v : row) {
                        if (finite(v)) {
                            board.words({.at = {x, y}, .text = plot::short_number(v, 3), .size = 9.0, .color = ink_on(*color), .shift = {0.0, 3.0}});
                        }
                        ++color;
                        x += 1.0;
                    }
                    y -= 1.0;
                }
            }
            board.layer.shapes.insert(board.layer.shapes.begin(), std::move(image));
            // Numbers thin out where they would meet; so do the names, by the axes.
            const auto ticks = [](std::span<const std::string> given, std::size_t count, bool down) {
                std::vector<plot::Tick> out;
                const std::size_t step = given.empty() ? (count + 19) / 20 : 1;
                for (std::size_t i = 0; i < count; i += step) {
                    const auto k = static_cast<double>(i);
                    out.push_back({down ? static_cast<double>(count) - k : k + 1.0, name_of(given, i)});
                }
                return out;
            };
            preset(board.options.x_ticks, ticks(names.columns, width, false));
            preset(board.options.y_ticks, ticks(names.rows, height, true));
            board.layer.values = limits;
            board.layer.tight = true;
            return board.render();
        });
}

}  // namespace nimblecas::charts
