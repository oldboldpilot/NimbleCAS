// Bars, and areas over a line.
// @author Olumuyiwa Oluwasanmi

module nimblecas.charts;

import std;
import nimblecas.core;
import nimblecas.dense_solvers;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.statbase;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::charts {

namespace {

using graphics::Anchor;
using graphics::Color;
using graphics::Point;
using graphics::Style;
using plot::DataText;
using plot::series_color;

// A chart of bars along places 1, 2, ..., upright or lying with the first place at the top.
struct Bars {
    Board board;
    std::size_t places{0};
    bool lying{false};

    [[nodiscard]] auto place(double k) const -> double { return lying ? static_cast<double>(places) + 1.0 - k : k; }
    [[nodiscard]] auto point(double k, double v) const -> Point { return lying ? Point{v, place(k)} : Point{k, v}; }

    auto bar(double from, double to, double low, double high, Color color) -> void {
        const Point a = point(from, low);
        const Point b = point(to, high);
        board.box(std::min(a.x, b.x), std::max(a.x, b.x), std::min(a.y, b.y), std::max(a.y, b.y), color);
    }
    // A number at the end of a bar, outside of it: beyond v, away from 0 or, for a fall, below.
    auto number(double k, double v, const std::string& text, bool fall = false) -> void {
        const double side = v < 0.0 || fall ? -1.0 : 1.0;
        board.words({.at = point(k, v), .text = text, .size = 9.0,
                     .anchor = !lying ? Anchor::middle : side > 0.0 ? Anchor::start : Anchor::end, .color = {},
                     .shift = lying ? Point{4.0 * side, 3.0} : Point{0.0, side > 0.0 ? -3.0 : 10.0}});
    }
    // Room for numbers beyond the bars, which reach from `low` to `high`: a text without letters counts for the range.
    auto leave_room(double low, double high) -> void {
        const double room = 0.08 * (std::max(high, 0.0) - std::min(low, 0.0));
        for (const auto& [end, there] : {std::pair{low - room, low < 0.0}, std::pair{high + room, high > 0.0}}) {
            if (there && finite(end)) {
                board.words({.at = point(1.0, end), .text = {}, .color = {}});
            }
        }
    }
    auto set_places(std::span<const std::string> names) -> void {
        std::vector<plot::Tick> ticks;
        for (std::size_t i = 0; i < places; ++i) {
            ticks.push_back({place(static_cast<double>(i) + 1.0), name_of(names, i)});
        }
        Options& o = board.options;
        preset(lying ? o.y_ticks : o.x_ticks, std::move(ticks));
        preset(lying ? o.y_min : o.x_min, 0.5);
        preset(lying ? o.y_max : o.x_max, static_cast<double>(places) + 0.5);
    }
    // The values of a pair of limits for the axis along the bars.
    auto set_values(double low, double high) -> void {
        Options& o = board.options;
        preset(lying ? o.x_min : o.y_min, low);
        preset(lying ? o.x_max : o.y_max, high);
    }
    // So that the axis starts at 0 where the caller did not say otherwise.
    auto stand_on_zero() -> void { board.line(point(0.5, 0.0), point(static_cast<double>(places) + 0.5, 0.0), Style::stroked(board.page().ink, 1.0)); }
};

auto sound_series(std::span<const Series> series) -> Result<std::size_t> {
    if (series.empty() || series.front().values.empty()) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    const std::size_t count = series.front().values.size();
    const bool good = std::ranges::all_of(series, [count](const Series& s) { return s.values.size() == count && finite(s.values); });
    return demand(good).transform([count] { return count; });
}

auto names_fit(std::span<const std::string> names, std::size_t count) -> bool { return names.empty() || names.size() == count; }

auto no_less_than_zero(std::span<const double> values) -> bool {
    return std::ranges::all_of(values, [](double v) { return v >= 0.0; });
}

// The value of each series at each place.
auto at_place(std::span<const Series> series, std::size_t i) -> std::vector<double> {
    std::vector<double> out;
    std::ranges::transform(series, std::back_inserter(out), [i](const Series& s) { return s.values.at(i); });
    return out;
}

// Sums of parts of a whole can pass 1e300 only for values that large.
auto total_of(std::span<const double> values) -> double { return std::ranges::fold_left(values, 0.0, std::plus{}); }

auto draw_groups(Bars bars, std::span<const Series> series, const BarOptions& how) -> Result<Scene> {
    const auto width = 0.8 / (how.layout == BarLayout::grouped ? static_cast<double>(series.size()) : 1.0);
    for (std::size_t i = 0; i < bars.places; ++i) {
        const double k = static_cast<double>(i) + 1.0;
        const std::vector<double> values = at_place(series, i);
        const double total = total_of(values);
        double up = 0.0;
        double down = 0.0;
        std::size_t s = 0;
        for (const double v : values) {
            const Color color = series_color(s);
            if (how.layout == BarLayout::grouped) {
                const double from = k - 0.4 + width * static_cast<double>(s);
                bars.bar(from, from + width, 0.0, v, color);
                if (how.numbers) {
                    bars.number(from + 0.5 * width, v, plot::short_number(v));
                }
            } else {
                const double part = how.layout == BarLayout::percent ? 100.0 * (v / total) : v;
                double& edge = part < 0.0 ? down : up;
                const double next = how.layout == BarLayout::percent ? std::min(edge + part, 100.0) : edge + part;
                bars.bar(k - 0.4, k + 0.4, edge, next, color);
                if (how.numbers && next != edge) {
                    bars.board.words({.at = bars.point(k, 0.5 * edge + 0.5 * next), .text = plot::short_number(v), .size = 9.0,
                                      .color = ink_on(color), .shift = {0.0, 3.0}});
                }
                edge = next;
            }
            ++s;
        }
    }
    std::size_t s = 0;
    for (const Series& one : series) {
        bars.board.name(one.label, series_color(s++));
    }
    if (how.layout == BarLayout::percent) {
        bars.set_values(0.0, 100.0);
    } else if (how.numbers && how.layout == BarLayout::grouped) {
        std::vector<double> all;
        std::ranges::for_each(series, [&](const Series& one) { all.append_range(one.values); });
        const auto [low, high] = range_of(all);
        bars.leave_room(low, high);
    }
    bars.stand_on_zero();
    return bars.board.render();
}

}  // namespace

auto bar_groups(std::span<const Series> series, std::span<const std::string> categories, const BarOptions& how,
                const Options& options) -> Result<Scene> {
    return sound_series(series)
        .and_then([&](std::size_t count) {
            bool good = names_fit(categories, count);
            if (how.layout == BarLayout::percent) {
                good = good && std::ranges::all_of(series, [](const Series& s) { return no_less_than_zero(s.values); });
                for (std::size_t i = 0; good && i < count; ++i) {
                    const double total = total_of(at_place(series, i));
                    good = total > 0.0 && std::isfinite(total);
                }
            }
            return demand(good)
                .and_then([&] {
                    return demand(count <= kMaxChartCategories && series.size() <= kMaxChartSeries, MathError::not_implemented);
                })
                .transform([count] { return count; });
        })
        .and_then([&](std::size_t count) {
            Bars bars{{options, {}}, count, how.horizontal};
            bars.set_places(categories);
            return draw_groups(std::move(bars), series, how);
        });
}

namespace {

// The ticks of an axis that counts from 0 to both sides.
auto two_sided_ticks(double most) -> std::vector<plot::Tick> {
    std::vector<plot::Tick> out;
    for (const plot::Tick& t : plot::linear_ticks(0.0, most, 4).value_or(std::vector<plot::Tick>{})) {
        out.push_back(t);
        if (t.value > 0.0) {
            out.push_back({-t.value, t.label});
        }
    }
    std::ranges::sort(out, {}, &plot::Tick::value);
    return out;
}

auto set_two_sides(Options& o, double most) -> void {
    const auto ticks = two_sided_ticks(most > 0.0 ? most : 1.0);
    const double end = ticks.empty() ? 1.0 : ticks.back().value;
    preset(o.x_ticks, ticks);
    preset(o.x_min, -end);
    preset(o.x_max, end);
}

}  // namespace

auto paired_bars(const Series& left, const Series& right, std::span<const std::string> categories, const Options& options)
    -> Result<Scene> {
    const std::array both{left, right};
    return sound_series(both)
        .and_then([&](std::size_t count) {
            return demand(names_fit(categories, count) && no_less_than_zero(left.values) && no_less_than_zero(right.values))
                .and_then([&] { return demand(count <= kMaxChartCategories, MathError::not_implemented); })
                .transform([count] { return count; });
        })
        .and_then([&](std::size_t count) {
            Bars bars{{options, {}}, count, true};
            bars.set_places(categories);
            double most = 0.0;
            for (std::size_t i = 0; i < count; ++i) {
                const double k = static_cast<double>(i) + 1.0;
                bars.bar(k - 0.4, k + 0.4, -left.values.at(i), 0.0, series_color(0));
                bars.bar(k - 0.4, k + 0.4, 0.0, right.values.at(i), series_color(1));
                most = std::max({most, left.values.at(i), right.values.at(i)});
            }
            set_two_sides(bars.board.options, most);
            bars.board.name(left.label, series_color(0));
            bars.board.name(right.label, series_color(1));
            bars.stand_on_zero();
            return bars.board.render();
        });
}

auto paired_histogram(const Series& left, const Series& right, std::size_t bins, const Options& options) -> Result<Scene> {
    std::vector<double> all = left.values;
    all.insert(all.end(), right.values.begin(), right.values.end());
    return demand(!left.values.empty() && !right.values.empty() && finite(all) && bins >= 1)
        .and_then([&] { return demand(bins <= 200, MathError::not_implemented); })
        .and_then([&] { return plot::histogram_bins(all, plot::BinRule::count, bins); })
        .and_then([&](const plot::Bins& common) {
            Board board{options, {}};
            const auto counts = [&](const std::vector<double>& values) {
                std::vector<double> out(common.counts.size(), 0.0);
                for (const double v : values) {
                    const auto after = std::ranges::upper_bound(common.edges, v) - common.edges.begin();
                    out.at(static_cast<std::size_t>(std::clamp<std::ptrdiff_t>(after - 1, 0, std::ssize(out) - 1))) += 1.0;
                }
                return out;
            };
            const std::vector<double> first = counts(left.values);
            const std::vector<double> second = counts(right.values);
            for (const auto& [edges, a, b] : std::views::zip(common.edges | std::views::adjacent<2>, first, second)) {
                const auto& [low, high] = edges;
                board.box(-a, 0.0, low, high, series_color(0));
                board.box(0.0, b, low, high, series_color(1));
            }
            set_two_sides(board.options, std::max(std::ranges::max(first), std::ranges::max(second)));
            board.name(left.label, series_color(0));
            board.name(right.label, series_color(1));
            board.line({0.0, common.edges.front()}, {0.0, common.edges.back()}, Style::stroked(board.page().ink, 1.0));
            return board.render();
        });
}

auto rectangle_chart(std::span<const Point> sizes, std::span<const std::string> names, const Options& options) -> Result<Scene> {
    double total = 0.0;
    bool good = !sizes.empty() && names_fit(names, sizes.size());
    for (const Point& s : sizes) {
        good = good && finite(s.x) && finite(s.y) && s.x > 0.0;
        total += s.x;
    }
    return demand(good && finite(total))
        .and_then([&] { return demand(sizes.size() <= kMaxChartCategories, MathError::not_implemented); })
        .and_then([&] {
            Board board{options, {}};
            double from = 0.0;
            std::size_t i = 0;
            for (const Point& s : sizes) {
                const Color color = series_color(i);
                board.box(from, from + s.x, 0.0, s.y, color);
                if (i < names.size()) {
                    board.name(names[i], color);
                }
                from += s.x;
                ++i;
            }
            board.line({0.0, 0.0}, {from, 0.0}, Style::stroked(board.page().ink, 1.0));
            preset(board.options.x_min, 0.0);
            preset(board.options.x_max, from);
            return board.render();
        });
}

auto waterfall_chart(std::span<const double> changes, std::span<const std::string> names, const Options& options)
    -> Result<Scene> {
    std::vector<double> sums{0.0};
    for (const double c : changes) {
        sums.push_back(sums.back() + c);
    }
    return demand(!changes.empty() && names_fit(names, changes.size()) && finite(changes) && finite(sums))
        .and_then([&] { return demand(changes.size() < kMaxChartCategories, MathError::not_implemented); })
        .and_then([&] {
            Bars bars{{options, {}}, changes.size() + 1, false};
            std::vector<std::string> all(names.begin(), names.end());
            for (std::size_t i = all.size(); i < changes.size(); ++i) {
                all.push_back(name_of({}, i));
            }
            all.emplace_back("total");
            bars.set_places(all);
            double k = 1.0;
            for (const auto& [before, after] : sums | std::views::adjacent<2>) {
                bars.bar(k - 0.4, k + 0.4, before, after, after < before ? kFall : kRise);
                bars.board.line({k + 0.4, after}, {k + 0.6, after}, Style::stroked(bars.board.page().ink, 0.8));
                bars.number(k, after, plot::short_number(after - before), after < before);
                k += 1.0;
            }
            bars.bar(k - 0.4, k + 0.4, 0.0, sums.back(), series_color(0));
            bars.number(k, sums.back(), plot::short_number(sums.back()));
            const auto [low, high] = range_of(sums);
            bars.leave_room(low, high);
            bars.stand_on_zero();
            return bars.board.render();
        });
}

auto pareto_chart(std::span<const double> values, std::span<const std::string> names, const Options& options) -> Result<Scene> {
    const double total = total_of(values);
    return demand(!values.empty() && names_fit(names, values.size()) && finite(values) && no_less_than_zero(values) &&
                  total > 0.0 && finite(total))
        .and_then([&] { return demand(values.size() <= kMaxChartCategories, MathError::not_implemented); })
        .and_then([&] {
            std::vector<std::size_t> order(values.size());
            std::ranges::iota(order, std::size_t{0});
            std::ranges::stable_sort(order, std::greater{}, [&](std::size_t i) { return values[i]; });
            std::vector<std::string> sorted;
            Bars bars{{options, {}}, values.size(), false};
            plot::Points sums;
            double k = 1.0;
            double sum = 0.0;
            for (const std::size_t i : order) {
                sorted.push_back(name_of(names, i));
                const double part = 100.0 * (values[i] / total);
                bars.bar(k - 0.4, k + 0.4, 0.0, part, series_color(0));
                sum = std::min(sum + part, 100.0);
                sums.push_back({k, sum});
                k += 1.0;
            }
            for (const Point& p : sums) {
                bars.board.disc(p, 2.5, Style::filled(series_color(3)));
            }
            bars.board.polygon(std::move(sums), Style::stroked(series_color(3), 1.6), false);
            bars.set_places(sorted);
            bars.set_values(0.0, 104.0);
            bars.board.name("share in %", series_color(0));
            bars.board.name("sum in %", series_color(3));
            return bars.board.render();
        });
}

auto funnel_chart(std::span<const double> values, std::span<const std::string> names, const Options& options) -> Result<Scene> {
    const bool good = !values.empty() && names_fit(names, values.size()) && finite(values) && no_less_than_zero(values);
    return demand(good && std::ranges::max(values) > 0.0)
        .and_then([&] { return demand(values.size() <= 60, MathError::not_implemented); })
        .and_then([&] { return sheet(options); })
        .transform([&](Sheet page) {
            const double most = std::ranges::max(values);
            const double tall = page.room.height / static_cast<double>(values.size());
            const double middle = page.room.x + 0.5 * page.room.width;
            std::vector<double> below{values.begin() + 1, values.end()};
            below.push_back(values.back());
            for (std::size_t i = 0; i < values.size(); ++i) {
                const double half = 0.5 * page.room.width * (values[i] / most);
                const double after = std::min(0.5 * page.room.width * (below[i] / most), half);
                const double top = page.room.y + tall * static_cast<double>(i);
                const Color color = series_color(i);
                page.scene.add(graphics::Polygon{
                    .points = {{middle - half, top}, {middle + half, top}, {middle + after, top + tall - 2.0}, {middle - after, top + tall - 2.0}},
                    .style = Style::filled(color)});
                const std::string text = std::format("{}: {}", name_of(names, i), plot::short_number(values[i]));
                // In the middle of the stage, or beside it when it is too narrow.
                const bool fits = graphics::text_width(text, kLabel) + 6.0 < half + after;
                if (tall > 12.0) {
                    plot::put_label(page.scene, {.at = {fits ? middle : middle + half + 6.0, top + 0.5 * tall + 3.0}, .text = text,
                                                 .size = kLabel, .color = fits ? ink_on(color) : page.theme.ink,
                                                 .anchor = fits ? Anchor::middle : Anchor::start});
                }
            }
            return std::move(page.scene);
        });
}

// --- Areas ------------------------------------------------------------------------------------------------

namespace {

auto ascending_places(std::span<const double> xs) -> bool {
    return xs.size() >= 2 && finite(xs) && std::ranges::adjacent_find(xs, std::greater_equal{}) == xs.end();
}

}  // namespace

auto stacked_areas(std::span<const double> xs, std::span<const Series> series, StackBase base, const Options& options)
    -> Result<Scene> {
    return sound_series(series)
        .and_then([&](std::size_t count) {
            bool good = count == xs.size() && ascending_places(xs) &&
                        std::ranges::all_of(series, [](const Series& s) { return no_less_than_zero(s.values); });
            for (std::size_t i = 0; good && i < count; ++i) {
                const double total = total_of(at_place(series, i));
                good = finite(total) && (base != StackBase::percent || total > 0.0);
            }
            return demand(good);
        })
        .and_then([&] {
            return demand(series.size() <= kMaxChartSeries && xs.size() <= plot::kMaxData / series.size(), MathError::not_implemented);
        })
        .and_then([&] {
            std::vector<double> scale;
            std::vector<double> edge;
            for (std::size_t i = 0; i < xs.size(); ++i) {
                const double total = total_of(at_place(series, i));
                scale.push_back(base == StackBase::percent ? 100.0 / total : 1.0);
                edge.push_back(base == StackBase::centred ? -0.5 * total : 0.0);
            }
            Board board{options, {}};
            std::size_t s = 0;
            for (const Series& one : series) {
                plot::Points outline;
                for (const auto& [x, y] : std::views::zip(xs, edge)) {
                    outline.push_back({x, y});
                }
                for (const auto& [y, v, f] : std::views::zip(edge, one.values, scale)) {
                    y += f * v;
                    y = base == StackBase::percent ? std::min(y, 100.0) : y;
                }
                for (const auto& [x, y] : std::views::zip(xs, edge) | std::views::reverse) {
                    outline.push_back({x, y});
                }
                const Color color = series_color(s++);
                board.polygon(std::move(outline), {.fill = faded(color, 215), .stroke = color, .width = 0.8, .dash = {}});
                board.name(one.label, color);
            }
            preset(board.options.x_min, xs.front());
            preset(board.options.x_max, xs.back());
            if (base == StackBase::percent) {
                preset(board.options.y_min, 0.0);
                preset(board.options.y_max, 100.0);
            }
            return board.render();
        });
}

auto band_layer(std::span<const double> xs, std::span<const double> low, std::span<const double> high, Color color,
                std::string label) -> Result<plot::ShapeLayer> {
    return demand(xs.size() == low.size() && xs.size() == high.size() && ascending_places(xs) && finite(low) && finite(high))
        .and_then([&] { return demand(xs.size() <= plot::kMaxData / 2, MathError::not_implemented); })
        .transform([&] {
            plot::Points outline;
            for (const auto& [x, y] : std::views::zip(xs, high)) {
                outline.push_back({x, y});
            }
            for (const auto& [x, y] : std::views::zip(xs, low) | std::views::reverse) {
                outline.push_back({x, y});
            }
            Board board;
            board.polygon(std::move(outline), Style::filled(color));
            board.name(std::move(label), color);
            return std::move(board.layer);
        });
}

auto fit_chart(std::span<const double> xs, std::span<const double> ys, std::size_t degree, const Options& options)
    -> Result<Scene> {
    const bool good = !xs.empty() && xs.size() == ys.size() && finite(xs) && finite(ys) && xs.size() > degree;
    return demand(degree <= 20 && xs.size() <= 20'000, MathError::not_implemented)
        .and_then([&] { return demand(good && range_of(xs).front() < range_of(xs).back()); })
        .and_then([&] {
            const auto [x0, x1] = range_of(xs);
            // Chebyshev polynomials on the range of the data keep the columns apart.
            const auto basis = [=, lo = x0, hi = x1](double x) {
                const double t = std::clamp((x - lo) / (0.5 * hi - 0.5 * lo) - 1.0, -1.0, 1.0);
                std::vector<double> row{1.0, t};
                while (row.size() <= degree) {
                    row.push_back(2.0 * t * row.back() - *std::next(row.rbegin()));
                }
                row.resize(degree + 1);
                return row;
            };
            std::vector<std::vector<double>> rows;
            std::ranges::transform(xs, std::back_inserter(rows), basis);
            return RealMatrix::from_rows(rows)
                .and_then([&](const RealMatrix& a) { return minimum_norm_least_squares(a, ys, 0.0); })
                .and_then([&, lo = x0, hi = x1](const LeastSquares& fit) {
                    return plot::Plot(options)
                        .scatter({xs.begin(), xs.end()}, {ys.begin(), ys.end()}, "data")
                        .function(
                            [&](double x) {
                                const std::vector<double> row = basis(x);
                                return std::inner_product(row.begin(), row.end(), fit.x.begin(), 0.0);
                            },
                            lo, hi, std::format("degree {}", degree))
                        .render();
                });
        });
}

}  // namespace nimblecas::charts
