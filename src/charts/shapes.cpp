// Discs, sectors, polygons over several axes, and the triangle of three parts.
// @author Olumuyiwa Oluwasanmi

module nimblecas.charts;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::charts {

namespace {

using graphics::Anchor;
using graphics::Color;
using graphics::Point;
using graphics::Style;
using plot::series_color;

constexpr double kPi = std::numbers::pi;

auto named_colors(std::span<const std::string> labels) -> std::vector<plot::LegendEntry> {
    std::vector<plot::LegendEntry> out;
    std::size_t i = 0;
    for (const std::string& label : labels) {
        if (!label.empty()) {
            out.push_back({label, series_color(i)});
        }
        ++i;
    }
    return out;
}

template <class Items>
auto labels_of(const Items& items) -> std::vector<std::string> {
    std::vector<std::string> out;
    for (const auto& item : items) {
        out.push_back(item.label);
    }
    return out;
}

auto outline(Color fill, Color border) -> Style { return {.fill = fill, .stroke = border, .width = 1.4, .dash = {}}; }

}  // namespace

auto bubble_chart(std::span<const BubbleSeries> series, const Options& options) -> Result<Scene> {
    std::size_t count = 0;
    double most = 0.0;
    std::vector<double> xs;
    std::vector<double> ys;
    bool good = !series.empty();
    for (const BubbleSeries& s : series) {
        good = good && s.at.size() == s.sizes.size() && finite(s.sizes) &&
               std::ranges::all_of(s.sizes, [](double v) { return v >= 0.0; });
        count += s.at.size();
        for (const Point& p : s.at) {
            good = good && finite(p.x) && finite(p.y);
            xs.push_back(p.x);
            ys.push_back(p.y);
        }
        for (const double v : s.sizes) {
            most = std::max(most, v);
        }
    }
    return demand(good && count > 0)
        .and_then([&] { return demand(count <= 20'000 && series.size() <= kMaxChartSeries, MathError::not_implemented); })
        .and_then([&] {
            Board board{options, {}};
            const double largest = std::min(options.width, options.height) / 16.0;
            struct Bubble {
                Point at;
                double radius;
                std::size_t series;
            };
            std::vector<Bubble> all;
            std::size_t i = 0;
            for (const BubbleSeries& s : series) {
                for (const auto& [p, v] : std::views::zip(s.at, s.sizes)) {
                    all.push_back({p, most > 0.0 ? largest * std::sqrt(v / most) : 0.0, i});
                }
                board.name(s.label, series_color(i++));
            }
            // Small ones above large ones.
            std::ranges::stable_sort(all, std::greater{}, &Bubble::radius);
            for (const Bubble& b : all) {
                const Color color = series_color(b.series);
                board.disc(b.at, b.radius, outline(faded(color, 150), color));
            }
            // Room for the discs at the borders. An estimate: the margins of the plot are not known here.
            const auto widen = [&](std::span<const double> values, std::optional<double>& lo, std::optional<double>& hi,
                                   double side, bool linear) {
                const auto [a, b] = range_of(values);
                const double room = std::max(side - 90.0 - 2.0 * largest, 20.0);
                if (linear && a < b) {
                    preset(lo, a - (b - a) * largest / room);
                    preset(hi, b + (b - a) * largest / room);
                }
            };
            widen(xs, board.options.x_min, board.options.x_max, options.width, options.x_scale == plot::ScaleKind::linear);
            widen(ys, board.options.y_min, board.options.y_max, options.height, options.y_scale == plot::ScaleKind::linear);
            return board.render();
        });
}

auto sector_chart(std::span<const Point> slices, std::span<const std::string> names, double inner, const Options& options)
    -> Result<Scene> {
    bool good = !slices.empty() && (names.empty() || names.size() == slices.size()) && inner >= 0.0 && inner < 1.0;
    double most = 0.0;
    double widest = 0.0;
    for (const Point& s : slices) {
        good = good && finite(s.x) && finite(s.y) && s.x >= 0.0 && s.y > 0.0;
        most = std::max(most, s.y);
        widest = std::max(widest, s.x);
    }
    return demand(good && widest > 0.0)
        .and_then([&] { return demand(slices.size() <= 200, MathError::not_implemented); })
        .and_then([&] {
            double total = 0.0;
            for (const Point& s : slices) {
                total += s.x / widest;
            }
            std::vector<std::string> labels;
            for (std::size_t i = 0; i < slices.size(); ++i) {
                labels.push_back(std::format("{} ({}%)", name_of(names, i),
                                             plot::short_number(100.0 * (slices[i].x / widest) / total, 3)));
            }
            return sheet(options, named_colors(labels)).transform([&](Sheet page) {
                const double radius = 0.5 * std::min(page.room.width, page.room.height);
                const Point centre{page.room.x + 0.5 * page.room.width, page.room.y + 0.5 * page.room.height};
                double from = -0.5 * kPi;
                std::size_t i = 0;
                for (const Point& s : slices) {
                    const double to = from + 2.0 * kPi * ((s.x / widest) / total);
                    if (to > from) {
                        const double r = radius * (s.y / most);
                        graphics::Path slice;
                        slice.style = {.fill = series_color(i), .stroke = page.theme.background, .width = 1.0, .dash = {}};
                        if (inner > 0.0) {
                            slice.move_to({centre.x + inner * r * std::cos(from), centre.y + inner * r * std::sin(from)});
                            slice.arc(centre, r, from, to).arc(centre, inner * r, to, from).close();
                        } else {
                            slice.move_to(centre).arc(centre, r, from, to).close();
                        }
                        page.scene.add(std::move(slice));
                    }
                    from = to;
                    ++i;
                }
                return std::move(page.scene);
            });
        });
}

auto rose_chart(std::span<const double> angles, std::size_t sectors, const Options& options) -> Result<Scene> {
    const bool good = !angles.empty() && sectors >= 1 && std::ranges::all_of(angles, [](double a) { return std::abs(a) <= 1e9; });
    return demand(good)
        .and_then([&] { return demand(sectors <= 180 && angles.size() <= plot::kMaxData, MathError::not_implemented); })
        .and_then([&] {
            const double width = 2.0 * kPi / static_cast<double>(sectors);
            std::vector<double> counts(sectors, 0.0);
            for (const double a : angles) {
                const double turn = a - 2.0 * kPi * std::floor(a / (2.0 * kPi));
                const double k = std::clamp(std::floor(turn / width + 1e-9), 0.0, static_cast<double>(sectors - 1));
                counts.at(static_cast<std::size_t>(k)) += 1.0;
            }
            const double most = std::ranges::max(counts);
            // The rim is the largest count: radii are as square roots, so the rings of the page do not apply.
            return sheet(options).transform([&](Sheet page) {
                const double radius = std::max(0.5 * std::min(page.room.width - 60.0, page.room.height - 36.0), 12.0);
                const Point centre{page.room.x + 0.5 * page.room.width, page.room.y + 0.5 * page.room.height};
                const auto at = [&](double angle, double r) { return Point{centre.x + r * std::cos(angle), centre.y - r * std::sin(angle)}; };
                for (int k = 0; k < 12; ++k) {
                    const double a = k * kPi / 6.0;
                    page.scene.add(graphics::Line{centre, at(a, radius), Style::stroked(page.theme.faint, 1.0)});
                    const Point p = at(a, radius + 15.0);
                    plot::put_label(page.scene, {.at = {p.x, p.y + 4.0}, .text = std::format("{}°", 30 * k), .size = kLabel,
                                                 .color = page.theme.ink, .anchor = Anchor::middle});
                }
                std::vector<graphics::Text> rings;
                for (const plot::Tick& t : plot::linear_ticks(0.0, most, 3).value_or(std::vector<plot::Tick>{})) {
                    if (t.value > 0.0 && t.value <= most * (1.0 + 1e-9)) {
                        const double r = radius * std::sqrt(std::min(t.value / most, 1.0));
                        page.scene.add(graphics::Circle{centre, r, Style::stroked(page.theme.faint, 1.0)});
                        const Point p = at(-kPi / 12.0, r);
                        rings.push_back({.at = {p.x, p.y + 3.0}, .text = t.label, .size = 9.0, .color = page.theme.ink, .anchor = Anchor::middle});
                    }
                }
                double from = 0.0;
                for (const double c : counts) {
                    if (c > 0.0) {
                        graphics::Path slice;
                        slice.style = {.fill = faded(series_color(0), 200), .stroke = page.theme.background, .width = 1.0, .dash = {}};
                        slice.move_to(centre).arc(centre, radius * std::sqrt(c / most), -from, -from - width).close();
                        page.scene.add(std::move(slice));
                    }
                    from += width;
                }
                for (graphics::Text& t : rings) {
                    plot::put_label(page.scene, std::move(t));
                }
                return std::move(page.scene);
            });
        });
}

// --- Several axes --------------------------------------------------------------------------------------------

auto radar_chart(std::span<const Series> series, std::span<const std::string> axes, AxisRanges ranges, const Options& options)
    -> Result<Scene> {
    const std::size_t n = axes.size();
    const bool good = !series.empty() && n >= 3 &&
                      std::ranges::all_of(series, [n](const Series& s) { return s.values.size() == n && finite(s.values); });
    return demand(good)
        .and_then([&] { return demand(n <= kMaxChartSeries && series.size() <= kMaxChartSeries, MathError::not_implemented); })
        .and_then([&] { return sheet(options, named_colors(labels_of(series))); })
        .and_then([&](Sheet page) -> Result<Scene> {
            double words = 0.0;
            for (const std::string& name : axes) {
                words = std::max(words, graphics::text_width(name, kLabel) + (ranges == AxisRanges::own ? 45.0 : 0.0));
            }
            const double radius = 0.5 * std::min(page.room.width - 2.0 * std::min(words + 9.0, 0.3 * page.room.width), page.room.height - 40.0);
            if (radius < 15.0) {
                return make_error<Scene>(MathError::domain_error);
            }
            const Point centre{page.room.x + 0.5 * page.room.width, page.room.y + 0.5 * page.room.height};
            const auto at = [&](std::size_t axis, double part) {
                const double a = 2.0 * kPi * static_cast<double>(axis) / static_cast<double>(n);
                return Point{centre.x + part * radius * std::sin(a), centre.y - part * radius * std::cos(a)};
            };
            // The value at the centre and at the rim of each axis.
            std::vector<std::array<double, 2>> limits;
            for (std::size_t k = 0; k < n; ++k) {
                std::vector<double> values;
                std::ranges::transform(series, std::back_inserter(values), [k](const Series& s) { return s.values.at(k); });
                limits.push_back(range_of(values));
            }
            std::vector<plot::Tick> rings;
            if (ranges == AxisRanges::common) {
                double lo = 0.0;
                double hi = 0.0;
                for (const auto& [a, b] : limits) {
                    lo = std::min(lo, a);
                    hi = std::max(hi, b);
                }
                rings = plot::linear_ticks(lo, lo < hi ? hi : lo + 1.0, 4).value_or(std::vector<plot::Tick>{});
                if (rings.size() >= 2) {
                    std::ranges::fill(limits, std::array{rings.front().value, rings.back().value});
                }
            } else {
                for (auto& [a, b] : limits) {
                    const double span = b > a ? b - a : std::max(std::abs(a), 1e-200);
                    a -= 0.1 * span;
                    b = b > a + 0.2 * span ? b : a + span;
                }
                for (int k = 1; k <= 4; ++k) {
                    rings.push_back({0.25 * k, ""});
                }
            }
            const auto part_of = [&](std::size_t axis, double v) {
                const auto& [a, b] = limits.at(axis);
                return std::clamp((v - a) / (b - a), 0.0, 1.0);
            };
            const auto ring = [&](double part) {
                std::vector<Point> out;
                for (std::size_t k = 0; k < n; ++k) {
                    out.push_back(at(k, part));
                }
                return out;
            };
            std::vector<graphics::Text> texts;
            for (const plot::Tick& t : rings) {
                const double part = ranges == AxisRanges::common ? part_of(0, t.value) : t.value;
                page.scene.add(graphics::Polygon{.points = ring(part), .style = Style::stroked(page.theme.faint, 1.0)});
                if (!t.label.empty()) {
                    texts.push_back({.at = {centre.x + 3.0, centre.y - part * radius + 10.0}, .text = t.label, .size = 9.0, .color = page.theme.ink});
                }
            }
            for (std::size_t k = 0; k < n; ++k) {
                const Point rim = at(k, 1.0);
                page.scene.add(graphics::Line{centre, rim, Style::stroked(page.theme.faint, 1.0)});
                const double off = rim.x - centre.x;
                const auto anchor = off > 1.0 ? Anchor::start : off < -1.0 ? Anchor::end : Anchor::middle;
                const Point beyond{centre.x + (rim.x - centre.x) * (1.0 + 7.0 / radius), centre.y + (rim.y - centre.y) * (1.0 + 11.0 / radius)};
                std::string name = axes[k];
                if (ranges == AxisRanges::own) {
                    name = std::format("{} ({})", name, plot::short_number(limits.at(k).back(), 3));
                }
                const double room = anchor == Anchor::middle ? page.room.width
                                    : anchor == Anchor::start ? page.room.x + page.room.width - beyond.x
                                                              : beyond.x - page.room.x;
                texts.push_back({.at = {beyond.x, beyond.y + 4.0}, .text = graphics::fit_text(name, kLabel, std::max(room, 0.0)), .size = kLabel,
                                 .color = page.theme.ink, .anchor = anchor});
            }
            std::size_t i = 0;
            for (const Series& s : series) {
                std::vector<Point> shape;
                std::size_t k = 0;
                for (const double v : s.values) {
                    shape.push_back(at(k, part_of(k, v)));
                    ++k;
                }
                const Color color = series_color(i++);
                for (const Point& p : shape) {
                    page.scene.add(graphics::Circle{p, 2.5, Style::filled(color)});
                }
                page.scene.add(graphics::Polygon{.points = std::move(shape), .style = outline(faded(color, 50), color)});
            }
            for (graphics::Text& t : texts) {
                plot::put_label(page.scene, std::move(t));
            }
            return std::move(page.scene);
        });
}

auto parallel_axes_plot(std::span<const std::vector<double>> rows, std::span<const std::string> axes,
                        std::span<const std::size_t> groups, const Options& options) -> Result<Scene> {
    const std::size_t n = axes.size();
    const bool good = !rows.empty() && n >= 2 && (groups.empty() || groups.size() == rows.size()) &&
                      std::ranges::all_of(rows, [n](const auto& r) { return r.size() == n && finite(r); });
    return demand(good)
        .and_then([&] { return demand(n <= kMaxChartSeries && rows.size() <= 5'000, MathError::not_implemented); })
        .and_then([&] {
            std::vector<std::array<double, 2>> limits;
            for (std::size_t k = 0; k < n; ++k) {
                std::vector<double> values;
                std::ranges::transform(rows, std::back_inserter(values), [k](const auto& r) { return r.at(k); });
                limits.push_back(range_of(values));
            }
            Board board{options, {}};
            const auto alpha = static_cast<std::uint8_t>(rows.size() > 50 ? 110 : 210);
            std::size_t i = 0;
            for (const auto& row : rows) {
                plot::Points line;
                double x = 1.0;
                for (const auto& [v, limit] : std::views::zip(row, limits)) {
                    const auto& [lo, hi] = limit;
                    line.push_back({x, hi > lo ? std::clamp((v - lo) / (hi - lo), 0.0, 1.0) : 0.5});
                    x += 1.0;
                }
                const Color color = series_color(groups.empty() ? 0 : groups[i] % 1'000'000);
                board.polygon(std::move(line), Style::stroked(faded(color, alpha), 1.3), false);
                ++i;
            }
            std::vector<plot::Tick> names;
            double x = 1.0;
            for (const auto& [name, limit] : std::views::zip(axes, limits)) {
                board.line({x, 0.0}, {x, 1.0}, Style::stroked(board.page().ink, 1.2));
                board.words({.at = {x, 1.0}, .text = plot::short_number(limit.back(), 3), .size = 9.0, .color = {}, .shift = {0.0, -5.0}});
                board.words({.at = {x, 0.0}, .text = plot::short_number(limit.front(), 3), .size = 9.0, .color = {}, .shift = {0.0, 12.0}});
                names.push_back({x, name});
                x += 1.0;
            }
            // A tick beyond the axis keeps it bare: the axes have their own numbers.
            board.options.y_ticks = {{9.0, ""}};
            board.options.y_min = -0.09;
            board.options.y_max = 1.09;
            preset(board.options.x_ticks, std::move(names));
            preset(board.options.x_min, 0.6);
            preset(board.options.x_max, static_cast<double>(n) + 0.4);
            return board.render();
        });
}

// --- Three parts of a whole ------------------------------------------------------------------------------------

auto ternary_plot(std::span<const TernarySeries> series, const std::array<std::string, 3>& names, const Options& options)
    -> Result<Scene> {
    std::size_t count = 0;
    bool good = !series.empty();
    for (const TernarySeries& s : series) {
        count += s.parts.size();
        for (const auto& p : s.parts) {
            const double sum = std::ranges::fold_left(p, 0.0, std::plus{});
            good = good && finite(p) && std::ranges::all_of(p, [](double v) { return v >= 0.0; }) && sum > 0.0 && std::isfinite(sum);
        }
    }
    return demand(good && count > 0)
        .and_then([&] { return demand(count <= 50'000 && series.size() <= kMaxChartSeries, MathError::not_implemented); })
        .and_then([&] { return sheet(options, named_colors(labels_of(series))); })
        .and_then([&](Sheet page) -> Result<Scene> {
            constexpr double kHigh = 0.8660254037844386;  // of a triangle of side 1
            const double side = std::min(page.room.width - 70.0, (page.room.height - 44.0) / kHigh);
            if (side < 30.0) {
                return make_error<Scene>(MathError::domain_error);
            }
            const Point corner{page.room.x + 0.5 * (page.room.width - side), page.room.y + 0.5 * (page.room.height + kHigh * side)};
            // The first part stands at the top, the second at the left, the third at the right.
            const auto at = [&](double top, double, double right) {
                return Point{corner.x + side * (right + 0.5 * top), corner.y - side * kHigh * top};
            };
            std::vector<graphics::Text> texts;
            const auto tick = [&](Point p, double dx, double dy, Anchor anchor, int percent) {
                texts.push_back({.at = {p.x + dx, p.y + dy}, .text = std::format("{}", percent), .size = 9.0, .color = page.theme.ink, .anchor = anchor});
            };
            for (int k = 1; k < 5; ++k) {
                const double t = 0.2 * k;
                const Style thin = Style::stroked(page.theme.faint, 1.0);
                page.scene.add(graphics::Line{at(t, 1.0 - t, 0.0), at(t, 0.0, 1.0 - t), thin});
                page.scene.add(graphics::Line{at(1.0 - t, t, 0.0), at(0.0, t, 1.0 - t), thin});
                page.scene.add(graphics::Line{at(1.0 - t, 0.0, t), at(0.0, 1.0 - t, t), thin});
                // The numbers of a part stand where its lines leave the triangle.
                tick(at(t, 0.0, 1.0 - t), 5.0, 3.0, Anchor::start, 20 * k);
                tick(at(1.0 - t, t, 0.0), -5.0, 0.0, Anchor::end, 20 * k);
                tick(at(0.0, 1.0 - t, t), 0.0, 12.0, Anchor::middle, 20 * k);
            }
            page.scene.add(graphics::Polygon{.points = {at(1, 0, 0), at(0, 1, 0), at(0, 0, 1)}, .style = Style::stroked(page.theme.ink, 1.2)});
            const auto name = [&](Point p, double dy, const std::string& text) {
                texts.push_back({.at = {p.x, p.y + dy}, .text = text, .size = 12.0, .color = page.theme.ink, .anchor = Anchor::middle});
            };
            name(at(1, 0, 0), -6.0, names.at(0));
            name(at(0, 1, 0), 18.0, names.at(1));
            name(at(0, 0, 1), 18.0, names.at(2));
            std::size_t i = 0;
            for (const TernarySeries& s : series) {
                const Color color = series_color(i++);
                std::vector<Point> places;
                for (const auto& [a, b, c] : s.parts) {
                    const double sum = a + b + c;
                    places.push_back(at(a / sum, b / sum, c / sum));
                }
                if (!s.joined) {
                    for (const Point& p : places) {
                        page.scene.add(graphics::Circle{p, 3.0, Style::filled(faded(color, 210))});
                    }
                } else if (places.size() >= 2) {
                    page.scene.add(graphics::Polygon{.points = std::move(places), .style = Style::stroked(color, 1.8), .closed = false});
                }
            }
            for (graphics::Text& t : texts) {
                plot::put_label(page.scene, std::move(t));
            }
            return std::move(page.scene);
        });
}

}  // namespace nimblecas::charts
