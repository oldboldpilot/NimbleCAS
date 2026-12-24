// Charts over time: dates, events and prices.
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

constexpr double kFirstDay = -4'371'587.0;  // 1 January -9999
constexpr double kLastDay = 2'932'896.0;    // 31 December 9999

auto are_dates(std::span<const double> days) -> bool {
    return std::ranges::all_of(days, [](double d) { return d >= kFirstDay && d <= kLastDay; });
}

auto date_of(double day) -> std::chrono::year_month_day {
    return std::chrono::sys_days{std::chrono::days{static_cast<int>(std::floor(day))}};
}
auto day_of(std::chrono::year_month_day d) -> double {
    return static_cast<double>(std::chrono::sys_days{d}.time_since_epoch().count());
}

// The first day of the unit that a day belongs to.
auto start_of(double day, DateBin bin) -> double {
    const auto d = date_of(day);
    const double whole = std::floor(day);
    switch (bin) {
        case DateBin::day: return whole;
        case DateBin::week: return whole - static_cast<double>(std::chrono::weekday{d}.iso_encoding() - 1);
        case DateBin::month: return day_of(d.year() / d.month() / 1);
        case DateBin::quarter: return day_of(d.year() / std::chrono::month{(static_cast<unsigned>(d.month()) - 1) / 3 * 3 + 1} / 1);
        case DateBin::year: return day_of(d.year() / 1 / 1);
    }
    return whole;
}
auto next_start(double start, DateBin bin) -> double {
    const auto d = date_of(start);
    const auto later = [&](int months) { return day_of((d.year() / d.month() + std::chrono::months{months}) / 1); };
    switch (bin) {
        case DateBin::day: return start + 1.0;
        case DateBin::week: return start + 7.0;
        case DateBin::month: return later(1);
        case DateBin::quarter: return later(3);
        case DateBin::year: return later(12);
    }
    return start + 1.0;
}

auto on_dates(const Options& options) -> Options {
    Options o = options;
    o.x_scale = plot::ScaleKind::date;
    return o;
}

}  // namespace

auto date_histogram(std::span<const double> days, DateBin bin, const Options& options) -> Result<Scene> {
    return demand(!days.empty() && are_dates(days)).and_then([&] {
        const auto [first, last] = range_of(days);
        std::vector<double> edges{start_of(first, bin)};
        while (edges.back() <= last && edges.size() <= 2001) {
            edges.push_back(next_start(edges.back(), bin));
        }
        return demand(edges.size() <= 2001, MathError::not_implemented).and_then([&] {
            std::vector<double> counts(edges.size() - 1, 0.0);
            for (const double d : days) {
                counts.at(static_cast<std::size_t>(std::ranges::upper_bound(edges, d) - edges.begin() - 1)) += 1.0;
            }
            Board board{on_dates(options), {}};
            for (const auto& [ends, c] : std::views::zip(edges | std::views::adjacent<2>, counts)) {
                const auto& [from, to] = ends;
                if (c > 0.0) {
                    board.box(from, to, 0.0, c, series_color(0));
                }
            }
            preset(board.options.x_min, edges.front());
            preset(board.options.x_max, edges.back());
            preset(board.options.y_min, 0.0);
            return board.render();
        });
    });
}

auto timeline_chart(std::span<const Event> events, const Options& options) -> Result<Scene> {
    std::vector<double> times;
    bool good = !events.empty();
    for (const Event& e : events) {
        times.push_back(e.start);
        times.push_back(e.end.value_or(e.start));
        good = good && times.back() >= e.start;
    }
    return demand(good && are_dates(times))
        .and_then([&] { return demand(events.size() <= 200, MathError::not_implemented); })
        .and_then([&] {
            const auto [first, last] = range_of(times);
            const double span = std::max(last - first, 1.0);
            const double pixel = span / std::max(options.width - 40.0, 40.0);  // in days; names may stand out by a third
            Options o = on_dates(options);
            preset(o.x_min, first - 0.04 * span);
            preset(o.x_max, last + 0.12 * span);
            std::vector<std::size_t> order(events.size());
            std::ranges::iota(order, std::size_t{0});
            std::ranges::stable_sort(order, {}, [&](std::size_t i) { return events[i].start; });
            std::vector<double> ends;  // of what stands in each row
            std::vector<std::pair<std::size_t, std::size_t>> rows;
            for (const std::size_t i : order) {
                const Event& e = events[i];
                const double words = (graphics::text_width(e.label, kLabel) + 16.0) * pixel * 1.3;
                const auto free = std::ranges::find_if(ends, [&](double end) { return end <= e.start; });
                const auto row = static_cast<std::size_t>(free - ends.begin());
                const double end = std::max(e.end.value_or(e.start), e.start + words);
                if (free == ends.end()) {
                    ends.push_back(end);
                } else {
                    *free = end;
                }
                rows.emplace_back(i, row);
            }
            Board board{o, {}};
            const Style stem = Style::stroked(board.page().faint, 1.0);
            for (const auto& [i, row] : rows) {
                board.line({events[i].start, 0.0}, {events[i].start, static_cast<double>(row) + 1.0}, stem);
            }
            for (const auto& [i, row] : rows) {
                const Event& e = events[i];
                const double y = static_cast<double>(row) + 1.0;
                const Color color = series_color(i);
                if (e.end) {
                    board.polygon({{e.start, y - 0.18}, {*e.end, y - 0.18}, {*e.end, y + 0.18}, {e.start, y + 0.18}},
                                  {.fill = faded(color, 120), .stroke = color, .width = 1.0, .dash = {}});
                } else {
                    board.disc({e.start, y}, 4.0, Style::filled(color));
                }
                board.words({.at = {e.start, y}, .text = e.label, .size = kLabel, .anchor = Anchor::start, .color = {},
                             .shift = {e.end ? 4.0 : 8.0, 4.0}});
            }
            // Rows are places to read, not values: an axis without ticks.
            board.options.y_ticks = {{-9.0, ""}};
            board.options.y_min = 0.0;
            board.options.y_max = static_cast<double>(ends.size()) + 0.7;
            return board.render();
        });
}

auto calendar_chart(std::span<const double> days, std::span<const double> values, const Options& options) -> Result<Scene> {
    return demand(!days.empty() && days.size() == values.size() && are_dates(days) && finite(values)).and_then([&] {
        const auto [first, last] = range_of(days);
        const double monday = start_of(first, DateBin::week);
        return demand(last - first <= 3700.0, MathError::not_implemented).and_then([&, end = last] {
            std::map<double, double> sums;
            for (const auto& [d, v] : std::views::zip(days, values)) {
                sums[std::floor(d)] += v;
            }
            std::vector<double> all;
            std::ranges::copy(sums | std::views::values, std::back_inserter(all));
            const auto [lo, hi] = range_of(all);
            Board board{options, {}};
            std::vector<plot::Tick> months;
            for (const auto& [day, v] : sums) {
                const double week = std::floor((day - monday) / 7.0);
                const double weekday = day - monday - 7.0 * week;
                board.polygon({{week + 0.05, 6.05 - weekday}, {week + 0.95, 6.05 - weekday}, {week + 0.95, 6.95 - weekday}, {week + 0.05, 6.95 - weekday}},
                              Style::filled(mapped(options, hi > lo ? (0.5 * v - 0.5 * lo) / (0.5 * hi - 0.5 * lo) : 0.5)));
            }
            for (double m = start_of(monday, DateBin::month); m <= end; m = next_start(m, DateBin::month)) {
                if (m >= monday) {
                    const auto d = date_of(m);
                    months.push_back({(m - monday) / 7.0, std::format("{}-{:02}", static_cast<int>(d.year()), static_cast<unsigned>(d.month()))});
                }
            }
            if (months.empty()) {
                const auto d = date_of(first);
                months.push_back({0.0, std::format("{}-{:02}-{:02}", static_cast<int>(d.year()), static_cast<unsigned>(d.month()),
                                                   static_cast<unsigned>(d.day()))});
            }
            constexpr std::array<std::string_view, 7> names{"Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"};
            std::vector<plot::Tick> weekdays;
            double y = 6.5;
            for (const std::string_view name : names) {
                weekdays.push_back({y, std::string{name}});
                y -= 1.0;
            }
            preset(board.options.x_ticks, std::move(months));
            preset(board.options.y_ticks, std::move(weekdays));
            preset(board.options.x_min, 0.0);
            preset(board.options.x_max, std::floor((end - monday) / 7.0) + 1.0);
            preset(board.options.y_min, 0.0);
            preset(board.options.y_max, 7.0);
            board.layer.values = {lo, hi};
            return board.render();
        });
    });
}

// --- Prices ----------------------------------------------------------------------------------------------------

auto trading_chart(std::span<const Candle> candles, const TradingOptions& how, const Options& options) -> Result<Scene> {
    std::vector<double> times;
    bool good = !candles.empty();
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    double most = 0.0;
    for (const Candle& c : candles) {
        good = good && finite(c.low) && finite(c.high) && finite(c.volume) && c.volume >= 0.0 && c.low <= c.open &&
               c.low <= c.close && c.open <= c.high && c.close <= c.high && (times.empty() || times.back() < c.time);
        times.push_back(c.time);
        low = std::min(low, c.low);
        high = std::max(high, c.high);
        most = std::max(most, c.volume);
    }
    good = good && are_dates(times) &&
           std::ranges::all_of(how.averages, [&](std::size_t n) { return n >= 1 && n <= candles.size(); });
    return demand(good)
        .and_then([&] { return demand(candles.size() <= 5'000 && how.averages.size() <= 8, MathError::not_implemented); })
        .and_then([&] {
            double gap = candles.size() > 1 ? std::numeric_limits<double>::infinity() : 1.0;
            for (const auto& [a, b] : times | std::views::adjacent<2>) {
                gap = std::min(gap, b - a);
            }
            const double half = 0.35 * gap;
            Board board{on_dates(options), {}};
            const bool logarithmic = options.y_scale == plot::ScaleKind::logarithmic;
            if (how.volume && most > 0.0) {
                // The prices keep the upper four fifths.
                const double span = high > low ? high - low : std::max(0.1 * std::abs(low), 1e-6);
                const double floor = low - 0.3 * span;
                if (logarithmic) {
                    return make_error<Scene>(MathError::not_implemented);
                }
                for (const Candle& c : candles) {
                    if (c.volume > 0.0) {
                        board.polygon({{c.time - half, floor}, {c.time - half, floor + 0.25 * span * (c.volume / most)},
                                       {c.time + half, floor + 0.25 * span * (c.volume / most)}, {c.time + half, floor}},
                                      Style::filled(faded(c.close >= c.open ? kRise : kFall, 80)));
                    }
                }
                preset(board.options.y_min, floor);
                preset(board.options.y_max, high + 0.05 * span);
            }
            for (const Candle& c : candles) {
                const Color color = c.close >= c.open ? kRise : kFall;
                const Style line = Style::stroked(color, 1.2);
                board.line({c.time, c.low}, {c.time, c.high}, line);
                if (how.style == CandleStyle::bars) {
                    board.line({c.time - half, c.open}, {c.time, c.open}, line);
                    board.line({c.time, c.close}, {c.time + half, c.close}, line);
                } else {
                    board.polygon({{c.time - half, c.open}, {c.time + half, c.open}, {c.time + half, c.close}, {c.time - half, c.close}},
                                  {.fill = color, .stroke = color, .width = 1.0, .dash = {}});
                }
            }
            std::size_t i = 0;
            for (const std::size_t n : how.averages) {
                plot::Points line;
                for (std::size_t k = 0; k + n <= candles.size(); ++k) {
                    const auto window = candles.subspan(k, n);
                    double mean = 0.0;
                    for (const Candle& c : window) {
                        mean += c.close / static_cast<double>(n);
                    }
                    line.push_back({window.back().time, mean});
                }
                const Color color = std::array{series_color(0), series_color(1), series_color(4), series_color(5)}.at(i++ % 4);
                board.name(std::format("mean of {}", n), color);
                board.polygon(std::move(line), Style::stroked(color, 1.4), false);
            }
            preset(board.options.x_min, times.front() - gap);
            preset(board.options.x_max, times.back() + gap);
            return board.render();
        });
}

auto renko_chart(std::span<const double> prices, double brick, const Options& options) -> Result<Scene> {
    return demand(prices.size() >= 1 && finite(prices) && finite(brick) && brick > 0.0).and_then([&] {
        struct Brick {
            double low;
            bool up;
        };
        std::vector<Brick> bricks;
        // Edges are whole numbers of bricks above the first price, so they do not drift.
        const double origin = prices.front();
        double top = 0.0;
        double bottom = 0.0;
        bool good = true;
        for (const double p : prices) {
            const double at = (p - origin) / brick;
            good = good && std::abs(at) < 1e9;
            while (good && bricks.size() <= 5'000) {
                if (at >= top + 1.0 - 1e-9) {
                    bricks.push_back({top, true});
                    bottom = top;
                    top += 1.0;
                } else if (at <= bottom - 1.0 + 1e-9) {
                    bricks.push_back({bottom - 1.0, false});
                    top = bottom;
                    bottom -= 1.0;
                } else {
                    break;
                }
            }
        }
        return demand(good && bricks.size() <= 5'000, MathError::not_implemented).and_then([&] {
            Board board{options, {}};
            double x = 1.0;
            for (const Brick& b : bricks) {
                board.box(x - 0.5, x + 0.5, origin + b.low * brick, origin + (b.low + 1.0) * brick, b.up ? kRise : kFall);
                x += 1.0;
            }
            if (bricks.empty()) {
                board.line({0.5, origin}, {1.5, origin}, Style::stroked(board.page().ink, 1.0));
                x = 2.0;
            }
            board.options.x_label = options.x_label.empty() ? "bricks" : options.x_label;
            preset(board.options.x_min, 0.5);
            preset(board.options.x_max, x - 0.5);
            return board.render();
        });
    });
}

}  // namespace nimblecas::charts
