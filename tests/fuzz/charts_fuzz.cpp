// Fuzz tests for nimblecas.charts (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Charts are drawn from arbitrary numbers, names and options. Either one is refused, or it is a sound SVG and PNG
// with every label on the page. What is drawn is read back from the scene and compared with the data.

import std;
import nimblecas.charts;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.graphics;
import nimblecas.multivariate;
import nimblecas.plot;
import nimblecas.scene_fuzz;

using namespace nimblecas;
using namespace nimblecas::charts;
using namespace nimblecas::scene_fuzz;
using nimblecas::graphics::Color;
using nimblecas::graphics::Point;

namespace {

// Data that most charts take: finite, and often not negative.
auto calm(fuzz::Source& s, std::size_t count, bool negative) -> std::vector<double> {
    if (s.chance(0.12)) {
        return any_series(s, count);
    }
    const double spread = std::array{1.0, 10.0, 1e4, 1e-7}.at(s.below(4));
    std::vector<double> out(count);
    std::ranges::generate(out, [&] { return s.chance(0.1) ? 0.0 : (s.unit() - (negative ? 0.4 : 0.0)) * spread; });
    return out;
}
auto rising(fuzz::Source& s, std::size_t count, double step) -> std::vector<double> {
    std::vector<double> out;
    double x = s.chance(0.9) ? 0.0 : any_number(s, 100.0);
    for (std::size_t i = 0; i < count; ++i) {
        out.push_back(x);
        x += s.chance(0.98) ? (s.unit() + 0.01) * step : 0.0;
    }
    return out;
}
auto any_table(fuzz::Source& s, std::size_t series, std::size_t count, bool negative) -> std::vector<Series> {
    std::vector<Series> out;
    for (std::size_t i = 0; i < series; ++i) {
        std::string label = any_words(s);
        out.push_back({std::move(label), calm(s, count + (s.chance(0.01) ? 1 : 0), negative)});
    }
    return out;
}
auto maybe_names(fuzz::Source& s, std::size_t count) -> std::vector<std::string> { return any_names(s, s.chance(0.5) ? count : 0); }
auto points_of(fuzz::Source& s, std::size_t count, bool negative) -> std::vector<Point> {
    const auto xs = calm(s, count, negative);
    const auto ys = calm(s, count, negative);
    std::vector<Point> out;
    std::ranges::transform(xs, ys, std::back_inserter(out), [](double x, double y) { return Point{x, y}; });
    return out;
}
auto candles_of(fuzz::Source& s, std::size_t count) -> std::vector<Candle> {
    std::vector<Candle> out;
    const auto times = rising(s, count, 3.0);
    for (const double t : times) {
        const double a = s.unit() * 10.0;
        const double b = s.unit() * 10.0;
        const double more = s.unit();
        const double less = s.unit() - (s.chance(0.01) ? 2.0 : 0.0);
        out.push_back({t, a, std::max(a, b) + more, std::min(a, b) - less, b, s.unit()});
    }
    return out;
}

auto draw(fuzz::Source& s, std::uint64_t kind) -> Result<Scene> {
    const Options o = any_options(s);
    const std::size_t n = s.chance(0.05) ? 0 : 1 + s.below(20);
    const std::size_t k = s.chance(0.05) ? 0 : 1 + s.below(4);
    switch (kind) {
        case 0:
        case 1: {
            const auto table = any_table(s, k, n, true);
            const auto names = maybe_names(s, n);
            const auto layout = static_cast<BarLayout>(s.below(3));
            const bool lying = s.chance(0.5);
            return bar_groups(table, names, {layout, lying, s.chance(0.5)}, o);
        }
        case 2: {
            const auto table = any_table(s, 2, n, false);
            return paired_bars(table.front(), table.back(), maybe_names(s, n), o);
        }
        case 34: {
            const auto table = any_table(s, 2, n, true);
            return paired_smooth_histogram(table.front(), table.back(), o);
        }
        case 3: {
            const auto table = any_table(s, 2, n, true);
            return paired_histogram(table.front(), table.back(), s.below(30), o);
        }
        case 4: {
            const auto sizes = points_of(s, n, false);
            return rectangle_chart(sizes, maybe_names(s, n), o);
        }
        case 5: {
            const auto v = calm(s, n, true);
            return waterfall_chart(v, maybe_names(s, n), o);
        }
        case 6: {
            const auto v = calm(s, n, false);
            return pareto_chart(v, maybe_names(s, n), o);
        }
        case 7: {
            const auto v = calm(s, n, false);
            return funnel_chart(v, maybe_names(s, n), o);
        }
        case 8: {
            std::vector<BubbleSeries> all;
            for (std::size_t i = 0; i < k; ++i) {
                std::string label = any_words(s);
                auto at = points_of(s, n, true);
                all.push_back({std::move(label), std::move(at), calm(s, n, false)});
            }
            return bubble_chart(all, o);
        }
        case 9: {
            const auto v = points_of(s, n, false);
            const auto names = maybe_names(s, n);
            return sector_chart(v, names, s.chance(0.5) ? 0.0 : s.unit() * 1.05, o);
        }
        case 10: {
            const auto v = calm(s, n, true);
            return rose_chart(v, s.below(40), o);
        }
        case 11: {
            const std::size_t axes = 2 + s.below(7);
            const auto table = any_table(s, k, axes, true);
            const auto names = any_names(s, axes);
            return radar_chart(table, names, s.chance(0.5) ? AxisRanges::common : AxisRanges::own, o);
        }
        case 12: {
            const std::size_t axes = 1 + s.below(6);
            std::vector<std::vector<double>> rows(n);
            std::ranges::generate(rows, [&] { return calm(s, axes, true); });
            const auto names = any_names(s, axes);
            const std::vector<std::size_t> groups(s.chance(0.5) ? n : 0, 3);
            return parallel_axes_plot(rows, names, groups, o);
        }
        case 13: {
            std::vector<TernarySeries> all;
            for (std::size_t i = 0; i < k; ++i) {
                TernarySeries t{any_words(s), {}, s.chance(0.5)};
                for (std::size_t j = 0; j < n; ++j) {
                    const auto v = calm(s, 3, false);
                    t.parts.push_back({v.at(0), v.at(1), v.at(2)});
                }
                all.push_back(std::move(t));
            }
            const auto names = any_names(s, 3);
            return ternary_plot(all, {names.at(0), names.at(1), names.at(2)}, o);
        }
        case 14: {
            const auto xs = rising(s, n, 2.0);
            const auto table = any_table(s, k, n, false);
            return stacked_areas(xs, table, static_cast<StackBase>(s.below(3)), o);
        }
        case 15: {
            const auto xs = rising(s, n, 2.0);
            const auto low = calm(s, n, true);
            const auto high = calm(s, n, true);
            std::string label = any_words(s);
            return band_layer(xs, low, high, {1, 2, 3, 90}, std::move(label)).and_then([&](plot::ShapeLayer l) {
                return plot::Plot(o).shapes(std::move(l)).render();
            });
        }
        case 16: {
            const auto xs = calm(s, n, true);
            const auto ys = calm(s, n, true);
            return fit_chart(xs, ys, s.below(5), o);
        }
        case 17: return scatter_matrix(any_table(s, 1 + s.below(4), n, true), o);
        case 18: return quantile_plot(calm(s, n, true), o);
        case 19: return probability_plot(calm(s, n, true), o);
        case 20: {
            const auto v = calm(s, n, true);
            return cumulative_plot(v, s.unit() * 1.02, o);
        }
        case 21: return smooth_histogram(any_table(s, k, n, true), o);
        case 22: {
            const auto xs = calm(s, n, true);
            const auto ys = calm(s, n, true);
            const std::size_t columns = s.below(12);
            return density_histogram(xs, ys, columns, 1 + s.below(9), o);
        }
        case 23: {
            const auto xs = calm(s, n, true);
            const auto ys = calm(s, n, true);
            return hexagon_histogram(xs, ys, s.below(14), o);
        }
        case 24: {
            const auto v = calm(s, n, true);
            return lag_plot(v, s.below(4), o);
        }
        case 25: {
            const auto v = calm(s, n, true);
            return correlogram(v, s.below(12), o);
        }
        case 26: {
            // The merges of a random tree; now and then one that is none.
            std::vector<std::size_t> open(1 + s.below(9));
            std::ranges::iota(open, std::size_t{0});
            const std::size_t leaves = open.size();
            std::vector<ClusterMerge> merges;
            double height = 0.0;
            while (open.size() > 1) {
                std::ranges::swap(open.at(s.below(open.size())), open.back());
                const std::size_t a = open.back();
                open.pop_back();
                std::ranges::swap(open.at(s.below(open.size())), open.back());
                height += s.unit();
                merges.push_back({a, s.chance(0.02) ? a : open.back(), height, 2});
                open.back() = leaves + merges.size() - 1;
            }
            const auto names = maybe_names(s, leaves);
            return dendrogram_chart(merges, names, o);
        }
        case 27: {
            std::vector<std::vector<double>> rows(k);
            std::ranges::generate(rows, [&] { return calm(s, n, true); });
            auto names = maybe_names(s, k);
            return matrix_plot(rows, {std::move(names), {}, s.chance(0.5)}, o);
        }
        case 28: {
            const auto v = calm(s, n, true);
            return date_histogram(v, static_cast<DateBin>(s.below(5)), o);
        }
        case 29: {
            std::vector<Event> events;
            for (const double t : calm(s, n, true)) {
                std::string label = any_words(s);
                events.push_back({std::move(label), t, s.chance(0.5) ? std::optional{t + s.unit() * 5.0} : std::nullopt});
            }
            return timeline_chart(events, o);
        }
        case 30: {
            const auto days = calm(s, n, true);
            return calendar_chart(days, calm(s, n, true), o);
        }
        case 31: {
            const auto candles = candles_of(s, n);
            const bool volume = s.chance(0.5);
            const auto style = s.chance(0.5) ? CandleStyle::bars : CandleStyle::candles;
            return trading_chart(candles, {style, volume, s.chance(0.5) ? std::vector<std::size_t>{1 + s.below(6)} : std::vector<std::size_t>{}}, o);
        }
        case 32: {
            const auto v = calm(s, n, true);
            return renko_chart(v, s.unit() * 2.0, o);
        }
        default: {
            std::vector<NumberSet> sets;
            for (std::size_t i = 0; i < k; ++i) {
                NumberSet set{any_words(s), calm(s, s.below(4), true), {}};
                const double a = any_number(s, 9.0);
                const double b = a + s.unit() * 4.0;
                const bool low = s.chance(0.5);
                set.intervals.push_back({a, b, low, s.chance(0.5)});
                if (s.chance(0.2)) {
                    set.intervals.push_back({-std::numeric_limits<double>::infinity(), a, true, true});
                }
                sets.push_back(std::move(set));
            }
            return number_line(sets, o);
        }
    }
}

auto any_chart(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source first(static_cast<std::uint64_t>(seed));
    fuzz::Source second(static_cast<std::uint64_t>(seed));
    const std::uint64_t kind = first.below(35);
    std::ignore = second.below(35);
    const auto made = draw(first, kind);
    if (made != draw(second, kind)) {
        return "the same input gave two scenes";
    }
    return sound_scene(made);
}

// --- What is drawn is the data ------------------------------------------------------------------------------------

auto plain(double width, double height) -> Options {
    Options o;
    o.width = width;
    o.height = height;
    return o;
}

struct Bar {
    double low;
    double high;
    double place;
};
// The bars of a colour in a chart whose values reach from lo to hi on the axis along them.
auto bars_in(const DataOfPlot& data, Color color, const Reader& read, bool lying) -> std::vector<Bar> {
    std::vector<Bar> out;
    for (const graphics::Polygon& p : polygons_of(data.elements)) {
        if (p.style.fill == color) {
            const Point a = read(p.points.at(0));
            const Point b = read(p.points.at(2));
            out.push_back(lying ? Bar{std::min(a.x, b.x), std::max(a.x, b.x), 0.5 * (a.y + b.y)} : Bar{std::min(a.y, b.y), std::max(a.y, b.y), 0.5 * (a.x + b.x)});
        }
    }
    return out;
}

// Stacked and grouped bars have the lengths of the values, and stand where they should.
auto bars_are_the_values(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const std::size_t count = 1 + s.below(6);
    std::vector<Series> table;
    const std::size_t series = 1 + s.below(4);
    for (std::size_t i = 0; i < series; ++i) {
        std::vector<double> v(count);
        std::ranges::generate(v, [&] { return std::floor(s.unit() * 20.0) - 6.0; });
        table.push_back({"", std::move(v)});
    }
    const bool stacked = s.chance(0.5);
    const bool lying = s.chance(0.5);
    Options o = plain(400, 300);
    (lying ? o.x_min : o.y_min) = -30.0;
    (lying ? o.x_max : o.y_max) = 60.0;
    const auto scene = bar_groups(table, {}, {stacked ? BarLayout::stacked : BarLayout::grouped, lying, false}, o);
    const auto data = scene.transform(data_of).value_or(std::nullopt);
    if (!data) {
        return "no chart";
    }
    const auto places = static_cast<double>(count);
    const Reader read = lying ? Reader{data->area, -30, 60, 0.5, places + 0.5} : Reader{data->area, 0.5, places + 0.5, -30, 60};
    std::vector<double> up(count, 0.0);
    std::vector<double> down(count, 0.0);
    std::size_t i = 0;
    for (const Series& one : table) {
        const auto bars = bars_in(*data, plot::series_color(i), read, lying);
        if (bars.size() != count) {
            return "a bar is missing";
        }
        std::size_t k = 0;
        for (const double v : one.values) {
            const Bar& bar = bars.at(k);
            double& edge = v < 0.0 ? down.at(k) : up.at(k);
            const double from = stacked ? edge : 0.0;
            edge += v;
            const double to = from + v;
            const double along = lying ? places - static_cast<double>(k) : static_cast<double>(k) + 1.0;
            if (std::abs(bar.low - std::min(from, to)) > 1e-6 || std::abs(bar.high - std::max(from, to)) > 1e-6) {
                return std::format("bar {} of series {} reaches from {} to {}", k, i, bar.low, bar.high);
            }
            if (std::abs(bar.place - along) > 0.41) {
                return "a bar at another place";
            }
            ++k;
        }
        ++i;
    }
    return fuzz::pass();
}

// Every point lies in a hexagon of the chart, and no hexagon is without a point.
auto hexagons_hold_the_points(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    std::vector<double> xs(2 + s.below(40));
    std::vector<double> ys(xs.size());
    std::ranges::generate(xs, [&] { return s.unit() * 3.0; });
    std::ranges::generate(ys, [&] { return s.unit() * 7.0; });
    Options o = plain(500, 400);
    o.x_min = -2;
    o.x_max = 5;
    o.y_min = -4;
    o.y_max = 11;
    const auto data = hexagon_histogram(xs, ys, 2 + s.below(12), o).transform(data_of).value_or(std::nullopt);
    if (!data) {
        return "no chart";
    }
    const Reader read{data->area, -2, 5, -4, 11};
    std::vector<std::vector<Point>> cells;
    for (const auto& p : polygons_of(data->elements)) {
        cells.emplace_back();
        std::ranges::transform(p.points, std::back_inserter(cells.back()), read);
    }
    std::set<std::size_t> met;
    for (const auto& [x, y] : std::views::zip(xs, ys)) {
        // Inside, or on the border within rounding: on the same side of all six sides.
        const auto holds_it = [&](const std::vector<Point>& c) {
            Point before = c.back();
            for (const Point& p : c) {
                if ((p.x - before.x) * (y - before.y) - (p.y - before.y) * (x - before.x) > 1e-6) {
                    return false;
                }
                before = p;
            }
            return true;
        };
        const auto found = std::ranges::find_if(cells, holds_it);
        if (found == cells.end()) {
            return std::format("the point ({}, {}) is in no hexagon", x, y);
        }
        for (std::size_t i = 0; i < cells.size(); ++i) {
            if (holds_it(cells.at(i))) {
                met.insert(i);
            }
        }
    }
    return holds(met.size() == cells.size(), "a hexagon without a point");
}

// A composition stands at the mean of the corners with its parts as weights.
auto parts_are_weights(double a, double b, double c) -> fuzz::Verdict {
    const std::vector<TernarySeries> one{{"", {{a, b, c}}, false}};
    const auto scene = ternary_plot(one, {"", "", ""}, plain(400, 300));
    if (!scene) {
        return a + b + c > 0.0 ? fuzz::Verdict{"refused"} : fuzz::skip();
    }
    const auto all = polygons_of(scene->elements);
    const auto found = std::ranges::find(all, std::size_t{3}, [](const graphics::Polygon& p) { return p.points.size(); });
    if (found == all.end()) {
        return "no triangle";
    }
    std::optional<Point> dot;
    for (const auto& e : scene->elements) {
        if (const auto circle = get_ref<graphics::Circle>(e.shape)) {
            dot = circle->get().centre;
        }
    }
    const auto& corner = found->points;
    const double sum = a + b + c;
    const Point expected{(a * corner.at(0).x + b * corner.at(1).x + c * corner.at(2).x) / sum, (a * corner.at(0).y + b * corner.at(1).y + c * corner.at(2).y) / sum};
    return holds(dot && std::hypot(dot->x - expected.x, dot->y - expected.y) < 1e-6, "a point at another place");
}

// No two words of a cloud meet, and a heavier word has letters at least as high.
auto words_keep_apart(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    std::vector<Word> words;
    const std::size_t count = 1 + s.below(40);
    for (std::size_t i = 0; i < count; ++i) {
        std::string text(1 + s.below(9), static_cast<char>('a' + s.below(26)));
        words.push_back({std::move(text), 0.05 + s.unit()});
    }
    Options o = any_options(s);
    o.title.clear();
    const auto scene = word_cloud(words, o);
    if (const auto verdict = sound_scene(scene); verdict || !scene) {
        return verdict;
    }
    std::vector<graphics::Text> texts;
    for (const auto& e : scene->elements) {
        if (const auto text = get_ref<graphics::Text>(e.shape)) {
            texts.push_back(text->get());
        }
    }
    double before = 1e9;
    for (std::size_t i = 0; i < texts.size(); ++i) {
        if (texts.at(i).size > before) {
            return "a lighter word is larger";
        }
        before = texts.at(i).size;
        const auto a = graphics::text_bounds(texts.at(i));
        for (std::size_t j = 0; j < i; ++j) {
            const auto b = graphics::text_bounds(texts.at(j));
            if (a.x < b.x + b.width && b.x < a.x + a.width && a.y < b.y + b.height && b.y < a.y + a.height) {
                return texts.at(i).text + " lies over " + texts.at(j).text;
            }
        }
    }
    return holds(!texts.empty() || o.width < 200 || o.height < 150, "no word on a large page");
}

// Bricks join on, turn by two, and end within one brick of the last price.
auto bricks_follow_the_price(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    std::vector<double> prices{0.0};
    for (std::size_t i = 0; i < 30; ++i) {
        prices.push_back(prices.back() + (s.unit() - 0.5) * 3.0);
    }
    Options o = plain(500, 400);
    o.y_min = -60;
    o.y_max = 60;
    const auto data = renko_chart(prices, 1.0, o).transform(data_of).value_or(std::nullopt);
    if (!data) {
        return "no chart";
    }
    const Reader read{data->area, 0, 1, -60, 60};
    double low = 0.0;
    double high = 0.0;
    for (const auto& p : polygons_of(data->elements)) {
        if (!p.style.fill) {
            continue;  // no brick
        }
        const double a = read(p.points.at(0)).y;
        const double b = read(p.points.at(1)).y;
        const bool up = p.style.fill == Color{0, 158, 115, 255};
        if (std::abs(b - a - 1.0) > 1e-6 || std::abs((up ? a : b) - (up ? high : low)) > 1e-6) {
            return std::format("a brick from {} to {} after one from {} to {}", a, b, low, high);
        }
        low = a;
        high = b;
    }
    const double last = prices.back();
    return holds(last < high + 1.0 && last > low - 1.0, "a brick is missing at the end");
}

// Greys have the coordinates of white; a colour and its shades have the same ones only near white.
auto greys_are_white(std::int64_t v) -> fuzz::Verdict {
    const auto grey = static_cast<std::uint8_t>(v);
    const auto at = chromaticity_of({grey, grey, grey, 255});
    if (v == 0) {
        return holds(at == std::unexpected(MathError::domain_error), "black has a colour");
    }
    return holds(at.transform([](Point p) { return std::hypot(p.x - 0.3127, p.y - 0.3290) < 2e-4; }).value_or(false), "a grey is not white");
}

// One kind of plot from random data: the number of its shapes.
auto of_kind(std::uint64_t kind) -> std::function<Result<std::size_t>(std::int64_t)> {
    return [kind](std::int64_t seed) {
        fuzz::Source s(static_cast<std::uint64_t>(seed));
        return draw(s, kind).transform([](const Scene& scene) { return scene.elements.size(); });
    };
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::integers(0, std::numeric_limits<std::int64_t>::max());
    const auto parts = fuzz::reals(0.0, 5.0);
    return fuzz::Suite("nimblecas.charts")
        .law("charts_are_sound", any_chart, seeds)
        .law("bars_are_the_values", bars_are_the_values, seeds)
        .law("hexagons_hold_the_points", hexagons_hold_the_points, seeds)
        .law("parts_are_weights", parts_are_weights, parts, parts, parts)
        .law("words_keep_apart", words_keep_apart, seeds)
        .law("bricks_follow_the_price", bricks_follow_the_price, seeds)
        .law("greys_are_white", greys_are_white, fuzz::integers(0, 255))
        .function("chromaticity_of",
                  [](std::int64_t r, std::int64_t g, std::int64_t b) {
                      return chromaticity_of({static_cast<std::uint8_t>(r), static_cast<std::uint8_t>(g), static_cast<std::uint8_t>(b), 255})
                          .transform([](Point p) { return p.x; });
                  },
                  fuzz::integers(0, 255), fuzz::integers(0, 255), fuzz::integers(0, 255))
        .function("chromaticity_plot",
                  [](double x, double y) {
                      return chromaticity_plot(std::array{ColorPoint{"p", {x, y}}}, {.width = 90, .height = 90}).transform([](const Scene& c) { return c.elements.size(); });
                  },
                  fuzz::any_real(), fuzz::any_real())
        .function("spectral_chromaticities", [](bool) { return spectral_chromaticities().size(); }, fuzz::one_of(std::vector<bool>{false, true}))
        .function("bar_groups", of_kind(0), seeds)
        .function("paired_bars", of_kind(2), seeds)
        .function("paired_histogram", of_kind(3), seeds)
        .function("paired_smooth_histogram", of_kind(34), seeds)
        .function("rectangle_chart", of_kind(4), seeds)
        .function("waterfall_chart", of_kind(5), seeds)
        .function("pareto_chart", of_kind(6), seeds)
        .function("funnel_chart", of_kind(7), seeds)
        .function("bubble_chart", of_kind(8), seeds)
        .function("sector_chart", of_kind(9), seeds)
        .function("rose_chart", of_kind(10), seeds)
        .function("radar_chart", of_kind(11), seeds)
        .function("parallel_axes_plot", of_kind(12), seeds)
        .function("ternary_plot", of_kind(13), seeds)
        .function("stacked_areas", of_kind(14), seeds)
        .function("band_layer", of_kind(15), seeds)
        .function("fit_chart", of_kind(16), seeds)
        .function("scatter_matrix", of_kind(17), seeds)
        .function("quantile_plot", of_kind(18), seeds)
        .function("probability_plot", of_kind(19), seeds)
        .function("cumulative_plot", of_kind(20), seeds)
        .function("smooth_histogram", of_kind(21), seeds)
        .function("density_histogram", of_kind(22), seeds)
        .function("hexagon_histogram", of_kind(23), seeds)
        .function("lag_plot", of_kind(24), seeds)
        .function("correlogram", of_kind(25), seeds)
        .function("dendrogram_chart", of_kind(26), seeds)
        .function("matrix_plot", of_kind(27), seeds)
        .function("date_histogram", of_kind(28), seeds)
        .function("timeline_chart", of_kind(29), seeds)
        .function("calendar_chart", of_kind(30), seeds)
        .function("trading_chart", of_kind(31), seeds)
        .function("renko_chart", of_kind(32), seeds)
        .function("number_line", of_kind(33), seeds)
        .function("word_cloud",
                  [](double weight, const std::string& text) {
                      return word_cloud(std::array{Word{text, weight}, Word{"b", 0.5}}).transform([](const Scene& c) { return c.elements.size(); });
                  },
                  fuzz::any_real(), fuzz::any_string(20))
        .run();
}
