// Fuzz tests for nimblecas.plot (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Plots are drawn from arbitrary data, functions and labels. Either a plot is refused, or it is a
// sound SVG and PNG in which every label lies on the page. The ticks, the contour lines and the
// sampled curves have laws of their own.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.scene_fuzz;

using namespace nimblecas;
using namespace nimblecas::plot;
using namespace nimblecas::scene_fuzz;
using nimblecas::graphics::Scene;

namespace {

auto function_of(fuzz::Source& s) -> Function {
    const double a = (s.unit() - 0.5) * 4.0;
    switch (s.below(7)) {
        case 0: return [a](double x) { return 1.0 / (x - a); };
        case 1: return [a](double x) { return std::floor(x * a); };
        case 2: return [a](double x) { return std::log(x + a); };
        case 3: return [a](double x) { return std::sin(1.0 / (x - a)); };
        case 4: return [](double) { return std::numeric_limits<double>::quiet_NaN(); };
        case 5: return [a](double x) { return std::exp(x * x * a * 200.0); };
        default: return [a](double x) { return a * x + 1.0; };
    }
}
auto field_of(fuzz::Source& s) -> Field {
    const Function f = function_of(s);
    const Function g = function_of(s);
    return [f, g](double x, double y) { return f(x) - g(y); };
}
auto grid_of(fuzz::Source& s, std::size_t most) -> Grid {
    const std::size_t columns = 2 + s.below(most);
    const std::size_t rows = 2 + s.below(most);
    const double x0 = s.chance(0.1) ? any_number(s, 1e6) : -2.0;
    return sample_grid(field_of(s), x0, x0 + 1.0 + s.unit() * 4.0, -1.0, 2.0, columns, rows).value_or(Grid{});
}

auto add_layer(fuzz::Source& s, Plot& p) -> void {
    const std::size_t n = s.chance(0.05) ? 0 : 1 + s.below(30);
    const auto names = [&](std::size_t count) {
        std::vector<std::string> out(s.chance(0.5) ? count : 0);
        std::ranges::generate(out, [&] { return any_words(s); });
        return out;
    };
    const double a = s.chance(0.9) ? -3.0 : any_number(s, 100.0);
    const double b = s.chance(0.9) ? 3.0 : any_number(s, 100.0);
    switch (s.below(21)) {
        case 0: p.line(any_series(s, n), any_series(s, n), any_words(s)); break;
        case 1: p.scatter(any_series(s, n), any_series(s, n), any_words(s)); break;
        case 2: p.area(any_series(s, n), any_series(s, n), any_words(s)); break;
        case 3: p.stem(any_series(s, n), any_series(s, n), any_words(s)); break;
        case 4: p.step(any_series(s, n), any_series(s, n + (s.chance(0.05) ? 1 : 0)), any_words(s)); break;
        case 5: p.bars(any_series(s, n), names(n), any_words(s)); break;
        case 6: p.histogram(any_series(s, n), static_cast<BinRule>(s.below(5)), s.below(20), any_words(s)); break;
        case 7: p.box({any_series(s, n), any_series(s, 1 + s.below(9))}, names(2)); break;
        case 8: p.violin({any_series(s, n)}, names(1)); break;
        case 9: {
            std::vector<double> errors = any_series(s, n);
            std::ranges::for_each(errors, [](double& e) { e = std::abs(e); });
            p.error_bars(any_series(s, n), any_series(s, n), std::move(errors), any_words(s));
            break;
        }
        case 10: p.function(function_of(s), a, b, any_words(s), any_series(s, s.below(3))); break;
        case 11: p.parametric(function_of(s), function_of(s), a, b, any_words(s)); break;
        case 12: p.implicit(field_of(s), a, b, -2, 2, any_words(s), 2 + s.below(30)); break;
        case 13: {
            const Field f = field_of(s);
            p.region([f](double x, double y) { return f(x, y) > 0; }, a, b, -2, 2);
            break;
        }
        case 14: p.heat_map(grid_of(s, 12)); break;
        case 15:
            if (s.chance(0.5)) {
                p.contour(grid_of(s, 12), s.chance(0.2) ? any_series(s, 3) : std::vector<double>{});
            } else {
                p.filled_contour(grid_of(s, 12));
            }
            break;
        case 16:
            if (s.chance(0.5)) {
                p.vector_field(field_of(s), field_of(s), a, b, -2, 2);
            } else {
                p.streamlines(field_of(s), field_of(s), a, b, -2, 2);
            }
            break;
        case 17: {
            const std::complex<double> c{s.unit(), s.unit()};
            p.domain_colouring([c](std::complex<double> z) { return (z - c) / (z * z + c); }, a, b, -2, 2);
            break;
        }
        case 18: p.field({field_of(s), field_of(s), -2, 2, -2, 2, s.chance(0.5), graphics::Color{1, 2, 3, 255}, s.chance(0.5) ? field_of(s) : Field{}}); break;
        case 19: {
            ShapeLayer layer;
            for (std::size_t i = 0; i < n; ++i) {
                const double x = any_number(s, 6.0);
                const double y = any_number(s, 6.0);
                switch (s.below(5)) {
                    case 3: layer.shapes.emplace_back(DataCross{{x, y}, any_number(s, 9.0), graphics::Style::stroked({9, 9, 9, 255})}); break;
                    case 0: layer.shapes.emplace_back(DataDisc{{x, y}, any_number(s, 9.0), graphics::Style::filled({9, 9, 9, 255})}); break;
                    case 1: layer.shapes.emplace_back(DataText{.at = {x, y}, .text = any_words(s), .color = {}}); break;
                    case 2: layer.shapes.emplace_back(DataImage{x, x + 1, y, y + 1, 2, 1, std::vector<graphics::Color>(s.chance(0.9) ? 2 : 3)}); break;
                    default: layer.shapes.emplace_back(DataPolygon{{{x, y}, {y, x}, {0, 1}}, graphics::Style::stroked({7, 7, 7, 255}), s.chance(0.5)}); break;
                }
            }
            layer.tight = s.chance(0.5);
            layer.legend = {{any_words(s), {}}};
            if (s.chance(0.3)) {
                layer.values = {any_number(s, 4.0), any_number(s, 4.0)};
            }
            p.shapes(std::move(layer));
            break;
        }
        default: p.annotate(any_number(s, 5.0), any_number(s, 5.0), any_words(s)); break;
    }
}

auto any_plot(std::int64_t seed) -> fuzz::Verdict {
    const auto build = [seed] {
        fuzz::Source s(static_cast<std::uint64_t>(seed));
        Plot p(any_options(s));
        const std::size_t layers = s.below(4);
        for (std::size_t i = 0; i < layers; ++i) {
            add_layer(s, p);
        }
        return p.render();
    };
    const auto first = build();
    const auto second = build();
    if (first.has_value() != second.has_value() || (first && !(*first == *second))) {
        return "the same input gave two scenes";
    }
    return sound_scene(first);
}

auto other_plot(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const Options o = any_options(s);
    switch (s.below(3)) {
        case 0: {
            std::vector<double> values = any_series(s, s.below(9));
            if (s.chance(0.8)) {
                std::ranges::for_each(values, [](double& v) { v = std::abs(v); });
            }
            std::vector<std::string> names(s.chance(0.5) ? values.size() : 0);
            std::ranges::generate(names, [&] { return any_words(s); });
            return sound_scene(pie_chart(values, names, o));
        }
        case 1: return sound_scene(polar_plot(function_of(s), s.chance(0.9) ? 0.0 : any_number(s, 9.0), 6.3, o));
        default: {
            std::vector<Scene> scenes;
            const std::size_t count = s.below(4);
            for (std::size_t i = 0; i < count; ++i) {
                Plot p(any_options(s));
                add_layer(s, p);
                if (auto made = p.render()) {
                    scenes.push_back(std::move(*made));
                }
            }
            const auto grid = plot_grid(scenes, s.below(3));
            return grid ? holds(graphics::to_svg(*grid).has_value(), "the grid cannot be drawn") : fuzz::skip();
        }
    }
}

// The parts of a page stay on it, whatever the names and the ranges are.
auto legends_and_bars(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    std::vector<LegendEntry> entries(s.below(40));
    for (LegendEntry& e : entries) {
        e.label = any_words(s);
        e.color = series_color(s.below(9));
    }
    Scene scene{.width = 200, .height = 150, .background = {}, .title = {}, .elements = {}};
    const double width = legend_width(entries, scene.width);
    if (!(width >= 0.0 && width <= scene.width) || (entries.empty() && width != 0.0)) {
        return "a legend wider than its page";
    }
    draw_legend(scene, entries, {scene.width - width, 10, width, 130}, graphics::kBlack);
    const double lo = any_number(s, 10.0);
    const double hi = lo + s.unit() * 100.0;
    const auto ticks = color_bar_ticks(lo, hi, 120);
    if (!(color_bar_width(ticks, scene.width) <= 28.0 + 0.2 * scene.width)) {
        return "a colour bar wider than its room";
    }
    if (std::abs(lo) <= 1e300 && hi > lo) {
        draw_color_bar(scene, s.chance(0.9) ? "magma" : "none", lo, hi, ticks, {20, 15}, 120, graphics::kBlack);
    }
    put_label(scene, {.at = {(s.unit() - 0.3) * 500.0, 20}, .text = any_words(s), .size = 12, .anchor = graphics::Anchor::middle});
    return sound_scene(scene);
}

// The labels read back as the values, the steps are equal and the range is covered.
auto ticks_cover(double a, double width, std::int64_t target) -> fuzz::Verdict {
    const double lo = a;
    const double hi = a + std::abs(width);
    const auto ticks = linear_ticks(lo, hi, static_cast<std::size_t>(target));
    const double size = std::max(std::abs(lo), std::abs(hi));
    if (!ticks) {
        return holds(!(hi - lo >= std::max(size * 1e-9, 1e-300) && size <= 1e300), "refused a good range");
    }
    if (ticks->size() < 2) {
        return "fewer than two ticks";
    }
    const double step = ticks->at(1).value - ticks->at(0).value;
    const double slack = 1e-6 * step + 4e-16 * size;
    if (!(ticks->front().value <= lo + slack && ticks->back().value >= hi - slack)) {
        return "the range is not covered";
    }
    if (ticks->size() > 4 * static_cast<std::size_t>(target) + 4) {
        return "too many ticks";
    }
    for (const Tick& t : *ticks) {
        double read = 0.0;
        const auto parsed = parse_number(t.label, read);
        if (parsed.ec != std::errc{} || parsed.length != t.label.size() || read != t.value) {
            return "the label " + t.label + " does not read back";
        }
    }
    for (const auto& [u, v] : *ticks | std::views::adjacent<2>) {
        if (std::abs((v.value - u.value) - step) > slack) {
            return "uneven steps";
        }
    }
    return fuzz::pass();
}

auto log_ticks_cover(double lo, double factor) -> fuzz::Verdict {
    const double hi = lo * factor;
    const auto ticks = log_ticks(lo, hi);
    if (!ticks) {
        return holds(!(lo >= 1e-300 && hi <= 1e300 && hi - lo >= lo * 1e-9), "refused a good range");
    }
    if (!std::ranges::all_of(*ticks, [](const Tick& t) { return t.value > 0.0; }) ||
        !std::ranges::is_sorted(*ticks, {}, &Tick::value)) {
        return "ticks that are not positive and increasing";
    }
    return holds(factor < 10.0 || (ticks->front().value <= lo && ticks->back().value >= hi), "decades do not cover");
}

auto dates_inside(double lo, double span) -> fuzz::Verdict {
    const auto ticks = date_ticks(lo, lo + span);
    if (!ticks) {
        return fuzz::skip();
    }
    return holds(std::ranges::is_sorted(*ticks, {}, &Tick::value) &&
                     std::ranges::all_of(*ticks,
                                         [&](const Tick& t) {
                                             return t.value >= lo - 1e-6 && t.value <= lo + span + 1e-6 &&
                                                    !t.label.empty();
                                         }),
                 "dates outside their range");
}

// A side of a cell carries a crossing exactly when its ends lie on different sides of the level.
auto contours_separate(std::int64_t seed, double level) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    Grid g{0, 1, 0, 1, 2 + s.below(7), 2 + s.below(7), {}};
    for (std::size_t i = 0; i < g.columns * g.rows; ++i) {
        g.values.push_back(s.chance(0.3) ? level : s.chance(0.05) ? std::numeric_limits<double>::quiet_NaN()
                                                                 : (s.unit() - 0.5) * 4.0);
    }
    // Columns and rows one apart, so that a crossing names its side.
    g.x1 = static_cast<double>(g.columns - 1);
    g.y1 = static_cast<double>(g.rows - 1);
    const auto lines = contour_lines(g, level);
    if (!lines) {
        return "refused";
    }
    std::size_t expected = 0;
    std::size_t fewer = 0;  // the most lines of the cells with a saddle, which can only touch a corner
    for (std::size_t j = 0; j + 1 < g.rows; ++j) {
        for (std::size_t i = 0; i + 1 < g.columns; ++i) {
            const std::array<std::array<std::size_t, 2>, 4> c{{{i, j}, {i + 1, j}, {i + 1, j + 1}, {i, j + 1}}};
            if (!std::ranges::all_of(c, [&](auto k) { return std::isfinite(g.at(k[0], k[1])); })) {
                continue;
            }
            std::size_t changes = 0;
            std::vector<std::array<double, 2>> places;
            for (std::size_t k = 0; k < 4; ++k) {
                const auto a = c.at(k);
                const auto b = c.at((k + 1) % 4);
                const double za = g.at(a[0], a[1]);
                const double zb = g.at(b[0], b[1]);
                if ((za >= level) == (zb >= level)) {
                    continue;
                }
                ++changes;
                const double t = (level - za) / (zb - za);
                const double x = std::lerp(static_cast<double>(a[0]), static_cast<double>(b[0]), t);
                const double y = std::lerp(static_cast<double>(a[1]), static_cast<double>(b[1]), t);
                places.push_back({x, y});
            }
            // Two crossings at one corner, which is on the level, are no line.
            if (changes == 2 && places.front() == places.back()) {
                continue;
            }
            const auto crossed = [&](const std::array<double, 2>& place) {
                return std::ranges::any_of(*lines, [&](const Segment& line) {
                    return std::ranges::any_of(line, [&](auto p) { return std::abs(p.x - place[0]) < 1e-9 && std::abs(p.y - place[1]) < 1e-9; });
                });
            };
            if (changes == 2 && !std::ranges::all_of(places, crossed)) {
                return "a side that changes has no crossing";
            }
            expected += changes == 2 ? 1 : 0;
            fewer += changes == 4 ? 2 : 0;
        }
    }
    return holds(lines->size() >= expected && lines->size() <= expected + fewer, "lines that no sides account for");
}

// The last bits of the values do not change a byte of the picture, also where values are on a level.
auto last_bits_do_not_count(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    std::array<double, 5> c{};
    std::ranges::generate(c, [&] { return static_cast<double>(s.below(5)) - 2.0; });
    if (std::ranges::all_of(c, [](double v) { return v == 0.0; })) {
        return fuzz::skip();  // nothing but 0: then values of 1e-16 are not small
    }
    // On this grid the values are multiples of 1/16, so that many are on the levels.
    const auto f = [&](double x, double y) { return c[0] * x * x + c[1] * y * y + c[2] * x * y + c[3] * x + c[4]; };
    const Grid g = sample_grid(f, -2, 2, -1, 1.5, 17, 11).value_or(Grid{});
    Grid other = g;
    std::ranges::for_each(other.values, [&](double& v) { v += (static_cast<double>(s.below(3)) - 1.0) * 2e-16 * std::max(1.0, std::abs(v)); });
    const std::vector<double> levels{-2.0, -1.0, 0.0, 0.25, 1.0, 2.0};
    const bool filled = s.chance(0.5);
    const auto drawn = [&](const Grid& grid) {
        Plot p({.width = 300, .height = 200});
        return (filled ? p.filled_contour(grid, levels) : p.contour(grid, levels)).render().and_then([](const Scene& scene) { return graphics::to_svg(scene); });
    };
    const std::string a = drawn(g).value_or("");
    const std::string b = drawn(other).value_or("");
    const auto from = static_cast<std::size_t>(std::max<std::ptrdiff_t>(std::ranges::mismatch(a, b).in1 - a.begin() - 40, 0));
    return a == b ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} and {}", filled ? "bands" : "lines", a.substr(from, 80), b.substr(from, 80))};
}

auto curves(std::int64_t seed, double a, double width) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const Function f = function_of(s);
    const double b = a + std::abs(width);
    const double hole = std::lerp(a, b, s.unit());
    const auto pieces = sample_function(f, a, b, {.initial = 2 + s.below(100), .depth = s.below(8),
                                                  .exclusions = {hole}});
    if (!pieces) {
        return holds(!(a < b), "refused a good interval");
    }
    for (const Points& piece : *pieces) {
        if (piece.empty()) {
            return "an empty piece";
        }
        for (const auto& p : piece) {
            if (!(p.x >= a && p.x <= b) || p.y != f(p.x) || !std::isfinite(p.y)) {
                return "a point that is not on the graph";
            }
        }
        if (!std::ranges::is_sorted(piece, {}, &graphics::Point::x)) {
            return "x goes back";
        }
        if (piece.front().x < hole && piece.back().x > hole) {
            return "an exclusion is joined across";
        }
    }
    return fuzz::pass();
}

auto statistics(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const std::vector<double> data = any_series(s, s.below(60));
    const auto finite_count = static_cast<std::size_t>(
        std::ranges::count_if(data, [](double v) { return std::abs(v) <= 1e300; }));
    const auto bins = histogram_bins(data, static_cast<BinRule>(s.below(5)), 1 + s.below(30));
    const auto box = box_stats(data);
    if (bins.has_value() != (finite_count > 0) || box.has_value() != (finite_count > 0)) {
        return "wrongly refused or accepted";
    }
    if (!bins) {
        return fuzz::pass();
    }
    std::size_t total = 0;
    for (const std::size_t c : bins->counts) {
        total += c;
    }
    if (total != finite_count || bins->edges.size() != bins->counts.size() + 1 || !std::ranges::is_sorted(bins->edges)) {
        return "the bins do not partition the data";
    }
    return holds(box->low <= box->high && box->first_quartile <= box->median && box->median <= box->third_quartile,
                 "quartiles out of order");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::integers(0, std::numeric_limits<std::int64_t>::max());
    const auto reals = fuzz::mixed(fuzz::magnitudes(-12, 12, true), fuzz::any_real(), 0.1);
    const auto names = fuzz::one_of(std::vector<std::string>{"viridis", "magma", "inferno", "plasma", "rdbu", "gray",
                                                             "hsv", "none"});
    return fuzz::Suite("fuzz: nimblecas.plot", 200)
        .law("plots_are_sound", any_plot, seeds)
        .law("other_plots_are_sound", other_plot, seeds)
        .law("ticks_cover_and_read_back", ticks_cover, reals, fuzz::magnitudes(-12, 12), fuzz::integers(2, 100))
        .law("log_ticks_cover", log_ticks_cover, fuzz::magnitudes(-200, 200), fuzz::magnitudes(0, 90))
        .law("date_ticks_stay_inside", dates_inside, fuzz::reals(-4e6, 3e6), fuzz::magnitudes(-3, 6))
        .law("contours_separate", contours_separate, seeds, fuzz::reals(-2, 2))
        .law("samples_lie_on_the_graph", curves, seeds, fuzz::reals(-5, 5), fuzz::reals(0, 8))
        .law("statistics_partition", statistics, seeds)
        .function("linear_ticks",
                  [](double a, double b) { return linear_ticks(a, b).transform([](auto t) { return t.size(); }); },
                  reals, reals)
        .function("log_ticks",
                  [](double a, double b) { return log_ticks(a, b).transform([](auto t) { return t.size(); }); }, reals,
                  reals)
        .function("date_ticks",
                  [](double a, double b) { return date_ticks(a, b).transform([](auto t) { return t.size(); }); },
                  reals, reals)
        .function("colormap", [](const std::string& n, double t) { return colormap(n, t).transform([](auto c) { return int{c.r}; }); },
                  names, fuzz::any_real())
        .function("series_color", [](std::int64_t i) { return int{series_color(static_cast<std::size_t>(i)).r}; },
                  fuzz::integers(0, 1000))
        .function("histogram_bins",
                  [](const std::vector<double>& v) { return histogram_bins(v).transform([](auto b) { return b.edges; }); },
                  fuzz::vectors_of(reals, 0, 20))
        .function("box_stats",
                  [](const std::vector<double>& v) { return box_stats(v).transform([](auto b) { return b.median; }); },
                  fuzz::vectors_of(reals, 0, 20))
        .function("sample_function",
                  [](double a, double b) {
                      return sample_function([](double x) { return 1.0 / x; }, a, b).transform([](auto p) { return p.size(); });
                  },
                  reals, reals)
        .function("sample_grid",
                  [](double a, double b, std::int64_t n) {
                      return sample_grid([](double x, double y) { return x + y; }, a, b, 0, 1,
                                         static_cast<std::size_t>(n), 3)
                          .transform([](const Grid& g) { return g.values.size(); });
                  },
                  reals, reals, fuzz::integers(0, 500))
        .law("last_bits_do_not_count", last_bits_do_not_count, seeds)
        .function("contour_lines",
                  [](double level) {
                      return contour_lines(Grid{0, 1, 0, 1, 2, 2, {1, -1, -1, 1}}, level).transform([](auto l) { return l.size(); });
                  },
                  fuzz::any_real())
        .function("day_number",
                  [](std::int64_t day) {
                      // The day after the day before, by the calendar of the standard library.
                      const std::chrono::year_month_day d{std::chrono::sys_days{std::chrono::days{day}}};
                      const auto text = std::format("{:04}-{:02}-{:02}", static_cast<int>(d.year()), static_cast<unsigned>(d.month()), static_cast<unsigned>(d.day()));
                      return holds(day_number(text) == static_cast<double>(day), text);
                  },
                  fuzz::integers(-700'000, 2'900'000))
        .function("day_numbers", [](const std::string& s) { return day_numbers(std::vector{s, std::string{"2000-01-01"}}).transform([](const auto& v) { return v.size(); }); },
                  fuzz::mixed(fuzz::any_string(20), fuzz::one_of(std::vector<std::string>{"1999-12-31", "2024-02-29 23:59"}), 0.3))
        .function("polar_page",
                  [](double reach, double width) {
                      return polar_page(reach, {.width = width}).transform([](const PolarPage& p) { return p.at(1.0, p.outer).x; });
                  },
                  reals, fuzz::any_real())
        .function("blank_page", [](double w, double h) { return blank_page({.width = w, .height = h}).transform([](const Scene& c) { return c.width; }); },
                  fuzz::reals(0, 5000), fuzz::reals(0, 5000))
        .function("domain_color", [](double re, double im) { return int{domain_color({re, im}).g}; }, fuzz::any_real(), fuzz::any_real())
        .function("pie_chart",
                  [](const std::vector<double>& v) { return pie_chart(v).transform([](const Scene& s) { return s.elements.size(); }); },
                  fuzz::vectors_of(reals, 0, 12))
        .function("polar_plot",
                  [](double a, double b) {
                      return polar_plot([](double t) { return t; }, a, b).transform([](const Scene& s) { return s.elements.size(); });
                  },
                  reals, reals)
        .function("theme", [](bool dark) { return int{theme(dark).ink.r}; }, fuzz::one_of(std::vector<bool>{false, true}))
        .function("short_number", [](double v, std::int64_t digits) { return short_number(v, static_cast<int>(digits)); },
                  fuzz::any_real(), fuzz::integers(-3, 30))
        .function("color_bar_ticks",
                  [](double lo, double hi, double height) { return color_bar_ticks(lo, hi, height).size(); }, reals, reals,
                  fuzz::any_real())
        .law("draw_legend_and_the_other_parts_of_a_page", legends_and_bars, seeds)
        .function("legend_width",
                  [](std::int64_t n, double page) {
                      return legend_width(std::vector<LegendEntry>(static_cast<std::size_t>(n), {"name", {}}), page);
                  },
                  fuzz::integers(0, 5), fuzz::reals(0, 4096))
        .function("color_bar_width", [](double a, double page) { return color_bar_width({{a, short_number(a)}}, page); }, reals,
                  fuzz::reals(0, 4096))
        .function("draw_color_bar",
                  [](double lo, double hi) {
                      Scene scene;
                      draw_color_bar(scene, "viridis", lo, hi, color_bar_ticks(lo, hi, 100), {10, 10}, 100, graphics::kBlack);
                      return scene.elements.size();
                  },
                  reals, reals)
        .function("put_label",
                  [](double x, const std::string& text) {
                      Scene scene;
                      put_label(scene, {.at = {x, 9}, .text = text});
                      return scene.elements.size();
                  },
                  fuzz::reals(-1e4, 1e4), fuzz::any_string(30))
        .function("plot_grid",
                  [](std::int64_t count, std::int64_t columns) {
                      const std::vector<Scene> scenes(static_cast<std::size_t>(count));
                      return plot_grid(scenes, static_cast<std::size_t>(columns)).transform([](const Scene& s) { return s.width; });
                  },
                  fuzz::integers(0, 9), fuzz::integers(0, 9))
        // Exercised through the random plots: Plot::line scatter area stem step bars histogram box
        // violin error_bars function parametric implicit region heat_map contour filled_contour
        // vector_field streamlines field shapes domain_colouring annotate render, Grid::at x y.
        .run();
}
