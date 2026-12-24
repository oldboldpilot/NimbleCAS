// Tests for nimblecas.charts.
// @author Olumuyiwa Oluwasanmi
//
// Sources of the expected values: counts, sums and positions by hand; the coordinates of the primaries of
// sRGB from IEC 61966-2-1. The golden pictures were rendered to PNG and looked at before they were committed.

import std;
import nimblecas.charts;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.multivariate;
import nimblecas.plot;
import nimblecas.render_checks;
import nimblecas.statbase;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::charts;
using nimblecas::graphics::Color;
using nimblecas::graphics::Point;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const std::filesystem::path g_golden =
    std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";

auto page(std::string title, bool dark = false) -> Options {
    Options o;
    o.width = 400;
    o.height = 300;
    o.title = std::move(title);
    o.dark = dark;
    return o;
}

auto noise(int i) -> double {
    const double v = std::sin(i * 12.9898) * 43758.5453;
    return v - std::floor(v);
}
// About normal: the sum of twelve uniform numbers less six.
auto bell(int i) -> double {
    double sum = -6.0;
    for (int k = 0; k < 12; ++k) {
        sum += noise(1000 * k + i);
    }
    return sum;
}
auto sample(int from, int count, const std::function<double(int)>& f) -> std::vector<double> {
    std::vector<double> out;
    for (int i = from; i < from + count; ++i) {
        out.push_back(f(i));
    }
    return out;
}

using Sheet = std::vector<std::pair<std::string, Result<Scene>>>;
const std::vector<std::string> g_quarters{"spring", "summer", "autumn", "winter"};
const std::vector<Series> g_sales{{"north", {3, 5, 2, 4}}, {"south", {4, 1, 3, -2}}, {"east", {1, 2, 2.5, 3}}};
const std::vector<Series> g_parts{{"north", {3, 5, 2, 4}}, {"south", {4, 1, 3, 2}}, {"east", {1, 2, 2.5, 3}}};

auto bars_sheet() -> Sheet {
    Sheet out;
    out.emplace_back("grouped", bar_groups(g_sales, g_quarters, {.numbers = true}, page("bars side by side")));
    out.emplace_back("stacked", bar_groups(g_sales, g_quarters, {.layout = BarLayout::stacked, .numbers = true}, page("bars upon each other")));
    out.emplace_back("percent", bar_groups(g_parts, g_quarters, {.layout = BarLayout::percent, .horizontal = true}, page("parts of 100, lying")));
    out.emplace_back("paired", paired_bars({"women", {5, 7, 6, 3}}, {"men", {6, 7, 4, 2}}, std::vector<std::string>{"0-19", "20-39", "40-64", "65+"}, page("pairs of bars")));
    out.emplace_back("paired histogram", paired_histogram({"first", sample(0, 300, bell)}, {"second", sample(300, 300, [](int i) { return 1.3 * bell(i) + 1; })}, 18, page("two samples back to back")));
    out.emplace_back("rectangles", rectangle_chart(std::vector<Point>{{2, 3}, {1, 5}, {3, 2}, {1.5, -1}}, std::vector<std::string>{"a", "b", "c", "d"}, page("widths and heights")));
    out.emplace_back("waterfall", waterfall_chart(std::vector<double>{5, 3, -4, 2, -7}, std::vector<std::string>{"sales", "rent", "tax", "gift", "loss"}, page("how a sum comes about")));
    out.emplace_back("pareto", pareto_chart(std::vector<double>{8, 40, 22, 5, 15}, std::vector<std::string>{"dents", "cracks", "dust", "other", "colour"}, page("shares and their sums")));
    out.emplace_back("funnel", funnel_chart(std::vector<double>{1000, 640, 310, 120, 45}, std::vector<std::string>{"visits", "carts", "orders", "returns", "x"}, page("stages")));
    return out;
}

auto shapes_sheet() -> Sheet {
    Sheet out;
    std::vector<BubbleSeries> bubbles{{"first", {}, {}}, {"second", {}, {}}};
    for (int i = 0; i < 24; ++i) {
        BubbleSeries& s = bubbles.at(static_cast<std::size_t>(i % 2));
        s.at.push_back({10 * noise(i), 5 * noise(i + 50) + (i % 2)});
        s.sizes.push_back(1 + 20 * noise(i + 90) * noise(i + 90));
    }
    out.emplace_back("bubbles", bubble_chart(bubbles, page("bubbles")));
    const std::vector<Point> slices{{3, 1}, {2, 1.4}, {4, 0.8}, {1, 1.2}};
    out.emplace_back("sectors", sector_chart(slices, g_quarters, 0.0, page("angles and radii")));
    out.emplace_back("ring", sector_chart(std::vector<Point>{{3, 1}, {2, 1}, {4, 1}, {1, 1}}, g_quarters, 0.55, page("ring")));
    out.emplace_back("rose", rose_chart(sample(0, 400, [](int i) { return 0.8 * bell(i) + 0.9; }), 16, page("directions")));
    const std::vector<std::string> skills{"speed", "strength", "patience", "wit", "luck"};
    const std::vector<Series> people{{"Ada", {4, 2, 5, 5, 1}}, {"Bo", {2, 5, 3, 1, 4}}};
    out.emplace_back("radar", radar_chart(people, skills, AxisRanges::common, page("over axes from a centre")));
    out.emplace_back("radar own", radar_chart(std::vector<Series>{{"small", {4, 200, 0.5}}, {"large", {9, 150, 0.9}}}, std::vector<std::string>{"litres", "metres", "share"}, AxisRanges::own, page("each axis with its own range")));
    std::vector<std::vector<double>> rows;
    std::vector<std::size_t> groups;
    for (int i = 0; i < 36; ++i) {
        const auto g = static_cast<std::size_t>(i % 3);
        const double base = static_cast<double>(g);
        rows.push_back({base + bell(i) / 3, 10 - 3 * base + bell(i + 50), 100 * noise(i), base * base + 0.4 * bell(i + 70)});
        groups.push_back(g);
    }
    out.emplace_back("parallel", parallel_axes_plot(rows, std::vector<std::string>{"length", "width", "mass", "age"}, groups, page("parallel axes")));
    TernarySeries dots{"samples", {}, false};
    TernarySeries path{"path", {}, true};
    for (int i = 0; i < 30; ++i) {
        dots.parts.push_back({noise(i), noise(i + 30), 2 * noise(i + 60)});
        path.parts.push_back({1.0 + i, 30.0 - i, 6.0 + 5 * std::sin(0.3 * i)});
    }
    out.emplace_back("ternary", ternary_plot(std::vector{dots, path}, {"sand", "silt", "clay"}, page("three parts of a whole")));
    return out;
}

auto areas_sheet() -> Sheet {
    Sheet out;
    std::vector<double> xs;
    std::vector<Series> areas{{"a", {}}, {"b", {}}, {"c", {}}};
    for (int i = 0; i <= 60; ++i) {
        const double x = 0.2 * i;
        xs.push_back(x);
        double k = 0.0;
        for (Series& s : areas) {
            s.values.push_back(1.2 + std::sin(x + 1.7 * k) + 0.2 * k);
            k += 1.0;
        }
    }
    out.emplace_back("areas", stacked_areas(xs, areas, StackBase::zero, page("areas upon each other")));
    out.emplace_back("percent areas", stacked_areas(xs, areas, StackBase::percent, page("parts of 100")));
    out.emplace_back("river", stacked_areas(xs, areas, StackBase::centred, page("about a middle line")));
    auto dates = page("over dates");
    dates.x_scale = plot::ScaleKind::date;
    std::vector<double> days;
    std::ranges::transform(xs, std::back_inserter(days), [](double x) { return 20'000 + 30 * x; });
    out.emplace_back("date areas", stacked_areas(days, areas, StackBase::zero, dates));
    const auto at = sample(0, 60, [](int i) { return 0.1 * i; });
    const auto measured = sample(0, 60, [](int i) { return 1 + 0.3 * i * 0.1 - 0.08 * i * i * 0.01 + 0.1 * bell(i); });
    out.emplace_back("fit", fit_chart(at, measured, 2, page("points and their least squares")));
    out.emplace_back("band", band_layer(at, sample(0, 60, [](int i) { return std::sin(0.1 * i) - 0.3; }), sample(0, 60, [](int i) { return std::sin(0.1 * i) + 0.3; }), {86, 180, 233, 110}, "within 0.3")
                                 .and_then([&](plot::ShapeLayer band) {
                                     return plot::Plot(page("a band about a line")).shapes(std::move(band)).function([](double x) { return std::sin(x); }, 0, 5.9, "sin").render();
                                 }));
    return out;
}

auto statistics_sheet() -> Sheet {
    Sheet out;
    const auto a = sample(0, 300, bell);
    const auto b = sample(500, 300, [](int i) { return 0.6 * bell(i - 500) + 0.6 * bell(i) + 1; });
    const auto c = sample(900, 300, [](int i) { return std::exp(0.6 * bell(i)); });
    out.emplace_back("matrix of plots", scatter_matrix(std::vector<Series>{{"first", a}, {"second", b}, {"third", c}}, page("every pair")));
    out.emplace_back("quantiles", quantile_plot(c, page("quantiles against the normal ones")));
    out.emplace_back("probabilities", probability_plot(a, page("probabilities")));
    out.emplace_back("cumulative", cumulative_plot(std::span{a}.first(60), 0.95, page("parts of the sample, with its band")));
    out.emplace_back("smooth", smooth_histogram(std::vector<Series>{{"first", a}, {"second", b}}, page("smooth densities")));
    out.emplace_back("density", density_histogram(a, b, 24, 20, page("counts in cells")));
    out.emplace_back("hexagons", hexagon_histogram(a, b, 16, page("counts in hexagons")));
    const auto wave = sample(0, 200, [](int i) { return std::sin(0.5 * i) + 0.5 * bell(i); });
    out.emplace_back("lag", lag_plot(wave, 1, page("each value against the next")));
    out.emplace_back("paired smooth", paired_smooth_histogram({"first", a}, {"second", b}, page("two densities back to back")));
    out.emplace_back("correlogram", correlogram(wave, 40, page("autocorrelation")));
    std::vector<std::vector<double>> places;
    for (int i = 0; i < 14; ++i) {
        places.push_back({noise(i) + 3 * (i % 3), noise(i + 40) + 2 * (i % 2)});
    }
    out.emplace_back("dendrogram", RealMatrix::from_rows(places)
                                       .and_then([](const RealMatrix& m) { return hierarchical_clustering(m, Linkage::average); })
                                       .and_then([](const std::vector<ClusterMerge>& merges) { return dendrogram_chart(merges, {}, page("a tree of clusters")); }));
    std::vector<std::vector<double>> table;
    for (int j = 0; j < 6; ++j) {
        table.push_back(sample(10 * j, 8, [](int i) { return std::floor(20 * noise(i)) - 5; }));
    }
    table.at(2).at(3) = std::nan("");
    out.emplace_back("table", matrix_plot(table, {.rows = {"a", "b", "c", "d", "e", "f"}, .numbers = true}, page("a table with a hole")));
    return out;
}

auto time_sheet() -> Sheet {
    Sheet out;
    out.emplace_back("dates", date_histogram(sample(0, 400, [](int i) { return 19'000 + 180 * noise(i) + 180 * noise(i + 500); }), DateBin::month, page("dates by months")));
    out.emplace_back("timeline", timeline_chart(std::vector<Event>{{"Newton", -119'500, -87'700}, {"Euler", -96'000, -67'900}, {"Lagrange", -85'500, -57'200},
                                                                   {"Gauss", -70'400, -41'900}, {"first theorem", -63'300, {}}, {"Riemann", -52'300, -37'800}, {"Noether", -32'100, -12'600}},
                                               page("lives")));
    out.emplace_back("calendar", calendar_chart(sample(0, 500, [](int i) { return 20'100 + std::floor(140 * noise(i)); }), sample(0, 500, [](int i) { return noise(i + 700); }), page("days of some months")));
    std::vector<Candle> candles;
    double last = 100.0;
    for (int i = 0; i < 60; ++i) {
        const double open = last;
        const double close = open + 2.2 * bell(i) * 0.7 + 0.15;
        candles.push_back({20'000.0 + i, open, std::max(open, close) + 1.5 * noise(i + 100), std::min(open, close) - 1.5 * noise(i + 200), close, 1000 * noise(i + 300)});
        last = close;
    }
    out.emplace_back("candles", trading_chart(candles, {.volume = true, .averages = {5, 20}}, page("prices, volume and means")));
    out.emplace_back("price bars", trading_chart(std::span{candles}.first(30), {.style = CandleStyle::bars}, page("price bars", true)));
    std::vector<double> closes;
    std::ranges::transform(candles, std::back_inserter(closes), &Candle::close);
    out.emplace_back("renko", renko_chart(closes, 2.0, page("bricks")));
    constexpr double kEndless = std::numeric_limits<double>::infinity();
    out.emplace_back("numbers", number_line(std::vector<NumberSet>{{"x < -1 or x >= 2", {}, {{-kEndless, -1, false, false}, {2, kEndless, true, false}}}, {"(0, 3]", {}, {{0, 3, false, true}}}, {"primes", {2, 3, 5, 7}, {}}}, page("sets of numbers")));
    std::vector<Word> words;
    int i = 0;
    for (const std::string_view w : {"matrix", "integral", "series", "group", "limit", "prime", "graph", "vector", "field", "ring", "tensor", "knot", "curve", "proof", "lemma", "tree",
                                     "root", "norm", "basis", "kernel", "ideal", "module", "sheaf", "chain", "flow", "map", "set", "cone", "fibre", "torus"}) {
        words.push_back({std::string{w}, 10.0 / (1.0 + 0.35 * i++)});
    }
    out.emplace_back("words", word_cloud(words, page("words by their weight")));
    return out;
}

auto color_sheet() -> Sheet {
    Sheet out;
    std::vector<ColorPoint> marks;
    for (const auto& [name, color] : {std::pair{"orange", Color{255, 165, 0, 255}}, std::pair{"teal", Color{0, 128, 128, 255}}}) {
        marks.push_back({name, chromaticity_of(color).value_or(Point{})});
    }
    auto large = page("what the eye can see");
    large.height = 400;
    out.emplace_back("colours", chromaticity_plot(marks, large));
    large.dark = true;
    out.emplace_back("colours, dark", chromaticity_plot({}, large));
    return out;
}

// --- Known answers -----------------------------------------------------------------------------------------

// The corners of all filled polygons of a colour, within groups too.
auto boxes_of(const std::vector<graphics::Element>& elements, Color fill) -> std::vector<graphics::Rect> {
    std::vector<graphics::Rect> out;
    for (const auto& e : elements) {
        if (const auto group = get_ref<graphics::Group>(e.shape)) {
            out.append_range(boxes_of(group->get().elements, fill));
        }
        if (const auto polygon = get_ref<graphics::Polygon>(e.shape); polygon && polygon->get().style.fill == fill) {
            const auto [x0, x1] = std::ranges::minmax(polygon->get().points | std::views::transform(&Point::x));
            const auto [y0, y1] = std::ranges::minmax(polygon->get().points | std::views::transform(&Point::y));
            out.push_back({x0, y0, x1 - x0, y1 - y0});
        }
    }
    return out;
}
auto near(double a, double b, double tolerance = 1e-6) -> bool { return std::abs(a - b) <= tolerance; }

// All shapes of a kind, within groups too, in the order of drawing.
template <class T>
auto all_of_kind(const std::vector<graphics::Element>& elements) -> std::vector<T> {
    std::vector<T> out;
    for (const auto& e : elements) {
        if (const auto group = get_ref<graphics::Group>(e.shape)) {
            out.append_range(all_of_kind<T>(group->get().elements));
        }
        if (const auto shape = get_ref<T>(e.shape)) {
            out.push_back(shape->get());
        }
    }
    return out;
}

constexpr Color kGreen{0, 158, 115, 255};
constexpr Color kRed{213, 94, 0, 255};
auto first_color() -> Color { return plot::series_color(0); }
auto plain() -> Options { return page(""); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.charts")
        .test("golden_pictures",
              [](TestContext& t) {
                  int number = 0;
                  for (const Sheet& sheet : {bars_sheet(), shapes_sheet(), areas_sheet(), statistics_sheet(), time_sheet(), color_sheet()}) {
                      std::vector<Scene> all;
                      for (const auto& [name, scene] : sheet) {
                          t.with(scene, name + " renders", [&](const Scene& s) {
                              t.expect_that(graphics::to_svg(s), [](const std::string& svg) { return !checks::xml_problem(svg); }, name + " is well formed");
                              all.push_back(s);
                          });
                      }
                      t.with(plot::plot_grid(all, 3).and_then([](const Scene& s) { return graphics::to_png(s); }), "a sheet", [&](const std::string& png) {
                          t.expect(!checks::png_problem(png), "is a sound PNG");
                          const auto problem = checks::golden_problem(g_golden.string(), std::format("charts_{}.png", number), png);
                          t.expect(!problem, problem.value_or(""));
                      });
                      ++number;
                  }
              })
        .test("bars_have_the_lengths_of_their_values",
              [](TestContext& t) {
                  const std::vector<Series> two{{"", {1, 3}}, {"", {3, 1}}};
                  t.with(bar_groups(two, {}, {.layout = BarLayout::percent}, plain()), "percent", [&](const Scene& s) {
                      const auto lower = boxes_of(s.elements, first_color());
                      const auto upper = boxes_of(s.elements, plot::series_color(1));
                      t.expect(lower.size() == 2 && upper.size() == 2, "two bars of two parts");
                      const double whole = lower.at(0).height + upper.at(0).height;
                      t.expect(near(lower.at(0).height, whole / 4) && near(lower.at(1).height, 3 * whole / 4) && near(lower.at(1).height + upper.at(1).height, whole),
                               "1 of 4 and 3 of 4");
                  });
                  t.with(waterfall_chart(std::vector<double>{5, -2}, {}, plain()), "waterfall", [&](const Scene& s) {
                      const auto rise = boxes_of(s.elements, kGreen);
                      const auto fall = boxes_of(s.elements, kRed);
                      const auto total = boxes_of(s.elements, first_color());
                      t.expect(rise.size() == 1 && fall.size() == 1 && total.size() == 1, "three bars");
                      t.expect(near(fall.at(0).height, 0.4 * rise.at(0).height) && near(total.at(0).height, 0.6 * rise.at(0).height) &&
                                   near(fall.at(0).y, rise.at(0).y),
                               "5, then down by 2 from there, 3 in all");
                  });
                  t.with(pareto_chart(std::vector<double>{1, 3, 6}, std::vector<std::string>{"one", "three", "six"}, plain()), "pareto", [&](const Scene& s) {
                      const auto bars = boxes_of(s.elements, first_color());
                      t.expect(bars.size() == 4, "three bars and the mark of the legend");
                      t.expect(near(bars.at(1).height, 0.5 * bars.at(0).height) && near(bars.at(2).height, bars.at(0).height / 6), "6, 3 and 1 in descending order");
                      std::vector<std::pair<double, std::string>> names;
                      for (const auto& text : all_of_kind<graphics::Text>(s.elements)) {
                          if (text.text == "one" || text.text == "three" || text.text == "six") {
                              names.emplace_back(text.at.x, text.text);
                          }
                      }
                      std::ranges::sort(names);
                      t.expect(names.size() == 3 && names.front().second == "six" && names.back().second == "one", "with their names");
                  });
                  t.with(rectangle_chart(std::vector<Point>{{2, 3}, {1, 6}}, {}, plain()), "rectangles", [&](const Scene& s) {
                      const auto a = boxes_of(s.elements, first_color());
                      const auto b = boxes_of(s.elements, plot::series_color(1));
                      t.expect(a.size() == 1 && b.size() == 1 && near(a.at(0).width, 2 * b.at(0).width) && near(b.at(0).height, 2 * a.at(0).height) &&
                                   near(b.at(0).x, a.at(0).x + a.at(0).width),
                               "widths and heights side by side");
                  });
              })
        .test("dates_fall_into_their_units",
              [](TestContext& t) {
                  // 1970: January has the days 0 to 30, February 31 to 58, March starts at 59.
                  t.with(date_histogram(std::vector<double>{0, 30.9, 31, 59}, DateBin::month, plain()), "months", [&](const Scene& s) {
                      const auto bars = boxes_of(s.elements, first_color());
                      t.expect(bars.size() == 3 && near(bars.at(0).height, 2 * bars.at(1).height) && near(bars.at(1).height, bars.at(2).height), "2, 1 and 1");
                      t.expect(bars.size() == 3 && near(bars.at(0).width / 31, bars.at(1).width / 28) && near(bars.at(0).width, bars.at(2).width), "31, 28 and 31 days");
                  });
                  // The day 0 was a Thursday, so the day 4 was a Monday.
                  t.with(date_histogram(std::vector<double>{0, 3, 4}, DateBin::week, plain()), "weeks", [&](const Scene& s) {
                      const auto bars = boxes_of(s.elements, first_color());
                      t.expect(bars.size() == 2 && near(bars.at(0).height, 2 * bars.at(1).height) && near(bars.at(0).width, bars.at(1).width), "2 and 1");
                  });
              })
        .test("quantiles_and_their_line",
              [](TestContext& t) {
                  // Against q(p) = p the points are ((i - 1/2) / 8, i). The quartiles of 1 .. 8 are 2.75 and 6.25, so the line
                  // is y = 7 p + 1: at p = 1/16 and 15/16 it has the values 1.4375 and 7.5625.
                  const std::vector<double> sample{8, 1, 7, 2, 6, 3, 5, 4};
                  t.with(quantile_plot(sample, [](double p) { return p; }, plain()), "a plot", [&](const Scene& s) {
                      const auto dots = all_of_kind<graphics::Circle>(s.elements);
                      const auto lines = all_of_kind<graphics::Polygon>(s.elements);
                      const auto line = std::ranges::find_if(lines, [](const auto& p) { return p.points.size() == 2; });
                      t.expect(dots.size() == 8 && line != lines.end(), "eight points and a line");
                      if (dots.size() == 8 && line != lines.end()) {
                          const double unit = (dots.back().centre.y - dots.front().centre.y) / 7;  // pixels to 1, downwards
                          t.expect(near(line->points.at(0).x, dots.front().centre.x) && near(line->points.at(1).x, dots.back().centre.x), "from the first to the last");
                          t.expect(near(line->points.at(0).y, dots.front().centre.y + 0.4375 * unit) && near(line->points.at(1).y, dots.back().centre.y - 0.4375 * unit), "through the quartiles");
                      }
                  });
              })
        .test("autocorrelation_of_a_changing_sign",
              [](TestContext& t) {
                  // Of +1, -1, ... with ten values: r(k) = (-1)^k (10 - k) / 10.
                  std::vector<double> signs;
                  for (int i = 0; i < 10; ++i) {
                      signs.push_back(i % 2 == 0 ? 1.0 : -1.0);
                  }
                  t.with(correlogram(signs, 3, plain()), "a plot", [&](const Scene& s) {
                      const auto dots = all_of_kind<graphics::Circle>(s.elements);
                      const auto stems = all_of_kind<graphics::Line>(s.elements);
                      t.expect(dots.size() == 4 && stems.size() >= 4, "four stems");
                      const double top = dots.at(0).centre.y;
                      const double one = stems.back().from.y - top;  // the stems start at 0
                      t.expect(near(dots.at(1).centre.y, top + 1.9 * one) && near(dots.at(2).centre.y, top + 0.2 * one) && near(dots.at(3).centre.y, top + 1.7 * one),
                               "1, -0.9, 0.8 and -0.7");
                  });
              })
        .test("a_column_of_one_small_value",
              [](TestContext& t) {
                  const std::vector<Series> columns{{"", {3e-9}}, {"", {0}}};
                  t.expect_that(scatter_matrix(columns, plain()), [](const Scene& s) {
                      return graphics::to_svg(s).has_value() && std::ranges::all_of(all_of_kind<graphics::Polygon>(s.elements), [&](const auto& p) {
                          return std::ranges::all_of(p.points, [&](Point q) { return q.x >= 0 && q.x <= s.width; });
                      });
                  }, "all of it on the page");
              })
        .test("bricks",
              [](TestContext& t) {
                  // From 100: three up to 103, no turn at 101.5, one down from 102 to 101 at 100.9.
                  t.with(renko_chart(std::vector<double>{100, 103.5, 101.5, 100.9}, 1.0, plain()), "a chart", [&](const Scene& s) {
                      const auto up = boxes_of(s.elements, kGreen);
                      const auto down = boxes_of(s.elements, kRed);
                      t.expect(up.size() == 3 && down.size() == 1 && near(down.at(0).y, up.at(1).y), "three up, one down beside the second");
                  });
              })
        .test("a_tree_of_three",
              [](TestContext& t) {
                  const std::vector<ClusterMerge> merges{{0, 2, 1.0, 2}, {3, 1, 4.0, 3}};
                  t.with(dendrogram_chart(merges, std::vector<std::string>{"a", "b", "c"}, plain()), "a chart", [&](const Scene& s) {
                      std::vector<graphics::Polygon> hooks;
                      std::ranges::copy_if(all_of_kind<graphics::Polygon>(s.elements), std::back_inserter(hooks), [](const auto& p) { return !p.closed; });
                      t.expect(hooks.size() == 2, "two merges");
                      const auto height = [](const graphics::Polygon& p) { return p.points.back().y - p.points.at(1).y; };
                      t.expect(hooks.size() == 2 && near(height(hooks.at(1)), 4 * height(hooks.at(0))), "at 1 and at 4");
                      t.expect(hooks.size() == 2 && near(hooks.at(1).points.front().x, 0.5 * hooks.at(0).points.front().x + 0.5 * hooks.at(0).points.back().x), "from the middle of the first");
                  });
              })
        .test("colours",
              [](TestContext& t) {
                  // The primaries of IEC 61966-2-1.
                  for (const auto& [color, x, y] : {std::tuple{Color{255, 0, 0, 255}, 0.64, 0.33}, std::tuple{Color{0, 255, 0, 255}, 0.30, 0.60},
                                                    std::tuple{Color{0, 0, 255, 255}, 0.15, 0.06}}) {
                      t.expect_that(chromaticity_of(color), [&](Point p) { return near(p.x, x, 1e-4) && near(p.y, y, 1e-4); }, "a primary");
                  }
                  t.expect_error(chromaticity_of({0, 0, 0, 255}), MathError::domain_error, "black");
              })
        .test("what_cannot_be_drawn_is_refused",
              [](TestContext& t) {
                  constexpr auto domain = MathError::domain_error;
                  constexpr auto beyond = MathError::not_implemented;
                  const std::vector<double> none;
                  const std::vector<double> one{1};
                  t.expect_error(bar_groups({}, {}), domain, "no series");
                  t.expect_error(bar_groups(std::vector<Series>{{"", {1, 2}}, {"", {1}}}), domain, "series of two lengths");
                  t.expect_error(bar_groups(std::vector<Series>{{"", {1, -2}}}, {}, {.layout = BarLayout::percent}), domain, "a negative part");
                  t.expect_error(bar_groups(std::vector<Series>{{"", std::vector<double>(2001, 1.0)}}), beyond, "too many bars");
                  t.expect_error(rectangle_chart(std::vector<Point>{{0, 1}}), domain, "no width");
                  t.expect_error(sector_chart(std::vector<Point>{{1, 1}}, {}, 1.0), domain, "a ring without a width");
                  t.expect_error(radar_chart(std::vector<Series>{{"", {1, 2}}}, std::vector<std::string>{"a", "b"}), domain, "two axes");
                  t.expect_error(ternary_plot(std::vector<TernarySeries>{{"", {{0, 0, 0}}, false}}, {"", "", ""}), domain, "nothing of anything");
                  t.expect_error(stacked_areas(std::vector<double>{0, 0}, std::vector<Series>{{"", {1, 2}}}), domain, "places that do not ascend");
                  t.expect_error(fit_chart(std::vector<double>{0, 1}, std::vector<double>{0, 1}, 2), domain, "fewer points than coefficients");
                  t.expect_error(quantile_plot(one), domain, "one value");
                  t.expect_error(probability_plot(std::vector<double>{2, 2, 2}), domain, "no spread");
                  t.expect_error(cumulative_plot(one, 1.0), domain, "certainty");
                  t.expect_error(correlogram(std::vector<double>{3, 3, 3}, 1), domain, "a constant");
                  t.expect_error(lag_plot(one, 1), domain, "a lag beyond the end");
                  t.expect_error(dendrogram_chart(std::vector<ClusterMerge>{{0, 0, 1, 2}}), domain, "a merge with itself");
                  t.expect_error(date_histogram(std::vector<double>{0, 1e6}, DateBin::day), beyond, "a million days");
                  t.expect_error(date_histogram(std::vector<double>{1e9}), domain, "no date");
                  t.expect_error(trading_chart(std::vector<Candle>{{0, 5, 4, 3, 3.5, 0}}), domain, "an open above the high");
                  t.expect_error(renko_chart(none, 1), domain, "no price");
                  t.expect_error(renko_chart(std::vector<double>{0, 1e5}, 1), beyond, "too many bricks");
                  t.expect_error(number_line(std::vector<NumberSet>{{"", {}, {{2, 1, true, true}}}}), domain, "an interval from 2 to 1");
                  t.expect_error(word_cloud(std::vector<Word>{{"a", 0}}), domain, "a word without weight");
                  t.expect_error(sector_chart(std::vector<Point>{{1, 1}}, {}, 0.0, {.width = 60}), domain, "too small a page");
              })
        .run();
}
