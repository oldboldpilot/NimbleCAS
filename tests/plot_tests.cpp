// Tests for nimblecas.plot.
// @author Olumuyiwa Oluwasanmi
//
// Sources of the expected values: tick positions, bins, quartiles and saddle cases by hand; day
// numbers from Python's datetime; colour control points as published with matplotlib. The golden
// pictures were rendered to PNG and looked at, on a light and a dark background, before they were
// committed.

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.render_checks;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::plot;
using nimblecas::graphics::Scene;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const std::filesystem::path g_golden =
    std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";

auto labels(const Result<std::vector<Tick>>& ticks) -> std::string {
    std::string out;
    for (const Tick& t : ticks.value_or(std::vector<Tick>{})) {
        out += (out.empty() ? "" : " ") + t.label;
    }
    return out;
}

auto values(std::initializer_list<double> v) -> std::vector<double> { return v; }

auto grid_of(const Field& f, std::size_t n = 61, double r = 3.0) -> Grid {
    return sample_grid(f, -r, r, -r, r, n, n).value_or(Grid{});
}

// One of every kind of plot.
auto gallery(bool dark) -> std::vector<std::pair<std::string, Result<Scene>>> {
    const auto options = [dark](std::string title) {
        return Options{.width = 400, .height = 300, .title = std::move(title), .x_label = "x", .y_label = "y",
                       .dark = dark};
    };
    std::vector<double> xs;
    std::vector<double> ys;
    std::vector<double> zs;
    std::vector<double> data;
    for (int i = 0; i <= 12; ++i) {
        xs.push_back(i);
        ys.push_back(std::sin(i * 0.5) * 3.0);
        zs.push_back(2.0 + std::cos(i * 0.7));
    }
    for (int i = 0; i < 300; ++i) {
        data.push_back(std::sin(i * 12.9898) * 2.0 + std::cos(i * 4.1414));
    }
    const std::vector<std::vector<double>> groups{{data.begin(), data.begin() + 100},
                                                  {data.begin() + 100, data.begin() + 160},
                                                  {1, 2, 2, 3, 3, 3, 4, 9}};
    const Field bowl = [](double x, double y) { return std::sin(x) * std::cos(y); };
    const Field hills = [](double x, double y) { return std::exp(-(x * x + y * y) / 3.0) + 0.3 * std::sin(x * y); };

    std::vector<std::pair<std::string, Result<Scene>>> out;
    out.emplace_back("lines", Plot(options("line, scatter and area"))
                                  .area(xs, zs, "area")
                                  .line(xs, ys, "sine")
                                  .scatter(xs, zs, "points")
                                  .annotate(3, std::sin(1.5) * 3.0, "a maximum")
                                  .render());
    out.emplace_back("stem_step", Plot(options("stem, step and error bars"))
                                      .stem(xs, ys, "stem")
                                      .step(xs, zs, "step")
                                      .error_bars(xs, zs, std::vector<double>(xs.size(), 0.4), "error")
                                      .render());
    out.emplace_back("function", Plot(options("poles and jumps are breaks"))
                                     .function([](double x) { return 1.0 / (x - 1.0); }, -3, 4, "1/(x-1)")
                                     .function([](double x) { return std::floor(x); }, -3, 4, "floor")
                                     .function([](double x) { return std::sqrt(x); }, -3, 4, "sqrt")
                                     .render());
    out.emplace_back("tan", Plot(options("tan x")).function([](double x) { return std::tan(x); }, -5, 5).render());
    auto logs = options("logarithmic axes");
    logs.x_scale = ScaleKind::logarithmic;
    logs.y_scale = ScaleKind::logarithmic;
    out.emplace_back("log", Plot(logs)
                                .function([](double x) { return x * x; }, 0.01, 1000, "x^2")
                                .function([](double x) { return 100.0 * std::sqrt(x); }, 0.01, 1000, "100 sqrt x")
                                .render());
    auto dates = options("a year of days");
    dates.x_scale = ScaleKind::date;
    std::vector<double> days;
    std::vector<double> level;
    for (int i = 0; i < 365; ++i) {
        days.push_back(20454 + i);
        level.push_back(std::sin(i / 30.0) + i / 200.0);
    }
    out.emplace_back("date", Plot(dates).line(days, level).render());
    out.emplace_back("bars", Plot(options("bars with long names"))
                                 .bars({3, -1, 4, 1.5, 5}, {"alpha", "beta", "a rather long name", "delta", "epsilon"})
                                 .render());
    out.emplace_back("histogram", Plot(options("histogram, Freedman-Diaconis"))
                                      .histogram(data, BinRule::freedman_diaconis)
                                      .render());
    out.emplace_back("box", Plot(options("box plot")).box(groups, {"first", "second", "third"}).render());
    out.emplace_back("violin", Plot(options("violin plot")).violin(groups).render());
    out.emplace_back("heat", Plot(options("heat map")).heat_map(grid_of(bowl, 25)).render());
    out.emplace_back("contour", Plot(options("contours")).contour(grid_of(hills)).render());
    out.emplace_back("filled", Plot(options("filled contours")).filled_contour(grid_of(hills)).render());
    out.emplace_back("implicit",
                     Plot(options("implicit curves and a region"))
                         .region([](double x, double y) { return x * x + y * y < 1.0; }, -3, 3, -3, 3)
                         .implicit([](double x, double y) { return y * y - x * x * x + 2.0 * x - 1.0; }, -3, 3, -3, 3,
                                   "cubic")
                         .implicit([](double x, double y) { return y - 1.0 / x; }, -3, 3, -3, 3, "y = 1/x")
                         .render());
    const Field u = [](double, double y) { return y; };
    const Field v = [](double x, double y) { return -std::sin(x) - 0.2 * y; };
    out.emplace_back("vectors", Plot(options("vector field")).vector_field(u, v, -6, 6, -3, 3).render());
    out.emplace_back("phase", Plot(options("phase portrait of a damped pendulum"))
                                  .streamlines(u, v, -6, 6, -3, 3)
                                  .render());
    out.emplace_back("domain", Plot(options("(z^2-1)/(z^2+1)"))
                                   .domain_colouring(
                                       [](std::complex<double> z) { return (z * z - 1.0) / (z * z + 1.0); }, -2, 2,
                                       -2, 2)
                                   .render());
    out.emplace_back("parametric", Plot(options("parametric"))
                                       .parametric([](double t) { return std::cos(3 * t); },
                                                   [](double t) { return std::sin(2 * t); }, 0, 6.283185307179586)
                                       .render());
    const std::vector<double> shares{40, 25, 20, 10, 4, 1};
    const std::vector<std::string> names{"rent", "food", "travel", "books", "music", "other"};
    out.emplace_back("pie", pie_chart(shares, names, options("pie")));
    out.emplace_back("polar", polar_plot([](double a) { return 1.0 + std::cos(a); }, 0, 6.283185307179586,
                                         options("polar: cardioid")));
    return out;
}

auto same_sign(const Points& piece) -> bool {
    return std::ranges::all_of(piece, [](auto p) { return p.x < 0; }) ||
           std::ranges::all_of(piece, [](auto p) { return p.x > 0; });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.plot")
        .test("ticks_are_nice_numbers",
              [](TestContext& t) {
                  t.expect_eq(labels(linear_ticks(0, 10)), std::string{"0 2 4 6 8 10"}, "0..10");
                  t.expect_eq(labels(linear_ticks(0, 1, 5)), std::string{"0 0.25 0.5 0.75 1"}, "quarters");
                  t.expect_eq(labels(linear_ticks(-0.3, 0.3, 7)), std::string{"-0.3 -0.2 -0.1 0 0.1 0.2 0.3"}, "tenths");
                  t.expect_eq(labels(linear_ticks(1e8, 5e8, 5)), std::string{"1e8 2e8 3e8 4e8 5e8"}, "large");
                  t.expect_eq(labels(linear_ticks(0, 4e-7, 5)), std::string{"0 1e-7 2e-7 3e-7 4e-7"}, "small");
                  t.expect(!linear_ticks(1, 1) && !linear_ticks(2, 1) && !linear_ticks(1e20, 1e20 + 1e5), "refused");
                  t.expect_eq(labels(log_ticks(1, 1000)), std::string{"1 10 100 1000"}, "decades");
                  t.expect_eq(labels(log_ticks(1e-20, 1e20, 5)), std::string{"1e-20 1e-12 1e-4 1e4 1e12 1e20"},
                              "thinned");
                  t.expect(!log_ticks(0, 1), "zero on a log scale");
                  t.expect_eq(labels(date_ticks(20454, 20454 + 364)),
                              std::string{"2026-01 2026-03 2026-05 2026-07 2026-09 2026-11"}, "months");
                  t.expect_eq(labels(date_ticks(0, 7300)), std::string{"1970 1975 1980 1985"}, "years");
                  t.expect_eq(labels(date_ticks(20454, 20455)),
                              std::string{"01-01 00:00 01-01 06:00 01-01 12:00 01-01 18:00 01-02 00:00"}, "hours");
                  const auto late = date_ticks(5e-6, 36.0);
                  t.expect(late && late->front().value >= 5e-6, "no tick before the range");
              })
        .test("colour_maps_end_at_their_control_points",
              [](TestContext& t) {
                  t.expect(*colormap("viridis", 0.0) == graphics::Color{0x44, 0x01, 0x54, 255}, "viridis low");
                  t.expect(*colormap("viridis", 2.0) == graphics::Color{0xfd, 0xe7, 0x25, 255}, "viridis high");
                  t.expect(*colormap("gray", 0.5) == graphics::Color{128, 128, 128, 255}, "grey");
                  t.expect(!colormap("nope", 0.5) && !colormap("gray", std::nan("")), "refused");
              })
        .test("bins_and_quartiles",
              [](TestContext& t) {
                  const auto bins = histogram_bins(values({1, 2, 3, 4, 5, 6, 7, 8}));
                  t.expect(bins && bins->edges == values({1, 2.75, 4.5, 6.25, 8}), "Sturges edges");
                  t.expect(bins && bins->counts == std::vector<std::size_t>{2, 2, 2, 2}, "Sturges counts");
                  const auto two = histogram_bins(values({0, 1, 1, 2}), BinRule::count, 2);
                  t.expect(two && two->counts == std::vector<std::size_t>{1, 3}, "the lower edge belongs to its bin");
                  const auto box = box_stats(values({100, 3, 1, 4, 2}));
                  t.expect(box && box->first_quartile == 2 && box->median == 3 && box->third_quartile == 4 &&
                               box->low == 1 && box->high == 4 && box->outliers == values({100}),
                           "quartiles and outliers");
                  t.expect(!box_stats(values({std::nan("")})) && !histogram_bins({}), "no data");
              })
        .test("poles_jumps_and_exclusions_are_breaks",
              [](TestContext& t) {
                  const auto pole = sample_function([](double x) { return 1.0 / x; }, -1, 1);
                  t.expect(pole && std::ranges::all_of(*pole, same_sign), "no piece crosses the pole of 1/x");
                  const auto square = sample_function([](double x) { return 1.0 / ((x - 0.1) * (x - 0.1)); }, -1, 1);
                  t.expect(square && std::ranges::all_of(*square,
                                                         [](const Points& p) {
                                                             return p.front().x < 0.1 == p.back().x < 0.1;
                                                         }),
                           "nor the pole of 1/(x-0.1)^2");
                  const auto steps = sample_function([](double x) { return std::floor(x); }, 0, 3);
                  t.expect(steps && std::ranges::all_of(*steps,
                                                        [](const Points& p) {
                                                            return std::ranges::all_of(
                                                                p, [&](auto q) { return q.y == p.front().y; });
                                                        }),
                           "every piece of floor is level");
                  const auto smooth = sample_function([](double x) { return std::sin(x); }, 0, 10);
                  t.expect(smooth && smooth->size() == 1, "sine is one piece");
                  const auto root = sample_function([](double x) { return std::sqrt(x); }, -1, 1);
                  t.expect(root && root->size() == 1 && root->front().front().x >= 0 &&
                               root->front().front().x < 1e-4,
                           "the end of the domain of sqrt");
                  const auto held = sample_function([](double x) { return x; }, 0, 1, {.exclusions = {0.5}});
                  t.expect(held && held->size() == 2 && held->front().back().x < 0.5 && held->back().front().x > 0.5,
                           "an exclusion");
                  t.expect(!sample_function([](double x) { return x; }, 1, 1), "empty interval");
              })
        .test("a_saddle_cell_follows_the_bilinear_surface",
              [](TestContext& t) {
                  const Grid cell{0, 1, 0, 1, 2, 2, {1, -1, -1, 1}};
                  const auto nearest = [](const std::vector<Segment>& lines, double x, double y) {
                      return std::ranges::any_of(lines, [&](const Segment& s) {
                          return std::abs(0.5 * (s[0].x + s[1].x) - x) < 0.3 &&
                                 std::abs(0.5 * (s[0].y + s[1].y) - y) < 0.3;
                      });
                  };
                  const auto zero = contour_lines(cell, 0.0);
                  t.expect(zero && zero->size() == 2 && nearest(*zero, 1, 0) && nearest(*zero, 0, 1),
                           "at the saddle value the upper corners are joined");
                  const auto above = contour_lines(cell, 0.5);
                  t.expect(above && above->size() == 2 && nearest(*above, 0, 0) && nearest(*above, 1, 1),
                           "above it they are apart");
                  const auto circle = contour_lines(grid_of([](double x, double y) { return x * x + y * y; }, 121), 1.0);
                  t.expect(circle && !circle->empty() && std::ranges::all_of(*circle,
                                                                             [](const Segment& s) {
                                                                                 return std::abs(std::hypot(s[0].x, s[0].y) - 1.0) < 1e-3;
                                                                             }),
                           "a circle");
              })
        .test("data_that_cannot_be_plotted_is_refused",
              [](TestContext& t) {
                  const auto domain = [](const Result<Scene>& s) { return !s && s == std::unexpected(MathError::domain_error); };
                  t.expect(domain(Plot().line({1, 2}, {1}).render()), "lengths");
                  t.expect(domain(Plot().line({}, {}).render()), "empty");
                  t.expect(domain(Plot({.width = 10}).render()), "tiny page");
                  t.expect(domain(Plot({.y_scale = ScaleKind::logarithmic}).line({1, 2}, {0, 1}).render()), "log of zero");
                  t.expect(domain(Plot({.x_min = 2.0, .x_max = 1.0}).render()), "reversed limits");
                  t.expect(domain(pie_chart(values({1, -1}))), "negative slice");
                  t.expect(domain(pie_chart(values({0, 0}))), "empty pie");
                  t.expect(Plot().render().has_value(), "an empty plot is its axes");
              })
        .test("golden_pictures_light_and_dark",
              [](TestContext& t) {
                  for (const bool dark : {false, true}) {
                      std::vector<Scene> all;
                      for (const auto& [name, scene] : gallery(dark)) {
                          t.expect(scene.has_value(), name + " renders");
                          if (!scene) {
                              continue;
                          }
                          const auto svg = graphics::to_svg(*scene);
                          t.expect(svg && !checks::xml_problem(*svg), name + " is well formed");
                          all.push_back(*scene);
                          if (!dark && svg && (name == "function" || name == "lines" || name == "contour")) {
                              const auto problem = checks::golden_problem(g_golden.string(), "plot_" + name + ".svg", *svg);
                              t.expect(!problem, problem.value_or(""));
                          }
                      }
                      const std::span<const Scene> every{all};
                      for (std::size_t page = 0; page * 6 < all.size(); ++page) {
                          const auto sheet = plot_grid(every.subspan(page * 6, std::min<std::size_t>(6, all.size() - page * 6)), 2);
                          const auto png = sheet ? graphics::to_png(*sheet) : make_error<std::string>(MathError::domain_error);
                          t.expect(png && !checks::png_problem(*png), "sheet is a sound PNG");
                          if (png) {
                              const std::string name = std::format("plot_{}_{}.png", dark ? "dark" : "light", page);
                              const auto problem = checks::golden_problem(g_golden.string(), name, *png);
                              t.expect(!problem, problem.value_or(""));
                          }
                      }
                  }
              })
        .test("curves_that_pass_quickly_are_whole",
              [](TestContext& t) {
                  // r = sin(4 a) goes through the centre eight times, fast and nearly straight there, and has no gap.
                  t.with(polar_plot([](double a) { return std::sin(4 * a); }, 0, 6.283185307179586), "a rose", [&](const Scene& s) {
                      const auto data = s.elements.empty() ? std::nullopt : get_ref<graphics::Group>(s.elements.back().shape);
                      t.expect(data && data->get().elements.size() == 1, "one piece");
                  });
                  // A step function stays in two pieces.
                  t.with(Plot().parametric([](double a) { return a; }, [](double a) { return a < 0.3 ? 0.0 : 1.0; }, 0, 1).render(), "a jump", [&](const Scene& s) {
                      std::size_t pieces = 0;
                      for (const auto& e : s.elements) {
                          if (const auto group = get_ref<graphics::Group>(e.shape)) {
                              pieces = group->get().elements.size();
                          }
                      }
                      t.expect(pieces == 2, "two pieces");
                  });
              })
        .test("dates_as_text",
              [](TestContext& t) {
                  // Unix time 951782400 is 2000-02-29 00:00:00 UTC, which is 11016 days.
                  t.expect(day_number("1970-01-01") == 0.0 && day_number("2000-02-29") == 11016.0 && day_number("1969-12-31 18:00") == -0.25, "days");
                  t.expect(day_number("1970-01-02 00:00:54") == 1.0 + 54.0 / 86400.0, "seconds");
                  t.expect(day_number("2001-02-29") == std::unexpected(MathError::domain_error), "no such day");
                  t.expect(day_number("1970-1-1") == std::unexpected(MathError::syntax_error), "other text");
                  t.expect(day_numbers(std::vector<std::string>{"1970-01-01", "1970-01-03"}) == std::vector{0.0, 2.0}, "a list");
              })
        .run();
}
