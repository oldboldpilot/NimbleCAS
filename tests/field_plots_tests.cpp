// Tests for nimblecas.field_plots.
// @author Olumuyiwa Oluwasanmi
//
// Sources of the expected values: hand derivations given at each place. The golden pictures were rendered to PNG
// and looked at before they were committed.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.field_plots;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.render_checks;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::field_plots;
using nimblecas::graphics::Color;
using nimblecas::graphics::Point;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using Complex = std::complex<double>;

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

using Sheet = std::vector<std::pair<std::string, Result<Scene>>>;
constexpr Area g_square{-3, 3, -2.2, 2.2};

const PlaneField g_vortices{[](double x, double y) { return -y / (0.2 + (x - 1) * (x - 1) + y * y) + y / (0.2 + (x + 1) * (x + 1) + y * y); },
                            [](double x, double y) { return (x - 1) / (0.2 + (x - 1) * (x - 1) + y * y) - (x + 1) / (0.2 + (x + 1) * (x + 1) + y * y); }};

auto field_sheet() -> Sheet {
    Sheet out;
    out.emplace_back("coloured arrows", field_plot(g_vortices, g_square, {.coloured = true}, page("arrows by their length")));
    out.emplace_back("coloured streams", field_plot(g_vortices, g_square, {.streams = true, .coloured = true}, page("stream lines by the speed")));
    out.emplace_back("arrows on a density", field_plot(g_vortices, g_square, {.density = true}, page("arrows on the speed")));
    out.emplace_back("streams on a density", field_plot(g_vortices, g_square, {.streams = true, .density = true, .scalar = [](double x, double y) { return x * y; }}, page("stream lines on another function")));
    out.emplace_back("convolution", convolution_plot(g_vortices, g_square, {.columns = 200}, page("streaks, by the speed")));
    auto dark = page("grey streaks", true);
    out.emplace_back("grey convolution", convolution_plot({[](double x, double) { return x; }, [](double, double y) { return -y; }}, {}, {.columns = 200, .coloured = false}, dark));
    out.emplace_back("displacement", displacement_plot({[](double, double y) { return 0.3 * y * y; }, [](double x, double y) { return 0.2 * std::sin(2 * x) + 0.05 * y; }}, {0, 3, -1, 1}, 1.0, 25, page("a moved net")));
    PlaneMesh mesh;
    for (int j = 0; j <= 12; ++j) {
        for (int i = 0; i <= 24; ++i) {
            const double r = 1.0 + j / 12.0;
            const double a = std::numbers::pi * i / 24.0;
            mesh.points.push_back({r * std::cos(a), r * std::sin(a)});
            mesh.values.push_back(std::cos(3 * a) / r);
            mesh.displacements.push_back({0.0, -0.15 * std::sin(a)});
            if (i > 0 && j > 0) {
                const std::size_t k = mesh.points.size() - 1;
                mesh.triangles.push_back({k - 26, k - 25, k});
                mesh.triangles.push_back({k - 26, k, k - 1});
            }
        }
    }
    auto shape = page("values on triangles");
    shape.true_shape = true;
    out.emplace_back("mesh", plane_mesh_plot(mesh, 1.0, shape));
    const auto lists = zip_results(plot::sample_grid([](double x, double y) { return y - 0.2 * x; }, -1, 1, -1, 1, 7, 7), plot::sample_grid([](double x, double y) { return -x - 0.2 * y; }, -1, 1, -1, 1, 7, 7))
                           .and_then(unpacked([](const plot::Grid& u, const plot::Grid& v) { return sampled_plane_field(u, v); }));
    out.emplace_back("lists", lists.and_then([](const PlaneField& f) { return field_plot(f, {}, {.streams = true}, page("a field from two tables")); }));
    return out;
}

// Not z * z: the libraries round a product of complex numbers differently, and on the diagonals, where the real part is
// 0, the lines of the net then join in another order. Each square is rounded on its own, so that they cancel.
auto square(Complex z) -> Complex {
    const double a = z.real() * z.real();
    const double b = z.imag() * z.imag();
    const double c = z.real() * z.imag();
    return {a - b, c + c};
}

auto complex_sheet() -> Sheet {
    const ComplexFunction f = [](Complex z) { return (z * z - 1.0) / (z * z + 1.0); };
    // Not symmetric: on a grid point where f is 0 or 1 by symmetry the last bit would choose the side of a line.
    constexpr Area around{-2, 2.1, -1.9, 2.05};
    Sheet out;
    auto shape = page("roots of unity, and a spiral");
    shape.true_shape = true;
    ComplexSeries roots{"z^7 = 1", {}, false};
    ComplexSeries spiral{"powers", {}, true};
    for (int k = 0; k < 7; ++k) {
        roots.values.push_back(std::polar(1.0, 2 * std::numbers::pi * k / 7));
    }
    for (int k = 0; k < 24; ++k) {
        spiral.values.push_back(std::pow(Complex{0.75, 0.5}, k));
    }
    out.emplace_back("list", complex_list_plot(std::vector{roots, spiral}, true, shape));
    std::vector<std::vector<Complex>> table;
    for (int j = 0; j < 8; ++j) {
        table.emplace_back();
        for (int i = 0; i < 12; ++i) {
            table.back().push_back(Complex{i - 5.5, 3.5 - j});
        }
    }
    out.emplace_back("array", complex_array_plot(table, page("a table of complex numbers")));
    out.emplace_back("modulus", complex_contour_plot(f, around, ComplexPart::log_modulus, {}, true, page("bands of log |f|")));
    out.emplace_back("argument", complex_contour_plot(f, around, ComplexPart::argument, {-2.5, -2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2, 2.5, 3}, false, page("lines of arg f")));
    out.emplace_back("net", conformal_net_plot(square, around, 16, page("lines of Re z^2 and Im z^2")));
    auto map = page("a net under exp");
    map.true_shape = true;
    out.emplace_back("map", conformal_map_plot([](Complex z) { return std::exp(z); }, {-1, 1, -2.5, 2.5}, 13, map));
    out.emplace_back("region", complex_region_plot([](Complex z) { return std::abs(z * z - 1.0) < 1.2; }, around, page("|z^2 - 1| < 1.2")));
    out.emplace_back("vectors", plane_field_of(f).and_then([&](const PlaneField& v) { return field_plot(v, around, {.streams = true, .coloured = true}, page("f as a field")); }));
    out.emplace_back("parts", re_im_plot([](double x) { return std::exp(Complex{-0.1 * x, 2 * x}); }, 0, 12, page("real and imaginary part")));
    out.emplace_back("modulus and argument", abs_arg_plot([](double x) { return std::exp(Complex{-0.1 * x, 2 * x}) + 0.3; }, 0, 12, page("modulus, coloured by the argument")));
    auto set = page("Mandelbrot's set");
    set.true_shape = true;
    out.emplace_back("mandelbrot", mandelbrot_plot({-2.2, 0.8, -1.25, 1.25}, {.iterations = 150}, set));
    set.title = "a set of Julia";
    set.colormap = "magma";
    out.emplace_back("julia", julia_plot({-0.8, 0.156}, {-1.7, 1.7, -1.25, 1.25}, {.iterations = 150}, set));
    return out;
}

auto near(double a, double b, double tolerance = 1e-12) -> bool { return std::abs(a - b) <= tolerance; }

// The first picture in a scene, which stands in the group of the data.
auto picture_of(const Scene& scene) -> std::optional<graphics::Image> {
    for (const auto& e : scene.elements) {
        if (const auto group = get_ref<graphics::Group>(e.shape)) {
            for (const auto& inner : group->get().elements) {
                if (const auto image = get_ref<graphics::Image>(inner.shape)) {
                    return image->get();
                }
            }
        }
    }
    return std::nullopt;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.field_plots")
        .test("golden_pictures",
              [](TestContext& t) {
                  int number = 0;
                  for (const Sheet& sheet : {field_sheet(), complex_sheet()}) {
                      std::vector<Scene> all;
                      for (const auto& [name, scene] : sheet) {
                          t.with(scene, name + " renders", [&](const Scene& s) {
                              t.expect_that(graphics::to_svg(s), [](const std::string& svg) { return !checks::xml_problem(svg); }, name + " is well formed");
                              all.push_back(s);
                          });
                      }
                      t.with(plot::plot_grid(all, 3).and_then([](const Scene& s) { return graphics::to_png(s); }), "a sheet", [&](const std::string& png) {
                          t.expect(!checks::png_problem(png), "is a sound PNG");
                          const auto problem = checks::golden_problem(g_golden.string(), std::format("field_plots_{}.png", number), png);
                          t.expect(!problem, problem.value_or(""));
                      });
                      ++number;
                  }
              })
        .test("tables_between_their_points",
              [](TestContext& t) {
                  // Values 0, 1, 2, 4 at the corners of the unit square: 1.75 in the middle, 0.5 on the lower side.
                  const plot::Grid grid{0, 1, 0, 1, 2, 2, {0, 1, 2, 4}};
                  t.with(sampled_field2(grid), "a field", [&](const Field& f) {
                      t.expect(near(f(0.5, 0.5), 1.75) && near(f(0.5, 0), 0.5) && near(f(1, 1), 4), "between the points");
                      t.expect(std::isnan(f(1.01, 0.5)) && std::isnan(f(0.5, -0.01)), "nothing beside them");
                  });
                  t.with(plane_field_of([](Complex z) { return z * z; }), "a field", [&](const PlaneField& f) {
                      t.expect(near(f.u(2, 1), 3) && near(f.v(2, 1), 4), "(2 + i)^2 = 3 + 4 i");
                  });
              })
        .test("cells_have_the_colours_of_their_numbers",
              [](TestContext& t) {
                  const std::vector<std::vector<Complex>> rows{{{1, 0}, {0, 1}}, {{-1, 0}, {0, 0}}};
                  t.with(complex_array_plot(rows).transform(picture_of), "a plot", [&](const std::optional<graphics::Image>& image) {
                      const std::vector<Color> expected{plot::domain_color({1, 0}), plot::domain_color({0, 1}), plot::domain_color({-1, 0}), plot::domain_color({0, 0})};
                      t.expect(image && image->pixels == expected, "the first row at the top");
                      t.expect(expected.back() == graphics::kBlack, "0 is black");
                  });
              })
        .test("iterated_maps",
              [](TestContext& t) {
                  // Columns centred at -1.9, -1.7, ..., 1.1 in the row nearest to 0. Within the set are the disc about -1 of radius
                  // 1/4 and the cardioid, which has -0.7 .. 0.1; c = 1.1 leaves.
                  const Area area{-2, 1.2, -0.1, 0.1};
                  t.with(mandelbrot_plot(area, {.iterations = 100, .columns = 16}).transform(picture_of), "a plot", [&](const std::optional<graphics::Image>& image) {
                      t.expect(image && image->columns == 16 && image->rows == 12, "16 x (480 - 40) / (640 - 50) = 11.9: about square cells");
                      if (image) {
                          const auto row = std::span{image->pixels}.subspan(image->rows / 2 * image->columns, image->columns);
                          const auto black = [&](std::size_t k) { return row[k] == graphics::kBlack; };
                          t.expect(black(4) && black(5) && black(7) && black(10) && !black(15), "-1.1, -0.9, -0.5 and 0.1 stay, 1.1 leaves");
                      }
                  });
              })
        .test("a_function_that_hardly_changes",
              [](TestContext& t) {
                  // The values differ in their last bits only, so that the distance of two levels is below the spacing of the doubles.
                  t.expect_that(conformal_net_plot([](Complex z) { return Complex{1.0 + 3e-16 * z.real(), 7.0}; }, {}, 20), [](const Scene& s) {
                      return graphics::to_svg(s).has_value();
                  }, "ends");
              })
        .test("what_cannot_be_drawn_is_refused",
              [](TestContext& t) {
                  constexpr auto domain = MathError::domain_error;
                  constexpr auto beyond = MathError::not_implemented;
                  const PlaneField right{[](double, double) { return 1.0; }, [](double, double) { return 0.0; }};
                  t.expect_error(field_plot({}, {}), domain, "no field");
                  t.expect_error(field_plot(right, {1, 1, 0, 1}), domain, "an empty area");
                  t.expect_error(convolution_plot(right, {}, {.length = 0.5}), domain, "streaks shorter than a cell");
                  t.expect_error(convolution_plot(right, {}, {.columns = 5000}), beyond, "too fine a picture");
                  t.expect_error(displacement_plot(right, {}, 1.0, 1), domain, "one place is no net");
                  t.expect_error(plane_mesh_plot({{{0, 0}, {1, 0}}, {{0, 1, 2}}}), domain, "a corner that is no point");
                  t.expect_error(complex_list_plot({}), domain, "no numbers");
                  t.expect_error(complex_array_plot(std::vector<std::vector<Complex>>{{1.0, 2.0}, {1.0}}), domain, "rows of two lengths");
                  t.expect_error(complex_contour_plot([](Complex) { return Complex{std::nan(""), 0}; }, {}), domain, "a function without values");
                  t.expect_error(conformal_map_plot([](Complex z) { return z; }, {}, 61), beyond, "too many lines");
                  t.expect_error(mandelbrot_plot({}, {.iterations = 0}), domain, "no step");
                  t.expect_error(mandelbrot_plot({}, {.iterations = 10'000, .columns = 1000}), beyond, "too much work");
                  t.expect_error(sampled_field2({0, 1, 0, 1, 2, 2, {1, 2, 3}}), domain, "a value is missing");
              })
        .run();
}
