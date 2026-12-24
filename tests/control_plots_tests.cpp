// Tests for nimblecas.control_plots.
// @author Olumuyiwa Oluwasanmi
//
// Sources of the expected values: hand derivations given at each place. The golden picture was rendered to PNG and
// looked at before it was committed.

import std;
import nimblecas.control_plots;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.linear_systems;
import nimblecas.plot;
import nimblecas.render_checks;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::control_plots;
using nimblecas::graphics::Point;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const std::filesystem::path g_golden =
    std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";

auto page(std::string title, bool dark = false) -> Options {
    Options o;
    o.width = 400;
    o.height = 320;
    o.title = std::move(title);
    o.dark = dark;
    return o;
}

// Coefficients with the constant term first.
auto system(std::vector<double> num, std::vector<double> den, double dt = 0.0) -> TransferFunction {
    return lti::make_transfer(std::move(num), std::move(den), dt).value_or(TransferFunction{});
}

using Sheet = std::vector<std::pair<std::string, Result<Scene>>>;

auto gallery() -> Sheet {
    const TransferFunction third = system({4}, {0, 2, 3, 1});                     // 4 / (s (s + 1) (s + 2))
    const TransferFunction light = system({100}, {100, 2, 1});                    // a resonance at 10
    const TransferFunction locus = system({3, 1}, {0, 10, 7, 6, 1});
    const TransferFunction discrete = system({0.1, 0.2}, {0.5, -1.2, 1}, 0.1);
    Sheet out;
    out.emplace_back("bode", bode_plot(third, {}, page("Bode, with its margins")));
    out.emplace_back("asymptotes", bode_plot(light, {.margins = false, .asymptotes = true}, page("a resonance and the asymptotes")));
    out.emplace_back("discrete bode", bode_plot(discrete, {}, page("discrete time", true)));
    out.emplace_back("nyquist", nyquist_plot(system({6}, {6, 11, 6, 1}), page("Nyquist")));
    out.emplace_back("nyquist of an integrator", nyquist_plot(third, page("with a pole at 0")));
    out.emplace_back("nichols", nichols_plot(third, {}, page("Nichols")));
    out.emplace_back("root locus", root_locus_plot(locus, {}, page("root locus")));
    out.emplace_back("discrete root locus", root_locus_plot(discrete, {}, page("in discrete time")));
    out.emplace_back("poles and zeros", pole_zero_plot(system({5, 2, 1}, {13, 17, 5, 1}), {}, page("poles and zeros")));
    const auto matrix = [](std::vector<std::vector<double>> rows) { return lti::from_rows(rows).value_or(lti::RealMatrix{}); };
    const auto two = lti::make_state_space(matrix({{-1, 0}, {0, -10}}), matrix({{1, 0}, {0, 10}}), matrix({{1, 1}, {0, 1}}), matrix({{0, 0}, {0, 0}}));
    out.emplace_back("singular values", two.and_then([](const StateSpace& s) { return singular_value_plot(s, {}, page("singular values")); }));
    return out;
}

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
auto has_text(const Scene& s, std::string_view text) -> bool {
    return std::ranges::any_of(all_of_kind<graphics::Text>(s.elements), [&](const graphics::Text& t) { return t.text.contains(text); });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.control_plots")
        .test("golden_picture",
              [](TestContext& t) {
                  std::vector<Scene> all;
                  for (const auto& [name, scene] : gallery()) {
                      t.with(scene, name + " renders", [&](const Scene& s) {
                          t.expect_that(graphics::to_svg(s), [](const std::string& svg) { return !checks::xml_problem(svg); }, name + " is well formed");
                          all.push_back(s);
                      });
                  }
                  t.with(plot::plot_grid(all, 3).and_then([](const Scene& s) { return graphics::to_png(s); }), "a sheet", [&](const std::string& png) {
                      const auto problem = checks::golden_problem(g_golden.string(), "control_plots.png", png);
                      t.expect(!problem, problem.value_or(""));
                  });
              })
        .test("margins_are_named",
              [](TestContext& t) {
                  // 1 / (s (s + 1) (s + 2)): the phase is -180 degrees at sqrt(2), where the size is 1/6, so the gain margin is
                  // 6, which is 15.6 dB.
                  t.expect_that(bode_plot(system({1}, {0, 2, 3, 1})), [](const Scene& s) { return has_text(s, "gain margin 15.6 dB"); }, "a gain margin of 6");
                  // 1 / (s + 1) has the size 1 at 0 only: no crossover.
                  t.expect_that(bode_plot(system({1}, {1, 1})), [](const Scene& s) { return !has_text(s, "margin"); }, "none for a lag");
              })
        .test("a_pole_on_the_axis_is_passed",
              [](TestContext& t) {
                  // 1 / (s^2 + 1) has no value at 1, where the range begins.
                  const TransferFunction g = system({1}, {1, 0, 1});
                  const auto matrix = [](std::vector<std::vector<double>> rows) { return lti::from_rows(rows).value_or(lti::RealMatrix{}); };
                  const StateSpace same{matrix({{0, 1}, {-1, 0}}), matrix({{0}, {1}}), matrix({{1, 0}}), matrix({{0}})};
                  const FrequencyOptions from_one{.omega_min = 1.0, .omega_max = 100.0};
                  t.expect(bode_plot(g, from_one).has_value(), "Bode");
                  t.expect(nichols_plot(g, from_one).has_value(), "Nichols");
                  t.expect(singular_value_plot(same, from_one).has_value(), "singular values");
              })
        .test("a_long_dead_time_is_drawn",
              [](TestContext& t) {
                  // At 1e20 the phase is about -1.7e21 degrees, where another turn is lost in the rounding.
                  const auto late = lti::make_transfer({1}, {1, 1}, 0.0, 0.3).value_or(TransferFunction{});
                  t.expect_that(nichols_plot(late, {.omega_min = 1.0, .omega_max = 1e20}), [](const Scene& s) { return has_text(s, "-3600"); }, "ten turns");
              })
        .test("encirclements_are_told",
              [](TestContext& t) {
                  // 2 / (s - 1) with a pole at 1 goes once round -1 counterclockwise, and the closed loop s + 1 is stable.
                  t.expect_that(nyquist_plot(system({2}, {-1, 1})), [](const Scene& s) { return has_text(s, "around -1: -1") && has_text(s, "unstable: 1, closed 0"); }, "once, the other way");
              })
        .test("roots_have_their_marks",
              [](TestContext& t) {
                  // (s + 1) / ((s + 2) (s + 3)): two crosses, one circle, on one line.
                  t.with(pole_zero_plot(system({1, 1}, {6, 5, 1}), {.damping = false}), "a plot", [&](const Scene& s) {
                      const auto crosses = all_of_kind<graphics::Path>(s.elements);
                      const auto circles = all_of_kind<graphics::Circle>(s.elements);
                      t.expect(crosses.size() == 2 && circles.size() == 1, "two poles and a zero");
                      if (crosses.size() == 2 && circles.size() == 1) {
                          const auto centre = [](const graphics::Path& p) { return 0.5 * p.steps.front().to.x + 0.5 * p.steps.at(1).to.x; };
                          const double a = std::min(centre(crosses.front()), centre(crosses.back()));
                          const double b = std::max(centre(crosses.front()), centre(crosses.back()));
                          t.expect(std::abs(circles.front().centre.x - b - (b - a)) < 1e-6, "-3, -2 and -1 at equal distances");
                      }
                  });
              })
        .test("what_cannot_be_drawn_is_refused",
              [](TestContext& t) {
                  const TransferFunction g = system({1}, {1, 1});
                  t.expect_error(bode_plot(g, {.omega_min = 2, .omega_max = 1}), MathError::domain_error, "an empty range");
                  t.expect_error(bode_plot(g, {.omega_min = 0}), MathError::domain_error, "from 0 on a logarithmic axis");
                  t.expect_error(bode_plot(system({1}, {0.5, 1}, 0.1), {.asymptotes = true}), MathError::not_implemented, "asymptotes in discrete time");
                  t.expect_error(bode_plot(system({1}, {0.5, 1}, 0.1), {.omega_min = 40}), MathError::domain_error, "beyond pi / dt");
                  t.expect_error(root_locus_plot(g, {.gain_max = -1}), MathError::domain_error, "a negative gain");
              })
        .run();
}
