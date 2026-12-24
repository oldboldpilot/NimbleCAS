// Tests for nimblecas.animation. The order and the times of the frames follow from their number; the animated PNG is read by an independent
// reader (tests/support/render_checks), and the files for a wave are compared byte for byte.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.animation;
import nimblecas.render_checks;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::animation;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const std::filesystem::path g_golden = std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";

// A page with a frame around it, and a disc that moves.
auto disc(double x) -> Result<Scene> {
    Scene s;
    s.width = 60;
    s.height = 20;
    s.background = graphics::kWhite;
    s.title = "a disc";
    s.add(graphics::Line{.from = {0, 18}, .to = {60, 18}, .style = graphics::Style::stroked(graphics::kBlack)});
    s.add(graphics::Circle{.centre = {x, 10}, .radius = 4, .style = graphics::Style::filled({200, 0, 0, 255})});
    s.add(graphics::Line{.from = {0, 2}, .to = {60, 2}, .style = graphics::Style::stroked(graphics::kBlack)});
    return s;
}
auto times(std::string_view text, std::string_view part) -> std::size_t {
    std::size_t count = 0;
    for (auto at = text.find(part); at != std::string_view::npos; at = text.find(part, at + part.size())) {
        ++count;
    }
    return count;
}

auto values_and_order(TestContext& t) -> void {
    t.expect(frame_values(0, 1, 5) == std::vector{0.0, 0.25, 0.5, 0.75, 1.0}, "both ends");
    t.expect(frame_values(0, 1, 4, true) == std::vector{0.0, 0.25, 0.5, 0.75}, "a periodic motion without its end");
    t.expect(frame_values(3, 9, 1) == std::vector{3.0}, "one frame is at the start");
    t.with(animate(disc, 10, 50, 4, false, {.seconds = 2.0, .back_and_forth = true}), "four frames", [&](Animation a) {
        t.expect(play_order(a) == std::vector<std::size_t>{0, 1, 2, 3, 2, 1}, "there and back");
        t.expect(frame_at(a, 0.2) == 0 && frame_at(a, 0.6) == 1 && frame_at(a, 2.2) == 2 && frame_at(a, 2.7) == 1 && frame_at(a, 3.2) == 0, "half a second each");
        a.timing.loop = false;
        a.timing.back_and_forth = false;
        t.expect(frame_at(a, 1e9) == 3 && frame_at(a, -1.0) == 0 && frame_at(a, std::numeric_limits<double>::quiet_NaN()) == 0, "the last one stays");
    });
}

auto svg(TestContext& t) -> void {
    t.with(animate(disc, 10, 50, 4).and_then([](const Animation& a) { return to_svg(a); }), "SVG", [&](const std::string& text) {
        t.expect(!checks::xml_problem(text), "well formed");
        t.expect(times(text, "<g ") == 4 && times(text, "<animate ") == 4, "a group for each frame");
        t.expect(times(text, "<path") == 6 && times(text, "<title>") == 1, "the lines above and below are written once");
        t.expect(text.contains(R"(<g visibility="visible"><animate attributeName="visibility" calcMode="discrete" dur="2.000s" repeatCount="indefinite" values="visible;hidden" keyTimes="0;0.250000"/>)"),
                 "the first frame");
        t.expect(text.contains(R"(values="hidden;visible;hidden" keyTimes="0;0.500000;0.750000")"), "the third");
    });
    t.with(animate(disc, 10, 50, 3, false, {.seconds = 1.5, .loop = false, .back_and_forth = true}).and_then([](const Animation& a) { return to_svg(a); }), "once", [&](const std::string& text) {
        t.expect(text.contains(R"(dur="2.000s" fill="freeze" values="hidden;visible;hidden;visible" keyTimes="0;0.250000;0.500000;0.750000")"), "the second frame is seen twice and stays");
    });
    t.with(of_frames(std::vector{disc(10).value_or(Scene{})}).and_then([](const Animation& a) { return to_svg(a); }), "one frame", [&](const std::string& text) {
        t.expect(disc(10).and_then([](const Scene& s) { return graphics::to_svg(s); }) == text, "is a still picture");
    });
}

auto apng(TestContext& t) -> void {
    const auto made = animate(disc, 10, 50, 4, false, {.seconds = 1.0, .loop = false});
    t.with(made.and_then([](const Animation& a) { return to_apng(a, 2.0); }), "APNG", [&](const std::string& file) {
        const auto played = checks::apng_frames(file);
        t.expect(played && played->frames.size() == 4 && played->rounds == 1, "four frames, once");
        double x = 10.0;
        for (const auto& frame : played.value_or(checks::Played{}).frames) {
            t.with(disc(x).and_then([](const Scene& s) { return graphics::rasterize(s, 2.0); }), "a page", [&](const graphics::Bitmap& page) {
                std::string pixels;
                for (const graphics::Color& c : page.pixels) {
                    pixels += {static_cast<char>(c.r), static_cast<char>(c.g), static_cast<char>(c.b), static_cast<char>(c.a)};
                }
                t.expect(frame.pixels == pixels && std::abs(frame.seconds - 0.25) < 1e-12, "the frame as it is drawn alone");
            });
            x += 40.0 / 3.0;
        }
        const auto all = made.and_then([](const Animation& a) { return a.frames.empty() ? make_error<std::string>(MathError::domain_error) : graphics::to_png(a.frames.front(), 2.0); });
        t.expect_that(all, [&](const std::string& one) { return file.size() < 4 * one.size(); }, "only what changes is stored");
    });
}

auto refused(TestContext& t) -> void {
    t.expect_error(of_frames({}), MathError::domain_error, "no frames");
    Scene wide = disc(10).value_or(Scene{});
    wide.width = 61;
    t.expect_error(of_frames(std::vector{disc(10).value_or(Scene{}), wide}), MathError::domain_error, "two sizes");
    t.expect_error(animate(disc, 0, 1, 0), MathError::domain_error, "no frame");
    t.expect_error(animate(disc, 0, 1, 1001), MathError::not_implemented, "too many");
    t.expect_error(animate(disc, 0, 1, 10, false, {.seconds = 0.001}), MathError::domain_error, "too fast");
    t.expect_error(animate(disc, 0, std::numeric_limits<double>::infinity()), MathError::domain_error, "no end");
    t.expect_error(animate([](double) { return make_error<Scene>(MathError::overflow); }, 0, 1), MathError::overflow, "the error of the figure");
    t.expect_error(sheet(Animation{}), MathError::domain_error, "no sheet of nothing");
    t.expect_error(to_apng(animate(disc, 0, 1).value_or(Animation{}), 9.0), MathError::domain_error, "a scale of 9");
}

// A travelling wave, sin(x - t), over one period.
auto golden(TestContext& t) -> void {
    const auto wave = [](double phase) {
        plot::Options o;
        o.width = 320;
        o.height = 200;
        o.title = "a travelling wave";
        o.y_min = -1.2;
        o.y_max = 1.2;
        return plot::Plot(o).function([phase](double x) { return std::sin(x - phase); }, 0.0, 10.0).render();
    };
    t.with(animate(wave, 0.0, 2.0 * std::numbers::pi, 12, true), "a wave", [&](const Animation& a) {
        const auto compare = [&](std::string_view name, const Result<std::string>& made) {
            t.with(made, std::string{name}, [&](const std::string& bytes) {
                const auto problem = checks::golden_problem(g_golden.string(), std::string{name}, bytes);
                t.expect(!problem, problem.value_or(""));
            });
        };
        compare("animation_wave.svg", to_svg(a));
        compare("animation_wave.png", to_apng(a));
        compare("animation_sheet.png", sheet(a).and_then([](const Scene& s) { return graphics::to_png(s); }));
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.animation")
        .test("values_and_order", values_and_order)
        .test("svg", svg)
        .test("apng", apng)
        .test("refused", refused)
        .test("golden", golden)
        .run();
}
