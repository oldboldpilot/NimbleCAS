// Fuzz tests for nimblecas.animation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// What the files show at any time is the frame of that time, drawn alone.

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.animation;
import nimblecas.render_checks;
import nimblecas.scene_fuzz;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::animation;

namespace {

auto part(fuzz::Source& s) -> graphics::Element {
    const auto color = graphics::Color{static_cast<std::uint8_t>(s.below(256)), static_cast<std::uint8_t>(s.below(256)), 0, static_cast<std::uint8_t>(s.chance(0.7) ? 255 : s.below(256))};
    const graphics::Point at{s.unit() * 40.0, s.unit() * 30.0};
    if (s.chance(0.5)) {
        return {graphics::Circle{.centre = at, .radius = 1.0 + s.unit() * 8.0, .style = graphics::Style::filled(color)}};
    }
    return {graphics::Text{.at = at, .text = s.chance(0.5) ? "a<b" : "x", .size = 8.0, .color = color}};
}
// Frames that often begin and end alike, now and then with parts that no page takes.
auto any_animation(fuzz::Source& s) -> Animation {
    const std::size_t count = s.below(6) + (s.chance(0.95) ? 1 : 0);
    const bool background = s.chance(0.7);
    std::vector<graphics::Element> before(s.below(3));
    std::ranges::generate(before, [&] { return part(s); });
    std::vector<graphics::Element> after(s.below(3));
    std::ranges::generate(after, [&] { return part(s); });
    Animation out;
    for (std::size_t i = 0; i < count; ++i) {
        Scene scene;
        scene.width = 40.0;
        scene.height = s.chance(0.99) ? 30.0 : 31.0;
        scene.title = s.chance(0.5) ? "one" : "";
        if (background) {
            scene.background = graphics::kWhite;
        }
        scene.elements = before;
        for (std::uint64_t k = s.below(3); k > 0; --k) {
            scene.elements.push_back(part(s));
        }
        scene.elements.insert(scene.elements.end(), after.begin(), after.end());
        out.frames.push_back(std::move(scene));
    }
    out.timing = {s.chance(0.95) ? 0.1 + s.unit() * 5.0 : scene_fuzz::any_number(s, 1e4), s.chance(0.5), s.chance(0.5)};
    return out;
}

auto apng_law(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Animation a = any_animation(s);
    const auto file = to_apng(a);
    if (!file) {
        return of_frames(a.frames, a.timing) ? fuzz::Verdict{"refused"} : fuzz::pass();
    }
    const auto played = checks::apng_frames(*file);
    const auto order = play_order(a);
    if (!played || played->frames.size() != order.size() || (played->rounds == 0) != a.timing.loop) {
        return "not a sound file, or another number of frames";
    }
    double end = 0.0;
    for (const auto& [shown, k] : std::views::zip(played->frames, order)) {
        std::string pixels;
        for (const graphics::Color& c : graphics::rasterize(a.frames.at(k)).value_or(graphics::Bitmap{}).pixels) {
            pixels += {static_cast<char>(c.r), static_cast<char>(c.g), static_cast<char>(c.b), static_cast<char>(c.a)};
        }
        if (shown.pixels != pixels) {
            return std::format("frame {} is another picture", k);
        }
        end += shown.seconds;
    }
    const double round = a.timing.seconds * static_cast<double>(order.size()) / static_cast<double>(a.frames.size());
    return std::abs(end - round) < 0.001 && to_apng(a) == file ? fuzz::pass() : fuzz::Verdict{std::format("{} s, not {}", end, round)};
}

// Takes the SVG apart: the lines outside the groups and the group that is visible at a time make up the still picture of that time.
auto svg_law(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Animation a = any_animation(s);
    const auto text = to_svg(a);
    if (!text) {
        return of_frames(a.frames, a.timing) ? fuzz::Verdict{"refused"} : fuzz::pass();
    }
    if (const auto bad = checks::xml_problem(*text)) {
        return "not well formed: " + *bad;
    }
    const auto order = play_order(a);
    const std::size_t slot = s.below(order.size());
    const double moment = (static_cast<double>(slot) + 0.5) / static_cast<double>(order.size());
    const auto between = [](std::string_view line, std::string_view name) {
        const auto from = line.find(name) + name.size();
        return line.substr(from, line.find('"', from) - from);
    };
    std::string seen;
    bool shown = true;
    std::size_t visible = 0;
    for (const auto part_of : *text | std::views::split('\n')) {
        const std::string_view line{part_of};
        if (line.starts_with("<g visibility")) {
            // The last value whose time has come.
            const auto values = between(line, "values=\"") | std::views::split(';') | std::ranges::to<std::vector<std::string>>();
            const auto moments = between(line, "keyTimes=\"") | std::views::split(';') | std::ranges::to<std::vector<std::string>>();
            std::size_t now = 0;
            for (std::size_t i = 0; i < moments.size(); ++i) {
                double time = 0.0;
                static_cast<void>(parse_number(moments.at(i), time));
                now = time <= moment ? i : now;
            }
            shown = values.size() == moments.size() && values.at(now) == "visible";
            visible += shown ? 1 : 0;
        } else if (line == "</g>") {
            shown = true;
        } else if (shown && !line.empty() && !line.starts_with("<title>")) {
            seen += std::string{line} + "\n";
        }
    }
    std::string expected;
    const auto still = graphics::to_svg(a.frames.at(order.at(slot))).value_or("");
    for (const auto part_of : still | std::views::split('\n')) {
        const std::string_view line{part_of};
        expected += line.empty() || line.starts_with("<title>") ? "" : std::string{line} + "\n";
    }
    return visible <= 1 && seen == expected ? fuzz::pass() : fuzz::Verdict{std::format("at slot {}: {}\nnot {}", slot, seen, expected)};
}

auto times_law(std::uint64_t seed, double seconds) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Animation a = any_animation(s);
    const std::size_t k = frame_at(a, seconds);
    if (!of_frames(a.frames, a.timing)) {
        return k == 0 || k < a.frames.size() ? fuzz::pass() : fuzz::Verdict{"a frame that is not there"};
    }
    const auto order = play_order(a);
    const double each = a.timing.seconds / static_cast<double>(a.frames.size());
    double slot = std::floor(std::max(seconds, 0.0) / each);
    slot = a.timing.loop ? slot - static_cast<double>(order.size()) * std::floor(slot / static_cast<double>(order.size())) : std::min(slot, static_cast<double>(order.size() - 1));
    return k == order.at(static_cast<std::size_t>(slot)) ? fuzz::pass() : fuzz::Verdict{"another frame"};
}

auto animate_law(double from, double to, std::int64_t frames, bool periodic) -> fuzz::Verdict {
    std::vector<double> asked;
    const auto made = animate([&](double t) -> Result<Scene> {
        asked.push_back(t);
        return Scene{};
    }, from, to, static_cast<std::size_t>(frames), periodic);
    const auto values = frame_values(from, to, static_cast<std::size_t>(frames), periodic);
    if (!made || !values) {
        return frames == 0 && !made && !values ? fuzz::pass() : fuzz::Verdict{"refused"};
    }
    const double last = periodic ? to - (to - from) / static_cast<double>(frames) : frames == 1 ? from : to;
    return asked == *values && made->frames.size() == asked.size() && asked.front() == from && std::abs(asked.back() - last) <= 1e-12 * (std::abs(from) + std::abs(to) + 1.0)
               ? fuzz::pass()
               : fuzz::Verdict{"other values"};
}

auto sheet_law(std::uint64_t seed, std::int64_t most) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Animation a = any_animation(s);
    const auto page = sheet(a, static_cast<std::size_t>(most));
    if (!of_frames(a.frames, a.timing) || most == 0) {
        return page ? fuzz::Verdict{"accepted"} : fuzz::pass();
    }
    return page && page->elements.size() == std::min(static_cast<std::size_t>(most), a.frames.size()) && graphics::to_png(*page) ? fuzz::pass() : fuzz::Verdict{"no page"};
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto reals = fuzz::reals(-50, 50);
    return fuzz::Suite("fuzz: nimblecas.animation", 300)
        .law("to_apng", apng_law, seeds)
        .law("to_svg", svg_law, seeds)
        .law("frame_at", times_law, seeds, fuzz::reals(-1, 40))
        .law("animate", animate_law, reals, reals, fuzz::integers(0, 30), fuzz::Arbitrary<bool>::make())
        .law("frame_values", animate_law, reals, reals, fuzz::integers(0, 30), fuzz::Arbitrary<bool>::make())
        .law("sheet", sheet_law, seeds, fuzz::integers(0, 12))
        .function("of_frames", [](std::uint64_t seed) { fuzz::Source s(seed); const Animation a = any_animation(s); return of_frames(a.frames, a.timing).transform([](const Animation& x) { return x.frames.size(); }); }, seeds)
        .function("play_order", [](std::uint64_t seed) { fuzz::Source s(seed); return play_order(any_animation(s)).size(); }, seeds)
        .run();
}
