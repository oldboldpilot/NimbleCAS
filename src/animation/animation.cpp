// Implementation of nimblecas.animation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.animation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graphics;

namespace nimblecas::animation {

namespace {

using graphics::Bitmap;
using graphics::Color;

auto demand(bool right, MathError error = MathError::domain_error) -> Result<void> { return right ? Result<void>{} : make_error<void>(error); }

// An Animation is open data, so everything that takes one looks at it first.
auto check(std::span<const Scene> frames, const Timing& timing) -> Result<void> {
    return demand(!frames.empty())
        .and_then([&] { return demand(frames.size() <= kMaxFrames, MathError::not_implemented); })
        .and_then([&] {
            const double each = timing.seconds / static_cast<double>(frames.size());
            return demand(each >= 0.001 && each <= 60.0 && std::ranges::all_of(frames, [&](const Scene& s) {
                return s.width == frames.front().width && s.height == frames.front().height;
            }));
        });
}

auto lines_of(std::string_view text) -> std::vector<std::string> {
    std::vector<std::string> out;
    for (const auto line : text | std::views::split('\n')) {
        if (!line.empty()) {
            out.emplace_back(std::string_view{line});
        }
    }
    return out;
}
auto joined(std::span<const std::string> lines) -> std::string {
    std::string out;
    for (const std::string& line : lines) {
        out += line + "\n";
    }
    return out;
}

// One frame as SVG: the first line opens the document, then come the title and what is drawn. The writer puts each element on a line.
struct Drawn {
    std::string open;
    std::string title;
    std::vector<std::string> body;
};
auto drawn(const Scene& scene) -> Result<Drawn> {
    return graphics::to_svg(scene).transform([](const std::string& svg) {
        std::vector<std::string> lines = lines_of(svg);
        Drawn out;
        lines.pop_back();  // </svg>
        out.open = lines.front();
        const bool titled = lines.size() > 1 && lines.at(1).starts_with("<title>");
        out.title = titled ? lines.at(1) : std::string{};
        out.body.assign(std::make_move_iterator(lines.begin() + (titled ? 2 : 1)), std::make_move_iterator(lines.end()));
        return out;
    });
}

// How many lines all frames begin with, and end with after that.
struct Shared {
    std::size_t first{0};
    std::size_t last{0};
};
auto shared_lines(std::span<const Drawn> frames) -> Shared {
    const std::vector<std::string>& model = frames.front().body;
    Shared out{model.size(), model.size()};
    std::size_t shortest = model.size();
    for (const Drawn& one : frames) {
        const auto same = [](const auto& a, const auto& b) { return static_cast<std::size_t>(std::ranges::mismatch(a, b).in1 - std::ranges::begin(a)); };
        out.first = std::min(out.first, same(model, one.body));
        out.last = std::min(out.last, same(model | std::views::reverse, one.body | std::views::reverse));
        shortest = std::min(shortest, one.body.size());
    }
    out.last = std::min(out.last, shortest - out.first);
    return out;
}

// When frame k is seen, as an element that switches the group around it.
auto switching(const Animation& animation, std::span<const std::size_t> order, std::size_t k) -> std::string {
    std::string values;
    std::string times;
    std::optional<bool> before;
    std::size_t slot = 0;
    for (const std::size_t shown : order) {
        if (before != (shown == k)) {
            before = shown == k;
            values += std::format("{}{}", values.empty() ? "" : ";", *before ? "visible" : "hidden");
            times += times.empty() ? std::string{"0"} : std::format(";{:.6f}", static_cast<double>(slot) / static_cast<double>(order.size()));
        }
        ++slot;
    }
    const double whole = animation.timing.seconds * static_cast<double>(order.size()) / static_cast<double>(animation.frames.size());
    return std::format(R"(<animate attributeName="visibility" calcMode="discrete" dur="{:.3f}s" {} values="{}" keyTimes="{}"/>)", whole,
                       animation.timing.loop ? R"(repeatCount="indefinite")" : R"(fill="freeze")", values, times);
}

// --- Animated PNG ------------------------------------------------------------------------------------------------------

auto number(std::uint64_t value, int bytes) -> std::string {
    std::string out;
    for (int shift = 8 * (bytes - 1); shift >= 0; shift -= 8) {
        out.push_back(static_cast<char>(static_cast<unsigned char>((value >> shift) & 0xFFU)));
    }
    return out;
}

struct Cut {
    std::size_t x{0};
    std::size_t y{0};
    Bitmap picture;
};
auto row_of(const Bitmap& b, std::size_t y) -> std::span<const Color> { return std::span{b.pixels}.subspan(y * b.width, b.width); }

// The smallest rectangle outside which both are equal; one pixel when they are equal everywhere, because a frame cannot be empty.
auto changed(const Bitmap& before, const Bitmap& now) -> Cut {
    std::size_t left = now.width;
    std::size_t right = 0;
    std::size_t top = now.height;
    std::size_t bottom = 0;
    for (std::size_t y = 0; y < now.height; ++y) {
        const auto a = row_of(before, y);
        const auto b = row_of(now, y);
        const auto first = static_cast<std::size_t>(std::ranges::mismatch(a, b).in2 - b.begin());
        if (first == now.width) {
            continue;
        }
        const auto after = static_cast<std::size_t>(std::ranges::mismatch(a | std::views::reverse, b | std::views::reverse).in2 - std::ranges::rbegin(b));
        left = std::min(left, first);
        right = std::max(right, now.width - after);
        top = std::min(top, y);
        bottom = y + 1;
    }
    if (bottom == 0) {
        return {0, 0, {1, 1, {now.pixels.front()}}};
    }
    Cut out{left, top, {right - left, bottom - top, {}}};
    for (std::size_t y = top; y < bottom; ++y) {
        out.picture.pixels.append_range(row_of(now, y).subspan(left, right - left));
    }
    return out;
}

auto opaque(const Scene& s) -> bool { return s.background && s.background->a == 255; }

}  // namespace

auto of_frames(std::span<const Scene> frames, const Timing& timing) -> Result<Animation> {
    return check(frames, timing).transform([&] { return Animation{{frames.begin(), frames.end()}, timing}; });
}

auto frame_values(double from, double to, std::size_t frames, bool periodic) -> Result<std::vector<double>> {
    return demand(std::isfinite(from) && std::isfinite(to) && frames > 0)
        .and_then([&] { return demand(frames <= kMaxFrames, MathError::not_implemented); })
        .transform([&] {
            const std::size_t steps = periodic ? frames : std::max<std::size_t>(frames - 1, 1);
            std::vector<double> out;
            for (std::size_t i = 0; i < frames; ++i) {
                out.push_back(std::lerp(from, to, static_cast<double>(i) / static_cast<double>(steps)));
            }
            return out;
        });
}

auto animate(const std::function<Result<Scene>(double)>& figure, double from, double to, std::size_t frames, bool periodic, const Timing& timing)
    -> Result<Animation> {
    return demand(static_cast<bool>(figure))
        .and_then([&] { return frame_values(from, to, frames, periodic); })
        .and_then([&](const std::vector<double>& values) { return try_transform(values, figure); })
        .and_then([&](const std::vector<Scene>& scenes) { return of_frames(scenes, timing); });
}

auto play_order(const Animation& animation) -> std::vector<std::size_t> {
    const std::size_t count = animation.frames.size();
    std::vector<std::size_t> out(count);
    std::ranges::iota(out, std::size_t{0});
    for (std::size_t k = count; animation.timing.back_and_forth && k > 2; --k) {
        out.push_back(k - 2);
    }
    return out;
}

auto frame_at(const Animation& animation, double seconds) -> std::size_t {
    const std::vector<std::size_t> order = play_order(animation);
    const double each = animation.timing.seconds / static_cast<double>(animation.frames.size());
    if (order.empty() || !(seconds > 0.0) || !std::isfinite(seconds) || !(each > 0.0) || !std::isfinite(each)) {
        return 0;
    }
    const double slots = static_cast<double>(order.size());
    const double passed = std::floor(seconds / each);
    const double slot = animation.timing.loop ? std::fmod(passed, slots) : std::min(passed, slots - 1.0);
    return order.at(std::isfinite(slot) ? static_cast<std::size_t>(slot) : 0);
}

auto to_svg(const Animation& animation) -> Result<std::string> {
    std::size_t bytes = 0;
    return check(animation.frames, animation.timing)
        .and_then([&] {
            return try_transform(animation.frames, [&](const Scene& s) {
                return drawn(s).and_then([&](Drawn one) {
                    bytes = std::transform_reduce(one.body.begin(), one.body.end(), bytes, std::plus{}, [](const std::string& line) { return line.size(); });
                    return demand(bytes <= kMaxSvgBytes, MathError::not_implemented).transform([&] { return std::move(one); });
                });
            });
        })
        .transform([&](const std::vector<Drawn>& frames) {
            const Shared shared = shared_lines(frames);
            const std::vector<std::size_t> order = play_order(animation);
            const std::span<const std::string> model{frames.front().body};
            std::string out = frames.front().open + "\n";
            out += frames.front().title.empty() ? "" : frames.front().title + "\n";
            out += joined(model.first(shared.first));
            std::size_t k = 0;
            for (const Drawn& one : frames) {
                const auto own = std::span{one.body}.subspan(shared.first, one.body.size() - shared.first - shared.last);
                if (!own.empty()) {
                    out += std::format("<g visibility=\"{}\">{}\n{}</g>\n", k == 0 ? "visible" : "hidden", switching(animation, order, k), joined(own));
                }
                ++k;
            }
            return out + joined(model.last(shared.last)) + "</svg>\n";
        });
}

auto to_apng(const Animation& animation, double scale) -> Result<std::string> {
    const std::vector<std::size_t> order = play_order(animation);
    const bool alpha = !std::ranges::all_of(animation.frames, opaque);
    // Ends of the frames in whole milliseconds, so that the round has its length whatever each is rounded to.
    const auto end = [&](std::size_t slot) {
        return static_cast<std::int64_t>(std::floor(1000.0 * animation.timing.seconds * static_cast<double>(slot) / static_cast<double>(animation.frames.size()) + 0.5));
    };
    std::string out;
    std::uint64_t sequence = 0;
    std::size_t slot = 0;
    Bitmap before;
    return check(animation.frames, animation.timing)
        .and_then([&] { return demand(scale >= 0.1 && scale <= 8.0); })
        .and_then([&] {
            const Scene& page = animation.frames.front();
            return demand(page.width * scale * page.height * scale * static_cast<double>(order.size()) <= static_cast<double>(kMaxShownPixels), MathError::not_implemented);
        })
        .and_then([&] {
            return try_for_each(order, [&](std::size_t k) {
                return graphics::rasterize(animation.frames.at(k), scale).and_then([&](Bitmap now) {
                    const bool first = slot == 0;
                    if (first) {
                        out = "\x89PNG\r\n\x1a\n" + graphics::png_chunk("IHDR", number(now.width, 4) + number(now.height, 4) + number(8, 1) + number(alpha ? 6 : 2, 1) + number(0, 3)) +
                              graphics::png_chunk("acTL", number(order.size(), 4) + number(animation.timing.loop ? 0 : 1, 4));
                    }
                    const Cut cut = first ? Cut{0, 0, now} : changed(before, now);
                    return graphics::png_rows(cut.picture, alpha).transform([&](const std::string& rows) {
                        const auto delay = static_cast<std::uint64_t>(std::clamp<std::int64_t>(end(slot + 1) - end(slot), 1, 65535));
                        out += graphics::png_chunk("fcTL", number(sequence++, 4) + number(cut.picture.width, 4) + number(cut.picture.height, 4) + number(cut.x, 4) +
                                                               number(cut.y, 4) + number(delay, 2) + number(1000, 2) + number(0, 2));
                        out += first ? graphics::png_chunk("IDAT", rows) : graphics::png_chunk("fdAT", number(sequence, 4) + rows);
                        sequence += first ? 0 : 1;
                        before = std::move(now);
                        ++slot;
                    });
                });
            });
        })
        .transform([&] { return out + graphics::png_chunk("IEND", {}); });
}

auto sheet(const Animation& animation, std::size_t most) -> Result<Scene> {
    return check(animation.frames, animation.timing).and_then([&] { return demand(most >= 1 && most <= 100); }).transform([&] {
        const std::size_t count = std::min(most, animation.frames.size());
        const auto columns = static_cast<std::size_t>(std::ceil(std::sqrt(static_cast<double>(count)) - 1e-9));
        const std::size_t rows = (count + columns - 1) / columns;
        const double width = animation.frames.front().width;
        const double height = animation.frames.front().height;
        // At most 1600 pixels wide and 4096 high, but never larger than the frames.
        const double scale = std::min({1.0, 1600.0 / (width * static_cast<double>(columns)), 4096.0 / (height * static_cast<double>(rows))});
        Scene out;
        out.width = std::max(1.0, width * scale * static_cast<double>(columns));
        out.height = std::max(1.0, height * scale * static_cast<double>(rows));
        out.title = animation.frames.front().title;
        for (std::size_t i = 0; i < count; ++i) {
            const Scene& frame = animation.frames.at(count == 1 ? 0 : i * (animation.frames.size() - 1) / (count - 1));
            const auto place = graphics::Affine::translate(width * scale * static_cast<double>(i % columns), height * scale * static_cast<double>(i / columns));
            graphics::Group group{.elements = {}, .transform = place.after(graphics::Affine::scale(scale, scale)), .clip = graphics::Rect{0.0, 0.0, width, height}};
            if (frame.background) {
                group.elements.push_back({graphics::Polygon{.points = {{0.0, 0.0}, {width, 0.0}, {width, height}, {0.0, height}}, .style = graphics::Style::filled(*frame.background)}});
            }
            group.elements.append_range(frame.elements);
            out.add(std::move(group));
        }
        return out;
    });
}

}  // namespace nimblecas::animation
