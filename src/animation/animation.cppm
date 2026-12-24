// Moving pictures: figures that depend on a parameter, as frames, and written as animated SVG or animated PNG.
// @author Olumuyiwa Oluwasanmi
//
// Each frame is a graphics::Scene, so everything that is drawn here can move. The SVG moves by SMIL, without a script, and
// shows the first frame where that is not supported; what all frames have in common is written once. The animated PNG
// (APNG, a PNG file for readers that do not know it) has for each frame the rectangle that changed. The same animation gives the
// same bytes on every platform.
//
// Errors: domain_error for no frames, frames of different sizes, a frame that is shown for less than a millisecond or more than a
// minute, and what the scenes themselves are refused for; not_implemented beyond the limits below.

export module nimblecas.animation;

import std;
import nimblecas.core;
import nimblecas.graphics;

export namespace nimblecas::animation {

using graphics::Animation;
using graphics::Scene;
using graphics::Timing;

inline constexpr std::size_t kMaxFrames = 1000;
inline constexpr std::size_t kMaxSvgBytes = 67'108'864;       // of all frames before what they share is taken out
inline constexpr std::size_t kMaxShownPixels = 1'073'741'824;  // of an animated PNG: pixels of a page times frames shown

[[nodiscard]] auto of_frames(std::span<const Scene> frames, const Timing& timing = {}) -> Result<Animation>;

// `frames` values from `from` to `to`, evenly spaced, both ends included. For a periodic motion `to` is left out, because it looks like
// `from`. One frame is at `from`.
[[nodiscard]] auto frame_values(double from, double to, std::size_t frames, bool periodic = false) -> Result<std::vector<double>>;
// The figure at each of these values. The error of a figure is passed on. Fix the ranges of the axes in the options of the figure, or they
// change with what is drawn.
[[nodiscard]] auto animate(const std::function<Result<Scene>(double)>& figure, double from, double to, std::size_t frames = 24,
                           bool periodic = false, const Timing& timing = {}) -> Result<Animation>;

// The numbers of the frames in the order in which one round shows them, each for the same time.
[[nodiscard]] auto play_order(const Animation& animation) -> std::vector<std::size_t>;
// The frame that is seen `seconds` after the start; without a loop the last one of the round stays. Frame 0 for a time before
// the start or that is not finite.
[[nodiscard]] auto frame_at(const Animation& animation, double seconds) -> std::size_t;

[[nodiscard]] auto to_svg(const Animation& animation) -> Result<std::string>;
// `scale` as in graphics::rasterize. RGB when every frame has an opaque background, else RGBA.
[[nodiscard]] auto to_apng(const Animation& animation, double scale = 1.0) -> Result<std::string>;
// At most `most` frames, 1 to 100, evenly chosen with the first and the last, side by side on one page: for paper, and for readers
// that see one picture only.
[[nodiscard]] auto sheet(const Animation& animation, std::size_t most = 9) -> Result<Scene>;

}  // namespace nimblecas::animation
