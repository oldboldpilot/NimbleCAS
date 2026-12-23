// What the fuzz tests of the modules that draw have in common.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.scene_fuzz;

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.render_checks;

export namespace nimblecas::scene_fuzz {

[[nodiscard]] auto holds(bool condition, std::string_view what) -> fuzz::Verdict;

// Numbers from about -0.4 to 0.6 of the spread, now and then a NaN, an infinity or one at the end of the range.
[[nodiscard]] auto any_number(fuzz::Source& s, double spread) -> double;
[[nodiscard]] auto any_spread(fuzz::Source& s) -> double;
[[nodiscard]] auto any_series(fuzz::Source& s, std::size_t count) -> std::vector<double>;
// Labels with characters that the formats have to escape, bytes that are no UTF-8, none at all and very long ones.
[[nodiscard]] auto any_words(fuzz::Source& s) -> std::string;
[[nodiscard]] auto any_names(fuzz::Source& s, std::size_t count) -> std::vector<std::string>;
[[nodiscard]] auto any_options(fuzz::Source& s) -> plot::Options;

// Skips a scene that was refused with domain_error or not_implemented. Else every label lies wholly on the page, the
// SVG and, up to a million pixels, the PNG are sound, and a second run gives the same bytes.
[[nodiscard]] auto sound_scene(const Result<graphics::Scene>& made) -> fuzz::Verdict;

// The place of a page in the coordinates of the data of a plot with linear axes, whose limits are known.
struct Reader {
    graphics::Rect area;
    double x0{0.0};
    double x1{1.0};
    double y0{0.0};
    double y1{1.0};
    [[nodiscard]] auto operator()(graphics::Point p) const -> graphics::Point;
};
// The group of a plot that holds its data, with its area; nothing for a scene without one.
struct DataOfPlot {
    graphics::Rect area;
    std::vector<graphics::Element> elements;
};
[[nodiscard]] auto data_of(const graphics::Scene& scene) -> std::optional<DataOfPlot>;
[[nodiscard]] auto polygons_of(const std::vector<graphics::Element>& elements) -> std::vector<graphics::Polygon>;

}  // namespace nimblecas::scene_fuzz
