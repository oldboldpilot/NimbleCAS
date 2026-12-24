// Colours as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.color_arguments;

import std;
import nimblecas.library;
import nimblecas.graphics;

export namespace nimblecas {

// A name such as red, "#1f77b4", or [red, green, blue] with an optional fourth number, the opacity, each 0 to 255.
template <>
struct Conversion<graphics::Color> {
    static constexpr std::string_view name = "a colour: a name, \"#rrggbb\" or [red, green, blue]";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<graphics::Color>;
    [[nodiscard]] static auto to(const graphics::Color& x) -> Value;
};

}  // namespace nimblecas
