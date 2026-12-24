// Plots and diagrams as values of nimblecas.library.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.graphics;

import std;
import nimblecas.graphics;
import nimblecas.library;

export namespace nimblecas {

// A plot or a diagram. The scene is shared, never changed. The recipe says how a figure of layers was made, so
// that several can be laid over each other; it does not count for equality.
struct Graphic {
    std::shared_ptr<const graphics::Scene> scene;
    std::shared_ptr<const Value> recipe{};
    [[nodiscard]] auto operator==(const Graphic& other) const -> bool {
        return scene == other.scene || (scene && other.scene && *scene == *other.scene);
    }
};
template <>
inline constexpr ValueKind kKindOf<Graphic> = ValueKind::graphic;

template <>
struct Conversion<graphics::Scene> {
    static constexpr std::string_view name = "a graphic";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<graphics::Scene> {
        const auto g = v.get<Graphic>();
        return g && g->scene ? std::optional{*g->scene} : std::nullopt;
    }
    [[nodiscard]] static auto to(graphics::Scene x) -> Value {
        return Value{Graphic{std::make_shared<const graphics::Scene>(std::move(x))}};
    }
};

}  // namespace nimblecas
