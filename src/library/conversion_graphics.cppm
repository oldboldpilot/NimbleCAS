// Plots and diagrams as values of nimblecas.library.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.graphics;

import std;
import nimblecas.graphics;
import nimblecas.library;

export namespace nimblecas {

// A plot or a diagram. The scene is shared, never changed. The recipe says how a figure of layers was made, so
// that several can be laid over each other; it does not count for equality. For an animation the scene is its first frame.
struct Graphic {
    std::shared_ptr<const graphics::Scene> scene;
    std::shared_ptr<const Value> recipe{};
    std::shared_ptr<const graphics::Animation> animation{};
    [[nodiscard]] auto operator==(const Graphic& other) const -> bool {
        const auto same = [](const auto& a, const auto& b) { return a == b || (a && b && *a == *b); };
        return same(scene, other.scene) && same(animation, other.animation);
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
template <>
struct Conversion<graphics::Animation> {
    static constexpr std::string_view name = "an animation";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<graphics::Animation> {
        const auto g = v.get<Graphic>();
        return g && g->animation ? std::optional{*g->animation} : std::nullopt;
    }
    [[nodiscard]] static auto to(graphics::Animation x) -> Value {
        auto first = std::make_shared<const graphics::Scene>(x.frames.empty() ? graphics::Scene{} : x.frames.front());
        return Value{Graphic{std::move(first), {}, std::make_shared<const graphics::Animation>(std::move(x))}};
    }
};

}  // namespace nimblecas
