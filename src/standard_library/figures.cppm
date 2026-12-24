// Figures made of layers, called from text.
// @author Olumuyiwa Oluwasanmi
//
// plot.line, space_plot.surface and the like are member functions of a builder that add a layer. Called from text each gives a figure of its
// own, and keeps in its recipe what it was called with. draw.overlay calls them again on one builder.
//
// An interface of its own, so that a change of the graphics does not compile every binding.

export module nimblecas.standard_library.figures;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.library;

export namespace nimblecas {

// How text calls a member function of Builder that adds a layer.
template <class Builder>
struct LayerForm {
    std::vector<std::string_view> parameters;
    std::size_t needed{0};
    // Reads the arguments, and adds the layer when they fit.
    std::function<void(Builder&, CallReader&)> add;
};

// Registers draw.overlay, which lays figures of one builder over each other.
auto bind_overlay(Library& library) -> void;
// Registers draw.animate(figure, variable, from, to), which draws a figure for many values of a variable.
auto bind_animate(Library& library) -> void;

}  // namespace nimblecas

namespace nimblecas {

// The forms by name. Filled while the library is built.
template <class Builder>
[[nodiscard]] auto layer_forms() -> std::multimap<std::string, LayerForm<Builder>, std::less<>>& {
    static std::multimap<std::string, LayerForm<Builder>, std::less<>> forms;
    return forms;
}

struct Recipe {
    std::string family;  // the module
    std::vector<std::pair<std::string, List>> layers;
    Record page;
};
[[nodiscard]] auto recipe_value(const Recipe& recipe) -> Value;
[[nodiscard]] auto recipe_of(const Value& figure) -> std::optional<Recipe>;
// The arguments without the names in `taken`.
[[nodiscard]] auto without(std::span<const Value> arguments, const Record& taken) -> List;
[[nodiscard]] auto figure_of(Result<graphics::Scene> scene, const Recipe& recipe) -> CallResult<Value>;

// How the figures of a module are drawn again from a recipe, by the name of the module.
[[nodiscard]] auto drawing_again() -> std::map<std::string, std::function<CallResult<Value>(const Recipe&)>, std::less<>>&;

template <class Builder, class Page>
[[nodiscard]] auto draw_again(const Recipe& recipe) -> CallResult<Value> {
    const std::vector<Value> page{Value{NamedArguments{recipe.page}}};
    CallReader options(page, {}, 0);
    Builder builder(options.template members_by_name<Page>());
    if (auto bad = options.problem()) {
        return std::unexpected(*std::move(bad));
    }
    for (const auto& [name, arguments] : recipe.layers) {
        // The first form that the arguments fit, as it was when the layer was a figure of its own.
        const auto forms = layer_forms<Builder>().equal_range(name);
        const bool added = std::any_of(forms.first, forms.second, [&](const auto& entry) {
            CallReader in(arguments, entry.second.parameters, entry.second.needed);
            entry.second.add(builder, in);
            return !in.problem();
        });
        if (!added) {
            return std::unexpected(CallError{MathError::domain_error, std::format("the layer {} cannot be drawn again", name), true});
        }
    }
    return figure_of(builder.render(), recipe);
}

}  // namespace nimblecas

export namespace nimblecas {

// Registers the form as module_name.name. The members of Page are the options of the page and can be given by name.
template <class Builder, class Page>
auto add_layer(Library& library, std::string module_name, std::string class_name, const std::string& name, LayerForm<Builder> form,
               std::vector<std::string_view> kinds, std::vector<std::string> options) -> void {
    layer_forms<Builder>().emplace(name, form);
    drawing_again().try_emplace(module_name, draw_again<Builder, Page>);
    auto invoke = [form = std::move(form), module_name, name](std::span<const Value> given) -> CallResult<Value> {
        CallReader in(given, form.parameters, form.needed);
        // The page comes first: a width is that of the page, not of a line.
        Builder builder(in.template members_by_name<Page>());
        const Record page = in.spread_names();
        form.add(builder, in);
        if (auto bad = in.problem()) {
            return std::unexpected(*std::move(bad));
        }
        return figure_of(builder.render(), {module_name, {{name, without(given, page)}}, page});
    };
    library.add(LibraryFunction{.module_name = module_name,
                                .name = name,
                                .parameters = std::move(kinds),
                                .invoke = std::move(invoke),
                                .options = std::move(options),
                                .class_name = std::move(class_name)});
}

}  // namespace nimblecas
