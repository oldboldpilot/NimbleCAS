// Every function of NimbleCAS that text can call, as one Library.
// @author Olumuyiwa Oluwasanmi
//
// scripts/bindings.py generates the registrations from the module interfaces, and a test fails when
// they are out of date. `python scripts/bindings.py missing` lists what is not bound, and why.
//
// This interface has only what all bindings need. How text gives a graph, a tensor, a quantity or a function is in the modules
// function_arguments, figure_arguments, graph_arguments and so on, and a binding imports those whose types it names.

export module nimblecas.standard_library;

import std;
import nimblecas.core;
import nimblecas.library;
import nimblecas.graphics;

export namespace nimblecas {

// Built at the first call, then shared. Safe to use from several threads.
[[nodiscard]] auto standard_library() -> const Library&;

}  // namespace nimblecas

namespace nimblecas {

auto bind_all(Library& library) -> void;       // generated
auto bind_overlay(Library& library) -> void;  // draw.overlay

// An enumeration as the names of its values.
template <class Table>
[[nodiscard]] auto enumerator_from(const Value& v, const Table& table) {
    using E = typename Table::value_type::second_type;
    const auto name = Conversion<std::string>::from(v);
    const auto found = std::ranges::find(table, name.value_or(""), &Table::value_type::first);
    return found == table.end() ? std::optional<E>{} : std::optional<E>{found->second};
}
template <class E, class Table>
[[nodiscard]] auto enumerator_to(E x, const Table& table) -> Value {
    const auto found = std::ranges::find(table, x, &Table::value_type::second);
    return found == table.end() ? Value{} : Value{std::string{found->first}};
}

// One line of LibraryFunction::options.
template <class T>
auto describe_option(std::vector<std::string>& out, std::string_view name) -> void {
    out.push_back(std::format("{}: {}", name, Conversion<T>::name));
}
template <class R>
[[nodiscard]] auto to_result(const R& result) -> CallResult<Value> {
    return ResultConversion<R>::to(result);
}

// --- Figures made of layers ----------------------------------------------------------------------------------------
//
// plot.line, space_plot.surface and the like are member functions of a builder that add a layer. Called from text each gives a figure of its
// own, and keeps in its recipe what it was called with. draw.overlay calls them again on one builder.

template <class Builder>
struct LayerForm {
    std::vector<std::string_view> parameters;
    std::size_t needed{0};
    // Reads the arguments, and adds the layer when they fit.
    std::function<void(Builder&, CallReader&)> add;
};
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
[[nodiscard]] auto to_value(const Recipe& recipe) -> Value;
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
