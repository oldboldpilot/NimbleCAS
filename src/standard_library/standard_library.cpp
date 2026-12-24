// The library itself, and figures made of layers.
// @author Olumuyiwa Oluwasanmi

module nimblecas.standard_library;

import std;
import nimblecas.core;
import nimblecas.library;
import nimblecas.graphics;

namespace nimblecas {

auto standard_library() -> const Library& {
    static const Library library = [] {
        Library out;
        bind_all(out);
        bind_overlay(out);
        return out;
    }();
    return library;
}

// --- Recipes -------------------------------------------------------------------------------------------------

auto to_value(const Recipe& recipe) -> Value {
    List layers;
    for (const auto& [name, arguments] : recipe.layers) {
        layers.push_back(Value{List{Value{name}, Value{arguments}}});
    }
    return Value{Record{{"figure", Value{recipe.family}}, {"layers", Value{std::move(layers)}}, {"page", Value{recipe.page}}}};
}

auto recipe_of(const Value& figure) -> std::optional<Recipe> {
    const auto graphic = figure.get<Graphic>();
    const auto fields = graphic && graphic->recipe ? graphic->recipe->get<Record>() : std::nullopt;
    if (!fields || fields->size() != 3) {
        return std::nullopt;
    }
    Recipe out{fields->at(0).value.get<std::string>().value_or(""), {}, fields->at(2).value.get<Record>().value_or(Record{})};
    for (const Value& layer : fields->at(1).value.get<List>().value_or(List{})) {
        const List parts = layer.get<List>().value_or(List{});
        if (parts.size() == 2) {
            out.layers.emplace_back(parts.front().get<std::string>().value_or(""), parts.back().get<List>().value_or(List{}));
        }
    }
    return out;
}

auto without(std::span<const Value> arguments, const Record& taken) -> List {
    List out;
    for (const Value& v : arguments) {
        const auto named = v.get<NamedArguments>();
        if (!named) {
            out.push_back(v);
            continue;
        }
        NamedArguments rest;
        std::ranges::copy_if(named->fields, std::back_inserter(rest.fields), [&](const Field& f) {
            return !std::ranges::contains(taken, f);
        });
        if (!rest.fields.empty()) {
            out.push_back(Value{std::move(rest)});
        }
    }
    return out;
}

auto figure_of(Result<graphics::Scene> scene, const Recipe& recipe) -> CallResult<Value> {
    return std::move(scene)
        .transform([&](graphics::Scene drawn) {
            return Value{Graphic{std::make_shared<const graphics::Scene>(std::move(drawn)), std::make_shared<const Value>(to_value(recipe))}};
        })
        .transform_error([](MathError e) { return CallError{e, std::string{to_string_view(e)}}; });
}

auto drawing_again() -> std::map<std::string, std::function<CallResult<Value>(const Recipe&)>, std::less<>>& {
    static std::map<std::string, std::function<CallResult<Value>(const Recipe&)>, std::less<>> modules;
    return modules;
}

// --- One figure over another ------------------------------------------------------------------------------------

namespace {

auto unfit(std::string message) -> std::unexpected<CallError> { return std::unexpected(CallError{MathError::domain_error, std::move(message), true}); }

// Whether two options speak of the same thing: x_range and x_min do.
auto same_option(const std::string& a, const std::string& b) -> bool {
    const auto part_of = [](const std::string& one, const std::string& range) {
        const std::string stem = range.substr(0, range.size() - std::min<std::size_t>(range.size(), 5));
        return range.ends_with("_range") && (one == stem + "min" || one == stem + "max");
    };
    return a == b || part_of(a, b) || part_of(b, a);
}

auto overlay(std::span<const Value> given) -> CallResult<Value> {
    const auto figures = given.empty() ? std::nullopt : given.front().get<List>();
    const auto named = given.size() == 2 ? given.back().get<NamedArguments>() : std::nullopt;
    if (!figures || figures->empty() || given.size() > 2 || (given.size() == 2 && !named)) {
        return unfit("takes a list of figures, and options by name");
    }
    Recipe all;
    // What is said here counts first, then what the figures say, in their order.
    all.page = named.value_or(NamedArguments{}).fields;
    for (const Value& figure : *figures) {
        const auto one = recipe_of(figure);
        if (!one) {
            return unfit(std::format("needs figures of plot or space_plot, such as plot.line(...), not {}", figure.kind()));
        }
        if (!all.family.empty() && one->family != all.family) {
            return unfit("the figures are of the plane and of space");
        }
        all.family = one->family;
        all.layers.insert(all.layers.end(), one->layers.begin(), one->layers.end());
        std::ranges::copy_if(one->page, std::back_inserter(all.page), [&](const Field& f) { return std::ranges::none_of(all.page, [&](const Field& g) { return same_option(f.name, g.name); }); });
    }
    const auto draw = drawing_again().find(all.family);
    return draw == drawing_again().end() ? unfit("figures of an unknown kind") : draw->second(all);
}

}  // namespace

auto bind_overlay(Library& library) -> void {
    library.add(LibraryFunction{.module_name = "draw",
                                .name = "overlay",
                                .parameters = {"a list of figures of plot, or of space_plot"},
                                .invoke = overlay,
                                .options = {"the options of the figures: title, x_range, camera, ..."}});
}

}  // namespace nimblecas
