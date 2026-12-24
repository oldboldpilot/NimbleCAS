// Implementation of nimblecas.standard_library.figures.
// @author Olumuyiwa Oluwasanmi

module nimblecas.standard_library.figures;

import std;
import nimblecas.core;
import nimblecas.animation;
import nimblecas.railway;
import nimblecas.graphics;
import nimblecas.library;
import nimblecas.library.graphics;

namespace nimblecas {

// --- Recipes -------------------------------------------------------------------------------------------------

auto recipe_value(const Recipe& recipe) -> Value {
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
            return Value{Graphic{std::make_shared<const graphics::Scene>(std::move(drawn)), std::make_shared<const Value>(recipe_value(recipe))}};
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

// --- Animations -----------------------------------------------------------------------------------------------------------

namespace {

auto animated(const Library& library, const BoundNames& names, std::span<const Value> given) -> CallResult<Value> {
    static constexpr std::array<std::string_view, 9> parameters{"figure", "variable", "from", "to", "frames", "periodic", "seconds", "loop", "back_and_forth"};
    CallReader in(given, parameters, 4);
    const auto figure = in.take<std::string>(0);
    const auto variable = in.take<std::string>(1);
    const auto from = in.take<double>(2);
    const auto to = in.take<double>(3);
    const auto frames = in.take<std::size_t>(4, 24);
    const auto periodic = in.take<bool>(5, false);
    const graphics::Timing standard;
    const graphics::Timing timing{in.take<double>(6, standard.seconds), in.take<bool>(7, standard.loop), in.take<bool>(8, standard.back_and_forth)};
    if (auto bad = in.problem()) {
        return std::unexpected(*std::move(bad));
    }
    const auto plain = [](MathError e) { return CallError{e, std::string{to_string_view(e)}}; };
    const auto frame = [&](double t) -> CallResult<graphics::Scene> {
        BoundNames here = names;
        here.insert_or_assign(variable, Value{t});
        const auto what = [&](std::string_view problem) { return std::format("the figure at {} = {}: {}", variable, t, problem); };
        return library.evaluate(figure, here)
            .transform_error([&](const CallError& e) { return CallError{e.code, what(e.message)}; })
            .and_then([&](const Value& v) -> CallResult<graphics::Scene> {
                const auto graphic = v.get<Graphic>();
                return graphic && graphic->scene ? CallResult<graphics::Scene>{*graphic->scene}
                                                 : std::unexpected(CallError{MathError::domain_error, what(std::format("{} and no figure", v.kind()))});
            });
    };
    return animation::frame_values(from, to, frames, periodic)
        .transform_error(plain)
        .and_then([&](const std::vector<double>& values) { return try_transform(values, frame); })
        .and_then([&](const std::vector<graphics::Scene>& scenes) { return animation::of_frames(scenes, timing).transform_error(plain); })
        .transform([](graphics::Animation made) { return Conversion<graphics::Animation>::to(std::move(made)); });
}

}  // namespace

auto bind_animate(Library& library) -> void {
    library.add(LibraryFunction{.module_name = "draw",
                                .name = "animate",
                                .parameters = {"a call that gives a figure, such as plot.function(sin(x + t), 0, 6)", "the name of a variable in it, such as t",
                                               Conversion<double>::name, Conversion<double>::name},
                                .invoke = [](std::span<const Value>) -> CallResult<Value> { return unfit("is called through a library"); },
                                .options = {"frames: an integer that is not negative", "periodic: true or false", "seconds: a real number", "loop: true or false",
                                            "back_and_forth: true or false"},
                                .held = 2,
                                .invoke_held = animated});
}

}  // namespace nimblecas
