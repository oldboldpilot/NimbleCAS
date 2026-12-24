// Fuzz tests for nimblecas.standard_library (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every bound function is called with drawn arguments of the kinds it asks for. It must return a
// value or an error: a crash, an exception or a hang is a defect of that function. After a crash,
// the file named by NIMBLECAS_LIBRARY_TRACE holds the call that was running.
// NIMBLECAS_LIBRARY_ONLY restricts the calls to the function at that position.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.graphics;
import nimblecas.library;
import nimblecas.library.graphics;
import nimblecas.library.bigrational;
import nimblecas.standard_library;
import nimblecas.standard_library.figures;
import nimblecas.fuzz;

using namespace nimblecas;

// A builder of its own, with the options of its page: each layer is a disc.
struct StampPage {
    double width{100.0};
    double height{100.0};
};
class Stamps {
public:
    explicit Stamps(StampPage page) { scene_.width = page.width, scene_.height = page.height; }
    auto disc(double x, double radius) -> Stamps& {
        scene_.add(graphics::Circle{.centre = {x, 50.0}, .radius = radius, .style = {}});
        return *this;
    }
    [[nodiscard]] auto render() const -> Result<graphics::Scene> { return scene_; }

private:
    graphics::Scene scene_;
};
namespace nimblecas {
template <>
struct Conversion<StampPage> {
    static constexpr std::string_view name = "a record of width, height";
    static constexpr auto members = std::to_array<std::string_view>({"width", "height"});
    static constexpr bool flat = true;
    static auto visit(auto& x, auto& f) -> void {
        f("width", x.width, false);
        f("height", x.height, false);
    }
    static auto from(const Value& v) -> std::optional<StampPage> { return read_struct<StampPage>(v); }
};
}  // namespace nimblecas

namespace {

auto stamps() -> Library {
    Library out;
    add_layer<Stamps, StampPage>(out, "stamps", "Stamps", "disc",
                                 {.parameters = {"x", "radius"},
                                  .needed = 1,
                                  .add = [](Stamps& builder, CallReader& in) {
                                      const double x = in.take<double>(0);
                                      const double radius = in.take<double>(1, 5.0);
                                      if (!in.problem()) {
                                          builder.disc(x, radius);
                                      }
                                  }},
                                 {"a real number"}, {"radius: a real number"});
    bind_overlay(out);
    return out;
}
// The circles of a figure as (place, radius), and the width of its page.
auto discs(const Library& library, std::string_view text) -> std::optional<std::pair<std::vector<std::pair<double, double>>, double>> {
    const auto figure = library.evaluate(text).transform([](const Value& v) { return v.get<Graphic>(); }).value_or(std::nullopt);
    if (!figure || !figure->scene) {
        return std::nullopt;
    }
    std::vector<std::pair<double, double>> out;
    for (const auto& e : figure->scene->elements) {
        if (const auto c = get_ref<graphics::Circle>(e.shape)) {
            out.emplace_back(c->get().centre.x, c->get().radius);
        }
    }
    return std::pair{out, figure->scene->width};
}

auto pick(fuzz::Source& source, std::int64_t low, std::int64_t high) -> std::int64_t {
    return fuzz::integers(low, high).draw(source);
}
auto small_number(fuzz::Source& source) -> Value {
    const auto n = BigRational::from_int(pick(source, -4, 9));
    return pick(source, 0, 2) == 0 ? Value{n.divide(BigRational::from_int(pick(source, 1, 5))).value_or(n)} : Value{n};
}
auto expression(fuzz::Source& source) -> Value {
    constexpr auto samples = std::to_array<std::string_view>(
        {"x", "x^2 - 2", "1/(1 + x^2)", "sin(x)", "exp(-x)", "x*y", "(x + 1)^3", "log(x)", "3", "x/(x - 1)", "-1/2"});
    return parse_value(*std::ranges::next(samples.begin(), pick(source, 0, std::ranges::ssize(samples) - 1))).value_or(Value{});
}
auto list_of(fuzz::Source& source, std::int64_t size, const auto& draw) -> Value {
    List out;
    while (std::ranges::ssize(out) < size) {
        out.push_back(draw(source));
    }
    return Value{std::move(out)};
}

// One of the samples, read as a value.
auto sample(fuzz::Source& source, std::span<const std::string_view> samples) -> Value {
    return parse_value(*std::ranges::next(samples.begin(), pick(source, 0, std::ranges::ssize(samples) - 1))).value_or(Value{});
}
auto random_graph(fuzz::Source& source) -> Value {
    const auto n = pick(source, 0, 6);
    List edges;
    for (auto k = n > 0 ? pick(source, 0, 9) : 0; k > 0; --k) {
        const auto from = pick(source, 0, n - 1);
        const auto to = pick(source, 0, n - 1);
        List edge{Value{BigRational::from_int(from)}, Value{BigRational::from_int(to)}};
        if (pick(source, 0, 2) == 0) {
            edge.push_back(Value{BigRational::from_int(pick(source, -2, 5))});
        }
        edges.push_back(Value{std::move(edge)});
    }
    return Value{Record{{"edges", Value{std::move(edges)}}, {"vertices", Value{BigRational::from_int(n)}}, {"directed", Value{pick(source, 0, 2) == 0}}}};
}
// The kinds of argument that are no numbers, as the modules that read them name them.
auto object(fuzz::Source& source, std::string_view kind) -> std::optional<Value> {
    if (kind.starts_with("a graph")) {
        return random_graph(source);
    }
    using Samples = std::vector<std::string_view>;
    const std::array<std::pair<std::string_view, Samples>, 14> kinds{{
        {"a quantity", {"\"3 m\"", "\"2.5 kg\"", "\"-4 m/s\"", "\"20 degC\"", "0", "\"7/2 h\"", "5", "\"1e30 eV\""}},
        {"a unit", {"\"m\"", "\"km/h\"", "\"kg\"", "\"degF\"", "\"1\"", "\"N m\"", "\"s^(1/2)\""}},
        {"a transfer function", {"1/(s + 1)", "(s - 1)/(s^2 + 2*s + 5)", "3", "1/s", "{num: [1, 1], den: [1/2, -1, 1], dt: 0.1}", "{num: [0, 1], den: [1]}", "{num: [1], den: [2, 1], delay: 1/2}"}},
        {"a date", {"\"2026-12-23\"", "\"1900-01-01\"", "\"2024-02-29\"", "[2025, 6, 30]"}},
        {"a tensor", {"{coordinates: [t, x], positions: [up, down], components: [[1, x], [t, 2]]}", "{coordinates: [x], positions: [], components: x}",
                      "{coordinates: [x, y, z], positions: [down], components: [1, y, z^2]}", "{coordinates: [t, x], positions: [down, down], components: [[1, 0], [0, -1]]}"}},
        {"a sum of square roots", {"1/2", "sqrt(2)", "1/2 + sqrt(5)/2", "0", "-3", "\"sqrt(3) - 1\""}},
        {"a solid", {"cube", "tetrahedron", "octahedron", "{corners: [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], faces: [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]}",
                     "{corners: [], faces: []}", "{corners: [[0, 0, 0]], faces: [[0, 0, 0]]}"}},
        {"a colour", {"red", "\"#102030\"", "[1, 2, 3]"}},
        {"an interval", {"[0, 1]", "[-infinity, 2, false, true]"}},
        {"a condition on z", {"\"abs(z) < 1\""}},
        {"a condition", {"\"x < 1 and y > 0\"", "x"}},
        {"a list of three expressions", {"[x, y, z]", "[1, 2, 3]"}},
        {"a list of two", {"[1, 2]", "[1/2, 0]"}},
        {"a list of a fixed length", {"[1, 2]", "[1, 0, 2]", "[0, 0]"}},
    }};
    for (const auto& [name, samples] : kinds) {
        if (kind.starts_with(name)) {
            return sample(source, samples);
        }
    }
    constexpr std::string_view record = "a record of ";
    if (kind.starts_with(record)) {
        // Numbers for the members, which is right for points, lines and contracts; else the call is refused.
        Record out;
        for (const auto part : kind.substr(record.size()) | std::views::split(std::string_view{", "})) {
            const std::string name{std::string_view{part}};
            const bool point = name == "at" || name == "centre" || name == "normal" || name == "direction" || name == "point";
            out.push_back({name, point ? list_of(source, 3, small_number) : name == "type" ? Value{std::string{"call"}} : small_number(source)});
        }
        return Value{std::move(out)};
    }
    return std::nullopt;
}

// An argument that the description of a parameter allows, with drawn sizes shared by the lists of
// one call, so that vectors and matrices often fit together.
auto argument(fuzz::Source& source, std::string_view kind, std::int64_t size) -> Value {
    if (kind.starts_with("one of ")) {
        const auto names = kind.substr(7, kind.rfind(", as text") - 7);
        const auto all = names | std::views::split(std::string_view{", "}) | std::views::transform([](auto part) {
                             return std::string{std::string_view{part}};
                         }) | std::ranges::to<std::vector>();
        return Value{all.at(static_cast<std::size_t>(pick(source, 0, std::ranges::ssize(all) - 1)))};
    }
    if (auto one = object(source, kind)) {
        return std::move(*one);
    }
    if (kind == "true or false") {
        return Value{pick(source, 0, 1) == 1};
    }
    if (kind.starts_with("an integer")) {
        return Value{BigRational::from_int(pick(source, kind.contains("not negative") ? 0 : -4, 9))};
    }
    if (kind.starts_with("a list of rows")) {
        return list_of(source, size, [size](fuzz::Source& s) { return list_of(s, size, small_number); });
    }
    if (kind == "a list") {
        // Numbers, integers or rows: the element type is not in the description.
        const auto form = pick(source, 0, 4);
        if (form == 4) {
            return list_of(source, size, [](fuzz::Source& s) { return list_of(s, 2, small_number); });  // points of the plane
        }
        return list_of(source, size, [form, size](fuzz::Source& s) {
            return form == 0   ? list_of(s, size, small_number)
                   : form == 1 ? Value{BigRational::from_int(pick(s, 0, 9))}
                               : small_number(s);
        });
    }
    if (kind.starts_with("a list")) {
        return list_of(source, size, small_number);
    }
    if (kind.starts_with("text")) {
        return Value{std::string{pick(source, 0, 3) == 0 ? "y" : "x"}};
    }
    if (kind.starts_with("an expression")) {
        return expression(source);
    }
    return small_number(source);
}

// Functions that ran for more than 5 seconds on small arguments: exact work without a budget
// (BL-034). The list may only shrink.
constexpr auto unbounded = std::to_array<std::string_view>(
    {"celestial.verify_elements_round_trip",
     "celestial.cr3bp_l4_characteristic_polynomial", "celestial.cr3bp_jacobi_conserved",
     "celestial.cr3bp_verify_triangular", "celestial.cr3bp_l4_stability", "celestial.hohmann_biparabolic_crossover",
     "celestial.hohmann_bielliptic_crossover", "celestial.cr3bp_routh_discriminant",
     "pdeham.ham_reaction_diffusion"});

// Calls the function at a drawn position. The case that fails prints the call.
auto call_any(std::uint64_t seed, std::int64_t position) -> fuzz::Verdict {
    if (const auto only = environment_variable("NIMBLECAS_LIBRARY_ONLY")) {
        static_cast<void>(parse_number(*only, position));
    }
    const auto functions = standard_library().functions();
    const auto& function = *std::ranges::next(functions.begin(), position % std::ranges::ssize(functions));
    if (std::ranges::contains(unbounded, function.module_name + "." + function.name)) {
        return fuzz::pass();
    }
    fuzz::Source source(seed);
    const auto size = pick(source, 0, 4);
    List arguments;
    std::string shown;
    for (const auto kind : function.parameters) {
        arguments.push_back(argument(source, kind, size));
        shown += (shown.empty() ? "" : ", ") + arguments.back().to_string();
    }
    const auto call = std::format("{}.{}({})", function.module_name, function.name, shown);
    if (const auto path = environment_variable("NIMBLECAS_LIBRARY_TRACE")) {
        std::ofstream{*path} << call << '\n';
    }
    const auto result = function.invoke(arguments);
    if (!result && result.error().message.empty()) {
        return "an error without a message from " + call;
    }
    if (result && result->to_string().empty()) {
        return "a value without text from " + call;
    }
    return fuzz::pass();
}
// Figures laid over each other have the layers of all in their order, on the page of the first that says one.
auto layers(std::int64_t count, std::int64_t width, std::int64_t radius) -> fuzz::Verdict {
    static const Library library = stamps();
    std::vector<std::pair<double, double>> expected;
    std::string list;
    for (std::int64_t i = 0; i < count; ++i) {
        list += std::format("{}disc({}, radius = {}, width = {})", list.empty() ? "" : ", ", 10 * i, radius + i, width + i);
        expected.emplace_back(10.0 * static_cast<double>(i), static_cast<double>(radius + i));
    }
    const auto all = discs(library, "draw.overlay([" + list + "])");
    return count == 0 ? (all ? fuzz::Verdict{"a figure of nothing"} : fuzz::pass())
                      : (all == std::pair{expected, static_cast<double>(width)} ? fuzz::pass() : fuzz::Verdict{"other layers"});
}

// The library is the same object for everyone, and every function is found by its full name.
auto complete(std::int64_t position) -> fuzz::Verdict {
    const auto functions = standard_library().functions();
    const auto& function = *std::ranges::next(functions.begin(), position % std::ranges::ssize(functions));
    const auto name = function.module_name + "." + function.name;
    const auto wrong = standard_library().call(name, List(40));
    return standard_library().contains(name) && !wrong && wrong.error().unfit
               ? fuzz::pass()
               : fuzz::Verdict{name + " is not found, or takes 40 arguments"};
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.standard_library", 4000)
        .function("standard_library", complete, fuzz::integers(0, 1'000'000))
        .function("add_layer", layers, fuzz::integers(0, 6), fuzz::integers(10, 500), fuzz::integers(1, 9))
        .function("bind_overlay", layers, fuzz::integers(0, 6), fuzz::integers(10, 500), fuzz::integers(1, 9))
        .function("bind_animate",
                  [](std::int64_t frames, double to) {
                      static const Library library = [] {
                          Library out = stamps();
                          bind_animate(out);
                          return out;
                      }();
                      const auto made = library.evaluate(std::format("draw.animate(stamps.disc(t), t, 0, {}, frames = {})", to, frames));
                      const auto graphic = made ? made->get<Graphic>() : std::nullopt;
                      return frames == 0 ? !made : graphic && graphic->animation && graphic->animation->frames.size() == static_cast<std::size_t>(frames);
                  },
                  fuzz::integers(0, 8), fuzz::reals(0, 90))
        .law("every function returns a value or an error", call_any, seeds, fuzz::integers(0, 1'000'000))
        .run();
}
