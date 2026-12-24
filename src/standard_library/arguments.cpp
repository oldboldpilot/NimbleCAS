// How text gives functions, graphs, quantities and the other arguments that are no numbers.
// @author Olumuyiwa Oluwasanmi

module nimblecas.standard_library;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.bigrational;
import nimblecas.evalnum;
import nimblecas.complex_expressions;
import nimblecas.reader;
import nimblecas.rewrite;
import nimblecas.expr_operators;
import nimblecas.library;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.space_plot;
import nimblecas.charts;
import nimblecas.field_plots;
import nimblecas.graph;
import nimblecas.statbase;
import nimblecas.linear_systems;
import nimblecas.units;
import nimblecas.quantities;
import nimblecas.finance;
import nimblecas.tensor_algebra;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.polyhedra;

namespace nimblecas {

namespace {

using space_plot::Vec3;
using Complex = std::complex<double>;
using AtPoint = std::function<double(std::span<const double>)>;
using Names = std::vector<std::string_view>;

constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kMaxSize = 2000;  // nodes of an expression that is evaluated at many points

auto collect_symbols(const Expr& e, std::set<std::string>& out) -> void {
    const auto visit_all = [&out](const std::vector<Expr>& parts) {
        for (const Expr& part : parts) {
            collect_symbols(part, out);
        }
    };
    std::visit(
        [&]<class T>(const T& node) {
            if constexpr (std::same_as<T, SymbolNode>) {
                out.insert(node.name);
            } else if constexpr (std::same_as<T, AddNode>) {
                visit_all(node.terms);
            } else if constexpr (std::same_as<T, MulNode>) {
                visit_all(node.factors);
            } else if constexpr (std::same_as<T, PowerNode>) {
                visit_all({node.base, node.exponent});
            } else if constexpr (std::same_as<T, FunctionNode>) {
                visit_all(node.args);
            }
        },
        e.node().value);
}

// The names of the variables: the first choice that has all symbols but the constants.
auto variables_of(std::span<const Expr> parts, std::span<const Names> choices, std::initializer_list<std::string_view> constants = {"pi", "e"})
    -> std::optional<Names> {
    std::set<std::string> symbols;
    for (const Expr& part : parts) {
        if (part.size() > kMaxSize) {
            return std::nullopt;
        }
        collect_symbols(part, symbols);
    }
    for (const std::string_view c : constants) {
        symbols.erase(std::string{c});
    }
    const auto found = std::ranges::find_if(choices, [&](const Names& names) {
        return std::ranges::all_of(symbols, [&](const std::string& s) { return std::ranges::contains(names, std::string_view{s}); });
    });
    return found == choices.end() ? std::nullopt : std::optional{*found};
}

const std::vector<Names> kTwo{{"x", "y"}, {"u", "v"}, {"theta", "phi"}, {"s", "t"}};
const std::vector<Names> kThree{{"x", "y", "z"}};

// The one symbol besides the constants, or any name when there is none.
auto single_symbol(std::span<const Expr> parts, std::initializer_list<std::string_view> constants = {"pi", "e"}) -> std::optional<std::string> {
    std::set<std::string> symbols;
    for (const Expr& part : parts) {
        if (part.size() > kMaxSize) {
            return std::nullopt;
        }
        collect_symbols(part, symbols);
    }
    for (const std::string_view c : constants) {
        symbols.erase(std::string{c});
    }
    return symbols.size() > 1 ? std::nullopt : std::optional{symbols.empty() ? std::string{"x"} : *symbols.begin()};
}

// Ready for many points. A function that is not known has no value anywhere.
auto ready(const Expr& e, const Names& names) -> AtPoint {
    return compile_double(e, names).value_or([](std::span<const double>) { return kNone; });
}
auto all_ready(std::span<const Expr> parts, const Names& names) -> std::vector<AtPoint> {
    std::vector<AtPoint> out;
    std::ranges::transform(parts, std::back_inserter(out), [&](const Expr& e) { return ready(e, names); });
    return out;
}
auto three_expressions(const Value& v) -> std::optional<std::vector<Expr>> {
    auto out = Conversion<std::vector<Expr>>::from(v);
    return out && out->size() == 3 ? std::move(out) : std::nullopt;
}
auto space_point(const std::vector<AtPoint>& parts, std::span<const double> at) -> Vec3 {
    return {parts.at(0)(at), parts.at(1)(at), parts.at(2)(at)};
}
auto known_everywhere(const Expr& e, const Names& names) -> bool { return compile_double(e, names).has_value(); }

auto complex_value(const Expr& e, const std::string& name, Complex at) -> Complex {
    return eval_complex(e, ComplexBindings{{name, at}}).value_or(Complex{kNone, kNone});
}

// --- Conditions ----------------------------------------------------------------------------------------------------

struct Comparison {
    std::vector<Expr> sides;
    std::vector<std::string> signs;  // one less
};
// A comparison, or several conditions of which all or any hold.
struct Condition {
    enum class Kind : std::uint8_t { compare, all, any };
    Kind kind{Kind::compare};
    Comparison comparison;
    std::vector<Condition> parts;
};

auto split_words(std::string_view text, std::string_view word) -> std::vector<std::string_view> {
    std::vector<std::string_view> out;
    int depth = 0;
    std::size_t begin = 0;
    for (std::size_t i = 0; i < text.size(); ++i) {
        depth += text[i] == '(' ? 1 : text[i] == ')' ? -1 : 0;
        if (depth == 0 && text.substr(i).starts_with(word)) {
            out.push_back(text.substr(begin, i - begin));
            i += word.size() - 1;
            begin = i + 1;
        }
    }
    out.push_back(text.substr(begin));
    return out;
}

auto read_comparison(std::string_view text) -> std::optional<Comparison> {
    Comparison out;
    while (true) {
        const auto at = text.find_first_of("<>");
        const auto side = parse(text.substr(0, at));
        if (!side) {
            return std::nullopt;
        }
        out.sides.push_back(*side);
        if (at == std::string_view::npos) {
            break;
        }
        const bool equal = text.substr(at + 1).starts_with('=');
        out.signs.push_back(std::string{text.substr(at, equal ? 2 : 1)});
        text.remove_prefix(at + (equal ? 2 : 1));
    }
    return out.signs.empty() ? std::nullopt : std::optional{std::move(out)};
}

// The text without spaces and brackets around the whole of it.
auto bare(std::string_view text) -> std::string_view {
    while (true) {
        text.remove_prefix(std::min(text.find_first_not_of(' '), text.size()));
        text = text.substr(0, text.find_last_not_of(' ') + 1);
        int depth = 0;
        std::size_t closed = 0;  // where the first bracket ends
        for (std::size_t i = 0; i < text.size() && closed == 0; ++i) {
            depth += text[i] == '(' ? 1 : text[i] == ')' ? -1 : 0;
            closed = depth == 0 ? i : 0;
        }
        if (!text.starts_with('(') || closed + 1 != text.size()) {
            return text;
        }
        text = text.substr(1, text.size() - 2);
    }
}

auto read_text(std::string_view source, int depth) -> std::optional<Condition> {
    const std::string_view text = bare(source);
    if (depth > 30) {
        return std::nullopt;
    }
    for (const auto& [word, kind] : {std::pair{std::string_view{" or "}, Condition::Kind::any}, std::pair{std::string_view{" and "}, Condition::Kind::all}}) {
        const auto parts = split_words(text, word);
        if (parts.size() == 1) {
            continue;
        }
        Condition out{kind, {}, {}};
        for (const std::string_view part : parts) {
            auto one = read_text(part, depth + 1);
            if (!one) {
                return std::nullopt;
            }
            out.parts.push_back(std::move(*one));
        }
        return out;
    }
    return read_comparison(text).transform([](Comparison c) { return Condition{Condition::Kind::compare, std::move(c), {}}; });
}

auto read_condition(const Value& v) -> std::optional<Condition> {
    if (const auto e = v.get<Expr>()) {
        return Condition{Condition::Kind::compare, {{*e, Expr::integer(0)}, {">"}}, {}};
    }
    const auto text = v.get<std::string>();
    return text && text->size() <= 4000 ? read_text(*text, 0) : std::nullopt;
}
// The sides of all comparisons in their order.
auto sides_of(const Condition& c) -> std::vector<Expr> {
    std::vector<Expr> out = c.comparison.sides;
    for (const Condition& part : c.parts) {
        out.append_range(sides_of(part));
    }
    return out;
}

auto compares(double a, const std::string& sign, double b) -> bool {
    return sign == "<" ? a < b : sign == "<=" ? a <= b : sign == ">" ? a > b : a >= b;
}
// `value` gives the sides in their order, `next` counts them.
auto holds(const Condition& c, const std::function<double(std::size_t)>& value, std::size_t& next) -> bool {
    if (c.kind == Condition::Kind::compare) {
        double left = value(next++);
        bool all = true;
        for (const std::string& sign : c.comparison.signs) {
            const double right = value(next++);
            all = all && compares(left, sign, right);
            left = right;
        }
        return all;
    }
    std::size_t held = 0;
    for (const Condition& part : c.parts) {
        held += holds(part, value, next) ? 1 : 0;  // each is asked, so that the count goes on
    }
    return c.kind == Condition::Kind::all ? held == c.parts.size() : held > 0;
}

auto real_condition(const Value& v, std::span<const Names> choices) -> std::optional<std::function<bool(std::span<const double>)>> {
    auto condition = read_condition(v);
    if (!condition) {
        return std::nullopt;
    }
    const std::vector<Expr> sides = sides_of(*condition);
    const auto names = variables_of(sides, choices);
    if (!names || !std::ranges::all_of(sides, [&](const Expr& e) { return known_everywhere(e, *names); })) {
        return std::nullopt;
    }
    return [c = std::move(*condition), parts = all_ready(sides, *names)](std::span<const double> at) {
        std::size_t next = 0;
        return holds(c, [&](std::size_t i) { return parts.at(i)(at); }, next);
    };
}

// The rows, all of one length, when there is a number in each place.
auto real_rows(const Value& v) -> std::optional<std::vector<std::vector<double>>> {
    auto rows = Conversion<std::vector<std::vector<double>>>::from(v);
    const bool good = rows && std::ranges::all_of(*rows, [&](const auto& r) { return r.size() == rows->front().size(); });
    return good ? std::move(rows) : std::nullopt;
}

template <class T>
auto member_of(const Value& v, std::string_view name) -> std::optional<T> {
    const auto named = v.get<NamedArguments>();
    const auto fields = named ? std::optional{named->fields} : v.get<Record>();
    if (!fields) {
        return std::nullopt;
    }
    const auto found = std::ranges::find(*fields, name, &Field::name);
    return found == fields->end() ? std::nullopt : Conversion<T>::from(found->value);
}
// Whether a record has only these members.
auto only(const Value& v, std::initializer_list<std::string_view> names) -> bool {
    const auto fields = v.get<Record>();
    return fields && std::ranges::all_of(*fields, [&](const Field& f) { return std::ranges::contains(names, std::string_view{f.name}); });
}
auto has(const Value& v, std::string_view name) -> bool {
    const auto fields = v.get<Record>();
    return fields && std::ranges::contains(*fields, name, &Field::name);
}

}  // namespace

// --- Functions -------------------------------------------------------------------------------------------------------

auto Conversion<std::function<double(double)>>::from(const Value& v) -> std::optional<std::function<double(double)>> {
    const auto e = as_expression(v);
    const auto name = e ? single_symbol(std::array{*e}) : std::nullopt;
    if (!name) {
        return std::nullopt;
    }
    return [f = ready(*e, {*name})](double x) { return f(std::array{x}); };
}

namespace {

// A table of values as nimblecas.plot and nimblecas.space_plot give it.
auto grid_of(const Value& v) -> std::optional<plot::Grid> {
    const auto number = [&](std::string_view name) { return member_of<double>(v, name); };
    const auto x0 = number("x0");
    const auto x1 = number("x1");
    const auto y0 = number("y0");
    const auto y1 = number("y1");
    const auto columns = member_of<std::size_t>(v, "columns");
    const auto rows = member_of<std::size_t>(v, "rows");
    auto values = member_of<std::vector<double>>(v, "values");
    return x0 && x1 && y0 && y1 && columns && rows && values ? std::optional{plot::Grid{*x0, *x1, *y0, *y1, *columns, *rows, std::move(*values)}} : std::nullopt;
}
auto place_of(const Value& v) -> std::optional<Vec3> {
    if (const auto list = Conversion<std::array<double, 3>>::from(v)) {
        return Vec3{list->at(0), list->at(1), list->at(2)};
    }
    const auto x = member_of<double>(v, "x");
    const auto y = member_of<double>(v, "y");
    const auto z = member_of<double>(v, "z");
    return x && y && z ? std::optional{Vec3{*x, *y, *z}} : std::nullopt;
}
auto box_of(const Value& v) -> std::optional<space_plot::Box3> {
    const auto list = Conversion<std::array<Value, 2>>::from(v);
    const auto lo = list ? std::optional{list->at(0)} : member_of<Value>(v, "lo");
    const auto hi = list ? std::optional{list->at(1)} : member_of<Value>(v, "hi");
    const auto low = lo ? place_of(*lo) : std::nullopt;
    const auto high = hi ? place_of(*hi) : std::nullopt;
    return low && high ? std::optional{space_plot::Box3{*low, *high}} : std::nullopt;
}

template <class T>
auto kept(Result<T> r) -> std::optional<T> {
    return r ? std::optional<T>{std::move(*r)} : std::nullopt;
}

}  // namespace

auto Conversion<std::function<double(double, double)>>::from(const Value& v) -> std::optional<std::function<double(double, double)>> {
    if (const auto grid = grid_of(v)) {
        return kept(field_plots::sampled_field2(*grid));
    }
    const auto e = as_expression(v);
    const auto names = e ? variables_of(std::array{*e}, kTwo) : std::nullopt;
    if (!names) {
        return std::nullopt;
    }
    return [f = ready(*e, *names)](double x, double y) { return f(std::array{x, y}); };
}

auto Conversion<space_plot::Scalar3>::from(const Value& v) -> std::optional<space_plot::Scalar3> {
    const auto box = member_of<Value>(v, "box").and_then(box_of);
    const auto counts = member_of<std::array<std::size_t, 3>>(v, "counts");
    if (auto values = member_of<std::vector<double>>(v, "values"); values && box && counts) {
        space_plot::Volume volume{*box, *counts, std::move(*values)};
        const auto& [nx, ny, nz] = volume.counts;
        const bool good = nx >= 2 && ny >= 2 && nz >= 2 && nx <= space_plot::kMaxVolumePoints / ny && nx * ny <= space_plot::kMaxVolumePoints / nz &&
                          volume.values.size() == nx * ny * nz;
        return good ? std::optional<space_plot::Scalar3>{[volume = std::move(volume)](Vec3 p) { return volume.between(p); }} : std::nullopt;
    }
    const auto e = as_expression(v);
    const auto names = e ? variables_of(std::array{*e}, kThree) : std::nullopt;
    if (!names) {
        return std::nullopt;
    }
    return [f = ready(*e, *names)](Vec3 p) { return f(std::array{p.x, p.y, p.z}); };
}

auto Conversion<space_plot::VectorField3>::from(const Value& v) -> std::optional<space_plot::VectorField3> {
    const auto box = member_of<Value>(v, "box").and_then(box_of);
    const auto counts = member_of<std::array<std::size_t, 3>>(v, "counts");
    if (const auto given = member_of<std::vector<Value>>(v, "vectors"); given && box && counts) {
        std::vector<Vec3> vectors;
        for (const Value& one : *given) {
            const auto p = place_of(one);
            if (!p) {
                return std::nullopt;
            }
            vectors.push_back(*p);
        }
        return kept(space_plot::sampled_field(*box, *counts, vectors));
    }
    const auto parts = three_expressions(v);
    const auto names = parts ? variables_of(*parts, kThree) : std::nullopt;
    if (!names) {
        return std::nullopt;
    }
    return [f = all_ready(*parts, *names)](Vec3 p) { return space_point(f, std::array{p.x, p.y, p.z}); };
}

auto Conversion<space_plot::Curve3>::from(const Value& v) -> std::optional<space_plot::Curve3> {
    const auto parts = three_expressions(v);
    const auto name = parts ? single_symbol(*parts) : std::nullopt;
    if (!name) {
        return std::nullopt;
    }
    return [f = all_ready(*parts, {*name})](double t) { return space_point(f, std::array{t}); };
}

auto Conversion<space_plot::Patch3>::from(const Value& v) -> std::optional<space_plot::Patch3> {
    const auto parts = three_expressions(v);
    const auto names = parts ? variables_of(*parts, kTwo) : std::nullopt;
    if (!names) {
        return std::nullopt;
    }
    return [f = all_ready(*parts, *names)](double a, double b) { return space_point(f, std::array{a, b}); };
}

auto Conversion<std::function<Complex(Complex)>>::from(const Value& v) -> std::optional<std::function<Complex(Complex)>> {
    const auto e = as_expression(v);
    if (!e || !variables_of(std::array{*e}, std::vector<Names>{{"z"}}, {"i", "pi", "e"})) {
        return std::nullopt;
    }
    return [e = *e](Complex z) { return complex_value(e, "z", z); };
}

auto Conversion<std::function<Complex(double)>>::from(const Value& v) -> std::optional<std::function<Complex(double)>> {
    const auto e = as_expression(v);
    const auto name = e ? single_symbol(std::array{*e}, {"i", "pi", "e"}) : std::nullopt;
    if (!name) {
        return std::nullopt;
    }
    return [e = *e, name = *name](double x) { return complex_value(e, name, Complex{x, 0.0}); };
}

auto Conversion<std::function<bool(double, double)>>::from(const Value& v) -> std::optional<std::function<bool(double, double)>> {
    return real_condition(v, kTwo).transform([](auto f) -> std::function<bool(double, double)> {
        return [f = std::move(f)](double x, double y) { return f(std::array{x, y}); };
    });
}
auto Conversion<std::function<bool(Vec3)>>::from(const Value& v) -> std::optional<std::function<bool(Vec3)>> {
    return real_condition(v, kThree).transform([](auto f) -> std::function<bool(Vec3)> {
        return [f = std::move(f)](Vec3 p) { return f(std::array{p.x, p.y, p.z}); };
    });
}
auto Conversion<std::function<bool(Complex)>>::from(const Value& v) -> std::optional<std::function<bool(Complex)>> {
    auto condition = read_condition(v);
    if (!condition) {
        return std::nullopt;
    }
    std::vector<Expr> sides = sides_of(*condition);
    if (!variables_of(sides, std::vector<Names>{{"z"}}, {"i", "pi", "e"})) {
        return std::nullopt;
    }
    return [c = std::move(*condition), sides = std::move(sides)](Complex z) {
        // A side that is not real is not comparable.
        std::size_t next = 0;
        return holds(c, [&](std::size_t i) {
            const Complex w = complex_value(sides.at(i), "z", z);
            return w.imag() == 0.0 ? w.real() : kNone;
        }, next);
    };
}

// --- Intervals ---------------------------------------------------------------------------------------------------------

auto Conversion<charts::Interval>::from(const Value& v) -> std::optional<charts::Interval> {
    const auto end = [](const Value& one) -> std::optional<double> {
        const auto e = one.get<Expr>();
        const std::string text = e ? e->to_string() : std::string{};
        constexpr double none = std::numeric_limits<double>::infinity();
        return text == "infinity" ? std::optional{none} : text == "(-1 * infinity)" ? std::optional{-none} : as_double(one);
    };
    charts::Interval out;
    const auto list = v.get<List>().value_or(List{});
    const bool listed = list.size() == 2 || list.size() == 4;
    if (!listed && !only(v, {"low", "high", "with_low", "with_high"})) {
        return std::nullopt;
    }
    const auto low = listed ? end(list.at(0)) : member_of<Value>(v, "low").and_then(end);
    const auto high = listed ? end(list.at(1)) : member_of<Value>(v, "high").and_then(end);
    const auto flag = [&](std::size_t i, std::string_view name) -> std::optional<bool> {
        return list.size() == 4 ? list.at(i).get<bool>() : has(v, name) ? member_of<bool>(v, name) : std::optional{true};
    };
    const auto with_low = flag(2, "with_low");
    const auto with_high = flag(3, "with_high");
    if (!low || !high || !with_low || !with_high) {
        return std::nullopt;
    }
    return charts::Interval{*low, *high, *with_low && std::isfinite(*low), *with_high && std::isfinite(*high)};
}
auto Conversion<charts::Interval>::to(const charts::Interval& x) -> Value {
    const auto end = [](double v) {
        return std::isfinite(v) ? Value{v} : v > 0.0 ? Value{Expr::symbol("infinity")} : Value{Expr::product({Expr::integer(-1), Expr::symbol("infinity")})};
    };
    return Value{List{end(x.low), end(x.high), Value{x.with_low}, Value{x.with_high}}};
}

// --- Colours -----------------------------------------------------------------------------------------------------------

auto Conversion<graphics::Color>::from(const Value& v) -> std::optional<graphics::Color> {
    if (const auto parts = Conversion<std::vector<std::uint8_t>>::from(v)) {
        if (parts->size() != 3 && parts->size() != 4) {
            return std::nullopt;
        }
        return graphics::Color{parts->at(0), parts->at(1), parts->at(2), parts->size() == 4 ? parts->at(3) : std::uint8_t{255}};
    }
    static const std::map<std::string, std::uint32_t, std::less<>> names{
        {"black", 0x000000},  {"white", 0xffffff},  {"red", 0xd62728},    {"green", 0x2ca02c},   {"blue", 0x1f77b4},   {"orange", 0xff7f0e},
        {"purple", 0x9467bd}, {"brown", 0x8c564b},  {"pink", 0xe377c2},   {"gray", 0x7f7f7f},    {"grey", 0x7f7f7f},   {"olive", 0xbcbd22},
        {"cyan", 0x17becf},   {"yellow", 0xf0c808}, {"magenta", 0xcc2a8b}, {"navy", 0x1b2a5c},   {"teal", 0x008080},   {"gold", 0xd4a017},
        {"silver", 0xc0c0c0}, {"lightblue", 0x9ecae9}, {"lightgray", 0xd3d3d3}, {"lightgrey", 0xd3d3d3}, {"darkred", 0x8b0000}, {"darkgreen", 0x006400}};
    const auto opaque = [](std::uint32_t rgb) {
        const auto part = [rgb](int shift) { return static_cast<std::uint8_t>((rgb >> shift) & 0xffU); };
        return graphics::Color{part(16), part(8), part(0), 255};
    };
    const auto text = Conversion<std::string>::from(v);
    if (!text) {
        return std::nullopt;
    }
    if (const auto found = names.find(*text); found != names.end()) {
        return opaque(found->second);
    }
    if (text->size() != 7 || text->front() != '#') {
        return std::nullopt;
    }
    std::uint32_t rgb = 0;
    for (const char c : *text | std::views::drop(1)) {
        constexpr std::string_view digits = "0123456789abcdef";
        const char low = c >= 'A' && c <= 'F' ? static_cast<char>(c - 'A' + 'a') : c;
        const auto digit = digits.find(low);
        if (digit == std::string_view::npos) {
            return std::nullopt;
        }
        rgb = rgb * 16U + static_cast<std::uint32_t>(digit);
    }
    return opaque(rgb);
}
auto Conversion<graphics::Color>::to(const graphics::Color& x) -> Value {
    return Conversion<std::vector<int>>::to({x.r, x.g, x.b, x.a});
}

// --- Graphs -----------------------------------------------------------------------------------------------------------

namespace {

// "directed n=3 {0-1:5, 1-2:1}"
auto graph_from_text(std::string_view text) -> std::optional<Graph> {
    const bool directed = text.starts_with("directed ");
    if (!directed && !text.starts_with("undirected ")) {
        return std::nullopt;
    }
    const auto take = [&](std::string_view expected) {
        const bool there = text.starts_with(expected);
        text.remove_prefix(there ? expected.size() : 0);
        return there;
    };
    const auto number = [&]<class T>(T& out) {
        const auto read = parse_number(text, out);
        text.remove_prefix(read.ec == std::errc{} ? read.length : 0);
        return read.ec == std::errc{};
    };
    std::size_t vertices = 0;
    if (!take(directed ? "directed n=" : "undirected n=") || !number(vertices) || !take(" {")) {
        return std::nullopt;
    }
    std::vector<Edge> edges;
    while (!take("}")) {
        Edge e;
        if ((!edges.empty() && !take(", ")) || !number(e.from) || !take("-") || !number(e.to) || !take(":") || !number(e.weight)) {
            return std::nullopt;
        }
        edges.push_back(e);
    }
    const auto out = text.empty() ? Graph::make(vertices, std::move(edges), directed ? Directedness::directed : Directedness::undirected)
                                  : make_error<Graph>(MathError::syntax_error);
    return out ? std::optional{*out} : std::nullopt;
}

auto graph_from_weights(const std::vector<std::vector<std::int64_t>>& rows) -> std::optional<Graph> {
    const std::size_t n = rows.size();
    if (n > 2000 || !std::ranges::all_of(rows, [n](const auto& r) { return r.size() == n; })) {
        return std::nullopt;
    }
    bool symmetric = true;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            symmetric = symmetric && rows.at(i).at(j) == rows.at(j).at(i);
        }
    }
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = symmetric ? i : 0; j < n; ++j) {
            if (rows.at(i).at(j) != 0) {
                edges.push_back({i, j, rows.at(i).at(j)});
            }
        }
    }
    const auto out = Graph::make(n, std::move(edges), symmetric ? Directedness::undirected : Directedness::directed);
    return out ? std::optional{*out} : std::nullopt;
}

}  // namespace

auto Conversion<Graph>::from(const Value& v) -> std::optional<Graph> {
    if (const auto text = v.get<std::string>()) {
        return graph_from_text(*text);
    }
    if (const auto rows = Conversion<std::vector<std::vector<std::int64_t>>>::from(v)) {
        return graph_from_weights(*rows);
    }
    const auto lines = member_of<std::vector<std::vector<std::int64_t>>>(v, "edges");
    if (!lines || !only(v, {"edges", "vertices", "directed"})) {
        return std::nullopt;
    }
    std::vector<Edge> edges;
    std::size_t largest = 0;
    for (const auto& line : *lines) {
        if ((line.size() != 2 && line.size() != 3) || line.at(0) < 0 || line.at(1) < 0) {
            return std::nullopt;
        }
        const Edge e{static_cast<std::size_t>(line.at(0)), static_cast<std::size_t>(line.at(1)), line.size() == 3 ? line.at(2) : 1};
        largest = std::max({largest, e.from + 1, e.to + 1});
        edges.push_back(e);
    }
    const auto vertices = member_of<std::size_t>(v, "vertices");
    const auto directed = member_of<bool>(v, "directed");
    if ((has(v, "vertices") && !vertices) || (has(v, "directed") && !directed)) {
        return std::nullopt;
    }
    const auto out = Graph::make(vertices.value_or(largest), std::move(edges), directed.value_or(false) ? Directedness::directed : Directedness::undirected);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<Graph>::to(const Graph& x) -> Value { return Value{x.to_string()}; }

// --- Quantities, matrices, systems ---------------------------------------------------------------------------------------

auto Conversion<units::Quantity>::from(const Value& v) -> std::optional<units::Quantity> {
    const auto number = exact_number(v);
    const auto text = number ? std::optional{number->to_string()} : Conversion<std::string>::from(v);
    if (!text || text->size() > 1000) {
        return std::nullopt;
    }
    const auto out = units::UnitTable::standard().parse_quantity(*text);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<units::Quantity>::to(const units::Quantity& x) -> Value { return Value{quantities::quantity_text(x)}; }

auto Conversion<units::Unit>::from(const Value& v) -> std::optional<units::Unit> {
    const auto text = Conversion<std::string>::from(v);
    if (!text || text->size() > 1000) {
        return std::nullopt;
    }
    const auto out = units::UnitTable::standard().parse(*text);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<units::Unit>::to(const units::Unit& x) -> Value { return Value{x.to_string()}; }

auto Conversion<RealMatrix>::from(const Value& v) -> std::optional<RealMatrix> {
    const auto rows = real_rows(v);
    const auto out = rows ? RealMatrix::from_rows(*rows) : make_error<RealMatrix>(MathError::domain_error);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<RealMatrix>::to(const RealMatrix& x) -> Value {
    std::vector<std::vector<double>> rows;
    for (std::size_t i = 0; i < x.rows(); ++i) {
        rows.emplace_back(std::from_range, x.row(i));
    }
    return Conversion<std::vector<std::vector<double>>>::to(rows);
}

auto Conversion<lti::RealMatrix>::from(const Value& v) -> std::optional<lti::RealMatrix> {
    const auto rows = real_rows(v);
    const auto out = rows ? lti::from_rows(*rows) : make_error<lti::RealMatrix>(MathError::domain_error);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<lti::RealMatrix>::to(const lti::RealMatrix& x) -> Value {
    std::vector<std::vector<double>> rows;
    for (std::size_t i = 0; i < x.rows; ++i) {
        rows.emplace_back();
        for (std::size_t j = 0; j < x.cols; ++j) {
            rows.back().push_back(x.at(i, j));
        }
    }
    return Conversion<std::vector<std::vector<double>>>::to(rows);
}

auto Conversion<lti::TransferFunction>::from(const Value& v) -> std::optional<lti::TransferFunction> {
    const auto kept = [](const Result<lti::TransferFunction>& g) { return g ? std::optional{*g} : std::nullopt; };
    if (only(v, {"num", "den", "dt", "delay"})) {
        const auto num = member_of<std::vector<double>>(v, "num");
        const auto den = member_of<std::vector<double>>(v, "den");
        const auto dt = has(v, "dt") ? member_of<double>(v, "dt") : std::optional{0.0};
        const auto delay = has(v, "delay") ? member_of<double>(v, "delay") : std::optional{0.0};
        return num && den && dt && delay ? kept(lti::make_transfer(*num, *den, *dt, *delay)) : std::nullopt;
    }
    const auto e = as_expression(v);
    const auto name = e ? single_symbol(std::array{*e}, {}) : std::nullopt;
    if (!name || (*name != "s" && *name != "x")) {  // x stands for a constant, which has no symbol
        return std::nullopt;
    }
    std::set<std::string> symbols;
    collect_symbols(*e, symbols);
    if (symbols.contains("x")) {
        return std::nullopt;
    }
    const auto polynomial = [](const Expr& part) {
        return polynomial_terms(part, std::array{std::string{"s"}}).and_then([](const PolynomialTerms& terms) {
            return try_fold(terms, std::vector<double>{0.0}, [](std::vector<double> out, const auto& term) {
                return eval_double(term.second, std::unordered_map<std::string, double>{}).transform([&](double c) {
                    const std::size_t power = term.first.front();
                    out.resize(std::max(out.size(), power + 1), 0.0);
                    out.at(power) = c;
                    return std::move(out);
                });
            });
        });
    };
    return kept(rational_form(*e).and_then([&](const RationalForm& f) {
        return zip_results(polynomial(f.numerator), polynomial(f.denominator)).and_then(unpacked([](std::vector<double> num, std::vector<double> den) {
            return lti::make_transfer(std::move(num), std::move(den));
        }));
    }));
}
auto Conversion<lti::TransferFunction>::to(const lti::TransferFunction& x) -> Value {
    const auto list = [](const std::vector<double>& c) { return Conversion<std::vector<double>>::to(c); };
    return Value{Record{{"num", list(x.num)}, {"den", list(x.den)}, {"dt", Value{x.dt}}, {"delay", Value{x.delay}}}};
}

auto Conversion<finance::Date>::from(const Value& v) -> std::optional<finance::Date> {
    std::array<int, 3> parts{};
    if (const auto text = v.get<std::string>()) {
        std::string_view rest = *text;
        for (int& part : parts) {
            const auto read = parse_number(rest, part);
            if (read.ec != std::errc{} || part < 0) {
                return std::nullopt;
            }
            rest.remove_prefix(read.length);
            if (std::addressof(part) != std::addressof(parts.back())) {
                if (!rest.starts_with('-')) {
                    return std::nullopt;
                }
                rest.remove_prefix(1);
            }
        }
        if (!rest.empty()) {
            return std::nullopt;
        }
    } else if (const auto list = Conversion<std::array<int, 3>>::from(v)) {
        parts = *list;
    } else {
        return std::nullopt;
    }
    const auto out = finance::Date::of(parts[0], parts[1], parts[2]);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<finance::Date>::to(const finance::Date& x) -> Value {
    const auto [year, month, day] = x.ymd();
    return Value{std::format("{:04}-{:02}-{:02}", year, month, day)};
}

// --- Tensors --------------------------------------------------------------------------------------------------------------

namespace {

// The entries of lists nested to a depth, each with `width` items, row by row.
auto nested_entries(const Value& v, std::size_t depth, std::size_t width, std::vector<Expr>& out) -> bool {
    if (depth == 0) {
        const auto e = as_expression(v);
        if (e) {
            out.push_back(*e);
        }
        return e.has_value();
    }
    const auto items = v.get<List>();
    return items && items->size() == width &&
           std::ranges::all_of(*items, [&](const Value& item) { return nested_entries(item, depth - 1, width, out); });
}

}  // namespace

auto Conversion<Tensor>::from(const Value& v) -> std::optional<Tensor> {
    const auto coordinates = member_of<std::vector<std::string>>(v, "coordinates");
    const auto positions = member_of<std::vector<std::string>>(v, "positions");
    const auto components = member_of<Value>(v, "components");
    if (!coordinates || !positions || !components || !only(v, {"coordinates", "positions", "components"}) || positions->size() > kMaxTensorRank ||
        !std::ranges::all_of(*positions, [](const std::string& p) { return p == "up" || p == "down"; })) {
        return std::nullopt;
    }
    std::vector<Expr> entries;
    if (!nested_entries(*components, positions->size(), coordinates->size(), entries)) {
        auto flat = Conversion<std::vector<Expr>>::from(*components);
        if (!flat) {
            return std::nullopt;
        }
        entries = std::move(*flat);
    }
    std::vector<Position> places;
    std::ranges::transform(*positions, std::back_inserter(places), [](const std::string& p) { return p == "up" ? Position::up : Position::down; });
    const auto out = Tensor::make(*coordinates, std::move(places), std::move(entries));
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<Tensor>::to(const Tensor& x) -> Value {
    List positions;
    for (const Position p : x.positions()) {
        positions.push_back(Value{std::string{p == Position::up ? "up" : "down"}});
    }
    // From one list to lists in lists, the last index first.
    List level;
    for (const Expr& e : x.components()) {
        level.push_back(Conversion<Expr>::to(e));
    }
    for (std::size_t depth = 1; depth < x.rank(); ++depth) {
        List wider;
        for (std::size_t i = 0; i < level.size(); ++i) {
            if (i % x.dimension() == 0) {
                wider.push_back(Value{List{}});
            }
            List row = wider.back().get<List>().value_or(List{});
            row.push_back(level.at(i));
            wider.back() = Value{std::move(row)};
        }
        level = std::move(wider);
    }
    const Value components = x.rank() == 0 ? level.front() : Value{std::move(level)};
    return Value{Record{{"coordinates", Conversion<std::vector<std::string>>::to(x.coords())}, {"positions", Value{std::move(positions)}}, {"components", components}}};
}

// --- Solids ---------------------------------------------------------------------------------------------------------------

namespace {

constexpr auto kSolids = std::to_array<std::pair<std::string_view, geometry::UniformSolid>>(
    {{"tetrahedron", geometry::UniformSolid::tetrahedron},
     {"cube", geometry::UniformSolid::cube},
     {"octahedron", geometry::UniformSolid::octahedron},
     {"dodecahedron", geometry::UniformSolid::dodecahedron},
     {"icosahedron", geometry::UniformSolid::icosahedron},
     {"truncated_tetrahedron", geometry::UniformSolid::truncated_tetrahedron},
     {"cuboctahedron", geometry::UniformSolid::cuboctahedron},
     {"truncated_cube", geometry::UniformSolid::truncated_cube},
     {"truncated_octahedron", geometry::UniformSolid::truncated_octahedron},
     {"rhombicuboctahedron", geometry::UniformSolid::rhombicuboctahedron},
     {"truncated_cuboctahedron", geometry::UniformSolid::truncated_cuboctahedron},
     {"icosidodecahedron", geometry::UniformSolid::icosidodecahedron},
     {"truncated_dodecahedron", geometry::UniformSolid::truncated_dodecahedron},
     {"truncated_icosahedron", geometry::UniformSolid::truncated_icosahedron},
     {"rhombicosidodecahedron", geometry::UniformSolid::rhombicosidodecahedron},
     {"truncated_icosidodecahedron", geometry::UniformSolid::truncated_icosidodecahedron}});

// A sum of square roots from an expression such as 1/2 + sqrt(5)/2.
auto root_sum_of(const Expr& e, int depth) -> std::optional<RootSum> {
    const auto kept = [](const Result<RootSum>& r) { return r ? std::optional{*r} : std::nullopt; };
    const auto exact = exact_number(Conversion<Expr>::to(e));
    if (exact) {
        return RootSum::from_rational(*exact);
    }
    if (depth > 20) {
        return std::nullopt;
    }
    const auto folded = [&](const std::vector<Expr>& parts, RootSum start, const auto& join) -> std::optional<RootSum> {
        for (const Expr& part : parts) {
            const auto one = root_sum_of(part, depth + 1);
            if (!one) {
                return std::nullopt;
            }
            start = join(start, *one);
        }
        return start;
    };
    return std::visit(
        [&]<class T>(const T& n) -> std::optional<RootSum> {
            if constexpr (std::same_as<T, AddNode>) {
                return folded(n.terms, RootSum{}, [](const RootSum& a, const RootSum& b) { return a.add(b); });
            } else if constexpr (std::same_as<T, MulNode>) {
                return folded(n.factors, RootSum::from_int(1), [](const RootSum& a, const RootSum& b) { return a.multiply(b); });
            } else if constexpr (std::same_as<T, PowerNode>) {
                const auto base = root_sum_of(n.base, depth + 1);
                const auto exponent = exact_number(Conversion<Expr>::to(n.exponent));
                if (!base || !exponent) {
                    return std::nullopt;
                }
                const std::string power = exponent->to_string();
                const auto rational = base->rational();
                return power == "-1"                ? kept(base->reciprocal())
                       : power == "2"               ? std::optional{base->multiply(*base)}
                       : power == "1/2" && rational ? kept(RootSum::root_of(*rational))
                                                    : std::nullopt;
            } else if constexpr (std::same_as<T, FunctionNode>) {
                const auto inner = n.name == "sqrt" && n.args.size() == 1 ? root_sum_of(n.args.front(), depth + 1) : std::nullopt;
                const auto rational = inner ? inner->rational() : std::nullopt;
                return rational ? kept(RootSum::root_of(*rational)) : std::nullopt;
            } else {
                return std::nullopt;
            }
        },
        e.node().value);
}

}  // namespace

auto Conversion<RootSum>::from(const Value& v) -> std::optional<RootSum> {
    if (const auto exact = exact_number(v)) {
        return RootSum::from_rational(*exact);
    }
    const auto text = v.get<std::string>();
    const auto e = text && text->size() < 2000 ? parse(*text) : make_error<Expr>(MathError::syntax_error);
    const auto given = e ? std::optional{*e} : v.get<Expr>();
    return given && given->size() <= kMaxSize ? root_sum_of(*given, 0) : std::nullopt;
}
auto Conversion<RootSum>::to(const RootSum& x) -> Value {
    return x.rational().transform([](const BigRational& q) { return to_value(q); }).value_or(Value{x.to_string()});
}

auto Conversion<geometry::Polyhedron>::from(const Value& v) -> std::optional<geometry::Polyhedron> {
    if (const auto kind = enumerator_from(v, kSolids)) {
        const auto out = geometry::uniform_solid(*kind);
        return out ? std::optional{*out} : std::nullopt;
    }
    using Corner = std::array<RootSum, 3>;
    const auto corners = member_of<std::vector<Value>>(v, "corners");
    auto faces = member_of<std::vector<std::vector<std::size_t>>>(v, "faces");
    if (!corners || !faces || !only(v, {"corners", "faces"})) {
        return std::nullopt;
    }
    geometry::Polyhedron out;
    for (const Value& c : *corners) {
        if (const auto listed = Conversion<Corner>::from(c)) {
            const auto& [x, y, z] = *listed;
            out.corners.push_back({x, y, z});
            continue;
        }
        const auto x = member_of<RootSum>(c, "x");
        const auto y = member_of<RootSum>(c, "y");
        const auto z = member_of<RootSum>(c, "z");
        if (!x || !y || !z) {
            return std::nullopt;
        }
        out.corners.push_back({*x, *y, *z});
    }
    const bool good = std::ranges::all_of(*faces | std::views::join, [&](std::size_t k) { return k < out.corners.size(); });
    out.faces = std::move(*faces);
    return good ? std::optional{std::move(out)} : std::nullopt;
}
auto Conversion<geometry::Polyhedron>::to(const geometry::Polyhedron& x) -> Value {
    List corners;
    for (const auto& c : x.corners) {
        corners.push_back(Value{List{Conversion<RootSum>::to(c.x), Conversion<RootSum>::to(c.y), Conversion<RootSum>::to(c.z)}});
    }
    return Value{Record{{"corners", Value{std::move(corners)}}, {"faces", Conversion<std::vector<std::vector<std::size_t>>>::to(x.faces)}}};
}

}  // namespace nimblecas
