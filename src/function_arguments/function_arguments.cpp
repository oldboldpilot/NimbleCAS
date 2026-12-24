// Implementation of nimblecas.function_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.function_arguments;

import std;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.complex_expressions;
import nimblecas.reader;
import nimblecas.library;
import nimblecas.library.symbolic;
import nimblecas.plot;
import nimblecas.field_plots;

namespace nimblecas {

namespace {

using Complex = std::complex<double>;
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
auto ready(const Expr& e, const Names& names) -> PointFunction {
    return compile_double(e, names).value_or([](std::span<const double>) { return kNone; });
}
auto all_ready(std::span<const Expr> parts, const Names& names) -> std::vector<PointFunction> {
    std::vector<PointFunction> out;
    std::ranges::transform(parts, std::back_inserter(out), [&](const Expr& e) { return ready(e, names); });
    return out;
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

// The names of one, two or three variables that have all symbols but the constants.
auto names_of(std::span<const Expr> parts, std::size_t variables) -> std::optional<std::vector<std::string>> {
    if (variables == 1) {
        return single_symbol(parts).transform([](std::string name) { return std::vector{std::move(name)}; });
    }
    if (variables != 2 && variables != 3) {
        return std::nullopt;
    }
    return variables_of(parts, variables == 2 ? kTwo : kThree).transform([](const Names& names) {
        return std::vector<std::string>(names.begin(), names.end());
    });
}
auto views(const std::vector<std::string>& names) -> Names { return {names.begin(), names.end()}; }

// A table of values as nimblecas.plot gives it.
auto grid_of(const Value& v) -> std::optional<plot::Grid> {
    const auto number = [&](std::string_view name) { return member_as<double>(v, name); };
    const auto x0 = number("x0");
    const auto x1 = number("x1");
    const auto y0 = number("y0");
    const auto y1 = number("y1");
    const auto columns = member_as<std::size_t>(v, "columns");
    const auto rows = member_as<std::size_t>(v, "rows");
    auto values = member_as<std::vector<double>>(v, "values");
    return x0 && x1 && y0 && y1 && columns && rows && values ? std::optional{plot::Grid{*x0, *x1, *y0, *y1, *columns, *rows, std::move(*values)}} : std::nullopt;
}

}  // namespace

auto point_functions(const Value& v, std::size_t count, std::size_t variables) -> std::optional<std::vector<PointFunction>> {
    const auto one = count == 1 ? as_expression(v) : std::nullopt;
    const auto parts = one ? std::optional{std::vector{*one}} : Conversion<std::vector<Expr>>::from(v);
    if (!parts || parts->size() != count || (count == 1 && !one)) {
        return std::nullopt;
    }
    return names_of(*parts, variables).transform([&](const std::vector<std::string>& names) { return all_ready(*parts, views(names)); });
}

auto point_condition(const Value& v, std::size_t variables) -> std::optional<std::function<bool(std::span<const double>)>> {
    auto condition = read_condition(v);
    if (!condition) {
        return std::nullopt;
    }
    const std::vector<Expr> sides = sides_of(*condition);
    const auto names = names_of(sides, variables);
    if (!names || !std::ranges::all_of(sides, [&](const Expr& e) { return known_everywhere(e, views(*names)); })) {
        return std::nullopt;
    }
    return [c = std::move(*condition), parts = all_ready(sides, views(*names))](std::span<const double> at) {
        std::size_t next = 0;
        return holds(c, [&](std::size_t i) { return parts.at(i)(at); }, next);
    };
}

auto Conversion<std::function<double(double)>>::from(const Value& v) -> std::optional<std::function<double(double)>> {
    return point_functions(v, 1, 1).transform([](std::vector<PointFunction> f) -> std::function<double(double)> {
        return [f = std::move(f.front())](double x) { return f(std::array{x}); };
    });
}

auto Conversion<std::function<double(double, double)>>::from(const Value& v) -> std::optional<std::function<double(double, double)>> {
    if (const auto grid = grid_of(v)) {
        const auto between = field_plots::sampled_field2(*grid);
        return between ? std::optional<std::function<double(double, double)>>{*between} : std::nullopt;
    }
    return point_functions(v, 1, 2).transform([](std::vector<PointFunction> f) -> std::function<double(double, double)> {
        return [f = std::move(f.front())](double x, double y) { return f(std::array{x, y}); };
    });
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
    return point_condition(v, 2).transform([](auto f) -> std::function<bool(double, double)> {
        return [f = std::move(f)](double x, double y) { return f(std::array{x, y}); };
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

}  // namespace nimblecas
