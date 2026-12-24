// Tests for nimblecas.library: reading values, checking arguments, evaluating text.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.matrix;
import nimblecas.graphics;
import nimblecas.library;
import nimblecas.library.bigrational;
import nimblecas.library.graphics;
import nimblecas.library.matrix;
import nimblecas.library.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

// A struct of public data as the generated bindings describe one.
struct Style {
    double width{1.0};
    std::string color;
    std::optional<double> x_min;
    std::optional<double> x_max;
};
struct Spot {
    double x{0.0};
    double y{0.0};
};
namespace nimblecas {
template <>
struct Conversion<Style> {
    static constexpr std::string_view name = "a record of width, color, x_min, x_max";
    static constexpr auto members = std::to_array<std::string_view>({"width", "color", "x_min", "x_max"});
    static constexpr bool flat = false;
    static auto visit(auto& x, auto& f) -> void {
        f("width", x.width, false);
        f("color", x.color, false);
        f("x_min", x.x_min, false);
        f("x_max", x.x_max, false);
    }
    static auto from(const Value& v) -> std::optional<Style> { return read_struct<Style>(v); }
};
template <>
struct Conversion<Spot> {
    static constexpr std::string_view name = "a record of x, y";
    static constexpr auto members = std::to_array<std::string_view>({"x", "y"});
    static constexpr bool flat = true;
    static auto visit(auto& x, auto& f) -> void {
        f("x", x.x, true);
        f("y", x.y, true);
    }
    static auto from(const Value& v) -> std::optional<Spot> { return read_struct<Spot>(v); }
};
}  // namespace nimblecas

namespace {

// show(spot, times = 1, style = {}), as text.
auto with_options() -> Library {
    Library library;
    library.add(LibraryFunction{
        .module_name = "demo",
        .name = "show",
        .parameters = {Conversion<Spot>::name},
        .invoke = [](std::span<const Value> given) -> CallResult<Value> {
            static constexpr std::array<std::string_view, 3> names{"spot", "times", "style"};
            CallReader in(given, names, 1);
            const auto style = in.spread<Style>(2);
            const auto spot = in.take<Spot>(0);
            const auto times = in.take<int>(1, 1);
            if (auto bad = in.problem()) {
                return std::unexpected(*std::move(bad));
            }
            return Value{std::format("({}, {}) x{} {} {} {}..{}", spot.x, spot.y, times, style.width, style.color, style.x_min.value_or(0.0), style.x_max.value_or(0.0))};
        },
        .options = [] {
            std::vector<std::string> out;
            describe_members<Style>(out);
            return out;
        }()});
    return library;
}

auto sample() -> Library {
    Library library;
    library.add("demo", "half", [](double x) { return x / 2; })
        .add("demo", "twice", [](const BigInt& n) { return n.add(n); })
        .add("demo", "total", [](std::span<const double> v) { return std::ranges::fold_left(v, 0.0, std::plus{}); })
        .add("demo", "size", [](std::string_view s) { return s.size(); })
        .add("demo", "size", [](const std::vector<Value>& v) { return v.size(); })
        .add("demo", "trace", [](const Matrix& m) -> Result<std::string> {
            return m.is_square() ? Result<std::string>{m.at(0, 0).to_string()}
                                 : make_error<std::string>(MathError::domain_error);
        })
        .add("demo", "split", [](std::int64_t a, std::int64_t b) { return std::pair{a / b, a % b}; })
        .add("demo", "nothing", [](bool) {})
        .add("one", "shared", [](double x) { return x; })
        .add("two", "shared", [](double x) { return -x; });
    return library;
}
auto shows(TestContext& t, const CallResult<Value>& value, std::string_view expected, std::string_view what) -> void {
    const std::string got = value ? value->to_string() : "error: " + value.error().message;
    t.expect(got == expected, std::format("{}: {} rather than {}", what, got, expected));
}

auto values(TestContext& t) -> void {
    shows(t, parse_value(" 123456789012345678901234567890 "), "123456789012345678901234567890", "a large integer");
    shows(t, parse_value("-0.125"), "-1/8", "a decimal is exact");
    shows(t, parse_value("2.5e-3"), "1/400", "an exponent");
    shows(t, parse_value("6/4"), "3/2", "a fraction");
    shows(t, parse_value("[1, [2, x], \"a, ]b\", true, []]"), "[1, [2, x], \"a, ]b\", true, []]", "a list");
    shows(t, parse_value(R"("a\"b\\c\n")"), R"("a\"b\\c\n")", "escapes");
    for (const std::string_view bad : {"", "[1, 2", "[1)]", "\"open", "1/0", "1e99999", "[1,,2]", "1 2"}) {
        const auto value = parse_value(bad);
        t.expect(!value && !value.error().message.empty(), std::format("refused: {}", bad));
    }
}
auto records(TestContext& t) -> void {
    shows(t, parse_value("{a: 1, b: [2, {c: \"x: y\"}], }"), "error: a record has items such as name: value, not \"\"", "an empty item");
    shows(t, parse_value("{a: 1, b: [2, {c: \"x: y\"}]}"), "{a: 1, b: [2, {c: \"x: y\"}]}", "a record in a list in a record");
    shows(t, parse_value("{}"), "{}", "no member");
    shows(t, parse_value("{a: 1, a: 2}"), "error: a is given twice", "a name twice");
    shows(t, parse_value("{1}"), "error: a record has items such as name: value, not \"1\"", "no name");
}
auto names(TestContext& t) -> void {
    const Library library = with_options();
    const auto is = [&](std::string_view text, std::string_view expected) { shows(t, library.evaluate(text), expected, text); };
    is("show([1, 2])", "\"(1, 2) x1 1  0..0\"");
    is("show([1, 2], 3, {width: 2, color: red})", "\"(1, 2) x3 2 red 0..0\"");
    is("show([1, 2], width = 2, times = 3, colour = \"red\", x_range = [-1, 4])", "\"(1, 2) x3 2 red -1..4\"");
    is("show([1, 2], style = {width: 2}, color = blue)", "\"(1, 2) x1 2 blue 0..0\"");
    is("show({x: 1, y: 2})", "\"(1, 2) x1 1  0..0\"");
    is("show(spot = [1, 2])", "\"(1, 2) x1 1  0..0\"");
    is("show([pi, 2*pi])", "\"(3.141592653589793, 6.283185307179586) x1 1  0..0\"");
    is("show([1, 2], size = 2)", "error: show: there is no argument size; the names are spot, times, style, width, color, x_min, x_max");
    is("show([1, 2], times = 1, times = 2)", "error: times is given twice");
    is("show([1, 2], 5, times = 1)", "error: show: times is given twice");
    is("show([1, 2], times = 1, 5)", "error: \"5\" stands after arguments by name");
    is("show([1])", "error: show: argument 1 (spot) must be a record of x, y, not a list");
    is("show({x: 1})", "error: show: argument 1 (spot) must be a record of x, y, not a record");
    is("show([1, 2], width = \"a\")", "error: show: width must be a real number, not text");
    is("show(width = 1)", "error: show: needs argument 1, spot");
    is("show([1, 2], 1, {}, 4)", "error: show: takes at most 3 arguments, not 4");
    t.expect(library.functions().front().options == std::vector<std::string>{"width: a real number", "color: text, or a symbol", "x_min: a real number", "x_max: a real number"}, "the options");
    shows(t, sample().evaluate("half(5, x = 1)"), "error: half: takes 1 arguments, not 2", "a function without names");
}
auto calls(TestContext& t) -> void {
    const Library library = sample();
    shows(t, library.evaluate("half(5)"), "2.5", "an exact argument for a double");
    shows(t, library.evaluate("twice(99999999999999999999)"), "199999999999999999998", "no 64-bit limit");
    shows(t, library.evaluate("total([1, 2.5, half(1)])"), "4", "a span, and a call inside a list");
    shows(t, library.evaluate("[size(\"abc\"), size([1, 2])]"), "[3, 2]", "two forms of one name");
    shows(t, library.evaluate("size(abc)"), "3", "a symbol as text");
    shows(t, library.evaluate("demo.split(17, 5)"), "[3, 2]", "the full name, and a pair");
    shows(t, library.evaluate("trace([[1/3, 2], [3, 4]])"), "\"1/3\"", "a matrix");
    shows(t, library.evaluate("nothing(true)"), "nothing", "no result");
    shows(t, library.evaluate("two.shared(3)"), "-3", "a name in two modules, written in full");
}
auto errors(TestContext& t) -> void {
    const Library library = sample();
    const auto message = [&](std::string_view text) {
        const auto value = library.evaluate(text);
        return value ? value->to_string() : value.error().message;
    };
    t.expect(message("half(\"a\")") == "half: argument 1 must be a real number, not text", message("half(\"a\")"));
    t.expect(message("half(1, 2)") == "half: takes 1 arguments, not 2", message("half(1, 2)"));
    t.expect(message("twice(0.5)").contains("must be an integer"), "a fraction is not an integer");
    t.expect(message("twice(half(4))").contains("not a floating-point number"), "a double is not made exact");
    t.expect(message("split(9223372036854775808, 1)").contains("argument 1"), "too large for 64 bits");
    t.expect(message("shared(1)").contains("one.shared, two.shared"), message("shared(1)"));
    t.expect(message("demo.missing(1)") == "there is no function demo.missing", message("demo.missing(1)"));
    const auto inner = library.evaluate("trace([[1, 2]])");
    t.expect(!inner && inner.error().code == MathError::domain_error && !inner.error().unfit &&
                 inner.error().message == "trace: domain error",
             "the error of the function itself");
    t.expect(library.call("half", {}).error().unfit, "no arguments");
}
auto expressions(TestContext& t) -> void {
    const Library library = sample();
    shows(t, library.evaluate("half(5) + 1"), "3.5", "a call within arithmetic");
    shows(t, library.evaluate("x + x"), "(2 * x)", "simplified");
    shows(t, library.evaluate("half(x)"), "half(x)", "a symbol leaves the call as it is");
    shows(t, library.evaluate("half(x) + half(4)"), library.evaluate("half(x) + 2.0*1").has_value()
                                                       ? library.evaluate("half(4) + half(x)")->to_string()
                                                       : "",
          "one of two calls is replaced");
    t.expect(!library.evaluate("twice(99999999999999999999) + 1"), "a result beyond 64 bits within an expression");
    t.expect(library.contains("half") && library.contains("demo.half") && !library.contains("x"), "contains");
    t.expect(library.functions().size() == 10 && library.functions().front().parameters.size() == 1, "functions");
}
// Each kind by its name, equality by content and not by identity, and get only as the type that is held.
auto kinds(TestContext& t) -> void {
    const auto half = to_value(BigRational::from_int(1).divide(BigRational::from_int(2)).value_or(BigRational{}));
    const auto x = Conversion<Expr>::to(Expr::symbol("x"));
    const auto scene = [](double width) { return Conversion<graphics::Scene>::to(graphics::Scene{.width = width, .height = 480.0}); };
    const std::vector<std::pair<Value, ValueKind>> all{
        {Value{}, ValueKind::nothing},    {Value{true}, ValueKind::truth},   {half, ValueKind::exact},
        {Value{0.5}, ValueKind::real},    {Value{std::complex{0.5, 1.0}}, ValueKind::complex}, {Value{std::string{"x"}}, ValueKind::text},
        {x, ValueKind::expression},       {Value{List{half}}, ValueKind::list}, {Value{Record{{"a", half}}}, ValueKind::record},
        {scene(640.0), ValueKind::graphic}};
    for (const auto& [value, kind] : all) {
        t.expect(value.holds() == kind, std::format("the kind of {}", value.kind()));
        t.expect(std::ranges::count_if(all, [&](const auto& other) { return other.first == value; }) == 1, std::format("only itself equals {}", value.to_string()));
    }
    t.expect(half == to_value(BigRational::from_int(2).divide(BigRational::from_int(4)).value_or(BigRational{})) && x == Conversion<Expr>::to(Expr::symbol("x")) &&
                 scene(640.0) == scene(640.0) && scene(640.0) != scene(641.0),
             "values that are made apart are equal");
    t.expect(scene(640.0).to_string() == "graphic(640x480)" && Conversion<graphics::Scene>::from(scene(640.0)).has_value() && !Conversion<graphics::Scene>::from(half),
             "a graphic");
    t.expect(!half.get<double>() && !half.get<Expr>() && !x.get<BigRational>() && !x.get<Graphic>() && as_expression(half).has_value(), "get as another type");
}
auto hostile(TestContext& t) -> void {
    const Library library = sample();
    const auto nested = [](std::size_t n, char open, char close) { return std::string(n, open) + "1" + std::string(n, close); };
    for (const auto& text : {nested(100'000, '[', ']'), nested(100'000, '(', ')'), std::string(100'000, '-') + "1",
                             std::string(15'000, '('), std::string(19'000, '-') + "x"}) {
        t.expect(!library.evaluate(text) && !parse_value(text), "deep nesting is refused");
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.library")
        .test("values", values)
        .test("records", records)
        .test("names", names)
        .test("calls", calls)
        .test("errors", errors)
        .test("expressions", expressions)
        .test("kinds", kinds)
        .test("hostile", hostile)
        .test("held_arguments",
              [](TestContext& t) {
                  // twice(text, name) evaluates its text with the name bound to 1 and to 2.
                  Library library;
                  library.add(LibraryFunction{.module_name = "t",
                                              .name = "twice",
                                              .parameters = {"text", "a name"},
                                              .invoke = [](std::span<const Value>) -> CallResult<Value> { return Value{}; },
                                              .held = 2,
                                              .invoke_held = [](const Library& all, const BoundNames& names, std::span<const Value> given) -> CallResult<Value> {
                                                  const auto text = given.front().get<std::string>().value_or("");
                                                  const auto name = given.back().get<std::string>().value_or("");
                                                  const auto at = [&](std::int64_t n) {
                                                      BoundNames here = names;
                                                      here.insert_or_assign(name, integer_value(n));
                                                      return all.evaluate(text, here);
                                                  };
                                                  return at(1).and_then([&](const Value& a) { return at(2).transform([&](const Value& b) { return Value{List{a, b}}; }); });
                                              }});
                  const auto shows = [&](std::string_view text, std::string_view expected, const Library::Names& names = {}) {
                      const auto value = library.evaluate(text, names);
                      t.expect(value && value->to_string() == expected, std::string{text});
                  };
                  shows("t.twice(3*k + 1, k)", "[4, 7]");
                  shows("t.twice(\"3*k + 1\", k)", "[4, 7]");
                  shows("t.twice([k, m], k)", "[[1, 5], [2, 5]]", {{"m", integer_value(5)}, {"k", integer_value(9)}});  // the own name counts first
                  shows("[t.twice(k, k)]", "[[1, 2]]");
                  shows("t.twice(t.twice(j*k, j), k)", "[[1, 2], [2, 4]]");
                  t.expect(library.held("t.twice") == 2 && library.held("twice") == 2 && library.held("none") == 0, "how many are held");
              })
        .run();
}
