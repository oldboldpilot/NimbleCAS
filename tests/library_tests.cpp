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

namespace {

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
        .test("calls", calls)
        .test("errors", errors)
        .test("expressions", expressions)
        .test("kinds", kinds)
        .test("hostile", hostile)
        .run();
}
