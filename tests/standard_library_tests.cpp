// Tests for nimblecas.standard_library: known values through the text interface, one or more for
// each kind of argument and result that the generated bindings use.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.library;
import nimblecas.standard_library;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto shows(TestContext& t, std::string_view text, std::string_view expected) -> void {
    const auto value = standard_library().evaluate(text);
    const std::string got = value ? value->to_string() : "error: " + value.error().message;
    t.expect(got == expected, std::format("{} is {}, expected {}", text, got, expected));
}
auto near(TestContext& t, std::string_view text, double expected) -> void {
    const auto value = standard_library().evaluate(text);
    const auto x = value ? as_double(*value) : std::nullopt;
    t.expect(x && std::abs(*x - expected) <= 1e-9 * std::abs(expected),
             std::format("{} is {}, expected {}", text, value ? value->to_string() : value.error().message, expected));
}

auto exact(TestContext& t) -> void {
    shows(t, "stats.mean([1, 2, 4])", "7/3");
    shows(t, "stats.variance([1, 2, 3, 4], true)", "5/3");
    shows(t, "stats.variance([1, 2, 3, 4], false)", "5/4");
    shows(t, "bigcombinatorics.binomial(100, 50)", "100891344545564193334812497256");
    shows(t, "bigcombinatorics.partition_count(100)", "190569292");
}
auto numeric(TestContext& t) -> void {
    near(t, "special.digamma(1)", -std::numbers::egamma);
    near(t, "special.riemann_zeta(2)", std::numbers::pi * std::numbers::pi / 6);
    shows(t, "special.digamma(\"a\")", "error: special.digamma: argument 1 must be a real number, not text");
}
auto symbolic(TestContext& t) -> void {
    shows(t, "diff.differentiate(x^3, x)", "(3 * x^2)");
    shows(t, "diff.differentiate(x^3, \"x\")", "(3 * x^2)");
}
auto complete(TestContext& t) -> void {
    const auto functions = standard_library().functions();
    t.expect(functions.size() > 900, std::format("{} forms are bound", functions.size()));
    t.expect(std::ranges::all_of(functions, [](const auto& f) {
                 return standard_library().contains(f.module_name + "." + f.name);
             }),
             "every one is found by its full name");
    t.expect(std::addressof(standard_library()) == std::addressof(standard_library()), "one library");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.standard_library")
        .test("exact", exact)
        .test("numeric", numeric)
        .test("symbolic", symbolic)
        .test("complete", complete)
        .run();
}
