// Tests for nimblecas.physical_units. Known answers: the SI brochure (9th edition), NIST SP 811, appendix B, and the textbook
// examples of dimensional analysis.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.reader;
import nimblecas.physical_units;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto exact_number(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-987654321)); }

auto near(TestContext& t, const Result<double>& got, double want, std::string_view what) -> void { t.expect_that(got, [&](double value) { return std::abs(value - want) <= 1e-14 * std::abs(want); }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want)); }
auto dimension(std::string_view unit) -> UnitPowers { return parse_unit(unit).transform([&](const auto& value) -> UnitPowers { return value.powers; }).value_or(UnitPowers{}); }

auto conversions(TestContext& t) -> void {
    near(t, convert_unit(1, "mi/h", "m/s"), 0.44704, "miles per hour");
    near(t, convert_unit(1, "psi", "Pa"), 6894.757293168361, "psi");
    near(t, convert_unit(1, "hp", "W"), 745.69987158227022, "horsepower");
    near(t, convert_unit(1, "BTU/(ft^2 h degR)", "W/(m^2 K)"), 5.678263341113488, "a film coefficient");
    near(t, convert_unit(1, "atm", "mmHg"), 101325 / 133.322387415, "atmosphere");
    near(t, convert_unit(1, "kW h", "MJ"), 3.6, "kilowatt hour");
    near(t, convert_unit(1, "GeV", "nJ"), 0.1602176634, "electronvolt");
    near(t, convert_unit(25, "degC", "degF"), 77, "Celsius");
    near(t, convert_unit(-40, "degF", "degC"), -40, "Fahrenheit");
    near(t, convert_unit(0, "degC", "K"), 273.15, "the ice point");
    near(t, convert_unit(80.33, "degF", "degR"), 540, "Rankine");
    t.expect(conversion_factor("in", "ft") == BigRational::from_string("1/12"), "exact");
    t.expect(conversion_factor("yd^3", "in^3") == BigRational::from_int(46656), "a cubic yard");
    t.expect(conversion_factor("km^2/(s Mm)", "m/s") == BigRational::from_int(1), "prefixes");
    // "min" is a minute, "mmol" has a prefix, "dam" is ten meters and "dm" a tenth.
    t.expect(conversion_factor("min", "s") == BigRational::from_int(60) && conversion_factor("mol", "mmol") == BigRational::from_int(1000) && conversion_factor("dam", "dm") == BigRational::from_int(100), "names");
    t.expect(convert_unit(1, "m", "s") == std::unexpected(MathError::domain_error) && parse_unit("J/mol K") == std::unexpected(MathError::syntax_error) &&
                 parse_unit("parsnip") == std::unexpected(MathError::syntax_error) && parse_unit("J/degC") == std::unexpected(MathError::domain_error) && parse_unit("m^101") == std::unexpected(MathError::overflow) &&
                 !parse_unit("") && !parse_unit("(m") && !parse_unit("m)") && !parse_unit("m^") && !parse_unit("kmin"),
             "refused");
    t.expect(dimension_name(dimension("V/m")) == "kg m s^-3 A^-1" && dimension_name(dimension("rad")) == "1", "names of dimensions");
}

auto expressions(TestContext& t) -> void {
    const std::map<std::string, UnitPowers> table{{"m", dimension("kg")}, {"v", dimension("m/s")}, {"g", dimension("m/s^2")}, {"h", dimension("m")}, {"t", dimension("s")}, {"a", dimension("1")}};
    const auto of = [&](std::string_view text) { return parse(text).and_then([&](const Expr& e) { return dimension_of(e, table); }); };
    t.expect(of("m*v^2/2 + m*g*h") == dimension("J"), "energy");
    t.expect(of("sqrt(2*g*h)") == dimension("m/s") && of("(g*h)^(1/2)") == dimension("m/s"), "roots");
    t.expect(of("h*sin(v*t/h) + 0") == dimension("m") && of("exp(a)^a") == dimension("1"), "functions");
    t.expect(of("m + v") == std::unexpected(MathError::domain_error) && !of("sin(h)") && !of("2^h") && !of("unknown") && !of("h + 1"), "wrong expressions");
    t.expect(of("h^a") == std::unexpected(MathError::not_implemented), "a variable power");
    t.expect_that(of("h^(1/2)"), [&](const auto& value) { return dimension_name(value) == "m^(1/2)"; }, "a root of a length");
}

auto groups(TestContext& t) -> void {
    // Drag: rho, v, d, mu, F. Two groups, which span the Reynolds number and the drag coefficient.
    const std::array drag{dimension("kg/m^3"), dimension("m/s"), dimension("m"), dimension("Pa s"), dimension("N")};
    t.with(dimensionless_groups(drag), "dimensionless_groups gives a value", [&](const auto& g) {
        const auto exponents = [](std::initializer_list<std::int64_t> v) { return v | std::views::transform([](std::int64_t n) { return BigInt::from_i64(n); }) | std::ranges::to<std::vector>(); };
        t.expect(g.size() == 2, "two groups");
        t.expect(dimensionless_groups(std::span{drag}.first(4)) == std::vector<std::vector<BigInt>>{exponents({1, 1, 1, -1})}, "Reynolds");
    });
    // The period of a pendulum of the length l: l^(1/2) g^(-1/2), whatever the mass.
    const std::array pendulum{dimension("m"), dimension("m/s^2"), dimension("kg")};
    t.expect(product_formula(dimension("s"), pendulum) == std::vector{exact_number("1/2"), exact_number("-1/2"), BigRational{}}, "a pendulum");
    // Taylor's blast wave: r = (E t^2 / rho)^(1/5).
    const std::array blast{dimension("J"), dimension("s"), dimension("kg/m^3")};
    t.expect(product_formula(dimension("m"), blast) == std::vector{exact_number("1/5"), exact_number("2/5"), exact_number("-1/5")}, "a blast");
    t.expect(product_formula(dimension("A"), blast) == std::unexpected(MathError::domain_error) && product_formula(dimension("N"), std::span{drag}.first(4)) == std::unexpected(MathError::undefined_value) &&
                 dimensionless_groups({}) == std::unexpected(MathError::domain_error),
             "no formula");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.physical_units").test("conversions", conversions).test("expressions", expressions).test("groups", groups).run(); }
