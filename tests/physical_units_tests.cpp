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

auto near(TestContext& t, double got, double want, std::string_view what) -> void { t.expect(std::abs(got - want) <= 1e-14 * std::abs(want), std::format("{}: {}, not {}", what, got, want)); }
auto dimension(std::string_view unit) -> UnitPowers { return parse_unit(unit).value().powers; }

auto conversions(TestContext& t) -> void {
    near(t, convert_unit(1, "mi/h", "m/s").value(), 0.44704, "miles per hour");
    near(t, convert_unit(1, "psi", "Pa").value(), 6894.757293168361, "psi");
    near(t, convert_unit(1, "hp", "W").value(), 745.69987158227022, "horsepower");
    near(t, convert_unit(1, "BTU/(ft^2 h degR)", "W/(m^2 K)").value(), 5.678263341113488, "a film coefficient");
    near(t, convert_unit(1, "atm", "mmHg").value(), 101325 / 133.322387415, "atmosphere");
    near(t, convert_unit(1, "kW h", "MJ").value(), 3.6, "kilowatt hour");
    near(t, convert_unit(1, "GeV", "nJ").value(), 0.1602176634, "electronvolt");
    near(t, convert_unit(25, "degC", "degF").value(), 77, "Celsius");
    near(t, convert_unit(-40, "degF", "degC").value(), -40, "Fahrenheit");
    near(t, convert_unit(0, "degC", "K").value(), 273.15, "the ice point");
    near(t, convert_unit(80.33, "degF", "degR").value(), 540, "Rankine");
    t.expect(conversion_factor("in", "ft") == BigRational::from_string("1/12"), "exact");
    t.expect(conversion_factor("yd^3", "in^3") == BigRational::from_int(46656), "a cubic yard");
    t.expect(conversion_factor("km^2/(s Mm)", "m/s") == BigRational::from_int(1), "prefixes");
    // "min" is a minute, "mmol" has a prefix, "dam" is ten meters and "dm" a tenth.
    t.expect(conversion_factor("min", "s") == BigRational::from_int(60) && conversion_factor("mol", "mmol") == BigRational::from_int(1000) && conversion_factor("dam", "dm") == BigRational::from_int(100), "names");
    t.expect(convert_unit(1, "m", "s") == std::unexpected(MathError::domain_error) && parse_unit("J/mol K") == std::unexpected(MathError::syntax_error) &&
                 parse_unit("furlong") == std::unexpected(MathError::syntax_error) && parse_unit("J/degC") == std::unexpected(MathError::domain_error) && parse_unit("m^101") == std::unexpected(MathError::overflow) &&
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
    t.expect(dimension_name(of("h^(1/2)").value()) == "m^(1/2)", "a root of a length");
}

auto groups(TestContext& t) -> void {
    // Drag: rho, v, d, mu, F. Two groups, which span the Reynolds number and the drag coefficient.
    const std::array drag{dimension("kg/m^3"), dimension("m/s"), dimension("m"), dimension("Pa s"), dimension("N")};
    const auto g = dimensionless_groups(drag).value();
    const auto exponents = [](std::initializer_list<std::int64_t> v) { return v | std::views::transform([](std::int64_t n) { return BigInt::from_i64(n); }) | std::ranges::to<std::vector>(); };
    t.expect(g.size() == 2, "two groups");
    t.expect(dimensionless_groups(std::span{drag}.first(4)).value() == std::vector<std::vector<BigInt>>{exponents({1, 1, 1, -1})}, "Reynolds");
    // The period of a pendulum of the length l: l^(1/2) g^(-1/2), whatever the mass.
    const std::array pendulum{dimension("m"), dimension("m/s^2"), dimension("kg")};
    t.expect(product_formula(dimension("s"), pendulum).value() == std::vector{BigRational::from_string("1/2").value(), BigRational::from_string("-1/2").value(), BigRational{}}, "a pendulum");
    // Taylor's blast wave: r = (E t^2 / rho)^(1/5).
    const std::array blast{dimension("J"), dimension("s"), dimension("kg/m^3")};
    t.expect(product_formula(dimension("m"), blast).value() == std::vector{BigRational::from_string("1/5").value(), BigRational::from_string("2/5").value(), BigRational::from_string("-1/5").value()}, "a blast");
    t.expect(product_formula(dimension("A"), blast) == std::unexpected(MathError::domain_error) && product_formula(dimension("N"), std::span{drag}.first(4)) == std::unexpected(MathError::undefined_value) &&
                 dimensionless_groups({}) == std::unexpected(MathError::domain_error),
             "no formula");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.physical_units").test("conversions", conversions).test("expressions", expressions).test("groups", groups).run(); }
