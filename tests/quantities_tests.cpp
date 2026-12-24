// Tests for nimblecas.quantities. Conversion between energy, mass, temperature and frequency and the atomic unit of velocity from the
// CODATA 2022 list (physics.nist.gov/constants), which has them as rows of their own; the rest worked out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.quantities;
import nimblecas.ratpoly.rational;
import nimblecas.reader;
import nimblecas.symbolic;
import nimblecas.testing;
import nimblecas.units;

using namespace nimblecas;
using namespace nimblecas::quantities;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kNone = std::unexpected(MathError::not_implemented);

// Text that cannot be read becomes the number 0, which fails the tests that use it.
auto q(std::string_view text) -> Quantity { return UnitTable::standard().parse_quantity(text).value_or(Quantity{}); }
auto u(std::string_view text) -> Unit { return UnitTable::standard().parse(text).value_or(Unit{}); }
auto us(std::initializer_list<std::string_view> names) -> std::vector<Unit> { return names | std::views::transform(u) | std::ranges::to<std::vector<Unit>>(); }
auto near(const Result<double>& got, double want, double relative = 1e-15) -> bool {
    return got.transform([&](double x) { return std::abs(x - want) <= relative * std::abs(want); }).value_or(false);
}
auto number_of(const Result<Converted>& c) -> Result<double> { return c.transform([](const Converted& x) { return x.quantity.number.to_double(); }); }
auto text(const Result<Quantity>& r) -> Result<std::string> { return r.transform([](const Quantity& x) { return quantity_text(x); }); }
auto text(const Result<Converted>& r) -> Result<std::string> { return r.transform([](const Converted& x) { return quantity_text(x.quantity); }); }
auto value(const Result<Quantity>& r, std::string_view unit) -> Result<double> { return r.and_then([&](const Quantity& x) { return value_in(x, u(unit)); }); }

auto conversion(TestContext& t) -> void {
    t.expect(convert_quantity(q("36 km/h"), u("m/s")) == Converted{.quantity = {.number = BigRational::from_int(10), .unit = u("m/s")}, .exact = true, .relative_uncertainty = 0.0}, "exact");
    t.expect_that(convert_quantity(q("1 kg"), u("Da")), [](const Converted& c) { return !c.exact && c.relative_uncertainty > 3e-10 && c.relative_uncertainty < 4e-10 && std::abs(c.quantity.number.to_double() - 6.0221407537e26) < 3e17; }, "a measured ratio");
    t.expect(text(quantity_of(0.1, "m")) == "0.1 m" && quantity_of(0.1, "m").transform([](const Quantity& x) { return x.number.to_string(); }) == "1/10" && !quantity_of(std::numeric_limits<double>::infinity(), "m") && near(value_in(q("180 deg"), u("rad")), std::numbers::pi) && value_in(q("1 m"), u("s")) == kDomain, "doubles");
    t.expect(value_in(q("25 degC"), u("degF")) == 77.0 && value_in(q("5 ft 11 in"), u("cm")) == 180.34, "a temperature and a height");
}

auto systems(TestContext& t) -> void {
    const auto in = [](std::string_view text_of, UnitSystem system) { return express_in(q(text_of), base_units(system)); };
    t.expect(text(in("1 N", UnitSystem::cgs)) == "100000 g cm s^-2" && text(in("1 lbf", UnitSystem::foot_slug)) == "1 slug ft s^-2" && text(in("1 pdl", UnitSystem::foot_pound)) == "1 lb ft s^-2" && text(in("1 T", UnitSystem::si)) == "1 kg s^-2 A^-1", "mechanical");
    t.expect(near(number_of(in("1 m/s", UnitSystem::atomic)), 1 / 2.18769126216e6, 1e-11) && near(number_of(in("1 c_light", UnitSystem::atomic)), 137.035999177, 1.6e-10) && number_of(in("1 l_P/t_P", UnitSystem::planck)) == 1.0 && near(number_of(in("1 yr", UnitSystem::astronomical)), 365.25), "atomic, Planck's, astronomical");
    t.expect(near(number_of(in("1 m_p", UnitSystem::particle)), 0.93827208943, 1e-10) && in("1 m_p", UnitSystem::particle).transform([](const Converted& c) { return c.quantity.unit.to_string(); }) == "GeV c_light^-2", "a proton in GeV");
    t.expect(near(number_of(in("20 degC", UnitSystem::cgs)), 293.15), "a temperature becomes absolute");
    t.expect(express_in(q("1 N"), us({"m", "s"})) == kDomain && express_in(q("1 m"), us({"m", "km"})) == std::unexpected(MathError::undefined_value) && express_in(q("1 m"), {}) == kDomain && text(express_in(q("9 m^2/s^2"), us({"J", "kg"}))) == "9 J kg^-1", "any units");
    const auto with = [](std::string_view from, std::string_view to, std::initializer_list<std::string_view> constants) { return number_of(convert_with(q(from), u(to), us(constants))); };
    t.expect(near(with("1 kg", "eV", {"c_light"}), 5.609588603e35, 1e-9) && near(with("1 eV", "K", {"k_B"}), 11604.51812, 1e-9) && near(with("1 Hz", "eV", {"h_P"}), 4.135667696e-15, 1e-9) && near(with("1 fm", "GeV^-1", {"h_bar", "c_light"}), 1 / 0.1973269804593025, 1e-14) && near(with("0 degC", "meV", {"k_B"}), 23.5382458055, 1e-11), "with constants");
    t.expect(convert_with(q("1 kg"), u("eV"), us({"k_B"})) == kDomain && with("1 km", "m", {"c_light"}) == 1000.0 && with("1 kg", "s", {}) == kDomain, "without the right ones");
}

auto simple(TestContext& t) -> void {
    const auto s = [](std::string_view text_of) { return text(simplify_unit(q(text_of))); };
    t.expect(s("5 kg m^2/s^3/A") == "5 V", "volt");
    t.expect(s("3 N/m^2") == "3 Pa" && s("2 N m") == "2 J" && s("1 m^2/s^2") == "1 m^2 s^-2" && s("8 kg m^2 s^-2 K^-1 mol^-1") == "8 J K^-1 mol^-1" && s("1 N A^-1 m^-1") == "1 T" && s("7 ohm F") == "7 s" && s("1 V s^2") == "1 Wb s" && s("4 J^2") == "4 J^2", "derived units");
    t.expect(s("36 km/h") == "10 m s^-1" && s("0.36 USD/kWh") == "0.0000001 USD J^-1" && s("6 V/Hz^(1/2)") == "6 V s^(1/2)" && s("50 percent") == "0.5" && s("0 degC") == "273.15 K", "others");
}

auto arithmetic(TestContext& t) -> void {
    t.expect(text(sum_of(q("1 mi"), q("1 ft"))) == "5281/5280 mi" && text(difference_of(q("1 m"), q("25 cm"))) == "0.75 m" && text(product_of(q("3 m"), q("4 s^-1"))) == "12 m s^-1" && text(quotient_of(q("1 km"), q("8 min"))) == "0.125 km min^-1", "sums and products");
    t.expect(sum_of(q("1 m"), q("1 s")) == kDomain && sum_of(q("1 rad"), q("1 deg")) == kNone && text(sum_of(q("1 turn"), q("90 deg"))) == "1.25 turn" && quotient_of(q("1 m"), q("0 s")) == std::unexpected(MathError::division_by_zero), "refused");
    t.expect(text(sum_of(q("20 degC"), q("5 K"))) == "25 degC" && text(sum_of(q("9 deltaF"), q("20 degC"))) == "25 degC" && text(difference_of(q("25 degC"), q("68 degF"))) == "5 K" && text(difference_of(q("25 degC"), q("5 K"))) == "20 degC", "temperatures");
    t.expect(sum_of(q("20 degC"), q("5 degC")) == kDomain && difference_of(q("300 K"), q("5 degC")) == kDomain && product_of(q("20 degC"), q("5 m")) == kDomain, "not with a scale");
    const auto half = Rational::make(1, 2).value_or(Rational{});
    const auto third = Rational::make(1, 3).value_or(Rational{});
    t.expect(text(power_of(q("9 m^2"), half)) == "3 m" && text(power_of(q("-8 m^3"), third)) == "-2 m" && power_of(q("2 m^2"), half) == kNone && power_of(q("-4 m^2"), half) == kDomain && text(power_of(q("0 m"), half)) == "0 m^(1/2)" && text(power_of(q("0 m"), Rational{})) == "1", "powers");
    t.expect(compare_quantities(q("20 degC"), q("68 degF")) == std::strong_ordering::equal && compare_quantities(q("1 mi"), q("1609 m")) == std::strong_ordering::greater && compare_quantities(q("180 deg"), q("3.15 rad")) == std::strong_ordering::less && compare_quantities(q("1 kg"), q("1 m")) == kDomain && compare_quantities(q("180 deg"), q("3.141592653589793 rad")) == std::unexpected(MathError::not_converged), "comparison");
}

auto functions(TestContext& t) -> void {
    const auto evaluate = [](std::string_view expression, const std::map<std::string, Quantity>& symbols) { return parse(expression).and_then([&](const Expr& e) { return evaluate_quantities(e, symbols); }); };
    t.expect(near(value(evaluate("m*c_light^2", {{"m", q("1 g")}}), "TJ"), 89.8755178736817644), "energy of a gram");
    t.expect(near(value(evaluate("v^2*sin(2*a)/g_n", {{"v", q("36 km/h")}, {"a", q("45 deg")}}), "m"), 100 / 9.80665), "a throw");
    t.expect(near(value(evaluate("sqrt(k_B*T/m)", {{"T", q("20 degC")}, {"m", q("28 Da")}}), "m/s"), 295.041444664, 1e-11), "a scale of temperature is absolute here");
    t.expect(evaluate("sin(x)", {{"x", q("1 m")}}) == kDomain && evaluate("x + y", {{"x", q("1 m")}, {"y", q("1 s")}}) == kDomain && evaluate("x + unknown", {{"x", q("1 m")}}) == kDomain && evaluate("x", {{"x", q("1 USD")}}) == kNone, "refused");
}

auto mixed(TestContext& t) -> void {
    const auto split = [](std::string_view text_of, std::initializer_list<std::string_view> parts, std::optional<std::size_t> decimals = std::nullopt) { return split_quantity(q(text_of), us(parts), decimals).transform([](const std::vector<Quantity>& p) { return mixed_text(p); }); };
    t.expect(split("1.8034 m", {"ft", "in"}) == "5 ft 11 in" && split("-3.75 lb", {"lb", "oz"}) == "-3 lb 12 oz" && split("3599.9996 s", {"h", "min", "s"}, 2) == "1 h 0 min 0 s" && split("3599.9996 s", {"h", "min", "s"}) == "0 h 59 min 59.9996 s" && split("1 gal", {"quart", "pint"}) == "4 quart 0 pint", "split");
    t.expect(split("1 m", {}) == kDomain && split("1 m", {"in", "ft"}) == kDomain && split("1 m", {"km", "km"}) == kDomain && split("1 rad", {"deg", "arcmin"}) == kNone && split("20 degC", {"K"}) == kDomain && split("1 m", {"m"}, 101) == std::unexpected(MathError::overflow), "refused");
    t.expect(q("12°34′30″").number == q("45270 arcsec").number.multiply(BigRational::from_string("1/3600").value_or(BigRational{})) && q("12°34'30\"") == q("12 deg 34 arcmin 30 arcsec") && text(q("1 h 30 min")) == "1.5 h" && text(q("-5 ft 6 in")) == "-5.5 ft" && text(q("3 m^2 500 cm^2")) == "3.05 m^2" && text(q("6ft3in")) == "6.25 ft", "read");
    const auto read = [](std::string_view x) { return text(UnitTable::standard().parse_quantity(x)); };
    t.expect(read("5 ft -3 in") == std::unexpected(MathError::syntax_error) && read("5 ft 3 s") == kDomain && read("5 ft 3") == std::unexpected(MathError::syntax_error) && read("1 rad 1 deg") == kNone && read("5 degC 3 degC") == kDomain, "not read");
    t.expect(split_quantity(q("45296.5 arcsec"), us({"deg", "arcmin", "arcsec"})).transform([](const std::vector<Quantity>& p) { return mixed_text(p, TextStyle::unicode); }) == "12°34′56.5″", "an angle");
}

auto texts(TestContext& t) -> void {
    const auto rounded = [](std::string_view x, std::size_t digits, TextStyle style = TextStyle::plain) { return rounded_text(q(x), digits, style); };
    t.expect(quantity_text(q("5/9 K")) == "5/9 K" && quantity_text(q("-0.0625 in")) == "-0.0625 in" && quantity_text(q("12")) == "12" && quantity_text(q("5 km/h"), TextStyle::unicode) == "5 km·h⁻¹" && quantity_text(q("5 km"), TextStyle::latex) == "5\\,\\mathrm{km}", "exact");
    t.expect(rounded("2/3 m", 3) == "0.667 m" && rounded("-1234567 m", 3) == "-1230000 m" && rounded("9.996 m", 3) == "10.0 m" && rounded("0 m", 3) == "0.00 m" && rounded("0.00001234 m", 2) == "0.000012 m" && rounded("0.000001234 m", 2) == "1.2e-6 m" && rounded("6.02214076e23", 4) == "6.022e23" && rounded("1.5e20 m", 1, TextStyle::latex) == "2\\cdot 10^{20}\\,\\mathrm{m}", "rounded");
    t.expect(rounded("1 m", 0) == kDomain && rounded("1 m", 101) == kDomain && rounded("99.5 m", 2) == "100 m" && rounded("1 m", 1) == "1 m", "limits");
}

auto groups(TestContext& t) -> void {
    const auto flow = pi_groups({{"rho", q("1000 kg/m^3")}, {"v", q("2 m/s")}, {"d", q("5 cm")}, {"mu", q("1 mPa s")}});
    t.expect_that(flow, [](const std::vector<PiGroup>& g) {
        return g.size() == 1 && g.front().exponents == std::map<std::string, BigInt>{{"d", BigInt::from_i64(1)}, {"mu", BigInt::from_i64(-1)}, {"rho", BigInt::from_i64(1)}, {"v", BigInt::from_i64(1)}} && std::abs(g.front().value - 1e5) < 1e-9;
    }, "the Reynolds number");
    t.expect_that(pi_groups({{"a", q("3 USD/d")}, {"b", q("2 USD")}, {"c", q("1 wk")}}), [](const std::vector<PiGroup>& g) { return g.size() == 1 && std::abs(g.front().value - 10.5) < 1e-14; }, "any dimensions");
    t.expect(pi_groups({}) == kDomain, "nothing");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.quantities")
        .test("conversion", conversion)
        .test("systems", systems)
        .test("simple", simple)
        .test("arithmetic", arithmetic)
        .test("functions", functions)
        .test("mixed", mixed)
        .test("texts", texts)
        .test("groups", groups)
        .run();
}
