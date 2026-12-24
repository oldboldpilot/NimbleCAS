// Tests for nimblecas.units. Conversion factors from NIST Special Publication 811 (2008), appendix B.8, or by hand from the definitions;
// constants from the CODATA 2022 list (physics.nist.gov/constants), which gives them independently of the six from which they are
// computed here.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;
import nimblecas.testing;
import nimblecas.units;

using namespace nimblecas;
using namespace nimblecas::units;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kSyntax = std::unexpected(MathError::syntax_error);
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kLarge = std::unexpected(MathError::overflow);

auto table() -> const UnitTable& { return UnitTable::standard(); }
auto q(std::string_view text) -> BigRational { return read_number(text).value_or(BigRational{}); }
auto whole(std::int64_t n) -> Rational { return Rational::from_int(n); }
auto convert(double x, std::string_view a, std::string_view b, const UnitTable& t = table()) -> Result<double> {
    return zip_results(t.parse(a), t.parse(b)).and_then(unpacked([&](const Unit& u, const Unit& v) { return convert_value(x, u, v); }));
}
auto exactly(std::string_view a, std::string_view b) -> Result<BigRational> {
    return zip_results(table().parse(a), table().parse(b)).and_then(unpacked([](const Unit& u, const Unit& v) { return convert_exactly(BigRational::from_int(1), u, v); }));
}
auto near(const Result<double>& got, double want, double relative = 4e-16) -> bool {
    return got.transform([&](double x) { return std::abs(x - want) <= relative * std::abs(want); }).value_or(false);
}
auto text_of(std::string_view unit, TextStyle style = TextStyle::plain) -> Result<std::string> {
    return table().parse(unit).transform([&](const Unit& u) { return u.to_string(style); });
}

auto numbers(TestContext& t) -> void {
    t.expect(read_number("-1.50e2") == BigRational::from_int(-150) && read_number("5/9") == BigRational::from_string("5/9") && read_number(".5") == BigRational::from_string("1/2") && read_number("+7.") == BigRational::from_int(7), "read");
    t.expect(read_number("") == kSyntax && read_number("1e") == kSyntax && read_number("1/") == kSyntax && read_number("1 2") == kSyntax && read_number("-") == kSyntax && read_number("1e9999") == kLarge && read_number(std::string(1001, '1')) == kLarge && read_number("1/0") == std::unexpected(MathError::division_by_zero), "refused");
    t.expect(exact_number_of(0.1) == BigRational::from_string("3602879701896397/36028797018963968") && exact_number_of(-0.0) == BigRational{} && exact_number_of(5e-324).transform([](const BigRational& x) { return x.to_double(); }) == 5e-324 && exact_number_of(std::numeric_limits<double>::infinity()) == kDomain, "doubles");
}

auto exact(TestContext& t) -> void {
    const std::vector<std::tuple<std::string_view, std::string_view, std::string_view>> rows{
        {"acre", "m^2", "4046.8564224"}, {"bushel", "L", "35.23907016688"}, {"bbl", "L", "158.987294928"}, {"gal", "L", "3.785411784"}, {"floz", "mL", "29.5735295625"}, {"cup", "mL", "236.5882365"}, {"tsp", "tbsp", "1/3"},
        {"gal_UK", "L", "4.54609"}, {"pint_UK", "mL", "568.26125"}, {"floz_UK", "mL", "28.4130625"}, {"ton_UK", "kg", "1016.0469088"}, {"ton", "kg", "907.18474"}, {"cwt_UK", "lb", "112"}, {"stone", "kg", "6.35029318"},
        {"gr", "mg", "64.79891"}, {"ozt", "g", "31.1034768"}, {"carat", "mg", "200"}, {"lbt", "ozt", "12"}, {"pdl", "N", "0.138254954376"}, {"kip", "kN", "4.4482216152605"}, {"hp_metric", "W", "735.49875"},
        {"BTU_th", "cal", "45359.237/180"}, {"inHg", "Pa", "3386.388640341"}, {"inAq", "Pa", "249.08891"}, {"torr", "Pa", "101325/760"}, {"therm", "MJ", "105.505585262"}, {"nmi", "m", "1852"}, {"knot", "m/s", "463/900"},
        {"furlong", "yd", "220"}, {"rod", "ft", "16.5"}, {"mi", "chain", "80"}, {"league", "mi", "3"}, {"fathom", "ft", "6"}, {"point", "pica", "1/12"}, {"mi_US", "km", "1609.344 "}, {"yr", "s", "31557600"}, {"ly", "m", "9460730472580800"},
        {"dyn", "N", "1e-5"}, {"P", "Pa s", "0.1"}, {"cSt", "mm^2/s", "1"}, {"kG", "T", "0.1"}, {"Ci", "GBq", "37"}, {"R", "uC/g", "0.258"}, {"mrem", "uSv", "10"}, {"statV", "V", "299.792458"}, {"statC", "C", "1/2997924580"}, {"barn", "fm^2", "100"},
        {"kWh", "MJ", "3.6"}, {"mAh", "C", "3.6"}, {"calIT", "J", "4.1868"}, {"kgf/cm^2", "kPa", "98.0665"}, {"denier", "mg/m", "1/9"}, {"turn", "deg", "360"}, {"gon", "deg", "0.9"}, {"deg", "arcsec", "3600"}, {"rpm", "deg/s", "6"},
        {"mil_NATO", "turn", "1/6400"}, {"sqdeg", "arcmin^2", "3600"}, {"GiB", "bit", "8589934592"}, {"MB", "kB", "1000"}, {"percent", "ppm", "10000"}, {"Jy", "erg s^-1 cm^-2 Hz^-1", "1e-23"}, {"degF", "degC", "-155/9"}, {"degRe", "degC", "5/4"},
        {"hartree", "rydberg", "2"}, {"m_e c_light^2", "hartree alpha^-2", "1"}, {"l_P/t_P", "c_light", "1"}, {"m_P l_P c_light", "h_bar", "1"}, {"bohr", "h_bar/(m_e c_light alpha)", "1"}, {"USD/EUR", "USD EUR^-1", "1"},
    };
    for (const auto& [a, b, want] : rows) {
        if (want == "1609.344 ") {
            t.expect(exactly(a, b) == BigRational::from_string("6336000/3937").transform([](const BigRational& m) { return m.multiply(q("1e-3")); }), "the mile of the survey");
        } else if (b != "4 ") {
            const auto [above, below] = want.contains('.') && want.contains('/') ? std::pair{want.substr(0, want.find('/')), want.substr(want.find('/') + 1)} : std::pair{want, std::string_view{"1"}};
            t.expect(exactly(a, b) == q(above).divide(q(below)), std::format("{} in {}", a, b));
        }
    }
    t.expect(exactly("m", "s") == kDomain && exactly("deg", "rad") == std::unexpected(MathError::not_implemented) && exactly("Da", "kg") == std::unexpected(MathError::not_implemented), "no rational number");
}

auto irrational(TestContext& t) -> void {
    t.expect(near(convert(1, "deg", "rad"), std::numbers::pi / 180) && near(convert(1, "arcsec", "urad"), 4.84813681109536) && near(convert(1, "pc", "m"), 3.0856775814913673e16) && near(convert(1, "lambert", "cd/m^2"), 3183.098861837907) && near(convert(1, "Oe", "A/m"), 79.57747154594767), "with pi");
    t.expect(near(convert(1, "D", "C m"), 3.3356409519815204e-30) && near(convert(1, "darcy", "m^2"), 9.869232667160129e-13) && near(convert(1, "ton_ref", "W"), 3516.852842066667), "long fractions");
    t.expect(near(convert(100, "degC", "degF"), 212) && convert(-40, "degF", "degC") == -40.0 && near(convert(80, "degRe", "K"), 373.15) && near(convert(2, "degC", "T_P"), 1.942082e-30, 1e-4), "temperatures");
    t.expect(convert(1e308, "km", "m") == kLarge && convert(std::numeric_limits<double>::quiet_NaN(), "m", "ft") == kDomain && convert(1, "km^(1/3)", "m^(1/3)") == 10.0 && convert(1, "m^(1/2)", "cm^(1/2)") == 10.0 && near(convert(1, "Qm^(1/7)", "qm^(1/7)"), std::pow(10.0, 60.0 / 7), 2e-15) && near(convert(1, "Qm^(20/7)", "m^(20/7)"), std::pow(10.0, 600.0 / 7), 1e-13) && near(convert(1, "qm^(20/7)", "m^(20/7)"), std::pow(10.0, -600.0 / 7), 1e-13), "roots, and the ends of the range");
}

auto constants(TestContext& t) -> void {
    // The value and the standard uncertainty, from the list.
    struct Listed {
        std::string_view unit;
        std::string_view in;
        double value;
        double uncertainty;
    };
    const std::vector<Listed> list{{"m_e", "kg", 9.1093837139e-31, 28e-41}, {"m_u", "kg", 1.66053906892e-27, 52e-38}, {"m_p", "kg", 1.67262192595e-27, 52e-38}, {"m_n", "kg", 1.67492750056e-27, 85e-38}, {"bohr", "m", 5.29177210544e-11, 82e-22},
                                   {"hartree", "J", 4.3597447222060e-18, 48e-31}, {"mu_B", "J/T", 9.2740100657e-24, 29e-34}, {"mu_N", "J/T", 5.0507837393e-27, 16e-37}, {"eps_vac", "F/m", 8.8541878188e-12, 14e-22}, {"mu_vac", "N/A^2", 1.25663706127e-6, 20e-17},
                                   {"l_P", "m", 1.616255e-35, 18e-41}, {"m_P", "kg", 2.176434e-8, 24e-14}, {"t_P", "s", 5.391247e-44, 60e-50}, {"T_P", "K", 1.416784e32, 16e26}};
    for (const Listed& c : list) {
        t.expect(near(convert(1, c.unit, c.in), c.value, 0.6 * c.uncertainty / c.value), std::format("{}: the value", c.unit));
        // A bound: the list has less where errors are not correlated, as for m_n, and rounds to two digits.
        const double bound = table().parse(c.unit).transform([&](const Unit& u) { return u.scale.relative_uncertainty() * c.value; }).value_or(0);
        t.expect(bound > 0.93 * c.uncertainty && bound < 1.5 * c.uncertainty, std::format("{}: the uncertainty {}", c.unit, bound));
    }
    t.expect(near(convert(1, "sigma_SB", "W m^-2 K^-4"), 5.670374419e-8, 1e-10) && near(convert(1, "R_gas", "J mol^-1 K^-1"), 8.31446261815324) && near(convert(1, "F_far", "C/mol"), 96485.33212331001), "exact ones");
    t.expect(near(convert(1, "M_sun", "kg"), 1.988409870698051e30, 1e-12), "the mass of the sun by its nominal parameter");
    // Constants cancel: a proton in electrons depends on the two relative masses only.
    t.expect(table().parse("m_p/m_e").transform([](const Unit& u) { return u.scale.to_string(); }) == "A_e^-1 A_p" && near(convert(1, "m_p", "m_e"), 1836.152673426, 2e-11) && table().parse("Da/m_u").transform([](const Unit& u) { return u.scale == UnitScale{}; }) == true, "ratios");
}

auto reading(TestContext& t) -> void {
    const auto same = [](std::string_view a, std::string_view b) { return zip_results(table().parse(a), table().parse(b)).transform(unpacked([](const Unit& u, const Unit& v) { return u.scale == v.scale && u.dimension == v.dimension; })).value_or(false); };
    t.expect(same("µm", "um") && same("kΩ", "kohm") && same("kΩ·m", "kohm m") && same("m² s⁻¹", "m^2/s") && same("°", "deg") && same("%", "percent") && same("Å", "angstrom") && same("m×s", "m s"), "other characters");
    t.expect(same("J/(mol K)", "J mol^-1 K^-1") && same("m^(1/2) m^(1/2)", "m") && same("(m^2)^(1/2)", "m") && same("1/s", "Hz") && same("m^0", "1") && same("(kg)(m)", "kg*m"), "products");
    t.expect(table().parse("J/mol K") == kSyntax && table().parse("m^") == kSyntax && table().parse("m^(1/2") == kSyntax && table().parse("(m") == kSyntax && table().parse("m)") == kSyntax && table().parse("") == kSyntax && table().parse("2 m") == kSyntax && table().parse("5'") == kSyntax, "no units");
    t.expect(table().parse("J/degC") == kDomain && table().parse("degC^2") == kDomain && table().parse("m^101") == kLarge && table().parse("m^(1/25)") == kLarge && table().parse("(m^100)^3") == kLarge && table().parse("degC").has_value(), "limits");
    const auto multiple = [](std::string_view text) { return table().parse_quantity(text).transform([](const Quantity& m) { return std::pair{m.number.to_string(), m.unit.to_string()}; }); };
    using Parts = std::pair<std::string, std::string>;
    t.expect(multiple("5/9 K") == Parts{"5/9", "K"} && multiple("3 /s") == Parts{"3", "s^-1"} && multiple("1 erg") == Parts{"1", "erg"} && multiple("-2.5e-1km") == Parts{"-1/4", "km"} && multiple("7") == Parts{"7", "1"} && multiple("ft") == Parts{"1", "ft"} && multiple(" ") == kSyntax && multiple("/s") == kSyntax, "with a number");
    t.expect(text_of("km/h") == "km h^-1" && text_of("m^(1/2) s m") == "m^(3/2) s" && text_of("m/m") == "1" && text_of("km/h", TextStyle::unicode) == "km·h⁻¹" && text_of("uohm m^2", TextStyle::unicode) == "µΩ·m²", "text");
    t.expect(text_of("km/s^2", TextStyle::latex) == "\\mathrm{km}\\,\\mathrm{s}^{-2}" && text_of("um", TextStyle::latex) == "\\mu \\mathrm{m}", "LaTeX");
    t.expect(table().parse("USD bit kg/A").transform([](const Unit& u) { return dimension_text(u.dimension); }) == "kg A^-1 USD bit" && dimension_text({}) == "1", "dimensions");
}

auto mixed(TestContext& t) -> void {
    const auto read = [](std::string_view text) { return table().parse_quantity(text).transform([](const Quantity& q) { return q.number.to_string() + " " + q.unit.to_string(); }); };
    t.expect(read("5 ft 11 in") == "71/12 ft" && read("-5 ft 6 in") == "-11/2 ft" && read("3 m^2 500 cm^2") == "61/20 m^2" && read("12°34′30″") == "503/40 deg" && read("(m)2 cm") == "51/50 m", "sums of parts");
    t.expect(read("5 ft -3 in") == kSyntax && read("5 ft 3 s") == kDomain && read("5 ft 3") == kSyntax && read("5 degC 3 K") == kDomain, "no parts");
}

auto groups(TestContext& t) -> void {
    const auto dimensions = [](std::initializer_list<std::string_view> names) {
        std::vector<Dimension> out;
        for (const std::string_view name : names) {
            out.push_back(table().parse(name).value_or(Unit{}).dimension);
        }
        return out;
    };
    const auto found = [&](std::initializer_list<std::string_view> names) {
        return independent_groups(dimensions(names)).transform([](const auto& all) {
            std::string out;
            for (const std::vector<BigInt>& g : all) {
                for (const BigInt& e : g) {
                    out += e.to_string() + " ";
                }
                out += "| ";
            }
            return out;
        });
    };
    // The period of a pendulum, t^2 g / l; and the area of a square.
    t.expect(found({"s", "m/s^2", "m", "kg"}) == "2 1 -1 0 | " && found({"m", "m^2"}) == "2 -1 | " && found({"m", "s"}) == "" && found({"rad", "USD"}) == "1 0 | " && found({}) == kDomain, "Buckingham's theorem");
    const auto exponents = [&](std::string_view target, std::initializer_list<std::string_view> names) {
        return product_exponents(table().parse(target).value_or(Unit{}).dimension, dimensions(names)).transform([](const std::vector<BigRational>& e) { return e | std::views::transform([](const BigRational& x) { return x.to_string() + " "; }) | std::views::join | std::ranges::to<std::string>(); });
    };
    t.expect(exponents("s", {"m", "m/s^2"}) == "1/2 -1/2 " && exponents("kg", {"m", "s"}) == kDomain && exponents("m", {"m", "km"}) == std::unexpected(MathError::undefined_value) && exponents("rad", {"m"}) == "0 ", "a product with a dimension");
}

auto tables(TestContext& t) -> void {
    // Every definition can be read, and gives the unit.
    std::vector<UnitDefinition> all;
    for (std::size_t g = 0; g <= static_cast<std::size_t>(UnitGroup::user); ++g) {
        all.append_range(table().definitions(static_cast<UnitGroup>(g)));
    }
    t.expect(all.size() == 401 && table().definitions(UnitGroup::currency).size() == 155, std::format("{} units, {} currencies", all.size(), table().definitions(UnitGroup::currency).size()));
    for (const UnitDefinition& d : all | std::views::filter([](const UnitDefinition& x) { return !x.definition.empty(); })) {
        const auto same = zip_results(table().parse_quantity(d.definition), table().parse(d.name)).and_then(unpacked([](const Quantity& m, const Unit& u) {
            return UnitScale::of(m.number).and_then([&](const UnitScale& s) { return s.multiply(m.unit.scale); }).transform([&](const UnitScale& s) { return s == u.scale && u.dimension == m.unit.dimension; });
        }));
        t.expect(same == true, d.name);
    }
    t.expect(table().definition_of("ft") == UnitDefinition{.name = "ft", .definition = "12 in", .prefixes = UnitPrefixes::none, .group = UnitGroup::customary} && !table().definition_of("km"), "one definition");

    // No text can be read in two ways, but "ft": a foot, and a femtotonne.
    std::map<std::string, int> readings;
    for (const UnitDefinition& d : all) {
        ++readings[d.name];
        for (const std::string_view p : {"q", "r", "y", "z", "a", "f", "p", "n", "u", "m", "c", "da", "d", "h", "k", "M", "G", "T", "P", "E", "Z", "Y", "R", "Q", "Ki", "Mi", "Gi", "Ti", "Pi", "Ei", "Zi", "Yi"}) {
            const bool binary = p.ends_with('i');
            const bool large = p.size() == 1 && std::string_view{"kMGTPEZYRQ"}.contains(p.front());
            if (d.prefixes == UnitPrefixes::decimal ? !binary : d.prefixes == UnitPrefixes::data && (binary || large)) {
                ++readings[std::string{p} + d.name];
            }
        }
    }
    t.expect(std::ranges::all_of(readings, [](const auto& r) { return table().parse(r.first).has_value(); }), "all of them are read");
    std::erase_if(readings, [](const auto& r) { return r.second == 1; });
    t.expect(readings == std::map<std::string, int>{{"ft", 2}}, "one reading for each text");
}

auto of_the_user(TestContext& t) -> void {
    const auto own = table()
                         .define("smoot", "67 in", UnitPrefixes::decimal)
                         .and_then([](const UnitTable& a) { return a.define_base("widget"); })
                         .and_then([](const UnitTable& a) { return a.define_scale("degN", "100/33 K", "273.15"); })
                         .and_then([](const UnitTable& a) { return a.define("widget_rate", "12 widget/h"); });
    const auto answer = [](const Result<UnitTable>& r) { return r.transform([](const UnitTable&) { return true; }); };
    t.with(own, "a table of the user", [&](const UnitTable& mine) {
        t.expect(near(convert(1, "ksmoot", "m", mine), 1701.8) && near(convert(33, "degN", "degC", mine), 100) && near(convert(1, "widget_rate", "widget/min", mine), 0.2) && convert(1, "widget", "m", mine) == kDomain, "its units");
        t.expect(answer(mine.define("smoot", "1 m")) == kDomain && answer(mine.define("oot", "1 m", UnitPrefixes::decimal)) == true && mine.definitions(UnitGroup::user).size() == 4 && table().definitions(UnitGroup::user).empty(), "the standard table stays as it is");
    });
    t.expect(answer(table().define("mm", "1 m")) == kDomain && answer(table().define("t", "1 m")) == kDomain && answer(table().define("m_x", "2 degC")) == kDomain && answer(table().define("a", "1 m", UnitPrefixes::decimal)) == kDomain, "names that are taken: with a prefix, \"a\" would give \"da\" and \"ha\"");
    t.expect(answer(table().define("x2", "1 m")) == kSyntax && answer(table().define("", "1 m")) == kSyntax && answer(table().define("xx", "-3 m")) == kDomain && answer(table().define("xx", "0 m")) == kDomain && answer(table().define("xx", "3 parsnip")) == kSyntax && answer(table().define("xx", " ")) == kSyntax, "refused");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.units")
        .test("numbers", numbers)
        .test("exact", exact)
        .test("irrational", irrational)
        .test("constants", constants)
        .test("reading", reading)
        .test("mixed", mixed)
        .test("groups", groups)
        .test("tables", tables)
        .test("of the user", of_the_user)
        .run();
}
