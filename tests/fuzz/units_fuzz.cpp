// Fuzz tests for nimblecas.units (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Products of random units are written and read again in both characters sets, sizes obey the laws of powers and agree with a plain
// computation in double, conversions go back and forth, and any text at all is read or refused.

import std;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.ratpoly.rational;
import nimblecas.units;

using namespace nimblecas;
using namespace nimblecas::units;

namespace {

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
template <class F, class... Ts>
auto checked(F law, const Result<Ts>&... results) -> fuzz::Verdict {
    return zip_results(results...).transform(unpacked(std::move(law))).value_or(fuzz::Verdict{"an error where a value was due"});
}
auto table() -> const UnitTable& { return UnitTable::standard(); }
auto whole(std::int64_t n) -> Rational { return Rational::from_int(n); }

// All names of the table, some with a prefix.
auto names() -> const std::vector<std::string>& {
    static const std::vector<std::string> all = [] {
        std::vector<std::string> out;
        for (std::size_t g = 0; g <= static_cast<std::size_t>(UnitGroup::user); ++g) {
            for (const UnitDefinition& d : table().definitions(static_cast<UnitGroup>(g))) {
                if (!d.name.starts_with("deg") || d.name == "deg" || d.name == "degR") {  // no scale with an offset
                    out.push_back(d.name);
                    if (d.prefixes == UnitPrefixes::decimal) {
                        out.push_back("k" + d.name);
                        out.push_back("u" + d.name);
                    }
                }
            }
        }
        return out;
    }();
    return all;
}
auto fraction(fuzz::Source& s, std::int64_t most, std::uint64_t below) -> Rational {
    const auto n = static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(2 * most + 1))) - most;
    const auto d = static_cast<std::int64_t>(1 + s.below(below));
    return Rational::make(n, d).value_or(whole(1));
}
struct Written {
    std::string text;
    Unit unit;
};
auto product(fuzz::Source& s) -> Result<Written> {
    const std::uint64_t parts = 1 + s.below(4);
    return try_fold(std::views::iota(std::uint64_t{0}, parts), Written{}, [&](Written w, std::uint64_t) {
        const std::string& name = names()[s.below(names().size())];
        const Rational p = fraction(s, 4, 3);
        w.text += std::format("{}{}^({}/{})", w.text.empty() ? "" : s.chance(0.5) ? " " : "*", name, p.numerator(), p.denominator());
        return table().parse(name).and_then([&](const Unit& u) { return power_of_unit(u, p); }).and_then([&](const Unit& u) { return multiply_units(w.unit, u); }).transform([&](Unit u) { return Written{.text = w.text, .unit = std::move(u)}; });
    });
}
auto same(const Unit& a, const Unit& b) -> bool { return a.scale == b.scale && a.dimension == b.dimension; }

auto written_again(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto w = product(s);
    if (w == std::unexpected(MathError::overflow)) {
        return fuzz::skip();
    }
    const auto nothing = w.and_then([](const Written& x) { return power_of_unit(x.unit, whole(-1)).and_then([&](const Unit& u) { return multiply_units(x.unit, u); }); });
    if (nothing != std::unexpected(MathError::overflow) && nothing != Unit{}) {
        return "a unit times its inverse: " + w.value_or(Written{}).text;
    }
    const auto read = [&](TextStyle style) { return w.and_then([&](const Written& x) { return table().parse(x.unit.to_string(style)); }); };
    return checked([](const Written& x, const Unit& first, const Unit& plain, const Unit& unicode) { return verdict(same(x.unit, first) && x.unit == plain && x.unit == unicode, x.text); }, w, w.and_then([](const Written& x) { return table().parse(x.text); }), read(TextStyle::plain), read(TextStyle::unicode));
}

struct Size {
    UnitScale scale;
    double logarithm{};  // computed beside it, in double
};
auto size(fuzz::Source& s) -> Result<Size> {
    const std::uint64_t parts = 1 + s.below(3);
    return try_fold(std::views::iota(std::uint64_t{0}, parts), Size{}, [&](Size z, std::uint64_t) {
        const Rational p = fraction(s, 5, 4);
        const std::uint64_t kind = s.below(4);
        const auto above = static_cast<std::int64_t>(1 + s.below(1000));
        const auto below = static_cast<std::int64_t>(1 + s.below(50));
        const auto constant = static_cast<MeasuredConstant>(s.below(6));
        const double base = kind == 0 ? std::numbers::pi : kind == 1 ? measured_value(constant).value.to_double() : static_cast<double>(above) / static_cast<double>(below);
        const auto factor = kind == 0 ? Result<UnitScale>{UnitScale::of_pi()} : kind == 1 ? Result<UnitScale>{UnitScale::of_measured(constant)} : BigRational::make(BigInt::from_i64(above), BigInt::from_i64(below)).and_then([](const BigRational& q) { return UnitScale::of(q); });
        return factor.and_then([&](const UnitScale& f) { return f.power(p); }).and_then([&](const UnitScale& f) { return z.scale.multiply(f); }).transform([&](const UnitScale& f) {
            return Size{.scale = f, .logarithm = z.logarithm + std::log(base) * static_cast<double>(p.numerator()) / static_cast<double>(p.denominator())};
        });
    });
}
auto sizes(std::uint64_t seed, double x) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto a = size(s);
    const auto b = size(s);
    const Rational p = Rational::make(1 + static_cast<std::int64_t>(s.below(3)), 1 + static_cast<std::int64_t>(s.below(2))).value_or(whole(1));
    const auto back = whole(1).divide(p);
    const auto scale = [](const Result<Size>& z) { return z.transform([](const Size& y) { return y.scale; }); };
    const auto product = zip_results(scale(a), scale(b)).and_then(unpacked([](const UnitScale& u, const UnitScale& v) { return u.multiply(v); }));
    const auto other = zip_results(scale(b), scale(a)).and_then(unpacked([](const UnitScale& u, const UnitScale& v) { return u.multiply(v); }));
    const auto divided = zip_results(product, scale(b)).and_then(unpacked([](const UnitScale& u, const UnitScale& v) { return u.divide(v); }));
    const auto powered = zip_results(scale(a), back).and_then(unpacked([&](const UnitScale& u, const Rational& r) { return u.power(p).and_then([&](const UnitScale& v) { return v.power(r); }); }));
    const auto large = [](const auto& r) { return r == std::unexpected(MathError::overflow); };
    if (large(a) || large(b) || large(product) || large(divided) || large(powered)) {
        return fuzz::skip();
    }
    return checked([&](const Size& u, const UnitScale& uv, const UnitScale& vu, const UnitScale& d, const UnitScale& q, double value) -> fuzz::Verdict {
        if (!(uv == vu) || !(d == u.scale) || !(q == u.scale)) {
            return "the laws of powers: " + u.scale.to_string();
        }
        const double expected = x * std::exp(u.logarithm);
        return verdict(std::abs(value - expected) <= 1e-12 * std::abs(expected) * (1 + std::abs(u.logarithm)) && u.scale.relative_uncertainty() >= 0 && u.scale.is_exact() == (u.scale.relative_uncertainty() == 0), "the value of " + u.scale.to_string());
    }, a, product, other, divided, powered, scale(a).and_then([&](const UnitScale& u) { return u.times(x); }));
}

// Between units of one dimension, scales of temperature among them.
auto there_and_back(std::uint64_t seed, double x) -> fuzz::Verdict {
    fuzz::Source s(seed);
    static const std::vector<std::vector<std::string_view>> kinds{{"m", "ft", "pc", "km", "bohr", "l_P", "ft_US", "nmi"}, {"K", "degC", "degF", "degRe", "degR", "T_P"}, {"J", "eV", "BTU", "hartree", "erg", "kWh"}, {"kg", "lb", "Da", "M_sun", "m_e", "slug"}, {"rad", "deg", "arcsec", "turn", "gon"}};
    const auto& kind = kinds[s.below(kinds.size())];
    const auto pick = [&] { return table().parse(kind[s.below(kind.size())]); };
    const auto a = pick();
    const auto b = pick();
    const auto c = pick();
    const auto convert = [](const Result<double>& y, const Result<Unit>& u, const Result<Unit>& v) { return zip_results(y, u, v).and_then(unpacked([](double z, const Unit& f, const Unit& t) { return convert_value(z, f, t); })); };
    const auto direct = convert(x, a, c);
    const auto between = convert(x, a, b);
    return checked([&](double there, double back, double through, double inverse, const Unit& u, const Unit& v, double shift) -> fuzz::Verdict {
        // An offset can cancel digits: errors are measured against it too.
        const double size = std::abs(x) + 1e3 * std::abs(inverse) + 1e-300;
        if (std::abs(back - x) > 1e-14 * size || std::abs(through - there) > 1e-14 * (std::abs(there) + 2 * std::abs(shift))) {
            return "another way gives another number";
        }
        const auto exact = exact_number_of(x).and_then([&](const BigRational& q) { return convert_exactly(q, u, v); });
        return exact == std::unexpected(MathError::not_implemented) ? fuzz::pass() : checked([&](const BigRational& q) { return verdict(q.to_double() == there, "not the nearest number"); }, exact);
    }, direct, convert(between, b, a), convert(between, b, c), convert(1.0, b, a), a, c, convert(0.0, b, c).transform([&](double z) { return std::max(std::abs(z), 1e3 * std::abs(convert(1.0, b, c).value_or(0))); }));
}

// Each group is a pure number, there are as many as Buckingham's theorem says for one or two dimensions, and a product of powers is found.
auto groups(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto a = product(s);
    const auto b = product(s);
    const auto dimensions = zip_results(a, b).transform(unpacked([](const Written& x, const Written& y) { return std::vector{x.unit.dimension, y.unit.dimension, x.unit.dimension}; }));
    if (!dimensions) {
        return fuzz::skip();
    }
    return checked([&](const std::vector<Dimension>& d, const std::vector<std::vector<BigInt>>& found) -> fuzz::Verdict {
        const auto power = [](const Dimension& of, const BigInt& n) { return power_of_unit(Unit{.names = {}, .dimension = of, .scale = {}, .offset = {}}, whole(n.to_i64().value_or(0))); };
        for (const auto& g : found) {
            const auto lead = std::ranges::find_if(g, [](const BigInt& e) { return !e.is_zero(); });
            if (lead == g.end() || lead->sign() < 0) {
                return "the first exponent";
            }
            const auto all = try_fold(std::views::zip(d, g), Unit{}, [&](const Unit& u, const auto& term) { return power(std::get<0>(term), std::get<1>(term)).and_then([&](const Unit& v) { return multiply_units(u, v); }); });
            if (all.transform([](const Unit& u) { return u.dimension.empty(); }) == false) {
                return "a group with a dimension";
            }
        }
        return verdict(found.size() >= (d.front().empty() ? 2U : 1U) && found.size() <= 3 && (found.size() == 3) == (d[0].empty() && d[1].empty()), "the number of groups");
    }, dimensions, dimensions.and_then([](const std::vector<Dimension>& d) { return independent_groups(d); }));
}
auto defined(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::string first{names()[s.below(names().size())]};
    const auto n = static_cast<std::int64_t>(1 + s.below(99));
    const auto d = static_cast<std::int64_t>(1 + s.below(99));
    const auto mine = table().define("xx_one", std::format("{}/{} {}", n, d, first), UnitPrefixes::decimal).and_then([](const UnitTable& t) { return t.define("xx_two", "3 kxx_one^2"); });
    const auto direct = table().parse(first).and_then([](const Unit& u) { return power_of_unit(u, Rational::from_int(2)); });
    const auto ratio = zip_results(mine.and_then([](const UnitTable& t) { return t.parse("xx_two"); }), direct).and_then(unpacked([](const Unit& a, const Unit& b) { return unit_ratio(a, b); }));
    return checked([&](const UnitScale& r) { return verdict(r.rational() == BigRational::make(BigInt::from_i64(3'000'000 * n * n), BigInt::from_i64(d * d)).value_or(BigRational{}), first); }, ratio);
}
auto texts() -> fuzz::Domain<std::string> {
    return {.draw = [](fuzz::Source& s) {
        static const std::vector<std::string_view> pieces{"m", "kg", "degC", "^", "-", "2", "(", ")", "/", "*", " ", "1", "½", "°", "'", "\"", "µ", "Ω", "⁻", "²", "x", "_", ".", "e", "100", "bit", "\xC2", "s", "K"};
        std::string out;
        const std::uint64_t size = s.below(9);
        for (std::uint64_t i = 0; i < size; ++i) {
            out += pieces[s.below(pieces.size())];
        }
        return out;
    }, .simpler = [](const std::string& t) { return t.empty() ? std::vector<std::string>{} : std::vector<std::string>{t.substr(1), t.substr(0, t.size() - 1)}; }};
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto text = fuzz::mixed(texts(), fuzz::any_string(12), 0.3);
    const auto unit = fuzz::mapped(seeds, [](std::uint64_t seed) {
        fuzz::Source s(seed);
        return product(s).transform([](const Written& w) { return w.unit; }).value_or(Unit{});
    });
    const auto exponent = fuzz::mapped(seeds, [](std::uint64_t seed) {
        fuzz::Source s(seed);
        return fraction(s, s.chance(0.1) ? 100000 : 9, 30);
    });
    const auto answered = [](const Result<UnitTable>& r) { return r.transform([](const UnitTable& t) { return t.definitions(UnitGroup::user); }); };
    return fuzz::Suite("nimblecas.units", 150)
        .function("measured_value", [](std::int64_t c) { return measured_value(static_cast<MeasuredConstant>(c)); }, fuzz::integers(0, 7))
        .function("dimension_text", [](const Unit& u) { return dimension_text(u.dimension); }, unit)
        .function("UnitScale::of", [](std::int64_t n) { return UnitScale::of(BigRational::from_int(n)); }, fuzz::Arbitrary<std::int64_t>::make())
        .function("UnitScale::of_pi", [](std::int64_t n) { return UnitScale::of_pi().power(Rational::from_int(n)); }, fuzz::Arbitrary<std::int64_t>::make())
        .function("UnitScale::of_measured", [](std::int64_t c) { return UnitScale::of_measured(static_cast<MeasuredConstant>(c)); }, fuzz::integers(0, 5))
        .function("UnitScale::multiply", [](const Unit& a, const Unit& b) { return a.scale.multiply(b.scale); }, unit, unit)
        .function("UnitScale::divide", [](const Unit& a, const Unit& b) { return a.scale.divide(b.scale); }, unit, unit)
        .function("UnitScale::power", [](const Unit& a, const Rational& p) { return a.scale.power(p); }, unit, exponent)
        .function("UnitScale::rational", [](const Unit& a) { return a.scale.rational(); }, unit)
        .function("UnitScale::is_exact", [](const Unit& a) { return a.scale.is_exact(); }, unit)
        .function("UnitScale::times", [](const Unit& a, double x) { return a.scale.times(x); }, unit, fuzz::any_real())
        .function("UnitScale::relative_uncertainty", [](const Unit& a) { return a.scale.relative_uncertainty(); }, unit)
        .function("UnitScale::to_string", [](const Unit& a) { return a.scale.to_string(); }, unit)
        .function("Unit::to_string", [](const Unit& a, std::int64_t style) { return a.to_string(static_cast<TextStyle>(style)); }, unit, fuzz::integers(0, 3))
        .function("multiply_units", multiply_units, unit, unit)
        .function("power_of_unit", power_of_unit, unit, exponent)
        .function("are_compatible", are_compatible, unit, unit)
        .function("unit_ratio", [](const Unit& a, std::int64_t k) { return power_of_unit(a, Rational::from_int(k)).and_then([&](const Unit& b) { return unit_ratio(a, b); }); }, unit, fuzz::integers(1, 2))
        .function("convert_value", [](double x, const Unit& a) { return convert_value(x, a, a); }, fuzz::any_real(), unit)
        .function("convert_exactly", [](double x, const Unit& a) { return exact_number_of(x).and_then([&](const BigRational& q) { return convert_exactly(q, a, a); }); }, fuzz::any_real(), unit)
        .function("UnitTable::standard", [](std::int64_t) { return UnitTable::standard().definitions(UnitGroup::si); }, fuzz::integers(0, 1))
        .function("UnitTable::parse", [](const std::string& t) { return table().parse(t); }, text)
        .function("UnitTable::parse_quantity", [](const std::string& t) { return table().parse_quantity(t); }, text)
        .function("UnitTable::define", [=](const std::string& name, const std::string& t, std::int64_t p) { return answered(table().define(name, t, static_cast<UnitPrefixes>(p))); }, fuzz::one_of(std::vector<std::string>{"xx", "m", "x_", "", "x1", "ft", "xyz"}), text, fuzz::integers(0, 2))
        .function("UnitTable::define_base", [=](const std::string& name) { return answered(table().define_base(name)); }, fuzz::one_of(std::vector<std::string>{"xx", "m", "", "x "}))
        .function("UnitTable::define_scale", [=](const std::string& t, const std::string& zero) { return answered(table().define_scale("xx", t, zero)); }, fuzz::one_of(std::vector<std::string>{"2 K", "", "degC", "1/3 kg"}), fuzz::one_of(std::vector<std::string>{"0", "-1.5", "x"}))
        .function("UnitTable::definitions", [](std::int64_t g) { return table().definitions(static_cast<UnitGroup>(g)); }, fuzz::integers(0, 20))
        .function("UnitTable::definition_of", [](const std::string& t) { return table().definition_of(t); }, text)
        .function("independent_groups", [](const Unit& a, const Unit& b) { return independent_groups(std::vector{a.dimension, b.dimension, Dimension{}}); }, unit, unit)
        .function("product_exponents", [](const Unit& a, const Unit& b) { return product_exponents(a.dimension, std::vector{a.dimension, b.dimension}); }, unit, unit)
        .function("read_number", [](const std::string& t) { return read_number(t); }, fuzz::one_of(std::vector<std::string>{"1", "-2.5e3", "1/3", "1/0", "e", "", "1e5001", ".", "7.e-2", "1e+"}))
        .function("exact_number_of", exact_number_of, fuzz::any_real())
        .law("written_again", written_again, seeds)
        .law("sizes", sizes, seeds, fuzz::magnitudes(-3, 3, true))
        .law("there_and_back", there_and_back, seeds, fuzz::magnitudes(-2, 5, true))
        .law("groups", groups, seeds)
        .law("defined", defined, seeds)
        .law("exact_doubles", [](double x) { return !std::isfinite(x) ? fuzz::skip() : checked([&](const BigRational& q) { return verdict(q.to_double() == x, "not the double again"); }, exact_number_of(x)); }, fuzz::any_real())
        .run();
}
