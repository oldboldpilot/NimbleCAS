// NimbleCAS units of measurement: products of units, conversion, text.
// @author Olumuyiwa Oluwasanmi

module nimblecas.units;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;

namespace nimblecas::units {
namespace {

using Signs = std::pair<std::string_view, std::string_view>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto one() -> Rational { return Rational::from_int(1); }
auto has_offset(const Unit& u) -> bool { return !u.offset.is_zero(); }

// "^-2", "^(1/2)", or nothing for 1.
auto plain_power(const Rational& p) -> std::string {
    return p == one() ? "" : p.is_integer() ? std::format("^{}", p.numerator()) : std::format("^({}/{})", p.numerator(), p.denominator());
}
auto raised_power(const Rational& p) -> std::string {
    if (p == one() || !p.is_integer()) {
        return plain_power(p);  // there are no characters for a raised fraction
    }
    constexpr std::array<std::string_view, 10> kRaised{"⁰", "¹", "²", "³", "⁴", "⁵", "⁶", "⁷", "⁸", "⁹"};
    std::string out;
    for (const char c : std::to_string(p.numerator())) {
        out += c == '-' ? std::string_view{"⁻"} : kRaised.at(static_cast<std::size_t>(c - '0'));
    }
    return out;
}
auto latex_power(const Rational& p) -> std::string {
    return p == one() ? "" : p.is_integer() ? std::format("^{{{}}}", p.numerator()) : std::format("^{{{}/{}}}", p.numerator(), p.denominator());
}

auto lookup(std::span<const Signs> signs, std::string_view name) -> std::optional<std::string> {
    const auto it = std::ranges::find(signs, name, &Signs::first);
    return it == signs.end() ? std::nullopt : std::optional{std::string{it->second}};
}
// Short names with the prefix for micro. No longer name of the table begins with it.
auto is_micro(std::string_view name) -> bool { return name.size() > 1 && name.size() <= 5 && name.starts_with('u'); }

auto unicode_name(std::string_view name) -> std::string {
    constexpr std::array<Signs, 12> kSigns{{{"deg", "°"}, {"degC", "°C"}, {"degF", "°F"}, {"arcmin", "′"}, {"arcsec", "″"}, {"percent", "%"},
                                            {"permille", "‰"}, {"angstrom", "Å"}, {"h_bar", "ħ"}, {"alpha", "α"}, {"pi", "π"}, {"ohm", "Ω"}}};
    if (const auto sign = lookup(kSigns, name)) {
        return *sign;
    }
    const bool ohms = name.ends_with("ohm") && name.size() == 4;
    const std::string rest{ohms ? "Ω" : is_micro(name) ? name.substr(1) : name};
    return is_micro(name) ? "µ" + rest : ohms ? std::string{name.substr(0, 1)} + rest : rest;
}
auto latex_name(std::string_view name) -> std::string {
    constexpr std::array<Signs, 10> kSigns{{{"deg", "{}^{\\circ}"}, {"degC", "{}^{\\circ}\\mathrm{C}"}, {"degF", "{}^{\\circ}\\mathrm{F}"}, {"arcmin", "{}^{\\prime}"}, {"arcsec", "{}^{\\prime\\prime}"},
                                            {"percent", "\\%"}, {"h_bar", "\\hbar"}, {"alpha", "\\alpha"}, {"pi", "\\pi"}, {"ohm", "\\Omega"}}};
    if (const auto sign = lookup(kSigns, name)) {
        return *sign;
    }
    if (is_micro(name)) {
        return "\\mu " + latex_name(name.substr(1));
    }
    std::string out = "\\mathrm{";
    for (const char c : name) {
        out += c == '_' ? std::string{"\\_"} : std::string(1, c);
    }
    return out + "}";
}

auto joined(std::vector<NamedPower> names, const std::vector<NamedPower>& more) -> Result<std::vector<NamedPower>> {
    return try_for_each(more, [&](const NamedPower& n) -> Result<void> {
               const auto it = std::ranges::find(names, n.name, &NamedPower::name);
               if (it == names.end()) {
                   names.push_back(n);
                   return {};
               }
               return it->power.add(n.power).transform(assign_to(it->power));
           })
        .transform([&] {
            std::erase_if(names, [](const NamedPower& n) { return n.power.is_zero(); });
            return std::move(names);
        });
}
auto joined(Dimension dimension, const Dimension& more) -> Result<Dimension> {
    return try_for_each(more, [&](const auto& d) {
               Rational& own = dimension[d.first];
               return own.add(d.second).transform(assign_to(own));
           })
        .transform([&] {
            std::erase_if(dimension, [](const auto& d) { return d.second.is_zero(); });
            return std::move(dimension);
        });
}

}  // namespace

auto dimension_text(const Dimension& dimension) -> std::string {
    constexpr std::array<std::string_view, 7> kFirst{"kg", "m", "s", "A", "K", "mol", "cd"};
    std::string out;
    const auto add = [&](std::string_view name, const Rational& p) { out += std::format("{}{}{}", out.empty() ? "" : " ", name, plain_power(p)); };
    for (const std::string_view name : kFirst) {
        if (const auto it = dimension.find(std::string{name}); it != dimension.end()) {
            add(name, it->second);
        }
    }
    for (const auto& [name, p] : dimension) {
        if (!std::ranges::contains(kFirst, std::string_view{name})) {
            add(name, p);
        }
    }
    return out.empty() ? "1" : out;
}

auto Unit::to_string(TextStyle style) const -> std::string {
    std::string out;
    for (const auto& [name, p] : names) {
        const bool first = out.empty();
        switch (style) {
            case TextStyle::plain: out += std::format("{}{}{}", first ? "" : " ", name, plain_power(p)); break;
            case TextStyle::unicode: out += std::format("{}{}{}", first ? "" : "·", unicode_name(name), raised_power(p)); break;
            case TextStyle::latex: out += std::format("{}{}{}", first ? "" : "\\,", latex_name(name), latex_power(p)); break;
        }
    }
    return out.empty() ? "1" : out;
}

auto multiply_units(const Unit& a, const Unit& b) -> Result<Unit> {
    if (a == Unit{} || b == Unit{}) {
        return a == Unit{} ? b : a;
    }
    return require(!has_offset(a) && !has_offset(b)).and_then([&] { return zip_results(joined(a.names, b.names), joined(a.dimension, b.dimension), a.scale.multiply(b.scale)); }).transform(unpacked([](std::vector<NamedPower> names, Dimension dimension, UnitScale scale) {
        return Unit{.names = std::move(names), .dimension = std::move(dimension), .scale = std::move(scale), .offset = {}};
    }));
}
auto power_of_unit(const Unit& unit, const Rational& exponent) -> Result<Unit> {
    if (exponent == one()) {
        return unit;
    }
    return require(!has_offset(unit)).and_then([&]() -> Result<Unit> {
        if (exponent.is_zero()) {
            return Unit{};
        }
        Unit out = unit;
        return unit.scale.power(exponent)
            .transform(assign_to(out.scale))
            .and_then([&] { return try_for_each(out.names, [&](NamedPower& n) { return n.power.multiply(exponent).transform(assign_to(n.power)); }); })
            .and_then([&] { return try_for_each(out.dimension, [&](auto& d) { return d.second.multiply(exponent).transform(assign_to(d.second)); }); })
            .transform([&] { return std::move(out); });
    });
}

auto are_compatible(const Unit& a, const Unit& b) -> bool { return a.dimension == b.dimension; }
auto unit_ratio(const Unit& a, const Unit& b) -> Result<UnitScale> {
    return require(are_compatible(a, b)).and_then([&] { return a.scale.divide(b.scale); });
}
auto convert_value(double x, const Unit& a, const Unit& b) -> Result<double> {
    return unit_ratio(a, b).and_then([&](const UnitScale& ratio) -> Result<double> {
        if (!has_offset(a) && !has_offset(b)) {
            return ratio.times(x);
        }
        // A scale with an offset has a rational size; the other unit may have none, as T_P.
        if (const auto size = b.scale.rational()) {
            return a.offset.subtract(b.offset).divide(*size).and_then([&](const BigRational& shift) { return ratio.times(x, shift); });
        }
        return zip_results(a.scale.times(x, a.offset), UnitScale{}.divide(b.scale)).and_then(unpacked([](double kelvin, const UnitScale& inverse) { return inverse.times(kelvin); }));
    });
}
auto convert_exactly(const BigRational& x, const Unit& a, const Unit& b) -> Result<BigRational> {
    return unit_ratio(a, b).and_then([&](const UnitScale& ratio) -> Result<BigRational> {
        const auto q = ratio.rational();
        const auto size = b.scale.rational();
        const bool shifted = has_offset(a) || has_offset(b);
        if (!q || (shifted && !size)) {
            return std::unexpected(MathError::not_implemented);
        }
        const BigRational out = x.multiply(*q);
        return shifted ? a.offset.subtract(b.offset).divide(*size).transform([&](const BigRational& shift) { return out.add(shift); }) : Result<BigRational>{out};
    });
}

}  // namespace nimblecas::units
