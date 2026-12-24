// Fuzz tests for nimblecas.quantities (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws of arithmetic hold exactly for random quantities, every conversion keeps the size in base units of the SI, parts of a mixed
// unit add up again, and text is read back.

import std;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.quantities;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.units;

using namespace nimblecas;
using namespace nimblecas::quantities;

namespace {

using Names = std::vector<std::string_view>;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
template <class F, class... Ts>
auto checked(F law, const Result<Ts>&... results) -> fuzz::Verdict {
    return zip_results(results...).transform(unpacked(std::move(law))).value_or(fuzz::Verdict{"an error where a value was due"});
}
auto unit_of(std::string_view text) -> Unit { return UnitTable::standard().parse(text).value_or(Unit{}); }
auto units_of(const Names& names) -> std::vector<Unit> { return names | std::views::transform(unit_of) | std::ranges::to<std::vector<Unit>>(); }
auto pick(fuzz::Source& s, const Names& names) -> std::string_view { return names[s.below(names.size())]; }
auto number(fuzz::Source& s, std::int64_t most, std::int64_t below) -> BigRational {
    const auto n = static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(2 * most + 1))) - most;
    const auto d = static_cast<std::int64_t>(1 + s.below(static_cast<std::uint64_t>(below)));
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto size_of(const BigRational& x) -> BigRational { return x.sign() < 0 ? x.negate() : x; }
auto power_of_ten(std::int64_t n) -> BigRational { return BigRational::from_int(10).pow(n).value_or(BigRational{}); }

// Units with rational ratios, a kind for each dimension.
auto kinds() -> const std::vector<Names>& {
    static const std::vector<Names> all{{"m", "ft", "km", "nmi", "mil"}, {"s", "h", "ms", "wk"}, {"kg", "lb", "t", "oz"}, {"J", "kWh", "erg", "BTU"}, {"N", "lbf", "dyn"}, {"V", "mV", "kV"},
                                        {"ohm", "Mohm"}, {"USD"}, {"bit", "KiB"}, {"K", "degR"}, {"percent", "ppm"}};
    return all;
}
auto quantity_in(fuzz::Source& s, const Names& names) -> Quantity {
    const auto unit = pick(s, names);
    return {.number = number(s, 5000, 60), .unit = unit_of(unit)};
}
auto quantity(fuzz::Source& s) -> Quantity { return quantity_in(s, kinds()[s.below(kinds().size())]); }
// The size in base units.
auto in_base(const Quantity& q) -> BigRational { return q.number.multiply(q.unit.scale.rational().value_or(BigRational{})); }

auto arithmetic(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Names& names = kinds()[s.below(kinds().size())];
    const Quantity a = quantity_in(s, names);
    const Quantity b = quantity_in(s, names);
    const Quantity c = quantity(s);
    const auto sum = sum_of(a, b);
    const auto product = product_of(a, c);
    const auto power = Rational::from_int(static_cast<std::int64_t>(1 + s.below(3)));
    const auto root = zip_results(Rational::from_int(1).divide(power), power_of(a, power)).and_then(unpacked([](const Rational& r, const Quantity& p) { return power_of(p, r); }));
    const Quantity size{.number = size_of(a.number), .unit = a.unit};
    const fuzz::Verdict first = checked([&](const Quantity& ab, const Quantity& back, const Quantity& ac, const Quantity& r, std::strong_ordering order, std::strong_ordering other) -> fuzz::Verdict {
        if (in_base(ab) != in_base(a).add(in_base(b)) || back != a) {
            return "a sum";
        }
        if (in_base(ac) != in_base(a).multiply(in_base(c))) {
            return "a product";
        }
        if (r != (power == Rational::from_int(2) ? size : a)) {
            return "a root of a power";
        }
        const int sign = in_base(a).subtract(in_base(b)).sign();
        return verdict((order < 0) == (sign < 0) && (order > 0) == (sign > 0) && (other < 0) == (sign > 0), "an order");
    }, sum, sum.and_then([&](const Quantity& x) { return difference_of(x, b); }), product, root, compare_quantities(a, b), compare_quantities(b, a));
    if (first) {
        return first;
    }
    const auto quotient = product.and_then([&](const Quantity& x) { return quotient_of(x, c); });
    return c.number.is_zero() ? verdict(quotient == std::unexpected(MathError::division_by_zero), "division by 0") : checked([&](const Quantity& x) { return verdict(x == a, "a quotient"); }, quotient);
}

auto conversions(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Quantity a = quantity(s);
    const Quantity b = quantity(s);
    const auto system = static_cast<UnitSystem>(s.below(8));
    const auto whole = product_of(a, b);
    const auto simple = whole.and_then([](const Quantity& q) { return simplify_unit(q); });
    const fuzz::Verdict first = checked([](const Quantity& q, const Converted& c) {
        return verdict(c.exact && c.relative_uncertainty == 0 && in_base(c.quantity) == in_base(q) && c.quantity.unit.dimension == q.unit.dimension, "simplified: " + quantity_text(q) + " = " + quantity_text(c.quantity));
    }, whole, simple);
    if (first) {
        return first;
    }
    const auto expressed = whole.and_then([&](const Quantity& q) { return express_in(q, base_units(system)); });
    if (whole.transform([](const Quantity& q) { return q.unit.dimension.contains("USD") || q.unit.dimension.contains("bit"); }) == true) {
        return verdict(expressed == std::unexpected(MathError::domain_error), "no such base unit");
    }
    const auto size = expressed.and_then([](const Converted& c) { return c.quantity.unit.scale.times(c.quantity.number.to_double()); });
    return checked([](const Quantity& q, double x) {
        const double want = in_base(q).to_double();
        return verdict(std::abs(x - want) <= 1e-14 * std::abs(want), "in base units: " + quantity_text(q));
    }, whole, size);
}

// With the constants of nature the same energy is a mass, a temperature, a frequency; and back.
auto natural(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    static const Names kUnits{"J", "eV", "kg", "K", "Hz", "m^-1", "GeV", "Da", "hartree", "MeV"};
    const auto constants = units_of({"c_light", "h_bar", "k_B"});
    const auto from = pick(s, kUnits);
    const auto to = pick(s, kUnits);
    const Quantity a{.number = number(s, 1000, 10), .unit = unit_of(from)};
    const auto there = convert_with(a, unit_of(to), constants);
    return checked([&](const Converted& c) {
        const double want = a.number.to_double();
        return verdict(std::abs(c.quantity.number.to_double() - want) <= 1e-14 * std::abs(want), "there and back");
    }, there.and_then([&](const Converted& c) { return convert_with(c.quantity, a.unit, constants); }));
}

auto parts(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    static const std::vector<Names> kMixed{{"mi", "yd", "ft", "in"}, {"ft", "in"}, {"deg", "arcmin", "arcsec"}, {"wk", "d", "h", "min", "s"}, {"lb", "oz"}, {"km", "m", "mm"}};
    const Names& names = kMixed[s.below(kMixed.size())];
    const Quantity q = quantity_in(s, names);
    const std::optional<std::size_t> decimals = s.chance(0.5) ? std::optional<std::size_t>{s.below(6)} : std::nullopt;
    const auto units = units_of(names);
    const auto split = split_quantity(q, units, decimals);
    const auto sum = split.and_then([&](const std::vector<Quantity>& p) { return try_fold(p, Quantity{.number = {}, .unit = units.back()}, [](const Quantity& x, const Quantity& y) { return sum_of(x, y); }); });
    const auto read = split.and_then([](const std::vector<Quantity>& p) { return UnitTable::standard().parse_quantity(mixed_text(p)); });
    return checked([&](const std::vector<Quantity>& p, const Quantity& total, const BigRational& wanted, const Quantity& again) -> fuzz::Verdict {
        const BigRational error = size_of(total.number.subtract(wanted)).multiply(power_of_ten(static_cast<std::int64_t>(decimals.value_or(0))));
        if (decimals ? error.add(error) > BigRational::from_int(1) : !error.is_zero()) {
            return "the parts of " + quantity_text(q);
        }
        std::optional<Unit> above;
        for (const Quantity& part : p) {
            const bool whole = part.unit == units.back() || part.number.denominator() == BigInt::from_i64(1);
            const Quantity size{.number = size_of(part.number), .unit = part.unit};
            const bool fits = !above || compare_quantities(size, {.number = BigRational::from_int(1), .unit = *above}) == std::strong_ordering::less;
            if (!whole || !fits || part.number.sign() * total.number.sign() < 0) {
                return "a part of " + mixed_text(p);
            }
            above = part.unit;
        }
        return verdict(compare_quantities(again, total) == std::strong_ordering::equal, "read again: " + mixed_text(p));
    }, split, sum, units::convert_exactly(q.number, q.unit, units.back()), read);
}

auto texts(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Quantity a = quantity(s);
    const Quantity b = quantity(s);
    const auto digits = static_cast<std::int64_t>(1 + s.below(20));
    const auto shift = static_cast<std::int64_t>(s.below(50)) - 25;
    const auto q = product_of(a, b).transform([&](const Quantity& x) { return Quantity{.number = x.number.multiply(power_of_ten(shift)), .unit = x.unit}; });
    const auto read = [](const std::string& text) { return UnitTable::standard().parse_quantity(text); };
    const auto written = [&](TextStyle style) { return q.and_then([&](const Quantity& x) { return read(quantity_text(x, style)); }); };
    const auto rounded = q.and_then([&](const Quantity& x) { return rounded_text(x, static_cast<std::size_t>(digits)); }).and_then(read);
    return checked([&](const Quantity& x, const Quantity& plain, const Quantity& unicode, const Quantity& r) {
        const BigRational error = size_of(r.number.subtract(x.number)).multiply(power_of_ten(digits - 1));
        return verdict(plain == x && unicode == x && r.unit == x.unit && error.add(error) <= size_of(x.number), quantity_text(x));
    }, q, written(TextStyle::plain), written(TextStyle::unicode), rounded);
}

auto functions(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Names& names = kinds()[s.below(7)];  // units of the SI
    const Quantity qa = quantity_in(s, names);
    const Quantity qb = quantity_in(s, names);
    const auto angle = pick(s, {"deg", "rad", "percent"});
    const Quantity qc{.number = number(s, 90, 7), .unit = unit_of(angle)};
    const Expr a = Expr::symbol("a");
    const Expr e = Expr::sum({Expr::product({a, a, Expr::apply("sin", {Expr::symbol("c")})}), Expr::product({Expr::integer(3), a, Expr::symbol("b")})});
    const auto size = [](const Quantity& q) { return q.unit.scale.times(q.number.to_double()); };
    return checked([](const Quantity& q, double u, double v, double w) {
        const double want = u * u * std::sin(w) + 3 * u * v;
        return verdict(std::abs(in_base(q).to_double() - want) <= 1e-13 * (u * u + 3 * std::abs(u * v)), "a function");
    }, evaluate_quantities(e, {{"a", qa}, {"b", qb}, {"c", qc}}), size(qa), size(qb), size(qc));
}

auto groups(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    std::map<std::string, Quantity> named;
    const std::uint64_t count = 1 + s.below(6);
    for (std::uint64_t i = 0; i < count; ++i) {
        Quantity q = quantity(s);
        q.number = BigRational::from_int(static_cast<std::int64_t>(1 + s.below(99)));
        named.emplace(std::format("q{}", i), std::move(q));
    }
    const auto product = [&](const PiGroup& g) {
        return try_fold(g.exponents, Quantity{.number = BigRational::from_int(1), .unit = {}}, [&](const Quantity& x, const auto& term) {
            const auto& [name, exponent] = term;
            return power_of(named.at(name), Rational::from_int(exponent.to_i64().value_or(0))).and_then([&](const Quantity& y) { return product_of(x, y); });
        });
    };
    return checked([&](const std::vector<PiGroup>& found) {
        return verdict(std::ranges::all_of(found, [&](const PiGroup& g) {
            return product(g).transform([&](const Quantity& x) { const double want = in_base(x).to_double(); return x.unit.dimension.empty() && std::abs(g.value - want) <= 1e-12 * want; }) == true;
        }), "a group");
    }, pi_groups(named));
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    // Any unit at all, scales of temperature and measured ones among them.
    const auto any = fuzz::mapped(seeds, [](std::uint64_t seed) {
        fuzz::Source s(seed);
        const auto unit = pick(s, {"m", "degC", "degF", "K", "deg", "m_e", "l_P", "J/kg", "USD", "1", "V^(1/2)", "km", "pc"});
        return Quantity{.number = number(s, 1'000'000, 1000), .unit = unit_of(unit)};
    });
    const auto systems = fuzz::integers(0, 9);
    const auto styles = fuzz::integers(0, 3);
    const auto sizes = fuzz::integers(0, 120);
    return fuzz::Suite("nimblecas.quantities", 100)
        .function("quantity_of", [](double x, const std::string& unit) { return quantity_of(x, unit); }, fuzz::any_real(), fuzz::one_of(std::vector<std::string>{"m", "", "x", "degC"}))
        .function("value_in", [](const Quantity& a, const Quantity& b) { return value_in(a, b.unit); }, any, any)
        .function("convert_quantity", [](const Quantity& a, const Quantity& b) { return convert_quantity(a, b.unit); }, any, any)
        .function("base_units", [](std::int64_t s) { return base_units(static_cast<UnitSystem>(s)); }, systems)
        .function("express_in", [](const Quantity& a, std::int64_t s) { return express_in(a, base_units(static_cast<UnitSystem>(s))); }, any, systems)
        .function("convert_with", [](const Quantity& a, const Quantity& b, const Quantity& c) { return convert_with(a, b.unit, std::vector{c.unit}); }, any, any, any)
        .function("simplify_unit", simplify_unit, any)
        .function("sum_of", sum_of, any, any)
        .function("difference_of", difference_of, any, any)
        .function("product_of", product_of, any, any)
        .function("quotient_of", quotient_of, any, any)
        .function("power_of", [](const Quantity& a, std::int64_t n, std::int64_t d) { return Rational::make(n, d).and_then([&](const Rational& p) { return power_of(a, p); }); }, any, fuzz::integers(-200, 200), fuzz::integers(1, 30))
        .function("compare_quantities", compare_quantities, any, any)
        .function("evaluate_quantities", [](const Quantity& a, const Quantity& b) { return evaluate_quantities(Expr::product({Expr::symbol("a"), Expr::symbol("b"), Expr::symbol("k_B")}), {{"a", a}, {"b", b}}); }, any, any)
        .function("split_quantity", [](const Quantity& a, const std::string& large, const std::string& small, std::int64_t n) { return split_quantity(a, std::vector{unit_of(large), unit_of(small)}, static_cast<std::size_t>(n)); }, any, fuzz::one_of(std::vector<std::string>{"km", "m", "pc", "deg"}), fuzz::one_of(std::vector<std::string>{"m", "ft", "degC"}), sizes)
        .function("quantity_text", [](const Quantity& a, std::int64_t s) { return quantity_text(a, static_cast<TextStyle>(s)); }, any, styles)
        .function("rounded_text", [](const Quantity& a, std::int64_t n, std::int64_t s) { return rounded_text(a, static_cast<std::size_t>(n), static_cast<TextStyle>(s)); }, any, sizes, styles)
        .function("mixed_text", [](const Quantity& a, const Quantity& b, std::int64_t s) { return mixed_text(std::vector{a, b}, static_cast<TextStyle>(s)); }, any, any, styles)
        .function("pi_groups", [](const Quantity& a, const Quantity& b) { return pi_groups({{"a", a}, {"b", b}}); }, any, any)
        .law("arithmetic", arithmetic, seeds)
        .law("conversions", conversions, seeds)
        .law("natural", natural, seeds)
        .law("parts", parts, seeds)
        .law("texts", texts, seeds)
        .law("functions", functions, seeds)
        .law("groups", groups, seeds)
        .run();
}
