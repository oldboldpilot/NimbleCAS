// Fuzz tests for nimblecas.physical_units (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.physical_units;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

constexpr std::array<std::string_view, 24> kNames{"km", "g", "ms", "A", "K", "mol", "cd", "kN", "Pa", "MJ", "W", "V", "uF", "ohm", "T", "H", "L", "eV", "psi", "ft", "lb", "min", "degR", "hp"};

struct Written {
    std::string text;
    UnitPowers powers{};
    BigRational factor = BigRational::from_int(1);
};
auto times(const UnitPowers& a, const UnitPowers& b, std::int64_t n) -> UnitPowers {
    UnitPowers out;
    for (const auto& [o, x, y] : std::views::zip(out, a, b)) {
        o = y.multiply(Rational::from_int(n)).and_then([&](const Rational& p) { return x.add(p); }).value_or(Rational::from_int(-987654321));
    }
    return out;
}
// A product of units with powers, its text with the last part after a division.
auto written(fuzz::Source& s) -> Written {
    Written out;
    const std::uint64_t parts = 1 + s.below(4);
    for (std::uint64_t i = 0; i < parts; ++i) {
        const std::string_view name = kNames.at(s.below(kNames.size()));
        const std::int64_t power = static_cast<std::int64_t>(s.below(7)) - 3;
        const bool below = i > 0 && i + 1 == parts && s.below(2) == 0;
        const auto unit = parse_unit(name).value_or(PhysicalUnit{});
        out.text += std::format("{}{}^{}", i == 0 ? "" : below ? "/" : s.below(2) == 0 ? " " : " * ", name, power);
        const std::int64_t signed_power = below ? -power : power;
        out.powers = times(out.powers, unit.powers, signed_power);
        out.factor = out.factor.multiply(unit.factor.pow(signed_power).value_or(BigRational::from_int(-987654321)));
    }
    return out;
}

auto parsing(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Written a = written(s);
    const auto unit = parse_unit(a.text);
    const auto nested = parse_unit(std::format("m/({})", a.text));
    const auto again = parse_unit(dimension_name(a.powers));
    const auto parse_unit_result = parse_unit("m");
    if (!parse_unit_result) { return "parse_unit gives an error"; }
    const UnitPowers inverse = times(parse_unit_result->powers, a.powers, -1);
    return holds(unit && unit->powers == a.powers && unit->factor == a.factor && nested && nested->powers == inverse && nested->factor.multiply(a.factor) == BigRational::from_int(1) && again && again->powers == a.powers &&
                     again->factor == BigRational::from_int(1),
                 a.text);
}
auto conversion(std::uint64_t seed, double value) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Written a = written(s);
    const std::string base = dimension_name(a.powers);
    const auto there = conversion_factor(a.text, base);
    const auto back = conversion_factor(base, a.text);
    if (!there || !back || *there != a.factor || there->multiply(*back) != BigRational::from_int(1)) {
        return a.text;
    }
    const auto x = convert_unit(value, a.text, base);
    if (!x) { return "convert_unit gives an error"; }
    const auto y = convert_unit(*x, base, a.text);
    if (!y) { return "convert_unit gives an error"; }
    // Temperature scales by the definition of Fahrenheit's.
    const auto f = convert_unit(value, "degC", "degF");
    if (!f) { return "convert_unit gives an error"; }
    return holds(std::abs(*y - value) <= 1e-13 * std::abs(value) && std::abs(*f - (1.8 * value + 32)) <= 1e-12 * (500 + std::abs(value)) && !conversion_factor(a.text, std::format("({}) m^50", a.text)), "a value");
}

auto powers_of(fuzz::Source& s) -> UnitPowers {
    UnitPowers out;
    for (Rational& p : out | std::views::take(1 + s.below(4))) {
        const std::int64_t n = static_cast<std::int64_t>(s.below(7)) - 3;
        const std::int64_t d = s.below(4) == 0 ? 2 : 1;
        p = Rational::make(n, d).value_or(Rational::from_int(-987654321));
    }
    return out;
}
auto monomials(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    std::map<std::string, UnitPowers> table;
    std::vector<Expr> factors;
    std::vector<Expr> others;
    UnitPowers want;
    for (const std::string name : {"x", "y", "z"}) {
        const UnitPowers p = powers_of(s);
        const std::int64_t n = static_cast<std::int64_t>(s.below(5)) - 2;
        table.emplace(name, p);
        want = times(want, p, n);
        factors.push_back(Expr::symbol(name).pow(Expr::integer(n)));
        others.push_back(Expr::apply("sqrt", {Expr::symbol(name).pow(Expr::integer(2 * n))}));
    }
    const Expr a = Expr::product(factors);
    const Expr b = Expr::product(others);
    const Expr wrong = a.mul(Expr::symbol("m"));
    const auto parse_unit_result = parse_unit("mol");
    if (!parse_unit_result) { return "parse_unit gives an error"; }
    table.emplace("m", parse_unit_result->powers);
    return holds(dimension_of(a, table) == want && dimension_of(a.add(b), table) == want && dimension_of(Expr::apply("sin", {a.mul(b.pow(Expr::integer(-1)))}), table) == UnitPowers{} &&
                     dimension_of(a.add(wrong), table) == std::unexpected(MathError::domain_error) && !dimension_of(Expr::symbol("x").pow(wrong), table),
                 "the dimension of a product");
}

auto rank_of(std::vector<std::vector<BigRational>> rows) -> std::size_t {
    std::size_t rank = 0;
    while (!rows.empty()) {
        const std::vector<BigRational> pivot = rows.back();
        rows.pop_back();
        const auto lead = std::ranges::find_if(pivot, [](const BigRational& x) { return !x.is_zero(); });
        if (lead == pivot.end()) {
            continue;
        }
        ++rank;
        const auto column = lead - pivot.begin();
        for (auto& row : rows) {
            const BigRational f = row.at(static_cast<std::size_t>(column)).divide(*lead).value_or(BigRational::from_int(-987654321));
            for (const auto& [x, p] : std::views::zip(row, pivot)) {
                x = x.subtract(f.multiply(p));
            }
        }
    }
    return rank;
}
auto theorem(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    std::vector<UnitPowers> variables;
    for (std::uint64_t i = 0, n = 1 + s.below(7); i < n; ++i) {
        variables.push_back(powers_of(s));
    }
    const auto exact = [](const Rational& r) { return BigRational::from_int(r.numerator()).divide(BigRational::from_int(r.denominator())).value_or(BigRational::from_int(-987654321)); };
    std::vector<std::vector<BigRational>> rows;
    for (const UnitPowers& v : variables) {
        rows.push_back(v | std::views::transform(exact) | std::ranges::to<std::vector>());
    }
    const auto groups = dimensionless_groups(variables);
    const std::size_t rank = rank_of(rows);
    if (!groups || groups->size() != variables.size() - rank) {
        return "the number of groups";
    }
    std::vector<std::vector<BigRational>> found;
    for (const auto& g : *groups) {
        std::vector<BigRational> sum(7);
        BigInt divisor;
        for (const auto& [e, row] : std::views::zip(g, rows)) {
            divisor = BigInt::gcd(divisor, e);
            for (const auto& [x, p] : std::views::zip(sum, row)) {
                x = x.add(p.multiply(BigRational::from_bigint(e)));
            }
        }
        const auto lead = std::ranges::find_if(g, [](const BigInt& x) { return !x.is_zero(); });
        if (!std::ranges::all_of(sum, &BigRational::is_zero) || divisor != BigInt::from_i64(1) || lead->sign() < 0) {
            return "a group";
        }
        found.push_back(g | std::views::transform([](const BigInt& x) { return BigRational::from_bigint(x); }) | std::ranges::to<std::vector>());
    }
    if (rank_of(found) != groups->size()) {
        return "independent groups";
    }
    // A target made from the variables has a formula, which is unique when there are no groups.
    UnitPowers target;
    std::vector<BigRational> want;
    for (const UnitPowers& v : variables) {
        const std::int64_t n = static_cast<std::int64_t>(s.below(7)) - 3;
        target = times(target, v, n);
        want.push_back(BigRational::from_int(n));
    }
    const auto formula = product_formula(target, variables);
    return holds(groups->empty() ? formula == want : formula == std::unexpected(MathError::undefined_value), "the formula");
}

auto hostile(const std::string& text, double value, const Expr& e, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    // Text from the letters of units.
    std::string made;
    for (std::uint64_t i = 0, n = s.below(20); i < n; ++i) {
        made += std::string_view{"kms1/*^()- 29NPda"}.at(s.below(17));
    }
    const auto fine = [&](const std::string& a) {
        const auto r = convert_unit(value, a, "m");
        return (!r || std::isfinite(*r)) && parse_unit(a).transform([](const auto& unit) { return !unit.factor.is_zero(); }).value_or(true);
    };
    UnitPowers large;
    large.front() = Rational::from_int(std::numeric_limits<std::int64_t>::max());
    const auto parse_unit_result = parse_unit("m");
    if (!parse_unit_result) { return "parse_unit gives an error"; }
    const std::map<std::string, UnitPowers> table{{"x", large}, {"y", parse_unit_result->powers}};
    (void)dimension_of(e, table);
    (void)dimension_of(e, {});
    (void)dimensionless_groups(std::array{large, large});
    return holds(fine(text) && fine(made) && dimension_name(large).starts_with("kg^") && !dimensionless_groups(std::vector<UnitPowers>(101)) && !product_formula(large, {}), made);
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto value = fuzz::reals(-1e3, 1e3);
    return fuzz::Suite("fuzz: nimblecas.physical_units")
        .function("parse_unit", parsing, seeds)
        .function("dimension_name", parsing, seeds)
        .function("conversion_factor", conversion, seeds, value)
        .function("convert_unit", conversion, seeds, value)
        .function("dimension_of", monomials, seeds)
        .function("dimensionless_groups", theorem, seeds)
        .function("product_formula", theorem, seeds)
        .law("any argument", hostile, fuzz::Arbitrary<std::string>::make(), fuzz::Arbitrary<double>::make(), fuzz::expressions(3), seeds)
        .run();
}
