// NimbleCAS quantities: conversion, systems of units, arithmetic, functions, dimensional analysis.
// @author Olumuyiwa Oluwasanmi

module nimblecas.quantities;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.evalnum;
import nimblecas.physical_units;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.units;

namespace nimblecas::quantities {
namespace {

constexpr std::array<std::string_view, 7> kBase{"kg", "m", "s", "A", "K", "mol", "cd"};

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto has_offset(const Unit& u) -> bool { return !u.offset.is_zero(); }

// A coherent unit: the kelvin, or the base unit of a dimension of the user.
auto base_unit(std::string_view name) -> Unit {
    const std::string own{name};
    return {.names = {{.name = own, .power = Rational::from_int(1)}}, .dimension = {{own, Rational::from_int(1)}}, .scale = {}, .offset = {}};
}
auto product_of_powers(std::span<const Unit> bases, std::span<const BigRational> exponents) -> Result<Unit> {
    return try_fold(std::views::zip(bases, exponents), Unit{}, [](const Unit& so_far, const auto& factor) {
        const auto& [base, exponent] = factor;
        const auto n = exponent.numerator().to_i64();
        const auto d = exponent.denominator().to_i64();
        return require(n && d, MathError::overflow).and_then([&] { return Rational::make(*n, *d); }).and_then([&](const Rational& p) { return units::power_of_unit(base, p); }).and_then([&](const Unit& u) { return units::multiply_units(so_far, u); });
    });
}
auto dimensions_of(std::span<const Unit> bases) -> std::vector<units::Dimension> {
    return bases | std::views::transform(&Unit::dimension) | std::ranges::to<std::vector<units::Dimension>>();
}
// A temperature on a scale with an offset in kelvin; other quantities as they are.
auto without_offset(const Quantity& q) -> Result<Quantity> {
    if (!has_offset(q.unit)) {
        return q;
    }
    const Unit kelvin = base_unit("K");
    return units::convert_exactly(q.number, q.unit, kelvin).transform([&](const BigRational& n) { return Quantity{.number = n, .unit = kelvin}; });
}
// The exact number of a unit in another one of the same kind, without offsets.
auto rational_ratio(const Unit& a, const Unit& b) -> Result<BigRational> {
    return units::unit_ratio(a, b).and_then([](const units::UnitScale& s) {
        const auto q = s.rational();
        return require(q.has_value(), MathError::not_implemented).transform([&] { return *q; });
    });
}
// The shortest decimal number that is read as this double.
auto decimal_of(double x) -> Result<BigRational> {
    return require(std::isfinite(x)).and_then([&] { return units::read_number(std::format("{}", x)); });
}

struct SymbolNames {
    std::set<std::string> found;
    auto visit(const Expr& e) -> void {
        std::visit([this](const auto& node) { look(node); }, e.node().value);
    }
    auto look(const SymbolNode& n) -> void { found.insert(n.name); }
    auto look(const ConstantNode&) -> void {}
    auto look(const AddNode& n) -> void { std::ranges::for_each(n.terms, [this](const Expr& e) { visit(e); }); }
    auto look(const MulNode& n) -> void { std::ranges::for_each(n.factors, [this](const Expr& e) { visit(e); }); }
    auto look(const PowerNode& n) -> void {
        visit(n.base);
        visit(n.exponent);
    }
    auto look(const FunctionNode& n) -> void { std::ranges::for_each(n.args, [this](const Expr& e) { visit(e); }); }
};

auto powers_of(const units::Dimension& dimension) -> Result<UnitPowers> {
    UnitPowers out;
    std::size_t found = 0;
    for (const auto& [name, power] : std::views::zip(kBase, out)) {
        if (const auto it = dimension.find(std::string{name}); it != dimension.end()) {
            power = it->second;
            ++found;
        }
    }
    return require(found == dimension.size(), MathError::not_implemented).transform([&] { return out; });
}

}  // namespace

// ---- Conversion -------------------------------------------------------------------------------------------------------

auto quantity_of(double number, std::string_view unit, const UnitTable& table) -> Result<Quantity> {
    return zip_results(decimal_of(number), table.parse(unit)).transform(unpacked([](BigRational n, Unit u) { return Quantity{.number = std::move(n), .unit = std::move(u)}; }));
}
auto value_in(const Quantity& q, const Unit& unit) -> Result<double> {
    return convert_quantity(q, unit).and_then([](const Converted& c) {
        const double x = c.quantity.number.to_double();
        return require(std::isfinite(x), MathError::overflow).transform([&] { return x; });
    });
}
auto convert_quantity(const Quantity& q, const Unit& unit) -> Result<Converted> {
    const auto converted = [&](bool exact, double uncertainty) { return [&unit, exact, uncertainty](const BigRational& n) { return Converted{.quantity = {.number = n, .unit = unit}, .exact = exact, .relative_uncertainty = uncertainty}; }; };
    return units::unit_ratio(q.unit, unit).and_then([&](const units::UnitScale& ratio) {
        return units::convert_exactly(q.number, q.unit, unit).transform(converted(true, 0.0)).or_else([&](MathError e) -> Result<Converted> {
            if (e != MathError::not_implemented) {
                return std::unexpected(e);
            }
            const double x = q.number.to_double();
            return require(std::isfinite(x), MathError::overflow).and_then([&] { return units::convert_value(x, q.unit, unit); }).and_then(decimal_of).transform(converted(false, ratio.relative_uncertainty()));
        });
    });
}

auto base_units(UnitSystem system) -> std::vector<Unit> {
    const auto named = [](std::initializer_list<std::string_view> names) {
        std::vector<Unit> out;
        for (const std::string_view name : names) {
            out.push_back(UnitTable::standard().parse(name).value_or(Unit{}));  // names of the table
        }
        return out;
    };
    switch (system) {
        case UnitSystem::si: return named({"kg", "m", "s", "A", "K", "mol", "cd"});
        case UnitSystem::cgs: return named({"g", "cm", "s", "abA", "K", "mol", "cd"});
        case UnitSystem::foot_pound: return named({"lb", "ft", "s", "A", "degR", "mol", "cd"});
        case UnitSystem::foot_slug: return named({"slug", "ft", "s", "A", "degR", "mol", "cd"});
        case UnitSystem::atomic: return named({"m_e", "bohr", "t_au", "q_e", "K", "mol", "cd"});
        case UnitSystem::planck: return named({"m_P", "l_P", "t_P", "q_P", "T_P", "mol", "cd"});
        case UnitSystem::astronomical: return named({"M_sun", "au", "d", "A", "K", "mol", "cd"});
        case UnitSystem::particle: return named({"GeV", "h_bar", "c_light", "q_e", "k_B", "mol", "cd"});
    }
    return {};
}
auto express_in(const Quantity& q, std::span<const Unit> bases) -> Result<Converted> {
    return without_offset(q).and_then([&](const Quantity& own) {
        return units::product_exponents(own.unit.dimension, dimensions_of(bases)).and_then([&](const std::vector<BigRational>& e) { return product_of_powers(bases, e); }).and_then([&](const Unit& unit) { return convert_quantity(own, unit); });
    });
}
auto convert_with(const Quantity& q, const Unit& unit, std::span<const Unit> constants) -> Result<Converted> {
    if (constants.empty() || units::are_compatible(q.unit, unit)) {
        return convert_quantity(q, unit);
    }
    return zip_results(without_offset(q), units::power_of_unit(unit, Rational::from_int(1))).and_then(unpacked([&](const Quantity& own, const Unit& wanted) {
        // The dimension that is missing. A unit with an offset has the dimension of the kelvin.
        const Unit plain{.names = {}, .dimension = wanted.dimension, .scale = {}, .offset = {}};
        const Unit from{.names = {}, .dimension = own.unit.dimension, .scale = {}, .offset = {}};
        return units::power_of_unit(from, Rational::from_int(-1)).and_then([&](const Unit& inverse) { return units::multiply_units(plain, inverse); }).and_then([&](const Unit& missing) {
            return units::product_exponents(missing.dimension, dimensions_of(constants));
        }).and_then([&](const std::vector<BigRational>& e) { return product_of_powers(constants, e); }).and_then([&](const Unit& factor) { return units::multiply_units(own.unit, factor); }).and_then([&](const Unit& u) {
            return convert_quantity({.number = own.number, .unit = u}, wanted);
        });
    }));
}

auto simplify_unit(const Quantity& q) -> Result<Converted> {
    using Powers = std::array<std::int64_t, 7>;  // times a common denominator
    struct Derived {
        std::string_view name;
        Powers powers;
    };
    static constexpr std::array<Derived, 12> kDerived{{{"N", {1, 1, -2}}, {"Pa", {1, -1, -2}}, {"J", {1, 2, -2}}, {"W", {1, 2, -3}}, {"C", {0, 0, 1, 1}}, {"V", {1, 2, -3, -1}}, {"F", {-1, -2, 4, 2}}, {"ohm", {1, 2, -3, -2}},
                                                       {"S", {-1, -2, 3, 2}}, {"Wb", {1, 2, -2, -1}}, {"T", {1, 0, -2, -1}}, {"H", {1, 2, -2, -2}}}};
    struct Choice {
        std::vector<std::pair<std::string_view, std::int64_t>> factors;  // with powers times the denominator
        [[nodiscard]] auto cost() const -> std::tuple<std::size_t, std::size_t, std::int64_t> {
            const auto derived = std::ranges::count_if(factors, [](const auto& f) { return !std::ranges::contains(kBase, f.first); });
            return {factors.size(), static_cast<std::size_t>(derived), std::ranges::fold_left(factors, std::int64_t{0}, [](std::int64_t s, const auto& f) { return s + std::abs(f.second); })};
        }
    };
    return without_offset(q).and_then([&](const Quantity& own) -> Result<Converted> {
        std::int64_t below = 1;
        for (const auto& p : own.unit.dimension | std::views::values) {
            below = std::lcm(below, p.denominator());
        }
        Powers wanted{};
        std::vector<Unit> others;
        std::vector<BigRational> other_powers;
        for (const auto& [name, p] : own.unit.dimension) {
            const std::int64_t n = p.numerator() * (below / p.denominator());
            if (const auto it = std::ranges::find(kBase, std::string_view{name}); it != kBase.end()) {
                *std::next(wanted.begin(), std::ranges::distance(kBase.begin(), it)) = n;
            } else {
                others.push_back(base_unit(name));
                other_powers.push_back(whole(p.numerator()).multiply(whole(p.denominator()).reciprocal().value_or(whole(1))));
            }
        }
        std::optional<Choice> best;
        const auto look = [&](std::vector<std::pair<std::string_view, std::int64_t>> derived) {
            Powers rest = wanted;
            for (const auto& [name, power] : derived) {
                for (const auto& [r, d] : std::views::zip(rest, std::ranges::find(kDerived, name, &Derived::name)->powers)) {
                    r -= power * d;
                }
            }
            Choice c{.factors = std::move(derived)};
            for (const auto& [name, r] : std::views::zip(kBase, rest)) {
                if (r != 0) {
                    c.factors.emplace_back(name, r);
                }
            }
            if (!best || c.cost() < best->cost()) {
                best = std::move(c);
            }
        };
        look({});
        constexpr std::array<std::int64_t, 6> kPowers{1, -1, 2, -2, 3, -3};
        for (auto first = kDerived.begin(); first != kDerived.end(); ++first) {
            for (const std::int64_t p : kPowers) {
                look({{first->name, p * below}});
                for (auto second = std::next(first); second != kDerived.end(); ++second) {
                    for (const std::int64_t r : kPowers) {
                        look({{first->name, p * below}, {second->name, r * below}});
                    }
                }
            }
        }
        for (const auto& [name, power] : best.value_or(Choice{}).factors) {
            others.push_back(UnitTable::standard().parse(name).value_or(Unit{}));
            other_powers.push_back(whole(power).multiply(whole(below).reciprocal().value_or(whole(1))));
        }
        return product_of_powers(others, other_powers).and_then([&](const Unit& unit) { return convert_quantity(own, unit); });
    });
}

// ---- Arithmetic -------------------------------------------------------------------------------------------------------------

auto sum_of(const Quantity& a, const Quantity& b) -> Result<Quantity> {
    if (has_offset(b.unit)) {
        return has_offset(a.unit) ? Result<Quantity>{std::unexpected(MathError::domain_error)} : sum_of(b, a);
    }
    return rational_ratio(b.unit, a.unit).transform([&](const BigRational& r) { return Quantity{.number = a.number.add(b.number.multiply(r)), .unit = a.unit}; });
}
auto difference_of(const Quantity& a, const Quantity& b) -> Result<Quantity> {
    if (!has_offset(b.unit)) {
        return sum_of(a, {.number = b.number.negate(), .unit = b.unit});
    }
    return require(has_offset(a.unit)).and_then([&] { return zip_results(without_offset(a), without_offset(b)); }).transform(unpacked([](const Quantity& x, const Quantity& y) { return Quantity{.number = x.number.subtract(y.number), .unit = x.unit}; }));
}
auto product_of(const Quantity& a, const Quantity& b) -> Result<Quantity> {
    return units::multiply_units(a.unit, b.unit).transform([&](Unit u) { return Quantity{.number = a.number.multiply(b.number), .unit = std::move(u)}; });
}
auto quotient_of(const Quantity& a, const Quantity& b) -> Result<Quantity> {
    return power_of(b, Rational::from_int(-1)).and_then([&](const Quantity& inverse) { return product_of(a, inverse); });
}
auto power_of(const Quantity& q, const Rational& exponent) -> Result<Quantity> {
    // (-1)^(n/d) for an odd d.
    const bool negative = q.number.sign() < 0;
    const auto number = [&]() -> Result<BigRational> {
        if (q.number.is_zero()) {
            return require(exponent.numerator() >= 0, MathError::division_by_zero).transform([&] { return whole(exponent.is_zero() ? 1 : 0); });
        }
        return require(!negative || exponent.denominator() % 2 != 0)
            .and_then([&] { return units::UnitScale::of(negative ? q.number.negate() : q.number); })
            .and_then([&](const units::UnitScale& s) { return s.power(exponent); })
            .and_then([&](const units::UnitScale& s) {
                const auto root = s.rational();
                return require(root.has_value(), MathError::not_implemented).transform([&] { return negative && exponent.numerator() % 2 != 0 ? root->negate() : *root; });
            });
    };
    return zip_results(number(), units::power_of_unit(q.unit, exponent)).transform(unpacked([](BigRational n, Unit u) { return Quantity{.number = std::move(n), .unit = std::move(u)}; }));
}
auto compare_quantities(const Quantity& a, const Quantity& b) -> Result<std::strong_ordering> {
    return convert_quantity(a, b.unit).and_then([&](const Converted& c) {
        const BigRational& x = c.quantity.number;
        const double distance = x.subtract(b.number).to_double();
        const double size = std::max(std::abs(x.to_double()), std::abs(b.number.to_double()));
        return require(c.exact || std::abs(distance) > 1e-14 * size, MathError::not_converged).transform([&] { return x <=> b.number; });
    });
}

auto evaluate_quantities(const Expr& expression, const std::map<std::string, Quantity>& symbols) -> Result<Quantity> {
    std::map<std::string, Quantity> all = symbols;
    SymbolNames names;
    names.visit(expression);
    for (const std::string& name : names.found) {
        if (!all.contains(name) && name.contains('_') && UnitTable::standard().definition_of(name)) {
            all.emplace(name, Quantity{.number = whole(1), .unit = UnitTable::standard().parse(name).value_or(Unit{})});
        }
    }
    std::unordered_map<std::string, double> numbers;
    std::map<std::string, UnitPowers> powers;
    return try_for_each(all, [&](const auto& entry) {
               const Unit& unit = entry.second.unit;
               const Unit coherent{.names = {}, .dimension = unit.dimension, .scale = {}, .offset = {}};
               return zip_results(value_in(entry.second, coherent), powers_of(unit.dimension)).transform(unpacked([&](double x, const UnitPowers& p) {
                   numbers.emplace(entry.first, x);
                   powers.emplace(entry.first, p);
               }));
           })
        .and_then([&] { return dimension_of(expression, powers); })
        .and_then([&](const UnitPowers& p) {
            std::vector<Unit> bases;
            std::vector<BigRational> exponents;
            for (const auto& [name, power] : std::views::zip(kBase, p)) {
                if (!power.is_zero()) {
                    bases.push_back(base_unit(name));
                    exponents.push_back(whole(power.numerator()).multiply(whole(power.denominator()).reciprocal().value_or(whole(1))));
                }
            }
            return zip_results(eval_double(expression, numbers).and_then(decimal_of), product_of_powers(bases, exponents));
        })
        .transform(unpacked([](BigRational n, Unit u) { return Quantity{.number = std::move(n), .unit = std::move(u)}; }));
}

// ---- Dimensional analysis ---------------------------------------------------------------------------------------------------------

auto pi_groups(const std::map<std::string, Quantity>& quantities) -> Result<std::vector<PiGroup>> {
    return try_transform(quantities | std::views::values, without_offset).and_then([&](const std::vector<Quantity>& own) {
        const auto dimensions = own | std::views::transform([](const Quantity& q) { return q.unit.dimension; }) | std::ranges::to<std::vector<units::Dimension>>();
        return units::independent_groups(dimensions).and_then([&](const std::vector<std::vector<BigInt>>& groups) {
            return try_transform(groups, [&](const std::vector<BigInt>& exponents) {
                PiGroup group;
                for (const auto& [name, e] : std::views::zip(quantities | std::views::keys, exponents)) {
                    if (!e.is_zero()) {
                        group.exponents.emplace(name, e);
                    }
                }
                const auto factor = [&](Quantity so_far, const auto& part) {
                    const auto& [q, e] = part;
                    const auto n = e.to_i64();
                    return require(n.has_value(), MathError::overflow).and_then([&] { return power_of(q, Rational::from_int(*n)); }).and_then([&](const Quantity& p) { return product_of(so_far, p); });
                };
                return try_fold(std::views::zip(own, exponents), Quantity{.number = whole(1), .unit = {}}, factor).and_then([](const Quantity& p) { return value_in(p, Unit{}); }).transform([&](double x) {
                    group.value = x;
                    return group;
                });
            });
        });
    });
}

}  // namespace nimblecas::quantities
