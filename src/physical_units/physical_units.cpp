// @author Olumuyiwa Oluwasanmi

module nimblecas.physical_units;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.simplify;
import nimblecas.units;

namespace nimblecas {
namespace {

constexpr std::array<std::string_view, 7> kBase{"kg", "m", "s", "A", "K", "mol", "cd"};

template <class... Fs>
struct Overloaded : Fs... {
    using Fs::operator()...;
};

// a + scale b
auto combined(const UnitPowers& a, const UnitPowers& b, const Rational& scale) -> Result<UnitPowers> {
    Result<UnitPowers> out{std::in_place};
    return try_for_each(std::views::enumerate(std::views::zip(a, b)), [&](const auto& entry) -> Result<void> {
        const auto& [i, pair] = entry;
        const auto& [x, y] = pair;
        return y.multiply(scale).and_then([&](const Rational& p) { return x.add(p); }).transform([&](const auto& sum) { out->at(static_cast<std::size_t>(i)) = sum; });
    }).and_then([&]() -> Result<UnitPowers> { return std::move(out); });
}

// The powers of the base units of the SI, if there are no others.
auto powers_of(const units::Dimension& dimension) -> Result<UnitPowers> {
    UnitPowers out;
    std::size_t found = 0;
    for (const auto& [name, power] : std::views::zip(kBase, out)) {
        if (const auto it = dimension.find(std::string{name}); it != dimension.end()) {
            power = it->second;
            ++found;
        }
    }
    return found == dimension.size() ? Result<UnitPowers>{out} : make_error<UnitPowers>(MathError::not_implemented);
}
auto parsed_pair(std::string_view from, std::string_view to) {
    const units::UnitTable& table = units::UnitTable::standard();
    return zip_results(table.parse(from), table.parse(to));
}

// --- Dimensions of expressions ---------------------------------------------------------------------

struct Measured {
    UnitPowers powers{};
    bool any = false;  // the constant 0
};
auto plain(const Measured& m) -> bool { return m.any || m.powers == UnitPowers{}; }
auto measured(const Expr& e, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured>;

auto scaled(const Measured& m, const Rational& power) -> Result<Measured> {
    return combined({}, m.powers, power).transform([&](const UnitPowers& p) { return Measured{.powers = p, .any = false}; });
}
auto rational_constant(const Expr& e) -> Result<Rational> {
    return simplify(e).and_then([](const Expr& s) -> Result<Rational> {
        const auto constant = get_ref<ConstantNode>(s.node().value);
        if (!constant) {
            return make_error<Rational>(MathError::not_implemented);
        }
        return std::visit(Overloaded{[](std::int64_t n) -> Result<Rational> { return Rational::from_int(n); },
                                     [](const std::pair<std::int64_t, std::int64_t>& q) { return Rational::make(q.first, q.second); },
                                     [](double d) {
                                         // A fraction with a small power of 2 below it is exact.
                                         const double n = d * 1024;
                                         return std::abs(n) < 1e9 && n == std::trunc(n) ? Rational::make(static_cast<std::int64_t>(n), 1024) : make_error<Rational>(MathError::not_implemented);
                                     }},
                          constant->get().value);
    });
}
auto measured_sum(const std::vector<Expr>& terms, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    Measured out{.any = true};
    return try_for_each(terms, [&](const Expr& term) -> Result<void> {
        return measured(term, symbols).and_then([&](const auto& m) -> Result<void> {
            if (!m.any && !out.any && m.powers != out.powers) {
                return make_error<void>(MathError::domain_error);
            }
            out = m.any ? out : m;
            return {};
        });
    }).and_then([&]() -> Result<Measured> { return std::move(out); });
}
auto measured_product(const std::vector<Expr>& factors, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    return try_fold(factors, Measured{}, [&](const Measured& out, const Expr& factor) {
        return measured(factor, symbols).and_then([&](const Measured& m) {
            return combined(out.powers, m.powers, Rational::from_int(1)).transform([&](const UnitPowers& p) { return Measured{.powers = p, .any = out.any || m.any}; });
        });
    });
}
auto measured_power(const PowerNode& node, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    return measured(node.base, symbols).and_then([&](const Measured& base) {
        return measured(node.exponent, symbols).and_then([&](const Measured& exponent) -> Result<Measured> {
            if (!plain(exponent)) {
                return make_error<Measured>(MathError::domain_error);
            }
            return plain(base) ? Result<Measured>{Measured{}} : rational_constant(node.exponent).and_then([&](const Rational& p) { return scaled(base, p); });
        });
    });
}
auto measured_function(const FunctionNode& node, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    const bool one = node.args.size() == 1;
    const std::int64_t root = one && node.name == "sqrt" ? 2 : one && node.name == "cbrt" ? 3 : one && node.name == "abs" ? 1 : 0;
    Measured last;
    return try_for_each(node.args, [&](const Expr& arg) -> Result<void> {
        return measured(arg, symbols).and_then([&](const auto& m) -> Result<void> {
            if (root == 0 && !plain(m)) {
                return make_error<void>(MathError::domain_error);
            }
            last = m;
            return {};
        });
    }).and_then([&]() -> Result<Measured> {
        return root == 0 ? Result<Measured>{Measured{}} : Rational::make(1, root).and_then([&](const Rational& p) { return scaled(last, p); });
    });
}
auto measured(const Expr& e, const std::map<std::string, UnitPowers>& symbols) -> Result<Measured> {
    return std::visit(Overloaded{[&](const SymbolNode& s) -> Result<Measured> {
                                     const auto it = symbols.find(s.name);
                                     return it != symbols.end() ? Result<Measured>{{.powers = it->second}} : make_error<Measured>(MathError::domain_error);
                                 },
                                 [&](const ConstantNode& c) -> Result<Measured> {
                                     const bool zero = std::visit(Overloaded{[](std::int64_t n) { return n == 0; }, [](double d) { return d == 0; }, [](const auto& q) { return q.first == 0; }}, c.value);
                                     return Measured{.any = zero};
                                 },
                                 [&](const AddNode& n) { return measured_sum(n.terms, symbols); }, [&](const MulNode& n) { return measured_product(n.factors, symbols); },
                                 [&](const PowerNode& n) { return measured_power(n, symbols); }, [&](const FunctionNode& n) { return measured_function(n, symbols); }},
                      e.node().value);
}

auto dimension_from(const UnitPowers& powers) -> units::Dimension {
    units::Dimension out;
    for (const auto& [name, p] : std::views::zip(kBase, powers)) {
        if (!p.is_zero()) {
            out.emplace(name, p);
        }
    }
    return out;
}
auto dimensions_of(std::span<const UnitPowers> variables) -> std::vector<units::Dimension> {
    return variables | std::views::transform(dimension_from) | std::ranges::to<std::vector<units::Dimension>>();
}

}  // namespace

auto parse_unit(std::string_view text) -> Result<PhysicalUnit> {
    return units::UnitTable::standard().parse(text).and_then([](const units::Unit& u) {
        return powers_of(u.dimension).and_then([&](const UnitPowers& powers) -> Result<PhysicalUnit> {
            const auto factor = u.scale.rational();
            return factor ? Result<PhysicalUnit>{{.powers = powers, .factor = *factor, .offset = u.offset}} : make_error<PhysicalUnit>(MathError::not_implemented);
        });
    });
}
auto dimension_name(const UnitPowers& powers) -> std::string {
    std::string out;
    for (const auto& [name, p] : std::views::zip(kBase, powers)) {
        if (!p.is_zero()) {
            out += std::format("{}{}{}", out.empty() ? "" : " ", name, p == Rational::from_int(1) ? "" : p.is_integer() ? std::format("^{}", p.numerator()) : std::format("^({}/{})", p.numerator(), p.denominator()));
        }
    }
    return out.empty() ? "1" : out;
}
auto conversion_factor(std::string_view from, std::string_view to) -> Result<BigRational> {
    return parsed_pair(from, to).and_then(unpacked([](const units::Unit& a, const units::Unit& b) { return units::unit_ratio(a, b); })).and_then([](const units::UnitScale& ratio) {
        const auto q = ratio.rational();
        return q ? Result<BigRational>{*q} : make_error<BigRational>(MathError::not_implemented);
    });
}
auto convert_unit(double value, std::string_view from, std::string_view to) -> Result<double> {
    return parsed_pair(from, to).and_then(unpacked([&](const units::Unit& a, const units::Unit& b) { return units::convert_value(value, a, b); }));
}

auto dimension_of(const Expr& expression, const std::map<std::string, UnitPowers>& symbols) -> Result<UnitPowers> {
    return measured(expression, symbols).transform([](const Measured& m) { return m.any ? UnitPowers{} : m.powers; });
}

auto dimensionless_groups(std::span<const UnitPowers> variables) -> Result<std::vector<std::vector<BigInt>>> { return units::independent_groups(dimensions_of(variables)); }
auto product_formula(const UnitPowers& target, std::span<const UnitPowers> variables) -> Result<std::vector<BigRational>> { return units::product_exponents(dimension_from(target), dimensions_of(variables)); }

}  // namespace nimblecas
