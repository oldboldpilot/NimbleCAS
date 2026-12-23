// The check of physical dimensions: every name has unknown exponents of the base units, the
// equations make linear conditions on them, and the pins fix some.
// @author Olumuyiwa Oluwasanmi

module nimblecas.multiphysics;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;

namespace nimblecas::sim {

namespace {

// Exponents of metre, kilogram, second, ampere, kelvin and mole.
using Unit = std::array<double, 6>;

constexpr Unit none{};
constexpr Unit second{0, 0, 1, 0, 0, 0};
constexpr Unit joule{2, 1, -2, 0, 0, 0};
constexpr Unit watt{2, 1, -3, 0, 0, 0};

auto pin_units(Domain d) -> std::optional<std::pair<Unit, Unit>> {
    switch (d) {
        case Domain::electrical: return std::pair{Unit{2, 1, -3, -1, 0, 0}, Unit{0, 0, 0, 1, 0, 0}};
        case Domain::translational: return std::pair{Unit{1, 0, 0, 0, 0, 0}, Unit{1, 1, -2, 0, 0, 0}};
        case Domain::rotational: return std::pair{none, joule};
        case Domain::thermal: return std::pair{Unit{0, 0, 0, 0, 1, 0}, watt};
        case Domain::fluid: return std::pair{Unit{-1, 1, -2, 0, 0, 0}, Unit{3, 0, -1, 0, 0, 0}};
        case Domain::magnetic: return std::pair{Unit{0, 0, 0, 1, 0, 0}, Unit{2, 1, -3, -1, 0, 0}};
        case Domain::pneumatic: return std::pair{Unit{-1, 1, -2, 0, 0, 0}, Unit{0, 1, -1, 0, 0, 0}};
        case Domain::chemical: return std::pair{Unit{-3, 0, 0, 0, 0, 1}, Unit{0, 0, -1, 0, 0, 1}};
        case Domain::input:
        case Domain::output: break;
    }
    return std::nullopt;
}

// A unit as a combination of the unknown ones plus a known part.
struct Form {
    std::map<std::size_t, double> unknowns;
    Unit known{};
};

auto add(Form a, const Form& b, double factor) -> Form {
    for (const auto& [i, v] : b.unknowns) {
        a.unknowns[i] += factor * v;
    }
    std::ranges::transform(a.known, b.known, a.known.begin(),
                           [factor](double x, double y) { return x + factor * y; });
    return a;
}

// Conditions form = 0, kept in echelon form so that a contradiction shows as it arrives.
class Conditions {
public:
    auto fresh() -> Form { return {.unknowns = {{next_++, 1.0}}, .known = {}}; }
    auto of(const std::string& name) -> Form {
        const auto [found, added] = names_.try_emplace(name, next_);
        next_ += added ? 1 : 0;
        return {.unknowns = {{found->second, 1.0}}, .known = {}};
    }
    // false when the condition contradicts the ones before.
    [[nodiscard]] auto zero(Form f) -> bool {
        for (const auto& [pivot, row] : rows_) {
            const auto found = f.unknowns.find(pivot);
            if (found != f.unknowns.end()) {
                const double factor = found->second;
                f = add(std::move(f), row, -factor);
                f.unknowns.erase(pivot);
            }
        }
        std::erase_if(f.unknowns, [](const auto& u) { return std::abs(u.second) < 1e-9; });
        if (f.unknowns.empty()) {
            return std::ranges::all_of(f.known, [](double v) { return std::abs(v) < 1e-9; });
        }
        const auto [pivot, value] = *f.unknowns.begin();
        Form row = add({}, f, 1.0 / value);
        row.unknowns[pivot] = 1.0;
        for (auto& [other, old] : rows_) {
            const auto found = old.unknowns.find(pivot);
            if (found != old.unknowns.end()) {
                const double factor = found->second;
                old = add(std::move(old), row, -factor);
                old.unknowns.erase(pivot);
            }
        }
        rows_.emplace(pivot, std::move(row));
        return true;
    }

private:
    std::size_t next_ = 0;
    std::map<std::string, std::size_t> names_;
    std::map<std::size_t, Form> rows_;
};

auto constant_value(const Expr& e) -> std::optional<double> {
    const auto& node = e.node().value;
    if (!std::holds_alternative<ConstantNode>(node)) {
        return std::nullopt;
    }
    const auto& v = std::get<ConstantNode>(node).value;
    if (std::holds_alternative<std::int64_t>(v)) {
        return static_cast<double>(std::get<std::int64_t>(v));
    }
    if (std::holds_alternative<double>(v)) {
        return std::get<double>(v);
    }
    const auto& q = std::get<std::pair<std::int64_t, std::int64_t>>(v);
    return static_cast<double>(q.first) / static_cast<double>(q.second);
}

auto has_symbol(const Expr& e) -> bool {
    return std::visit(
        [](const auto& node) -> bool {
            using T = std::remove_cvref_t<decltype(node)>;
            if constexpr (std::is_same_v<T, ConstantNode>) {
                return false;
            } else if constexpr (std::is_same_v<T, SymbolNode>) {
                return true;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return std::ranges::any_of(node.terms, has_symbol);
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return std::ranges::any_of(node.factors, has_symbol);
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return has_symbol(node.base) || has_symbol(node.exponent);
            } else {
                return std::ranges::any_of(node.args, has_symbol);
            }
        },
        e.node().value);
}

// The unit of an expression, or nothing when it may be any; an error when it cannot exist.
using Found = std::expected<std::optional<Form>, MathError>;

auto unit_of(const Expr& e, Conditions& c) -> Found;

auto contradiction() -> Found { return std::unexpected(MathError::domain_error); }

// Makes the units of two expressions that are added or compared the same.
auto same(std::optional<Form>& sum, const Expr& term, Conditions& c) -> std::expected<void, MathError> {
    if (!has_symbol(term)) {
        return {};  // a number on its own takes the unit of its neighbours
    }
    return unit_of(term, c).and_then(
        [&](std::optional<Form> unit) -> std::expected<void, MathError> {
            if (!unit) {
                return {};
            }
            if (!sum) {
                sum = std::move(unit);
                return {};
            }
            if (!c.zero(add(*sum, *unit, -1.0))) {
                return std::unexpected(MathError::domain_error);
            }
            return {};
        });
}

auto plain(const Expr& e, Conditions& c) -> Found {
    return unit_of(e, c).and_then([&](const std::optional<Form>& unit) -> Found {
        if (unit && !c.zero(*unit)) {
            return contradiction();
        }
        return std::optional<Form>{Form{}};
    });
}

auto unit_of(const Expr& e, Conditions& c) -> Found {
    return std::visit(
        [&](const auto& node) -> Found {
            using T = std::remove_cvref_t<decltype(node)>;
            if constexpr (std::is_same_v<T, ConstantNode>) {
                const double v = constant_value(e).value_or(0.0);
                if (v == 0.0) {
                    return std::optional<Form>{};
                }
                // The structural constants of a formula: signs and the half of an energy.
                const bool exact = std::holds_alternative<std::int64_t>(node.value);
                const bool pure = (exact && std::abs(v) == 1.0) || v == 0.5;
                return std::optional<Form>{pure ? Form{} : c.fresh()};
            } else if constexpr (std::is_same_v<T, SymbolNode>) {
                if (node.name == "time") {
                    return std::optional<Form>{Form{.unknowns = {}, .known = second}};
                }
                if (node.name == "pi" || node.name == "e") {
                    return std::optional<Form>{Form{}};
                }
                const auto base = node.name.substr(0, node.name.find('\''));
                const auto primes = static_cast<double>(node.name.size() - base.size());
                return std::optional<Form>{
                    add(c.of(base), {.unknowns = {}, .known = second}, -primes)};
            } else if constexpr (std::is_same_v<T, AddNode>) {
                std::optional<Form> sum;
                for (const auto& term : node.terms) {
                    if (const auto ok = same(sum, term, c); !ok) {
                        return contradiction();
                    }
                }
                return sum;
            } else if constexpr (std::is_same_v<T, MulNode>) {
                Form product;
                for (const auto& factor : node.factors) {
                    const auto unit = unit_of(factor, c);
                    if (!unit) {
                        return unit;
                    }
                    if (!*unit) {
                        return std::optional<Form>{};  // a factor of zero: any unit
                    }
                    product = add(std::move(product), **unit, 1.0);
                }
                return std::optional<Form>{std::move(product)};
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                const auto n = constant_value(node.exponent);
                if (n) {
                    return unit_of(node.base, c).transform([&](std::optional<Form> base) {
                        return base ? std::optional<Form>{add({}, *base, *n)} : base;
                    });
                }
                return plain(node.base, c).and_then(
                    [&](const auto&) { return plain(node.exponent, c); });
            } else {
                if (node.args.size() == 1 && (node.name == "sqrt" || node.name == "abs")) {
                    const double power = node.name == "sqrt" ? 0.5 : 1.0;
                    return unit_of(node.args.front(), c)
                        .transform([&](std::optional<Form> x) {
                            return x ? std::optional<Form>{add({}, *x, power)} : x;
                        });
                }
                if (node.name == "sign" || node.name == "atan2") {
                    std::optional<Form> sum;
                    for (const auto& arg : node.args) {
                        if (const auto ok = same(sum, arg, c); !ok) {
                            return contradiction();
                        }
                    }
                    return std::optional<Form>{Form{}};
                }
                Found out = std::optional<Form>{Form{}};
                for (const auto& arg : node.args) {
                    out = std::move(out).and_then([&](const auto&) { return plain(arg, c); });
                }
                return out;
            }
        },
        e.node().value);
}

auto mentions(const Expr& e, const std::string& name) -> bool {
    return std::visit(
        [&](const auto& node) -> bool {
            using T = std::remove_cvref_t<decltype(node)>;
            const auto in = [&](const Expr& part) { return mentions(part, name); };
            if constexpr (std::is_same_v<T, ConstantNode>) {
                return false;
            } else if constexpr (std::is_same_v<T, SymbolNode>) {
                return node.name == name;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return std::ranges::any_of(node.terms, in);
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return std::ranges::any_of(node.factors, in);
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return in(node.base) || in(node.exponent);
            } else {
                return std::ranges::any_of(node.args, in);
            }
        },
        e.node().value);
}

auto uses(const Expr& e, const Component& component) -> bool {
    return std::ranges::any_of(component.discrete,
                               [&](const auto& d) { return mentions(e, d.first); });
}

auto check_component(const Component& component) -> Checked<void> {
    Conditions c;
    const auto refuse = [&](const std::string& what) -> Checked<void> {
        return std::unexpected(ModelError{
            .code = MathError::domain_error,
            .message = component.name + ": the units of " + what + " do not agree"});
    };
    for (const auto& pin : component.pins) {
        const auto units = pin_units(pin.domain);
        if (units && (!c.zero(add(c.of(pin.across), {.unknowns = {}, .known = units->first}, -1.0)) ||
                      !c.zero(add(c.of(pin.through), {.unknowns = {}, .known = units->second},
                                  -1.0)))) {
            return refuse("pin " + pin.name);
        }
    }
    const auto holds = [&](const Expr& e, const std::optional<Unit>& wanted) {
        const auto unit = unit_of(e, c);
        return unit && (!wanted || !*unit ||
                        c.zero(add(**unit, {.unknowns = {}, .known = *wanted}, -1.0)));
    };
    std::size_t number = 0;
    for (const auto& equation : component.equations) {
        ++number;
        if (!uses(equation, component) && !holds(equation, std::nullopt)) {
            return refuse("equation " + std::to_string(number));
        }
    }
    const auto energy = [&](const Expr& e, const Unit& unit, const std::string& what) {
        return !has_symbol(e) || uses(e, component) || holds(e, unit) ? Checked<void>{}
                                                                      : refuse(what);
    };
    return energy(component.stored, joule, "the stored energy")
        .and_then([&] { return energy(component.loss, watt, "the lost power"); })
        .and_then([&] { return energy(component.supply, watt, "the supplied power"); });
}

}  // namespace

auto check_units(const Model& model) -> Checked<void> {
    Checked<void> out;
    for (const auto& component : model.components) {
        out = std::move(out).and_then([&] { return check_component(component); });
    }
    return out;
}

}  // namespace nimblecas::sim
