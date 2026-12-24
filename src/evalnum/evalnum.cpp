// Implementation of nimblecas.evalnum: the values of expressions, at one point or made ready for many.
// @author Olumuyiwa Oluwasanmi

module nimblecas.evalnum;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;

namespace nimblecas {

// The functions of one argument that expressions know by name.
auto named_function(std::string_view name) -> std::optional<std::reference_wrapper<const std::function<double(double)>>>;

namespace {

using Real = std::function<double(double)>;
using AtPoint = std::function<double(std::span<const double>)>;

constexpr double kNone = std::numeric_limits<double>::quiet_NaN();

// Every step is checked, as eval_double does it: 1/(1/0) has no value.
auto checked(double v) -> double { return std::isfinite(v) ? v : kNone; }

auto table() -> const std::map<std::string, Real, std::less<>>& {
    static const std::map<std::string, Real, std::less<>> functions{
        {"sin", [](double x) { return std::sin(x); }},
        {"cos", [](double x) { return std::cos(x); }},
        {"tan", [](double x) { return std::tan(x); }},
        {"cot", [](double x) { return std::cos(x) / std::sin(x); }},
        {"sec", [](double x) { return 1.0 / std::cos(x); }},
        {"csc", [](double x) { return 1.0 / std::sin(x); }},
        {"asin", [](double x) { return std::asin(x); }},
        {"acos", [](double x) { return std::acos(x); }},
        {"atan", [](double x) { return std::atan(x); }},
        {"acot", [](double x) { return (std::numbers::pi * 0.5) - std::atan(x); }},
        {"asec", [](double x) { return std::acos(1.0 / x); }},
        {"acsc", [](double x) { return std::asin(1.0 / x); }},
        {"sinh", [](double x) { return std::sinh(x); }},
        {"cosh", [](double x) { return std::cosh(x); }},
        {"tanh", [](double x) { return std::tanh(x); }},
        {"coth", [](double x) { return 1.0 / std::tanh(x); }},
        {"sech", [](double x) { return 1.0 / std::cosh(x); }},
        {"csch", [](double x) { return 1.0 / std::sinh(x); }},
        {"asinh", [](double x) { return std::asinh(x); }},
        {"acosh", [](double x) { return std::acosh(x); }},
        {"atanh", [](double x) { return std::atanh(x); }},
        {"acoth", [](double x) { return std::atanh(1.0 / x); }},
        {"asech", [](double x) { return std::acosh(1.0 / x); }},
        {"acsch", [](double x) { return std::asinh(1.0 / x); }},
        {"exp", [](double x) { return std::exp(x); }},
        {"log", [](double x) { return std::log(x); }},
        {"ln", [](double x) { return std::log(x); }},
        {"log10", [](double x) { return std::log10(x); }},
        {"log2", [](double x) { return std::log2(x); }},
        {"sqrt", [](double x) { return std::sqrt(x); }},
        {"abs", [](double x) { return std::abs(x); }},
        {"sign", [](double x) { return x > 0.0 ? 1.0 : (x < 0.0 ? -1.0 : 0.0); }},
        {"erf", [](double x) { return std::erf(x); }},
        {"erfc", [](double x) { return std::erfc(x); }},
        {"gamma", [](double x) { return std::tgamma(x); }},
        {"lgamma", [](double x) { return std::lgamma(x); }},
    };
    return functions;
}

// Numeric value of a ConstantNode: int64 as-is, double as-is, rational num/den
// computed in double.
auto eval_constant(const ConstantNode& c) -> double {
    return std::visit(
        []<typename V>(const V& v) -> double {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return static_cast<double>(v);
            } else if constexpr (std::is_same_v<V, double>) {
                return v;
            } else {  // std::pair<std::int64_t, std::int64_t>
                return static_cast<double>(v.first) / static_cast<double>(v.second);
            }
        },
        c.value);
}

auto finite(double v) -> Result<double> { return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::domain_error); }

auto eval_node(const Expr& e, const std::unordered_map<std::string, double>& bindings) -> Result<double> {
    const auto at = [&](const Expr& part) { return eval_node(part, bindings); };
    return std::visit(
               [&]<class T>(const T& n) -> Result<double> {
                   if constexpr (std::same_as<T, ConstantNode>) {
                       return eval_constant(n);
                   } else if constexpr (std::same_as<T, SymbolNode>) {
                       if (const auto it = bindings.find(n.name); it != bindings.end()) {
                           return it->second;
                       }
                       return n.name == "pi"  ? Result<double>{std::numbers::pi}
                              : n.name == "e" ? Result<double>{std::numbers::e}
                                              : make_error<double>(MathError::domain_error);
                   } else if constexpr (std::same_as<T, AddNode>) {
                       return try_fold(n.terms, 0.0, [&](double sum, const Expr& term) { return at(term).transform([sum](double v) { return sum + v; }); });
                   } else if constexpr (std::same_as<T, MulNode>) {
                       return try_fold(n.factors, 1.0, [&](double product, const Expr& factor) { return at(factor).transform([product](double v) { return product * v; }); });
                   } else if constexpr (std::same_as<T, PowerNode>) {
                       return zip_results(at(n.base), at(n.exponent)).transform(unpacked([](double base, double exponent) { return std::pow(base, exponent); }));
                   } else {
                       if (n.args.size() == 2 && n.name == "atan2") {
                           return zip_results(at(n.args.front()), at(n.args.back())).transform(unpacked([](double y, double x) { return std::atan2(y, x); }));
                       }
                       const auto known = named_function(n.name);
                       if (n.args.size() != 1 || !known) {
                           return make_error<double>(MathError::domain_error);
                       }
                       return at(n.args.front()).transform([&](double v) { return known->get()(v); });
                   }
               },
               e.node().value)
        .and_then(finite);
}

auto compiled(const Expr& e, std::span<const std::string_view> variables) -> Result<AtPoint>;

auto compiled_all(std::span<const Expr> parts, std::span<const std::string_view> variables) -> Result<std::vector<AtPoint>> {
    return try_transform(parts, [&](const Expr& part) { return compiled(part, variables); });
}

auto constant(double v) -> Result<AtPoint> {
    return finite(v).transform([](double value) -> AtPoint { return [value](std::span<const double>) { return value; }; });
}

auto compiled(const Expr& e, std::span<const std::string_view> variables) -> Result<AtPoint> {
    return std::visit(
        [&]<class T>(const T& n) -> Result<AtPoint> {
            if constexpr (std::same_as<T, ConstantNode>) {
                return constant(eval_constant(n));
            } else if constexpr (std::same_as<T, SymbolNode>) {
                const auto found = std::ranges::find(variables, std::string_view{n.name});
                if (found != variables.end()) {
                    return [i = static_cast<std::size_t>(found - variables.begin())](std::span<const double> at) { return checked(at[i]); };
                }
                return n.name == "pi"  ? constant(std::numbers::pi)
                       : n.name == "e" ? constant(std::numbers::e)
                                       : make_error<AtPoint>(MathError::domain_error);
            } else if constexpr (std::same_as<T, AddNode>) {
                return compiled_all(n.terms, variables).transform([](std::vector<AtPoint> parts) -> AtPoint {
                    return [parts = std::move(parts)](std::span<const double> at) {
                        double sum = 0.0;
                        for (const AtPoint& part : parts) {
                            sum += part(at);
                        }
                        return checked(sum);
                    };
                });
            } else if constexpr (std::same_as<T, MulNode>) {
                return compiled_all(n.factors, variables).transform([](std::vector<AtPoint> parts) -> AtPoint {
                    return [parts = std::move(parts)](std::span<const double> at) {
                        double product = 1.0;
                        for (const AtPoint& part : parts) {
                            product *= part(at);
                        }
                        return checked(product);
                    };
                });
            } else if constexpr (std::same_as<T, PowerNode>) {
                return zip_results(compiled(n.base, variables), compiled(n.exponent, variables))
                    .transform(unpacked([](AtPoint base, AtPoint exponent) -> AtPoint {
                        return [base = std::move(base), exponent = std::move(exponent)](std::span<const double> at) {
                            const double b = base(at);
                            const double x = exponent(at);
                            // std::pow gives 1 for 1^NaN and NaN^0, but a part without a value leaves none.
                            return std::isnan(b) || std::isnan(x) ? kNone : checked(std::pow(b, x));
                        };
                    }));
            } else {
                if (n.args.size() == 2 && n.name == "atan2") {
                    return zip_results(compiled(n.args.front(), variables), compiled(n.args.back(), variables))
                        .transform(unpacked([](AtPoint y, AtPoint x) -> AtPoint {
                            return [y = std::move(y), x = std::move(x)](std::span<const double> at) { return checked(std::atan2(y(at), x(at))); };
                        }));
                }
                const auto known = named_function(n.name);
                if (n.args.size() != 1 || !known) {
                    return make_error<AtPoint>(MathError::domain_error);
                }
                return compiled(n.args.front(), variables).transform([&](AtPoint inner) -> AtPoint {
                    return [f = known->get(), inner = std::move(inner)](std::span<const double> at) {
                        const double v = inner(at);
                        return std::isnan(v) ? kNone : checked(f(v));
                    };
                });
            }
        },
        e.node().value);
}

}  // namespace

auto named_function(std::string_view name) -> std::optional<std::reference_wrapper<const Real>> {
    const auto found = table().find(name);
    return found == table().end() ? std::nullopt : std::optional{std::cref(found->second)};
}

auto eval_double(const Expr& e, const std::unordered_map<std::string, double>& bindings) -> Result<double> { return eval_node(e, bindings); }

auto eval_double(const Expr& e, std::string_view var, double x) -> Result<double> {
    return eval_node(e, std::unordered_map<std::string, double>{{std::string{var}, x}});
}

auto compile_double(const Expr& e, std::span<const std::string_view> variables)
    -> Result<std::function<double(std::span<const double>)>> {
    return compiled(e, variables).transform([count = variables.size()](AtPoint f) -> AtPoint {
        return [f = std::move(f), count](std::span<const double> at) { return at.size() == count ? f(at) : kNone; };
    });
}

}  // namespace nimblecas
