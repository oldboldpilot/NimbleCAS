// The named functions of nimblecas.evalnum, and expressions made ready for many points.
// @author Olumuyiwa Oluwasanmi

module nimblecas.evalnum;

import std;
import nimblecas.core;
import nimblecas.symbolic;

namespace nimblecas {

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

auto compiled(const Expr& e, std::span<const std::string_view> variables) -> Result<AtPoint>;

auto compiled_all(std::span<const Expr> parts, std::span<const std::string_view> variables) -> Result<std::vector<AtPoint>> {
    return try_transform(parts, [&](const Expr& part) { return compiled(part, variables); });
}

auto constant(double v) -> Result<AtPoint> {
    return std::isfinite(v) ? Result<AtPoint>{[v](std::span<const double>) { return v; }} : make_error<AtPoint>(MathError::domain_error);
}

auto compiled(const Expr& e, std::span<const std::string_view> variables) -> Result<AtPoint> {
    return std::visit(
        [&]<class T>(const T& n) -> Result<AtPoint> {
            if constexpr (std::same_as<T, ConstantNode>) {
                return eval_double(e, std::unordered_map<std::string, double>{}).and_then(constant);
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

auto compile_double(const Expr& e, std::span<const std::string_view> variables)
    -> Result<std::function<double(std::span<const double>)>> {
    return compiled(e, variables).transform([count = variables.size()](AtPoint f) -> AtPoint {
        return [f = std::move(f), count](std::span<const double> at) { return at.size() == count ? f(at) : kNone; };
    });
}

}  // namespace nimblecas
