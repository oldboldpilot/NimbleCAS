// The implementation of nimblecas.standard_library, apart from the generated registrations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.standard_library;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.library;
import nimblecas.library.symbolic;

namespace nimblecas {

namespace {

auto collect_symbols(const Expr& e, std::set<std::string>& out) -> void {
    const auto visit_all = [&out](const std::vector<Expr>& parts) {
        for (const Expr& part : parts) {
            collect_symbols(part, out);
        }
    };
    std::visit(
        [&]<class T>(const T& node) {
            if constexpr (std::same_as<T, SymbolNode>) {
                out.insert(node.name);
            } else if constexpr (std::same_as<T, AddNode>) {
                visit_all(node.terms);
            } else if constexpr (std::same_as<T, MulNode>) {
                visit_all(node.factors);
            } else if constexpr (std::same_as<T, PowerNode>) {
                visit_all({node.base, node.exponent});
            } else if constexpr (std::same_as<T, FunctionNode>) {
                visit_all(node.args);
            }
        },
        e.node().value);
}

}  // namespace

auto standard_library() -> const Library& {
    static const Library library = [] {
        Library out;
        bind_all(out);
        return out;
    }();
    return library;
}

auto Conversion<std::function<double(double)>>::from(const Value& v)
    -> std::optional<std::function<double(double)>> {
    const auto e = as_expression(v);
    if (!e) {
        return std::nullopt;
    }
    std::set<std::string> symbols;
    collect_symbols(*e, symbols);
    if (symbols.size() > 1) {
        return std::nullopt;
    }
    const std::string name = symbols.empty() ? "x" : *symbols.begin();
    return [e = *e, name](double x) {
        return eval_double(e, name, x).value_or(std::numeric_limits<double>::quiet_NaN());
    };
}

}  // namespace nimblecas
