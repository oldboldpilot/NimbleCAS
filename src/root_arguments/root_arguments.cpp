// Implementation of nimblecas.root_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.root_arguments;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.library;
import nimblecas.library.bigrational;
import nimblecas.library.symbolic;
import nimblecas.root_sums;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxSize = 2000;  // nodes of an expression

// A sum of square roots from an expression such as 1/2 + sqrt(5)/2.
auto root_sum_of(const Expr& e, int depth) -> std::optional<RootSum> {
    const auto kept = [](const Result<RootSum>& r) { return r ? std::optional{*r} : std::nullopt; };
    const auto exact = exact_number(Conversion<Expr>::to(e));
    if (exact) {
        return RootSum::from_rational(*exact);
    }
    if (depth > 20) {
        return std::nullopt;
    }
    const auto folded = [&](const std::vector<Expr>& parts, RootSum start, const auto& join) -> std::optional<RootSum> {
        for (const Expr& part : parts) {
            const auto one = root_sum_of(part, depth + 1);
            if (!one) {
                return std::nullopt;
            }
            start = join(start, *one);
        }
        return start;
    };
    return std::visit(
        [&]<class T>(const T& n) -> std::optional<RootSum> {
            if constexpr (std::same_as<T, AddNode>) {
                return folded(n.terms, RootSum{}, [](const RootSum& a, const RootSum& b) { return a.add(b); });
            } else if constexpr (std::same_as<T, MulNode>) {
                return folded(n.factors, RootSum::from_int(1), [](const RootSum& a, const RootSum& b) { return a.multiply(b); });
            } else if constexpr (std::same_as<T, PowerNode>) {
                const auto base = root_sum_of(n.base, depth + 1);
                const auto exponent = exact_number(Conversion<Expr>::to(n.exponent));
                if (!base || !exponent) {
                    return std::nullopt;
                }
                const std::string power = exponent->to_string();
                const auto rational = base->rational();
                return power == "-1"                ? kept(base->reciprocal())
                       : power == "2"               ? std::optional{base->multiply(*base)}
                       : power == "1/2" && rational ? kept(RootSum::root_of(*rational))
                                                    : std::nullopt;
            } else if constexpr (std::same_as<T, FunctionNode>) {
                const auto inner = n.name == "sqrt" && n.args.size() == 1 ? root_sum_of(n.args.front(), depth + 1) : std::nullopt;
                const auto rational = inner ? inner->rational() : std::nullopt;
                return rational ? kept(RootSum::root_of(*rational)) : std::nullopt;
            } else {
                return std::nullopt;
            }
        },
        e.node().value);
}

}  // namespace

auto Conversion<RootSum>::from(const Value& v) -> std::optional<RootSum> {
    if (const auto exact = exact_number(v)) {
        return RootSum::from_rational(*exact);
    }
    const auto text = v.get<std::string>();
    const auto e = text && text->size() < 2000 ? parse(*text) : make_error<Expr>(MathError::syntax_error);
    const auto given = e ? std::optional{*e} : v.get<Expr>();
    return given && given->size() <= kMaxSize ? root_sum_of(*given, 0) : std::nullopt;
}
auto Conversion<RootSum>::to(const RootSum& x) -> Value {
    return x.rational().transform([](const BigRational& q) { return to_value(q); }).value_or(Value{x.to_string()});
}

}  // namespace nimblecas
