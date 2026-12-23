// NimbleCAS symbolic differentiation -- implementation unit of nimblecas.diff.
// @author Olumuyiwa Oluwasanmi

module nimblecas.diff;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.parallel;
import nimblecas.cache;

namespace nimblecas {
namespace {

template <typename...>
inline constexpr bool always_false = false;

// Subtree size at/above which a raw-derivative result is worth caching.
inline constexpr std::size_t memo_threshold = 32;

// A constant at which the function has a value and its derivative a pole.
[[nodiscard]] auto ends_at(std::string_view name, const Expr& constant) -> bool {
    const auto is = [&](std::int64_t value) { return constant == Expr::integer(value); };
    if (name == "asin" || name == "acos" || name == "asec" || name == "acsc") {
        return is(1) || is(-1);
    }
    return ((name == "acosh" || name == "asech") && is(1)) || (name == "sqrt" && is(0));
}

// derivative_raw memoises (hash-cons) for sizeable subtrees; derivative_node does the
// work. var is fixed per differentiate() call, so keying the memo on the operand
// alone is sufficient. Repeated operands (Jacobian/Hessian assembly) differentiate once.
[[nodiscard]] auto derivative_raw(const Expr& u, std::string_view var, ExprMemo& memo) -> Expr;
[[nodiscard]] auto derivative_node(const Expr& u, std::string_view var, ExprMemo& memo) -> Expr;

// Small construction helpers for the derivative table.
[[nodiscard]] auto call(std::string name, const Expr& a) -> Expr {
    return Expr::apply(std::move(name), {a});
}
[[nodiscard]] auto neg(const Expr& a) -> Expr {
    return Expr::product({Expr::integer(-1), a});
}
[[nodiscard]] auto square(const Expr& a) -> Expr {
    return Expr::power(a, Expr::integer(2));
}
// (a)^(-1) — reciprocal.
[[nodiscard]] auto recip(const Expr& a) -> Expr {
    return Expr::power(a, Expr::integer(-1));
}
// n / d as one number. For d = 0, which no caller asks for, it stays the quotient n * d^-1.
[[nodiscard]] auto fraction(std::int64_t n, std::int64_t d) -> Expr {
    auto q = Expr::rational(n, d);
    return q ? *std::move(q) : Expr::product({Expr::integer(n), Expr::power(Expr::integer(d), Expr::integer(-1))});
}
// (a)^(-1/2) — inverse square root.
[[nodiscard]] auto inv_sqrt(const Expr& a) -> Expr {
    return Expr::power(a, fraction(-1, 2));
}
[[nodiscard]] auto one_plus(const Expr& a) -> Expr {
    return Expr::sum({Expr::integer(1), a});
}
[[nodiscard]] auto one_minus(const Expr& a) -> Expr {
    return Expr::sum({Expr::integer(1), neg(a)});
}

// Outer derivative f'(arg) for a known unary function f, else nullopt. Covers
// elementary, inverse-trig, hyperbolic, and special functions (ROADMAP 7.1/7.19).
[[nodiscard]] auto known_function_derivative(std::string_view name, const Expr& u)
    -> std::optional<Expr> {
    // --- exponential / logarithm / roots ---
    if (name == "exp") {
        return call("exp", u);
    }
    if (name == "ln" || name == "log") {
        return recip(u);  // 1/u
    }
    if (name == "log10") {
        return recip(Expr::product({u, call("ln", Expr::integer(10))}));
    }
    if (name == "log2") {
        return recip(Expr::product({u, call("ln", Expr::integer(2))}));
    }
    if (name == "sqrt") {
        return Expr::product({fraction(1, 2), inv_sqrt(u)});  // (1/2) u^(-1/2)
    }

    // --- trigonometric ---
    if (name == "sin") {
        return call("cos", u);
    }
    if (name == "cos") {
        return neg(call("sin", u));
    }
    if (name == "tan") {
        return one_plus(square(call("tan", u)));  // 1 + tan^2
    }
    if (name == "cot") {
        return neg(one_plus(square(call("cot", u))));  // -(1 + cot^2)
    }
    if (name == "sec") {
        return Expr::product({call("sec", u), call("tan", u)});  // sec*tan
    }
    if (name == "csc") {
        return neg(Expr::product({call("csc", u), call("cot", u)}));  // -csc*cot
    }

    // --- inverse trigonometric ---
    if (name == "asin") {
        return inv_sqrt(one_minus(square(u)));  // (1 - u^2)^(-1/2)
    }
    if (name == "acos") {
        return neg(inv_sqrt(one_minus(square(u))));
    }
    if (name == "atan") {
        return recip(one_plus(square(u)));  // 1/(1 + u^2)
    }
    if (name == "acot") {
        return neg(recip(one_plus(square(u))));  // -1/(1 + u^2)
    }
    if (name == "asec") {
        // 1 / (|u| * sqrt(u^2 - 1))
        return recip(Expr::product(
            {call("abs", u), call("sqrt", Expr::sum({square(u), Expr::integer(-1)}))}));
    }
    if (name == "acsc") {
        // -1 / (|u| * sqrt(u^2 - 1))
        return neg(recip(Expr::product(
            {call("abs", u), call("sqrt", Expr::sum({square(u), Expr::integer(-1)}))})));
    }

    // --- hyperbolic ---
    if (name == "sinh") {
        return call("cosh", u);
    }
    if (name == "cosh") {
        return call("sinh", u);
    }
    if (name == "tanh") {
        return one_minus(square(call("tanh", u)));  // 1 - tanh^2
    }
    if (name == "coth") {
        return one_minus(square(call("coth", u)));  // 1 - coth^2 = -csch^2
    }
    if (name == "sech") {
        return neg(Expr::product({call("sech", u), call("tanh", u)}));  // -sech*tanh
    }
    if (name == "csch") {
        return neg(Expr::product({call("csch", u), call("coth", u)}));  // -csch*coth
    }
    if (name == "asinh") {
        return inv_sqrt(one_plus(square(u)));  // (1 + u^2)^(-1/2)
    }
    if (name == "acosh") {
        return inv_sqrt(Expr::sum({square(u), Expr::integer(-1)}));  // (u^2 - 1)^(-1/2)
    }
    if (name == "atanh") {
        return recip(one_minus(square(u)));  // 1/(1 - u^2)
    }
    if (name == "acoth") {
        return recip(one_minus(square(u)));  // 1/(1 - u^2)
    }
    if (name == "asech") {
        // -1 / (u * sqrt(1 - u^2))
        return neg(recip(Expr::product({u, call("sqrt", one_minus(square(u)))})));
    }
    if (name == "acsch") {
        // -1 / (|u| * sqrt(1 + u^2))
        return neg(recip(Expr::product({call("abs", u), call("sqrt", one_plus(square(u)))})));
    }

    // --- special functions (ROADMAP 7.1 / A&S) ---
    if (name == "erf") {
        // (2/sqrt(pi)) * exp(-u^2)
        return Expr::product({Expr::integer(2), recip(call("sqrt", Expr::symbol("pi"))),
                              call("exp", neg(square(u)))});
    }
    if (name == "erfc") {
        return neg(Expr::product({Expr::integer(2), recip(call("sqrt", Expr::symbol("pi"))),
                                  call("exp", neg(square(u)))}));
    }
    if (name == "erfi") {
        // (2/sqrt(pi)) * exp(u^2)
        return Expr::product(
            {Expr::integer(2), recip(call("sqrt", Expr::symbol("pi"))), call("exp", square(u))});
    }
    if (name == "dawson") {
        // 1 - 2*u*dawson(u)
        return one_minus(Expr::product({Expr::integer(2), u, call("dawson", u)}));
    }
    if (name == "fresnelC") {
        // cos(pi * u^2 / 2)
        return call("cos", Expr::product({fraction(1, 2), Expr::symbol("pi"),
                                          square(u)}));
    }
    if (name == "fresnelS") {
        // sin(pi * u^2 / 2)
        return call("sin", Expr::product({fraction(1, 2), Expr::symbol("pi"),
                                          square(u)}));
    }
    if (name == "gamma") {
        // gamma'(u) = gamma(u) * digamma(u)
        return Expr::product({call("gamma", u), call("digamma", u)});
    }
    if (name == "lgamma") {
        return call("digamma", u);
    }
    if (name == "digamma") {
        return Expr::apply("polygamma", {Expr::integer(1), u});
    }
    if (name == "Ei") {
        return Expr::product({call("exp", u), recip(u)});
    }
    if (name == "E1") {
        return neg(Expr::product({call("exp", neg(u)), recip(u)}));
    }
    if (name == "li") {
        return recip(call("ln", u));
    }
    if (name == "dilog") {
        // the dilogarithm Li_2: d/du Li_2(u) = -ln(1 - u)/u
        return neg(Expr::product({call("ln", one_minus(u)), recip(u)}));
    }
    if (name == "Si") {
        return Expr::product({call("sin", u), recip(u)});
    }
    if (name == "Ci") {
        return Expr::product({call("cos", u), recip(u)});
    }
    if (name == "Shi") {
        return Expr::product({call("sinh", u), recip(u)});
    }
    if (name == "Chi") {
        return Expr::product({call("cosh", u), recip(u)});
    }
    if (name == "lambertW") {
        // W'(u) = W(u) / (u * (1 + W(u)))
        const Expr w = call("lambertW", u);
        return Expr::product({w, recip(Expr::product({u, one_plus(w)}))});
    }
    if (name == "wrightOmega") {
        // omega'(u) = omega(u) / (1 + omega(u))
        const Expr w = call("wrightOmega", u);
        return Expr::product({w, recip(one_plus(w))});
    }
    if (name == "airyAi") {
        return call("airyAiPrime", u);
    }
    if (name == "airyAiPrime") {
        return Expr::product({u, call("airyAi", u)});
    }
    if (name == "airyBi") {
        return call("airyBiPrime", u);
    }
    if (name == "airyBiPrime") {
        return Expr::product({u, call("airyBi", u)});
    }
    if (name == "ellipticK") {
        // dK/dm = (E(m) - (1 - m)*K(m)) / (2*m*(1 - m))
        return Expr::product(
            {Expr::sum({call("ellipticE", u),
                        neg(Expr::product({one_minus(u), call("ellipticK", u)}))}),
             recip(Expr::product({Expr::integer(2), u, one_minus(u)}))});
    }
    if (name == "ellipticE") {
        // dE/dm = (E(m) - K(m)) / (2*m)
        return Expr::product(
            {Expr::sum({call("ellipticE", u), neg(call("ellipticK", u))}),
             recip(Expr::product({Expr::integer(2), u}))});
    }

    return std::nullopt;
}

// Outer derivative ∂f/∂u(p, u) for a known 2-arg special function whose first
// parameter p is independent of the differentiation variable, else nullopt.
[[nodiscard]] auto known_binary_function_derivative(std::string_view name, const Expr& p,
                                                    const Expr& u) -> std::optional<Expr> {
    if (name == "lambertW") {
        // ∂/∂u W_k(u) = W_k(u) / (u * (1 + W_k(u)))
        const Expr w = Expr::apply("lambertW", {p, u});
        return Expr::product({w, recip(Expr::product({u, one_plus(w)}))});
    }
    if (name == "polygamma") {
        // ∂/∂u polygamma(n, u) = polygamma(n + 1, u)
        return Expr::apply("polygamma", {one_plus(p), u});
    }
    const Expr half = fraction(1, 2);
    const Expr pm1 = Expr::sum({p, Expr::integer(-1)});
    const Expr pp1 = one_plus(p);
    if (name == "besselJ") {
        return Expr::product(
            {half, Expr::sum({Expr::apply("besselJ", {pm1, u}),
                              neg(Expr::apply("besselJ", {pp1, u}))})});
    }
    if (name == "besselY") {
        return Expr::product(
            {half, Expr::sum({Expr::apply("besselY", {pm1, u}),
                              neg(Expr::apply("besselY", {pp1, u}))})});
    }
    if (name == "besselI") {
        return Expr::product(
            {half, Expr::sum({Expr::apply("besselI", {pm1, u}),
                              Expr::apply("besselI", {pp1, u})})});
    }
    if (name == "besselK") {
        return neg(Expr::product(
            {half, Expr::sum({Expr::apply("besselK", {pm1, u}),
                              Expr::apply("besselK", {pp1, u})})}));
    }
    return std::nullopt;
}

auto derivative_node(const Expr& u, std::string_view var, ExprMemo& memo) -> Expr {
    return std::visit(
        [&]<typename T>(const T& n) -> Expr {
            if constexpr (std::is_same_v<T, ConstantNode>) {
                return Expr::integer(0);
            } else if constexpr (std::is_same_v<T, SymbolNode>) {
                return Expr::integer(n.name == var ? 1 : 0);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                // Sum rule: terms are independent -> cost-gated order-preserving map.
                const bool par = parallel::forks_subtree(u.size());
                auto terms = parallel::transform_index_if(
                    par, n.terms.size(),
                    [&](std::size_t i) { return derivative_raw(n.terms[i], var, memo); });
                return Expr::sum(std::move(terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                // Leibniz: d(prod f_i) = sum_i ( f_i' * prod_{j!=i} f_j ). The summand
                // for each i is independent -> cost-gated parallel map over i.
                const bool par = parallel::forks_subtree(u.size());
                auto terms = parallel::transform_index_if(par, n.factors.size(), [&](std::size_t i) {
                    std::vector<Expr> parts;
                    parts.reserve(n.factors.size());
                    parts.push_back(derivative_raw(n.factors[i], var, memo));
                    for (std::size_t j = 0; j < n.factors.size(); ++j) {
                        if (j != i) {
                            parts.push_back(n.factors[j]);
                        }
                    }
                    return Expr::product(std::move(parts));
                });
                return Expr::sum(std::move(terms));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                // d(f^g) = f^g * ( g'*ln(f) + g * f' / f )
                const Expr& f = n.base;
                const Expr& g = n.exponent;
                const Expr df = derivative_raw(f, var, memo);
                const Expr dg = derivative_raw(g, var, memo);
                const Expr term1 = Expr::product({dg, Expr::apply("ln", {f})});
                const Expr term2 = Expr::product({g, df, Expr::power(f, Expr::integer(-1))});
                return Expr::product({Expr::power(f, g), Expr::sum({term1, term2})});
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                if (n.args.size() == 1) {
                    if (ends_at(n.name, n.args.front())) {
                        return Expr::integer(0);
                    }
                    if (auto outer = known_function_derivative(n.name, n.args.front())) {
                        // chain rule: f'(arg) * arg'
                        return Expr::product(
                            {*outer, derivative_raw(n.args.front(), var, memo)});
                    }
                } else if (n.args.size() == 2 &&
                           free_of(n.args[0], Expr::symbol(std::string(var)))) {
                    if (auto outer =
                            known_binary_function_derivative(n.name, n.args[0], n.args[1])) {
                        return Expr::product(
                            {*outer, derivative_raw(n.args[1], var, memo)});
                    }
                }
                // unknown / multi-argument: leave an unevaluated derivative
                return Expr::apply("Derivative", {u, Expr::symbol(std::string(var))});
            } else {
                static_assert(always_false<T>, "derivative_node: unhandled ExprNode kind");
            }
        },
        u.node().value);
}

// Hash-consing wrapper: identical operands differentiate once (var fixed per call).
auto derivative_raw(const Expr& u, std::string_view var, ExprMemo& memo) -> Expr {
    if (u.size() < memo_threshold) {
        return derivative_node(u, var, memo);
    }
    return memo.get_or_compute_value(u, [&] { return derivative_node(u, var, memo); });
}

}  // namespace

auto differentiate(const Expr& u, std::string_view var) -> Result<Expr> {
    const auto derivative = [&](const Expr& e) {
        // Identical subtrees are differentiated once. Only a parallel walk needs more than one shard.
        ExprMemo memo(parallel::forks_subtree(e.size()) ? 64 : 1);
        return simplify(derivative_raw(e, var, memo));
    };
    return derivative(u).or_else([&](MathError error) -> Result<Expr> {
        if (error != MathError::division_by_zero) {
            return make_error<Expr>(error);
        }
        // The argument of a function may be a constant in disguise, as in asin(x^-1 x).
        return simplify(u).and_then(derivative);
    });
}

}  // namespace nimblecas
