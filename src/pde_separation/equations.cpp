// Implementation of nimblecas.pde_separation.equations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pde_separation.equations;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.expand;
import nimblecas.tensor_algebra.zero;
import nimblecas.pde_analysis;

namespace nimblecas {

namespace {

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
template <class T>
auto unsupported() -> Result<T> { return make_error<T>(MathError::not_implemented); }

auto product(Expr a, Expr b) -> Expr { return Expr::product({std::move(a), std::move(b)}); }
auto negative(const Expr& a) -> Expr { return product(Expr::integer(-1), a); }
auto proved(const Expr& e) -> bool { return prove_zero(e) == Proof::yes; }

// c times the product over the variables of f_i^(orders_i) / f_i.
struct SeparableTerm {
    Expr coefficient;
    DerivativeOrders orders;
};

}  // namespace

auto separate_variables(const Pde& pde) -> Result<SeparatedEquations> {
    using Out = SeparatedEquations;
    const auto checked = make_pde(pde.equation, pde.variables, pde.unknown);
    if (!checked || pde.variables.size() < 2 || derivatives_in(*checked, checked->equation).empty() ||
        (pde.unknown != "f" && !free_of(pde.equation, Expr::symbol("f")))) {
        return domain<Out>();
    }
    const std::size_t n = pde.variables.size();
    const auto constant = [](std::size_t i) { return std::format("k{}", i); };
    for (std::size_t i = 1; i < n; ++i) {
        if (!free_of(pde.equation, Expr::symbol(constant(i)))) {
            return domain<Out>();
        }
    }
    std::vector<SeparableTerm> terms;
    std::vector<Expr> rest{checked->equation};
    const auto add_term = [&](const DerivativeOrders& orders, const Expr& name, const Expr& c) -> Result<void> {
        if (!derivatives_in(*checked, c).empty()) {
            return unsupported<void>();
        }
        rest.push_back(negative(product(c, name)));
        // A coefficient that is a sum, such as x^2 + y^2, separates term by term.
        const auto flat = expand(c);
        if (flat && std::holds_alternative<AddNode>(flat->node().value)) {
            for (const Expr& part : std::get<AddNode>(flat->node().value).terms) {
                terms.push_back({.coefficient = part, .orders = orders});
            }
        } else {
            terms.push_back({.coefficient = c, .orders = orders});
        }
        return {};
    };
    return try_for_each(derivatives_in(*checked, checked->equation), [&](const DerivativeOrders& orders) {
        return derivative_symbol(*checked, orders).and_then([&](const Expr& name) {
            return differentiate(checked->equation, name.to_string()).and_then(tidy).and_then([&](const Expr& slope) { return add_term(orders, name, slope); });
        });
    }).and_then([&]() -> Result<Out> {
        if (!proved(Expr::sum(std::move(rest)))) {  // not linear and homogeneous
            return unsupported<Out>();
        }
        const auto depends = [&](const SeparableTerm& t, std::size_t i) {
            return t.orders.at(i) > 0 || !differentiate(t.coefficient, pde.variables.at(i)).transform(proved).value_or(false);
        };
        Out out;
        std::set<std::size_t> left;
        for (std::size_t i = 0; i < n; ++i) {
            left.insert(i);
        }
        const auto factor = [&](std::size_t i, const std::vector<SeparableTerm>& part) -> Result<Pde> {
            std::vector<Expr> sum;
            for (const SeparableTerm& t : part) {
                const std::string name = t.orders.at(i) == 0 ? "f" : "f_" + std::string(t.orders.at(i), pde.variables.at(i).front());
                sum.push_back(product(t.coefficient, Expr::symbol(name)));
            }
            return tidy(Expr::sum(std::move(sum))).and_then([&](const Expr& e) { return make_pde(e, {pde.variables.at(i)}, "f"); });
        };
        std::optional<Result<Out>> decided;
        return try_repeat([&] { return !decided && left.size() > 1; }, [&]() -> Result<void> {
            bool split = false;
            std::vector<Expr> multipliers{Expr::integer(1)};
            for (const SeparableTerm& t : terms) {
                multipliers.push_back(Expr::power(t.coefficient, Expr::integer(-1)));
            }
            return try_find_first(multipliers, [&](const Expr& m) -> Result<std::optional<bool>> {
                std::vector<SeparableTerm> scaled;
                for (const SeparableTerm& t : terms) {
                    auto c = tidy(product(m, t.coefficient));
                    if (!c) {
                        break;
                    }
                    scaled.push_back({.coefficient = std::move(*c), .orders = t.orders});
                }
                if (scaled.size() != terms.size()) {
                    return {};
                }
                return try_find_first(left, [&](const std::size_t i) -> Result<std::optional<bool>> {
                    // The terms that contain x_i must contain no other variable.
                    std::vector<SeparableTerm> own;
                    std::vector<SeparableTerm> others;
                    const bool alone = std::ranges::all_of(scaled, [&](const SeparableTerm& t) {
                        const bool mine = depends(t, i);
                        (mine ? own : others).push_back(t);
                        return !mine || std::ranges::none_of(left, [&](std::size_t j) { return j != i && depends(t, j); });
                    });
                    if (!alone || own.empty() || others.empty()) {
                        return {};
                    }
                    // own = k, so others + k = 0.
                    const Expr k = Expr::symbol(constant(out.constants.size() + 1));
                    out.constants.push_back(constant(out.constants.size() + 1));
                    own.push_back({.coefficient = negative(k), .orders = DerivativeOrders(n, 0)});
                    others.push_back({.coefficient = k, .orders = DerivativeOrders(n, 0)});
                    return factor(i, own).and_then([&](auto equation) -> Result<std::optional<bool>> {
                        out.factors.push_back(std::move(equation));
                        terms = std::move(others);
                        left.erase(i);
                        split = true;
                        return true;
                    });
                }).and_then([&](const auto&) -> Result<std::optional<bool>> {
                    if (split) {
                        return true;
                    }
                    return {};
                });
            }).and_then([&](const auto&) -> Result<void> {
                if (!split) {
                    decided = unsupported<Out>();
                    return {};
                }
                return {};
            });
        }).and_then([&]() -> Result<Out> {
            if (decided) {
                return *std::move(decided);
            }
            return factor(*left.begin(), terms).transform([&](const Pde& last) {
                out.factors.push_back(last);
                return std::move(out);
            });
        });
    });
}

}  // namespace nimblecas
