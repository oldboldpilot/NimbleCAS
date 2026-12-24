// Implementation of nimblecas.ode.
// @author Olumuyiwa Oluwasanmi

module nimblecas.ode;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.powerseries;

namespace nimblecas {

auto solve_first_order_system(const SystemOperator& f, const std::vector<Rational>& u0,
                              std::size_t order)
    -> Result<std::vector<PowerSeries>> {
    using Vec = std::vector<PowerSeries>;
    if (order == 0 || !f || u0.empty()) {
        return make_error<Vec>(MathError::domain_error);
    }
    const std::size_t n = u0.size();
    constexpr std::size_t max_order = 512;
    constexpr std::size_t max_terms = 4096;
    if (order > max_order || n > max_terms / order) {
        return make_error<Vec>(MathError::not_implemented);
    }

    // Constant seeds u0[i] + O(x^order), reused as the additive base of every pass.
    Vec base;
    base.reserve(n);
    for (const auto& c : u0) {
        auto seed = PowerSeries::constant(c, order);
        if (!seed) {
            return make_error<Vec>(seed.error());
        }
        base.push_back(std::move(*seed));
    }

    // Current iterate u; start at the constant vector u^(0) = u0.
    Vec u = base;

    // Graded Picard/Taylor: u <- u0 + L^{-1}[f(u)]. One pass fixes one further coefficient
    // of every component, so `order` passes reach the fixed point of the truncated system.
    for (std::size_t pass = 0; pass < order; ++pass) {
        auto rhs = f(u);
        if (!rhs) {
            return make_error<Vec>(rhs.error());
        }
        if (rhs->size() != n) {
            return make_error<Vec>(MathError::domain_error);  // f must return n components
        }
        Vec next;
        next.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            if ((*rhs)[i].order() != order) {
                return make_error<Vec>(MathError::domain_error);  // f must preserve the order
            }
            auto integ = (*rhs)[i].integrate();  // L^{-1}[f_i(u)]
            if (!integ) {
                return make_error<Vec>(integ.error());
            }
            auto u_i = base[i].add(*integ);  // u0[i] + L^{-1}[f_i(u)]
            if (!u_i) {
                return make_error<Vec>(u_i.error());
            }
            next.push_back(std::move(*u_i));
        }
        u = std::move(next);
    }
    return u;
}

auto solve_higher_order(const HigherOrderOperator& f, const std::vector<Rational>& initial,
                        std::size_t order)
    -> Result<PowerSeries> {
    if (order == 0 || !f || initial.empty()) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    const std::size_t k = initial.size();

    // Reduce to the companion first-order system: y_j' = y_{j+1} for j < k-1 and
    // y_{k-1}' = f(y_0, ..., y_{k-1}).
    const SystemOperator companion =
        [f, k](const std::vector<PowerSeries>& y) -> Result<std::vector<PowerSeries>> {
        using Vec = std::vector<PowerSeries>;
        if (y.size() != k) {
            return make_error<Vec>(MathError::domain_error);
        }
        Vec rhs;
        rhs.reserve(k);
        for (std::size_t j = 0; j + 1 < k; ++j) {
            rhs.push_back(y[j + 1]);  // y_j' = y_{j+1}
        }
        auto top = f(y);  // y_{k-1}' = f(y)
        if (!top) {
            return make_error<Vec>(top.error());
        }
        rhs.push_back(std::move(*top));
        return rhs;
    };

    auto sol = solve_first_order_system(companion, initial, order);
    if (!sol) {
        return make_error<PowerSeries>(sol.error());
    }
    return std::move(sol->front());  // y_0 = u
}

auto evaluate(const PowerSeries& s, const Rational& x) -> Result<Rational> {
    const std::size_t n = s.order();
    // Horner from the top coefficient down: acc <- acc * x + c_k.
    Rational acc = s.coefficient(n - 1);
    for (std::size_t idx = n - 1; idx-- > 0;) {
        auto scaled = acc.multiply(x);
        if (!scaled) {
            return make_error<Rational>(scaled.error());
        }
        auto sum = scaled->add(s.coefficient(idx));
        if (!sum) {
            return make_error<Rational>(sum.error());
        }
        acc = *sum;
    }
    return acc;
}

}  // namespace nimblecas
