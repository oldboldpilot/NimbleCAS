// Implementation of nimblecas.linear_systems.symbolic.
// @author Olumuyiwa Oluwasanmi

module nimblecas.linear_systems.symbolic;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.linear_systems;

namespace nimblecas::lti {

namespace {

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> {
    return make_error<T>(e);
}

auto tidy(const Expr& e) -> Expr {
    auto out = e;
    if (const auto s = simplify(out)) {
        out = *s;
    }
    if (const auto x = expand(out); x && x->size() < 400) {
        if (const auto s = simplify(*x)) {
            out = *s;
        }
    }
    return out;
}

auto is_zero_expr(const Expr& e) -> bool { return e == Expr::integer(0); }

}  // namespace

auto routh_table(std::span<const Expr> coefficients) -> Result<RouthTable> {
    std::vector<Expr> c;
    for (const Expr& e : coefficients) {
        c.push_back(tidy(e));
    }
    while (!c.empty() && is_zero_expr(c.back())) {
        c.pop_back();
    }
    if (c.empty()) {
        return fail<RouthTable>();
    }
    if (c.size() > 21) {
        return fail<RouthTable>(MathError::not_implemented);
    }
    const std::size_t n = c.size() - 1;
    RouthTable out;
    out.rows.assign(n + 1, std::vector<Expr>(n / 2 + 1, Expr::integer(0)));
    for (std::size_t k = 0; k <= n; ++k) {
        out.rows.at(k % 2).at(k / 2) = c.at(n - k);
    }
    for (std::size_t row = 0; row <= n; ++row) {
        if (row >= 2) {
            const auto& above = out.rows.at(row - 1);
            const auto& further = out.rows.at(row - 2);
            const auto pivot = above.front();
            const auto inverse = Expr::power(pivot, Expr::integer(-1));
            for (std::size_t j = 0; j + 1 < above.size(); ++j) {
                const auto cross = Expr::product({Expr::integer(-1), further.front(), above.at(j + 1)});
                const auto value = Expr::sum({further.at(j + 1), Expr::product({cross, inverse})});
                out.rows.at(row).at(j) = tidy(value);
                if (out.rows.at(row).at(j).size() > 100000) {
                    return fail<RouthTable>(MathError::overflow);
                }
            }
        }
        if (is_zero_expr(out.rows.at(row).front())) {
            return fail<RouthTable>(MathError::undefined_value);
        }
        out.first_column.push_back(out.rows.at(row).front());
    }
    return out;
}

auto jury_table(std::span<const Expr> coefficients) -> Result<RouthTable> {
    if (coefficients.empty() || coefficients.size() > 21) {
        return fail<RouthTable>(coefficients.empty() ? MathError::domain_error
                                                     : MathError::not_implemented);
    }
    const std::size_t n = coefficients.size() - 1;
    std::vector<std::vector<Expr>> terms(n + 1);
    for (std::size_t k = 0; k <= n; ++k) {
        const auto term = mobius_coefficients(n, k);
        for (std::size_t j = 0; j <= n; ++j) {
            terms.at(j).push_back(Expr::product({Expr::integer(term.at(j)), coefficients[k]}));
        }
    }
    std::vector<Expr> mapped;
    for (auto& t : terms) {
        mapped.push_back(tidy(Expr::sum(std::move(t))));
    }
    if (is_zero_expr(mapped.back())) {
        return fail<RouthTable>(MathError::undefined_value);  // a root at z = -1
    }
    return routh_table(mapped);
}

}  // namespace nimblecas::lti
