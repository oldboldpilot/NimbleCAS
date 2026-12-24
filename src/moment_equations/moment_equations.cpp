// The implementation of nimblecas.moment_equations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.moment_equations;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.combinatorics;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.stochastic_calculus;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxOrder = 12;
constexpr std::size_t kMaxMoments = 500;
constexpr std::size_t kMaxFactors = 64;

// The total order, where everything above the largest that is allowed counts as one more than it.
auto order_of(const MomentIndex& p) -> std::size_t {
    return std::ranges::fold_left(p, std::size_t{0}, [](std::size_t sum, std::size_t q) {
        return std::min(sum + std::min(q, kMaxOrder + 1), kMaxOrder + 1);
    });
}

// The number of indices up to p, which bounds the work; saturated.
auto size_of(const MomentIndex& p) -> std::size_t {
    return std::ranges::fold_left(p, std::size_t{1}, [](std::size_t product, std::size_t q) {
        return std::min(product * (std::min(q, kMaxFactors) + 1), kMaxFactors + 1);
    });
}

auto named(std::string_view letter, const MomentIndex& powers) -> std::string {
    std::string out{letter};
    for (const std::size_t p : powers) {
        out += "_" + std::to_string(p);
    }
    return out;
}

auto tidy_sum(const std::vector<Expr>& terms) -> Result<Expr> {
    return terms.empty() ? Result<Expr>{Expr::integer(0)} : simplify(Expr::sum(terms)).and_then(expand);
}

// The indices q <= p, all of them.
auto below(const MomentIndex& p) -> std::vector<MomentIndex> {
    std::vector<MomentIndex> out{{}};
    for (const std::size_t top : p) {
        std::vector<MomentIndex> longer;
        for (const MomentIndex& start : out) {
            for (std::size_t q = 0; q <= top; ++q) {
                longer.push_back(start);
                longer.back().push_back(q);
            }
        }
        out = std::move(longer);
    }
    return out;
}

// The two-way relation of moments and cumulants. With i a variable of p and r = p - e_i,
//     m(p) = sum over q <= r of C(r, q) k(q + e_i) m(r - q),
// where q = r gives k(p) itself.
class Relation {
public:
    // The value of a moment or cumulant that is known, or nothing for one to be computed.
    using Known = std::function<std::optional<MvPoly>(const MomentIndex&)>;
    Relation(Known moment, Known cumulant) : moment_(std::move(moment)), cumulant_(std::move(cumulant)) {}

    auto moment(const MomentIndex& p) -> Result<MvPoly> {
        if (order_of(p) == 0) {
            return MvPoly::one();
        }
        if (const auto known = moment_(p)) {
            return *known;
        }
        return remembered(moments_, p, [&] {
            return cumulant(p).and_then([&](const MvPoly& k) {
                return others(p).transform([&](const MvPoly& rest) { return k + rest; });
            });
        });
    }
    auto cumulant(const MomentIndex& p) -> Result<MvPoly> {
        if (const auto known = cumulant_(p)) {
            return *known;
        }
        return remembered(cumulants_, p, [&] {
            return moment(p).and_then([&](const MvPoly& m) {
                return others(p).transform([&](const MvPoly& rest) { return m - rest; });
            });
        });
    }

private:
    template <class F>
    static auto remembered(std::map<MomentIndex, MvPoly>& store, const MomentIndex& p, F compute) -> Result<MvPoly> {
        if (const auto found = store.find(p); found != store.end()) {
            return found->second;
        }
        return compute().transform([&](const MvPoly& value) {
            store.emplace(p, value);
            return value;
        });
    }
    // The sum above without the term k(p).
    auto others(const MomentIndex& p) -> Result<MvPoly> {
        const auto i = std::ranges::distance(p.begin(), std::ranges::find_if(p, [](std::size_t n) { return n > 0; }));
        if (size_of(p) > kMaxFactors) {
            return make_error<MvPoly>(MathError::not_implemented);
        }
        MomentIndex r = p;
        --*std::next(r.begin(), i);
        MvPoly sum;
        for (MomentIndex q : below(r)) {
            if (q == r) {
                continue;
            }
            std::int64_t ways = 1;
            MomentIndex left;
            for (const auto& [n, k] : std::views::zip(r, q)) {
                // At most C(12, 6) for one variable, and the product is at most C(order, .).
                ways *= binomial_int64(static_cast<std::int64_t>(n), static_cast<std::int64_t>(k)).value_or(0);
                left.push_back(n - k);
            }
            ++*std::next(q.begin(), i);
            const auto k = cumulant(q);
            const auto m = moment(left);
            if (!k || !m) {
                return k ? m : k;
            }
            sum = sum + (*k * *m).scalar_mul(BigRational::from_int(ways));
        }
        return sum;
    }

    Known moment_;
    Known cumulant_;
    std::map<MomentIndex, MvPoly> moments_;
    std::map<MomentIndex, MvPoly> cumulants_;
};

auto symbol_for(std::string_view letter) -> Relation::Known {
    return [letter = std::string{letter}](const MomentIndex& p) { return std::optional{MvPoly::variable(named(letter, p))}; };
}
auto unknown() -> Relation::Known {
    return [](const MomentIndex&) { return std::optional<MvPoly>{}; };
}

auto as_expression(const MvPoly& p) -> Result<Expr> {
    std::vector<Expr> terms;
    return try_for_each(p.terms(), [&](const MvTerm& term) -> Result<void> {
        return exact_expr(term.coeff).transform([&](const auto& c) {
            std::vector<Expr> factors{c};
            for (const auto& [name, power] : term.mon.powers) {
                factors.push_back(Expr::power(Expr::symbol(name), Expr::integer(static_cast<std::int64_t>(power))));
            }
            terms.push_back(Expr::product(std::move(factors)));
        });
    }).and_then([&]() -> Result<Expr> { return simplify(Expr::sum(std::move(terms))); });
}

// Every index with n entries and a total order of 1 to `order`, by increasing order.
auto indices(std::size_t n, std::size_t order) -> std::vector<MomentIndex> {
    std::vector<MomentIndex> out{{}};
    for (std::size_t i = 0; i < n && out.size() <= kMaxMoments + 1; ++i) {
        std::vector<MomentIndex> longer;
        for (const MomentIndex& start : out) {
            for (std::size_t p = order - order_of(start) + 1; p-- > 0;) {
                longer.push_back(start);
                longer.back().push_back(p);
            }
        }
        out = std::move(longer);
    }
    std::erase_if(out, [](const MomentIndex& p) { return order_of(p) == 0; });
    std::ranges::stable_sort(out, {}, order_of);
    return out;
}

// E prod x_i^p_i for the lognormal law, whose logarithm is normal:
// prod m_i^p_i prod (m_ii / m_i^2)^(p_i (p_i - 1) / 2) prod_(i < j) (m_ij / (m_i m_j))^(p_i p_j).
auto lognormal_moment(const MomentIndex& p) -> Expr {
    const auto unit = [&](std::size_t i, std::size_t j) {
        MomentIndex q(p.size(), 0);
        ++q.at(i);
        ++q.at(j);
        return Expr::symbol(moment_name(q));
    };
    const auto mean = [&](std::size_t i) {
        MomentIndex q(p.size(), 0);
        ++q.at(i);
        return Expr::symbol(moment_name(q));
    };
    const auto power = [](const Expr& base, std::size_t n) {
        return Expr::power(base, Expr::integer(static_cast<std::int64_t>(n)));
    };
    std::vector<Expr> factors;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const std::size_t pi = p.at(i);
        if (pi == 0) {
            continue;
        }
        factors.push_back(power(mean(i), pi));
        factors.push_back(power(unit(i, i) / power(mean(i), 2), pi * (pi - 1) / 2));
        for (std::size_t j = 0; j < i; ++j) {
            factors.push_back(power(unit(i, j) / (mean(i) * mean(j)), pi * p.at(j)));
        }
    }
    return Expr::product(std::move(factors));
}

}  // namespace

auto moment_name(const MomentIndex& powers) -> std::string { return named("m", powers); }

auto moment_equations(const Sde& sde, std::size_t order, MomentClosure closure) -> Result<MomentSystem> {
    if (order < 1 || order > kMaxOrder || (closure == MomentClosure::lognormal && order != 2)) {
        return make_error<MomentSystem>(MathError::domain_error);
    }
    return check_sde(sde).and_then([&]() -> Result<MomentSystem> {
        MomentSystem out{.moments = indices(sde.variables.size(), order), .names = {}, .derivatives = {}, .closed = true};
        if (out.moments.size() > kMaxMoments) {
            return make_error<MomentSystem>(MathError::not_implemented);
        }
        Relation gaussian_like(
            [order](const MomentIndex& p) {
                return order_of(p) <= order ? std::optional{MvPoly::variable(moment_name(p))} : std::nullopt;
            },
            [order](const MomentIndex& p) { return order_of(p) > order ? std::optional{MvPoly::zero()} : std::nullopt; });
        const auto expectation = [&](const MomentIndex& p) -> Result<Expr> {
            if (order_of(p) == 0) {
                return Expr::integer(1);
            }
            if (order_of(p) <= order) {
                return Expr::symbol(moment_name(p));
            }
            out.closed = false;
            switch (closure) {
                case MomentClosure::zero_moments: return Expr::integer(0);
                case MomentClosure::zero_cumulants: return gaussian_like.moment(p).and_then(as_expression);
                case MomentClosure::lognormal: return lognormal_moment(p);
                case MomentClosure::none: break;
            }
            return make_error<Expr>(MathError::undefined_value);
        };
        return try_for_each(out.moments, [&](const MomentIndex& p) -> Result<void> {
            std::vector<Expr> factors;
            for (const auto& [name, power] : std::views::zip(sde.variables, p)) {
                factors.push_back(Expr::power(Expr::symbol(name), Expr::integer(static_cast<std::int64_t>(power))));
            }
            return generator(sde, Expr::product(std::move(factors)))
                            .and_then([&](const Expr& e) { return polynomial_terms(e, sde.variables); })
                            .and_then([&](const PolynomialTerms& terms) -> Result<Expr> {
                                std::vector<Expr> parts;
                                return try_for_each(terms, [&](const auto& entry) -> Result<void> {
                                    const auto& [q, c] = entry;
                                    return expectation(q).transform([&](const auto& m) { parts.push_back(c * m); });
                                }).and_then([&]() -> Result<Expr> { return tidy_sum(parts); });
                            }).transform([&](auto rate) {
                out.names.push_back(moment_name(p));
                out.derivatives.push_back(std::move(rate));
            });
        }).and_then([&]() -> Result<MomentSystem> { return std::move(out); });
    });
}

auto linear_moments(const MomentSystem& system) -> Result<LinearMoments> {
    if (system.names.empty() || system.names.size() != system.derivatives.size()) {
        return make_error<LinearMoments>(MathError::domain_error);
    }
    LinearMoments out;
    return try_for_each(system.derivatives, [&](const Expr& rate) -> Result<void> {
        return polynomial_terms(rate, system.names).and_then([&](const auto& terms) -> Result<void> {
            out.constant.push_back(Expr::integer(0));
            out.matrix.emplace_back(system.names.size(), Expr::integer(0));
            for (const auto& [powers, c] : terms) {
                if (order_of(powers) > 1) {
                    return make_error<void>(MathError::domain_error);
                }
                const auto place = std::ranges::find(powers, std::size_t{1});
                if (place == powers.end()) {
                    out.constant.back() = c;
                } else {
                    *std::next(out.matrix.back().begin(), std::ranges::distance(powers.begin(), place)) = c;
                }
            }
            return {};
        });
    }).and_then([&]() -> Result<LinearMoments> { return std::move(out); });
}

auto cumulant_from_moments(const MomentIndex& powers) -> Result<Expr> {
    if (order_of(powers) == 0 || order_of(powers) > kMaxOrder) {
        return make_error<Expr>(MathError::domain_error);
    }
    return Relation(symbol_for("m"), unknown()).cumulant(powers).and_then(as_expression);
}
auto moment_from_cumulants(const MomentIndex& powers) -> Result<Expr> {
    if (order_of(powers) == 0 || order_of(powers) > kMaxOrder) {
        return make_error<Expr>(MathError::domain_error);
    }
    return Relation(unknown(), symbol_for("k")).moment(powers).and_then(as_expression);
}

}  // namespace nimblecas
