// The implementation of nimblecas.stochastic_calculus.
// @author Olumuyiwa Oluwasanmi

module nimblecas.stochastic_calculus;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.diff;
import nimblecas.symint;
import nimblecas.evalnum;

namespace nimblecas {

namespace {

auto integer(std::int64_t n) -> Expr { return Expr::integer(n); }
auto ratio(std::int64_t p, std::int64_t q) -> Expr { return Expr::product({integer(p), Expr::power(integer(q), integer(-1))}); }
auto negated(const Expr& e) -> Expr { return Expr::product({integer(-1), e}); }
auto minus(const Expr& a, const Expr& b) -> Expr { return Expr::sum({a, negated(b)}); }
auto over(const Expr& a, const Expr& b) -> Expr { return Expr::product({a, Expr::power(b, integer(-1))}); }
auto exponential(const Expr& e) -> Expr { return Expr::apply("exp", {e}); }
auto constant(const Rational& q) -> Result<Expr> { return Expr::rational(q.numerator(), q.denominator()); }

auto is_zero(const Expr& e) -> bool {
    const auto s = simplify(e);
    const auto x = s ? expand(*s) : s;
    return x && *x == integer(0);
}

// The sum of the terms, simplified; the first error among them.
auto total(const std::vector<Result<Expr>>& terms) -> Result<Expr> {
    std::vector<Expr> parts;
    return try_for_each(terms, [&](const auto& term) -> Result<void> {
        return term.transform([&](const auto& term) { parts.push_back(term); });
    }).and_then([&]() -> Result<Expr> { return parts.empty() ? Result<Expr>{integer(0)} : simplify(Expr::sum(std::move(parts))); });
}
auto times(const Expr& factor, const Result<Expr>& e) -> Result<Expr> {
    return e.transform([&](const Expr& x) { return Expr::product({factor, x}); });
}

auto gradient_of(const Sde& sde, const Expr& f) -> Result<ExprRow> {
    ExprRow out;
    return try_for_each(sde.variables, [&](const auto& name) -> Result<void> {
        return differentiate(f, name).transform([&](auto d) { out.push_back(std::move(d)); });
    }).and_then([&]() -> Result<ExprRow> { return std::move(out); });
}

// sum_i u_i b_ij for each j.
auto through_noise(const Sde& sde, const ExprRow& u) -> ExprRow {
    ExprRow out(sde.noise.front().size(), integer(0));
    for (const auto& [factor, row] : std::views::zip(u, sde.noise)) {
        for (auto&& [sum, b] : std::views::zip(out, row)) {
            sum = Expr::sum({sum, Expr::product({factor, b})});
        }
    }
    return out;
}
// sum_jk u_j rho_jk v_k.
auto correlated(const Sde& sde, const ExprRow& u, const ExprRow& v) -> Expr {
    std::vector<Expr> terms;
    if (sde.correlation.empty()) {
        for (const auto& [x, y] : std::views::zip(u, v)) {
            terms.push_back(Expr::product({x, y}));
        }
    } else {
        for (const auto& [x, row] : std::views::zip(u, sde.correlation)) {
            for (const auto& [rho, y] : std::views::zip(row, v)) {
                terms.push_back(Expr::product({x, rho, y}));
            }
        }
    }
    return Expr::sum(std::move(terms));
}

// f(x + c) - f(x). All variables move at once, so they pass through names that occur nowhere.
auto jump_of(const Sde& sde, const Expr& f, const ExprRow& size) -> Result<Expr> {
    Expr moved = f;
    for (const auto& name : sde.variables) {
        moved = substitute(moved, Expr::symbol(name), Expr::symbol(name + "\x01"));
    }
    for (const auto& [name, c] : std::views::zip(sde.variables, size)) {
        moved = substitute(moved, Expr::symbol(name + "\x01"), Expr::sum({Expr::symbol(name), c}));
    }
    return simplify(minus(moved, f));
}

// The drift of the equation written for `alpha`.
auto drift_for(const Sde& sde, const Rational& alpha) -> Result<ExprRow> {
    return sde.alpha.subtract(alpha).and_then(constant).and_then([&](const auto& change) -> Result<ExprRow> {
        ExprRow out;
        return try_for_each(std::views::zip(sde.drift, sde.noise), [&](const auto& entry) -> Result<void> {
            const auto& [a, row] = entry;
            // sum_jkl b_kj rho_jl d_k b_il: the covariation of b_il with W_l.
            std::vector<Result<Expr>> terms{a};
            ExprRow unit(row.size(), integer(0));
            return try_for_each(std::views::zip(row, unit), [&](auto&& entry) -> Result<void> {
                auto&& [b, one] = entry;
                return gradient_of(sde, b).transform([&](const auto& slope) {
                    one = integer(1);
                    terms.push_back(Expr::product({change, correlated(sde, through_noise(sde, slope), unit)}));
                    one = integer(0);
                });
            }).and_then([&] { return total(terms); }).transform([&](auto sum) { out.push_back(std::move(sum)); });
        }).and_then([&]() -> Result<ExprRow> { return std::move(out); });
    });
}

// 1/2 sum_ij (b rho b^T)_ij f_ij.
auto second_order(const Sde& sde, const Expr& f) -> Result<Expr> {
    return gradient_of(sde, f).and_then([&](auto slope) -> Result<Expr> {
        std::vector<Result<Expr>> terms;
        return try_for_each(std::views::zip(slope, sde.noise), [&](const auto& entry) -> Result<void> {
            const auto& [fi, row] = entry;
            return gradient_of(sde, fi).transform([&](const auto& second) { terms.push_back(Expr::product({ratio(1, 2), correlated(sde, row, through_noise(sde, second))})); });
        }).and_then([&]() -> Result<Expr> { return total(terms); });
    });
}

// The equation as one of Ito.
auto as_ito(const Sde& sde) -> Result<Sde> { return convert_integral(sde, Rational{}); }

auto scalar_diffusion(const Sde& sde) -> Result<Sde> {
    return as_ito(sde).and_then([&](auto ito) -> Result<Sde> {
        const auto time = Expr::symbol(sde.time);
        if (sde.variables.size() != 1 || sde.noise.front().size() != 1 || !sde.jumps.empty() ||
            !free_of(ito.drift.front(), time) || !free_of(ito.noise.front().front(), time) ||
            is_zero(ito.noise.front().front())) {
            return make_error<Sde>(MathError::domain_error);
        }
        return ito;
    });
}

}  // namespace

auto check_sde(const Sde& sde) -> Result<void> {
    const auto n = sde.variables.size();
    const std::set<std::string> names(sde.variables.begin(), sde.variables.end());
    bool good = n > 0 && names.size() == n && !names.contains("") && !names.contains(sde.time) && !sde.time.empty() &&
                sde.drift.size() == n && sde.noise.size() == n && sde.alpha.numerator() >= 0 &&
                sde.alpha.numerator() <= sde.alpha.denominator();
    good = good && std::ranges::all_of(sde.jumps, [n](const JumpTerm& j) { return j.size.size() == n; });
    if (!good) {
        return make_error<void>(MathError::domain_error);
    }
    const auto m = sde.noise.front().size();
    good = std::ranges::all_of(sde.noise, [m](const ExprRow& row) { return row.size() == m; });
    if (!sde.correlation.empty()) {
        good = good && sde.correlation.size() == m &&
               std::ranges::all_of(sde.correlation, [m](const ExprRow& row) { return row.size() == m; });
        for (std::size_t j = 0; good && j < m; ++j) {
            good = is_zero(minus(sde.correlation.at(j).at(j), integer(1)));
            for (std::size_t k = 0; good && k < j; ++k) {
                good = is_zero(minus(sde.correlation.at(j).at(k), sde.correlation.at(k).at(j)));
            }
        }
    }
    return good ? Result<void>{} : make_error<void>(MathError::domain_error);
}

auto convert_integral(const Sde& sde, const Rational& alpha) -> Result<Sde> {
    if (const auto good = check_sde(sde); !good || alpha.numerator() < 0 || alpha.numerator() > alpha.denominator()) {
        return make_error<Sde>(MathError::domain_error);
    }
    return drift_for(sde, alpha).transform([&](ExprRow drift) {
        Sde out = sde;
        out.drift = std::move(drift);
        out.alpha = alpha;
        return out;
    });
}

auto ito_formula(const Sde& sde, const Expr& f) -> Result<Differential> {
    return check_sde(sde).and_then([&]() -> Result<Differential> {
        // The second-order term has the factor 1 - 2 alpha: alpha of it is in the integral already.
        return zip_results(gradient_of(sde, f), second_order(sde, f), Rational::from_int(2).multiply(sde.alpha).and_then([](const Rational& two_alpha) {
            return Rational::from_int(1).subtract(two_alpha);
        }).and_then(constant)).and_then(unpacked([&](auto slope, const auto& curved, const auto& weight) -> Result<Differential> {
            std::vector<Result<Expr>> terms{differentiate(f, sde.time), Expr::product({weight, curved})};
            for (const auto& [a, fi] : std::views::zip(sde.drift, slope)) {
                terms.push_back(Expr::product({a, fi}));
            }
            return total(terms).and_then([&](const auto& drift) -> Result<Differential> {
                Differential out{.drift = drift, .noise = {}, .jumps = {}};
                return try_for_each(through_noise(sde, slope), [&](const Expr& b) -> Result<void> {
                    return simplify(b).transform([&](const auto& simple) { out.noise.push_back(simple); });
                }).and_then([&]() -> Result<Differential> {
                    return try_for_each(sde.jumps, [&](const JumpTerm& jump) -> Result<void> {
                        return jump_of(sde, f, jump.size).transform([&](const auto& difference) { out.jumps.push_back(difference); });
                    }).and_then([&]() -> Result<Differential> { return std::move(out); });
                });
            });
        }));
    });
}

auto covariation(const Sde& sde, const Expr& f, const Expr& g) -> Result<Expr> {
    return check_sde(sde).and_then([&]() -> Result<Expr> {
        const auto df = gradient_of(sde, f);
        const auto dg = gradient_of(sde, g);
        return df && dg ? simplify(correlated(sde, through_noise(sde, *df), through_noise(sde, *dg)))
                        : make_error<Expr>(df ? dg.error() : df.error());
    });
}

auto generator(const Sde& sde, const Expr& f) -> Result<Expr> {
    return as_ito(sde).and_then([&](auto ito) -> Result<Expr> {
        return gradient_of(ito, f).and_then([&](auto slope) -> Result<Expr> {
            std::vector<Result<Expr>> terms{second_order(ito, f)};
            for (const auto& [a, fi] : std::views::zip(ito.drift, slope)) {
                terms.push_back(Expr::product({a, fi}));
            }
            for (const JumpTerm& jump : ito.jumps) {
                terms.push_back(times(jump.intensity, jump_of(ito, f, jump.size)));
            }
            return total(terms);
        });
    });
}

auto fokker_planck(const Sde& sde, const Expr& density) -> Result<Expr> {
    return as_ito(sde).and_then([&](auto ito) -> Result<Expr> {
        if (!sde.jumps.empty()) {
            return make_error<Expr>(MathError::not_implemented);
        }
        std::vector<Result<Expr>> terms;
        for (const auto& [name, a, row] : std::views::zip(ito.variables, ito.drift, ito.noise)) {
            // -d_i (a_i p - 1/2 sum_j d_j ((b rho b^T)_ij p)).
            std::vector<Result<Expr>> flux{Expr::product({a, density})};
            for (const auto& [other, other_row] : std::views::zip(ito.variables, ito.noise)) {
                flux.push_back(times(ratio(-1, 2), differentiate(Expr::product({correlated(ito, row, other_row), density}),
                                                                 other)));
            }
            terms.push_back(times(integer(-1), total(flux).and_then([&](const Expr& j) { return differentiate(j, name); })));
        }
        return total(terms);
    });
}

auto feynman_kac_residual(const Sde& sde, const Expr& u, const Expr& rate, const Expr& income) -> Result<Expr> {
    const auto lu = generator(sde, u);
    return lu ? total({differentiate(u, sde.time), lu, Expr::product({integer(-1), rate, u}), income}) : lu;
}

auto girsanov(const Sde& sde, const ExprRow& theta) -> Result<GirsanovResult> {
    if (const auto good = check_sde(sde); !good || theta.size() != sde.noise.front().size()) {
        return make_error<GirsanovResult>(MathError::domain_error);
    }
    GirsanovResult out{.sde = sde,
                       .log_density = {.drift = integer(0), .noise = {}, .jumps = ExprRow(sde.jumps.size(), integer(0))},
                       .novikov = integer(0)};
    // A change of the drift by -b rho theta, which is the same for every alpha.
    return try_for_each(std::views::zip(out.sde.drift, sde.noise), [&](auto&& entry) -> Result<void> {
        auto&& [a, row] = entry;
        return simplify(minus(a, correlated(sde, row, theta))).transform(assign_to(a));
    }).and_then([&]() -> Result<GirsanovResult> {
        const auto half = simplify(Expr::product({ratio(1, 2), correlated(sde, theta, theta)}));
        return half.and_then([](const Expr& e) { return simplify(negated(e)); }).and_then([&](const auto& drift) -> Result<GirsanovResult> {
            out.novikov = *half;
            out.log_density.drift = drift;
            return try_for_each(theta, [&](const Expr& component) -> Result<void> {
                return simplify(negated(component)).transform([&](const auto& opposite) { out.log_density.noise.push_back(opposite); });
            }).and_then([&]() -> Result<GirsanovResult> { return std::move(out); });
        });
    });
}

auto martingale_test(const Sde& sde, const Expr& f) -> Result<Martingale> {
    return feynman_kac_residual(sde, f, integer(0), integer(0)).and_then([&](const auto& drift) -> Result<Martingale> {
        if (is_zero(drift)) {
            return Martingale::local;
        }
        // A value clearly away from 0, relative to the parts it is a sum of, at one of a few points.
        std::set<std::string> names{sde.time};
        names.insert(sde.variables.begin(), sde.variables.end());
        for (const double shift : {0.37, 0.71, 1.13, 1.9}) {
            std::unordered_map<std::string, double> point;
            double x = shift;
            for (const auto& name : names) {
                point.emplace(name, x);
                x = x * 0.83 + 0.21;
            }
            const auto value = eval_double(drift, point);
            double scale = 1.0;
            if (const auto parts = get_ref<AddNode>(drift.node().value)) {
                for (const Expr& part : parts->get().terms) {
                    scale = std::max(scale, std::abs(eval_double(part, point).value_or(0.0)));
                }
            }
            if (value && std::isfinite(*value) && std::abs(*value) > 1e-6 * scale) {
                return Martingale::no;
            }
        }
        return Martingale::undecided;
    });
}

// --- One dimension -----------------------------------------------------------

auto lamperti_transform(const Sde& sde) -> Result<LampertiResult> {
    return scalar_diffusion(sde).and_then([&](const auto& ito) -> Result<LampertiResult> {
        const auto& b = ito.noise.front().front();
        const auto slope = simplify(Expr::power(b, integer(-1)));
        const auto transform = slope.and_then([&](const Expr& e) { return integrate(e, sde.variables.front()); });
        const auto drift = total({over(ito.drift.front(), b), times(ratio(-1, 2), differentiate(b, sde.variables.front()))});
        return transform && drift ? Result<LampertiResult>{LampertiResult{.transform = *transform, .drift = *drift}}
                                  : make_error<LampertiResult>(transform ? drift.error() : transform.error());
    });
}

auto stationary_density(const Sde& sde) -> Result<Expr> {
    return scalar_diffusion(sde).and_then([&](const auto& ito) -> Result<Expr> {
        const auto square = Expr::power(ito.noise.front().front(), integer(2));
        return simplify(over(Expr::product({integer(2), ito.drift.front()}), square))
            .and_then(expand)
            .and_then([&](const Expr& e) { return integrate(e, sde.variables.front()); })
            .and_then([&](const Expr& e) { return simplify(over(exponential(e), square)); });
    });
}

auto linear_sde_moments(const Expr& a, const Expr& c, const Expr& b, const Expr& d, const Expr& x0,
                        std::string_view time) -> Result<Moments> {
    const Expr t = Expr::symbol(std::string{time});
    for (const Expr& e : {a, c, b, d, x0}) {
        if (!free_of(e, t)) {
            return make_error<Moments>(MathError::domain_error);
        }
    }
    // integral of exp(k s) ds over [0, t].
    const auto growth = [&t](const Expr& k) {
        return is_zero(k) ? t : over(minus(exponential(Expr::product({k, t})), integer(1)), k);
    };
    // With m' = a m + c, the variance satisfies v' = (2a + b^2) v + (b m + d)^2, v(0) = 0. Where a is
    // not 0, m = p + q exp(a t); where it is, m = x0 + c t.
    const Expr k = Expr::sum({Expr::product({integer(2), a}), Expr::power(b, integer(2))});
    const auto convolved = [&](const Expr& rate) {  // integral of exp(k (t - s)) exp(rate s) ds
        return Expr::product({exponential(Expr::product({k, t})), growth(minus(rate, k))});
    };
    Expr mean = integer(0);
    Expr variance = integer(0);
    if (!is_zero(a)) {
        const Expr p = negated(over(c, a));
        const Expr q = minus(x0, p);
        const Expr u = Expr::sum({Expr::product({b, p}), d});
        const Expr v = Expr::product({b, q});
        mean = Expr::sum({p, Expr::product({q, exponential(Expr::product({a, t}))})});
        variance = Expr::sum({Expr::product({u, u, convolved(integer(0))}), Expr::product({integer(2), u, v, convolved(a)}),
                              Expr::product({v, v, convolved(Expr::product({integer(2), a}))})});
    } else {
        const Expr u = Expr::sum({Expr::product({b, x0}), d});
        const Expr v = Expr::product({b, c});
        mean = Expr::sum({x0, Expr::product({c, t})});
        if (is_zero(k)) {  // b = 0 as well: the variance grows as d^2 t
            variance = Expr::product({u, u, t});
        } else {
            // The integrals of exp(k (t - s)) times 1, s and s^2.
            const Expr e0 = growth(k);
            const Expr e1 = over(minus(e0, t), k);
            const Expr e2 = over(minus(Expr::product({integer(2), e1}), Expr::power(t, integer(2))), k);
            variance = Expr::sum({Expr::product({u, u, e0}), Expr::product({integer(2), u, v, e1}),
                                  Expr::product({v, v, e2})});
        }
    }
    const auto m = simplify(mean);
    const auto s = simplify(variance);
    return m && s ? Result<Moments>{Moments{.mean = *m, .variance = *s}}
                  : make_error<Moments>(m ? s.error() : m.error());
}

auto geometric_brownian_motion(const Expr& a, const Expr& b, const Expr& x0, std::string_view time,
                               std::string_view brownian) -> Result<Expr> {
    const Expr t = Expr::symbol(std::string{time});
    const Expr w = Expr::symbol(std::string{brownian});
    for (const Expr& e : {a, b, x0}) {
        if (!free_of(e, t) || !free_of(e, w)) {
            return make_error<Expr>(MathError::domain_error);
        }
    }
    const Expr rate = Expr::sum({a, Expr::product({ratio(-1, 2), Expr::power(b, integer(2))})});
    return simplify(Expr::product({x0, exponential(Expr::sum({Expr::product({rate, t}), Expr::product({b, w})}))}));
}

auto iterated_ito_integral(std::size_t n, std::string_view time, std::string_view brownian) -> Result<Expr> {
    if (n > 20) {
        return make_error<Expr>(MathError::domain_error);
    }
    // sum_j (-t)^j W^(n-2j) / (2^j j! (n-2j)!). The denominators divide n!, which fits for n = 20.
    const auto order = static_cast<std::int64_t>(n);
    const auto factorial = [](std::int64_t k) {
        return std::ranges::fold_left(std::views::iota(std::int64_t{1}, k + 1), std::int64_t{1}, std::multiplies{});
    };
    std::vector<Expr> terms;
    for (std::int64_t j = 0; 2 * j <= order; ++j) {
        const std::int64_t denominator = (std::int64_t{1} << j) * factorial(j) * factorial(order - 2 * j);
        terms.push_back(Expr::product({ratio(j % 2 == 0 ? 1 : -1, denominator),
                                       Expr::power(Expr::symbol(std::string{time}), integer(j)),
                                       Expr::power(Expr::symbol(std::string{brownian}), integer(order - 2 * j))}));
    }
    return simplify(Expr::sum(std::move(terms)));
}

}  // namespace nimblecas
