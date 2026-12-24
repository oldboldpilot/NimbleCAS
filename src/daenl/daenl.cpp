// The implementation of nimblecas.daenl.
// @author Olumuyiwa Oluwasanmi

module nimblecas.daenl;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.nlsolve;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.powerseries;
import nimblecas.ode;
import nimblecas.dae;

namespace nimblecas::daenl {
namespace {

template <typename...>
inline constexpr bool always_false = false;

// True iff `e` contains the symbol named `name` anywhere in its tree.
[[nodiscard]] auto contains(const Expr& e, const std::string& name) -> bool {
    return !free_of(e, Expr::symbol(name));
}

// The symbol standing for the L-th time-derivative of state variable j: level 0 is the
// state itself (vars[j]), level 1 is the supplied derivative symbol (ders[j]), and each
// higher level appends a prime to the level-1 name (a fresh symbol introduced by the
// structural sweep).
[[nodiscard]] auto level_symbol(const DaeSystem& sys, std::size_t j, std::size_t level)
    -> std::string {
    if (level == 0) {
        return sys.vars[j];
    }
    if (level == 1) {
        return sys.ders[j];
    }
    return sys.ders[j] + std::string(level - 1, '\'');
}

// Total time derivative of `e` by the multivariable chain rule, treating every
// level-L symbol's own time-derivative as the level-(L+1) symbol (levels 0..up_to_level
// are assumed to be the ones currently present in `e`). Explicit dependence on
// sys.time is included via a direct partial derivative.
[[nodiscard]] auto total_time_derivative(const DaeSystem& sys, const Expr& e,
                                         std::size_t up_to_level) -> Result<Expr> {
    return differentiate(e, sys.time).and_then([&](auto dt) -> Result<Expr> {
        std::vector<Expr> terms;
        terms.reserve(1 + sys.vars.size() * (up_to_level + 1));
        terms.push_back(std::move(dt));
        return try_for_each(std::views::iota(0UZ, sys.vars.size()), [&](std::size_t j) -> Result<void> {
            return try_for_each(std::views::iota(0UZ, up_to_level + 1), [&](std::size_t level) -> Result<void> {
                return differentiate(e, level_symbol(sys, j, level)).transform([&](auto d) {
                    terms.push_back(
                        Expr::product({std::move(d), Expr::symbol(level_symbol(sys, j, level + 1))}));
                });
            });
        }).and_then([&]() -> Result<Expr> { return simplify(Expr::sum(std::move(terms))); });
    });
}

// Kuhn's augmenting-path bipartite matching: adj[i] lists the right-side indices
// incident to left index i. Returns the size of a maximum matching.
[[nodiscard]] auto max_matching(const std::vector<std::vector<std::size_t>>& adj,
                                std::size_t num_right) -> std::size_t {
    std::vector<std::int64_t> match_right(num_right, -1);
    std::vector<bool> visited;
    std::function<bool(std::size_t)> try_augment = [&](std::size_t u) -> bool {
        for (std::size_t v : adj[u]) {
            if (visited[v]) {
                continue;
            }
            visited[v] = true;
            if (match_right[v] == -1 ||
                try_augment(static_cast<std::size_t>(match_right[v]))) {
                match_right[v] = static_cast<std::int64_t>(u);
                return true;
            }
        }
        return false;
    };
    std::size_t matched = 0;
    for (std::size_t i = 0; i < adj.size(); ++i) {
        visited.assign(num_right, false);
        if (try_augment(i)) {
            ++matched;
        }
    }
    return matched;
}

// Extract an EXACT rational value from a constant Expr (integer or rational leaf); a
// double leaf, or a non-constant Expr, is honestly not_implemented (Tier 1 is exact).
[[nodiscard]] auto expr_to_exact_rational(const Expr& e) -> Result<Rational> {
    auto cn = as<ConstantNode>(e.node().value);
    if (!cn) {
        return make_error<Rational>(MathError::not_implemented);
    }
    if (const auto iv = get_ref<std::int64_t>((*cn)->value)) {
        return Rational::from_int(*iv);
    }
    if (const auto pv = get_ref<std::pair<std::int64_t, std::int64_t>>((*cn)->value)) {
        return Rational::make(pv->get().first, pv->get().second);
    }
    return make_error<Rational>(MathError::not_implemented);  // double leaf: not exact
}

// Evaluate `e` to a PowerSeries by substituting the bound symbols; see the module
// header for the supported subset (+, *, integer powers, exp, ln).
[[nodiscard]] auto eval_expr_series(const Expr& e,
                                    const std::unordered_map<std::string, PowerSeries>& b,
                                    std::size_t order) -> Result<PowerSeries> {
    return std::visit(
        [&]<typename T>(const T& n) -> Result<PowerSeries> {
            if constexpr (std::is_same_v<T, ConstantNode>) {
                if (const auto iv = get_ref<std::int64_t>(n.value)) {
                    return PowerSeries::constant(Rational::from_int(*iv), order);
                }
                if (const auto pv = get_ref<std::pair<std::int64_t, std::int64_t>>(n.value)) {
                    return Rational::make(pv->get().first, pv->get().second).and_then([&](const auto& r) -> Result<PowerSeries> { return PowerSeries::constant(r, order); });
                }
                return make_error<PowerSeries>(MathError::not_implemented);
            } else if constexpr (std::is_same_v<T, SymbolNode>) {
                const auto it = b.find(n.name);
                if (it == b.end()) {
                    return make_error<PowerSeries>(MathError::domain_error);
                }
                return it->second;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return PowerSeries::zero(order).and_then([&](auto acc) -> Result<PowerSeries> {
                    PowerSeries s = std::move(acc);
                    return try_for_each(n.terms, [&](const Expr& t) -> Result<void> {
                        return eval_expr_series(t, b, order).and_then([&](const auto& v) { return s.add(v); }).transform(assign_to(s));
                    }).and_then([&]() -> Result<PowerSeries> { return std::move(s); });
                });
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return PowerSeries::one(order).and_then([&](auto acc) -> Result<PowerSeries> {
                    PowerSeries s = std::move(acc);
                    return try_for_each(n.factors, [&](const Expr& t) -> Result<void> {
                        return eval_expr_series(t, b, order).and_then([&](const auto& v) { return s.multiply(v); }).transform(assign_to(s));
                    }).and_then([&]() -> Result<PowerSeries> { return std::move(s); });
                });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return eval_expr_series(n.base, b, order).and_then([&](auto base_v) -> Result<PowerSeries> {
                    auto exp_c = as<ConstantNode>(n.exponent.node().value);
                    if (!exp_c) {
                        return make_error<PowerSeries>(MathError::not_implemented);
                    }
                    const auto iv = get_ref<std::int64_t>((*exp_c)->value);
                    if (!iv) {
                        return make_error<PowerSeries>(MathError::not_implemented);
                    }
                    const std::int64_t p = iv->get();
                    PowerSeries base_series = std::move(base_v);
                    return (p < 0 ? base_series.inverse().transform(assign_to(base_series)) : Result<void>{}).and_then([&]() -> Result<PowerSeries> {
                        // By squaring, so a huge exponent costs 64 steps at most; p is negated in
                        // unsigned arithmetic because -INT64_MIN does not fit.
                        auto reps = p < 0 ? ~static_cast<std::uint64_t>(p) + 1
                                          : static_cast<std::uint64_t>(p);
                        auto acc = PowerSeries::one(order);
                        while (acc && reps != 0) {
                            if (reps % 2 != 0) {
                                acc = acc->multiply(base_series);
                            }
                            reps /= 2;
                            if (acc && reps != 0) {
                                auto square = base_series.multiply(base_series);
                                if (!square) {
                                    return square;
                                }
                                base_series = std::move(*square);
                            }
                        }
                        return std::move(acc);
                    });
                });
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                if (n.args.size() != 1) {
                    return make_error<PowerSeries>(MathError::not_implemented);
                }
                return eval_expr_series(n.args.front(), b, order).and_then([&](const auto& arg) -> Result<PowerSeries> {
                    if (n.name == "exp") {
                        return arg.exp();
                    }
                    if (n.name == "ln") {
                        return arg.log();
                    }
                    return make_error<PowerSeries>(MathError::not_implemented);
                });
            } else {
                static_assert(always_false<T>, "eval_expr_series: unhandled ExprNode kind");
            }
        },
        e.node().value);
}

[[nodiscard]] auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

}  // namespace

auto analyze_structure(const DaeSystem& sys, std::size_t max_index) -> Result<StructuralInfo> {
    const std::size_t n = sys.vars.size();
    if (n == 0 || sys.residuals.size() != n || sys.ders.size() != n || max_index == 0) {
        return make_error<StructuralInfo>(MathError::domain_error);
    }
    constexpr std::size_t max_sweeps = 8;
    constexpr std::size_t max_equations = 64;
    if (max_index > max_sweeps || n > max_equations) {
        return make_error<StructuralInfo>(MathError::not_implemented);
    }
    std::vector<Expr> eqs = sys.residuals;
    std::vector<Expr> last_batch = sys.residuals;
    std::vector<std::string> cols;
    cols.reserve(n);
    for (std::size_t j = 0; j < n; ++j) {
        cols.push_back(sys.ders[j]);
    }
    std::size_t sweep = 0;
    std::size_t up_to_level = 1;
    std::optional<Result<StructuralInfo>> decided;
    return try_repeat([&] { return !decided; }, [&]() -> Result<void> {
        std::vector<std::vector<std::size_t>> adj(eqs.size());
        for (std::size_t i = 0; i < eqs.size(); ++i) {
            for (std::size_t k = 0; k < cols.size(); ++k) {
                if (contains(eqs[i], cols[k])) {
                    adj[i].push_back(k);
                }
            }
        }
        if (max_matching(adj, cols.size()) == cols.size()) {
            decided = StructuralInfo{sweep + 1, std::vector<std::size_t>(n, sweep), std::move(eqs)};
            return {};
        }
        if (sweep >= max_index) {
            return make_error<void>(MathError::not_implemented);
        }
        std::vector<Expr> new_batch;
        new_batch.reserve(n);
        return try_for_each(last_batch, [&](const Expr& e) -> Result<void> {
            return total_time_derivative(sys, e, up_to_level).transform([&](auto d) { new_batch.push_back(std::move(d)); });
        }).transform([&] {
            eqs.insert(eqs.end(), new_batch.begin(), new_batch.end());
            for (std::size_t j = 0; j < n; ++j) {
                cols.push_back(level_symbol(sys, j, up_to_level + 1));
            }
            last_batch = std::move(new_batch);
            ++up_to_level;
            ++sweep;
        });
    }).and_then([&]() -> Result<StructuralInfo> { return *std::move(decided); });
}

auto consistent_initial_values(const DaeSystem& sys, std::span<const double> x_guess,
                               std::span<const double> xdot_guess, double t0,
                               const NlDaeOptions& opts)
    -> Result<std::pair<std::vector<double>, std::vector<double>>> {
    using Pair = std::pair<std::vector<double>, std::vector<double>>;
    const std::size_t n = sys.vars.size();
    if (n == 0 || sys.ders.size() != n || sys.residuals.size() != n || x_guess.size() != n ||
        xdot_guess.size() != n || !std::isfinite(t0) || !all_finite(x_guess) ||
        !all_finite(xdot_guess)) {
        return make_error<Pair>(MathError::domain_error);
    }

    return analyze_structure(sys, opts.max_index).and_then([&](const auto& si) -> Result<Pair> {
        const std::size_t idx = si.structural_index;
        const std::size_t m = n * idx;
        const std::vector<Expr>& eqs = si.augmented_residuals;

        std::vector<std::string> unk;
        unk.reserve(m);
        for (std::size_t level = 1; level <= idx; ++level) {
            for (std::size_t j = 0; j < n; ++j) {
                unk.push_back(level_symbol(sys, j, level));
            }
        }

        std::vector<Expr> jac;
        jac.reserve(m * m);
        return try_for_each(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<void> {
            return try_for_each(std::views::iota(0UZ, m), [&](std::size_t c) -> Result<void> {
                return differentiate(eqs[i], unk[c]).transform([&](auto d) { jac.push_back(std::move(d)); });
            });
        }).and_then([&]() -> Result<Pair> {

            std::vector<double> x_fixed(x_guess.begin(), x_guess.end());
            auto make_bindings = [&](std::span<const double> z) {
                std::unordered_map<std::string, double> b;
                b.reserve(n + m + 1);
                b[sys.time] = t0;
                for (std::size_t j = 0; j < n; ++j) {
                    b[sys.vars[j]] = x_fixed[j];
                }
                for (std::size_t c = 0; c < m; ++c) {
                    b[unk[c]] = z[c];
                }
                return b;
            };
            const nlsolve::ResidualFn F = [&](std::span<const double> z) -> std::vector<double> {
                const auto b = make_bindings(z);
                std::vector<double> out;
                out.reserve(m);
                for (const Expr& e : eqs) {
                    auto v = eval_double(e, b);
                    out.push_back(v ? *v : std::numeric_limits<double>::quiet_NaN());
                }
                return out;
            };
            const nlsolve::JacobianFn J = [&](std::span<const double> z) -> std::vector<double> {
                const auto b = make_bindings(z);
                std::vector<double> out(m * m);
                for (std::size_t i = 0; i < m; ++i) {
                    for (std::size_t c = 0; c < m; ++c) {
                        auto v = eval_double(jac[i * m + c], b);
                        out[i * m + c] = v ? *v : std::numeric_limits<double>::quiet_NaN();
                    }
                }
                return out;
            };

            std::vector<double> z0(m, 0.0);
            for (std::size_t j = 0; j < n; ++j) {
                z0[j] = xdot_guess[j];
            }
            return nlsolve::newton(F, J, std::span<const double>{z0}, opts.newton).and_then([&](const auto& res) -> Result<Pair> {
                if (!res.converged) {
                    return make_error<Pair>(MathError::not_converged);
                }
                std::vector<double> xdot(res.x.begin(), res.x.begin() + static_cast<std::ptrdiff_t>(n));
                return Pair{std::move(x_fixed), std::move(xdot)};
            });
        });
    });
}

auto solve_nonlinear_dae(const DaeSystem& sys, std::span<const double> x0_guess,
                         std::span<const double> xdot0_guess, double t0, double t1,
                         std::uint64_t steps, const NlDaeOptions& opts) -> Result<NlDaeSolution> {
    const std::size_t n = sys.vars.size();
    if (n == 0 || sys.ders.size() != n || sys.residuals.size() != n || x0_guess.size() != n ||
        xdot0_guess.size() != n || steps == 0 || !std::isfinite(t0) || !std::isfinite(t1) ||
        !(t1 > t0) || (opts.bdf_order != 1 && opts.bdf_order != 2)) {
        return make_error<NlDaeSolution>(MathError::domain_error);
    }

    constexpr std::uint64_t max_values = std::uint64_t{1} << 22;
    if (steps > max_values / n) {
        return make_error<NlDaeSolution>(MathError::not_implemented);
    }

    return consistent_initial_values(sys, x0_guess, xdot0_guess, t0, opts).and_then([&](const auto& civ) -> Result<NlDaeSolution> {
        return analyze_structure(sys, opts.max_index).and_then([&](const auto& si) -> Result<NlDaeSolution> {
            if (si.structural_index != 1) {
                // Honest boundary: reliable time-stepping of a higher-index trajectory needs
                // projection/dummy-derivative machinery this module does not implement.
                return make_error<NlDaeSolution>(MathError::not_implemented);
            }

            std::vector<Expr> dFdx, dFdxdot;
            dFdx.reserve(n * n);
            dFdxdot.reserve(n * n);
            return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
                return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
                    return differentiate(sys.residuals[i], sys.vars[j]).and_then([&](auto a) -> Result<void> {
                        dFdx.push_back(std::move(a));
                        return differentiate(sys.residuals[i], sys.ders[j]).transform([&](auto c) { dFdxdot.push_back(std::move(c)); });
                    });
                });
            }).and_then([&]() -> Result<NlDaeSolution> {

                const double dt = (t1 - t0) / static_cast<double>(steps);
                std::vector<double> x_prev2;
                std::vector<double> x_prev = civ.first;

                NlDaeSolution out;
                out.structural_index = si.structural_index;
                out.initial_guess_consistent = true;
                out.times.reserve(steps + 1);
                out.states.reserve(steps + 1);
                out.times.push_back(t0);
                out.states.push_back(x_prev);

                return try_for_each(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, steps)), [&](std::uint64_t k) -> Result<void> {
                    const double t_next = t0 + dt * static_cast<double>(k + 1);
                    const bool use_bdf2 = opts.bdf_order == 2 && k >= 1;
                    const double alpha_over_dt = (use_bdf2 ? 1.5 : 1.0) / dt;

                    auto make_bindings = [&](std::span<const double> z) {
                        std::unordered_map<std::string, double> b;
                        b.reserve(2 * n + 1);
                        b[sys.time] = t_next;
                        for (std::size_t j = 0; j < n; ++j) {
                            b[sys.vars[j]] = z[j];
                            b[sys.ders[j]] = use_bdf2
                                                 ? (1.5 * z[j] - 2.0 * x_prev[j] + 0.5 * x_prev2[j]) / dt
                                                 : (z[j] - x_prev[j]) / dt;
                        }
                        return b;
                    };
                    const nlsolve::ResidualFn F = [&](std::span<const double> z) -> std::vector<double> {
                        const auto b = make_bindings(z);
                        std::vector<double> res_out;
                        res_out.reserve(n);
                        for (const Expr& e : sys.residuals) {
                            auto v = eval_double(e, b);
                            res_out.push_back(v ? *v : std::numeric_limits<double>::quiet_NaN());
                        }
                        return res_out;
                    };
                    const nlsolve::JacobianFn J = [&](std::span<const double> z) -> std::vector<double> {
                        const auto b = make_bindings(z);
                        std::vector<double> jac_out(n * n);
                        for (std::size_t i = 0; i < n; ++i) {
                            for (std::size_t j = 0; j < n; ++j) {
                                auto a = eval_double(dFdx[i * n + j], b);
                                auto c = eval_double(dFdxdot[i * n + j], b);
                                jac_out[i * n + j] = (a && c) ? (*a + alpha_over_dt * (*c))
                                                               : std::numeric_limits<double>::quiet_NaN();
                            }
                        }
                        return jac_out;
                    };

                    return nlsolve::newton(F, J, std::span<const double>{x_prev}, opts.newton).and_then([&](const auto& res) -> Result<void> {
                        if (!res.converged || res.residual_norm > opts.constraint_tol) {
                            return make_error<void>(MathError::not_converged);
                        }
                        x_prev2 = std::move(x_prev);
                        x_prev = res.x;
                        out.times.push_back(t_next);
                        out.states.push_back(x_prev);
                        return {};
                    });
                }).and_then([&]() -> Result<NlDaeSolution> { return std::move(out); });
            });
        });
    });
}

auto solve_semiexplicit_nonlinear_series(const std::vector<Expr>& f, const std::vector<Expr>& g,
                                         const std::vector<std::string>& xvars,
                                         const std::vector<std::string>& yvars,
                                         std::string_view time, const std::vector<Rational>& x0,
                                         const std::vector<Rational>& y0, std::size_t order)
    -> Result<DaeSolution> {
    const std::size_t nx = xvars.size();
    const std::size_t ny = yvars.size();
    if (order == 0 || nx == 0 || ny == 0 || f.size() != nx || g.size() != ny ||
        x0.size() != nx || y0.size() != ny) {
        return make_error<DaeSolution>(MathError::domain_error);
    }

    // dg/dy must be a CONSTANT rational matrix (Tier-1 restriction, see module header).
    std::vector<std::vector<Rational>> a_rows(ny, std::vector<Rational>(ny));
    return try_for_each(std::views::iota(0UZ, ny), [&](std::size_t i) -> Result<void> {
        return try_for_each(std::views::iota(0UZ, ny), [&](std::size_t k) -> Result<void> {
            return differentiate(g[i], yvars[k]).and_then([&](const auto& d) { return expr_to_exact_rational(d); }).transform(assign_to(a_rows[i][k]));
        });
    }).and_then([&] { return Matrix::from_rows(a_rows); }).and_then([&](const auto& a_mat) { return a_mat.inverse(); }).and_then([&](const auto& ainv) -> Result<DaeSolution> {

        // Expr has no default constructor, so these are filled in row-major order by
        // push_back (dgdx[i*nx + k], dgdt[i]) rather than sized-then-assigned.
        std::vector<Expr> dgdx;
        dgdx.reserve(ny * nx);
        std::vector<Expr> dgdt;
        dgdt.reserve(ny);
        return try_for_each(std::views::iota(0UZ, ny), [&](std::size_t i) -> Result<void> {
            return differentiate(g[i], time).and_then([&](auto dt) -> Result<void> {
                dgdt.push_back(std::move(dt));
                return try_for_each(std::views::iota(0UZ, nx), [&](std::size_t k) -> Result<void> {
                    return differentiate(g[i], xvars[k]).transform([&](auto dx) { dgdx.push_back(std::move(dx)); });
                });
            });
        }).and_then([&]() -> Result<DaeSolution> {

            // y'_i = sum_k -Ainv(i,k) * ( sum_m dgdx(k,m) f[m] + dgdt(k) ).
            std::vector<Expr> y_prime;
            y_prime.reserve(ny);
            return try_for_each(std::views::iota(0UZ, ny), [&](std::size_t i) -> Result<void> {
                std::vector<Expr> terms;
                terms.reserve(ny);
                return try_for_each(std::views::iota(0UZ, ny), [&](std::size_t k) -> Result<void> {
                    return ainv.at(i, k).negate().and_then([&](const auto& neg) { return Expr::rational(neg.numerator(), neg.denominator()); }).transform([&](const auto& coeff) {
                        std::vector<Expr> inner;
                        inner.reserve(nx + 1);
                        for (std::size_t m = 0; m < nx; ++m) {
                            inner.push_back(Expr::product({dgdx[k * nx + m], f[m]}));
                        }
                        inner.push_back(dgdt[k]);
                        terms.push_back(Expr::product({coeff, Expr::sum(std::move(inner))}));
                    });
                }).and_then([&] { return simplify(Expr::sum(std::move(terms))); }).transform([&](auto yp) { y_prime.push_back(std::move(yp)); });
            }).and_then([&]() -> Result<DaeSolution> {

                const std::string time_name(time);
                const SystemOperator field = [&, order, time_name](const std::vector<PowerSeries>& u)
                    -> Result<std::vector<PowerSeries>> {
                    if (u.size() != nx + ny) {
                        return make_error<std::vector<PowerSeries>>(MathError::domain_error);
                    }
                    return PowerSeries::variable(order).and_then([&](auto tvar) -> Result<std::vector<PowerSeries>> {
                        std::unordered_map<std::string, PowerSeries> b;
                        b.reserve(nx + ny + 1);
                        // PowerSeries has no default constructor, so operator[] is unavailable; bind each
                        // symbol with insert_or_assign instead.
                        b.insert_or_assign(time_name, std::move(tvar));
                        for (std::size_t m = 0; m < nx; ++m) {
                            b.insert_or_assign(xvars[m], u[m]);
                        }
                        for (std::size_t i = 0; i < ny; ++i) {
                            b.insert_or_assign(yvars[i], u[nx + i]);
                        }
                        std::vector<PowerSeries> rhs;
                        rhs.reserve(nx + ny);
                        return try_for_each(f, [&](const Expr& e) -> Result<void> {
                            return eval_expr_series(e, b, order).transform([&](auto v) { rhs.push_back(std::move(v)); });
                        }).and_then([&]() -> Result<std::vector<PowerSeries>> {
                            return try_for_each(y_prime, [&](const Expr& e) -> Result<void> {
                                return eval_expr_series(e, b, order).transform([&](auto v) { rhs.push_back(std::move(v)); });
                            }).and_then([&]() -> Result<std::vector<PowerSeries>> { return std::move(rhs); });
                        });
                    });
                };

                std::vector<Rational> u0;
                u0.reserve(nx + ny);
                u0.insert(u0.end(), x0.begin(), x0.end());
                u0.insert(u0.end(), y0.begin(), y0.end());

                return solve_first_order_system(field, u0, order).and_then([&](const auto& sol) -> Result<DaeSolution> {
                    DaeSolution out;
                    out.x.assign(sol.begin(), sol.begin() + static_cast<std::ptrdiff_t>(nx));
                    out.y.assign(sol.begin() + static_cast<std::ptrdiff_t>(nx), sol.end());

                    // Verify g == 0 to truncation order.
                    return PowerSeries::variable(order).and_then([&](auto tvar_check) -> Result<DaeSolution> {
                        std::unordered_map<std::string, PowerSeries> check_b;
                        check_b.reserve(nx + ny + 1);
                        check_b.insert_or_assign(time_name, std::move(tvar_check));
                        for (std::size_t m = 0; m < nx; ++m) {
                            check_b.insert_or_assign(xvars[m], out.x[m]);
                        }
                        for (std::size_t i = 0; i < ny; ++i) {
                            check_b.insert_or_assign(yvars[i], out.y[i]);
                        }
                        return try_for_each(g, [&](const Expr& e) -> Result<void> {
                            return eval_expr_series(e, check_b, order).and_then([&](const auto& v) -> Result<void> {
                                for (const Rational& c : v.coefficients()) {
                                    if (!c.is_zero()) {
                                        return make_error<void>(MathError::domain_error);
                                    }
                                }
                                return {};
                            });
                        }).and_then([&]() -> Result<DaeSolution> { return std::move(out); });
                    });
                });
            });
        });
    });
}

}  // namespace nimblecas::daenl
