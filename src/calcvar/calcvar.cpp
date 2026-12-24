// The implementation of nimblecas.calcvar.
// @author Olumuyiwa Oluwasanmi

module nimblecas.calcvar;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;

namespace nimblecas {
namespace {

// a - b and -a as unsimplified symbolic expressions (folded by the caller's simplify).
[[nodiscard]] auto negate(const Expr& a) -> Expr {
    return Expr::product({Expr::integer(-1), a});
}
[[nodiscard]] auto subtract(const Expr& a, const Expr& b) -> Expr {
    return Expr::sum({a, negate(b)});
}

// The top-level additive terms of a (simplified) expression; a non-sum is a single term.
[[nodiscard]] auto add_terms(const Expr& e) -> std::vector<Expr> {
    if (auto a = as<AddNode>(e.node().value)) {
        return (*a)->terms;
    }
    return {e};
}

// simplify(pos - neg), distributing the subtraction over neg's additive terms. Cohen's
// automatic simplification does NOT expand -1 * (t_1 + ... + t_n), so a plain
// simplify(subtract(pos, neg)) would leave a sign trapped outside a sum and fail to cancel;
// pushing the negation onto each additive term of neg (which is already flat after simplify)
// lets like terms combine exactly.
[[nodiscard]] auto simplified_difference(const Expr& pos, const Expr& neg) -> Result<Expr> {
    std::vector<Expr> terms = add_terms(pos);
    for (const Expr& t : add_terms(neg)) {
        terms.push_back(negate(t));
    }
    return simplify(Expr::sum(std::move(terms)));
}

// True iff e is structurally the integer 0 (after the caller has simplified it).
[[nodiscard]] auto is_syntactic_zero(const Expr& e) -> bool {
    return e.is_equivalent_to(Expr::integer(0));
}

// True iff e is a numeric constant that is provably nonzero.
[[nodiscard]] auto nonzero_constant(const Expr& e) -> bool {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) {
        return false;
    }
    return std::visit(
        []<typename V>(const V& v) -> bool {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return v != 0;
            } else if constexpr (std::is_same_v<V, double>) {
                return v != 0.0;
            } else {  // std::pair<int64,int64> exact rational: numerator nonzero
                return v.first != 0;
            }
        },
        (*c)->value);
}

// The chain-rule jet: each coordinate contributes  q -> q'  and  q' -> q''  links, so a
// total d/d(indep) chains through value->velocity and velocity->acceleration for EVERY
// coordinate (required for coupled multi-coordinate systems).
[[nodiscard]] auto build_jet(const std::vector<Coordinate>& coords)
    -> std::vector<std::pair<std::string, Expr>> {
    std::vector<std::pair<std::string, Expr>> jet;
    jet.reserve(coords.size() * 2);
    for (const Coordinate& c : coords) {
        jet.emplace_back(c.value, Expr::symbol(c.velocity));
        jet.emplace_back(c.velocity, Expr::symbol(c.acceleration));
    }
    return jet;
}

// Total derivative d/d(indep) of g along the jet: the explicit partial plus one chain-rule
// contribution (dg/dname) * deriv per jet link.
[[nodiscard]] auto total_derivative_jet(const Expr& g, std::string_view indep,
                                        const std::vector<std::pair<std::string, Expr>>& jet)
    -> Result<Expr> {
    std::vector<Expr> terms;
    terms.reserve(jet.size() + 1);
    return differentiate(g, indep).and_then([&](auto explicit_part) -> Result<Expr> {
        terms.push_back(std::move(explicit_part));
        return try_for_each(jet, [&](const auto& entry) -> Result<void> {
            const auto& [name, deriv] = entry;
            return differentiate(g, name).transform([&](const auto& d) { terms.push_back(Expr::product({d, deriv})); });
        }).and_then([&]() -> Result<Expr> { return simplify(Expr::sum(std::move(terms))); });
    });
}

enum class ELForm : std::uint8_t { functional, mechanics };

// Core Euler-Lagrange assembly shared by the variational and mechanics forms.
[[nodiscard]] auto el_equations(const Expr& F, std::string_view indep,
                                const std::vector<Coordinate>& coords, ELForm form)
    -> Result<ExprVector> {
    if (coords.empty()) {
        return make_error<ExprVector>(MathError::domain_error);
    }
    const auto jet = build_jet(coords);
    ExprVector eqs;
    eqs.reserve(coords.size());
    return try_for_each(coords, [&](const Coordinate& c) -> Result<void> {
        // dF/dq_i'
        return differentiate(F, c.velocity).and_then([&](const auto& dF_dvel) {
            // d/d(indep)(dF/dq_i')
            return total_derivative_jet(dF_dvel, indep, jet);
        }).and_then([&](const auto& ddt) -> Result<void> {
            // dF/dq_i
            return differentiate(F, c.value).and_then([&](const auto& dF_dval) { return (form == ELForm::mechanics) ? simplified_difference(ddt, dF_dval)
                                                  : simplified_difference(dF_dval, ddt); }).transform([&](auto eq) { eqs.push_back(std::move(eq)); });
        });
    }).and_then([&]() -> Result<ExprVector> { return std::move(eqs); });
}

// One Frobenius term a_i(d_j a_k - d_k a_j) + a_j(d_k a_i - d_i a_k) + a_k(d_i a_j - d_j a_i),
// the coefficient of the triple (i, j, k) in ω ∧ dω.
[[nodiscard]] auto frobenius_triple(const ExprVector& a, const std::vector<std::string>& vars,
                                    std::size_t i, std::size_t j, std::size_t k) -> Result<Expr> {
    return differentiate(a[k], vars[j]).and_then([&](const auto& dj_ak) -> Result<Expr> {
        return differentiate(a[j], vars[k]).and_then([&](const auto& dk_aj) -> Result<Expr> {
            return differentiate(a[i], vars[k]).and_then([&](const auto& dk_ai) -> Result<Expr> {
                return differentiate(a[k], vars[i]).and_then([&](const auto& di_ak) -> Result<Expr> {
                    return differentiate(a[j], vars[i]).and_then([&](const auto& di_aj) -> Result<Expr> {
                        return differentiate(a[i], vars[j]).and_then([&](const auto& dj_ai) -> Result<Expr> {
                            const Expr t1 = Expr::product({a[i], subtract(dj_ak, dk_aj)});
                            const Expr t2 = Expr::product({a[j], subtract(dk_ai, di_ak)});
                            const Expr t3 = Expr::product({a[k], subtract(di_aj, dj_ai)});
                            return Expr::sum({t1, t2, t3});
                        });
                    });
                });
            });
        });
    });
}

}  // namespace

auto coordinate(std::string_view base) -> Coordinate {
    std::string value{base};
    return Coordinate{.value = value,
                      .velocity = value + "'",
                      .acceleration = value + "''"};
}

auto euler_lagrange(const Expr& F, std::string_view indep,
                    const std::vector<Coordinate>& coords) -> Result<ExprVector> {
    return el_equations(F, indep, coords, ELForm::functional);
}

auto euler_lagrange(const Expr& F, std::string_view y, std::string_view yp,
                    std::string_view ypp, std::string_view x) -> Result<Expr> {
    return el_equations(
        F, x,
        {Coordinate{.value = std::string(y), .velocity = std::string(yp),
                    .acceleration = std::string(ypp)}},
        ELForm::functional).and_then([&](const auto& eqs) -> Result<Expr> { return eqs.front(); });
}

auto lagrange_equations(const Expr& L, std::string_view indep,
                        const std::vector<Coordinate>& coords) -> Result<ExprVector> {
    return el_equations(L, indep, coords, ELForm::mechanics);
}

auto variational_derivative(const Expr& F, std::string_view indep,
                            const std::vector<Coordinate>& coords) -> Result<ExprVector> {
    return el_equations(F, indep, coords, ELForm::functional);
}

auto beltrami_identity(const Expr& F, std::string_view indep,
                       const std::vector<Coordinate>& coords) -> Result<Expr> {
    if (coords.empty()) {
        return make_error<Expr>(MathError::domain_error);
    }
    // Beltrami holds only when F has no explicit dependence on the independent variable.
    if (!free_of(F, Expr::symbol(std::string(indep)))) {
        return make_error<Expr>(MathError::domain_error);
    }
    std::vector<Expr> terms;
    terms.reserve(coords.size() + 1);
    terms.push_back(F);
    return try_for_each(coords, [&](const Coordinate& c) -> Result<void> {
        // dF/dq_i'
        return differentiate(F, c.velocity).transform([&](const auto& d) {
            terms.push_back(negate(Expr::product({Expr::symbol(c.velocity), d})));  // - q_i' dF/dq_i'
        });
    }).and_then([&]() -> Result<Expr> { return simplify(Expr::sum(std::move(terms))); });
}

auto beltrami_identity(const Expr& F, std::string_view y, std::string_view yp,
                       std::string_view x) -> Result<Expr> {
    // The acceleration name is unused by Beltrami (velocity terms only); supply a placeholder.
    return beltrami_identity(
        F, x,
        {Coordinate{.value = std::string(y), .velocity = std::string(yp),
                    .acceleration = std::string(yp) + "'"}});
}

auto constrained_euler_lagrange(const Expr& L, std::string_view indep,
                                const std::vector<Coordinate>& coords,
                                const ExprVector& holonomic,
                                const std::vector<std::string>& multipliers)
    -> Result<ConstrainedSystem> {
    if (holonomic.size() != multipliers.size()) {
        return make_error<ConstrainedSystem>(MathError::domain_error);
    }
    // L* = L + sum_k lambda_k g_k, then ordinary mechanics EL on the augmented Lagrangian.
    std::vector<Expr> terms;
    terms.reserve(holonomic.size() + 1);
    terms.push_back(L);
    for (std::size_t k = 0; k < holonomic.size(); ++k) {
        terms.push_back(Expr::product({Expr::symbol(multipliers[k]), holonomic[k]}));
    }
    const Expr augmented = Expr::sum(std::move(terms));

    return el_equations(augmented, indep, coords, ELForm::mechanics).and_then([&](auto eqs) -> Result<ConstrainedSystem> {
        ExprVector gs;
        gs.reserve(holonomic.size());
        return try_for_each(holonomic, [&](const Expr& g) -> Result<void> {
            return simplify(g).transform([&](auto s) { gs.push_back(std::move(s)); });
        }).and_then([&]() -> Result<ConstrainedSystem> { return ConstrainedSystem{.equations = std::move(eqs), .constraints = std::move(gs)}; });
    });
}

auto constrained_euler_lagrange(const Expr& L, std::string_view indep,
                                const std::vector<Coordinate>& coords,
                                const std::vector<PfaffianConstraint>& constraints,
                                const std::vector<std::string>& multipliers)
    -> Result<ConstrainedSystem> {
    if (constraints.size() != multipliers.size()) {
        return make_error<ConstrainedSystem>(MathError::domain_error);
    }
    for (const PfaffianConstraint& pf : constraints) {
        if (pf.coeffs.size() != coords.size()) {
            return make_error<ConstrainedSystem>(MathError::domain_error);
        }
    }
    // Unconstrained mechanics EL, then subtract the multiplier * Pfaffian-coefficient terms.
    return el_equations(L, indep, coords, ELForm::mechanics).and_then([&](const auto& base) -> Result<ConstrainedSystem> {
        ExprVector eqs;
        eqs.reserve(coords.size());
        return try_for_each(std::views::iota(0UZ, coords.size()), [&](std::size_t i) -> Result<void> {
            std::vector<Expr> terms;
            terms.reserve(constraints.size() + 1);
            terms.push_back(base[i]);
            for (std::size_t k = 0; k < constraints.size(); ++k) {
                terms.push_back(
                    negate(Expr::product({Expr::symbol(multipliers[k]), constraints[k].coeffs[i]})));
            }
            return simplify(Expr::sum(std::move(terms))).transform([&](auto eq) { eqs.push_back(std::move(eq)); });
        }).and_then([&]() -> Result<ConstrainedSystem> {
            // Velocity form of each Pfaffian constraint: sum_i a_i q_i' + a_t = 0.
            ExprVector cons;
            cons.reserve(constraints.size());
            return try_for_each(constraints, [&](const PfaffianConstraint& pf) -> Result<void> {
                std::vector<Expr> terms;
                terms.reserve(coords.size() + 1);
                for (std::size_t i = 0; i < coords.size(); ++i) {
                    terms.push_back(Expr::product({pf.coeffs[i], Expr::symbol(coords[i].velocity)}));
                }
                terms.push_back(pf.time_coeff);
                return simplify(Expr::sum(std::move(terms))).transform([&](auto s) { cons.push_back(std::move(s)); });
            }).and_then([&]() -> Result<ConstrainedSystem> { return ConstrainedSystem{.equations = std::move(eqs), .constraints = std::move(cons)}; });
        });
    });
}

auto lagrange_multipliers(const Expr& f, const std::vector<std::string>& vars,
                          const ExprVector& constraints,
                          const std::vector<std::string>& multipliers)
    -> Result<MultiplierSystem> {
    if (constraints.size() != multipliers.size()) {
        return make_error<MultiplierSystem>(MathError::domain_error);
    }
    ExprVector stationarity;
    stationarity.reserve(vars.size());
    return try_for_each(vars, [&](const std::string& v) -> Result<void> {
        // df/dx_i
        return differentiate(f, v).and_then([&](const auto& df) -> Result<void> {
            std::vector<Expr> terms;
            terms.reserve(constraints.size() + 1);
            terms.push_back(df);
            return try_for_each(std::views::iota(0UZ, constraints.size()), [&](std::size_t k) -> Result<void> {
                // dg_k/dx_i
                return differentiate(constraints[k], v).transform([&](const auto& dg) { terms.push_back(negate(Expr::product({Expr::symbol(multipliers[k]), dg}))); });
            }).and_then([&] {
                // df/dx_i - sum_k lambda_k dg_k/dx_i
                return simplify(Expr::sum(std::move(terms)));
            }).transform([&](auto s) { stationarity.push_back(std::move(s)); });
        });
    }).and_then([&]() -> Result<MultiplierSystem> {
        ExprVector cons;
        cons.reserve(constraints.size());
        return try_for_each(constraints, [&](const Expr& g) -> Result<void> {
            return simplify(g).transform([&](auto s) { cons.push_back(std::move(s)); });
        }).and_then([&]() -> Result<MultiplierSystem> { return MultiplierSystem{.stationarity = std::move(stationarity), .constraints = std::move(cons)}; });
    });
}

auto classify_pfaffian(const ExprVector& coeffs, const std::vector<std::string>& vars)
    -> Result<ConstraintClass> {
    const std::size_t m = coeffs.size();
    if (m != vars.size() || m == 0) {
        return make_error<ConstraintClass>(MathError::domain_error);
    }

    // Closedness (exactness): d a_i / d x_j == d a_j / d x_i for all i < j  =>  the form is
    // dP for a potential P, hence holonomic.
    bool exact = true;
    return try_for_each(std::views::iota(0UZ) | std::views::take_while([&](std::size_t i) { return i < m && exact; }), [&](std::size_t i) -> Result<void> {
        return try_find_first(std::views::iota(i + 1, std::max<std::size_t>(i + 1, m)), [&](std::size_t j) -> Result<std::optional<bool>> {
            return differentiate(coeffs[i], vars[j]).and_then([&](const auto& dij) -> Result<std::optional<bool>> {
                return differentiate(coeffs[j], vars[i]).and_then([&](const auto& dji) { return simplified_difference(dij, dji); }).and_then([&](const auto& diff) -> Result<std::optional<bool>> {
                    if (!is_syntactic_zero(diff)) {
                        exact = false;
                        return true;
                    }
                    return {};
                });
            });
        }).transform([](const auto&) {});
    }).and_then([&]() -> Result<ConstraintClass> {
        if (exact) {
            return ConstraintClass::holonomic;
        }

        // In fewer than three variables a 1-form is always integrable (ω ∧ dω is a 3-form and
        // vanishes identically), so it admits an integrating factor: holonomic.
        if (m < 3) {
            return ConstraintClass::holonomic;
        }

        // Frobenius integrability: ω ∧ dω = 0 over every variable triple.
        bool undecided = false;
        return try_find_first(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<std::optional<ConstraintClass>> {
            return try_find_first(std::views::iota(i + 1, std::max<std::size_t>(i + 1, m)), [&](std::size_t j) -> Result<std::optional<std::optional<ConstraintClass>>> {
                return try_find_first(std::views::iota(j + 1, std::max<std::size_t>(j + 1, m)), [&](std::size_t k) -> Result<std::optional<std::optional<std::optional<ConstraintClass>>>> {
                    return frobenius_triple(coeffs, vars, i, j, k).and_then([&](const auto& term) { return simplify(term); }).and_then([&](const auto& s) -> Result<std::optional<std::optional<std::optional<ConstraintClass>>>> {
                        if (is_syntactic_zero(s)) {
                            return {};
                        }
                        if (nonzero_constant(s)) {
                            return ConstraintClass::non_holonomic;  // provable obstruction
                        }
                        undecided = true;  // nonzero here, but not provably so in general
                        return {};
                    });
                }).and_then([&](auto resolved) -> Result<std::optional<std::optional<ConstraintClass>>> {
                    if (resolved) {
                        return *std::move(resolved);
                    }
                    return {};
                });
            }).and_then([&](auto concluded) -> Result<std::optional<ConstraintClass>> {
                if (concluded) {
                    return *std::move(concluded);
                }
                return {};
            });
        }).and_then([&](auto settled) -> Result<ConstraintClass> {
            if (settled) {
                return *std::move(settled);
            }
            if (undecided) {
                return ConstraintClass::not_determinable;
            }
            return ConstraintClass::holonomic;
        });
    });
}

}  // namespace nimblecas
