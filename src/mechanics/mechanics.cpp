// The implementation of nimblecas.mechanics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mechanics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.expand;

namespace nimblecas {
namespace {

// n / d as one number. For d = 0, which no caller asks for, it stays the quotient n * d^-1.
[[nodiscard]] auto fraction(std::int64_t n, std::int64_t d) -> Expr {
    auto q = Expr::rational(n, d);
    return q ? *std::move(q) : Expr::product({Expr::integer(n), Expr::power(Expr::integer(d), Expr::integer(-1))});
}

// --- small symbolic construction helpers -----------------------------------

[[nodiscard]] auto neg(const Expr& a) -> Expr {
    return Expr::product({Expr::integer(-1), a});
}
[[nodiscard]] auto sub(const Expr& a, const Expr& b) -> Expr {
    return Expr::sum({a, neg(b)});
}
[[nodiscard]] auto recip(const Expr& a) -> Expr {
    return Expr::power(a, Expr::integer(-1));  // a^(-1)
}
[[nodiscard]] auto square(const Expr& a) -> Expr {
    return Expr::power(a, Expr::integer(2));
}

// A partial derivative ∂f/∂v (differentiate already returns a simplified result).
[[nodiscard]] auto partial(const Expr& f, std::string_view v) -> Result<Expr> {
    return differentiate(f, v);
}

// The coordinate system is well-formed when the three symbol lists agree in length.
[[nodiscard]] auto valid(const Coordinates& c) -> bool {
    return c.q.size() == c.qdot.size() && c.q.size() == c.p.size() && !c.q.empty();
}

// Symbolic determinant by Laplace (cofactor) expansion along the first row. The matrix is
// square; entries are arbitrary Exprs. Mechanics mass matrices are small (a handful of
// degrees of freedom) so the factorial cost is irrelevant, and the result stays exact.
[[nodiscard]] auto determinant(const std::vector<std::vector<Expr>>& m) -> Expr {
    const std::size_t n = m.size();
    if (n == 1) {
        return m[0][0];
    }
    if (n == 2) {
        return sub(Expr::product({m[0][0], m[1][1]}), Expr::product({m[0][1], m[1][0]}));
    }
    std::vector<Expr> terms;
    terms.reserve(n);
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<std::vector<Expr>> minor;
        minor.reserve(n - 1);
        for (std::size_t r = 1; r < n; ++r) {
            std::vector<Expr> row;
            row.reserve(n - 1);
            for (std::size_t c = 0; c < n; ++c) {
                if (c != j) {
                    row.push_back(m[r][c]);
                }
            }
            minor.push_back(std::move(row));
        }
        const Expr cofactor = Expr::product({m[0][j], determinant(minor)});
        terms.push_back((j % 2 == 0) ? cofactor : neg(cofactor));
    }
    return Expr::sum(std::move(terms));
}

// Solve the linear system M q̇ = rhs for q̇ by Cramer's rule, keeping everything symbolic.
// Fails with not_implemented when det M simplifies to zero (a singular / non-invertible
// mass matrix — the velocities are not recoverable from the momenta).
[[nodiscard]] auto cramer_solve(const std::vector<std::vector<Expr>>& m,
                                const std::vector<Expr>& rhs) -> Result<std::vector<Expr>> {
    const std::size_t n = m.size();
    return simplify(determinant(m)).and_then([&](const auto& det_m) -> Result<std::vector<Expr>> {
        if (det_m.is_equivalent_to(Expr::integer(0))) {
            return make_error<std::vector<Expr>>(MathError::not_implemented);
        }
        std::vector<Expr> out;
        out.reserve(n);
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
            std::vector<std::vector<Expr>> mi = m;  // copy; replace column i with rhs
            for (std::size_t r = 0; r < n; ++r) {
                mi[r][i] = rhs[r];
            }
            return simplify(determinant(mi)).and_then([&](const auto& det_i) { return simplify(Expr::product({det_i, recip(det_m)})); }).transform([&](auto xi) { out.push_back(std::move(xi)); });
        }).and_then([&]() -> Result<std::vector<Expr>> { return std::move(out); });
    });
}

// True when e contains none of the given velocity symbols (used to test the quadratic-in-q̇
// condition: a velocity-independent mass matrix).
[[nodiscard]] auto free_of_all(const Expr& e, const std::vector<std::string>& syms) -> bool {
    return std::ranges::all_of(
        syms, [&](const std::string& s) { return free_of(e, Expr::symbol(s)); });
}

}  // namespace

auto legendre_transform(const Expr& lagrangian, const Coordinates& coords)
    -> Result<Hamiltonian> {
    if (!valid(coords)) {
        return make_error<Hamiltonian>(MathError::domain_error);
    }
    const std::size_t n = coords.q.size();

    // 1. Conjugate momenta p_i = ∂L/∂q̇_i (in the velocity variables).
    std::vector<Expr> momenta;
    momenta.reserve(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        return partial(lagrangian, coords.qdot[i]).transform([&](auto pi) { momenta.push_back(std::move(pi)); });
    }).and_then([&]() -> Result<Hamiltonian> {

        // 2. Mass (Hessian) matrix M_ij = ∂p_i/∂q̇_j = ∂²L/∂q̇_i∂q̇_j. For the momentum map to be
        //    linearly invertible here, every entry must be free of the velocities (L quadratic
        //    in q̇). Otherwise the inversion is nonlinear — the honest not_implemented boundary.
        std::vector<std::vector<Expr>> mass(n, std::vector<Expr>{});
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
            mass[i].reserve(n);
            return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
                return partial(momenta[i], coords.qdot[j]).and_then([&](auto mij) -> Result<void> {
                    if (!free_of_all(mij, coords.qdot)) {
                        return make_error<void>(MathError::not_implemented);
                    }
                    mass[i].push_back(std::move(mij));
                    return {};
                });
            });
        }).and_then([&]() -> Result<Hamiltonian> {

            // 3. Affine offsets b_i = p_i|_{q̇=0}, so that p_i = Σ_j M_ij q̇_j + b_i. The momentum
            //    equations rearrange to M q̇ = (p_i − b_i), with p_i now the momentum SYMBOLS.
            std::vector<Expr> rhs;
            rhs.reserve(n);
            return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
                Expr bi = momenta[i];
                for (const std::string& v : coords.qdot) {
                    bi = substitute(bi, Expr::symbol(v), Expr::integer(0));
                }
                return simplify(sub(Expr::symbol(coords.p[i]), bi)).transform([&](auto ri) { rhs.push_back(std::move(ri)); });
            }).and_then([&] {
                // 4. Invert: q̇_i(q,p,t) = (M^{-1} (p − b))_i via Cramer's rule.
                return cramer_solve(mass, rhs);
            }).and_then([&](auto velocities) -> Result<Hamiltonian> {

                // 5. H = 1/2 Σ_i (p_i − b_i) q̇_i − c, with c = L|_{q̇=0} the velocity-free remainder and
                //    q̇_i the inverted momentum map. This is the exact quadratic-form value of Σ p_i q̇_i − L
                //    for an L quadratic in the velocities (H = 1/2 (p−b)ᵀ M⁻¹ (p−b) − c, and M⁻¹(p−b) = q̇).
                //    Using it — instead of substituting the rational velocities back into L — keeps every
                //    factor linear, so no power-of-a-product (which the simplifier does not expand) is ever
                //    formed, and H collapses to its canonical form.
                Expr c = lagrangian;
                for (const std::string& v : coords.qdot) {
                    c = substitute(c, Expr::symbol(v), Expr::integer(0));
                }
                const Expr half = fraction(1, 2);
                std::vector<Expr> h_terms;
                h_terms.reserve(n + 1);
                for (std::size_t i = 0; i < n; ++i) {
                    h_terms.push_back(Expr::product({half, rhs[i], velocities[i]}));
                }
                h_terms.push_back(neg(c));
                return simplify(Expr::sum(std::move(h_terms))).and_then([&](auto hamil) -> Result<Hamiltonian> {

                    return Hamiltonian{.H = std::move(hamil),
                                       .momenta = std::move(momenta),
                                       .velocities = std::move(velocities)};
                });
            });
        });
    });
}

auto hamilton_equations(const Expr& H, const Coordinates& coords) -> Result<HamiltonSystem> {
    if (!valid(coords)) {
        return make_error<HamiltonSystem>(MathError::domain_error);
    }
    const std::size_t n = coords.q.size();
    HamiltonSystem sys;
    sys.qdot.reserve(n);
    sys.pdot.reserve(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        // q̇_i = ∂H/∂p_i
        return partial(H, coords.p[i]).and_then([&](auto dq) -> Result<void> {
            sys.qdot.push_back(std::move(dq));
            // ṗ_i = −∂H/∂q_i
            return partial(H, coords.q[i]).and_then([&](const auto& dp) { return simplify(neg(dp)); }).transform([&](auto npd) { sys.pdot.push_back(std::move(npd)); });
        });
    }).and_then([&]() -> Result<HamiltonSystem> { return std::move(sys); });
}

auto poisson_bracket(const Expr& f, const Expr& g, const Coordinates& coords) -> Result<Expr> {
    if (!valid(coords)) {
        return make_error<Expr>(MathError::domain_error);
    }
    const std::size_t n = coords.q.size();
    std::vector<Expr> terms;
    terms.reserve(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        auto df_dq = partial(f, coords.q[i]);
        auto dg_dp = partial(g, coords.p[i]);
        auto df_dp = partial(f, coords.p[i]);
        auto dg_dq = partial(g, coords.q[i]);
        return df_dq.and_then([&](const auto& df_dq) -> Result<void> {
            return dg_dp.and_then([&](const auto& dg_dp) -> Result<void> {
                return df_dp.and_then([&](const auto& df_dp) -> Result<void> {
                    return dg_dq.transform([&](const auto& dg_dq) {
                        // ∂f/∂q_i ∂g/∂p_i − ∂f/∂p_i ∂g/∂q_i
                        terms.push_back(sub(Expr::product({df_dq, dg_dp}),
                                            Expr::product({df_dp, dg_dq})));
                    });
                });
            });
        });
    }).and_then([&]() -> Result<Expr> { return simplify(Expr::sum(std::move(terms))); });
}

auto total_time_derivative(const Expr& f, const Expr& H, const Coordinates& coords)
    -> Result<Expr> {
    return poisson_bracket(f, H, coords).and_then([&](const auto& bracket) -> Result<Expr> {
        // ∂f/∂t
        return partial(f, coords.time).and_then([&](const auto& explicit_t) -> Result<Expr> { return simplify(Expr::sum({bracket, explicit_t})); });
    });
}

auto is_constant_of_motion(const Expr& f, const Expr& H, const Coordinates& coords)
    -> Result<bool> {
    return total_time_derivative(f, H, coords).and_then([&](const auto& ddt) -> Result<bool> { return ddt.is_equivalent_to(Expr::integer(0)); });
}

auto cyclic_coordinates(const Expr& H, const Coordinates& coords)
    -> Result<std::vector<std::size_t>> {
    if (!valid(coords)) {
        return make_error<std::vector<std::size_t>>(MathError::domain_error);
    }
    std::vector<std::size_t> cyclic;
    for (std::size_t i = 0; i < coords.q.size(); ++i) {
        if (free_of(H, Expr::symbol(coords.q[i]))) {  // H independent of q_i => p_i conserved
            cyclic.push_back(i);
        }
    }
    return cyclic;
}

auto phase_curve(const Expr& H, const Expr& energy) -> Result<Expr> {
    return simplify(sub(H, energy));  // H − E == 0 on the level set
}

auto phase_portrait_field(const Expr& H, const Coordinates& coords) -> Result<HamiltonSystem> {
    return hamilton_equations(H, coords);  // the (q̇,ṗ) field IS Hamilton's system
}

namespace {

// Solve H(q,p) = E for p, treating H as (at most) a quadratic polynomial in the momentum
// symbol p: H = a p² + b p + c with a,b,c free of p. Returns the p = [−b + sqrt(b²−4a(c−E))]
// / (2a) branch (or the linear root when a == 0). not_implemented when H is higher than
// quadratic in p, or when the momentum cannot be isolated (a == 0 and b == 0).
[[nodiscard]] auto solve_momentum(const Expr& H, std::string_view p_name, const Expr& energy)
    -> Result<Expr> {
    const Expr p = Expr::symbol(std::string(p_name));

    // 2a p + b
    return partial(H, p_name).and_then([&](const auto& dH) -> Result<Expr> {
        // 2a
        return partial(dH, p_name).and_then([&](const auto& d2H) -> Result<Expr> {
            // c = H|_{p=0}; b = ∂H/∂p|_{p=0}; a = (1/2) ∂²H/∂p².
            const Expr c = substitute(H, p, Expr::integer(0));
            const Expr b = substitute(dH, p, Expr::integer(0));
            return simplify(Expr::product({fraction(1, 2), d2H})).and_then([&](const auto& a) -> Result<Expr> {
                // Quadratic requires a, b, c all free of p (H at most degree two in p).
                if (!free_of(a, p) || !free_of(b, p) || !free_of(c, p)) {
                    return make_error<Expr>(MathError::not_implemented);
                }

                if (a.is_equivalent_to(Expr::integer(0))) {
                    // Linear in p: b p + c = E  =>  p = (E − c) / b. Needs b != 0.
                    if (b.is_equivalent_to(Expr::integer(0))) {
                        return make_error<Expr>(MathError::not_implemented);
                    }
                    return simplify(Expr::product({sub(energy, c), recip(b)}));
                }

                // Quadratic: p = (−b + sqrt(b² − 4a(c − E))) / (2a), the outgoing (p >= 0) branch.
                // Build the discriminant DISTRIBUTED as b² − 4ac + 4aE and simplify it before wrapping
                // in sqrt — the simplifier (Cohen ASAE) does not expand a product-of-sum, so keeping the
                // energy term separate yields the clean canonical form (e.g. 2E − ω²q²) inside the root.
                return simplify(Expr::sum({square(b),
                                                Expr::product({Expr::integer(-4), a, c}),
                                                Expr::product({Expr::integer(4), a, energy})})).and_then([&](const auto& disc) -> Result<Expr> {
                    const Expr root = Expr::apply("sqrt", {disc});
                    const Expr twice_a = Expr::product({Expr::integer(2), a});
                    return simplify(Expr::product({sub(root, b), recip(twice_a)}));
                });
            });
        });
    });
}

}  // namespace

auto action_integral(const Expr& H, const Coordinates& coords, const Expr& energy)
    -> Result<ActionIntegral> {
    if (!valid(coords) || coords.q.size() != 1) {
        return make_error<ActionIntegral>(MathError::domain_error);  // action-angle is 1-DOF here
    }
    return solve_momentum(H, coords.p[0], energy).and_then([&](auto integrand) -> Result<ActionIntegral> {
        // The closed form ∮ p(q,E) dq is generally non-elementary (p is irrational in q, outside
        // the rational domain of nimblecas.integrate). We return the exact integrand and leave the
        // closed form absent rather than fabricate one — the honest boundary for action-angle.
        return ActionIntegral{.integrand = std::move(integrand),
                              .coordinate = coords.q[0],
                              .closed_form = std::nullopt};
    });
}

auto angle_variable(const Expr& H, const Coordinates& coords, const Expr& energy)
    -> Result<Expr> {
    // θ = ∂W/∂J with W = ∫ p dq. It is elementary only when the action's closed form exists;
    // since action_integral leaves that absent for the non-elementary (irrational) integrand,
    // the angle variable is honestly not_implemented here.
    return action_integral(H, coords, energy).and_then([&](const auto& action) -> Result<Expr> {
        if (!action.closed_form) {
            return make_error<Expr>(MathError::not_implemented);
        }
        // A closed-form action W(q,E) and J(E) would give θ = ∂W/∂J; reached only when the
        // integral above is elementary.
        return make_error<Expr>(MathError::not_implemented);
    });
}

}  // namespace nimblecas

// ===========================================================================
// Brackets modulo radicals; the Kepler problem.
// ===========================================================================
namespace nimblecas {
namespace {

// Rewrite every radicand^(k/2) as symbol^k for each relation, then decide zero-ness.
[[nodiscard]] auto vanishes_modulo(const Expr& u, std::span<const SquareRelation> radicals)
    -> Result<bool> {
    Expr w = u;
    for (const SquareRelation& r : radicals) {
        w = substitute_radical(w, r.square, r.symbol);
    }
    return is_zero_modulo(w, radicals);
}

[[nodiscard]] auto cross(const std::vector<Expr>& a, const std::vector<Expr>& b)
    -> std::vector<Expr> {
    return {sub(Expr::product({a[1], b[2]}), Expr::product({a[2], b[1]})),
            sub(Expr::product({a[2], b[0]}), Expr::product({a[0], b[2]})),
            sub(Expr::product({a[0], b[1]}), Expr::product({a[1], b[0]}))};
}

// The Levi-Civita closure {X_i, Y_j} = ε_ijk Z_k (scaled by `scale`) for all i, j.
[[nodiscard]] auto closes(const std::vector<Expr>& X, const std::vector<Expr>& Y,
                          const std::vector<Expr>& Z, const Expr& scale,
                          const Coordinates& coords, std::span<const SquareRelation> radicals)
    -> Result<bool> {
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            Expr expected = Expr::integer(0);
            if (i != j) {
                const std::size_t k = 3 - i - j;
                // ε_ijk = +1 for the cyclic order (0,1,2), (1,2,0), (2,0,1).
                const bool cyclic = (j == (i + 1) % 3);
                const Expr zk = Expr::product({scale, Z[k]});
                expected = cyclic ? zk : neg(zk);
            }
            auto ok = poisson_bracket_equals(X[i], Y[j], expected, coords, radicals);
            if (!ok || !*ok) {
                return ok;
            }
        }
    }
    return true;
}

}  // namespace

auto poisson_bracket_equals(const Expr& f, const Expr& g, const Expr& expected,
                            const Coordinates& coords, std::span<const SquareRelation> radicals)
    -> Result<bool> {
    return poisson_bracket(f, g, coords).and_then([&](const auto& bracket) -> Result<bool> { return vanishes_modulo(sub(bracket, expected), radicals); });
}

auto is_constant_of_motion_modulo(const Expr& f, const Expr& H, const Coordinates& coords,
                                  std::span<const SquareRelation> radicals) -> Result<bool> {
    return total_time_derivative(f, H, coords).and_then([&](const auto& ddt) -> Result<bool> { return vanishes_modulo(ddt, radicals); });
}

auto kepler_system(const Coordinates& coords, const Expr& mu) -> Result<KeplerSystem> {
    if (!valid(coords) || coords.q.size() != 3) {
        return make_error<KeplerSystem>(MathError::domain_error);
    }
    std::vector<Expr> q;
    std::vector<Expr> p;
    for (std::size_t i = 0; i < 3; ++i) {
        q.push_back(Expr::symbol(coords.q[i]));
        p.push_back(Expr::symbol(coords.p[i]));
    }
    return simplify(Expr::sum({square(q[0]), square(q[1]), square(q[2])})).and_then([&](auto radicand) -> Result<KeplerSystem> {
        const Expr inv_r = Expr::power(radicand, fraction(-1, 2));
        return simplify(Expr::sum({Expr::product({fraction(1, 2),
                                                    Expr::sum({square(p[0]), square(p[1]),
                                                               square(p[2])})}),
                                     neg(Expr::product({mu, inv_r}))})).and_then([&](auto H) -> Result<KeplerSystem> {
            std::vector<Expr> L;
            return try_for_each(cross(q, p), [&](Expr& c) -> Result<void> {
                return simplify(c).transform([&](auto sc) { L.push_back(std::move(sc)); });
            }).and_then([&]() -> Result<KeplerSystem> {
                std::vector<Expr> A;
                const std::vector<Expr> pxl = cross(p, L);
                return try_for_each(std::views::iota(0UZ, 3UZ), [&](std::size_t i) -> Result<void> {
                    return simplify(sub(pxl[i], Expr::product({mu, q[i], inv_r}))).transform([&](auto ai) { A.push_back(std::move(ai)); });
                }).and_then([&]() -> Result<KeplerSystem> {
                    return KeplerSystem{.coords = coords,
                                        .mu = mu,
                                        .radicand = std::move(radicand),
                                        .H = std::move(H),
                                        .L = std::move(L),
                                        .A = std::move(A)};
                });
            });
        });
    });
}

auto kepler_algebra(const KeplerSystem& k) -> Result<KeplerAlgebra> {
    if (k.L.size() != 3 || k.A.size() != 3) {
        return make_error<KeplerAlgebra>(MathError::domain_error);
    }
    // |q| is adjoined as a fresh symbol whose name cannot collide with a coordinate.
    std::string root = "r";
    while (std::ranges::find(k.coords.q, root) != k.coords.q.end() ||
           std::ranges::find(k.coords.p, root) != k.coords.p.end() ||
           !free_of(k.mu, Expr::symbol(root))) {
        root += "_";
    }
    const std::vector<SquareRelation> rad{{root, k.radicand}};
    KeplerAlgebra out{};
    const auto conserved = [&](const std::vector<Expr>& v) -> Result<bool> {
        for (const Expr& c : v) {
            auto ok = is_constant_of_motion_modulo(c, k.H, k.coords, rad);
            if (!ok || !*ok) {
                return ok;
            }
        }
        return true;
    };
    return conserved(k.L).and_then([&](const auto& l_cons) -> Result<KeplerAlgebra> {
        return conserved(k.A).and_then([&](const auto& a_cons) -> Result<KeplerAlgebra> {
            return closes(k.L, k.L, k.L, Expr::integer(1), k.coords, rad).and_then([&](const auto& ll) -> Result<KeplerAlgebra> {
                return closes(k.L, k.A, k.A, Expr::integer(1), k.coords, rad).and_then([&](const auto& la) -> Result<KeplerAlgebra> {
                    return closes(k.A, k.A, k.L, Expr::product({Expr::integer(-2), k.H}), k.coords, rad).and_then([&](const auto& aa) -> Result<KeplerAlgebra> {
                        return vanishes_modulo(Expr::sum({Expr::product({k.L[0], k.A[0]}),
                                                              Expr::product({k.L[1], k.A[1]}),
                                                              Expr::product({k.L[2], k.A[2]})}),
                                                   rad).and_then([&](const auto& dot) -> Result<KeplerAlgebra> {
                            out.angular_momentum_conserved = l_cons;
                            out.lrl_conserved = a_cons;
                            out.l_l_closes = ll;
                            out.l_a_closes = la;
                            out.a_a_closes = aa;
                            out.l_perp_a = dot;
                            return std::move(out);
                        });
                    });
                });
            });
        });
    });
}

auto kepler_symmetry(int energy_sign) -> KeplerSymmetry {
    if (energy_sign < 0) {
        return KeplerSymmetry::so4;
    }
    if (energy_sign > 0) {
        return KeplerSymmetry::so3_1;
    }
    return KeplerSymmetry::e3;
}

auto to_string(KeplerSymmetry s) -> std::string_view {
    switch (s) {
        case KeplerSymmetry::so4:   return "so(4)";
        case KeplerSymmetry::so3_1: return "so(3,1)";
        case KeplerSymmetry::e3:    return "e(3)";
    }
    return "e(3)";
}

}  // namespace nimblecas
