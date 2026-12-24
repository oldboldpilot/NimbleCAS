// The implementation of nimblecas.pdeham.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pdeham;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;   // Rational (exact ħ and PDE coefficients)
import nimblecas.symbolic;  // Expr
import nimblecas.simplify;  // simplify (canonical folding of sums/scalings)
import nimblecas.diff;      // differentiate (exact spatial x-derivatives)
import nimblecas.expand;    // expand (exact distribution of polynomial products in x)

namespace nimblecas {

namespace {

// A truncated time series u(x,t) = Σ_{k=0}^{N-1} coeff[k](x) t^k, held as N Exprs in x
// (coeff[k] = the coefficient of t^k). Kept in expanded, simplified form throughout.
using TimeSeries = std::vector<Expr>;
// A q-series φ = Σ_j comp[j] q^j whose coefficients comp[j] are themselves time series;
// used only transiently to extract the Adomian coefficient A_{m-1} = [q^{m-1}] F[φ].
using QSeries = std::vector<TimeSeries>;

[[nodiscard]] auto expr_zero() -> Expr { return Expr::integer(0); }

// Canonical normal form for an x-coefficient: expand distributes polynomial products and
// then simplifies (collecting like monomials), so structural equality and cancellation of
// like terms both work. Exact — expand/simplify only ever rewrite to an equal expression.
[[nodiscard]] auto norm(const Expr& e) -> Result<Expr> { return expand(e); }

// An Expr constant from an exact Rational (integer when the denominator is 1).
[[nodiscard]] auto rat_to_expr(const Rational& r) -> Result<Expr> {
    if (r.is_integer()) {
        return Expr::integer(r.numerator());
    }
    return Expr::rational(r.numerator(), r.denominator());
}

// --- time-series primitives (all fixed length N) ---------------------------

[[nodiscard]] auto ts_zero(std::size_t n) -> TimeSeries {
    return TimeSeries(n, expr_zero());
}

// Elementwise a + b, normalised.
[[nodiscard]] auto ts_add(const TimeSeries& a, const TimeSeries& b) -> Result<TimeSeries> {
    const std::size_t n = a.size();
    TimeSeries out(n, expr_zero());
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
        return norm(Expr::sum({a[k], b[k]})).transform(assign_to(out[k]));
    }).and_then([&]() -> Result<TimeSeries> { return std::move(out); });
}

// Elementwise a − b, normalised (subtraction via + (−1)·b, expanded so terms cancel).
[[nodiscard]] auto ts_sub(const TimeSeries& a, const TimeSeries& b) -> Result<TimeSeries> {
    const std::size_t n = a.size();
    TimeSeries out(n, expr_zero());
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
        Expr neg = Expr::product({Expr::integer(-1), b[k]});
        return norm(Expr::sum({a[k], std::move(neg)})).transform(assign_to(out[k]));
    }).and_then([&]() -> Result<TimeSeries> { return std::move(out); });
}

// Scale every coefficient by the rational s.
[[nodiscard]] auto ts_scale(const TimeSeries& a, const Rational& s) -> Result<TimeSeries> {
    return rat_to_expr(s).and_then([&](const auto& se) -> Result<TimeSeries> {
        const std::size_t n = a.size();
        TimeSeries out(n, expr_zero());
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
            return norm(Expr::product({se, a[k]})).transform(assign_to(out[k]));
        }).and_then([&]() -> Result<TimeSeries> { return std::move(out); });
    });
}

// Spatial x-derivative applied coefficient-wise (d/dx of each c_k(x)) via nimblecas.diff.
[[nodiscard]] auto ts_dx(const TimeSeries& a, std::string_view xvar) -> Result<TimeSeries> {
    const std::size_t n = a.size();
    TimeSeries out(n, expr_zero());
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
        return differentiate(a[k], xvar).and_then([&](const auto& d) { return norm(d); }).transform(assign_to(out[k]));
    }).and_then([&]() -> Result<TimeSeries> { return std::move(out); });
}

// Second spatial derivative u_xx.
[[nodiscard]] auto ts_dxx(const TimeSeries& a, std::string_view xvar) -> Result<TimeSeries> {
    return ts_dx(a, xvar).and_then([&](const auto& d1) -> Result<TimeSeries> { return ts_dx(d1, xvar); });
}

// Time derivative ∂_t: [t^{k-1}] ← k · [t^k]. The top coefficient (t^{N-1}) has no image and
// the result stays length N (its t^{N-1} coefficient is 0).
[[nodiscard]] auto ts_dt(const TimeSeries& a) -> Result<TimeSeries> {
    const std::size_t n = a.size();
    TimeSeries out(n, expr_zero());
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t k) -> Result<void> {
        return norm(Expr::product({Expr::integer(static_cast<std::int64_t>(k)), a[k]})).transform([&](auto p) { out[k - 1] = std::move(p); });
    }).and_then([&]() -> Result<TimeSeries> { return std::move(out); });
}

// Exact right inverse of ∂_t: L^{-1}[·] = ∫_0^t (·) dτ, i.e. [t^{k+1}] ← [t^k] / (k+1),
// zero constant of integration. The t^{N-1} coefficient would map to t^N and is truncated.
[[nodiscard]] auto ts_integrate(const TimeSeries& a) -> Result<TimeSeries> {
    const std::size_t n = a.size();
    TimeSeries out(n, expr_zero());
    std::size_t k = 0;
    return try_repeat([&] { return k + 1 < n; }, [&]() -> Result<void> {
        // k+1 >= 1, never zero
        return Rational::make(1, static_cast<std::int64_t>(k + 1)).and_then([&](const auto& inv) { return rat_to_expr(inv); }).and_then([&](const auto& ie) { return norm(Expr::product({ie, a[k]})); }).transform([&](auto p) {
            out[k + 1] = std::move(p);
            ++k;
        });
    }).and_then([&]() -> Result<TimeSeries> { return std::move(out); });
}

// Truncated Cauchy product in t: [t^k](a·b) = Σ_{i+j=k} a_i(x) b_j(x), 0 <= k < N.
[[nodiscard]] auto ts_mul(const TimeSeries& a, const TimeSeries& b) -> Result<TimeSeries> {
    const std::size_t n = a.size();
    TimeSeries out(n, expr_zero());
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
        std::vector<Expr> terms;
        terms.reserve(k + 1);
        for (std::size_t i = 0; i <= k; ++i) {
            terms.push_back(Expr::product({a[i], b[k - i]}));  // spatial polynomial product
        }
        // expand distributes and collects
        return norm(Expr::sum(std::move(terms))).transform(assign_to(out[k]));
    }).and_then([&]() -> Result<TimeSeries> { return std::move(out); });
}

// --- q-series primitives (for the Adomian coefficient A_{m-1}) --------------

// Elementwise q-series sum (both length qlen; each entry a length-N time series).
[[nodiscard]] auto q_add(const QSeries& a, const QSeries& b, std::size_t n) -> Result<QSeries> {
    const std::size_t qlen = a.size();
    QSeries out(qlen, ts_zero(n));
    return try_for_each(std::views::iota(0UZ, qlen), [&](std::size_t j) -> Result<void> {
        return ts_add(a[j], b[j]).transform(assign_to(out[j]));
    }).and_then([&]() -> Result<QSeries> { return std::move(out); });
}

// Scale every q-coefficient (a time series) by the rational s.
[[nodiscard]] auto q_scale(const QSeries& a, const Rational& s) -> Result<QSeries> {
    QSeries out(a.size(), TimeSeries{});
    return try_for_each(std::views::iota(0UZ, a.size()), [&](std::size_t j) -> Result<void> {
        return ts_scale(a[j], s).transform(assign_to(out[j]));
    }).and_then([&]() -> Result<QSeries> { return std::move(out); });
}

// Truncated Cauchy product in q of two q-series to length qlen: the q-coefficients multiply
// as time series (ts_mul), so this is exact in the (Q[x])[[t]] ring.
[[nodiscard]] auto q_conv(const QSeries& a, const QSeries& b, std::size_t qlen, std::size_t n)
    -> Result<QSeries> {
    QSeries out(qlen, ts_zero(n));
    return try_for_each(std::views::iota(0UZ, qlen), [&](std::size_t k) -> Result<void> {
        TimeSeries acc = ts_zero(n);
        return try_for_each(std::views::iota(0UZ, k + 1), [&](std::size_t i) -> Result<void> {
            const std::size_t j = k - i;
            if (i >= a.size() || j >= b.size()) {
                return {};
            }
            return ts_mul(a[i], b[j]).and_then([&](const auto& prod) { return ts_add(acc, prod); }).transform(assign_to(acc));
        }).transform([&] { out[k] = std::move(acc); });
    }).and_then([&]() -> Result<QSeries> { return std::move(out); });
}

// φ raised to the integer power p (p >= 1) as a q-series truncated to length qlen.
[[nodiscard]] auto q_pow(const QSeries& phi, std::int64_t p, std::size_t qlen, std::size_t n)
    -> Result<QSeries> {
    // Truncate phi to qlen first (components beyond q^{qlen-1} cannot affect [q^{<qlen}]).
    QSeries base(qlen, ts_zero(n));
    for (std::size_t j = 0; j < qlen && j < phi.size(); ++j) {
        base[j] = phi[j];
    }
    QSeries acc = base;
    return try_for_each(std::views::iota(std::int64_t{1}, std::max<std::int64_t>(1, p)), [&](std::int64_t e) -> Result<void> {
        return q_conv(acc, base, qlen, n).transform(assign_to(acc));
    }).and_then([&]() -> Result<QSeries> { return std::move(acc); });
}

// The Adomian / q-graded coefficient A_{m-1} = [q^{m-1}] F[φ] for the handled operator
// class, where m = components.size() and φ = Σ_{j<m} components[j] q^j. Includes the linear
// diffusion contribution ν (u_{m-1})_xx (a pure [q^{m-1}] term), the convective term
// c [q^{m-1}](φ φ_x), and the polynomial reaction Σ_p a_p [q^{m-1}] φ^p.
[[nodiscard]] auto ham_adomian(const QSeries& components, const HamPde& pde, std::size_t n,
                               std::string_view xvar) -> Result<TimeSeries> {
    const std::size_t m = components.size();  // want index m-1
    const std::size_t qlen = m;
    const std::size_t last = m - 1;

    TimeSeries acc = ts_zero(n);

    // Reaction f(u) = Σ_p a_p u^p.
    return try_for_each(std::views::iota(0UZ, pde.reaction_coeffs.size()), [&](std::size_t p) -> Result<void> {
        const Rational& a_p = pde.reaction_coeffs[p];
        if (a_p.is_zero()) {
            return {};
        }
        if (p == 0) {
            // Constant term a_0: only the q^0 coefficient, so it reaches A_{m-1} iff m == 1.
            return (last == 0 ? rat_to_expr(a_p).and_then([&](const auto& ce) -> Result<void> {
                    TimeSeries c0 = ts_zero(n);
                    c0[0] = ce;
                    return ts_add(acc, c0).transform(assign_to(acc));
                }) : Result<void>{});
        }
        return q_pow(components, static_cast<std::int64_t>(p), qlen, n).and_then([&](const auto& pw) {
            // a_p · [q^{m-1}] φ^p
            return ts_scale(pw[last], a_p);
        }).and_then([&](const auto& scaled) { return ts_add(acc, scaled); }).transform(assign_to(acc));
    }).and_then([&]() -> Result<TimeSeries> {

        // Convection c · u u_x.
        const auto branch = [&]() -> Result<void> {
            if (!pde.convection.is_zero()) {
                QSeries phi_x(qlen, ts_zero(n));
                return try_for_each(std::views::iota(0UZ, qlen), [&](std::size_t j) -> Result<void> {
                    return ts_dx(components[j], xvar).transform(assign_to(phi_x[j]));
                }).and_then([&] {
                    // [q^{m-1}](φ φ_x)
                    return q_conv(components, phi_x, qlen, n);
                }).and_then([&](const auto& conv) { return ts_scale(conv[last], pde.convection); }).and_then([&](const auto& scaled) { return ts_add(acc, scaled); }).transform(assign_to(acc));
            }
            return {};
        };
        return branch().and_then([&]() -> Result<TimeSeries> {

            // Diffusion ν u_xx: linear, so [q^{m-1}](ν φ_xx) = ν (u_{m-1})_xx.
            return (!pde.diffusivity.is_zero() ? ts_dxx(components[last], xvar).and_then([&](const auto& uxx) { return ts_scale(uxx, pde.diffusivity); }).and_then([&](const auto& scaled) { return ts_add(acc, scaled); }).transform(assign_to(acc)) : Result<void>{}).and_then([&]() -> Result<TimeSeries> { return std::move(acc); });
        });
    });
}

// Assemble the truncated series Σ_k coeff[k] t^k into a single Expr (expanded).
[[nodiscard]] auto series_to_expr(const TimeSeries& coeffs, std::string_view tvar)
    -> Result<Expr> {
    const Expr t = Expr::symbol(std::string(tvar));
    std::vector<Expr> terms;
    terms.reserve(coeffs.size());
    for (std::size_t k = 0; k < coeffs.size(); ++k) {
        if (k == 0) {
            terms.push_back(coeffs[k]);
        } else {
            terms.push_back(Expr::product(
                {coeffs[k], Expr::power(t, Expr::integer(static_cast<std::int64_t>(k)))}));
        }
    }
    return norm(Expr::sum(std::move(terms)));
}

}  // namespace

auto ham_pde_solve(const HamPde& pde, const Expr& u0, Rational hbar, std::size_t order,
                   std::string_view tvar, std::string_view xvar) -> Result<Expr> {
    if (order == 0 || tvar == xvar) {
        return make_error<Expr>(MathError::domain_error);
    }
    constexpr std::size_t max_order = 16;
    constexpr std::size_t max_coefficients = 9;
    if (order > max_order || pde.reaction_coeffs.size() > max_coefficients) {
        return make_error<Expr>(MathError::not_implemented);
    }
    // A description with no diffusion, convection, and no reaction is not a solvable PDE in
    // this class (F ≡ 0 has nothing to deform against) — reject honestly.
    const bool has_reaction =
        std::ranges::any_of(pde.reaction_coeffs, [](const Rational& r) { return !r.is_zero(); });
    if (pde.diffusivity.is_zero() && pde.convection.is_zero() && !has_reaction) {
        return make_error<Expr>(MathError::not_implemented);
    }

    const std::size_t n = order + 1;  // t^0 .. t^{order}

    // u_0 = u0(x) as a time series [u0, 0, ..., 0].
    return norm(u0).and_then([&](auto u0n) -> Result<Expr> {
        TimeSeries u_zero = ts_zero(n);
        u_zero[0] = std::move(u0n);

        QSeries components;           // u_0, u_1, ... (each a time series)
        components.push_back(u_zero);
        TimeSeries partial = u_zero;  // running sum Σ_j u_j

        return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, order + 1)), [&](std::size_t m) -> Result<void> {
            // A_{m-1} = [q^{m-1}] F[φ] from the components u_0..u_{m-1} available so far.
            return ham_adomian(components, pde, n, xvar).and_then([&](const auto& a_prev) -> Result<void> {
                const TimeSeries& u_prev = components.back();  // u_{m-1}

                // R_m = (u_{m-1})_t − A_{m-1}, then ħ · L^{-1}[R_m].
                return ts_dt(u_prev).and_then([&](const auto& u_prev_t) { return ts_sub(u_prev_t, a_prev); }).and_then([&](const auto& r_m) { return ts_integrate(r_m); }).and_then([&](const auto& integ) { return ts_scale(integ, hbar); }).and_then([&](const auto& scaled) -> Result<void> {

                    // u_m = χ_m u_{m-1} + ħ L^{-1}[R_m]; χ_m = 0 for m == 1, else 1.
                    TimeSeries u_m = scaled;
                    return (m >= 2 ? ts_add(u_prev, scaled).transform(assign_to(u_m)) : Result<void>{}).and_then([&] {
                        // fold u_m into the running sum
                        return ts_add(partial, u_m);
                    }).transform([&](auto grown) {
                        partial = std::move(grown);
                        components.push_back(std::move(u_m));
                    });
                });
            });
        }).and_then([&]() -> Result<Expr> { return series_to_expr(partial, tvar); });
    });
}

auto ham_reaction_diffusion(Rational diffusivity, std::vector<Rational> reaction_coeffs,
                            const Expr& u0, Rational hbar, std::size_t order,
                            std::string_view tvar, std::string_view xvar) -> Result<Expr> {
    const HamPde pde{.diffusivity = diffusivity,
               .convection = Rational{},
               .reaction_coeffs = std::move(reaction_coeffs)};
    return ham_pde_solve(pde, u0, hbar, order, tvar, xvar);
}

auto ham_burgers(Rational viscosity, const Expr& u0, Rational hbar, std::size_t order,
                 std::string_view tvar, std::string_view xvar) -> Result<Expr> {
    // u_t + u u_x = ν u_xx  =>  u_t = ν u_xx − u u_x  =>  convection coefficient = −1.
    const HamPde pde{.diffusivity = viscosity,
               .convection = Rational::from_int(-1),
               .reaction_coeffs = {}};
    return ham_pde_solve(pde, u0, hbar, order, tvar, xvar);
}

}  // namespace nimblecas
