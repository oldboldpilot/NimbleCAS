// The implementation of nimblecas.solve.
// @author Olumuyiwa Oluwasanmi

module nimblecas.solve;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.roots;
import nimblecas.symbolic;
import nimblecas.numeigen;
import nimblecas.factor;

namespace nimblecas {
namespace {

// -1 * e, used to negate an Expr without a dedicated subtraction node.
[[nodiscard]] auto neg(const Expr& e) -> Expr {
    return Expr::product({Expr::integer(-1), e});
}

// A rational as an Expr: an integer leaf when integral (cleaner trees), else a rational
// leaf. Fails only if Expr::rational rejects an int64 boundary (Rule 32).
[[nodiscard]] auto ex_rat(const Rational& r) -> Result<Expr> {
    if (r.is_integer()) {
        return Expr::integer(r.numerator());
    }
    return Expr::rational(r.numerator(), r.denominator());
}

// Constant symbolic sub-expressions reused across the closed forms.
struct Consts {
    Expr half;     // 1/2
    Expr third;    // 1/3
    Expr quarter;  // 1/4
    Expr omega;    // primitive cube root of unity (-1 + sqrt(-3)) / 2
    Expr omega2;   // its conjugate/square         (-1 - sqrt(-3)) / 2
    Expr i_unit;   // imaginary unit               sqrt(-1) = power(-1, 1/2)
};

[[nodiscard]] auto make_consts() -> Result<Consts> {
    return zip_results(Expr::rational(1, 2), Expr::rational(1, 3), Expr::rational(1, 4)).transform(unpacked([](const Expr& half, const Expr& third, const Expr& quarter) {
        const Expr negone = Expr::integer(-1);
        const Expr sqrt_m3 = Expr::power(Expr::integer(-3), half);
        return Consts{.half = half,
                      .third = third,
                      .quarter = quarter,
                      .omega = Expr::product({half, Expr::sum({negone, sqrt_m3})}),
                      .omega2 = Expr::product({half, Expr::sum({negone, neg(sqrt_m3)})}),
                      .i_unit = Expr::power(Expr::integer(-1), half)};
    }));
}

// Roots of the monic quadratic t^2 + a1 t + a0 with symbolic (Expr) coefficients, via the
// quadratic formula. Pure tree construction (no fallible arithmetic): used by Ferrari to
// solve the two quadratic factors whose coefficients are themselves radicals.
[[nodiscard]] auto symbolic_quadratic(const Expr& a1, const Expr& a0, const Consts& c)
    -> std::array<Expr, 2> {
    const Expr disc =
        Expr::sum({Expr::power(a1, Expr::integer(2)), Expr::product({Expr::integer(-4), a0})});
    const Expr sq = Expr::power(disc, c.half);
    const Expr nega1 = neg(a1);
    return {Expr::product({Expr::sum({nega1, sq}), c.half}),
            Expr::product({Expr::sum({nega1, neg(sq)}), c.half})};
}

// --- degree-directed closed forms (coefficients low-degree-first, a_k the leading one) ---

// a1 x + a0 = 0 -> {-a0/a1}. (In practice a degree-1 factor always has a rational root and
// is handled by extraction; this path is kept for completeness/robustness.)
[[nodiscard]] auto solve_linear(const Rational& a1, const Rational& a0)
    -> Result<std::vector<Expr>> {
    return (-a0.divide(a1)).and_then(ex_rat).transform([](const Expr& e) { return std::vector<Expr>{e}; });
}

// A computed rational as an Expr.
[[nodiscard]] auto as_expr(const Result<Rational>& r) -> Result<Expr> { return r.and_then(ex_rat); }

// The roots t moved back to x = t + shift.
[[nodiscard]] auto moved_by(std::vector<Expr> ts, const Rational& shift) -> Result<std::vector<Expr>> {
    if (shift.is_zero()) {
        return ts;
    }
    return ex_rat(shift).transform([&](const Expr& s) {
        for (Expr& t : ts) {
            t = Expr::sum({t, s});
        }
        return std::move(ts);
    });
}

// a x^2 + b x + c = 0. With b == 0 the roots are the clean +/- sqrt(-c/a); otherwise the
// general formula (-b +/- sqrt(b^2 - 4ac)) / (2a). A negative radicand is kept symbolically.
[[nodiscard]] auto solve_quadratic(const Rational& a, const Rational& b, const Rational& c, const Consts& consts)
    -> Result<std::vector<Expr>> {
    if (b.is_zero()) {
        return as_expr(-c.divide(a)).transform([&](const Expr& base) {
            const Expr s = Expr::power(base, consts.half);
            return std::vector<Expr>{s, neg(s)};
        });
    }
    const Rational two = Rational::from_int(2);
    const Rational four = Rational::from_int(4);
    return zip_results(as_expr(b.multiply(b) - a.multiply(c) * four), as_expr(b.negate()), as_expr(Rational::from_int(1) / a.multiply(two)))
        .transform(unpacked([&](const Expr& disc, const Expr& negb, const Expr& inv2a) {
            const Expr sq = Expr::power(disc, consts.half);
            return std::vector<Expr>{Expr::product({Expr::sum({negb, sq}), inv2a}), Expr::product({Expr::sum({negb, neg(sq)}), inv2a})};
        }));
}

// a3 x^3 + a2 x^2 + a1 x + a0 = 0 by Cardano. Depress x = t - B/3 (B = a2/a3) to
// t^3 + p t + q, solve for t, then shift back. p == 0 and q == 0 are handled directly for
// clean radicals; the general branch uses t_k = w^k C + w^{2k} v with v = -p/(3C), which
// pins the cube-root branch so C*v = -p/3 holds automatically (exact for any fixed C).
[[nodiscard]] auto solve_cubic(const Rational& a3, const Rational& a2, const Rational& a1,
                               const Rational& a0, const Consts& consts) -> Result<std::vector<Expr>> {
    using Roots = std::vector<Expr>;
    const Rational two = Rational::from_int(2);
    const Rational three = Rational::from_int(3);
    const Rational four = Rational::from_int(4);
    const Rational twentyseven = Rational::from_int(27);

    // The roots t of t^3 + p t + q.
    const auto depressed = [&](const Rational& p, const Rational& q) -> Result<Roots> {
        if (p.is_zero()) {
            // t^3 = -q  ->  t_k = cbrt(-q) * w^k.
            return as_expr(q.negate()).transform([&](const Expr& base) {
                const Expr cb = Expr::power(base, consts.third);
                return Roots{cb, Expr::product({consts.omega, cb}), Expr::product({consts.omega2, cb})};
            });
        }
        if (q.is_zero()) {
            // t^3 + p t = t (t^2 + p)  ->  t = 0, +/- sqrt(-p).
            return as_expr(p.negate()).transform([&](const Expr& negp) {
                const Expr s = Expr::power(negp, consts.half);
                return Roots{Expr::integer(0), s, neg(s)};
            });
        }
        // C = cbrt(-q/2 + sqrt(q^2/4 + p^3/27));  v = -p/3 * C^-1;  t_k = w^k C + w^{2k} v.
        return zip_results(as_expr(q.multiply(q) / four + p.multiply(p) * p / twentyseven), as_expr(-q.divide(two)), as_expr(-p.divide(three)))
            .transform(unpacked([&](const Expr& disc, const Expr& negq2, const Expr& negp3) {
                const Expr C = Expr::power(Expr::sum({negq2, Expr::power(disc, consts.half)}), consts.third);
                const Expr v = Expr::product({negp3, Expr::power(C, Expr::integer(-1))});
                return Roots{Expr::sum({C, v}),
                             Expr::sum({Expr::product({consts.omega, C}), Expr::product({consts.omega2, v})}),
                             Expr::sum({Expr::product({consts.omega2, C}), Expr::product({consts.omega, v})})};
            }));
    };

    const auto B = a2.divide(a3);
    const auto C = a1.divide(a3);
    const auto D = a0.divide(a3);
    const auto B2 = B * B;
    return zip_results(C - B2 / three,                                        // p = C - B^2/3
                       B2 * B * two / twentyseven - B * C / three + D,        // q = 2B^3/27 - BC/3 + D
                       -B / three)                                            // x = t - B/3
        .and_then(unpacked([&](const Rational& p, const Rational& q, const Rational& shift) {
            return depressed(p, q).and_then([&](Roots ts) { return moved_by(std::move(ts), shift); });
        }));
}

// a4 x^4 + ... + a0 = 0 by Ferrari. Depress x = t - B/4 (B = a3/a4) to t^4 + p t^2 + q t + r.
// q == 0 is biquadratic (t^2 solved as a quadratic; a pure t^4 = -r gives clean fourth
// roots). Otherwise pick a nonzero root y of the resolvent cubic
// y^3 + 2p y^2 + (p^2 - 4r) y - q^2 = 0 and factor into
//   (t^2 - A t + (M - B0)) (t^2 + A t + (M + B0)),  A = sqrt(y), B0 = -q/(2A), M = (p+y)/2,
// an exact identity for every root y (see the reference doc's derivation).
[[nodiscard]] auto solve_quartic(const Rational& a4, const Rational& a3, const Rational& a2,
                                 const Rational& a1, const Rational& a0, const Consts& consts)
    -> Result<std::vector<Expr>> {
    using Roots = std::vector<Expr>;
    const Rational two = Rational::from_int(2);
    const Rational three = Rational::from_int(3);
    const Rational four = Rational::from_int(4);
    const Rational eight = Rational::from_int(8);

    // t^4 + p t^2 + r.
    const auto biquadratic = [&](const Rational& p, const Rational& r) -> Result<Roots> {
        if (p.is_zero()) {
            // t^4 = -r  ->  fourth roots: u * {1, i, -1, -i}.
            return as_expr(r.negate()).transform([&](const Expr& negr) {
                const Expr u = Expr::power(negr, consts.quarter);
                return Roots{u, Expr::product({consts.i_unit, u}), neg(u),
                             Expr::product({Expr::integer(-1), consts.i_unit, u})};
            });
        }
        // t^2 = (-p +/- sqrt(p^2 - 4r))/2,  then t = +/- sqrt(t^2).
        return zip_results(as_expr(p.multiply(p) - r.multiply(four)), as_expr(p.negate())).transform(unpacked([&](const Expr& disc, const Expr& negp) {
            const Expr sq = Expr::power(disc, consts.half);
            const Expr ra = Expr::power(Expr::product({Expr::sum({negp, sq}), consts.half}), consts.half);
            const Expr rb = Expr::power(Expr::product({Expr::sum({negp, neg(sq)}), consts.half}), consts.half);
            return Roots{ra, neg(ra), rb, neg(rb)};
        }));
    };

    // General Ferrari via the resolvent cubic, whose constant term -q^2 is not zero, so y != 0.
    const auto general = [&](const Rational& p, const Rational& q, const Rational& r) -> Result<Roots> {
        const auto resolvent = zip_results(p.multiply(two), p.multiply(p) - r.multiply(four), -q.multiply(q));
        return resolvent.and_then(unpacked([&](const Rational& c2, const Rational& c1, const Rational& c0) {
            return zip_results(solve_cubic(Rational::from_int(1), c2, c1, c0, consts), as_expr(-q.divide(two)), as_expr(p.divide(two)));
        })).transform(unpacked([&](const Roots& cubic, const Expr& negq_2, const Expr& p_2) {
            const Expr& y = cubic.front();
            const Expr A = Expr::power(y, consts.half);
            const Expr B0 = Expr::product({negq_2, Expr::power(A, Expr::integer(-1))});  // -q/(2A)
            const Expr M = Expr::sum({p_2, Expr::product({consts.half, y})});            // (p+y)/2
            const auto [t1, t2] = symbolic_quadratic(neg(A), Expr::sum({M, neg(B0)}), consts);
            const auto [t3, t4] = symbolic_quadratic(A, Expr::sum({M, B0}), consts);
            return Roots{t1, t2, t3, t4};
        }));
    };

    const auto B = a3.divide(a4);
    const auto C = a2.divide(a4);
    const auto D = a1.divide(a4);
    const auto E = a0.divide(a4);
    const auto B2 = B * B;
    return zip_results(C - B2 * three / eight,                                 // p = C - 3B^2/8
                       D - B * C / two + B2 * B / eight,                       // q = D - BC/2 + B^3/8
                       E - B * D / four + B2 * C / Rational::from_int(16) -
                           B2 * B2 * three / Rational::from_int(256),          // r = E - BD/4 + B^2 C/16 - 3B^4/256
                       -B / four)                                              // x = t - B/4
        .and_then(unpacked([&](const Rational& p, const Rational& q, const Rational& r, const Rational& shift) {
            return (q.is_zero() ? biquadratic(p, r) : general(p, q, r)).and_then([&](Roots ts) { return moved_by(std::move(ts), shift); });
        }));
}

// Roots of the factor left after rational-root extraction, dispatched on its degree.
[[nodiscard]] auto solve_remaining(const RationalPoly& w, const Consts& consts) -> Result<std::vector<Expr>> {
    switch (w.degree()) {
        case 1:
            return solve_linear(w.coefficient(1), w.coefficient(0));
        case 2:
            return solve_quadratic(w.coefficient(2), w.coefficient(1), w.coefficient(0), consts);
        case 3:
            return solve_cubic(w.coefficient(3), w.coefficient(2), w.coefficient(1),
                               w.coefficient(0), consts);
        case 4:
            return solve_quartic(w.coefficient(4), w.coefficient(3), w.coefficient(2),
                                 w.coefficient(1), w.coefficient(0), consts);
        default:
            return make_error<std::vector<Expr>>(MathError::not_implemented);
    }
}

// The approximate roots of an irreducible factor of degree >= 5. A near-real eigenvalue
// (|imag| < tol) becomes a real leaf; otherwise re + im*i (i = power(-1, 1/2)).
[[nodiscard]] auto numeric_roots(const RationalPoly& factor, double tol, std::size_t max_iter, const Consts& consts)
    -> Result<std::vector<Expr>> {
    return companion_eigenvalues(factor, tol, max_iter).transform([&](const auto& eigenvalues) {
        return eigenvalues | std::views::transform([&](const std::complex<double>& z) {
                   return std::abs(z.imag()) < tol
                              ? Expr::real(z.real())
                              : Expr::sum({Expr::real(z.real()),
                                           Expr::product({Expr::real(z.imag()), consts.i_unit})});
               }) |
               std::ranges::to<std::vector>();
    });
}

}  // namespace

auto solve_poly(const RationalPoly& p, double tol, std::size_t max_iter)
    -> Result<std::vector<Root>> {
    // Every value is a root of zero; no iteration converges to a tolerance that is not positive.
    if (p.is_zero() || !(tol > 0.0) || !std::isfinite(tol)) {
        return make_error<std::vector<Root>>(MathError::domain_error);
    }
    max_iter = std::min(max_iter, kMaxSolveIterations);
    std::vector<Root> roots;
    if (p.degree() == 0) {
        return roots;  // nonzero constant: no roots
    }

    // Peel off the rational roots (exact), deflating (x - r) with multiplicity.
    const Rational one = Rational::from_int(1);
    RationalPoly work = p;
    const auto peel = [&](const auto& found) {
        const auto& [r, mult] = found;
        return zip_results(ex_rat(r), r.negate()).and_then(unpacked([&](const Expr& value, const Rational& negr) {
            roots.push_back(
                Root{.value = value, .exact = true, .multiplicity = static_cast<std::uint64_t>(mult)});
            const RationalPoly factor = RationalPoly::from_coeffs({negr, one});  // x - r
            return try_for_each(std::views::iota(std::int64_t{0}, mult), [&](std::int64_t) {
                return work.divide(factor).transform([&](RationalDivMod dm) { work = std::move(dm.quotient); });
            });
        }));
    };

    // Factor the remaining (rational-root-free) polynomial into irreducibles over Q. This is
    // the richer pre-factoring: a REDUCIBLE high-degree factor (e.g. (x^2-2)(x^3-2), which has
    // no rational roots yet exact radicals) is split, and each irreducible piece of degree <= 4
    // is solved EXACTLY by radicals; only a genuinely irreducible degree >= 5 factor falls
    // through to numeric companion-matrix eigenvalues. If factorisation gives up (its
    // divisor-tuple budget is exhausted -> not_implemented), fall back to a degree-directed
    // dispatch on the whole remainder so a result is still produced.
    using Factors = std::vector<std::pair<RationalPoly, std::int64_t>>;
    const auto split = [&] {
        return factor_over_Q_int64(work).or_else([&](MathError e) {
            return e == MathError::not_implemented ? Result<Factors>{Factors{{work, 1}}} : make_error<Factors>(e);
        });
    };
    const auto solve_factor = [&](const RationalPoly& factor, std::int64_t mult, const Consts& consts) -> Result<void> {
        if (factor.degree() <= 0) {
            return {};  // a constant factor contributes no roots
        }
        const bool exact = factor.degree() <= 4;
        return (exact ? solve_remaining(factor, consts) : numeric_roots(factor, tol, max_iter, consts)).transform([&](const std::vector<Expr>& values) {
            for (std::int64_t k = 0; k < mult; ++k) {
                for (const Expr& e : values) {
                    roots.push_back(Root{.value = e, .exact = exact, .multiplicity = std::nullopt});
                }
            }
        });
    };
    return rational_roots(p).and_then([&](const auto& found) { return try_for_each(found, peel); }).and_then([&]() -> Result<void> {
        if (work.degree() <= 0) {  // fully split into rational roots
            return {};
        }
        return zip_results(make_consts(), split()).and_then(unpacked([&](const Consts& consts, const Factors& factors) {
            return try_for_each(factors, [&](const auto& piece) { return solve_factor(piece.first, piece.second, consts); });
        }));
    }).transform([&] { return std::move(roots); });
}

}  // namespace nimblecas
