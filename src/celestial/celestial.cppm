// NimbleCAS celestial mechanics and astrodynamics, symbolically.
// @author Olumuyiwa Oluwasanmi
//
// This module COMPOSES the existing engine; it does not reimplement it. Truncated series
// are PowerSeries (nimblecas.powerseries); identities are decided by expand::is_zero_modulo
// and mechanics' brackets; irrational constants are exact real algebraic numbers from
// roots' Sturm isolation and algnum's NumberField; stability verdicts come from
// nimblecas.dynamics; determinants from nimblecas.tensor; matrix exponentials from
// nimblecas.matexp; closed forms export through nimblecas.latex (to_latex / to_cpp).
//
// HONESTY (Rule 32). Every result says which of three kinds it is:
//   * EXACT closed form       -- an Expr equal to the quantity (e.g. the CW state-transition
//                                matrix, L4/L5, the Jacobi integral, Delta-v formulas);
//   * EXACT PER TERM, TRUNCATED -- a series whose every retained coefficient is an exact
//                                rational and whose omitted tail is stated (the Kepler
//                                e-series through e^N, f and g through t^N, Stumpff through
//                                z^N);
//   * EXACT ALGEBRAIC NUMBER  -- an irreducible polynomial over Q and an isolating interval
//                                with rational endpoints (never a decimal).
// Floating point appears only in clearly named numeric helpers (evaluate, the remainder
// bound), and those say so.

export module nimblecas.celestial;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.diff;
import nimblecas.ratpoly;
import nimblecas.powerseries;
import nimblecas.vectorcalc;

export namespace nimblecas::celestial {

// ===========================================================================
// 1. Kepler-equation series (Lagrange inversion through Bessel coefficients).
// ===========================================================================

// sin(k M) or cos(k M) harmonics.
enum class Harmonic : std::uint8_t { sine, cosine };

// One term c * e^power * trig(harmonic * M), c an exact rational.
struct FourierTerm {
    std::size_t power{};
    std::size_t harmonic{};
    Rational coefficient;
};

// A finite eccentricity-Fourier series  Σ c_{p,k} e^p trig(k M), truncated after e^order:
// every retained coefficient is EXACT, and the omitted tail is O(e^(order+1)). The full
// e-power series converges uniformly in M exactly for e below the Laplace limit
// 0.6627434193... (the root of x exp(sqrt(1+x^2)) = 1 + sqrt(1+x^2)).
class EccentricitySeries {
public:
    EccentricitySeries(Harmonic kind, std::size_t order, std::vector<FourierTerm> terms)
        : kind_(kind), order_(order), terms_(std::move(terms)) {}

    [[nodiscard]] auto kind() const noexcept -> Harmonic { return kind_; }
    [[nodiscard]] auto order() const noexcept -> std::size_t { return order_; }
    [[nodiscard]] auto terms() const noexcept -> std::span<const FourierTerm> { return terms_; }
    // The exact coefficient of e^power trig(harmonic M) (0 when absent).
    [[nodiscard]] auto coefficient(std::size_t power, std::size_t harmonic) const -> Rational;
    // The truncated sum as an Expr in the given symbols (sin/cos applications).
    [[nodiscard]] auto to_expr(std::string_view e = "e", std::string_view M = "M") const
        -> Expr;
    // NUMERIC: the truncated sum evaluated in double (for cross-checks only).
    [[nodiscard]] auto evaluate(double e, double M) const -> double;

private:
    Harmonic kind_;
    std::size_t order_;
    std::vector<FourierTerm> terms_;
};

// J_n(s e) as an exact power series in e through e^order (order + 1 coefficients):
// J_n(x) = Σ_m (-1)^m (x/2)^(n+2m) / (m! (n+m)!), and J_{-n} = (-1)^n J_n.
[[nodiscard]] auto bessel_j_series(std::int64_t n, std::int64_t s, std::size_t order)
    -> Result<PowerSeries>;

// E - M = Σ_{s>=1} (2/s) J_s(s e) sin(s M)  (Lagrange's inversion of E - e sin E = M).
[[nodiscard]] auto eccentric_anomaly_series(std::size_t order) -> Result<EccentricitySeries>;

// The equation of the centre ν - M = 2 Σ_s (1/s) [J_s(se) + Σ_{p>=1} β^p (J_{s-p}(se) +
// J_{s+p}(se))] sin(sM), with β = (1 - sqrt(1-e^2))/e computed as an exact PowerSeries.
[[nodiscard]] auto equation_of_centre_series(std::size_t order) -> Result<EccentricitySeries>;

// r/a = 1 + e^2/2 - 2 Σ_s (1/s^2) e d/de[J_s(s e)] cos(s M).
[[nodiscard]] auto radius_series(std::size_t order) -> Result<EccentricitySeries>;

// a/r = 1 + 2 Σ_s J_s(s e) cos(s M).
[[nodiscard]] auto inverse_radius_series(std::size_t order) -> Result<EccentricitySeries>;

// NUMERIC: an upper bound on |(E - M) - S_order(e, M)| for every real M, evaluated in double
// from the exact formula
//   Σ_{s<=N} (2/s) T_s(e)  +  (2/(N+1)) q^(N+1) / (1 - q),   q = e exp(sqrt(1-e^2))/(1+sqrt(1-e^2)),
// where T_s is the first omitted term of J_s(s e) (an alternating tail whose terms decrease --
// the premise is checked, not_implemented if it fails at this order) and the second part
// bounds every omitted harmonic by Kapteyn's |J_s(s e)| <= q^s. Valid for 0 <= e < 1
// (domain_error otherwise). The e-power series itself converges uniformly in M only below
// the Laplace limit e = 0.6627434193...; past it the bound is still true but grows with N.
[[nodiscard]] auto eccentric_anomaly_remainder_bound(std::size_t order, double e)
    -> Result<double>;

// ===========================================================================
// 2. Lagrange f and g series; Stumpff functions.
// ===========================================================================

// f(t) = Σ F_n t^n / n!, g(t) = Σ G_n t^n / n! through t^order, with F_n, G_n EXACT
// polynomials in the symbols u = μ/r0^3, p = (r0·v0)/r0^2, q = v0^2/r0^2 - u. Built from
// F_0 = 1, G_0 = 0, F_{n+1} = D F_n - u G_n, G_{n+1} = F_n + D G_n, where D is the time
// derivation du/dt = -3up, dp/dt = q - 2p^2, dq/dt = -p(u + 2q).
struct FGSeries {
    std::size_t order{};
    std::vector<Expr> F;  // F_0..F_order
    std::vector<Expr> G;  // G_0..G_order
    // Σ F_n t^n/n! and Σ G_n t^n/n! as Exprs in t.
    [[nodiscard]] auto f(std::string_view t = "t") const -> Result<Expr>;
    [[nodiscard]] auto g(std::string_view t = "t") const -> Result<Expr>;
};
[[nodiscard]] auto fg_series(std::size_t order) -> Result<FGSeries>;

// The Stumpff function c_k(z) = Σ_j (-z)^j / (2j + k)! as an exact PowerSeries through z^order.
// C(z) = c_2(z), S(z) = c_3(z).
[[nodiscard]] auto stumpff_series(std::size_t k, std::size_t order) -> Result<PowerSeries>;

// Closed forms for z > 0 (elliptic):  C = (1 - cos sqrt z)/z,  S = (sqrt z - sin sqrt z)/z^(3/2);
// for z < 0 (hyperbolic, w = -z):     C = (cosh sqrt w - 1)/w,  S = (sinh sqrt w - sqrt w)/w^(3/2).
enum class StumpffBranch : std::uint8_t { elliptic, hyperbolic };
[[nodiscard]] auto stumpff_c(const Expr& z, StumpffBranch branch) -> Expr;
[[nodiscard]] auto stumpff_s(const Expr& z, StumpffBranch branch) -> Expr;

}  // namespace nimblecas::celestial

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas::celestial {
namespace {

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d = 1) -> Result<Rational> {
    return Rational::make(n, d);
}

[[nodiscard]] auto factorial(std::int64_t n) -> Result<Rational> {
    Rational acc = Rational::from_int(1);
    for (std::int64_t k = 2; k <= n; ++k) {
        auto next = acc.multiply(Rational::from_int(k));
        if (!next) {
            return next;
        }
        acc = *next;
    }
    return acc;
}

[[nodiscard]] auto rpow(const Rational& b, std::int64_t e) -> Result<Rational> {
    Rational acc = Rational::from_int(1);
    for (std::int64_t k = 0; k < e; ++k) {
        auto next = acc.multiply(b);
        if (!next) {
            return next;
        }
        acc = *next;
    }
    return acc;
}

[[nodiscard]] auto as_expr(const Rational& r) -> Expr {
    if (r.denominator() == 1) {
        return Expr::integer(r.numerator());
    }
    return Expr::rational(r.numerator(), r.denominator()).value();  // canonical, den != 0
}

// Accumulates c into the (power, harmonic) slot.
class TermTable {
public:
    auto add(std::size_t power, std::size_t harmonic, const Rational& c) -> Result<bool> {
        if (c.is_zero()) {
            return true;
        }
        const auto it = std::ranges::find_if(terms_, [&](const FourierTerm& t) {
            return t.power == power && t.harmonic == harmonic;
        });
        if (it == terms_.end()) {
            terms_.push_back({power, harmonic, c});
            return true;
        }
        auto sum = it->coefficient.add(c);
        if (!sum) {
            return make_error<bool>(sum.error());
        }
        it->coefficient = *sum;
        return true;
    }
    [[nodiscard]] auto finish(Harmonic kind, std::size_t order) && -> EccentricitySeries {
        std::erase_if(terms_, [](const FourierTerm& t) { return t.coefficient.is_zero(); });
        std::ranges::sort(terms_, [](const FourierTerm& a, const FourierTerm& b) {
            return std::pair{a.power, a.harmonic} < std::pair{b.power, b.harmonic};
        });
        return EccentricitySeries(kind, order, std::move(terms_));
    }

private:
    std::vector<FourierTerm> terms_;
};

// β = (1 - sqrt(1 - e^2))/e through e^order, via sqrt(1 - e^2) = exp(log(1 - e^2)/2).
[[nodiscard]] auto beta_series(std::size_t order) -> Result<PowerSeries> {
    const std::size_t n = order + 2;
    std::vector<Rational> c(n, Rational::from_int(0));
    c[0] = Rational::from_int(1);
    c[2] = Rational::from_int(-1);
    auto one_minus = PowerSeries::from_coeffs(std::move(c), n);
    if (!one_minus) {
        return one_minus;
    }
    auto lg = one_minus->log();
    if (!lg) {
        return lg;
    }
    auto half = lg->scale(rat(1, 2).value());
    if (!half) {
        return half;
    }
    auto root = half->exp();
    if (!root) {
        return root;
    }
    // (1 - root)/e: drop the constant (which is 1 - 1 = 0) and shift down by one power.
    std::vector<Rational> b;
    for (std::size_t k = 0; k <= order; ++k) {
        auto v = root->coefficient(k + 1).negate();
        if (!v) {
            return make_error<PowerSeries>(v.error());
        }
        b.push_back(*v);
    }
    return PowerSeries::from_coeffs(std::move(b), order + 1);
}

}  // namespace

// ---------------------------------------------------------------------------
// EccentricitySeries
// ---------------------------------------------------------------------------
auto EccentricitySeries::coefficient(std::size_t power, std::size_t harmonic) const
    -> Rational {
    const auto it = std::ranges::find_if(terms_, [&](const FourierTerm& t) {
        return t.power == power && t.harmonic == harmonic;
    });
    return it == terms_.end() ? Rational::from_int(0) : it->coefficient;
}

auto EccentricitySeries::to_expr(std::string_view e, std::string_view M) const -> Expr {
    std::vector<Expr> sum;
    sum.reserve(terms_.size());
    const Expr ee = Expr::symbol(std::string(e));
    const Expr mm = Expr::symbol(std::string(M));
    for (const FourierTerm& t : terms_) {
        std::vector<Expr> f{as_expr(t.coefficient)};
        if (t.power > 0) {
            f.push_back(Expr::power(ee, Expr::integer(static_cast<std::int64_t>(t.power))));
        }
        const Expr angle = t.harmonic == 1
                               ? mm
                               : Expr::product({Expr::integer(static_cast<std::int64_t>(t.harmonic)), mm});
        if (kind_ == Harmonic::sine) {
            f.push_back(Expr::apply("sin", {angle}));
        } else if (t.harmonic > 0) {
            f.push_back(Expr::apply("cos", {angle}));
        }
        sum.push_back(Expr::product(std::move(f)));
    }
    if (sum.empty()) {
        return Expr::integer(0);
    }
    auto s = simplify(Expr::sum(std::move(sum)));
    return s ? *s : Expr::integer(0);  // simplify of exact rational monomials cannot fail
}

auto EccentricitySeries::evaluate(double e, double M) const -> double {
    double acc = 0.0;
    for (const FourierTerm& t : terms_) {
        const double c = static_cast<double>(t.coefficient.numerator()) /
                         static_cast<double>(t.coefficient.denominator());
        const double h = static_cast<double>(t.harmonic) * M;
        acc += c * std::pow(e, static_cast<double>(t.power)) *
               (kind_ == Harmonic::sine ? std::sin(h) : std::cos(h));
    }
    return acc;
}

// ---------------------------------------------------------------------------
// Bessel coefficients and the Kepler series
// ---------------------------------------------------------------------------
auto bessel_j_series(std::int64_t n, std::int64_t s, std::size_t order) -> Result<PowerSeries> {
    const bool odd_negative = n < 0 && (-n) % 2 == 1;
    const std::int64_t nn = n < 0 ? -n : n;
    std::vector<Rational> c(order + 1, Rational::from_int(0));
    auto half_s = rat(s, 2);
    if (!half_s) {
        return make_error<PowerSeries>(half_s.error());
    }
    for (std::int64_t m = 0; nn + 2 * m <= static_cast<std::int64_t>(order); ++m) {
        auto num = rpow(*half_s, nn + 2 * m);
        auto fm = factorial(m);
        auto fnm = factorial(nn + m);
        if (!num || !fm || !fnm) {
            return make_error<PowerSeries>(!num ? num.error() : !fm ? fm.error() : fnm.error());
        }
        auto den = fm->multiply(*fnm);
        if (!den) {
            return make_error<PowerSeries>(den.error());
        }
        auto term = num->divide(*den);
        if (!term) {
            return make_error<PowerSeries>(term.error());
        }
        const bool negative = (m % 2 == 1) != odd_negative;
        if (negative) {
            auto t = term->negate();
            if (!t) {
                return make_error<PowerSeries>(t.error());
            }
            term = t;
        }
        c[static_cast<std::size_t>(nn + 2 * m)] = *term;
    }
    return PowerSeries::from_coeffs(std::move(c), order + 1);
}

auto eccentric_anomaly_series(std::size_t order) -> Result<EccentricitySeries> {
    TermTable table;
    for (std::size_t s = 1; s <= order; ++s) {
        const auto si = static_cast<std::int64_t>(s);
        auto J = bessel_j_series(si, si, order);
        if (!J) {
            return make_error<EccentricitySeries>(J.error());
        }
        for (std::size_t p = 0; p <= order; ++p) {
            auto c = J->coefficient(p).multiply(rat(2, si).value());
            if (!c) {
                return make_error<EccentricitySeries>(c.error());
            }
            if (auto ok = table.add(p, s, *c); !ok) {
                return make_error<EccentricitySeries>(ok.error());
            }
        }
    }
    return std::move(table).finish(Harmonic::sine, order);
}

auto equation_of_centre_series(std::size_t order) -> Result<EccentricitySeries> {
    auto beta = beta_series(order);
    if (!beta) {
        return make_error<EccentricitySeries>(beta.error());
    }
    TermTable table;
    for (std::size_t s = 1; s <= order; ++s) {
        const auto si = static_cast<std::int64_t>(s);
        auto acc = bessel_j_series(si, si, order);
        if (!acc) {
            return make_error<EccentricitySeries>(acc.error());
        }
        auto bp = PowerSeries::one(order + 1);
        if (!bp) {
            return make_error<EccentricitySeries>(bp.error());
        }
        for (std::size_t p = 1; p <= order; ++p) {
            const auto pi = static_cast<std::int64_t>(p);
            auto next = bp->multiply(*beta);
            if (!next) {
                return make_error<EccentricitySeries>(next.error());
            }
            bp = next;
            auto lo = bessel_j_series(si - pi, si, order);
            auto hi = bessel_j_series(si + pi, si, order);
            if (!lo || !hi) {
                return make_error<EccentricitySeries>(!lo ? lo.error() : hi.error());
            }
            auto inner = lo->add(*hi);
            if (!inner) {
                return make_error<EccentricitySeries>(inner.error());
            }
            auto term = bp->multiply(*inner);
            if (!term) {
                return make_error<EccentricitySeries>(term.error());
            }
            auto sum = acc->add(*term);
            if (!sum) {
                return make_error<EccentricitySeries>(sum.error());
            }
            acc = sum;
        }
        for (std::size_t p = 0; p <= order; ++p) {
            auto c = acc->coefficient(p).multiply(rat(2, si).value());
            if (!c) {
                return make_error<EccentricitySeries>(c.error());
            }
            if (auto ok = table.add(p, s, *c); !ok) {
                return make_error<EccentricitySeries>(ok.error());
            }
        }
    }
    return std::move(table).finish(Harmonic::sine, order);
}

auto radius_series(std::size_t order) -> Result<EccentricitySeries> {
    TermTable table;
    (void)table.add(0, 0, Rational::from_int(1));
    if (order >= 2) {
        (void)table.add(2, 0, rat(1, 2).value());
    }
    for (std::size_t s = 1; s <= order; ++s) {
        const auto si = static_cast<std::int64_t>(s);
        auto J = bessel_j_series(si, si, order);
        if (!J) {
            return make_error<EccentricitySeries>(J.error());
        }
        // e d/de J_s(se) has coefficient p c_p at e^p; times -2/s^2.
        auto scale = rat(-2, si * si);
        if (!scale) {
            return make_error<EccentricitySeries>(scale.error());
        }
        for (std::size_t p = 1; p <= order; ++p) {
            auto c = J->coefficient(p)
                         .multiply(Rational::from_int(static_cast<std::int64_t>(p)))
                         .and_then([&](const Rational& v) { return v.multiply(*scale); });
            if (!c) {
                return make_error<EccentricitySeries>(c.error());
            }
            if (auto ok = table.add(p, s, *c); !ok) {
                return make_error<EccentricitySeries>(ok.error());
            }
        }
    }
    return std::move(table).finish(Harmonic::cosine, order);
}

auto inverse_radius_series(std::size_t order) -> Result<EccentricitySeries> {
    TermTable table;
    (void)table.add(0, 0, Rational::from_int(1));
    for (std::size_t s = 1; s <= order; ++s) {
        const auto si = static_cast<std::int64_t>(s);
        auto J = bessel_j_series(si, si, order);
        if (!J) {
            return make_error<EccentricitySeries>(J.error());
        }
        for (std::size_t p = 0; p <= order; ++p) {
            auto c = J->coefficient(p).multiply(Rational::from_int(2));
            if (!c) {
                return make_error<EccentricitySeries>(c.error());
            }
            if (auto ok = table.add(p, s, *c); !ok) {
                return make_error<EccentricitySeries>(ok.error());
            }
        }
    }
    return std::move(table).finish(Harmonic::cosine, order);
}

auto eccentric_anomaly_remainder_bound(std::size_t order, double e) -> Result<double> {
    if (!(e >= 0.0) || order == 0) {
        return make_error<double>(MathError::domain_error);
    }
    const double w = std::sqrt(1.0 - e * e);
    const double q = e * std::exp(w) / (1.0 + w);
    if (!(e < 1.0) || !(q < 1.0)) {
        return make_error<double>(MathError::domain_error);  // e >= 1: not an ellipse
    }
    const auto N = static_cast<std::int64_t>(order);
    double bound = 0.0;
    for (std::int64_t s = 1; s <= N; ++s) {
        // First omitted Bessel term: smallest m with s + 2m > N.
        const std::int64_t m = (N - s) / 2 + 1;
        const double x = static_cast<double>(s) * e / 2.0;
        // Alternating tail with decreasing terms needs ratio x^2/((m+1)(s+m+1)) < 1 from m on.
        if (!(x * x < static_cast<double>((m + 1) * (s + m + 1)))) {
            return make_error<double>(MathError::not_implemented);
        }
        const double term =
            std::exp(static_cast<double>(s + 2 * m) * std::log(x) - std::lgamma(m + 1.0) -
                     std::lgamma(static_cast<double>(s + m) + 1.0));
        bound += 2.0 / static_cast<double>(s) * (x > 0.0 ? term : 0.0);
    }
    bound += 2.0 / static_cast<double>(N + 1) * std::pow(q, static_cast<double>(N + 1)) / (1.0 - q);
    return bound;
}

// ---------------------------------------------------------------------------
// f and g series; Stumpff functions
// ---------------------------------------------------------------------------
auto FGSeries::f(std::string_view t) const -> Result<Expr> {
    std::vector<Expr> terms;
    for (std::size_t n = 0; n < F.size(); ++n) {
        auto fact = factorial(static_cast<std::int64_t>(n));
        if (!fact) {
            return make_error<Expr>(fact.error());
        }
        terms.push_back(Expr::product(
            {F[n], Expr::power(Expr::symbol(std::string(t)), Expr::integer(static_cast<std::int64_t>(n))),
             Expr::power(as_expr(*fact), Expr::integer(-1))}));
    }
    return expand(Expr::sum(std::move(terms)));
}

auto FGSeries::g(std::string_view t) const -> Result<Expr> {
    std::vector<Expr> terms;
    for (std::size_t n = 0; n < G.size(); ++n) {
        auto fact = factorial(static_cast<std::int64_t>(n));
        if (!fact) {
            return make_error<Expr>(fact.error());
        }
        terms.push_back(Expr::product(
            {G[n], Expr::power(Expr::symbol(std::string(t)), Expr::integer(static_cast<std::int64_t>(n))),
             Expr::power(as_expr(*fact), Expr::integer(-1))}));
    }
    return expand(Expr::sum(std::move(terms)));
}

auto fg_series(std::size_t order) -> Result<FGSeries> {
    const Expr u = Expr::symbol("u");
    const Expr p = Expr::symbol("p");
    const Expr q = Expr::symbol("q");
    const std::vector<std::string> vars{"u", "p", "q"};
    // The time derivation of the invariants along the two-body flow.
    const ExprVector field{
        Expr::product({Expr::integer(-3), u, p}),
        Expr::sum({q, Expr::product({Expr::integer(-2), Expr::power(p, Expr::integer(2))})}),
        Expr::product({Expr::integer(-1), p, Expr::sum({u, Expr::product({Expr::integer(2), q})})})};
    FGSeries out{.order = order, .F = {Expr::integer(1)}, .G = {Expr::integer(0)}};
    for (std::size_t n = 0; n < order; ++n) {
        auto dF = directional_derivative(out.F[n], vars, field);
        auto dG = directional_derivative(out.G[n], vars, field);
        if (!dF || !dG) {
            return make_error<FGSeries>(!dF ? dF.error() : dG.error());
        }
        auto Fn = expand(Expr::sum({*dF, Expr::product({Expr::integer(-1), u, out.G[n]})}));
        auto Gn = expand(Expr::sum({out.F[n], *dG}));
        if (!Fn || !Gn) {
            return make_error<FGSeries>(!Fn ? Fn.error() : Gn.error());
        }
        out.F.push_back(std::move(*Fn));
        out.G.push_back(std::move(*Gn));
    }
    return out;
}

auto stumpff_series(std::size_t k, std::size_t order) -> Result<PowerSeries> {
    std::vector<Rational> c;
    for (std::size_t j = 0; j <= order; ++j) {
        auto f = factorial(static_cast<std::int64_t>(2 * j + k));
        if (!f) {
            return make_error<PowerSeries>(f.error());
        }
        auto v = Rational::from_int(j % 2 == 0 ? 1 : -1).divide(*f);
        if (!v) {
            return make_error<PowerSeries>(v.error());
        }
        c.push_back(*v);
    }
    return PowerSeries::from_coeffs(std::move(c), order + 1);
}

auto stumpff_c(const Expr& z, StumpffBranch branch) -> Expr {
    const Expr half = Expr::rational(1, 2).value();
    if (branch == StumpffBranch::elliptic) {
        // (1 - cos sqrt z) / z
        return Expr::product(
            {Expr::sum({Expr::integer(1),
                        Expr::product({Expr::integer(-1), Expr::apply("cos", {Expr::power(z, half)})})}),
             Expr::power(z, Expr::integer(-1))});
    }
    const Expr w = Expr::product({Expr::integer(-1), z});
    // (cosh sqrt w - 1) / w
    return Expr::product({Expr::sum({Expr::apply("cosh", {Expr::power(w, half)}), Expr::integer(-1)}),
                          Expr::power(w, Expr::integer(-1))});
}

auto stumpff_s(const Expr& z, StumpffBranch branch) -> Expr {
    const Expr half = Expr::rational(1, 2).value();
    const Expr m32 = Expr::rational(-3, 2).value();
    if (branch == StumpffBranch::elliptic) {
        // (sqrt z - sin sqrt z) / z^(3/2)
        return Expr::product(
            {Expr::sum({Expr::power(z, half),
                        Expr::product({Expr::integer(-1), Expr::apply("sin", {Expr::power(z, half)})})}),
             Expr::power(z, m32)});
    }
    const Expr w = Expr::product({Expr::integer(-1), z});
    // (sinh sqrt w - sqrt w) / w^(3/2)
    return Expr::product(
        {Expr::sum({Expr::apply("sinh", {Expr::power(w, half)}),
                    Expr::product({Expr::integer(-1), Expr::power(w, half)})}),
         Expr::power(w, m32)});
}

}  // namespace nimblecas::celestial
