// Implementation of nimblecas.singpert.
// @author Olumuyiwa Oluwasanmi

module nimblecas.singpert;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;

namespace nimblecas {

namespace {

// An exact Rational as an Expr rational constant. A canonicalised Rational has
// denominator > 0 and no INT64_MIN operand, so Expr::rational cannot hit its
// division_by_zero branch here; its Result is still propagated honestly (Rule 32).
[[nodiscard]] auto rat_expr(const Rational& r) -> Result<Expr> {
    return Expr::rational(r.numerator(), r.denominator());
}

}  // namespace

auto matched_asymptotic(Rational a, Rational b, Rational alpha, Rational beta)
    -> Result<MatchedExpansion> {
    // Honesty boundary: only a > 0 (left boundary layer) is constructed. Rational is
    // canonicalised with denominator > 0, so the sign is exactly the numerator's; a ≤ 0
    // has no decaying inner mode exp(−aξ) under this matching and is out of scope.
    if (a.numerator() <= 0) {
        return make_error<MatchedExpansion>(MathError::domain_error);
    }

    // Exact rational combinations the expansion needs (a ≠ 0 is guaranteed above).
    auto ba = b.divide(a);  // b/a
    if (!ba) {
        return make_error<MatchedExpansion>(ba.error());
    }
    auto neg_a = a.negate();  // −a
    if (!neg_a) {
        return make_error<MatchedExpansion>(neg_a.error());
    }
    auto neg_beta = beta.negate();  // −β
    if (!neg_beta) {
        return make_error<MatchedExpansion>(neg_beta.error());
    }

    // Rational-constant Exprs.
    auto ba_e = rat_expr(*ba);
    if (!ba_e) {
        return make_error<MatchedExpansion>(ba_e.error());
    }
    auto alpha_e = rat_expr(alpha);
    if (!alpha_e) {
        return make_error<MatchedExpansion>(alpha_e.error());
    }
    auto beta_e = rat_expr(beta);
    if (!beta_e) {
        return make_error<MatchedExpansion>(beta_e.error());
    }
    auto neg_a_e = rat_expr(*neg_a);
    if (!neg_a_e) {
        return make_error<MatchedExpansion>(neg_a_e.error());
    }
    auto neg_beta_e = rat_expr(*neg_beta);
    if (!neg_beta_e) {
        return make_error<MatchedExpansion>(neg_beta_e.error());
    }

    const Expr x = Expr::symbol("x");
    const Expr eps = Expr::symbol("epsilon");
    const Expr one = Expr::integer(1);
    const Expr neg_one = Expr::integer(-1);

    // exp(b/a): the transcendental level of the boundary layer. Its argument is the
    // pure rational number b/a, kept symbolic as exp(·).
    const Expr exp_ba = Expr::apply("exp", {*ba_e});

    // Common part (overlap) A = lim_{ξ→∞} y_in = lim_{x→0} y_out = β·exp(b/a).
    const Expr common = Expr::product({*beta_e, exp_ba});

    // Inner amplitude B = α − β·exp(b/a) = α + (−β)·exp(b/a) (so y_in(0) = α).
    const Expr amplitude = Expr::sum({*alpha_e, Expr::product({*neg_beta_e, exp_ba})});

    // Boundary-layer factor exp(−a·x/ε) = exp(−a·ξ), ξ = x/ε. The symbolic engine has no
    // divide node, so division by ε is the power ε^(−1).
    const Expr layer =
        Expr::apply("exp", {Expr::product({*neg_a_e, x, Expr::power(eps, neg_one)})});

    // Outer solution y_out(x) = β·exp((b/a)(1 − x)); carries the x = 1 boundary condition.
    const Expr one_minus_x = Expr::sum({one, Expr::product({neg_one, x})});
    const Expr outer = Expr::product(
        {*beta_e, Expr::apply("exp", {Expr::product({*ba_e, one_minus_x})})});

    // Boundary-layer term B·exp(−a x/ε), shared verbatim by the inner solution and the
    // composite (in the composite the outer's A level cancels the common part exactly).
    const Expr layer_term = Expr::product({amplitude, layer});

    // Inner solution in the physical variable via ξ = x/ε, so the composite is a genuine
    // expression identity y_unif = y_out + y_in − y_common.
    const Expr inner = Expr::sum({common, layer_term});

    // Uniform composite: y_out + (y_in − y_common) with the common A level cancelled.
    const Expr composite = Expr::sum({outer, layer_term});

    return MatchedExpansion{.outer = outer, .inner = inner, .composite = composite};
}

}  // namespace nimblecas
