// Rewriting of symbolic expressions: a rational normal form (together, cancel, numerator,
// denominator, apart), collection and coefficient lists, selected expansion (powers, logs, trig,
// the real and imaginary parts), factoring of a polynomial and of the common factor of a sum,
// completing the square, simplification under assumptions, and comparison of simplified size.
// @author Olumuyiwa Oluwasanmi
//
// HONESTY (Rule 32). Every function returns the exact answer or a MathError. The rational normal
// form is exact over Q(atoms), where an atom is a symbol or an opaque subexpression (a function
// application, a non-integer or symbolic power); a function is never assumed to be anything but a
// fixed value, so x/x reduces but sin(x)/sin(x) reduces too (same atom), while sin(x)+cos(x) does
// not collapse. A computation whose polynomials exceed the multivariate gcd budget is
// not_implemented, never a wrong value. The expansions expand_log, expand_power and expand_trig
// rewrite into an EQUAL expression wherever the input is defined and every base is positive (the
// principal branch); that honesty boundary is the one `nimblecas.expr_operators::elementary_form`
// already documents. `simplify_assuming` applies only the stated kinds of assumption and leaves
// everything else untouched.

export module nimblecas.rewrite;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Rational normal form.
// ---------------------------------------------------------------------------

// The numerator and denominator of e as a single reduced fraction, each an expanded polynomial in
// the atoms of e, with their greatest common divisor divided out and a positive leading
// denominator. For an e that is not a ratio of polynomials in its atoms (a double constant, or a
// shape the gcd budget cannot handle) the result is not_implemented. division_by_zero when the
// denominator reduces to 0.
struct RationalForm {
    Expr numerator;
    Expr denominator;
};
[[nodiscard]] auto rational_form(const Expr& e) -> Result<RationalForm>;

// e written as one reduced fraction numerator/denominator. Same errors as rational_form.
[[nodiscard]] auto together(const Expr& e) -> Result<Expr>;

// e with every common factor of its numerator and denominator cancelled. Equal to together on a
// single rational expression; kept distinct for the name callers expect.
[[nodiscard]] auto cancel(const Expr& e) -> Result<Expr>;

// The numerator and the denominator of the reduced fraction, separately.
[[nodiscard]] auto numerator(const Expr& e) -> Result<Expr>;
[[nodiscard]] auto denominator(const Expr& e) -> Result<Expr>;

// How finely `apart` splits the denominator.
enum class ApartLevel : std::uint8_t {
    irreducible,  // over the irreducible factors of the denominator over Q (the default)
    real,         // irreducible, then each real quadratic factor further into its two real linear factors (with sqrt)
    complex,      // irreducible, then each quadratic factor into complex linear factors (with sqrt and the unit i)
};

// Partial-fraction decomposition of e as a rational function of `var`, the other symbols treated as
// parameters: polynomial part + sum of C(var)/factor(var)^k. At `irreducible` (the default) each
// factor is a MONIC IRREDUCIBLE polynomial over Q of degree >= 1 and deg C < deg factor -- so
// 1/(x^2-1) splits into (1/2)/(x-1) - (1/2)/(x+1) because x^2-1 is reducible, while 1/(x^2+1) stays
// (x^2+1 is irreducible over Q). At `real` a quadratic factor with a positive discriminant is split
// further into its two real linear factors, their roots written with a square root; at `complex`
// every quadratic factor is split into a conjugate pair of complex linear factors (roots with sqrt
// and the imaginary unit i). Requires the coefficients in `var` to be rational numbers (the other
// symbols must not appear in a denominator of var, nor inside a function of var); anything else is
// not_implemented, as is a factor of degree >= 3 at the `real`/`complex` levels. division_by_zero
// for a zero denominator; not_implemented when the denominator's factorization exceeds the budget.
[[nodiscard]] auto apart(const Expr& e, std::string_view var, ApartLevel level = ApartLevel::irreducible)
    -> Result<Expr>;

// ---------------------------------------------------------------------------
// Collection and coefficients.
// ---------------------------------------------------------------------------

// e collected as a polynomial in `variables`: one term coefficient * product(var_i^e_i) for each
// distinct monomial, the coefficients free of the variables. domain_error when e is not a
// polynomial in the variables, not_implemented past degree 64 or 20000 terms.
[[nodiscard]] auto collect(const Expr& e, std::span<const std::string> variables) -> Result<Expr>;

// The same, with `f` applied to each coefficient before it is multiplied back in (e.g. factor or
// simplify the coefficients). The first error from `f` is returned.
[[nodiscard]] auto collect(const Expr& e, std::span<const std::string> variables,
                           const std::function<Result<Expr>(const Expr&)>& f) -> Result<Expr>;

// The coefficients c_0, ..., c_n of e as a polynomial in `var` (c_i the coefficient of var^i, 0
// where absent); empty for e == 0. Errors as collect.
[[nodiscard]] auto coefficient_list(const Expr& e, std::string_view var) -> Result<std::vector<Expr>>;

// The coefficient of var^power in e (0 when absent). Errors as collect.
[[nodiscard]] auto coefficient(const Expr& e, std::string_view var, std::size_t power) -> Result<Expr>;

// ---------------------------------------------------------------------------
// Factoring.
// ---------------------------------------------------------------------------

// e as a product leading * product(factor_i^multiplicity_i), with each factor an irreducible
// polynomial in `var` over Q and `leading` free of var. Requires e to be a polynomial in `var`
// with rational coefficients; otherwise domain_error. not_implemented past the factorer's budget.
[[nodiscard]] auto factor_polynomial(const Expr& e, std::string_view var) -> Result<Expr>;

// The common factor of the terms of a sum pulled to the front: the rational content times the
// product of the lowest power of each atom common to every term, times the remaining sum. e that
// is not a sum is returned unchanged. not_implemented when the terms are not polynomials in their
// atoms.
[[nodiscard]] auto factor_terms(const Expr& e) -> Result<Expr>;

// ---------------------------------------------------------------------------
// Completing the square.
// ---------------------------------------------------------------------------

// a*var^2 + b*var + c written as a*(var + b/(2a))^2 + (c - b^2/(4a)); a, b, c may be expressions
// free of var. domain_error unless e has degree exactly 2 in var.
[[nodiscard]] auto complete_square(const Expr& e, std::string_view var) -> Result<Expr>;

// ---------------------------------------------------------------------------
// Selected expansion.
// ---------------------------------------------------------------------------

// log(a b) -> log a + log b, log(a^n) -> n log a, log(a/b) -> log a - log b, for ln and log. Equal
// where every argument is positive.
[[nodiscard]] auto expand_log(const Expr& e) -> Result<Expr>;

// (a b)^c -> a^c b^c, (a^b)^c -> a^(b c), and log(a^b) -> b log a. Equal where every base is
// positive (PowerExpand).
[[nodiscard]] auto expand_power(const Expr& e) -> Result<Expr>;

// The forward (expand) direction: every sin, cos, tan, cot, sec, csc, sinh, cosh, tanh, coth, sech
// and csch of a sum or an INTEGER multiple of an argument is written out, recursively and through
// every sign, as a rational expression in the sin and cos (or sinh and cosh) of the bare argument --
// so sin(3x) becomes a polynomial in sin x and cos x, cos(x+y) the angle-sum form, and sec(2x) the
// reciprocal of the expanded cos(2x). A non-integer (e.g. half-angle) multiple is left as it stands,
// since its forward expansion needs a square root with a branch choice; so are a multiple above 64
// and a sum of more than 10 arguments, whose expansion has 2^9 products. Exact for every real argument.
[[nodiscard]] auto expand_trig(const Expr& e) -> Result<Expr>;

// The way back (contract / linearise): a polynomial in sin(var) and cos(var) -- products and
// non-negative integer powers, with coefficients free of var -- is rewritten as a sum of
// coefficient * cos(k var) and coefficient * sin(k var) (k a non-negative integer), the
// product-to-sum and power-reduction identities applied throughout. So sin(var)^2 becomes
// 1/2 - cos(2 var)/2 and sin(var) cos(var) becomes sin(2 var)/2. not_implemented when the
// expression is not such a polynomial in a single circular angle (a hyperbolic function, a second
// distinct angle, or any other var-dependence). Exact for every real argument.
[[nodiscard]] auto contract_trig(const Expr& e, std::string_view var) -> Result<Expr>;

// e as re + i*im with the symbol i the imaginary unit and every other symbol real (ComplexExpand).
// The errors of nimblecas.complex_expressions::cartesian_form.
[[nodiscard]] auto expand_complex(const Expr& e) -> Result<Expr>;

// ---------------------------------------------------------------------------
// Simplification under assumptions.
// ---------------------------------------------------------------------------

enum class AssumptionKind : std::uint8_t { equal, positive, negative, nonzero };

// A fact about a symbol used when simplifying. `equal` substitutes `value` for the symbol;
// `positive`/`negative` resolve abs(symbol), sqrt(symbol^2), (symbol^2)^(1/2) and sign(symbol);
// `nonzero` lets symbol^0 and symbol/symbol fold. `value` is read only for `equal`.
struct Assumption {
    std::string symbol;
    AssumptionKind kind{AssumptionKind::positive};
    Expr value{Expr::integer(0)};
};

// e simplified under the assumptions. Only the rewrites listed for each AssumptionKind are applied;
// every other part is simplified as usual. The errors of simplify.
[[nodiscard]] auto simplify_assuming(const Expr& e, std::span<const Assumption> assumptions)
    -> Result<Expr>;

// ---------------------------------------------------------------------------
// Size.
// ---------------------------------------------------------------------------

// The number of nodes of simplify(e). The errors of simplify.
[[nodiscard]] auto simplified_size(const Expr& e) -> Result<std::size_t>;

// Whichever of a and b simplifies to the fewer nodes (a on a tie). The errors of simplify.
[[nodiscard]] auto smaller_form(const Expr& a, const Expr& b) -> Result<Expr>;

}  // namespace nimblecas
