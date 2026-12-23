// Isolated singularities of an expression of one complex variable: their kinds, orders and residues,
// Laurent coefficients at a point and in an annulus, and the zeros and singular points in a disc.
// @author Olumuyiwa Oluwasanmi
//
// Everything is exact. The symbol i is the imaginary unit, pi and e are constants, and every other
// symbol is a real parameter. The answers come from series whose coefficients are expressions; a
// coefficient counts as zero or as nonzero only when that is proved, and a case where neither
// is found is refused with not_implemented.
//
// Understood: + * and powers, exp ln sqrt, the circular and hyperbolic functions and atan atanh asin
// asinh acos. An exponential or a sine of something with a pole gives an essential singularity, which
// is recognised as long as the function is a sum of products of such factors.
//
// Errors of every function below:
//   domain_error      a function that is nowhere analytic (abs, conj, re, im, arg); a point that
//                     depends on z; a name z that is empty or i; what the function's own comment says
//   division_by_zero  a denominator that is identically zero
//   not_implemented   a branch point, or a point on a cut of ln, sqrt or a power; a singularity that is not
//                     isolated, like that of tan(1/z) at 0; a function not listed; a decision not reached; coefficients that grow too large

export module nimblecas.singularities;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// removable covers every point where the function is analytic or becomes so with one value.
enum class SingularityKind : std::uint8_t { removable, pole, essential };

struct Singularity {
    Expr point;
    SingularityKind kind;
    // The exponent of the first nonzero Laurent coefficient: -m for a pole of order m, m for a zero of
    // order m. 0 for an essential singularity and for the zero function.
    std::int64_t order;
    // Nothing where the residue of an essential singularity is an infinite sum.
    std::optional<Expr> residue;
};

[[nodiscard]] auto singularity_at(const Expr& f, std::string_view z, const Expr& point) -> Result<Singularity>;

// The residue. not_implemented, too, where it is an infinite sum.
[[nodiscard]] auto complex_residue(const Expr& f, std::string_view z, const Expr& point) -> Result<Expr>;
// The residue at infinity, that of -f(1/w)/w^2 at w = 0. With it the residues of a function that has
// finitely many singular points add up to 0.
[[nodiscard]] auto residue_at_infinity(const Expr& f, std::string_view z) -> Result<Expr>;

// The coefficients of (z - point)^n for n = from, ..., to of the Laurent series that holds near the point.
// domain_error unless -64 <= from <= to <= 64.
[[nodiscard]] auto laurent_coefficients(const Expr& f, std::string_view z, const Expr& point, std::int64_t from,
                                        std::int64_t to) -> Result<std::vector<Expr>>;

// The same for the series that holds in the annulus radius < |z - point| < the next singularity: the
// inner circle |z - point| = radius is crossed by no singularity (domain_error), and those inside are found
// as by isolated_singularities.
[[nodiscard]] auto annulus_coefficients(const Expr& f, std::string_view z, const Expr& point, double radius,
                                        std::int64_t from, std::int64_t to) -> Result<std::vector<Expr>>;

// Every singular point in the closed disc, removable ones included, by growing distance from the centre.
// The denominators have to be products of polynomials that can be solved exactly (degree at most 4 after
// factoring, or z^n + c), and of polynomials in exp(a z) for one a, which covers the circular and hyperbolic
// functions of a z + b. domain_error for parameters without a value or a negative or infinite radius;
// not_implemented above 1000 points.
[[nodiscard]] auto isolated_singularities(const Expr& f, std::string_view z, std::complex<double> centre, double radius)
    -> Result<std::vector<Singularity>>;

struct ComplexZero {
    Expr point;
    std::int64_t multiplicity;
};
// Every zero in the closed disc, for a function f whose numerator is of that kind. domain_error for f = 0.
[[nodiscard]] auto complex_zeros(const Expr& f, std::string_view z, std::complex<double> centre, double radius)
    -> Result<std::vector<ComplexZero>>;

}  // namespace nimblecas
