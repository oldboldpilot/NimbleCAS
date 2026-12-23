// Exact rational solutions of the second and the fourth Painleve equation (DLMF 32.8(ii), (iv)) and the polynomials that
// they are made of: those of Yablonskii and Vorob'ev, and the generalized Hermite and Okamoto polynomials.
//
// Errors: domain_error for an index below 0, or where a family has no member; not_implemented for an index above 25 or a
// polynomial of a degree above 350.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.painleve_rational;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

export namespace nimblecas {

constexpr std::int64_t kMaxPainleveIndex = 25;
constexpr std::int64_t kMaxPainleveDegree = 350;

// Q_n of 32.8.6, monic with whole coefficients and the degree n (n + 1) / 2.
[[nodiscard]] auto yablonskii_vorobev_polynomial(std::int64_t n) -> Result<BigRationalPoly>;
// H_(m,n) of degree m n with H_(m,0) = H_(0,n) = 1, H_(1,1) = 2z and
//     2m H_(m+1,n) H_(m-1,n) = H H'' - H'^2 + 2m H^2,  2n H_(m,n+1) H_(m,n-1) = -H H'' + H'^2 + 2n H^2  for H = H_(m,n).
[[nodiscard]] auto generalized_hermite_polynomial(std::int64_t m, std::int64_t n) -> Result<BigRationalPoly>;
// Q_(m,n) of degree m^2 + n^2 + m n - m - n, divided by its leading coefficient, with Q_(0,0) = Q_(1,0) = Q_(0,1) = 1,
// Q_(1,1) = z and, up to a constant factor of the left sides,
//     Q_(m+1,n) Q_(m-1,n) = 9/2 (Q Q'' - Q'^2) + (2 z^2 + 3 (2m + n - 1)) Q^2,
//     Q_(m,n+1) Q_(m,n-1) = 9/2 (Q Q'' - Q'^2) + (2 z^2 + 3 (1 - m - 2n)) Q^2  for Q = Q_(m,n).
[[nodiscard]] auto generalized_okamoto_polynomial(std::int64_t m, std::int64_t n) -> Result<BigRationalPoly>;

// w = numerator / denominator, in lowest terms.
struct RationalPainleveSolution {
    BigRational alpha;
    BigRational beta;  // 0 for the second equation
    BigRationalPoly numerator;
    BigRationalPoly denominator;
};

// The rational solution of w'' = 2 w^3 + z w + alpha for alpha = n, of either sign (32.8.5). It is the only one.
[[nodiscard]] auto painleve2_rational(std::int64_t n) -> Result<RationalPainleveSolution>;

// The families of rational solutions of the fourth equation, for m, n >= 0, where L(f) = f' / f, H = H_(m,n) and Q = Q_(m,n):
enum class PainleveFourFamily {
    hermite_first,   // L(H_(m+1,n) / H),                alpha = 2m + n + 1,    beta = -2 n^2; n > 0
    hermite_second,  // -L(H_(m,n+1) / H),               alpha = -(m + 2n + 1), beta = -2 m^2; m > 0
    hermite_third,   // -2z + L(H_(m,n+1) / H_(m+1,n)),   alpha = n - m,         beta = -2 (m + n + 1)^2
    okamoto_first,   // -2z/3 + L(Q_(m+1,n) / Q),        alpha = 2m + n,        beta = -2 (n - 1/3)^2
    okamoto_second,  // -2z/3 - L(Q_(m,n+1) / Q),        alpha = -(m + 2n),     beta = -2 (m - 1/3)^2
    okamoto_third,   // -2z/3 + L(Q_(m,n+1) / Q_(m+1,n)), alpha = n - m,         beta = -2 (m + n + 1/3)^2
};
[[nodiscard]] auto painleve4_rational(PainleveFourFamily family, std::int64_t m, std::int64_t n) -> Result<RationalPainleveSolution>;

}  // namespace nimblecas
