// Coupling of angular momenta: Clebsch-Gordan coefficients, the 3j, 6j and 9j symbols of Wigner,
// and rotation matrices.
// @author Olumuyiwa Oluwasanmi
//
// Angular momenta and projections are integers or half integers, given as Rational. Phases are those
// of Condon and Shortley; the symbols are as in DLMF chapter 34.
//
// domain_error: an argument that is not a multiple of 1/2, a negative j, |m| > j, or j - m not an
// integer. A selection rule that is not met is no error: the coefficient is 0. overflow: a j above
// the limit that is stated.

export module nimblecas.angular_momentum;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.bigrational;

export namespace nimblecas {

// An exact number of the form sign * sqrt(square). All coupling coefficients have this form.
class SignedRoot {
public:
    SignedRoot() = default;  // 0
    // coefficient * sqrt(radicand); domain_error for a negative radicand.
    [[nodiscard]] static auto make(const BigRational& coefficient, const BigRational& radicand) -> Result<SignedRoot>;
    [[nodiscard]] auto sign() const noexcept -> int { return sign_; }
    [[nodiscard]] auto square() const noexcept -> const BigRational& { return square_; }
    [[nodiscard]] auto multiply(const SignedRoot& o) const -> SignedRoot;
    // Within a few units in the last place; 0 when the square is below the range of double.
    [[nodiscard]] auto to_double() const -> double;
    // Such as "-sqrt(2/35)".
    [[nodiscard]] auto to_string() const -> std::string;
    [[nodiscard]] auto operator==(const SignedRoot& o) const -> bool = default;

private:
    int sign_ = 0;
    BigRational square_;
};

// The 3j symbol (j1 j2 j3; m1 m2 m3). j up to 200.
[[nodiscard]] auto wigner_3j(const Rational& j1, const Rational& j2, const Rational& j3, const Rational& m1,
                             const Rational& m2, const Rational& m3) -> Result<SignedRoot>;

// <j1 m1 j2 m2 | j m>. j up to 200.
[[nodiscard]] auto clebsch_gordan(const Rational& j1, const Rational& m1, const Rational& j2, const Rational& m2,
                                  const Rational& j, const Rational& m) -> Result<SignedRoot>;

// The 6j symbol {j1 j2 j3; l1 l2 l3}. j up to 200.
[[nodiscard]] auto wigner_6j(const Rational& j1, const Rational& j2, const Rational& j3, const Rational& l1,
                             const Rational& l2, const Rational& l3) -> Result<SignedRoot>;

// Racah's W(a b c d; e f) = (-1)^(a+b+c+d) {a b e; d c f}.
[[nodiscard]] auto racah_w(const Rational& a, const Rational& b, const Rational& c, const Rational& d,
                           const Rational& e, const Rational& f) -> Result<SignedRoot>;

// The 9j symbol, by rows. domain_error unless there are nine entries. j up to 50.
[[nodiscard]] auto wigner_9j(const std::vector<Rational>& rows) -> Result<SignedRoot>;

// The integral over the sphere of Y_l1^m1 Y_l2^m2 Y_l3^m3, for integers l.
[[nodiscard]] auto gaunt(const Rational& l1, const Rational& l2, const Rational& l3, const Rational& m1,
                         const Rational& m2, const Rational& m3) -> Result<double>;

// The factor of J+ |j m> (raise) or J- |j m>, in units of hbar: sqrt(j(j+1) - m(m +- 1)).
[[nodiscard]] auto ladder_coefficient(const Rational& j, const Rational& m, bool raise) -> Result<SignedRoot>;

// |j1 - j2| .. j1 + j2. overflow when there would be more than 100000.
[[nodiscard]] auto coupled_momenta(const Rational& j1, const Rational& j2) -> Result<std::vector<Rational>>;

// d^j_{m' m}(beta) = <j m' | exp(-i beta J_y) | j m>. j up to 200; the absolute error is below 1e-11.
// domain_error for an angle that is not finite.
[[nodiscard]] auto wigner_small_d(const Rational& j, const Rational& m_row, const Rational& m_column, double beta)
    -> Result<double>;

// D^j_{m' m}(alpha, beta, gamma) = exp(-i m' alpha) d^j_{m' m}(beta) exp(-i m gamma).
[[nodiscard]] auto wigner_big_d(const Rational& j, const Rational& m_row, const Rational& m_column, double alpha,
                                double beta, double gamma) -> Result<std::complex<double>>;

// The factor of Lande for J = L + S: orbital and spin factors g_l and g_s. domain_error for j = 0, or
// when l, s, j cannot couple. Exact.
[[nodiscard]] auto lande_factor(const Rational& l, const Rational& s, const Rational& j, const Rational& g_l,
                                const Rational& g_s) -> Result<Rational>;

}  // namespace nimblecas
