// Free probability: noncrossing partitions, free cumulants, the R- and S-transforms, free convolutions and the formula
// of Ito for free Brownian motion, exact over Q.
// @author Olumuyiwa Oluwasanmi
//
// A law is given by its moments m_1, m_2, .., m_n (m_0 = 1 is left out); results are as long as the shorter argument.
// The functions are identities between formal series: they do not check that the numbers are moments of a measure.
// domain_error for no moment, not_implemented for more than 64.

export module nimblecas.free_probability;

import std;
import nimblecas.core;
import nimblecas.bigpowerseries;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

export namespace nimblecas {

using MomentList = std::vector<BigRational>;
using SetPartition = std::vector<std::vector<std::size_t>>;  // blocks in the order of their first elements

// --- Noncrossing partitions --------------------------------------------------------------------

// The noncrossing partitions of 0 .. n - 1, as many as the number of Catalan; not_implemented for n > 12.
[[nodiscard]] auto noncrossing_partitions(std::size_t n) -> Result<std::vector<SetPartition>>;
// The complement of Kreweras: the largest noncrossing partition of the points 0', 1', .. placed after 0, 1, ..
// that crosses no block. domain_error unless the blocks are a noncrossing partition of 0 .. n - 1 for some n, with
// each block in increasing order. not_implemented for n > 1000.
[[nodiscard]] auto kreweras_complement(const SetPartition& partition) -> Result<SetPartition>;

// --- Cumulants and transforms ------------------------------------------------------------------

// The k_n with m_n = sum over the noncrossing partitions of the products of k_|block|, and back.
[[nodiscard]] auto free_cumulants(std::span<const BigRational> moments) -> Result<MomentList>;
[[nodiscard]] auto moments_from_free_cumulants(std::span<const BigRational> cumulants) -> Result<MomentList>;
// R(z) = k_1 + k_2 z + .. with one coefficient for each moment. For a single moment, not_implemented.
[[nodiscard]] auto r_transform(std::span<const BigRational> moments) -> Result<BigPowerSeries>;
// S(z) = (1 + z) / z times the inverse series of m_1 z + m_2 z^2 + ..; its coefficients, one for each moment, and back.
// undefined_value for a mean 0, or in the way back a first coefficient 0.
[[nodiscard]] auto free_s_transform(std::span<const BigRational> moments) -> Result<MomentList>;
[[nodiscard]] auto moments_from_free_s_transform(std::span<const BigRational> coefficients) -> Result<MomentList>;

// --- Laws --------------------------------------------------------------------------------------

// The semicircle law, that of the free Brownian motion at the time `variance`.
[[nodiscard]] auto semicircle_moments(const BigRational& mean, const BigRational& variance, std::size_t n) -> Result<MomentList>;
// The free Poisson law (Marchenko and Pastur), with free cumulants rate * jump^n.
[[nodiscard]] auto free_poisson_moments(const BigRational& rate, const BigRational& jump, std::size_t n) -> Result<MomentList>;
// The moments of a + b and of the product, a^(1/2) b a^(1/2) for positive a, for free a and b. For the product with a
// mean 0 of a or b, only the first 12 moments can be asked: not_implemented for more.
[[nodiscard]] auto free_additive_convolution(std::span<const BigRational> a, std::span<const BigRational> b) -> Result<MomentList>;
[[nodiscard]] auto free_multiplicative_convolution(std::span<const BigRational> a, std::span<const BigRational> b) -> Result<MomentList>;
// The law with the free cumulants t k_n: the sum of t free copies for a whole t. A law for every t >= 1.
[[nodiscard]] auto free_convolution_power(std::span<const BigRational> moments, const BigRational& t) -> Result<MomentList>;

// --- Free stochastic calculus ------------------------------------------------------------------

// The formula of Ito for X_t = X_0 + S_t, with a free Brownian motion S: dp(X) = sum of c_ij X^i dS X^j + drift(X) dt.
struct FreeIto {
    std::map<std::pair<std::size_t, std::size_t>, BigRational> noise;  // the free difference quotient of p
    BigRationalPoly drift;
};
// The drift is sum of p_n (n - 1 - j) m_j X^(n - 2 - j) over j, with the moments m_j of X at that time, because
// dS a dS = trace(a) dt. domain_error with fewer than degree - 2 moments. not_implemented for a degree above 64.
[[nodiscard]] auto free_ito_formula(const BigRationalPoly& p, std::span<const BigRational> moments) -> Result<FreeIto>;

}  // namespace nimblecas
