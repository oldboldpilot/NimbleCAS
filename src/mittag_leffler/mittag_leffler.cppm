// NimbleCAS: the expansions of Mittag-Leffler, a meromorphic function written as the sum of its principal parts: the cotangent, cosecant,
// tangent, secant and digamma, and the sum for any given simple or higher poles.
// @author Olumuyiwa Oluwasanmi
//
// A function with poles a_n and principal parts p_n(z) is the sum of the p_n, once enough powers of z are subtracted that it converges
// (Mittag-Leffler; Whittaker and Watson, A Course of Modern Analysis, 7.4). The classical ones have poles at the integers or half-integers:
//   pi cot(pi z) = 1/z + sum over n >= 1 of 2z / (z^2 - n^2),
//   pi / sin(pi z) = 1/z + sum over n >= 1 of (-1)^n 2z / (z^2 - n^2),
//   psi(z) = -gamma + sum over n >= 0 of (1/(n+1) - 1/(n+z)).
// In double precision. The value is the sum with a tail by the midpoint rule, to about 1e-11. domain_error at a pole and for an argument
// that is not finite.

export module nimblecas.mittag_leffler;

import std;
import nimblecas.core;

export namespace nimblecas {

// pi cot(pi z), with poles of residue 1 at every integer.
[[nodiscard]] auto cotangent_expansion(std::complex<double> z) -> Result<std::complex<double>>;
// pi / sin(pi z), poles of residue (-1)^n at the integer n.
[[nodiscard]] auto cosecant_expansion(std::complex<double> z) -> Result<std::complex<double>>;
// pi tan(pi z), poles of residue -1 at the half-integers.
[[nodiscard]] auto tangent_expansion(std::complex<double> z) -> Result<std::complex<double>>;
// pi / cos(pi z), poles of residue (-1)^(n+1) at the half-integers n + 1/2.
[[nodiscard]] auto secant_expansion(std::complex<double> z) -> Result<std::complex<double>>;
// The digamma psi(z), poles of residue -1 at 0, -1, -2, ...
[[nodiscard]] auto digamma_expansion(std::complex<double> z) -> Result<std::complex<double>>;

// A simple pole with its residue.
struct SimplePole {
    std::complex<double> location;
    std::complex<double> residue;
};
// The finite sum of residue / (z - location) over the poles, with p subtracted powers of z at each: residue (1/(z - a) + sum over
// 0 <= j < genus of z^j / a^(j+1)). genus 0 is the plain sum. domain_error at a pole, for a pole at 0 with genus > 0, and for a z that is
// not finite.
[[nodiscard]] auto partial_fraction(std::span<const SimplePole> poles, std::complex<double> z, std::size_t genus = 0) -> Result<std::complex<double>>;

// A pole of any order: the coefficients c_1, c_2, ... of c_1/(z - a) + c_2/(z - a)^2 + ...
struct Pole {
    std::complex<double> location;
    std::vector<std::complex<double>> coefficients;
};
// The finite sum of the principal parts. domain_error at a pole, for an empty coefficient list, and for a z that is not finite.
[[nodiscard]] auto mittag_leffler(std::span<const Pole> poles, std::complex<double> z) -> Result<std::complex<double>>;

}  // namespace nimblecas
