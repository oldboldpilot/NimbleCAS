// Heun functions (s_1, s_2)Hf_m of DLMF 31.4 for any two neighbouring singular points: solutions of Heun's equation
//   w'' + (gamma / z + delta / (z - 1) + epsilon / (z - a)) w' + (alpha beta z - q) / (z (z - 1) (z - a)) w = 0
// with epsilon = alpha + beta + 1 - gamma - delta that are analytic at both, for the eigenvalues q_m. nimblecas.heun_functions has the
// pair (0, 1) for a > 1 as a power series.
//
// Two of the points 0, 1, a and infinity are neighbours when one of the two parts of the real line between them, closed at infinity,
// has no other. The function with the number m has m zeros inside this part.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too. not_implemented for m > 300, when
// another singular point is closer to the part than about 0.03 of its length, seen with the pair at 0 and 1, and where 512 bits do
// not reach. overflow above the range of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.heun_pairs;

import std;
import nimblecas.core;
import nimblecas.heun_functions;

export namespace nimblecas {

enum class HeunPoint : std::uint8_t { zero, one, a, infinity };

// q_m for the solutions analytic at `first`, which is finite, and at `second`. At infinity this means z^(-alpha) times a series in 1/z;
// for z^(-beta) exchange alpha and beta.
//
// domain_error: m < 0; an argument that is not finite; a = 0 or 1; the same point twice or infinity as the first; points that are not
// neighbours; alpha, beta or a parameter of the two points (gamma for 0, delta for 1, epsilon for a) that is not positive; and for
// infinity beta >= alpha + 1. not_implemented also for infinity when the parameter of the point next to `first` on the other side is
// not below alpha + 1.
[[nodiscard]] auto heun_pair_eigenvalue(HeunPoint first, HeunPoint second, int m, const HeunRealParameters& p) -> Result<double>;

// The function, with the value 1 at `first`. It is analytic in the plane without a part of the real line, on which it gives
// domain_error: with a finite `second` from the third finite point outwards, away from the pair; with infinity the line from the
// point next to `first` on, away from `first`.
[[nodiscard]] auto heun_pair(HeunPoint first, HeunPoint second, int m, const HeunRealParameters& p, std::complex<double> z) -> Result<std::complex<double>>;

}  // namespace nimblecas
