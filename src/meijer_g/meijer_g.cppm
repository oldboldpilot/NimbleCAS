// The G-function of Meijer (DLMF 16.17 to 16.19) for complex parameters and argument.
//
// Computed by 16.17.2 as a sum of generalized hypergeometric functions. For p > q, and for p = q and |z| > 1, 16.19.1
// is applied first. Equal parameters and parameters with integer differences are treated by a limit. For p = q the
// function is defined by a loop around the poles of one group for |z| < 1 and of the other for |z| > 1. The two parts
// are one analytic function when m + n > p, and otherwise they are not.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too. not_implemented where
// 512 bits do not reach: large |z| with p < q and small |z| with p > q, more than three of b_1, .., b_m (for p > q
// and for p = q, |z| > 1 of a_1, .., a_n) with integer differences, p = q >= 3 for |z| near 1, and p + q > 40.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.meijer_g;

import std;
import nimblecas.core;

export namespace nimblecas {

// G^(m,n)_(p,q)(z; a; b) where p and q are the sizes of a and b, with the powers z^b of -pi < ph z <= pi.
// domain_error for an argument that is not finite, for z = 0, for m or n outside of 0 <= m <= q and 0 <= n <= p, and
// when a_k - b_j is a positive integer for some k <= n and j <= m, where the two groups of poles meet.
[[nodiscard]] auto meijer_g(int m, int n, std::span<const std::complex<double>> a, std::span<const std::complex<double>> b, std::complex<double> z)
    -> Result<std::complex<double>>;

}  // namespace nimblecas
