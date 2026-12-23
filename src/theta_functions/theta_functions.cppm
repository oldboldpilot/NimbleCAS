// The theta functions of Jacobi for complex argument and lattice parameter, their derivatives, and
// the theta functions of Neville (DLMF chapter 20).
// @author Olumuyiwa Oluwasanmi
//
// theta_j(z | tau) with nome q = exp(i pi tau) and period 2 pi in z, as in DLMF 20.2:
//     theta_1 = 2 sum (-1)^n q^((n + 1/2)^2) sin((2n + 1) z),   theta_3 = 1 + 2 sum q^(n^2) cos(2nz).
// tau is first brought to |Re tau| <= 1/2, |tau| >= 1 by modular transformations, so the cost does
// not grow as Im tau -> 0. The relative error is a few units of 2^-53 of the modulus, near the zeros
// too: the sums have 512 bits.
//
// domain_error: an argument that is not finite, j outside 1 .. 4, Im tau <= 0, |q| >= 1.
// overflow: the modulus is above the range of double; below the range the value is 0.
// not_implemented: |z| or |tau| above 1e15, Im tau below 1e-15, a derivative of order above 12.

export module nimblecas.theta_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;

export namespace nimblecas {

// The derivative of this order (0: the function) with respect to z.
[[nodiscard]] auto complex_theta(int j, std::complex<double> z, std::complex<double> tau, int derivative = 0)
    -> Result<std::complex<double>>;

// By the nome, |q| < 1: tau = log(q) / (i pi) with the principal logarithm, which fixes the root
// q^(1/4) in theta_1 and theta_2. At q = 0: theta_1 = theta_2 = 0, theta_3 = theta_4 = 1.
[[nodiscard]] auto complex_theta_nome(int j, std::complex<double> z, std::complex<double> q, int derivative = 0)
    -> Result<std::complex<double>>;

enum class NevilleKind { s, c, d, n };
// theta_s, theta_c, theta_d, theta_n of DLMF 20.1, whose quotients are the functions of Jacobi:
// theta_p(z | tau) / theta_q(z | tau) = pq(z, k).
[[nodiscard]] auto neville_theta(NevilleKind kind, std::complex<double> z, std::complex<double> tau)
    -> Result<std::complex<double>>;

// For other modules: f^(k)(z) / k! for k = 0 .. order, with 512 bits. Empty when j or the order is out
// of range or Im tau <= 0; the other arguments must satisfy the conditions above. Undefined entries
// mean an overflow.
[[nodiscard]] auto wide_theta(int j, const WideComplex& z, const WideComplex& tau, int order) -> std::vector<WideComplex>;

// The value of a computation whose arguments were checked: undefined becomes overflow.
[[nodiscard]] auto rounded_or_overflow(const WideComplex& v) -> Result<std::complex<double>>;

}  // namespace nimblecas
