// NimbleCAS table-driven symbolic unilateral Z-transform and exact rational inverse.
// @author Olumuyiwa Oluwasanmi
//
// z_transform(f, n, z) computes F(z) = sum_{n=0}^inf f[n] z^{-n} by linearity over
// elementary discrete-time forms in n:
//
//   Z{c}               = c * z / (z - 1)                (c free of n)
//   Z{n}               = z / (z - 1)^2
//   Z{n^2}             = z * (z + 1) / (z - 1)^3
//   Z{a^n}             = z / (z - a)                    (a free of n)
//   Z{n * a^n}         = a * z / (z - a)^2              (a free of n)
//   Z{delta(n - k)}    = z^(-k)                         (integer k >= 0)
//   Z{heaviside(n - k)}= z^(1 - k) / (z - 1)            (integer k >= 0)
//   Z{cos(w * n)}      = z * (z - cos(w)) / (z^2 - 2*z*cos(w) + 1)
//   Z{sin(w * n)}      = z * sin(w) / (z^2 - 2*z*cos(w) + 1)
//
// inverse_ztransform(F, z, n) inverts proper causal rational F(z) over Q by
// partial-fraction decomposing F(z)/z via nimblecas.pfd. Non-rational F,
// improper F (polynomial part in F(z)/z), or irreducible quadratic/higher-degree
// denominator factors return MathError::not_implemented (Rule 32).

export module nimblecas.ztransform;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// A power of a rational function is expanded up to degree 1000; beyond it, and for a shift of
// dirac or heaviside that leaves 64 bits, the answer is not_implemented.
[[nodiscard]] auto z_transform(const Expr& f, std::string_view n, std::string_view z)
    -> Result<Expr>;

[[nodiscard]] auto inverse_ztransform(const Expr& F, std::string_view z, std::string_view n)
    -> Result<Expr>;

}  // namespace nimblecas
