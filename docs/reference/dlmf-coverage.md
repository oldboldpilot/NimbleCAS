# NIST DLMF coverage

**Authority:** the NIST Digital Library of Mathematical Functions, **Version 1.2.9, released
2026-12-15** (<https://dlmf.nist.gov/>), the continuation of Abramowitz & Stegun. The function
list of each chapter is its "Special Notation" section (§*n*.1), read on 2026-12-22. Chapters 1–3
(methods) define no special functions.

A function counts as covered only when it is implemented, tested against an independent
reference and on `main`. **Missing** names the backlog row that will add it. "Real" /
"complex" is the argument type; orders and parameters are real throughout.

| Ch. | Covered | Missing |
| :-- | :--- | :--- |
| 4 Elementary | all, real (`evalnum`); Lambert W all branches, Wright ω, complex; complex principal branches of the reciprocal inverses | — |
| 5 Gamma | Γ, ln Γ (std), ψ, ψ⁽ⁿ⁾, B, Pochhammer, Barnes G, real; complex Γ, ln Γ, ψ; Γ_q, B_q ([q_functions](q_functions.md)) | — |
| 6 Exp. integrals | Ei, E₁, li, Si, Ci, Shi, Chi, real; Ein, si, Cin, f, g, complex ([incomplete_gamma](incomplete_gamma.md)) | — |
| 7 Error functions | erf, erfc (std), erfi, erfcx, w(z), Dawson, C, S, Voigt profile; complex erf, erfc; Fresnel F, f, g, Goodwin–Staton G, iⁿerfc, complex, Voigt U(x,t), V(x,t) ([error_integrals](error_integrals.md)) | — |
| 8 Incomplete Γ, B | P, Q, I_x, E_n (integer n); inverses of P and I_x; γ(a,z), Γ(a,z), γ\*, B_x, E_p, si/ci/Si/Ci(a,z), complex parameters and arguments ([incomplete_gamma](incomplete_gamma.md)) | — |
| 9 Airy | Ai, Bi, Ai′, Bi′, real; complex Ai, Bi; Scorer Gi, Hi and derivatives, complex ([scorer](scorer.md)) | — |
| 10 Bessel | J, Y, I, K, H⁽¹⁾, H⁽²⁾, j_n, y_n, order-0 Kelvin, real; i_n⁽¹⁾, k_n, h_n; complex J, Y, I, K, H; Bessel integrals; complex order, i_n⁽²⁾, Kelvin functions of order ν ([bessel_complex_order](bessel_complex_order.md)) | — |
| 11 Struve | **H**_ν, **L**_ν; Anger **J**_ν, Weber **E**_ν; **K**_ν, **M**_ν, Lommel s, S, **A**_ν, complex ([struve_lommel](struve_lommel.md)) | — |
| 12 Parabolic cylinder | U; V, D_ν; Ū, W, W′ ([parabolic_cylinder_w](parabolic_cylinder_w.md)) | — |
| 13 Confluent | M, U; Whittaker M, W; complex M; Olver's **M** and U with complex parameters ([hypergeometric_functions](hypergeometric_functions.md)) | — |
| 14 Legendre | P_l^m, P_ν, Y_l^m; Q_l, Q_l^m; P_ν^μ, Q_ν^μ, Olver's **Q**, both cuts, complex degree and order, conical ([legendre_general](legendre_general.md)) | — |
| 15 Hypergeometric | ₂F₁; complex ₂F₁; Olver's **F** with complex parameters ([hypergeometric_functions](hypergeometric_functions.md)) | — |
| 16 Generalized hyp. | pFq; with complex parameters, for p = q + 1 in the whole plane ([hypergeometric_functions](hypergeometric_functions.md)); Appell F₁–F₄ ([appell_functions](appell_functions.md)); Meijer G ([meijer_g](meijer_g.md)) | — |
| 17 q-hypergeometric | (a;q)_n, (a;q)_∞, rφs with its continuation, rψs, q-Appell Φ⁽¹⁾–Φ⁽⁴⁾, q-Bernoulli polynomials, e_q, E_q, sin_q, cos_q, Sin_q, Cos_q ([q_functions](q_functions.md)); terminating sums, q-Stirling and q-Euler numbers, exact ([q_polynomials](q_polynomials.md)) | \|q\| = 1; Φ⁽²⁾–Φ⁽⁴⁾ for \|q\| above about 0.99 |
| 18 Orthogonal polynomials | Jacobi, Gegenbauer, Chebyshev T/U/V/W, Legendre, Laguerre, Hermite H/He (V, W use the current DLMF convention, interchanged in 1.0.28); the q-Hahn and Askey–Wilson classes, exact ([q_polynomials](q_polynomials.md)); shifted T\*, U\*, P\*, the Hahn and Wilson classes, Bessel, Pollaczek, associated, disk and triangle polynomials, exact ([askey_scheme](askey_scheme.md)) | — |
| 19 Elliptic integrals | K, E, Π, F, E(φ), Π(φ), R_C, R_F, R_D, R_J, AGM; D, D(φ), R_G, R_{−a}, Bulirsch cel, el1, el2, el3; complex K, E, D, Π, F, E(φ), D(φ), Π(φ), R_C, R_F, R_D, R_J, R_G ([elliptic_integrals](elliptic_integrals.md)) | — |
| 20 Theta | θ₁–θ₄, real, and with derivatives for complex z and q or τ; Neville's θ_s, θ_c, θ_d, θ_n ([theta_functions](theta_functions.md)) | — |
| 21 Multidim. theta | Riemann θ(**z**\|**Ω**) with characteristics, and its scaled form, up to g = 6 ([riemann_theta](riemann_theta.md)) | Ω too thin for 200000 lattice points; g = 5, 6 not checked |
| 22 Jacobian elliptic | sn, cn, dn and the nine subsidiary functions, real, and complex argument and modulus; am (real), ℰ, Z ([elliptic_functions](elliptic_functions.md)); the twelve inverse functions, real and complex ([elliptic_integrals](elliptic_integrals.md)) | — |
| 23 Weierstrass, modular | ℘, ℘′, ζ, σ, real, and complex for any lattice; lattice, roots and invariants ([elliptic_functions](elliptic_functions.md)); λ(τ), J(τ), η(τ) ([modular_functions](modular_functions.md)) | — |
| 24 Bernoulli, Euler | B_n, E_n (numbers, exact); B_n(x), E_n(x), generalized and periodic forms, Genocchi and tangent numbers, B_{n,χ}, exact ([bernoulli_polynomials](bernoulli_polynomials.md)) | — |
| 25 Zeta | ζ(s), ζ(s,a), Li₂, Li_s (integer s), η, β, Clausen, real; complex ζ, Li_s; Lerch Φ, real; Fermi–Dirac, Bose–Einstein; ζ(s,a), Li_s(z), F(x,s) for complex s, Lerch Φ(z,s,a), and L(s,χ) ([zeta_functions](zeta_functions.md)) | — |
| 26 Combinatorial | binomial, multinomial, Eulerian, Bell, Catalan, p(n), s(n,k), S(n,k), exact; Gaussian polynomial ([q_polynomials](q_polynomials.md)); p_k(n), partitions with restricted parts, compositions, plane partitions pp(n) and their symmetry classes, Delannoy, Motzkin, Narayana and Schröder numbers, exact ([partition_functions](partition_functions.md)) | — |
| 27 Number theory | gcd, primality, φ, σ_α, μ, λ, π(x), Jacobi and Kronecker symbols, Ramanujan c_k(n) ([integers](integers.md)); Dirichlet characters, Gauss sums ([diophantine](diophantine.md)); J_k, φ_k(n), d_k, Λ, ω/ν, r_k, τ(n), Dedekind sums ([arithmetic_functions](arithmetic_functions.md)) | — |
| 28 Mathieu | a_n, b_n, ce_n, se_n, Mc⁽¹⁾, Ms⁽¹⁾, real; λ_ν, ce_ν, se_ν, me_ν, fe_n, ge_n, the modified Ce, Se, Me, Fe, Ge, M_ν⁽¹⁻⁴⁾, Mc and Ms⁽¹⁻⁴⁾, Ie, Io, Ke, Ko and the joining factors, for complex z and real q ([mathieu_functions](mathieu_functions.md)) | complex q |
| 29 Lamé | a_ν^m, b_ν^m, Ec, Es and the eight kinds of Lamé polynomials for real ν and real or complex z ([lame_functions](lame_functions.md)) | the other solutions (29.17) |
| 30 Spheroidal | λ, Ps, Qs, S⁽¹⁻⁴⁾ in the normalization of DLMF, prolate and oblate, Ps and Qs for complex z ([spheroidal_functions](spheroidal_functions.md)); λ (Flammer), S⁽¹⁾_mn, R⁽¹⁾, R⁽²⁾ | complex γ² |
| 31 Heun | Hℓ and Hℓ′ for complex parameters, Hf and Hp with their eigenvalues for real ones ([heun_functions](heun_functions.md)); solutions of the four confluent equations ([confluent_heun](confluent_heun.md)) | Hf for the other pairs of singular points and for complex parameters; path-multiplicative solutions (31.6) |
| 32 Painlevé | P_I–P_VI as initial-value solutions on the real line, through the poles ([painleve](painleve.md)); symmetries and Bäcklund transformations of P_II–P_VI ([painleve_transformations](painleve_transformations.md)); rational solutions of P_II and P_IV with their polynomials, exact ([painleve_rational](painleve_rational.md)) | complex z; rational solutions of P_III, P_V, P_VI; solutions by Airy, Bessel and other functions (32.10); the connection formulas (32.11) |
| 33 Coulomb | F_ℓ, G_ℓ; H_ℓ^±, and f, h, s, c of attractive and repulsive fields; F, G, H^± for complex ℓ, η, ρ ([coulomb_functions](coulomb_functions.md)) | — |
| 34 3j, 6j, 9j | all three, Clebsch–Gordan and Racah W, exact as ±√(rational) ([angular_momentum](angular_momentum.md)) | — |
| 35 Matrix argument | Γ_m, B_m, zonal Z_κ, A_ν, pFq and with it ₁F₁ and ₂F₁, Laguerre and Jacobi functions; B_ν and Ψ for matrices of order 1 and 2 ([matrix_argument_functions](matrix_argument_functions.md)) | B_ν and Ψ for m > 2 |
| 36 Coalescing saddles | Ψ_K, Ψ⁽ᴱ⁾, Ψ⁽ᴴ⁾ and the forms with k ([diffraction_integrals](diffraction_integrals.md)) | large variables, where the series do not reach |

Beyond the DLMF, `nimblecas.special` keeps the A&S chapter 26–27 functions the DLMF does not
tabulate (χ², t and F distributions and quantiles; Debye, Einstein, Sievert and
Abramowitz functions).
