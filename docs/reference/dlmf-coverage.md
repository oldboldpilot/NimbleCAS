# NIST DLMF coverage

**Authority:** the NIST Digital Library of Mathematical Functions, **Version 1.2.9, released
2026-12-15** (<https://dlmf.nist.gov/>), the continuation of Abramowitz & Stegun. The function
list of each chapter is its "Special Notation" section (§*n*.1), read on 2026-12-22. Chapters 1–3
(methods) define no special functions.

A function counts as covered only when it is implemented, tested against an independent
reference and on `main`. **In progress** means implemented and tested on `feat/special-complete`
but not yet on `main` (backlog BL-002a–c). **Missing** names the backlog row that will add it. "Real" /
"complex" is the argument type; orders and parameters are real throughout.

| Ch. | Covered | In progress | Missing |
| :-- | :--- | :--- | :--- |
| 4 Elementary | all, real (`evalnum`); Lambert W all branches, Wright ω, complex | complex principal branches of the reciprocal inverses | — |
| 5 Gamma | Γ, ln Γ (std), ψ, ψ⁽ⁿ⁾, B, Pochhammer, Barnes G, real | complex Γ, ln Γ, ψ | Γ_q, B_q (BL-005a) |
| 6 Exp. integrals | Ei, E₁, li, Si, Ci, Shi, Chi, real | — | Ein, si, Cin (BL-005b) |
| 7 Error functions | erf, erfc (std), erfi, erfcx, w(z), Dawson, C, S, Voigt profile | complex erf, erfc | Fresnel F(z), Goodwin–Staton G, iⁿerfc, Voigt U(x,t), V(x,t) (BL-005b) |
| 8 Incomplete Γ, B | P, Q, I_x, E_n (integer n) | inverses of P and I_x | γ(a,x), Γ(a,x), γ*, B_x, E_p (real p), si/ci/Si/Ci(a,x) (BL-005b) |
| 9 Airy | Ai, Bi, Ai′, Bi′, real | complex Ai, Bi | Scorer Gi, Hi (BL-005b) |
| 10 Bessel | J, Y, I, K, H⁽¹⁾, H⁽²⁾, j_n, y_n, order-0 Kelvin, real | i_n⁽¹⁾, k_n, h_n; complex J, Y, I, K, H; Bessel integrals | i_n⁽²⁾, Kelvin functions of order ν (BL-005b) |
| 11 Struve | **H**_ν, **L**_ν | Anger **J**_ν, Weber **E**_ν | **K**_ν, **M**_ν, Lommel s, S, associated Anger–Weber **A**_ν (BL-005b) |
| 12 Parabolic cylinder | U | V, D_ν | Ū, W (BL-005b) |
| 13 Confluent | M, U | Whittaker M, W; complex M | Olver's **M** (BL-005b) |
| 14 Legendre | P_l^m, P_ν, Y_l^m | Q_l, Q_l^m | general P_ν^μ, Q_ν^μ (both cuts), conical/Mehler (BL-005b) |
| 15 Hypergeometric | ₂F₁ | complex ₂F₁ | Olver's **F** (BL-005b) |
| 16 Generalized hyp. | — | pFq | Appell F₁–F₄, Meijer G (BL-005c) |
| 17 q-hypergeometric | — | — | (a;q)_n, rφs, rψs, q-Appell Φ⁽¹⁾–Φ⁽⁴⁾ (BL-005a) |
| 18 Orthogonal polynomials | Jacobi, Gegenbauer, Chebyshev T/U/V/W, Legendre, Laguerre, Hermite H/He (V, W use the current DLMF convention, interchanged in 1.0.28) | — | shifted T\*, U\*, P\*; Hahn, Wilson, q-Hahn and Askey–Wilson classes; Bessel, Pollaczek, associated; disk, triangle (BL-005d, q-classes BL-005a) |
| 19 Elliptic integrals | K, E, Π, F, E(φ), Π(φ), R_C, R_F, R_D, R_J, AGM | — | D, R_G, R_{−a}, Bulirsch cel/el1/el2/el3 (BL-005e) |
| 20 Theta | θ₁–θ₄ | — | θ_j derivatives, complex argument, Neville (BL-005e) |
| 21 Multidim. theta | — | — | Riemann θ(**z**\|**Ω**), with characteristics (BL-005e) |
| 22 Jacobian elliptic | sn, cn, dn | nine subsidiary functions | am, Jacobi epsilon ℰ, Jacobi zeta Z (BL-005e) |
| 23 Weierstrass, modular | — | ℘, ℘′, ζ, σ | λ(τ), J(τ), η(τ) (BL-005e) |
| 24 Bernoulli, Euler | B_n, E_n (numbers, exact) | — | B_n(x), E_n(x), generalized and periodic forms, exact (BL-005d) |
| 25 Zeta | ζ(s), ζ(s,a), Li₂, Li_s (integer s), η, β, Clausen, real | complex ζ, Li_s; Lerch Φ; Fermi–Dirac, Bose–Einstein | Dirichlet L(s,χ) (BL-005d) |
| 26 Combinatorial | binomial, multinomial, Eulerian, Bell, Catalan, p(n), s(n,k), S(n,k), exact | — | p_k(n), pp(n), Gaussian polynomial (BL-005d) |
| 27 Number theory | gcd, Jacobi symbol, primality | — | φ, J_k, σ_α, d_k, μ, λ, Λ, ω/ν, r_k, π(x), Ramanujan c_k(n) and τ(n), Dirichlet characters, Gauss sums (BL-005d) |
| 28 Mathieu | — | a_n, b_n, ce_n, se_n, Mc⁽¹⁾, Ms⁽¹⁾ | ce_ν, se_ν, me_ν, λ_ν, fe_n, ge_n, Ce…Me, M_ν⁽ʲ⁾, Mc/Ms⁽²⁻⁴⁾, Ie, Io, Ke, Ko, joining factors (BL-005f) |
| 29 Lamé | — | — | eigenvalues, Ec, Es, Lamé polynomials (BL-005f) |
| 30 Spheroidal | — | λ (Flammer), S⁽¹⁾_mn, R⁽¹⁾, R⁽²⁾ | Ps, Qs in DLMF normalization, S⁽³⁾, S⁽⁴⁾ (BL-005f) |
| 31 Heun | — | — | Hℓ, Hf, Hp (BL-005f) |
| 32 Painlevé | — | — | P_I–P_VI as initial-value solutions with pole detection (BL-005f) |
| 33 Coulomb | — | F_ℓ, G_ℓ | H_ℓ^±, f, h, s, c (attractive case) (BL-005f) |
| 34 3j, 6j, 9j | — | — | all three and Clebsch–Gordan, exact as ±√(rational) (BL-005d) |
| 35 Matrix argument | — | — | Γ_m, B_m, zonal Z_κ, A_ν, B_ν, ₁F₁, Ψ, ₂F₁, pFq (BL-005c) |
| 36 Coalescing saddles | — | — | Ψ_K, Ψ⁽ᴱ⁾, Ψ⁽ᴴ⁾ (BL-005c) |

Beyond the DLMF, `nimblecas.special` keeps the A&S chapter 26–27 functions the DLMF does not
tabulate (χ², t and F distributions and quantiles; Debye; and, in progress, Einstein, Sievert and
Abramowitz functions).
