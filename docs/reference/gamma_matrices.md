# `nimblecas.gamma_matrices` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/gamma_matrices/gamma_matrices.cppm`, `src/gamma_matrices/gamma_matrices.cpp`

Gamma matrices of any dimension and signature with charge conjugation, Weyl and Majorana spinors, traces, and Fierz identities. Exact computation with 64-bit rationals in ComplexMatrix; overflow where they do not fit. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`clifford_algebra`](clifford_algebra.md), [`cmatrix`](cmatrix.md), [`complex`](complex.md), [`hypercomplex`](hypercomplex.md).

```cpp
import nimblecas.gamma_matrices;
```

## What is exact and what is not

All `ComplexMatrix` computations are exact with 64-bit rationals. Overflow occurs where a numerator or denominator exceeds 64 bits. The `slashed_trace` template works with any `CliffordScalar` type and may use `double` or symbolic coefficients; in those cases, rounding or symbolic form applies.

## Conventions

Conventions from A. Van Proeyen, *Tools for supersymmetry* (arXiv:hep-th/9910030, section 3). Generators in the order of `nimblecas.clifford_algebra`: γ_a γ_b + γ_b γ_a = 2 g_ab with g = diag(1, …, 1, −1, …, −1), p times 1 and then q times −1. Van Proeyen's s is p and his t is q. Matrix order N = 2^⌊n/2⌋, where n = p + q. Those with square 1 are hermitian; the others anti-hermitian:

γ_1 = σ_1 ⊗ 1 ⊗ 1 …,  γ_2 = σ_2 ⊗ 1 ⊗ 1 …,  γ_3 = σ_3 ⊗ σ_1 ⊗ 1 …,  γ_4 = σ_3 ⊗ σ_2 ⊗ 1 …,  γ_5 = σ_3 ⊗ σ_3 ⊗ σ_1 …

times i where square is −1, with σ_1, σ_2, σ_3 the Pauli matrices. A is the product of all γ_a with the square −1, γ_a^† = (−1)^q A γ_a A^−1, and the conjugate of a spinor is ψ^† A. Charge conjugation: C' = −ε C and γ_a' = −η C γ_a C^−1 (prime is transpose), with C unitary. The conjugation matrix B satisfies γ_a* = −η (−1)^q B γ_a B^−1 (* is conjugate) and B' = C A^−1. Chirality γ_* = (−i)^(n/2+q) γ_1 … γ_n is hermitian with square 1, anticommuting with each γ_a; its sign depends on the order of the generators, so that it can differ from the γ_5 of a book that puts time last or first.

The Fierz matrix F, with Γ_A the product of the γ_a of a set A in increasing order:
Σ_{|A|=r} (Γ_A)_ab (Γ_A^−1)_cd = Σ_s F_rs Σ_{|B|=s} (Γ_B)_ad (Γ_B^−1)_cb, for r, s = 0 … n (even n) or 0 … (n−1)/2 (odd n). For n = 4 these are the classes S, V, T, A, P. Spinors that anticommute give each coefficient another minus sign.

## Spinors by signature

The conditions that keep their form under Spin(p, q), by p − q modulo 8. Weyl spinors, γ_* ψ = ±ψ, exist for every even n.

| (p − q) mod 8 | Reality condition |
| :--- | :--- |
| 0 | Majorana, for both signs of η, and Majorana-Weyl |
| 1, 7 | Majorana (n is odd, one η) |
| 2, 6 | Majorana, for one of the two signs of η |
| 3, 5 | symplectic Majorana (n is odd) |
| 4 | symplectic Majorana, and symplectic Majorana-Weyl |

Majorana: ψ* = B ψ, which has solutions where B* B = 1. Symplectic Majorana: ψ_i* = Ω_ij B ψ_j for a pair of spinors, where B* B = −1 for every η.

## API

### `kMaxGammaDimension`

| Item | Type and meaning |
| :--- | :--- |
| `kMaxGammaDimension` | inline constexpr std::size_t; maximum total dimension n = p + q is 12 |

### ChargeConjugation

| Field | Type and meaning |
| :--- | :--- |
| `matrix` | `ComplexMatrix`; unitary matrix C |
| `epsilon` | `int`; sign in C' = −ε C |
| `eta` | `int`; sign parameter, 1 or −1 |

### GammaMatrices

| Member or function | Type and meaning |
| :--- | :--- |
| `make(signature)` | static; `Result<GammaMatrices>` for Cl(p, q, 0); `domain_error` for r > 0, dimension 0, or n > 12 |
| `signature()` const | `Signature`; (p, q, r) |
| `dimension()` const | `std::size_t`; total n = p + q |
| `order()` const | `std::size_t`; matrix order N = 2^⌊n/2⌋ |
| `gamma(a)` const | `Result<ComplexMatrix>` for γ_a, a = 1 … n; `domain_error` for another a |
| `product(indices)` const | `Result<ComplexMatrix>` for γ_a γ_b … in the order of the indices, which may repeat; the identity for none; `domain_error` for an index out of range |
| `chirality()` const | `Result<ComplexMatrix>` for γ_* = (−i)^(n/2+q) γ_1 … γ_n; `domain_error` for odd n |
| `adjoint_matrix()` const | `Result<ComplexMatrix>` for A; γ_a^† = (−1)^q A γ_a A^−1 |
| `charge_conjugation(eta)` const | `Result<ChargeConjugation>` for C, ε, η; both η ∈ {−1, 1} exist for even n; for odd n one exists, the other is `domain_error` |
| `conjugation_matrix(eta)` const | `Result<ComplexMatrix>` for B; B' = C A^−1 and γ_a* = −η (−1)^q B γ_a B^−1 |
| `to_matrix(a)` const | `Result<ComplexMatrix>` for a `CliffordElement<BigRational>` of Cl(p, q); `domain_error` for another algebra, `overflow` where numerator or denominator exceeds 64 bits |
| `from_matrix(m)` const | `Result<std::pair<CliffordElement<BigRational>, CliffordElement<BigRational>>>` for (R, S) with m = R + i S; `domain_error` for odd n, where they are not unique, and for another size |

### The matrices of space-time

| Name | Type and meaning |
| :--- | :--- |
| `SpinorBasis` | `dirac`, `weyl` or `majorana`: the bases of the books for the metric (+, −, −, −) |
| `space_time_gammas(basis)` | `Result<std::array<ComplexMatrix, 5>>`: γ^0, γ^1, γ^2, γ^3 and γ^5 = i γ^0 γ^1 γ^2 γ^3. `quantum_states::dirac_gamma` gives the Dirac ones in double precision |

### SpinorKinds

| Field | Type and meaning |
| :--- | :--- |
| `weyl` | `bool`; true if Weyl spinors exist (even n) |
| `majorana` | `std::vector<int>`; η values {1, −1} for which Majorana spinors exist; may be empty |
| `majorana_weyl` | `bool`; whether a spinor can satisfy both conditions at once |
| `symplectic_majorana` | `bool`; true if spinors pair under psi_i* = Ω_ij B psi_j where no single η works |
| `symplectic_majorana_weyl` | `bool`; whether a pair can satisfy the symplectic condition with chirality |
| `real_dimension` | `std::size_t`; the number of real components of the smallest spinor |

| Function | Type and meaning |
| :--- | :--- |
| `spinor_kinds(signature)` | `Result<SpinorKinds>` for Cl(p, q, 0); `domain_error` for r > 0, n = 0 and n > 12 |

### Traces

| Function | Type and meaning |
| :--- | :--- |
| `gamma_trace(signature, indices)` | `Result<Complex>` for tr(γ_a γ_b …); for odd n products that hold each γ_a an odd number of times have a trace too |
| `chiral_gamma_trace(signature, indices)` | `Result<Complex>` for tr(γ_* γ_a γ_b …); `domain_error` for odd n |
| `slashed_trace(factors)` | template; `Result<S>` for tr(v_1 v_2 … v_k) of CliffordElement<S>; returned value is N times the grade-0 part; `domain_error` for no factors or odd number of generators |

### Pairings and Fierz

| Member or function | Type and meaning |
| :--- | :--- |
| `sign` | `int` in SignedPairing; sign of this pairing |
| `pairs` | `std::vector<std::pair<std::size_t, std::size_t>>` in SignedPairing; factor pairs, numbered from 0 |
| `signed_pairings(k)` | `Result<std::vector<SignedPairing>>` for all pairings of 2k factors; count is 1·3·5…(2k−1); `not_implemented` for k > 6 |
| `contraction_number(n, r, s)` | `Result<std::int64_t>` for the coefficient c with Σ\|A\|=r Γ_A Γ_B Γ_A^−1 = c Γ_B for all \|B\| = s; `domain_error` for r or s > n, or n > 60 |
| `fierz_matrix(n)` | `Result<std::vector<std::vector<BigRational>>>` for the matrix F where entries are exact rationals; F F = 1; `domain_error` for n = 0 or n > 12 |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A null generator, dimension 0 or n > 12; an index out of range; chirality or chiral_gamma_trace for odd n; an η other than 1 and −1, or the one that odd n does not have; from_matrix for odd n or another size; slashed_trace without factors or for an odd number of generators; contraction_number for r or s > n or n > 60; fierz_matrix for n = 0 or n > 12 |
| `not_implemented` | signed_pairings for k > 6 |
| `overflow` | to_matrix where a rational numerator or denominator exceeds 64 bits |

## Example

```cpp
const auto signs = GammaMatrices::make({3, 1, 0})
    .and_then([](const GammaMatrices& g) { return g.charge_conjugation(1); })
    .transform([](const ChargeConjugation& c) { return std::pair{c.epsilon, c.eta}; });
const auto kinds = spinor_kinds({3, 1, 0}).transform([](const SpinorKinds& k) { return k.real_dimension; });
// Four dimensions with one time: signs holds (1, 1), so C is antisymmetric; kinds holds 4, a Majorana or a Weyl spinor.
```
