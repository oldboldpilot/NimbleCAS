# nimblecas.padic

p-adic numbers with honest precision, Hensel lifting and roots, exp and log, Teichmueller lifts,
Hilbert symbols and the Hasse-Minkowski decision for diagonal quadratic forms over Q. Everything
is in the namespace `nimblecas::padic`.

## What a `Padic` is

`x = p^v u + O(p^(v + n))`: the valuation `v`, a unit `u` known modulo `p^n`, and the relative
precision `n >= 1`. Zero is known only as `O(p^k)`. Each operation returns the precision its
arguments justify and no more:

| Operation | Result precision |
| :--- | :--- |
| `a + b`, `a - b` | the smaller absolute precision; a cancellation lowers the valuation gain, not the absolute precision |
| `a * b` | `v_a + v_b` plus the smaller relative precision |
| `a / b`, `1 / a` | the relative precision of the operands; a zero divisor is `division_by_zero` |
| `exp`, `log` | the absolute precision of the argument; `log` at `p = 2` keeps one digit less |
| `square_root` | the relative precision; at `p = 2` one digit less, and at least 3 digits are needed |
| `hensel_lift`, `padic_roots` | at least the requested number of digits |

`congruent(a, b)` is true when `a - b` is zero to the smaller of the two absolute precisions.

## Limits

| What | Limit |
| :--- | :--- |
| Prime | at most 2^64 (below 3.3e24 the primality test is exact); `padic_roots` needs `p <= 10^6` |
| Precision | 1 to 2000 digits |
| Valuation | 10^9 in absolute value |
| `pow` exponent | 10^9 |
| Integers and rationals in arguments | 2^2048 |
| Polynomials | degree 100 |
| Quadratic forms | 30 variables |

## Roots

`padic_roots` lists the distinct roots in Q_p of an integer polynomial; a root of high
multiplicity is listed once. The search is a tree over residues; a branch that cannot be told from
another at the requested precision gives `not_converged` and not a guess. A root of valuation
below zero comes from the reversed polynomial. A root that is zero to the precision is `O(p^n)`;
a root of valuation `n` or more cannot be told from it.

## Quadratic forms

The forms are diagonal, with non-zero rational coefficients. `isotropic_over_qp` applies the
criteria of Serre, A Course in Arithmetic, IV.2 (dimension 2: `-ab` is a square; 3: the Hilbert
symbol `(-ac, -bc)`; 4: the discriminant is not a square or the Hasse invariant is `(-1,-1)`;
5 or more: always). `isotropic_over_q` adds the real place and tests 2 and the primes dividing a
numerator or a denominator, which it must factor: `not_converged` if the factorization is not
complete. Dimension 2 is decided by a square test and needs no factoring.

## API

| Name | Purpose |
| :--- | :--- |
| `Padic::from_integer`, `from_rational`, `from_parts`, `zero` | Construction |
| `valuation`, `relative_precision`, `absolute_precision`, `unit`, `digits`, `prime`, `is_zero`, `to_string` | Inspection |
| `add`, `subtract`, `multiply`, `divide`, `negate`, `inverse`, `pow`, `congruent` | Arithmetic |
| `rational_valuation` | v_p of a rational |
| `hensel_lift`, `padic_roots`, `square_root`, `teichmuller` | Roots |
| `exp`, `log` | Analytic functions in their disc of convergence |
| `hilbert_symbol`, `hilbert_symbol_real`, `is_square_in_qp` | Local symbols |
| `form_discriminant`, `form_signature`, `hasse_invariant` | Invariants |
| `isotropic_over_qp`, `isotropic_over_r`, `isotropic_over_q` | Isotropy |
| `equivalent_over_qp`, `equivalent_over_q` | Equivalence |

## Errors

| Error | Meaning |
| :--- | :--- |
| `domain_error` | Not a prime, a zero where a non-zero is needed, `exp` outside its disc, `log` of a non-unit |
| `division_by_zero` | A divisor that is zero to its precision |
| `overflow` | A size above a limit |
| `not_converged` | Undecided at this precision, or the factoring needed did not finish |

## Not done

The Iwasawa logarithm of a non-unit (it needs a choice of `log p`), explicit zeros of an
isotropic form, `p > 10^6` in `padic_roots`, and Q_p extensions. They are not approximated.

## Example

```cpp
import nimblecas.bigint;
import nimblecas.bigrational;

auto n64(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

auto q(std::int64_t num, std::int64_t den = 1) -> BigRational {
    return BigRational::make(n64(num), n64(den)).value_or(BigRational::from_int(-987654321));
}

const auto third = padic::Padic::from_rational(5, BigInt::from_i64(1), BigInt::from_i64(3), 6);
third->digits();                                   // 2 3 1 3 1 3
padic::hilbert_symbol(q(-1), q(-1), 2);            // -1
padic::isotropic_over_q({q(1), q(1), q(1)});       // false: x^2 + y^2 + z^2 = 0 has no rational zero
```

## See also

- [`nimblecas.integers`](integers.md), [`nimblecas.diophantine`](diophantine.md)
- [Documentation hub](../Index.md)
