# `nimblecas.bigfactor` — Polynomial factorization over Q, unbounded (Reference)

**Author:** Olumuyiwa Oluwasanmi

Source: `src/bigfactor/bigfactor.cppm`

The **unbounded, overflow-free** counterpart to [`nimblecas.factor`](factor.md).
Where `factor_over_Q` there works on the `int64` `RationalPoly` and narrows its
factors back to `int64`, this module runs the **same** pipeline on
[`BigRationalPoly`](bigratpoly.md) and has no such ceiling: the exact
arithmetic **never** produces `MathError::overflow`. It is the factorization
step a bignum Trager splitting-field path needs, so it can factor
large-coefficient field norms that overrun the `int64` tier.

**Pipeline** (mirrors `nimblecas.factor`), given `p` in `Q[x]`:

1. clear denominators to an integer (`BigInt`-coefficient) polynomial;
2. take its primitive part (divide by the integer content, positive leading
   coefficient);
3. run Yun's square-free factorization -> (square-free primitive factor,
   multiplicity), skipped when a modular image is already square-free;
4. factor EACH square-free factor into irreducibles by Zassenhaus' algorithm;
5. combine multiplicities.

**Zassenhaus.** Each square-free primitive factor is factored modulo a prime:
distinct-degree factorization, then Cantor–Zassenhaus. The modular factors are
Hensel-lifted past the Mignotte bound. Products of subsets of the lifted
factors are then tested for exact divisibility of the square-free factor over
`Z`; each divisor that divides exactly is split off and the search continues on
the factor and its cofactor.

The arithmetic itself is exact and unbounded, so `MathError::overflow` is
**never** produced here. The bounded steps are the honest boundary of the
module. A polynomial above `kMaxFactorDegree` or `kMaxFactorBits` is refused
before any work. The subset search is exponential only for polynomials that
split far more modulo every prime than over `Q`, and its candidate count is
capped by an internal budget of `65536` per square-free factor. Exceeding any of
these returns `MathError::not_implemented`, an honest "could not factor within
budget", rather than a wrong or partial factorization. The zero polynomial is
`MathError::domain_error`; a nonzero constant returns an empty list.
`factor_over_Q` either returns a fully irreducible factorization or an error,
**never** a partial result presented as complete.

```cpp
import nimblecas.bigfactor;
```

Depends on [`core`](core.md), `bigint`, `bigrational`, and
[`bigratpoly`](bigratpoly.md).

The versions with results in 64 bits are in [`factor`](factor.md), with the suffix `_int64`. They had the same names
as the functions here until 2026-12-23.

## The honesty boundary

- **`MathError::overflow` is never produced.** Every arithmetic step is exact
  `BigInt` / `BigRational` / `BigRationalPoly` work, unbounded by
  construction.
- **The bounded steps are honestly named `not_implemented`, not a wrong
  answer.** The input is refused when its degree exceeds `kMaxFactorDegree`
  (`64`) or its coefficients together exceed `kMaxFactorBits` (`8000`) bits.
  The subset search is capped at `65536` candidates per square-free factor.
  Exceeding any cap returns `MathError::not_implemented` rather than a silently
  incomplete or heuristic factorization.
- **The zero polynomial is `domain_error`** (every value is a root); a
  nonzero constant is **not** an error — it returns an empty factor list.

## API summary

```cpp declaration
// Factor p into irreducible factors over Q. Returns (irreducible_factor, multiplicity)
// pairs whose product, each factor raised to its multiplicity, equals the PRIMITIVE
// PART of the integer polynomial obtained from p by clearing denominators -- i.e. p up
// to a nonzero rational constant. Each returned factor is a primitive integer polynomial
// (content 1) with a positive leading coefficient, lifted into Q[x], and irreducible
// over Q. Factors are returned in no particular order.
//
// The zero polynomial is MathError::domain_error; a nonzero constant yields an empty
// list. An input above kMaxFactorDegree or kMaxFactorBits, or whose factorization would
// exceed the internal subset-search budget, returns MathError::not_implemented. The exact
// arithmetic never overflows, so MathError::overflow is never produced.
[[nodiscard]] auto factor_over_Q(const BigRationalPoly& p)
    -> Result<std::vector<std::pair<BigRationalPoly, std::int64_t>>>;
```

## Error model

| Condition | Error |
| :--- | :--- |
| `factor_over_Q` of the zero polynomial | `MathError::domain_error` |
| Degree above `kMaxFactorDegree` (`64`), or coefficient bits above `kMaxFactorBits` (`8000`) | `MathError::not_implemented` |
| The subset search's candidate budget is exhausted | `MathError::not_implemented` |

There is **no `overflow` row**: `BigInt` / `BigRational` / `BigRationalPoly`
arithmetic cannot wrap, so the `overflow` the `int64`
[`factor`](factor.md) can raise is unreachable here. A nonzero constant is a
valid input (empty factor list), not an error.

## Worked example

```cpp
import nimblecas.bigfactor;
import nimblecas.bigratpoly;
import nimblecas.bigrational;
import nimblecas.bigint;
using namespace nimblecas;

auto bi_str = [](std::string_view s) { return BigInt::from_string(s).value(); };
auto bpoly = [&](std::initializer_list<std::string_view> cs) {
    std::vector<BigRational> v;
    for (std::string_view s : cs) v.push_back(BigRational::from_bigint(bi_str(s)));
    return BigRationalPoly::from_coeffs(std::move(v));
};

// (x - 2^32)(x + 2^32) = x^2 - 2^64. The constant term 2^64 = 18446744073709551616
// exceeds INT64_MAX (9223372036854775807), yet factors cleanly over BigRational.
// Zassenhaus factors it modulo a prime and recombines the lifted factors over Z, so
// the exact factors x - 2^32 and x + 2^32 are returned.
auto r = factor_over_Q(bpoly({"-18446744073709551616", "0", "1"})).value();
r.size() == 2;                                            // two linear factors
// (x - 4294967296) and (x + 4294967296), each with multiplicity 1.

// The honest budget refusal, and the domain_error / empty-list conventions:
factor_over_Q(BigRationalPoly::zero()).error() == MathError::domain_error;
factor_over_Q(bpoly({"5"})).value().empty();  // nonzero constant: no non-unit factors
```

## See also

- [`nimblecas.factor`](factor.md) — the `int64`-`RationalPoly`,
  overflow-checked sibling this module big-backs; use it when coefficients
  fit `int64`.
- [`nimblecas.bigratpoly`](bigratpoly.md) — the unbounded `Q[x]` operand and
  result type.
- [`nimblecas.bigrational`](bigrational.md) — the exact unbounded fraction
  field underlying every layer.
- [Documentation hub](../Index.md)
