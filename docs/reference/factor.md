# `nimblecas.factor` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/factor/factor.cppm`

Exact **factorization of a polynomial over the rationals `Q[x]` into irreducibles**
(ROADMAP §7.21). Given `p` in `Q[x]`, `factor_over_Q_int64` returns the irreducible
factors of `p` with their multiplicities, using **Yun's square-free
factorization** followed by **Zassenhaus' algorithm** on each square-free factor.
The work is done by [`bigfactor`](bigfactor.md) on unbounded integers, and the
factors are narrowed back to `int64`. Everything is exact and finite — no floating point.

```cpp
import nimblecas.factor;
```

Depends on [`core`](core.md), [`polynomial`](polynomial.md),
[`ratpoly`](ratpoly.md) and [`bigfactor`](bigfactor.md).

The suffix `_int64` marks a result that has to fit into 64 bits. Earlier the name had no suffix: `factor_over_Q`. This name is now the function without a limit in [`bigfactor`](bigfactor.md).

## Why this module exists

Neither of the two factorization tools that precede it splits a polynomial into
irreducibles:

- [`rational_roots`](roots.md) recovers only the **linear** factors that
  correspond to rational roots.
- [`square_free_factorization`](polynomial.md) (Yun) separates **repeated**
  factors but leaves each square-free part whole.

The gap is a **reducible, square-free polynomial with no rational roots** — for
example `(x^2 - 2)(x^3 - 2) = x^5 - 2x^3 - 2x^2 + 4`. It has no rational root to
peel and is already square-free, yet it is not irreducible: it is a quadratic
times a cubic, each solvable by radicals. Root-finding needs that split so a
downstream solver can dispatch each factor to its closed form instead of falling
back to numerics. `factor_over_Q_int64` performs it.

## The pipeline

For `p` in `Q[x]`:

1. **Clear denominators** — multiply by the LCM of the coefficient denominators to
   get an integer polynomial (exact, unbounded).
2. **Primitive part** — divide by the integer content and normalise to a positive
   leading coefficient.
3. **Square-free factorization** (Yun) — `(square-free primitive factor,
   multiplicity)` pairs, pairwise coprime, whose product of `factor^multiplicity`
   is the primitive part.
4. **Zassenhaus** — factor each square-free factor into irreducibles.
5. **Combine** multiplicities.

### Zassenhaus' algorithm

Each square-free primitive factor `f` is factored modulo a prime, using distinct-degree
factorization followed by Cantor–Zassenhaus. The modular factors are Hensel-lifted
past the Mignotte bound. Products of subsets of the lifted factors are then tested for
divisibility of `f` over `Z`, and each factor that divides exactly is split off.
A factor that is irreducible modulo some prime is irreducible over `Q`.

## Normalization convention

Each returned factor is a **primitive integer polynomial** (content `1`) with a
**positive leading coefficient**, lifted into `Q[x]`. Writing `prim(·)` for the
primitive part, the product of the returned factors — each raised to its
multiplicity — equals

```
prim( LCM(denominators of p) · p )
```

i.e. `p` up to a **nonzero rational constant**. The rational constant is the
content and leading rational scale that were folded out in steps 1–2; it is not
returned. So `factor_over_Q_int64(2·p)`, `factor_over_Q_int64(p)` and `factor_over_Q_int64(p/3)`
all give the **same** factors. Multiplicities come entirely from the square-free
stage; distinct square-free factors are pairwise coprime, so an irreducible never
appears in more than one of them.

## The honesty boundary

`factor_over_Q_int64` is **exact and complete over `Q`**: for any input it can process
within budget, it returns a *fully* irreducible factorization — never a
plausible-but-wrong or partially-factored result (Rule 32).

The one incompleteness is deliberate and reported honestly. The subset search in
the recombination step is exponential only for polynomials that split far more
modulo every prime than over `Q`. Its candidate count is capped by an internal
budget of `65536` per square-free factor. Degree and size are capped before any
work:

- a polynomial of degree above `kMaxFactorDegree` (`64`) is refused;
- a polynomial whose coefficients together exceed `kMaxFactorBits` (`8000`) bits
  is refused. The bit count is an estimate from the decimal length of each
  numerator and denominator.

Every refusal returns **`MathError::not_implemented`**, an honest "could not factor
within budget", rather than looping unboundedly or emitting a wrong answer. The
exact arithmetic is unbounded, so the factorization itself never produces
`MathError::overflow`. Only the conversion of the returned factors back to `int64`
([`ratpoly`](ratpoly.md)) can overflow.

## API

```cpp declaration
[[nodiscard]] auto factor_over_Q_int64(const RationalPoly& p)
    -> Result<std::vector<std::pair<RationalPoly, std::int64_t>>>;
```

| Function | Description |
| :--- | :--- |
| `factor_over_Q_int64(p)` | Irreducible factors of `p` over `Q`, each paired with its multiplicity (`>= 1`), in no particular order. Each factor is primitive, content-normalised with a positive leading coefficient, and irreducible over `Q`. The product of `factor^multiplicity` equals `prim(LCM(denominators)·p)` (see [Normalization](#normalization-convention)). |

## Error model

| Condition | Error |
| :--- | :--- |
| `p` is the zero polynomial (every value is a root) | `MathError::domain_error` |
| Degree above `kMaxFactorDegree` (`64`), or coefficient bits above `kMaxFactorBits` (`8000`) | `MathError::not_implemented` |
| A pathological input whose subset search exceeds its internal budget | `MathError::not_implemented` |
| A returned factor, or a coefficient of it, does not fit an `int64` rational | `MathError::overflow` |

A **nonzero constant** has no non-unit factors and returns an **empty list** — not
an error.

## Worked example

The headline case (integer polynomials given low-degree-first, the `RationalPoly`
convention where `coeffs[i]` is the coefficient of `x^i`):

```cpp
import nimblecas.factor;
import nimblecas.ratpoly;
using namespace nimblecas;

// (x^2 - 2)(x^3 - 2) = x^5 - 2x^3 - 2x^2 + 4      coeffs {4, 0, -2, -2, 0, 1}
factor_over_Q_int64(/* x^5 - 2x^3 - 2x^2 + 4 */).value();
//   -> { (x^2 - 2, 1), (x^3 - 2, 1) }
//      no rational roots, yet it splits into a quadratic and a cubic —
//      each then solvable by radicals.
```

More cases from `tests/factor_tests.cpp`:

```cpp
factor_over_Q_int64(/* x^2 - 1 */).value();        // { (x - 1, 1), (x + 1, 1) }
factor_over_Q_int64(/* x^2 - 2 */).value();        // { (x^2 - 2, 1) }        irreducible
factor_over_Q_int64(/* x^3 - 3x + 2 */).value();   // { (x - 1, 2), (x + 2, 1) }
factor_over_Q_int64(/* x^4 + 1 */).value();        // { (x^4 + 1, 1) }        irreducible
factor_over_Q_int64(/* x^4 - 1 */).value();        // { (x-1,1), (x+1,1), (x^2+1,1) }

factor_over_Q_int64(RationalPoly{}).error();       // MathError::domain_error (zero poly)
factor_over_Q_int64(/* 5 */).value();              // { }  nonzero constant: no factors
```

## See also

- [`nimblecas.polynomial`](polynomial.md) — the integer ring `Z[x]`, `divide_exact`,
  primitive parts, and the Yun `square_free_factorization` this module builds on.
- [`nimblecas.ratpoly`](ratpoly.md) — the exact `Q[x]` substrate (`Rational`,
  `RationalPoly`) over which Lagrange interpolation is carried out.
- [`nimblecas.roots`](roots.md) — rational roots (the linear factors of this
  factorization).
- [`nimblecas.bigfactor`](bigfactor.md) — the unbounded-integer factorization this
  module narrows.
- [`nimblecas.solve`](solve.md) — the consumer: closed-form radical roots, which
  uses this factorization so a reducible degree `>= 5` factor is solved by radicals
  rather than numerically.
- [Documentation hub](../Index.md)
```
