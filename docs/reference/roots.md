# `nimblecas.roots` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/roots/roots.cppm`

A first slice of **analytical equation solving** (ROADMAP §7.21). Given a
polynomial `p` over the rationals `Q[x]`, `rational_roots` returns every
**rational** root of `p` together with its multiplicity. The rational roots are the
linear factors of the factorization of `p` over `Q` (see [`bigfactor`](bigfactor.md)),
so no divisors are enumerated and no intermediate value is held in a fixed-width
integer. A confirmed root `r` is **deflated** out by dividing `(x - r)` repeatedly over
[`RationalPoly`](ratpoly.md) to recover its multiplicity.

```cpp
import nimblecas.roots;
```

The functions for real roots (`isolate_real_roots`, `refine_root`, `count_real_roots`, `sturm_sequence`, `RootInterval`) are in the interface
`nimblecas.roots.real_roots`, those for rational roots in `nimblecas.roots`.

Depends on [`core`](core.md), [`ratpoly`](ratpoly.md), [`bigfactor`](bigfactor.md),
and the big-integer, big-rational and big-polynomial modules it builds on.

## Scope

Only **rational** roots are returned. Irrational and complex roots — radical /
Cardano (cubic) / Ferrari (quartic) closed forms, and a symbolic `RootOf` for the
unsolvable-in-radicals case — are a **planned extension** and are not produced
here. A polynomial such as `x^2 + 1` (complex roots) or `x^2 - 2` (irrational
roots) therefore reports **no roots** — an empty vector, not an error.

## The overflow contract

Following the rest of the engine, arithmetic is **exact** and
**overflow-checked** (Rule 32). `evaluate` uses checked `int64` rational arithmetic
and returns `MathError::overflow` when a value does not fit, rather than wrapping.
This mirrors the checked-`gcd` guard in [`ratpoly`](ratpoly.md). `rational_roots`
works in unbounded `BigRational` arithmetic, so intermediate values cannot overflow;
only a root itself that does not fit an `int64` rational is `MathError::overflow`.

## API

```cpp declaration
[[nodiscard]] auto evaluate(const RationalPoly& p, const Rational& x)
    -> Result<Rational>;

[[nodiscard]] auto rational_roots(const RationalPoly& p)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>>;
```

### `evaluate`

Evaluate `p` at `x` by **Horner's method**, folding from the highest-degree
coefficient down (`acc = acc·x + c_i`). The zero polynomial evaluates to `0`.
Fails only with `MathError::overflow` when the exact `int64` rational arithmetic
wraps.

### `rational_roots`

All **distinct** rational roots of `p`, each paired with its multiplicity
(`>= 1`). Roots are returned in **ascending order**. Only rational roots are
found (see [Scope](#scope)).

The algorithm:

1. Reject the zero polynomial (`MathError::domain_error`); a nonzero constant has
   no roots and yields an empty vector.
2. Refuse a polynomial whose degree exceeds `kMaxRootDegree` (`64`) with
   `MathError::not_implemented`.
3. Factor `p` over `Q` with `factor_over_Q` ([`bigfactor`](bigfactor.md)). Any
   factorization error is returned unchanged.
4. Each irreducible factor of degree 1 gives one root; its multiplicity is the
   multiplicity of that factor. Factors of degree greater than 1 contribute no roots.
5. Sort the roots ascending and narrow each to an `int64` rational; a root that
   does not fit is `MathError::overflow`.

## Real-root isolation (Sturm)

```cpp declaration
struct RootInterval { BigRational lo; BigRational hi; };   // exactly one distinct root in (lo, hi]

[[nodiscard]] auto sturm_sequence(const BigRationalPoly& p) -> Result<std::vector<BigRationalPoly>>;
[[nodiscard]] auto count_real_roots(const BigRationalPoly& p, const BigRational& a,
                                    const BigRational& b) -> Result<std::size_t>;
[[nodiscard]] auto isolate_real_roots(const BigRationalPoly& p) -> Result<std::vector<RootInterval>>;
[[nodiscard]] auto refine_root(const BigRationalPoly& p, const RootInterval& iv,
                               const BigRational& width) -> Result<RootInterval>;
```

An irrational real root is identified **exactly** by its polynomial plus an isolating
interval with rational endpoints that contains exactly one distinct real root — the
standard exact representation of a real algebraic number. Pair it with
[`algnum`](algnum.md)'s `NumberField` (which proves the minimal polynomial irreducible)
for arithmetic in `Q(alpha)`.

- `sturm_sequence` works on the square-free part `p / gcd(p, p')`, so counts are of
  **distinct** roots; a constant or zero polynomial is `domain_error`.
- `count_real_roots(p, a, b)` is the Sturm count of distinct roots in `(a, b]`
  (`a < b`, else `domain_error`).
- `isolate_real_roots` bisects the Cauchy interval `(-B, B]`,
  `B = 1 + max |a_i / a_n|`, until every piece holds one root; intervals come back
  in increasing order.
- `refine_root` bisects an isolating interval to width `<= width`; if a bisection
  point is itself a root the interval collapses to that exact rational point.
- Budgets: `sturm_sequence`, and so `count_real_roots`, `isolate_real_roots` and
  `refine_root`, returns `MathError::not_implemented` when `p` has degree above
  `kMaxRootDegree` (`64`) or its coefficients together exceed `kMaxRootBits`
  (`20000`) bits. The bit count is an estimate from the decimal length of each
  numerator and denominator. `refine_root` returns `not_implemented` when reaching
  the requested width would take more than `kMaxRefineSteps` (`4096`) bisections.

**Honesty boundary.** Everything is exact over the unbounded rationals
(`BigRational` cannot overflow) and no floating point decides anything; a root is
never returned as a decimal. The cost is that refinement is bisection (one bit per
step) — fine for the tens of digits a reference value needs.

## Error model

| Condition | Error |
| :--- | :--- |
| `p` is the zero polynomial (every value is a root) | `MathError::domain_error` |
| `p` has degree above `kMaxRootDegree` (`64`) in `rational_roots` | `MathError::not_implemented` |
| Degree or bit budget exceeded in the Sturm functions, or `refine_root` step budget exceeded | `MathError::not_implemented` |
| A root returned by `rational_roots`, or a value returned by `evaluate`, does not fit an `int64` rational | `MathError::overflow` |
| `evaluate` on a polynomial of degree above `4096` whose `int64` Horner recursion overflows | `MathError::not_implemented` |

`rational_roots` also returns any error from the factorization it runs over `Q`
([`bigfactor`](bigfactor.md)).

A nonzero constant, and any polynomial with no rational roots, return an **empty
vector** — not an error.

## Worked examples

From `tests/roots_tests.cpp` (integer polynomials given low-degree-first, the
`RationalPoly` convention: `coeffs[i]` is the coefficient of `x^i`):

```cpp
import nimblecas.roots;
import nimblecas.ratpoly;
using namespace nimblecas;

// (x-1)(x-2)(x+3) = x^3 - 7x + 6      coeffs {6, -7, 0, 1}
rational_roots(/* x^3 - 7x + 6 */).value();
//   -> { (-3, 1), (1, 1), (2, 1) }   three simple roots, ascending

// (x-1)^2 (x+2) = x^3 - 3x + 2        coeffs {2, -3, 0, 1}
rational_roots(/* x^3 - 3x + 2 */).value();
//   -> { (-2, 1), (1, 2) }           root 1 has multiplicity 2

// x^2 + 1                             coeffs {1, 0, 1}
rational_roots(/* x^2 + 1 */).value();
//   -> { }                           complex roots: none rational

// 2x^2 - 2 = 2(x-1)(x+1)             coeffs {-2, 0, 2}
rational_roots(/* 2x^2 - 2 */).value();
//   -> { (-1, 1), (1, 1) }           common factor 2 cleared first

// 2x - 1                              coeffs {-1, 2}
rational_roots(/* 2x - 1 */).value();
//   -> { (1/2, 1) }                  a fractional root p/q

// x^2 (x - 1)                         coeffs {0, 0, -1, 1}
rational_roots(/* x^3 - x^2 */).value();
//   -> { (0, 2), (1, 1) }            zero root with multiplicity

// degenerate inputs
rational_roots(RationalPoly{}).error();   // MathError::domain_error (zero poly)
rational_roots(/* 5 */).value();          // { }  nonzero constant: no roots
```

## See also

- [`nimblecas.ratpoly`](ratpoly.md) — the exact `Q[x]` substrate (`Rational`,
  `RationalPoly`, division-with-remainder) this module tests and deflates over.
- [`nimblecas.polynomial`](polynomial.md) — the integer ring `Z[x]` and its
  square-free factorization.
- [`nimblecas.resultant`](resultant.md) — discriminant-based repeated-root
  detection over `Q[x]`.
- [Documentation hub](../Index.md)
