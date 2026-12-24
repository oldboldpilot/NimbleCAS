# `nimblecas.angular_momentum` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/angular_momentum/angular_momentum.cppm`, `src/angular_momentum/angular_momentum.cpp`

Coupling of angular momenta. The coefficients are exact: each is a `SignedRoot`, a number ±sqrt(p/q).
Phases follow Condon and Shortley; the symbols are those of DLMF chapter 34.

| Function | Result | Limit |
|---|---|---|
| `clebsch_gordan(j1, m1, j2, m2, j, m)` | <j1 m1 j2 m2 \| j m> | j up to 200 |
| `wigner_3j`, `wigner_6j` | the symbols | j up to 200 |
| `racah_w(a, b, c, d, e, f)` | Racah's W | j up to 200 |
| `wigner_9j(rows)` | the symbol, nine entries by rows | j up to 50 |
| `gaunt` | integral of three spherical harmonics, as a double | l up to 200 |
| `wigner_small_d`, `wigner_big_d` | rotation matrix elements, as doubles; error below 1e-11 | j up to 200 |
| `ladder_coefficient(j, m, raise)` | sqrt(j(j+1) - m(m ± 1)) | |
| `coupled_momenta(j1, j2)` | the values \|j1 - j2\| .. j1 + j2 | |
| `lande_factor(l, s, j, g_l, g_s)` | exact g factor | |

## `SignedRoot`

Every coefficient is a `SignedRoot`: an exact number `sign * sqrt(square)`, with `square` a rational.

| Member | Meaning |
| :--- | :--- |
| `SignedRoot::make(coefficient, radicand)` | `coefficient * sqrt(radicand)`. Domain error for a negative radicand. |
| `sign()` | The sign, -1, 0 or 1. |
| `square()` | The rational under the root. |
| `multiply(other)` | The exact product of two signed roots. |
| `to_double()` | The value as a double, within a few units in the last place. 0 when the square is below the range of double. |
| `to_string()` | The exact form, such as `-sqrt(2/35)`. |

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument that is not a multiple of 1/2, j < 0, \|m\| > j, j - m not an integer, an angle that is not finite |
| `overflow` | j above the limit |

A selection rule that is not met is no error: the coefficient is 0.

## Example

Copied from `tests/angular_momentum_tests.cpp`. The `is` helper compares the text of a `SignedRoot`:

```cpp
import nimblecas.ratpoly.rational;

auto h(std::int64_t n) -> Rational { return Rational::make(n, 2).value(); }
auto i(std::int64_t n) -> Rational { return Rational::from_int(n); }
auto text(const Result<SignedRoot>& r) -> std::string {
    return r ? r->to_string() : std::string{to_string_view(r.error())};
}
auto is(TestContext& t, const Result<SignedRoot>& r, std::string_view want) -> void {
    t.expect(text(r) == want, std::format("{}, not {}", text(r), want));
}

is(t, clebsch_gordan(h(3), h(1), i(1), i(0), h(5), h(1)), "sqrt(3/5)");
```

The Clebsch-Gordan coefficient <3/2 1/2; 1 0 | 5/2 1/2> is `sqrt(3/5)`, and the test passes when its text is `sqrt(3/5)`.

## Tests

Reference values are from SymPy. The fuzz laws check the definitions and not the formula used: ladder
operators, recoupling of three and four momenta as sums over projections, and composition of rotations.
