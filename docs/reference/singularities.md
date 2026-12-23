# `nimblecas.singularities` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/singularities/singularities.cppm`, `src/singularities/singularities.cpp`

Isolated singularities of a function of one complex variable: their kinds, orders and residues,
Laurent coefficients at a point and in an annulus, and the zeros and singular points in a disc.
Everything is exact.

```cpp
import nimblecas.singularities;
```

Depends on [`core`](core.md) and [`symbolic`](symbolic.md).

## Results

- `SingularityKind` is `removable`, `pole` or `essential`. `removable` covers every point where the
  function is analytic, or becomes so with one value.
- `Singularity` has the fields `point` (an `Expr`), `kind`, `order` and `residue`.
  - `order` is the exponent of the first nonzero Laurent coefficient: -m for a pole of order m, and
    m for a zero of order m. It is 0 for an essential singularity and for the zero function.
  - `residue` is a `std::optional<Expr>`. It is empty where the residue of an essential singularity
    is an infinite sum.
- `ComplexZero` has the fields `point` and `multiplicity`. `complex_zeros` returns them.

## Functions

- `singularity_at(f, z, point)` returns `Result<Singularity>`: the kind, order and residue of `f`
  at `point`.
- `complex_residue(f, z, point)` returns `Result<Expr>`: the residue of `f` at `point`.
- `residue_at_infinity(f, z)` returns `Result<Expr>`: the residue of `-f(1/w)/w^2` at `w = 0`. With
  it, the residues of a function with finitely many singular points add up to 0.
- `laurent_coefficients(f, z, point, from, to)` returns `Result<std::vector<Expr>>`: the
  coefficients of `(z - point)^n` for `n` from `from` to `to`, in the series that holds near `point`.
- `annulus_coefficients(f, z, point, radius, from, to)` returns `Result<std::vector<Expr>>`: the
  same, for the series that holds in the annulus `radius < |z - point|` up to the next singularity.
- `isolated_singularities(f, z, centre, radius)` returns `Result<std::vector<Singularity>>`: every
  singular point in the closed disc, removable ones included, by growing distance from `centre`.
- `complex_zeros(f, z, centre, radius)` returns `Result<std::vector<ComplexZero>>`: every zero in
  the closed disc.

`centre` is a `std::complex<double>`. `from` and `to` are `std::int64_t`, with
`-64 <= from <= to <= 64`.

## Errors

- `domain_error`: a function that is nowhere analytic (`abs`, `conj`, `re`, `im`, `arg`); a point
  that depends on `z`; `z` empty or `i`; a negative or infinite radius; `from` and `to` outside the
  range above, or `from > to`; an annulus whose inner circle a singularity crosses; `complex_zeros`
  of 0.
- `division_by_zero`: a denominator that is identically zero.
- `not_implemented`: a branch point, or a point on a cut of `ln`, `sqrt` or a power; a singularity
  that is not isolated, such as that of `tan(1/z)` at 0; a function not listed below; a decision
  not reached; coefficients that grow too large; more than 1000 points in `isolated_singularities`;
  a residue that is an infinite sum, in `complex_residue`.

## Limits

- Understood: `+`, `*` and powers, `exp`, `ln`, `sqrt`, the circular and hyperbolic functions, and
  `atan`, `atanh`, `asin`, `asinh` and `acos`.
- An exponential or a sine of something with a pole is an essential singularity. It is recognised
  as long as the function is a sum of products of such factors.
- A coefficient counts as zero, or as nonzero, only when that is proved. Otherwise the call is
  refused.
- `isolated_singularities` needs denominators that are products of polynomials solvable exactly:
  of degree at most 4 after factoring, or of the form `z^n + c`. It also takes polynomials in
  `exp(a z)` for one `a`, which covers the circular and hyperbolic functions of `a z + b`.
- Every symbol other than `z` is a real parameter. `i` is the imaginary unit, and `pi` and `e` are constants.

## Example

```cpp
import nimblecas.reader;
import nimblecas.singularities;

auto read = [](std::string_view s) { return parse(s).value(); };
complex_residue(read("1/(z^2 + 1)"), "z", read("i"));  // -i/2
singularity_at(read("1/sin(z)^2"), "z", read("0"));    // a pole of order 2, residue 0
```

## Tests

`tests/singularities_tests.cpp` checks residues and Laurent series from Ahlfors, Complex Analysis,
section 5.1, and Brown and Churchill, Complex Variables, chapters 5 to 7. Each is derived by hand
and checked with sympy 1.14. The file covers kinds and orders, annulus series, singularities and
zeros in discs, and the refusals.

`tests/fuzz/singularities_fuzz.cpp` builds products of simple factors, some of them exponentials
with a pole inside. It checks the coefficients against integrals over small circles, and the
residues in a disc against the integral over its circle. It checks `complex_zeros` against the
winding number of the function, and `residue_at_infinity` through the rule that the residues add
up.
