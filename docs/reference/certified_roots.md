# `nimblecas.certified_roots` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/certified_roots/certified_roots.cppm`, `src/certified_roots/certified_roots.cpp`

All zeros of functions and systems in a box, and of polynomials in the plane, with proofs.
Each proved zero comes with an interval that holds it, or with a disc that holds it.

```cpp
import nimblecas.certified_roots;
```

Depends on [`core`](core.md) and [`interval_arithmetic`](interval_arithmetic.md) in the interface,
and on [`matrix_functions`](matrix_functions.md) inside.

## Choosing a function

| Function | Use it for | Method |
|---|---|---|
| `enclose_roots` | the zeros of `f` in a finite range | divides the range, discards the parts where the interval values exclude 0, proves a zero with the Krawczyk operator |
| `enclose_solutions` | the solutions of `f_1 = .. = f_n = 0` in a finite box, n from 1 to 20 | divides the box, discards the parts the same way, proves a solution with the Krawczyk operator |
| `polynomial_root_discs` | all complex zeros of a polynomial | the iteration of Aberth and Ehrlich gives approximate zeros; Smith's theorem proves discs around them |

The derivatives for `enclose_roots` and `enclose_solutions` come from `EnclosedJet`.
All radii in `polynomial_root_discs` are computed in interval arithmetic.

## Options

The options are a `RootSearchOptions`, used by `enclose_roots` and `enclose_solutions`:

| Field | Default | Meaning |
|---|---|---|
| `width` | 1e-10 | Stop dividing a box when every side is at most this times `max(1, abs(x))`. Between 1e-15 and 1. |
| `max_boxes` | 200000 | The number of boxes to examine. Above 0. |

`polynomial_root_discs` takes no options.

## Signatures

The declarations from `src/certified_roots/certified_roots.cppm`, in the namespace `nimblecas`. Comments are left out. The prose above covers them.

```cpp declaration
[[nodiscard]] auto enclose_roots(const EnclosedFunction& f, const RealEnclosure& range, const RootSearchOptions& options = {}) -> Result<EnclosedRoots>;
[[nodiscard]] auto enclose_solutions(const EnclosedSystem& system, const RootBox& box, const RootSearchOptions& options = {}) -> Result<EnclosedRoots>;
[[nodiscard]] auto polynomial_root_discs(std::span<const std::complex<double>> coefficients) -> Result<std::vector<RootDisc>>;
```

## Results and types

| Name | Meaning |
|---|---|
| `RootBox` | One `RealEnclosure` for each variable. |
| `EnclosedRoots` | `proved`: boxes that each hold exactly one zero, which is simple, in ascending order of the first variable. `undecided`: boxes where no zero could be proved or excluded. Every zero of the search box is in one of the two lists. |
| `EnclosedFunction` | A function of one variable, given as `EnclosedJet(const EnclosedJet&)`. |
| `EnclosedSystem` | The functions `f_1 .. f_n`, given as `std::vector<EnclosedJet>(std::span<const EnclosedJet>)`. A constant may have an empty gradient. |
| `RootDisc` | `centre`, `radius` and `count`: a disc that holds exactly `count` zeros, with their multiplicity. |

`polynomial_root_discs` returns disjoint discs that hold all the zeros of the polynomial. The
coefficients are taken as exact. Discs of zeros too close to separate are united. Leading coefficients that are 0 are ignored.

## Errors

| Error | When |
|---|---|
| `domain_error` | `enclose_roots`: an infinite range, bad options, or an empty function. `enclose_solutions`: bad options, a box with no variables, more than 20 variables or a side that is not finite, no system, or a system that does not return n functions with n derivatives each. `polynomial_root_discs`: the zero polynomial, a coefficient that is not finite, or a degree above 200. |
| `not_converged` | `enclose_roots` and `enclose_solutions` when `max_boxes` is exceeded. |
| `overflow` | `polynomial_root_discs` when the discs cannot be computed in double precision. |

## Limits

- A multiple zero can never be proved by `enclose_roots`. It ends in `undecided`.
- A zero next to points where the function has no value can end in `undecided` too.
- A proved interval around a zero at an end of the range can reach over that end by the width.
- The number of boxes grows exponentially with the number of variables.
- The proof is as certain as the elementary functions of `interval_arithmetic`.
- A double zero of a polynomial, away from 0, gives a disc with radius of about 1e-8 or more
  (measurement conditions not stated). Rounding of 1e-16 moves the zero by that much. A double zero
  at 0 gives a disc of radius 0.
- For exact isolation of the real zeros of a rational polynomial, use `isolate_real_roots` of
  [`roots`](roots.md).

## Example

```cpp
import nimblecas.interval_arithmetic;

using Complex = std::complex<double>;

// cos x = x on [-10, 10]: one zero, 0.73908513321516064.
enclose_roots([](const EnclosedJet& x) { return enclose_cos(x) - x; }, {-10.0, 10.0});

// x^2 + y^2 = 4 and x y = 1 in the box [-5, 5] x [-5, 5]: four solutions.
enclose_solutions([](std::span<const EnclosedJet> x) {
        return std::vector{enclose_square(x[0]) + enclose_square(x[1]) - 4.0, x[0] * x[1] - 1.0}; },
        {{-5.0, 5.0}, {-5.0, 5.0}});

// z^3 = 1: three discs, each with one zero.
polynomial_root_discs(std::vector<Complex>{-1.0, 0.0, 0.0, 1.0});
```

## Tests

`tests/certified_roots_tests.cpp` compares with zeros in closed form. The zero of `cos x = x` is from
mpmath. It also checks zeros that are not simple, systems, discs and refusals.
`tests/fuzz/certified_roots_fuzz.cpp` draws functions with known zeros: products of factors, sines,
a line and a circle, and polynomials with Gaussian integers as zeros. It requires that every simple
zero is proved once, and that none is lost.
