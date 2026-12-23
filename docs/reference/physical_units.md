# `nimblecas.physical_units` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/physical_units/physical_units.cppm`

Units and dimensional analysis: exact conversion of units, the dimensions of expressions, and Buckingham's theorem.
The factors are exact rational numbers, so units with an irrational or a measured factor, such as the degree or the
dalton, are not known.

References: The International System of Units (9th edition, 2019); NIST Special Publication 811;
Buckingham, Phys. Rev. 4 (1914) 345.

| Group | Name | What it is |
|---|---|---|
| Units | `UnitPowers` | The alias `std::array<Rational, 7>`, the powers of kg, m, s, A, K, mol and cd |
| Units | `PhysicalUnit` | A unit with `powers` (a `UnitPowers`), `factor` (one of it is `factor` of the coherent SI unit, exactly) and `offset`. The offset is for degC and degF only: the value in K is `factor` times the number, plus `offset` |
| Units | `parse_unit` | The `PhysicalUnit` of a text: a product such as `kg m^2/s^2`, `kJ/(mol K)` or `1/s`. Symbols take integer powers from -100 to 100, separated by spaces or `*`, with `/` and parentheses. A product after a division needs parentheses: `J/mol K` is a `syntax_error` |
| Units | `dimension_name` | The text of a dimension: `kg m^2 s^-2`, `m^(1/2)`, or `1` for no dimension |
| Units | `convert_unit` | The number with the value `value` in the unit `to`, for a unit `from`, as a `double`. The ratio is rounded to `double`. `domain_error` when the dimensions differ |
| Units | `conversion_factor` | One `from` in units of `to`, exactly, as a `BigRational`. For temperature scales that is the ratio of the sizes of a degree |
| Dimensions | `dimension_of` | The dimension of an expression whose symbols have the dimensions in the `symbols` map. The terms of a sum have to agree. A power of a quantity with a dimension needs a rational constant as its exponent. The arguments of functions other than `sqrt`, `cbrt` and `abs` have no dimension. The constant 0 agrees with every dimension |
| Dimensions | `dimensionless_groups` | A basis of the exponents `e` for which the product of the `v_i^e_i` has no dimension. There are as many as the variables, less the rank of the table of their powers. Exponents are whole numbers with no common divisor, and the first one that is not 0 is positive |
| Dimensions | `product_formula` | The exponents `a` for which the dimension of the target equals that of the product of the `v_i^a_i`. `domain_error` when there are none, and `undefined_value` when they are not unique |

## Known units

`parse_unit` knows the units below. The value is in the coherent SI units. A name in this list is read as such before
a prefix is tried, so `min` is a minute.

| Unit | Value in SI units | Takes a prefix |
|---|---|---|
| `m` | 1 m | yes |
| `g` | 10^-3 kg | yes |
| `s` | 1 s | yes |
| `A` | 1 A | yes |
| `K` | 1 K | yes |
| `mol` | 1 mol | yes |
| `cd` | 1 cd | yes |
| `rad` | 1 | yes |
| `sr` | 1 | yes |
| `Hz` | 1 s^-1 | yes |
| `N` | 1 kg m s^-2 | yes |
| `Pa` | 1 kg m^-1 s^-2 | yes |
| `J` | 1 kg m^2 s^-2 | yes |
| `W` | 1 kg m^2 s^-3 | yes |
| `C` | 1 A s | yes |
| `V` | 1 kg m^2 s^-3 A^-1 | yes |
| `F` | 1 kg^-1 m^-2 s^4 A^2 | yes |
| `ohm` | 1 kg m^2 s^-3 A^-2 | yes |
| `S` | 1 kg^-1 m^-2 s^3 A^2 | yes |
| `Wb` | 1 kg m^2 s^-2 A^-1 | yes |
| `T` | 1 kg s^-2 A^-1 | yes |
| `H` | 1 kg m^2 s^-2 A^-2 | yes |
| `lm` | 1 cd | yes |
| `lx` | 1 cd m^-2 | yes |
| `Bq` | 1 s^-1 | yes |
| `Gy` | 1 m^2 s^-2 | yes |
| `Sv` | 1 m^2 s^-2 | yes |
| `kat` | 1 mol s^-1 | yes |
| `L` | 10^-3 m^3 | yes |
| `l` | 10^-3 m^3 | yes |
| `t` | 10^3 kg | yes |
| `bar` | 10^5 kg m^-1 s^-2 | yes |
| `eV` | 1602176634 × 10^-28 kg m^2 s^-2 | yes |
| `min` | 60 s | no |
| `h` | 3600 s | no |
| `d` | 86400 s | no |
| `au` | 149597870700 m | no |
| `atm` | 101325 kg m^-1 s^-2 | no |
| `torr` | 101325/760 kg m^-1 s^-2 | no |
| `mmHg` | 133.322387415 kg m^-1 s^-2 | no |
| `cal` | 4.184 kg m^2 s^-2 | no |
| `in` | 0.0254 m | no |
| `ft` | 0.3048 m | no |
| `yd` | 0.9144 m | no |
| `mi` | 1609.344 m | no |
| `lb` | 0.45359237 kg | no |
| `oz` | 0.028349523125 kg | no |
| `lbf` | 4.4482216152605 kg m s^-2 | no |
| `psi` | 44482216152605/6451600000 kg m^-1 s^-2 | no |
| `BTU` | 1055.05585262 kg m^2 s^-2 | no |
| `hp` | 745.69987158227022 kg m^2 s^-3 | no |
| `degC` | 1 K, with offset 273.15 K | no |
| `degF` | 5/9 K, with offset 2298.35/9 K | no |
| `degR` | 5/9 K | no |

The prefixes, with their powers of ten, are: q 10^-30, r 10^-27, y 10^-24, z 10^-21, a 10^-18, f 10^-15, p 10^-12,
n 10^-9, u 10^-6, m 10^-3, c 10^-2, da 10^1, d 10^-1, h 10^2, k 10^3, M 10^6, G 10^9, T 10^12, P 10^15, E 10^18,
Z 10^21, Y 10^24, R 10^27 and Q 10^30. The prefix u is micro.

## Limits

- The factors are exact rational numbers. Units with an irrational or a measured factor, such as the degree or the
  dalton, are not known.
- The symbols of a unit text take integer powers from -100 to 100.
- A unit text has at most 200 symbols, counted with their powers, and 50 nested parentheses.
- `dimensionless_groups` and `product_formula` take 1 to 100 variables.
- In `dimension_of`, a power of a quantity with a dimension needs a rational constant as its exponent. An exponent
  of type `double` has to be a multiple of 1/1024. The constant 0 alone has no dimension.
- A temperature scale with an offset, degC or degF, cannot be part of a product.
- The prefixes run from q (10^-30) to Q (10^30).

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `syntax_error` | `parse_unit`, and the conversions that read unit text. Examples: a unit that is not known, such as `furlong`, or a product after a division without parentheses, such as `J/mol K` |
| `domain_error` | Dimensions that do not agree, in `convert_unit`, `conversion_factor` and `dimension_of`. Also a temperature scale with an offset inside a product, such as `J/degC`, and a symbol that is not in the table of `dimension_of` |
| `overflow` | Powers or parentheses above the limits, such as `m^101`, or a converted number above the range of `double` |
| `not_implemented` | `dimension_of`, for a power that is not a rational constant, such as `h^a` when `h` has a dimension |
| `undefined_value` | `product_formula`, when the exponents are not unique |

## Example

The tests use the helpers `near` and `dimension`, defined in the anonymous namespace of
`tests/physical_units_tests.cpp`. `near` checks that the relative error of `got` against `want` is within 1e-14.
`dimension` gives the powers of a unit text. The lines below are copied from the tests:

```cpp
auto near(TestContext& t, double got, double want, std::string_view what) -> void { t.expect(std::abs(got - want) <= 1e-14 * std::abs(want), std::format("{}: {}, not {}", what, got, want)); }
auto dimension(std::string_view unit) -> UnitPowers { return parse_unit(unit).value().powers; }
near(t, convert_unit(1, "psi", "Pa").value(), 6894.757293168361, "psi");
// The period of a pendulum of the length l: l^(1/2) g^(-1/2), whatever the mass.
const std::array pendulum{dimension("m"), dimension("m/s^2"), dimension("kg")};
t.expect(product_formula(dimension("s"), pendulum).value() == std::vector{BigRational::from_string("1/2").value(), BigRational::from_string("-1/2").value(), BigRational{}}, "a pendulum");
```

## Verification

`tests/physical_units_tests.cpp` checks known answers. Its header says that they come from the SI brochure (9th
edition), NIST SP 811 (appendix B), and the textbook examples of dimensional analysis. The tests cover these cases:

- Conversions: miles per hour, psi, horsepower, a film coefficient, atmospheres in mmHg, kilowatt hours,
  electronvolts, and the Celsius, Fahrenheit and Rankine scales. Exact factors for `in` to `ft`, `yd^3` to `in^3`,
  prefixes, `min`, `mmol`, `dam` and `dm`. Refused texts: a product after a division without parentheses, an unknown
  unit, an exponent of 101, empty text, unbalanced parentheses, and `kmin`. A conversion between different dimensions
  is `domain_error`.
- Dimensions: energy of a mass at a height, roots, and trigonometric and exponential functions of dimensionless
  values. Refused: a sum of different dimensions, `sin` of a length, a power of a length in an exponent, an unknown
  symbol, a sum with a plain number, and a variable power of a quantity with a dimension, which is `not_implemented`.
- Groups: the two groups of a drag problem, the formula of a pendulum period, and the formula of Taylor's blast wave.
  Refused: a target that no product of the variables reaches, a target with more than one formula, and an empty list
  of variables.

`tests/fuzz/physical_units_fuzz.cpp` checks each function with the properties of its definition, on random inputs from
a seed. The checks are these:

- `parse_unit`, `dimension_name`: a random product of units, with powers and spaces, `*` or a final division, parses
  to the stated powers and factor. The same product in parentheses after `m/` gives the inverse. A dimension name
  reads back to the same powers.
- `conversion_factor`, `convert_unit`: the factor is the product's factor, and its inverse is exact. A value converted
  there and back returns within 1e-13 of its relative size. degC to degF is 1.8 times the value plus 32. The same
  product times `m^50` is refused.
- `dimension_of`: a product of symbols with rational powers has the stated dimension. A sum with a square root of the
  same product keeps it. `sin` of a dimensionless ratio is dimensionless. A sum with a different dimension is
  `domain_error`.
- `dimensionless_groups`, `product_formula`: the number of groups is the number of variables less the rank. Each group
  has no dimension, no common divisor, and a positive first nonzero exponent. The groups are independent. A formula
  is found when there are no groups, and is `undefined_value` when there are.
- Any argument: random text, values and expressions give finite results, and a parsed unit never has a factor of
  zero. A list of 101 variables is refused.
