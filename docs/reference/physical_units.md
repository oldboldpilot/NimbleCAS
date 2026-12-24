# `nimblecas.physical_units` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/physical_units/physical_units.cppm`

Units and dimensional analysis: exact conversion of units, the dimensions of expressions, and Buckingham's theorem.
The units are those of nimblecas.units (see [units.md](units.md)), which includes quantities with a power of pi or a measured constant in their size.
The functions parse_unit and conversion_factor return not_implemented for a factor that is not rational, such as that of deg and Da, and parse_unit returns not_implemented for a base unit that is not one of the SI, as bit and USD.
The function convert_unit converts all units, with the result rounded to double.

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

The names and definitions of units are listed in [units.md](units.md). The units are read by the standard table, as `units::UnitTable::parse` reads them, and a name in that table is read as such before a prefix is tried, so `min` is a minute.

## Limits

- The limits on powers of a unit text, symbols, and parentheses are those of [units.md](units.md).
- `dimensionless_groups` and `product_formula` take 1 to 100 variables.
- In `dimension_of`, a power of a quantity with a dimension needs a rational constant as its exponent. An exponent
  of type `double` has to be a multiple of 1/1024. The constant 0 alone has no dimension.
- A temperature scale with an offset, degC or degF, cannot be part of a product.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `syntax_error` | Text that is not a unit, or a unit that is not known, such as `parsnip`. A product after a division without parentheses, such as `J/mol K` |
| `domain_error` | Dimensions that do not agree, or a temperature scale with an offset inside of a product |
| `overflow` | Powers or parentheses above the limits, or a number above the range of `double` |
| `not_implemented` | `dimension_of`: a power that is not a rational constant. `parse_unit`, `conversion_factor`: a factor that is not rational, as that of deg and Da. `parse_unit`: a base unit that is not one of the SI, as bit and USD |
| `undefined_value` | `product_formula`: the exponents are not unique |

## Example

The tests use the helpers `near` and `dimension`, defined in the anonymous namespace of
`tests/physical_units_tests.cpp`. `near` checks that the relative error of `got` against `want` is within 1e-14.
`dimension` gives the powers of a unit text. The lines below are copied from the tests:

```cpp
import nimblecas.bigrational;

auto near(TestContext& t, double got, double want, std::string_view what) -> void { t.expect(std::abs(got - want) <= 1e-14 * std::abs(want), std::format("{}: {}, not {}", what, got, want)); }
auto dimension(std::string_view unit) -> UnitPowers { return parse_unit(unit).value().powers; }
near(t, convert_unit(1, "psi", "Pa").value(), 6894.757293168361, "psi");
// The period of a pendulum of the length l: l^(1/2) g^(-1/2), whatever the mass.
const std::array pendulum{dimension("m"), dimension("m/s^2"), dimension("kg")};
t.expect(product_formula(dimension("s"), pendulum).value() == std::vector{BigRational::from_string("1/2").value(), BigRational::from_string("-1/2").value(), BigRational{}}, "a pendulum");
```

## See also

[units.md](units.md), [quantities.md](quantities.md), [level_units.md](level_units.md)
