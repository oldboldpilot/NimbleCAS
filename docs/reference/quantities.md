# nimblecas.quantities

Numbers with their units, in arithmetic, in functions, in mixed units and in any system of units. The functions are in `nimblecas::quantities`.

A Quantity of nimblecas.units is an exact number and a unit. Results are exact as long as only rational ratios of units come in; where a power of pi or a measured constant does, the number is that of a double, and the answer says so. The numbers grow with each operation: for long computations convert to double once.

Errors: those of nimblecas.units, and domain_error for dimensions that do not agree. A temperature on a scale with an offset (degC, degF, degRe) can be converted and compared, but not multiplied; for sums and differences see sum_of.

### Conversion

| Name | Purpose |
| :--- | :--- |
| `quantity_of` | A quantity from a number and a unit text. The double stands for the shortest decimal number that is read as it: 0.1 is 1/10. |
| `value_in` | The number with the value of a quantity in a unit, as a double. |
| `convert_quantity` | The quantity in another unit, with exactness and uncertainty from measured constants. |
| `base_units` | The base units of a system. |
| `express_in` | The quantity in a product of powers of given units, as those of `base_units`. |
| `convert_with` | A quantity in a unit of another dimension, with the powers of the constants that make up for it: 1 kg in eV with `c_light`, 1 eV in K with `k_B`, 1 fm in 1/GeV with `h_bar` and `c_light`. |
| `simplify_unit` | The quantity in the fewest units among kg m s A K mol cd, N Pa J W C V F ohm S Wb T H, at most two of the second kind and as few as possible. Dimensions other than those of the SI stay as they are. |

### Arithmetic (exact)

| Name | Purpose |
| :--- | :--- |
| `sum_of` | The sum of two quantities, in the unit of the first. |
| `difference_of` | The difference of two quantities. |
| `product_of` | The product of two quantities. |
| `quotient_of` | The quotient of two quantities. |
| `power_of` | A quantity to a rational power. |
| `compare_quantities` | Which quantity is larger. |
| `evaluate_quantities` | The value of an expression whose symbols are quantities, in kg m s A K mol cd and rounded. A symbol that is not in the list and has an underscore is a constant of the standard table: `c_light`, `k_B`. |

### Mixed units

| Name | Purpose |
| :--- | :--- |
| `split_quantity` | The quantity as a sum of given units. |

### Text

| Name | Purpose |
| :--- | :--- |
| `quantity_text` | The quantity as text, readable again. |
| `rounded_text` | The quantity with a number of significant digits. |
| `mixed_text` | The text of quantities in mixed units. |

### Dimensional analysis

| Name | Purpose |
| :--- | :--- |
| `pi_groups` | Dimensionless groups (Buckingham's theorem). |

### Types

| Name | Purpose |
| :--- | :--- |
| `Converted` | A quantity, exactness flag, and relative uncertainty from measured constants. |
| `UnitSystem` | An enum: si, cgs, foot_pound, foot_slug, atomic, planck, astronomical, particle. |
| `PiGroup` | A product of powers of quantities that is dimensionless. |

## Systems of base units

| System | Base units |
| :--- | :--- |
| si | kg m s A K mol cd |
| cgs | g cm s abA K mol cd |
| foot_pound | lb ft s A degR mol cd |
| foot_slug | slug ft s A degR mol cd |
| atomic | m_e bohr t_au q_e K mol cd |
| planck | m_P l_P t_P q_P T_P mol cd |
| astronomical | M_sun au d A K mol cd |
| particle | GeV h_bar c_light q_e k_B mol cd: with h_bar = c = 1 only the power of GeV is written down |

## Signatures

The declarations from `src/quantities/quantities.cppm`, in the namespace `nimblecas::quantities`.

```cpp declaration
auto quantity_of(double number, std::string_view unit, const UnitTable& table = UnitTable::standard()) -> Result<Quantity>;
auto value_in(const Quantity& q, const Unit& unit) -> Result<double>;
auto convert_quantity(const Quantity& q, const Unit& unit) -> Result<Converted>;
auto base_units(UnitSystem system) -> std::vector<Unit>;
auto express_in(const Quantity& q, std::span<const Unit> bases) -> Result<Converted>;
auto convert_with(const Quantity& q, const Unit& unit, std::span<const Unit> constants) -> Result<Converted>;
auto simplify_unit(const Quantity& q) -> Result<Converted>;
auto sum_of(const Quantity& a, const Quantity& b) -> Result<Quantity>;
auto difference_of(const Quantity& a, const Quantity& b) -> Result<Quantity>;
auto product_of(const Quantity& a, const Quantity& b) -> Result<Quantity>;
auto quotient_of(const Quantity& a, const Quantity& b) -> Result<Quantity>;
auto power_of(const Quantity& q, const Rational& exponent) -> Result<Quantity>;
auto compare_quantities(const Quantity& a, const Quantity& b) -> Result<std::strong_ordering>;
auto evaluate_quantities(const Expr& expression, const std::map<std::string, Quantity>& symbols) -> Result<Quantity>;
auto split_quantity(const Quantity& q, std::span<const Unit> parts, std::optional<std::size_t> decimals = std::nullopt) -> Result<std::vector<Quantity>>;
auto quantity_text(const Quantity& q, TextStyle style = TextStyle::plain) -> std::string;
auto rounded_text(const Quantity& q, std::size_t digits, TextStyle style = TextStyle::plain) -> Result<std::string>;
auto mixed_text(std::span<const Quantity> parts, TextStyle style = TextStyle::plain) -> std::string;
auto pi_groups(const std::map<std::string, Quantity>& quantities) -> Result<std::vector<PiGroup>>;
```

## Limits

- A double stands for the shortest decimal number that is read as it.
- Results are exact as long as only rational ratios of units come in. Where a power of pi or a measured constant does, the number is that of a double.
- In `sum_of` and `difference_of`, not_implemented if the ratio of the units is not rational.
- In `sum_of`, for temperatures on a scale with an offset: a temperature and a difference (in K, degR, deltaC, deltaF) give a temperature, and the difference of two temperatures is one in K.
- In `power_of`, not_implemented for a root of the number that is not rational.
- In `compare_quantities`, not_converged if the ratio of the units is not rational and the two agree in the 14 first digits.
- In `evaluate_quantities`, arguments of functions other than sqrt, cbrt and abs have to be pure numbers, so that sin(x) takes degrees as well as radians.
- In `split_quantity`, the quantity as a sum of these units, the largest first: whole numbers of all but the last, all with one sign.
- In `split_quantity`, with decimals the last unit is rounded to so many, halves away from 0, before the others are found.
- In `rounded_text`, digits are from 1 to 100; the number is rounded halves away from 0; exponents below -5 or above 15 are shown as scientific notation.
- `pi_groups` takes 1 to 100 quantities.
- The only uncertainty that is carried along is `relative_uncertainty`, from measured constants: quantities have none of their own.

## Errors

| Error | When |
| :--- | :--- |
| (errors of nimblecas.units) | all functions |
| `domain_error` | `sum_of`, `difference_of`: dimensions that do not agree |
| `domain_error` | `sum_of`, `difference_of`: for a sum of two temperatures on a scale with an offset, or a difference less a temperature |
| `not_implemented` | `sum_of`, `difference_of`: the ratio of the units is not rational |
| `domain_error` | `product_of`: a temperature on a scale with an offset multiplied |
| `division_by_zero` | `quotient_of`: division by zero |
| `domain_error` | `power_of`: an even root of a number below 0 |
| `not_implemented` | `power_of`: a root of the number that is not rational |
| `domain_error` | `compare_quantities`: dimensions that do not agree |
| `not_converged` | `compare_quantities`: the ratio of the units is not rational and the two agree in the 14 first digits |
| the errors of `dimension_of` and `eval_double` | `evaluate_quantities` |
| `domain_error` | `split_quantity`: no units or units that do not decrease |
| `not_implemented` | `split_quantity`: a ratio is not rational |
| `overflow` | `split_quantity`: more than 100 decimals |
| `domain_error` | `rounded_text`: digits below 1 or above 100 |
| `domain_error` | `express_in`: there is no product of powers of the bases with the quantity's dimension |
| `undefined_value` | `express_in`: there is more than one such product |
| `domain_error` | `convert_with`: no powers of the constants make up for the dimension |
| `undefined_value` | `convert_with`: more than one choice of powers does |
| `domain_error` | `pi_groups`: no quantities or more than 100 |

## Example

The lines below are from the test "systems" in `tests/quantities_tests.cpp`. They express mechanical units and the tesla in the base units of several systems, and a proton's mass in particle physics units.

```cpp
auto text(const Result<Quantity>& r) -> Result<std::string> { return r.transform([](const Quantity& x) { return quantity_text(x); }); }
auto text(const Result<Converted>& r) -> Result<std::string> { return r.transform([](const Converted& x) { return quantity_text(x.quantity); }); }
auto number_of(const Result<Converted>& c) -> Result<double> { return c.transform([](const Converted& x) { return x.quantity.number.to_double(); }); }

auto q(std::string_view text) -> Quantity { return UnitTable::standard().parse_quantity(text).value_or(Quantity{}); }

const auto in = [](std::string_view text_of, UnitSystem system) { return express_in(q(text_of), base_units(system)); };

t.expect(text(in("1 N", UnitSystem::cgs)) == "100000 g cm s^-2" && text(in("1 lbf", UnitSystem::foot_slug)) == "1 slug ft s^-2" && text(in("1 pdl", UnitSystem::foot_pound)) == "1 lb ft s^-2" && text(in("1 T", UnitSystem::si)) == "1 kg s^-2 A^-1", "mechanical");
t.expect(near(number_of(in("1 m_p", UnitSystem::particle)), 0.93827208943, 1e-10) && in("1 m_p", UnitSystem::particle).transform([](const Converted& c) { return c.quantity.unit.to_string(); }) == "GeV c_light^-2", "a proton in GeV");
```

## See also

- [units.md](units.md)
- [physical_units.md](physical_units.md)
- [level_units.md](level_units.md)
- [Documentation hub](../Index.md)
