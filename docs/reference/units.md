# nimblecas.units

Units of measurement, with exact sizes and dimensions. Base units can be extended with user tables. All functions are in `nimblecas::units`.

A size is kept as the root of a rational number, times a power of pi, times powers of measured constants. Degrees and parsecs are exact; a measured constant cancels against itself; only the final conversion to a double is rounded.

### Measured constants

| Name | Purpose |
| :--- | :--- |
| `MeasuredConstant` | The Rydberg constant, fine-structure constant, electron mass, proton mass, neutron mass, or gravitation (CODATA 2022 from physics.nist.gov/constants). |
| `MeasuredValue` | The name in the table, the value and the standard uncertainty of a constant. |
| `measured_value` | The CODATA 2022 value of a constant. All other measured constants follow from these six. |

### Dimensions and sizes

| Name | Purpose |
| :--- | :--- |
| `Dimension` | The powers of base units (kg m s A K mol cd, bit, currencies, and user-defined). |
| `dimension_text` | `kg m^2 s^-2`, `m^(1/2)`, or `1` for no dimension; the units of the SI first. |
| `UnitScale` | A positive number root(q) pi^a times powers of measured constants. Two of them are equal exactly if all parts are. |
| `UnitScale::of`, `UnitScale::of_pi`, `UnitScale::of_measured` | The number q, pi, or a measured constant. |
| `UnitScale::multiply`, `UnitScale::divide`, `UnitScale::power` | Exact arithmetic, with rational exponents. |
| `UnitScale::rational` | The number if it is rational and has no measured constant, or `nullopt`. |
| `UnitScale::is_exact` | Whether there is no measured constant in it. |
| `UnitScale::times` | x times the number plus a shift, rounded once at the end. |
| `UnitScale::relative_uncertainty` | A bound for the relative standard uncertainty from the measured constants, to the first order and whatever their correlations; 0 if it is exact. |
| `UnitScale::to_string` | `1/180 pi`, `(3/5)^(1/2)`, `2 R_inf alpha^-2`. |

### Units

| Name | Purpose |
| :--- | :--- |
| `NamedPower` | A unit name with its power in a product. |
| `TextStyle` | Format for unit text: plain, unicode, or LaTeX. |
| `Unit` | A product of named units with its `dimension`, its `scale` (one of it in the coherent base units) and the `offset` of a temperature scale: the value in K is the scale times the number, plus the offset. It does not need the table any more. |
| `Unit::to_string` | `km h^-1`, which can be read again; for unicode `km·h⁻¹`; for LaTeX `\mathrm{km}\,\mathrm{h}^{-1}`. |
| `multiply_units`, `power_of_unit` | Products and rational powers. |
| `are_compatible` | Whether two units have one dimension. |
| `unit_ratio` | One a in units of b. For temperature scales that is the ratio of the sizes of a degree. |
| `convert_value` | The y with x a = y b, with the offsets of temperature scales, as a `double`. |
| `convert_exactly` | The same as a rational number. |

### Dimensional analysis

| Name | Purpose |
| :--- | :--- |
| `independent_groups` | Buckingham's theorem: a basis of the exponents e with the product of the v_i^e_i free of dimension, as many as there are variables, less the rank of the table of their powers. Exponents are integers without a common divisor, and the first that is not 0 is positive. |
| `product_exponents` | Exponents that make a product equal to a target dimension. |

### Tables

| Name | Purpose |
| :--- | :--- |
| `UnitGroup` | Category of a unit: SI, accepted, CGS, customary, US, imperial, technical, atomic, natural, astronomical, information, temperature, ratio, constant, currency, or user. |
| `UnitPrefixes` | Prefix set: none, decimal (q r y z a f p n u m c d da h k M G T P E Z Y R Q), or data (k M G T P E Z Y R Q and Ki Mi Gi Ti Pi Ei Zi Yi, powers of 1024). |
| `UnitDefinition` | A unit name, definition, prefix set, and category. |
| `Quantity` | A number and a unit. |
| `UnitTable` | A table of units. It is a value: a change makes another table. |
| `UnitTable::standard` | The table with all units listed below. |
| `UnitTable::parse` | A product such as `kg m^2/s^2`, `kJ/(mol K)`, `m^(1/2)` or `1/s`. A product after a division needs parentheses. `1` is the unit of pure numbers. |
| `UnitTable::parse_quantity` | A number and a unit, one of which can be missing, or a sum of such ones in the unit of the first: `5 ft 11 in`, `12°34′5.6″`, `1 h 30 min`. A sign at the beginning is for all of it. |
| `UnitTable::define` | The table with one more unit. |
| `UnitTable::define_base` | The table with a unit of a new dimension. |
| `UnitTable::define_scale` | The table with a scale on which 0 is `zero` base units: `define_scale("degN", "100/33 K", "273.15")`. |
| `UnitTable::definitions` | The definitions of a group, by names. |
| `UnitTable::definition_of` | The definition of one name without a prefix, or `nullopt`. |

### Reading numbers and units

| Name | Purpose |
| :--- | :--- |
| `read_number` | A number from text: "12", "-0.5", "1.5e-3", "5/9", exactly. |
| `exact_number_of` | The exact rational number that a double represents. |

## Known units

Each name stands with its definition; (p) marks a unit that takes the decimal prefixes, (d) one that takes the prefixes for data. A name of this list is read as such before a prefix is tried, so `min` is a minute and `ft` a foot.

| Group | Units |
| :--- | :--- |
| The SI | `m` (p): base unit; `s` (p): base unit; `A` (p): base unit; `K` (p): base unit; `mol` (p): base unit; `cd` (p): base unit; `g` (p): 1/1000 of the base unit `kg`; `rad` (p): 1; `sr` (p): 1; `Hz` (p): s^-1; `N` (p): kg m s^-2; `Pa` (p): N m^-2; `J` (p): N m; `W` (p): J s^-1; `C` (p): A s; `V` (p): W A^-1; `F` (p): C V^-1; `ohm` (p): V A^-1; `S` (p): A V^-1; `Wb` (p): V s; `T` (p): Wb m^-2; `H` (p): Wb A^-1; `lm` (p): cd sr; `lx` (p): lm m^-2; `Bq` (p): s^-1; `Gy` (p): J kg^-1; `Sv` (p): J kg^-1; `kat` (p): mol s^-1 |
| Accepted for use with the SI | `L` (p): 1e-3 m^3; `l` (p): 1e-3 m^3; `t` (p): 1000 kg; `bar` (p): 1e5 Pa; `eV` (p): 1.602176634e-19 J; `min`: 60 s; `h`: 60 min; `d`: 24 h; `wk`: 7 d; `au`: 149597870700 m; `are`: 100 m^2; `ha`: 1e4 m^2; `deg`: 1/180 pi; `arcmin`: 1/60 deg; `arcsec` (p): 1/60 arcmin; `Da` (p): m_u |
| CGS | `dyn`: 1e-5 N; `erg`: 1e-7 J; `Ba`: 0.1 Pa; `P` (p): 0.1 Pa s; `St` (p): 1e-4 m^2 s^-1; `Gal` (p): 0.01 m s^-2; `kayser`: 100 m^-1; `G` (p): 1e-4 T; `Mx`: 1e-8 Wb; `Oe` (p): 250 pi^-1 A m^-1; `gilbert`: 5/2 pi^-1 A; `phot`: 1e4 lx; `stilb`: 1e4 cd m^-2; `lambert`: 1e4 pi^-1 cd m^-2; `nit`: cd m^-2; `apostilb`: pi^-1 cd m^-2; `abA`: 10 A; `biot`: 10 A; `abC`: 10 C; `abV`: 1e-8 V; `abohm`: 1e-9 ohm; `abF`: 1e9 F; `abH`: 1e-9 H; `statC`: 1/2997924580 C; `franklin`: statC; `statA`: statC s^-1; `statV`: 299.792458 V; `statohm`: statV statA^-1; `statF`: statC statV^-1; `statH`: statV s statA^-1; `D`: 1e-20 statC m; `Ci` (p): 3.7e10 Bq; `R` (p): 2.58e-4 C kg^-1; `rd`: 0.01 Gy; `rem` (p): 0.01 Sv; `langley`: 41840 J m^-2 |
| Customary, the same in the United Kingdom and the United States | `in`: 0.0254 m; `mil`: 1/1000 in; `point`: 1/72 in; `pica`: 1/6 in; `hand`: 4 in; `ft`: 12 in; `yd`: 3 ft; `fathom`: 6 ft; `link`: 0.66 ft; `rod`: 16.5 ft; `chain`: 66 ft; `furlong`: 660 ft; `mi`: 5280 ft; `league`: 3 mi; `acre`: 43560 ft^2; `mph`: mi h^-1; `lb`: 0.45359237 kg; `oz`: 1/16 lb; `dram`: 1/256 lb; `gr`: 1/7000 lb; `stone`: 14 lb; `ozt`: 480 gr; `lbt`: 5760 gr; `dwt`: 24 gr; `lbf`: lb g_n; `ozf`: 1/16 lbf; `kip`: 1000 lbf; `pdl`: lb ft s^-2; `slug`: lbf s^2 ft^-1; `psi`: lbf in^-2; `ksi`: 1000 psi; `inHg`: 25.4 mmHg; `inAq`: 25.4 mmAq; `BTU`: 1055.05585262 J; `BTU_th`: 4184 J kg^-1 K^-1 lb degR; `therm`: 1e5 BTU; `quad`: 1e15 BTU; `hp`: 550 ft lbf s^-1; `ton_ref`: 12000 BTU h^-1 |
| United States | `gal`: 231 in^3; `quart`: 1/4 gal; `pint`: 1/8 gal; `cup`: 1/16 gal; `gill`: 1/32 gal; `floz`: 1/128 gal; `tbsp`: 1/2 floz; `tsp`: 1/6 floz; `fldr`: 1/8 floz; `minim`: 1/480 floz; `bbl`: 42 gal; `bushel`: 2150.42 in^3; `peck`: 1/4 bushel; `dry_quart`: 1/32 bushel; `dry_pint`: 1/64 bushel; `cwt`: 100 lb; `ton`: 2000 lb; `ft_US`: 1200/3937 m; `mi_US`: 5280 ft_US; `acre_ft`: acre ft |
| Imperial | `gal_UK`: 4.54609 L; `quart_UK`: 1/4 gal_UK; `pint_UK`: 1/8 gal_UK; `gill_UK`: 1/32 gal_UK; `floz_UK`: 1/160 gal_UK; `bushel_UK`: 8 gal_UK; `cwt_UK`: 112 lb; `ton_UK`: 2240 lb |
| Technical | `angstrom`: 1e-10 m; `fermi`: 1e-15 m; `micron`: 1e-6 m; `barn` (p): 1e-28 m^2; `kgf`: 9.80665 N; `atm`: 101325 Pa; `torr` (p): 1/760 atm; `mmHg`: 133.322387415 Pa; `mmAq`: 9.80665 Pa; `cal` (p): 4.184 J; `calIT` (p): 4.1868 J; `Wh` (p): 3600 J; `Ah` (p): 3600 C; `ton_TNT`: 4.184e9 J; `hp_metric`: 75 kgf m s^-1; `hp_electric`: 746 W; `carat`: 0.2 g; `quintal`: 100 kg; `tex` (p): 1e-6 kg m^-1; `denier`: 1/9 tex; `darcy` (p): 0.01 P cm^2 atm^-1 s^-1; `sverdrup`: 1e6 m^3 s^-1; `shake`: 1e-8 s; `fortnight`: 14 d; `turn`: 2 pi; `rev`: 2 pi; `rpm`: rev min^-1; `gon`: 1/200 pi; `mil_NATO`: 1/3200 pi; `sqdeg`: deg^2; `nmi`: 1852 m; `knot`: nmi h^-1; `kn`: nmi h^-1 |
| Atomic | `m_e`: 2 h_P R_inf c_light^-1 alpha^-2; `m_u`: m_e A_e^-1; `m_p`: A_p m_u; `m_n`: A_n m_u; `mu_B`: 1/2 q_e h_bar m_e^-1; `mu_N`: 1/2 q_e h_bar m_p^-1; `bohr`: 1/4 alpha pi^-1 R_inf^-1; `hartree`: 2 h_P c_light R_inf; `rydberg`: h_P c_light R_inf; `t_au`: h_bar hartree^-1 |
| Natural | `l_P`: h_bar^(1/2) G_N^(1/2) c_light^(-3/2); `t_P`: l_P c_light^-1; `m_P`: h_bar^(1/2) c_light^(1/2) G_N^(-1/2); `T_P`: m_P c_light^2 k_B^-1; `q_P`: q_e alpha^(-1/2) |
| Astronomical | `yr` (p): 365.25 d; `century`: 36525 d; `ly` (p): c_light yr; `pc` (p): 648000 pi^-1 au; `Jy` (p): 1e-26 W m^-2 Hz^-1; `GM_sun`: 1.3271244e20 m^3 s^-2; `GM_earth`: 3.986004e14 m^3 s^-2; `GM_jup`: 1.2668653e17 m^3 s^-2; `M_sun`: GM_sun G_N^-1; `M_earth`: GM_earth G_N^-1; `M_jup`: GM_jup G_N^-1; `R_sun`: 6.957e8 m; `R_earth`: 6.3781e6 m; `R_jup`: 7.1492e7 m; `L_sun`: 3.828e26 W; `S_sun`: 1361 W m^-2; `T_sun`: 5772 K |
| Information | `bit` (d): base unit; `byte` (d): 8 bit; `B` (d): 8 bit |
| Temperature | `degC`: 1 K, with its 0 at 273.15 K; `degF`: 5/9 K, with its 0 at 45967/180 K; `degRe`: 5/4 K, with its 0 at 273.15 K; `degR`: 5/9 K; `deltaC`: 1 K; `deltaF`: 5/9 K |
| Pure numbers | `pi`: the number; `percent`: 1/100; `permille`: 1/1000; `ppm`: 1e-6; `ppb`: 1e-9; `ppt`: 1e-12 |
| Constants | `R_inf`: measured, the Rydberg constant; `alpha`: measured, the fine-structure constant; `A_e`: measured, the mass of the electron in `m_u`; `A_p`: measured, the mass of the proton in `m_u`; `A_n`: measured, the mass of the neutron in `m_u`; `G_N`: measured, the constant of gravitation; `c_light`: 299792458 m s^-1; `h_P`: 6.62607015e-34 J s; `h_bar`: 1/2 h_P pi^-1; `q_e`: 1.602176634e-19 C; `k_B`: 1.380649e-23 J K^-1; `N_A`: 6.02214076e23 mol^-1; `K_cd`: 683 lm W^-1; `g_n`: 9.80665 m s^-2; `R_gas`: N_A k_B; `F_far`: N_A q_e; `sigma_SB`: 2/15 pi^5 k_B^4 h_P^-3 c_light^-2; `eps_vac`: 1/2 q_e^2 alpha^-1 h_P^-1 c_light^-1; `mu_vac`: 2 alpha h_P q_e^-2 c_light^-1 |
| Currencies | `AED` `AFN` `ALL` `AMD` `AOA` `ARS` `AUD` `AWG` `AZN` `BAM` `BBD` `BDT` `BHD` `BIF` `BMD` `BND` `BOB` `BRL` `BSD` `BTN` `BWP` `BYN` `BZD` `CAD` `CDF` `CHF` `CLP` `CNY` `COP` `CRC` `CUP` `CVE` `CZK` `DJF` `DKK` `DOP` `DZD` `EGP` `ERN` `ETB` `EUR` `FJD` `FKP` `GBP` `GEL` `GHS` `GIP` `GMD` `GNF` `GTQ` `GYD` `HKD` `HNL` `HTG` `HUF` `IDR` `ILS` `INR` `IQD` `IRR` `ISK` `JMD` `JOD` `JPY` `KES` `KGS` `KHR` `KMF` `KPW` `KRW` `KWD` `KYD` `KZT` `LAK` `LBP` `LKR` `LRD` `LSL` `LYD` `MAD` `MDL` `MGA` `MKD` `MMK` `MNT` `MOP` `MRU` `MUR` `MVR` `MWK` `MXN` `MYR` `MZN` `NAD` `NGN` `NIO` `NOK` `NPR` `NZD` `OMR` `PAB` `PEN` `PGK` `PHP` `PKR` `PLN` `PYG` `QAR` `RON` `RSD` `RUB` `RWF` `SAR` `SBD` `SCR` `SDG` `SEK` `SGD` `SHP` `SLE` `SOS` `SRD` `SSP` `STN` `SVC` `SYP` `SZL` `THB` `TJS` `TMT` `TND` `TOP` `TRY` `TTD` `TWD` `TZS` `UAH` `UGX` `USD` `UYU` `UZS` `VED` `VES` `VND` `VUV` `WST` `XAF` `XCD` `XCG` `XOF` `XPF` `YER` `ZAR` `ZMW` `ZWG` |

## Signatures

The declarations from `src/units/units.cppm`, in the namespace `nimblecas::units`. Types are shown in the tables above.

```cpp declaration
auto measured_value(MeasuredConstant constant) -> MeasuredValue;

auto dimension_text(const Dimension& dimension) -> std::string;

auto UnitScale::of(const BigRational& q) -> Result<UnitScale>;
auto UnitScale::of_pi() -> UnitScale;
auto UnitScale::of_measured(MeasuredConstant constant) -> UnitScale;
auto UnitScale::multiply(const UnitScale& other) const -> Result<UnitScale>;
auto UnitScale::divide(const UnitScale& other) const -> Result<UnitScale>;
auto UnitScale::power(const Rational& exponent) const -> Result<UnitScale>;
auto UnitScale::rational() const -> std::optional<BigRational>;
auto UnitScale::is_exact() const -> bool;
auto UnitScale::times(double x, const BigRational& shift = {}) const -> Result<double>;
auto UnitScale::relative_uncertainty() const -> double;
auto UnitScale::to_string() const -> std::string;

auto multiply_units(const Unit& a, const Unit& b) -> Result<Unit>;
auto power_of_unit(const Unit& unit, const Rational& exponent) -> Result<Unit>;
auto are_compatible(const Unit& a, const Unit& b) -> bool;
auto unit_ratio(const Unit& a, const Unit& b) -> Result<UnitScale>;
auto convert_value(double x, const Unit& a, const Unit& b) -> Result<double>;
auto convert_exactly(const BigRational& x, const Unit& a, const Unit& b) -> Result<BigRational>;

auto independent_groups(std::span<const Dimension> variables) -> Result<std::vector<std::vector<BigInt>>>;
auto product_exponents(const Dimension& target, std::span<const Dimension> variables) -> Result<std::vector<BigRational>>;

auto UnitTable::standard() -> const UnitTable&;
auto UnitTable::parse(std::string_view text) const -> Result<Unit>;
auto UnitTable::parse_quantity(std::string_view text) const -> Result<Quantity>;
auto UnitTable::define(std::string_view name, std::string_view definition, UnitPrefixes prefixes = UnitPrefixes::none) const -> Result<UnitTable>;
auto UnitTable::define_base(std::string_view name, UnitPrefixes prefixes = UnitPrefixes::none) const -> Result<UnitTable>;
auto UnitTable::define_scale(std::string_view name, std::string_view definition, std::string_view zero) const -> Result<UnitTable>;
auto UnitTable::definitions(UnitGroup group) const -> std::vector<UnitDefinition>;
auto UnitTable::definition_of(std::string_view name) const -> std::optional<UnitDefinition>;

auto Unit::to_string(TextStyle style = TextStyle::plain) const -> std::string;

auto read_number(std::string_view text) -> Result<BigRational>;
auto exact_number_of(double x) -> Result<BigRational>;
```

## Limits

- A size has a root of at most 24, powers of pi and of measured constants of at most 1000, and a rational number of at most 40000 bits.
- In a unit text the powers go from -100 to 100, there are at most 200 names, counted with their powers, and at most 50 nested parentheses.
- Read are ASCII text and, in UTF-8, µ Ω Å ° °C °F % ‰ · × and raised digits; after a degree sign also ' and " or ′ and ″ for minutes and seconds of arc.
- `read_number` takes at most 1000 characters and exponents of at most 5000.
- `independent_groups` and `product_exponents` take 1 to 100 variables.
- Names of units have letters and underscores only.
- A temperature scale with an offset (`degC`, `degF`, `degRe`) stands alone, in no product or power. Differences of temperature are in `K`, `deltaC`, `deltaF` or `degR`.
- Currencies are units of their own dimensions: there are no rates between them.
- `relative_uncertainty` is a bound that does not use the correlations of the constants.

## Errors

| Error | When |
| :--- | :--- |
| `syntax_error` | `UnitTable::parse`, `UnitTable::parse_quantity`: text that is not a unit, a unit that is not in the table, or a product after a division without parentheses. `UnitTable::define`, `UnitTable::define_base`, `UnitTable::define_scale`: a name with other characters than letters and underscores, and the errors of `parse` for the definition. `read_number`: text that is not a number. |
| `domain_error` | Dimensions that do not agree: `unit_ratio`, `convert_value`, `convert_exactly`, and the parts of a sum in `UnitTable::parse_quantity`. A scale with an offset inside of a product: `multiply_units`, `power_of_unit`, `UnitTable::parse`, `UnitTable::parse_quantity`. `UnitScale::of`: a number that is not positive. `UnitScale::times`, `convert_value`, `exact_number_of`: a number that is not finite. `UnitTable::define`, `UnitTable::define_base`, `UnitTable::define_scale`: some text that is a name, with a prefix or without, could be read in two ways. `independent_groups`, `product_exponents`: no variables or more than 100. `product_exponents`: no exponents give the target. |
| `undefined_value` | `product_exponents`: the exponents are not unique. |
| `overflow` | Powers, roots, parentheses, numbers of names or sizes above the limits, or a number above the range of `double`. |
| `not_implemented` | `convert_exactly`, `UnitTable::parse_quantity`: the ratio of two units is not rational. |
| `division_by_zero` | `read_number`: a denominator that is 0. |

## Example

The test "of the user" in `tests/units_tests.cpp` shows defining custom units:

```cpp
const auto answer = [](const Result<UnitTable>& r) { return r.transform([](const UnitTable&) { return true; }); };

auto table() -> const UnitTable& { return UnitTable::standard(); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);

const auto own = table()
                     .define("smoot", "67 in", UnitPrefixes::decimal)
                     .and_then([](const UnitTable& a) { return a.define_base("widget"); })
                     .and_then([](const UnitTable& a) { return a.define_scale("degN", "100/33 K", "273.15"); })
                     .and_then([](const UnitTable& a) { return a.define("widget_rate", "12 widget/h"); });
t.with(own, "a table of the user", [&](const UnitTable& mine) {
    t.expect(near(convert(1, "ksmoot", "m", mine), 1701.8) && near(convert(33, "degN", "degC", mine), 100) && near(convert(1, "widget_rate", "widget/min", mine), 0.2) && convert(1, "widget", "m", mine) == kDomain, "its units");
    t.expect(answer(mine.define("smoot", "1 m")) == kDomain && answer(mine.define("oot", "1 m", UnitPrefixes::decimal)) == true && mine.definitions(UnitGroup::user).size() == 4 && table().definitions(UnitGroup::user).empty(), "the standard table stays as it is");
});
```

## See also

- [quantities.md](quantities.md)
- [level_units.md](level_units.md)
- [physical_units.md](physical_units.md)
- [Documentation hub](../Index.md)
