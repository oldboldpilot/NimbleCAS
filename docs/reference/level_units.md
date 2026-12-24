# nimblecas.level_units

Logarithmic units: decibel, neper, pH, magnitudes and intervals of frequency, with their references. The functions are in `nimblecas::levels`. A level is a multiple of the logarithm of a quantity over a reference.

### Types and functions

| Name | What it is |
| :--- | :--- |
| `LogarithmBase` | The base of the logarithm: `two`, `e` or `ten` |
| `LevelUnit` | A unit: the level of x is `multiplier` log_`base`(x / `reference`). `root_power` marks a root-power quantity, as a voltage or a sound pressure, whose square is a power. Units of the caller are made the same way |
| `level_unit` | A unit of the tables below by its name |
| `level_unit_names` | All these names |
| `level_of` | The level of a quantity |
| `quantity_at_level` | The quantity that has a level, in the unit of the reference |
| `convert_level` | The level of the same quantity in another unit whose reference has the same dimension |
| `combined_level` | The level of the sum of the powers, as of sources of noise that have nothing to do with each other |
| `read_level` | The quantity of a text such as `-30 dBm` or `7.4 pH` |

### Ratios

| Name | Reference | What it is |
| :--- | :--- | :--- |
| `B` | 1 (dimensionless) | Bel, log10 of a ratio of powers |
| `dB` | 1 (dimensionless) | Decibel, 10 log10 of a ratio of powers |
| `dB_root` | 1 (dimensionless) | Decibel, 20 log10 of a ratio of root-power quantities |
| `Np` | 1 (dimensionless) | Neper, the natural logarithm of a ratio of root-power quantities; 1 Np is 8.686 dB |
| `mag` | 1 (dimensionless) | Magnitude, -2.5 log10 |

### Powers

| Name | Reference | What it is |
| :--- | :--- | :--- |
| `dBW` | 1 W | Decibel relative to one watt |
| `dBm` | 1 mW | Decibel relative to one milliwatt |
| `dBf` | 1 fW | Decibel relative to one femtowatt |
| `dBsm` | 1 m^2 | Decibel relative to one square metre |
| `dBZ` | 1 mm^6/m^3 | Decibel relative to one cubic millimetre per cubic metre |

### Voltages

| Name | Reference | What it is |
| :--- | :--- | :--- |
| `dBV` | 1 V | Decibel relative to one volt |
| `dBmV` | 1 mV | Decibel relative to one millivolt |
| `dBuV` | 1 uV | Decibel relative to one microvolt |
| `dBu` | (0.6)^(1/2) V | Decibel relative to 0.6^(1/2) volts; one milliwatt in 600 ohms |

### Sound

| Name | Reference | What it is |
| :--- | :--- | :--- |
| `dB_SPL` | 20 uPa | Decibel sound pressure level in air |
| `dB_SPL_water` | 1 uPa | Decibel sound pressure level in water |
| `dB_SIL` | 1 pW/m^2 | Decibel sound intensity level |
| `dB_SWL` | 1 pW | Decibel sound power level |

### Chemistry

| Name | Reference | What it is |
| :--- | :--- | :--- |
| `pH` | 1 mol/L | -log10 of the concentration in mol/L, which stands for the activity |

### Grains

| Name | Reference | What it is |
| :--- | :--- | :--- |
| `phi` | 1 mm | Negative log2 of diameter in millimetres |

### Astronomy

| Name | Reference | What it is |
| :--- | :--- | :--- |
| `mag_AB` | 3631 Jy | AB magnitude |
| `mag_bol` | 2.518021002e-8 W/m^2 | Bolometric apparent magnitude |
| `mag_bol_absolute` | 3.0128e28 W | Bolometric absolute magnitude |

### Frequency ratios

| Name | Reference | What it is |
| :--- | :--- | :--- |
| `octave` | 1 (dimensionless) | log2 of the ratio |
| `semitone` | 1 (dimensionless) | 12 log2 of the ratio |
| `cent` | 1 (dimensionless) | 1200 log2 of the ratio |
| `decade` | 1 (dimensionless) | log10 of the ratio |

## Signatures

The declarations from `src/level_units/level_units.cppm`, in the namespace `nimblecas::levels`.

```cpp declaration
enum class LogarithmBase : std::uint8_t { two, e, ten };

struct LevelUnit {
    std::string name;
    double multiplier{1};
    LogarithmBase base{LogarithmBase::ten};
    Quantity reference;
    bool root_power{};

    [[nodiscard]] auto operator==(const LevelUnit&) const -> bool = default;
};

[[nodiscard]] auto level_unit(std::string_view name) -> Result<LevelUnit>;
[[nodiscard]] auto level_unit_names() -> std::vector<std::string>;
[[nodiscard]] auto level_of(const Quantity& x, const LevelUnit& unit) -> Result<double>;
[[nodiscard]] auto quantity_at_level(double level, const LevelUnit& unit) -> Result<Quantity>;
[[nodiscard]] auto convert_level(double level, const LevelUnit& from, const LevelUnit& to) -> Result<double>;
[[nodiscard]] auto combined_level(std::span<const double> levels, const LevelUnit& unit) -> Result<double>;
[[nodiscard]] auto read_level(std::string_view text) -> Result<Quantity>;
```

## Limits

- Levels are of type `double`.
- The pH is that of the concentration, which stands for the activity.
- Of two units of ratios one may be for root-power quantities and one for powers; the ratio of the powers is the square. With a dimension both have to be of one kind.
- `combined_level` adds powers: it is not for sources that are correlated.
- `read_level` needs a space between the number and the name.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `level_of`: a quantity that is not positive. `level_of`, `convert_level`: another dimension than that of the reference. `quantity_at_level`, `convert_level`, `combined_level`: a number that is not finite. `combined_level`: no levels. All of these: a unit of the caller whose multiplier is 0 or not finite, or whose reference is not positive or has a scale with an offset. |
| `syntax_error` | `level_unit`: a name that is not known. `read_level`: text that is not a number, a space and a known name. |
| `overflow` | A quantity or a level that does not fit a `double`. |

## Example

The lines below are from the "from quantities" test in `tests/level_units_tests.cpp`. They compute levels of electrical quantities, sound pressure, pH, magnitudes, and frequency ratios in their respective units.

```cpp
import nimblecas.units;
import nimblecas.railway;

auto near(const Result<double>& got, double want, double error = 1e-12) -> bool {
    return got.transform([&](double x) { return std::abs(x - want) <= error * std::max(1.0, std::abs(want)); }).value_or(false);
}

auto level(std::string_view quantity, std::string_view unit) -> Result<double> {
    return zip_results(units::UnitTable::standard().parse_quantity(quantity), level_unit(unit)).and_then(unpacked([](const Quantity& q, const LevelUnit& u) { return level_of(q, u); }));
}

t.expect(near(level("1 W", "dBm"), 30) && near(level("2 mW", "dBm"), 3.010299956639812) && near(level("10 V", "dBV"), 20) && near(level("1 V", "dBu"), 2.218487496163564) && near(level("1 V", "dBuV"), 120) && near(level("100", "B"), 2), "electrical");
t.expect(near(level("1 Pa", "dB_SPL"), 93.97940008672037) && near(level("20 uPa", "dB_SPL"), 0) && near(level("1 Pa", "dB_SPL_water"), 120) && near(level("1 W/m^2", "dB_SIL"), 120) && near(level("1 mW", "dB_SWL"), 90), "sound");
t.expect(near(level("1e-7 mol/L", "pH"), 7) && near(level("0.1 mmol/L", "pH"), 4) && near(level("0.25 mm", "phi"), 2) && near(level("36.31 Jy", "mag_AB"), 5) && near(level("3.828e26 W", "mag_bol_absolute"), 4.74, 1e-5) && near(level("1361 W/m^2", "mag_bol"), -26.832, 1e-5), "pH, grains, magnitudes");
t.expect(near(level("3/2", "cent"), 701.9550008653874) && near(level("2", "semitone"), 12) && near(level("1000", "decade"), 3) && near(level("1 mm^6/m^3", "dBZ"), 0) && near(level("100 m^2", "dBsm"), 20), "intervals, radar");
```

## See also

- [units.md](units.md)
- [quantities.md](quantities.md)
- [Documentation hub](../Index.md)
