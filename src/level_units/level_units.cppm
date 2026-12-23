// NimbleCAS logarithmic units: decibel, neper, pH, magnitudes and intervals of frequency, with their references.
// @author Olumuyiwa Oluwasanmi
//
// A level is a multiple of the logarithm of a quantity over a reference. Sources: ISO 80000-3 and 80000-8 (neper, bel, references of
// sound), ITU-R V.574 (decibels of power and voltage), IAU 2015 resolution B2 (bolometric magnitudes), Oke and Gunn, Astrophys. J. 266
// (1983) 713 (AB magnitudes). Levels are of type double.
//
// Errors: domain_error for a quantity that is not positive or has another dimension than the reference, for a number that is not finite,
// and for a unit of the caller whose multiplier is 0 or not finite or whose reference is not positive or has a scale with an offset;
// syntax_error for text or a name that is not known; overflow if a quantity or a level does not fit a double.

export module nimblecas.level_units;

import std;
import nimblecas.core;
import nimblecas.units;

export namespace nimblecas::levels {

using units::Quantity;

enum class LogarithmBase : std::uint8_t { two, e, ten };
// The level of x is multiplier log_base(x / reference). For a root-power quantity, as a voltage or a sound pressure, whose square is
// a power, the multiplier is twice that for the power, so that both have one level.
struct LevelUnit {
    std::string name;
    double multiplier{1};
    LogarithmBase base{LogarithmBase::ten};
    Quantity reference;
    bool root_power{};

    [[nodiscard]] auto operator==(const LevelUnit&) const -> bool = default;
};
// By name; `_root` marks a ratio of root-power quantities:
//   ratios: B dB dB_root Np (of root-power quantities) mag (-2.5 log10)
//   powers: dBW (1 W) dBm (1 mW) dBf (1 fW) dBsm (1 m^2) dBZ (1 mm^6/m^3)
//   voltages: dBV (1 V) dBmV dBuV dBu (0.6^(1/2) V: 1 mW in 600 ohm)
//   sound: dB_SPL (20 uPa) dB_SPL_water (1 uPa) dB_SIL (1 pW/m^2) dB_SWL (1 pW)
//   chemistry: pH (-log10 of the concentration in mol/L, which stands for the activity)    grains: phi (-log2 of the diameter in mm)
//   astronomy: mag_AB (3631 Jy) mag_bol (2.518021002e-8 W/m^2) mag_bol_absolute (3.0128e28 W)
//   frequency ratios: octave semitone cent decade
[[nodiscard]] auto level_unit(std::string_view name) -> Result<LevelUnit>;
[[nodiscard]] auto level_unit_names() -> std::vector<std::string>;

[[nodiscard]] auto level_of(const Quantity& x, const LevelUnit& unit) -> Result<double>;
// In the unit of the reference.
[[nodiscard]] auto quantity_at_level(double level, const LevelUnit& unit) -> Result<Quantity>;
// The level of the same quantity in another unit, whose reference has the same dimension. Of two units of ratios one may be for
// root-power quantities and one for powers: the ratio of the powers is the square, and 1 Np is 8.686 dB.
[[nodiscard]] auto convert_level(double level, const LevelUnit& from, const LevelUnit& to) -> Result<double>;
// The level of the sum of the powers, as of sources of noise that have nothing to do with each other. domain_error for no levels.
[[nodiscard]] auto combined_level(std::span<const double> levels, const LevelUnit& unit) -> Result<double>;
// "-30 dBm", "7.4 pH": the quantity. A space stands between number and name.
[[nodiscard]] auto read_level(std::string_view text) -> Result<Quantity>;

}  // namespace nimblecas::levels
