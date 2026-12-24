// NimbleCAS quantities: numbers with their units, in arithmetic, in functions, in mixed units and in any system of units.
// @author Olumuyiwa Oluwasanmi
//
// A Quantity of nimblecas.units is an exact number and a unit; UnitTable::parse_quantity reads one, also "5 ft 11 in". A double stands
// for the shortest decimal number that is read as it: 0.1 is 1/10. Results are exact as long as only rational ratios of units come in;
// where a power of pi or a measured constant does, the number is that of a double, and the answer says so. The numbers grow with each
// operation: for long computations convert to double once.
//
// Errors: those of nimblecas.units, and domain_error for dimensions that do not agree. A temperature on a scale with an offset
// (degC, degF, degRe) can be converted and compared, but not multiplied; for sums and differences see sum_of.

export module nimblecas.quantities;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.units;

export namespace nimblecas::quantities {

using units::Quantity;
using units::TextStyle;
using units::Unit;
using units::UnitTable;

// ---- Conversion -------------------------------------------------------------------------------------------------------

struct Converted {
    Quantity quantity;
    bool exact{};                   // false: the number is that of the double next to the value
    double relative_uncertainty{};  // from measured constants, as in units::UnitScale

    [[nodiscard]] auto operator==(const Converted&) const -> bool = default;
};
[[nodiscard]] auto quantity_of(double number, std::string_view unit, const UnitTable& table = UnitTable::standard()) -> Result<Quantity>;
[[nodiscard]] auto value_in(const Quantity& q, const Unit& unit) -> Result<double>;
[[nodiscard]] auto convert_quantity(const Quantity& q, const Unit& unit) -> Result<Converted>;

// The systems of base units:
//   si: kg m s A K mol cd    cgs: g cm s abA K mol cd    foot_pound: lb ft s A degR mol cd    foot_slug: slug ft s A degR mol cd
//   atomic: m_e bohr t_au q_e K mol cd    planck: m_P l_P t_P q_P T_P mol cd    astronomical: M_sun au d A K mol cd
//   particle: GeV h_bar c_light q_e k_B mol cd: with h_bar = c = 1 only the power of GeV is written down
enum class UnitSystem : std::uint8_t { si, cgs, foot_pound, foot_slug, atomic, planck, astronomical, particle };
[[nodiscard]] auto base_units(UnitSystem system) -> std::vector<Unit>;
// In a product of powers of these units. domain_error if there is none, undefined_value if there is more than one.
[[nodiscard]] auto express_in(const Quantity& q, std::span<const Unit> bases) -> Result<Converted>;
// In a unit of another dimension, with the powers of the constants that make up for it: 1 kg in eV with c_light, 1 eV in K with k_B, 1 fm in
// 1/GeV with h_bar and c_light. The errors of express_in.
[[nodiscard]] auto convert_with(const Quantity& q, const Unit& unit, std::span<const Unit> constants) -> Result<Converted>;
// In the fewest units among kg m s A K mol cd, N Pa J W C V F ohm S Wb T H, at most two of the second kind and as few as possible.
// Dimensions other than those of the SI stay as they are.
[[nodiscard]] auto simplify_unit(const Quantity& q) -> Result<Converted>;

// ---- Arithmetic: exact ----------------------------------------------------------------------------------------------------

// In the unit of a. not_implemented if the ratio of the units is not rational, as for degrees and radians: convert one first. For
// temperatures on a scale with an offset: a temperature and a difference (in K, degR, deltaC, deltaF) give a temperature, and the difference of two temperatures
// is one in K; the sum of two is a domain_error, and so is a difference less a temperature.
[[nodiscard]] auto sum_of(const Quantity& a, const Quantity& b) -> Result<Quantity>;
[[nodiscard]] auto difference_of(const Quantity& a, const Quantity& b) -> Result<Quantity>;
[[nodiscard]] auto product_of(const Quantity& a, const Quantity& b) -> Result<Quantity>;
[[nodiscard]] auto quotient_of(const Quantity& a, const Quantity& b) -> Result<Quantity>;  // division_by_zero
// not_implemented for a root of the number that is not rational; domain_error for an even root of a number below 0.
[[nodiscard]] auto power_of(const Quantity& q, const Rational& exponent) -> Result<Quantity>;
// Which one is larger. not_converged if the ratio of the units is not rational and the two agree in the 14 first digits.
[[nodiscard]] auto compare_quantities(const Quantity& a, const Quantity& b) -> Result<std::strong_ordering>;

// The value of an expression whose symbols are quantities: arguments of functions, but for sqrt, cbrt and abs, have to be pure numbers, so that sin(x)
// takes degrees as well as radians. A symbol that is not in the list and has an underscore is a constant of the standard table: c_light, k_B.
// The result is in kg m s A K mol cd and rounded. The errors of dimension_of and eval_double.
[[nodiscard]] auto evaluate_quantities(const Expr& expression, const std::map<std::string, Quantity>& symbols) -> Result<Quantity>;

// ---- Mixed units ----------------------------------------------------------------------------------------------------------

// The quantity as a sum of these units, the largest first: whole numbers of all but the last, all with one sign. With `decimals` the last one is
// rounded to so many, halves away from 0, before the others are found, so that 59.99 seconds never become 60. domain_error for no
// units or units that do not decrease; not_implemented if a ratio is not rational; overflow for more than 100 decimals.
[[nodiscard]] auto split_quantity(const Quantity& q, std::span<const Unit> parts, std::optional<std::size_t> decimals = std::nullopt) -> Result<std::vector<Quantity>>;

// ---- Text ---------------------------------------------------------------------------------------------------------------------

// "12.5 km h^-1", or with a fraction "5/9 K" if there is no finite decimal of at most 40 digits. It can be read again.
[[nodiscard]] auto quantity_text(const Quantity& q, TextStyle style = TextStyle::plain) -> std::string;
// The number with so many significant digits, 1 to 100 (domain_error), halves away from 0; as "1.20e-7" for exponents below -5 or above 15.
[[nodiscard]] auto rounded_text(const Quantity& q, std::size_t digits, TextStyle style = TextStyle::plain) -> Result<std::string>;
[[nodiscard]] auto mixed_text(std::span<const Quantity> parts, TextStyle style = TextStyle::plain) -> std::string;

// ---- Dimensional analysis ---------------------------------------------------------------------------------------------------------

// A product of powers of quantities that is a pure number, and its value.
struct PiGroup {
    std::map<std::string, BigInt> exponents;  // without those that are 0
    double value{};

    [[nodiscard]] auto operator==(const PiGroup&) const -> bool = default;
};
// Buckingham's theorem for 1 to 100 named quantities of any dimensions: as many groups as there are quantities less the rank of
// their dimensions, as units::independent_groups finds them.
[[nodiscard]] auto pi_groups(const std::map<std::string, Quantity>& quantities) -> Result<std::vector<PiGroup>>;

}  // namespace nimblecas::quantities
