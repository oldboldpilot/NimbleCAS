// NimbleCAS units of measurement: their names, exact sizes and dimensions, tables that a user can extend.
// @author Olumuyiwa Oluwasanmi
//
// Sources: The International System of Units (9th edition, 2019); NIST Special Publication 811 (2008), appendix B; CODATA 2022 for
// the measured constants (physics.nist.gov/constants); IAU 2012 resolution B2 and 2015 resolutions B2 and B3 for astronomy.
//
// A size is kept as the root of a rational number, times a power of pi, times powers of a few measured constants. So degrees and
// parsecs are exact, a measured constant cancels against itself, and only the last step to a double is rounded.
//
// Errors:
//   syntax_error     text that is not a unit, or a unit that is not in the table
//   domain_error     dimensions that do not agree, or a scale with an offset (degC, degF, degRe) inside of a product
//   overflow         powers, roots or parentheses above the limits, or a number above the range of double
//   not_implemented  a ratio that is asked for as a rational number and is none

export module nimblecas.units;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;

export namespace nimblecas::units {

// ---- Measured constants --------------------------------------------------------------------------------------------

// The values from which all others follow: the Rydberg constant, the fine-structure constant, the masses of the electron, the
// proton and the neutron in atomic mass units, and the constant of gravitation.
enum class MeasuredConstant : std::uint8_t { rydberg, fine_structure, electron_mass, proton_mass, neutron_mass, gravitation };
struct MeasuredValue {
    std::string name;  // of the unit in the table
    BigRational value;
    BigRational uncertainty;  // the standard uncertainty

    [[nodiscard]] auto operator==(const MeasuredValue&) const -> bool = default;
};
// CODATA 2022.
[[nodiscard]] auto measured_value(MeasuredConstant constant) -> MeasuredValue;

// ---- Dimensions and sizes -------------------------------------------------------------------------------------------

// The powers of the base units, by their names: kg m s A K mol cd, bit, currencies, and those of the user. None is 0.
using Dimension = std::map<std::string, Rational>;
// "kg m^2 s^-2", "m^(1/2)", or "1" for no dimension; the units of the SI first.
[[nodiscard]] auto dimension_text(const Dimension& dimension) -> std::string;

// A positive number: root(q) pi^a c_1^n_1 c_2^n_2 ... with measured constants c. Two of them are equal exactly if q, the root and
// all powers are, and q is no power that could be taken out of the root.
class UnitScale {
public:
    UnitScale() = default;  // 1
    // domain_error unless q > 0.
    [[nodiscard]] static auto of(const BigRational& q) -> Result<UnitScale>;
    [[nodiscard]] static auto of_pi() -> UnitScale;
    [[nodiscard]] static auto of_measured(MeasuredConstant constant) -> UnitScale;

    [[nodiscard]] auto multiply(const UnitScale& other) const -> Result<UnitScale>;
    [[nodiscard]] auto divide(const UnitScale& other) const -> Result<UnitScale>;
    // overflow for a root above 24, a power of pi or of a constant above 1000, or a rational number of more than 40000 bits.
    [[nodiscard]] auto power(const Rational& exponent) const -> Result<UnitScale>;

    // The number if it is rational, and has no measured constant.
    [[nodiscard]] auto rational() const -> std::optional<BigRational>;
    [[nodiscard]] auto is_exact() const -> bool;  // no measured constant
    // x times this number, plus the shift, rounded once at the end. overflow above the range of double; domain_error for an x that
    // is not finite.
    [[nodiscard]] auto times(double x, const BigRational& shift = {}) const -> Result<double>;
    // A bound for the relative standard uncertainty from the measured constants, to the first order and whatever their correlations:
    // the sum of those of the constants times the magnitudes of their powers. 0 if it is exact.
    [[nodiscard]] auto relative_uncertainty() const -> double;
    [[nodiscard]] auto to_string() const -> std::string;  // "1/180 pi", "(3/5)^(1/2)", "2 R_inf alpha^-2"

    [[nodiscard]] auto operator==(const UnitScale&) const -> bool = default;

private:
    [[nodiscard]] auto simplified() const -> Result<UnitScale>;
    BigRational radicand_ = BigRational::from_int(1);
    std::int64_t root_{1};
    Rational pi_;
    std::map<MeasuredConstant, Rational> measured_;
};

// ---- Units ---------------------------------------------------------------------------------------------------------------

struct NamedPower {
    std::string name;
    Rational power;
    [[nodiscard]] auto operator==(const NamedPower&) const -> bool = default;
};
enum class TextStyle : std::uint8_t { plain, unicode, latex };

// A product of named units, with what it is. It does not need the table any more.
struct Unit {
    std::vector<NamedPower> names;  // in the order of the text, each once, no power 0
    Dimension dimension;
    UnitScale scale;     // one of it in the coherent base units
    BigRational offset;  // of degC, degF and degRe: the value in K is scale times the number, plus this

    [[nodiscard]] auto operator==(const Unit&) const -> bool = default;
    // "km h^-1", "m^(1/2)", "1", which can be read again; for unicode "km·h⁻¹", for LaTeX "\mathrm{km}\,\mathrm{h}^{-1}".
    [[nodiscard]] auto to_string(TextStyle style = TextStyle::plain) const -> std::string;
};
// domain_error for a unit with an offset, but alone.
[[nodiscard]] auto multiply_units(const Unit& a, const Unit& b) -> Result<Unit>;
[[nodiscard]] auto power_of_unit(const Unit& unit, const Rational& exponent) -> Result<Unit>;
[[nodiscard]] auto are_compatible(const Unit& a, const Unit& b) -> bool;  // of one dimension
// One a in units of b. For temperature scales that is the ratio of the sizes of a degree.
[[nodiscard]] auto unit_ratio(const Unit& a, const Unit& b) -> Result<UnitScale>;
// The y with x a = y b, with the offsets of temperature scales.
[[nodiscard]] auto convert_value(double x, const Unit& a, const Unit& b) -> Result<double>;
[[nodiscard]] auto convert_exactly(const BigRational& x, const Unit& a, const Unit& b) -> Result<BigRational>;

// ---- Dimensional analysis: 1 to 100 variables ---------------------------------------------------------------------------------

// Buckingham's theorem: a basis of the exponents e with the product of the v_i^e_i free of dimension. It has as many elements as there are
// variables, less the rank of the table of their powers. Exponents are integers without a common divisor, and the first that is not 0 is
// positive.
[[nodiscard]] auto independent_groups(std::span<const Dimension> variables) -> Result<std::vector<std::vector<BigInt>>>;
// The exponents a with the target = the product of the v_i^a_i. domain_error when no exponents do that, and undefined_value when they are
// not unique.
[[nodiscard]] auto product_exponents(const Dimension& target, std::span<const Dimension> variables) -> Result<std::vector<BigRational>>;

// ---- Tables ---------------------------------------------------------------------------------------------------------------

enum class UnitGroup : std::uint8_t {
    si, accepted, cgs, customary, us, imperial, technical, atomic, natural, astronomical, information, temperature, ratio, constant, currency, user
};
// Which prefixes a unit takes: none; q r y z a f p n u m c d da h k M G T P E Z Y R Q; or, for data, k M G T P E Z Y R Q and
// Ki Mi Gi Ti Pi Ei Zi Yi, the powers of 1024.
enum class UnitPrefixes : std::uint8_t { none, decimal, data };

struct UnitDefinition {
    std::string name;
    std::string definition;  // a number and a unit, "0.3048 m"; empty for a base unit
    UnitPrefixes prefixes{};
    UnitGroup group{UnitGroup::user};
    [[nodiscard]] auto operator==(const UnitDefinition&) const -> bool = default;
};

// A number and a unit, as "12.5 km/h".
struct Quantity {
    BigRational number;
    Unit unit;
    [[nodiscard]] auto operator==(const Quantity&) const -> bool = default;
};

// A value: a change makes another table. A name that is in the table is read as such before a prefix is tried.
class UnitTable {
public:
    // All units of the reference page.
    [[nodiscard]] static auto standard() -> const UnitTable&;

    // A product such as "kg m^2/s^2", "kJ/(mol K)", "m^(1/2)" or "1/s": names with powers from -100 to 100, spaces or `*`, `/` and
    // parentheses. A product after a division needs parentheses: "J/mol K" is a syntax_error. overflow for more than 200 names,
    // counted with their powers, or 50 nested parentheses. "1" is the unit of pure numbers. Read are also, in UTF-8, µ Ω Å ° °C °F % ‰ · ×
    // and raised digits; and after a degree sign ' and " or ′ and ″ for minutes and seconds of arc.
    [[nodiscard]] auto parse(std::string_view text) const -> Result<Unit>;

    // A number as read_number takes it and a unit, one of which can be missing: "5/9 K", "km", "0.5", "3 /s". Or a sum of such ones, in
    // the unit of the first: "5 ft 11 in", "12°34′5.6″", "1 h 30 min"; a sign at the beginning is for all of it, and there is no
    // other. domain_error for parts of different dimensions or with an offset; not_implemented if the ratio of two units is not rational.
    [[nodiscard]] auto parse_quantity(std::string_view text) const -> Result<Quantity>;

    // The table with one more unit. Names have letters and underscores (syntax_error). domain_error if some text that is a name,
    // with a prefix or without, could be read in two ways; the errors of parse for the definition.
    [[nodiscard]] auto define(std::string_view name, std::string_view definition, UnitPrefixes prefixes = UnitPrefixes::none) const -> Result<UnitTable>;
    // A unit of a new dimension.
    [[nodiscard]] auto define_base(std::string_view name, UnitPrefixes prefixes = UnitPrefixes::none) const -> Result<UnitTable>;
    // A scale on which 0 is `zero` base units: define_scale("degN", "100/33 K", "273.15").
    [[nodiscard]] auto define_scale(std::string_view name, std::string_view definition, std::string_view zero) const -> Result<UnitTable>;

    // The definitions of a group, by names; that of one name, without a prefix, or nullopt.
    [[nodiscard]] auto definitions(UnitGroup group) const -> std::vector<UnitDefinition>;
    [[nodiscard]] auto definition_of(std::string_view name) const -> std::optional<UnitDefinition>;

private:
    struct Entry {
        UnitDefinition definition;
        Unit unit;
    };
    using Entries = std::map<std::string, Entry, std::less<>>;
    [[nodiscard]] static auto build() -> UnitTable;
    [[nodiscard]] auto named(std::string_view name) const -> Result<Unit>;
    [[nodiscard]] auto entry_for(const UnitDefinition& definition, const BigRational& zero) const -> Result<Entry>;
    [[nodiscard]] auto with(const UnitDefinition& definition, const BigRational& zero) const -> Result<UnitTable>;
    [[nodiscard]] auto single(std::string_view text) const -> Result<Quantity>;
    friend class UnitReader;

    std::shared_ptr<const Entries> entries_ = std::make_shared<const Entries>();
};

// ---- Numbers --------------------------------------------------------------------------------------------------------------

// "12", "-0.5", "1.5e-3", "5/9": exactly. syntax_error for other text; overflow for more than 1000 characters or an exponent above
// 5000.
[[nodiscard]] auto read_number(std::string_view text) -> Result<BigRational>;
// The number that a double is. domain_error unless it is finite.
[[nodiscard]] auto exact_number_of(double x) -> Result<BigRational>;

}  // namespace nimblecas::units

// Shared by the implementation units; not exported.
namespace nimblecas::units {

struct UnitRow {
    std::string_view name;
    std::string_view definition;
    UnitPrefixes prefixes{};
    UnitGroup group{};
    std::string_view zero = "0";
};
[[nodiscard]] auto standard_rows() -> std::span<const UnitRow>;  // each after those that it uses
[[nodiscard]] auto currency_codes() -> std::span<const std::string_view>;
// The power of ten or of 1024 of the prefixes of a kind, by their names.
struct PrefixRow {
    std::string_view name;
    std::int64_t base;
    std::int64_t power;
    bool for_data;     // also a prefix for data
    bool only_data;
};
[[nodiscard]] auto prefix_rows() -> std::span<const PrefixRow>;

}  // namespace nimblecas::units
