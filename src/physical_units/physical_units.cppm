// Units and dimensional analysis: exact conversion of units, the dimensions of expressions, and Buckingham's theorem.
// @author Olumuyiwa Oluwasanmi
//
// References: The International System of Units (9th edition, 2019); NIST Special Publication 811; Buckingham, Phys. Rev. 4
// (1914) 345.
//
// The factors are exact rational numbers, so units with an irrational or a measured factor (degree, dalton) are not known.
//
// Errors:
//   syntax_error     text that is not a unit, or a unit that is not known
//   domain_error     dimensions that do not agree, or a temperature scale with an offset inside of a product
//   overflow         powers or parentheses above the limits, or a number above the range of double
//   not_implemented  dimension_of: a power that is not a rational constant

export module nimblecas.physical_units;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas {

// The powers of kg, m, s, A, K, mol and cd.
using UnitPowers = std::array<Rational, 7>;
struct PhysicalUnit {
    UnitPowers powers{};
    BigRational factor = BigRational::from_int(1);  // one of it is `factor` of the coherent SI unit
    BigRational offset;                             // of degC and degF: the value in K is factor times the number, plus this
};

// A product such as "kg m^2/s^2", "kJ/(mol K)" or "1/s": symbols with integer powers from -100 to 100, spaces or `*`, `/` and
// parentheses. A product after a division needs parentheses: "J/mol K" is a syntax_error. overflow for more than 200
// symbols, counted with their powers, or 50 nested parentheses. "1" is the unit of pure numbers.
//
// Known are the units of the SI and those used with it: m g s A K mol cd, Hz N Pa J W C V F ohm S Wb T H lm lx Bq Gy Sv kat, rad sr,
// L l t bar eV with all prefixes from q (1e-30) to Q (1e30), where u is micro; and without prefixes min h d au atm torr mmHg cal
// (4.184 J) in ft yd mi lb oz lbf psi BTU (of the International Table) hp (550 ft lbf/s) degC degF degR. A name in this list is
// read as such before a prefix is tried, so "min" is a minute.
[[nodiscard]] auto parse_unit(std::string_view text) -> Result<PhysicalUnit>;
// "kg m^2 s^-2", "m^(1/2)", or "1" for no dimension.
[[nodiscard]] auto dimension_name(const UnitPowers& powers) -> std::string;
// The number with value from = number to. domain_error when the dimensions differ. The error is that of rounding.
[[nodiscard]] auto convert_unit(double value, std::string_view from, std::string_view to) -> Result<double>;
// One `from` in units of `to`, exactly. For temperature scales that is the ratio of the sizes of a degree.
[[nodiscard]] auto conversion_factor(std::string_view from, std::string_view to) -> Result<BigRational>;

// The dimension of an expression whose symbols have these dimensions. The terms of a sum have to agree, a power of a quantity with a
// dimension has to be a rational constant (of type double: a multiple of 1/1024), and arguments of functions other than sqrt, cbrt
// and abs have none. The constant 0 agrees with every dimension, and alone it has none. domain_error for a symbol that is not in the table.
[[nodiscard]] auto dimension_of(const Expr& expression, const std::map<std::string, UnitPowers>& symbols) -> Result<UnitPowers>;

// Buckingham's theorem: a basis of the exponents e with the product of the v_i^e_i free of dimension. It has as many elements as
// there are variables, less the rank of the table of their powers. Exponents are integers without a common divisor, and the first that
// is not 0 is positive. For 1 to 100 variables.
[[nodiscard]] auto dimensionless_groups(std::span<const UnitPowers> variables) -> Result<std::vector<std::vector<BigInt>>>;
// For 1 to 100 variables, the exponents a with the dimension of the target = that of the product of the v_i^a_i. domain_error when
// no exponents do that, and
// undefined_value when they are not unique.
[[nodiscard]] auto product_formula(const UnitPowers& target, std::span<const UnitPowers> variables) -> Result<std::vector<BigRational>>;

}  // namespace nimblecas
