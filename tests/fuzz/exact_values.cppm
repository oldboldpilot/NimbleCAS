// The exact value of an expression, for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.values;

import std;
import nimblecas.bigrational;
import nimblecas.symbolic;

export namespace nimblecas::fuzz {

// The exact value of an expression at rational x and y, computed here independently of the
// symbolic modules. A function application is read as an arbitrary rational function fixed by
// the function's name, since no rewriting rule may depend on what the function is. Nothing when
// the value is undefined (0 to a power that is not positive), a symbol is unbound, an exponent
// is not an integer of small size, or the numbers grow past 10^400.
[[nodiscard]] auto exact_value(const Expr& e, const BigRational& x, const BigRational& y)
    -> std::optional<BigRational>;
// The same for symbols of any names: value_of gives each its value, or nothing.
[[nodiscard]] auto exact_value(const Expr& e, const std::function<std::optional<BigRational>(const std::string&)>& value_of)
    -> std::optional<BigRational>;

}  // namespace nimblecas::fuzz
