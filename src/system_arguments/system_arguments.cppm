// Transfer functions and matrices of linear systems as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.system_arguments;

import std;
import nimblecas.library;
import nimblecas.linear_systems;

export namespace nimblecas {

template <>
struct Conversion<lti::RealMatrix> {
    static constexpr std::string_view name = "a list of rows of real numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<lti::RealMatrix>;
    [[nodiscard]] static auto to(const lti::RealMatrix& x) -> Value;
};
// A quotient of polynomials in s as an expression, for continuous time; or a record {num: [1], den: [1, 2, 1], dt: 0, delay: 0} with
// the constant terms first.
template <>
struct Conversion<lti::TransferFunction> {
    static constexpr std::string_view name = "a transfer function, such as 1/(s^2 + 2*s + 1), or a record of num, den, dt and delay";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<lti::TransferFunction>;
    [[nodiscard]] static auto to(const lti::TransferFunction& x) -> Value;
};

}  // namespace nimblecas
