// Sums of square roots as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.root_arguments;

import std;
import nimblecas.library;
import nimblecas.root_sums;

export namespace nimblecas {

// A rational number, or a sum of square roots such as 1/2 + sqrt(5)/2; written as text unless it is rational.
template <>
struct Conversion<RootSum> {
    static constexpr std::string_view name = "a sum of square roots, such as 1/2 + sqrt(5)/2";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<RootSum>;
    [[nodiscard]] static auto to(const RootSum& x) -> Value;
};

}  // namespace nimblecas
