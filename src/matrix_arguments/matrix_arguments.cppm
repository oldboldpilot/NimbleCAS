// Real matrices of the statistics modules as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.matrix_arguments;

import std;
import nimblecas.library;
import nimblecas.statbase;

export namespace nimblecas {

template <>
struct Conversion<RealMatrix> {
    static constexpr std::string_view name = "a list of rows of real numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<RealMatrix>;
    [[nodiscard]] static auto to(const RealMatrix& x) -> Value;
};

}  // namespace nimblecas
