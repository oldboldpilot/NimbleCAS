// Tensors as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.tensor_arguments;

import std;
import nimblecas.library;
import nimblecas.tensor_algebra;

export namespace nimblecas {

// A record {coordinates: [t, x], positions: [up, down], components: [[a, b], [c, d]]}, the components nested as deep as there are
// positions, or in one list.
template <>
struct Conversion<Tensor> {
    static constexpr std::string_view name = "a tensor: a record of coordinates, positions and components";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Tensor>;
    [[nodiscard]] static auto to(const Tensor& x) -> Value;
};

}  // namespace nimblecas
