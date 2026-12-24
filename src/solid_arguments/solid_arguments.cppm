// Polyhedra as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.solid_arguments;

import std;
import nimblecas.library;
import nimblecas.polyhedra;

export namespace nimblecas {

// The name of a uniform solid, such as icosahedron, or a record of corners, with exact numbers, and faces.
template <>
struct Conversion<geometry::Polyhedron> {
    static constexpr std::string_view name = "a solid: a name such as icosahedron, or a record of corners and faces";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<geometry::Polyhedron>;
    [[nodiscard]] static auto to(const geometry::Polyhedron& x) -> Value;
};

}  // namespace nimblecas
