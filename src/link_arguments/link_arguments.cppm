// Knots and links as arguments and results of functions that text calls.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.link_arguments;

import std;
import nimblecas.knots;
import nimblecas.library;

export namespace nimblecas {

// The planar diagram code [[1, 5, 2, 4], ...], each crossing with its four edges counterclockwise from the incoming lower one; a record
// {crossings: [[1, 5, 2, 4], ...], free_loops: 1}; a closed braid {braid: [1, 1, 1], strands: 2}, where strands is one more than the largest
// generator unless it is given; or a name: unknot, hopf_link, trefoil, figure_eight, solomon_link, cinquefoil, whitehead_link, borromean_rings.
template <>
struct Conversion<topology::Link> {
    static constexpr std::string_view name = "a link: a name such as trefoil, a planar diagram code, or a record of braid and strands";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<topology::Link>;
    [[nodiscard]] static auto to(const topology::Link& x) -> Value;
};

}  // namespace nimblecas
