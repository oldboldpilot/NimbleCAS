// Functions of a point in space, curves, surfaces and fields that text gives as expressions.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.space_arguments;

import std;
import nimblecas.library;
import nimblecas.space_plot;

export namespace nimblecas {

// A function of a point in space is an expression in x, y and z, or the record that space_plot.sample_volume gives; a field is a list of three, or
// {box: [[-1, -1, -1], [1, 1, 1]], counts: [2, 2, 2], vectors: [...]}. Between the points of a table the values are linear, outside there are none.
// The rest is as nimblecas.function_arguments says.

template <>
struct Conversion<space_plot::Scalar3> {
    static constexpr std::string_view name = "an expression in x, y and z";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<space_plot::Scalar3>;
};
template <>
struct Conversion<space_plot::VectorField3> {
    static constexpr std::string_view name = "a list of three expressions in x, y and z";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<space_plot::VectorField3>;
};
template <>
struct Conversion<space_plot::Curve3> {
    static constexpr std::string_view name = "a list of three expressions with at most one symbol";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<space_plot::Curve3>;
};
template <>
struct Conversion<space_plot::Patch3> {
    static constexpr std::string_view name = "a list of three expressions in u and v (or x and y, theta and phi, s and t)";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<space_plot::Patch3>;
};
template <>
struct Conversion<std::function<bool(space_plot::Vec3)>> {
    static constexpr std::string_view name = "a condition on x, y and z, such as \"x + y < z\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<bool(space_plot::Vec3)>>;
};

}  // namespace nimblecas
