// Functions and conditions that text gives as expressions.
// @author Olumuyiwa Oluwasanmi
//
// A module of its own, so that a change of these types compiles only the bindings that name them.

export module nimblecas.function_arguments;

import std;
import nimblecas.library;

export namespace nimblecas {

// A function of the coordinates of a point, whose number is that of the variables.
using PointFunction = std::function<double(std::span<const double>)>;

// `count` functions of one, two or three variables from a list of so many expressions, or for one from the expression itself. One variable may
// have any name; two are x and y, u and v, theta and phi, or s and t, in this order; three are x, y and z. The names pi and e stand for the
// constants. Where an expression has no value the function returns a NaN. nullopt for other symbols and for more than 2000 nodes.
[[nodiscard]] auto point_functions(const Value& v, std::size_t count, std::size_t variables) -> std::optional<std::vector<PointFunction>>;

// A condition on one, two or three such variables: text such as "x^2 + y^2 < 1 and (x > 0 or y > 0)", or an expression that is positive where it
// holds. It does not hold where a side has no value.
[[nodiscard]] auto point_condition(const Value& v, std::size_t variables) -> std::optional<std::function<bool(std::span<const double>)>>;

// A function of one real variable, given as an expression with at most one symbol besides pi and e. Where the
// expression has no value, the function returns a NaN.
template <>
struct Conversion<std::function<double(double)>> {
    static constexpr std::string_view name = "an expression with at most one symbol";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<double(double)>>;
};
// Also the record that plot.sample_grid gives: linear between its points, without a value outside.
template <>
struct Conversion<std::function<double(double, double)>> {
    static constexpr std::string_view name = "an expression in x and y (or u and v, theta and phi, s and t)";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<double(double, double)>>;
};
// Where a complex function has no value both parts are NaN.
template <>
struct Conversion<std::function<std::complex<double>(std::complex<double>)>> {
    static constexpr std::string_view name = "an expression in z, with i the imaginary unit";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<std::complex<double>(std::complex<double>)>>;
};
template <>
struct Conversion<std::function<std::complex<double>(double)>> {
    static constexpr std::string_view name = "an expression with at most one symbol, with i the imaginary unit";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<std::complex<double>(double)>>;
};
template <>
struct Conversion<std::function<bool(double, double)>> {
    static constexpr std::string_view name = "a condition on x and y, such as \"x^2 + y^2 < 1\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<bool(double, double)>>;
};
template <>
struct Conversion<std::function<bool(std::complex<double>)>> {
    static constexpr std::string_view name = "a condition on z, such as \"abs(z) < 1\"";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<bool(std::complex<double>)>>;
};

}  // namespace nimblecas
