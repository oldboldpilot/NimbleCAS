# Argument readers

Thirteen small C++23 modules convert specific types from text values to C++ objects, so that library functions can be called with arguments known only at runtime. Each module specializes `Conversion<T>` from `nimblecas.library` for the types of one domain. When a type appears in a function parameter, `scripts/bindings.py` adds the corresponding argument reader to the binding, so a change to the type compiles only the code that names it.

| Module | Type(s) | Text accepted |
| :--- | :--- | :--- |
| `function_arguments` | `std::function<double(double)>` | An expression with at most one symbol besides `pi` and `e`. Where the expression has no value, the function returns a NaN. |
| | `std::function<double(double, double)>` | An expression in `x` and `y`, or in `u` and `v`, `theta` and `phi`, `s` and `t`. Or the record that `plot.sample_grid` returns, interpolating linearly between its points and having no value outside. |
| | `std::function<std::complex<double>(std::complex<double>)>` | An expression in `z`, with `i` the imaginary unit. |
| | `std::function<std::complex<double>(double)>` | An expression with at most one symbol, with `i` the imaginary unit. |
| | `std::function<bool(double, double)>` | A condition on `x` and `y`, such as `"x^2 + y^2 < 1"`. |
| | `std::function<bool(std::complex<double>)>` | A condition on `z`, such as `"abs(z) < 1"`. |
| `space_arguments` | `space_plot::Scalar3` | An expression in `x`, `y` and `z`. |
| | `space_plot::VectorField3` | A list of three expressions in `x`, `y` and `z`. |
| | `space_plot::Curve3` | A list of three expressions with at most one symbol. |
| | `space_plot::Patch3` | A list of three expressions in `u` and `v`, or in `x` and `y`, `theta` and `phi`, `s` and `t`. |
| | `std::function<bool(space_plot::Vec3)>` | A condition on `x`, `y` and `z`, such as `"x + y < z"`. |
| `color_arguments` | `graphics::Color` | A colour name, `"#rrggbb"` in hexadecimal, or `[red, green, blue]` with an optional fourth number 0 to 255 for opacity. |
| `chart_arguments` | `charts::Interval` | `[low, high]`, or `[low, high, with_low, with_high]` where the last two booleans say whether the ends belong to the interval. `infinity` and `-infinity` stand for no bound. |
| `graph_arguments` | `Graph` | The text that `Graph::to_string` gives, a square list of rows with weights and 0 for no edge, directed unless symmetric. Or a record `{edges: [[from, to], [from, to, weight], ...], vertices: n, directed: true}` where vertices is one more than the largest number used unless given. |
| `unit_arguments` | `units::Quantity` | Text such as `"12.5 km/h"` in the units of `units::UnitTable::standard()`, or a number. |
| | `units::Unit` | A unit name such as `"km/h"`. |
| `library.dense_matrix` | `RealMatrix`, `DenseMatrix` | A list of rows of real or of complex numbers. In [`nimblecas.library`](library.md). |
| `system_arguments` | `lti::TransferFunction` | A quotient of polynomials in `s` as an expression, which is reduced to lowest terms and stands for a system in continuous time. Or a record `{num: [1], den: [1, 2, 1], dt: 0, delay: 0}` with the constant terms first. |
| `date_arguments` | `finance::Date` | Text `"2026-12-23"` or a list `[2026, 12, 23]`. |
| `tensor_arguments` | `Tensor` | A record `{coordinates: [t, x], positions: [up, down], components: [[1, 2], [3, 4]]}`. Components nest as deep as there are positions, or list flat. |
| `root_arguments` | `RootSum` | A rational number, or a sum of square roots such as `1/2 + sqrt(5)/2`. Written as text unless rational. |
| `link_arguments` | `topology::Link` | A name (`unknot`, `hopf_link`, `trefoil`, `figure_eight`, `solomon_link`, `cinquefoil`, `whitehead_link`, `borromean_rings`), a planar diagram code `[[1, 5, 2, 4], ...]`, a record `{crossings: [...], free_loops: 1}`, or a closed braid `{braid: [1, 1, 1], strands: 2}`. |
| `solid_arguments` | `geometry::Polyhedron` | The name of a uniform solid such as `icosahedron`, or a record `{corners: [...], faces: [...]}` with exact numbers or sums of square roots. |

## API

Each module exports a specialization of `Conversion<T>` with the following:

- `Conversion<T>::name`: A static constexpr `std::string_view` describing the type for error messages.
- `Conversion<T>::from(const Value& v)`: Returns `std::optional<T>`. Reads the value and returns the object, or `std::nullopt` if `v` is not a valid instance of `T`.
- `Conversion<T>::to(const T& x)`: Returns a `Value`. Converts the object back to text or structure for output. The function types have no `to`. For all others `from` reads the text of `to` as the same object.

The `function_arguments` module also exports:

- `PointFunction`: A type alias for `std::function<double(std::span<const double>)>`, a function of a point with as many coordinates as there are variables.
- `point_functions(const Value& v, std::size_t count, std::size_t variables)`: Reads `count` functions of the given number of variables from a list or a single value. Returns `std::optional<std::vector<PointFunction>>`. One variable may have any name; two are `x` and `y`, `u` and `v`, `theta` and `phi`, or `s` and `t`, in this order; three are `x`, `y` and `z`. Returns `std::nullopt` for other symbol combinations, more than 2000 expression nodes, or incompatible values.
- `point_condition(const Value& v, std::size_t variables)`: Returns `std::optional<std::function<bool(std::span<const double>)>>`, a condition on the given number of variables. It is text such as `"x^2 + y^2 < 1 and (x > 0 or y > 0)"`, or an expression that is positive where the condition holds. Returns `std::nullopt` for symbols outside the allowed set, more than 4000 characters, or values that do not convert. Where a side of a comparison has no value, the condition does not hold.

The helpers in `nimblecas.library` retrieve members of records passed as arguments:

- `member_value(const Value& v, std::string_view name)`: Returns `std::optional<Value>`, the named member of a record or named arguments, or `std::nullopt`.
- `member_as<T>(const Value& v, std::string_view name)`: Returns `std::optional<T>`, converting the member with `Conversion<T>::from`, or `std::nullopt` if not found or does not convert.
- `has_member(const Value& v, std::string_view name)`: Returns `bool`, true if `v` is a record with this member.
- `has_only_members(const Value& v, std::initializer_list<std::string_view> names)`: Returns `bool`, true if `v` is a record and has no members but these; some may be missing.

## Limits and errors

- `Conversion<T>::from` returns `std::nullopt` for any value that is not a valid `T`. It does not throw.
- Expressions are rejected if they exceed 2000 nodes. Conditions are rejected if they exceed 4000 characters.
- When an expression evaluates to no value (for example, division by zero), functions return a NaN; conditions treat this as false.
- Dates, graphs and quantities take exact numbers only, and `RootSum` and `Polyhedron` exact numbers and square roots of them: a binary floating-point number is refused.

## How to add a type

Create a small module `src/<area>_arguments/<area>_arguments.cppm` that exports a specialization of `Conversion<T>` for your type `T`, with `name`, `from`, and optionally `to`. Import the base `library` module and your type's module. Add `"<area>_arguments"` to the `READERS` set in `scripts/bindings.py`. Add any new argument conversion to the `HAND` dictionary in that script, mapping your qualified type name to the module name. Run `python scripts/bindings.py write` to regenerate the bindings.

## Example

From `tests/argument_readers_tests.cpp`:

```cpp
import nimblecas.library;
import nimblecas.graph;
import nimblecas.tensor_algebra;
import nimblecas.root_sums;
import nimblecas.units;

auto value_of(std::string_view text) -> Value { return Library{}.evaluate(text).value_or(Value{}); }

template <class T>
auto reads(std::string_view text) -> std::optional<T> { return Conversion<T>::from(value_of(text)); }

// gives: the text is read, and the predicate holds for what it gives. refuses: it is not read.
auto objects(TestContext& t) -> void {
    gives<Graph>(t, "{edges: [[0, 1], [1, 2, 5]]}", [](const Graph& g) { return g.to_string() == "undirected n=3 {0-1:1, 1-2:5}"; });
    gives<Graph>(t, "[[0, 2], [0, 0]]", [](const Graph& g) { return g.to_string() == "directed n=2 {0-1:2}"; });
    refuses<Graph>(t, "{edges: [[0, 1]], vertices: 1}");

    gives<units::Quantity>(t, "\"3/2 m\"", [](const auto& q) { return q.number.to_string() == "3/2" && q.unit.to_string() == "m"; });
    refuses<units::Unit>(t, "\"no such unit\"");

    gives<RealMatrix>(t, "[[1, 1/2], [0, -3]]", [](const RealMatrix& m) { return m.rows() == 2 && m.at(0, 1) == 0.5 && m.at(1, 1) == -3.0; });
    refuses<RealMatrix>(t, "[[1, 2], [3]]");

    gives<lti::TransferFunction>(t, "(s + 1)/((s - 9/4)*(s + 1))", [](const auto& g) { return g.den.size() == 2 && g.den.at(0) == -2.25 * g.num.at(0); });

    gives<Tensor>(t, "{coordinates: [t, x], positions: [up, down], components: [[1, 2], [3, 4]]}", [](const Tensor& a) { return a.rank() == 2 && a.components().size() == 4 && a.components().back().to_string() == "4"; });

    gives<RootSum>(t, "sqrt(8)", [](const RootSum& r) { return r.multiply(r) == RootSum::from_int(8); });
    refuses<RootSum>(t, "sqrt(-1)");

    gives<geometry::Polyhedron>(t, "octahedron", [](const auto& p) { return p.corners.size() == 6 && p.faces.size() == 8; });
}
```

This is the test `objects`, shortened. The test `functions` has the functions and conditions, `figures` the functions of a point in space, colours and intervals. The fuzz test of each module, such as `tests/fuzz/graph_arguments_fuzz.cpp`, has the laws that an object reads back from its text and that any value is refused or read.

## See also

- [`nimblecas.library`](library.md): `Value`, `Conversion`, and `MemberReader` for structs that `scripts/bindings.py` describes
- [`nimblecas.standard_library`](standard_library.md): what a user writes for each type
- [`nimblecas.space_plot`](space_plot.md): `polyhedron_mesh`, which makes a drawing of a solid
