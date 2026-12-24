# `nimblecas.library` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/library/library.cppm`, `src/library/library.cpp`

Functions called by name, with values that are known only at run time. A document or a request from
an agent gives text, and the library turns that text into typed calls of the other modules.

```cpp
import nimblecas.library;
```

This interface names no matrix, polynomial, expression or scene, so a change of those types does not compile its users
again. Seven small interfaces, all part of this module, bring the conversions of the types of another module. Import
those whose types your functions take or return:

| Interface | Types |
| :--- | :--- |
| `nimblecas.library.bigrational` | `BigRational`, `BigInt`; `to_value`, `exact_number` |
| `nimblecas.library.symbolic` | `Expr`; `as_expression` |
| `nimblecas.library.ratpoly` | `Rational`, `RationalPoly` |
| `nimblecas.library.bigratpoly` | `BigRationalPoly` |
| `nimblecas.library.matrix` | `Matrix` |
| `nimblecas.library.bigmatrix` | `BigMatrix` |
| `nimblecas.library.dense_matrix` | `RealMatrix`, `DenseMatrix` |
| `nimblecas.library.graphics` | `Graphic`, `graphics::Scene`, `graphics::Animation` |

Without the import, `Library::add` does not compile for such a function: "a parameter type has no Conversion".

## Values

A `Value` is one of: nothing; true or false; an exact number; a floating-point number; a complex
number; text; an expression (`Expr`); a `List` (a list of values); a `Record` (written as `{name: value, other: 123}`);
a `Graphic` (a shared [`graphics::Scene`](graphics.md), written as `graphic(640x480)`, which does not read back as text);
or `NamedArguments` (the arguments of a call that were given by name).

`parse_value` reads `12`, `-1.5`, `2e-3`, `7/3`, `true`, `"text"`, `[1, [2, x]]`, `{x: 1, y: 2}` and expressions such
as `x^2 + 1`. A number written in text is exact, and it has no size limit. `Value::to_string` writes
the same form. A bare symbol is accepted where text is needed.

A call may give arguments by name after the others: `f(1, [2, 3], title = "a")`. They reach the function as one last value
of the kind `NamedArguments`, each name once. A parameter that is a `Described` struct takes them, or a record, for its members. A
function that reads its arguments with a `CallReader` can also take single parameters by name. This holds for a call that stands
alone, in a list or as an argument, not for one inside an expression such as `1 + f(x, a = 2)`, which is a `syntax_error`.

## API

| Name | Purpose |
| :--- | :--- |
| `Value` | One value. Built from any of the types above. |
| `Value::get<T>()` | The stored `T`, or nothing when the value holds another type. |
| `Value::holds()`, `ValueKind` | What the value holds: `nothing`, `truth`, `exact`, `real`, `complex`, `text`, `expression`, `list`, `record`, `graphic` or `named`. |
| `kKindOf<T>` | The `ValueKind` of the values that hold a `T`. |
| `integer_digits(value)` | The decimal digits of a value that is an exact integer, or nothing. |
| `integer_value(x)`, `natural_value(x)` | The value of a signed or an unsigned 64-bit integer. |
| `Value::to_string()` | The text of the value, in the form `parse_value` reads back. Nothing, a complex number, a graphic, named arguments, an infinite or an undefined number do not read back. A binary floating-point number is written as the exact decimal it prints as. |
| `Value::kind()` | The kind as a word, such as `number` or `list`. |
| `Value::operator==` | Equal when the kinds and the contents are equal. |
| `List`, `Record`, `Field` | A list of values; a list of named fields (`name`, `value`). |
| `Graphic` | A shared, unchangeable `graphics::Scene`. Two graphics are equal when their scenes are equal. `Graphic::recipe` holds how a figure of layers was made, for `draw.overlay` of [`standard_library`](standard_library.md); it does not count for equality. |
| `NamedArguments` | Arguments given by name, as a `Record` of field names and values. |
| `CallError` | An error: its `code` (a `MathError`), a `message` for a reader, and `unfit`. |
| `CallResult<T>` | `std::expected<T, CallError>`. |
| `parse_value(text)` | Reads one value from text. Refused for text that is not a value, and for lists nested deeper than 64. |
| `to_value(BigRational)`, `exact_number(value)`, `as_double(value)`, `as_expression(value)` | Converts a value to a rational, a number, or an expression. Each gives nothing when the value does not fit. |
| `Conversion<T>` | How a `T` is read from a `Value` (`from`), made into a `Value` (`to`), and named to a reader (`name`). There are conversions for `bool`, `double`, the integer types, `BigInt`, `Rational` (within 64 bits), `BigRational`, `std::complex<double>`, `std::string`, `std::string_view` (output only), `Expr`, `Value`, `RationalPoly`, `BigRationalPoly`, `Matrix`, `BigMatrix`, `graphics::Scene`, `std::vector<T>`, `std::array<T, N>`, `std::optional<T>`, `std::pair`, `std::map<std::string, T>` (text keys only), `std::variant<T...>`, and `std::tuple` (output only). |
| `Described` | A concept: a struct of public data whose `Conversion<T>` has `members` (their names in order), `flat` (whether all are real numbers) and `visit(x, f)`, which calls `f(name, member, needed)` for each. `scripts/bindings.py` writes these. |
| `MemberReader` | Hands out the parts of a value to the members of a struct. A record and named arguments give them by name, where `colour` is read as `color` and `x_range = [a, b]` as `x_min` and `x_max`. A list gives them in order: all of them for a `flat` struct, else as many as there are. A text alone is the first member. `MemberReader::problem()` is the first thing that was wrong, or empty. |
| `read_members` | `auto read_members(const Value& v, T start) -> std::expected<T, std::string>`: reads the members of `v` into a copy of `start`, of a `Described` type `T`. |
| `read_struct` | `auto read_struct(const Value& v) -> std::optional<T>`: reads a `Described` type `T` from `v`, starting with default members. |
| `CallReader` | Reads arguments that may be given by name: `take(i, otherwise)` reads parameter `i` as type `T`, `spread(i, start)` reads a struct of options, which also gets the named arguments that nobody took and that are its members, `members_by_name(start)` does only the latter. `problem()` is what was wrong, also a name that no parameter took; call it last. `spread_names()` has the named arguments that went to structs. |
| `member_value` | `auto member_value(const Value& v, std::string_view name) -> std::optional<Value>`: the member of a record or of named arguments. `member_as<T>(v, name)` is the same as a `T`, and empty also when the member does not convert. |
| `has_member` | `auto has_member(const Value& v, std::string_view name) -> bool`: whether `v` is a record with this member. `has_only_members(v, names)`: whether it is a record without members but these. |
| `describe_members` | `auto describe_members<T>(std::vector<std::string>& out) -> void`: fills `out` with `"name: description"` for each member of a `Described` type `T`. |
| `LibraryFunction::options` | What can be given by name, as `"name: what it must be"`. A function with options gets expressions of `pi` and `e` alone, such as `2*pi`, as numbers. |
| `LibraryFunction::held`, `LibraryFunction::invoke_held` | For a function that evaluates arguments itself, more than once and with names of its own: the first `held` arguments reach `invoke_held` as their text, with the library and the names that hold where the call stands. `draw.animate` is one. |
| `LibraryFunction::class_name` | The name of the class of a member function. |
| `Library::add(LibraryFunction)` | Registers a function that handles its own argument reading and error reporting, in addition to the template overload. |
| `Owner<T>`, `OwnerOf<T>` | The type that owns an argument: `std::span<const T>` is owned as `std::vector<T>`, and `std::string_view` as `std::string`. |
| `Argument<T>` | A concept: `T` is a parameter with a conversion. |
| `LibraryFunction` | One registered function: `module_name`, `name`, the `parameters` (what each argument must be), and `invoke`. |
| `Library::add(module, name, function)` | Registers a function. Its parameter and result types must have a conversion. A name may be registered more than once. |
| `Library::functions()` | The registered functions. |
| `Library::contains(name)` | True when a call finds this name. |
| `Library::call(name, arguments)` | Calls `name` or `module.name` with a list of values. |
| `Library::evaluate(text)` | Reads text such as `gamma(5) / 2` and replaces each call by its result. |
| `Library::call(name, arguments, names)` | The same with the names that a function with held arguments sees. |
| `Library::held(name)` | How many arguments the functions of this name take as text; 0 when there is none. |
| `Library::evaluate(text, names)` | The same, with names bound to values. `Library::Names`, or `BoundNames`, is a map from name to value. |
| `Library::revision()` | A number that changes whenever a function is added. Zero for a library without functions. Two libraries never share a revision, except copies. |
| `ResultConversion<R>` | How a function's result is made into a `Value`. A `Result<T>` result is converted, and its error is passed on. |

A parameter or a result needs a `Conversion`. A result type can also be `std::optional`, `std::pair`,
`std::tuple`, `std::array` or `Result<T>`, and a parameter of `std::span<const T>` or `std::vector<T>` takes a list.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` with `unfit` true | No function has the name, or the arguments do not fit any form of it: the number of arguments is wrong, or an argument has the wrong kind. The message says what is wrong, for example `half: argument 1 must be a real number, not text`. |
| `domain_error` with `unfit` false | The function ran and returned an error. The message is the error text of that function, for example `trace: domain error`. |
| `domain_error` | The name is in several modules and is written short. The message lists the full names. |
| `syntax_error` | Text that is not a value or an expression; a text longer than 20000 characters; lists nested deeper than 64; expressions nested too deeply; a decimal exponent of more than 10000 in size, such as `1e99999`. |
| `overflow` | A result larger than 64 bits is used inside an expression. |

Other rules:

- An exact number is accepted for a `double` parameter. A floating-point number is refused for an
  exact parameter. It is never turned into an exact value.
- When several modules have the same name, a short call such as `shared(1)` is refused. A full name
  such as `one.shared(1)` works.
- A call whose arguments do not fit, such as `gamma(x)` with a symbol `x`, stays as it is when it is part of
  an expression, so `half(x)` is left as a symbolic call.

## Example

This is the test `calls` in `tests/library_tests.cpp`. The library has the function `half`, which takes
a double. Its argument is exact:

```cpp
Library library;
library.add("demo", "half", [](double x) { return x / 2; });
const auto value = library.evaluate("half(5)");   // value->to_string() is "2.5"
const auto bad = library.evaluate("half(\"a\")");  // "half: argument 1 must be a real number, not text"
```

## See also

- [`nimblecas.execdoc`](execdoc.md), which runs cells of documents through a library
- [`nimblecas.standard_library`](standard_library.md), the library of all the modules
- [`nimblecas.graphics`](graphics.md)
- [Documentation hub](../Index.md)
