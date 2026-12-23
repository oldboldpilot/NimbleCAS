// Every function of NimbleCAS that text can call, as one Library.
// @author Olumuyiwa Oluwasanmi
//
// scripts/bindings.py generates the registrations from the module interfaces, and a test fails when
// they are out of date. `python scripts/bindings.py missing` lists what is not bound, and why.

export module nimblecas.standard_library;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.library;

export namespace nimblecas {

// Built at the first call, then shared. Safe to use from several threads.
[[nodiscard]] auto standard_library() -> const Library&;

// A function of one real variable, given as an expression with at most one symbol. Where the
// expression has no value, the function returns a NaN.
template <>
struct Conversion<std::function<double(double)>> {
    static constexpr std::string_view name = "an expression with at most one symbol";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::function<double(double)>>;
};

}  // namespace nimblecas

namespace nimblecas {

auto bind_all(Library& library) -> void;  // generated

// An enumeration as the names of its values.
template <class Table>
[[nodiscard]] auto enumerator_from(const Value& v, const Table& table) {
    using E = typename Table::value_type::second_type;
    const auto name = v.get<std::string>();
    const auto found = std::ranges::find(table, name.value_or(""), &Table::value_type::first);
    return found == table.end() ? std::optional<E>{} : std::optional<E>{found->second};
}
template <class E, class Table>
[[nodiscard]] auto enumerator_to(E x, const Table& table) -> Value {
    const auto found = std::ranges::find(table, x, &Table::value_type::second);
    return found == table.end() ? Value{} : Value{std::string{found->first}};
}

}  // namespace nimblecas
