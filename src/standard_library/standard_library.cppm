// Every function of NimbleCAS that text can call, as one Library.
// @author Olumuyiwa Oluwasanmi
//
// scripts/bindings.py generates the registrations from the module interfaces, and a test fails when
// they are out of date. `python scripts/bindings.py missing` lists what is not bound, and why.
//
// This interface has only what all bindings need. How text gives a graph, a tensor, a quantity or a function is in the modules
// function_arguments, figure_arguments, graph_arguments and so on, and a binding imports those whose types it names.
// What the bindings of figures need is in nimblecas.standard_library.figures.

export module nimblecas.standard_library;

import std;
import nimblecas.library;

export namespace nimblecas {

// Built at the first call, then shared. Safe to use from several threads.
[[nodiscard]] auto standard_library() -> const Library&;

}  // namespace nimblecas

namespace nimblecas {

auto bind_all(Library& library) -> void;  // generated

// An enumeration as the names of its values.
template <class Table>
[[nodiscard]] auto enumerator_from(const Value& v, const Table& table) {
    using E = typename Table::value_type::second_type;
    const auto name = Conversion<std::string>::from(v);
    const auto found = std::ranges::find(table, name.value_or(""), &Table::value_type::first);
    return found == table.end() ? std::optional<E>{} : std::optional<E>{found->second};
}
template <class E, class Table>
[[nodiscard]] auto enumerator_to(E x, const Table& table) -> Value {
    const auto found = std::ranges::find(table, x, &Table::value_type::second);
    return found == table.end() ? Value{} : Value{std::string{found->first}};
}

// One line of LibraryFunction::options.
template <class T>
auto describe_option(std::vector<std::string>& out, std::string_view name) -> void {
    out.push_back(std::format("{}: {}", name, Conversion<T>::name));
}
template <class R>
[[nodiscard]] auto to_result(const R& result) -> CallResult<Value> {
    return ResultConversion<R>::to(result);
}

}  // namespace nimblecas
