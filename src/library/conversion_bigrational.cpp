// Implementation of nimblecas.library.bigrational.
// @author Olumuyiwa Oluwasanmi

module nimblecas.library.bigrational;

import std;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.library;

namespace nimblecas {

auto to_value(BigRational value) -> Value { return Value{std::move(value)}; }
auto exact_number(const Value& value) -> std::optional<BigRational> { return value.get<BigRational>(); }

}  // namespace nimblecas
