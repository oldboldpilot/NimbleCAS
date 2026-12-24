// Exact numbers as values of nimblecas.library.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.library.bigrational;

import std;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.library;

export namespace nimblecas {

template <>
inline constexpr ValueKind kKindOf<BigRational> = ValueKind::exact;

[[nodiscard]] auto to_value(BigRational value) -> Value;
[[nodiscard]] auto exact_number(const Value& value) -> std::optional<BigRational>;

template <>
struct Conversion<BigRational> {
    static constexpr std::string_view name = "an exact number";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<BigRational> { return exact_number(v); }
    [[nodiscard]] static auto to(const BigRational& x) -> Value { return to_value(x); }
};
template <>
struct Conversion<BigInt> {
    static constexpr std::string_view name = "an integer";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<BigInt> {
        const auto number = exact_number(v);
        return number && number->is_integer() ? std::optional{number->numerator()} : std::nullopt;
    }
    [[nodiscard]] static auto to(const BigInt& x) -> Value { return to_value(BigRational::from_bigint(x)); }
};

}  // namespace nimblecas
