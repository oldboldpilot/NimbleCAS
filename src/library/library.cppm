// A library of functions that can be called by name with values known only at run time: what the
// document engine and the Model Context Protocol server call.
// @author Olumuyiwa Oluwasanmi
//
// A Value is a number, text, an expression, a list or a record. Library::add wraps any function
// whose parameter and result types convert to and from Value, and checks each argument.
//
// Exactness: a number written as digits, a decimal or a fraction is an exact rational, and stays
// one when the parameter is exact. A binary floating-point number is never turned into an exact
// argument.
//
// This interface names no type of another module except those of core, so that a change of a matrix does not compile
// everything again that calls functions by name. The types with exact numbers, expressions and graphics come with
// nimblecas.library.bigrational, .symbolic, .ratpoly, .bigratpoly, .matrix, .bigmatrix and .graphics: import the ones
// whose types a function takes or returns.

export module nimblecas.library;

import std;
import nimblecas.core;

export namespace nimblecas {

// --- Values ------------------------------------------------------------------

class Value;
struct Field;
using List = std::vector<Value>;
using Record = std::vector<Field>;

enum class ValueKind : std::uint8_t { nothing, truth, exact, real, complex, text, expression, list, record, graphic };

// The kind of the values that hold a T; `nothing` when none does. BigRational, Expr and Graphic have theirs in the
// modules named above.
template <class T>
inline constexpr ValueKind kKindOf = ValueKind::nothing;
template <>
inline constexpr ValueKind kKindOf<bool> = ValueKind::truth;
template <>
inline constexpr ValueKind kKindOf<double> = ValueKind::real;
template <>
inline constexpr ValueKind kKindOf<std::complex<double>> = ValueKind::complex;
template <>
inline constexpr ValueKind kKindOf<std::string> = ValueKind::text;
template <>
inline constexpr ValueKind kKindOf<List> = ValueKind::list;
template <>
inline constexpr ValueKind kKindOf<Record> = ValueKind::record;

class Value {
public:
    Value() = default;  // nothing: the result of a function without one, or an absent optional
    template <class T>
        requires(kKindOf<T> != ValueKind::nothing)
    explicit Value(T value) : storage_(std::in_place_type<Stored<T>>, stored(std::move(value))) {}

    [[nodiscard]] auto holds() const noexcept -> ValueKind;
    template <class T>
        requires(kKindOf<T> != ValueKind::nothing)
    [[nodiscard]] auto get() const -> std::optional<T> {
        if (holds() != kKindOf<T>) {
            return std::nullopt;
        }
        if constexpr (kIsForeign<T>) {
            return *std::static_pointer_cast<const T>(std::get<Foreign>(storage_).value);
        } else {
            return std::get<T>(storage_);
        }
    }

    // Text that parse_value reads back to the same value, with these exceptions: a binary
    // floating-point number reads back as the exact decimal it is printed as; nothing, a complex
    // number, a record, a graphic and an infinite or undefined number do not read back.
    [[nodiscard]] auto to_string() const -> std::string;
    // "number", "list", ...
    [[nodiscard]] auto kind() const -> std::string_view;
    [[nodiscard]] auto operator==(const Value& other) const -> bool;

private:
    // A value of a type that this interface does not name. Shared, never changed; `kind` tells its type.
    struct Foreign {
        ValueKind kind;
        std::shared_ptr<const void> value;
    };
    template <class T>
    static constexpr bool kIsForeign =
        kKindOf<T> == ValueKind::exact || kKindOf<T> == ValueKind::expression || kKindOf<T> == ValueKind::graphic;

    template <class T>
    using Stored = std::conditional_t<kIsForeign<T>, Foreign, T>;
    template <class T>
    [[nodiscard]] static auto stored(T value) -> Stored<T> {
        if constexpr (kIsForeign<T>) {
            return Foreign{kKindOf<T>, std::make_shared<const T>(std::move(value))};
        } else {
            return value;
        }
    }

    std::variant<std::monostate, bool, double, std::complex<double>, std::string, List, Record, Foreign> storage_;
};

struct Field {
    std::string name;
    Value value;
    [[nodiscard]] auto operator==(const Field&) const -> bool = default;
};

// What went wrong, for a reader: the message names the function and the argument.
struct CallError {
    MathError code;
    std::string message;
    bool unfit{false};  // no function ran: there is none by that name, or the arguments do not fit
};
template <class T>
using CallResult = std::expected<T, CallError>;

// Reads a value: a number of any length, true or false, "text", a list [a, b], or an expression.
// syntax_error for anything else, and for lists nested deeper than 64.
[[nodiscard]] auto parse_value(std::string_view text) -> CallResult<Value>;

// --- Conversion --------------------------------------------------------------

// Conversion<T>::from reads an argument of type T, nullopt when the value is not one;
// Conversion<T>::to makes a value of a result; Conversion<T>::name describes T to a reader.
template <class T>
struct Conversion;

// A parameter type, as the type that owns the argument: std::span<const T> as std::vector<T>, and
// std::string_view as std::string.
template <class T>
struct Owner {
    using type = T;
};
template <class T>
struct Owner<std::span<const T>> {
    using type = std::vector<typename Owner<T>::type>;
};
template <>
struct Owner<std::string_view> {
    using type = std::string;
};
template <class T>
using OwnerOf = typename Owner<std::remove_cvref_t<T>>::type;

template <class T>
concept Argument = requires(const Value& v) {
    { Conversion<OwnerOf<T>>::from(v) } -> std::same_as<std::optional<OwnerOf<T>>>;
};

[[nodiscard]] auto as_double(const Value& value) -> std::optional<double>;
// The digits of a value that is an exact integer, and the value of an integer.
[[nodiscard]] auto integer_digits(const Value& value) -> std::optional<std::string>;
[[nodiscard]] auto integer_value(std::int64_t x) -> Value;
[[nodiscard]] auto natural_value(std::uint64_t x) -> Value;

template <>
struct Conversion<bool> {
    static constexpr std::string_view name = "true or false";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<bool> { return v.get<bool>(); }
    [[nodiscard]] static auto to(bool x) -> Value { return Value{x}; }
};
template <>
struct Conversion<double> {
    static constexpr std::string_view name = "a real number";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<double> { return as_double(v); }
    [[nodiscard]] static auto to(double x) -> Value { return Value{x}; }
};
template <std::integral T>
    requires(!std::same_as<T, bool>)
struct Conversion<T> {
    static constexpr std::string_view name = std::unsigned_integral<T> ? "an integer that is not negative" : "an integer";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<T> {
        const auto digits = integer_digits(v);
        if (!digits) {
            return std::nullopt;
        }
        T out{};
        const auto read = parse_number(*digits, out);
        return read.ec == std::errc{} && read.length == digits->size() ? std::optional{out} : std::nullopt;
    }
    [[nodiscard]] static auto to(T x) -> Value {
        return std::unsigned_integral<T> ? natural_value(static_cast<std::uint64_t>(x)) : integer_value(static_cast<std::int64_t>(x));
    }
};
template <>
struct Conversion<std::complex<double>> {
    static constexpr std::string_view name = "a complex number: a number, or [re, im]";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::complex<double>>;
    [[nodiscard]] static auto to(std::complex<double> x) -> Value { return Value{x}; }
};
template <>
struct Conversion<std::string> {
    static constexpr std::string_view name = "text, or a symbol";
    // A bare symbol gives its name, so that differentiate(x^3, x) needs no quotes.
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::string>;
    [[nodiscard]] static auto to(std::string x) -> Value { return Value{std::move(x)}; }
};
template <>
struct Conversion<std::string_view> {
    [[nodiscard]] static auto to(std::string_view x) -> Value { return Value{std::string{x}}; }
};
template <>
struct Conversion<Value> {
    static constexpr std::string_view name = "any value";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Value> { return v; }
    [[nodiscard]] static auto to(Value x) -> Value { return x; }
};

template <class T>
struct Conversion<std::vector<T>> {
    static constexpr std::string_view name = "a list";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::vector<T>> {
        const auto items = v.get<List>();
        if (!items) {
            return std::nullopt;
        }
        std::vector<T> out;
        for (const Value& item : *items) {
            auto one = Conversion<T>::from(item);
            if (!one) {
                return std::nullopt;
            }
            out.push_back(std::move(*one));
        }
        return out;
    }
    [[nodiscard]] static auto to(const std::vector<T>& x) -> Value {
        List out;
        for (const auto& item : x) {
            out.push_back(Conversion<T>::to(item));
        }
        return Value{std::move(out)};
    }
};
template <class T, std::size_t N>
struct Conversion<std::array<T, N>> {
    [[nodiscard]] static auto to(const std::array<T, N>& x) -> Value {
        return Conversion<std::vector<T>>::to({x.begin(), x.end()});
    }
};
template <class T>
struct Conversion<std::optional<T>> {
    [[nodiscard]] static auto to(const std::optional<T>& x) -> Value {
        return x ? Conversion<T>::to(*x) : Value{};
    }
};
template <class... T>
struct Conversion<std::tuple<T...>> {
    [[nodiscard]] static auto to(const std::tuple<T...>& x) -> Value {
        return std::apply([](const auto&... item) { return Value{List{Conversion<T>::to(item)...}}; }, x);
    }
};
template <class A, class B>
struct Conversion<std::pair<A, B>> {
    [[nodiscard]] static auto to(const std::pair<A, B>& x) -> Value {
        return Value{List{Conversion<A>::to(x.first), Conversion<B>::to(x.second)}};
    }
};

// --- The library -------------------------------------------------------------

struct LibraryFunction {
    std::string module_name;
    std::string name;
    std::vector<std::string_view> parameters;  // what each argument must be
    std::function<CallResult<Value>(std::span<const Value>)> invoke;
};

class Library {
public:
    // Registers a callable, whose parameters and result must have a Conversion. A name may be
    // registered more than once: a call takes the first whose arguments all convert.
    template <class F>
    auto add(std::string module_name, std::string name, F function) -> Library& {
        return add_function(std::move(module_name), std::move(name), std::function{std::move(function)});
    }

    [[nodiscard]] auto functions() const noexcept -> std::span<const LibraryFunction> { return functions_; }
    // Whether call finds this name.
    [[nodiscard]] auto contains(std::string_view name) const -> bool;

    // Calls "name" or "module.name". domain_error with a message when there is no such function,
    // when several modules have it, or when the arguments fit none of its forms; otherwise what
    // the function returns.
    [[nodiscard]] auto call(std::string_view name, std::span<const Value> arguments) const -> CallResult<Value>;

    // Evaluates text such as "gamma(5) / 2" or "[det([[1, 2], [3, 4]]), 7]": a value, in which
    // each call of a function of this library is replaced by its result. A call whose arguments do
    // not fit, such as gamma(x), stays as it is when it is part of an expression.
    [[nodiscard]] auto evaluate(std::string_view text) const -> CallResult<Value>;
    // The same with names bound to values: a name standing alone, as an argument or in an
    // expression is replaced by its value. domain_error when a value that is no expression, such
    // as a list or a graphic, is used inside one.
    using Names = std::map<std::string, Value, std::less<>>;
    [[nodiscard]] auto evaluate(std::string_view text, const Names& names) const -> CallResult<Value>;

    // Changes whenever a function is added; two libraries never share a value, except copies.
    // Zero for a library with no functions.
    [[nodiscard]] auto revision() const noexcept -> std::uint64_t { return revision_; }

private:
    template <class R, class... A>
    auto add_function(std::string module_name, std::string name, std::function<R(A...)> function) -> Library&;
    [[nodiscard]] auto candidates(std::string_view name) const -> std::span<const std::size_t>;
    auto insert(LibraryFunction function) -> void;

    std::vector<LibraryFunction> functions_;
    std::map<std::string, std::vector<std::size_t>, std::less<>> index_;  // by both forms of the name
    std::uint64_t revision_{0};
};

template <class R>
struct ResultConversion {
    [[nodiscard]] static auto to(const R& x) -> CallResult<Value> { return Conversion<R>::to(x); }
};
template <class T>
struct ResultConversion<Result<T>> {
    [[nodiscard]] static auto to(const Result<T>& x) -> CallResult<Value> {
        if (!x) {
            return std::unexpected(CallError{x.error(), std::string{to_string_view(x.error())}});
        }
        if constexpr (std::is_void_v<T>) {
            return Value{};
        } else {
            return Conversion<T>::to(*x);
        }
    }
};

template <class R, class... A>
auto Library::add_function(std::string module_name, std::string name, std::function<R(A...)> function) -> Library& {
    static_assert((Argument<A> && ...), "a parameter type has no Conversion");
    auto invoke = [function = std::move(function)](std::span<const Value> arguments) -> CallResult<Value> {
        const auto unfit = [](std::string message) {
            return std::unexpected(CallError{MathError::domain_error, std::move(message), true});
        };
        if (arguments.size() != sizeof...(A)) {
            return unfit(std::format("takes {} arguments, not {}", sizeof...(A), arguments.size()));
        }
        return [&]<std::size_t... I>(std::index_sequence<I...>) -> CallResult<Value> {
            const auto items = [&]<std::size_t... J>(std::index_sequence<J...>) {
                return std::tuple<std::optional<OwnerOf<A>>...>{Conversion<OwnerOf<A>>::from(arguments[J])...};
            }(std::index_sequence_for<A...>{});
            std::string problem;
            ((std::get<I>(items) || !problem.empty()
                  ? void()
                  : void(problem = std::format("argument {} must be {}, not {}", I + 1, Conversion<OwnerOf<A>>::name,
                                               arguments[I].kind()))),
             ...);
            if (!problem.empty()) {
                return unfit(std::move(problem));
            }
            if constexpr (std::is_void_v<R>) {
                function(*std::get<I>(items)...);
                return Value{};
            } else {
                return ResultConversion<std::remove_cvref_t<R>>::to(function(*std::get<I>(items)...));
            }
        }(std::index_sequence_for<A...>{});
    };
    insert({.module_name = std::move(module_name),
            .name = std::move(name),
            .parameters = {Conversion<OwnerOf<A>>::name...},
            .invoke = std::move(invoke)});
    return *this;
}

}  // namespace nimblecas
