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

export module nimblecas.library;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;
import nimblecas.matrix;
import nimblecas.bigmatrix;
import nimblecas.dense_matrix;
import nimblecas.graphics;

export namespace nimblecas {

// --- Values ------------------------------------------------------------------

class Value;
struct Field;
using List = std::vector<Value>;
using Record = std::vector<Field>;

// A plot or a diagram. The scene is shared, never changed.
struct Graphic {
    std::shared_ptr<const graphics::Scene> scene;
    [[nodiscard]] auto operator==(const Graphic& other) const -> bool {
        return scene == other.scene || (scene && other.scene && *scene == *other.scene);
    }
};

class Value {
public:
    using Storage = std::variant<std::monostate, bool, BigRational, double, std::complex<double>, std::string, Expr,
                                 List, Record, Graphic>;

    Value() = default;  // nothing: the result of a function without one, or an absent optional
    template <class T>
        requires std::constructible_from<Storage, std::in_place_type_t<T>, T>
    explicit Value(T value) : storage_(std::in_place_type<T>, std::move(value)) {}

    [[nodiscard]] auto storage() const noexcept -> const Storage& { return storage_; }
    template <class T>
    [[nodiscard]] auto get() const -> std::optional<T> {
        return std::holds_alternative<T>(storage_) ? std::optional<T>{std::get<T>(storage_)} : std::nullopt;
    }

    // Text that parse_value reads back to the same value, with these exceptions: a binary
    // floating-point number reads back as the exact decimal it is printed as; nothing, a complex
    // number, a record, a graphic and an infinite or undefined number do not read back.
    [[nodiscard]] auto to_string() const -> std::string;
    // "number", "list", ...
    [[nodiscard]] auto kind() const -> std::string_view;
    [[nodiscard]] auto operator==(const Value& other) const -> bool;

private:
    Storage storage_;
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

[[nodiscard]] auto to_value(BigRational value) -> Value;
[[nodiscard]] auto exact_number(const Value& value) -> std::optional<BigRational>;
[[nodiscard]] auto as_double(const Value& value) -> std::optional<double>;
[[nodiscard]] auto as_expression(const Value& value) -> std::optional<Expr>;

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
        const auto number = exact_number(v);
        if (!number || !number->is_integer()) {
            return std::nullopt;
        }
        T out{};
        const std::string digits = number->numerator().to_string();
        const auto read = parse_number(digits, out);
        return read.ec == std::errc{} && read.length == digits.size() ? std::optional{out} : std::nullopt;
    }
    [[nodiscard]] static auto to(T x) -> Value {
        return to_value(BigRational::from_bigint(std::unsigned_integral<T>
                                                     ? BigInt::from_u64(static_cast<std::uint64_t>(x))
                                                     : BigInt::from_i64(static_cast<std::int64_t>(x))));
    }
};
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
template <>
struct Conversion<Rational> {
    static constexpr std::string_view name = "an exact number within 64 bits";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Rational>;
    [[nodiscard]] static auto to(const Rational& x) -> Value;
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
struct Conversion<Expr> {
    static constexpr std::string_view name = "an expression";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Expr> { return as_expression(v); }
    [[nodiscard]] static auto to(const Expr& x) -> Value;  // a number when it is one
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

template <>
struct Conversion<graphics::Scene> {
    static constexpr std::string_view name = "a graphic";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<graphics::Scene> {
        const auto g = v.get<Graphic>();
        return g && g->scene ? std::optional{*g->scene} : std::nullopt;
    }
    [[nodiscard]] static auto to(graphics::Scene x) -> Value {
        return Value{Graphic{std::make_shared<const graphics::Scene>(std::move(x))}};
    }
};

// A polynomial is the list of its coefficients, constant term first; a matrix is the list of its rows.
template <>
struct Conversion<RationalPoly> {
    static constexpr std::string_view name = "a list of coefficients, constant term first, within 64 bits";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<RationalPoly>;
    [[nodiscard]] static auto to(const RationalPoly& x) -> Value;
};
template <>
struct Conversion<BigRationalPoly> {
    static constexpr std::string_view name = "a list of coefficients, constant term first";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<BigRationalPoly>;
    [[nodiscard]] static auto to(const BigRationalPoly& x) -> Value;
};
template <>
struct Conversion<Matrix> {
    static constexpr std::string_view name = "a list of rows of exact numbers within 64 bits";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<Matrix>;
    [[nodiscard]] static auto to(const Matrix& x) -> Value;
};
template <>
struct Conversion<BigMatrix> {
    static constexpr std::string_view name = "a list of rows of exact numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<BigMatrix>;
    [[nodiscard]] static auto to(const BigMatrix& x) -> Value;
};
template <>
struct Conversion<RealMatrix> {
    static constexpr std::string_view name = "a list of rows of real numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<RealMatrix>;
    [[nodiscard]] static auto to(const RealMatrix& x) -> Value;
};
template <>
struct Conversion<DenseMatrix> {
    static constexpr std::string_view name = "a list of rows of complex numbers";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<DenseMatrix>;
    [[nodiscard]] static auto to(const DenseMatrix& x) -> Value;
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
    [[nodiscard]] auto evaluate_text(std::string_view text, int depth, const Names& names) const -> CallResult<Value>;
    [[nodiscard]] auto evaluate_expression(const Expr& e, const Names& names) const -> CallResult<Value>;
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
