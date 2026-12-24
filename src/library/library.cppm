// A library of functions that can be called by name with values known only at run time: what the
// document engine and the Model Context Protocol server call.
// @author Olumuyiwa Oluwasanmi
//
// A Value is a number, text, an expression, a list or a record. Library::add wraps any function
// whose parameter and result types convert to and from Value, and checks each argument.
//
// A call may end with arguments by name: f(1, [2, 3], title = "a", camera = {azimuth: 30}). They reach a
// function as one last value of the kind NamedArguments. A parameter that is a struct of public data takes
// them, or a record, for its members; CallReader hands them out to several parameters.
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
import nimblecas.ratpoly;
import nimblecas.bigratpoly;
import nimblecas.matrix;
import nimblecas.bigmatrix;
import nimblecas.graphics;

export namespace nimblecas {

// --- Values ------------------------------------------------------------------

class Value;
struct Field;
using List = std::vector<Value>;
using Record = std::vector<Field>;

// A plot or a diagram. The scene is shared, never changed. The recipe says how a figure of layers was made, so
// that several can be laid over each other; it does not count for equality.
struct Graphic {
    std::shared_ptr<const graphics::Scene> scene;
    std::shared_ptr<const Value> recipe{};
    [[nodiscard]] auto operator==(const Graphic& other) const -> bool {
        return scene == other.scene || (scene && other.scene && *scene == *other.scene);
    }
};

// The arguments of a call that are given by name, each name once.
struct NamedArguments {
    Record fields;
    [[nodiscard]] auto operator==(const NamedArguments& other) const -> bool;
};

class Value {
public:
    using Storage = std::variant<std::monostate, bool, BigRational, double, std::complex<double>, std::string, Expr,
                                 List, Record, Graphic, NamedArguments>;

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
    // number, a graphic, named arguments and an infinite or undefined number do not read back.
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

// Reads a value: a number of any length, true or false, "text", a list [a, b], a record {name: a, other: b},
// or an expression. syntax_error for anything else, for a name twice in a record, and for lists and records nested
// deeper than 64.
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
    static constexpr std::string_view name = "a list of a fixed length";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::array<T, N>>
        requires Argument<T>
    {
        auto items = Conversion<std::vector<T>>::from(v);
        if (!items || items->size() != N) {
            return std::nullopt;
        }
        std::array<T, N> out{};
        std::ranges::move(*items, out.begin());
        return out;
    }
    [[nodiscard]] static auto to(const std::array<T, N>& x) -> Value {
        return Conversion<std::vector<T>>::to({x.begin(), x.end()});
    }
};
template <class T>
struct Conversion<std::map<std::string, T>> {
    static constexpr std::string_view name = "a record";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::map<std::string, T>> {
        const auto named = v.get<NamedArguments>();
        const auto fields = named ? std::optional{named->fields} : v.get<Record>();
        if (!fields) {
            return std::nullopt;
        }
        std::map<std::string, T> out;
        for (const Field& f : *fields) {
            auto one = Conversion<T>::from(f.value);
            if (!one) {
                return std::nullopt;
            }
            out.insert_or_assign(f.name, std::move(*one));
        }
        return out;
    }
};
// The first alternative that the value converts to.
template <class... T>
struct Conversion<std::variant<T...>> {
    static constexpr std::string_view name = "a record of one of several kinds";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::variant<T...>> {
        std::optional<std::variant<T...>> out;
        const auto attempt = [&]<class One>(std::type_identity<One>) {
            if (auto one = out ? std::nullopt : Conversion<One>::from(v)) {
                out.emplace(std::move(*one));
            }
        };
        (attempt(std::type_identity<T>{}), ...);
        return out;
    }
    [[nodiscard]] static auto to(const std::variant<T...>& x) -> Value
        requires requires(const T&... one) { (Conversion<T>::to(one), ...); }
    {
        return std::visit([]<class One>(const One& one) { return Conversion<One>::to(one); }, x);
    }
};
template <class T>
struct Conversion<std::optional<T>> {
    static constexpr std::string_view name = Conversion<T>::name;
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::optional<T>>
        requires Argument<T>
    {
        auto one = Conversion<T>::from(v);
        return one ? std::optional{std::optional<T>{std::move(*one)}} : std::nullopt;
    }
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
    static constexpr std::string_view name = "a list of two";
    [[nodiscard]] static auto from(const Value& v) -> std::optional<std::pair<A, B>>
        requires(Argument<A> && Argument<B>)
    {
        const auto items = v.get<List>();
        if (!items || items->size() != 2) {
            return std::nullopt;
        }
        auto first = Conversion<A>::from(items->front());
        auto second = Conversion<B>::from(items->back());
        return first && second ? std::optional{std::pair<A, B>{std::move(*first), std::move(*second)}} : std::nullopt;
    }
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

// --- Members of records ------------------------------------------------------

// The member of a record or of named arguments, if there is one.
[[nodiscard]] auto member_value(const Value& v, std::string_view name) -> std::optional<Value>;
// The same as a T; nullopt also when it does not convert.
template <class T>
[[nodiscard]] auto member_as(const Value& v, std::string_view name) -> std::optional<T> {
    return member_value(v, name).and_then([](const Value& found) { return Conversion<T>::from(found); });
}
// Whether v is a record with this member, or a record without members but these.
[[nodiscard]] auto has_member(const Value& v, std::string_view name) -> bool;
[[nodiscard]] auto has_only_members(const Value& v, std::initializer_list<std::string_view> names) -> bool;

// --- Structs of public data --------------------------------------------------

// What scripts/bindings.py writes for a struct that text can give: the names of its members in their order, whether all
// of them are real numbers, and visit(x, f), which calls f(name, member, needed) for each. A member is needed when it
// is a number or an enumeration without a default.
template <class T>
concept Described = requires(T& x) {
    { std::span<const std::string_view>{Conversion<T>::members} };
    { Conversion<T>::flat } -> std::convertible_to<bool>;
};

// Hands out the parts of a value to the members of a struct. A record and named arguments give them by name: "colour"
// is read as "color", and x_range = [a, b] stands for x_min and x_max where there are such members. A list gives them in their
// order; all of them for a flat struct, else as many as there are. A text or a symbol alone is the first member.
class MemberReader {
public:
    MemberReader(const Value& v, std::span<const std::string_view> members, bool flat);
    template <class T>
    auto operator()(std::string_view name, T& into, bool needed) -> void {
        const auto given = next(name, needed);
        if (!given) {
            return;
        }
        if (auto read = Conversion<T>::from(given->get())) {
            into = std::move(*read);
        } else {
            note(std::format("{} must be {}, not {}", name, Conversion<T>::name, given->get().kind()));
        }
    }
    // The first thing that was wrong; empty when all is well.
    [[nodiscard]] auto problem() const -> const std::string& { return problem_; }

private:
    [[nodiscard]] auto next(std::string_view name, bool needed) -> std::optional<std::reference_wrapper<const Value>>;
    auto note(std::string problem) -> void;

    Record fields_;
    List items_;
    std::size_t used_{0};
    bool by_name_{false};
    std::string problem_;
};
// The struct with the members that v gives; the others stay as in `start`. An error is a text for the reader.
template <Described T>
[[nodiscard]] auto read_members(const Value& v, T start) -> std::expected<T, std::string> {
    MemberReader reader(v, Conversion<T>::members, Conversion<T>::flat);
    Conversion<T>::visit(start, reader);
    if (!reader.problem().empty()) {
        return std::unexpected(reader.problem());
    }
    return start;
}
template <Described T>
[[nodiscard]] auto read_struct(const Value& v) -> std::optional<T> {
    auto out = read_members(v, T{});
    return out ? std::optional<T>{std::move(*out)} : std::nullopt;
}

// Reads the arguments of a function whose later parameters can be given by name. `parameters` has the names of all, the
// first `needed` of them without a default.
class CallReader {
public:
    CallReader(std::span<const Value> given, std::span<const std::string_view> parameters, std::size_t needed);

    // Parameter i, by its place or its name; `otherwise` when it is not given or when it does not convert, which
    // problem() tells.
    template <class T>
    [[nodiscard]] auto take(std::size_t i, T otherwise = T{}) -> T {
        const auto given = argument(i);
        if (!given) {
            return otherwise;
        }
        if (auto read = Conversion<T>::from(given->get())) {
            return std::move(*read);
        }
        unfit(i, Conversion<T>::name, given->get().kind());
        return otherwise;
    }
    // The same for a struct of options. Named arguments that nobody took and that are members of it go to it, whichever way
    // the struct itself is given. So of two structs with a member of one name the one that is read first has it.
    template <Described T>
    [[nodiscard]] auto spread(std::size_t i, T start = T{}) -> T {
        if (const auto given = argument(i)) {
            start = merged(read_members(given->get(), start), start);
        }
        return members_by_name(std::move(start));
    }
    // Only by the names of its members, for a struct that is no parameter.
    template <Described T>
    [[nodiscard]] auto members_by_name(T start = T{}) -> T {
        const Value named = members(Conversion<T>::members);
        return merged(read_members(named, start), start);
    }
    // What was wrong, for the caller of the function; also a name that no parameter took. Call it after all have been read.
    [[nodiscard]] auto problem() const -> std::optional<CallError>;
    // The named arguments that went to structs so far, in their order.
    [[nodiscard]] auto spread_names() const -> const Record& { return spread_; }

private:
    [[nodiscard]] auto argument(std::size_t i) -> std::optional<std::reference_wrapper<const Value>>;
    [[nodiscard]] auto members(std::span<const std::string_view> names) -> Value;
    auto unfit(std::size_t i, std::string_view wanted, std::string_view kind) -> void;
    auto note(std::string problem) -> void;
    template <class T>
    [[nodiscard]] auto merged(std::expected<T, std::string> read, const T& otherwise) -> T {
        return std::move(read)
            .transform_error([this](std::string problem) {
                note(problem);
                return problem;
            })
            .value_or(otherwise);
    }

    std::span<const Value> places_;
    Record named_;
    std::vector<bool> taken_;  // of named_
    Record spread_;
    std::span<const std::string_view> parameters_;
    std::size_t needed_;
    std::vector<std::string_view> known_;
    std::string problem_;
};

// "name: what it must be" for each member of a struct of options.
template <Described T>
auto describe_members(std::vector<std::string>& out) -> void {
    T x{};
    auto one = [&out]<class M>(std::string_view name, const M&, bool) { out.push_back(std::format("{}: {}", name, Conversion<M>::name)); };
    Conversion<T>::visit(x, one);
}

// --- The library -------------------------------------------------------------

struct LibraryFunction {
    std::string module_name;
    std::string name;
    std::vector<std::string_view> parameters;  // what each argument must be; for one with options those that must be given
    std::function<CallResult<Value>(std::span<const Value>)> invoke;
    // "name: what it must be" for what can be given by name. A function with options takes 2*pi and the like as a number.
    std::vector<std::string> options{};
    std::string class_name{};            // of a member function
};

class Library {
public:
    // Registers a callable, whose parameters and result must have a Conversion. A name may be
    // registered more than once: a call takes the first whose arguments all convert.
    template <class F>
    auto add(std::string module_name, std::string name, F function) -> Library& {
        return add_function(std::move(module_name), std::move(name), std::function{std::move(function)});
    }
    // A function that reads its arguments itself, and says in its error whether they fit.
    auto add(LibraryFunction function) -> Library& {
        insert(std::move(function));
        return *this;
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
    // not fit, such as gamma(x), stays as it is when it is part of an expression. A call that stands alone, in a list or
    // as an argument may have arguments by name after the others.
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
