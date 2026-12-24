// NimbleCAS core module: fundamental types, alignment constants, copy-on-write
// pointer, and railway-oriented error handling.
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions).

module;
#include <cassert>  // assert macro (unavailable via `import std`); active when !NDEBUG

export module nimblecas.core;

import std;

export namespace nimblecas {

// Cache line size used for alignment of hot data structures (Code Policy Rules 5/42).
inline constexpr std::size_t cache_line_size = 64;

// ---------------------------------------------------------------------------
// Error model — railway-oriented programming via std::expected (Rule 32).
// ---------------------------------------------------------------------------

enum class MathError : std::uint8_t {
    division_by_zero,
    undefined_value,
    overflow,
    domain_error,
    syntax_error,
    not_implemented,
    gpu_error,
    // A base-10 result cannot be represented at any finite scale without a rounding
    // mode (e.g. divide_exact of a non-terminating quotient), or an exact->decimal
    // conversion whose denominator is not of the form 2^a*5^b. Distinct from
    // domain_error so the honesty signal — "an exact answer exists but you must ask
    // for a rounding policy to see it" — is not blurred with "no answer exists".
    inexact,
    // An iterative/numerical procedure (root-finding for IRR/XIRR/RATE/YIELD, a
    // fixed-point or Newton loop) exhausted its iteration budget without meeting its
    // tolerance. Never returned in place of a silently-arbitrary root (Rule 32).
    not_converged,
    // A distributed/remote execution backend failed for a TRANSPORT-class reason
    // (queue/WAL error, lost result, exhausted attempts, payload over the wire cap,
    // liveness deadline). Distinct from every math error so the honesty signal —
    // "the mathematics was never in question; the transport was" — is not blurred
    // (Rule 32). Never returned in place of a task's own TaskFn error.
    distributed_error,
};

[[nodiscard]] constexpr auto to_string_view(MathError err) noexcept -> std::string_view {
    switch (err) {
        case MathError::division_by_zero:  return "division by zero";
        case MathError::undefined_value:   return "undefined value";
        case MathError::overflow:          return "overflow";
        case MathError::domain_error:      return "domain error";
        case MathError::syntax_error:      return "syntax error";
        case MathError::not_implemented:   return "not implemented";
        case MathError::gpu_error:         return "gpu error";
        case MathError::inexact:           return "inexact (rounding mode required)";
        case MathError::not_converged:     return "iteration did not converge";
        case MathError::distributed_error: return "distributed backend/transport error";
    }
    return "unknown error";
}

// Canonical result type: either a value of type T or a MathError.
template <typename T>
using Result = std::expected<T, MathError>;

// Convenience factory for the error branch, keeping call sites terse and fluent.
template <typename T>
[[nodiscard]] constexpr auto make_error(MathError err) -> Result<T> {
    return std::unexpected(err);
}

// A step over the elements of a range that stops at the first error. With and_then, transform and
// or_else they cover the cases where an error would otherwise be forwarded by hand.

// What f returns for an element of R, after the arguments A: a Result.
template <typename F, typename R, typename... A>
using StepResult = std::remove_cvref_t<std::invoke_result_t<F&, A..., std::ranges::range_reference_t<R>>>;

// { f(x) for each x }, or the first error. f returns a Result.
template <std::ranges::input_range R, typename F>
[[nodiscard]] constexpr auto try_transform(R&& range, F f)
    -> std::expected<std::vector<typename StepResult<F, R>::value_type>, typename StepResult<F, R>::error_type> {
    std::vector<typename StepResult<F, R>::value_type> values;
    if constexpr (std::ranges::sized_range<R>) {
        values.reserve(static_cast<std::size_t>(std::ranges::size(range)));
    }
    for (auto&& x : range) {
        auto step = std::invoke(f, std::forward<decltype(x)>(x));
        if (!step) {
            return std::unexpected(std::move(step).error());
        }
        values.push_back(*std::move(step));
    }
    return values;
}

// Runs f(x) for each x, for its effect. f returns a Result<void>; the first error ends the run.
template <std::ranges::input_range R, typename F>
constexpr auto try_for_each(R&& range, F f) -> StepResult<F, R> {
    static_assert(std::is_void_v<typename StepResult<F, R>::value_type>, "f returns a Result<void>");
    for (auto&& x : range) {
        auto step = std::invoke(f, std::forward<decltype(x)>(x));
        if (!step) {
            return step;
        }
    }
    return {};
}

// The first value that f finds, or the first error. f returns a Result<std::optional<U>>; nothing
// after the element that decides is visited. The result is empty when f finds nothing.
template <std::ranges::input_range R, typename F>
[[nodiscard]] constexpr auto try_find_first(R&& range, F f) -> StepResult<F, R> {
    for (auto&& x : range) {
        auto step = std::invoke(f, std::forward<decltype(x)>(x));
        if (!step || *step) {
            return step;
        }
    }
    return typename StepResult<F, R>::value_type{std::nullopt};
}

// f(...f(f(start, x0), x1)..., xn), or the first error. f takes the accumulator by value and
// returns a Result of its type; for an empty range the result is start.
template <std::ranges::input_range R, typename T, typename F>
[[nodiscard]] constexpr auto try_fold(R&& range, T start, F f) -> StepResult<F, R, T> {
    static_assert(std::same_as<typename StepResult<F, R, T>::value_type, T>, "f returns a Result of the accumulator");
    for (auto&& x : range) {
        auto sum = std::invoke(f, std::move(start), std::forward<decltype(x)>(x));
        if (!sum) {
            return sum;
        }
        start = *std::move(sum);
    }
    return start;
}

// The iteration state = step(state) while again(state) holds, or the first error of step. step
// takes the state by value and returns a Result of its type. A limit on the number of steps
// belongs into the state and into `again`; whether the end was reached is then read from the state.
template <typename T, std::predicate<const T&> P, typename F>
[[nodiscard]] constexpr auto try_while(T state, P again, F step) -> std::remove_cvref_t<std::invoke_result_t<F&, T>> {
    static_assert(std::same_as<typename std::remove_cvref_t<std::invoke_result_t<F&, T>>::value_type, T>,
                  "step returns a Result of the state");
    while (std::invoke(again, std::as_const(state))) {
        auto next = std::invoke(step, std::move(state));
        if (!next) {
            return next;
        }
        state = *std::move(next);
    }
    return state;
}

// Calls step() while again() holds, for its effect on what both refer to; the first error ends the run. step returns
// a Result<void>. For a loop whose end does not follow from a range: a work list, or a search until something is found.
template <std::predicate P, typename F>
constexpr auto try_repeat(P again, F step) -> std::remove_cvref_t<std::invoke_result_t<F&>> {
    static_assert(std::is_void_v<typename std::remove_cvref_t<std::invoke_result_t<F&>>::value_type>, "step returns a Result<void>");
    while (std::invoke(again)) {
        auto done = std::invoke(step);
        if (!done) {
            return done;
        }
    }
    return {};
}

// The values of several results as a tuple, or the error of the first that failed. The arguments
// have all been computed: where a later one must not run after an error, use and_then.
template <typename E, typename... Ts>
[[nodiscard]] constexpr auto zip_results(std::expected<Ts, E>... results)
    -> std::expected<std::tuple<Ts...>, E> {
    std::optional<E> error;
    static_cast<void>(((results.has_value() || (error.emplace(results.error()), false)) && ...));
    if (error) {
        return std::unexpected(*std::move(error));
    }
    return std::tuple<Ts...>{*std::move(results)...};
}

// f of several arguments as a function of one tuple, for the step after zip_results:
// zip_results(a, b).and_then(unpacked([](const A& x, const B& y) { ... })).
template <typename F>
[[nodiscard]] constexpr auto unpacked(F f) {
    return [f = std::move(f)](auto&& values) mutable -> decltype(auto) {
        return std::apply(f, std::forward<decltype(values)>(values));
    };
}

// Stores a value in target, for the end of a chain: r.transform(assign_to(x)) is a Result<void>, and
// x keeps its value when r holds an error. target has to outlive the chain.
template <typename T>
[[nodiscard]] constexpr auto assign_to(T& target) {
    return [&target](auto&& value) -> void { target = std::forward<decltype(value)>(value); };
}

// Arithmetic on the railway: + - * / and the sign for a T with the members add, subtract,
// multiply, divide and negate, which return a T or a Result<T>. At least one operand is a Result,
// so a formula starts with a member function: x.multiply(y) + z. The first error, read from the
// left, is the result. Both operands have been computed: where the right one must not run after an
// error, use and_then.
template <typename T>
    requires requires(const T& x) { { x.add(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator+(const Result<T>& a, const Result<T>& b) -> Result<T> {
    return a.and_then([&](const T& x) { return b.and_then([&](const T& y) -> Result<T> { return x.add(y); }); });
}
template <typename T>
    requires requires(const T& x) { { x.add(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator+(const Result<T>& a, const T& b) -> Result<T> {
    return a.and_then([&](const T& x) -> Result<T> { return x.add(b); });
}
template <typename T>
    requires requires(const T& x) { { x.add(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator+(const T& a, const Result<T>& b) -> Result<T> {
    return b.and_then([&](const T& y) -> Result<T> { return a.add(y); });
}
template <typename T>
    requires requires(const T& x) { { x.subtract(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator-(const Result<T>& a, const Result<T>& b) -> Result<T> {
    return a.and_then([&](const T& x) { return b.and_then([&](const T& y) -> Result<T> { return x.subtract(y); }); });
}
template <typename T>
    requires requires(const T& x) { { x.subtract(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator-(const Result<T>& a, const T& b) -> Result<T> {
    return a.and_then([&](const T& x) -> Result<T> { return x.subtract(b); });
}
template <typename T>
    requires requires(const T& x) { { x.subtract(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator-(const T& a, const Result<T>& b) -> Result<T> {
    return b.and_then([&](const T& y) -> Result<T> { return a.subtract(y); });
}
template <typename T>
    requires requires(const T& x) { { x.multiply(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator*(const Result<T>& a, const Result<T>& b) -> Result<T> {
    return a.and_then([&](const T& x) { return b.and_then([&](const T& y) -> Result<T> { return x.multiply(y); }); });
}
template <typename T>
    requires requires(const T& x) { { x.multiply(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator*(const Result<T>& a, const T& b) -> Result<T> {
    return a.and_then([&](const T& x) -> Result<T> { return x.multiply(b); });
}
template <typename T>
    requires requires(const T& x) { { x.multiply(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator*(const T& a, const Result<T>& b) -> Result<T> {
    return b.and_then([&](const T& y) -> Result<T> { return a.multiply(y); });
}
template <typename T>
    requires requires(const T& x) { { x.divide(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator/(const Result<T>& a, const Result<T>& b) -> Result<T> {
    return a.and_then([&](const T& x) { return b.and_then([&](const T& y) -> Result<T> { return x.divide(y); }); });
}
template <typename T>
    requires requires(const T& x) { { x.divide(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator/(const Result<T>& a, const T& b) -> Result<T> {
    return a.and_then([&](const T& x) -> Result<T> { return x.divide(b); });
}
template <typename T>
    requires requires(const T& x) { { x.divide(x) } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator/(const T& a, const Result<T>& b) -> Result<T> {
    return b.and_then([&](const T& y) -> Result<T> { return a.divide(y); });
}
template <typename T>
    requires requires(const T& x) { { x.negate() } -> std::convertible_to<Result<T>>; }
[[nodiscard]] constexpr auto operator-(const Result<T>& a) -> Result<T> {
    return a.and_then([](const T& x) -> Result<T> { return x.negate(); });
}

// ---------------------------------------------------------------------------
// Copy-on-write pointer (Rule 22).
//
// Wraps a payload in std::shared_ptr<T>. The payload is treated as logically
// immutable: only read()/operator* expose it, and they hand back a const view, so
// shared instances are never mutated in place. Copies are O(1) atomic refcount
// bumps. write() detaches a private copy first whenever the payload is shared
// (use_count > 1), then returns a mutable reference to that now-unique copy.
//
// The shared_ptr owns a NON-const T deliberately: creating the object as
// `const T` and later const_cast-ing it to mutate would be undefined behaviour
// ([dcl.type.cv]), so immutability is enforced by the API surface, not by a const
// dynamic type.
//
// Thread-safety: distinct CowPtr handles (e.g. one per thread, obtained by copy)
// may be read concurrently, and any one of them may call write() concurrently with
// reads of the OTHER handles — the COW detach guarantees writers never touch a
// payload another handle observes. A SINGLE shared CowPtr instance is NOT safe for
// concurrent read()+write(): write() reassigns the ptr_ member, which races a
// concurrent reader of the same handle. Give each thread its own copy.
// ---------------------------------------------------------------------------

template <typename T>
class CowPtr {
public:
    using element_type = T;

    CowPtr() = default;

    template <typename... Args>
    [[nodiscard]] static auto make(Args&&... args) -> CowPtr {
        CowPtr p;
        p.ptr_ = std::make_shared<T>(std::forward<Args>(args)...);
        return p;
    }

    [[nodiscard]] auto read() const noexcept -> const T& {
        assert(ptr_ && "CowPtr::read() on an empty handle");
        return *ptr_;
    }

    // Returns a mutable reference to a payload owned solely by this handle,
    // performing a copy-on-write detach first if the payload is currently shared.
    [[nodiscard]] auto write() -> T& {
        assert(ptr_ && "CowPtr::write() on an empty handle");
        if (ptr_.use_count() > 1) {
            ptr_ = std::make_shared<T>(*ptr_);  // detach a private copy before mutating
        }
        return *ptr_;
    }

    [[nodiscard]] auto operator*() const noexcept -> const T& { return read(); }
    // A shared_ptr rather than an address: the language repeats -> on it.
    [[nodiscard]] auto operator->() const noexcept -> std::shared_ptr<const T> { return ptr_; }
    [[nodiscard]] explicit operator bool() const noexcept { return static_cast<bool>(ptr_); }
    [[nodiscard]] auto use_count() const noexcept -> long { return ptr_.use_count(); }

private:
    std::shared_ptr<T> ptr_{};
};

// ---------------------------------------------------------------------------
// Variant alternative access (Rules 3/4/32).
// ---------------------------------------------------------------------------
// Pointer-free, exception-free counterpart to std::get_if. When the variant currently
// holds a T, returns the alternative wrapped in a std::unique_ptr<const T>; otherwise
// returns std::nullopt. The presence guard is std::optional — "maybe absent" is the
// honest meaning of a variant peek, so MathError stays reserved for real failures (a
// wrong alternative is not an error). Memory is RAII (Rule 4): unique_ptr is the
// default smart pointer — exclusive, caller-local ownership, no atomic refcount, no
// sharing. No raw pointer is ever formed: an aliasing pointer would require the
// address-of the alternative (a raw-pointer expression), so the alternative is copied
// into the unique_ptr instead. The engaged optional always holds a non-null pointer
// (make_unique never returns null), so a caller that took the `has_value()` branch may
// dereference **result without a null check. std::get cannot throw here — it is
// guarded by holds_alternative and thus unreachable on the wrong alternative (Rule 32).
template <typename T, typename... Ts>
[[nodiscard]] auto as(const std::variant<Ts...>& v)
    -> std::optional<std::unique_ptr<const T>> {
    if (std::holds_alternative<T>(v)) {
        return std::make_unique<const T>(std::get<T>(v));
    }
    return std::nullopt;
}

// The same peek without a copy, for reading in place: the alternative when the variant holds
// a T, otherwise std::nullopt. The reference is valid while v is alive and unchanged, so a
// temporary is rejected.
template <typename T, typename... Ts>
[[nodiscard]] constexpr auto get_ref(const std::variant<Ts...>& v) noexcept
    -> std::optional<std::reference_wrapper<const T>> {
    if (std::holds_alternative<T>(v)) {
        return std::cref(std::get<T>(v));  // cannot throw: the alternative was just checked
    }
    return std::nullopt;
}

template <typename T, typename... Ts>
auto get_ref(const std::variant<Ts...>&&) = delete;

// The value of an environment variable, nullopt when it is not set. std::getenv answers with an
// address, which is tested and copied here and nowhere else. Not safe against a concurrent
// setenv.
[[nodiscard]] auto environment_variable(const std::string& name) -> std::optional<std::string>;

// The result of parse_number: from_chars' error code and the number of characters it read.
struct ParsedNumber {
    std::errc ec{};
    std::size_t length{0};
};

// std::from_chars over a string_view. It reports how far it read as a count, so callers hold
// no address into the text. `format` is an integer base or a std::chars_format.
template <typename T, typename... Format>
[[nodiscard]] auto parse_number(std::string_view text, T& out, Format... format) noexcept
    -> ParsedNumber {
    const auto read = std::from_chars(text.data(), text.data() + text.size(), out, format...);
    return {read.ec, static_cast<std::size_t>(std::distance(text.data(), read.ptr))};
}

}  // namespace nimblecas
