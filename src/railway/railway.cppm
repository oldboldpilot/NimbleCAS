// Steps that stop at the first error: over ranges, over a state, over several results, and arithmetic on Result<T>.
// @author Olumuyiwa Oluwasanmi
//
// Together with and_then, transform and or_else of std::expected they cover the cases where an error would otherwise
// be forwarded by hand. A module of its own, because nearly every source imports nimblecas.core and would be compiled
// again after each change here.

export module nimblecas.railway;

import std;
import nimblecas.core;

export namespace nimblecas {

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
    // An index sequence and not std::apply, whose exception specification crashes clang on Windows for some f.
    return [f = std::move(f)]<typename Values>(Values&& values) mutable -> decltype(auto) {
        return [&]<std::size_t... Index>(std::index_sequence<Index...>) -> decltype(auto) {
            return std::invoke(f, std::get<Index>(std::forward<Values>(values))...);
        }(std::make_index_sequence<std::tuple_size_v<std::remove_cvref_t<Values>>>{});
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

}  // namespace nimblecas
