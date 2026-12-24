// NimbleCAS internal fuzz tester.
// @author Olumuyiwa Oluwasanmi
//
// Code Policy Rule 76: every exported function has a fuzz test. Rule 39 forbids external test
// frameworks, so the fuzzer is ours. It has three layers:
//
//   Domain<T>   where arguments come from. The stock domains mix generic values with the ones
//               that break numerical code: integers, half-integers, near-integers, range ends,
//               tiny and huge magnitudes, signed zeros and, on request, NaN and infinities.
//   function()  the contract every function owes (Rule 32), derived from its signature: it does
//               not throw, never returns a non-finite value as a success, and gives the same
//               answer when called again.
//   law()       a property that must hold: an identity, a round trip, or agreement with an
//               independent implementation.
//
// A failing case is shrunk to simpler arguments and reported with its seed and as a call that
// can be pasted into a regression test. Runs are deterministic for a given seed.
//
//   NIMBLECAS_FUZZ_SEED        the seed (default fixed, so CI is reproducible)
//   NIMBLECAS_FUZZ_ITERATIONS  cases per function (default: the suite's)
//   NIMBLECAS_FUZZ_ONLY        run only the tests whose name starts with this
//   NIMBLECAS_FUZZ_TRACE       print each case before running it, to locate a crash
//   NIMBLECAS_FUZZ_COUNTS      print how many cases reached a value, or were not skipped by a law
//
// A case that runs longer than the time limit is reported by a watchdog, which then ends the
// process: a function that does not return cannot be stopped in any other way.

export module nimblecas.fuzz;

import std;
import nimblecas.core;

export namespace nimblecas::fuzz {

// The random source: std::mt19937_64 is specified bit for bit, so a seed means the same cases on
// every platform. The standard distributions are not, hence the draws here.
class Source {
public:
    explicit Source(std::uint64_t seed) : engine_(seed) {}

    [[nodiscard]] auto bits() -> std::uint64_t { return engine_(); }
    [[nodiscard]] auto below(std::uint64_t bound) -> std::uint64_t;  // [0, bound), bound > 0
    [[nodiscard]] auto unit() -> double;                             // [0, 1)
    [[nodiscard]] auto chance(double probability) -> bool;

private:
    std::mt19937_64 engine_;
};

// A set of arguments: how to draw one, and which simpler ones to try when it fails.
template <class T>
struct Domain {
    using Value = T;
    std::function<T(Source&)> draw;
    std::function<std::vector<T>(const T&)> simpler = [](const T&) { return std::vector<T>{}; };
};

// --- Stock domains -----------------------------------------------------------

// [lo, hi], weighted towards its integers, half-integers, their neighbourhoods and its ends.
[[nodiscard]] auto reals(double lo, double hi) -> Domain<double>;
// Magnitudes 10^lo .. 10^hi, uniform in the exponent; with either sign if `signed_values`.
[[nodiscard]] auto magnitudes(double lo, double hi, bool signed_values = false) -> Domain<double>;
// Any double at all: every magnitude, signed zeros, subnormals, NaN and the infinities.
[[nodiscard]] auto any_real() -> Domain<double>;
[[nodiscard]] auto integers(std::int64_t lo, std::int64_t hi) -> Domain<std::int64_t>;
[[nodiscard]] auto any_string(std::size_t max_length) -> Domain<std::string>;

// Draws from `domain`, but from `other` with the given probability.
template <class T>
[[nodiscard]] auto mixed(Domain<T> domain, Domain<T> other, double probability) -> Domain<T> {
    return {.draw = [domain, other, probability](Source& s) {
                return s.chance(probability) ? other.draw(s) : domain.draw(s);
            },
            .simpler = domain.simpler};
}

template <class T>
[[nodiscard]] auto one_of(std::vector<T> values) -> Domain<T> {
    return {.draw = [values](Source& s) { return values.at(s.below(values.size())); }};
}

template <class T, class F>
[[nodiscard]] auto mapped(Domain<T> domain, F f) -> Domain<std::invoke_result_t<F, T>> {
    return {.draw = [domain, f](Source& s) { return f(domain.draw(s)); }};
}

[[nodiscard]] auto complex_of(Domain<double> re, Domain<double> im)
    -> Domain<std::complex<double>>;

template <class T>
[[nodiscard]] auto vectors_of(Domain<T> element, std::size_t min_size, std::size_t max_size)
    -> Domain<std::vector<T>> {
    return {.draw =
                [=](Source& s) {
                    std::vector<T> v(min_size + s.below(max_size - min_size + 1));
                    std::ranges::generate(v, [&] { return element.draw(s); });
                    return v;
                },
            .simpler =
                [=](const std::vector<T>& v) {
                    std::vector<std::vector<T>> out;
                    if (v.size() > min_size) {
                        out.emplace_back(v.begin(), std::prev(v.end()));
                        out.emplace_back(std::next(v.begin()), v.end());
                    }
                    for (std::size_t i = 0; i < v.size(); ++i) {
                        for (const T& e : element.simpler(v[i])) {
                            out.push_back(v);
                            out.back()[i] = e;
                        }
                    }
                    return out;
                }};
}

// The domain a parameter type gets when a test names none. Specialize it for a project type to
// make every function taking that type fuzzable. A specialization supplies `make()`.
template <class T>
struct Arbitrary;

// Every value of the type is allowed, so a function must cope with all of them.
template <class T>
concept HasArbitrary = requires { Arbitrary<std::remove_cvref_t<T>>::make(); };

template <>
struct Arbitrary<double> {
    static auto make() -> Domain<double> { return any_real(); }
};
template <>
struct Arbitrary<std::complex<double>> {
    static auto make() -> Domain<std::complex<double>> {
        return complex_of(any_real(), any_real());
    }
};
template <>
struct Arbitrary<bool> {
    static auto make() -> Domain<bool> { return one_of(std::vector<bool>{false, true}); }
};
template <std::integral T>
    requires(!std::same_as<T, bool>)
struct Arbitrary<T> {
    // Small values, where loops driven by the argument stay short, and the type's extremes.
    static auto make() -> Domain<T> {
        constexpr std::int64_t kLow = std::is_signed_v<T> ? -20 : 0;
        return mixed(mapped(integers(kLow, 40), [](std::int64_t v) { return static_cast<T>(v); }),
                     one_of(std::vector<T>{std::numeric_limits<T>::min(),
                                           std::numeric_limits<T>::max()}),
                     0.05);
    }
};
template <>
struct Arbitrary<std::string> {
    static auto make() -> Domain<std::string> { return any_string(40); }
};
template <>
struct Arbitrary<std::string_view> : Arbitrary<std::string> {};
template <class T>
    requires HasArbitrary<T>
struct Arbitrary<std::vector<T>> {
    static auto make() -> Domain<std::vector<T>> {
        return vectors_of(Arbitrary<T>::make(), 0, 12);
    }
};
// A span parameter is fuzzed through the vector it views.
template <class T>
    requires HasArbitrary<std::remove_const_t<T>>
struct Arbitrary<std::span<T>> : Arbitrary<std::vector<std::remove_const_t<T>>> {};

// --- What a result owes ------------------------------------------------------

[[nodiscard]] auto finite(double v) -> bool;

// Converts to anything: used to count the members of an aggregate.
struct Anything {
    template <class T>
    operator T() const;  // never defined: used only in unevaluated operands
};

// No NaN or infinity anywhere inside a returned value, looking into containers, tuples and
// aggregates of up to four members. Types it cannot look into are accepted.
template <class T>
[[nodiscard]] auto sound(const T& v) -> bool {
    if constexpr (std::floating_point<T>) {
        return finite(static_cast<double>(v));
    } else if constexpr (requires { v.real(); v.imag(); }) {
        return sound(v.real()) && sound(v.imag());
    } else if constexpr (requires { v.has_value(); *v; }) {
        return !v.has_value() || sound(*v);
    } else if constexpr (std::ranges::input_range<const T>) {
        return std::ranges::all_of(v, [](const auto& e) { return sound(e); });
    } else if constexpr (requires { std::tuple_size<T>::value; }) {
        return std::apply([](const auto&... e) { return (sound(e) && ...); }, v);
    } else if constexpr (!std::is_aggregate_v<T> || std::is_empty_v<T>) {
        return true;
    } else if constexpr (requires { T{Anything{}, Anything{}, Anything{}, Anything{}, Anything{}}; }) {
        return true;
    } else if constexpr (requires { T{Anything{}, Anything{}, Anything{}, Anything{}}; }) {
        const auto& [a, b, c, d] = v;
        return sound(a) && sound(b) && sound(c) && sound(d);
    } else if constexpr (requires { T{Anything{}, Anything{}, Anything{}}; }) {
        const auto& [a, b, c] = v;
        return sound(a) && sound(b) && sound(c);
    } else if constexpr (requires { T{Anything{}, Anything{}}; }) {
        const auto& [a, b] = v;
        return sound(a) && sound(b);
    } else {
        const auto& [a] = v;
        return sound(a);
    }
}

// --- Reporting ---------------------------------------------------------------

[[nodiscard]] auto show_real(double v) -> std::string;
[[nodiscard]] auto show_string(std::string_view v) -> std::string;

// An argument as C++ source where possible.
template <class T>
[[nodiscard]] auto show(const T& v) -> std::string {
    if constexpr (std::floating_point<T>) {
        return show_real(static_cast<double>(v));
    } else if constexpr (std::same_as<T, bool>) {
        return v ? "true" : "false";
    } else if constexpr (std::integral<T>) {
        return std::format("{}", v);
    } else if constexpr (std::convertible_to<const T&, std::string_view>) {
        return show_string(v);
    } else if constexpr (requires { v.real(); v.imag(); }) {
        return std::format("{{{}, {}}}", show(v.real()), show(v.imag()));
    } else if constexpr (requires { { v.to_string() } -> std::convertible_to<std::string>; }) {
        return v.to_string();
    } else if constexpr (std::ranges::input_range<const T>) {
        std::string out = "{";
        for (const auto& e : v) {
            out += (out.size() > 1 ? ", " : "") + show(e);
        }
        return out + "}";
    } else if constexpr (std::formattable<T, char>) {
        return std::format("{}", v);
    } else {
        return "<value>";
    }
}

struct Settings {
    std::uint64_t seed;
    std::size_t iterations;
    bool trace;
    bool counts;
    std::string only;
    std::chrono::seconds time_limit;

    // The defaults, overridden by the environment variables described above.
    [[nodiscard]] static auto from_environment(std::size_t default_iterations) -> Settings;
};

// The outcome of one case: nothing, or what went wrong.
using Verdict = std::optional<std::string>;
[[nodiscard]] inline auto pass() -> Verdict { return std::nullopt; }

// Ends the process with a report when one case exceeds the time limit.
class Watchdog {
public:
    explicit Watchdog(std::chrono::seconds limit);
    // The case that starts now; replaces the previous one.
    auto watch(std::string call) -> void;

private:
    std::chrono::seconds limit_;
    std::mutex mutex_;
    std::condition_variable_any wake_;
    std::string call_;
    std::chrono::steady_clock::time_point started_;
    std::jthread thread_;  // last, so that it stops before the state it reads goes away
};

// Counts what the cases exercised, so that a test that never reached a value cannot pass.
struct Tally {
    std::size_t values{};
    std::size_t errors{};
};

// --- The suite ---------------------------------------------------------------

class Suite {
public:
    explicit Suite(std::string name, std::size_t default_iterations = 400);

    // The contract of `f`, with one domain for each parameter.
    template <class F, class... Ds>
        requires(sizeof...(Ds) > 0 && std::is_class_v<F>)
    auto function(std::string name, F f, Ds... domains) -> Suite& {
        // A check of the function against a reference, which already returns the verdict.
        if constexpr (std::same_as<std::invoke_result_t<const F&, const typename Ds::Value&...>,
                                   Verdict>) {
            return law(std::move(name), std::move(f), std::move(domains)...);
        }
        auto property = [f](Tally& tally, const auto&... args) -> Verdict {
            const auto first = f(args...);
            if constexpr (requires { first.has_value(); first.error(); }) {
                if (!first) {
                    ++tally.errors;
                    const auto again = f(args...);
                    return !again && again.error() == first.error()
                               ? pass()
                               : Verdict{"a second call gave a different outcome"};
                }
                ++tally.values;
                if (!sound(*first)) {
                    return "returned a non-finite value as a success: " + show(*first);
                }
                const auto again = f(args...);
                if constexpr (std::equality_comparable<std::remove_cvref_t<decltype(*first)>>) {
                    if (!again || !(*again == *first)) {
                        return "a second call gave a different value";
                    }
                }
            } else {
                ++tally.values;
                if (!sound(first)) {
                    return "returned a non-finite value: " + show(first);
                }
            }
            return pass();
        };
        return add(std::move(name), property, std::move(domains)...);
    }

    // A named function, with the domains given.
    template <class R, class... Args, class... Ds>
        requires(sizeof...(Ds) > 0)
    auto function(std::string name, R (&f)(Args...), Ds... domains) -> Suite& {
        const auto call = [&f](const auto&... args) { return f(args...); };
        return function(std::move(name), call, std::move(domains)...);
    }

    // A named function, with every domain taken from its parameter types.
    template <class R, class... Args>
        requires(sizeof...(Args) > 0 && (HasArbitrary<Args> && ...))
    auto function(std::string name, R (&f)(Args...)) -> Suite& {
        return function(std::move(name), f, Arbitrary<std::remove_cvref_t<Args>>::make()...);
    }

    // The same for one overload, called through a lambda: function<double>("f", [](double x) ...).
    template <class First, class... Rest, class F>
        requires(HasArbitrary<First> && (HasArbitrary<Rest> && ...) &&
                 std::invocable<const F&, First, Rest...>)
    auto function(std::string name, F f) -> Suite& {
        return function(std::move(name), std::move(f), Arbitrary<First>::make(),
                        Arbitrary<Rest>::make()...);
    }

    // A property of the arguments. It returns pass(), or the reason it does not hold. It calls
    // tally-free code; use `Skip` for arguments the property says nothing about.
    template <class P, class... Ds>
    auto law(std::string name, P property, Ds... domains) -> Suite& {
        auto counted = [property](Tally& tally, const auto&... args) -> Verdict {
            const auto verdict = property(args...);
            if (verdict && *verdict == kSkipped) {
                ++tally.errors;
                return pass();
            }
            ++tally.values;
            return verdict;
        };
        return add(std::move(name), counted, std::move(domains)...);
    }

    // Names an exported function that function() cannot exercise, with the reason. The coverage
    // gate (scripts/fuzz_tests.py) reads these.
    auto excluded(std::string_view name, std::string_view reason) -> Suite&;

    [[nodiscard]] auto run() const -> int;

    // Runs without printing, and returns the reports of the failures.
    [[nodiscard]] auto failures() const -> std::vector<std::string>;

    static constexpr std::string_view kSkipped = "<skipped>";

private:
    // Takes one outcome and what it is about. nimblecas.testing prints it, which this interface does not need to know.
    using Report = std::function<void(bool, std::string_view)>;

    template <class P, class... Ds>
    auto add(std::string name, P property, Ds... domains) -> Suite& {
        if (!name.starts_with(settings_.only)) {
            return *this;
        }
        const std::uint64_t seed = case_seed(name);
        cases_.emplace_back(name, [settings = settings_, seed, name, property,
                           ds = std::tuple{std::move(domains)...}](const Report& report) {
            explore(report, settings, seed, name, property, ds);
        });
        return *this;
    }

    // Independent of the other tests in the suite, so adding one does not change the rest.
    [[nodiscard]] auto case_seed(std::string_view name) const -> std::uint64_t;

    template <class P, class Args>
    [[nodiscard]] static auto judge(const P& property, Tally& tally, const Args& args) -> Verdict {
        try {
            return std::apply([&](const auto&... a) { return property(tally, a...); }, args);
        } catch (const std::exception& e) {
            return std::format("threw {}", e.what());
        } catch (...) {
            return "threw a non-standard exception";
        }
    }

    // Replaces one argument at a time by a simpler one that still fails, until none does.
    template <class P, class Args, class Ds>
    [[nodiscard]] static auto shrink(const P& property, Args args, const Ds& domains) -> Args {
        Tally ignored;
        for (int budget = 2000; budget > 0;) {
            bool progress = false;
            [&]<std::size_t... I>(std::index_sequence<I...>) {
                const auto one = [&]<std::size_t J>(std::integral_constant<std::size_t, J>) {
                    for (const auto& candidate : std::get<J>(domains).simpler(std::get<J>(args))) {
                        if (--budget <= 0) {
                            return;
                        }
                        Args trial = args;
                        std::get<J>(trial) = candidate;
                        if (judge(property, ignored, trial)) {
                            args = std::move(trial);
                            progress = true;
                            return;
                        }
                    }
                };
                (one(std::integral_constant<std::size_t, I>{}), ...);
            }(std::make_index_sequence<std::tuple_size_v<Args>>{});
            if (!progress) {
                break;
            }
        }
        return args;
    }

    template <class Args>
    [[nodiscard]] static auto call_text(std::string_view name, const Args& args) -> std::string {
        std::string list;
        std::apply([&](const auto&... a) {
            ((list += (list.empty() ? "" : ", ") + show(a)), ...);
        }, args);
        return std::format("{}({})", name, list);
    }

    template <class P, class Ds>
    static auto explore(const Report& report, const Settings& settings, std::uint64_t seed,
                        const std::string& name, const P& property, const Ds& domains) -> void {
        Source source(seed);
        Tally tally;
        Watchdog watchdog(settings.time_limit);
        std::size_t i = 0;
        // judge() catches what the property throws; this catches the drawing and the printing of
        // the arguments, so that the seed and the case are still said.
        try {
            for (; i < settings.iterations; ++i) {
                // Braced initialization fixes the order of the draws.
                const auto args = std::apply([&](const auto&... d) {
                    return std::tuple<typename std::remove_cvref_t<decltype(d)>::Value...>{
                        d.draw(source)...};
                }, domains);
                const std::string call = call_text(name, args);
                if (settings.trace) {
                    std::println(std::cout, "{}", call);
                    std::cout.flush();
                }
                watchdog.watch(call);
                if (!judge(property, tally, args)) {
                    report(true, name);
                    continue;
                }
                const auto small = shrink(property, args, domains);
                Tally ignored;
                const Verdict why = judge(property, ignored, small);
                report(false, std::format("{}: {} [seed {}, case {}, found as {}]",
                                            call_text(name, small), why.value_or("(unstable)"),
                                            settings.seed, i, call));
                return;
            }
        } catch (const std::exception& e) {
            report(false, std::format("{}: threw {} [seed {}, case {}]", name, e.what(),
                                        settings.seed, i));
            return;
        }
        if (settings.counts) {
            std::println(std::cout, "[COUNT] {}: {} of {}", name, tally.values, settings.iterations);
        }
        report(tally.values > 0,
                 std::format("{}: none of the {} cases reached a value; the domains are wrong",
                             name, settings.iterations));
    }

    std::string name_;
    Settings settings_;
    std::vector<std::pair<std::string, std::function<void(const Report&)>>> cases_;
};

// The verdict of a law that says nothing about these arguments.
[[nodiscard]] inline auto skip() -> Verdict { return std::string{Suite::kSkipped}; }

// Whether two results agree within `tolerance`, relative to `scale` or, without one, to the
// larger magnitude. If either is an error the law is skipped: a refusal is honest.
[[nodiscard]] auto agree(const Result<double>& a, const Result<double>& b, double tolerance,
                         double scale = 0.0) -> Verdict;
[[nodiscard]] auto agree_complex(const Result<std::complex<double>>& a,
                         const Result<std::complex<double>>& b, double tolerance,
                         double scale = 0.0) -> Verdict;

}  // namespace nimblecas::fuzz
