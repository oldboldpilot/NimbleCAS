// How nimblecas.elementary runs its kernels, with and without instructions for a b + c.
// @author Olumuyiwa Oluwasanmi

module nimblecas.elementary:dispatch;

import std;
import :pairs;
import :kernels;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::elementary::kernel {

inline constexpr double kInfinite = std::numeric_limits<double>::infinity();
inline constexpr double kUndefined = std::numeric_limits<double>::quiet_NaN();

[[nodiscard, gnu::always_inline]] inline auto finite(double v) -> bool { return v - v == 0.0; }
[[nodiscard, gnu::always_inline]] inline auto undefined(double v) -> bool { return v != v; }
[[nodiscard, gnu::always_inline]] inline auto negative(double v) -> bool { return bits_of(v) < 0; }

// The bits are the same with both; without the instruction it is a call of the system.
template <class Kernel, Effort E, class... Args>
[[nodiscard]] auto plain(Args... args) { return Kernel::template at<E>(args...); }
#if defined(__x86_64__)
template <class Kernel, Effort E, class... Args>
[[nodiscard, gnu::target("avx2,fma")]] auto with_fused(Args... args) { return Kernel::template at<E>(args...); }
inline const bool g_fused = __builtin_cpu_supports("avx2") != 0 && __builtin_cpu_supports("fma") != 0;
template <class Kernel, Effort E, class... Args>
[[nodiscard, gnu::always_inline]] inline auto run(Args... args) { return g_fused ? with_fused<Kernel, E>(args...) : plain<Kernel, E>(args...); }
#else
template <class Kernel, Effort E, class... Args>
[[nodiscard, gnu::always_inline]] inline auto run(Args... args) { return plain<Kernel, E>(args...); }
#endif

// The decision for a kernel that gives one part.
template <class Kernel>
struct Decided {
    template <Effort E, class... Args>
    [[nodiscard, gnu::always_inline]] static auto at(Args... args) -> Decision<double> { return decision(Kernel::template at<E>(args...)); }
};
// The value of a kernel: with the quick stage, with the full one, or that of `more` when neither decides.
template <class Kernel, class More, class... Args>
[[nodiscard, gnu::noinline]] auto undecided(More more, Args... args) -> double {
    const Decision<double> d = run<Decided<Kernel>, Effort::full>(args...);
    return d.sure ? d.value : settled(plain<Kernel, Effort::full>(args...)).or_else([&] { return std::optional<double>{more()}; }).value_or(kUndefined);
}
template <class Kernel, class More, class... Args>
[[nodiscard, gnu::always_inline]] inline auto rounded(More more, Args... args) -> double {
    const Decision<double> d = run<Decided<Kernel>, Effort::quick>(args...);
    return d.sure ? d.value : undecided<Kernel>(more, args...);
}

}  // namespace nimblecas::elementary::kernel
