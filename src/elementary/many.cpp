// Implementation of nimblecas.elementary: many arguments at a time, with the vectors of the processor.
// @author Olumuyiwa Oluwasanmi
//
// The kernels are those for one argument, instantiated for vectors. A block whose arguments are not all in the range of the
// kernel, or whose results are not all certain, is finished one at a time for the values concerned.

module nimblecas.elementary;

import std;
import nimblecas.core;
import nimblecas.big_elementary;
import :pairs;
import :tables;
import :kernels;
import :formulas;
import :dispatch;
import :real_kernels;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::elementary {
namespace {

using namespace kernel;

template <F f>
[[nodiscard]] auto real_at(double x) -> double {
    if constexpr (f == F::exp) {
        return exp(x);
    } else if constexpr (f == F::expm1) {
        return expm1(x);
    } else if constexpr (f == F::log) {
        return log(x);
    } else if constexpr (f == F::log1p) {
        return log1p(x);
    } else if constexpr (f == F::cbrt) {
        return cbrt(x);
    } else if constexpr (f == F::sin) {
        return sin(x);
    } else if constexpr (f == F::cos) {
        return cos(x);
    } else if constexpr (f == F::tan) {
        return tan(x);
    } else if constexpr (f == F::sinh) {
        return sinh(x);
    } else if constexpr (f == F::cosh) {
        return cosh(x);
    } else if constexpr (f == F::tanh) {
        return tanh(x);
    } else if constexpr (f == F::asin) {
        return asin(x);
    } else if constexpr (f == F::acos) {
        return acos(x);
    } else if constexpr (f == F::atan) {
        return atan(x);
    } else if constexpr (f == F::asinh) {
        return asinh(x);
    } else if constexpr (f == F::acosh) {
        return acosh(x);
    } else if constexpr (f == F::atanh) {
        return atanh(x);
    } else if constexpr (f == F::sin_pi) {
        return sin_pi(x);
    } else {
        return cos_pi(x);
    }
}
constexpr auto has_real(F f) -> bool {
    constexpr std::array kMissing{F::sqrt, F::cot, F::sec, F::csc, F::coth, F::sech, F::csch, F::acot, F::asec, F::acsc, F::acoth, F::asech, F::acsch};
    return !std::ranges::contains(kMissing, f);
}

template <class T>
using Block = std::array<double, Lanes<T>::kCount>;
template <class T>
[[nodiscard, gnu::always_inline]] inline auto loaded(const Block<T>& v) -> T { return __builtin_bit_cast(T, v); }
template <class T>
[[nodiscard, gnu::always_inline]] inline auto stored(T v) -> Block<T> { return __builtin_bit_cast(Block<T>, v); }

template <F f, class T>
[[nodiscard, gnu::always_inline]] inline auto fits_vectors(T x, T y) {
    constexpr bool kTurnsWithX = f == F::sin || f == F::cos || f == F::tan || f == F::cot || f == F::sec || f == F::csc;
    constexpr bool kTurnsWithY = f == F::exp || f == F::expm1 || (f >= F::sinh && f <= F::csch);
    constexpr double kMostX = kTurnsWithX ? 0x1.fffffp+19 : f == F::sin_pi || f == F::cos_pi ? 0x1p49 : 0x1p300;
    constexpr double kMostY = kTurnsWithY ? 0x1.fffffp+19 : 0x1p300;
    return in_reach_of<f>(x) && in_reach_of<f>(y) && size_of(x) <= kMostX && size_of(y) <= kMostY;
}

// One block of complex numbers, in and out as real and imaginary parts next to each other.
template <F f, class T>
[[gnu::always_inline]] inline auto complex_block(std::span<const Complex> in, std::span<Complex> out) -> void {
    constexpr int kCount = Lanes<T>::kCount;
    T x;
    T y;
    for (int i = 0; i < kCount; ++i) {
        x[i] = in[static_cast<std::size_t>(i)].real();
        y[i] = in[static_cast<std::size_t>(i)].imag();
    }
    const Values<Effort::quick, T> v = evaluate<f, Effort::quick>(x, y);
    const Decision<T> re = decision(v.re);
    const Decision<T> im = decision(v.im);
    const auto sure = re.sure && im.sure && fits_vectors<f>(x, y);
    const bool all = every(sure);
    for (int i = 0; i < kCount; ++i) {
        out[static_cast<std::size_t>(i)] = all || lane_holds(sure, i) ? Complex{re.value[i], im.value[i]} : apply(f, {x[i], y[i]});
    }
}
template <F f, class T>
[[gnu::always_inline]] inline auto real_block(std::span<const double> in, std::span<double> out) -> void {
    constexpr auto kCount = static_cast<std::size_t>(Lanes<T>::kCount);
    Block<T> block;
    std::ranges::copy(in.first(kCount), block.begin());
    const T x = loaded<T>(block);
    const Decision<T> d = decision(Real<f>::template at<Effort::quick>(x));
    const auto sure = d.sure && fits<f>(x);
    block = stored(d.value);
    if (!every(sure)) [[unlikely]] {
        for (std::size_t i = 0; i < kCount; ++i) {
            block[i] = lane_holds(sure, static_cast<int>(i)) ? block[i] : real_at<f>(lane(x, static_cast<int>(i)));
        }
    }
    std::ranges::copy(block, out.begin());
}

template <F f>
auto one_by_one(std::span<const Complex> in, std::span<Complex> out) -> void {
    std::ranges::transform(in, out.begin(), [](Complex z) { return apply(f, z); });
}
template <F f>
auto one_by_one(std::span<const double> in, std::span<double> out) -> void {
    std::ranges::transform(in, out.begin(), [](double x) { return real_at<f>(x); });
}

#if defined(__x86_64__)
template <F f, class V>
[[gnu::target("avx512f,avx512dq,avx512vl,avx2,fma")]] auto with_eight(std::span<const V> in, std::span<V> out) -> void {
    std::size_t i = 0;
    for (; i + 8 <= in.size(); i += 8) {
        if constexpr (std::same_as<V, double>) {
            real_block<f, Doubles8>(in.subspan(i), out.subspan(i));
        } else {
            complex_block<f, Doubles8>(in.subspan(i), out.subspan(i));
        }
    }
    one_by_one<f>(in.subspan(i), out.subspan(i));
}
template <F f, class V>
[[gnu::target("avx2,fma")]] auto with_four(std::span<const V> in, std::span<V> out) -> void {
    std::size_t i = 0;
    for (; i + 4 <= in.size(); i += 4) {
        if constexpr (std::same_as<V, double>) {
            real_block<f, Doubles4>(in.subspan(i), out.subspan(i));
        } else {
            complex_block<f, Doubles4>(in.subspan(i), out.subspan(i));
        }
    }
    one_by_one<f>(in.subspan(i), out.subspan(i));
}
const bool g_eight = __builtin_cpu_supports("avx512f") != 0 && __builtin_cpu_supports("avx512dq") != 0 && __builtin_cpu_supports("avx512vl") != 0;
#endif

template <F f, class V>
auto widest(std::span<const V> in, std::span<V> out) -> void {
#if defined(__x86_64__)
    if (g_eight) {
        return with_eight<f, V>(in, out);
    }
    if (g_fused) {
        return with_four<f, V>(in, out);
    }
#endif
    one_by_one<f>(in, out);
}
template <class V>
[[nodiscard]] auto by_name(F f, std::span<const V> in, std::span<V> out) -> Result<std::size_t> {
    if (in.size() != out.size() || static_cast<std::size_t>(f) >= kElementaryFunctions) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    if (std::same_as<V, double> && !has_real(f)) {
        return make_error<std::size_t>(MathError::not_implemented);
    }
    const auto when = [&]<std::size_t i>(std::integral_constant<std::size_t, i>) {
        constexpr F kThis = static_cast<F>(i);
        if constexpr (!std::same_as<V, double> || has_real(kThis)) {
            if (kThis == f) {
                widest<kThis, V>(in, out);
            }
        }
    };
    [&]<std::size_t... i>(std::index_sequence<i...>) { (when(std::integral_constant<std::size_t, i>{}), ...); }(std::make_index_sequence<kElementaryFunctions>{});
    return in.size();
}

}  // namespace

auto apply_into(ElementaryFunction f, std::span<const Complex> in, std::span<Complex> out) -> Result<std::size_t> { return by_name<Complex>(f, in, out); }
auto apply_into(ElementaryFunction f, std::span<const double> in, std::span<double> out) -> Result<std::size_t> { return by_name<double>(f, in, out); }

}  // namespace nimblecas::elementary
