// Sums of two doubles, for nimblecas.elementary: one source for a double and for vectors of doubles.
// @author Olumuyiwa Oluwasanmi
//
// T is double, Doubles4 or Doubles8. Every operation is a fixed sequence of additions, products and fused multiply-adds, each
// rounded once, and nothing is contracted. The bits are therefore the same for one argument and for many, with and without
// instructions for the fused operation, and on every platform. The error-free sums and products are those of Knuth, Dekker and
// Ogita, Rump and Oishi; the bounds of the operations on pairs are those of Joldes, Muller and Popescu (2017).

module nimblecas.elementary:pairs;

import std;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::elementary::kernel {

using Doubles4 = double __attribute__((ext_vector_type(4)));
using Doubles8 = double __attribute__((ext_vector_type(8)));
using Longs4 = std::int64_t __attribute__((ext_vector_type(4)));
using Longs8 = std::int64_t __attribute__((ext_vector_type(8)));

// How much is computed: `quick` leaves a relative error near 2^-64 in a result, which decides nearly all roundings, and `full`
// one near 2^-76.
enum class Effort : std::uint8_t { quick, full };

template <class T>
struct Lanes {
    using Integers = std::int64_t;
    static constexpr int kCount = 1;
};
template <>
struct Lanes<Doubles4> {
    using Integers = Longs4;
    static constexpr int kCount = 4;
};
template <>
struct Lanes<Doubles8> {
    using Integers = Longs8;
    static constexpr int kCount = 8;
};
template <class T>
using Integers = Lanes<T>::Integers;

// h + l. With full effort |l| <= ulp(h) / 2, except where an operation says otherwise; with quick effort |l| <= 2^-11 |h|, since
// renormalising costs as much as the operations themselves.
template <Effort E, class T>
struct Pair {
    T h;
    T l;
};

template <class T>
[[nodiscard, gnu::always_inline]] inline auto bits_of(T v) -> Integers<T> { return __builtin_bit_cast(Integers<T>, v); }
template <class T>
[[nodiscard, gnu::always_inline]] inline auto from_bits(Integers<T> v) -> T { return __builtin_bit_cast(T, v); }
// a b + c with one rounding.
template <class T>
[[nodiscard, gnu::always_inline]] inline auto fused(T a, T b, T c) -> T { return __builtin_elementwise_fma(a, b, c); }
template <class T>
[[nodiscard, gnu::always_inline]] inline auto size_of(T v) -> T { return __builtin_elementwise_abs(v); }
template <class T>
[[nodiscard, gnu::always_inline]] inline auto signed_as(T size, T sign) -> T { return __builtin_elementwise_copysign(size, sign); }
template <class T>
[[nodiscard, gnu::always_inline]] inline auto all_equal(double v) -> T { return T{} + v; }

[[nodiscard, gnu::always_inline]] inline auto every(bool m) -> bool { return m; }
template <class M>
[[nodiscard, gnu::always_inline]] inline auto every(M m) -> bool { return __builtin_reduce_and(m) != 0; }
[[nodiscard, gnu::always_inline]] inline auto lane(double v, int) -> double { return v; }
template <class T>
[[nodiscard, gnu::always_inline]] inline auto lane(T v, int i) -> double { return v[i]; }
[[nodiscard, gnu::always_inline]] inline auto lane_holds(bool m, int) -> bool { return m; }
template <class M>
[[nodiscard, gnu::always_inline]] inline auto lane_holds(M m, int i) -> bool { return m[i] != 0; }

// The entries i of a table.
struct Entry {
    double h;
    double l;
};
template <Effort E, std::size_t N, class I>
[[nodiscard, gnu::always_inline]] inline auto pairs_at(const std::array<Entry, N>& table, I i) {
    if constexpr (std::same_as<I, std::int64_t>) {
        const Entry& entry = table[static_cast<std::size_t>(i)];
        return Pair<E, double>{entry.h, entry.l};
    } else {
        constexpr int kCount = sizeof(I) / sizeof(double);
        Pair<E, std::conditional_t<kCount == 4, Doubles4, Doubles8>> v;
        for (int n = 0; n < kCount; ++n) {
            const Entry& entry = table[static_cast<std::size_t>(i[n])];
            v.h[n] = entry.h;
            v.l[n] = entry.l;
        }
        return v;
    }
}
template <std::size_t N, class I>
[[nodiscard, gnu::always_inline]] inline auto numbers_at(const std::array<double, N>& table, I i) {
    if constexpr (std::same_as<I, std::int64_t>) {
        return table[static_cast<std::size_t>(i)];
    } else {
        constexpr int kCount = sizeof(I) / sizeof(double);
        std::conditional_t<kCount == 4, Doubles4, Doubles8> v;
        for (int n = 0; n < kCount; ++n) {
            v[n] = table[static_cast<std::size_t>(i[n])];
        }
        return v;
    }
}

// --- Without an error -------------------------------------------------------------

template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto sum(T a, T b) -> Pair<E, T> {
    const T s = a + b;
    const T part = s - a;
    const T rest = s - part;
    const T first = a - rest;
    const T second = b - part;
    return {s, first + second};
}
// For |a| >= |b| or a = 0.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto ordered_sum(T a, T b) -> Pair<E, T> {
    const T s = a + b;
    const T part = s - a;
    return {s, b - part};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto product(T a, T b) -> Pair<E, T> {
    const T p = a * b;
    return {p, fused(a, b, -p)};
}

// --- With a relative error below 2^-100 -------------------------------------------

// a with |l| <= ulp(h) / 2.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto normal(Pair<E, T> a) -> Pair<E, T> {
    if constexpr (E == Effort::quick) {
        return ordered_sum<E>(a.h, a.l);
    }
    return a;
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto operator-(Pair<E, T> a) -> Pair<E, T> { return {-a.h, -a.l}; }
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto operator+(Pair<E, T> a, Pair<E, T> b) -> Pair<E, T> {
    const Pair<E, T> high = sum<E>(a.h, b.h);
    if constexpr (E == Effort::quick) {
        const T small = a.l + b.l;
        return {high.h, high.l + small};
    }
    const Pair<E, T> low = sum<E>(a.l, b.l);
    const T carried = high.l + low.h;
    const Pair<E, T> s = ordered_sum<E>(high.h, carried);
    const T last = low.l + s.l;
    const Pair<E, T> p = ordered_sum<E>(s.h, last);
    return {p.h == 0.0 ? high.h : p.h, p.l};  // with the sign of a zero
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto operator-(Pair<E, T> a, Pair<E, T> b) -> Pair<E, T> { return a + -b; }
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto operator+(Pair<E, T> a, T b) -> Pair<E, T> {
    const Pair<E, T> high = sum<E>(a.h, b);
    const T carried = high.l + a.l;
    if constexpr (E == Effort::quick) {
        return {high.h, carried};
    }
    return ordered_sum<E>(high.h, carried);
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto operator*(Pair<E, T> a, Pair<E, T> b) -> Pair<E, T> {
    const Pair<E, T> high = product<E>(a.h, b.h);
    if constexpr (E == Effort::quick) {
        const T all_of_b = b.h + b.l;
        return {high.h, high.l + fused(a.h, b.l, a.l * all_of_b)};
    }
    const T other = a.l * b.h;
    const T cross = fused(a.h, b.l, other);
    const T carried = high.l + cross;
    const Pair<E, T> p = ordered_sum<E>(high.h, carried);
    return {high.h == 0.0 ? high.h : p.h, p.l};  // with the sign of a zero
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto operator*(Pair<E, T> a, T b) -> Pair<E, T> {
    const Pair<E, T> high = product<E>(a.h, b);
    if constexpr (E == Effort::quick) {
        return {high.h, fused(a.l, b, high.l)};
    }
    const Pair<E, T> p = ordered_sum<E>(high.h, fused(a.l, b, high.l));
    return {high.h == 0.0 ? high.h : p.h, p.l};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto operator/(Pair<E, T> a, Pair<E, T> divisor) -> Pair<E, T> {
    const Pair<E, T> b = normal(divisor);
    const T inverse = 1.0 / b.h;
    const T q = a.h / b.h;
    // The rest a - q b; its high parts cancel.
    const T high = fused(-q, b.h, a.h);
    const T low = fused(-q, b.l, a.l);
    const T rest = high + low;
    if constexpr (E == Effort::quick) {
        return {q, rest * inverse};
    }
    const Pair<E, T> p = ordered_sum<E>(q, rest * inverse);
    return {q == 0.0 ? q : p.h, p.l};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto square(Pair<E, T> a) -> Pair<E, T> { return a * a; }
// For a >= 0.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto root(Pair<E, T> square) -> Pair<E, T> {
    const Pair<E, T> a = normal(square);
    const T s = __builtin_elementwise_sqrt(a.h);
    const T high = fused(-s, s, a.h);
    const T rest = high + a.l;
    const T twice = s + s;
    const Pair<E, T> r = ordered_sum<E>(s, rest / twice);
    return {s == 0.0 ? s : r.h, s == 0.0 ? s : r.l};
}
// a 2^n, where nothing is rounded.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto times(Pair<E, T> a, T power_of_two) -> Pair<E, T> { return {a.h * power_of_two, a.l * power_of_two}; }
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto times(Pair<E, T> a, double power_of_two) -> Pair<E, T>
    requires(!std::same_as<T, double>)
{
    return {a.h * power_of_two, a.l * power_of_two};
}

template <Effort E, class T, class M>
[[nodiscard, gnu::always_inline]] inline auto choose(M condition, Pair<E, T> a, Pair<E, T> b) -> Pair<E, T> { return {condition ? a.h : b.h, condition ? a.l : b.l}; }
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto magnitude(Pair<E, T> a) -> Pair<E, T> { return choose(a.h < 0.0, -a, a); }
// a times 1 or -1, which has the sign of `sign`.
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto signed_as(Pair<E, T> a, T sign) -> Pair<E, T> {
    const T one = signed_as(all_equal<T>(1.0), sign);
    return {a.h * one, a.l * one};
}
template <Effort E, class T>
[[nodiscard, gnu::always_inline]] inline auto whole(double v) -> Pair<E, T> { return {all_equal<T>(v), T{}}; }
template <Effort E, class T, std::size_t N>
[[nodiscard, gnu::always_inline]] inline auto constant(const std::array<double, N>& parts) -> Pair<E, T> { return {all_equal<T>(parts[0]), all_equal<T>(parts[1])}; }

// --- Powers of two ----------------------------------------------------------------

inline constexpr double kShift = 0x1.8p52;  // v + kShift is v rounded to an integer, which stands in the low bits
// 2^n for whole n with |n| <= 1022.
template <class T>
[[nodiscard, gnu::always_inline]] inline auto power_of_two(T n) -> T { return from_bits<T>(bits_of(n + (kShift + 1023.0)) << 52); }
template <class T>
[[nodiscard, gnu::always_inline]] inline auto within(T v, double low, double high) -> T {
    const T least = v < low ? all_equal<T>(low) : v;
    return least > high ? all_equal<T>(high) : least;
}

}  // namespace nimblecas::elementary::kernel
