// Fuzz tests for nimblecas.simd (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The kernels of floats against one operation at a time, and the exponential and the logarithm
// against 512 bits. Lengths from 0 to 40 reach the blocks of 16 and 8 and the rest after them.

import std;
import nimblecas.core;
import nimblecas.simd;
import nimblecas.widefloat;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;

namespace {

using Floats = std::vector<float>;
using Doubles = std::vector<double>;

// Any float: ordinary, tiny, huge, infinite or not a number.
auto any_float(std::mt19937_64& g) -> float {
    switch (g() % 8) {
        case 0: return std::bit_cast<float>(static_cast<std::uint32_t>(g()));
        case 1: return g() % 2 == 0 ? 0.0F : -0.0F;
        default: return static_cast<float>(static_cast<double>(g() >> 11U) * 0x1p-53 * 4.0 - 2.0);
    }
}
auto floats(std::mt19937_64& g, std::size_t n) -> Floats {
    Floats out(n);
    std::ranges::generate(out, [&] { return any_float(g); });
    return out;
}

auto same_bits(float a, float b) -> bool {
    return std::isnan(a) ? std::isnan(b) : std::bit_cast<std::uint32_t>(a) == std::bit_cast<std::uint32_t>(b);
}
auto same_bits(double a, double b) -> bool {
    return std::isnan(a) ? std::isnan(b) : std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

// The kernel writes what `one` gives for every element of the shortest range, and nothing beyond it.
auto elementwise(std::string_view name, const auto& kernel, const auto& one, std::int64_t seed) -> Verdict {
    std::mt19937_64 g(static_cast<std::uint64_t>(seed) + 1);
    const Floats a = floats(g, g() % 41);
    const Floats b = floats(g, g() % 41);
    const std::size_t room = g() % 41;
    const float c = any_float(g);
    Floats out(room, 42.0F);
    kernel(a, b, c, std::span<float>{out});
    const std::size_t n = std::min({a.size(), b.size(), room});
    for (std::size_t i = 0; i < room; ++i) {
        const float want = i < n ? one(a[i], b[i], c) : 42.0F;
        if (!same_bits(out[i], want)) {
            return std::format("{}: element {} of {} is {} instead of {}", name, i, n, out[i], want);
        }
    }
    return fuzz::pass();
}
auto add_law(std::int64_t seed) -> Verdict {
    return elementwise("add", [](const Floats& a, const Floats& b, float, std::span<float> out) { simd::add(a, b, out); },
                       [](float x, float y, float) { return x + y; }, seed);
}
auto mul_law(std::int64_t seed) -> Verdict {
    return elementwise("mul", [](const Floats& a, const Floats& b, float, std::span<float> out) { simd::mul(a, b, out); },
                       [](float x, float y, float) { return x * y; }, seed);
}
auto axpy_law(std::int64_t seed) -> Verdict {
    return elementwise("axpy", [](const Floats& a, const Floats& b, float c, std::span<float> out) { simd::axpy(c, a, b, out); },
                       [](float x, float y, float c) { return std::fma(x, c, y); }, seed);
}
auto horner_law(std::int64_t seed) -> Verdict {
    std::mt19937_64 g(static_cast<std::uint64_t>(seed) + 7);
    const Floats start = floats(g, g() % 41);
    const Floats x = floats(g, g() % 41);
    const float c = any_float(g);
    Floats acc = start;
    simd::horner_step(acc, x, c);
    for (std::size_t i = 0; i < acc.size(); ++i) {
        if (!same_bits(acc[i], i < x.size() ? std::fma(start[i], x[i], c) : start[i])) {
            return std::format("element {} of {}", i, acc.size());
        }
    }
    return fuzz::pass();
}

// The error in units of the last place of the exact value.
auto units(double got, const WideReal& exact) -> double {
    const double near = std::abs(exact.to_double());
    const double unit = near < std::numeric_limits<double>::min() ? std::numeric_limits<double>::denorm_min()
                                                                  : std::ldexp(1.0, std::ilogb(near) - 52);
    return std::abs((WideReal{got} - exact).to_double()) / unit;
}
constexpr double kAllowed = 1.01;

// `all` gives every lane the value of `one`, wherever the argument stands in its block, and that
// value is within a unit of `exact`.
auto accurate(double x, std::int64_t place, const auto& all, const auto& exact) -> Verdict {
    const auto at = static_cast<std::size_t>(place);
    Doubles in(19, 1.5);
    in.at(at) = x;
    Doubles out(19);
    all(in, out);
    Doubles one(1);
    all(Doubles{x}, one);
    if (!same_bits(out.at(at), one.front())) {
        return std::format("{} at place {} and {} alone", out.at(at), at, one.front());
    }
    const double error = units(out.at(at), exact(WideReal{x}));
    return error <= kAllowed ? fuzz::pass() : Verdict{std::format("{} is {} units off", out.at(at), error)};
}
auto exp_law(double x, std::int64_t place) -> Verdict {
    return accurate(x, place, [](const Doubles& in, Doubles& out) { simd::exp_into(in, out); },
                    [](const WideReal& v) { return wide_exp(v); });
}
auto log_law(double x, std::int64_t place) -> Verdict {
    return accurate(x, place, [](const Doubles& in, Doubles& out) { simd::log_into(in, out); },
                    [](const WideReal& v) { return wide_log(v); });
}
// The arguments without an ordinary value.
auto special_law(double x) -> Verdict {
    const Doubles in(9, x);
    Doubles exponential(9);
    Doubles logarithm(9);
    simd::exp_into(in, exponential);
    simd::log_into(in, logarithm);
    const bool same = std::ranges::all_of(exponential, [&](double v) { return same_bits(v, exponential.front()); }) &&
                      std::ranges::all_of(logarithm, [&](double v) { return same_bits(v, logarithm.front()); }) &&
                      same_bits(simd::log_one(x), logarithm.front());
    if (!same) {
        return "the lanes differ";
    }
    const double e = exponential.front();
    const double l = logarithm.front();
    const bool right_exp = std::isnan(x) ? std::isnan(e) : x > 709.785 ? std::isinf(e) && e > 0 : x < -745.14 ? e == 0.0 : e >= 0.0 && std::isfinite(e);
    const bool right_log = std::isnan(x) || x < 0.0 ? std::isnan(l) : x == 0.0 ? std::isinf(l) && l < 0 : std::isinf(x) ? l == x : std::isfinite(l);
    return right_exp && right_log ? fuzz::pass() : Verdict{std::format("exp {} and log {}", e, l)};
}

auto isa_law(std::int64_t k) -> Verdict {
    constexpr std::array names{"scalar", "avx", "avx2", "avx512"};
    const auto n = static_cast<std::size_t>(k);
    const bool named = simd::to_string_view(static_cast<simd::Isa>(n)) == names.at(n);
    const bool known = std::ranges::contains(names, simd::to_string_view(simd::active_isa()));
    return named && known ? fuzz::pass() : Verdict{"names"};
}

auto exponents() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::reals(-745.0, 709.7), fuzz::magnitudes(1e-20, 1.0, true), 0.4);
}
auto positives() -> fuzz::Domain<double> {
    return {.draw = [](fuzz::Source& s) {
        switch (s.below(4)) {
            case 0: return std::ldexp(1.0 + s.unit(), static_cast<int>(s.below(2046)) - 1022);  // any normal number
            case 1: return std::ldexp(s.unit() + 0x1p-52, -1022);                               // subnormal
            case 2: return 1.0 + std::ldexp(2.0 * s.unit() - 1.0, -static_cast<int>(s.below(50) + 2));
            default: return std::ldexp(1.4142135623730951 * (1.0 + 1e-3 * (s.unit() - 0.5)), static_cast<int>(s.below(80)) - 40);
        }
    }};
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    const auto place = fuzz::integers(0, 18);
    const auto wild = fuzz::mixed(fuzz::any_real(),
                                  fuzz::one_of(Doubles{0.0, -0.0, std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(),
                                                       std::numeric_limits<double>::quiet_NaN(), 5e-324, -5e-324, 709.79, 709.78, -745.13, -745.14, -746.0, 1e300}),
                                  0.4);
    return fuzz::Suite("fuzz: nimblecas.simd", 1500)
        .function("to_string_view", isa_law, fuzz::integers(0, 3))
        .function("active_isa", isa_law, fuzz::integers(0, 3))
        .function("add", add_law, seed)
        .function("mul", mul_law, seed)
        .function("axpy", axpy_law, seed)
        .function("horner_step", horner_law, seed)
        .function("exp_into", exp_law, exponents(), place)
        .function("log_into", log_law, positives(), place)
        .function("log_one", special_law, wild)
        .run();
}
