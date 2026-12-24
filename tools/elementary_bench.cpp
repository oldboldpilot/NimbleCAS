// Times and errors of nimblecas.elementary next to the functions of the standard library of this platform, for the table in
// docs/reference/elementary.md. The errors of the standard library are measured at points where the functions are difficult.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.big_elementary;
import nimblecas.elementary;

using namespace nimblecas;
using F = ElementaryFunction;
using elementary::Complex;

namespace {

using Clock = std::chrono::steady_clock;
constexpr std::size_t kPoints = 100000;

// Nanoseconds for one value, the best of five rounds.
template <class Work>
auto nanoseconds(Work work) -> double {
    double best = std::numeric_limits<double>::infinity();
    for (int round = 0; round < 5; ++round) {
        const auto start = Clock::now();
        work();
        best = std::min(best, std::chrono::duration<double, std::nano>(Clock::now() - start).count() / static_cast<double>(kPoints));
    }
    return best;
}
template <class V, class Function>
auto one_by_one(const std::vector<V>& in, std::vector<V>& out, Function f) -> double {
    return nanoseconds([&] { std::ranges::transform(in, out.begin(), f); });
}
auto units(double got, double want) -> double {
    if (got == want || (std::isnan(got) && std::isnan(want))) {
        return 0.0;
    }
    const double unit = std::nextafter(std::abs(want), std::numeric_limits<double>::infinity()) - std::abs(want);
    return std::isfinite(got) && std::isfinite(want) ? std::abs(got - want) / unit : std::numeric_limits<double>::infinity();
}

// Points of moderate size, near 1, near multiples of pi / 2, thin and huge ones.
auto difficult(std::mt19937_64& source) -> double {
    const auto unit = [&source] { return std::ldexp(static_cast<double>(source() >> 11U), -53); };
    const double sign = unit() < 0.5 ? -1.0 : 1.0;
    switch (source() % 5U) {
        case 0: return sign * 4.0 * unit();
        case 1: return sign * (1.0 + std::ldexp(unit() - 0.5, -static_cast<int>(source() % 50U)));
        case 2: return sign * (std::numbers::pi / 2.0 + std::ldexp(unit() - 0.5, -static_cast<int>(source() % 50U)));
        case 3: return sign * std::ldexp(1.0 + unit(), -static_cast<int>(source() % 60U));
        default: return sign * std::ldexp(1.0 + unit(), static_cast<int>(source() % 30U));
    }
}

using Function = std::function<Complex(Complex)>;
struct Row {
    F f;
    Function library;
};

}  // namespace

auto main() -> int {
    std::mt19937_64 source{5};
    std::vector<Complex> z(kPoints);
    std::ranges::generate(z, [&source] {
        const auto part = [&source] { return std::ldexp(static_cast<double>(source() >> 11U), -51) - 2.0; };
        const double x = part();
        return Complex{x, part()};
    });
    std::vector<Complex> w(kPoints);
    const std::vector<Row> rows{
        {F::exp, [](Complex v) { return std::exp(v); }},     {F::log, [](Complex v) { return std::log(v); }},     {F::sqrt, [](Complex v) { return std::sqrt(v); }},
        {F::sin, [](Complex v) { return std::sin(v); }},     {F::cos, [](Complex v) { return std::cos(v); }},     {F::tan, [](Complex v) { return std::tan(v); }},
        {F::sinh, [](Complex v) { return std::sinh(v); }},   {F::cosh, [](Complex v) { return std::cosh(v); }},   {F::tanh, [](Complex v) { return std::tanh(v); }},
        {F::asin, [](Complex v) { return std::asin(v); }},   {F::acos, [](Complex v) { return std::acos(v); }},   {F::atan, [](Complex v) { return std::atan(v); }},
        {F::asinh, [](Complex v) { return std::asinh(v); }}, {F::acosh, [](Complex v) { return std::acosh(v); }}, {F::atanh, [](Complex v) { return std::atanh(v); }},
    };
    std::println("{:6} {:>10} {:>10} {:>10} {:>22}", "", "std ns", "one ns", "many ns", "worst error of std");
    for (const Row& row : rows) {
        const double library = one_by_one(z, w, row.library);
        const double one = one_by_one(z, w, [f = row.f](Complex v) { return elementary::apply(f, v); });
        const double many = nanoseconds([&] { std::ignore = elementary::apply_into(row.f, z, w); });
        double worst = 0.0;
        Complex where;
        for (int i = 0; i < 20000; ++i) {
            const double x = difficult(source);
            const Complex p{x, difficult(source)};
            const Complex right = elementary::apply(row.f, p);
            const Complex given = row.library(p);
            const double error = std::max(units(given.real(), right.real()), units(given.imag(), right.imag()));
            if (error > worst) {
                worst = error;
                where = p;
            }
        }
        std::println("{:6} {:10.1f} {:10.1f} {:10.1f} {:>12.3g} units at ({}, {})", to_string_view(row.f), library, one, many, worst, where.real(), where.imag());
    }
    std::vector<Complex> other(z.rbegin(), z.rend());
    const auto both = [&](auto f) { return nanoseconds([&] { std::ranges::transform(z, other, w.begin(), f); }); };
    std::println("product  {:8.2f} {:10.2f}", both([](Complex a, Complex b) { return a * b; }), both([](Complex a, Complex b) { return elementary::product(a, b); }));
    std::println("quotient {:8.2f} {:10.2f}", both([](Complex a, Complex b) { return a / b; }), both([](Complex a, Complex b) { return elementary::quotient(a, b); }));
    std::println("pow      {:8.2f} {:10.2f}", both([](Complex a, Complex b) { return std::pow(a, b); }), both([](Complex a, Complex b) { return elementary::pow(a, b); }));
    return 0;
}
