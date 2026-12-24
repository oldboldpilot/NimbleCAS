// Fuzz tests for nimblecas.lame_equation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// sn, cn and dn as three solutions of three equations have to satisfy their quadratic relations at any point; the Wronskian of two
// solutions is constant; the solutions for nu = 1 do not depend on the way.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.lame_equation;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
const LameJet kOdd{WideBall{0.0}, WideBall{1.0}};
const LameJet kEven{WideBall{1.0}, WideBall{0.0}};
auto vanishes(const WideBall& v, std::int64_t size) -> bool { return !v.failure() && (v.value().is_zero() || v.value().exponent() < size - 150); }

auto jacobi(double k2, Complex z) -> fuzz::Verdict {
    const WideReal m{k2};
    const WideReal two{2.0};
    const auto at = [&](const WideReal& h, const LameJet& start) { return lame_continued({h, two * m, m}, WideComplex{}, start, WideComplex{z}, 40); };
    return zip_results(at(WideReal{1.0} + m, kOdd), at(WideReal{1.0}, kEven), at(m, kEven)).transform([&](const auto& v) {
        const auto& [s, c, d] = v;
        const WideBall one{1.0};
        const WideBall square = s.value * s.value;
        const std::int64_t size = std::max<std::int64_t>(square.value().exponent(), 1);
        if (!vanishes(square + c.value * c.value - one, size) || !vanishes(d.value * d.value + WideBall{WideComplex{m}} * square - one, size)) {
            return fuzz::Verdict{"sn^2 + cn^2 = 1 or dn^2 + k^2 sn^2 = 1"};
        }
        // sn' = cn dn, and the functions on the axis.
        const bool slope = vanishes(s.derivative - c.value * d.value, 2 * size);
        const WideComplex phase = wide_jacobi_phase(WideReal{z.real()}, m);
        const bool real = z.imag() != 0.0 || (vanishes(s.value - WideBall{WideComplex{phase.re}}, 1) && vanishes(c.value - WideBall{WideComplex{phase.im}}, 1));
        return holds(slope && real, "the derivative, or sn on the axis");
    }).value_or(fuzz::skip());
}
auto two_ways(double k2, double nu, double h, Complex z, Complex corner) -> fuzz::Verdict {
    const WideReal m{k2};
    const LameEquation e{WideReal{h}, WideReal{nu} * (WideReal{nu} + WideReal{1.0}) * m, m};
    const auto direct = [&](const LameJet& start) { return lame_continued(e, WideComplex{}, start, WideComplex{z}, 40); };
    const auto over = [&](const LameJet& start) { return lame_continued(e, WideComplex{}, start, WideComplex{corner}, 40).and_then([&](const LameJet& v) { return lame_continued(e, WideComplex{corner}, v, WideComplex{z}, 40); }); };
    return zip_results(direct(kEven), direct(kOdd), over(kOdd)).transform([&](const auto& v) {
        const auto& [even, odd, other] = v;
        const std::int64_t size = std::max<std::int64_t>({even.value.value().exponent() + odd.derivative.value().exponent(), even.derivative.value().exponent() + odd.value.value().exponent(), 1});
        if (!vanishes(even.value * odd.derivative - even.derivative * odd.value - WideBall{1.0}, size)) {
            return fuzz::Verdict{"the Wronskian"};
        }
        // All solutions are meromorphic for an integer nu.
        return holds(nu != std::round(nu) || vanishes(odd.value - other.value, size), "two ways to one point");
    }).value_or(fuzz::skip());
}
// Legendre's relation needs E; here K(k) and K(k') change places, and grow with k.
auto periods(double k2, double other) -> fuzz::Verdict {
    const QuarterPeriods a = wide_quarter_periods(WideReal{k2});
    const QuarterPeriods b = wide_quarter_periods(WideReal{1.0} - WideReal{k2});
    const QuarterPeriods c = wide_quarter_periods(WideReal{other});
    const WideComplex quarter = wide_jacobi_phase(a.real, WideReal{k2});
    const bool ends = (quarter.re - WideReal{1.0}).exponent() < -440 && quarter.im.exponent() < -440;
    return holds((a.real - b.imaginary).exponent() < -470 && (a.imaginary - b.real).exponent() < -470 && (k2 == other || (a.real < c.real) == (k2 < other)) && ends, "K and K'");
}

}  // namespace

auto main() -> int {
    const auto k2 = fuzz::mapped(fuzz::integers(1, 63), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto part = fuzz::reals(-4.0, 4.0);
    const auto z = fuzz::mixed(fuzz::complex_of(part, part), fuzz::complex_of(part, fuzz::reals(0.0, 0.0)), 0.2);
    const auto nu = fuzz::mixed(fuzz::mapped(fuzz::integers(0, 5), [](std::int64_t n) { return static_cast<double>(n); }), fuzz::reals(-3.0, 6.0), 0.4);
    return fuzz::Suite("fuzz: nimblecas.lame_equation", 10)
        .law("lame_continued", jacobi, k2, z)
        .law("wide_jacobi_phase", jacobi, k2, z)
        .law("lame_continued_two_ways", two_ways, k2, nu, fuzz::reals(-5.0, 30.0), z, fuzz::complex_of(part, part))
        .law("wide_quarter_periods", periods, k2, k2)
        .run();
}
