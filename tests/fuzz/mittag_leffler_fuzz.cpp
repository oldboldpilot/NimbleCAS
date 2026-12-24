// Fuzz tests for nimblecas.mittag_leffler (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The expansions are pinned by their closed forms; the given-pole sums by direct evaluation at the point.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.mittag_leffler;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
constexpr double kPi = std::numbers::pi;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto close(const Result<C>& got, C expected, double tolerance) -> bool {
    return got.transform([&](C v) { return std::abs(v - expected) <= tolerance * (1.0 + std::abs(expected)); }).value_or(false);
}
auto away_from_integers(C z) -> bool { return std::abs(z.imag()) > 0.05 || std::abs(z.real() - std::round(z.real())) > 0.05; }

auto expansions(double x, double y) -> fuzz::Verdict {
    const C z{x, y};
    if (!away_from_integers(z) || !away_from_integers(z - 0.5)) {
        return fuzz::skip();
    }
    if (!close(cotangent_expansion(z), kPi * std::cos(kPi * z) / std::sin(kPi * z), 1e-9)) {
        return "the cotangent";
    }
    if (!close(cosecant_expansion(z), kPi / std::sin(kPi * z), 1e-9)) {
        return "the cosecant";
    }
    if (!close(tangent_expansion(z), kPi * std::tan(kPi * z), 1e-9)) {
        return "the tangent";
    }
    if (!close(secant_expansion(z), kPi / std::cos(kPi * z), 1e-9)) {
        return "the secant";
    }
    // The recurrence psi(z + 1) = psi(z) + 1/z.
    return holds(zip_results(digamma_expansion(z + 1.0), digamma_expansion(z)).transform([&](const auto& p) { return std::abs(std::get<0>(p) - std::get<1>(p) - 1.0 / z) < 1e-9; }).value_or(false), "digamma recurrence");
}

auto given(double x, double y, std::int64_t count) -> fuzz::Verdict {
    const C z{x + 0.37, y + 0.19};
    std::vector<SimplePole> simple;
    std::vector<Pole> poles;
    for (std::int64_t k = 0; k < count + 1; ++k) {
        const C a{static_cast<double>(k) - 2.3, 0.6 * static_cast<double>(k) + 0.4};
        const C r{0.5 * static_cast<double>(k) - 1.0, 0.3};
        simple.push_back({a, r});
        poles.push_back({a, {r}});
    }
    // partial_fraction with genus 0 equals the sum of simple poles, which equals mittag_leffler on the same single-coefficient poles.
    const auto direct = [&] {
        C sum{0.0, 0.0};
        for (const SimplePole& p : simple) {
            sum += p.residue / (z - p.location);
        }
        return sum;
    }();
    if (!close(partial_fraction(simple, z), direct, 1e-12) || !close(mittag_leffler(poles, z), direct, 1e-12)) {
        return "the finite sum";
    }
    // genus 1 adds residue / location at each pole (none is at 0 here).
    const C with_genus = direct + [&] {
        C extra{0.0, 0.0};
        for (const SimplePole& p : simple) {
            extra += p.residue / p.location;
        }
        return extra;
    }();
    return holds(close(partial_fraction(simple, z, 1), with_genus, 1e-12), "genus 1");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.mittag_leffler", 80)
        .law("cotangent_expansion", expansions, fuzz::reals(-3.0, 3.0), fuzz::reals(-2.0, 2.0))
        .law("cosecant_expansion", expansions, fuzz::reals(-3.0, 3.0), fuzz::reals(-2.0, 2.0))
        .law("tangent_expansion", expansions, fuzz::reals(-3.0, 3.0), fuzz::reals(-2.0, 2.0))
        .law("secant_expansion", expansions, fuzz::reals(-3.0, 3.0), fuzz::reals(-2.0, 2.0))
        .law("digamma_expansion", expansions, fuzz::reals(-3.0, 3.0), fuzz::reals(-2.0, 2.0))
        .law("partial_fraction", given, fuzz::reals(-2.0, 2.0), fuzz::reals(-2.0, 2.0), fuzz::integers(0, 6))
        .law("mittag_leffler", given, fuzz::reals(-2.0, 2.0), fuzz::reals(-2.0, 2.0), fuzz::integers(0, 6))
        .run();
}
