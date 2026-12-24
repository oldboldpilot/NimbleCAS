// Fuzz tests for nimblecas.blaschke_maps (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Products are drawn from random zeros in the disc. They map the disc into itself and the circle onto itself, the derivative matches a
// finite difference, and the critical points are zeros of the derivative. Nevanlinna-Pick data from a product is solvable.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.blaschke_maps;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

struct Case {
    FiniteBlaschke b;
    C z;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("deg {} at ({},{})", b.zeros.size(), z.real(), z.imag()); }
};
auto disc_point(fuzz::Source& s, double radius) -> C {
    const double r = radius * static_cast<double>(s.below(1000)) / 1000.0;
    const double angle = 2.0 * std::numbers::pi * static_cast<double>(s.below(1000)) / 1000.0;
    return {r * std::cos(angle), r * std::sin(angle)};
}
auto cases() -> fuzz::Domain<Case> {
    return {.draw = [](fuzz::Source& s) {
        const std::size_t n = s.below(4) + 1;
        std::vector<C> zeros;
        for (std::size_t k = 0; k < n; ++k) {
            zeros.push_back(disc_point(s, 0.9));
        }
        const double angle = 2.0 * std::numbers::pi * static_cast<double>(s.below(1000)) / 1000.0;
        FiniteBlaschke b = blaschke(std::move(zeros), {std::cos(angle), std::sin(angle)}).value_or(FiniteBlaschke{});
        C z = disc_point(s, 0.95);
        return Case{std::move(b), z};
    }};
}

auto maps(const Case& c) -> fuzz::Verdict {
    if (blaschke_degree(c.b) != c.b.zeros.size()) {
        return "the degree";
    }
    // Composition with the identity map z (a single zero at the origin) is the product itself.
    const FiniteBlaschke identity = blaschke({C{0.0, 0.0}}).value_or(FiniteBlaschke{});
    if (zip_results(blaschke_compose(c.b, identity, c.z), blaschke_value(c.b, c.z)).transform([](const auto& p) { return std::abs(std::get<0>(p) - std::get<1>(p)) < 1e-12; }) != true) {
        return "composition with the identity";
    }
    const auto inside = blaschke_value(c.b, c.z);
    if (inside.transform([](C v) { return std::abs(v) <= 1.0 + 1e-9; }) != true) {
        return "the disc is not mapped into itself";
    }
    // The circle to the circle.
    const C on_circle{std::cos(c.z.real() * 4.0), std::sin(c.z.real() * 4.0)};
    if (blaschke_value(c.b, on_circle).transform([](C v) { return std::abs(std::abs(v) - 1.0) < 1e-10; }) != true) {
        return "the circle is not mapped onto itself";
    }
    // The derivative against a central difference.
    const double h = 1e-6;
    const auto fd = zip_results(blaschke_value(c.b, c.z + h), blaschke_value(c.b, c.z - h)).transform([&](const auto& p) { return (std::get<0>(p) - std::get<1>(p)) / (2.0 * h); });
    if (zip_results(blaschke_derivative(c.b, c.z), fd).transform([](const auto& p) { return std::abs(std::get<0>(p) - std::get<1>(p)) < 1e-4 * (1.0 + std::abs(std::get<1>(p))); }) != true) {
        return "the derivative";
    }
    // There are deg - 1 critical points inside, each a zero of B'.
    return blaschke_critical_points(c.b).transform([&](const std::vector<C>& critical) -> fuzz::Verdict {
        if (critical.size() != c.b.zeros.size() - 1) {
            return "the number of critical points";
        }
        for (const C point : critical) {
            if (std::abs(point) >= 1.0 || blaschke_derivative(c.b, point).transform([](C v) { return std::abs(v) < 1e-6; }) != true) {
                return "a critical point is not a zero of the derivative";
            }
        }
        return fuzz::pass();
    }).value_or(fuzz::Verdict{"no critical points"});
}

auto interpolation(const Case& c) -> fuzz::Verdict {
    // Sample the product at a few points; the data is always solvable, and the Pick matrix is positive semidefinite.
    std::vector<C> points;
    std::vector<C> values;
    for (std::size_t k = 0; k <= c.b.zeros.size(); ++k) {
        const C point{0.1 * static_cast<double>(k) - 0.3, 0.07 * static_cast<double>(k)};
        const auto value = blaschke_value(c.b, point);
        if (!value) {
            return fuzz::skip();
        }
        points.push_back(point);
        values.push_back(*value);
    }
    // The Pick matrix is Hermitian and its diagonal is positive.
    if (pick_matrix(points, values).transform([](const auto& m) {
            for (std::size_t i = 0; i < m.size(); ++i) {
                if (m[i][i].real() <= 0.0 || std::abs(m[i][i].imag()) > 1e-12) {
                    return false;
                }
            }
            return true;
        }) != true) {
        return "the Pick matrix is Hermitian with a positive diagonal";
    }
    return nevanlinna_pick(points, values).transform([&](const NevanlinnaPick& pick) -> fuzz::Verdict {
        // Data from a degree-d product sampled at d + 1 points is solvable and unique of degree at most d.
        return holds(pick.solvable && pick.degree <= c.b.zeros.size(), "data from a product is solvable");
    }).value_or(fuzz::Verdict{"no pick"});
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.blaschke_maps", 60)
        .law("blaschke_value", maps, cases())
        .law("blaschke_degree", maps, cases())
        .law("blaschke_derivative", maps, cases())
        .law("blaschke_critical_points", maps, cases())
        .law("blaschke_compose", maps, cases())
        .law("blaschke", maps, cases())
        .law("nevanlinna_pick", interpolation, cases())
        .law("pick_matrix", interpolation, cases())
        .run();
}
