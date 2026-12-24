// NimbleCAS Green functions of tight-binding lattices.
// @author Olumuyiwa Oluwasanmi

module nimblecas.lattice_green;

import std;
import nimblecas.core;
import nimblecas.elliptic_integrals;
import nimblecas.railway;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
using Vector = std::array<double, 3>;
constexpr double kPi = std::numbers::pi;
constexpr Z kI{0.0, 1.0};

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto is_finite(Z z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto finite(Z z) -> Result<Z> { return require(is_finite(z), MathError::overflow).transform([&] { return z; }); }
auto padded(std::span<const int> n) -> Vector {
    Vector v{};
    std::ranges::copy(n | std::views::take(3), v.begin());
    return v;
}
auto dot(const Vector& a, const Vector& b) -> double { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); }

// ---- The sum over the zone ----

struct Bond {
    Vector to;
    Z amplitude;
};
struct Zone {
    int dimension;
    double site;
    std::vector<Bond> bonds;
    double width = 0.0;     // the sum of 2 |t|
    double velocity = 0.0;  // of 2 |t| |R|, a bound of the gradient
    double bend = 0.0;      // of 2 |t| |R|^2, a bound of the second derivatives
};
auto zone_of(const TightBinding& l) -> Result<Zone> {
    const auto good = [&](const Hopping& h) {
        return h.to.size() == static_cast<std::size_t>(l.dimension) && is_finite(h.amplitude) && std::ranges::any_of(h.to, [](int c) { return c != 0; }) && std::ranges::all_of(h.to, [](int c) { return c >= -8 && c <= 8; });
    };
    // R and -R are the same bond.
    std::vector<std::vector<int>> seen;
    for (const Hopping& h : l.hoppings) {
        std::vector<int> back = h.to;
        std::ranges::for_each(back, [](int& c) { c = -c; });
        seen.push_back(std::max(h.to, back));
    }
    std::ranges::sort(seen);
    return require(l.dimension >= 1 && l.dimension <= 3 && std::isfinite(l.site) && !l.hoppings.empty() && l.hoppings.size() <= 32 && std::ranges::all_of(l.hoppings, good) && std::ranges::adjacent_find(seen) == seen.end()).and_then([&]() -> Result<Zone> {
        Zone z{.dimension = l.dimension, .site = l.site, .bonds = {}};
        for (const Hopping& h : l.hoppings) {
            const Vector to = padded(h.to);
            const double length = std::sqrt(dot(to, to));
            z.bonds.push_back({.to = to, .amplitude = h.amplitude});
            z.width += 2.0 * std::abs(h.amplitude);
            z.velocity += 2.0 * std::abs(h.amplitude) * length;
            z.bend += 2.0 * std::abs(h.amplitude) * length * length;
        }
        return require(z.width > 0.0 && std::isfinite(z.bend)).transform([&] { return z; });
    });
}

// The integrand at u - i s grad e(u), with the determinant of the change of variables, for Im E >= 0.
auto integrand(const Zone& zone, Z energy, const Vector& n, const Vector& u, double shift) -> Z {
    Vector gradient{};
    std::array<Vector, 3> second{};
    std::array<Z, 32> phases{};
    for (const auto& [bond, phase] : std::views::zip(zone.bonds, phases)) {
        // e(k) = the sum of t exp(-i k R) and its conjugate
        phase = bond.amplitude * std::polar(1.0, -dot(u, bond.to));
        for (auto&& [g, row, r] : std::views::zip(gradient, second, bond.to)) {
            g += 2.0 * r * phase.imag();
            for (auto&& [entry, q] : std::views::zip(row, bond.to)) {
                entry -= 2.0 * r * q * phase.real();
            }
        }
    }
    Vector moved{};
    std::ranges::transform(gradient, moved.begin(), [&](double g) { return -shift * g; });
    Z e = zone.site;
    for (const auto& [bond, phase] : std::views::zip(zone.bonds, phases)) {
        // exp(-i (u + i v) R) = exp(-i u R) exp(v R)
        const double grow = std::exp(dot(moved, bond.to));
        e += phase * grow + std::conj(phase) / grow;
    }
    const auto entry = [&](std::size_t i, std::size_t j) { return (i == j ? 1.0 : 0.0) - kI * shift * second.at(i).at(j); };
    const Z determinant = entry(0, 0) * (entry(1, 1) * entry(2, 2) - entry(1, 2) * entry(2, 1)) - entry(0, 1) * (entry(1, 0) * entry(2, 2) - entry(1, 2) * entry(2, 0)) + entry(0, 2) * (entry(1, 0) * entry(2, 1) - entry(1, 1) * entry(2, 0));
    return std::polar(std::exp(-dot(moved, n)), dot(u, n)) * determinant / (energy - e);
}
auto zone_sum(const Zone& zone, Z energy, const Vector& n, double shift, int points) -> Z {
    // Half a step away from the points of high symmetry, where the velocity is 0.
    const auto place = [&](int j) { return 2.0 * kPi * (j + 0.5) / points; };
    const int second = zone.dimension >= 2 ? points : 1;
    const int third = zone.dimension >= 3 ? points : 1;
    Z sum;
    for (const int a : std::views::iota(0, points)) {
        Z plane;
        for (const int b : std::views::iota(0, second)) {
            Z row;
            for (const int c : std::views::iota(0, third)) {
                row += integrand(zone, energy, n, {place(a), zone.dimension >= 2 ? place(b) : 0.0, zone.dimension >= 3 ? place(c) : 0.0}, shift);
            }
            plane += row / static_cast<double>(third);
        }
        sum += plane / static_cast<double>(second);
    }
    return sum / static_cast<double>(points);
}
struct Refined {
    Z value;
    double error = std::numeric_limits<double>::infinity();
    int points = 0;
};
auto integrated(const Zone& zone, Z energy, const Vector& n) -> Result<LatticeValue> {
    // Moved by about one half against the bend, and by so little for a far site that exp(i k n) grows by less than exp(3).
    const double far = std::sqrt(dot(n, n));
    const double shift = std::min(0.6 / zone.bend, 3.0 / (zone.velocity * std::max(far, 1.0)));
    const double most = zone.dimension == 1 ? 1 << 20 : zone.dimension == 2 ? 1448 : 128;
    // The scale of a value: 1 over the width of the band, or over the distance from it.
    const double scale = 1.0 / std::max(zone.width, std::abs(energy - zone.site));
    const int start = 16 + 2 * static_cast<int>(std::min(far, 1e6));
    return require(start <= most, MathError::not_converged)
        .and_then([&] {
            const auto refine = [&](const Refined& r) -> Result<Refined> {
                const int next = r.points == 0 ? start : std::min(2 * r.points, static_cast<int>(most));
                const Z value = zone_sum(zone, energy, n, shift, next);
                return Refined{.value = value, .error = r.points == 0 ? std::numeric_limits<double>::infinity() : std::abs(value - r.value), .points = next};
            };
            // Twice the points square the error, so what is left is far below the difference.
            return try_while(Refined{}, [&](const Refined& r) { return !(r.error <= 1e-9 * scale) && r.points < most; }, refine);
        })
        .and_then([&](const Refined& r) { return require(is_finite(r.value) && r.error <= 1e-6 * scale, MathError::not_converged).transform([&] { return LatticeValue{.value = r.value, .error = r.error}; }); });
}
// For Im E < 0 the conjugate of the value for conj(E) and -n.
auto zone_value(const Zone& zone, Z energy, Vector n) -> Result<LatticeValue> {
    if (energy.imag() >= 0.0) {
        return integrated(zone, energy, n);
    }
    std::ranges::for_each(n, [](double& c) { c = -c; });
    return integrated(zone, std::conj(energy), n).transform([](const LatticeValue& v) { return LatticeValue{.value = std::conj(v.value), .error = v.error}; });
}
auto good_site(int dimension, std::span<const int> n) -> bool { return n.size() == static_cast<std::size_t>(dimension) && std::ranges::all_of(n, [](int c) { return c > -1'000'000 && c < 1'000'000; }); }

// 1 / sqrt(z^2 - 4 t^2) that falls like 1 / z, from above for real z.
auto chain_root(Z z, double t) -> Z {
    const double edge = 2.0 * std::abs(t);
    if (z.imag() == 0.0 && std::abs(z.real()) < edge) {
        return kI * std::sqrt((edge - z.real()) * (edge + z.real()));
    }
    return std::sqrt(z - edge) * std::sqrt(z + edge);
}
// K(m) where m comes to a real number above 1 from below the axis or from above.
auto elliptic_beside(Z m, bool below) -> Result<Z> {
    if (m.imag() != 0.0 || m.real() <= 1.0) {
        return complex_elliptic_k(m);
    }
    const double x = m.real();
    return zip_results(complex_elliptic_k(1.0 / x), complex_elliptic_k((x - 1.0) / x)).transform(unpacked([&](Z a, Z b) { return (a + (below ? -kI : kI) * b) / std::sqrt(x); }));
}

}  // namespace

auto nearest_neighbours(LatticeKind kind, double amplitude, double site) -> Result<TightBinding> {
    using Vectors = std::vector<std::vector<int>>;
    const Vectors to = [&]() -> Vectors {
        switch (kind) {
            case LatticeKind::chain: return {{1}};
            case LatticeKind::square: return {{1, 0}, {0, 1}};
            case LatticeKind::triangular: return {{1, 0}, {0, 1}, {1, -1}};
            case LatticeKind::cubic: return {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
            case LatticeKind::body_centered: return {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}};
            case LatticeKind::face_centered: return {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, -1, 0}, {1, 0, -1}, {0, 1, -1}};
        }
        return {};
    }();
    return require(!to.empty() && std::isfinite(amplitude) && amplitude != 0.0 && std::isfinite(site)).transform([&] {
        TightBinding l{.dimension = static_cast<int>(to.front().size()), .site = site, .hoppings = {}};
        for (const auto& r : to) {
            l.hoppings.push_back({.to = r, .amplitude = amplitude});
        }
        return l;
    });
}
auto lattice_energy(const TightBinding& lattice, std::span<const double> k) -> Result<double> {
    return zone_of(lattice).and_then([&](const Zone& zone) {
        return require(k.size() == static_cast<std::size_t>(lattice.dimension) && std::ranges::all_of(k, [](double c) { return std::isfinite(c); })).transform([&] {
            Vector u{};
            std::ranges::copy(k, u.begin());
            return std::ranges::fold_left(zone.bonds, zone.site, [&](double e, const Bond& b) { return e + 2.0 * (b.amplitude * std::polar(1.0, -dot(u, b.to))).real(); });
        });
    });
}
auto lattice_green(const TightBinding& lattice, Z energy, std::span<const int> n) -> Result<LatticeValue> {
    return zone_of(lattice).and_then([&](const Zone& zone) { return require(is_finite(energy) && good_site(lattice.dimension, n)).and_then([&] { return zone_value(zone, energy, padded(n)); }); });
}
auto lattice_density_of_states(const TightBinding& lattice, double energy) -> Result<double> {
    const std::vector<int> origin(static_cast<std::size_t>(std::clamp(lattice.dimension, 1, 3)));
    return lattice_green(lattice, energy, origin).transform([](const LatticeValue& g) { return std::max(0.0, -g.value.imag() / kPi); });
}

auto onsite_green(LatticeKind kind, double amplitude, double site, Z energy) -> Result<Z> {
    const Z z = energy - site;
    const double t = std::abs(amplitude);
    if (z.imag() < 0.0) {
        return onsite_green(kind, amplitude, site, std::conj(energy)).transform([](Z g) { return std::conj(g); });
    }
    return require(is_finite(energy) && std::isfinite(amplitude) && t > 0.0 && std::isfinite(site)).and_then([&]() -> Result<Z> {
        const bool real = z.imag() == 0.0;
        // For real z from above, m = (c t / z)^2 comes from below the axis where z > 0.
        const bool below = z.real() > 0.0;
        switch (kind) {
            case LatticeKind::chain: {
                const Z root = chain_root(z, t);
                return require(root != 0.0).transform([&] { return 1.0 / root; });
            }
            case LatticeKind::square: {
                const Z ratio = 4.0 * t / z;
                return require(z != 0.0 && !(real && std::abs(z.real()) == 4.0 * t)).and_then([&] { return elliptic_beside(ratio * ratio, below); }).transform([&](Z k) { return 2.0 / (kPi * z) * k; });
            }
            case LatticeKind::body_centered: {
                return require(z != 0.0).and_then([&] {
                    // sqrt(1 - (8 t / z)^2) is the square root of the chain over z.
                    const Z m = (1.0 - chain_root(z, 4.0 * t) / z) / 2.0;
                    return complex_elliptic_k(m);
                }).transform([&](Z k) { return 4.0 / (kPi * kPi * z) * k * k; });
            }
            case LatticeKind::cubic: {
                return require(real && std::abs(z.real()) >= 6.0 * t, MathError::not_implemented).and_then([&] {
                    const double w = 6.0 * t / z.real();
                    const double xi = std::sqrt((w * w / 9.0) / (1.0 + std::sqrt(1.0 - w * w / 9.0))) / std::sqrt(1.0 + std::sqrt((1.0 - w) * (1.0 + w)));
                    const double bottom = (1.0 - xi) * (1.0 - xi) * (1.0 - xi) * (1.0 + 3.0 * xi);
                    return complex_elliptic_k(16.0 * xi * xi * xi / bottom).transform([&](Z k) { return (1.0 - 9.0 * std::pow(xi, 4)) / bottom * 4.0 / (kPi * kPi) * k * k / z; });
                });
            }
            case LatticeKind::triangular:
            case LatticeKind::face_centered: return std::unexpected(MathError::not_implemented);
        }
        return std::unexpected(MathError::domain_error);
    }).and_then(finite);
}

auto bipartite_green(int dimension, double amplitude, Z energy, std::span<const int> n, bool same) -> Result<LatticeValue> {
    // H^2 = t^2 (d + 1 + the hopping on a chain, a triangular or a face centered lattice), and G = (E + H) / (E^2 - H^2).
    return require(dimension >= 1 && dimension <= 3 && std::isfinite(amplitude) && amplitude != 0.0 && is_finite(energy) && good_site(dimension, n)).and_then([&] {
        const LatticeKind kind = dimension == 1 ? LatticeKind::chain : dimension == 2 ? LatticeKind::triangular : LatticeKind::face_centered;
        return nearest_neighbours(kind, 1.0).and_then(zone_of);
    }).and_then([&](const Zone& zone) {
        const Z ratio = energy / amplitude;
        // From above the axis E^2 comes from below where Re E < 0: the value there is the conjugate of that for -n.
        const bool turned = energy.imag() == 0.0 && energy.real() < 0.0;
        const Z square = ratio * ratio - static_cast<double>(dimension + 1);
        const auto at = [&](Vector place) {
            if (turned) {
                std::ranges::for_each(place, [](double& c) { c = -c; });
            }
            return zone_value(zone, square, place).transform([&](const LatticeValue& v) { return LatticeValue{.value = turned ? std::conj(v.value) : v.value, .error = v.error}; });
        };
        const Vector cell = padded(n);
        if (same) {
            return at(cell).transform([&](const LatticeValue& v) { return LatticeValue{.value = v.value * ratio / amplitude, .error = v.error * std::abs(ratio / amplitude)}; });
        }
        return try_fold(std::views::iota(0, static_cast<int>(n.size()) + 1), LatticeValue{}, [&](const LatticeValue& sum, int j) {
            // B in the cell 0 is a neighbour of the sites A in the cells 0 and e_j.
            Vector place = cell;
            if (j > 0) {
                place.at(static_cast<std::size_t>(j - 1)) -= 1.0;
            }
            return at(place).transform([&](const LatticeValue& v) { return LatticeValue{.value = sum.value + v.value / amplitude, .error = sum.error + v.error / std::abs(amplitude)}; });
        });
    }).and_then([](const LatticeValue& v) { return require(is_finite(v.value) && std::isfinite(v.error), MathError::overflow).transform([&] { return v; }); });
}

auto recursion_chain(const ApplyMatrix& apply, std::vector<double> start, int steps) -> Result<RecursionChain> {
    const auto inner = [](const std::vector<double>& a, const std::vector<double>& b) { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); };
    const double size = std::sqrt(inner(start, start));
    struct Lanczos {
        RecursionChain chain;
        std::vector<std::vector<double>> vectors;
        double largest = 0.0;
        bool ended = false;
    };
    return require(apply && steps >= 1 && steps <= 1000 && size > 0.0 && std::isfinite(size)).and_then([&] {
        std::ranges::for_each(start, [&](double& v) { v /= size; });
        Lanczos first;
        first.vectors.push_back(std::move(start));
        return try_while(std::move(first), [&](const Lanczos& l) { return !l.ended && std::ssize(l.chain.site) < steps; }, [&](Lanczos l) {
            std::vector<double> next = apply(l.vectors.back());
            const bool good = next.size() == l.vectors.back().size() && std::ranges::all_of(next, [](double v) { return std::isfinite(v); });
            return require(good).transform([&] {
                const double a = inner(next, l.vectors.back());
                l.chain.site.push_back(a);
                l.largest = std::max(l.largest, std::sqrt(inner(next, next)));
                for ([[maybe_unused]] const int pass : {1, 2}) {
                    for (const std::vector<double>& old : l.vectors) {
                        const double part = inner(next, old);
                        for (auto&& [v, o] : std::views::zip(next, old)) {
                            v -= part * o;
                        }
                    }
                }
                const double b = std::sqrt(inner(next, next));
                l.ended = !(b > 1e-12 * l.largest);
                if (!l.ended && std::ssize(l.chain.site) < steps) {
                    l.chain.coupling.push_back(b);
                    std::ranges::for_each(next, [&](double& v) { v /= b; });
                    l.vectors.push_back(std::move(next));
                }
                return std::move(l);
            });
        });
    }).transform([](Lanczos l) { return std::move(l.chain); });
}
auto recursion_green(const RecursionChain& chain, Z energy, bool endless) -> Result<Z> {
    const bool good = !chain.site.empty() && chain.coupling.size() + 1 == chain.site.size() && std::ranges::all_of(chain.site, [](double v) { return std::isfinite(v); }) && std::ranges::all_of(chain.coupling, [](double v) { return std::isfinite(v); });
    if (energy.imag() < 0.0) {
        return recursion_green(chain, std::conj(energy), endless).transform([](Z g) { return std::conj(g); });
    }
    return require(good && is_finite(energy) && !(endless && chain.coupling.empty())).and_then([&] {
        // From the end of the chain: g = 1 / (E - a - b^2 g). The endless one obeys this with g on both sides.
        const Z start = [&]() -> Z {
            if (!endless) {
                return 0.0;
            }
            const double b = chain.coupling.back();
            const Z z = energy - chain.site.back();
            return b == 0.0 ? Z{} : 2.0 / (z + chain_root(z, b));
        }();
        const double tail = endless ? chain.coupling.back() : 0.0;
        // As a quotient: a level of the rest of the chain alone is a pole of its part, and not one of the whole.
        struct Quotient {
            Z top;
            Z bottom;
        };
        const Quotient whole = std::ranges::fold_left(std::views::iota(std::size_t{0}, chain.site.size()) | std::views::reverse, Quotient{start, 1.0}, [&](const Quotient& g, std::size_t k) {
            const double b = k + 1 == chain.site.size() ? tail : chain.coupling.at(k);
            const Z bottom = (energy - chain.site.at(k)) * g.bottom - b * b * g.top;
            const double size = std::max(std::abs(g.bottom), std::abs(bottom));
            return size == 0.0 ? Quotient{} : Quotient{g.bottom / size, bottom / size};
        });
        return require(whole.bottom != 0.0).transform([&] { return whole.top / whole.bottom; });
    }).and_then(finite);
}

}  // namespace nimblecas::green
