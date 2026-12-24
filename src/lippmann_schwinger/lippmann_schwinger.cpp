// NimbleCAS scattering by the equation of Lippmann and Schwinger.
// @author Olumuyiwa Oluwasanmi

module nimblecas.lippmann_schwinger;

import std;
import nimblecas.core;
import nimblecas.collocation;
import nimblecas.eigensolve;
import nimblecas.matrix_functions;
import nimblecas.quadrature;
import nimblecas.railway;
import nimblecas.special;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
using Function = std::function<double(double)>;
constexpr double kPi = std::numbers::pi;
constexpr Z kI{0.0, 1.0};

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto positive(double v) -> bool { return v > 0.0 && std::isfinite(v); }
auto is_finite(Z z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

// ---- Momenta ----

struct MomentumPoint {
    double u = 0.0;
    double weight = 0.0;  // of the integral over u
};
auto mesh_points(const MomentumMesh& mesh, int points, double avoid) -> Result<std::vector<MomentumPoint>> {
    return gauss_legendre(static_cast<std::size_t>(points)).transform([&](const GaussRule& rule) {
        const auto scaled = [&](double scale) {
            std::vector<MomentumPoint> all;
            for (const auto& [x, w] : std::views::zip(rule.nodes, rule.weights)) {
                all.push_back({.u = scale * (1.0 + x) / (1.0 - x), .weight = 2.0 * scale * w / ((1.0 - x) * (1.0 - x))});
            }
            return all;
        };
        auto all = scaled(mesh.scale);
        // A point on the pole would divide by 0.
        const bool hit = std::ranges::any_of(all, [&](const MomentumPoint& q) { return std::abs(q.u - avoid) < 1e-9 * avoid; });
        return hit ? scaled(1.01 * mesh.scale) : all;
    });
}

// The equation on the points and at `pole` = |Re z|, z = sqrt(2 m E) with Im z >= 0. The value at the pole is taken out of the integral and put back in closed form: the integral
// of 1 / (z^2 - u^2) over all u > 0 is -i pi / (2 z).
struct Kernel {
    std::vector<MomentumPoint> points;
    double pole = 0.0;
    std::vector<double> places;  // the momenta of the unknowns: the points, and the pole when it is not 0
    std::vector<Z> factors;      // of V(p, u) T(u) in the integral, for each of them
};
auto kernel_of(double mass, Z energy, const MomentumMesh& mesh, int points) -> Result<Kernel> {
    Z z = std::sqrt(2.0 * mass * energy);
    if (z.imag() < 0.0) {
        z = -z;
    }
    const double pole = std::abs(z.real()) > 1e-14 * std::abs(z) ? std::abs(z.real()) : 0.0;
    return mesh_points(mesh, points, pole).transform([&](std::vector<MomentumPoint> all) {
        Kernel k{.points = std::move(all), .pole = pole, .places = {}, .factors = {}};
        const double front = 4.0 * mass / kPi;
        Z sum;
        for (const MomentumPoint& q : k.points) {
            const Z resolvent = q.weight / (z * z - q.u * q.u);
            k.places.push_back(q.u);
            k.factors.push_back(front * q.u * q.u * resolvent);
            sum += resolvent;
        }
        if (pole > 0.0) {
            k.places.push_back(pole);
            k.factors.push_back(front * pole * pole * (-kI * kPi / (2.0 * z) - sum));
        }
        return k;
    });
}
auto elements(const MomentumPotential& v, const std::vector<double>& places, double q) -> Result<std::vector<double>> {
    return try_transform(places, [&](double p) -> Result<double> {
        const double value = v(p, q);
        return require(std::isfinite(value)).transform([&] { return value; });
    });
}
// The sum over the places of V(p, u) factor(u) t(u).
auto carried(const std::vector<double>& row, const Kernel& k, std::span<const Z> t) -> Z {
    Z sum;
    for (const auto& [value, factor, wave] : std::views::zip(row, k.factors, t)) {
        sum += value * factor * wave;
    }
    return sum;
}
auto solved(const MomentumPotential& v, double mass, Z energy, double p, double q, const MomentumMesh& mesh, int points) -> Result<Z> {
    return kernel_of(mass, energy, mesh, points).and_then([&](const Kernel& k) {
        const std::size_t n = k.places.size();
        return try_transform(k.places, [&](double u) { return elements(v, k.places, u); }).and_then([&](const std::vector<std::vector<double>>& columns) {
            return zip_results(elements(v, k.places, q), elements(v, k.places, p)).and_then(unpacked([&](const std::vector<double>& source, const std::vector<double>& row) {
                ZMatrix a = ZMatrix::identity(n);
                ZMatrix b = ZMatrix::zero(n, 1);
                for (const auto& [j, column] : std::views::enumerate(columns)) {
                    for (const auto& [i, value] : std::views::enumerate(column)) {
                        a(static_cast<std::size_t>(i), static_cast<std::size_t>(j)) -= value * k.factors.at(static_cast<std::size_t>(j));
                    }
                }
                for (const auto& [i, value] : std::views::enumerate(source)) {
                    b(static_cast<std::size_t>(i), 0) = value;
                }
                return dense_solve(a, b).transform([&](const ZMatrix& t) { return v(p, q) + carried(row, k, t.data); });
            }));
        });
    });
}
auto good_mesh(const MomentumMesh& m) -> bool { return m.points >= 8 && m.points <= 256 && m.points % 2 == 0 && positive(m.scale); }

// ---- Quadrature in space ----

auto over_radius(const std::function<Result<double>(double)>& f, double reach, const std::vector<double>& breakpoints) -> Result<double> {
    // An error inside is seen as a value that is no number, which the integrator refuses.
    const auto plain = [&](double r) { return f(r).value_or(std::numeric_limits<double>::quiet_NaN()); };
    return integrate_adaptive(plain, 0.0, reach, {.absolute = 1e-14, .relative = 1e-12, .breakpoints = breakpoints}).transform([](const QuadratureResult& r) { return r.value; });
}
auto good_breakpoints(const std::vector<double>& points, double from, double to) -> bool {
    return std::ranges::all_of(points, [&](double b) { return b > from && b < to; });
}

// ---- The line ----

auto corners(double from, double to, std::vector<double> inner) -> std::vector<double> {
    inner.push_back(from);
    inner.push_back(to);
    std::ranges::sort(inner);
    const auto extra = std::ranges::unique(inner);
    inner.erase(extra.begin(), extra.end());
    return inner;
}
auto good_line(const Function& v, double from, double to, double mass, double k, const std::vector<double>& breakpoints) -> bool {
    return v && std::isfinite(from) && std::isfinite(to) && from < to && positive(mass) && positive(k) && good_breakpoints(breakpoints, from, to);
}

// 16 points of Gauss and Legendre on [-1, 1], and for each the integrals from -1 to it of the polynomials that are 1 at one point and 0 at the others.
struct Panel {
    GaussRule rule;
    DenseMatrix partial;
};
auto panel_rule() -> Result<Panel> {
    return gauss_legendre(16).and_then([](const GaussRule& rule) { return integration_matrix(rule.nodes, -1.0).transform([&](const DenseMatrix& s) { return Panel{.rule = rule, .partial = s}; }); });
}

}  // namespace

auto central_element(const Function& v, int l, double p, double q, double reach, const std::vector<double>& breakpoints) -> Result<double> {
    return require(v && l >= 0 && l <= 1000 && p >= 0.0 && std::isfinite(p) && q >= 0.0 && std::isfinite(q) && positive(reach) && good_breakpoints(breakpoints, 0.0, reach)).and_then([&] {
        return over_radius([&](double r) { return zip_results(sph_bessel_j(l, p * r), sph_bessel_j(l, q * r)).transform(unpacked([&](double a, double b) { return r * r * v(r) * a * b; })); }, reach, breakpoints);
    });
}

auto partial_wave_t(const MomentumPotential& v, double mass, Z energy, double p, double q, const MomentumMesh& mesh) -> Result<MomentumValue> {
    return require(v && positive(mass) && is_finite(energy) && energy != 0.0 && p >= 0.0 && std::isfinite(p) && q >= 0.0 && std::isfinite(q) && good_mesh(mesh)).and_then([&] {
        return zip_results(solved(v, mass, energy, p, q, mesh, mesh.points), solved(v, mass, energy, p, q, mesh, mesh.points + 2 * (mesh.points / 4)));
    }).and_then(unpacked([](Z coarse, Z fine) { return require(is_finite(fine), MathError::overflow).transform([&] { return MomentumValue{.value = fine, .error = std::abs(fine - coarse)}; }); }));
}
auto partial_wave_phase(const MomentumPotential& v, double mass, double k, const MomentumMesh& mesh) -> Result<PhaseShift> {
    return require(positive(k) && positive(mass)).and_then([&] { return partial_wave_t(v, mass, k * k / (2.0 * mass), k, k, mesh); }).transform([&](const MomentumValue& t) {
        // S = 1 + 2 i k f = exp(2 i d)
        return PhaseShift{.value = std::arg(1.0 - 4.0 * kI * mass * k * t.value) / 2.0, .error = 2.0 * mass * k * t.error};
    });
}
auto partial_wave_born(const MomentumPotential& v, double mass, double k, int order, const MomentumMesh& mesh) -> Result<std::vector<Z>> {
    return require(v && positive(mass) && positive(k) && order >= 1 && order <= 100 && good_mesh(mesh)).and_then([&] { return kernel_of(mass, k * k / (2.0 * mass), mesh, mesh.points); }).and_then([&](const Kernel& kernel) {
        return zip_results(try_transform(kernel.places, [&](double p) { return elements(v, kernel.places, p); }), elements(v, kernel.places, k)).and_then(unpacked([&](const std::vector<std::vector<double>>& rows, const std::vector<double>& source) {
            std::vector<Z> wave(source.begin(), source.end());
            // The last place is k itself.
            std::vector<Z> terms{wave.back()};
            for ([[maybe_unused]] const int n : std::views::iota(1, order)) {
                wave = rows | std::views::transform([&](const std::vector<double>& row) { return carried(row, kernel, wave); }) | std::ranges::to<std::vector>();
                terms.push_back(wave.back());
            }
            return require(std::ranges::all_of(terms, is_finite), MathError::overflow).transform([&] { return terms; });
        }));
    });
}

auto born_amplitude(const Function& v, double mass, double q, double reach, const std::vector<double>& breakpoints) -> Result<double> {
    return require(positive(mass)).and_then([&] { return central_element(v, 0, q, 0.0, reach, breakpoints); }).and_then([&](double element) {
        const double f = -2.0 * mass * element;
        return require(std::isfinite(f), MathError::overflow).transform([&] { return f; });
    });
}
auto wave_amplitude(std::span<const double> phase_shifts, double k, double cosine) -> Result<Z> {
    return require(positive(k) && cosine >= -1.0 && cosine <= 1.0 && std::ranges::all_of(phase_shifts, [](double d) { return std::isfinite(d); })).transform([&] {
        Z sum;
        double before = 0.0;
        double now = 1.0;
        for (const auto& [index, d] : std::views::enumerate(phase_shifts)) {
            const double l = static_cast<double>(index);
            sum += (2.0 * l + 1.0) * std::sin(d) * std::polar(1.0, d) * now;
            before = std::exchange(now, ((2.0 * l + 1.0) * cosine * now - l * before) / (l + 1.0));
        }
        return sum / k;
    });
}

auto line_born_terms(const Function& v, double from, double to, double mass, double k, int order, const std::vector<double>& breakpoints) -> Result<std::vector<LineWaves>> {
    return require(good_line(v, from, to, mass, k, breakpoints) && order >= 0 && order <= 100).and_then(panel_rule).and_then([&](const Panel& panel) {
        const std::vector<double> ends = corners(from, to, breakpoints);
        struct Point {
            double x;
            double weight;
            double v;
            Z wave;  // exp(i k x)
        };
        struct Piece {
            double half;
            std::vector<Point> points;
        };
        const double total = (to - from) * k;
        return require(total < 1e5, MathError::not_converged).and_then([&] {
            std::vector<Piece> pieces;
            for (const auto& [low, high] : std::views::zip(ends, ends | std::views::drop(1))) {
                // Two waves for each piece at the most, and at least 16 pieces for the shape of V.
                const int count = std::max(16, 1 + static_cast<int>((high - low) * k / 2.0));
                for (const int i : std::views::iota(0, count)) {
                    const double half = (high - low) / (2.0 * count);
                    Piece piece{.half = half, .points = {}};
                    for (const auto& [node, weight] : std::views::zip(panel.rule.nodes, panel.rule.weights)) {
                        const double x = low + half * (2.0 * i + 1.0 + node);
                        piece.points.push_back({.x = x, .weight = half * weight, .v = v(x), .wave = std::polar(1.0, k * x)});
                    }
                    pieces.push_back(std::move(piece));
                }
            }
            const bool good = std::ranges::all_of(pieces, [](const Piece& p) { return std::ranges::all_of(p.points, [](const Point& q) { return std::isfinite(q.v); }); });
            return require(good).and_then([&] {
                const Z front = -kI * mass / k;
                // The next wave is front times exp(i k x) times the integral of exp(-i k y) V psi up to x, and exp(-i k x) times that of exp(i k y) V psi from x on.
                using Waves = std::vector<std::vector<Z>>;
                struct Step {
                    Waves next;
                    Z right;  // the integrals over all y
                    Z left;
                };
                const auto advanced = [&](const Waves& psi) {
                    Step s;
                    for (const auto& [piece, wave] : std::views::zip(pieces, psi)) {
                        for (const auto& [q, w] : std::views::zip(piece.points, wave)) {
                            s.left += q.weight * q.v * q.wave * w;
                        }
                    }
                    Z before;
                    Z after = s.left;
                    for (const auto& [piece, wave] : std::views::zip(pieces, psi)) {
                        std::vector<Z> out;
                        for (const auto& [i, q] : std::views::enumerate(piece.points)) {
                            Z up;
                            Z down;
                            for (const auto& [j, source, w] : std::views::zip(std::views::iota(std::size_t{0}), piece.points, wave)) {
                                const double part = panel.partial(static_cast<std::size_t>(i), j).real();
                                up += piece.half * part * source.v * std::conj(source.wave) * w;
                                down += piece.half * part * source.v * source.wave * w;
                            }
                            out.push_back(front * (q.wave * (before + up) + std::conj(q.wave) * (after - down)));
                        }
                        for (const auto& [q, w] : std::views::zip(piece.points, wave)) {
                            before += q.weight * q.v * std::conj(q.wave) * w;
                            after -= q.weight * q.v * q.wave * w;
                        }
                        s.next.push_back(std::move(out));
                    }
                    s.right = before;
                    return s;
                };
                Waves from_left;
                Waves from_right;
                for (const Piece& p : pieces) {
                    from_left.push_back(p.points | std::views::transform([](const Point& q) { return q.wave; }) | std::ranges::to<std::vector>());
                    from_right.push_back(p.points | std::views::transform([](const Point& q) { return std::conj(q.wave); }) | std::ranges::to<std::vector>());
                }
                std::vector<LineWaves> terms{{.transmitted = 1.0, .reflected_left = 0.0, .reflected_right = 0.0}};
                for ([[maybe_unused]] const int n : std::views::iota(0, order)) {
                    Step a = advanced(from_left);
                    Step b = advanced(from_right);
                    terms.push_back({.transmitted = front * a.right, .reflected_left = front * a.left, .reflected_right = front * b.right});
                    from_left = std::move(a.next);
                    from_right = std::move(b.next);
                }
                const bool finite = std::ranges::all_of(terms, [](const LineWaves& w) { return is_finite(w.transmitted) && is_finite(w.reflected_left) && is_finite(w.reflected_right); });
                return require(finite, MathError::overflow).transform([&] { return terms; });
            });
        });
    });
}

}  // namespace nimblecas::green
