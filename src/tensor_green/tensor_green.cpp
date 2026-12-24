// NimbleCAS Green tensors.
// @author Olumuyiwa Oluwasanmi

module nimblecas.tensor_green;

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.linear_systems;
import nimblecas.matrix_functions;
import nimblecas.railway;
import nimblecas.special;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }
auto dot(Vector a, Vector b) -> double { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); }
auto length(Vector a) -> double { return std::sqrt(dot(a, a)); }
auto good_point(Vector x) -> bool { return x.size() >= 2 && x.size() <= 98 && std::isfinite(length(x)) && length(x) > 0.0; }
auto good_solid(const ElasticSolid& s) -> bool { return s.shear > 0.0 && std::isfinite(s.shear) && s.poisson > -1.0 && s.poisson <= 0.5; }

// f(i, j) in an n by n matrix.
template <class F>
auto tensor(std::size_t n, const F& f) -> Result<RealMatrix> {
    RealMatrix m(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            m.set(i, j, f(i, j));
        }
    }
    return require(m.finite(), MathError::overflow).transform([&] { return m; });
}
template <class F>
auto complex_tensor(std::size_t n, const F& f) -> Result<ZMatrix> {
    ZMatrix m(n, n);
    for (const std::size_t i : indices(n)) {
        for (const std::size_t j : indices(n)) {
            m(i, j) = f(i, j);
        }
    }
    return require(m.finite(), MathError::overflow).transform([&] { return m; });
}
auto same(std::size_t i, std::size_t j) -> double { return i == j ? 1.0 : 0.0; }

// (F I + part Hessian(B)) / shear, with -Delta F = delta and Delta^2 B = delta. The Hessian of a kernel K_n is -2 pi K_(n+2) I + 4 pi^2 K_(n+4) x x.
auto static_tensor(double shear, double part, Vector x) -> Result<RealMatrix> {
    const int n = static_cast<int>(x.size());
    const double r = length(x);
    return zip_results(laplace_free(n, r), biharmonic_free(n + 2, r), biharmonic_free(n + 4, r)).and_then(unpacked([&](double f, double b2, double b4) {
        const double diagonal = (f - 2.0 * kPi * part * b2) / shear;
        const double along = 4.0 * kPi * kPi * part * b4 / shear;
        return tensor(x.size(), [&](std::size_t i, std::size_t j) { return same(i, j) * diagonal + along * x[i] * x[j]; });
    }));
}
// (E_s I + Hessian(E_s - E_p) / difference) / shear for two kernels of -Delta + sigma.
auto harmonic_tensor(double shear, Z s, Z p, Z difference, Vector x) -> Result<ZMatrix> {
    const int n = static_cast<int>(x.size());
    const double r = length(x);
    const auto both = [&](int dimension) { return zip_results(helmholtz_free(dimension, s, r), helmholtz_free(dimension, p, r)).transform(unpacked([&](Z a, Z b) { return (a - b) / difference; })); };
    return zip_results(helmholtz_free(n, s, r), both(n + 2), both(n + 4)).and_then(unpacked([&](Z e, Z d2, Z d4) {
        const Z diagonal = (e - 2.0 * kPi * d2) / shear;
        const Z along = 4.0 * kPi * kPi * d4 / shear;
        return complex_tensor(x.size(), [&](std::size_t i, std::size_t j) { return same(i, j) * diagonal + along * x[i] * x[j]; });
    }));
}

// ((1 - exp(-k s)) / (k s)) and its derivative in s.
auto wake(double k, double s) -> std::pair<double, double> {
    const double q = k * s;
    if (q < 1e-3) {
        return {1.0 - q / 2.0 + q * q / 6.0 - q * q * q / 24.0, k * (-0.5 + q / 3.0 - q * q / 8.0 + q * q * q / 30.0)};
    }
    const double part = -std::expm1(-q) / q;
    return {part, (std::exp(-q) - part) / s};
}

auto oseen_in_space(double viscosity, double k, Vector direction, Vector x) -> Result<RealMatrix> {
    const double r = length(x);
    // r - x . e without cancellation in the wake.
    const double along = dot(x, direction);
    const double across = std::max(0.0, std::ranges::fold_left(indices(3), 0.0, [&](double s, std::size_t i) {
        const double part = x[i] - along * direction[i];
        return s + part * part;
    }));
    const double s = along > 0.0 ? across / (r + along) : r - along;
    const auto [first, second] = wake(k, s);
    // (I Laplacian - Hessian) of a function of s, whose gradient is x / r - e.
    const double laplacian = second * 2.0 * s / r + 2.0 * first / r;
    return tensor(3, [&](std::size_t i, std::size_t j) {
        const double si = x[i] / r - direction[i];
        const double sj = x[j] / r - direction[j];
        const double hessian = second * si * sj + first * (same(i, j) - x[i] * x[j] / (r * r)) / r;
        return (same(i, j) * laplacian - hessian) / (8.0 * kPi * viscosity);
    });
}
auto oseen_in_plane(double viscosity, double k, Vector direction, Vector x) -> Result<RealMatrix> {
    const double r = length(x);
    const double along = dot(x, direction);
    // a = exp(k x_e) K_0(k r) / (2 pi), and the gradient of (F - a) / (2 k), F = -log(r) / (2 pi).
    return zip_results(bessel_k(0.0, k * r), bessel_k(1.0, k * r)).and_then(unpacked([&](double k0, double k1) {
        const double scale = std::exp(k * along) / (2.0 * kPi);
        const double a = scale * k0;
        const auto slope = [&](std::size_t i) { return (-x[i] / (2.0 * kPi * r * r) - scale * k * (direction[i] * k0 - x[i] / r * k1)) / (2.0 * k); };
        const std::array across{-direction.back(), direction.front()};
        const double ee = a + slope(0) * direction.front() + slope(1) * direction.back();
        const double en = slope(0) * across.front() + slope(1) * across.back();
        const double nn = a - ee;
        return tensor(2, [&](std::size_t i, std::size_t j) { return (ee * direction[i] * direction[j] + en * (direction[i] * across[j] + across[i] * direction[j]) + nn * across[i] * across[j]) / viscosity; });
    }));
}

}  // namespace

auto kelvin_tensor(const ElasticSolid& solid, Vector x) -> Result<RealMatrix> {
    return require(good_point(x) && good_solid(solid)).and_then([&] { return static_tensor(solid.shear, 1.0 / (2.0 * (1.0 - solid.poisson)), x); });
}
auto stokes_tensor(double viscosity, Vector x) -> Result<RealMatrix> {
    return require(good_point(x) && viscosity > 0.0 && std::isfinite(viscosity)).and_then([&] { return static_tensor(viscosity, 1.0, x); });
}
auto stokes_pressure(Vector x) -> Result<std::vector<double>> {
    return require(good_point(x)).and_then([&] { return laplace_free(static_cast<int>(x.size()) + 2, length(x)); }).transform([&](double f) { return x | std::views::transform([&](double v) { return 2.0 * kPi * v * f; }) | std::ranges::to<std::vector<double>>(); });
}

auto traction_tensor(double poisson, Vector x, Vector normal) -> Result<RealMatrix> {
    return require(good_point(x) && x.size() <= 3 && normal.size() == x.size() && poisson > -1.0 && poisson <= 0.5 && std::abs(length(normal) - 1.0) < 1e-9).and_then([&] {
        const double n = static_cast<double>(x.size());
        const double r = length(x);
        const double facing = dot(x, normal) / r;
        const double factor = -1.0 / (4.0 * kPi * (n - 1.0) * (1.0 - poisson) * std::pow(r, n - 1.0));
        const double open = 1.0 - 2.0 * poisson;
        return tensor(x.size(), [&](std::size_t i, std::size_t j) {
            const double xi = x[i] / r;
            const double xj = x[j] / r;
            return factor * (facing * (open * same(i, j) + n * xi * xj) + open * (xi * normal[j] - xj * normal[i]));
        });
    });
}

auto elastic_wave_tensor(const ElasticSolid& solid, double density, double frequency, Vector x) -> Result<ZMatrix> {
    return require(good_point(x) && good_solid(solid) && density > 0.0 && frequency > 0.0 && std::isfinite(density) && std::isfinite(frequency)).and_then([&] {
        // The squares of the wave numbers of shear and of pressure; the second is 0 for an incompressible solid.
        const double s = density * frequency * frequency / solid.shear;
        const double p = s * (1.0 - 2.0 * solid.poisson) / (2.0 * (1.0 - solid.poisson));
        return harmonic_tensor(solid.shear, -s, -p, s, x);
    });
}

auto brinkman_tensor(double viscosity, Z drag, Vector x) -> Result<ZMatrix> {
    return require(good_point(x) && viscosity > 0.0 && std::isfinite(viscosity) && drag != 0.0 && std::isfinite(drag.real()) && std::isfinite(drag.imag())).and_then([&] {
        const Z sigma = drag / viscosity;
        return harmonic_tensor(viscosity, sigma, 0.0, -sigma, x);
    });
}

auto oseen_tensor(double viscosity, double density, Vector stream, Vector x) -> Result<RealMatrix> {
    const double speed = length(stream);
    return require(good_point(x) && x.size() <= 3 && stream.size() == x.size() && viscosity > 0.0 && std::isfinite(viscosity) && density > 0.0 && std::isfinite(density) && speed > 0.0 && std::isfinite(speed)).and_then([&] {
        const auto direction = stream | std::views::transform([&](double v) { return v / speed; }) | std::ranges::to<std::vector<double>>();
        const double k = density * speed / (2.0 * viscosity);
        return x.size() == 3 ? oseen_in_space(viscosity, k, direction, x) : oseen_in_plane(viscosity, k, direction, x);
    });
}

auto wall_stokes_tensor(double viscosity, Vector x, Vector source) -> Result<RealMatrix> {
    return require(x.size() == 3 && source.size() == 3 && viscosity > 0.0 && std::isfinite(viscosity) && x.back() >= 0.0 && source.back() > 0.0 && std::isfinite(length(x)) && std::isfinite(length(source))).and_then([&] {
        const double h = source.back();
        std::array<double, 3> near{};
        std::array<double, 3> far{};
        for (const std::size_t i : indices(3)) {
            near[i] = x[i] - source[i];
            far[i] = x[i] - source[i];
        }
        far.back() = x.back() + h;
        const double r = length(near);
        const double big = length(far);
        const double cube = big * big * big;
        const double fifth = cube * big * big;
        return require(r > 0.0).and_then([&] {
            return tensor(3, [&](std::size_t i, std::size_t j) {
                // The derivative in the direction k of h R_i / R^3 - (delta_i3 / R + R_i R_3 / R^3), taken for k = j with its sign.
                const double z = far.back();
                const double i3 = same(i, 2);
                const double j3 = same(j, 2);
                const double dipole = h * (same(i, j) / cube - 3.0 * far[i] * far[j] / fifth);
                const double doublet = -i3 * far[j] / cube + (same(i, j) * z + far[i] * j3) / cube - 3.0 * far[i] * z * far[j] / fifth;
                const double image = 2.0 * h * (j == 2 ? -1.0 : 1.0) * (dipole - doublet);
                return (same(i, j) / r + near[i] * near[j] / (r * r * r) - same(i, j) / big - far[i] * far[j] / cube + image) / (8.0 * kPi * viscosity);
            });
        });
    });
}

auto surface_load_tensor(const ElasticSolid& solid, Vector x) -> Result<RealMatrix> {
    return require(x.size() == 3 && good_point(x) && good_solid(solid) && x.back() >= 0.0).and_then([&] {
        const double r = length(x);
        const double z = x.back();
        const double cube = r * r * r;
        const double open = 1.0 - 2.0 * solid.poisson;
        const double deep = r + z;
        return tensor(3, [&](std::size_t i, std::size_t j) {
            const double common = x[i] * x[j] / cube;
            double rest = 0.0;
            if (i < 2 && j < 2) {
                rest = same(i, j) / r + open * (same(i, j) / deep - x[i] * x[j] / (r * deep * deep));
            } else if (i == 2 && j == 2) {
                rest = 2.0 * (1.0 - solid.poisson) / r;
            } else {
                const std::size_t flat = std::min(i, j);
                rest = (j == 2 ? -open : open) * x[flat] / (r * deep);
            }
            return (common + rest) / (4.0 * kPi * solid.shear);
        });
    });
}


namespace {

// Melan: the kernel of the plane, the same at the mirror image with other numbers, and what the depths c of the force and z of the point add.
auto half_plane(double poisson, double across, double z, double c) -> std::array<std::array<double, 2>, 2> {
    const double a = 3.0 - 4.0 * poisson;
    const double b = 8.0 * (1.0 - poisson) * (1.0 - poisson) - a;
    const double k = 4.0 * (1.0 - poisson) * (1.0 - 2.0 * poisson);
    const double down = z - c;
    const double mirrored = z + c;
    const double near = down * down + across * across;
    const double far = mirrored * mirrored + across * across;
    const double logs = -a * std::log(near) / 2.0 - b * std::log(far) / 2.0;
    const double both = 2.0 * c * z;
    const double mixed = across * down * (1.0 / near + a / far);
    const double turning = k * std::atan2(across, mirrored);
    const double deep = 2.0 * both * mirrored * across / (far * far);
    return {{{logs + across * across / near + (a * across * across + both) / far - 2.0 * both * across * across / (far * far), mixed + deep - turning},
             {mixed - deep + turning, logs + down * down / near + (a * mirrored * mirrored - both) / far + 2.0 * both * mirrored * mirrored / (far * far)}}};
}
// Mindlin, with the two horizontal directions first.
auto half_space(double poisson, double x, double y, double z, double c) -> std::array<std::array<double, 3>, 3> {
    const double a = 3.0 - 4.0 * poisson;
    const double k = 4.0 * (1.0 - poisson) * (1.0 - 2.0 * poisson);
    const double down = z - c;
    const double mirrored = z + c;
    const double flat = x * x + y * y;
    const double near = std::sqrt(flat + down * down);
    const double far = std::sqrt(flat + mirrored * mirrored);
    const double near3 = near * near * near;
    const double far3 = far * far * far;
    const double deep = 6.0 * c * z / (far3 * far * far);
    const double sum = far + mirrored;
    const double diagonal = a / near + 1.0 / far + 2.0 * c * z / far3 + k / sum;
    const double plane = 1.0 / near3 + a / far3 - deep - k / (far * sum * sum);
    const double tilted = down / near3 + a * down / far3;
    const double push = tilted - deep * mirrored + k / (far * sum);  // the vertical part for a horizontal force
    const double draw = tilted + deep * mirrored - k / (far * sum);  // and the other way round
    const double sink = a / near + (8.0 * (1.0 - poisson) * (1.0 - poisson) - a) / far + down * down / near3 + (a * mirrored * mirrored - 2.0 * c * z) / far3 + deep * mirrored * mirrored;
    return {{{diagonal + x * x * plane, x * y * plane, x * draw}, {x * y * plane, diagonal + y * y * plane, y * draw}, {x * push, y * push, sink}}};
}

}  // namespace

auto half_space_tensor(const ElasticSolid& solid, Vector x, Vector source) -> Result<RealMatrix> {
    const auto inside = [](Vector p) { return (p.size() == 2 || p.size() == 3) && std::isfinite(length(p)) && p.back() >= 0.0; };
    return require(good_solid(solid) && inside(x) && inside(source) && x.size() == source.size() && !std::ranges::equal(x, source)).and_then([&] {
        const double scale = 1.0 / (kPi * solid.shear * (1.0 - solid.poisson));
        if (x.size() == 2) {
            const auto g = half_plane(solid.poisson, x[0] - source[0], x[1], source[1]);
            return tensor(2, [&](std::size_t i, std::size_t j) { return g[i][j] * scale / 8.0; });
        }
        const auto g = half_space(solid.poisson, x[0] - source[0], x[1] - source[1], x[2], source[2]);
        return tensor(3, [&](std::size_t i, std::size_t j) { return g[i][j] * scale / 16.0; });
    });
}

}  // namespace nimblecas::green
