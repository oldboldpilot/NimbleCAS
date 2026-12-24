// Periodic problems, tensor products, sphere and disk bases, elements and filters of
// nimblecas.collocation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.collocation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.quadrature;
import nimblecas.eigensolve;
import nimblecas.fft;

namespace nimblecas {
namespace {

constexpr std::size_t kMaxModes = std::size_t{1} << 20;

auto finite_value(ComplexDouble z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto finite_all(std::span<const ComplexDouble> v) -> bool { return std::ranges::all_of(v, finite_value); }

// The wavenumber of position k in fft order; the Nyquist position of an even n is -n/2.
auto wavenumber(std::size_t k, std::size_t n) -> std::ptrdiff_t {
    return 2 * k < n ? static_cast<std::ptrdiff_t>(k)
                     : static_cast<std::ptrdiff_t>(k) - static_cast<std::ptrdiff_t>(n);
}

// Values at x_j = 2 pi j / n from coefficients, and back.
auto to_values(std::span<const ComplexDouble> c) -> Result<ComplexVector> {
    auto v = ifft(c);
    if (v) {
        for (ComplexDouble& z : *v) {
            z *= static_cast<double>(c.size());
        }
    }
    return v;
}
auto to_modes(std::span<const ComplexDouble> v) -> Result<ComplexVector> {
    auto c = fft(v);
    if (c) {
        for (ComplexDouble& z : *c) {
            z /= static_cast<double>(v.size());
        }
    }
    return c;
}

}  // namespace

auto dealiased_product(std::span<const ComplexDouble> u, std::span<const ComplexDouble> v, Dealias rule)
    -> Result<ComplexVector> {
    const std::size_t n = u.size();
    if (n == 0 || n > kMaxModes || v.size() != n || !finite_all(u) || !finite_all(v)) {
        return make_error<ComplexVector>(MathError::domain_error);
    }
    const std::size_t grid = rule == Dealias::three_halves ? n + n / 2 + 1 : n;
    // The largest wavenumber kept.
    const auto kept = static_cast<std::ptrdiff_t>(rule == Dealias::none          ? n
                                                  : rule == Dealias::two_thirds ? (n - 1) / 3
                                                                                : (n - 1) / 2);
    const auto spread = [&](std::span<const ComplexDouble> c) {
        ComplexVector out(grid);
        for (std::size_t k = 0; k < n; ++k) {
            const std::ptrdiff_t w = wavenumber(k, n);
            if (rule == Dealias::none || std::abs(w) <= kept) {
                out.at(grid == n ? k : static_cast<std::size_t>(w < 0 ? w + static_cast<std::ptrdiff_t>(grid) : w)) =
                    c[k];
            }
        }
        return out;
    };
    return zip_results(to_values(spread(u)), to_values(spread(v))).and_then(unpacked([&](auto a, auto b) -> Result<ComplexVector> {
        for (auto&& [x, y] : std::views::zip(a, b)) {
            x *= y;
        }
        return to_modes(a).and_then([&](const auto& c) -> Result<ComplexVector> {
            ComplexVector out(n);
            for (std::size_t k = 0; k < n; ++k) {
                const std::ptrdiff_t w = wavenumber(k, n);
                if (rule == Dealias::none) {
                    out[k] = c[k];
                } else if (std::abs(w) <= kept) {
                    out[k] = c.at(static_cast<std::size_t>(w < 0 ? w + static_cast<std::ptrdiff_t>(grid) : w));
                }
            }
            return finite_all(out) ? Result<ComplexVector>{std::move(out)} : make_error<ComplexVector>(MathError::overflow);
        });
    }));
}

auto phi_functions(ComplexDouble z) -> Result<std::array<ComplexDouble, 3>> {
    using Out = std::array<ComplexDouble, 3>;
    if (!finite_value(z)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out{};
    if (std::abs(z) < 1.0) {
        double factorial = 1.0;
        for (std::size_t j = 0; j < 3; ++j) {
            factorial *= static_cast<double>(j + 1);
            // phi_j(z) = sum z^m / (m + j)!, summed from the small end.
            ComplexDouble sum = 0.0;
            for (int m = 20; m > 0; --m) {
                sum = (sum + 1.0) * z / static_cast<double>(m + static_cast<int>(j) + 1);
            }
            out.at(j) = (sum + 1.0) / factorial;
        }
        return out;
    }
    out[0] = (std::exp(z) - 1.0) / z;
    out[1] = (out[0] - 1.0) / z;
    out[2] = (out[1] - 0.5) / z;
    return std::ranges::all_of(out, finite_value) ? Result<Out>{out} : make_error<Out>(MathError::overflow);
}

auto integrate_stiff(std::span<const ComplexDouble> linear, const Nonlinearity& nonlinear,
                     std::span<const ComplexDouble> initial, double dt, std::size_t steps, TimeScheme scheme)
    -> Result<ComplexVector> {
    const std::size_t n = initial.size();
    if (n == 0 || n > kMaxModes || linear.size() != n || !finite_all(linear) || !finite_all(initial) ||
        !(dt > 0.0) || !std::isfinite(dt) || steps > 10'000'000) {
        return make_error<ComplexVector>(MathError::domain_error);
    }
    struct Mode {
        ComplexDouble full, half, q, f1, f2, f3;
    };
    std::vector<Mode> modes;
    for (const ComplexDouble l : linear) {
        const ComplexDouble z = l * dt;
        const auto whole = phi_functions(z);
        const auto halved = phi_functions(0.5 * z);
        Mode m{std::exp(z), std::exp(0.5 * z), {}, {}, {}, {}};
        if (!whole || !halved || !finite_value(m.full)) {
            return make_error<ComplexVector>(MathError::overflow);
        }
        const auto [p1, p2, p3] = *whole;
        m.q = 0.5 * dt * (*halved)[0];
        m.f1 = dt * (p1 - 3.0 * p2 + 4.0 * p3);
        m.f2 = dt * 2.0 * (p2 - 2.0 * p3);
        m.f3 = dt * (-p2 + 4.0 * p3);
        modes.push_back(m);
    }
    bool wrong = false;
    const auto apply = [&](const ComplexVector& u) {
        if (!nonlinear) {
            return ComplexVector(n);
        }
        ComplexVector out = nonlinear(u);
        if (out.size() != n || !finite_all(out)) {
            wrong = true;
            out.assign(n, {});
        }
        return out;
    };
    ComplexVector u(initial.begin(), initial.end());
    ComplexVector a(n);
    ComplexVector b(n);
    ComplexVector c(n);
    for (std::size_t step = 0; step < steps; ++step) {
        const ComplexVector nu = apply(u);
        if (scheme == TimeScheme::etdrk4) {
            // Cox and Matthews.
            for (std::size_t k = 0; k < n; ++k) {
                a[k] = modes[k].half * u[k] + modes[k].q * nu[k];
            }
            const ComplexVector na = apply(a);
            for (std::size_t k = 0; k < n; ++k) {
                b[k] = modes[k].half * u[k] + modes[k].q * na[k];
            }
            const ComplexVector nb = apply(b);
            for (std::size_t k = 0; k < n; ++k) {
                c[k] = modes[k].half * a[k] + modes[k].q * (2.0 * nb[k] - nu[k]);
            }
            const ComplexVector nc = apply(c);
            for (std::size_t k = 0; k < n; ++k) {
                u[k] = modes[k].full * u[k] + modes[k].f1 * nu[k] + modes[k].f2 * (na[k] + nb[k]) +
                       modes[k].f3 * nc[k];
            }
        } else {
            // Classical Runge-Kutta in v = exp(-L t) u.
            for (std::size_t k = 0; k < n; ++k) {
                a[k] = modes[k].half * (u[k] + 0.5 * dt * nu[k]);
            }
            const ComplexVector k2 = apply(a);
            for (std::size_t k = 0; k < n; ++k) {
                b[k] = modes[k].half * u[k] + 0.5 * dt * k2[k];
            }
            const ComplexVector k3 = apply(b);
            for (std::size_t k = 0; k < n; ++k) {
                c[k] = modes[k].full * u[k] + dt * modes[k].half * k3[k];
            }
            const ComplexVector k4 = apply(c);
            for (std::size_t k = 0; k < n; ++k) {
                u[k] = modes[k].full * u[k] +
                       dt / 6.0 * (modes[k].full * nu[k] + 2.0 * modes[k].half * (k2[k] + k3[k]) + k4[k]);
            }
        }
        if (wrong) {
            return make_error<ComplexVector>(MathError::domain_error);
        }
        if (!finite_all(u)) {
            return make_error<ComplexVector>(MathError::overflow);
        }
    }
    return u;
}

auto apply_along_axis(const DenseMatrix& d, std::span<const ComplexDouble> values,
                      std::span<const std::size_t> shape, std::size_t axis) -> Result<ComplexVector> {
    std::size_t total = 1;
    for (const std::size_t s : shape) {
        if (s == 0 || s > kMaxModes || total > kMaxModes / s) {
            return make_error<ComplexVector>(MathError::domain_error);
        }
        total *= s;
    }
    if (axis >= shape.size() || total != values.size() || d.cols() != shape[axis] || d.rows() == 0 ||
        total / shape[axis] > kMaxModes / d.rows() || !finite_all(values) || !finite_all(d.entries())) {
        return make_error<ComplexVector>(MathError::domain_error);
    }
    std::size_t inner = 1;
    for (const std::size_t s : shape.subspan(axis + 1)) {
        inner *= s;
    }
    const std::size_t length = shape[axis];
    const std::size_t outer = total / (inner * length);
    ComplexVector out(outer * d.rows() * inner);
    for (std::size_t o = 0; o < outer; ++o) {
        for (std::size_t i = 0; i < d.rows(); ++i) {
            const auto target = std::span(out).subspan((o * d.rows() + i) * inner, inner);
            for (std::size_t j = 0; j < length; ++j) {
                const ComplexDouble c = d(i, j);
                for (auto&& [t, v] : std::views::zip(target, values.subspan((o * length + j) * inner, inner))) {
                    t += c * v;
                }
            }
        }
    }
    return finite_all(out) ? Result<ComplexVector>{std::move(out)} : make_error<ComplexVector>(MathError::overflow);
}

auto helmholtz_box(std::size_t dimension, std::size_t n, double sigma,
                   const std::function<double(std::span<const double>)>& f) -> Result<BoxSolution> {
    if ((dimension != 2 && dimension != 3) || n < 4 || n > (dimension == 2 ? 200U : 40U) ||
        !std::isfinite(sigma) || !f) {
        return make_error<BoxSolution>(MathError::domain_error);
    }
    return jacobi_rule(n, -0.5, -0.5, NodeType::lobatto).and_then([&](const auto& rule) -> Result<BoxSolution> {
        return differentiation_matrix(rule.nodes, 2).and_then([&](const auto& d2) -> Result<BoxSolution> {
            const std::size_t inner = n - 2;
            DenseMatrix a(inner, inner);
            for (std::size_t i = 0; i < inner; ++i) {
                for (std::size_t j = 0; j < inner; ++j) {
                    a(i, j) = -d2(i + 1, j + 1);
                }
            }
            return general_eigen(a).and_then([&](const auto& eigen) -> Result<BoxSolution> {
                DenseMatrix v(inner, inner);
                ComplexVector lambda;
                for (std::size_t j = 0; j < inner; ++j) {
                    lambda.push_back(eigen.pairs[j].value);
                    for (std::size_t i = 0; i < inner; ++i) {
                        v(i, j) = eigen.pairs[j].vector[i];
                    }
                }
                return dense_problem(v).and_then([&](const auto& factored) -> Result<BoxSolution> {
                    DenseMatrix inverse(inner, inner);
                    return try_for_each(std::views::iota(0UZ, inner), [&](std::size_t j) -> Result<void> {
                        ComplexVector unit(inner);
                        unit[j] = 1.0;
                        return factored.solve(0.0, unit).transform([&](const auto& column) {
                            for (std::size_t i = 0; i < inner; ++i) {
                                inverse(i, j) = column[i];
                            }
                        });
                    }).and_then([&]() -> Result<BoxSolution> {
                        const std::vector<std::size_t> shape(dimension, inner);
                        const std::size_t count = dimension == 2 ? inner * inner : inner * inner * inner;
                        // The position of each index along each axis.
                        const auto indices = [dimension](std::size_t flat, std::size_t side) {
                            std::array<std::size_t, 3> at{};
                            for (std::size_t d = dimension; d-- > 0;) {
                                at.at(d) = flat % side;
                                flat /= side;
                            }
                            return at;
                        };
                        ComplexVector values(count);
                        std::vector<double> point(dimension);
                        for (std::size_t q = 0; q < count; ++q) {
                            const auto at = indices(q, inner);
                            for (std::size_t d = 0; d < dimension; ++d) {
                                point[d] = rule.nodes.at(at.at(d) + 1);
                            }
                            values[q] = f(point);
                        }
                        if (!finite_all(values)) {
                            return make_error<BoxSolution>(MathError::domain_error);
                        }
                        const auto along_all = [&](const DenseMatrix& m) -> bool {
                            for (std::size_t axis = 0; axis < dimension; ++axis) {
                                auto next = apply_along_axis(m, values, shape, axis);
                                if (!next) {
                                    return false;
                                }
                                values = std::move(*next);
                            }
                            return true;
                        };
                        if (!along_all(inverse)) {
                            return make_error<BoxSolution>(MathError::overflow);
                        }
                        const double size = std::abs(lambda.front());
                        for (std::size_t q = 0; q < count; ++q) {
                            const auto at = indices(q, inner);
                            ComplexDouble sum = sigma;
                            for (std::size_t d = 0; d < dimension; ++d) {
                                sum += lambda.at(at.at(d));
                            }
                            if (std::abs(sum) <= 1e-12 * size) {
                                return make_error<BoxSolution>(MathError::division_by_zero);
                            }
                            values[q] /= sum;
                        }
                        if (!along_all(v)) {
                            return make_error<BoxSolution>(MathError::overflow);
                        }
                        BoxSolution out{.nodes = rule.nodes, .values = std::vector<double>(dimension == 2 ? n * n : n * n * n, 0.0)};
                        for (std::size_t q = 0; q < count; ++q) {
                            const auto at = indices(q, inner);
                            std::size_t flat = 0;
                            for (std::size_t d = 0; d < dimension; ++d) {
                                flat = flat * n + at.at(d) + 1;
                            }
                            out.values.at(flat) = values[q].real();
                        }
                        return std::move(out);
                    });
                });
            });
        });
    });
}

// --- Sphere and disk ---------------------------------------------------------------------

namespace {

constexpr std::size_t kMaxSphereDegree = 100;
constexpr std::size_t kMaxDiskDegree = 60;

// The orthonormal associated Legendre functions for m >= 0 (with the Condon-Shortley sign):
// Y_l^m = table[l (l+1) / 2 + m] e^{i m phi}.
auto legendre_table(std::size_t degree, double theta) -> std::vector<double> {
    const double x = std::cos(theta);
    const double s = std::sin(theta);
    std::vector<double> t((degree + 1) * (degree + 2) / 2, 0.0);
    const auto at = [&](std::size_t l, std::size_t m) -> double& { return t.at(l * (l + 1) / 2 + m); };
    double diagonal = 0.5 * std::numbers::inv_sqrtpi;
    for (std::size_t m = 0; m <= degree; ++m) {
        const auto mm = static_cast<double>(m);
        if (m > 0) {
            diagonal *= -std::sqrt((2.0 * mm + 1.0) / (2.0 * mm)) * s;
        }
        at(m, m) = diagonal;
        if (m < degree) {
            at(m + 1, m) = std::sqrt(2.0 * mm + 3.0) * x * diagonal;
        }
        for (std::size_t l = m + 2; l <= degree; ++l) {
            const auto ll = static_cast<double>(l);
            const double a = std::sqrt((4.0 * ll * ll - 1.0) / (ll * ll - mm * mm));
            const double b = std::sqrt(((ll - 1.0) * (ll - 1.0) - mm * mm) / (4.0 * (ll - 1.0) * (ll - 1.0) - 1.0));
            at(l, m) = a * (x * at(l - 1, m) - b * at(l - 2, m));
        }
    }
    return t;
}

auto harmonic(const std::vector<double>& table, std::size_t l, std::ptrdiff_t m, double phi) -> ComplexDouble {
    const auto mm = static_cast<std::size_t>(std::abs(m));
    const ComplexDouble y = table.at(l * (l + 1) / 2 + mm) * std::polar(1.0, static_cast<double>(mm) * phi);
    return m >= 0 ? y : (mm % 2 == 0 ? std::conj(y) : -std::conj(y));
}

// R_l^m(r) = r^m P_k^(0,m)(2 r^2 - 1) with k = (l - m) / 2.
auto zernike(std::size_t l, std::size_t m, double r) -> double {
    const std::size_t k = (l - m) / 2;
    const auto p = basis_values({Family::jacobi, 0.0, static_cast<double>(m)}, k + 1, 2.0 * r * r - 1.0);
    return p ? std::pow(r, static_cast<double>(m)) * p->back() : 0.0;
}

// The degree whose coefficient count is `size`.
template <class Count>
auto degree_of(std::size_t size, std::size_t most, const Count& count) -> std::optional<std::size_t> {
    for (std::size_t l = 0; l <= most; ++l) {
        if (count(l) == size) {
            return l;
        }
    }
    return std::nullopt;
}
auto sphere_count(std::size_t l) -> std::size_t { return (l + 1) * (l + 1); }
auto disk_count(std::size_t l) -> std::size_t { return (l + 1) * (l + 2) / 2; }

}  // namespace

auto sphere_grid(std::size_t degree) -> Result<PolarGrid> {
    if (degree > kMaxSphereDegree) {
        return make_error<PolarGrid>(MathError::domain_error);
    }
    return gauss_legendre(degree + 1).and_then([&](const auto& rule) -> Result<PolarGrid> {
        PolarGrid grid{.radial = {}, .weights = {}, .angles = 2 * degree + 1};
        for (std::size_t i = rule.nodes.size(); i-- > 0;) {
            grid.radial.push_back(std::acos(rule.nodes[i]));
            grid.weights.push_back(rule.weights[i]);
        }
        return std::move(grid);
    });
}

auto disk_grid(std::size_t degree) -> Result<PolarGrid> {
    if (degree > kMaxDiskDegree) {
        return make_error<PolarGrid>(MathError::domain_error);
    }
    return gauss_legendre(degree / 2 + 1).and_then([&](auto rule) -> Result<PolarGrid> {
        PolarGrid grid{.radial = {}, .weights = {}, .angles = 2 * degree + 1};
        for (const auto [x, w] : std::views::zip(rule.nodes, rule.weights)) {
            // s = r^2 = (x + 1) / 2 and r dr = ds / 2.
            grid.radial.push_back(std::sqrt(0.5 * (x + 1.0)));
            grid.weights.push_back(0.25 * w);
        }
        return std::move(grid);
    });
}

auto sphere_analysis(std::size_t degree, std::span<const ComplexDouble> values) -> Result<ComplexVector> {
    const auto grid = sphere_grid(degree);
    if (!grid || values.size() != grid->radial.size() * grid->angles || !finite_all(values)) {
        return make_error<ComplexVector>(MathError::domain_error);
    }
    ComplexVector c(sphere_count(degree));
    const double step = 2.0 * std::numbers::pi / static_cast<double>(grid->angles);
    for (std::size_t i = 0; i < grid->radial.size(); ++i) {
        const auto table = legendre_table(degree, grid->radial[i]);
        for (std::size_t j = 0; j < grid->angles; ++j) {
            const ComplexDouble f = values.subspan(i * grid->angles)[j] * grid->weights[i] * step;
            for (std::size_t l = 0; l <= degree; ++l) {
                const auto top = static_cast<std::ptrdiff_t>(l);
                for (std::ptrdiff_t m = -top; m <= top; ++m) {
                    c.at(static_cast<std::size_t>(static_cast<std::ptrdiff_t>(l * (l + 1)) + m)) +=
                        f * std::conj(harmonic(table, l, m, step * static_cast<double>(j)));
                }
            }
        }
    }
    return finite_all(c) ? Result<ComplexVector>{std::move(c)} : make_error<ComplexVector>(MathError::overflow);
}

auto sphere_synthesis(std::span<const ComplexDouble> coefficients, double theta, double phi)
    -> Result<ComplexDouble> {
    const auto degree = degree_of(coefficients.size(), kMaxSphereDegree, sphere_count);
    if (!degree || !finite_all(coefficients) || !(theta >= 0.0 && theta <= std::numbers::pi) ||
        !std::isfinite(phi)) {
        return make_error<ComplexDouble>(MathError::domain_error);
    }
    const auto table = legendre_table(*degree, theta);
    ComplexDouble sum{};
    std::size_t index = 0;
    for (std::size_t l = 0; l <= *degree; ++l) {
        const auto top = static_cast<std::ptrdiff_t>(l);
        for (std::ptrdiff_t m = -top; m <= top; ++m, ++index) {
            sum += coefficients[index] * harmonic(table, l, m, phi);
        }
    }
    return finite_value(sum) ? Result<ComplexDouble>{sum} : make_error<ComplexDouble>(MathError::overflow);
}

auto disk_analysis(std::size_t degree, std::span<const ComplexDouble> values) -> Result<ComplexVector> {
    const auto grid = disk_grid(degree);
    if (!grid || values.size() != grid->radial.size() * grid->angles || !finite_all(values)) {
        return make_error<ComplexVector>(MathError::domain_error);
    }
    ComplexVector c(disk_count(degree));
    const double step = 2.0 * std::numbers::pi / static_cast<double>(grid->angles);
    std::size_t index = 0;
    for (std::size_t l = 0; l <= degree; ++l) {
        for (std::size_t q = 0; q <= l; ++q, ++index) {
            const std::ptrdiff_t m = 2 * static_cast<std::ptrdiff_t>(q) - static_cast<std::ptrdiff_t>(l);
            for (std::size_t i = 0; i < grid->radial.size(); ++i) {
                const double r = zernike(l, static_cast<std::size_t>(std::abs(m)), grid->radial[i]) *
                                 grid->weights[i] * step * static_cast<double>(l + 1) / std::numbers::pi;
                for (std::size_t j = 0; j < grid->angles; ++j) {
                    c[index] += values.subspan(i * grid->angles)[j] * r *
                                std::polar(1.0, -static_cast<double>(m) * step * static_cast<double>(j));
                }
            }
        }
    }
    return finite_all(c) ? Result<ComplexVector>{std::move(c)} : make_error<ComplexVector>(MathError::overflow);
}

auto disk_synthesis(std::span<const ComplexDouble> coefficients, double r, double phi) -> Result<ComplexDouble> {
    const auto degree = degree_of(coefficients.size(), kMaxDiskDegree, disk_count);
    if (!degree || !finite_all(coefficients) || !(r >= 0.0 && r <= 1.0) || !std::isfinite(phi)) {
        return make_error<ComplexDouble>(MathError::domain_error);
    }
    ComplexDouble sum{};
    std::size_t index = 0;
    for (std::size_t l = 0; l <= *degree; ++l) {
        for (std::size_t q = 0; q <= l; ++q, ++index) {
            const std::ptrdiff_t m = 2 * static_cast<std::ptrdiff_t>(q) - static_cast<std::ptrdiff_t>(l);
            sum += coefficients[index] * zernike(l, static_cast<std::size_t>(std::abs(m)), r) *
                   std::polar(1.0, static_cast<double>(m) * phi);
        }
    }
    return finite_value(sum) ? Result<ComplexDouble>{sum} : make_error<ComplexDouble>(MathError::overflow);
}

// --- Spectral elements -----------------------------------------------------------------------

auto spectral_elements(const std::function<double(double)>& p, const std::function<double(double)>& q,
                       const std::function<double(double)>& f, std::span<const double> mesh,
                       std::span<const std::size_t> degrees, EndCondition left, EndCondition right)
    -> Result<ElementSolution> {
    using Out = ElementSolution;
    const auto end_ok = [](const EndCondition& e) { return std::isfinite(e.value) && std::isfinite(e.robin); };
    if (!p || !q || !f || mesh.size() < 2 || degrees.size() != mesh.size() - 1 || !end_ok(left) ||
        !end_ok(right) || !std::isfinite(mesh.back() - mesh.front()) ||
        std::ranges::adjacent_find(mesh, [](double a, double b) { return !(a < b); }) != mesh.end() ||
        !std::ranges::all_of(degrees, [](std::size_t d) { return d >= 1 && d <= 40; }) || degrees.size() > 2000) {
        return make_error<Out>(MathError::domain_error);
    }
    std::size_t size = 1;
    for (const std::size_t d : degrees) {
        size += d;
    }
    if (size > kMaxDenseSize) {
        return make_error<Out>(MathError::domain_error);
    }
    DenseMatrix stiffness(size, size);
    ComplexVector load(size);
    Out out{.mesh = {mesh.begin(), mesh.end()}, .nodes = {}, .values = {}};
    bool reaction = false;
    std::size_t first = 0;
    for (std::size_t e = 0; e < degrees.size(); ++e) {
        const std::size_t degree = degrees[e];
        const auto nodes = jacobi_rule(degree + 1, 0.0, 0.0, NodeType::lobatto);
        const auto points = gauss_legendre(degree + 4);
        if (!nodes || !points) {
            return make_error<Out>(MathError::domain_error);
        }
        const auto weights = barycentric_weights(nodes->nodes);
        const auto d = differentiation_matrix(nodes->nodes);
        if (!weights || !d) {
            return make_error<Out>(MathError::domain_error);
        }
        const double a = mesh[e];
        const double h = mesh.subspan(e + 1).front() - a;
        for (const auto [t, w] : std::views::zip(points->nodes, points->weights)) {
            // The Lagrange polynomials and their derivatives at t.
            std::vector<double> value(degree + 1);
            std::vector<double> slope(degree + 1, 0.0);
            double bottom = 0.0;
            const auto hit = std::ranges::find(nodes->nodes, t);
            for (std::size_t j = 0; j <= degree; ++j) {
                value[j] = hit == nodes->nodes.end() ? (*weights)[j] / (t - nodes->nodes[j])
                                                     : (nodes->nodes[j] == t ? 1.0 : 0.0);
                bottom += value[j];
            }
            for (double& v : value) {
                v /= bottom;
            }
            for (std::size_t i = 0; i <= degree; ++i) {
                for (std::size_t j = 0; j <= degree; ++j) {
                    slope[j] += value[i] * d->operator()(i, j).real() * 2.0 / h;
                }
            }
            const double x = a + 0.5 * h * (t + 1.0);
            const double pv = p(x);
            const double qv = q(x);
            const double fv = f(x);
            if (!std::isfinite(pv) || !std::isfinite(qv) || !std::isfinite(fv)) {
                return make_error<Out>(MathError::domain_error);
            }
            reaction = reaction || qv != 0.0;
            const double measure = 0.5 * h * w;
            for (std::size_t i = 0; i <= degree; ++i) {
                load.at(first + i) += measure * fv * value[i];
                for (std::size_t j = 0; j <= degree; ++j) {
                    stiffness(first + i, first + j) += measure * (pv * slope[i] * slope[j] + qv * value[i] * value[j]);
                }
            }
        }
        out.nodes.emplace_back();
        for (const double t : nodes->nodes) {
            out.nodes.back().push_back(t == 1.0 ? mesh.subspan(e + 1).front() : a + 0.5 * h * (t + 1.0));
        }
        first += degree;
    }
    const auto impose = [&](std::size_t row, const EndCondition& c) {
        if (c.dirichlet) {
            std::ranges::fill(stiffness.row(row), ComplexDouble{});
            stiffness(row, row) = 1.0;
            load[row] = c.value;
        } else {
            stiffness(row, row) += c.robin;
            load[row] += c.value;
        }
    };
    impose(0, left);
    impose(size - 1, right);
    // With nothing to fix the constant, the solution is not unique.
    if (!reaction && !left.dirichlet && !right.dirichlet && left.robin == 0.0 && right.robin == 0.0) {
        return make_error<Out>(MathError::division_by_zero);
    }
    return solve_conditioned(stiffness, load).and_then([&](const auto& solved) -> Result<Out> {
        // Singular to rounding, as at a resonance of a negative q.
        if (!(std::numeric_limits<double>::epsilon() * solved.amplification <= 1e-2)) {
            return make_error<Out>(MathError::division_by_zero);
        }
        const ComplexVector& u = solved.x;
        first = 0;
        for (const std::size_t degree : degrees) {
            out.values.emplace_back();
            for (std::size_t i = 0; i <= degree; ++i) {
                out.values.back().push_back(u.at(first + i).real());
            }
            first += degree;
        }
        return std::move(out);
    });
}

auto evaluate_elements(const ElementSolution& u, double x) -> Result<double> {
    if (u.mesh.size() < 2 || u.nodes.size() != u.mesh.size() - 1 || u.values.size() != u.nodes.size() ||
        !(x >= u.mesh.front() && x <= u.mesh.back())) {
        return make_error<double>(MathError::domain_error);
    }
    const auto after = std::ranges::upper_bound(u.mesh, x);
    const auto e = std::min(static_cast<std::size_t>(after - u.mesh.begin()), u.mesh.size() - 1) - 1;
    return interpolate(u.nodes.at(e), u.values.at(e), x);
}

// --- Filtering and reconstruction ----------------------------------------------------------------

auto exponential_filter(std::span<const double> coefficients, double order, double strength)
    -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (coefficients.empty() || coefficients.size() > kMaxModes || !(order > 0.0) || !std::isfinite(order) ||
        !(strength >= 0.0) || !std::isfinite(strength) ||
        !std::ranges::all_of(coefficients, [](double c) { return std::isfinite(c); })) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    const double last = static_cast<double>(std::max<std::size_t>(coefficients.size() - 1, 1));
    for (std::size_t k = 0; k < coefficients.size(); ++k) {
        out.push_back(coefficients[k] * std::exp(-strength * std::pow(static_cast<double>(k) / last, order)));
    }
    return out;
}

auto gegenbauer_reconstruct(const std::function<double(double)>& approximation, double a, double b,
                            double lambda, std::size_t m, double x) -> Result<double> {
    if (!approximation || !std::isfinite(b - a) || !(a < b) || !(lambda > 0.0 && lambda <= 50.0) || m > 100 ||
        !(x >= a && x <= b)) {
        return make_error<double>(MathError::domain_error);
    }
    const Basis basis{Family::gegenbauer, lambda};
    return basis_values(basis, m + 1, std::clamp((2.0 * x - a - b) / (b - a), -1.0, 1.0)).and_then([&](const auto& at) -> Result<double> {
        // The approximation may oscillate far faster than m suggests, so the rule is doubled until
        // two of them agree.
        std::optional<double> previous;
        std::size_t points = 250;
        std::optional<Result<double>> decided;
        return try_repeat([&] { return !decided && points <= kMaxCollocationPoints; }, [&]() -> Result<void> {
            return jacobi_rule(points, lambda - 0.5, lambda - 0.5).and_then([&](auto rule) -> Result<void> {
                std::vector<double> top(m + 1, 0.0);
                std::vector<double> bottom(m + 1, 0.0);
                return try_for_each(std::views::zip(rule.nodes, rule.weights), [&](const auto entry) -> Result<void> {
                    const auto [t, w] = entry;
                    const auto c = basis_values(basis, m + 1, t);
                    const double f = approximation(0.5 * (a + b) + 0.5 * (b - a) * t);
                    if (!c || !std::isfinite(f)) {
                        return make_error<void>(c ? MathError::domain_error : c.error());
                    }
                    for (std::size_t l = 0; l <= m; ++l) {
                        top[l] += w * f * (*c)[l];
                        bottom[l] += w * (*c)[l] * (*c)[l];
                    }
                    return {};
                }).and_then([&]() -> Result<void> {
                    double sum = 0.0;
                    double size = 1.0;
                    for (std::size_t l = 0; l <= m; ++l) {
                        const double term = top[l] / bottom[l] * at[l];
                        sum += term;
                        size = std::max(size, std::abs(term));
                    }
                    if (!std::isfinite(sum)) {
                        return make_error<void>(MathError::overflow);
                    }
                    if (previous && std::abs(sum - *previous) <= 1e-9 * size) {
                        decided = sum;
                        return {};
                    }
                    previous = sum;
                    points *= 2;
                    return {};
                });
            });
        }).and_then([&]() -> Result<double> {
            if (decided) {
                return *std::move(decided);
            }
            return make_error<double>(MathError::not_converged);
        });
    });
}

}  // namespace nimblecas
