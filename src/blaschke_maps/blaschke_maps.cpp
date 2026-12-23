// Finite Blaschke products as maps: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.blaschke_maps;

import std;
import nimblecas.core;
import nimblecas.certified_roots;

namespace nimblecas {
namespace {

using C = std::complex<double>;
using Poly = std::vector<C>;

auto finite(C z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

// The single factor (z - a) / (1 - conj(a) z) and its derivative (1 - |a|^2) / (1 - conj(a) z)^2.
auto factor(C a, C z) -> C { return (z - a) / (1.0 - std::conj(a) * z); }
auto factor_derivative(C a, C z) -> C {
    const C denom = 1.0 - std::conj(a) * z;
    return (1.0 - std::norm(a)) / (denom * denom);
}
auto has_pole(C a, C z) -> bool { return std::abs(1.0 - std::conj(a) * z) < 1e-15; }

// Multiply a polynomial by (c0 + c1 z).
auto times_linear(const Poly& p, C c0, C c1) -> Poly {
    Poly out(p.size() + 1, C{0.0, 0.0});
    for (std::size_t i = 0; i < p.size(); ++i) {
        out[i] += p[i] * c0;
        out[i + 1] += p[i] * c1;
    }
    return out;
}

auto add_into(Poly& into, const Poly& other, C scale) -> void {
    if (into.size() < other.size()) {
        into.resize(other.size(), C{0.0, 0.0});
    }
    for (std::size_t i = 0; i < other.size(); ++i) {
        into[i] += scale * other[i];
    }
}

}  // namespace

auto blaschke(std::vector<C> zeros, C rotation) -> Result<FiniteBlaschke> {
    if (!finite(rotation) || std::abs(std::abs(rotation) - 1.0) > 1e-12) {
        return make_error<FiniteBlaschke>(MathError::domain_error);
    }
    if (!std::ranges::all_of(zeros, [](C a) { return finite(a) && std::abs(a) < 1.0 - 1e-15; })) {
        return make_error<FiniteBlaschke>(MathError::domain_error);
    }
    return FiniteBlaschke{std::move(zeros), rotation};
}

auto blaschke_degree(const FiniteBlaschke& b) -> std::size_t { return b.zeros.size(); }

auto blaschke_value(const FiniteBlaschke& b, C z) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    C value = b.rotation;
    for (const C a : b.zeros) {
        if (has_pole(a, z)) {
            return make_error<C>(MathError::domain_error);
        }
        value *= factor(a, z);
    }
    return finite(value) ? Result<C>{value} : make_error<C>(MathError::domain_error);
}

auto blaschke_derivative(const FiniteBlaschke& b, C z) -> Result<C> {
    if (!finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    if (std::ranges::any_of(b.zeros, [&](C a) { return has_pole(a, z); })) {
        return make_error<C>(MathError::domain_error);
    }
    // B' = rotation sum_k b_k'(z) product_{j != k} b_j(z).
    C sum{0.0, 0.0};
    for (std::size_t k = 0; k < b.zeros.size(); ++k) {
        C term = factor_derivative(b.zeros[k], z);
        for (std::size_t j = 0; j < b.zeros.size(); ++j) {
            if (j != k) {
                term *= factor(b.zeros[j], z);
            }
        }
        sum += term;
    }
    const C value = b.rotation * sum;
    return finite(value) ? Result<C>{value} : make_error<C>(MathError::domain_error);
}

auto blaschke_critical_points(const FiniteBlaschke& b) -> Result<std::vector<C>> {
    const std::size_t n = b.zeros.size();
    if (n <= 1) {
        return std::vector<C>{};
    }
    // B'(z) = 0 away from the zeros, where sum_k (1 - |a_k|^2) / ((z - a_k)(1 - conj(a_k) z)) = 0; clear the denominators to a polynomial
    // P(z) = sum_k (1 - |a_k|^2) product_{j != k} (z - a_j)(1 - conj(a_j) z), of degree 2n - 2. Its n - 1 roots in the disc are wanted.
    Poly total;
    for (std::size_t k = 0; k < n; ++k) {
        Poly product{C{1.0, 0.0}};
        for (std::size_t j = 0; j < n; ++j) {
            if (j != k) {
                product = times_linear(product, -b.zeros[j], C{1.0, 0.0});
                product = times_linear(product, C{1.0, 0.0}, -std::conj(b.zeros[j]));
            }
        }
        add_into(total, product, C{1.0 - std::norm(b.zeros[k]), 0.0});
    }
    return polynomial_root_discs(total).transform([&](const std::vector<RootDisc>& discs) {
        std::vector<C> inside;
        for (const RootDisc& disc : discs) {
            for (std::size_t copy = 0; copy < disc.count; ++copy) {
                if (std::abs(disc.centre) < 1.0 - 1e-9) {
                    inside.push_back(disc.centre);
                }
            }
        }
        std::ranges::sort(inside, {}, [](C z) { return std::abs(z); });
        return inside;
    });
}

auto blaschke_compose(const FiniteBlaschke& outer, const FiniteBlaschke& inner, C z) -> Result<C> {
    return blaschke_value(inner, z).and_then([&](C w) { return blaschke_value(outer, w); });
}

auto pick_matrix(std::span<const C> points, std::span<const C> values) -> Result<std::vector<std::vector<C>>> {
    using Matrix = std::vector<std::vector<C>>;
    if (points.size() != values.size() || points.empty()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const auto inside = [](C z) { return finite(z) && std::abs(z) < 1.0 - 1e-15; };
    if (!std::ranges::all_of(points, inside) || !std::ranges::all_of(values, inside)) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const std::size_t n = points.size();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            if (std::abs(points[i] - points[j]) < 1e-14) {
                return make_error<Matrix>(MathError::domain_error);
            }
        }
    }
    Matrix matrix(n, std::vector<C>(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            matrix[i][j] = (1.0 - std::conj(values[i]) * values[j]) / (1.0 - std::conj(points[i]) * points[j]);
        }
    }
    return matrix;
}

auto nevanlinna_pick(std::span<const C> points, std::span<const C> values) -> Result<NevanlinnaPick> {
    return pick_matrix(points, values).transform([](const std::vector<std::vector<C>>& matrix) {
        // A Hermitian LDL^H: positive semidefinite when no pivot is negative; the rank is the number of nonzero pivots.
        const std::size_t n = matrix.size();
        std::vector<std::vector<C>> lower(n, std::vector<C>(n, C{0.0, 0.0}));
        std::vector<double> pivot(n, 0.0);
        const double scale = [&] {
            double largest = 1.0;
            for (std::size_t i = 0; i < n; ++i) {
                largest = std::max(largest, std::abs(matrix[i][i]));
            }
            return largest;
        }();
        bool semidefinite = true;
        std::size_t rank = 0;
        for (std::size_t i = 0; i < n; ++i) {
            C diagonal = matrix[i][i];
            for (std::size_t k = 0; k < i; ++k) {
                diagonal -= pivot[k] * std::norm(lower[i][k]);
            }
            const double real = diagonal.real();
            pivot[i] = real;
            if (real < -1e-9 * scale) {
                semidefinite = false;
            }
            if (std::abs(real) > 1e-9 * scale) {
                ++rank;
                lower[i][i] = C{1.0, 0.0};
                for (std::size_t j = i + 1; j < n; ++j) {
                    C sum = matrix[j][i];
                    for (std::size_t k = 0; k < i; ++k) {
                        sum -= pivot[k] * lower[j][k] * std::conj(lower[i][k]);
                    }
                    lower[j][i] = sum / real;
                }
            }
        }
        NevanlinnaPick out;
        out.solvable = semidefinite;
        out.unique = semidefinite && rank < n;
        out.degree = out.unique ? rank : 0;
        return out;
    });
}

}  // namespace nimblecas
