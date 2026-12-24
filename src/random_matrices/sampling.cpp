// Samples for nimblecas.random_matrices.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_matrices;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.eigensolve;
import nimblecas.portable_math;
import nimblecas.railway;
import nimblecas.rng;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;
using Complex = std::complex<double>;
constexpr std::size_t kMostRows = 2000;
constexpr double kMostBeta = 1e6;
constexpr double kMostDegrees = 1e9;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }
auto checked(std::size_t n) -> Result<std::size_t> {
    return n == 0 ? fail<std::size_t>() : n > kMostRows ? fail<std::size_t>(MathError::not_implemented) : Result<std::size_t>{n};
}

template <class T>
auto normal(Rng& rng) -> T {
    if constexpr (std::same_as<T, Complex>) {
        const double re = portable_normal(rng);
        const double im = portable_normal(rng);
        return Complex{re, im} / std::numbers::sqrt2;
    } else {
        return portable_normal(rng);
    }
}
auto conjugate(double v) -> double { return v; }
auto conjugate(Complex v) -> Complex { return std::conj(v); }

// sum conj(a_i) b_i.
template <class T>
auto product(std::span<const T> a, std::span<const T> b) -> T {
    T sum{};
    for (std::size_t i = 0; i < a.size(); ++i) {
        sum += conjugate(a[i]) * b[i];
    }
    return sum;
}
// The rows of a normal matrix made orthonormal in their order, twice against the rounding: the triangular factor has a positive
// diagonal, and so the result has the Haar measure (Mezzadri 2007).
template <class T>
auto orthonormal(std::size_t n, Rng& rng) -> RowMatrix<T> {
    RowMatrix<T> q(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        const std::span<T> row = q.row(i);
        const auto project = [&] {
            for (std::size_t j = 0; j < i; ++j) {
                const std::span<const T> other = q.row(j);
                const T c = product<T>(other, row);
                std::ranges::transform(row, other, row.begin(), [&](T v, T w) { return v - c * w; });
            }
            return std::sqrt(std::real(product<T>(row, row)));
        };
        double length = 0.0;
        while (length < 1e-8) {  // again for a row in the span of those before it, which has the probability 0
            std::ranges::generate(row, [&] { return normal<T>(rng); });
            length = project();
        }
        std::ranges::transform(row, row.begin(), [&](T v) { return v / length; });
        length = project();
        std::ranges::transform(row, row.begin(), [&](T v) { return v / length; });
    }
    return q;
}

// The length of a normal vector of `degrees` > 0 dimensions, which need not be an integer.
auto chi(double degrees, Rng& rng) -> Result<double> {
    const double shape = 0.5 * degrees;
    if (shape >= 1.0) {
        return portable_gamma(shape, rng).transform([](double g) { return std::sqrt(2.0 * g); });
    }
    // A gamma variate of the shape a is one of the shape a + 1 times u^(1/a). Its root is 0 when that is below all doubles.
    return portable_gamma(shape + 1.0, rng).and_then([&](double g) {
        const double u = 1.0 - rng.next_unit();
        return portable_log(u).and_then([&](double l) { return 0.5 * l / shape < -745.0 ? Result<double>{0.0} : portable_exp(0.5 * l / shape); }).transform([&](double root) {
            return std::sqrt(2.0 * g) * root;
        });
    });
}

}  // namespace

auto gaussian_orthogonal_matrix(std::size_t n, Rng& rng) -> Result<RealMatrix> {
    return checked(n).transform([&](std::size_t) {
        RealMatrix a(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            a(i, i) = std::numbers::sqrt2 * portable_normal(rng);
            for (std::size_t j = 0; j < i; ++j) {
                a(i, j) = portable_normal(rng);
                a(j, i) = a(i, j);
            }
        }
        return a;
    });
}

auto gaussian_unitary_matrix(std::size_t n, Rng& rng) -> Result<DenseMatrix> {
    return checked(n).transform([&](std::size_t) {
        DenseMatrix a(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            a(i, i) = portable_normal(rng);
            for (std::size_t j = 0; j < i; ++j) {
                a(i, j) = normal<Complex>(rng);
                a(j, i) = std::conj(a(i, j));
            }
        }
        return a;
    });
}

auto random_orthogonal_matrix(std::size_t n, Rng& rng) -> Result<RealMatrix> {
    return checked(n).transform([&](std::size_t) { return orthonormal<double>(n, rng); });
}
auto random_unitary_matrix(std::size_t n, Rng& rng) -> Result<DenseMatrix> {
    return checked(n).transform([&](std::size_t) { return orthonormal<Complex>(n, rng); });
}

auto wishart_matrix(double degrees, const RealMatrix& scale, Rng& rng) -> Result<RealMatrix> {
    const std::size_t n = scale.rows();
    if (!(degrees > static_cast<double>(n) - 1.0 && degrees <= kMostDegrees)) {
        return fail<RealMatrix>();
    }
    return checked(n).and_then([&](std::size_t) { return spd_cholesky(scale); }).and_then([&](const RealMatrix& l) {
        // W = (L A)(L A)^T with A lower triangular: normal entries below the diagonal, chi of degrees - i on it.
        RealMatrix a(n, n);
        const auto draw = [&](std::size_t i) {
            return chi(degrees - static_cast<double>(i), rng).transform([&](double c) {
                a(i, i) = c;
                std::ranges::generate(a.row(i).first(i), [&] { return portable_normal(rng); });
            });
        };
        return try_for_each(std::views::iota(std::size_t{0}, n), draw).and_then([&] {
            const RealMatrix b = l.times(a);
            RealMatrix w = b.times(b.transposed());
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < i; ++j) {
                    w(j, i) = w(i, j);
                }
            }
            return w.finite() ? Result<RealMatrix>{std::move(w)} : fail<RealMatrix>(MathError::overflow);
        });
    });
}

auto beta_hermite_eigenvalues(std::size_t n, double beta, Rng& rng) -> Result<std::vector<double>> {
    if (!(beta > 0.0 && beta <= kMostBeta)) {
        return fail<Values>();
    }
    return checked(n).and_then([&](std::size_t) {
        // N(0, 2) on the diagonal and chi of beta k beside it, over sqrt(beta).
        const double unit = 1.0 / std::sqrt(beta);
        Values diagonal(n);
        std::ranges::generate(diagonal, [&] { return unit * std::numbers::sqrt2 * portable_normal(rng); });
        return try_transform(std::views::iota(std::size_t{1}, n), [&](std::size_t k) { return chi(beta * static_cast<double>(k), rng).transform([&](double c) { return unit * c; }); })
            .and_then([&](const Values& off) { return bisection_eigenvalues(diagonal, off, 0, n); });
    });
}

auto beta_laguerre_eigenvalues(std::size_t n, double degrees, double beta, Rng& rng) -> Result<std::vector<double>> {
    if (!(beta > 0.0 && beta <= kMostBeta) || !(degrees > static_cast<double>(n) - 1.0 && degrees <= kMostDegrees)) {
        return fail<Values>();
    }
    return checked(n).and_then([&](std::size_t) {
        // B B^T for the lower bidiagonal B with chi of beta (degrees - i) on the diagonal and of beta (n - 1 - i) below it.
        Values diagonal(n);
        Values off(n - 1);
        double below = 0.0;
        const auto draw = [&](std::size_t i) {
            return chi(beta * (degrees - static_cast<double>(i)), rng).and_then([&](double d) {
                diagonal[i] = d * d + below * below;
                const std::size_t left = n - 1 - i;
                return left == 0 ? Result<void>{} : chi(beta * static_cast<double>(left), rng).transform([&](double next) {
                    off[i] = d * next;
                    below = next;
                });
            });
        };
        return try_for_each(std::views::iota(std::size_t{0}, n), draw)
            .and_then([&] { return bisection_eigenvalues(diagonal, off, 0, n); })
            .transform([](Values values) {
                std::ranges::transform(values, values.begin(), [](double v) { return std::max(v, 0.0); });
                return values;
            });
    });
}

}  // namespace nimblecas
