// The numerical part of nimblecas.operator_theory: product formulae, functions of an operator, integral
// operators and the numerical range.
// @author Olumuyiwa Oluwasanmi

module nimblecas.operator_theory;

import std;
import nimblecas.core;
import nimblecas.matrix_functions;
import nimblecas.quadrature;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
constexpr double pi = std::numbers::pi;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }
auto usable(const ZMatrix& a) -> bool {
    return a.rows == a.cols && a.rows > 0 && a.rows <= kMaxDenseDimension && a.data.size() == a.rows * a.cols && a.is_finite();
}
auto finite_matrix(ZMatrix a) -> Result<ZMatrix> {
    return a.is_finite() ? Result<ZMatrix>{std::move(a)} : fail<ZMatrix>(MathError::overflow);
}
auto exponential(const ZMatrix& a) -> Result<ZMatrix> {
    if (!a.is_finite()) {
        return fail<ZMatrix>(MathError::overflow);
    }
    return expm_pade13(a).and_then([](const Expm& e) { return finite_matrix(e.value); });
}
auto power(const ZMatrix& a, std::int64_t n) -> Result<ZMatrix> {
    ZMatrix out = ZMatrix::identity(a.rows);
    ZMatrix square = a;
    for (auto k = static_cast<std::uint64_t>(n); k > 0; k >>= 1U) {
        if ((k & 1U) != 0) {
            out = out.times(square);
        }
        if (k > 1) {
            square = square.times(square);
        }
        if (!out.is_finite() || !square.is_finite()) {
            return fail<ZMatrix>(MathError::overflow);
        }
    }
    return out;
}
auto commutator(const ZMatrix& a, const ZMatrix& b) -> ZMatrix { return a.times(b).minus(b.times(a)); }
auto good_steps(double t, std::int64_t n) -> bool { return std::isfinite(t) && t >= 0 && n >= 1 && n <= 1'000'000; }
auto good_pair(const ZMatrix& a, const ZMatrix& b) -> bool { return usable(a) && usable(b) && a.rows == b.rows; }
auto with_bound(ZMatrix value, double bound, int order) -> Result<ProductFormula> {
    if (!std::isfinite(bound)) {
        return fail<ProductFormula>(MathError::overflow);
    }
    return ProductFormula{.value = std::move(value), .error_bound = bound, .order = order};
}
auto logarithmic_one_norm(const ZMatrix& a) -> double {
    double largest = -std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < a.cols; ++j) {
        double sum = a(j, j).real();
        for (std::size_t i = 0; i < a.rows; ++i) {
            sum += i == j ? 0.0 : std::abs(a(i, j));
        }
        largest = std::max(largest, sum);
    }
    return largest;
}

}  // namespace

// --- Product formulae -----------------------------------------------------------

auto lie_trotter_product(const ZMatrix& a, const ZMatrix& b, double t, std::int64_t n) -> Result<ProductFormula> {
    if (!good_pair(a, b) || !good_steps(t, n)) {
        return fail<ProductFormula>();
    }
    const auto steps = static_cast<double>(n);
    // With L(s) = exp(sA) exp(sB): L' = (A + B) L + [exp(sA), B] exp(sB), and |[exp(sA), B]| <= s |[A, B]| exp(s |A|).
    const double bound = t == 0 ? 0.0 : t * t / (2 * steps) * commutator(a, b).norm1() * std::exp(t * (a.norm1() + b.norm1()));
    return exponential(a.scaled(t / steps))
        .and_then([&](const ZMatrix& ea) { return exponential(b.scaled(t / steps)).transform([&](const ZMatrix& eb) { return ea.times(eb); }); })
        .and_then([&](const ZMatrix& step) { return power(step, n); })
        .and_then([&](ZMatrix value) { return with_bound(std::move(value), bound, 1); });
}

auto strang_product(const ZMatrix& a, const ZMatrix& b, double t, std::int64_t n) -> Result<ProductFormula> {
    if (!good_pair(a, b) || !good_steps(t, n)) {
        return fail<ProductFormula>();
    }
    const auto steps = static_cast<double>(n);
    const double h = t / steps;
    const ZMatrix c = commutator(a, b);
    // The constants 1/12 and 1/24 are those of Childs et al., Phys. Rev. X 11 (2021) 011020, prop. 10. For
    // operators that are not skew-adjoint the conjugations by exp(sA/2) and exp(sB), s <= h, cost exp(2h(|A| + |B|)).
    const double size = a.norm1() + b.norm1();
    const double constant = commutator(b, c).norm1() / 12 + commutator(a, c).norm1() / 24;
    const double bound = t == 0 ? 0.0 : t * h * h * constant * std::exp(t * size + 2 * h * size);
    return exponential(a.scaled(h / 2))
        .and_then([&](const ZMatrix& half) {
            return exponential(b.scaled(h)).transform([&](const ZMatrix& eb) { return half.times(eb).times(half); });
        })
        .and_then([&](const ZMatrix& step) { return power(step, n); })
        .and_then([&](ZMatrix value) { return with_bound(std::move(value), bound, 2); });
}

auto chernoff_product(const OperatorFamily& f, double t, std::int64_t n) -> Result<ZMatrix> {
    if (!f || !good_steps(t, n)) {
        return fail<ZMatrix>();
    }
    return f(t / static_cast<double>(n)).and_then([&](const ZMatrix& step) { return usable(step) ? power(step, n) : fail<ZMatrix>(); });
}

auto chernoff_defect(const OperatorFamily& f, const ZMatrix& a, double h) -> Result<double> {
    if (!f || !usable(a) || !std::isfinite(h) || h <= 0) {
        return fail<double>();
    }
    return f(h).and_then([&](const ZMatrix& step) -> Result<double> {
        if (!usable(step) || step.rows != a.rows) {
            return fail<double>();
        }
        const double d = step.minus(ZMatrix::identity(a.rows)).scaled(1 / h).minus(a).norm1();
        return std::isfinite(d) ? Result<double>{d} : fail<double>(MathError::overflow);
    });
}

auto semigroup_perturbation_bound(const ZMatrix& a, const ZMatrix& e, double t) -> Result<double> {
    if (!good_pair(a, e) || !std::isfinite(t) || t < 0) {
        return fail<double>();
    }
    const double size = e.norm1();
    const double bound = t == 0 || size == 0 ? 0.0 : t * size * std::exp(t * (logarithmic_one_norm(a) + size));
    return std::isfinite(bound) ? Result<double>{bound} : fail<double>(MathError::overflow);
}

// --- Functions of an operator ------------------------------------------------------

auto fractional_power(const ZMatrix& a, double alpha) -> Result<ZMatrix> {
    if (!usable(a) || !std::isfinite(alpha) || std::abs(alpha) > 64) {
        return fail<ZMatrix>();
    }
    return principal_log(a).and_then([&](const ZMatrix& log) { return exponential(log.scaled(alpha)); });
}

auto subordinate_semigroup(const ZMatrix& a, double alpha, double t) -> Result<ZMatrix> {
    if (!(alpha > 0 && alpha <= 1) || !std::isfinite(t) || t < 0) {
        return fail<ZMatrix>();
    }
    return fractional_power(a, alpha).and_then([&](const ZMatrix& p) { return exponential(p.scaled(-t)); });
}

auto cosine_family(const ZMatrix& a, double t) -> Result<CosineFamily> {
    if (!usable(a) || a.rows > kMaxDenseDimension / 2 || !std::isfinite(t)) {
        return fail<CosineFamily>();
    }
    // u'' = A u as a system of order 1 with u' scaled by s = sqrt|A|, which keeps the blocks of one size.
    const std::size_t n = a.rows;
    const double s = std::max(std::sqrt(a.norm1()), 1.0);
    ZMatrix block = ZMatrix::zero(2 * n, 2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        block(i, i + n) = t * s;
        for (std::size_t j = 0; j < n; ++j) {
            block(i + n, j) = t / s * a(i, j);
        }
    }
    return exponential(block).transform([&](const ZMatrix& e) {
        CosineFamily out{.cosine = ZMatrix::zero(n, n), .sine = ZMatrix::zero(n, n)};
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                out.cosine(i, j) = e(i, j);
                out.sine(i, j) = e(i, j + n) / s;
            }
        }
        return out;
    });
}

auto dunford_integral(const ZMatrix& a, const HolomorphicFunction& f, Complex centre, double radius, std::size_t n)
    -> Result<ContourValue> {
    if (!usable(a) || !f || !std::isfinite(centre.real()) || !std::isfinite(centre.imag()) || !std::isfinite(radius) || radius <= 0 ||
        n < 4 || n > 4096) {
        return fail<ContourValue>();
    }
    const auto schur = complex_schur(a);
    if (!schur) {
        return fail<ContourValue>(schur.error());
    }
    ContourValue out{.value = ZMatrix::zero(a.rows, a.rows)};
    for (std::size_t i = 0; i < a.rows; ++i) {
        const double distance = std::abs(schur->t(i, i) - centre) / radius;
        if (!(std::abs(distance - 1) > 1e-6)) {
            return fail<ContourValue>();
        }
        out.eigenvalues += distance < 1 ? 1U : 0U;
    }
    // Every second node makes the coarser rule. n is rounded up to an even number.
    const std::size_t nodes = n + n % 2;
    ZMatrix coarse = out.value;
    const ZMatrix one = ZMatrix::identity(a.rows);
    for (std::size_t k = 0; k < nodes; ++k) {
        const Complex e = std::polar(1.0, 2 * pi * static_cast<double>(k) / static_cast<double>(nodes));
        const Complex z = centre + radius * e;
        const Complex value = f(z);
        const auto term = dense_solve(one.scaled(z).minus(a), one.scaled(value * radius * e / static_cast<double>(nodes)));
        if (!term || !term->is_finite()) {
            return fail<ContourValue>(term ? MathError::overflow : term.error());
        }
        out.value = out.value.plus(*term);
        if (k % 2 == 0) {
            coarse = coarse.plus(term->scaled(2));
        }
    }
    out.change = out.value.minus(coarse).norm1();
    return std::isfinite(out.change) ? Result<ContourValue>{std::move(out)} : fail<ContourValue>(MathError::overflow);
}

auto riesz_projection(const ZMatrix& a, Complex centre, double radius, std::size_t n) -> Result<ContourValue> {
    return dunford_integral(a, [](Complex) { return Complex{1.0}; }, centre, radius, n);
}

// --- Integral operators ------------------------------------------------------------------

namespace {

// sqrt(w_i) k(x_i, x_j) sqrt(w_j) for the Gauss rule on [a, b].
auto discretized(const IntegralKernel& kernel, double a, double b, std::size_t n) -> Result<ZMatrix> {
    if (!kernel || !std::isfinite(a) || !std::isfinite(b) || !(a < b) || !std::isfinite(b - a) || n < 1 || n > 200) {
        return fail<ZMatrix>();
    }
    return gauss_legendre(n).and_then([&](const GaussRule& rule) -> Result<ZMatrix> {
        std::vector<std::pair<double, double>> nodes;  // the position and the root of the weight
        for (const auto& [x, w] : std::views::zip(rule.nodes, rule.weights)) {
            nodes.emplace_back(std::midpoint(a, b) + (b - a) / 2 * x, std::sqrt((b - a) / 2 * w));
        }
        std::vector<Complex> entries;
        for (const auto& [x, u] : nodes) {
            for (const auto& [y, v] : nodes) {
                entries.emplace_back(u * kernel(x, y) * v);
            }
        }
        return ZMatrix::from_complex(n, n, std::move(entries));
    });
}
auto spectrum_of(const ZMatrix& a) -> Result<std::vector<Complex>> {
    return complex_schur(a).transform([](const ComplexSchur& s) {
        std::vector<Complex> out;
        for (std::size_t i = 0; i < s.t.rows; ++i) {
            out.push_back(s.t(i, i));
        }
        return out;
    });
}
auto determinant_with(const IntegralKernel& kernel, double a, double b, double z, std::size_t n) -> Result<double> {
    return discretized(kernel, a, b, n).and_then(spectrum_of).and_then([&](const std::vector<Complex>& values) -> Result<double> {
        const Complex d = std::ranges::fold_left(values, Complex{1.0}, [&](Complex p, Complex v) { return p * (1.0 - z * v); });
        return std::isfinite(d.real()) ? Result<double>{d.real()} : fail<double>(MathError::overflow);
    });
}

}  // namespace

auto fredholm_determinant(const IntegralKernel& kernel, double a, double b, double z, std::size_t n) -> Result<NumericalValue> {
    if (n < 2 || !std::isfinite(z)) {
        return fail<NumericalValue>();
    }
    return determinant_with(kernel, a, b, z, n).and_then([&](double fine) {
        return determinant_with(kernel, a, b, z, n / 2).transform([&](double coarse) {
            return NumericalValue{.value = fine, .change = std::abs(fine - coarse)};
        });
    });
}

auto integral_operator_eigenvalues(const IntegralKernel& kernel, double a, double b, std::size_t n) -> Result<std::vector<Complex>> {
    return discretized(kernel, a, b, n).and_then(spectrum_of).transform([](std::vector<Complex> values) {
        std::ranges::stable_sort(values, std::ranges::greater{}, [](Complex v) { return std::abs(v); });
        return values;
    });
}

// --- The numerical range --------------------------------------------------------------------

auto numerical_range(const ZMatrix& a, std::size_t n) -> Result<std::vector<NumericalRangeSample>> {
    if (!usable(a) || n < 3 || n > 10'000) {
        return fail<std::vector<NumericalRangeSample>>();
    }
    const double size = std::max(a.norm1(), std::numeric_limits<double>::min());
    const ZMatrix unit = a.scaled(1 / size);  // so that no product leaves the range
    if (!unit.is_finite()) {
        return fail<std::vector<NumericalRangeSample>>(MathError::overflow);
    }
    std::vector<NumericalRangeSample> out;
    for (std::size_t k = 0; k < n; ++k) {
        const double angle = 2 * pi * static_cast<double>(k) / static_cast<double>(n);
        const ZMatrix turned = unit.scaled(std::polar(1.0, -angle));
        const auto eigen = hermitian_eigen(turned.plus(turned.adjoint()).scaled(0.5));
        if (!eigen) {
            return fail<std::vector<NumericalRangeSample>>(eigen.error());
        }
        // The last vector belongs to the largest eigenvalue.
        ZMatrix v = ZMatrix::zero(a.rows, 1);
        for (std::size_t i = 0; i < a.rows; ++i) {
            v(i, 0) = eigen->vectors(i, a.rows - 1);
        }
        out.push_back({.angle = angle, .support = eigen->values.back() * size, .point = v.adjoint().times(unit).times(v)(0, 0) * size});
    }
    return out;
}

auto numerical_radius(const ZMatrix& a, std::size_t n) -> Result<RadiusEnclosure> {
    return numerical_range(a, n).and_then([&](const std::vector<NumericalRangeSample>& samples) -> Result<RadiusEnclosure> {
        const double lower = std::max(0.0, std::ranges::max(samples, {}, &NumericalRangeSample::support).support);
        // The point of largest modulus is seen from an angle at most pi/n away.
        const double upper = lower / std::cos(pi / static_cast<double>(n));
        return std::isfinite(upper) ? Result<RadiusEnclosure>{{.lower = lower, .upper = upper}} : fail<RadiusEnclosure>(MathError::overflow);
    });
}

auto sector_angle(const ZMatrix& a) -> Result<double> {
    if (!usable(a) || !std::isfinite(a.norm1())) {
        return fail<double>();
    }
    const double size = std::max(a.norm1(), std::numeric_limits<double>::min());
    const ZMatrix unit = a.scaled(-1 / size);
    if (!unit.is_finite()) {
        return fail<double>(MathError::overflow);
    }
    // -A = H + i K. The tangent is the largest |x* K x| / x* H x, an eigenvalue of H^-1/2 K H^-1/2.
    const ZMatrix h = unit.plus(unit.adjoint()).scaled(0.5);
    const ZMatrix k = unit.minus(unit.adjoint()).scaled(Complex{0, -0.5});
    return hermitian_eigen(h).and_then([&](const HermitianEigen& e) -> Result<double> {
        if (!(e.values.front() > 1e-14 * static_cast<double>(a.rows))) {
            return fail<double>();
        }
        ZMatrix root = e.vectors;
        for (std::size_t i = 0; i < a.rows; ++i) {
            for (std::size_t j = 0; const double v : e.values) {
                root(i, j) /= std::sqrt(v);
                ++j;
            }
        }
        const ZMatrix q = root.adjoint().times(k).times(root);
        return hermitian_eigen(q.plus(q.adjoint()).scaled(0.5)).transform([](const HermitianEigen& s) {
            return std::atan(std::max(std::abs(s.values.front()), std::abs(s.values.back())));
        });
    });
}

}  // namespace nimblecas
