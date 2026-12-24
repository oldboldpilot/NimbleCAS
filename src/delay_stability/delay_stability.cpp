// The implementation of nimblecas.delay_stability.
// @author Olumuyiwa Oluwasanmi

module nimblecas.delay_stability;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.collocation;
import nimblecas.contour_integrals;
import nimblecas.eigensolve;

namespace nimblecas {
namespace {

using Complex = ComplexDouble;
using Roots = std::vector<DelayRoot>;

constexpr std::size_t kMostSize = 12;
constexpr std::size_t kMostUnknowns = 260;
constexpr double kNeutralLimit = 0.98;

auto norm_of(const DenseMatrix& a) -> double {
    return std::sqrt(std::ranges::fold_left(a.entries(), 0.0, [](double s, Complex z) { return s + std::norm(z); }));
}
auto is_proper(const LinearDelaySystem& s) -> bool {
    const std::size_t n = s.instant.rows();
    const auto good = [&](const DenseMatrix& a) { return a.rows() == n && a.cols() == n && std::isfinite(norm_of(a)); };
    const auto each = [&](const DelayTerm& t) { return t.delay > 0.0 && std::isfinite(t.delay) && good(t.matrix); };
    return n > 0 && good(s.instant) && std::ranges::all_of(s.late, each) && std::ranges::all_of(s.late_slopes, each);
}
auto add_scaled(DenseMatrix& a, Complex factor, const DenseMatrix& b) -> void {
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (auto&& [x, y] : std::views::zip(a.row(i), b.row(i))) {
            x += factor * y;
        }
    }
}
// The characteristic matrix, or its derivative by z.
auto characteristic(const LinearDelaySystem& s, Complex z, bool derivative) -> DenseMatrix {
    const std::size_t n = s.instant.rows();
    DenseMatrix m(n, n);
    add_scaled(m, derivative ? Complex{1.0} : z, DenseMatrix::identity(n));
    if (!derivative) {
        add_scaled(m, -1.0, s.instant);
    }
    for (const auto& [tau, a] : s.late) {
        add_scaled(m, (derivative ? tau : -1.0) * std::exp(-z * tau), a);
    }
    for (const auto& [tau, d] : s.late_slopes) {
        add_scaled(m, (derivative ? z * tau - 1.0 : -z) * std::exp(-z * tau), d);
    }
    return m;
}

auto longest_delay(const LinearDelaySystem& s) -> double {
    const auto longer = [](double m, const DelayTerm& t) { return std::max(m, t.delay); };
    const double longest = std::ranges::fold_left(s.late_slopes, std::ranges::fold_left(s.late, 0.0, longer), longer);
    return longest > 0.0 ? longest : 1.0;
}
// The sum of |matrix| exp(-from delay).
auto weight_of(const std::vector<DelayTerm>& terms, double from) -> double {
    return std::ranges::fold_left(terms, 0.0, [&](double sum, const DelayTerm& t) {
        const double size = norm_of(t.matrix);
        return size > 0.0 ? sum + size * std::exp(-from * t.delay) : sum;
    });
}
// |z| <= this for every root with real part at least `from`.
auto root_bound(const LinearDelaySystem& s, double from) -> Result<double> {
    const double neutral = weight_of(s.late_slopes, from);
    if (!(neutral < kNeutralLimit)) {
        return make_error<double>(MathError::not_implemented);
    }
    const double bound = (norm_of(s.instant) + weight_of(s.late, from)) / (1.0 - neutral);
    return std::isfinite(bound) ? Result<double>{bound} : make_error<double>(MathError::overflow);
}

// Adds factor a to the block (i, j) of a matrix of such blocks.
struct BlockMatrix {
    DenseMatrix all;
    auto add_block(std::size_t i, std::size_t j, Complex factor, const DenseMatrix& a) -> void {
        const std::size_t n = a.rows();
        for (std::size_t k = 0; k < n; ++k) {
            const auto target = all.row(i * n + k).subspan(j * n, n);
            for (auto&& [x, y] : std::views::zip(target, a.row(k))) {
                x += factor * y;
            }
        }
    }
};

// The eigenvalues of the generator u -> u' on the functions on [-longest delay, 0] whose slope at 0 is given by the
// equation. The first block row is the equation, the others say u' = z u at the other Chebyshev points.
auto discrete_roots(const LinearDelaySystem& s, std::size_t points) -> Result<std::vector<Complex>> {
    const std::size_t n = s.instant.rows();
    const double span = longest_delay(s);
    const auto nodes = std::views::iota(0UZ, points) | std::views::transform([&](std::size_t j) {
                           return 0.5 * span * (std::cos(std::numbers::pi * static_cast<double>(j) / static_cast<double>(points - 1)) - 1.0);
                       }) |
                       std::ranges::to<std::vector<double>>();
    BlockMatrix big{DenseMatrix(n * points, n * points)};
    big.add_block(0, 0, 1.0, s.instant);
    // The value at -delay, or the slope, is a combination of the values at the nodes.
    const auto add_terms = [&](const std::vector<DelayTerm>& terms, std::size_t order) {
        return try_fold(terms, true, [&](bool, const DelayTerm& t) {
            return try_transform(std::views::iota(0UZ, points), [&](std::size_t j) {
                       std::vector<double> unit(points, 0.0);
                       unit.at(j) = 1.0;
                       return interpolate(nodes, unit, std::max(-t.delay, nodes.back()), order);
                   })
                .transform([&](const std::vector<double>& weights) {
                    for (const auto& [j, w] : std::views::zip(std::views::iota(0UZ), weights)) {
                        big.add_block(0, j, w, t.matrix);
                    }
                    return true;
                });
        });
    };
    return add_terms(s.late, 0)
        .and_then([&](bool) { return add_terms(s.late_slopes, 1); })
        .and_then([&](bool) { return differentiation_matrix(nodes); })
        .and_then([&](const DenseMatrix& d) {
            const DenseMatrix one = DenseMatrix::identity(n);
            for (std::size_t i = 1; i < points; ++i) {
                for (std::size_t j = 0; j < points; ++j) {
                    big.add_block(i, j, d(i, j), one);
                }
            }
            return schur_decomposition(big.all);
        })
        .transform([](const Schur& schur) {
            return std::views::iota(0UZ, schur.t.rows()) | std::views::transform([&](std::size_t i) { return schur.t(i, i); }) | std::ranges::to<std::vector<Complex>>();
        });
}

// Candidates that Newton's method takes to one place are one root.
struct Cluster {
    std::vector<Complex> candidates;
    Complex value;
};
auto clusters_of(const LinearDelaySystem& s, const std::vector<Complex>& candidates) -> std::vector<Cluster> {
    const MatrixFunction matrix = [&](Complex z) { return characteristic(s, z, false); };
    const MatrixFunction slope = [&](Complex z) { return characteristic(s, z, true); };
    std::vector<Cluster> out;
    for (const Complex start : candidates) {
        const auto found = nonlinear_newton(matrix, slope, start);
        const double size = 1.0 + std::abs(start);
        const bool near = found && std::abs(found->value - start) < 0.05 * size;
        const Complex value = near ? found->value : start;
        const auto same = std::ranges::find_if(out, [&](const Cluster& c) { return std::abs(c.value - value) < 1e-4 * size; });
        if (same == out.end()) {
            out.push_back({{start}, value});
        } else {
            same->candidates.push_back(start);
        }
    }
    for (Cluster& c : out) {
        if (c.candidates.size() > 1) {
            c.value = std::ranges::fold_left(c.candidates, Complex{}, std::plus{}) / static_cast<double>(c.candidates.size());
        }
    }
    return out;
}

auto residual_at(const LinearDelaySystem& s, Complex z) -> Result<double> {
    // The rate of the delay keeps the size away from 0 when the root is 0 and so are the matrices.
    const double size = 1.0 / longest_delay(s) + std::abs(z) + norm_of(s.instant) + weight_of(s.late, z.real()) + std::abs(z) * weight_of(s.late_slopes, z.real());
    return smallest_singular_value(characteristic(s, z, false), 0.0).transform([&](double least) { return least / size; });
}

// How many roots, with multiplicity, have a real part above `line`.
auto count_right_of(const LinearDelaySystem& s, double line, double bound) -> Result<int> {
    const double far = 1.05 * bound + 0.1 / longest_delay(s) + std::max(line, 0.0);
    // The product of the eigenvalues, each over a positive size that keeps it from overflow.
    const PlaneFunction determinant = [&](Complex z) {
        return schur_decomposition(characteristic(s, z, false))
            .transform([&](const Schur& schur) {
                Complex product = 1.0;
                for (std::size_t i = 0; i < schur.t.rows(); ++i) {
                    product *= schur.t(i, i) / (1.0 + bound + std::abs(z));
                }
                return product;
            })
            .value_or(Complex{std::nan(""), 0.0});
    };
    const std::array corners{Complex{line, -far}, Complex{far, -far}, Complex{far, far}, Complex{line, far}};
    return Contour::polygon(corners).and_then([&](const Contour& c) { return zeros_minus_poles(determinant, c); });
}

// The middle of the widest gap that the real parts leave a little to the left of `from`.
auto clear_line(const std::vector<Complex>& all, double from, double reach) -> double {
    std::vector<double> parts{from - reach, from};
    std::ranges::copy_if(all | std::views::transform([](Complex z) { return z.real(); }), std::back_inserter(parts), [&](double x) { return x > from - reach && x < from; });
    std::ranges::sort(parts);
    double line = from;
    double widest = 0.0;
    for (const auto& [a, b] : std::views::zip(parts, parts | std::views::drop(1))) {
        if (b - a > widest) {
            widest = b - a;
            line = 0.5 * (a + b);
        }
    }
    return line;
}

// Whether a cluster of several candidates is one root of that multiplicity. Two candidates that went to one simple root
// would hide another root, and rounding spreads the candidates of a true m-fold root over about eps^(1/m) only: a
// wider cluster has different roots.
auto is_multiple(const LinearDelaySystem& s, const Cluster& c, const std::vector<Cluster>& all) -> bool {
    const double spread = 3.0 * (1.0 + std::abs(c.value)) * std::pow(1e-13, 1.0 / static_cast<double>(c.candidates.size()));
    if (std::ranges::any_of(c.candidates, [&](Complex z) { return std::abs(z - c.value) > spread; })) {
        return false;
    }
    double radius = 0.02 * (1.0 + std::abs(c.value));
    for (const Cluster& other : all) {
        const double gap = std::abs(other.value - c.value);
        radius = gap > 0.0 ? std::min(radius, 0.4 * gap) : radius;
    }
    return winding_count([&](Complex z) { return characteristic(s, z, false); }, c.value, radius) == c.candidates.size();
}

auto precedes(const DelayRoot& a, const DelayRoot& b) -> bool {
    return a.value.real() != b.value.real() ? a.value.real() > b.value.real() : a.value.imag() > b.value.imag();
}

auto roots_with(const LinearDelaySystem& s, double from, std::size_t points) -> Result<Roots> {
    return discrete_roots(s, points).and_then([&](const std::vector<Complex>& all) {
        // The count needs a line without roots near it.
        const double line = clear_line(all, from, 0.2 / longest_delay(s));
        return root_bound(s, line).and_then([&](double bound) -> Result<Roots> {
            std::vector<Complex> right;
            std::ranges::copy_if(all, std::back_inserter(right), [&](Complex z) { return z.real() > line && std::abs(z) < 1.2 * bound + 1.0; });
            if (right.size() > 60) {
                return make_error<Roots>(MathError::not_implemented);
            }
            const auto found = clusters_of(s, right);
            const bool proper = std::ranges::all_of(found, [&](const Cluster& c) { return c.candidates.size() == 1 || is_multiple(s, c, found); });
            return zip_results(count_right_of(s, line, bound), try_transform(found, [&](const Cluster& c) { return residual_at(s, c.value); })).and_then([&](const auto& parts) -> Result<Roots> {
                const auto& [count, residuals] = parts;
                if (!proper || std::cmp_not_equal(count, right.size()) || std::ranges::any_of(residuals, [](double r) { return !(r <= 1e-9); })) {
                    return make_error<Roots>(MathError::not_converged);
                }
                Roots out;
                for (const auto& [c, residual] : std::views::zip(found, residuals)) {
                    if (c.value.real() >= from) {
                        out.push_back({c.value, c.candidates.size(), residual});
                    }
                }
                // The real parts of a conjugate pair differ by rounding; one number for both keeps the order simple.
                std::ranges::sort(out, precedes);
                for (const auto& [a, b] : std::views::zip(out, out | std::views::drop(1))) {
                    if (a.value.real() - b.value.real() < 1e-11 * (1.0 + std::abs(a.value)) && a.value.imag() < b.value.imag()) {
                        std::swap(a, b);
                    }
                }
                return out;
            });
        });
    });
}

// The number of points for which exp(z s) is close to a polynomial of that degree, |z| <= bound.
auto first_points(const LinearDelaySystem& s, double bound) -> std::size_t {
    return static_cast<std::size_t>(16.0 + std::min(0.7 * bound * longest_delay(s), 1000.0));
}

// Where the sum of the norms of late_slopes is still well below its limit.
auto neutral_line(const LinearDelaySystem& s) -> double {
    double line = 0.0;
    if (weight_of(s.late_slopes, 0.0) == 0.0) {
        return -std::numeric_limits<double>::infinity();
    }
    for (double step = 8.0 / longest_delay(s); step > 1e-4 / longest_delay(s); step /= 2.0) {
        for (int k = 0; k < 1000 && weight_of(s.late_slopes, line - step) < 0.9 * kNeutralLimit; ++k) {
            line -= step;
        }
    }
    return line;
}

}  // namespace

auto delay_characteristic(const LinearDelaySystem& system, ComplexDouble z) -> Result<DenseMatrix> {
    if (!is_proper(system) || !std::isfinite(std::abs(z))) {
        return make_error<DenseMatrix>(MathError::domain_error);
    }
    DenseMatrix m = characteristic(system, z, false);
    return std::isfinite(norm_of(m)) ? Result<DenseMatrix>{std::move(m)} : make_error<DenseMatrix>(MathError::overflow);
}

auto delay_roots(const LinearDelaySystem& system, double from) -> Result<std::vector<DelayRoot>> {
    if (!is_proper(system) || !std::isfinite(from)) {
        return make_error<Roots>(MathError::domain_error);
    }
    const std::size_t n = system.instant.rows();
    if (n > kMostSize) {
        return make_error<Roots>(MathError::not_implemented);
    }
    return root_bound(system, from).and_then([&](double bound) {
        Result<Roots> last = make_error<Roots>(MathError::not_implemented);
        for (std::size_t points = first_points(system, bound); points * n <= kMostUnknowns; points += points / 2) {
            last = roots_with(system, from, points);
            if (last || last == std::unexpected(MathError::not_implemented)) {
                return last;
            }
        }
        return last;
    });
}

auto delay_stability(const LinearDelaySystem& system) -> Result<DelayStability> {
    if (!is_proper(system)) {
        return make_error<DelayStability>(MathError::domain_error);
    }
    const std::size_t n = system.instant.rows();
    if (n > kMostSize) {
        return make_error<DelayStability>(MathError::not_implemented);
    }
    return root_bound(system, 0.0)
        .and_then([&](double bound) { return discrete_roots(system, std::min(first_points(system, bound), kMostUnknowns / n)); })
        .and_then([&](const std::vector<Complex>& guesses) {
            const double rightmost = std::ranges::max(guesses | std::views::transform([](Complex z) { return z.real(); }));
            const double from = std::max(rightmost - 0.1 / longest_delay(system), neutral_line(system));
            return delay_roots(system, from).transform([&](const Roots& all) {
                if (all.empty()) {
                    return DelayStability{from < -1e-8 ? std::optional{true} : std::nullopt, from, false, {}};
                }
                const double abscissa = all.front().value.real();
                Roots top;
                std::ranges::copy_if(all, std::back_inserter(top), [&](const DelayRoot& r) { return r.value.real() >= abscissa - 1e-6; });
                return DelayStability{std::abs(abscissa) <= 1e-8 ? std::nullopt : std::optional{abscissa < 0.0}, abscissa, true, top};
            });
        });
}

}  // namespace nimblecas
