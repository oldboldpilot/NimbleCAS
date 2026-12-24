// @author Olumuyiwa Oluwasanmi

module nimblecas.floquet;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.odesolve;
import nimblecas.numeigen;
import nimblecas.special;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr double kPi = std::numbers::pi;

template <class T>
struct Square {
    std::size_t n = 0;
    std::vector<T> v;
    Square() = default;
    explicit Square(std::size_t size) : n(size), v(size * size) {}
    Square(std::size_t size, std::span<const T> values) : n(size), v(values.begin(), values.end()) {}
    [[nodiscard]] auto at(std::size_t i, std::size_t j) -> T& { return v.at(i * n + j); }
    [[nodiscard]] auto at(std::size_t i, std::size_t j) const -> const T& { return v.at(i * n + j); }
    [[nodiscard]] static auto identity(std::size_t size) -> Square {
        Square r(size);
        for (std::size_t i = 0; i < size; ++i) {
            r.at(i, i) = T{1};
        }
        return r;
    }
};
using Real = Square<double>;

template <class T>
auto times(const Square<T>& a, const Square<T>& b) -> Square<T> {
    Square<T> r(a.n);
    for (std::size_t i = 0; i < a.n; ++i) {
        for (std::size_t k = 0; k < a.n; ++k) {
            const T aik = a.at(i, k);
            for (std::size_t j = 0; j < a.n; ++j) {
                r.at(i, j) += aik * b.at(k, j);
            }
        }
    }
    return r;
}

template <class R>
auto norm(const R& values) -> double {
    double scale = 0.0;
    for (const auto& x : values) {
        scale = std::max(scale, std::abs(x));
    }
    if (!(scale > 0.0) || !std::isfinite(scale)) {
        return scale;
    }
    double sum = 0.0;
    for (const auto& x : values) {
        const double r = std::abs(x) / scale;
        sum += r * r;
    }
    return scale * std::sqrt(sum);
}

auto finite_values(std::span<const double> values) -> bool {
    return std::ranges::all_of(values, [](double x) { return std::isfinite(x); });
}
auto finite_values(std::span<const Complex> values) -> bool {
    return std::ranges::all_of(values, [](Complex z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); });
}

template <class T>
auto difference(const std::vector<T>& a, const std::vector<T>& b) -> std::vector<T> {
    std::vector<T> r(a.size());
    std::ranges::transform(a, b, r.begin(), std::minus{});
    return r;
}

// Gaussian elimination with partial pivoting: a x = b for the columns of b. It returns log|det|
// and the sign (phase) of det, or nothing for a singular or non-finite matrix.
template <class T>
struct Solved {
    Square<T> x;
    double log_det;
    T phase;
};
template <class T>
auto eliminate(Square<T> a, Square<T> b) -> std::optional<Solved<T>> {
    const std::size_t n = a.n;
    double log_det = 0.0;
    T phase{1};
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t best = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(a.at(i, k)) > std::abs(a.at(best, k))) {
                best = i;
            }
        }
        if (best != k) {
            phase = -phase;
            for (std::size_t j = 0; j < n; ++j) {
                std::swap(a.at(k, j), a.at(best, j));
                std::swap(b.at(k, j), b.at(best, j));
            }
        }
        const T pivot = a.at(k, k);
        const double size = std::abs(pivot);
        if (!(size > 0.0) || !std::isfinite(size)) {
            return std::nullopt;
        }
        log_det += std::log(size);
        phase *= pivot / size;
        for (std::size_t i = k + 1; i < n; ++i) {
            const T factor = a.at(i, k) / pivot;
            if (factor == T{}) {
                continue;
            }
            for (std::size_t j = k; j < n; ++j) {
                a.at(i, j) -= factor * a.at(k, j);
            }
            for (std::size_t j = 0; j < n; ++j) {
                b.at(i, j) -= factor * b.at(k, j);
            }
        }
    }
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = n; i-- > 0;) {
            T value = b.at(i, j);
            for (std::size_t k = i + 1; k < n; ++k) {
                value -= a.at(i, k) * b.at(k, j);
            }
            b.at(i, j) = value / a.at(i, i);
        }
    }
    return Solved<T>{std::move(b), log_det, phase};
}

template <class T>
auto inverse(const Square<T>& a) -> std::optional<Solved<T>> {
    return eliminate(a, Square<T>::identity(a.n));
}

auto check_shape(std::span<const double> m, std::size_t n) -> Result<void> {
    if (n == 0) {
        return make_error<void>(MathError::domain_error);
    }
    if (n > max_floquet_dimension) {
        return make_error<void>(MathError::not_implemented);
    }
    if (m.size() != n * n || !finite_values(m)) {
        return make_error<void>(MathError::domain_error);
    }
    return {};
}

// --- Integration --------------------------------------------------------------

// Phi' = A Phi, row by row, followed by the integral of tr A.
auto variational(const PeriodicCoefficient& a, std::size_t n) -> OdeRhs {
    return [&a, n, buffer = std::make_shared<std::vector<double>>(n * n)](
               double t, std::span<const double> y, std::span<double> dydt) -> Result<void> {
        std::ranges::fill(*buffer, 0.0);
        if (auto r = a(t, *buffer); !r) {
            return r;
        }
        double trace = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            auto out = dydt.subspan(i * n, n);
            std::ranges::fill(out, 0.0);
            const auto row = std::span<const double>{*buffer}.subspan(i * n, n);
            trace += row[i];
            for (std::size_t k = 0; k < n; ++k) {
                const double aik = row[k];
                std::ranges::transform(out, y.subspan(k * n, n), out.begin(),
                                       [aik](double s, double p) { return s + aik * p; });
            }
        }
        dydt.back() = trace;
        return {};
    };
}

struct Run {
    OdeSolution solution;
    std::vector<double> end;
};

auto run_once(const PeriodicCoefficient& a, std::size_t n, double period, double tolerance,
              std::size_t steps, std::size_t max_steps) -> Result<Run> {
    std::vector<double> y0(n * n + 1, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        y0.at(i * n + i) = 1.0;
    }
    OdeOptions options;
    options.max_steps = max_steps;
    if (steps == 0) {
        options.method = OdeMethod::dop853;
        options.relative = tolerance;
        options.absolute = tolerance * 1e-3;
    } else {
        options.method = OdeMethod::gauss6;
        options.initial_step = period / static_cast<double>(steps);
        options.relative = 1e-14;
        options.absolute = 1e-15;
        options.max_steps = std::max(max_steps, 2 * steps);
        options.jacobian = [&a, n](double t, std::span<const double>,
                                   std::span<double> jacobian) -> Result<void> {
            std::vector<double> values(n * n, 0.0);
            if (auto r = a(t, values); !r) {
                return r;
            }
            const std::size_t size = n * n + 1;
            std::ranges::fill(jacobian, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    const auto row = jacobian.subspan((i * n + j) * size, size);
                    for (std::size_t k = 0; k < n; ++k) {
                        const std::size_t column = k * n + j;
                        row[column] = values.at(i * n + k);
                    }
                }
            }
            return {};
        };
    }
    return solve_ivp(variational(a, n), 0.0, y0, period, options).and_then([&](auto solution) -> Result<Run> {
        auto end = solution.final_state();
        if (!finite_values(end)) {
            return make_error<Run>(MathError::overflow);
        }
        return Run{std::move(solution), std::move(end)};
    });
}

// --- Separation of the spectrum from a circle ----------------------------------

// True if no matrix within `error` (Frobenius) of m has an eigenvalue of modulus `radius`. The
// smallest singular value of m - z I, bounded below by 1 / ||(m - z I)^-1||_F, is 1-Lipschitz in z,
// which covers each arc from its midpoint. The upper half suffices, m being real.
auto separated(const Real& m, double radius, double error) -> bool {
    Square<Complex> shifted(m.n);
    const auto margin = [&](double angle) -> double {
        std::ranges::transform(m.v, shifted.v.begin(), [](double x) { return Complex{x, 0.0}; });
        const Complex z = std::polar(radius, angle);
        for (std::size_t i = 0; i < m.n; ++i) {
            shifted.at(i, i) -= z;
        }
        const auto inv = inverse(shifted);
        if (!inv) {
            return 0.0;
        }
        const double size = norm(inv->x.v);
        return std::isfinite(size) && size > 0.0 ? 1.0 / size : 0.0;
    };
    constexpr int kInitial = 32;
    std::vector<std::pair<double, double>> arcs;  // midpoint and half width, in angle
    for (int k = 0; k < kInitial; ++k) {
        const double half = kPi / (2.0 * kInitial);
        arcs.emplace_back((2 * k + 1) * half, half);
    }
    for (int budget = 4000; !arcs.empty(); --budget) {
        const auto [mid, half] = arcs.back();
        arcs.pop_back();
        const double value = margin(mid);
        if (budget <= 0 || !(value > error)) {
            return false;
        }
        if (value - radius * half > error) {
            continue;
        }
        arcs.emplace_back(mid - half / 2.0, half / 2.0);
        arcs.emplace_back(mid + half / 2.0, half / 2.0);
    }
    return true;
}

auto verdict_of(const Real& m, double error) -> Result<FloquetVerdict> {
    return floquet_multipliers(m.v, m.n).and_then([&](const auto& values) -> Result<FloquetVerdict> {
        const double used = error + 8.0 * kEps * static_cast<double>(m.n) * norm(m.v);
        const auto count = [&](auto pred) {
            return static_cast<std::size_t>(std::ranges::count_if(values, pred));
        };
        FloquetVerdict out{.stability = FloquetStability::undecided,
                           .spectral_radius = std::abs(values.front()),
                           .inside = count([](Complex z) { return std::abs(z) < 1.0; }),
                           .outside = count([](Complex z) { return std::abs(z) > 1.0; }),
                           .circle_separated = separated(m, 1.0, used)};
        if (out.circle_separated) {
            out.stability = out.outside == 0 ? FloquetStability::asymptotically_stable
                                             : FloquetStability::unstable;
            return std::move(out);
        }
        // A multiplier beyond a larger circle that the error cannot move across.
        int tries = 0;
        for (const Complex& z : values) {
            const double size = std::abs(z);
            if (!(size > 1.0) || ++tries > 3) {
                break;
            }
            if (separated(m, 0.5 * (1.0 + size), used)) {
                out.stability = FloquetStability::unstable;
                break;
            }
        }
        return std::move(out);
    });
}

// --- Exponential and logarithm -------------------------------------------------

template <class T>
auto exponential(Square<T> a) -> std::optional<Square<T>> {
    const double size = norm(a.v);
    if (!std::isfinite(size) || size > 1e4) {
        return std::nullopt;
    }
    const int squarings = size > 0.5 ? static_cast<int>(std::ceil(std::log2(size / 0.5))) : 0;
    for (T& x : a.v) {
        x *= std::ldexp(1.0, -squarings);
    }
    Square<T> sum = Square<T>::identity(a.n);
    Square<T> term = sum;
    for (int k = 1; k <= 18; ++k) {
        term = times(term, a);
        for (T& x : term.v) {
            x /= static_cast<double>(k);
        }
        std::ranges::transform(sum.v, term.v, sum.v.begin(), std::plus{});
    }
    for (int k = 0; k < squarings; ++k) {
        sum = times(sum, sum);
    }
    if (!finite_values(sum.v)) {
        return std::nullopt;
    }
    return sum;
}

// The principal square root by the Denman-Beavers iteration with determinantal scaling.
template <class T>
auto square_root(const Square<T>& a) -> std::optional<Square<T>> {
    Square<T> y = a;
    Square<T> z = Square<T>::identity(a.n);
    double previous = std::numeric_limits<double>::infinity();
    for (int k = 0; k < 100; ++k) {
        const auto yi = inverse(y);
        const auto zi = inverse(z);
        if (!yi || !zi) {
            return std::nullopt;
        }
        double mu = std::exp(-(yi->log_det + zi->log_det) / (2.0 * static_cast<double>(a.n)));
        if (previous < 1e-2 || !std::isfinite(mu) || !(mu > 0.0)) {
            mu = 1.0;
        }
        Square<T> next_y = y;
        Square<T> next_z = z;
        std::ranges::transform(y.v, zi->x.v, next_y.v.begin(),
                               [mu](T p, T q) { return 0.5 * (mu * p + q / mu); });
        std::ranges::transform(z.v, yi->x.v, next_z.v.begin(),
                               [mu](T p, T q) { return 0.5 * (mu * p + q / mu); });
        const double change = norm(difference(next_y.v, y.v)) / norm(next_y.v);
        y = std::move(next_y);
        z = std::move(next_z);
        if (!std::isfinite(change)) {
            return std::nullopt;
        }
        // Rounding stops the convergence short of epsilon for an ill-conditioned matrix.
        if (change < 1e-15 || (change < 1e-7 && change >= previous)) {
            return y;
        }
        previous = change;
    }
    return std::nullopt;
}

// Inverse scaling and squaring.
template <class T>
auto logarithm(Square<T> a) -> std::optional<Square<T>> {
    const Square<T> one = Square<T>::identity(a.n);
    int roots = 0;
    while (norm(difference(a.v, one.v)) > 0.25) {
        auto next = square_root(a);
        if (!next || ++roots > 60) {
            return std::nullopt;
        }
        a = std::move(*next);
    }
    Square<T> e = a;
    std::ranges::transform(a.v, one.v, e.v.begin(), std::minus{});
    Square<T> power = e;
    Square<T> sum = e;
    for (int k = 2; k <= 30; ++k) {
        power = times(power, e);
        const double factor = (k % 2 == 0 ? -1.0 : 1.0) / k;
        std::ranges::transform(sum.v, power.v, sum.v.begin(),
                               [factor](T s, T p) { return s + factor * p; });
    }
    for (T& x : sum.v) {
        x *= std::ldexp(1.0, roots);
    }
    return sum;
}

// The spectral projector onto the eigenvalues of m on the negative real axis, by the trapezoidal
// rule for the integral of the resolvent round each cluster of them. Zero when there are none.
auto negative_projector(const Real& m, std::span<const Complex> values) -> std::optional<Real> {
    const auto is_negative = [](Complex z) {
        return z.real() < 0.0 && std::abs(z.imag()) <= 1e-5 * std::abs(z);
    };
    std::vector<double> negative;
    for (const Complex& z : values) {
        if (is_negative(z)) {
            negative.push_back(z.real());
        }
    }
    std::ranges::sort(negative);
    Real total(m.n);
    auto first = negative.begin();
    while (first != negative.end()) {
        auto last = std::next(first);
        while (last != negative.end() && *last - *std::prev(last) <= 1e-4 * std::abs(*first)) {
            ++last;
        }
        const double centre = 0.5 * (*first + *std::prev(last));
        const double low = *first - 2e-5 * std::abs(*first);
        const double high = *std::prev(last) + 2e-5 * std::abs(*std::prev(last));
        double inner = 0.0;
        double outer = 2.0 * std::abs(centre);
        for (const Complex& z : values) {
            const double distance = std::abs(z - centre);
            if (is_negative(z) && z.real() >= low && z.real() <= high) {
                inner = std::max(inner, distance);
            } else {
                outer = std::min(outer, distance);
            }
        }
        if (!(inner < 0.5 * outer)) {
            return std::nullopt;
        }
        const double radius = std::sqrt(std::max(inner, 0.04 * outer) * outer);
        constexpr int kPoints = 160;
        for (int k = 0; k < kPoints; ++k) {
            const Complex offset = std::polar(radius, 2.0 * kPi * (k + 0.5) / kPoints);
            Square<Complex> shifted(m.n);
            std::ranges::transform(m.v, shifted.v.begin(), [](double x) { return Complex{-x, 0.0}; });
            for (std::size_t i = 0; i < m.n; ++i) {
                shifted.at(i, i) += centre + offset;
            }
            const auto resolvent = inverse(shifted);
            if (!resolvent) {
                return std::nullopt;
            }
            std::ranges::transform(total.v, resolvent->x.v, total.v.begin(),
                                   [offset](double s, Complex r) {
                                       return s + (offset * r).real() / kPoints;
                                   });
        }
        first = last;
    }
    return total;
}

// --- Symmetric eigenvalues -----------------------------------------------------

// Cyclic Jacobi, increasing order.
auto symmetric_eigenvalues(Real a) -> std::optional<std::vector<double>> {
    const double size = norm(a.v);
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0.0;
        for (std::size_t p = 0; p < a.n; ++p) {
            for (std::size_t q = p + 1; q < a.n; ++q) {
                off = std::max(off, std::abs(a.at(p, q)));
            }
        }
        if (off <= kEps * size) {
            std::vector<double> out(a.n);
            for (std::size_t i = 0; i < a.n; ++i) {
                out.at(i) = a.at(i, i);
            }
            std::ranges::sort(out);
            return out;
        }
        for (std::size_t p = 0; p < a.n; ++p) {
            for (std::size_t q = p + 1; q < a.n; ++q) {
                const double apq = a.at(p, q);
                if (std::abs(apq) <= 0.1 * kEps * size) {
                    a.at(p, q) = a.at(q, p) = 0.0;
                    continue;
                }
                const double theta = (a.at(q, q) - a.at(p, p)) / (2.0 * apq);
                const double t = std::copysign(1.0, theta) / (std::abs(theta) + std::hypot(theta, 1.0));
                const double c = 1.0 / std::hypot(t, 1.0);
                const double s = t * c;
                for (std::size_t k = 0; k < a.n; ++k) {
                    const double akp = a.at(k, p);
                    const double akq = a.at(k, q);
                    a.at(k, p) = c * akp - s * akq;
                    a.at(k, q) = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < a.n; ++k) {
                    const double apk = a.at(p, k);
                    const double aqk = a.at(q, k);
                    a.at(p, k) = c * apk - s * aqk;
                    a.at(q, k) = s * apk + c * aqk;
                }
                a.at(p, q) = a.at(q, p) = 0.0;
            }
        }
    }
    return std::nullopt;
}

// Eigenvalues of -y'' - 2 sum theta cos(2 j x) y on the exponentials e^{ikx}, |k| <= reach: the
// even and the odd k do not couple.
auto fourier_spectrum(std::span<const double> theta, int reach) -> std::optional<std::vector<double>> {
    std::vector<double> all;
    for (const int parity : {0, 1}) {
        std::vector<int> harmonics;
        for (int k = -reach; k <= reach; ++k) {
            if (std::abs(k % 2) == parity) {
                harmonics.push_back(k);
            }
        }
        Real h(harmonics.size());
        for (std::size_t r = 0; r < h.n; ++r) {
            h.at(r, r) = static_cast<double>(harmonics.at(r)) * harmonics.at(r);
            for (std::size_t c = 0; c < h.n; ++c) {
                const auto j = static_cast<std::size_t>(std::abs(harmonics.at(r) - harmonics.at(c)) / 2);
                if (j >= 1 && j <= theta.size()) {
                    h.at(r, c) = -theta.subspan(j - 1).front();
                }
            }
        }
        const auto values = symmetric_eigenvalues(std::move(h));
        if (!values) {
            return std::nullopt;
        }
        all.insert(all.end(), values->begin(), values->end());
    }
    std::ranges::sort(all);
    return all;
}

// --- Mathieu regions -----------------------------------------------------------

constexpr int kTopTongue = 40;

struct Edges {
    double a0;
    std::vector<ResonanceTongue> tongues;  // 1, 2, ...
};

auto edges_up_to(double q, double a_max) -> Result<Edges> {
    return mathieu_a(0, q).and_then([&](const auto& a0) -> Result<Edges> {
        Edges out{.a0 = a0, .tongues = {}};
        return try_find_first(std::views::iota(1), [&](int n) -> Result<std::optional<Edges>> {
            if (!out.tongues.empty() && out.tongues.back().lower > a_max + 1.0) {
                return std::move(out);
            }
            if (n > kTopTongue + 1) {
                return std::move(out);
            }
            return zip_results(mathieu_a(n, q), mathieu_b(n, q)).and_then(unpacked([&](const auto& a, const auto& b) -> Result<std::optional<Edges>> {
                out.tongues.push_back({std::min(a, b), std::max(a, b)});
                return {};
            }));
        }).and_then([&](auto decided) -> Result<Edges> { return *std::move(decided); });
    });
}

auto region_of(const Edges& edges, double a, double q) -> Result<MathieuRegion> {
    const double slack = 1e-9 * (1.0 + std::abs(a) + std::abs(q));
    if (a < edges.a0 - slack) {
        return MathieuRegion{MathieuKind::tongue, 0};
    }
    if (a <= edges.a0 + slack) {
        return MathieuRegion{MathieuKind::boundary, 0};
    }
    int n = 0;
    for (const ResonanceTongue& t : edges.tongues) {
        ++n;
        if (n > kTopTongue) {
            break;
        }
        if (a < t.lower - slack) {
            return MathieuRegion{MathieuKind::stable_band, n - 1};
        }
        if (a <= t.lower + slack || std::abs(a - t.upper) <= slack) {
            return MathieuRegion{MathieuKind::boundary, n};
        }
        if (a < t.upper) {
            return MathieuRegion{MathieuKind::tongue, n};
        }
    }
    return make_error<MathieuRegion>(MathError::not_implemented);
}

auto valid_q(double q) -> bool { return std::isfinite(q) && std::abs(q) <= 500.0; }
// The characteristic values come from nimblecas.special, which stops at |q| = 400.
auto valid_region_q(double q) -> bool { return std::isfinite(q) && std::abs(q) <= 400.0; }

auto grid_point(double low, double high, std::size_t k, std::size_t count) -> double {
    return std::lerp(low, high, static_cast<double>(k) / static_cast<double>(count - 1));
}

}  // namespace

// --- Monodromy -----------------------------------------------------------------

auto monodromy(const PeriodicCoefficient& a, std::size_t dimension, double period,
               const MonodromyOptions& options) -> Result<Monodromy> {
    using Out = Monodromy;
    const std::size_t n = dimension;
    if (n == 0 || !a || !(period > 0.0) || !std::isfinite(period) || !(options.tolerance > 0.0) ||
        !(options.tolerance < 1.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > max_floquet_dimension || (options.symplectic_steps > 0 && n > 8)) {
        return make_error<Out>(MathError::not_implemented);
    }
    const std::size_t steps = options.symplectic_steps;
    if (steps > 100'000) {
        return make_error<Out>(MathError::domain_error);
    }
    return run_once(a, n, period, std::min(options.tolerance * 100.0, 1e-3), steps,
                           options.max_steps).and_then([&](const auto& coarse) -> Result<Out> {
        return run_once(a, n, period, options.tolerance, 2 * steps, options.max_steps).and_then([&](auto fine) -> Result<Out> {
            std::vector<double> matrix(fine.end.begin(), std::prev(fine.end.end()));
            const std::vector<double> other(coarse.end.begin(), std::prev(coarse.end.end()));
            double largest = 1.0;
            for (std::size_t node = 0; node < fine.solution.times().size(); ++node) {
                const auto state = fine.solution.state(node);
                if (state) {
                    largest = std::max(largest, norm(std::span<const double>{*state}.first(n * n)));
                }
            }
            const double rounding = 4.0 * kEps * largest *
                                    std::sqrt(static_cast<double>(fine.solution.times().size() * n));
            const double error = norm(difference(matrix, other)) + rounding;
            if (!std::isfinite(error)) {
                return make_error<Out>(MathError::overflow);
            }
            return Out{n, period, std::move(matrix), error, fine.end.back(), std::move(fine.solution)};
        });
    });
}

auto Monodromy::liouville_defect() const -> Result<double> {
    const Real m(dimension_, matrix_);
    const auto solved = inverse(m);
    if (!solved) {
        return make_error<double>(MathError::undefined_value);
    }
    const double value = std::abs(solved->phase * std::exp(solved->log_det - trace_integral_) - 1.0);
    if (!std::isfinite(value)) {
        return make_error<double>(MathError::overflow);
    }
    return value;
}

auto Monodromy::fundamental(double t) const -> Result<std::vector<double>> {
    if (!(t >= 0.0 && t <= period_)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    return solution_.at(t).and_then([&](auto state) -> Result<std::vector<double>> {
        state.pop_back();
        return state;
    });
}

auto principal_fundamental_matrix(const PeriodicCoefficient& a, std::size_t dimension, double t0,
                                  double t, const MonodromyOptions& options)
    -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (dimension == 0 || !a || !std::isfinite(t0) || !std::isfinite(t)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (dimension > max_floquet_dimension) {
        return make_error<Out>(MathError::not_implemented);
    }
    if (t == t0) {
        return Real::identity(dimension).v;
    }
    // Psi(s) = Phi(t0 +- s, t0) solves Psi' = +-A(t0 +- s) Psi.
    const double way = t > t0 ? 1.0 : -1.0;
    const PeriodicCoefficient shifted = [&a, t0, way](double s, std::span<double> out) -> Result<void> {
        return a(t0 + way * s, out).transform([&] {
            std::ranges::for_each(out, [way](double& x) { x *= way; });
        });
    };
    return monodromy(shifted, dimension, std::abs(t - t0), options).transform([](const Monodromy& m) {
        return Out(m.matrix().begin(), m.matrix().end());
    });
}

auto symplectic_defect(std::span<const double> m, std::size_t dimension) -> Result<double> {
    return check_shape(m, dimension).and_then([&]() -> Result<double> {
        if (dimension % 2 != 0) {
            return make_error<double>(MathError::domain_error);
        }
        const std::size_t half = dimension / 2;
        const Real a(dimension, m);
        Real defect(dimension);
        for (std::size_t i = 0; i < dimension; ++i) {
            for (std::size_t j = 0; j < dimension; ++j) {
                double sum = 0.0;
                for (std::size_t k = 0; k < half; ++k) {
                    sum += a.at(k, i) * a.at(k + half, j) - a.at(k + half, i) * a.at(k, j);
                }
                const double wanted = j == i + half ? 1.0 : (i == j + half ? -1.0 : 0.0);
                defect.at(i, j) = sum - wanted;
            }
        }
        const double value = norm(defect.v);
        if (!std::isfinite(value)) {
            return make_error<double>(MathError::overflow);
        }
        return value;
    });
}

auto floquet_multipliers(std::span<const double> m, std::size_t dimension)
    -> Result<std::vector<Complex>> {
    return check_shape(m, dimension).and_then([&]() -> Result<std::vector<Complex>> {
        // Scaled so that the sums of squares of the QR sweeps neither overflow nor vanish.
        double scale = 0.0;
        for (const double x : m) {
            scale = std::max(scale, std::abs(x));
        }
        if (scale == 0.0) {
            return std::vector<Complex>(dimension);
        }
        int exponent = 0;
        std::frexp(scale, &exponent);
        std::vector<double> scaled(m.begin(), m.end());
        for (double& x : scaled) {
            x = std::ldexp(x, -exponent);
        }
        return eigenvalues_qr(scaled, dimension, 1e-15, 200).and_then([&](auto values) -> Result<std::vector<Complex>> {
            for (Complex& z : values) {
                z = {std::ldexp(z.real(), exponent), std::ldexp(z.imag(), exponent)};
                if (!std::isfinite(std::abs(z))) {
                    return make_error<std::vector<Complex>>(MathError::overflow);
                }
            }
            std::ranges::sort(values, [](Complex p, Complex q) {
                return std::tuple{std::abs(p), p.real(), p.imag()} > std::tuple{std::abs(q), q.real(), q.imag()};
            });
            return values;
        });
    });
}

auto floquet_exponents(std::span<const Complex> multipliers, double period)
    -> Result<std::vector<Complex>> {
    using Out = std::vector<Complex>;
    if (!(period > 0.0) || !std::isfinite(period)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    for (const Complex& z : multipliers) {
        const double size = std::abs(z);
        if (!(size > 0.0) || !std::isfinite(size)) {
            return make_error<Out>(MathError::domain_error);
        }
        double angle = std::arg(z);
        if (angle <= -kPi) {
            angle = kPi;
        }
        const Complex rho{std::log(size) / period, angle / period};
        if (!std::isfinite(rho.real()) || !std::isfinite(rho.imag())) {
            return make_error<Out>(MathError::overflow);
        }
        out.push_back(rho);
    }
    return out;
}

auto floquet_stability(std::span<const double> m, std::size_t dimension, double error)
    -> Result<FloquetVerdict> {
    return check_shape(m, dimension).and_then([&]() -> Result<FloquetVerdict> {
        if (!(error >= 0.0) || !std::isfinite(error)) {
            return make_error<FloquetVerdict>(MathError::domain_error);
        }
        return verdict_of(Real(dimension, m), error);
    });
}

// --- Floquet-Lyapunov -----------------------------------------------------------

auto floquet_factorisation(const Monodromy& solution) -> Result<FloquetFactorisation> {
    using Out = FloquetFactorisation;
    const std::size_t n = solution.dimension();
    const Real m(n, solution.matrix());
    if (!inverse(m)) {
        return make_error<Out>(MathError::domain_error);
    }
    return floquet_multipliers(m.v, n).and_then([&](const auto& values) -> Result<Out> {
        const auto projector = negative_projector(m, values);
        if (!projector) {
            return make_error<Out>(MathError::not_converged);
        }
        Real half_turn = Real::identity(n);
        std::ranges::transform(half_turn.v, projector->v, half_turn.v.begin(),
                               [](double i, double p) { return i - 2.0 * p; });
        const bool turned = norm(projector->v) > 0.5;
        if (!turned) {
            half_turn = Real::identity(n);
        }
        const std::size_t multiple = turned ? 2 : 1;
        auto log = logarithm(times(m, half_turn));
        if (!log) {
            return make_error<Out>(MathError::not_converged);
        }
        Real r = std::move(*log);
        for (double& x : r.v) {
            x /= solution.period();
        }
        Real whole = r;
        for (double& x : whole.v) {
            x *= solution.period() * static_cast<double>(multiple);
        }
        const auto back = exponential(std::move(whole));
        const Real power = turned ? times(m, m) : m;
        if (!back || !finite_values(power.v)) {
            return make_error<Out>(MathError::overflow);
        }
        const double residual = norm(difference(back->v, power.v)) / norm(power.v);
        if (!(residual <= 1e-6)) {
            return make_error<Out>(MathError::not_converged);
        }
        return Out{solution, std::move(r.v), multiple, std::move(half_turn.v), residual};
    });
}

auto FloquetFactorisation::periodic_factor(double t) const -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (!std::isfinite(t)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double period = solution_.period();
    const double turns = std::floor(t / period);
    const double tau = std::clamp(t - turns * period, 0.0, period);
    return solution_.fundamental(tau).and_then([&](const auto& phi) -> Result<Out> {
        const std::size_t n = solution_.dimension();
        Real p(n, phi);
        if (std::fmod(std::abs(turns), 2.0) == 1.0) {
            p = times(p, Real(n, half_turn_));
        }
        Real back(n, exponent_);
        for (double& x : back.v) {
            x *= -tau;
        }
        const auto e = exponential(std::move(back));
        if (!e) {
            return make_error<Out>(MathError::overflow);
        }
        p = times(p, *e);
        if (!finite_values(p.v)) {
            return make_error<Out>(MathError::overflow);
        }
        return std::move(p.v);
    });
}

auto complex_floquet_factorisation(const Monodromy& solution) -> Result<ComplexFloquetFactorisation> {
    using Out = ComplexFloquetFactorisation;
    const std::size_t n = solution.dimension();
    const Real m(n, solution.matrix());
    if (!inverse(m)) {
        return make_error<Out>(MathError::domain_error);
    }
    return floquet_multipliers(m.v, n).and_then([&](const std::vector<Complex>& values) -> Result<Out> {
        // The branch of the logarithm is cut through the widest gap between the arguments.
        std::vector<double> angles;
        std::ranges::transform(values, std::back_inserter(angles), [](Complex z) { return std::arg(z); });
        std::ranges::sort(angles);
        double gap = angles.front() + 2.0 * kPi - angles.back();
        double cut = angles.back() + 0.5 * gap;
        for (auto it = std::next(angles.begin()); it != angles.end(); ++it) {
            const double width = *it - *std::prev(it);
            if (width > gap) {
                gap = width;
                cut = *std::prev(it) + 0.5 * width;
            }
        }
        const double turn = cut - kPi;
        Square<Complex> rotated(n);
        std::ranges::transform(m.v, rotated.v.begin(),
                               [turn](double x) { return x * std::polar(1.0, -turn); });
        auto log = logarithm(std::move(rotated));
        if (!log) {
            return make_error<Out>(MathError::not_converged);
        }
        Square<Complex> b = std::move(*log);
        for (std::size_t i = 0; i < n; ++i) {
            b.at(i, i) += Complex{0.0, turn};
        }
        Square<Complex> whole = b;
        for (Complex& z : b.v) {
            z /= solution.period();
        }
        const auto back = exponential(std::move(whole));
        if (!back) {
            return make_error<Out>(MathError::overflow);
        }
        std::vector<Complex> target(m.v.begin(), m.v.end());
        const double residual = norm(difference(back->v, target)) / norm(target);
        if (!(residual <= 1e-6)) {
            return make_error<Out>(MathError::not_converged);
        }
        return Out{solution, std::move(b.v), residual};
    });
}

auto ComplexFloquetFactorisation::periodic_factor(double t) const -> Result<std::vector<Complex>> {
    using Out = std::vector<Complex>;
    if (!std::isfinite(t)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double period = solution_.period();
    const double tau = std::clamp(t - std::floor(t / period) * period, 0.0, period);
    const std::size_t n = solution_.dimension();
    return solution_.fundamental(tau).and_then([&](const std::vector<double>& phi) -> Result<Out> {
        Square<Complex> back(n, std::span<const Complex>{exponent_});
        for (Complex& z : back.v) {
            z *= -tau;
        }
        const auto e = exponential(std::move(back));
        if (!e) {
            return make_error<Out>(MathError::overflow);
        }
        Square<Complex> p(n);
        std::ranges::transform(phi, p.v.begin(), [](double x) { return Complex{x, 0.0}; });
        p = times(p, *e);
        if (!finite_values(p.v)) {
            return make_error<Out>(MathError::overflow);
        }
        return std::move(p.v);
    });
}

// --- Hamiltonian spectrum ----------------------------------------------------------

namespace {

// An eigenvector of unit length by inverse iteration.
auto eigenvector(const Real& m, Complex value) -> std::optional<Square<Complex>> {
    Square<Complex> shifted(m.n);
    std::ranges::transform(m.v, shifted.v.begin(), [](double x) { return Complex{x, 0.0}; });
    const Complex shift = value + Complex{1.0, 1.0} * (1e-11 * (1.0 + std::abs(value)));
    for (std::size_t i = 0; i < m.n; ++i) {
        shifted.at(i, i) -= shift;
    }
    Square<Complex> v(m.n);  // the vector is the first column
    for (std::size_t i = 0; i < m.n; ++i) {
        v.at(i, 0) = Complex{1.0, 0.1 * static_cast<double>(i)};
    }
    for (int sweep = 0; sweep < 3; ++sweep) {
        auto solved = eliminate(shifted, v);
        if (!solved) {
            return std::nullopt;
        }
        v = std::move(solved->x);
        const double length = norm(v.v);
        if (!(length > 0.0) || !std::isfinite(length)) {
            return std::nullopt;
        }
        for (Complex& z : v.v) {
            z /= length;
        }
    }
    return v;
}

}  // namespace

auto hamiltonian_spectrum(std::span<const double> m, std::size_t dimension, double error)
    -> Result<HamiltonianSpectrum> {
    using Out = HamiltonianSpectrum;
    if (!(error >= 0.0) || !std::isfinite(error)) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto check = [&](double defect) -> Result<std::vector<Complex>> {
        const double size = norm(m);
        if (!(defect <= 1e-8 * (1.0 + size * size) + 4.0 * error * (1.0 + size))) {
            return make_error<std::vector<Complex>>(MathError::domain_error);
        }
        return floquet_multipliers(m, dimension);
    };
    const auto describe = [&](const std::vector<Complex>& values) -> Result<Out> {
        const Real a(dimension, m);
        const std::size_t half = dimension / 2;
        const double used = error + 8.0 * kEps * static_cast<double>(dimension) * norm(a.v);
        Out out{{}, 0.0, HamiltonianStability::undecided};
        std::vector<double> slack;
        for (const Complex& z : values) {
            double best = std::numeric_limits<double>::infinity();
            for (const Complex& w : values) {
                best = std::min(best, std::abs(z * w - 1.0));
            }
            out.reciprocal_defect = std::max(out.reciprocal_defect, best);
            const auto v = eigenvector(a, z);
            double form = 0.0;  // i v^H J v
            if (v) {
                Complex sum{};
                for (std::size_t i = 0; i < half; ++i) {
                    sum += std::conj(v->at(i, 0)) * v->at(i + half, 0) - std::conj(v->at(i + half, 0)) * v->at(i, 0);
                }
                form = (Complex{0.0, 1.0} * sum).real();
            }
            // The condition of the multiplier of a symplectic matrix is 1 / |v^H J v|.
            const double reach = std::abs(form) > 1e-6 ? 4.0 * used / std::abs(form) + 1e-9 : 0.0;
            const bool on = reach > 0.0 && std::abs(std::abs(z) - 1.0) <= reach;
            out.multipliers.push_back({z, on ? (form > 0.0 ? 1 : -1) : 0, on});
            slack.push_back(reach);
        }
        if (!std::isfinite(out.reciprocal_defect)) {
            return make_error<Out>(MathError::overflow);
        }
        bool strong = std::ranges::all_of(out.multipliers, &HamiltonianMultiplier::on_circle);
        for (std::size_t i = 0; strong && i < values.size(); ++i) {
            for (std::size_t j = i + 1; strong && j < values.size(); ++j) {
                const double apart = std::abs(values.at(i) - values.at(j));
                const bool opposite = out.multipliers.at(i).krein_signature != out.multipliers.at(j).krein_signature;
                // A repeated multiplier has only one of its eigenvectors examined here.
                strong = apart > (opposite ? 10.0 * (slack.at(i) + slack.at(j)) + 1e-6 : 1e-6);
            }
        }
        if (strong) {
            out.stability = HamiltonianStability::strongly_stable;
            return out;
        }
        return verdict_of(a, error).transform([&](const FloquetVerdict& verdict) {
            if (verdict.stability == FloquetStability::unstable) {
                out.stability = HamiltonianStability::unstable;
            }
            return out;
        });
    };
    return symplectic_defect(m, dimension).and_then(check).and_then(describe);
}

// --- Hill and Mathieu ------------------------------------------------------------

auto hill_discriminant(const ScalarPeriodic& q, double period, const MonodromyOptions& options)
    -> Result<HillResult> {
    if (!q) {
        return make_error<HillResult>(MathError::domain_error);
    }
    const PeriodicCoefficient a = [&q](double t, std::span<double> out) -> Result<void> {
        return q(t).transform([&](const auto& value) {
            out[0] = 0.0;
            out[1] = 1.0;
            out[2] = -value;
            out[3] = 0.0;
        });
    };
    return monodromy(a, 2, period, options).and_then([&](const auto& m) -> Result<HillResult> {
        const Real matrix(2, m.matrix());
        const double trace = matrix.at(0, 0) + matrix.at(1, 1);
        const double det = matrix.at(0, 0) * matrix.at(1, 1) - matrix.at(0, 1) * matrix.at(1, 0);
        const double error = 1.5 * m.error_estimate() + 8.0 * kEps * std::abs(trace);
        const double wronskian = std::abs(det - 1.0);
        if (!std::isfinite(trace) || !std::isfinite(wronskian)) {
            return make_error<HillResult>(MathError::overflow);
        }
        const double excess = std::abs(trace) - 2.0;
        const auto stability = excess > error    ? HillStability::unstable
                               : -excess > error ? HillStability::stable
                                                 : HillStability::undecided;
        return HillResult{trace, error, wronskian, stability};
    });
}

auto hill_determinant(double a, std::span<const double> theta, std::size_t size)
    -> Result<HillDeterminant> {
    using Out = HillDeterminant;
    if (!std::isfinite(a) || std::abs(a) > 1e4 || theta.size() > 32 || !finite_values(theta) ||
        size < 4 || size > 64 || std::ranges::any_of(theta, [](double x) { return std::abs(x) > 1e4; })) {
        return make_error<Out>(MathError::domain_error);
    }
    if (a >= -1e-6) {
        const double nearest = 2.0 * std::round(std::sqrt(std::max(a, 0.0)) / 2.0);
        if (std::abs(a - nearest * nearest) < 1e-6) {
            return make_error<Out>(MathError::domain_error);
        }
    }
    // s = (1 - cos pi sqrt a) / 2 as a squared sine of the distance to the nearest even square
    // root: the difference of 1 and the cosine loses every digit next to the poles a = k^2.
    const double root = std::sqrt(std::abs(a));
    const double even = 2.0 * std::round(0.5 * root);
    const double offset = a > 0.0 ? (a - even * even) / (root + even) : root;
    const double half = a >= 0.0 ? std::sin(0.5 * kPi * offset) : std::sinh(0.5 * kPi * offset);
    const double s = a >= 0.0 ? half * half : -half * half;
    const auto truncated = [&](std::size_t reach) -> std::optional<double> {
        const auto top = static_cast<long>(reach);
        Real d = Real::identity(2 * reach + 1);
        for (std::size_t r = 0; r < d.n; ++r) {
            const auto m = static_cast<double>(static_cast<long>(r) - top);
            for (std::size_t c = 0; c < d.n; ++c) {
                const auto j = static_cast<std::size_t>(std::abs(static_cast<long>(r) - static_cast<long>(c)));
                if (j >= 1 && j <= theta.size()) {
                    d.at(r, c) = theta.subspan(j - 1).front() / (a - 4.0 * m * m);
                }
            }
        }
        const auto solved = eliminate(d, Real(d.n));
        if (!solved) {
            return 0.0;  // an eigenvalue: the determinant vanishes
        }
        const double value = solved->phase * std::exp(solved->log_det);
        return std::isfinite(value) ? std::optional{value} : std::nullopt;
    };
    const auto d1 = truncated(size);
    const auto d2 = truncated(size + size / 2);
    const auto d3 = truncated(2 * size);
    if (!d1 || !d2 || !d3) {
        return make_error<Out>(MathError::overflow);
    }
    // The truncation error falls as reach^-3.
    const auto extrapolate = [](double coarse, double fine, double ratio) {
        const double weight = ratio * ratio * ratio;
        return fine + (fine - coarse) / (weight - 1.0);
    };
    const double x1 = static_cast<double>(size);
    const double x2 = static_cast<double>(size + size / 2);
    const double x3 = static_cast<double>(2 * size);
    const double r1 = extrapolate(*d1, *d2, x2 / x1);
    const double r2 = extrapolate(*d2, *d3, x3 / x2);
    const double trace = 2.0 - 4.0 * s * r2;
    const double error = 4.0 * std::abs(s) * (std::abs(r2 - r1) + 64.0 * kEps * std::abs(r2)) +
                         8.0 * kEps * std::abs(trace) +
                         16.0 * kEps * std::abs(4.0 * s * r2);  // rounding in s and in the pivots
    if (!std::isfinite(trace) || !std::isfinite(error)) {
        return make_error<Out>(MathError::overflow);
    }
    return Out{trace, error};
}

auto hill_characteristic_values(std::span<const double> theta, std::size_t count)
    -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (count == 0 || count > 64 || theta.size() > 16 || !finite_values(theta) ||
        std::ranges::any_of(theta, [](double x) { return std::abs(x) > 200.0; })) {
        return make_error<Out>(MathError::domain_error);
    }
    double strength = 0.0;
    for (const double x : theta) {
        strength += std::abs(x);
    }
    const int reach = static_cast<int>(count) + 4 * static_cast<int>(theta.size()) + 20 +
                      static_cast<int>(3.0 * std::sqrt(strength));
    auto coarse = fourier_spectrum(theta, reach);
    auto fine = fourier_spectrum(theta, reach + 12);
    if (!coarse || !fine) {
        return make_error<Out>(MathError::not_converged);
    }
    coarse->resize(count);
    fine->resize(count);
    const double scale = 1.0 + strength + static_cast<double>(count * count);
    for (std::size_t i = 0; i < count; ++i) {
        if (!(std::abs(coarse->at(i) - fine->at(i)) <= 1e-9 * scale)) {
            return make_error<Out>(MathError::not_converged);
        }
    }
    return std::move(*fine);
}

auto mathieu_discriminant(double a, double q) -> Result<HillResult> {
    if (!std::isfinite(a) || !valid_q(q) || std::abs(a) > 2000.0) {
        return make_error<HillResult>(MathError::domain_error);
    }
    return hill_discriminant(
        [a, q](double x) -> Result<double> { return a - 2.0 * q * std::cos(2.0 * x); }, kPi);
}

auto mathieu_region(double a, double q) -> Result<MathieuRegion> {
    if (!std::isfinite(a) || !valid_region_q(q)) {
        return make_error<MathieuRegion>(MathError::domain_error);
    }
    // Every characteristic value is within 2 |q| of a square.
    if (a > static_cast<double>(kTopTongue * kTopTongue) + 2.0 * std::abs(q)) {
        return make_error<MathieuRegion>(MathError::not_implemented);
    }
    return edges_up_to(q, a).and_then([&](const auto& edges) -> Result<MathieuRegion> { return region_of(edges, a, q); });
}

auto mathieu_exponent(double a, double q) -> Result<Complex> {
    return mathieu_region(a, q).and_then([&](const auto& region) -> Result<Complex> {
        const auto n = static_cast<double>(region.index);
        if (region.kind == MathieuKind::boundary) {
            return Complex{n, 0.0};
        }
        return mathieu_discriminant(a, q).and_then([&](const auto& d) -> Result<Complex> {
            const double half = 0.5 * d.discriminant;
            if (region.kind == MathieuKind::tongue) {
                return Complex{n, std::acosh(std::max(1.0, std::abs(half))) / kPi};
            }
            const double angle = std::acos(std::clamp(half, -1.0, 1.0)) / kPi;
            return Complex{region.index % 2 == 0 ? n + angle : n + 1.0 - angle, 0.0};
        });
    });
}

auto mathieu_stability_chart(double a_low, double a_high, std::size_t a_points, double q_low,
                             double q_high, std::size_t q_points) -> Result<StabilityChart> {
    using Out = StabilityChart;
    if (!std::isfinite(a_low) || !std::isfinite(a_high) || !valid_region_q(q_low) || !valid_region_q(q_high) ||
        !(a_low < a_high) || !(q_low < q_high) || a_points < 2 || q_points < 2 ||
        a_points > 1'000'000 || q_points > 1'000'000 / a_points) {
        return make_error<Out>(MathError::domain_error);
    }
    if (a_high > static_cast<double>(kTopTongue * kTopTongue)) {
        return make_error<Out>(MathError::not_implemented);
    }
    Out out;
    for (std::size_t i = 0; i < a_points; ++i) {
        out.a.push_back(grid_point(a_low, a_high, i, a_points));
    }
    return try_for_each(std::views::iota(0UZ, q_points), [&](std::size_t j) -> Result<void> {
        const double q = grid_point(q_low, q_high, j, q_points);
        out.q.push_back(q);
        return edges_up_to(q, a_high).and_then([&](const auto& edges) -> Result<void> {
            return try_for_each(out.a, [&](const double a) -> Result<void> {
                return region_of(edges, a, q).transform([&](const auto& region) { out.regions.push_back(region); });
            });
        });
    }).and_then([&]() -> Result<Out> { return std::move(out); });
}

auto mathieu_tongue(int n, double q) -> Result<ResonanceTongue> {
    if (n < 1 || !valid_region_q(q)) {
        return make_error<ResonanceTongue>(MathError::domain_error);
    }
    if (n > kTopTongue) {
        return make_error<ResonanceTongue>(MathError::not_implemented);
    }
    return zip_results(mathieu_a(n, q), mathieu_b(n, q)).and_then(unpacked([&](const auto& a, const auto& b) -> Result<ResonanceTongue> { return ResonanceTongue{std::min(a, b), std::max(a, b)}; }));
}

// --- Periodic orbits -------------------------------------------------------------

namespace {

struct Flow {
    std::vector<double> end;       // x(T)
    std::vector<double> monodromy;
};

auto flow(const OdeRhs& f, const OdeJacobian& jacobian, std::span<const double> x, double period,
          const MonodromyOptions& options, double tolerance) -> Result<Flow> {
    const std::size_t n = x.size();
    std::vector<double> y0(n + n * n, 0.0);
    std::ranges::copy(x, y0.begin());
    for (std::size_t i = 0; i < n; ++i) {
        y0.at(n + i * n + i) = 1.0;
    }
    std::vector<double> j(n * n);
    std::vector<double> shifted(n);
    std::vector<double> plus(n);
    std::vector<double> minus(n);
    const OdeRhs augmented = [&](double, std::span<const double> y, std::span<double> dydt) -> Result<void> {
        const auto state = y.first(n);
        if (auto r = f(0.0, state, dydt.first(n)); !r) {
            return r;
        }
        std::ranges::fill(j, 0.0);
        if (jacobian) {
            if (auto r = jacobian(0.0, state, j); !r) {
                return r;
            }
        } else {
            for (std::size_t k = 0; k < n; ++k) {
                std::ranges::copy(state, shifted.begin());
                const double at = state[k];
                const double h = 6e-6 * (1.0 + std::abs(at));
                shifted.at(k) = at + h;
                const double high = shifted.at(k);
                if (auto r = f(0.0, shifted, plus); !r) {
                    return r;
                }
                shifted.at(k) = at - h;
                const double width = high - shifted.at(k);
                if (auto r = f(0.0, shifted, minus); !r) {
                    return r;
                }
                for (std::size_t i = 0; i < n; ++i) {
                    j.at(i * n + k) = (plus.at(i) - minus.at(i)) / width;
                }
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            auto out = dydt.subspan(n + i * n, n);
            std::ranges::fill(out, 0.0);
            for (std::size_t k = 0; k < n; ++k) {
                const double jik = j.at(i * n + k);
                std::ranges::transform(out, y.subspan(n + k * n, n), out.begin(),
                                       [jik](double s, double p) { return s + jik * p; });
            }
        }
        return {};
    };
    OdeOptions ode;
    ode.method = OdeMethod::dop853;
    ode.relative = tolerance;
    ode.absolute = tolerance * 1e-2;
    ode.max_steps = options.max_steps;
    return solve_ivp(augmented, 0.0, y0, period, ode).and_then([&](const auto& solution) -> Result<Flow> {
        const auto end = solution.final_state();
        if (!finite_values(end)) {
            return make_error<Flow>(MathError::overflow);
        }
        const auto all = std::span<const double>{end};
        return Flow{{all.begin(), all.begin() + static_cast<std::ptrdiff_t>(n)},
                    {all.begin() + static_cast<std::ptrdiff_t>(n), all.end()}};
    });
}

}  // namespace

auto orbit_monodromy(const OdeRhs& f, std::span<const double> point, double period,
                     const PeriodicOrbitOptions& options) -> Result<OrbitMonodromy> {
    using Out = OrbitMonodromy;
    const std::size_t n = point.size();
    const double tolerance = options.integration.tolerance;
    if (!f || n == 0 || !finite_values(point) || !(period > 0.0) || !std::isfinite(period) ||
        !(tolerance > 0.0) || !(tolerance < 1.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > max_floquet_dimension) {
        return make_error<Out>(MathError::not_implemented);
    }
    const auto at = [&](double accuracy) {
        return flow(f, options.jacobian, point, period, options.integration, accuracy);
    };
    return at(tolerance).and_then([&](Flow fine) {
        return at(std::min(tolerance * 100.0, 1e-3)).transform([&](const Flow& loose) {
            const double size = norm(fine.monodromy);
            const double error = norm(difference(fine.monodromy, loose.monodromy)) +
                                 (options.jacobian ? 0.0 : 1e-8 * size) + 64.0 * kEps * size;
            const std::vector<double> start(point.begin(), point.end());
            return Out{std::move(fine.monodromy), error, norm(difference(fine.end, start))};
        });
    });
}

auto find_periodic_orbit(const OdeRhs& f, std::span<const double> point_guess, double period_guess,
                         const PeriodicOrbitOptions& options) -> Result<PeriodicOrbit> {
    using Out = PeriodicOrbit;
    const std::size_t n = point_guess.size();
    if (!f || n < 2 || !finite_values(point_guess) || !(period_guess > 0.0) ||
        !std::isfinite(period_guess) || !(options.tolerance > 0.0) ||
        !(options.integration.tolerance > 0.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > max_floquet_dimension) {
        return make_error<Out>(MathError::not_implemented);
    }
    std::vector<double> x(point_guess.begin(), point_guess.end());
    double period = period_guess;
    const double tolerance = options.integration.tolerance;
    auto current = flow(f, options.jacobian, x, period, options.integration, tolerance);
    if (!current) {
        return make_error<Out>(current.error());
    }
    double defect = norm(difference(current->end, x));
    std::vector<double> slope(n);
    return try_find_first(std::views::iota(0UZ), [&](std::size_t iteration) -> Result<std::optional<bool>> {
        if (auto r = f(0.0, x, slope); !r) {
            return make_error<std::optional<bool>>(r.error());
        }
        const double speed = norm(slope);
        // A point that hardly moves in a whole period is an equilibrium, which closes trivially.
        if (!(speed * period > 1e-4 * (1.0 + norm(x)))) {
            return make_error<std::optional<bool>>(MathError::not_converged);
        }
        if (defect <= options.tolerance * (1.0 + norm(x))) {
            return true;
        }
        if (iteration >= options.max_newton) {
            return make_error<std::optional<bool>>(MathError::not_converged);
        }
        std::vector<double> end_slope(n);
        return f(0.0, current->end, end_slope).and_then([&]() -> Result<std::optional<bool>> {
            Real system(n + 1);
            Real rhs(n + 1);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    system.at(i, j) = current->monodromy.at(i * n + j) - (i == j ? 1.0 : 0.0);
                }
                system.at(i, n) = end_slope.at(i);
                system.at(n, i) = slope.at(i) / speed;
                rhs.at(i, 0) = x.at(i) - current->end.at(i);
            }
            const auto solved = eliminate(std::move(system), std::move(rhs));
            if (!solved) {
                return make_error<std::optional<bool>>(MathError::not_converged);
            }
            // Halve the step until it shortens the closing defect.
            bool improved = false;
            for (double step = 1.0; step > 0.01 && !improved; step *= 0.5) {
                std::vector<double> trial = x;
                for (std::size_t i = 0; i < n; ++i) {
                    trial.at(i) += step * solved->x.at(i, 0);
                }
                const double length = period + step * solved->x.at(n, 0);
                if (!(length > 0.2 * period && length < 5.0 * period) || !finite_values(trial)) {
                    continue;
                }
                auto next = flow(f, options.jacobian, trial, length, options.integration, tolerance);
                if (!next) {
                    continue;
                }
                const double size = norm(difference(next->end, trial));
                if (size < defect) {
                    x = std::move(trial);
                    period = length;
                    current = std::move(next);
                    defect = size;
                    improved = true;
                }
            }
            if (!improved) {
                return make_error<std::optional<bool>>(MathError::not_converged);
            }
            return {};
        });
    }).and_then([&](const auto&) -> Result<Out> {
        return flow(f, options.jacobian, x, period, options.integration,
                                std::min(tolerance * 100.0, 1e-3)).and_then([&](const auto& loose) -> Result<Out> {
            const Real m(n, current->monodromy);
            double error = norm(difference(current->monodromy, loose.monodromy)) +
                           (options.jacobian ? 0.0 : 1e-8 * norm(m.v)) + 64.0 * kEps * norm(m.v);
            // M f = f: in a basis that starts with f / |f|, M is block triangular, and the other block
            // carries the other multipliers. The Householder reflection Q = I - 2 w w^T is that basis.
            return f(0.0, x, slope).and_then([&]() -> Result<Out> {
                const double speed = norm(slope);
                std::vector<double> w = slope;
                for (double& value : w) {
                    value /= speed;
                }
                w.front() += w.front() >= 0.0 ? 1.0 : -1.0;
                const double length = norm(w);
                Real q = Real::identity(n);
                for (std::size_t i = 0; i < n; ++i) {
                    for (std::size_t j = 0; j < n; ++j) {
                        q.at(i, j) -= 2.0 * w.at(i) * w.at(j) / (length * length);
                    }
                }
                const Real turned = times(times(q, m), q);
                Real block(n - 1);
                double leak = 0.0;
                for (std::size_t i = 1; i < n; ++i) {
                    leak = std::hypot(leak, turned.at(i, 0));
                    for (std::size_t j = 1; j < n; ++j) {
                        block.at(i - 1, j - 1) = turned.at(i, j);
                    }
                }
                if (!(leak <= 1e-4 * (1.0 + norm(m.v)))) {
                    return make_error<Out>(MathError::not_converged);
                }
                error += leak;
                return zip_results(floquet_multipliers(block.v, block.n), verdict_of(block, error)).and_then(unpacked([&](const auto& multipliers, const auto& verdict) -> Result<Out> {
                    return Out{.point = std::move(x),
                               .period = period,
                               .closing_defect = defect,
                               .monodromy = m.v,
                               .monodromy_error = error,
                               .trivial_multiplier = Complex{turned.at(0, 0), 0.0},
                               .multipliers = multipliers,
                               .stability = verdict.stability};
                }));
            });
        });
    });
}

}  // namespace nimblecas
