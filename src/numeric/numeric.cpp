// Implementation of nimblecas.numeric.
// @author Olumuyiwa Oluwasanmi

module nimblecas.numeric;

import std;
import nimblecas.core;

namespace nimblecas::numeric {

inline constexpr int max_root_iterations = 1'000'000;
inline constexpr std::size_t max_root_degree = 1024;
inline constexpr std::uint64_t max_root_work = std::uint64_t{1} << 30U;

[[nodiscard]] auto valid_search(std::span<const double> c, double tol,
                                std::initializer_list<double> points) noexcept -> bool {
    const auto finite = [](double v) { return std::isfinite(v); };
    return !c.empty() && finite(tol) && tol >= 0.0 && std::ranges::all_of(c, finite) &&
           std::ranges::all_of(points, finite);
}


auto eval(std::span<const double> c, double x) noexcept -> double {
    double acc = 0.0;
    for (const double coeff : std::ranges::reverse_view(c)) {
        acc = std::fma(acc, x, coeff);
    }
    return acc;
}

auto eval_derivative(std::span<const double> c, double x) noexcept -> double {
    double acc = 0.0;
    // Walk k = n-1 .. 1, accumulating Horner on the derivative coefficients k*c[k].
    for (std::size_t k = c.size(); k-- > 1;) {
        acc = std::fma(acc, x, static_cast<double>(k) * c[k]);
    }
    return acc;
}

auto newton(std::span<const double> coeffs, double x0, double tol,
                          int max_iter) -> Result<double> {
    if (!valid_search(coeffs, tol, {x0})) {
        return make_error<double>(MathError::domain_error);
    }
    if (max_iter > max_root_iterations) {
        return make_error<double>(MathError::not_implemented);
    }
    double x = x0;
    for (int iter = 0; iter < max_iter; ++iter) {
        const double fx = eval(coeffs, x);
        if (std::abs(fx) <= tol) {
            return x;
        }
        const double dfx = eval_derivative(coeffs, x);
        if (std::abs(dfx) <= tol) {
            return make_error<double>(MathError::not_implemented);  // flat derivative
        }
        const double step = fx / dfx;
        x -= step;
        if (!std::isfinite(x)) {
            return make_error<double>(MathError::not_implemented);
        }
        if (std::abs(step) <= tol) {
            return x;
        }
    }
    return make_error<double>(MathError::not_implemented);  // exhausted iterations
}

auto bisection(std::span<const double> coeffs, double a, double b,
                             double tol) -> Result<double> {
    if (!valid_search(coeffs, tol, {a, b})) {
        return make_error<double>(MathError::domain_error);
    }
    double lo = a;
    double hi = b;
    double flo = eval(coeffs, lo);
    const double fhi = eval(coeffs, hi);
    // Signs, not the product: two tiny values of one sign multiply to zero.
    if (std::isnan(flo) || std::isnan(fhi) ||
        (flo != 0.0 && fhi != 0.0 && std::signbit(flo) == std::signbit(fhi))) {
        return make_error<double>(MathError::domain_error);  // no bracketed root
    }
    // Roots exactly on an endpoint must be returned directly: with flo == 0 the sign
    // test flo*fmid < 0.0 can never fire, so the bracket would otherwise drift off the
    // true root toward the opposite bound. (fhi == 0 converges anyway, but is symmetric.)
    if (flo == 0.0) {
        return lo;
    }
    if (fhi == 0.0) {
        return hi;
    }
    while (std::abs(hi - lo) >= tol) {
        const double mid = std::midpoint(lo, hi);
        // Neighbouring doubles: the bracket cannot shrink further, whatever tol asks.
        if (mid == lo || mid == hi) {
            return mid;
        }
        const double fmid = eval(coeffs, mid);
        if (std::isnan(fmid)) {
            return make_error<double>(MathError::not_implemented);
        }
        if (fmid == 0.0) {
            return mid;  // exact root hit
        }
        if (std::signbit(flo) != std::signbit(fmid)) {
            hi = mid;
        } else {
            lo = mid;
            flo = fmid;
        }
    }
    return std::midpoint(lo, hi);
}

auto secant(std::span<const double> coeffs, double x0, double x1,
                          double tol, int max_iter) -> Result<double> {
    if (!valid_search(coeffs, tol, {x0, x1})) {
        return make_error<double>(MathError::domain_error);
    }
    if (max_iter > max_root_iterations) {
        return make_error<double>(MathError::not_implemented);
    }
    double xprev = x0;
    double xcurr = x1;
    double fprev = eval(coeffs, xprev);
    for (int iter = 0; iter < max_iter; ++iter) {
        const double fcurr = eval(coeffs, xcurr);
        if (std::abs(fcurr) <= tol) {
            return xcurr;
        }
        const double denom = fcurr - fprev;
        if (std::abs(denom) <= tol) {
            return make_error<double>(MathError::not_implemented);  // slope collapsed
        }
        const double step = fcurr * (xcurr - xprev) / denom;
        xprev = xcurr;
        fprev = fcurr;
        xcurr -= step;
        if (!std::isfinite(xcurr)) {
            return make_error<double>(MathError::not_implemented);
        }
        if (std::abs(step) <= tol) {
            return xcurr;
        }
    }
    return make_error<double>(MathError::not_implemented);  // exhausted iterations
}

auto durand_kerner(std::span<const double> coeffs, double tol, int max_iter)
    -> Result<std::vector<std::complex<double>>> {
    using Roots = std::vector<std::complex<double>>;
    if (!valid_search(coeffs, tol, {})) {
        return make_error<Roots>(MathError::domain_error);  // zero-length: no polynomial
    }
    // Effective degree: strip leading (highest-index) zero coefficients.
    std::size_t m = coeffs.size();
    while (m > 0 && coeffs[m - 1] == 0.0) {
        --m;
    }
    if (m == 0) {
        return make_error<Roots>(MathError::domain_error);  // zero polynomial: roots undefined
    }
    const std::size_t deg = m - 1;
    if (deg == 0) {
        return Roots{};  // a non-zero constant has NO roots: the empty set is correct.
    }
    if (deg > max_root_degree ||
        static_cast<std::uint64_t>(std::max(max_iter, 0)) > max_root_work / (deg * deg)) {
        return make_error<Roots>(MathError::not_implemented);
    }
    // Monic coefficients a[0..deg] with a[deg] == 1 (ascending, low degree first).
    const double lead = coeffs[deg];
    std::vector<std::complex<double>> a(deg + 1);
    for (std::size_t k = 0; k <= deg; ++k) {
        a[k] = std::complex<double>(coeffs[k] / lead, 0.0);
    }
    // Horner evaluation of the monic polynomial at a complex argument.
    const auto peval = [&](std::complex<double> z) noexcept -> std::complex<double> {
        std::complex<double> acc{0.0, 0.0};
        for (std::size_t k = deg + 1; k-- > 0;) {
            acc = acc * z + a[k];
        }
        return acc;
    };
    // Standard initial guesses on a circle about the root centroid. For a monic
    // polynomial the mean of the roots is -a[deg-1]/deg; the radius 1 + max|a_k|
    // (a Cauchy-style bound) comfortably encloses every root, and a small angular
    // offset avoids the real axis / symmetric traps.
    const std::complex<double> center = -a[deg - 1] / static_cast<double>(deg);
    double radius = 0.0;
    for (std::size_t k = 0; k < deg; ++k) {
        radius = std::max(radius, std::abs(a[k]));
    }
    radius += 1.0;
    Roots roots(deg);
    constexpr double offset = 0.4;  // radians, to break real-axis symmetry.
    for (std::size_t k = 0; k < deg; ++k) {
        const double theta =
            2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(deg) + offset;
        roots[k] = center + radius * std::complex<double>(std::cos(theta), std::sin(theta));
    }
    // Weierstrass simultaneous iteration (in-place / Gauss-Seidel update).
    for (int iter = 0; iter < max_iter; ++iter) {
        double max_step = 0.0;
        for (std::size_t k = 0; k < deg; ++k) {
            std::complex<double> denom{1.0, 0.0};
            for (std::size_t j = 0; j < deg; ++j) {
                if (j != k) {
                    denom *= (roots[k] - roots[j]);
                }
            }
            if (std::abs(denom) == 0.0) {
                return make_error<Roots>(MathError::not_implemented);  // collided (multiple) roots
            }
            // An overflowed product would give a zero correction that looks like convergence.
            if (!std::isfinite(denom.real()) || !std::isfinite(denom.imag())) {
                return make_error<Roots>(MathError::not_implemented);
            }
            const std::complex<double> corr = peval(roots[k]) / denom;
            if (!std::isfinite(corr.real()) || !std::isfinite(corr.imag())) {
                return make_error<Roots>(MathError::not_implemented);  // overflow / NaN: honest fail
            }
            roots[k] -= corr;
            max_step = std::max(max_step, std::abs(corr));
        }
        if (max_step <= tol) {
            return roots;  // all corrections within tolerance
        }
    }
    return make_error<Roots>(MathError::not_implemented);  // exhausted iterations
}

}  // namespace nimblecas::numeric
