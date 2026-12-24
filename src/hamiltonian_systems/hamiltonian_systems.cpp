// @author Olumuyiwa Oluwasanmi

module nimblecas.hamiltonian_systems;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.odesolve;

namespace nimblecas {
namespace {

using Vec = std::vector<double>;

auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

auto add_scaled(Vec& a, double s, const Vec& b) -> void {
    std::ranges::transform(a, b, a.begin(), [s](double x, double y) { return x + s * y; });
}

auto verlet(const ForceField& force, PhaseState& s, Vec& f, double h) -> Result<void> {
    add_scaled(s.p, 0.5 * h, f);
    add_scaled(s.q, h, s.p);
    return force(s.q, f).and_then([&]() -> Result<void> {
        add_scaled(s.p, 0.5 * h, f);
        if (!finite(s.q) || !finite(s.p) || !finite(f)) {
            return make_error<void>(MathError::undefined_value);
        }
        return {};
    });
}

}  // namespace

auto symplectic_integrate(const ForceField& force, const PhaseState& start, double h, std::size_t count,
                          SymplecticMethod method) -> Result<std::vector<PhaseState>> {
    using Out = std::vector<PhaseState>;
    const std::size_t n = start.q.size();
    if (!force || n == 0 || start.p.size() != n || !finite(start.q) || !finite(start.p) || !std::isfinite(h) ||
        h == 0.0) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > 64 || count > max_symplectic_steps) {
        return make_error<Out>(MathError::not_implemented);
    }
    const double outer = 1.0 / (2.0 - std::cbrt(2.0));
    const Vec parts = method == SymplecticMethod::yoshida4 ? Vec{outer, 1.0 - 2.0 * outer, outer} : Vec{1.0};
    PhaseState s = start;
    Vec f(n);
    return force(s.q, f).and_then([&]() -> Result<Out> {
        Out out{start};
        return try_for_each(std::views::iota(0UZ, count), [&](std::size_t k) -> Result<void> {
            return try_for_each(parts, [&](const double part) -> Result<void> {
                return verlet(force, s, f, part * h);
            }).transform([&] { out.push_back(s); });
        }).and_then([&]() -> Result<Out> { return std::move(out); });
    });
}

auto gauss_legendre_integrate(const OdeRhs& f, std::span<const double> y0, double h, std::size_t count)
    -> Result<std::vector<std::vector<double>>> {
    using Out = std::vector<Vec>;
    const std::size_t n = y0.size();
    if (!f || n == 0 || !finite(y0) || !std::isfinite(h) || h == 0.0) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > 128 || count > max_symplectic_steps) {
        return make_error<Out>(MathError::not_implemented);
    }
    const double root = std::sqrt(3.0) / 6.0;
    const double c1 = 0.5 - root;
    const double c2 = 0.5 + root;
    const double a12 = 0.25 - root;
    const double a21 = 0.25 + root;
    Vec y(y0.begin(), y0.end());
    Out out{y};
    Vec k1(n, 0.0);
    Vec k2(n, 0.0);
    return try_for_each(std::views::iota(0UZ, count), [&](std::size_t step) -> Result<void> {
        const double t = static_cast<double>(step) * h;
        bool settled = false;
        int iteration = 0;
        return try_repeat([&] { return iteration < 100 && !settled; }, [&]() -> Result<void> {
            Vec first = y;
            add_scaled(first, 0.25 * h, k1);
            add_scaled(first, a12 * h, k2);
            Vec second = y;
            add_scaled(second, a21 * h, k1);
            add_scaled(second, 0.25 * h, k2);
            Vec n1(n);
            Vec n2(n);
            return f(t + c1 * h, first, n1).and_then([&] { return f(t + c2 * h, second, n2); }).and_then([&]() -> Result<void> {
                if (!finite(n1) || !finite(n2)) {
                    return make_error<void>(MathError::undefined_value);
                }
                double change = 0.0;
                double size = 0.0;
                for (std::size_t i = 0; i < n; ++i) {
                    change = std::max({change, std::abs(n1[i] - k1[i]), std::abs(n2[i] - k2[i])});
                    size = std::max(size, std::abs(y[i]));
                }
                k1 = std::move(n1);
                k2 = std::move(n2);
                settled = std::abs(h) * change <= 1e-14 * (1.0 + size);
                ++iteration;
                return {};
            });
        }).and_then([&]() -> Result<void> {
            if (!settled) {
                return make_error<void>(MathError::not_converged);
            }
            add_scaled(y, 0.5 * h, k1);
            add_scaled(y, 0.5 * h, k2);
            if (!finite(y)) {
                return make_error<void>(MathError::undefined_value);
            }
            out.push_back(y);
            return {};
        });
    }).and_then([&]() -> Result<Out> { return std::move(out); });
}

auto melnikov_function(const PlanarOrbit& orbit, const PlanarField& field, const PlanarForcing& forcing,
                       double t0, double half_width) -> Result<MelnikovValue> {
    using Out = MelnikovValue;
    if (!orbit || !field || !forcing || !std::isfinite(t0) || !(half_width > 0.0) || !(half_width <= 1000.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto integrand = [&](double t) {
        const auto q = orbit(t);
        const auto f = field(q[0], q[1]);
        const auto g = forcing(q[0], q[1], t + t0);
        return f[0] * g[1] - f[1] * g[0];
    };
    // The trapezium rule, which converges very fast for a function that dies away at both ends.
    std::size_t intervals = 1024;
    double h = 2.0 * half_width / static_cast<double>(intervals);
    const double ends = std::abs(integrand(-half_width)) + std::abs(integrand(half_width));
    double sum = 0.5 * (integrand(-half_width) + integrand(half_width));
    for (std::size_t i = 1; i < intervals; ++i) {
        sum += integrand(-half_width + static_cast<double>(i) * h);
    }
    double value = sum * h;
    for (int level = 0; level < 9; ++level) {
        for (std::size_t i = 0; i < intervals; ++i) {
            sum += integrand(-half_width + (static_cast<double>(i) + 0.5) * h);
        }
        intervals *= 2;
        h *= 0.5;
        const double finer = sum * h;
        const double change = std::abs(finer - value);
        value = finer;
        if (!std::isfinite(value)) {
            return make_error<Out>(MathError::undefined_value);
        }
        const double scale = 1e-10 * (1.0 + std::abs(value));
        if (level >= 2 && change <= scale) {
            if (!(ends <= 1e-8 * (1.0 + std::abs(value)))) {
                return make_error<Out>(MathError::not_converged);
            }
            return Out{value, change + ends};
        }
    }
    return make_error<Out>(MathError::not_converged);
}

}  // namespace nimblecas
