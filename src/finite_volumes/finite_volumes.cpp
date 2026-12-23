// Riemann problems, reconstructions and time steps of nimblecas.finite_volumes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.finite_volumes;

import std;
import nimblecas.core;

namespace nimblecas {
namespace {

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }

constexpr auto finite = [](double v) { return std::isfinite(v); };
auto all_finite(const FvState& q) -> bool { return std::ranges::all_of(q, finite); }
auto positive(double v) -> bool { return v > 0 && std::isfinite(v); }

// a x + b y
auto combine(double a, const FvState& x, double b, const FvState& y) -> FvState {
    FvState out{};
    for (const auto& [slot, u, v] : std::views::zip(out, x, y)) {
        slot = a * u + b * v;
    }
    return out;
}
auto difference(const FvState& x, const FvState& y) -> FvState { return combine(1, x, -1, y); }

// --- Riemann problems ---

struct Curve {
    double value = 0.0;
    double slope = 0.0;
};
// The zero of an increasing concave function. A tangent meets zero below the root, and from there the iterates rise
// to it, so the end is where rounding stops them. A tangent that meets zero at a negative place is not followed.
auto solve_concave(double start, const std::function<Curve(double)>& f) -> Result<double> {
    double p = start;
    bool below = false;
    for (int round = 0; round < 500; ++round) {
        const auto [value, slope] = f(p);
        const double next = p - value / slope;
        if (!std::isfinite(next)) {
            return domain<double>();
        }
        if (below && next <= p) {
            return p;
        }
        below = next > 0;
        p = below ? next : p * 1e-3;
    }
    return make_error<double>(MathError::not_converged);
}

auto sound(const GasState& q, double gamma) -> double { return std::sqrt(gamma * q.pressure / q.density); }
auto good(const GasState& q) -> bool { return positive(q.density) && positive(q.pressure) && std::isfinite(q.velocity); }

// The change of the velocity from a state to pressure p (Toro, section 4.2).
auto gas_curve(const GasState& q, double gamma, double p) -> Curve {
    const double c = sound(q, gamma);
    if (p > q.pressure) {
        const double a = 2 / ((gamma + 1) * q.density);
        const double b = (gamma - 1) / (gamma + 1) * q.pressure;
        const double root = std::sqrt(a / (p + b));
        return {(p - q.pressure) * root, root * (1 - (p - q.pressure) / (2 * (p + b)))};
    }
    const double z = (gamma - 1) / (2 * gamma);
    return {2 * c / (gamma - 1) * (std::pow(p / q.pressure, z) - 1), std::pow(p / q.pressure, z - 1) / (q.density * c)};
}
auto density_behind(const GasState& q, double gamma, double p) -> double {
    const double ratio = p / q.pressure;
    const double k = (gamma - 1) / (gamma + 1);
    return q.density * (ratio > 1 ? (ratio + k) / (k * ratio + 1) : std::pow(ratio, 1 / gamma));
}
// The solution left of the contact; the other side is its mirror image.
auto gas_left_side(const GasState& q, double gamma, const GasRiemann& star, double density, double speed) -> GasState {
    const double c = sound(q, gamma);
    const double ratio = star.pressure / q.pressure;
    if (ratio > 1) {
        const double shock = q.velocity - c * std::sqrt((gamma + 1) / (2 * gamma) * ratio + (gamma - 1) / (2 * gamma));
        return speed < shock ? q : GasState{density, star.velocity, star.pressure};
    }
    if (speed < q.velocity - c) {
        return q;
    }
    if (speed > star.velocity - c * std::pow(ratio, (gamma - 1) / (2 * gamma))) {
        return {density, star.velocity, star.pressure};
    }
    const double inside = 2 / (gamma + 1) + (gamma - 1) / ((gamma + 1) * c) * (q.velocity - speed);
    return {q.density * std::pow(inside, 2 / (gamma - 1)), 2 / (gamma + 1) * (c + (gamma - 1) / 2 * q.velocity + speed), q.pressure * std::pow(inside, 2 * gamma / (gamma - 1))};
}

auto water_curve(const WaterState& q, double g, double h) -> Curve {
    if (h > q.depth) {
        const double root = std::sqrt(g / 2 * (h + q.depth) / (h * q.depth));
        return {(h - q.depth) * root, root - (h - q.depth) * g / (4 * h * h * root)};
    }
    return {2 * (std::sqrt(g * h) - std::sqrt(g * q.depth)), std::sqrt(g / h)};
}
auto good(const WaterState& q) -> bool { return positive(q.depth) && std::isfinite(q.velocity); }
auto water_left_side(const WaterState& q, double g, const WaterState& star, double speed) -> WaterState {
    const double c = std::sqrt(g * q.depth);
    if (star.depth > q.depth) {
        const double shock = q.velocity - std::sqrt(g / 2 * star.depth * (star.depth + q.depth) / q.depth);
        return speed < shock ? q : star;
    }
    if (speed < q.velocity - c) {
        return q;
    }
    if (speed > star.velocity - std::sqrt(g * star.depth)) {
        return star;
    }
    const double inside = (q.velocity + 2 * c - speed) / 3;
    return {inside * inside / g, (q.velocity + 2 * c + 2 * speed) / 3};
}

// --- Systems ---

// The systems with a momentum are written along x and turned for the other axis.
auto turned(const FvState& q, std::size_t axis) -> FvState {
    FvState out = q;
    if (axis == 1) {
        std::swap(out.at(1), out.at(2));
    }
    return out;
}
auto along(std::function<FvState(const FvState&, const FvState&)> f) -> FvFlux {
    return [f = std::move(f)](const FvState& l, const FvState& r, std::size_t axis) { return turned(f(turned(l, axis), turned(r, axis)), axis); };
}
struct Wave {
    double speed = 0.0;
    FvState jump{};
};
// (f(l) + f(r)) / 2 - sum |speed| jump / 2, where a speed below its spread is replaced by Harten's parabola.
auto roe_flux(const FvState& fl, const FvState& fr, std::span<const Wave> waves, double scale) -> FvState {
    FvState out = combine(0.5, fl, 0.5, fr);
    for (const auto& [speed, jump] : waves) {
        const double spread = 0.1 * scale;
        const double size = std::abs(speed) >= spread ? std::abs(speed) : (speed * speed / spread + spread) / 2;
        out = combine(1, out, -size / 2, jump);
    }
    return out;
}
// The flux of a system with a contact wave between sl and sr, from the states behind the outer waves.
auto three_wave_flux(const FvState& l, const FvState& r, const FvState& fl, const FvState& fr, double sl, double sm, double sr, const FvState& behind_l, const FvState& behind_r)
    -> FvState {
    if (sl >= 0) {
        return fl;
    }
    if (sr <= 0) {
        return fr;
    }
    return sm >= 0 ? combine(1, fl, sl, difference(behind_l, l)) : combine(1, fr, sr, difference(behind_r, r));
}

struct Gas {
    double density = 0.0;
    double u = 0.0;
    double v = 0.0;
    double pressure = 0.0;
    double enthalpy = 0.0;  // (E + p) / rho
    double sound = 0.0;
};
auto gas_of(const FvState& q, double gamma) -> Gas {
    const auto& [rho, mx, my, e] = q;
    Gas out{.density = rho, .u = mx / rho, .v = my / rho};
    out.pressure = (gamma - 1) * (e - (mx * out.u + my * out.v) / 2);
    out.enthalpy = (e + out.pressure) / rho;
    out.sound = std::sqrt(gamma * out.pressure / rho);
    return out;
}
auto gas_flux(const FvState& q, double gamma) -> FvState {
    const Gas g = gas_of(q, gamma);
    const auto& [rho, mx, my, e] = q;
    return {mx, mx * g.u + g.pressure, my * g.u, (e + g.pressure) * g.u};
}
auto gas_mean(const Gas& l, const Gas& r, double gamma) -> Gas {
    const double a = std::sqrt(l.density);
    const double b = std::sqrt(r.density);
    const auto mean = [&](double x, double y) { return (a * x + b * y) / (a + b); };
    Gas out{.density = a * b, .u = mean(l.u, r.u), .v = mean(l.v, r.v), .enthalpy = mean(l.enthalpy, r.enthalpy)};
    out.sound = std::sqrt((gamma - 1) * (out.enthalpy - (out.u * out.u + out.v * out.v) / 2));
    return out;
}
auto gas_bounds(const FvState& l, const FvState& r, double gamma) -> std::array<double, 2> {
    const Gas a = gas_of(l, gamma);
    const Gas b = gas_of(r, gamma);
    const Gas m = gas_mean(a, b, gamma);
    // Einfeldt's estimate: exact for a single shock.
    return {std::min(a.u - a.sound, m.u - m.sound), std::max(b.u + b.sound, m.u + m.sound)};
}

struct Water {
    double depth = 0.0;
    double u = 0.0;
    double v = 0.0;
    double wave = 0.0;
};
auto water_of(const FvState& q, double g) -> Water { return {.depth = q.front(), .u = q.at(1) / q.front(), .v = q.at(2) / q.front(), .wave = std::sqrt(g * q.front())}; }
auto water_flux(const FvState& q, double g) -> FvState {
    const Water w = water_of(q, g);
    return {q.at(1), q.at(1) * w.u + g * w.depth * w.depth / 2, q.at(2) * w.u, 0};
}
auto water_mean(const Water& l, const Water& r, double g) -> Water {
    const double a = std::sqrt(l.depth);
    const double b = std::sqrt(r.depth);
    return {.depth = a * b, .u = (a * l.u + b * r.u) / (a + b), .v = (a * l.v + b * r.v) / (a + b), .wave = std::sqrt(g * (l.depth + r.depth) / 2)};
}
auto water_bounds(const FvState& l, const FvState& r, double g) -> std::array<double, 2> {
    const Water a = water_of(l, g);
    const Water b = water_of(r, g);
    const Water m = water_mean(a, b, g);
    return {std::min(a.u - a.wave, m.u - m.wave), std::max(b.u + b.wave, m.u + m.wave)};
}

auto admissible(const FluxSystem& system, const FvState& q) -> bool {
    return all_finite(q) && std::ranges::all_of(q | std::views::drop(system.size), [](double v) { return v == 0; }) && (!system.admissible || system.admissible(q));
}
auto good_system(const FluxSystem& s) -> bool { return s.size >= 1 && s.size <= 4 && s.flux && s.bounds && (!s.momentum || *s.momentum + 1 < s.size); }

auto choose(const FluxSystem& system, RiemannFlux kind) -> Result<FvFlux> {
    const auto ready = [](const FvFlux& f) { return f ? Result<FvFlux>{f} : make_error<FvFlux>(MathError::not_implemented); };
    switch (kind) {
        case RiemannFlux::rusanov:
            return FvFlux{[&system](const FvState& l, const FvState& r, std::size_t axis) {
                const auto [least, greatest] = system.bounds(l, r, axis);
                const FvState mean = combine(0.5, system.flux(l, axis), 0.5, system.flux(r, axis));
                return combine(1, mean, -std::max(std::abs(least), std::abs(greatest)) / 2, difference(r, l));
            }};
        case RiemannFlux::hll:
            return FvFlux{[&system](const FvState& l, const FvState& r, std::size_t axis) {
                const auto [least, greatest] = system.bounds(l, r, axis);
                if (least >= 0) {
                    return system.flux(l, axis);
                }
                if (greatest <= 0) {
                    return system.flux(r, axis);
                }
                const double width = greatest - least;
                const FvState mean = combine(greatest / width, system.flux(l, axis), -least / width, system.flux(r, axis));
                return combine(1, mean, least * greatest / width, difference(r, l));
            }};
        case RiemannFlux::hllc:
            return ready(system.hllc);
        case RiemannFlux::roe:
            return ready(system.roe);
        case RiemannFlux::godunov:
            return ready(system.godunov);
    }
    return domain<FvFlux>();
}

auto slope_of(CellReconstruction kind, double a, double b) -> double {
    if (kind == CellReconstruction::constant) {
        return 0;
    }
    if (kind == CellReconstruction::central) {
        return a / 2 + b / 2;
    }
    if (!((a > 0 && b > 0) || (a < 0 && b < 0))) {
        return 0;
    }
    const double sign = a > 0 ? 1 : -1;
    const double x = std::abs(a);
    const double y = std::abs(b);
    const double small = std::min(x, y);
    const double ratio = small / std::max(x, y);
    switch (kind) {
        case CellReconstruction::minmod:
            return sign * small;
        case CellReconstruction::superbee:
            return sign * std::max(std::min(2 * x, y), std::min(x, 2 * y));
        case CellReconstruction::van_leer:
            return sign * 2 * small / (1 + ratio);
        case CellReconstruction::monotonized:
            return sign * std::min({2 * x, 2 * y, x / 2 + y / 2});
        default:
            return sign * small * (1 + ratio) / (1 + ratio * ratio);  // a b (a + b) / (a^2 + b^2)
    }
}
auto weno_value(double a, double b, double c, double d, double e) -> double {
    const auto square = [](double v) { return v * v; };
    const auto weight = [&](double ideal, double roughness) { return ideal / square(1e-6 + roughness); };
    const double w0 = weight(0.1, 13.0 / 12 * square(a - 2 * b + c) + square(a - 4 * b + 3 * c) / 4);
    const double w1 = weight(0.6, 13.0 / 12 * square(b - 2 * c + d) + square(b - d) / 4);
    const double w2 = weight(0.3, 13.0 / 12 * square(c - 2 * d + e) + square(3 * c - 4 * d + e) / 4);
    return (w0 * (2 * a - 7 * b + 11 * c) + w1 * (-b + 5 * c + 2 * d) + w2 * (2 * c + 5 * d - e)) / (6 * (w0 + w1 + w2));
}

auto good_grid(const FvGrid& grid) -> bool {
    const auto [nx, ny] = grid.cells;
    return nx >= 1 && ny >= 1 && nx <= 4'000'000 && ny <= 4'000'000 / nx && std::ranges::all_of(std::views::zip(grid.lower, grid.upper), [](const auto& side) {
               const auto& [a, b] = side;
               return std::isfinite(a) && std::isfinite(b) && a < b && std::isfinite(b - a);
           });
}
auto widths(const FvGrid& grid) -> std::array<double, 2> {
    const auto [nx, ny] = grid.cells;
    const auto [ax, ay] = grid.lower;
    const auto [bx, by] = grid.upper;
    return {(bx - ax) / static_cast<double>(nx), (by - ay) / static_cast<double>(ny)};
}

constexpr std::size_t kGhosts = 3;

// The numerical solution in progress: what does not change from step to step.
struct Stepper {
    const FluxSystem& system;
    const FvGrid& grid;
    const FvOptions& options;
    FvFlux face;
    std::array<double, 2> width{};

    // The places of a line of cells along an axis: the first, the distance and the number.
    [[nodiscard]] auto line(std::span<const FvState> q, std::size_t axis, std::size_t which) const -> std::vector<FvState> {
        const auto [nx, ny] = grid.cells;
        std::vector<FvState> out(kGhosts);
        if (axis == 0) {
            out.append_range(q.subspan(which * nx, nx));
        } else {
            out.append_range(q | std::views::drop(which) | std::views::stride(static_cast<std::ptrdiff_t>(nx)));
        }
        const std::size_t n = out.size() - kGhosts;
        const std::vector<FvState> inside(std::next(out.begin(), kGhosts), out.end());
        out.resize(n + 2 * kGhosts);
        const auto& [low, high] = options.boundary.at(axis);
        // The state k cells beyond an end, for k = 0, 1, 2; the cells are counted from that end.
        const auto beyond = [&](FvBoundary kind, std::size_t k, const auto& from_here, const auto& from_there) -> FvState {
            if (kind == FvBoundary::periodic) {
                return from_there(k % n);
            }
            if (kind == FvBoundary::outflow) {
                return from_here(0);
            }
            FvState mirrored = from_here(std::min(k, n - 1));
            double& momentum = mirrored.at(*system.momentum + axis);
            momentum = -momentum;
            return mirrored;
        };
        const auto front = [&](std::size_t k) { return inside.at(k); };
        const auto back = [&](std::size_t k) { return inside.at(n - 1 - k); };
        for (std::size_t k = 0; k < kGhosts; ++k) {
            out.at(kGhosts - 1 - k) = beyond(low, k, front, back);
            out.at(kGhosts + n + k) = beyond(high, k, back, front);
        }
        return out;
    }
    // The states at the left and right end of the middle one of five cells.
    [[nodiscard]] auto ends(std::span<const FvState, 5> cells) const -> std::pair<FvState, FvState> {
        const auto& [a, b, c, d, e] = std::array{cells[0], cells[1], cells[2], cells[3], cells[4]};
        std::pair<FvState, FvState> out{c, c};
        auto& [left, right] = out;
        for (std::size_t k = 0; k < system.size; ++k) {
            if (options.reconstruction == CellReconstruction::weno5) {
                right.at(k) = weno_value(a.at(k), b.at(k), c.at(k), d.at(k), e.at(k));
                left.at(k) = weno_value(e.at(k), d.at(k), c.at(k), b.at(k), a.at(k));
            } else {
                const double half = slope_of(options.reconstruction, c.at(k) - b.at(k), d.at(k) - c.at(k)) / 2;
                right.at(k) += half;
                left.at(k) -= half;
            }
        }
        if (!admissible(system, left)) {
            left = c;
        }
        if (!admissible(system, right)) {
            right = c;
        }
        return out;
    }
    // dq/dt of all cells.
    [[nodiscard]] auto rate(std::span<const FvState> q, double t) const -> std::vector<FvState> {
        const auto [nx, ny] = grid.cells;
        std::vector<FvState> out(q.size());
        const auto accumulate = [&](std::size_t axis, std::size_t which, auto&& targets) {
            const std::vector<FvState> cells = line(q, axis, which);
            std::optional<FvState> before;  // the right end of the cell on the left
            std::optional<FvState> inflow;
            auto target = std::ranges::begin(targets);
            for (std::size_t first = 0; first + 5 <= cells.size(); ++first) {
                const auto [left, right] = ends(std::span{cells}.subspan(first).first<5>());
                if (before) {
                    const FvState flux = face(*before, left, axis);
                    if (inflow) {
                        *target = combine(1, *target, 1 / width.at(axis), difference(*inflow, flux));
                        ++target;
                    }
                    inflow = flux;
                }
                before = right;
            }
        };
        for (std::size_t j = 0; j < ny; ++j) {
            accumulate(0, j, std::span{out}.subspan(j * nx, nx));
        }
        if (ny > 1) {
            for (std::size_t i = 0; i < nx; ++i) {
                accumulate(1, i, out | std::views::drop(i) | std::views::stride(static_cast<std::ptrdiff_t>(nx)));
            }
        }
        if (options.source) {
            for (std::size_t k = 0; const auto& [slot, state] : std::views::zip(out, q)) {
                slot = combine(1, slot, 1, options.source(state, {center(0, k % nx), center(1, k / nx)}, t));
                ++k;
            }
        }
        return out;
    }
    [[nodiscard]] auto center(std::size_t axis, std::size_t i) const -> double { return grid.lower.at(axis) + (static_cast<double>(i) + 0.5) * width.at(axis); }
    // The greatest sum of speed over width, over the cells.
    [[nodiscard]] auto pace(std::span<const FvState> q) const -> double {
        double out = 0;
        for (const FvState& state : q) {
            double sum = 0;
            for (std::size_t axis = 0; axis < (grid.cells.back() > 1 ? 2 : 1); ++axis) {
                const auto [least, greatest] = system.bounds(state, state, axis);
                sum += std::max(std::abs(least), std::abs(greatest)) / width.at(axis);
            }
            out = std::max(out, sum);
        }
        return out;
    }
};

}  // namespace

// --- Exact Riemann problems -------------------------------------------------------------

auto gas_riemann(const GasState& left, const GasState& right, double gamma) -> Result<GasRiemann> {
    if (!good(left) || !good(right) || !(gamma > 1) || !std::isfinite(gamma)) {
        return domain<GasRiemann>();
    }
    const double cl = sound(left, gamma);
    const double cr = sound(right, gamma);
    const double apart = right.velocity - left.velocity;
    const double head = cl + cr - (gamma - 1) / 2 * apart;
    if (!(head > 0) || !std::isfinite(head)) {
        return domain<GasRiemann>();
    }
    const double z = (gamma - 1) / (2 * gamma);
    // Exact when both waves are rarefactions.
    const double start = left.pressure * std::pow(head / (cl + cr * std::pow(left.pressure / right.pressure, z)), 1 / z);
    if (!positive(start)) {
        return domain<GasRiemann>();
    }
    return solve_concave(start, [&](double p) {
               const Curve l = gas_curve(left, gamma, p);
               const Curve r = gas_curve(right, gamma, p);
               return Curve{l.value + r.value + apart, l.slope + r.slope};
           })
        .and_then([&](double p) -> Result<GasRiemann> {
            const GasRiemann out{.pressure = p,
                                 .velocity = (left.velocity + right.velocity) / 2 + (gas_curve(right, gamma, p).value - gas_curve(left, gamma, p).value) / 2,
                                 .density_left = density_behind(left, gamma, p),
                                 .density_right = density_behind(right, gamma, p),
                                 .left_shock = p > left.pressure,
                                 .right_shock = p > right.pressure};
            return positive(out.density_left) && positive(out.density_right) && std::isfinite(out.velocity) ? Result<GasRiemann>{out} : domain<GasRiemann>();
        });
}

auto sample_gas_riemann(const GasState& left, const GasState& right, double gamma, double speed) -> Result<GasState> {
    if (!std::isfinite(speed)) {
        return domain<GasState>();
    }
    return gas_riemann(left, right, gamma).and_then([&](const GasRiemann& star) -> Result<GasState> {
        GasState out;
        if (speed <= star.velocity) {
            out = gas_left_side(left, gamma, star, star.density_left, speed);
        } else {
            GasRiemann mirrored = star;
            mirrored.velocity = -star.velocity;
            out = gas_left_side({right.density, -right.velocity, right.pressure}, gamma, mirrored, star.density_right, -speed);
            out.velocity = -out.velocity;
        }
        return good(out) ? Result<GasState>{out} : domain<GasState>();
    });
}

auto water_riemann(const WaterState& left, const WaterState& right, double gravity) -> Result<WaterState> {
    if (!good(left) || !good(right) || !positive(gravity)) {
        return domain<WaterState>();
    }
    const double apart = right.velocity - left.velocity;
    const double wave = (std::sqrt(gravity * left.depth) + std::sqrt(gravity * right.depth)) / 2 - apart / 4;
    const double start = wave * wave / gravity;
    if (!(wave > 0) || !positive(start)) {
        return domain<WaterState>();
    }
    return solve_concave(start, [&](double h) {
               const Curve l = water_curve(left, gravity, h);
               const Curve r = water_curve(right, gravity, h);
               return Curve{l.value + r.value + apart, l.slope + r.slope};
           })
        .and_then([&](double h) -> Result<WaterState> {
            const WaterState out{h, (left.velocity + right.velocity) / 2 + (water_curve(right, gravity, h).value - water_curve(left, gravity, h).value) / 2};
            return good(out) ? Result<WaterState>{out} : domain<WaterState>();
        });
}

auto sample_water_riemann(const WaterState& left, const WaterState& right, double gravity, double speed) -> Result<WaterState> {
    if (!std::isfinite(speed)) {
        return domain<WaterState>();
    }
    return water_riemann(left, right, gravity).and_then([&](const WaterState& star) -> Result<WaterState> {
        WaterState out;
        if (speed <= star.velocity) {
            out = water_left_side(left, gravity, star, speed);
        } else {
            out = water_left_side({right.depth, -right.velocity}, gravity, {star.depth, -star.velocity}, -speed);
            out.velocity = -out.velocity;
        }
        return good(out) ? Result<WaterState>{out} : domain<WaterState>();
    });
}

// --- Systems ------------------------------------------------------------------------------

auto advection_system(std::array<double, 2> velocity) -> Result<FluxSystem> {
    if (!std::ranges::all_of(velocity, finite)) {
        return domain<FluxSystem>();
    }
    const FvFlux upwind = [velocity](const FvState& l, const FvState& r, std::size_t axis) {
        const double v = velocity.at(axis);
        return FvState{v * (v >= 0 ? l : r).front()};
    };
    return FluxSystem{.size = 1,
                      .flux = [velocity](const FvState& q, std::size_t axis) { return FvState{velocity.at(axis) * q.front()}; },
                      .bounds = [velocity](const FvState&, const FvState&, std::size_t axis) { return std::array{velocity.at(axis), velocity.at(axis)}; },
                      .roe = upwind,
                      .godunov = upwind};
}

auto convex_system(std::function<double(double)> f, std::function<double(double)> df, std::optional<double> sonic) -> Result<FluxSystem> {
    if (!f || !df || (sonic && !std::isfinite(*sonic))) {
        return domain<FluxSystem>();
    }
    FluxSystem out{.size = 1};
    out.flux = [f](const FvState& q, std::size_t) { return FvState{f(q.front())}; };
    out.bounds = [df](const FvState& l, const FvState& r, std::size_t) {
        const auto [least, greatest] = std::minmax({df(l.front()), df(r.front())});
        return std::array{least, greatest};
    };
    out.admissible = [f, df](const FvState& q) { return std::isfinite(f(q.front())) && std::isfinite(df(q.front())); };
    out.roe = [f, df](const FvState& l, const FvState& r, std::size_t) {
        const double a = l.front();
        const double b = r.front();
        const double speed = a == b ? df(a) : (f(b) - f(a)) / (b - a);
        // A transonic rarefaction needs the viscosity of its spread.
        const double spread = std::max({0.0, speed - df(a), df(b) - speed});
        const double size = std::abs(speed) >= spread ? std::abs(speed) : spread;
        return FvState{(f(a) + f(b)) / 2 - size * (b - a) / 2};
    };
    out.godunov = [f, sonic](const FvState& l, const FvState& r, std::size_t) {
        const double a = l.front();
        const double b = r.front();
        if (a > b) {
            return FvState{std::max(f(a), f(b))};
        }
        return FvState{sonic && a <= *sonic && *sonic <= b ? f(*sonic) : std::min(f(a), f(b))};
    };
    return out;
}

auto shallow_water_system(double gravity) -> Result<FluxSystem> {
    if (!positive(gravity)) {
        return domain<FluxSystem>();
    }
    const double g = gravity;
    FluxSystem out{.size = 3, .momentum = 1};
    out.flux = [g](const FvState& q, std::size_t axis) { return turned(water_flux(turned(q, axis), g), axis); };
    out.bounds = [g](const FvState& l, const FvState& r, std::size_t axis) { return water_bounds(turned(l, axis), turned(r, axis), g); };
    out.admissible = [g](const FvState& q) { return q.front() > 0 && all_finite(water_flux(q, g)) && all_finite(turned(water_flux(turned(q, 1), g), 1)); };
    out.hllc = along([g](const FvState& l, const FvState& r) {
        const Water a = water_of(l, g);
        const Water b = water_of(r, g);
        const auto [sl, sr] = water_bounds(l, r, g);
        const double left = a.depth * (sl - a.u);
        const double right = b.depth * (sr - b.u);
        const double sm = (g / 2 * (b.depth * b.depth - a.depth * a.depth) + left * a.u - right * b.u) / (left - right);
        const auto behind = [sm](double mass, double s, double v) {
            const double h = mass / (s - sm);
            return FvState{h, h * sm, h * v, 0};
        };
        return three_wave_flux(l, r, water_flux(l, g), water_flux(r, g), sl, sm, sr, behind(left, sl, a.v), behind(right, sr, b.v));
    });
    out.roe = along([g](const FvState& l, const FvState& r) {
        const Water a = water_of(l, g);
        const Water b = water_of(r, g);
        const Water m = water_mean(a, b, g);
        const double dh = b.depth - a.depth;
        const double du = m.depth * (b.u - a.u) / m.wave;
        const std::array waves{Wave{m.u - m.wave, combine((dh - du) / 2, {1, m.u - m.wave, m.v, 0}, 0, {})}, Wave{m.u, {0, 0, m.depth * (b.v - a.v), 0}},
                               Wave{m.u + m.wave, combine((dh + du) / 2, {1, m.u + m.wave, m.v, 0}, 0, {})}};
        return roe_flux(water_flux(l, g), water_flux(r, g), waves, std::abs(m.u) + m.wave);
    });
    out.godunov = along([g](const FvState& l, const FvState& r) {
        const Water a = water_of(l, g);
        const Water b = water_of(r, g);
        constexpr double none = std::numeric_limits<double>::quiet_NaN();  // the solver reports it
        const auto star = water_riemann({a.depth, a.u}, {b.depth, b.u}, g);
        const auto at = sample_water_riemann({a.depth, a.u}, {b.depth, b.u}, g, 0);
        if (!star || !at) {
            return FvState{none, none, none, none};
        }
        return water_flux({at->depth, at->depth * at->velocity, at->depth * (star->velocity >= 0 ? a.v : b.v), 0}, g);
    });
    return out;
}

auto euler_system(double gamma) -> Result<FluxSystem> {
    if (!(gamma > 1) || !std::isfinite(gamma)) {
        return domain<FluxSystem>();
    }
    FluxSystem out{.size = 4, .momentum = 1};
    out.flux = [gamma](const FvState& q, std::size_t axis) { return turned(gas_flux(turned(q, axis), gamma), axis); };
    out.bounds = [gamma](const FvState& l, const FvState& r, std::size_t axis) { return gas_bounds(turned(l, axis), turned(r, axis), gamma); };
    out.admissible = [gamma](const FvState& q) {
        return q.front() > 0 && gas_of(q, gamma).pressure > 0 && all_finite(gas_flux(q, gamma)) && all_finite(gas_flux(turned(q, 1), gamma));
    };
    out.hllc = along([gamma](const FvState& l, const FvState& r) {
        const Gas a = gas_of(l, gamma);
        const Gas b = gas_of(r, gamma);
        const auto [sl, sr] = gas_bounds(l, r, gamma);
        const double left = a.density * (sl - a.u);
        const double right = b.density * (sr - b.u);
        const double sm = (b.pressure - a.pressure + left * a.u - right * b.u) / (left - right);
        const auto behind = [sm](double mass, double s, const Gas& q, double energy) {
            const double rho = mass / (s - sm);
            return FvState{rho, rho * sm, rho * q.v, rho * (energy / q.density + (sm - q.u) * (sm + q.pressure / mass))};
        };
        return three_wave_flux(l, r, gas_flux(l, gamma), gas_flux(r, gamma), sl, sm, sr, behind(left, sl, a, l.back()), behind(right, sr, b, r.back()));
    });
    out.roe = along([gamma](const FvState& l, const FvState& r) {
        const Gas a = gas_of(l, gamma);
        const Gas b = gas_of(r, gamma);
        const Gas m = gas_mean(a, b, gamma);
        const double c = m.sound;
        const double dp = b.pressure - a.pressure;
        const double du = m.density * c * (b.u - a.u);
        const double dv = m.density * (b.v - a.v);
        const double entropy = b.density - a.density - dp / (c * c);
        const std::array waves{Wave{m.u - c, combine((dp - du) / (2 * c * c), {1, m.u - c, m.v, m.enthalpy - m.u * c}, 0, {})},
                               Wave{m.u, combine(entropy, {1, m.u, m.v, (m.u * m.u + m.v * m.v) / 2}, dv, {0, 0, 1, m.v})},
                               Wave{m.u + c, combine((dp + du) / (2 * c * c), {1, m.u + c, m.v, m.enthalpy + m.u * c}, 0, {})}};
        return roe_flux(gas_flux(l, gamma), gas_flux(r, gamma), waves, std::abs(m.u) + c);
    });
    out.godunov = along([gamma](const FvState& l, const FvState& r) {
        const Gas a = gas_of(l, gamma);
        const Gas b = gas_of(r, gamma);
        constexpr double none = std::numeric_limits<double>::quiet_NaN();  // the solver reports it
        const auto star = gas_riemann({a.density, a.u, a.pressure}, {b.density, b.u, b.pressure}, gamma);
        const auto at = sample_gas_riemann({a.density, a.u, a.pressure}, {b.density, b.u, b.pressure}, gamma, 0);
        if (!star || !at) {
            return FvState{none, none, none, none};
        }
        const auto& [rho, u, p] = *at;
        const double v = star->velocity >= 0 ? a.v : b.v;
        return gas_flux({rho, rho * u, rho * v, p / (gamma - 1) + rho * (u * u + v * v) / 2}, gamma);
    });
    return out;
}

auto riemann_flux(const FluxSystem& system, RiemannFlux kind, const FvState& left, const FvState& right, std::size_t axis) -> Result<FvState> {
    if (!good_system(system) || axis > 1 || !admissible(system, left) || !admissible(system, right)) {
        return domain<FvState>();
    }
    return choose(system, kind).and_then([&](const FvFlux& f) {
        const FvState out = f(left, right, axis);
        return all_finite(out) ? Result<FvState>{out} : domain<FvState>();
    });
}

// --- Reconstruction --------------------------------------------------------------------------

auto limited_slope(CellReconstruction kind, double backward, double forward) -> Result<double> {
    if (kind >= CellReconstruction::weno5 || !std::isfinite(backward) || !std::isfinite(forward)) {
        return domain<double>();
    }
    const double out = slope_of(kind, backward, forward);
    return std::isfinite(out) ? Result<double>{out} : domain<double>();
}

auto weno5_edge(const std::array<double, 5>& averages) -> Result<double> {
    const auto& [a, b, c, d, e] = averages;
    const double out = weno_value(a, b, c, d, e);
    return std::isfinite(out) ? Result<double>{out} : domain<double>();
}

// --- Solution ---------------------------------------------------------------------------------

auto cell_center(const FvGrid& grid, std::size_t i, std::size_t j) -> Result<std::array<double, 2>> {
    if (!good_grid(grid) || i >= grid.cells.front() || j >= grid.cells.back()) {
        return domain<std::array<double, 2>>();
    }
    const auto [hx, hy] = widths(grid);
    return std::array{grid.lower.front() + (static_cast<double>(i) + 0.5) * hx, grid.lower.back() + (static_cast<double>(j) + 0.5) * hy};
}

auto cell_averages(const FvGrid& grid, const std::function<FvState(const std::array<double, 2>&)>& q) -> Result<std::vector<FvState>> {
    if (!good_grid(grid) || !q) {
        return domain<std::vector<FvState>>();
    }
    static const std::array<std::pair<double, double>, 3> rule{{{-std::sqrt(0.6) / 2, 5.0 / 18}, {0.0, 8.0 / 18}, {std::sqrt(0.6) / 2, 5.0 / 18}}};
    const auto [hx, hy] = widths(grid);
    std::vector<FvState> out;
    for (std::size_t j = 0; j < grid.cells.back(); ++j) {
        for (std::size_t i = 0; i < grid.cells.front(); ++i) {
            FvState& sum = out.emplace_back();
            for (const auto& [x, wx] : rule) {
                for (const auto& [y, wy] : rule) {
                    sum = combine(1, sum, wx * wy, q({grid.lower.front() + (static_cast<double>(i) + 0.5 + x) * hx, grid.lower.back() + (static_cast<double>(j) + 0.5 + y) * hy}));
                }
            }
            if (!all_finite(sum)) {
                return domain<std::vector<FvState>>();
            }
        }
    }
    return out;
}

auto total_content(const FvGrid& grid, std::span<const FvState> averages) -> Result<FvState> {
    if (!good_grid(grid) || averages.size() != grid.cells.front() * grid.cells.back()) {
        return domain<FvState>();
    }
    const auto [hx, hy] = widths(grid);
    const FvState sum = std::ranges::fold_left(averages, FvState{}, [](const FvState& a, const FvState& b) { return combine(1, a, 1, b); });
    const FvState out = combine(hx * hy, sum, 0, {});
    return all_finite(out) ? Result<FvState>{out} : domain<FvState>();
}

auto solve_finite_volumes(const FluxSystem& system, const FvGrid& grid, std::vector<FvState> initial, double end, const FvOptions& options) -> Result<FvSolution> {
    if (!good_system(system) || !good_grid(grid) || initial.size() != grid.cells.front() * grid.cells.back() || !(end >= 0) || !std::isfinite(end) ||
        !(options.cfl > 0 && options.cfl <= 1) || !(options.max_step > 0) || options.order < 1 || options.order > 3 || options.reconstruction > CellReconstruction::weno5) {
        return domain<FvSolution>();
    }
    for (const auto& [low, high] : options.boundary) {
        if ((low == FvBoundary::periodic) != (high == FvBoundary::periodic) || ((low == FvBoundary::reflecting || high == FvBoundary::reflecting) && !system.momentum)) {
            return domain<FvSolution>();
        }
    }
    const auto fine = [&](const std::vector<FvState>& q) { return std::ranges::all_of(q, [&](const FvState& state) { return admissible(system, state); }); };
    if (!fine(initial)) {
        return domain<FvSolution>();
    }
    return choose(system, options.flux).and_then([&](const FvFlux& face) -> Result<FvSolution> {
        const Stepper stepper{.system = system, .grid = grid, .options = options, .face = face, .width = widths(grid)};
        // Shu and Osher's methods: each stage is a q0 + (1 - a) (q + dt rate(q)), at time t + c dt.
        using Stages = std::vector<std::pair<double, double>>;
        const Stages stages = options.order == 1 ? Stages{{0, 0}} : options.order == 2 ? Stages{{0, 0}, {0.5, 1}} : Stages{{0, 0}, {0.75, 1}, {1.0 / 3, 0.5}};
        FvSolution out{.averages = std::move(initial)};
        while (out.time < end) {
            if (out.steps == options.max_steps) {
                return make_error<FvSolution>(MathError::not_converged);
            }
            const double pace = stepper.pace(out.averages);
            const double wanted = std::min(pace > 0 ? options.cfl / pace : std::numeric_limits<double>::infinity(), options.max_step);
            const bool last = !(out.time + wanted < end);
            const double dt = last ? end - out.time : wanted;
            if (!(out.time + dt > out.time)) {
                return make_error<FvSolution>(MathError::not_converged);
            }
            std::vector<FvState> q = out.averages;
            for (const auto& [kept, when] : stages) {
                const std::vector<FvState> rate = stepper.rate(q, out.time + when * dt);
                for (const auto& [slot, start, slope] : std::views::zip(q, out.averages, rate)) {
                    slot = combine(kept, start, 1 - kept, combine(1, slot, dt, slope));
                }
                if (!fine(q)) {
                    return make_error<FvSolution>(MathError::not_converged);
                }
            }
            out.averages = std::move(q);
            out.time = last ? end : out.time + dt;
            ++out.steps;
        }
        return out;
    });
}

}  // namespace nimblecas
