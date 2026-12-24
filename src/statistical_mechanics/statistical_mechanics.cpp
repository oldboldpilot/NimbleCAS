// The implementation of nimblecas.statistical_mechanics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.statistical_mechanics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.special;
import nimblecas.quadrature;

namespace nimblecas {

namespace {

constexpr double pi = std::numbers::pi;

auto hot(double t) -> bool { return std::isfinite(t) && t > 0; }
template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto square(double x) -> double { return x * x; }

// The ensemble from ln Z and the moments of the energy.
auto assemble(double log_z, double energy, double variance, double t) -> Result<Thermodynamics> {
    const Thermodynamics out{.log_partition = log_z, .energy = energy, .free_energy = -t * log_z,
                             .entropy = log_z + energy / t, .heat_capacity = variance / t / t};
    const bool good = std::isfinite(out.log_partition) && std::isfinite(out.energy) && std::isfinite(out.free_energy) &&
                      std::isfinite(out.entropy) && std::isfinite(out.heat_capacity);
    return good ? Result<Thermodynamics>{out} : make_error<Thermodynamics>(MathError::overflow);
}

// x / (exp(x) - 1) and x^2 exp(x) / (exp(x) - 1)^2 for x >= 0.
auto planck(double x) -> double { return x == 0.0 ? 1.0 : x / std::expm1(x); }
auto einstein(double x) -> double { return x < 1e-9 ? 1.0 : x > 1400 ? 0.0 : square(x / 2 / std::sinh(x / 2)); }

// The complete elliptic integrals K and K - E for the complementary modulus k' in (0, 1], by the
// arithmetic-geometric mean. The parameter 1 - k'^2 would round to 1 for small k'.
struct Elliptic {
    double k = 0.0;
    double k_less_e = 0.0;
};
auto elliptic(double complement) -> Elliptic {
    double a = 1.0;
    double b = complement;
    double weight = 0.5;
    double sum = weight * (1 - complement) * (1 + complement);
    for (int i = 0; i < 40 && a - b > 1e-16 * a; ++i) {
        const double c = (a - b) / 2;
        const double mean = std::midpoint(a, b);
        b = std::sqrt(a * b);
        a = mean;
        weight *= 2;
        sum += weight * c * c;
    }
    const double k = pi / 2 / a;
    return {.k = k, .k_less_e = k * sum};
}

// The root of an increasing function between two points where it changes sign.
template <class F>
auto bisect(F f, double low, double high) -> Result<double> {
    for (int i = 0; i < 200; ++i) {
        const double middle = std::midpoint(low, high);
        if (middle <= low || middle >= high) {
            break;
        }
        const Result<double> v = f(middle);
        if (!v) {
            return v;
        }
        (*v < 0 ? low : high) = middle;
    }
    return std::midpoint(low, high);
}

}  // namespace

// --- Ensembles ---------------------------------------------------------------

auto canonical_ensemble(std::span<const EnergyLevel> levels, double temperature) -> Result<Thermodynamics> {
    if (!hot(temperature) || levels.empty() || !std::ranges::all_of(levels, [](const EnergyLevel& l) {
            return std::isfinite(l.energy) && std::isfinite(l.degeneracy) && l.degeneracy > 0;
        })) {
        return domain<Thermodynamics>();
    }
    // Weights relative to the greatest one, and energies relative to the lowest.
    const double ground = std::ranges::min(levels, {}, &EnergyLevel::energy).energy;
    const auto exponent = [&](const EnergyLevel& l) { return std::log(l.degeneracy) - (l.energy - ground) / temperature; };
    const double top = std::ranges::max(levels | std::views::transform(exponent));
    double sum = 0.0;
    double first = 0.0;
    for (const EnergyLevel& l : levels) {
        const double w = std::exp(exponent(l) - top);
        sum += w;
        first += w == 0.0 ? 0.0 : w * (l.energy - ground);
    }
    const double mean = first / sum;
    double second = 0.0;
    for (const EnergyLevel& l : levels) {
        const double w = std::exp(exponent(l) - top);
        second += w == 0.0 ? 0.0 : w * square(l.energy - ground - mean);
    }
    return assemble(top + std::log(sum) - ground / temperature, ground + mean, second / sum, temperature);
}
auto oscillator_ensemble(double quantum, double temperature) -> Result<Thermodynamics> {
    if (!hot(temperature) || !hot(quantum)) {
        return domain<Thermodynamics>();
    }
    const double x = quantum / temperature;
    if (!std::isfinite(x) || x == 0.0) {
        return make_error<Thermodynamics>(MathError::overflow);
    }
    const double excited = temperature * planck(x);
    // The entropy from its own formula: ln Z + E/T cancels for large x.
    return assemble(-x / 2 - std::log(-std::expm1(-x)), quantum / 2 + excited, 0.0, temperature)
        .transform([&](Thermodynamics out) {
            out.entropy = planck(x) - std::log(-std::expm1(-x));
            out.heat_capacity = einstein(x);
            return out;
        });
}
auto rotor_ensemble(double rotational_constant, double temperature) -> Result<Thermodynamics> {
    if (!hot(temperature) || !hot(rotational_constant)) {
        return domain<Thermodynamics>();
    }
    const double x = rotational_constant / temperature;
    if (x < 1e-8) {
        return make_error<Thermodynamics>(MathError::not_implemented);
    }
    double sum = 1.0;
    double first = 0.0;
    double second = 0.0;
    for (double l = 1.0;; ++l) {
        const double e = l * (l + 1);
        const double w = (2 * l + 1) * std::exp(-x * e);
        sum += w;
        first += w * e;
        second += w * e * e;
        if (x * e > 1.0 && w * e * e <= 1e-19 * second) {
            break;
        }
        if (w == 0.0) {
            break;
        }
    }
    const double mean = first / sum;
    return assemble(std::log(sum), rotational_constant * mean, 0.0, temperature).transform([&](Thermodynamics out) {
        out.heat_capacity = x * x * (second / sum - mean * mean);
        return out;
    });
}
auto symbolic_thermodynamics(const Expr& log_partition, std::string_view beta) -> Result<SymbolicThermodynamics> {
    using Out = SymbolicThermodynamics;
    const Expr b = Expr::symbol(std::string{beta});
    const auto first = differentiate(log_partition, beta);
    return first.and_then([&](const Expr& d) { return differentiate(d, beta); }).and_then([&](const auto& second) -> Result<Out> {
        const auto energy = simplify(Expr::product({Expr::integer(-1), *first}));
        const auto variance = simplify(second);
        const auto capacity = simplify(Expr::product({b, b, second}));
        const auto entropy = simplify(Expr::sum({log_partition, Expr::product({Expr::integer(-1), b, *first})}));
        return try_for_each(std::array{std::cref(energy), std::cref(variance), std::cref(capacity), std::cref(entropy)}, [&](const auto& r) -> Result<void> {
            if (!r.get()) {
                return make_error<void>(r.get().error());
            }
            return {};
        }).and_then([&]() -> Result<Out> { return Out{.energy = *energy, .variance = *variance, .heat_capacity = *capacity, .entropy = *entropy}; });
    });
}

// --- Gases -------------------------------------------------------------------

auto thermal_wavelength(double mass, double kelvin) -> Result<double> {
    if (!hot(mass) || !hot(kelvin)) {
        return domain<double>();
    }
    // The Planck and Boltzmann constants are exact in the SI.
    constexpr double h = 6.62607015e-34;
    constexpr double k = 1.380649e-23;
    const double out = h / std::sqrt(2 * pi * k) / std::sqrt(mass) / std::sqrt(kelvin);
    return std::isfinite(out) ? Result<double>{out} : make_error<double>(MathError::overflow);
}
auto sackur_tetrode(double reduced_volume) -> Result<double> {
    return hot(reduced_volume) ? Result<double>{std::log(reduced_volume) + 2.5} : domain<double>();
}
auto fermi_gas(double t) -> Result<QuantumGas> {
    if (!(t >= 1e-3 && t <= 1e6)) {
        return domain<QuantumGas>();
    }
    // F_1/2(eta) = 4 / (3 sqrt pi) t^(-3/2). F_1/2 is below exp(eta), and above its value for T = 0.
    const double filling = 4 / (3 * std::sqrt(pi)) * std::pow(t, -1.5);
    return bisect([&](double x) { return fermi_dirac(0.5, x).transform([&](double f) { return f - filling; }); },
                            std::log(filling) - 1, 1 / t + 2).and_then([&](const auto& eta) -> Result<QuantumGas> {
        return fermi_dirac(1.5, eta).transform([&](double f) {
            return QuantumGas{.chemical_potential = eta * t, .energy = 1.5 * t * f / filling};
        });
    });
}
auto bose_gas(double t) -> Result<QuantumGas> {
    if (!(t >= 1e-6 && t <= 1e6)) {
        return domain<QuantumGas>();
    }
    return bose_einstein(0.5, 0.0).and_then([&](const auto& top) -> Result<QuantumGas> {
        const double part = std::pow(t, 1.5);  // of the particles that are not condensed, at eta = 0
        // G_1/2(eta) = zeta(3/2) t^(-3/2), and G is above exp(eta).
        const double filling = top / part;
        const auto excess = [&](double x) { return bose_einstein(0.5, x).transform([&](double g) { return g - filling; }); };
        return (t > 1 ? bisect(excess, std::log(filling) - 2, 0.0) : Result<double>{0.0}).and_then([&](double eta) {
            return bose_einstein(1.5, eta).transform([&](double g) {
                return QuantumGas{.chemical_potential = eta * t, .energy = 1.5 * t * part * g / top,
                                  .condensate = std::max(0.0, 1 - part)};
            });
        });
    });
}
auto einstein_heat_capacity(double x) -> Result<double> {
    return std::isfinite(x) && x >= 0 ? Result<double>{einstein(x)} : domain<double>();
}
auto debye_heat_capacity(double x) -> Result<double> {
    if (!std::isfinite(x) || x < 0) {
        return domain<double>();
    }
    if (x < 0.01) {
        return 1 - x * x / 20 + square(x * x) / 560;
    }
    if (x > 50) {  // the difference below would cancel nothing, but the law of T^3 is exact here
        return 4 * square(pi * pi) / (5 * x * x * x);
    }
    return debye(3, x).transform([x](double d) { return 4 * d - 3 * planck(x); });
}
auto second_virial(const PairPotential& potential, double temperature, double scale, std::span<const double> jumps)
    -> Result<double> {
    if (!hot(temperature) || !hot(scale) || !potential || !std::ranges::all_of(jumps, hot)) {
        return domain<double>();
    }
    const auto mayer = [&](double r) {
        const double u = potential(r * scale);
        // The core: exp(-inf) is 0. A potential that is not a number spoils the integral, and is seen.
        return std::expm1(-u / temperature) * r * r;
    };
    QuadratureOptions options;
    options.relative = 1e-9;
    options.absolute = 0.0;
    options.breakpoints = {0.5, 1.0, 1.5, 2.5, 5.0, 20.0};
    for (const double jump : jumps) {
        options.breakpoints.push_back(jump / scale);
    }
    std::ranges::sort(options.breakpoints);
    const auto repeated = std::ranges::unique(options.breakpoints);
    options.breakpoints.erase(repeated.begin(), repeated.end());
    return integrate_adaptive(mayer, 0.0, std::numeric_limits<double>::infinity(), options)
        .and_then([&](const auto& r) -> Result<double> {
            const double out = -2 * pi * scale * scale * scale * r.value;
            return std::isfinite(out) ? Result<double>{out} : make_error<double>(MathError::overflow);
        });
}
auto lennard_jones_virial(double temperature) -> Result<double> {
    if (!(temperature >= 0.1 && temperature <= 1e6)) {
        return domain<double>();
    }
    // -(pi / 6) (4/T)^(1/4) sum_n (4/T)^(n/2) Gamma((2n - 1)/4) / n!, n = 0, 1, .., from the expansion of
    // the attractive part. Only the term n = 0 is positive in the result.
    const double y = std::sqrt(4 / temperature);
    double sum = 0.0;
    double log_power = 0.0;
    double log_factorial = 0.0;
    for (int n = 1; n <= 2000; ++n) {
        log_power += std::log(y);
        log_factorial += std::log(static_cast<double>(n));
        const double term = std::exp(std::lgamma((2.0 * n - 1) / 4) + log_power - log_factorial);
        sum += term;
        if (term < 1e-18 * sum && n > 4) {
            break;
        }
    }
    constexpr double first = 4 * 1.2254167024651776;  // -Gamma(-1/4) = 4 Gamma(3/4)
    return pi / 6 * std::sqrt(y) * (first - sum);
}

// --- Spins -------------------------------------------------------------------

namespace {

// The product of the eigenvalues over e^2K is 1 - e^(-4K), here over e^(2 size), which is at least e^(-4K). For a small K
// the difference of the two exponentials would have no digits, and at 0 perhaps the wrong sign.
auto scaled_product(double k, double size) -> double {
    return k > 0 ? -std::expm1(-4 * k) * std::exp(-2 * size) : std::expm1(4 * k) * std::exp(-4 * k - 2 * size);
}

}  // namespace

auto ising_chain(double coupling, double field, double temperature) -> Result<IsingChain> {
    if (!hot(temperature) || !std::isfinite(coupling) || !std::isfinite(field)) {
        return domain<IsingChain>();
    }
    const double k = coupling / temperature;
    const double b = std::abs(field) / temperature;
    if (!(std::abs(k) < 1e150 && b < 1e150)) {
        return make_error<IsingChain>(MathError::overflow);
    }
    // The eigenvalues are e^K (cosh b +- r), r = sqrt(sinh^2 b + e^(-4K)). Everything is divided by the
    // size of the greatest term, exp(max(b, -2K)).
    const double size = std::max(b, -2 * k);
    const double c = (std::exp(b - size) + std::exp(-b - size)) / 2;
    const double s = (std::exp(b - size) - std::exp(-b - size)) / 2;
    const double q = std::exp(-2 * k - size);
    const double r = std::hypot(s, q);
    const double log_top = k + size + std::log(c + r);
    const double m = r == 0.0 ? 0.0 : s / r;
    // -d ln(lambda) / d beta, with d r / d K = -2 q^2 / r.
    const double by_k = 1 - (r == 0.0 ? 0.0 : 2 * q * (q / r) / (c + r));
    const double energy = -coupling * by_k - std::abs(field) * m;
    const double product = scaled_product(k, size);
    const double ratio = std::abs(product) / square(c + r);
    const double length = k == 0.0 ? 0.0 : ratio >= 1 ? std::numeric_limits<double>::infinity() : -1 / std::log(ratio);
    return IsingChain{.free_energy = -temperature * log_top, .energy = energy, .magnetization = field < 0 ? -m : m,
                      .correlation_length = length};
}
auto ising_ring_log_partition(double coupling, double field, double temperature, std::int64_t n) -> Result<double> {
    if (n < 1 || n > (std::int64_t{1} << 53)) {
        return domain<double>();
    }
    return ising_chain(coupling, field, temperature).transform([&](const IsingChain& chain) {
        const double k = coupling / temperature;
        const double b = std::abs(field) / temperature;
        const double size = std::max(b, -2 * k);
        const double c = (std::exp(b - size) + std::exp(-b - size)) / 2;
        const double s = (std::exp(b - size) - std::exp(-b - size)) / 2;
        const double q = std::exp(-2 * k - size);
        // The smaller eigenvalue over the greater, with its sign, from the product.
        const double top = c + std::hypot(s, q);
        const double ratio = scaled_product(k, size) / square(top);
        const auto count = static_cast<double>(n);
        // For an odd ring of an antiferromagnet the powers nearly cancel: ratio = -(1 - 2c / top).
        const double rest = ratio < 0 && n % 2 != 0 ? std::log(-std::expm1(count * std::log1p(-std::min(1.0, 2 * c / top))))
                                                    : std::log1p(std::pow(std::abs(ratio), count));
        return count * (-chain.free_energy / temperature) + rest;
    }).and_then([](double v) { return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow); });
}
auto ising_critical_temperature(double coupling) -> Result<double> {
    return std::isfinite(coupling) ? Result<double>{2 * std::abs(coupling) / std::asinh(1.0)} : domain<double>();
}
auto ising_square(double coupling, double temperature) -> Result<IsingSquare> {
    if (!hot(temperature) || !std::isfinite(coupling)) {
        return domain<IsingSquare>();
    }
    // The lattice is bipartite: the sign of J changes nothing but the kind of order.
    const double j = std::abs(coupling);
    const double k = j / temperature;
    if (k == 0.0) {
        return IsingSquare{.free_energy = -temperature * std::numbers::ln2, .entropy = std::numbers::ln2};
    }
    const double critical = std::asinh(1.0) / 2;
    if (std::abs(k / critical - 1) < 1e-12) {
        return make_error<IsingSquare>(MathError::overflow);
    }
    // e = exp(-4K) keeps every quantity in range. kappa = 2 sinh 2K / cosh^2 2K, and
    // 1 - kappa^2 = (2 tanh^2 2K - 1)^2 = prime^2.
    const double e = std::exp(-4 * k);
    const double tanh2 = -std::expm1(-4 * k) / (1 + e);
    const double kappa = 4 * std::exp(-2 * k) * -std::expm1(-4 * k) / square(1 + e);
    // The factor sinh 2K - 1 keeps the digits of 2 tanh^2 2K - 1 at its zero, the critical point.
    const double sinh2 = std::sinh(std::min(2 * k, 350.0));
    const double root = std::exp(-2 * k) * 2 / (1 + e);  // 1 / cosh 2K
    const double prime = k > 170 ? 1.0 : (sinh2 - 1) * (sinh2 + 1) * root * root;
    const auto [k1, k_less_e] = elliptic(std::abs(prime));
    return integrate_adaptive(
        [kappa](double phi) { return std::log1p(std::sqrt(std::max(0.0, 1 - square(kappa * std::sin(phi))))); }, 0.0, pi / 2).and_then([&](const auto& part) -> Result<IsingSquare> {
        // ln(sqrt 2 cosh 2K) + the integral over pi.
        const double log_z = 2 * k + std::log1p(e) - std::numbers::ln2 / 2 + part.value / pi;
        IsingSquare out;
        out.free_energy = -temperature * log_z;
        out.energy = -j / tanh2 * (1 + 2 / pi * prime * k1);
        out.entropy = std::max(0.0, log_z + out.energy / temperature);
        out.heat_capacity = std::max(0.0, 4 / pi * square(k / tanh2) * (k_less_e - (1 - prime) * (pi / 2 + prime * k1) / 2));
        out.magnetization = k > critical ? std::pow(-std::expm1(-4 * std::log(sinh2)), 0.125) : 0.0;
        return std::move(out);
    });
}
auto ising_state_counts(std::int64_t rows, std::int64_t columns, bool periodic) -> Result<std::vector<std::int64_t>> {
    using Counts = std::vector<std::int64_t>;
    const std::int64_t least = periodic ? 3 : 1;
    if (rows < least || columns < least) {
        return domain<Counts>();
    }
    if (columns > 6 || rows > 60 || rows * columns > 60) {
        return make_error<Counts>(MathError::overflow);
    }
    const auto width = static_cast<unsigned>(columns);
    const std::size_t states = std::size_t{1} << width;
    const std::int64_t bonds = periodic ? 2 * rows * columns : rows * (columns - 1) + columns * (rows - 1);
    const auto degree = static_cast<std::size_t>(bonds) + 1;
    // Unsatisfied bonds within a row.
    const auto within = [&](std::size_t row) {
        const std::size_t shifted = row >> 1U | (periodic ? (row & 1U) << (width - 1) : (row >> (width - 1)) << (width - 1));
        return static_cast<std::size_t>(std::popcount(row ^ shifted));
    };
    // The rows are added one at a time. `table` maps the last row to the counts, for a first row.
    using Table = std::vector<Counts>;
    const auto shift_add = [](Counts& to, const Counts& from, std::size_t by) {
        for (const auto& [sum, v] : std::views::zip(to | std::views::drop(by), from)) {
            sum += v;
        }
    };
    Counts out(degree, 0);
    const auto grow = [&](Table table) {
        for (std::int64_t r = 1; r < rows; ++r) {
            Table next(states, Counts(degree, 0));
            for (std::size_t to = 0; to < states; ++to) {
                for (std::size_t from = 0; from < states; ++from) {
                    shift_add(next.at(to), table.at(from), within(to) + static_cast<std::size_t>(std::popcount(to ^ from)));
                }
            }
            table = std::move(next);
        }
        return table;
    };
    if (!periodic) {
        Table table(states, Counts(degree, 0));
        for (std::size_t s = 0; s < states; ++s) {
            table.at(s).at(within(s)) = 1;
        }
        for (const Counts& c : grow(std::move(table))) {
            shift_add(out, c, 0);
        }
        return out;
    }
    // Turning all spins over changes nothing, so half of the first rows are enough.
    for (std::size_t first = 0; first < states / 2; ++first) {
        Table table(states, Counts(degree, 0));
        table.at(first).at(within(first)) = 2;
        const Table last = grow(std::move(table));
        for (std::size_t s = 0; s < states; ++s) {
            shift_add(out, last.at(s), static_cast<std::size_t>(std::popcount(s ^ first)));
        }
    }
    return out;
}
auto mean_field_magnetization(double coupling, double neighbours, double field, double temperature) -> Result<double> {
    if (!hot(temperature) || !std::isfinite(coupling) || !std::isfinite(neighbours) || !std::isfinite(field) || coupling < 0 ||
        neighbours < 0) {
        return domain<double>();
    }
    const double k = coupling * neighbours / temperature;
    const double b = std::abs(field) / temperature;
    if (!std::isfinite(k) || !std::isfinite(b)) {
        return make_error<double>(MathError::overflow);
    }
    if (b == 0.0 && k <= 1) {
        return 0.0;
    }
    // m - tanh(K m + b) is negative just above the lower end and changes sign once: it is convex there.
    // Without a field the lower end is a point below the root, from tanh x > x - x^3/3.
    const double low = b > 0 ? 0.0 : std::sqrt(3 * (k - 1) / k) / k * 0.999;
    return bisect([&](double m) -> Result<double> { return m - std::tanh(k * m + b); }, std::min(low, 1.0), 1.0)
        .transform([&](double m) { return field < 0 ? -m : m; });
}

}  // namespace nimblecas
