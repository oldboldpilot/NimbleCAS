// @author Olumuyiwa Oluwasanmi

module nimblecas.thermofluid;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;

namespace nimblecas::sim {

namespace {

constexpr double kMolar = 8.314462618;  // J/(mol K), CODATA 2018
constexpr double kCriticalT = 647.096;
constexpr double kCriticalP = 22.064e6;
constexpr double kCriticalDensity = 322.0;
constexpr double kTriple = 273.16;
constexpr double kMolarRatio = 0.621945;  // water vapour / dry air (ASHRAE)
// Smoothing of the direction of a flow, kg/s. It also lets a junction without flow take the mean
// of its surroundings.
constexpr double kStill = 1e-6;

// One notation for numbers and expressions, so each correlation is written once.
auto plus(double a, double b) -> double { return a + b; }
auto plus(const Expr& a, const Expr& b) -> Expr { return a.add(b); }
auto by(double a, double b) -> double { return a * b; }
auto by(const Expr& a, const Expr& b) -> Expr { return a.mul(b); }
auto raised(double a, double e) -> double { return std::pow(a, e); }
auto raised(const Expr& a, double e) -> Expr {
    return Expr::power(a, e == std::floor(e) ? Expr::integer(static_cast<long long>(e))
                                             : Expr::real(e));
}
auto exponential(double a) -> double { return std::exp(a); }
auto exponential(const Expr& a) -> Expr { return Expr::apply("exp", {a}); }
template <class T>
auto lift(double v) -> T {
    if constexpr (std::same_as<T, double>) {
        return v;
    } else {
        return Expr::real(v);
    }
}

struct Term {
    double coefficient;
    double exponent;
};

template <class T, std::size_t N>
auto series_of(const T& tau, const std::array<Term, N>& terms) -> T {
    T out = lift<T>(0.0);
    for (const Term& term : terms) {
        out = plus(out, by(lift<T>(term.coefficient), raised(tau, term.exponent)));
    }
    return out;
}

template <class T>
struct Line {
    T pressure;
    T liquid_density;
    T vapour_density;
    T liquid_enthalpy;
    T vapour_enthalpy;
};

// IAPWS SR1-86(1992).
template <class T>
auto saturation_line(const T& temperature) -> Line<T> {
    static constexpr std::array<Term, 6> kPressure{{{-7.85951783, 1.0},
                                                    {1.84408259, 1.5},
                                                    {-11.7866497, 3.0},
                                                    {22.6807411, 3.5},
                                                    {-15.9618719, 4.0},
                                                    {1.80122502, 7.5}}};
    static constexpr std::array<Term, 6> kLiquid{{{1.99274064, 1.0 / 3},
                                                  {1.09965342, 2.0 / 3},
                                                  {-0.510839303, 5.0 / 3},
                                                  {-1.75493479, 16.0 / 3},
                                                  {-45.5170352, 43.0 / 3},
                                                  {-6.74694450e5, 110.0 / 3}}};
    static constexpr std::array<Term, 6> kVapour{{{-2.03150240, 2.0 / 6},
                                                  {-2.68302940, 4.0 / 6},
                                                  {-5.38626492, 8.0 / 6},
                                                  {-17.2991605, 18.0 / 6},
                                                  {-44.7586581, 37.0 / 6},
                                                  {-63.9201063, 71.0 / 6}}};
    static constexpr std::array<Term, 5> kEnthalpy{{{-5.65134998e-8, -19.0},
                                                    {2690.66631, 1.0},
                                                    {127.287297, 4.5},
                                                    {-135.003439, 5.0},
                                                    {0.981825814, 54.5}}};
    const T theta = by(temperature, lift<T>(1.0 / kCriticalT));
    const T tau = plus(lift<T>(1.0), by(lift<T>(-1.0), theta));
    const T inverse = raised(theta, -1.0);
    const T sum = series_of(tau, kPressure);
    // ln(p / pc) = sum / theta
    const T pressure = by(lift<T>(kCriticalP), exponential(by(sum, inverse)));
    // dp/dT = -(p / T) (ln(p / pc) + d sum / d tau)
    T slope = lift<T>(0.0);
    for (const Term& term : kPressure) {
        slope = plus(slope, by(lift<T>(term.coefficient * term.exponent),
                               raised(tau, term.exponent - 1.0)));
    }
    const T dp = by(by(lift<T>(-1.0), by(pressure, raised(temperature, -1.0))),
                    plus(by(sum, inverse), slope));
    const T liquid =
        by(lift<T>(kCriticalDensity), plus(lift<T>(1.0), series_of(tau, kLiquid)));
    const T vapour = by(lift<T>(kCriticalDensity), exponential(series_of(tau, kVapour)));
    // alpha, J/kg
    const T alpha =
        by(lift<T>(1000.0), plus(lift<T>(-1135.905627715), series_of(theta, kEnthalpy)));
    const auto enthalpy = [&](const T& density) {
        return plus(alpha, by(by(temperature, dp), raised(density, -1.0)));
    };
    return {pressure, liquid, vapour, enthalpy(liquid), enthalpy(vapour)};
}

// IAPWS-IF97 region 4.
constexpr std::array<double, 10> kRegion4{
    0.11670521452767e4,  -0.72421316703206e6, -0.17073846940092e2, 0.12020824702470e5,
    -0.32325550322333e7, 0.14915108613530e2,  -0.48232657361591e4, 0.40511340542057e6,
    -0.23855557567849,   0.65017534844798e3};

auto positive(double v) -> bool { return v > 0.0 && std::isfinite(v); }

auto fraction_sum(std::span<const double> y, std::size_t species) -> bool {
    return y.size() == species &&
           std::ranges::all_of(y, [](double v) { return v >= 0.0 && std::isfinite(v); }) &&
           std::abs(std::ranges::fold_left(y, 0.0, std::plus<>{}) - 1.0) <= 1e-9;
}

auto good(const GasSpecies& gas) -> bool {
    return positive(gas.molar_mass) && positive(gas.cp) && gas.cp > kMolar / gas.molar_mass;
}

auto good(std::span<const GasSpecies> species) -> bool {
    return !species.empty() && species.size() <= 32 &&
           std::ranges::all_of(species, [](const GasSpecies& g) { return good(g); });
}

auto refused() -> std::unexpected<MathError> { return std::unexpected(MathError::domain_error); }

// --- Component building ----------------------------------------------------------------------

auto s(std::string_view name) -> Expr { return Expr::symbol(std::string(name)); }
auto num(double v) -> Expr { return Expr::real(v); }
auto neg(const Expr& e) -> Expr { return Expr::integer(-1).mul(e); }
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(neg(b)); }
auto over(const Expr& a, const Expr& b) -> Expr {
    return a.mul(Expr::power(b, Expr::integer(-1)));
}

auto variable(Component& c, const std::string& name) -> Expr {
    c.variables.push_back(name);
    return s(name);
}

auto pin(Component& c, const std::string& name, Domain domain) -> std::pair<Expr, Expr> {
    const auto across = name + "_x";
    const auto through = name + "_f";
    c.pins.push_back({name, domain, across, through});
    const Expr a = variable(c, across);
    return {a, variable(c, through)};
}

// The flow of what `flow` carries: of the value at the side it comes from, `from` when positive.
auto carried(const Expr& flow, const Expr& from, const Expr& else_from) -> Expr {
    const Expr size = Expr::apply("sqrt", {flow.pow(Expr::integer(2)).add(num(kStill * kStill))});
    return num(0.5).mul(flow.add(size).mul(from).add(minus(flow, size).mul(else_from)));
}

// The pins of one gas connection.
struct Port {
    Expr p, m, t, h;
    std::vector<Expr> y, f;  // fraction and species flow of the species after the first
};

auto gas_port(Component& c, const std::string& name, std::size_t species) -> Port {
    const auto [p, m] = pin(c, name, Domain::pneumatic);
    const auto [t, h] = pin(c, name + "_h", Domain::thermal);
    Port out{.p = p, .m = m, .t = t, .h = h, .y = {}, .f = {}};
    for (std::size_t i = 1; i < species; ++i) {
        const auto [y, f] = pin(c, name + "_y" + std::to_string(i), Domain::chemical);
        out.y.push_back(y);
        out.f.push_back(f);
    }
    return out;
}

// sum of value(species) times its mass fraction, the fraction of the first being what is left.
auto mixed(const std::vector<Expr>& fractions, const std::vector<double>& value) -> Expr {
    Expr out = num(value.front());
    auto v = value.begin();
    for (const Expr& y : fractions) {
        out = out.add(num(*++v - value.front()).mul(y));
    }
    return out;
}

auto heat_capacities(std::span<const GasSpecies> species) -> std::vector<double> {
    return species | std::views::transform(&GasSpecies::cp) | std::ranges::to<std::vector>();
}

auto gas_constants(std::span<const GasSpecies> species) -> std::vector<double> {
    return species |
           std::views::transform([](const GasSpecies& g) { return kMolar / g.molar_mass; }) |
           std::ranges::to<std::vector>();
}

}  // namespace

auto gas_constant_of(const GasSpecies& gas) -> Result<double> {
    if (!good(gas)) {
        return refused();
    }
    return kMolar / gas.molar_mass;
}

auto heat_capacity_ratio(const GasSpecies& gas) -> Result<double> {
    return gas_constant_of(gas).transform([&](double r) { return gas.cp / (gas.cp - r); });
}

auto gas_species(std::string_view name) -> Result<GasSpecies> {
    struct Entry {
        std::string_view name;
        double molar_mass;
        double cp;
    };
    static constexpr std::array<Entry, 9> kTable{{{"air", 28.97e-3, 1005},
                                                  {"nitrogen", 28.013e-3, 1039},
                                                  {"oxygen", 31.999e-3, 918},
                                                  {"carbon_dioxide", 44.01e-3, 846},
                                                  {"water_vapour", 18.015e-3, 1864},
                                                  {"helium", 4.0026e-3, 5193},
                                                  {"argon", 39.948e-3, 520.3},
                                                  {"hydrogen", 2.016e-3, 14307},
                                                  {"methane", 16.043e-3, 2226}}};
    const auto found = std::ranges::find(kTable, name, &Entry::name);
    if (found == kTable.end()) {
        return refused();
    }
    return GasSpecies{.name = std::string(name), .molar_mass = found->molar_mass, .cp = found->cp};
}

auto gas_mixture(std::span<const GasSpecies> species, std::span<const double> mass_fractions)
    -> Result<GasSpecies> {
    if (!good(species) || !fraction_sum(mass_fractions, species.size())) {
        return refused();
    }
    double cp = 0.0;
    double moles = 0.0;  // per kg
    auto y = mass_fractions.begin();
    for (const GasSpecies& g : species) {
        cp += *y * g.cp;
        moles += *y / g.molar_mass;
        ++y;
    }
    return GasSpecies{.name = "mixture", .molar_mass = 1.0 / moles, .cp = cp};
}

auto water_saturation_pressure(double temperature) -> Result<double> {
    if (!(temperature >= 273.15 && temperature <= kCriticalT)) {
        return refused();
    }
    const auto& n = kRegion4;
    const double v = temperature + n[8] / (temperature - n[9]);
    const double a = v * v + n[0] * v + n[1];
    const double b = n[2] * v * v + n[3] * v + n[4];
    const double c = n[5] * v * v + n[6] * v + n[7];
    return 1e6 * std::pow(2 * c / (-b + std::sqrt(b * b - 4 * a * c)), 4);
}

auto water_saturation_temperature(double pressure) -> Result<double> {
    // The pressures at the two ends of the temperature range.
    if (!(pressure >= 611.212 && pressure <= kCriticalP)) {
        return refused();
    }
    const auto& n = kRegion4;
    const double beta = std::sqrt(std::sqrt(pressure / 1e6));
    const double e = beta * beta + n[2] * beta + n[5];
    const double f = n[0] * beta * beta + n[3] * beta + n[6];
    const double g = n[1] * beta * beta + n[4] * beta + n[7];
    const double d = 2 * g / (-f - std::sqrt(f * f - 4 * e * g));
    return (n[9] + d - std::sqrt((n[9] + d) * (n[9] + d) - 4 * (n[8] + n[9] * d))) / 2;
}

auto water_saturation(double temperature) -> Result<Saturation> {
    if (!(temperature >= kTriple && temperature <= kCriticalT)) {
        return refused();
    }
    const auto line = saturation_line(temperature);
    return Saturation{line.pressure, line.liquid_density, line.vapour_density,
                      line.liquid_enthalpy, line.vapour_enthalpy};
}

auto two_phase_state(double mass, double energy, double volume) -> Result<TwoPhase> {
    if (!positive(mass) || !positive(volume) || !std::isfinite(energy)) {
        return refused();
    }
    const double v = volume / mass;
    const double u = energy / mass;
    // At temperature t: the quality that gives the volume, and the energy left over, which falls
    // as t rises.
    const auto at = [&](double t) {
        const auto line = saturation_line(t);
        const double vl = 1 / line.liquid_density;
        const double vv = 1 / line.vapour_density;
        const double x = (v - vl) / (vv - vl);
        const double ul = line.liquid_enthalpy - line.pressure * vl;
        const double uv = line.vapour_enthalpy - line.pressure * vv;
        return std::pair{u - (ul + x * (uv - ul)), x};
    };
    constexpr double kTop = 640.0;
    double low = kTriple;
    double high = kTop;
    if (!(at(low).first >= 0.0 && at(high).first <= 0.0)) {
        return refused();
    }
    for (int i = 0; i < 200; ++i) {
        const double middle = 0.5 * (low + high);
        if (middle <= low || middle >= high) {
            break;
        }
        (at(middle).first >= 0.0 ? low : high) = middle;
    }
    const double x = at(low).second;
    if (!(x >= -1e-12 && x <= 1.0 + 1e-12)) {
        return refused();
    }
    const auto line = saturation_line(low);
    const double quality = std::clamp(x, 0.0, 1.0);
    return TwoPhase{low, line.pressure, quality, (1 - quality) / line.liquid_density / v};
}

auto humidity_ratio(double temperature, double pressure, double relative_humidity)
    -> Result<double> {
    return water_saturation_pressure(temperature).and_then([&](double full) -> Result<double> {
        const double vapour = relative_humidity * full;
        if (!(relative_humidity >= 0.0 && relative_humidity <= 1.0) || !positive(pressure) ||
            !(vapour < pressure)) {
            return refused();
        }
        return kMolarRatio * vapour / (pressure - vapour);
    });
}

auto relative_humidity(double temperature, double pressure, double ratio) -> Result<double> {
    return water_saturation_pressure(temperature).and_then([&](double full) -> Result<double> {
        const double phi = pressure * ratio / (kMolarRatio + ratio) / full;
        if (!(ratio >= 0.0) || !positive(pressure) || !(phi <= 1.0 + 1e-12)) {
            return refused();
        }
        return std::min(phi, 1.0);
    });
}

auto moist_air_enthalpy(double temperature, double ratio) -> Result<double> {
    if (!(temperature >= 273.15 && temperature <= kCriticalT) || !(ratio >= 0.0) ||
        !std::isfinite(ratio)) {
        return refused();
    }
    const double t = temperature - 273.15;
    return 1006.0 * t + ratio * (2'501'000.0 + 1860.0 * t);
}

auto dew_point(double pressure, double ratio) -> Result<double> {
    if (!positive(pressure) || !positive(ratio)) {
        return refused();
    }
    return water_saturation_temperature(pressure * ratio / (kMolarRatio + ratio));
}

auto wet_bulb(double temperature, double pressure, double ratio) -> Result<double> {
    // Saturating adiabatically: h(T, w) + (ws - w) h_water(Tw) = h(Tw, ws), h_water = 4186 t.
    return relative_humidity(temperature, pressure, ratio).and_then([&](const auto&) -> Result<double> {
        const double dry = 1006.0 * (temperature - 273.15) +
                           ratio * (2'501'000.0 + 1860.0 * (temperature - 273.15));
        // Where saturation exceeds the total pressure there is no value: that is above the answer.
        const auto excess = [&](double wet) -> std::optional<double> {
            const auto ws = humidity_ratio(wet, pressure, 1.0);
            if (!ws) {
                return std::nullopt;
            }
            const double t = wet - 273.15;
            return 1006.0 * t + *ws * (2'501'000.0 + 1860.0 * t) - (*ws - ratio) * 4186.0 * t - dry;
        };
        double low = 273.15;
        double high = temperature;
        const auto start = excess(low);
        if (!start || *start > 0.0) {
            return refused();  // below freezing
        }
        for (int i = 0; i < 200; ++i) {
            const double middle = 0.5 * (low + high);
            if (middle <= low || middle >= high) {
                break;
            }
            const auto value = excess(middle);
            (value && *value <= 0.0 ? low : high) = middle;
        }
        return std::move(low);
    });
}

auto heat_exchanger_effectiveness(double ntu, double ratio, Arrangement arrangement)
    -> Result<double> {
    if (!(ntu >= 0.0) || !std::isfinite(ntu) || !(ratio >= 0.0 && ratio <= 1.0)) {
        return refused();
    }
    switch (arrangement) {
        case Arrangement::parallel: return -std::expm1(-ntu * (1 + ratio)) / (1 + ratio);
        case Arrangement::counterflow: {
            const double gap = 1 - ratio;
            if (gap * (1 + ntu) < 1e-7) {
                return ntu / (1 + ntu);
            }
            const double grown = -std::expm1(-ntu * gap);  // 1 - exp(-ntu (1 - ratio))
            return grown / (gap + ratio * grown);
        }
        case Arrangement::shell_and_tube: {
            if (ntu == 0.0) {
                return 0.0;
            }
            const double root = std::hypot(1.0, ratio);
            const double e = std::exp(-ntu * root);
            return 2 / (1 + ratio + root * (1 + e) / (1 - e));
        }
        case Arrangement::one_isothermal: return -std::expm1(-ntu);
    }
    return refused();
}

auto thermal_gas_volume(std::string name, std::span<const GasSpecies> species, double volume,
                        double pressure, double temperature,
                        std::span<const double> mass_fractions) -> Result<Component> {
    if (!good(species) || !fraction_sum(mass_fractions, species.size()) || !positive(volume) ||
        !positive(pressure) || !positive(temperature)) {
        return refused();
    }
    Component c;
    c.name = std::move(name);
    const Port port = gas_port(c, "port", species.size());
    const auto [wall, heat] = pin(c, "wall", Domain::thermal);
    const Expr m = variable(c, "mass");
    const Expr u = variable(c, "energy");
    const Expr t = variable(c, "temperature");
    std::vector<Expr> y;
    std::vector<Expr> held;  // mass of each species after the first
    for (std::size_t i = 1; i < species.size(); ++i) {
        held.push_back(variable(c, "species" + std::to_string(i)));
        y.push_back(variable(c, "y" + std::to_string(i)));
    }
    const auto r = gas_constants(species);
    const auto cp = heat_capacities(species);
    std::vector<double> cv;
    std::ranges::transform(cp, r, std::back_inserter(cv), std::minus<>{});
    c.equations.push_back(minus(port.p.mul(num(volume)), m.mul(mixed(y, r)).mul(t)));
    c.equations.push_back(minus(u, m.mul(mixed(y, cv)).mul(t)));
    c.equations.push_back(minus(wall, t));
    // The volume is the junction: the state at its port is its own.
    c.equations.push_back(minus(port.t, t));
    auto outside = port.y.begin();
    for (const Expr& fraction : y) {
        c.equations.push_back(minus(*outside++, fraction));
    }
    c.equations.push_back(minus(der(m), port.m));
    c.equations.push_back(minus(der(u), port.h.add(heat)));
    auto amount = held.begin();
    auto flow = port.f.begin();
    for (const Expr& fraction : y) {
        c.equations.push_back(minus(*amount, m.mul(fraction)));
        c.equations.push_back(minus(der(*amount++), *flow++));
    }

    double r0 = 0.0;
    double cv0 = 0.0;
    auto y0 = mass_fractions.begin();
    auto rv = r.begin();
    for (const double v : cv) {
        r0 += *y0 * *rv++;
        cv0 += *y0++ * v;
    }
    const double mass0 = pressure * volume / (r0 * temperature);
    c.initial = {{"mass", mass0}, {"energy", mass0 * cv0 * temperature}};
    c.guesses = {{"temperature", temperature}, {"port_x", pressure}, {"port_h_x", temperature},
                 {"wall_x", temperature}};
    std::size_t i = 1;
    for (const double fraction : mass_fractions.subspan(1)) {
        const auto number = std::to_string(i++);
        c.initial.emplace_back("species" + number, mass0 * fraction);
        c.guesses.emplace_back("y" + number, fraction);
        c.guesses.emplace_back("port_y" + number + "_x", fraction);
    }
    c.stored = u;
    return c;
}

auto thermal_gas_restriction(std::string name, std::span<const GasSpecies> species,
                             double conductance) -> Result<Component> {
    if (!good(species) || !positive(conductance)) {
        return refused();
    }
    Component c;
    c.name = std::move(name);
    const Port a = gas_port(c, "a", species.size());
    const Port b = gas_port(c, "b", species.size());
    c.equations.push_back(minus(a.m, num(conductance).mul(minus(a.p, b.p))));
    c.equations.push_back(a.m.add(b.m));
    c.equations.push_back(a.h.add(b.h));
    const auto cp = heat_capacities(species);
    c.equations.push_back(
        minus(a.h, carried(a.m, mixed(a.y, cp).mul(a.t), mixed(b.y, cp).mul(b.t))));
    auto other = b.f.begin();
    auto far = b.y.begin();
    auto near = a.y.begin();
    for (const Expr& f : a.f) {
        c.equations.push_back(f.add(*other++));
        c.equations.push_back(minus(f, carried(a.m, *near++, *far++)));
    }
    c.guesses = {{"a_h_x", 300.0}, {"b_h_x", 300.0}};
    return c;
}

auto thermal_gas_reservoir(std::string name, std::span<const GasSpecies> species, double pressure,
                           double temperature, std::span<const double> mass_fractions)
    -> Result<Component> {
    if (!good(species) || !fraction_sum(mass_fractions, species.size()) || !positive(pressure) ||
        !positive(temperature)) {
        return refused();
    }
    Component c;
    c.name = std::move(name);
    const Port port = gas_port(c, "port", species.size());
    c.equations.push_back(minus(port.p, num(pressure)));
    c.equations.push_back(minus(port.t, num(temperature)));
    auto outside = port.y.begin();
    for (const double fraction : mass_fractions.subspan(1)) {
        c.equations.push_back(minus(*outside++, num(fraction)));
    }
    c.guesses = {{"port_x", pressure}, {"port_h_x", temperature}};
    c.supply = neg(port.h);
    return c;
}

auto two_phase_tank(std::string name, double volume, double temperature, double liquid_fraction)
    -> Result<Component> {
    if (!positive(volume) || !(temperature >= kTriple && temperature <= 640.0) ||
        !(liquid_fraction > 0.0 && liquid_fraction < 1.0)) {
        return refused();
    }
    Component c;
    c.name = std::move(name);
    const auto [ps, ms] = pin(c, "steam", Domain::pneumatic);
    const auto [hs, es] = pin(c, "steam_h", Domain::thermal);
    const auto [pw, mw] = pin(c, "water", Domain::pneumatic);
    const auto [hw, ew] = pin(c, "water_h", Domain::thermal);
    const auto [wall, heat] = pin(c, "wall", Domain::thermal);
    const Expr m = variable(c, "mass");
    const Expr u = variable(c, "energy");
    const Expr t = variable(c, "temperature");
    const Expr p = variable(c, "pressure");
    const Expr x = variable(c, "quality");
    const Line<Expr> line = saturation_line(t);
    const Expr vl = over(num(1), line.liquid_density);
    const Expr vv = over(num(1), line.vapour_density);
    const Expr ul = minus(line.liquid_enthalpy, p.mul(vl));
    const Expr uv = minus(line.vapour_enthalpy, p.mul(vv));
    c.equations.push_back(minus(p, line.pressure));
    c.equations.push_back(minus(num(volume), m.mul(vl.add(x.mul(minus(vv, vl))))));
    c.equations.push_back(minus(u, m.mul(ul.add(x.mul(minus(uv, ul))))));
    c.equations.push_back(minus(ps, p));
    c.equations.push_back(minus(pw, p));
    c.equations.push_back(minus(wall, t));
    c.equations.push_back(minus(hs, line.vapour_enthalpy));
    c.equations.push_back(minus(hw, line.liquid_enthalpy));
    c.equations.push_back(minus(der(m), ms.add(mw)));
    c.equations.push_back(minus(der(u), es.add(ew).add(heat)));

    const auto start = saturation_line(temperature);
    const double liquid = start.liquid_density * liquid_fraction * volume;
    const double vapour = start.vapour_density * (1 - liquid_fraction) * volume;
    const double energy =
        liquid * start.liquid_enthalpy + vapour * start.vapour_enthalpy - start.pressure * volume;
    c.initial = {{"mass", liquid + vapour}, {"energy", energy}};
    c.guesses = {{"temperature", temperature},
                 {"pressure", start.pressure},
                 {"quality", vapour / (liquid + vapour)},
                 {"steam_x", start.pressure},
                 {"water_x", start.pressure},
                 {"steam_h_x", start.vapour_enthalpy},
                 {"water_h_x", start.liquid_enthalpy},
                 {"wall_x", temperature}};
    c.stored = u;
    return c;
}

auto water_restriction(std::string name, double conductance) -> Result<Component> {
    if (!positive(conductance)) {
        return refused();
    }
    Component c;
    c.name = std::move(name);
    const auto [pa, ma] = pin(c, "a", Domain::pneumatic);
    const auto [ha, ea] = pin(c, "a_h", Domain::thermal);
    const auto [pb, mb] = pin(c, "b", Domain::pneumatic);
    const auto [hb, eb] = pin(c, "b_h", Domain::thermal);
    c.equations = {minus(ma, num(conductance).mul(minus(pa, pb))), ma.add(mb), ea.add(eb),
                   minus(ea, carried(ma, ha, hb))};
    return c;
}

auto water_reservoir(std::string name, double pressure, double enthalpy) -> Result<Component> {
    if (!positive(pressure) || !std::isfinite(enthalpy)) {
        return refused();
    }
    Component c;
    c.name = std::move(name);
    const auto [p, m] = pin(c, "port", Domain::pneumatic);
    const auto [h, e] = pin(c, "port_h", Domain::thermal);
    c.equations = {minus(p, num(pressure)), minus(h, num(enthalpy))};
    c.guesses = {{"port_x", pressure}, {"port_h_x", enthalpy}};
    c.supply = neg(e);
    return c;
}

auto heat_exchanger(std::string name, double cp1, double cp2, double ua, Arrangement arrangement,
                    double conductance) -> Result<Component> {
    if (!positive(cp1) || !positive(cp2) || !(ua >= 0.0) || !std::isfinite(ua) ||
        !positive(conductance)) {
        return refused();
    }
    Component c;
    c.name = std::move(name);
    struct Side {
        Expr m, in, out_h, in_h, out;
    };
    const auto side = [&](const std::string& n) -> Side {
        const auto [pa, ma] = pin(c, "a" + n, Domain::pneumatic);
        const auto [ta, ha] = pin(c, "a" + n + "_h", Domain::thermal);
        const auto [pb, mb] = pin(c, "b" + n, Domain::pneumatic);
        const auto [tb, hb] = pin(c, "b" + n + "_h", Domain::thermal);
        const Expr out = variable(c, "outlet" + n);
        c.equations.push_back(minus(ma, num(conductance).mul(minus(pa, pb))));
        c.equations.push_back(ma.add(mb));
        c.guesses.emplace_back("a" + n + "_h_x", 300.0);
        c.guesses.emplace_back("b" + n + "_h_x", 300.0);
        c.guesses.emplace_back("outlet" + n, 300.0);
        return {ma, ta, hb, ha, out};
    };
    const Side one = side("1");
    const Side two = side("2");
    const Expr c1 = num(cp1).mul(one.m);
    const Expr c2 = num(cp2).mul(two.m);
    // Cmin and the ratio, smooth where the two are equal.
    const Expr apart =
        Expr::apply("sqrt", {minus(c1, c2).pow(Expr::integer(2)).add(num(1e-12))});
    const Expr low = num(0.5).mul(minus(c1.add(c2), apart));
    const Expr high = num(0.5).mul(c1.add(c2).add(apart));
    const Expr ratio = over(low, high);
    const Expr ntu = over(num(ua), low);
    const auto exp_of = [](const Expr& e) { return Expr::apply("exp", {e}); };
    Expr effectiveness = num(0);
    switch (arrangement) {
        case Arrangement::parallel:
            effectiveness = over(minus(num(1), exp_of(neg(ntu.mul(num(1).add(ratio))))),
                                 num(1).add(ratio));
            break;
        case Arrangement::counterflow: {
            // The limit at equal capacities is reached through the smoothing of `apart`.
            const Expr e = exp_of(neg(ntu.mul(minus(num(1), ratio))));
            effectiveness = over(minus(num(1), e), minus(num(1), ratio.mul(e)));
            break;
        }
        case Arrangement::shell_and_tube: {
            const Expr root = Expr::apply("sqrt", {num(1).add(ratio.pow(Expr::integer(2)))});
            const Expr e = exp_of(neg(ntu.mul(root)));
            effectiveness = over(num(2), num(1).add(ratio).add(
                                             root.mul(over(num(1).add(e), minus(num(1), e)))));
            break;
        }
        case Arrangement::one_isothermal: effectiveness = minus(num(1), exp_of(neg(ntu))); break;
    }
    const Expr heat = variable(c, "heat");
    c.equations.push_back(minus(heat, effectiveness.mul(low).mul(minus(one.in, two.in))));
    c.equations.push_back(minus(c1.mul(minus(one.in, one.out)), heat));
    c.equations.push_back(minus(c2.mul(minus(two.out, two.in)), heat));
    // The streams enter at their inlet temperatures and leave at their outlet temperatures.
    for (const auto& [each, cp] : {std::pair{one, cp1}, std::pair{two, cp2}}) {
        c.equations.push_back(minus(each.in_h, num(cp).mul(each.m).mul(each.in)));
        c.equations.push_back(each.out_h.add(num(cp).mul(each.m).mul(each.out)));
    }
    return c;
}

}  // namespace nimblecas::sim
