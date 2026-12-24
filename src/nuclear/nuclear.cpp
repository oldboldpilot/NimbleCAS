// The implementation of nimblecas.nuclear.
// @author Olumuyiwa Oluwasanmi

module nimblecas.nuclear;

import std;
import nimblecas.core;
import nimblecas.railway;

namespace nimblecas {

namespace {

namespace k = nuclear_constants;

auto finite(std::initializer_list<double> values) -> bool {
    return std::ranges::all_of(values, [](double v) { return std::isfinite(v); });
}
// A result, or overflow when it left the range of double.
auto checked(double v) -> Result<double> { return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow); }
auto domain() { return make_error<double>(MathError::domain_error); }
auto square(double v) -> double { return v * v; }
auto is_nuclide(std::int64_t a, std::int64_t z) -> bool { return a >= 1 && a <= 400 && z >= 0 && z <= a; }

// The momentum of either particle in the centre-of-mass system: from s = W^2, without cancellation.
auto momentum(double w, double m1, double m2) -> double {
    return std::sqrt(std::max(0.0, (w - m1 - m2) * (w + m1 + m2) * (w - m1 + m2) * (w + m1 - m2))) / (2 * w);
}

using Row = std::vector<double>;

}  // namespace

// --- Masses ------------------------------------------------------------------

auto binding_energy(std::int64_t a, std::int64_t z, const MassFormula& c) -> Result<double> {
    if (!is_nuclide(a, z) || !finite({c.volume, c.surface, c.coulomb, c.asymmetry, c.pairing})) {
        return domain();
    }
    const auto mass = static_cast<double>(a);
    const auto charge = static_cast<double>(z);
    const double root = std::cbrt(mass);
    const double pair = a % 2 != 0 ? 0.0 : z % 2 == 0 ? c.pairing : -c.pairing;
    return checked(c.volume * mass - c.surface * root * root - c.coulomb * charge * (charge - 1) / root -
                   c.asymmetry * square(mass - 2 * charge) / mass + pair / std::sqrt(mass));
}
auto nuclear_mass(std::int64_t a, std::int64_t z, const MassFormula& c) -> Result<double> {
    return binding_energy(a, z, c).and_then([&](double b) {
        return checked(static_cast<double>(z) * k::proton_mass + static_cast<double>(a - z) * k::neutron_mass - b);
    });
}
auto most_bound_charge(std::int64_t a, const MassFormula& c) -> Result<std::int64_t> {
    if (!is_nuclide(a, 0)) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    std::int64_t best = 0;
    double most = -std::numeric_limits<double>::infinity();
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, a + 1)), [&](std::int64_t z) -> Result<void> {
        return binding_energy(a, z, c).transform([&](const auto& b) {
            if (b > most) {
                most = b;
                best = z;
            }
        });
    }).and_then([&]() -> Result<std::int64_t> { return std::move(best); });
}
auto nuclear_radius(std::int64_t a) -> Result<double> {
    return is_nuclide(a, 0) ? Result<double>{1.2 * std::cbrt(static_cast<double>(a))} : domain();
}

// --- Decay -------------------------------------------------------------------

auto decay_network(std::span<const double> amounts, std::span<const DecayBranch> branches, double t)
    -> Result<std::vector<double>> {
    const auto n = amounts.size();
    const auto good = [](double v) { return std::isfinite(v) && v >= 0; };
    if (!good(t) || !std::ranges::all_of(amounts, good) || !std::ranges::all_of(branches, [&](const DecayBranch& b) {
            return good(b.rate) && b.from < n && (!b.to || (*b.to < n && *b.to != b.from));
        })) {
        return make_error<Row>(MathError::domain_error);
    }
    if (n > 500) {
        return make_error<Row>(MathError::overflow);
    }
    Row out(amounts.begin(), amounts.end());
    Row total(n, 0.0);
    for (const DecayBranch& b : branches) {
        total.at(b.from) += b.rate;
    }
    const double fastest = n == 0 ? 0.0 : std::ranges::max(total) * t;
    if (!std::isfinite(fastest)) {
        return make_error<Row>(MathError::overflow);
    }
    if (fastest == 0.0) {
        return out;
    }
    // exp(tA) = exp(hA)^(2^s) with h times the fastest rate at most 1/2. A + r I has no negative entry
    // for the fastest rate r, so exp(hA) = exp(-hr) exp(h(A + rI)) is a sum of positive terms.
    const int squarings = std::max(0, std::ilogb(fastest) + 2);
    const double h = std::ldexp(t, -squarings);
    const double shift = std::ranges::max(total) * h;
    std::vector<Row> step(n, Row(n, 0.0));
    for (const auto& [i, rate] : std::views::enumerate(total)) {
        step.at(static_cast<std::size_t>(i)).at(static_cast<std::size_t>(i)) = shift - rate * h;
    }
    for (const DecayBranch& b : branches) {
        if (b.to) {
            step.at(*b.to).at(b.from) += b.rate * h;
        }
    }
    const auto multiply = [n](const std::vector<Row>& x, const std::vector<Row>& y) {
        std::vector<Row> z(n, Row(n, 0.0));
        for (auto&& [to, row] : std::views::zip(z, x)) {
            for (const auto& [factor, other] : std::views::zip(row, y)) {
                if (factor != 0.0) {
                    for (auto&& [sum, v] : std::views::zip(to, other)) {
                        sum += factor * v;
                    }
                }
            }
        }
        return z;
    };
    std::vector<Row> power(n, Row(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        power.at(i).at(i) = 1.0;
    }
    // A path of m decays first appears in the term of order m, so at least n terms are needed for the
    // relative accuracy of every entry, and 20 more for the size of the rest.
    std::vector<Row> result = power;
    for (std::size_t m = 1; m < n + 20; ++m) {
        power = multiply(step, power);
        bool any = false;
        for (auto&& [to, row] : std::views::zip(result, power)) {
            for (auto&& [sum, v] : std::views::zip(to, row)) {
                v /= static_cast<double>(m);
                sum += v;
                any = any || v != 0.0;
            }
        }
        if (!any) {
            break;
        }
    }
    const double decay = std::exp(-shift);
    for (double& v : result | std::views::join) {
        v *= decay;
    }
    for (int s = 0; s < squarings; ++s) {
        result = multiply(result, result);
    }
    for (auto&& [to, row] : std::views::zip(out, result)) {
        to = std::transform_reduce(row.begin(), row.end(), amounts.begin(), 0.0);
        if (!std::isfinite(to)) {
            return make_error<Row>(MathError::overflow);
        }
    }
    return out;
}
auto decay_chain(std::span<const double> amounts, std::span<const double> rates, double t) -> Result<std::vector<double>> {
    if (amounts.size() != rates.size()) {
        return make_error<Row>(MathError::domain_error);
    }
    std::vector<DecayBranch> branches;
    for (std::size_t i = 0; i < rates.size(); ++i) {
        branches.push_back({.from = i, .to = i + 1 < rates.size() ? std::optional{i + 1} : std::nullopt, .rate = rates[i]});
    }
    return decay_network(amounts, branches, t);
}

// --- Shell model -------------------------------------------------------------

auto ShellLevel::name() const -> std::string {
    constexpr std::string_view letters = "spdfghijklmnoqrtuvwxyz";
    const auto letter = l >= 0 && l < std::ranges::ssize(letters) ? letters.at(static_cast<std::size_t>(l)) : '?';
    return std::format("{}{}{}/2", n, letter, twice_j);
}
auto shell_levels() -> std::vector<ShellLevel> {
    return {{1, 0, 1},                                                                     // 2
            {1, 1, 3}, {1, 1, 1},                                                          // 8
            {1, 2, 5}, {2, 0, 1}, {1, 2, 3},                                               // 20
            {1, 3, 7},                                                                     // 28
            {2, 1, 3}, {1, 3, 5}, {2, 1, 1}, {1, 4, 9},                                    // 50
            {1, 4, 7}, {2, 2, 5}, {2, 2, 3}, {3, 0, 1}, {1, 5, 11},                        // 82
            {1, 5, 9}, {2, 3, 7}, {1, 6, 13}, {3, 1, 3}, {2, 3, 5}, {3, 1, 1},             // 126
            {2, 4, 9}, {3, 2, 5}, {1, 6, 11}, {2, 4, 7}, {4, 0, 1}, {3, 2, 3}, {1, 7, 15}};  // 184
}
auto is_magic(std::int64_t nucleons) -> bool {
    constexpr auto magic = std::to_array<std::int64_t>({2, 8, 20, 28, 50, 82, 126, 184});
    return std::ranges::contains(magic, nucleons);
}
auto shell_model_ground_state(std::int64_t z, std::int64_t n) -> Result<SpinParity> {
    if (z < 0 || n < 0 || z > 184 || n > 184 || z + n == 0) {
        return make_error<SpinParity>(MathError::domain_error);
    }
    if (z % 2 == 0 && n % 2 == 0) {
        return SpinParity{};
    }
    if (z % 2 != 0 && n % 2 != 0) {
        return make_error<SpinParity>(MathError::not_implemented);
    }
    std::int64_t left = z % 2 != 0 ? z : n;
    for (const ShellLevel& level : shell_levels()) {
        left -= level.twice_j + 1;
        if (left <= 0) {
            return SpinParity{.twice_spin = level.twice_j, .parity = level.l % 2 == 0 ? 1 : -1};
        }
    }
    return make_error<SpinParity>(MathError::domain_error);
}

// --- Reactions ---------------------------------------------------------------

auto q_value(std::span<const double> before, std::span<const double> after) -> Result<double> {
    const auto good = [](double m) { return std::isfinite(m) && m >= 0; };
    if (before.empty() || after.empty() || !std::ranges::all_of(before, good) || !std::ranges::all_of(after, good)) {
        return domain();
    }
    return checked(std::ranges::fold_left(before, 0.0, std::plus{}) - std::ranges::fold_left(after, 0.0, std::plus{}));
}
auto threshold_energy(double projectile, double target, std::span<const double> products) -> Result<double> {
    const std::array before{projectile, target};
    if (!(target > 0)) {
        return domain();
    }
    return q_value(before, products).and_then([&](double q) {
        // -Q (sum of all masses) / 2 m_A.
        const double all = std::ranges::fold_left(products, projectile + target, std::plus{});
        return checked(q >= 0 ? 0.0 : -q * all / (2 * target));
    });
}
auto two_body_kinematics(double kinetic, double projectile, double target, double b, double recoil, double angle_cm)
    -> Result<TwoBodyFinal> {
    const auto fail = make_error<TwoBodyFinal>(MathError::domain_error);
    if (!finite({kinetic, projectile, target, b, recoil, angle_cm}) || !(kinetic > 0) || projectile < 0 || !(target > 0) ||
        b < 0 || recoil < 0 || angle_cm < 0 || angle_cm > std::numbers::pi) {
        return fail;
    }
    const double w = std::sqrt(square(projectile + target) + 2 * kinetic * target);
    if (!std::isfinite(w)) {
        return make_error<TwoBodyFinal>(MathError::overflow);
    }
    if (w < b + recoil) {
        return fail;
    }
    // The boost: gamma = (E + m_A) / W and gamma beta = p / W.
    const double p_in = std::sqrt(kinetic) * std::sqrt(kinetic + 2 * projectile);
    const double gamma = (kinetic + projectile + target) / w;
    const double boost = p_in / w;
    const double p = momentum(w, b, recoil);
    const auto lab = [&](double mass, double along, double across) {
        const double e = std::hypot(p, mass);
        const double parallel = gamma * along + boost * e;
        const double momentum_lab = std::hypot(parallel, across);
        // T = p^2 / (E + m) has no cancellation.
        const double below = std::hypot(momentum_lab, mass) + mass;
        return std::pair{below > 0 ? momentum_lab * (momentum_lab / below) : 0.0, std::atan2(across, parallel)};
    };
    const double along = p * std::cos(angle_cm);
    const double across = p * std::sin(angle_cm);
    const auto [energy_b, angle_b] = lab(b, along, across);
    const auto [energy_recoil, angle_recoil] = lab(recoil, -along, across);
    return finite({energy_b, energy_recoil})
               ? Result<TwoBodyFinal>{TwoBodyFinal{.energy_b = energy_b, .angle_b = angle_b,
                                                   .energy_recoil = energy_recoil, .angle_recoil = angle_recoil}}
               : make_error<TwoBodyFinal>(MathError::overflow);
}
auto coulomb_barrier(double z1, double z2, double distance) -> Result<double> {
    return finite({z1, z2, distance}) && distance > 0 ? checked(k::fine_structure * k::hbar_c * z1 * z2 / distance) : domain();
}
auto gamow_factor(double energy, double z1, double z2, double reduced_mass) -> Result<double> {
    if (!finite({energy, z1, z2, reduced_mass}) || !(energy > 0) || !(reduced_mass > 0) || z1 * z2 < 0) {
        return domain();
    }
    // The roots apart: the ratio of the energies may be beyond a double, and 0 times infinity is no exponent.
    return std::exp(-2 * std::numbers::pi * z1 * z2 * k::fine_structure * (std::sqrt(reduced_mass) / std::numbers::sqrt2) /
                    std::sqrt(energy));
}

// --- Cross sections ----------------------------------------------------------

auto rutherford_cross_section(double energy, double z1, double z2, double angle) -> Result<double> {
    if (!finite({energy, z1, z2, angle}) || !(energy > 0) || !(angle > 0) || angle > std::numbers::pi) {
        return domain();
    }
    return checked(square(z1 * z2 * k::fine_structure * k::hbar_c / (4 * energy) / square(std::sin(angle / 2))));
}
auto mott_cross_section(double total_energy, double z, double angle) -> Result<double> {
    if (!finite({total_energy, z, angle}) || !(total_energy > k::electron_mass) || !(angle > 0) || angle > std::numbers::pi) {
        return domain();
    }
    const double p2 = (total_energy - k::electron_mass) * (total_energy + k::electron_mass);
    const double beta2 = p2 / total_energy / total_energy;
    const double s2 = square(std::sin(angle / 2));
    // Z alpha hbar c / (2 p beta sin^2), with p beta = p^2 / E.
    return checked(square(z * k::fine_structure * k::hbar_c * total_energy / (2 * p2 * s2)) * (1 - beta2 * s2));
}
auto compton_energy(double photon_energy, double angle) -> Result<double> {
    if (!finite({photon_energy, angle}) || !(photon_energy > 0)) {
        return domain();
    }
    return photon_energy / (1 + 2 * photon_energy / k::electron_mass * square(std::sin(angle / 2)));
}
auto klein_nishina(double photon_energy, double angle) -> Result<double> {
    return compton_energy(photon_energy, angle).and_then([&](double after) {
        const double ratio = after / photon_energy;
        const double radius = k::fine_structure * k::hbar_c / k::electron_mass;
        // ratio (ratio^2 + 1 - ratio sin^2) / 2, which stays positive.
        return checked(radius * radius / 2 * ratio * (ratio * ratio + 1 - ratio * square(std::sin(angle))));
    });
}
auto klein_nishina_total(double photon_energy) -> Result<double> {
    if (!std::isfinite(photon_energy) || !(photon_energy > 0)) {
        return domain();
    }
    const double x = photon_energy / k::electron_mass;
    const double radius = k::fine_structure * k::hbar_c / k::electron_mass;
    const double front = 2 * std::numbers::pi * radius * radius;
    if (x < 0.02) {
        // The closed form loses digits as x^-3. The series is that of the integral over the angle.
        constexpr auto c = std::to_array<double>({4.0 / 3, -8.0 / 3, 104.0 / 15, -266.0 / 15, 4576.0 / 105, -10880.0 / 105,
                                                 75680.0 / 315, -24592.0 / 45});
        double sum = 0.0;
        for (const double term : c | std::views::reverse) {
            sum = sum * x + term;
        }
        return front * sum;
    }
    const double l = std::log1p(2 * x);
    const double y = 1 + 2 * x;
    return checked(front * ((1 + x) / (x * x) * (2 * (1 + x) / y - l / x) + l / (2 * x) - (1 + 3 * x) / y / y));
}
auto breit_wigner(double energy, double reduced_mass, const Resonance& r) -> Result<double> {
    if (!finite({energy, reduced_mass, r.energy, r.width, r.width_in, r.width_out, r.spin_factor}) || !(energy > 0) ||
        !(reduced_mass > 0) || !(r.width > 0) || r.width_in < 0 || r.width_in > r.width || r.width_out < 0 ||
        r.width_out > r.width || r.spin_factor < 0) {
        return domain();
    }
    // 1 / k^2 = (hbar c)^2 / (2 mu E); the last factor is at most 4.
    const double wave = k::hbar_c / reduced_mass * (k::hbar_c / (2 * energy));
    const double shape = (r.width_in / r.width) * (r.width_out / r.width) / (square((energy - r.energy) / r.width) + 0.25);
    return checked(std::numbers::pi * wave * r.spin_factor * shape);
}

}  // namespace nimblecas
