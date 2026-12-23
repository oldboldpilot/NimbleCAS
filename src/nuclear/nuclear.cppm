// Nuclear physics: masses and binding, decay chains, shell model, reaction kinematics and cross sections.
// @author Olumuyiwa Oluwasanmi
//
// Energies and masses are in MeV (a mass stands for m c^2), lengths in fm, areas in fm^2 (1 fm^2 is
// 10 mb), angles in radians. Constants are those of CODATA 2022.
//
// domain_error: an argument that is not finite, or outside the range that is stated.

export module nimblecas.nuclear;

import std;
import nimblecas.core;

export namespace nimblecas {

namespace nuclear_constants {
inline constexpr double hbar_c = 197.3269804;               // MeV fm
inline constexpr double fine_structure = 7.2973525643e-3;
inline constexpr double electron_mass = 0.51099895069;      // MeV
inline constexpr double proton_mass = 938.27208943;         // MeV
inline constexpr double neutron_mass = 939.56542194;        // MeV
inline constexpr double atomic_mass_unit = 931.49410372;    // MeV
}  // namespace nuclear_constants

// --- Masses ------------------------------------------------------------------

// The coefficients of the formula of Bethe and Weizsaecker, in MeV. The defaults are a least-squares
// fit that is in common use; other fits differ by several per cent.
struct MassFormula {
    double volume = 15.75;
    double surface = 17.8;
    double coulomb = 0.711;
    double asymmetry = 23.7;
    double pairing = 11.18;  // times A^(-1/2): + for even Z and N, - for odd Z and N
};

// a_v A - a_s A^(2/3) - a_c Z(Z-1)/A^(1/3) - a_a (A-2Z)^2/A + pairing, for 1 <= A <= 400, 0 <= Z <= A.
// A model: typically within 1 % of measured binding energies for A > 20, and useless for the lightest nuclei.
[[nodiscard]] auto binding_energy(std::int64_t a, std::int64_t z, const MassFormula& c = {}) -> Result<double>;

// Z m_p + N m_n - B, the mass of the nucleus.
[[nodiscard]] auto nuclear_mass(std::int64_t a, std::int64_t z, const MassFormula& c = {}) -> Result<double>;

// The Z of the largest binding energy among the isobars of A.
[[nodiscard]] auto most_bound_charge(std::int64_t a, const MassFormula& c = {}) -> Result<std::int64_t>;

// 1.2 A^(1/3) fm.
[[nodiscard]] auto nuclear_radius(std::int64_t a) -> Result<double>;

// --- Decay -------------------------------------------------------------------

// `rate` per unit time from nuclide `from` to nuclide `to`. Without `to` the product is not followed.
struct DecayBranch {
    std::size_t from = 0;
    std::optional<std::size_t> to;
    double rate = 0.0;
};

// The amounts at time t >= 0, for any network of decays, cycles included. Equal and nearly equal rates
// are no special case: all terms are positive, so the relative error of each amount is of the order of
// (1 + log2(1 + rate t)) 1e-14 times the length of the network. domain_error for a negative amount or rate, or
// an index that is out of range or a decay to itself. overflow for more than 500 nuclides.
[[nodiscard]] auto decay_network(std::span<const double> amounts, std::span<const DecayBranch> branches, double t)
    -> Result<std::vector<double>>;

// The chain 1 -> 2 -> .. -> n -> out, with the given rates; a rate of 0 ends the chain.
[[nodiscard]] auto decay_chain(std::span<const double> amounts, std::span<const double> rates, double t)
    -> Result<std::vector<double>>;

// --- Shell model -------------------------------------------------------------

// A level n l j: n counts from 1, and j = twice_j / 2.
struct ShellLevel {
    int n = 1;
    int l = 0;
    int twice_j = 1;
    [[nodiscard]] auto name() const -> std::string;  // such as "1d5/2"
    [[nodiscard]] auto operator==(const ShellLevel& o) const -> bool = default;
};

// The levels in an order of filling, 1s1/2 to 3d3/2 and 1j15/2. Within a shell the order differs between
// nuclei; this one gives the measured spins of Pb-205, Pb-207 and Bi-209. The levels hold 184 nucleons, and
// close at 2, 8, 20, 28, 50, 82, 126 and 184.
[[nodiscard]] auto shell_levels() -> std::vector<ShellLevel>;

// 2, 8, 20, 28, 50, 82, 126, 184.
[[nodiscard]] auto is_magic(std::int64_t nucleons) -> bool;

struct SpinParity {
    int twice_spin = 0;
    int parity = 1;
    [[nodiscard]] auto operator==(const SpinParity& o) const -> bool = default;
};
// The ground state in the extreme single-particle model: 0+ for even Z and N, that of the last nucleon
// for odd A. Known to fail for deformed nuclei and where levels cross. not_implemented for odd Z and
// odd N, where the model does not decide; domain_error for more than 184 of a kind.
[[nodiscard]] auto shell_model_ground_state(std::int64_t z, std::int64_t n) -> Result<SpinParity>;

// --- Reactions ---------------------------------------------------------------

// The sum of the masses before minus the sum after.
[[nodiscard]] auto q_value(std::span<const double> before, std::span<const double> after) -> Result<double>;

// The least kinetic energy of projectile a on a target A at rest for a + A -> products; 0 when Q >= 0.
[[nodiscard]] auto threshold_energy(double projectile, double target, std::span<const double> products)
    -> Result<double>;

// a + A at rest -> b + B, relativistic: the kinetic energies and laboratory angles for the angle of b
// in the centre-of-mass system. domain_error below the threshold or for an angle outside [0, pi].
struct TwoBodyFinal {
    double energy_b = 0.0;
    double angle_b = 0.0;
    double energy_recoil = 0.0;
    double angle_recoil = 0.0;
};
[[nodiscard]] auto two_body_kinematics(double kinetic, double projectile, double target, double b, double recoil,
                                       double angle_cm) -> Result<TwoBodyFinal>;

// alpha hbar c z1 z2 / r.
[[nodiscard]] auto coulomb_barrier(double z1, double z2, double distance) -> Result<double>;

// The factor exp(-2 pi eta), eta = z1 z2 alpha sqrt(mu / 2E), for the energy E > 0 in the centre-of-mass
// system and the reduced mass mu > 0. z1 z2 >= 0.
[[nodiscard]] auto gamow_factor(double energy, double z1, double z2, double reduced_mass) -> Result<double>;

// --- Cross sections ----------------------------------------------------------

// (z1 z2 alpha hbar c / 4E)^2 / sin^4(angle/2), for 0 < angle <= pi.
[[nodiscard]] auto rutherford_cross_section(double energy, double z1, double z2, double angle) -> Result<double>;

// The scattering of an electron of the given total energy by a heavy spinless charge Z: that of
// Rutherford for a relativistic projectile, times 1 - beta^2 sin^2(angle/2). First order in Z alpha.
[[nodiscard]] auto mott_cross_section(double total_energy, double z, double angle) -> Result<double>;

// The scattering of a photon by a free electron at rest: per solid angle, and in all (with a relative
// error below 1e-10).
[[nodiscard]] auto klein_nishina(double photon_energy, double angle) -> Result<double>;
[[nodiscard]] auto klein_nishina_total(double photon_energy) -> Result<double>;

// The energy of the photon after scattering by the angle.
[[nodiscard]] auto compton_energy(double photon_energy, double angle) -> Result<double>;

// The formula of Breit and Wigner for one level: pi / k^2 g Gin Gout / ((E - E0)^2 + G^2/4), with the
// wave number k of the reduced mass at the energy E > 0. The widths are taken as constant.
struct Resonance {
    double energy = 0.0;
    double width = 0.0;      // the total width G > 0
    double width_in = 0.0;   // in [0, G]
    double width_out = 0.0;  // in [0, G]
    double spin_factor = 1.0;  // (2J+1) / ((2s1+1)(2s2+1))
};
[[nodiscard]] auto breit_wigner(double energy, double reduced_mass, const Resonance& r) -> Result<double>;

}  // namespace nimblecas
