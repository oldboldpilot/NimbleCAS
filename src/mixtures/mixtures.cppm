// Mixtures: activity coefficients, vapour-liquid equilibrium, fugacities from a cubic equation, chemical equilibrium of gases.
// @author Olumuyiwa Oluwasanmi
//
// References: Smith, Van Ness and Abbott, Introduction to Chemical Engineering Thermodynamics (7th edition); Poling, Prausnitz
// and O'Connell, The Properties of Gases and Liquids (5th edition); Michelsen, Fluid Phase Equilibria 9 (1982) 1 and 21; Gordon
// and McBride, NASA RP-1311 (1994).
//
// Numerical, in double precision, for 1 to 50 components. Amounts are in mol, temperatures in kelvin, energies in J/mol; the
// pressures of one call are in one unit, which is the pascal where a cubic equation is used. A composition has entries >= 0 with
// the sum 1 up to 1e-9. The parameters of a model are not checked against any substance.
//
// Errors:
//   domain_error   malformed parameters or an argument outside its range
//   not_converged  an iteration that failed: near a critical point, or for a very non-ideal liquid
//   inexact        flash with a cubic equation: two phases are not the state of least energy

export module nimblecas.mixtures;

import std;
import nimblecas.core;
import nimblecas.thermodynamics;

export namespace nimblecas {

using ValueTable = std::vector<std::vector<double>>;  // rows of equal length

// --- Activity --------------------------------------------------------------------------------

enum class ActivityForm : std::uint8_t {
    ideal,
    margules,  // two components: G^E/RT = x1 x2 (A21 x1 + A12 x2)
    van_laar,  // two components: G^E/RT = A12 A21 x1 x2 / (A12 x1 + A21 x2), A12 A21 > 0
    wilson,    // Lambda_ij > 0, 1 on the diagonal
    nrtl,      // tau_ij, 0 on the diagonal, with G_ij = exp(-nonrandomness tau_ij)
    uniquac,   // tau_ij > 0, 1 on the diagonal, with volumes r_i > 0 and surfaces q_i > 0
};
struct ActivityModel {
    ActivityForm form = ActivityForm::ideal;
    ValueTable interaction;      // A, Lambda or tau: entry (i, j) of row i, from -1e3 to 1e3
    double nonrandomness = 0.3;  // 0 to 1
    std::vector<double> volumes;
    std::vector<double> surfaces;
};
// log gamma_i, for the pure liquid as the standard state.
[[nodiscard]] auto log_activity_coefficients(const ActivityModel& model, std::span<const double> x) -> Result<std::vector<double>>;
// The energy G / (R T) of mixing one mole: sum x_i log x_i + sum x_i log gamma_i.
[[nodiscard]] auto mixing_gibbs(const ActivityModel& model, std::span<const double> x) -> Result<double>;
// The second sum alone, which is 0 for an ideal liquid.
[[nodiscard]] auto excess_gibbs(const ActivityModel& model, std::span<const double> x) -> Result<double>;
// sum x_i d(log gamma_i) for a step of `step` from component `from` to component `to`, over the step, by a central difference:
// 0 up to the error of the difference for coefficients that obey the Gibbs-Duhem equation. x has to be more than `step` from 0.
using ActivityFunction = std::function<Result<std::vector<double>>(std::span<const double>)>;
[[nodiscard]] auto gibbs_duhem_defect(const ActivityFunction& log_gamma, std::span<const double> x, std::size_t from, std::size_t to, double step = 1e-4) -> Result<double>;

// --- Vapour and liquid at low pressure ----------------------------------------------------------

struct PhaseSplit {
    bool two_phases = false;
    double pressure = 0.0;
    double vapour_fraction = 0.0;  // in moles
    std::vector<double> liquid;    // with one phase, the composition of the other is that of its first drop or bubble
    std::vector<double> vapour;
    // Only for a cubic equation: how far another phase is from being as stable, in Gibbs energy / (R T) for one mole. Near 0, below
    // 1e-6 say, the number of phases is in doubt: the state is close to a critical point, a phase boundary or three phases.
    double margin = std::numeric_limits<double>::infinity();
};
// The vapour is ideal: y_i P = x_i gamma_i P_i, with the vapour pressures P_i > 0. That the liquid does not split into two is
// not checked. With gamma = 1 this is Raoult's law.
// The pressure at which the liquid x begins to boil.
[[nodiscard]] auto bubble_pressure(const ActivityModel& model, std::span<const double> x, std::span<const double> saturation) -> Result<PhaseSplit>;
// The pressure at which the vapour y begins to condense.
[[nodiscard]] auto dew_pressure(const ActivityModel& model, std::span<const double> y, std::span<const double> saturation) -> Result<PhaseSplit>;
// The part b in [0, 1] of vapour with sum z_i (K_i - 1) / (1 + b (K_i - 1)) = 0 (Rachford and Rice), or 0 or 1 when the zero is
// outside. K_i from 1e-200 to 1e200.
[[nodiscard]] auto vapour_fraction(std::span<const double> z, std::span<const double> k_values) -> Result<double>;
// The phases of the feed z at this pressure.
[[nodiscard]] auto flash(const ActivityModel& model, std::span<const double> z, std::span<const double> saturation, double pressure) -> Result<PhaseSplit>;
// The x_1 in (0, 1) of two components where liquid and vapour are equal: those that a scan of 400 intervals sees.
[[nodiscard]] auto azeotropes(const ActivityModel& model, std::span<const double> saturation) -> Result<std::vector<double>>;

// --- Cubic equations -------------------------------------------------------------------------------

// Of one model: a = sum x_i x_j sqrt(a_i a_j) (1 - k_ij), b = sum x_i b_i.
struct CubicMixture {
    std::vector<CubicFluid> components;
    ValueTable interaction;  // k_ij, symmetric with 0 on the diagonal, below 1; empty for 0
};
struct MixtureProperties {
    double volume = 0.0;
    double compressibility = 1.0;
    std::vector<double> log_fugacity;  // of the fugacity coefficients
};
[[nodiscard]] auto mixture_properties(const CubicMixture& mixture, std::span<const double> x, double temperature, double pressure, FluidPhase phase = FluidPhase::stable) -> Result<MixtureProperties>;
// The answer is tested by the plane that touches the Gibbs energy at its phases: Michelsen's iteration looks for a phase below it from
// a light, a heavy and nearly pure phases, and from the lowest of many compositions. With one or two components these are dense; with
// more this is strong evidence and not a proof. `inexact` when a phase with less energy was found and no split into two phases
// has less: so for three phases, which are not looked for. For one phase both compositions are z, and vapour_fraction is 1 for
// v > 3.5 b and otherwise 0, which above the critical point is a mere convention. The fugacities of two phases agree to about 1e-9
// of their size.
[[nodiscard]] auto flash(const CubicMixture& mixture, std::span<const double> z, double temperature, double pressure) -> Result<PhaseSplit>;

// --- Chemical equilibrium of ideal gases ---------------------------------------------------------------

// log K = -dG / (R T), and van 't Hoff's equation for a constant heat of reaction: log K at another temperature.
[[nodiscard]] auto log_equilibrium_constant(double gibbs_energy, double temperature) -> Result<double>;
[[nodiscard]] auto van_t_hoff(double log_constant, double temperature0, double reaction_heat, double temperature) -> Result<double>;

struct ReactionState {
    double extent = 0.0;
    std::vector<double> moles;
};
// The state with prod (n_i / N * pressure_ratio)^nu_i = K for the stoichiometric numbers nu_i, negative for reactants,
// and N = sum n_i. It is
// unique. Amounts have an error of about 1e-15 of the largest, so one that is smaller is not resolved. domain_error when
// nothing can react, or there is no reactant or no product.
[[nodiscard]] auto reaction_equilibrium(std::span<const double> stoichiometry, std::span<const double> moles, double log_constant, double pressure_ratio = 1.0) -> Result<ReactionState>;
// The amounts with the least Gibbs energy that have the elements of `moles`. elements(e, i) >= 0 is the number of atoms e in the
// species i; potentials are g_i / (R T) at the standard pressure, up to 1e4 in size. Balances hold to 1e-10. A species with an
// element that is absent stays 0. not_converged, too, when nearly all is one species, which leaves the equations singular.
[[nodiscard]] auto gibbs_equilibrium(const ValueTable& elements, std::span<const double> potentials, std::span<const double> moles, double pressure_ratio = 1.0) -> Result<std::vector<double>>;

}  // namespace nimblecas
