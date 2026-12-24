// Phase diagrams: pressure and temperature of a pure substance, and temperature and composition of a mixture of two.
// @author Olumuyiwa Oluwasanmi
//
// Units are those of the SI: kelvin, pascal and joule per mole.
//
// Pure substance: the boiling curve is ln p = a + b / T + c ln T through the triple point, the critical point and, if it is given, the
// normal boiling point (without it c = 0). The sublimation curve is that of Clausius and Clapeyron with a constant heat, the melting
// curve a straight line. These are models with the exact end points, not tables of measured values.
//
// Mixture: each phase is a regular solution, with the molar Gibbs energy
//     g(x, T) = (1 - x) h_A (1 - T / T_A) + x h_B (1 - T / T_B) + R T (x ln x + (1 - x) ln(1 - x)) + w x (1 - x)
// where h and T are the heats and the temperatures at which the pure components go over into this phase from a common reference, and x is the
// mole fraction of B. The stable phases at a temperature are the lower convex hull of all these curves, so melting lenses, eutectic and
// peritectic points, gaps of miscibility and azeotropes follow from the numbers and need no names.
//
// Errors: domain_error for numbers that make no such system, not_implemented above kMaxPhases phases.

export module nimblecas.phase_diagrams;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;

export namespace nimblecas::phase_diagrams {

inline constexpr double kGasConstant = 8.31446261815324;  // J / (mol K), exact in the SI since 2019
inline constexpr std::size_t kMaxPhases = 6;

// --- One substance ----------------------------------------------------------------------------------------------------

struct Substance {
    std::string name{};
    double triple_temperature{0.0};
    double triple_pressure{0.0};
    double critical_temperature{0.0};
    double critical_pressure{0.0};
    double sublimation_heat{0.0};
    double melting_slope{0.0};         // dp / dT of the melting curve, not 0; negative for water
    double boiling_temperature{0.0};  // at 101325 Pa; 0 when it is not known or there is none
};
enum class Boundary : std::uint8_t { sublimation, boiling, melting };
// The pressure at which two phases are in balance. domain_error for a temperature at which this curve does not run: above the
// triple point for sublimation, outside the triple and the critical point for boiling, on the wrong side of the triple point for melting.
[[nodiscard]] auto boundary_pressure(const Substance& substance, Boundary boundary, double temperature) -> Result<double>;

enum class Phase : std::uint8_t { solid, liquid, gas, supercritical };
// On a boundary one of its two phases. Supercritical is what lies above both the critical temperature and the critical pressure and is
// not solid.
[[nodiscard]] auto phase_at(const Substance& substance, double temperature, double pressure) -> Result<Phase>;

// Pressure on a logarithmic axis, with the triple and the critical point.
[[nodiscard]] auto substance_diagram(const Substance& substance, const plot::Options& options = {}) -> Result<graphics::Scene>;

// --- Two components -------------------------------------------------------------------------------------------------------

struct SolutionPhase {
    std::string name{};
    std::array<double, 2> temperature{};  // of the pure components A and B; not used where the heat is 0
    std::array<double, 2> heat{};         // from the reference into this phase; both 0 for the reference phase itself
    double interaction{0.0};              // w; above 2 R T the phase separates into two
};
// Two phases in balance: compositions between from and to separate into `first` with x = from and `second` with x = to. Both are
// the same phase in a gap of miscibility.
struct TwoPhase {
    double from{0.0};
    double to{0.0};
    std::size_t first{0};
    std::size_t second{0};
};
// By rising composition; outside them one phase is stable. The ends are where the chemical potentials of both components agree, by
// Newton's method; near a point where both have one composition they are accurate to 0.003.
[[nodiscard]] auto equilibria(std::span<const SolutionPhase> phases, double temperature) -> Result<std::vector<TwoPhase>>;
// The phase that is stable at this composition, or nothing where two are.
[[nodiscard]] auto stable_phase(std::span<const SolutionPhase> phases, double composition, double temperature) -> Result<std::optional<std::size_t>>;

// A temperature at which three phases are in balance, such as a eutectic one, with their compositions.
struct Invariant {
    double temperature{0.0};
    std::array<std::size_t, 3> phases{};
    std::array<double, 3> composition{};  // rising
};
// Those between the two temperatures, falling. Two that are nearer than 1/400 of the range can be missed.
[[nodiscard]] auto invariants(std::span<const SolutionPhase> phases, double low, double high) -> Result<std::vector<Invariant>>;

// Temperature over the mole fraction of the second component, with the name of each field. The ranges of the options count; without
// them the temperatures go from 0.6 of the lowest to 1.08 of the highest one that a phase names, or are those around the top of a gap of
// miscibility.
[[nodiscard]] auto mixture_diagram(std::span<const SolutionPhase> phases, const std::array<std::string, 2>& components = {"A", "B"}, const plot::Options& options = {})
    -> Result<graphics::Scene>;

}  // namespace nimblecas::phase_diagrams
