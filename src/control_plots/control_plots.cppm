// The figures of control theory: Bode, Nyquist and Nichols plots, singular values, root loci, poles and zeros.
// @author Olumuyiwa Oluwasanmi
//
// The data come from nimblecas.linear_systems, with its guarantees and errors; the figures are plots of nimblecas.plot,
// whose options hold: titles, colours and limits. Frequencies are in radians per unit of time.
//
// Which part is shown is chosen from the poles and zeros unless the caller says it: frequencies from a tenth of the smallest
// magnitude of one to ten times the largest, in discrete time up to pi / dt. A Nyquist curve or a branch of a locus that
// runs far out is cut off by the frame. Marks and lines that need the margins are left out where these cannot be computed.
//
// Errors: those of nimblecas.linear_systems and of nimblecas.plot; domain_error for a range of frequencies that is empty or not
// positive, and in discrete time for one that begins beyond pi / dt.

export module nimblecas.control_plots;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.linear_systems;
import nimblecas.plot;

export namespace nimblecas::control_plots {

using graphics::Scene;
using lti::StateSpace;
using lti::TransferFunction;
using plot::Options;

struct FrequencyOptions {
    std::optional<double> omega_min;
    std::optional<double> omega_max;
    bool margins{true};      // the crossovers with their margins
    bool asymptotes{false};  // of the magnitude in a Bode plot; in continuous time only (not_implemented)
};
// The magnitude in decibels above the phase in degrees, over the frequency.
[[nodiscard]] auto bode_plot(const TransferFunction& g, const FrequencyOptions& how = {}, const Options& options = {}) -> Result<Scene>;
// The magnitude over the phase, with the lines on which the closed loop g / (1 + g) has the magnitudes -20 to 12 dB, and the
// critical point.
[[nodiscard]] auto nichols_plot(const TransferFunction& g, const FrequencyOptions& how = {}, const Options& options = {}) -> Result<Scene>;
// The curve of lti::nyquist with arrows along its way, the point -1 and the unit circle. The legend has the encirclements of -1 and
// the unstable poles of the open and the closed loop.
[[nodiscard]] auto nyquist_plot(const TransferFunction& g, const Options& options = {}) -> Result<Scene>;
// The singular values of the frequency response in decibels.
[[nodiscard]] auto singular_value_plot(const StateSpace& system, const FrequencyOptions& how = {}, const Options& options = {}) -> Result<Scene>;

struct LocusOptions {
    std::optional<double> gain_max;  // none: until the branches have come near their ends
    bool damping{true};              // lines of equal damping 0.2, 0.4, 0.6 and 0.8; in discrete time the unit circle
};
// The roots of 1 + k g for k from 0 on: a cross at each pole, a circle at each zero, and the asymptotes.
[[nodiscard]] auto root_locus_plot(const TransferFunction& g, const LocusOptions& how = {}, const Options& options = {}) -> Result<Scene>;
[[nodiscard]] auto pole_zero_plot(const TransferFunction& g, const LocusOptions& how = {}, const Options& options = {}) -> Result<Scene>;

}  // namespace nimblecas::control_plots
