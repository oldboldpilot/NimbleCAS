// Regularisation of the two-body problem: Kustaanheimo-Stiefel and Levi-Civita variables and the
// Sundman change of time, with perturbed propagation in them.
// @author Olumuyiwa Oluwasanmi
//
// KS variables u (4 components) give the position x = L(u) u, with x1 = u1^2 - u2^2 - u3^2 + u4^2,
// x2 = 2 (u1 u2 - u3 u4), x3 = 2 (u1 u3 + u2 u4); w = du/ds where dt = r ds and r = |u|^2. In the
// plane, with u3 = u4 = 0, they are the Levi-Civita variables: x1 + i x2 = (u1 + i u2)^2.
// The unperturbed motion is then linear and passes through a collision, which it continues by
// reflecting the body.
//
// Errors:
//   domain_error     non-finite input, a position at the centre where one is needed, mu <= 0, a
//                    Sundman exponent outside [0, 2], a Levi-Civita state off the x-y plane
//   not_converged    the step budget ran out before the time was reached
//   inexact          in Sundman's time, a passage so close to the centre that the energy was lost
//   overflow         a result is not finite

export module nimblecas.regularisation;

import std;
import nimblecas.core;
export import nimblecas.orbit_perturbations;  // State and Acceleration

export namespace nimblecas::astro {

struct KsState {
    std::array<double, 4> u{};
    std::array<double, 4> w{};  // du/ds
};

// Of the KS fibre, the point with u4 = 0 where x1 >= 0 and u3 = 0 where x1 < 0.
[[nodiscard]] auto ks_from_state(const State& state) -> Result<KsState>;
[[nodiscard]] auto ks_to_state(const KsState& ks) -> Result<State>;

struct LeviCivitaState {
    std::array<double, 2> u{};
    std::array<double, 2> w{};  // du/ds
};

[[nodiscard]] auto levi_civita_from_state(const State& state) -> Result<LeviCivitaState>;
[[nodiscard]] auto levi_civita_to_state(const LeviCivitaState& lc) -> Result<State>;

struct RegularisedResult {
    State state;
    double fictitious_time = 0.0;  // s at the end
    std::size_t steps = 0;         // accepted steps of the integration
};

// The state after the time t (negative for the past) about a centre of parameter mu, in KS
// variables. `disturbing` is an acceleration added to the central one; empty for none. The start
// must be off the centre; the path may pass through it.
[[nodiscard]] auto propagate_ks(const State& state, double t, double mu, const Acceleration& disturbing = {},
                                std::size_t max_steps = 20'000) -> Result<RegularisedResult>;

// The same in Cartesian variables with the independent variable s, dt = r^alpha ds: alpha = 1 is
// Sundman's time, 3/2 equidistant in the intermediate anomaly, 2 in the true anomaly. The steps
// follow the distance but the singularity remains: inexact when a close passage lost more than 1e-8 of the energy.
[[nodiscard]] auto propagate_sundman(const State& state, double t, double mu, double alpha,
                                     const Acceleration& disturbing = {}, std::size_t max_steps = 20'000)
    -> Result<RegularisedResult>;

}  // namespace nimblecas::astro
