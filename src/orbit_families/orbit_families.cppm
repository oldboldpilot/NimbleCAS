// Periodic and quasi-periodic orbits of the restricted three-body problem without any assumed
// symmetry: multiple shooting, pseudo-arclength continuation of families with their bifurcations,
// invariant tori (Lissajous and quasi-halo orbits) and connections between invariant manifolds.
// @author Olumuyiwa Oluwasanmi
//
// Errors:
//   domain_error     bad input, or no orbit of the requested kind there
//   not_converged    a correction, a continuation or an integration did not finish
//   overflow         a result is not finite

export module nimblecas.orbit_families;

import std;
import nimblecas.core;
export import nimblecas.three_body;

export namespace nimblecas::astro {

// Multiple shooting from a guess of a state and a period (at most 20), in `arcs` equal times (1 to
// 20). The
// orbit found is the one near the guess; with `jacobi` set, the one of that Jacobi constant, else
// one of the family through the guess. No symmetry is assumed.
[[nodiscard]] auto correct_orbit(const State& guess, double period, double mu, std::size_t arcs = 4,
                                 std::optional<double> jacobi = std::nullopt) -> Result<PeriodicOrbit>;

enum class FamilyBifurcation : std::uint8_t {
    fold,             // a stability index passes 1 where the Jacobi constant turns back
    branch,           // a stability index passes 1: another family crosses
    period_doubling,  // a stability index passes -1
    krein,            // the two indices meet and leave the real axis, or return to it
};

struct FamilyEvent {
    FamilyBifurcation kind;
    std::size_t after;  // between members after and after + 1
    double jacobi;      // interpolated, then refined by correction where the family allows it
    double period;
};

struct OrbitFamily {
    std::vector<PeriodicOrbit> members;  // the start first
    std::vector<FamilyEvent> events;
};

struct FamilyOptions {
    double step = 0.01;  // of pseudo-arclength in (state, period, Jacobi constant)
    double max_step = 0.02;
    std::size_t members = 10;  // beyond the start, at most 200
    int direction = -1;        // the initial sign of the change of the Jacobi constant
};

// Pseudo-arclength continuation (nimblecas.bifurcation) of the family through `orbit`. Events are
// seen from the sign of a test function at consecutive members, so two of one kind within a step
// are missed. Stops early, with the members reached, where the continuation cannot go on.
// domain_error unless `orbit` closes (periodic_orbit). Single shooting on a symbolic form of the
// equations: seconds for each member, and many for a very unstable orbit.
[[nodiscard]] auto continue_orbit_family(const PeriodicOrbit& orbit, double mu, const FamilyOptions& options = {})
    -> Result<OrbitFamily>;

// An invariant circle of the time-`period` map: the trace of a torus. Lissajous orbits are the
// tori about planar or vertical orbits, quasi-halo orbits those about halo orbits.
struct InvariantTorus {
    std::vector<State> curve;  // at angles 2 pi k / size
    double period = 0.0;       // of one turn of the stroboscopic map
    double rotation = 0.0;     // the angle advanced in that time
    double jacobi = 0.0;       // that of the periodic orbit it surrounds
};

// The torus of size `amplitude` (the root mean square departure from the orbit's start along the
// centre eigenvector, above 0 and at most 0.2) about an orbit with a pair of multipliers on the
// unit circle, at the orbit's Jacobi constant, from `nodes` points (odd, 5 to 41).
// domain_error when the orbit does not close or has no such pair; not_converged when the nodes do
// not resolve it.
[[nodiscard]] auto quasi_periodic_orbit(const PeriodicOrbit& orbit, double mu, double amplitude,
                                        std::size_t nodes = 15) -> Result<InvariantTorus>;

// The point of the circle at any angle, by trigonometric interpolation.
[[nodiscard]] auto torus_state(const InvariantTorus& torus, double angle) -> Result<State>;

enum class SectionAxis : std::uint8_t { x, y };

struct SectionPoint {
    State state;      // on the section
    double phase;     // time along the periodic orbit where the departure from it was made
    double duration;  // flight time from there; negative on a stable manifold
};

// The manifold of an unstable orbit where it first meets x = value or y = value, from `count`
// phases; departures that do not arrive within 20 time units are left out. The offset is a small
// displacement along the eigenvector: domain_error when it is zero, or larger than 0.1 in size,
// where the linear approximation has no meaning.
[[nodiscard]] auto manifold_section(const PeriodicOrbit& orbit, double mu, Manifold which, double offset,
                                    std::size_t count, SectionAxis axis, double value)
    -> Result<std::vector<SectionPoint>>;

struct ManifoldConnection {
    SectionPoint departure;  // on the unstable manifold of the first orbit
    SectionPoint arrival;    // on the stable manifold of the second
    double position_gap;
    double delta_v;  // the impulse on the section that joins them
};

// The cheapest of the joins found on the section: the closest pairs of the two sets of `count`
// phases, with both phases then adjusted until the positions meet. not_converged when no pair
// can be made to meet, domain_error for an offset that manifold_section refuses.
[[nodiscard]] auto manifold_connection(const PeriodicOrbit& from, const PeriodicOrbit& to, double mu,
                                       double offset, SectionAxis axis, double value, std::size_t count = 40)
    -> Result<ManifoldConnection>;

}  // namespace nimblecas::astro
