// Homoclinic and heteroclinic orbits of a flow, with the parameter value at which they exist, by
// multiple shooting with projection boundary conditions (Beyn, IMA J. Numer. Anal. 10, 1990).
// @author Olumuyiwa Oluwasanmi
//
// The orbit is cut off at a finite time: the first point lies in the unstable directions of the
// start equilibrium and the last in the stable directions of the end one, both to first order. The
// error from that is of the order of the square of the distances left to the equilibria.
//
// Errors:
//   domain_error     bad input, an equilibrium that is not hyperbolic, or a connection that is not
//                    of codimension one (stable dimensions at the start plus unstable at the end
//                    must equal the dimension)
//   not_converged    Newton's method or an integration failed
//   not_implemented  more than 8 states or 64 segments

export module nimblecas.connecting_orbits;

import std;
import nimblecas.core;
import nimblecas.bifurcation;

export namespace nimblecas {

// Points at equal times along the orbit, with the whole time and guesses of the two equilibria.
struct ConnectionGuess {
    std::vector<std::vector<double>> points;  // at least 5
    double time;
    std::vector<double> start;
    std::vector<double> end;  // equal to start for a homoclinic orbit
};

struct ConnectingOrbit {
    std::vector<std::vector<double>> points;
    double time;
    double parameter;
    std::vector<double> start;
    std::vector<double> end;
    double start_distance;  // |first point - start|
    double end_distance;    // |last point - end|
    // The change of the parameter when one segment is dropped from each end: an estimate, not a
    // bound, of the error from cutting off the orbit.
    double parameter_error;
};

// Solve for the orbit and for parameter `which`, from the guess and the values in `parameters`.
[[nodiscard]] auto find_connecting_orbit(const SymbolicSystem& system, const ConnectionGuess& guess,
                                         std::span<const double> parameters, std::size_t which)
    -> Result<ConnectingOrbit>;

// A guess for a homoclinic orbit from a periodic orbit of large period through `point`: one period,
// cut where the orbit is closest to the equilibrium.
[[nodiscard]] auto homoclinic_guess_from_orbit(const SymbolicSystem& system,
                                               std::span<const double> point, double period,
                                               std::span<const double> equilibrium,
                                               std::span<const double> parameters,
                                               std::size_t segments) -> Result<ConnectionGuess>;

}  // namespace nimblecas
