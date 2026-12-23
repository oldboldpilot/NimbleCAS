// Real solutions of the six Painleve equations (DLMF 32.2) for given initial values, continued across their poles.
//
// Every step has the Taylor coefficients of the solution in 512 bits and a Pade approximant, which is accurate on
// the other side of a pole too. Two computations with approximants of different orders and different steps must
// agree to 58 bits in the value and the derivative and in the list of the poles; otherwise the answer is
// not_implemented. That happens when the interval needs more than 100 steps, and for solutions that amplify an
// error by more than about 2^40. The initial values are taken as exact. Where a small change of them changes the
// solution much, the result is right for the doubles that were given and not for numbers that were rounded to them.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.painleve;

import std;
import nimblecas.core;

export namespace nimblecas {

// Equation 1 to 6. I has no parameter, II has alpha, IV has alpha and beta, and III, V and VI have all four. A
// parameter that the equation does not have must be 0.
struct PainleveEquation {
    int number;
    double alpha;
    double beta;
    double gamma;
    double delta;
};

struct PainlevePoint {
    double z;
    double value;
    double derivative;
};

struct PainlevePath {
    PainlevePoint end;
    std::vector<double> poles;  // between the start and the end, in the order in which they are met
};

// The solution with the value and derivative of `start`, at z.
//
// domain_error: another number of the equation, an argument that is not finite, a parameter that the equation
// does not have, a fixed singular point (0 for III and V, 0 and 1 for VI) between start.z and z or at one of
// them, and an initial value where the equation is singular (0 for III to VI, 1 for V and VI, start.z for VI).
// overflow when the value at z is above the range of double, as at a pole.
[[nodiscard]] auto painleve(const PainleveEquation& equation, const PainlevePoint& start, double z) -> Result<PainlevePath>;

}  // namespace nimblecas
