// The four confluent forms of Heun's equation (DLMF 31.12). confluent_heun gives the solution with given initial values,
// and confluent_heun_at_zero the one that is analytic at 0. Both continue it along the straight line from the start to z.
//
// Accuracy: the value and the derivative are each within 4 units of the last place of their modulus, near the zeros too, for
// the arguments as given. not_implemented where 512 bits do not reach, when a singular point is very close to that line, and
// when the solution changes so much on it that more than 250 Taylor series are needed.
//
// Errors: domain_error for an argument that is not finite, a parameter that the form does not have and that is not 0, and a
// singular point of the equation on the line. overflow above the range of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.confluent_heun;

import std;
import nimblecas.core;

export namespace nimblecas {

enum class ConfluentHeunForm {
    confluent,         // 31.12.1: w'' + (gamma / z + delta / (z - 1) + epsilon) w' + (alpha z - q) / (z (z - 1)) w = 0
    doubly_confluent,  // 31.12.2: w'' + (delta / z^2 + gamma / z + 1) w' + (alpha z - q) / z^2 w = 0
    biconfluent,       // 31.12.3: w'' - (gamma / z + delta + z) w' + (alpha z - q) / z w = 0
    triconfluent,      // 31.12.4: w'' + (gamma + z) z w' + (alpha z - q) w = 0
};

struct ConfluentHeunEquation {
    ConfluentHeunForm form = ConfluentHeunForm::confluent;
    std::complex<double> q;
    std::complex<double> alpha;
    std::complex<double> gamma;
    std::complex<double> delta;    // 0 for the triconfluent form
    std::complex<double> epsilon;  // 0 for all forms but the confluent one
};

struct ConfluentHeunPoint {
    std::complex<double> z;
    std::complex<double> value;
    std::complex<double> derivative;
};

// The solution with the value and derivative of `start`, at z.
[[nodiscard]] auto confluent_heun(const ConfluentHeunEquation& equation, const ConfluentHeunPoint& start, std::complex<double> z) -> Result<ConfluentHeunPoint>;

// The solution that is analytic at 0 with the value 1 there, at z. domain_error for the doubly-confluent form, where 0 is an
// irregular singular point, for gamma = 0, -1, .. in the confluent and gamma = 0, 1, .. in the biconfluent form. For the
// triconfluent form, where 0 is an ordinary point, the derivative at 0 is 0.
[[nodiscard]] auto confluent_heun_at_zero(const ConfluentHeunEquation& equation, std::complex<double> z) -> Result<ConfluentHeunPoint>;

}  // namespace nimblecas
