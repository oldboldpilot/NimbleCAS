// The symmetries and the Baecklund transformations of the Painleve equations II to VI (DLMF 32.7), as maps of an equation with
// a point of a solution to another equation with a point of its solution. Applied to every point of a solution they give a
// solution of the new equation.
//
// Accuracy: the new parameters, the new value and the new derivative are within an ulp for the arguments as given. A result
// that is smaller than 2^-440 of the terms that cancel in it counts as 0.
//
// Errors: domain_error for an equation without this transformation, for parameters outside of the conditions below, for a
// point that nimblecas.painleve does not accept, and where the new solution has a pole or the formula is 0 / 0.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.painleve_transformations;

import std;
import nimblecas.core;
import nimblecas.painleve;

export namespace nimblecas {

struct PainleveState {
    PainleveEquation equation;
    PainlevePoint point;
};

enum class PainleveSymmetry {
    negated,        // -w at z: II and III
    inverted,       // 1 / w at z: III and V, and at 1 / z: VI
    reflected,      // w at -z: III and V, and -w at -z: IV
    reciprocal,     // w / z at 1 / z: VI
    complementary,  // 1 - w at 1 - z: VI
};
[[nodiscard]] auto painleve_symmetry(const PainleveState& state, PainleveSymmetry symmetry) -> Result<PainleveState>;

// The number of the transformations below: 2, 4, 8, 8 and 16 for II to VI, and 0 for others.
[[nodiscard]] auto painleve_backlund_count(int equation) -> int;
// The transformation with an index from 0 on. A sign s_b is +1 when the bit b of the index is 0, and -1 when it is 1.
//   II  (32.7.2):  alpha + 1 for the index 0, alpha - 1 for 1.
//   III (32.7(iii)): W_(index+1) for gamma = 1 and delta = -1, with (alpha, beta) + (2, 2), (-2, 2), (2, -2), (-2, -2).
//   IV  (32.7(iv)): w_1^+, w_1^-, w_2^+, .., w_4^- in this order, for beta <= 0.
//   V   (32.7(v)): W_1 of 32.7.29 with the signs epsilon_1 = s_0, epsilon_2 = s_1 and epsilon_3 = s_2, for alpha >= 0, beta <= 0 and delta = -1/2.
//   VI  (32.7(vii)): theta_infinity - 1 = s_0 (2 alpha)^(1/2), theta_0 = s_1 (-2 beta)^(1/2), theta_1 = s_2 (2 gamma)^(1/2) and
//       theta_2 = s_3 (1 - 2 delta)^(1/2), for alpha >= 0, beta <= 0, gamma >= 0 and delta <= 1/2. The number
//       sigma is theta_0 + theta_1 + theta_2 + theta_infinity - 2; 32.7.45 has - 1, with which the image is no solution.
[[nodiscard]] auto painleve_backlund(const PainleveState& state, int index) -> Result<PainleveState>;

}  // namespace nimblecas
