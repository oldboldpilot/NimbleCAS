// NimbleCAS potentials of random walks that come back: the deviation matrix of a finite chain, and the potential kernel of the plane.
// @author Olumuyiwa Oluwasanmi
//
// A walk that comes back for sure visits a point infinitely often, so that the sum over n of P^n, the Green function, is infinite. What is left when the infinite part is taken out:
// the deviation matrix D, the sum of P^n - W with the stationary distribution in each row of W, and the potential kernel a(x), the sum of P^n(0, 0) - P^n(0, x). They
// obey (1 - P) D = 1 - W and (1 - P) a = -(1 at 0, 0 elsewhere). For walks that end or go away nimblecas.stochastic has absorbing_analysis and markov_resolvent.
//
// Sources: Kemeny and Snell, Finite Markov Chains, chapter 4; Spitzer, Principles of Random Walk (2nd ed.), sections 12 and 15; Watson, Quart. J. Math. 10 (1939) 266.

export module nimblecas.walk_potentials;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;

export namespace nimblecas::green {

// The group inverse of 1 - P, exactly: rows with the sum 0, and pi D = 0 for the stationary pi. The mean time from i to j is (D(j, j) - D(i, j)) / pi_j. For a periodic chain the
// sum is taken in the sense of Cesaro. domain_error unless there is exactly one stationary distribution; overflow beyond the numbers of nimblecas.matrix.
[[nodiscard]] auto deviation_matrix(const Matrix& p) -> Result<Matrix>;
// The trace of D: the mean time to a state j drawn from pi, the same from every start i (0 for j = i).
[[nodiscard]] auto kemeny_constant(const Matrix& p) -> Result<Rational>;

// a(x) of the simple walk on the square lattice, which goes to each of the four neighbours with the probability 1 / 4: rational + over_pi / pi, exactly. The resistance between two points at
// the distance x on the grid of resistors 1 is a(x) / 2.
struct PlanePotential {
    BigRational rational;
    BigRational over_pi;

    [[nodiscard]] auto operator==(const PlanePotential&) const -> bool = default;
    // To rounding: the two parts cancel, and get as many digits as that costs.
    [[nodiscard]] auto to_double() const -> Result<double>;
};
// Coordinates of any sign. not_implemented beyond 300, where a(x) = 2 / pi log|x| + (2 gamma + log 8) / pi with an error of about 1 / |x|^2.
[[nodiscard]] auto square_walk_potential(std::int64_t x, std::int64_t y) -> Result<PlanePotential>;

// In three dimensions the walk goes away: the probability that the simple walk on the cubic lattice ever comes back to its start (Polya), 1 - 1 / 1.516.., from the integral of
// Watson in nimblecas.lattice_green.
[[nodiscard]] auto cubic_return_probability() -> Result<double>;

}  // namespace nimblecas::green
