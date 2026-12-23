// The probabilistic method beyond the first and second moment: alteration, the inequalities of Janson and Suen, entropy,
// and concentration of martingales and of functions of independent variables.
// @author Olumuyiwa Oluwasanmi
//
// Existence proofs by the first and second moment and the local lemma are in nimblecas.probmethod, the bounds of Markov, Chebyshev,
// Hoeffding, Bernstein, McDiarmid and Azuma in nimblecas.probdist.
//
// Every double that bounds a number from above is rounded up by about 1e-14 of the size of its exponent, and every one that bounds
// from below is rounded down; a bound on a probability is at most 1 and never 0. Every function returns domain_error for a number
// that is negative where the text gives no other range, or not finite.

export module nimblecas.probabilistic_bounds;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas {

// --- Alteration --------------------------------------------------------------------------------------

// Colour each edge of the complete graph on n vertices red with probability p, else blue, and remove a vertex of each red
// K_red and each blue K_blue: the expected number of vertices left, at least.
struct RamseyAlteration {
    std::size_t red;   // 2 to 64
    std::size_t blue;  // 2 to 64
    std::size_t n;     // up to 100000
    BigRational p;     // in [0, 1]
};
[[nodiscard]] auto ramsey_alteration(const RamseyAlteration& choice) -> Result<BigRational>;
struct RamseyAlterationBound {
    std::size_t vertices;  // R(red, blue) is greater than this
    RamseyAlteration choice;
};
struct RamseySearch {
    std::size_t red;
    std::size_t blue;
    std::size_t most;  // the largest n tried, 1 to 2000
};
// The best choice of n and of p = 1/64 .. 63/64, evaluated exactly. A better one between these can be missed.
[[nodiscard]] auto ramsey_alteration_bound(const RamseySearch& search) -> Result<RamseyAlterationBound>;

// Caro and Wei: a graph with these degrees has an independent set of at least this size, the sum of 1 / (d + 1).
[[nodiscard]] auto caro_wei_bound(std::span<const std::size_t> degrees) -> BigRational;

struct UniformHypergraph {
    std::size_t vertices;
    std::size_t edges;
    std::size_t edge_size;  // at least 2
};
// The largest n p - m p^k: some set of at least this size contains no edge.
[[nodiscard]] auto hypergraph_independent_bound(const UniformHypergraph& h) -> Result<double>;

struct MinimumDegree {
    std::size_t vertices;
    std::size_t degree;  // every vertex has at least this many neighbours
};
// The smallest n p + n (1 - p)^(degree + 1): some dominating set has at most this size.
[[nodiscard]] auto dominating_set_bound(const MinimumDegree& g) -> Result<double>;

// Erdos: a random graph G(n, p) less a vertex of each cycle of length at most `girth` has no such cycle and chromatic number above
// `colours`, unless there are n/2 such cycles or more, or an independent set of n / (2 colours) vertices.
struct GirthChromatic {
    std::size_t n;        // 1 to 1e9
    std::size_t girth;    // 3 to 100
    std::size_t colours;  // 1 to 1000
    double p;             // in (0, 1)
};
// A bound on the probability of these two events. Below 1 it proves that a graph with girth above `girth` and chromatic
// number above `colours` exists.
[[nodiscard]] auto girth_chromatic_failure(const GirthChromatic& choice) -> Result<double>;

// --- Janson and Suen ----------------------------------------------------------------------------------

// The variable i is true with probability probabilities[i], independently. An event happens when all variables
// of `present` are true and all of `absent` are false.
struct CylinderEvent {
    std::vector<std::size_t> present;
    std::vector<std::size_t> absent = {};
};
struct ProductEvents {
    std::vector<BigRational> probabilities;
    std::vector<CylinderEvent> events;
};
// Events are neighbours when they share a variable.
struct EventSums {
    BigRational mean;          // the sum of P(A)
    BigRational pairs;         // the sum of P(A and B) over the pairs {A, B} of neighbours, each once
    BigRational largest;       // the largest P(A)
    BigRational neighbours;    // the largest sum of P(B) over the neighbours B of one event
    BigRational none_if_free;  // the product of 1 - P(A)
};
// For these functions domain_error for a probability outside [0, 1], a variable that does not exist or one that an event
// names twice; not_implemented for more than 1000 events.
[[nodiscard]] auto event_sums(const ProductEvents& e) -> Result<EventSums>;
// P(no event) by enumeration. not_implemented when the events use more than 16 variables.
[[nodiscard]] auto exact_avoidance(const ProductEvents& e) -> Result<BigRational>;

struct AvoidanceBounds {
    BigRational lower;
    double upper;
};
// Janson: the bounds of P(no event) when no event has absent variables (domain_error otherwise): none_if_free <= P <= the
// smallest of exp(-mean + pairs), none_if_free exp(pairs / (1 - largest)) and exp(-mean^2 / (mean + 2 pairs)).
[[nodiscard]] auto janson_bounds(const ProductEvents& e) -> Result<AvoidanceBounds>;
// Janson for the number X of events: P(X <= mean - t) <= exp(-mean^2 h(-t / mean) / (mean + 2 pairs)), 0 <= t <= mean,
// h(u) = (1 + u) ln(1 + u) - u. The sums may come from a formula instead of a list of events.
struct LowerTail {
    double mean;
    double pairs;
    double deviation;
};
[[nodiscard]] auto janson_tail(const LowerTail& tail) -> Result<double>;

// Suen, in Janson's form: P(no event) is at most the smaller one of exp(-mean + pairs e^(2 neighbours)) and
// exp(-min(mean^2 / (8 pairs), mean / 2, mean / (6 neighbours))) for any events with a dependency graph, whose sums over
// neighbours in it are given: sets of events without an edge between them are independent.
struct DependencySums {
    double mean;
    double pairs;
    double neighbours;
};
[[nodiscard]] auto suen_avoidance(const DependencySums& sums) -> Result<double>;
[[nodiscard]] auto suen_avoidance(const ProductEvents& e) -> Result<double>;

// --- Entropy --------------------------------------------------------------------------------------------

// Shearer: a family F of subsets of {0 .. n - 1} whose traces on `sets` have at most `traces` members. With k the smallest
// number of sets that hold an element, |F|^k <= the product of the traces.
struct TraceSizes {
    std::size_t n;
    std::vector<std::vector<std::size_t>> sets;
    std::vector<BigInt> traces;
};
struct ShearerBound {
    std::size_t cover;  // k
    BigInt size;        // |F| is at most this
};
// domain_error when k = 0, sizes do not fit, an element does not exist or is repeated in a set; not_implemented for k above 1000.
[[nodiscard]] auto shearer_bound(const TraceSizes& f) -> Result<ShearerBound>;

// Bregman: the permanent of a matrix of 0 and 1 with these row sums is at most the product of (r!)^(1/r); 0 when a row is 0. Infinite
// when the bound is above the range of double.
[[nodiscard]] auto bregman_bound(std::span<const std::size_t> row_sums) -> double;

// Kahn and Zhao: log2 of the number of independent sets of a graph is at most n log2(2^(d + 1) - 1) / (2 d) when each of its n
// vertices has d >= 1 neighbours.
struct RegularGraph {
    std::size_t vertices;
    std::size_t degree;
};
[[nodiscard]] auto independent_sets_log2_bound(const RegularGraph& g) -> Result<double>;

// The number of subsets of {1 .. n} with at most k <= n/2 elements is at most 2^(this), n times the entropy of k/n in bits.
struct SmallSubsets {
    std::size_t n;
    std::size_t k;
};
[[nodiscard]] auto small_subsets_log2_bound(const SmallSubsets& s) -> Result<double>;

// P(the mean of n independent variables in [0, 1] is at least q) <= exp(-n D(q || p)) when p is the mean of their means and
// q >= p; for q <= p the same for "at most q". D is the relative entropy. p in (0, 1), q in [0, 1].
struct RelativeEntropyTail {
    std::size_t n;
    double p;
    double q;
};
[[nodiscard]] auto relative_entropy_tail(const RelativeEntropyTail& tail) -> Result<double>;

// The entropy method for a self-bounding function Z >= 0 of independent variables: replacing Z by its infimum over one variable
// lowers it by at most 1, and by at most Z over all variables together. P(Z >= mean + t) and P(Z <= mean - t) are at
// most exp(-mean h(+-t / mean)). The number of successes and the size of a largest set with a hereditary property are such functions.
struct SelfBoundingTails {
    double upper;
    double lower;
};
struct MeanDeviation {
    double mean;  // above 0
    double deviation;
};
[[nodiscard]] auto self_bounding_tails(const MeanDeviation& z) -> Result<SelfBoundingTails>;

// Herbst's argument: P(f(X) >= E f(X) + t) <= exp(-t^2 / (2 L^2)) for independent standard normal X and f with Lipschitz constant L > 0.
struct LipschitzTail {
    double lipschitz;
    double deviation;
};
[[nodiscard]] auto gaussian_lipschitz_tail(const LipschitzTail& f) -> Result<double>;

// Efron and Stein: the variance of a function of independent variables that changes by at most c_i with the variable i is at
// most the sum of c_i^2 / 4. domain_error for a negative c_i.
[[nodiscard]] auto efron_stein_variance(std::span<const BigRational> changes) -> Result<BigRational>;

// Talagrand: X >= 0, a function of independent variables, changes by at most `change` > 0 with one variable, and X >= s is certified by
// at most certificate * s of them. With a median m, P(X <= m - t) and P(X >= m + t) are at most 2 exp(-t^2 / (4 r c^2 m))
// and 2 exp(-t^2 / (4 r c^2 (m + t))).
struct CertifiableFunction {
    double median;  // above 0
    double certificate;  // above 0
    double change;
    double deviation;
};
struct TalagrandTails {
    double upper;
    double lower;
};
[[nodiscard]] auto talagrand_tails(const CertifiableFunction& x) -> Result<TalagrandTails>;

// --- Martingales -----------------------------------------------------------------------------------------

// Freedman: for a martingale S_0 = 0 with steps of at most `step` > 0, the probability that S_n >= t for some n with
// conditional variances of sum at most v is at most exp(-(v / step^2) h(step t / v)).
struct MartingaleTail {
    double deviation;
    double variance;  // above 0
    double step;
};
[[nodiscard]] auto freedman_bound(const MartingaleTail& tail) -> Result<double>;

// Doob: P(max |M_k| >= level) <= E |M_n|^power / level^power for a martingale and a whole power from 1 to 1000. `moment` is
// that mean, level > 0.
struct MaximalInequality {
    BigRational moment;
    BigRational level;
    std::size_t power;
};
[[nodiscard]] auto doob_maximal_bound(const MaximalInequality& m) -> Result<BigRational>;

// Shamir and Spencer: P(|chi - E chi| >= t) <= 2 exp(-t^2 / (2 (n - 1))) for the chromatic number of G(n, p), any p, by the martingale
// that shows one vertex after the other. n >= 2.
struct ChromaticDeviation {
    std::size_t vertices;
    double deviation;
};
[[nodiscard]] auto chromatic_number_tail(const ChromaticDeviation& d) -> Result<double>;

}  // namespace nimblecas
