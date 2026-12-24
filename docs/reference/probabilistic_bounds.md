# `nimblecas.probabilistic_bounds` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/probabilistic_bounds/probabilistic_bounds.cppm`

Bounds on existence from alteration, the inequalities of Janson and Suen, entropy,
martingales and concentration of functions of independent variables. Bounds exist when
no event occurs, independent sets form in graphs, colors suffice for chromatic numbers,
and random variables deviate from their mean.

```cpp
import nimblecas.probabilistic_bounds;
```

Depends on [`core`](core.md), [`bigint`](bigint.md), and [`bigrational`](bigrational.md).
[`probmethod`](probmethod.md) holds the first and second moment and local lemma.
[`probdist`](probdist.md) holds the bounds of Markov, Chebyshev, Hoeffding, Bernstein,
McDiarmid and Azuma.

## Conventions

Every double that bounds a number from above is rounded up by about 1e-14 of the size
of its exponent. Every one that bounds from below is rounded down. A bound on a
probability is at most 1 and never 0. Every function returns `domain_error` for a
number that is negative where the text gives no other range, or not finite.

## Types

### Alteration

- `RamseyAlteration` holds `red` (2 to 64), `blue` (2 to 64), `n` (up to 100000) and
  `p` in [0, 1]. It describes a choice of parameters for a Ramsey graph.
- `RamseyAlterationBound` holds `vertices` and `choice`. It states that R(red, blue)
  is greater than `vertices` and gives the `choice` that proved it.
- `RamseySearch` holds `red`, `blue` and `most` (the largest n tried, 1 to 2000).
- `UniformHypergraph` holds `vertices`, `edges` and `edge_size` (at least 2).
- `MinimumDegree` holds `vertices` and `degree`: every vertex has at least `degree` neighbours.
- `GirthChromatic` holds `n` (1 to 1e9), `girth` (3 to 100), `colours` (1 to 1000) and `p` in
  (0, 1).

### Avoidance

- `CylinderEvent` holds `present` (a vector of variable indices where true) and
  `absent` (a vector where false, defaults to empty).
- `ProductEvents` holds `probabilities` (the probability each variable is true,
  independently) and `events` (a vector of `CylinderEvent`).
- `EventSums` holds `mean` (the sum of P(A)), `pairs` (the sum of P(A and B) over
  the pairs {A, B} of neighbours, each once), `largest` (the largest P(A)),
  `neighbours` (the largest sum of P(B) over the neighbours B of one event) and
  `none_if_free` (the product of 1 - P(A)).
- `AvoidanceBounds` holds `lower` (a `BigRational` lower bound) and `upper` (a
  `double` upper bound).
- `LowerTail` holds `mean`, `pairs` and `deviation` as doubles.
- `DependencySums` holds `mean`, `pairs` and `neighbours` as doubles: the
  sums of `EventSums` for events with a given dependency graph. Sets of events without an edge
  between them must be independent.

### Entropy

- `TraceSizes` holds `n` (the number of elements), `sets` (a vector of vectors of
  indices in [0, n)), and `traces` (a vector of `BigInt` upper bounds on the number
  of distinct traces on each set).
- `ShearerBound` holds `cover` (k, the smallest number of sets that hold an element)
  and `size` (an upper bound on |F|).
- `RegularGraph` holds `vertices` and `degree` (every vertex has exactly this many
  neighbours, at least 1).
- `SmallSubsets` holds `n` and `k` (at most n/2).
- `RelativeEntropyTail` holds `n`, `p` in (0, 1), and `q` in [0, 1].
- `SelfBoundingTails` holds `upper` and `lower` as doubles.
- `MeanDeviation` holds `mean` (above 0) and `deviation` as doubles.
- `LipschitzTail` holds `lipschitz` (> 0) and `deviation` as doubles.
- `CertifiableFunction` holds `median`, `certificate`, `change` (each above 0) and
  `deviation` as doubles.
- `TalagrandTails` holds `upper` and `lower` as doubles.

### Martingales

- `MartingaleTail` holds `deviation`, `variance` (above 0) and `step` (> 0) as
  doubles.
- `MaximalInequality` holds `moment` (the E |M_n|^power as a `BigRational`),
  `level` (> 0 as a `BigRational`) and `power` (1 to 1000).
- `ChromaticDeviation` holds `vertices` (>= 2) and `deviation` as a double.

## Functions

### Alteration

- `ramsey_alteration(choice)` returns `Result<BigRational>`: the expected number of
  vertices left at least when each edge of the complete graph on choice.n vertices is
  red with probability choice.p, else blue, and a vertex of each red K_(choice.red)
  and each blue K_(choice.blue) is removed.
- `ramsey_alteration_bound(search)` returns `Result<RamseyAlterationBound>`: the best
  choice of n and p in {1/64, 2/64, ..., 63/64}, evaluated exactly. A better choice
  between these can be missed.
- `caro_wei_bound(degrees)` returns `BigRational`: a graph with these degrees has an
  independent set of at least this size, the sum of 1 / (d + 1) over the degrees d.
- `hypergraph_independent_bound(h)` returns `Result<double>`: the largest n p - m p^k;
  some set of at least this size contains no edge of the uniform hypergraph, where n is the
  number of vertices, m is the number of edges and k is the edge_size.
- `dominating_set_bound(g)` returns `Result<double>`: the smallest n p + n (1 - p)^
  (degree + 1); some dominating set has at most this size.
- `girth_chromatic_failure(choice)` returns `Result<double>`. Remove from a random graph G(n, p) a
  vertex of each cycle of length at most `girth`. What is left has no such cycle and a chromatic
  number above `colours`, unless there are n/2 such cycles or more, or an independent set of
  n / (2 colours) vertices. The result bounds the probability of these two events. Below 1 it
  proves that a graph with girth above `girth` and chromatic number above `colours` exists.

### Avoidance

- `event_sums(e)` returns `Result<EventSums>`: the sums of probabilities describing
  the events. Two events are neighbours when they share a variable. Returns
  `domain_error` for a probability outside [0, 1], a variable that does not exist or
  one an event names twice, `not_implemented` for more than 1000 events.
- `exact_avoidance(e)` returns `Result<BigRational>`: P(no event) by enumeration.
  Returns `not_implemented` when the events use more than 16 variables.
- `janson_bounds(e)` returns `Result<AvoidanceBounds>`: the bounds of P(no event) when
  no event has absent variables. Lower is `none_if_free` of `event_sums`. Upper is the smallest of
  exp(-mean + pairs), none_if_free exp(pairs / (1 - largest)) and exp(-mean^2 / (mean
  + 2 pairs)). Returns `domain_error` for events with absent variables.
- `janson_tail(tail)` returns `Result<double>`: for the number X of events, P(X <=
  mean - deviation) where deviation is in [0, mean]. The bound is
  exp(-mean^2 h(-deviation / mean) / (mean + 2 pairs)), where h(u) = (1 + u) ln(1 + u) - u.
- `suen_avoidance(sums)` returns `Result<double>`: P(no event) is at most the smaller
  of exp(-mean + pairs e^(2 neighbours)) and exp(-min(mean^2 / (8 pairs), mean / 2,
  mean / (6 neighbours))).
- `suen_avoidance(e)` returns `Result<double>`: the same, computed from the events
  whose dependency graph is given by shared variables.

### Entropy

- `shearer_bound(f)` returns `Result<ShearerBound>`: when k is the smallest number of
  sets that hold an element, |F|^k is at most the product of the traces. Returns
  `domain_error` when k = 0, sizes do not fit, an element does not exist or is
  repeated in a set, `not_implemented` for k above 1000.
- `bregman_bound(row_sums)` returns `double`: the permanent of a matrix of 0 and 1
  with these row sums is at most the product of (r!)^(1/r), where r is each row sum.
  Returns 0 when a row is 0, `Infinity` when the bound exceeds the range of double.
- `independent_sets_log2_bound(g)` returns `Result<double>`: log2 of the number of
  independent sets is at most n log2(2^(d + 1) - 1) / (2 d) when each of n vertices
  has d >= 1 neighbours.
- `small_subsets_log2_bound(s)` returns `Result<double>`: the number of subsets of
  {1, ..., n} with at most k <= n/2 elements is at most 2^(this), n times the entropy
  of k/n in bits.
- `relative_entropy_tail(tail)` returns `Result<double>`: for the mean of n
  independent variables in [0, 1], P(the mean is at least q) <= exp(-n D(q || p)) when
  q >= p, and P(the mean is at most q) <= exp(-n D(q || p)) when q <= p, where p is
  the mean of their means and D is the relative entropy.
- `self_bounding_tails(z)` returns `Result<SelfBoundingTails>`: for a self-bounding
  function Z >= 0 of independent variables: replacing Z by its infimum over one variable lowers it
  by at most 1, and by at most Z over all variables together. `upper` bounds
  P(Z >= mean + deviation) and `lower` bounds P(Z <= mean - deviation), by
  exp(-mean h(+-deviation / mean))
  where h(u) = (1 + u) ln(1 + u) - u.
- `gaussian_lipschitz_tail(f)` returns `Result<double>`: for independent standard
  normal X and f with Lipschitz constant f.lipschitz > 0, P(f(X) >= E f(X) +
  f.deviation) <= exp(-f.deviation^2 / (2 f.lipschitz^2)).
- `efron_stein_variance(changes)` returns `Result<BigRational>`: the variance of a
  function of independent variables that changes by at most changes[i] with variable i
  is at most the sum of changes[i]^2 / 4. Returns `domain_error` for a negative
  changes[i].
- `talagrand_tails(x)` returns `Result<TalagrandTails>`: for X >= 0, a function of
  independent variables that changes by at most x.change with one variable and where
  X >= s is certified by at most x.certificate * s of them, with t = x.deviation, m = x.median,
  r = x.certificate and c = x.change: `upper`, for X >= m + t, is 2 exp(-t^2 / (4 r c^2 (m + t)))
  and `lower`, for X <= m - t, is 2 exp(-t^2 / (4 r c^2 m)).

### Martingales

- `freedman_bound(tail)` returns `Result<double>`: for a martingale S_0 = 0 with steps
  of at most tail.step, P(S_n >= tail.deviation for some n with conditional variances
  of sum at most tail.variance) <= exp(-(tail.variance / tail.step^2) h(tail.step *
  tail.deviation / tail.variance)) where h(u) = (1 + u) ln(1 + u) - u.
- `doob_maximal_bound(m)` returns `Result<BigRational>`: for a martingale and a whole
  power from 1 to 1000, P(max |M_k| >= m.level) <= m.moment / m.level^m.power.
- `chromatic_number_tail(d)` returns `Result<double>`: for the chromatic number of
  G(n, p) with any p, P(|chi - E chi| >= d.deviation) <= 2 exp(-d.deviation^2 / (2
  (d.vertices - 1))).

## Errors

All functions return `domain_error` for inputs outside their stated ranges or for
negative numbers where the text gives no other range. Functions that take variables or
probabilities return `domain_error` when a probability is outside [0, 1] or a variable
does not exist.

`event_sums`, `exact_avoidance`, `janson_bounds` and `suen_avoidance` return `not_implemented` for
more than 1000 events, and `exact_avoidance` for events that use more than 16 variables.

`shearer_bound` returns `not_implemented` for k above 1000.

## Limits and decisions

- `RamseySearch.most` is 1 to 2000.
- `red` and `blue` in `RamseyAlteration` are 2 to 64.
- `RamseyAlteration.n` is up to 100000.
- `MaximalInequality.power` is 1 to 1000.
- `GirthChromatic.n` is 1 to 1e9.
- `GirthChromatic.girth` is 3 to 100.
- `GirthChromatic.colours` is 1 to 1000.
- `SmallSubsets.k` is at most `SmallSubsets.n` / 2.
- `RegularGraph.degree` is >= 1.
- `ChromaticDeviation.vertices` is >= 2.
- `ProductEvents` can have at most 1000 events.
- `ProductEvents` can use at most 16 variables for `exact_avoidance`.

## Example

```cpp
import nimblecas.probabilistic_bounds;
import nimblecas.bigrational;

// Two events: "variables 0 and 1 are true" and "variables 1 and 2 are true".
// Each variable is true with probability 1/2 independently.
const auto half = BigRational::from_int(2).reciprocal().value();
const ProductEvents path{{half, half, half}, {{{0, 1}}, {{1, 2}}}};

// Compute the sums describing the events.
auto sums = event_sums(path);     // mean 1/2, pairs 1/8

// Compute the exact probability that no event occurs.
auto exact = exact_avoidance(path);  // 5/8

// Compute the bounds of Janson.
auto bounds = janson_bounds(path);   // from 9/16 to 9/16 exp(1/6)

// The chromatic number of G(9, p) is 8 or more away from its mean.
auto chromatic = chromatic_number_tail({9, 8.0});  // 2 exp(-4)
```

## Tests

`tests/probabilistic_bounds_tests.cpp` has four groups: `alteration`, `avoidance`,
`entropy` and `martingales`.

The `alteration` group checks Ramsey graphs, Caro and Wei, hypergraphs and dominating
sets, and girth with chromatic number.

The `avoidance` group checks the sums of events, exact avoidance, Janson and Suen
bounds with and without the dependency graph, and the lower tail of the number of
events.

The `entropy` group checks Shearer, Bregman, independent sets, small subsets, relative
entropy, self-bounding functions, Gaussian tails, Efron and Stein and Talagrand.

The `martingales` group checks Freedman, Doob and the chromatic number tail.
