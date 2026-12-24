# nimblecas.lattice_green

Green functions of tight-binding lattices and the method of recursion. The functions are in `nimblecas::green`.

## Convention

A particle that hops between the sites of a lattice: H \|r> = site \|r> + the sum over the neighbours of amplitude \|r + R>, with the energies e(k) = site + the sum of amplitude exp(-i k R). G(E; n) = <n\| (E - H)^-1 \|0> as in nimblecas.particle_kernels, outgoing (retarded) for real E, the limit E + i 0. The density of states of one site is -Im G(E; 0) / pi. With site = 2 d and all amplitudes -1 on the d-dimensional cubic lattice, H is minus the Laplacian of the lattice. Sites are counted in primitive vectors: n and R have integer entries, one for each dimension.

### Single-site lattices

| Name | Purpose |
| :--- | :--- |
| `Hopping` | A neighbour at R with an amplitude. |
| `Hopping::to` | R, not 0, entries from -8 to 8. |
| `Hopping::amplitude` | That to -R is the conjugate and must not be listed. |
| `TightBinding` | A lattice with one site in a cell: dimension, site energy, and hoppings. |
| `TightBinding::dimension` | 1 to 3 dimensions. |
| `TightBinding::site` | The on-site energy. |
| `TightBinding::hoppings` | 1 to 32 neighbours. |
| `LatticeKind` | An enumeration: chain, square, triangular, cubic, body_centered, face_centered. |
| `nearest_neighbours` | Nearest neighbours with one real amplitude. For the triangular lattice two primitive vectors at 60 degrees, whose difference is a neighbour too; body centered (-1, 1, 1) / 2, (1, -1, 1) / 2 and (1, 1, -1) / 2, whose sum is the fourth direction; face centered (0, 1, 1) / 2, (1, 0, 1) / 2 and (1, 1, 0) / 2. |
| `lattice_energy` | e(k). It differs from `site` by at most the sum of 2 \|amplitude\|. |
| `LatticeValue` | The value and error (the difference from the sum with half of the points, much larger than the error). |
| `LatticeValue::value` | The Green function. |
| `LatticeValue::error` | The difference from the sum with half of the points. |
| `lattice_green` | G(E; n) by the rule of the trapezium over the zone, on a path that is moved off the real axis against the velocity, where the integrand is analytic. |
| `lattice_density_of_states` | -Im G(E; 0) / pi. |
| `onsite_green` | G(E; 0) for nearest neighbours by complete elliptic integrals, to rounding, also next to the energies of van Hove. |

### Two-site lattices

| Name | Purpose |
| :--- | :--- |
| `bipartite_green` | Each site A of the cell n has the neighbours B in the cells n, n - e_1, .., n - e_d, and no others: the chain of two sites for d = 1, the honeycomb lattice (graphene) for d = 2, and that of diamond for d = 3. |

### Recursion

| Name | Purpose |
| :--- | :--- |
| `RecursionChain` | The chain that a real symmetric H makes from a start vector u by the method of Lanczos: H u_k = b_k u_(k-1) + a_k u_k + b_(k+1) u_(k+1). |
| `RecursionChain::site` | The a_k. |
| `RecursionChain::coupling` | The b_k from b_1 on, one less. |
| `ApplyMatrix` | A function that applies H to a vector. |
| `recursion_chain` | The chain, with 1 to 1000 steps, made orthogonal to all of the old vectors. |
| `recursion_green` | <u\| (E - H)^-1 \|u> = 1 / (E - a_0 - b_1^2 / (E - a_1 - ..)) for the normalized u. endless continues the chain without end with its last a and b (the square root of Haydock), retarded for real E, when H is infinite. |

## Signatures

The declarations from `src/lattice_green/lattice_green.cppm`, in the namespace `nimblecas::green`.

```cpp
struct Hopping {
    std::vector<int> to;
    std::complex<double> amplitude = 1.0;
};

struct TightBinding {
    int dimension = 1;
    double site = 0.0;
    std::vector<Hopping> hoppings;
};

enum class LatticeKind : std::uint8_t { chain, square, triangular, cubic, body_centered, face_centered };

auto nearest_neighbours(LatticeKind kind, double amplitude, double site = 0.0) -> Result<TightBinding>;

auto lattice_energy(const TightBinding& lattice, std::span<const double> k) -> Result<double>;

struct LatticeValue {
    std::complex<double> value;
    double error = 0.0;
};

auto lattice_green(const TightBinding& lattice, std::complex<double> energy, std::span<const int> n) -> Result<LatticeValue>;

auto lattice_density_of_states(const TightBinding& lattice, double energy) -> Result<double>;

auto onsite_green(LatticeKind kind, double amplitude, double site, std::complex<double> energy) -> Result<std::complex<double>>;

auto bipartite_green(int dimension, double amplitude, std::complex<double> energy, std::span<const int> n, bool same = true) -> Result<LatticeValue>;

struct RecursionChain {
    std::vector<double> site;
    std::vector<double> coupling;
};

using ApplyMatrix = std::function<std::vector<double>(std::span<const double>)>;

auto recursion_chain(const ApplyMatrix& apply, std::vector<double> start, int steps) -> Result<RecursionChain>;

auto recursion_green(const RecursionChain& chain, std::complex<double> energy, bool endless = false) -> Result<std::complex<double>>;
```

## Limits

- `TightBinding::dimension` is 1 to 3.
- `TightBinding::hoppings` has 1 to 32 entries.
- `lattice_green`: converges exponentially, slower next to the energies of van Hove where the velocity is 0; not_converged for more than about 2 10^6 points and an error above 1e-6 of the largest possible value, and for \|n\| so large that the waves are not resolved.
- `onsite_green`: for nearest neighbours by complete elliptic integrals, to rounding, also next to the energies of van Hove for chain, square and body_centered for all E; cubic for real E outside of the band and at its edges, \|E - site\| >= 6 \|amplitude\|.
- `recursion_chain`: 1 to 1000 steps; new vectors are made orthogonal to all of the old ones.
- `recursion_green`: endless continues the chain without end with its last a and b (the square root of Haydock), retarded for real E, when H is infinite.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Arguments outside the stated range or not finite, and where the value is infinite. `onsite_green`: the square lattice at the middle of the band and at its edges, and the chain at its edges. `recursion_chain`: apply changes the size. `recursion_green`: not endless and E is a level. |
| `not_implemented` | `onsite_green`: triangular and face_centered, and cubic inside of the band or for complex E. |
| `not_converged` | `lattice_green`: at the energies of van Hove or \|n\| too large. |
| `overflow` | A value beyond double. |

## Example

The check "three sites" is from the test `recursion` in `tests/lattice_green_tests.cpp`. It checks the Green function for a chain of three sites with G = (E^2 - 1) / (E^3 - 2 E).

```cpp
constexpr auto kDomain = std::unexpected(MathError::domain_error);

using Z = std::complex<double>;
auto near(const Result<Z>& got, Z want, double error = 1e-13) -> bool {
    return got.transform([&](Z v) { return std::abs(v - want) <= error * std::max(0.01, std::abs(want)); }) == true;
}

const RecursionChain half{.site = {0, 0, 0}, .coupling = {1, 1}};
t.expect(near(recursion_green(half, 3), 8.0 / 21) && recursion_green(half, 1) == Z{} && recursion_green(half, 0) == kDomain, "three sites");
```

## See also

- [elliptic_integrals.md](elliptic_integrals.md)
- [spectral_green.md](spectral_green.md)
- [dyson_series.md](dyson_series.md)
- [Documentation hub](../Index.md)
