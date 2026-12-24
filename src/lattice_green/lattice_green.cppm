// NimbleCAS Green functions of tight-binding lattices, and the method of recursion.
// @author Olumuyiwa Oluwasanmi
//
// A particle that hops between the sites of a lattice: H |r> = site |r> + the sum over the neighbours of amplitude |r + R>, with the energies
// e(k) = site + the sum of amplitude exp(-i k R). G(E; n) = <n| (E - H)^-1 |0> as in nimblecas.particle_kernels, outgoing (retarded) for real E, the limit E + i 0.
// The density of states of one site is -Im G(E; 0) / pi. With site = 2 d and all amplitudes -1 on the d-dimensional cubic lattice, H is minus the
// Laplacian of the lattice.
//
// Sites are counted in primitive vectors: n and R have integer entries, one for each dimension.
//
// Sources: Economou, Green's Functions in Quantum Physics (3rd ed.), chapter 5; Joyce, Phil. Trans. R. Soc. A 273 (1973) 583, for the simple cubic lattice; Haydock, Solid State
// Physics 35 (1980) 215, for the recursion.
//
// Errors: domain_error for arguments outside the stated range or not finite, and where the value is infinite; overflow for a value beyond double.

export module nimblecas.lattice_green;

import std;
import nimblecas.core;

export namespace nimblecas::green {

// ---- Lattices with one site in a cell -----------------------------------------------------------------------------------------------------------------

struct Hopping {
    std::vector<int> to;  // R, not 0, entries from -8 to 8
    std::complex<double> amplitude = 1.0;  // that to -R is the conjugate and must not be listed
};
struct TightBinding {
    int dimension = 1;  // 1 to 3
    double site = 0.0;
    std::vector<Hopping> hoppings;  // 1 to 32
};

enum class LatticeKind : std::uint8_t { chain, square, triangular, cubic, body_centered, face_centered };
// Nearest neighbours with one real amplitude. Primitive vectors: for the triangular lattice two at 60 degrees, whose difference is a neighbour too; body centered
// (-1, 1, 1) / 2, (1, -1, 1) / 2 and (1, 1, -1) / 2, whose sum is the fourth direction; face centered (0, 1, 1) / 2, (1, 0, 1) / 2 and (1, 1, 0) / 2.
[[nodiscard]] auto nearest_neighbours(LatticeKind kind, double amplitude, double site = 0.0) -> Result<TightBinding>;

// e(k). It differs from `site` by at most the sum of 2 |amplitude|.
[[nodiscard]] auto lattice_energy(const TightBinding& lattice, std::span<const double> k) -> Result<double>;

struct LatticeValue {
    std::complex<double> value;
    double error = 0.0;  // the difference from the sum with half of the points, much larger than the error
};
// By the rule of the trapezium over the zone, on a path that is moved off the real axis against the velocity, where the integrand is analytic: it converges
// exponentially, slower next to the energies of van Hove, where the velocity is 0. not_converged there, for more than about 2 10^6 points and an error above 1e-6
// of the largest possible value, and for |n| that is so large that the waves are not resolved.
[[nodiscard]] auto lattice_green(const TightBinding& lattice, std::complex<double> energy, std::span<const int> n) -> Result<LatticeValue>;
[[nodiscard]] auto lattice_density_of_states(const TightBinding& lattice, double energy) -> Result<double>;

// G(E; 0) for nearest neighbours by complete elliptic integrals, to rounding, also next to the energies of van Hove: chain, square and body_centered for all E;
// cubic for real E outside of the band and at its edges, |E - site| >= 6 |amplitude|. not_implemented for the others. The square lattice is infinite at the middle
// of the band and at its edges, and the chain at its edges.
[[nodiscard]] auto onsite_green(LatticeKind kind, double amplitude, double site, std::complex<double> energy) -> Result<std::complex<double>>;

// ---- Lattices of two kinds of sites ------------------------------------------------------------------------------------------------------------------------

// Each site A of the cell n has the neighbours B in the cells n, n - e_1, .., n - e_d, and no others: the chain of two sites for d = 1, the honeycomb lattice (graphene) for d = 2, and
// that of diamond for d = 3. <n, A| (E - H)^-1 |0, A> when `same`, else <n, A| (E - H)^-1 |0, B>.
[[nodiscard]] auto bipartite_green(int dimension, double amplitude, std::complex<double> energy, std::span<const int> n, bool same = true) -> Result<LatticeValue>;

// ---- Recursion ----------------------------------------------------------------------------------------------------------------------------------------------------

// The chain that a real symmetric H makes from a start vector u by the method of Lanczos: H u_k = b_k u_(k-1) + a_k u_k + b_(k+1) u_(k+1). `site` has the a_k, `coupling` the b_k from b_1 on,
// one less. It ends early where the space of the start vector does, up to rounding.
struct RecursionChain {
    std::vector<double> site;
    std::vector<double> coupling;
};
using ApplyMatrix = std::function<std::vector<double>(std::span<const double>)>;
// 1 to 1000 steps; new vectors are made orthogonal to all of the old ones. domain_error when `apply` changes the size.
[[nodiscard]] auto recursion_chain(const ApplyMatrix& apply, std::vector<double> start, int steps) -> Result<RecursionChain>;
// <u| (E - H)^-1 |u> = 1 / (E - a_0 - b_1^2 / (E - a_1 - ..)) for the normalized u. `endless` continues the chain without end with its last a and b (the square root of Haydock), retarded
// for real E, when H is infinite; else the chain ends, and E must not be a level of it.
[[nodiscard]] auto recursion_green(const RecursionChain& chain, std::complex<double> energy, bool endless = false) -> Result<std::complex<double>>;

}  // namespace nimblecas::green
