// Fractals: the similarity dimension of an iterated function system, its attractor, and membership
// tests for the Mandelbrot and filled Julia sets that only answer when the answer is proved.
// @author Olumuyiwa Oluwasanmi
//
// Errors:
//   domain_error     bad input
//   not_implemented  a size beyond the stated limits
//   overflow         the attractor leaves the range of double (the maps are not contractions)

export module nimblecas.fractals;

import std;
import nimblecas.core;
import nimblecas.planar_systems;

export namespace nimblecas {

struct SimilarityDimension {
    double lower;
    double upper;  // the root s of r1^s + ... + rn^s = 1 lies between
};

// Moran's equation for contraction ratios in (0, 1), at most 4096 of them. The root is the
// Hausdorff dimension of the attractor only when the maps are similarities satisfying the open set
// condition, which is not checked. The bounds assume std::pow is within 2 units in the last place.
[[nodiscard]] auto similarity_dimension(std::span<const double> ratios)
    -> Result<SimilarityDimension>;

struct AffineMap2d {
    double a, b, c, d;  // the matrix [a b; c d]
    double e, f;        // the shift
};

// The random iteration ("chaos game"): `count` points after 100 discarded ones, from the origin,
// each step applying a map chosen with equal probability. The same seed gives the same points.
[[nodiscard]] auto ifs_attractor(std::span<const AffineMap2d> maps, std::size_t count,
                                 std::uint64_t seed)
    -> Result<std::vector<std::array<double, 2>>>;

struct Membership {
    // proved: the point is in the set. refuted: it is not. undecided: neither was shown.
    DynamicsVerdict in_set;
    std::size_t iterations;  // used
};

// c = re + i im against the Mandelbrot set. Inside is proved only for the main cardioid and the
// disc of period two; outside by an orbit that leaves |z| <= max(2, |c|), with the rounding errors
// carried along. At most 10^7 iterations.
[[nodiscard]] auto mandelbrot_membership(double re, double im, std::size_t max_iterations)
    -> Result<Membership>;

// z against the filled Julia set of z^2 + c. Outside as above; inside only when |c| <= 1/4 and the
// orbit enters the disc of radius (1 + sqrt(1 - 4 |c|)) / 2, which the map sends into itself.
[[nodiscard]] auto julia_membership(double c_re, double c_im, double z_re, double z_im,
                                    std::size_t max_iterations) -> Result<Membership>;

}  // namespace nimblecas
