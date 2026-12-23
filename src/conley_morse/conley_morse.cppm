// Morse decomposition of a map on a grid of boxes, from rigorous outer bounds of the images.
// @author Olumuyiwa Oluwasanmi
//
// What is proved, given that the enclosure is correct: every orbit that stays in the domain for all
// times forwards and backwards, and recurs, lies in the union of the Morse sets; between Morse sets
// orbits can only go along `order`. A Morse set may still hold nothing: the grid is an outer
// approximation. Conley indices are not computed.
//
// Errors:
//   domain_error     bad input, or an enclosure that returned bounds out of order
//   not_implemented  more than 3 dimensions, 2^18 boxes or 2^20 edges between boxes

export module nimblecas.conley_morse;

import std;
import nimblecas.core;

export namespace nimblecas {

// Given a box [low, high], writes a box that holds the image of every point of it.
using BoxEnclosure = std::function<Result<void>(std::span<const double>, std::span<const double>,
                                                std::span<double>, std::span<double>)>;

// Enclosures of r x (1 - x), r >= 0, and of the Henon map (1 - a x^2 + y, b x), rounded outwards.
[[nodiscard]] auto logistic_enclosure(double r) -> BoxEnclosure;
[[nodiscard]] auto henon_enclosure(double a, double b) -> BoxEnclosure;

struct MorseSet {
    std::vector<std::size_t> boxes;  // increasing; box numbers run fastest in the first coordinate
};

struct MorseDecomposition {
    std::vector<MorseSet> sets;
    // (i, j): there is a path of boxes from set i to set j. Acyclic, and i != j.
    std::vector<std::pair<std::size_t, std::size_t>> order;
};

// The domain [low, high] cut into `divisions` pieces along each axis.
[[nodiscard]] auto morse_decomposition(const BoxEnclosure& map, std::span<const double> low,
                                       std::span<const double> high,
                                       std::span<const std::size_t> divisions)
    -> Result<MorseDecomposition>;

}  // namespace nimblecas
