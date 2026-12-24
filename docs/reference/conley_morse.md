# nimblecas.conley_morse

Morse decomposition of a map on a grid of boxes, computed from rigorous outer bounds of the images of
the boxes.

## Purpose

`morse_decomposition` cuts a box-shaped domain into a grid, asks a caller-supplied (or library-supplied)
enclosure for the image of each box, and returns Morse sets and the order between them. The result
is an outer approximation: every recurrent orbit that stays in the domain lies in the union of the
Morse sets, and orbits between Morse sets can only go along `order`.

## Limits

- At most 3 dimensions, 2^18 boxes and 2^20 edges between boxes.
- What is proved, given a correct enclosure: every orbit that stays in the domain forwards and
  backwards and recurs lies in the union of the Morse sets; between Morse sets, orbits can only go
  along `order`. `order` is stated to be acyclic with i != j.
- A Morse set may hold no recurrent point. The grid is an outer approximation. For the logistic map at
  r = 2.5 with 1024 divisions, the test shows that the grid near the attracting point 0.6 also keeps a
  pair of boxes that swap, which holds no recurrent point.
- The result is only as correct as the enclosure. `logistic_enclosure` and `henon_enclosure` are stated
  to be rounded outwards; a caller-supplied `BoxEnclosure` is trusted to return correct bounds.
- `logistic_enclosure` is stated for r >= 0; the behaviour for r < 0 is not stated.
- Not computed: Conley indices. Not proved: that a Morse set is non-empty.

## API

| Name | Result |
| --- | --- |
| `BoxEnclosure` | `std::function` writing the bounds `low`, `high` of the image of a box `[low, high]` |
| `logistic_enclosure(r)` | enclosure of r x (1 - x), r >= 0, rounded outwards |
| `henon_enclosure(a, b)` | enclosure of the Henon map (1 - a x^2 + y, b x), rounded outwards |
| `MorseSet` | struct: `boxes`, box numbers in increasing order; box numbers run fastest in the first coordinate |
| `MorseDecomposition` | struct: `sets`, and `order` as pairs (i, j) meaning there is a path of boxes from set i to set j |
| `morse_decomposition(map, low, high, divisions)` | the grid over [low, high] cut into `divisions` pieces along each axis |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | bad input: an empty domain (low above high), zero divisions, a domain whose dimension does not match the map, or an enclosure that returns bounds out of order |
| `not_implemented` | more than 3 dimensions, more than 2^18 boxes, or more than 2^20 edges (the test uses 10^6 divisions) |

## Example

From `tests/conley_morse_tests.cpp`, function `errors`, copied as written. `Vec` and `Sizes` are the
aliases `std::vector<double>` and `std::vector<std::size_t>` defined in that file:

```cpp
using Sizes = std::vector<std::size_t>;
using Vec = std::vector<double>;

const BoxEnclosure away = [](std::span<const double>, std::span<const double>, std::span<double> l,
                             std::span<double> h) -> Result<void> {
    l.front() = 5;
    h.front() = 6;
    return {};
};
const auto none = morse_decomposition(away, Vec{0}, Vec{1}, Sizes{8});
```

The enclosure sends every box to [5, 6], outside the domain [0, 1]. The test expects no Morse sets and
no order pairs, since nothing recurrent stays in the domain.
