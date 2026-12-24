# nimblecas.fractals

Fractals: the similarity dimension of an iterated function system (Moran's equation), a random
iteration sample of its attractor, and membership tests for the Mandelbrot and filled Julia sets that
answer only when the answer is proved.

## Purpose

- `similarity_dimension` returns bounds on the root s of r1^s + ... + rn^s = 1 for contraction ratios
  r_i in (0, 1).
- `ifs_attractor` returns `count` points of the random iteration ("chaos game") of affine maps, after
  100 discarded points, from the origin.
- `mandelbrot_membership` and `julia_membership` return `proved`, `refuted` or `undecided` for a
  point against the Mandelbrot set or a filled Julia set of z^2 + c.

## Limits

- `similarity_dimension`: at most 4096 ratios. The returned bounds enclose the root only if
  `std::pow` is within 2 units in the last place. The root is the Hausdorff dimension of the attractor
  only when the maps are similarities satisfying the open set condition; neither is checked.
- `ifs_attractor`: the points are a seeded random sample, not a computed set. The 100-point discard is
  a fixed choice; no convergence bound is given. The maps are not required to be contractions in
  advance; a map set that fails to contract is reported as `overflow`.
- `mandelbrot_membership`: at most 10^7 iterations. `proved` is returned only for the main cardioid
  and the disc of period two. `refuted` is returned for an orbit that leaves |z| <= max(2, |c|), with
  rounding errors carried along. Everything else, including the boundary and the smaller bulbs, is
  `undecided`.
- `julia_membership`: `proved` inside is returned only when |c| <= 1/4 and the orbit enters the disc of
  radius (1 + sqrt(1 - 4 |c|)) / 2. `refuted` outside is as for the Mandelbrot set. Points on the
  boundary are `undecided`.
- Not proved: the Hausdorff dimension of any attractor; the open set condition; that the
  random-iteration points are dense in the attractor; that a point returned `undecided` is or is not in
  the set.

## API

| Name | Result |
| --- | --- |
| `SimilarityDimension` | struct: `lower`, `upper`; the root lies between them |
| `similarity_dimension(ratios)` | Moran's root for ratios in (0, 1), at most 4096 of them |
| `AffineMap2d` | struct: matrix `a b c d` ([a b; c d]) and shift `e f` |
| `ifs_attractor(maps, count, seed)` | `count` points of the random iteration; the same seed gives the same points |
| `Membership` | struct: `in_set` (`DynamicsVerdict`), `iterations` used |
| `mandelbrot_membership(re, im, max_iterations)` | verdict for c = re + i im against the Mandelbrot set; at most 10^7 iterations |
| `julia_membership(c_re, c_im, z_re, z_im, max_iterations)` | verdict for z against the filled Julia set of z^2 + c |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | bad input: ratios outside (0, 1) or empty, no maps, a NaN point (the test checks only that it is rejected) |
| `not_implemented` | a size beyond the stated limits: more than 4096 ratios, or more iterations than the stated maximum |
| `overflow` | the attractor leaves the range of `double`; the tested case is one map with ratio 3, which diverges |

## Example

From `tests/fractals_tests.cpp`, function `julia`, copied as written:

```cpp
import nimblecas.planar_systems;

const auto inside = julia_membership(0, 0, 0.5, 0.5, 100);
t.expect(inside && inside->in_set == DynamicsVerdict::proved, "unit disc");
```

Here c = 0 and z = 0.5 + 0.5 i lies in the unit disc, which the filled Julia set of z^2 contains.
