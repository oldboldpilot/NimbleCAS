# `nimblecas.conformal_algebra` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/conformal_algebra/conformal_algebra.cppm`, `src/conformal_algebra/conformal_algebra.cpp`

Conformal geometric algebra of Euclidean 3-space: Cl(4, 1) with points, spheres, planes, circles, lines, point pairs and flat points. All objects are in dual form: a point p lies on X exactly when the contraction p ⌋ X is 0, and the outer product of two objects is their intersection. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`clifford_algebra`](clifford_algebra.md), [`quaternion`](quaternion.md).

```cpp
import nimblecas.conformal_algebra;
```

## What is exact and what is not

All is exact for `BigRational` coefficients. For `double`, `cga_describe` does not check that its argument is a blade, and an object counts as flat where its part that is not flat is below 1e-12 of the largest coefficient. `cga_points_of_pair` is for `double` only, because it takes a square root; `cga_contains` is exact only.

## Conventions

The algebra has generators e1, e2, e3, e4, e5 with squares 1, 1, 1, 1, -1. Infinity is e4 + e5 and the origin is (e5 - e4) / 2; both have the square 0, and their product is -1. A point with coordinates x, y, z is origin + (x, y, z) + ((x² + y² + z²) / 2) infinity. The sphere with the centre c is c - (r² / 2) infinity, with c as a point. The plane a x + b y + c z + d = 0 is a e1 + b e2 + c e3 - d infinity. So vectors are spheres and planes, bivectors circles and lines, trivectors point pairs and flat points. Multiples stand for the same object. Motions, dilations and inversions are versors, by `apply_versor` of [`clifford_versors`](clifford_versors.md): a sphere is the inversion in it, a plane the reflection.

## API

| Name | Type and meaning |
| :--- | :--- |
| `cga_algebra()` | CliffordAlgebra; the algebra Cl(4, 1) |
| `cga_infinity()` | Result\<CliffordElement\<S\>\>; the infinity vector |
| `cga_point(coordinates)` | Result\<CliffordElement\<S\>\>; the point with the given array of three coordinates |
| `cga_sphere(centre, squared_radius)` | Result\<CliffordElement\<S\>\>; the sphere; squared_radius may be negative (a sphere with no real points) |
| `cga_plane(equation)` | Result\<CliffordElement\<S\>\>; the plane with the given array [a, b, c, d] for ax + by + cz + d = 0 |
| `cga_through(points)` | Result\<CliffordElement\<S\>\>; the object through 2, 3 or 4 points: a point pair, a circle or line, a sphere or plane; with cga_infinity as one of them, a flat point, line or plane |
| `cga_of_pga(a)` | Result\<CliffordElement\<S\>\>; the plane, line, point or versor of [`projective_algebra`](projective_algebra.md) in this algebra; e4 of that algebra goes to -infinity, products to products; a point becomes a flat point, the pair of it and infinity |
| `cga_describe(a)` | Result\<CgaObject\<S\>\>; what a vector, bivector or trivector stands for: its kind, centre, direction and squared_radius |
| `cga_points_of_pair(pair)` | Result\<std::array\<std::array\<double, 3\>, 2\>\>; the two points of a pair; domain_error where the squared radius is negative |
| `cga_contains(object, point)` | Result\<bool\>; whether the point lies on the object |
| `cga_dilator(centre, factor)` | Result\<CliffordElement\<S\>\>; the versor of x -> centre + factor (x - centre); factor must be nonzero |
| `CgaKind` | enum class: point, sphere, plane, circle, line, point_pair, flat_point |
| `CgaObject<S>.kind` | CgaKind; the kind of object |
| `CgaObject<S>.centre` | std::array\<S, 3\>; the centre; for a plane or line its point nearest to the origin |
| `CgaObject<S>.direction` | std::array\<S, 3\>; the normal of a plane or of the plane of a circle, the direction of a line or of the line of a point pair, of any length and sign; zero otherwise |
| `CgaObject<S>.squared_radius` | S; of a sphere, circle or point pair (half its distance); below 0 the object has no real points; zero otherwise |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An element of another algebra, or of a kind that does not fit; `cga_describe` of infinity, or, for `BigRational`, of an element that is no blade; `cga_points_of_pair` of a pair with a negative squared radius; `cga_through` with another number of points than 2, 3 or 4, or with points that do not determine an object; `cga_dilator` with the factor 0 |
| `overflow` | For `double`: a result out of range |

## Example

```cpp
import nimblecas.bigrational;
import nimblecas.railway;

const auto q = [](std::int64_t v) { return BigRational::from_int(v); };
const auto sphere = cga_sphere<BigRational>({q(1), q(2), q(1)}, q(1));
const auto plane = cga_plane<BigRational>({q(0), q(0), q(1), q(-1)});
const auto circle = zip_results(sphere, plane)
    .and_then([](const auto& p) { return std::get<0>(p).outer(std::get<1>(p)); })
    .and_then(cga_describe<BigRational>);
// The unit sphere round (1, 2, 1) and the plane z = 1 meet in a circle: centre (1, 2, 1), squared radius 1.
```
