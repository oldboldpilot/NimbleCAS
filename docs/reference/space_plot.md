# nimblecas.space_plot

Plots and charts in space as scenes of `nimblecas.graphics`. A `Plot3` collects layers in one box with axes and renders them to a `Scene`. The same input gives the same scene on every platform.

`polyhedron_mesh` is in the small interface `nimblecas.space_plot.solids`, so that only its users depend on
[`nimblecas.polyhedra`](polyhedra.md).

## Hidden surfaces

A `Plot3` can paint surfaces with two methods, chosen by `HiddenSurfaces` in the options.

With `sorted`, faces and lines are painted from back to front. Where faces cross or cover each other in a ring, a face is cut. The picture is correct for any arrangement and stays a drawing of lines and areas in SVG, PDF and TikZ.

With `buffered`, each pixel sample keeps the nearest surface. Faces are shaded smoothly, and the plot is an image inside the scene. Axes and labels stay as lines and text. The depth buffer takes `samples` samples along a side of a pixel, 1 to 6; default 3. `resolution` is 0.1 to 8 pixels of output per pixel of the page.

Both methods show the same surfaces to within 0.05 pixels in depth for faces and about a pixel for lines drawn on top of a surface they lie on. Text is never hidden.

## What is sampled and what is not

What is drawn is what was sampled. A surface is the net of its sample points. An isosurface is made by marching tetrahedra on a grid; features narrower than the grid can be missed. A value that is not finite, and one that is not positive on a logarithmic axis, is a hole. The automatic range of a function's height leaves out extreme values near poles.

Dots are flat circles when `sorted` and shaded balls when `buffered`. A face seen edge on (under 0.002 square pixels) is left out. A glass face in SVG can show hairlines between neighbours. Labels are never hidden.

## Limits

| Hidden surface | Max pieces |
| :--- | :--- |
| `sorted` | 60000 faces and pieces of lines before cutting |
| `buffered` | 1000000 pieces; smaller plots are faster |

| Constant | Purpose |
| :--- | :--- |
| `kMaxSortedPieces` | 60000 |
| `kMaxBufferedPieces` | 1000000 |
| `kMaxSide` | 401: grid points along a side of a surface |
| `kMaxVolumePoints` | 2200000: of a grid in space |
| `kMaxFaceCorners` | 64: corners of a face |

## Types

| Name | Purpose |
| :--- | :--- |
| `Vec3` | A point in space with fields `x`, `y`, `z` (default 0). Operations: `+`, `-`, `*` by scalar. |
| `Scalar3` | `std::function<double(Vec3)>`: a function from space to a scalar. |
| `VectorField3` | `std::function<Vec3(Vec3)>`: a vector field. |
| `Curve3` | `std::function<Vec3(double)>`: a parametric curve. |
| `Patch3` | `std::function<Vec3(double, double)>`: a parametric surface. |
| `Box3` | A box with fields `lo` and `hi`, `Vec3` values (default -1 to 1 on each axis). |
| `Volume` | A grid of scalar values: `box`, `counts` (at least 2 along each axis), `values` (a vector, `x` running fastest). Methods: `point(i, j, k)` returns the grid point; `at(i, j, k)` returns its value or NaN off the grid; `between(p)` returns the trilinear value or NaN outside the box. |
| `Mesh` | Faces with straight sides: `vertices`, `faces` (each a list of vertex indices, at least 3 each), and optional `values` (one per vertex, for the colour map) and `face_values` (one per face). |
| `Camera` | View direction: `azimuth` (degrees about the vertical axis, 0 from the side of large x, default -60), `elevation` (degrees above the floor, default 30), `roll` (degrees counterclockwise, default 0), `perspective` (false: orthographic, true: perspective, default false), `distance` (of the eye from the centre in half diagonals of the box, 1.2 to 1000, default 4). |
| `Light` | Lighting: `on` (default true), `direction` (towards the lamp, default -0.4, 0.5, 0.8), `ambient` (default 0.42), `diffuse` (default 0.58), `specular` (default 0.12). |
| `HiddenSurfaces` | `sorted` or `buffered`. |
| `Options3` | Page options: `width`, `height` (default 640 by 480), `title`, `x_label`, `y_label`, `z_label` (defaults "x", "y", "z"), `x_scale`, `y_scale`, `z_scale` (`ScaleKind`, default linear), optional `x_min`, `x_max`, `y_min`, `y_max`, `z_min`, `z_max`, `color_min`, `color_max`, `camera`, `light`, optional `proportions` (of the box; none: 1, 1, 0.7), `true_shape` (false: default; true: a unit is equally long on each axis), `axes`, `walls` (the grid on the far sides), `full_box` (the edges in front), `color_bar`, `steady` (one scale for all view directions, for a turning picture), `dark`, `colormap` (default "viridis"), `hidden` (default `sorted`), `samples`, `resolution`. |
| `Look` | Layer appearance: optional `color`, `opacity` (0 for transparent, default 1), optional `mesh` (every n-th line of a surface's net; 0: none; for a mesh or solid 1: borders and sides at over 18 degrees, 2: all sides; default 1 but 0 for level sets, slices and mists), `fill` (default true), `width` (of lines in pixels, default 1.6), `size` (radius of points in pixels, default 3.5), `label` (in the legend), `color_by` (what the colour map shows; default: the height). |
| `Projected` | Where a point projects to on the page: `x`, `y`, `depth` (larger is nearer). |
| `Axis3` | An axis: `x`, `y` or `z`. |
| `AxisSlice` | A plane where one coordinate has a value: `axis` and `at`. |
| `PlaneSlice` | A plane: `normal` . p = `offset`. |
| `PatchSlice` | A parametric surface: `at(u, v)` and the ranges `u0`, `u1`, `v0`, `v1`. |
| `Slice` | A variant of `AxisSlice`, `PlaneSlice` or `PatchSlice`. |
| `StreamOptions` | Options for streamlines: optional `seeds` (points where lines start; default: a grid), `per_side` (of that grid, 1 to 12, default 4), `length` (of a line each way in sides of the box, at most 20, default 1.5), `arrows` (default true). |
| `ContourPlace` | Where to draw contours: `surface` or `floor`. |

## Free functions

| Name | Purpose |
| :--- | :--- |
| `sample_volume(f, box, nx, ny, nz)` | Sample a function on a grid. |
| `sampled_field(box, counts, vectors)` | A field from vectors on a grid, trilinear between them. |
| `mesh_problem(mesh)` | Check whether a mesh can be drawn: nothing on success, `domain_error` for a wrong index, a face with fewer than 3 corners, or a count of values that does not fit; `not_implemented` for more than `kMaxFaceCorners`. |
| `isosurface_mesh(volume, level)` | The surface where the volume equals `level`. |
| `level_lines(mesh, level)` | The lines on the mesh where it crosses `level`. |
| `level_bands(mesh, levels)` | The mesh cut along ascending levels, each face has the band it lies between (or the level itself for the outer bands) as its face value. |
| `cuboid_mesh(lo, hi)` | A box. |
| `ellipsoid_mesh(centre, radii, sides)` | An ellipsoid, `sides` flat sides around (default 32). |
| `sphere_mesh(centre, radius, sides)` | A sphere (default 32 sides). |
| `cylinder_mesh(from, to, radius, sides)` | A cylinder (default 32 sides). |
| `cone_mesh(base, apex, radius, sides)` | A cone (default 32 sides). |
| `torus_mesh(centre, radius, thickness, sides)` | A torus around the vertical axis (default 48 sides). |
| `tube_mesh(line, radius, sides)` | A pipe along 2 to 10000 points (default 24 sides). Closed when the last point is the first. |
| `sector_mesh(centre, inner, outer, from, to, height)` | A pie slice or ring (outer radius - inner radius, angle `from` to `to` in radians, at most a turn). |
| `polyhedron_mesh(solid)` | A `geometry::Polyhedron` as a mesh. |
| `triangulated_mesh(points)` | The Delaunay triangles of 3 to 20000 points as seen from above. Equal places taken once. |
| `centre_slices(box)` | The three planes through the middle of a box. |
| `slice_mesh(slice, box, n)` | The part of a slice inside the box, as an n by n grid (2 to 200). |

## Plot3 methods

| Name | Purpose |
| :--- | :--- |
| `Plot3(options)` | A plot with the given `Options3`. |
| `surface(grid, look)` | A height field from a `Grid`. |
| `surface(f, x0, x1, y0, y1, look, points)` | A height field from a function over a rectangle. |
| `parametric(f, u0, u1, v0, v1, look, nu, nv)` | A parametric surface. |
| `spherical(r, theta0, theta1, phi0, phi1, look, points)` | The distance r(theta, phi) from the origin (theta from the vertical axis, phi around it, radians). |
| `revolution(r, z, t0, t1, angle0, angle1, look, points)` | The curve (r(t), z(t)) turned about the vertical axis. |
| `mesh(mesh, look)` | A mesh, in one colour unless it has values or the look has `color_by`. |
| `plane(normal, offset, box, look)` | The part of a plane inside the box. |
| `complex_surface(f, re0, re1, im0, im1, points)` | The height \|f(z)\| over the complex plane, colour the argument of f(z). |
| `isosurface(volume, levels, look)` | Level sets of a volume. |
| `isosurface(f, box, level, look, cells)` | Level sets of a function (by marching tetrahedra on `cells` cubes a side). |
| `region(inside, box, look, cells)` | The solid of the points inside. |
| `slice_density(f, box, slices, look)` | Density on slices. |
| `slice_contour(f, box, slices, levels, look)` | Contours on slices. No levels: chosen as ticks. |
| `density(volume, opacity)` | A mist, 24 layers of 24 x 24 places across the view, opaque as `opacity` times the value in its range. |
| `voxels(volume, look)` | A block for every finite nonzero value. |
| `contour(grid, levels, place, look)` | Contours of a height field, on it or on the floor. No levels: chosen as ticks. |
| `floor_map(grid)` | The values of a grid as colours on the floor. |
| `vector_field(f, box, n, look)` | Arrows on n cubed places (n from 2 to 20), lengths to each other as the field, colour shows \|f\|. |
| `vectors(at, arrows, look)` | Arrows of given length in true length. |
| `slice_vectors(f, box, slices, n, look)` | Arrows on slices. |
| `streamlines(f, box, options, look)` | Stream lines. |
| `displacement(f, box, scale, n, look)` | The sides of the box moved by `scale` times f, coloured by \|f\|, and the edges of the box. |
| `scatter(points, look)` | Points. |
| `line(points, look)` | A polyline through the points. |
| `curve(f, t0, t1, look, points)` | A parametric curve. |
| `bubbles(points, sizes, look)` | Points whose areas are as `sizes` (at least 0); the largest has radius 1/16 of the page. |
| `stems(points, base, look)` | Lines from `base` to the points. |
| `error_bars(points, errors, look)` | Half-lengths of bars along x, y and z. |
| `arrow(from, to, look)` | A single arrow. |
| `label(at, text)` | A text label. |
| `triangulated(points, look)` | The triangulated points as a surface. |
| `fitted(points, degree, look)` | The polynomial in x and y of total degree 0 to 5 with least squares of distances in z. |
| `ribbons(xs, lines, names)` | A row of curtains. |
| `bars(heights, x_names, y_names, look)` | Bars in a grid: heights[j][i] at x = i + 1, y = j + 1. |
| `histogram(xs, ys, x_bins, y_bins, look)` | A 2D histogram. |
| `smooth_histogram(xs, ys, look, points)` | Density of points by Gaussian kernels. |
| `rectangles(sizes, names)` | Blocks side by side with widths x, depths y and heights z. |
| `pie(values, names, inner)` | Slices with angles as values, outer radius 1 and height 1/2; a ring when inner > 0. |
| `sectors(slices, names)` | Slices with angles as x, radius as y and height as z. |
| `render()` | The `Scene` of the plot, or an error. |
| `to_bitmap(scale)` | Pixels of the plot (always depth buffer) with `scale` pixels to a pixel of the page. |
| `project(p)` | Where the point p projects to on the page, or an error if outside the box. |

All methods that add a layer return the plot, so calls can be chained.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Data of mismatched or no length. A range that is empty. A value beyond 1e300 where one is needed. An index that is no vertex. An unknown colour map. A size that is not positive for a solid, or two ends that are equal. Points on one line in `triangulated_mesh`. An inner radius of a `sector_mesh` that is not below the outer one, or an angle of more than a turn. A point outside the box in `project`. |
| `not_implemented` | Beyond the size limits above. More than 60000 sorted pieces or 1000000 buffered. A grid over 401 points a side. Volume with more than 2200000 points. A face with more than 64 corners. |

## Examples

This example plots a saddle and a plane that crosses it, rendering to SVG:

```cpp
import nimblecas.graphics;

const auto scene = Plot3({.width = 400, .height = 320, .title = "Saddle and plane"})
    .surface([](double x, double y) { return x * x - y * y; }, -1, 1, -1, 1, {}, 9)
    .plane({0.3, 0.2, 1}, 0.1, {}, {.color = {230, 120, 60, 255}})
    .render();
const auto svg = scene.and_then([](const auto& s) { return graphics::to_svg(s); });
```

This example draws three level sets as half-clear surfaces:

```cpp
import nimblecas.plot;

const auto volume = sample_volume([](Vec3 p) { return p.x * p.x + 2 * p.y * p.y + 3 * p.z * p.z; },
                                  {{0, -1, -1}, {1, 1, 1}}, 17, 25, 25)
    .value_or(Volume{});
Look glass;
glass.opacity = 0.5;
const Plot3 plot({.width = 400, .height = 320, .title = "Level sets"});
const auto scene = plot.isosurface(volume, std::array{0.3, 0.8, 1.5}, glass).render();
```

## See also

- [`nimblecas.plot`](plot.md)
- [`nimblecas.graphics`](graphics.md)
- [Documentation hub](../Index.md)
