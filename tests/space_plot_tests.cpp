// Tests for nimblecas.space_plot.
// @author Olumuyiwa Oluwasanmi
//
// Sources of the expected values: projections, volumes, areas and Euler characteristics by hand. The
// golden pictures were rendered to PNG and looked at before they were committed.

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.polyhedra;
import nimblecas.render_checks;
import nimblecas.space_plot;
import nimblecas.space_plot.solids;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::space_plot;
using nimblecas::graphics::Color;
using nimblecas::graphics::Scene;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr double kPi = std::numbers::pi;

const std::filesystem::path g_golden =
    std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";

auto page(std::string title) -> Options3 {
    Options3 o;
    o.width = 400;
    o.height = 320;
    o.title = std::move(title);
    return o;
}

auto look(std::string label) -> Look {
    Look l;
    l.label = std::move(label);
    return l;
}
auto painted(Color c, double opacity = 1.0) -> Look {
    Look l;
    l.color = c;
    l.opacity = opacity;
    return l;
}

auto noise(int i) -> double {
    const double v = std::sin(i * 12.9898) * 43758.5453;
    return v - std::floor(v);
}

auto length_of(Vec3 p) -> double { return std::hypot(p.x, p.y, p.z); }

// Three planks, each above one neighbour and below the other.
auto planks() -> Mesh {
    Mesh out;
    for (int k = 0; k < 3; ++k) {
        const double a = 2.0 * kPi * k / 3.0;
        const Vec3 way{std::cos(a), std::sin(a), 0.0};
        const Vec3 side{-std::sin(a), std::cos(a), 0.0};
        const Vec3 middle = side * 0.45;
        const std::size_t first = out.vertices.size();
        for (const auto& [u, v] : {std::pair{-1.0, -0.2}, std::pair{1.0, -0.2}, std::pair{1.0, 0.2}, std::pair{-1.0, 0.2}}) {
            out.vertices.push_back(middle + way * u + side * v + Vec3{0.0, 0.0, 0.25 * u});
        }
        out.faces.push_back({first, first + 1, first + 2, first + 3});
        out.face_values.push_back(k);
    }
    return out;
}

using Gallery = std::vector<std::pair<std::string, Plot3>>;

auto surfaces() -> Gallery {
    const plot::Field hills = [](double x, double y) { return std::exp(-(x * x + y * y) / 3.0) + 0.3 * std::sin(x * y); };
    Gallery out;
    out.emplace_back("height field", Plot3(page("height field")).surface(hills, -3, 3, -3, 3));
    out.emplace_back("crossing", Plot3(page("two surfaces that cross"))
                                     .surface([](double x, double y) { return x * x - y * y; }, -1, 1, -1, 1, {}, 17)
                                     .plane({0.3, 0.2, 1.0}, 0.1, {}, painted({230, 120, 60, 255})));
    Look wire;
    wire.fill = false;
    out.emplace_back("wire", Plot3(page("net, what is behind hidden")).surface(hills, -3, 3, -3, 3, wire, 25));
    Look clear;
    clear.opacity = 0.0;
    out.emplace_back("clear", Plot3(page("net, seen through")).surface(hills, -3, 3, -3, 3, clear, 25));
    auto o = page("pole, contours on and below");
    o.colormap = "plasma";
    const auto grid = plot::sample_grid([](double x, double y) { return 1.0 / (x * x + y * y + 0.02); }, -2, 2, -2, 2, 41, 41)
                          .value_or(plot::Grid{});
    out.emplace_back("pole", Plot3(o).surface(grid, {.mesh = 0, .label = {}, .color_by = {}})
                                 .contour(grid, {1, 2, 4, 8}, ContourPlace::surface, painted({255, 255, 255, 255}))
                                 .contour(grid, {0.5, 1, 2, 4, 8}, ContourPlace::floor));
    auto close = page("Moebius strip, in perspective");
    close.camera = {-40, 35, 0, true, 2.5};
    close.true_shape = true;
    out.emplace_back("moebius", Plot3(close).parametric(
                                    [](double u, double v) {
                                        const double r = 1.0 + v * std::cos(u / 2);
                                        return Vec3{r * std::cos(u), r * std::sin(u), v * std::sin(u / 2)};
                                    },
                                    0, 2 * kPi, -0.4, 0.4, {}, 61, 9));
    auto round = page("spherical harmonic");
    round.true_shape = true;
    round.colormap = "rdbu";
    out.emplace_back("spherical", Plot3(round).spherical(
                                      [](double theta, double phi) {
                                          return std::abs(std::sin(theta) * std::sin(theta) * std::cos(2 * phi));
                                      },
                                      0, kPi, 0, 2 * kPi, {.mesh = 2, .label = {}, .color_by = {}}, 61));
    auto vase = page("surface of revolution");
    out.emplace_back("revolution", Plot3(vase).revolution([](double t) { return 1.0 + 0.4 * std::sin(2 * t); },
                                                          [](double t) { return t; }, 0, 5, 0, 1.5 * kPi));
    return out;
}

auto level_sets() -> Gallery {
    const Scalar3 torus = [](Vec3 p) {
        const double ring = std::sqrt(p.x * p.x + p.y * p.y) - 0.65;
        return ring * ring + p.z * p.z - 0.09;
    };
    const Scalar3 wave = [](Vec3 p) { return std::sin(3 * p.x) * std::cos(2 * p.y) + p.z * p.z; };
    Gallery out;
    auto o = page("isosurface: a torus");
    o.true_shape = true;
    o.camera.elevation = 45;
    out.emplace_back("isosurface", Plot3(o).isosurface(torus, {}, 0.0, {}, 28));
    const auto volume = sample_volume([](Vec3 p) { return p.x * p.x + 2 * p.y * p.y + 3 * p.z * p.z; },
                                      {{0, -1, -1}, {1, 1, 1}}, 17, 25, 25)
                            .value_or(Volume{});
    Look glass;
    glass.opacity = 0.5;
    out.emplace_back("levels", Plot3(page("level sets, half clear")).isosurface(volume, std::array{0.3, 0.8, 1.5}, glass));
    out.emplace_back("region", Plot3(page("region: ball without an octant"))
                                   .region([](Vec3 p) {
                                       return length_of(p) < 1.0 && !(p.x > 0 && p.y < 0 && p.z > 0);
                                   }, {{-1.1, -1.1, -1.1}, {1.1, 1.1, 1.1}}, {}, 30));
    out.emplace_back("slices", Plot3(page("density on slices")).slice_density(wave, {}, centre_slices({})));
    out.emplace_back("slice contours",
                     Plot3(page("contours on a plane and a ball"))
                         .slice_contour(wave, {},
                                        {PlaneSlice{{1, 1, 1}, 0.0},
                                         PatchSlice{[](double u, double v) {
                                                        return Vec3{0.45 * std::sin(v) * std::cos(u) + 0.3,
                                                                    0.45 * std::sin(v) * std::sin(u) - 0.3,
                                                                    0.45 * std::cos(v) + 0.2};
                                                    },
                                                    0, 2 * kPi, 0, kPi}}));
    const auto cloud = sample_volume([](Vec3 p) { return std::exp(-6 * (p.x * p.x + p.y * p.y + (p.z - 0.3 * p.x) * p.z)); }, {},
                                     25, 25, 25)
                           .value_or(Volume{});
    out.emplace_back("mist", Plot3(page("density as a mist")).density(cloud, 0.2));
    Volume blocks{{{0, 0, 0}, {5, 5, 5}}, {5, 5, 5}, {}};
    for (int i = 0; i < 125; ++i) {
        const int x = i % 5;
        const int y = i / 5 % 5;
        const int z = i / 25;
        blocks.values.push_back(x + y + z < 6 && (x * y * z) % 2 == 0 ? x + y + z + 1.0 : 0.0);
    }
    out.emplace_back("voxels", Plot3(page("array of blocks")).voxels(blocks));
    return out;
}

auto fields() -> Gallery {
    const VectorField3 swirl = [](Vec3 p) { return Vec3{-p.y, p.x, 0.4 + 0.3 * p.z}; };
    Gallery out;
    out.emplace_back("arrows", Plot3(page("vector field")).vector_field(swirl, {}, 6));
    out.emplace_back("slice arrows", Plot3(page("vectors on slices"))
                                         .slice_vectors(swirl, {}, {AxisSlice{Axis3::z, -0.5}, AxisSlice{Axis3::z, 0.5}}, 9)
                                         .plane({0, 0, 1}, -0.5, {}, painted({120, 160, 220, 255}, 0.4)));
    out.emplace_back("streams", Plot3(page("stream lines")).streamlines(swirl, {}));
    out.emplace_back("displacement", Plot3(page("displacement")).displacement(
                                         [](Vec3 p) { return Vec3{0.3 * p.z * p.z, 0.2 * p.x * p.z, 0.15 * p.x}; }, {}));
    out.emplace_back("lorenz", [] {
        std::vector<Vec3> path{{1, 1, 1}};
        for (int i = 0; i < 4000; ++i) {
            const Vec3 p = path.back();
            path.push_back(p + Vec3{10 * (p.y - p.x), p.x * (28 - p.z) - p.y, p.x * p.y - 8.0 / 3.0 * p.z} * 0.008);
        }
        Look l;
        l.width = 0.8;
        l.color_by = [](Vec3 p) { return p.z; };
        return Plot3(page("a trajectory")).line(path, l);
    }());
    return out;
}

auto data() -> Gallery {
    std::vector<Vec3> points;
    std::vector<double> xs;
    std::vector<double> ys;
    for (int i = 0; i < 160; ++i) {
        const double x = 4 * noise(i) - 2;
        const double y = 4 * noise(i + 1000) - 2;
        points.push_back({x, y, 0.5 * x - 0.3 * y + 0.2 * x * y + noise(i + 2000) - 0.5});
        xs.push_back(noise(i) + noise(i + 300) + noise(i + 600));
        ys.push_back(noise(i + 900) + 0.5 * noise(i + 300));
    }
    const std::vector<Vec3> few(points.begin(), points.begin() + 14);
    Gallery out;
    out.emplace_back("scatter", Plot3(page("points and their least squares"))
                                    .fitted(points, 2, painted({90, 160, 220, 255}, 0.75))
                                    .scatter(points, look("points")));
    std::vector<double> sizes;
    std::vector<Vec3> spread;
    for (int i = 0; i < 14; ++i) {
        sizes.push_back(i + 1.0);
        spread.push_back({0.1 + 0.02 * i, 0.15, 0.3});
    }
    out.emplace_back("bubbles", Plot3(page("bubbles")).bubbles(few, sizes, painted({0, 114, 178, 255})));
    out.emplace_back("stems", Plot3(page("stems and error bars")).stems(few, -2.0, look("stems")).error_bars(
                                  std::vector<Vec3>(points.begin() + 20, points.begin() + 34), spread, look("measured")));
    out.emplace_back("triangulated", Plot3(page("scattered data, triangulated")).triangulated(points));
    std::vector<double> days;
    std::vector<std::vector<double>> lines(4);
    for (int i = 0; i <= 40; ++i) {
        days.push_back(i);
        for (int k = 0; k < 4; ++k) {
            lines.at(static_cast<std::size_t>(k)).push_back(2 + std::sin(0.3 * i + k) + 0.3 * k);
        }
    }
    out.emplace_back("ribbons", Plot3(page("lines with their areas")).ribbons(days, lines, {"a", "b", "c", "d"}));
    out.emplace_back("histogram", Plot3(page("histogram")).histogram(xs, ys, 9, 9));
    out.emplace_back("smooth", Plot3(page("smooth histogram")).smooth_histogram(xs, ys));
    return out;
}

auto charts() -> Gallery {
    Gallery out;
    out.emplace_back("bars", Plot3(page("bars")).bars({{3, 5, 2, 4}, {4, 6, 5, 2}, {1, -2, 3, 6}}, {"north", "east", "south", "west"},
                                                      {"2023", "2024", "2025"}));
    auto plain = page("pie");
    plain.axes = false;
    plain.true_shape = true;
    const std::vector<std::string> names{"rent", "food", "travel", "books"};
    out.emplace_back("pie", Plot3(plain).pie({40, 25, 20, 15}, names));
    plain.title = "ring";
    out.emplace_back("ring", Plot3(plain).pie({40, 25, 20, 15}, names, 0.55));
    auto sector = page("sectors: angle, radius, height");
    out.emplace_back("sectors", Plot3(sector).sectors({{3, 1, 1}, {2, 1.4, 0.6}, {4, 0.8, 1.5}, {1, 1.2, 1}}, names));
    out.emplace_back("rectangles", Plot3(page("rectangles")).rectangles({{1, 2, 3}, {2, 1, 2}, {0.5, 3, 4}}, {"a", "b", "c"}));
    auto phase = page("|(z^2-1)/(z^2+1)|, colour the argument");
    out.emplace_back("complex", Plot3(phase).complex_surface(
                                    [](std::complex<double> z) { return (z * z - 1.0) / (z * z + 1.0); }, -2, 2, -2, 2));
    return out;
}

auto solids() -> Gallery {
    const auto or_empty = [](Result<Mesh> m) { return std::move(m).value_or(Mesh{}); };
    Gallery out;
    auto o = page("solids of the geometry modules");
    o.true_shape = true;
    Plot3 scene(o);
    double x = 0.0;
    for (const auto kind : {geometry::UniformSolid::icosahedron, geometry::UniformSolid::truncated_icosahedron,
                            geometry::UniformSolid::cuboctahedron}) {
        const auto solid = geometry::uniform_solid(kind);
        Mesh mesh = solid ? or_empty(polyhedron_mesh(*solid)) : Mesh{};
        double most = 0.0;
        for (const Vec3& v : mesh.vertices) {
            most = std::max(most, length_of(v));
        }
        for (Vec3& v : mesh.vertices) {
            v = v * (1.0 / most) + Vec3{x, 0, 0};
        }
        scene.mesh(mesh);
        x += 2.1;
    }
    out.emplace_back("polyhedra", scene);
    auto round = page("round solids, an arrow and a name");
    round.true_shape = true;
    out.emplace_back("round", Plot3(round)
                                  .mesh(or_empty(sphere_mesh({0, 0, 0.5}, 0.5)))
                                  .mesh(or_empty(cylinder_mesh({1.5, 0, 0}, {1.5, 0, 1}, 0.4)))
                                  .mesh(or_empty(cone_mesh({0, 1.5, 0}, {0, 1.5, 1}, 0.5)))
                                  .mesh(or_empty(torus_mesh({1.5, 1.5, 0.3}, 0.45, 0.2)))
                                  .arrow({0, 0, 1.1}, {1.5, 1.5, 1.2})
                                  .label({1.5, 1.5, 1.3}, "from here to there"));
    std::vector<Vec3> trefoil;
    for (int i = 0; i <= 160; ++i) {
        const double t = i == 160 ? 0.0 : 2 * kPi * i / 160;
        trefoil.push_back({std::sin(t) + 2 * std::sin(2 * t), std::cos(t) - 2 * std::cos(2 * t), -std::sin(3 * t)});
    }
    auto knot = page("a tube along a knot");
    knot.true_shape = true;
    knot.camera.elevation = 60;
    Look by_height;
    by_height.color_by = [](Vec3 p) { return p.z; };
    out.emplace_back("knot", Plot3(knot).mesh(or_empty(tube_mesh(trefoil, 0.35, 14)), by_height));
    auto above = page("planks that cover each other in a ring");
    above.camera.elevation = 65;
    above.proportions = Vec3{1, 1, 0.5};
    out.emplace_back("ring of planks", Plot3(above).mesh(planks()));
    return out;
}

// The same pictures with the depth buffer, on a dark page.
auto buffered() -> Gallery {
    const auto deep = [](std::string title) {
        Options3 o = page(std::move(title));
        o.hidden = HiddenSurfaces::buffered;
        o.dark = true;
        return o;
    };
    Look bare;
    bare.mesh = 0;
    Look glass = painted({230, 120, 60, 255}, 0.45);
    const plot::Field saddle = [](double x, double y) { return x * x - y * y; };
    Gallery out;
    out.emplace_back("smooth and glass",
                     Plot3(deep("a surface and a pane")).surface(saddle, -1, 1, -1, 1, bare).plane({0.3, 0.2, 1}, 0.1, {}, glass));
    out.emplace_back("net", Plot3(deep("with its net")).surface(saddle, -1, 1, -1, 1, {}, 21));
    auto o = deep("torus, streams and bubbles");
    o.camera.perspective = true;
    out.emplace_back("mixed", Plot3(o)
                                  .mesh(torus_mesh({0, 0, 0}, 0.6, 0.2).value_or(Mesh{}), painted({86, 180, 233, 255}))
                                  .streamlines([](Vec3 p) { return Vec3{-p.y, p.x, 0.2}; }, {})
                                  .bubbles({{0, 0, 0}, {0.8, 0.8, 0.8}, {-0.8, 0.8, -0.5}}, {3, 1, 2}));
    auto planked = deep("a ring of planks");
    planked.camera.elevation = 65;
    out.emplace_back("planks", Plot3(planked).mesh(planks()));
    return out;
}

// --- Known answers -----------------------------------------------------------------------------------

struct Shape {
    double volume{0.0};  // by the divergence theorem, for faces that turn the same way
    double area{0.0};
    std::int64_t euler{0};
    bool closed{true};  // each side belongs to two faces
};

auto measure(const Mesh& m) -> Shape {
    Shape out;
    std::map<std::pair<std::size_t, std::size_t>, int> sides;
    std::set<std::size_t> used;
    for (const auto& face : m.faces) {
        const Vec3 a = m.vertices.at(face.front());
        for (std::size_t k = 1; k + 1 < face.size(); ++k) {
            const Vec3 b = m.vertices.at(face.at(k));
            const Vec3 c = m.vertices.at(face.at(k + 1));
            const Vec3 u = b - a;
            const Vec3 v = c - a;
            const Vec3 n{u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x};
            out.area += 0.5 * length_of(n);
            out.volume += (a.x * n.x + a.y * n.y + a.z * n.z) / 6.0;
        }
        for (std::size_t k = 0; k < face.size(); ++k) {
            const std::size_t p = face.at(k);
            const std::size_t q = face.at((k + 1) % face.size());
            ++sides[{std::min(p, q), std::max(p, q)}];
            used.insert(p);
        }
    }
    out.closed = std::ranges::all_of(sides, [](const auto& s) { return s.second == 2; });
    out.euler = std::ssize(used) - std::ssize(sides) + std::ssize(m.faces);
    return out;
}

auto near(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance; }

// The colour of the last filled shape that covers a place of the page.
auto color_at(const Scene& scene, double x, double y) -> std::optional<Color> {
    std::optional<Color> out;
    for (const auto& element : scene.elements) {
        const auto polygon = get_ref<graphics::Polygon>(element.shape);
        if (!polygon || !polygon->get().style.fill || !polygon->get().closed) {
            continue;
        }
        const auto& points = polygon->get().points;
        bool in = false;
        graphics::Point before = points.back();
        for (const auto& p : points) {
            if ((p.y > y) != (before.y > y) && x < before.x + (p.x - before.x) * (y - before.y) / (p.y - before.y)) {
                in = !in;
            }
            before = p;
        }
        if (in) {
            out = polygon->get().style.fill;
        }
    }
    return out;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.space_plot")
        .test("projection",
              [](TestContext& t) {
                  // From the side of large x at eye level: y goes to the right, z up, x to the viewer.
                  Options3 o = page("");
                  o.axes = false;
                  o.true_shape = true;
                  o.camera = {.azimuth = 0, .elevation = 0};
                  const std::vector<Vec3> cube{{-1, -1, -1}, {1, 1, 1}};
                  const auto plot = Plot3(o).scatter(cube, painted({0, 0, 0, 255}));
                  const auto at = [&](Vec3 p) { return plot.project(p).value_or(Projected{}); };
                  t.expect(near(at({0, 0, 0}).x, 200, 1e-9) && near(at({0, 0, 0}).y, 160, 1e-9), "the centre");
                  const double unit = at({0, 1, 0}).x - 200;
                  t.expect(unit > 100 && near(at({0, 0, 1}).y, 160 - unit, 1e-9) && near(at({1, 0, 0}).x, 200, 1e-9), "axes");
                  t.expect(near(at({1, 0, 0}).depth, unit, 1e-9) && near(at({-1, 0, 0}).depth, -unit, 1e-9), "depth");
                  t.expect(plot.project({2, 0, 0}) == std::unexpected(MathError::domain_error), "outside");
                  // In perspective from 4 half diagonals = 4 sqrt 3: a side at x = 1 is larger than at x = -1 by
                  // (4 sqrt 3 + 1) / (4 sqrt 3 - 1).
                  o.camera.perspective = true;
                  const auto deep = Plot3(o).scatter(cube, painted({0, 0, 0, 255}));
                  const auto width = [&](double x) {
                      return deep.project({x, 1, 0}).value_or(Projected{}).x - deep.project({x, -1, 0}).value_or(Projected{}).x;
                  };
                  const double d = 4 * std::sqrt(3.0);
                  t.expect(near(width(1) / width(-1), (d + 1) / (d - 1), 1e-9), "perspective");
              })
        .test("isosurfaces_are_closed",
              [](TestContext& t) {
                  const auto ball = sample_volume([](Vec3 p) { return 0.64 - p.x * p.x - p.y * p.y - p.z * p.z; }, {}, 41, 41, 41)
                                        .and_then([](const Volume& v) { return isosurface_mesh(v, 0.0); })
                                        .value_or(Mesh{});
                  const Shape b = measure(ball);
                  t.expect(b.closed && b.euler == 2, "a sphere");
                  t.expect(near(b.area, 4 * kPi * 0.64, 0.02 * b.area), "its area");
                  double worst = 0.0;
                  for (const Vec3& v : ball.vertices) {
                      worst = std::max(worst, std::abs(length_of(v) - 0.8));
                  }
                  // A chord of a cell's diagonal h sqrt 3 is off the sphere by at most 3 h^2 / (8 r).
                  t.expect(worst < 3 * 0.05 * 0.05 / (8 * 0.8) * 1.01, "its vertices");
                  const auto ring = sample_volume(
                                        [](Vec3 p) {
                                            const double r = std::hypot(p.x, p.y) - 0.6;
                                            return 0.0625 - r * r - p.z * p.z;
                                        },
                                        {}, 31, 31, 31)
                                        .and_then([](const Volume& v) { return isosurface_mesh(v, 0.0); })
                                        .value_or(Mesh{});
                  t.expect(measure(ring).closed && measure(ring).euler == 0, "a torus");
              })
        .test("solids",
              [](TestContext& t) {
                  const Shape box = measure(cuboid_mesh({0, 0, 0}, {1, 2, 3}).value_or(Mesh{}));
                  t.expect(box.closed && box.euler == 2 && near(box.volume, 6, 1e-12) && near(box.area, 22, 1e-12), "cuboid");
                  const Shape ball = measure(sphere_mesh({1, 2, 3}, 2, 200).value_or(Mesh{}));
                  t.expect(ball.closed && ball.euler == 2 && near(ball.area, 16 * kPi, 0.01 * ball.area), "sphere");
                  // A prism over a regular 12-gon of radius 1 has the area 3 at each end.
                  const Shape drum = measure(cylinder_mesh({0, 0, 0}, {0, 0, 2}, 1, 12).value_or(Mesh{}));
                  t.expect(drum.closed && near(drum.area, 6 + 2 * 24 * std::sin(kPi / 12), 1e-12), "cylinder");
                  const Shape cone = measure(cone_mesh({0, 0, 0}, {0, 0, 1}, 1, 200).value_or(Mesh{}));
                  t.expect(cone.closed && cone.euler == 2 && near(cone.area, kPi * (1 + std::sqrt(2.0)), 0.01), "cone");
                  const Shape torus = measure(torus_mesh({}, 2, 0.5, 200).value_or(Mesh{}));
                  t.expect(torus.closed && torus.euler == 0 && near(torus.area, 4 * kPi * kPi, 0.04), "torus");
                  std::vector<Vec3> circle;
                  for (int i = 0; i <= 90; ++i) {
                      circle.push_back({std::cos(2 * kPi * (i % 90) / 90), std::sin(2 * kPi * (i % 90) / 90), 0});
                  }
                  const Shape tube = measure(tube_mesh(circle, 0.1).value_or(Mesh{}));
                  t.expect(tube.closed && tube.euler == 0 && near(tube.area, 0.4 * kPi * kPi, 0.02), "closed tube");
                  const Shape half = measure(sector_mesh({}, 0.5, 1, 0, kPi, 2).value_or(Mesh{}));
                  t.expect(half.closed && half.euler == 2 && near(half.area, 0.75 * kPi + 3 * kPi + 2, 0.03), "half a ring");
                  const auto cube = geometry::uniform_solid(geometry::UniformSolid::cube).and_then(polyhedron_mesh);
                  t.expect(cube && measure(*cube).closed && cube->faces.size() == 6, "polyhedron");
              })
        .test("levels_on_a_mesh",
              [](TestContext& t) {
                  // The value is x on the unit square: the level 1/4 is one line of length 1, the band below it
                  // has an area of 1/4.
                  const Mesh square{{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}}, {{0, 1, 2, 3}}, {0, 1, 1, 0}, {}};
                  double sum = 0.0;
                  for (const auto& [a, b] : level_lines(square, 0.25).value_or(std::vector<std::array<Vec3, 2>>{})) {
                      t.expect(near(a.x, 0.25, 1e-12) && near(b.x, 0.25, 1e-12), "on the level");
                      sum += length_of(b - a);
                  }
                  t.expect(near(sum, 1.0, 1e-12), "its length");
                  const auto bands = level_bands(square, std::array{0.25, 0.75}).value_or(Mesh{});
                  std::map<double, double> areas;
                  for (std::size_t i = 0; i < bands.faces.size(); ++i) {
                      areas[bands.face_values.at(i)] += measure({bands.vertices, {bands.faces.at(i)}, {}, {}}).area;
                  }
                  t.expect(areas.size() == 3 && near(areas[0.25], 0.25, 1e-12) && near(areas[0.5], 0.5, 1e-12) &&
                               near(areas[0.75], 0.25, 1e-12),
                           "bands");
              })
        .test("data_in_space",
              [](TestContext& t) {
                  const auto v = sample_volume([](Vec3 p) { return p.x + 2 * p.y - 3 * p.z; }, {}, 3, 4, 5).value_or(Volume{});
                  t.expect(near(v.between({0.3, -0.2, 0.7}), 0.3 - 0.4 - 2.1, 1e-12), "trilinear");
                  t.expect(std::isnan(v.between({1.1, 0, 0})) && std::isnan(v.at(3, 0, 0)), "outside");
                  std::vector<Vec3> arrows;
                  for (int i = 0; i < 8; ++i) {
                      arrows.push_back({i % 2 * 1.0, i / 2 % 2 * 1.0, i / 4 * 1.0});
                  }
                  const auto field = sampled_field({{0, 0, 0}, {1, 1, 1}}, {2, 2, 2}, arrows);
                  const Vec3 mid = field.transform([](const VectorField3& f) { return f({0.25, 0.5, 0.75}); }).value_or(Vec3{});
                  t.expect(near(mid.x, 0.25, 1e-12) && near(mid.y, 0.5, 1e-12) && near(mid.z, 0.75, 1e-12), "field");
                  const std::vector<Vec3> dice{{0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}, {0.5, 0.5, 2}, {0, 0, 5}};
                  const auto net = triangulated_mesh(dice).value_or(Mesh{});
                  t.expect(net.vertices.size() == 5 && net.faces.size() == 4, "four triangles about the middle");
                  t.expect(slice_mesh(PlaneSlice{{1, 1, 1}, 0.0}, {}, 60).transform([](const Mesh& m) { return near(measure(m).area, 3 * std::sqrt(3.0), 1e-9); })
                               .value_or(false),
                           "the plane x + y + z = 0 cuts the cube in a hexagon of side sqrt 2");
                  t.expect(slice_mesh(PlaneSlice{{0, 0, 1}, 7.0}, {}).value_or(Mesh{{}, {{0}}, {}, {}}).faces.empty(), "beside");
              })
        .test("near_faces_cover_far_ones",
              [](TestContext& t) {
                  // Three planks each above one neighbour and below the other, seen from straight above. Plank k
                  // rises along its way, so where two cross the one that is further along its way is higher.
                  Options3 o = page("");
                  o.axes = false;
                  o.light.on = false;
                  o.color_bar = false;
                  o.camera = {.azimuth = -90, .elevation = 90};
                  o.samples = 1;
                  const Plot3 plot = Plot3(o).mesh(planks());
                  const auto scene = plot.render();
                  const auto bitmap = plot.to_bitmap(1.0);
                  t.expect(scene && bitmap, "drawn");
                  if (!scene || !bitmap) {
                      return;
                  }
                  for (int k = 0; k < 3; ++k) {
                      const double a = 2 * kPi * k / 3;
                      const double b = 2 * kPi * (k + 1) / 3;
                      // Where the middle lines u way + 0.45 side of planks k and k + 1 meet.
                      const double turn = std::sin(b - a);
                      const double u = -0.45 * (1 - std::cos(b - a)) / turn;
                      const Vec3 place{u * std::cos(a) - 0.45 * std::sin(a), u * std::sin(a) + 0.45 * std::cos(a), 0.0};
                      const auto at = plot.project(place).value_or(Projected{});
                      // u < 0 on plank k and -u on the next one, which is therefore on top.
                      // The map of a plot has 256 colours.
                      const auto expected = plot::colormap("viridis", std::ceil((k + 1) % 3 / 2.0 * 255.0) / 255.0);
                      t.expect(u < 0 &&expected && color_at(*scene, at.x, at.y) == *expected, "sorted");
                      const auto pixel = static_cast<std::size_t>(at.y) * bitmap->width + static_cast<std::size_t>(at.x);
                      t.expect(expected && bitmap->pixels.at(pixel) == *expected, "buffered");
                  }
              })
        .test("what_cannot_be_drawn_is_refused",
              [](TestContext& t) {
                  const auto domain = [](const Plot3& p) { return p.render() == std::unexpected(MathError::domain_error); };
                  const auto beyond = [](const Plot3& p) { return p.render() == std::unexpected(MathError::not_implemented); };
                  t.expect(Plot3().render().has_value(), "an empty box is its axes");
                  t.expect(domain(Plot3().scatter({})), "no points");
                  t.expect(domain(Plot3().bars({{1, 2}, {3}})), "rows of two lengths");
                  t.expect(domain(Plot3().mesh({{{0, 0, 0}}, {{0, 1, 2}}, {}, {}})), "an index that is no vertex");
                  t.expect(domain(Plot3().surface([](double, double) { return 0.0; }, 1, 1, 0, 1)), "an empty range");
                  t.expect(domain(Plot3().pie({1, -1})), "a negative slice");
                  t.expect(beyond(Plot3().surface([](double x, double) { return x; }, 0, 1, 0, 1, {}, 402)), "too fine a net");
                  t.expect(beyond(Plot3().surface([](double x, double) { return x; }, 0, 1, 0, 1, {}, 300)), "too many faces to sort");
                  Options3 inside;
                  inside.camera.perspective = true;
                  inside.camera.distance = 1.0;
                  t.expect(domain(Plot3(inside)), "an eye in the box");
                  t.expect(!cuboid_mesh({0, 0, 0}, {1, 1, 0}) && !sphere_mesh({}, -1) && !tube_mesh(std::array{Vec3{}, Vec3{}}, 1), "solids");
              })
        .test("other_formats",
              [](TestContext& t) {
                  const auto scene = Plot3(page("saddle"))
                                         .surface([](double x, double y) { return x * x - y * y; }, -1, 1, -1, 1, {}, 9)
                                         .plane({0, 0, 1}, 0, {}, painted({230, 120, 60, 255}))
                                         .render();
                  t.expect(scene.has_value(), "renders");
                  if (!scene) {
                      return;
                  }
                  const auto check = [&](const std::string& name, const Result<std::string>& bytes, const checks::Problem& wrong) {
                      const auto problem = !bytes ? checks::Problem{"no output"}
                                           : wrong ? wrong
                                                   : checks::golden_problem(g_golden.string(), name, *bytes);
                      t.expect(!problem, problem.value_or(""));
                  };
                  const auto svg = graphics::to_svg(*scene);
                  check("space_plot.svg", svg, checks::xml_problem(svg.value_or("")));
                  const auto pdf = graphics::to_pdf(*scene);
                  check("space_plot.pdf", pdf, checks::pdf_problem(pdf.value_or("")));
                  const auto tikz = graphics::to_tikz(*scene);
                  check("space_plot.tikz", tikz, checks::tikz_problem(tikz.value_or("")));
              })
        .test("golden_pictures",
              [](TestContext& t) {
                  int sheet_number = 0;
                  for (const Gallery& gallery : {surfaces(), level_sets(), fields(), data(), charts(), solids(), buffered()}) {
                      std::vector<Scene> all;
                      for (const auto& [name, plot] : gallery) {
                          const auto scene = plot.render();
                          t.expect(scene.has_value(), name + " renders");
                          if (scene) {
                              const auto svg = graphics::to_svg(*scene);
                              t.expect(svg && !checks::xml_problem(*svg), name + " is well formed");
                              all.push_back(*scene);
                          }
                      }
                      const auto sheet = plot::plot_grid(all, 2);
                      const auto png = sheet ? graphics::to_png(*sheet) : make_error<std::string>(MathError::domain_error);
                      t.expect(png && !checks::png_problem(*png), "sheet is a sound PNG");
                      if (png) {
                          const auto problem = checks::golden_problem(g_golden.string(), std::format("space_plot_{}.png", sheet_number), *png);
                          t.expect(!problem, problem.value_or(""));
                      }
                      ++sheet_number;
                  }
              })
        .run();
}
