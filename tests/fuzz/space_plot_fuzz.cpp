// Fuzz tests for nimblecas.space_plot (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The main law: whatever flat faces there are and wherever the eye is, both painters show at each place
// of the page the face that is nearest there, which is computed here from the projected corners alone.
// Level sets are closed, bands fill their mesh, and a plot of any data is refused or sound.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.render_checks;
import nimblecas.polyhedra;
import nimblecas.space_plot;
import nimblecas.space_plot.solids;

using namespace nimblecas;
using namespace nimblecas::space_plot;
using nimblecas::graphics::Color;
using nimblecas::graphics::Scene;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto size_of(Vec3 p) -> double { return std::hypot(p.x, p.y, p.z); }
auto across(Vec3 a, Vec3 b) -> Vec3 { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }

auto number(fuzz::Source& s, double spread) -> double {
    switch (s.below(60)) {
        case 0: return std::numeric_limits<double>::quiet_NaN();
        case 1: return s.chance(0.5) ? std::numeric_limits<double>::infinity() : -1e300;
        case 2: return std::array{0.0, -0.0, 1e300, 1e-300, 1.0, -1.0}.at(s.below(6));
        default: return (s.unit() - 0.5) * spread;
    }
}
auto spread_of(fuzz::Source& s) -> double {
    return std::array{2.0, 2.0, 2.0, 10.0, 1e-9, 1e12, 1e-200, 1e250}.at(s.below(8));
}
auto point(fuzz::Source& s, double spread) -> Vec3 {
    const double x = number(s, spread);
    const double y = number(s, spread);
    return {x, y, number(s, spread)};
}
auto points(fuzz::Source& s, std::size_t count) -> std::vector<Vec3> {
    const double spread = spread_of(s);
    std::vector<Vec3> out(count);
    std::ranges::generate(out, [&] { return point(s, spread); });
    return out;
}
auto numbers(fuzz::Source& s, std::size_t count) -> std::vector<double> {
    const double spread = spread_of(s);
    std::vector<double> out(count);
    std::ranges::generate(out, [&] { return number(s, spread); });
    return out;
}
auto words(fuzz::Source& s) -> std::string {
    constexpr std::array<std::string_view, 6> pieces{"word ", "<", "&", "\xce\xb1", "\xff", "WWWWWWWWWW"};
    std::string out;
    const std::size_t count = s.below(4);
    for (std::size_t i = 0; i < count; ++i) {
        out += pieces.at(s.below(6));
    }
    return out;
}

auto camera(fuzz::Source& s) -> Camera {
    Camera c;
    // Often along an axis, where sides of the box are seen edge on.
    c.azimuth = s.chance(0.2) ? 90.0 * static_cast<double>(s.below(4)) : (s.unit() - 0.5) * 720.0;
    c.elevation = s.chance(0.2) ? 90.0 * (static_cast<double>(s.below(3)) - 1.0) : (s.unit() - 0.5) * 180.0;
    c.roll = s.chance(0.7) ? 0.0 : s.unit() * 360.0;
    c.perspective = s.chance(0.5);
    c.distance = 1.3 + s.unit() * 5.0;
    return c;
}

// --- Hidden surfaces -----------------------------------------------------------------------------------

struct Shown {
    std::vector<Projected> corners;
    Color color;
};

// The depth of a flat face at a place of the page, or nothing beside it. `rim` is set for a place so near
// to a side that rounding decides.
auto depth_of(const Shown& f, double x, double y, bool& rim) -> std::optional<double> {
    bool in = false;
    Projected before = f.corners.back();
    for (const Projected& p : f.corners) {
        const double dx = p.x - before.x;
        const double dy = p.y - before.y;
        const double t = std::clamp(((x - before.x) * dx + (y - before.y) * dy) / std::max(dx * dx + dy * dy, 1e-12), 0.0, 1.0);
        rim = rim || std::hypot(before.x + t * dx - x, before.y + t * dy - y) < 0.8;
        if ((p.y > y) != (before.y > y) && x < before.x + dx * (y - before.y) / dy) {
            in = !in;
        }
        before = p;
    }
    if (!in) {
        return std::nullopt;
    }
    // The plane through the largest triangle of corners.
    double largest = 0.0;
    double depth = 0.0;
    const Projected& a = f.corners.front();
    for (std::size_t i = 1; i + 1 < f.corners.size(); ++i) {
        const Projected& b = f.corners.at(i);
        const Projected& c = f.corners.at(i + 1);
        const double twice = (b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y);
        if (std::abs(twice) > largest) {
            largest = std::abs(twice);
            const double v = ((x - a.x) * (c.y - a.y) - (c.x - a.x) * (y - a.y)) / twice;
            const double w = ((b.x - a.x) * (y - a.y) - (x - a.x) * (b.y - a.y)) / twice;
            depth = a.depth + v * (b.depth - a.depth) + w * (c.depth - a.depth);
        }
    }
    rim = rim || largest < 1.0;
    return depth;
}

auto color_at(const Scene& scene, double x, double y) -> std::optional<Color> {
    std::optional<Color> out;
    for (const auto& element : scene.elements) {
        if (const auto polygon = get_ref<graphics::Polygon>(element.shape)) {
            const auto& points = polygon->get().points;
            bool in = false;
            graphics::Point before = points.back();
            for (const auto& p : points) {
                if ((p.y > y) != (before.y > y) && x < before.x + (p.x - before.x) * (y - before.y) / (p.y - before.y)) {
                    in = !in;
                }
                before = p;
            }
            out = in ? polygon->get().style.fill : out;
        }
    }
    return out;
}

auto nearest_faces_are_seen(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    Options3 o;
    o.width = 220;
    o.height = 200;
    o.axes = false;
    o.color_bar = false;
    o.light.on = false;
    o.samples = 1;
    o.camera = camera(s);
    Plot3 plot(o);
    const std::size_t count = 2 + s.below(14);
    std::vector<std::vector<Vec3>> faces;
    Mesh whole;  // some of the faces are one layer, the others their own
    const bool together = s.chance(0.5);
    for (std::size_t i = 0; i < count; ++i) {
        const auto place = [&] {
            const double x = s.unit() * 2 - 1;
            const double y = s.unit() * 2 - 1;
            return Vec3{x, y, s.unit() * 2 - 1};
        };
        const Vec3 a = place();
        const Vec3 b = place();
        const Vec3 c = place();
        std::vector<Vec3> face{a, b, c};
        if (s.chance(0.4)) {  // a parallelogram that stays in the box
            const double t = 0.2 + 0.5 * s.unit();
            face = {a, a + (b - a) * t, a + (b - a) * t + (c - a) * (1 - t), a + (c - a) * (1 - t)};
        }
        Look look;
        look.mesh = 0;
        look.color = Color{static_cast<std::uint8_t>(10 + i), static_cast<std::uint8_t>(200 - i), 77, 255};
        std::vector<std::size_t> indices(face.size());
        std::ranges::iota(indices, together ? whole.vertices.size() : 0);
        if (together) {
            whole.vertices.insert(whole.vertices.end(), face.begin(), face.end());
            whole.faces.push_back(indices);
            whole.face_values.push_back(static_cast<double>(i));
        } else {
            plot.mesh({face, {indices}, {}, {}}, look);
        }
        faces.push_back(std::move(face));
    }
    if (together) {
        Look look;
        look.mesh = 0;
        plot.mesh(whole, look);
    }
    const auto scene = plot.render();
    const auto bitmap = plot.to_bitmap(1.0);
    if (!scene || !bitmap) {
        return "refused";
    }
    std::vector<Shown> shown;
    std::size_t index = 0;
    for (const auto& face : faces) {
        Shown one;
        for (const Vec3& p : face) {
            const auto at = plot.project(p);
            if (!at) {
                return "a corner is not in the box";
            }
            one.corners.push_back(*at);
        }
        one.color = together ? plot::colormap(o.colormap, std::floor(255.0 * static_cast<double>(index) / static_cast<double>(count - 1) + 0.50003) / 255.0)
                                   .value_or(Color{})  // the map has 256 colours
                             : Color{static_cast<std::uint8_t>(10 + index), static_cast<std::uint8_t>(200 - index), 77, 255};
        shown.push_back(std::move(one));
        ++index;
    }
    for (int k = 0; k < 40; ++k) {
        const auto column = s.below(220);
        const auto row = s.below(200);
        const double x = static_cast<double>(column) + 0.5;
        const double y = static_cast<double>(row) + 0.5;
        bool unsure = false;
        std::vector<std::pair<double, Color>> found;
        for (const Shown& f : shown) {
            if (const auto depth = depth_of(f, x, y, unsure)) {
                found.emplace_back(*depth, f.color);
            }
        }
        std::ranges::sort(found, std::ranges::greater{}, [](const auto& f) { return f.first; });
        // On steep faces a fifth of a pixel to the side is much in depth: such places are left out.
        if (unsure || found.empty() || (found.size() > 1 && found.at(0).first - found.at(1).first < 1.0)) {
            continue;
        }
        const Color expected = found.front().second;
        const auto sorted = color_at(*scene, x, y);
        if (!sorted || !(*sorted == expected)) {
            return std::format("sorted: a face behind is seen at ({}, {})", x, y);
        }
        const std::size_t pixel = row * bitmap->width + column;
        if (!(bitmap->pixels.at(pixel) == expected)) {
            return std::format("buffered: a face behind is seen at ({}, {})", x, y);
        }
    }
    return fuzz::pass();
}

// A line and a dot in front of a face are seen, and hidden behind it.
auto thin_things_are_hidden(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    Options3 o;
    o.width = 200;
    o.height = 200;
    o.axes = false;
    o.light.on = false;
    o.camera = {.azimuth = 0, .elevation = 0, .roll = 0, .perspective = s.chance(0.5)};
    o.x_min = o.y_min = o.z_min = -1.0;
    o.x_max = o.y_max = o.z_max = 1.0;
    o.true_shape = true;
    const double wall = s.unit() - 0.5;
    const double gap = 0.1 + 0.3 * s.unit();
    const bool front = s.chance(0.5);
    const double x = wall + (front ? gap : -gap);
    const bool line = s.chance(0.5);
    Look mark;
    mark.color = Color{200, 0, 0, 255};
    mark.width = 6;
    mark.size = 6;
    Look face;
    face.color = Color{0, 0, 200, 255};
    face.mesh = 0;
    Plot3 plot(o);
    plot.mesh({{{wall, -1, -1}, {wall, 1, -1}, {wall, 1, 1}, {wall, -1, 1}}, {{0, 1, 2, 3}}, {}, {}}, face);
    const double z = 0.5 * s.unit();
    if (line) {
        plot.line({{x, -0.6, z}, {x, 0.6, z}}, mark);
    } else {
        plot.scatter({{x, 0, z}}, mark);
    }
    const auto at = plot.project({x, 0, z});
    const auto bitmap = plot.to_bitmap(1.0);
    const auto drawn = plot.render().and_then([](const Scene& scene) { return graphics::rasterize(scene, 1.0); });
    if (!at || !bitmap || !drawn) {
        return "refused";
    }
    const std::size_t pixel = static_cast<std::size_t>(at->y) * 200 + static_cast<std::size_t>(at->x);
    const Color expected = front ? *mark.color : *face.color;
    return holds(bitmap->pixels.at(pixel) == expected && drawn->pixels.at(pixel) == expected,
                 front ? "a thing in front is hidden" : "a thing behind is seen");
}

// --- Meshes ---------------------------------------------------------------------------------------------

auto area_of(const Mesh& m) -> double {
    double out = 0.0;
    for (const auto& face : m.faces) {
        const Vec3 a = m.vertices.at(face.front());
        for (std::size_t k = 1; k + 1 < face.size(); ++k) {
            out += 0.5 * size_of(across(m.vertices.at(face.at(k)) - a, m.vertices.at(face.at(k + 1)) - a));
        }
    }
    return out;
}
auto closed(const Mesh& m) -> bool {
    std::map<std::pair<std::size_t, std::size_t>, int> sides;
    for (const auto& face : m.faces) {
        for (std::size_t k = 0; k < face.size(); ++k) {
            const std::size_t p = face.at(k);
            const std::size_t q = face.at((k + 1) % face.size());
            ++sides[{std::min(p, q), std::max(p, q)}];
        }
    }
    return std::ranges::all_of(sides, [](const auto& s) { return s.second % 2 == 0; });
}

// A level set of values that are low on all sides of the box has no border, and its vertices are at the
// level of the trilinear values to the size of a cell.
auto level_sets_are_closed(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const std::size_t nx = 3 + s.below(6);
    const std::size_t ny = 3 + s.below(6);
    const std::size_t nz = 3 + s.below(6);
    Volume v{{}, {nx, ny, nz}, std::vector<double>(nx * ny * nz)};
    std::size_t index = 0;
    for (double& value : v.values) {
        const std::array<std::size_t, 3> at{index % nx, index / nx % ny, index / nx / ny};
        const bool rim = at[0] == 0 || at[1] == 0 || at[2] == 0 || at[0] + 1 == nx || at[1] + 1 == ny || at[2] + 1 == nz;
        value = rim ? -1.0 - s.unit() : s.unit() * 2.0 - 1.0;
        ++index;
    }
    const double level = s.unit() - 0.5;
    const auto mesh = isosurface_mesh(v, level);
    if (!mesh || mesh_problem(*mesh)) {
        return "refused";
    }
    if (!closed(*mesh)) {
        return "a border";
    }
    // A vertex lies on an edge of the grid, on a diagonal of a face or of a cell; on an edge the value is
    // linear and so exact.
    const bool any = std::ranges::any_of(v.values, [&](double x) { return x >= level; });
    return holds(any == !mesh->faces.empty(), "a level that is passed has no surface");
}

auto bands_fill_the_mesh(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const auto cloud = [&] {
        std::vector<Vec3> out(4 + s.below(12));
        std::ranges::generate(out, [&] {
            const double x = s.unit();
            const double y = s.unit();
            return Vec3{x, y, s.unit()};
        });
        return out;
    }();
    auto mesh = triangulated_mesh(cloud);
    if (!mesh) {
        return "refused";
    }
    for (const Vec3& p : mesh->vertices) {
        mesh->values.push_back(s.chance(0.2) ? std::floor(4 * p.z) / 4 : p.z);
    }
    std::vector<double> levels{0.0};
    while (levels.size() < 6 && s.chance(0.8)) {
        levels.push_back(levels.back() + (s.chance(0.5) ? 0.25 : 0.01 + s.unit() * 0.4));
    }
    const auto bands = level_bands(*mesh, levels);
    if (!bands || bands->face_values.size() != bands->faces.size()) {
        return "refused bands";
    }
    if (std::abs(area_of(*bands) - area_of(*mesh)) > 1e-9 * (1 + area_of(*mesh))) {
        return std::format("the bands have the area {}, the mesh {}", area_of(*bands), area_of(*mesh));
    }
    for (const auto& [face, value] : std::views::zip(bands->faces, bands->face_values)) {
        const auto above = std::ranges::upper_bound(levels, value);
        for (const std::size_t k : face) {
            const double z = bands->vertices.at(k).z;
            const bool own = std::ranges::find(mesh->values, z) == mesh->values.end();
            if (own && ((above != levels.end() && value > levels.front() && z > *above + 0.26) || z < -1e-9)) {
                return "a face out of its band";
            }
        }
    }
    for (const double level : levels) {
        const auto lines = level_lines(*mesh, level);
        if (!lines) {
            return "refused lines";
        }
    }
    return fuzz::pass();
}

auto solids_are_closed(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    const std::size_t sides = 3 + s.below(20);
    const Vec3 a = point(s, 4.0);
    const Vec3 b = point(s, 4.0);
    const double r = number(s, 2.0);
    const auto made = [&]() -> Result<Mesh> {
        switch (s.below(8)) {
            case 0: return cuboid_mesh(a, b);
            case 1: return ellipsoid_mesh(a, b, sides);
            case 2: return sphere_mesh(a, r, sides);
            case 3: return cylinder_mesh(a, b, r, sides);
            case 4: return cone_mesh(a, b, r, sides);
            case 5: return torus_mesh(a, r, 0.3 * r, sides);
            case 6: return sector_mesh(a, 0.4, 0.4 + r, 0.5, 0.5 + s.unit() * 5, 1 + r);
            default: {
                std::vector<Vec3> line = points(s, 2 + s.below(8));
                if (s.chance(0.5)) {
                    line.push_back(line.front());
                }
                return tube_mesh(line, r, sides);
            }
        }
    }();
    if (!made) {
        return fuzz::skip();
    }
    return holds(!mesh_problem(*made) && closed(*made), "a solid with a hole");
}

// --- Whole plots ---------------------------------------------------------------------------------------

auto scalar(fuzz::Source& s) -> Scalar3 {
    const double a = (s.unit() - 0.5) * 6.0;
    switch (s.below(5)) {
        case 0: return [a](Vec3 p) { return 1.0 / (p.x + p.y * p.z - a * 0.2); };
        case 1: return [a](Vec3 p) { return std::sqrt(p.x * a + p.z); };
        case 2: return [](Vec3) { return 1.0; };
        case 3: return [](Vec3) { return std::numeric_limits<double>::quiet_NaN(); };
        default: return [a](Vec3 p) { return std::sin(a * p.x) + p.y * p.z; };
    }
}
auto vector_field(fuzz::Source& s) -> VectorField3 {
    const Scalar3 f = scalar(s);
    const Scalar3 g = scalar(s);
    return [f, g](Vec3 p) { return Vec3{f(p), g(p), p.x - p.z}; };
}
auto box(fuzz::Source& s) -> Box3 {
    if (s.chance(0.8)) {
        return {};
    }
    const Vec3 lo = point(s, 10.0);
    return {lo, lo + point(s, 10.0)};
}
auto slices(fuzz::Source& s) -> std::vector<Slice> {
    switch (s.below(4)) {
        case 0: return centre_slices({});
        case 1: return {PlaneSlice{point(s, 2.0), number(s, 1.0)}};
        case 2: return {AxisSlice{static_cast<Axis3>(s.below(3)), number(s, 2.5)}};
        default: return {PatchSlice{[](double u, double v) { return Vec3{u, v, u * v}; }, -1, 1, -1, 1}};
    }
}
auto look_of(fuzz::Source& s) -> Look {
    Look l;
    if (s.chance(0.3)) {
        l.color = plot::series_color(s.below(8));
    }
    l.opacity = s.chance(0.6) ? 1.0 : s.chance(0.5) ? 0.0 : number(s, 2.0);
    if (s.chance(0.5)) {
        l.mesh = s.below(4);
    }
    l.fill = s.chance(0.9);
    l.width = s.chance(0.9) ? 1.5 : number(s, 20.0);
    l.size = s.chance(0.9) ? 3.0 : number(s, 40.0);
    l.label = words(s);
    if (s.chance(0.2)) {
        l.color_by = scalar(s);
    }
    return l;
}
auto options(fuzz::Source& s) -> Options3 {
    Options3 o;
    o.width = 160.0 + std::floor(s.unit() * 140.0);
    o.height = 120.0 + std::floor(s.unit() * 140.0);
    o.title = words(s);
    o.x_label = words(s);
    const auto scale = [&] {
        return s.chance(0.85) ? plot::ScaleKind::linear
                              : s.chance(0.6) ? plot::ScaleKind::logarithmic : plot::ScaleKind::date;
    };
    o.x_scale = scale();
    o.y_scale = scale();
    o.z_scale = scale();
    const auto limit = [&] { return s.chance(0.08) ? std::optional{number(s, 4.0)} : std::nullopt; };
    o.x_min = limit();
    o.y_max = limit();
    o.z_min = limit();
    o.z_max = limit();
    o.color_max = limit();
    o.camera = camera(s);
    if (s.chance(0.03)) {
        o.camera.distance = number(s, 4.0);
    }
    o.light.on = s.chance(0.8);
    if (s.chance(0.1)) {
        o.proportions = point(s, 3.0);
    }
    o.true_shape = s.chance(0.1);
    o.axes = s.chance(0.8);
    o.full_box = s.chance(0.3);
    o.steady = s.chance(0.3);
    o.dark = s.chance(0.3);
    o.colormap = s.chance(0.97) ? "magma" : "none";
    o.hidden = s.chance(0.7) ? HiddenSurfaces::sorted : HiddenSurfaces::buffered;
    o.samples = 1 + s.below(2);
    return o;
}

auto add_layer(fuzz::Source& s, Plot3& p) -> void {
    const std::size_t n = s.chance(0.05) ? 0 : 1 + s.below(12);
    const std::size_t few = 2 + s.below(6);
    const Look look = look_of(s);
    const Scalar3 f = scalar(s);
    const Box3 b = box(s);
    const plot::Field plane = [f](double x, double y) { return f({x, y, 0.5}); };
    const double lo = s.chance(0.9) ? -1.5 : number(s, 10.0);
    const double hi = s.chance(0.9) ? 1.5 : number(s, 10.0);
    const auto volume = [&] { return sample_volume(f, b, few, 2 + n % 4, few).value_or(Volume{}); };
    const auto names = [&](std::size_t count) {
        std::vector<std::string> out(s.chance(0.5) ? count : 0);
        std::ranges::generate(out, [&] { return words(s); });
        return out;
    };
    const auto grid = [&] { return plot::sample_grid(plane, lo, hi, -1, 1, few, few + 1).value_or(plot::Grid{}); };
    switch (s.below(33)) {
        case 0: p.surface(grid(), look); break;
        case 1: p.surface(plane, lo, hi, -1, 1, look, few); break;
        case 2: p.parametric([f](double u, double v) { return Vec3{u, f({u, v, 0}), v}; }, lo, hi, -1, 1, look, few, few + 1); break;
        case 3: p.spherical(plane, 0, 3, lo, hi, look, few); break;
        case 4: p.revolution([](double t) { return t; }, [plane](double t) { return plane(t, t); }, lo, hi, 0, 6, look, few); break;
        case 5: p.mesh({points(s, n), {{0, 1, 2}, {n - 1, 0, n / 2}}, {}, {}}, look); break;
        case 6: p.plane(point(s, 2.0), number(s, 1.0), b, look); break;
        case 7: p.complex_surface([](std::complex<double> z) { return 1.0 / z; }, lo, hi, -1, 1, few); break;
        case 8: p.isosurface(volume(), numbers(s, 1 + n % 2), look); break;
        case 9: p.isosurface(f, b, number(s, 1.0), look, few); break;
        case 10: p.region([f](Vec3 q) { return f(q) > 0; }, b, look, few); break;
        case 11: p.slice_density(f, b, slices(s), look); break;
        case 12: p.slice_contour(f, b, slices(s), s.chance(0.2) ? numbers(s, 2) : std::vector<double>{}, look); break;
        case 13: p.density(volume(), s.chance(0.9) ? 0.2 : number(s, 2.0)); break;
        case 14: p.voxels(volume(), look); break;
        case 15: p.contour(grid(), s.chance(0.3) ? numbers(s, 2) : std::vector<double>{}, static_cast<ContourPlace>(s.below(2)), look); break;
        case 16: p.floor_map(grid()); break;
        case 17: p.vector_field(vector_field(s), b, few - 1, look); break;
        case 18: p.vectors(points(s, n), points(s, n), look); break;
        case 19: p.slice_vectors(vector_field(s), b, slices(s), few, look); break;
        case 20: {
            StreamOptions so;
            so.per_side = few / 2;
            so.length = s.chance(0.9) ? 0.4 : number(s, 3.0);
            so.arrows = s.chance(0.5);
            so.seeds = s.chance(0.3) ? points(s, n) : std::vector<Vec3>{};
            p.streamlines(vector_field(s), b, so, look);
            break;
        }
        case 21: p.displacement(vector_field(s), b, number(s, 1.0), few, look); break;
        case 22: p.scatter(points(s, n), look); break;
        case 23: p.line(points(s, n), look); break;
        case 24: p.curve([f](double t) { return Vec3{t, f({t, 0, 1}), t * t}; }, lo, hi, look, 20); break;
        case 25: {
            std::vector<double> sizes = numbers(s, n);
            std::ranges::for_each(sizes, [](double& v) { v = std::abs(v); });
            p.bubbles(points(s, n), sizes, look);
            break;
        }
        case 26: p.stems(points(s, n), number(s, 1.0), look); break;
        case 27: {
            std::vector<Vec3> errors = points(s, n);
            std::ranges::for_each(errors, [](Vec3& e) { e = {std::abs(e.x), std::abs(e.y), std::abs(e.z)}; });
            p.error_bars(points(s, n), errors, look);
            break;
        }
        case 28: p.arrow(point(s, 2.0), point(s, 2.0), look).label(point(s, 2.0), words(s)); break;
        case 29:
            if (s.chance(0.5)) {
                p.triangulated(points(s, n + 2), look);
            } else {
                p.fitted(points(s, n + 5), s.below(4), look);
            }
            break;
        case 30: {
            std::vector<std::vector<double>> rows(1 + n % 3);
            std::ranges::generate(rows, [&] { return numbers(s, few); });
            if (s.chance(0.5)) {
                p.bars(rows, names(few), names(rows.size()), look);
            } else {
                p.ribbons(numbers(s, few), rows, names(rows.size()));
            }
            break;
        }
        case 31:
            if (s.chance(0.5)) {
                p.histogram(numbers(s, n), numbers(s, n), few, few, look);
            } else {
                p.smooth_histogram(numbers(s, n), numbers(s, n), look, few + 2);
            }
            break;
        default: {
            std::vector<Vec3> sizes = points(s, n % 5);
            std::ranges::for_each(sizes, [](Vec3& e) { e = {std::abs(e.x), std::abs(e.y), std::abs(e.z)}; });
            switch (s.below(3)) {
                case 0: p.rectangles(sizes, names(sizes.size())); break;
                case 1: p.sectors(sizes, names(sizes.size())); break;
                default: p.pie(numbers(s, n), names(n), s.unit()); break;
            }
            break;
        }
    }
}

auto label_outside(const Scene& scene) -> bool {
    return std::ranges::any_of(scene.elements, [&](const graphics::Element& e) {
        const auto text = get_ref<graphics::Text>(e.shape);
        if (!text) {
            return false;
        }
        const auto box = graphics::text_bounds(text->get());
        return box.x < -0.01 || box.y < -0.01 || box.x + box.width > scene.width + 0.01 ||
               box.y + box.height > scene.height + 0.01;
    });
}

auto any_plot(std::int64_t seed) -> fuzz::Verdict {
    fuzz::Source s(static_cast<std::uint64_t>(seed));
    Plot3 p(options(s));
    const std::size_t layers = 1 + s.below(2);
    for (std::size_t i = 0; i < layers; ++i) {
        add_layer(s, p);
    }
    const auto scene = p.render();
    const auto centre = p.project({});
    if (!scene) {
        return p.to_bitmap(0.5) ? fuzz::Verdict{"drawn with one painter only"} : fuzz::pass();
    }
    if (centre && !(centre->x >= 0 && centre->x <= scene->width && centre->y >= 0 && centre->y <= scene->height)) {
        return "a place beside the page";
    }
    if (label_outside(*scene)) {
        return "a label beside the page";
    }
    const auto svg = graphics::to_svg(*scene);
    if (!svg) {
        return "no SVG";
    }
    if (const auto wrong = checks::xml_problem(*svg)) {
        return *wrong;
    }
    const auto png = graphics::to_png(*scene, 0.5);
    if (!png) {
        return "no PNG";
    }
    const auto wrong = checks::png_problem(*png);
    return wrong ? fuzz::Verdict{*wrong} : fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::integers(0, std::numeric_limits<std::int64_t>::max());
    const auto reals = fuzz::mixed(fuzz::magnitudes(-6, 6, true), fuzz::any_real(), 0.1);
    const auto counts = fuzz::integers(0, 40);
    const auto count_of = [](const Mesh& m) { return m.faces.size(); };
    return fuzz::Suite("fuzz: nimblecas.space_plot", 200)
        .law("nearest_faces_are_seen", nearest_faces_are_seen, seeds)
        .law("thin_things_are_hidden", thin_things_are_hidden, seeds)
        .law("level_sets_are_closed", level_sets_are_closed, seeds)
        .law("level_bands_fill_the_mesh", bands_fill_the_mesh, seeds)
        .law("solids_are_closed", solids_are_closed, seeds)
        .law("plots_are_sound", any_plot, seeds)
        .function("sample_volume",
                  [](double a, double b, std::int64_t n) {
                      return sample_volume([](Vec3 p) { return p.x; }, {{a, 0, 0}, {b, 1, 1}}, static_cast<std::size_t>(n), 2, 3)
                          .transform([](const Volume& v) { return v.between(v.point(0, 1, 1)); });
                  },
                  reals, reals, fuzz::integers(0, 60))
        .function("sampled_field",
                  [](std::int64_t n, double x) {
                      return sampled_field({}, {2, 2, static_cast<std::size_t>(n)}, std::vector<Vec3>(8, Vec3{1, 2, 3}))
                          .transform([&](const VectorField3& f) { return f({x, 0, 0}).y; });
                  },
                  fuzz::integers(0, 4), fuzz::reals(-1, 1))
        .function("isosurface_mesh",
                  [=](double level, std::int64_t n) {
                      return isosurface_mesh({{}, {2, 2, 2}, std::vector<double>(static_cast<std::size_t>(n), 1.0)}, level).transform(count_of);
                  },
                  reals, fuzz::integers(6, 9))
        .function("cuboid_mesh", [=](double a, double b) { return cuboid_mesh({a, a, a}, {b, b, b}).transform(count_of); }, reals, reals)
        .function("ellipsoid_mesh", [=](double r, std::int64_t n) { return ellipsoid_mesh({r, 0, 0}, {1, r, 2}, static_cast<std::size_t>(n)).transform(count_of); }, reals, counts)
        .function("sphere_mesh", [=](double r, std::int64_t n) { return sphere_mesh({}, r, static_cast<std::size_t>(n)).transform(count_of); }, reals, counts)
        .function("cylinder_mesh", [=](double r, double h) { return cylinder_mesh({}, {0, h, h}, r).transform(count_of); }, reals, reals)
        .function("cone_mesh", [=](double r, double h) { return cone_mesh({}, {0, h, h}, r).transform(count_of); }, reals, reals)
        .function("torus_mesh", [=](double r, double t) { return torus_mesh({}, r, t, 9).transform(count_of); }, reals, reals)
        .function("tube_mesh", [=](double r, double h) { return tube_mesh(std::array{Vec3{}, Vec3{h, 1, 0}, Vec3{}}, r, 5).transform(count_of); }, reals, reals)
        .function("sector_mesh", [=](double a, double b, double r) { return sector_mesh({}, 0.5, r, a, b, 1).transform(count_of); }, reals, reals, reals)
        .law("polyhedron_mesh",
             [](std::int64_t n, std::int64_t broken) -> fuzz::Verdict {
                 return geometry::uniform_solid(static_cast<geometry::UniformSolid>(n))
                     .transform([&](geometry::Polyhedron solid) -> fuzz::Verdict {
                         const bool good = polyhedron_mesh(solid).transform([&](const Mesh& m) { return m.vertices.size() == solid.corners.size() && m.faces == solid.faces; }).value_or(false);
                         // A face with a corner that is not there is refused.
                         solid.faces.at(static_cast<std::size_t>(broken) % solid.faces.size()).front() = solid.corners.size();
                         return good && !polyhedron_mesh(solid) ? fuzz::pass() : fuzz::Verdict{"another mesh"};
                     })
                     .value_or("no solid");
             },
             fuzz::integers(0, 7), fuzz::integers(0, 1000))  // the larger ones take exact arithmetic of seconds
        .function("mesh_problem",
                  [](std::int64_t n, std::int64_t k) {
                      return mesh_problem({std::vector<Vec3>(3), {{0, 1, static_cast<std::size_t>(n)}}, std::vector<double>(static_cast<std::size_t>(k)), {}}).has_value();
                  },
                  fuzz::integers(0, 5), fuzz::integers(0, 4))
        .function("level_lines",
                  [](double a, double b, double level) {
                      return level_lines({{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, {{0, 1, 2}}, {a, b, 1.0}, {}}, level).transform([](const auto& l) { return l.size(); });
                  },
                  reals, reals, reals)
        .function("triangulated_mesh",
                  [=](const std::vector<double>& v) {
                      std::vector<Vec3> places;
                      for (const double x : v) {
                          places.push_back({x, std::abs(x), 1.0});
                      }
                      return triangulated_mesh(places).transform(count_of);
                  },
                  fuzz::vectors_of(reals, 0, 12))
        .function("slice_mesh", [=](double a, double b, std::int64_t n) { return slice_mesh(PlaneSlice{{a, 1, b}, b}, {}, static_cast<std::size_t>(n)).transform(count_of); }, reals, reals, fuzz::integers(0, 30))
        .function("centre_slices", [](double a) { return centre_slices({{a, 0, 0}, {1, 1, 1}}).size(); }, reals)
        // Exercised through the random plots: Plot3::surface parametric spherical revolution mesh plane
        // complex_surface isosurface region slice_density slice_contour density voxels contour floor_map
        // vector_field vectors slice_vectors streamlines displacement scatter line curve bubbles stems
        // error_bars arrow label triangulated fitted ribbons bars histogram smooth_histogram rectangles pie
        // sectors render to_bitmap project.
        .run();
}
