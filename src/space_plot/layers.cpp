// What each member of Plot3 puts into the box: surfaces, level sets, fields and data.
// @author Olumuyiwa Oluwasanmi

module nimblecas.space_plot;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.dense_solvers;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.statbase;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::space_plot {

namespace {

using graphics::Color;

constexpr Color kThin{0, 0, 0, 150};

auto part_of(std::size_t i, std::size_t count) -> double {
    return static_cast<double>(i) / static_cast<double>(count - 1);
}

auto count_problem(std::size_t n) -> std::optional<MathError> {
    return n < 2 ? std::optional{MathError::domain_error}
           : n > kMaxSide ? std::optional{MathError::not_implemented}
                          : std::nullopt;
}

auto values_by(const Look& look, const std::vector<Vec3>& vertices) -> std::vector<double> {
    std::vector<double> out;
    if (look.color_by) {
        for (const Vec3& v : vertices) {
            out.push_back(usable(v) ? look.color_by(v) : std::numeric_limits<double>::quiet_NaN());
        }
    }
    return out;
}

// The quadrilaterals of a net of columns x rows points, with every n-th line drawn.
auto net_facets(std::size_t columns, std::size_t rows, std::size_t every) -> std::vector<Facet> {
    const auto drawn = [every](std::size_t line, std::size_t count) {
        return every > 0 && (line % every == 0 || line + 1 == count);
    };
    std::vector<Facet> out;
    out.reserve((columns - 1) * (rows - 1));
    for (std::size_t j = 0; j + 1 < rows; ++j) {
        for (std::size_t i = 0; i + 1 < columns; ++i) {
            const std::size_t first = j * columns + i;
            out.push_back({.corners = {first, first + 1, first + columns + 1, first + columns},
                           .sides = {drawn(j, rows), drawn(i + 1, columns), drawn(j + 1, rows), drawn(i, columns)},
                           .value = {},
                           .color = {}});
        }
    }
    return out;
}

auto add_net(Stage3& s, std::vector<Vec3> vertices, std::size_t columns, std::size_t rows, const Look& look, bool robust)
    -> void {
    Body body{.vertices = std::move(vertices), .facets = net_facets(columns, rows, look.mesh.value_or(1)), .values = {},
              .look = look, .color = look.color, .robust = robust};
    body.values = values_by(look, body.vertices);
    name_layer(s, look, look.color);
    s.layers.emplace_back(std::move(body));
}

template <class Place>
auto add_patch(Stage3& s, Place place, double u0, double u1, double v0, double v1, std::size_t nu, std::size_t nv,
               const Look& look, bool robust) -> void {
    if (!ascending(u0, u1) || !ascending(v0, v1)) {
        return fail(s, MathError::domain_error);
    }
    for (const std::size_t n : {nu, nv}) {
        if (const auto bad = count_problem(n)) {
            return fail(s, *bad);
        }
    }
    std::vector<Vec3> vertices;
    vertices.reserve(nu * nv);
    for (std::size_t j = 0; j < nv; ++j) {
        const double v = std::lerp(v0, v1, part_of(j, nv));
        for (std::size_t i = 0; i < nu; ++i) {
            vertices.push_back(place(std::lerp(u0, u1, part_of(i, nu)), v));
        }
    }
    add_net(s, std::move(vertices), nu, nv, look, robust);
}

auto grid_problem(const plot::Grid& g) -> std::optional<MathError> {
    if (g.columns > kMaxSide || g.rows > kMaxSide) {
        return MathError::not_implemented;
    }
    const bool good = g.columns >= 2 && g.rows >= 2 && g.values.size() == g.columns * g.rows &&
                      ascending(g.x0, g.x1) && ascending(g.y0, g.y1);
    return good ? std::nullopt : std::optional{MathError::domain_error};
}

auto grid_points(const plot::Grid& g) -> std::vector<Vec3> {
    std::vector<Vec3> out;
    out.reserve(g.values.size());
    for (std::size_t j = 0; j < g.rows; ++j) {
        for (std::size_t i = 0; i < g.columns; ++i) {
            out.push_back({g.x(i), g.y(j), g.at(i, j)});
        }
    }
    return out;
}

// Whether each side of each face lies on a border or on an edge of more than 18 degrees.
auto sharp_sides(const Mesh& m) -> std::vector<std::vector<bool>> {
    Vec3 lo{1e300, 1e300, 1e300};
    Vec3 hi{-1e300, -1e300, -1e300};
    for (const Vec3& v : m.vertices) {
        if (usable(v)) {
            lo = {std::min(lo.x, v.x), std::min(lo.y, v.y), std::min(lo.z, v.z)};
            hi = {std::max(hi.x, v.x), std::max(hi.y, v.y), std::max(hi.z, v.z)};
        }
    }
    const auto scaled = [](double v, double from, double to) { return to > from ? (v - from) / (to - from) : 0.0; };
    const auto at = [&](std::size_t i) {
        const Vec3& v = m.vertices.at(i);
        return Vec3{scaled(v.x, lo.x, hi.x), scaled(v.y, lo.y, hi.y), scaled(v.z, lo.z, hi.z)};
    };
    // Vertices at one place count as one, whatever their numbers are.
    std::map<std::array<double, 3>, std::size_t> places;
    std::vector<std::size_t> place;
    for (const Vec3& v : m.vertices) {
        const std::array<double, 3> key{v.x + 0.0, v.y + 0.0, v.z + 0.0};
        place.push_back(usable(v) ? places.try_emplace(key, place.size()).first->second : place.size());
    }
    using Side = std::pair<std::size_t, std::size_t>;
    std::map<Side, std::vector<Vec3>> about;
    const auto each_side = [&](const std::vector<std::size_t>& face, auto visit) {
        for (std::size_t k = 0; k < face.size(); ++k) {
            const std::size_t a = place.at(face.at(k));
            const std::size_t b = place.at(face.at((k + 1) % face.size()));
            visit(Side{std::min(a, b), std::max(a, b)});
        }
    };
    for (const auto& face : m.faces) {
        Vec3 normal;
        const Vec3 first = at(face.front());
        Vec3 before = at(face.back());
        for (const std::size_t v : face) {
            normal = normal + cross(before - first, at(v) - first);
            before = at(v);
        }
        each_side(face, [&](const Side& side) { about[side].push_back(unit_of(normal)); });
    }
    std::vector<std::vector<bool>> out;
    for (const auto& face : m.faces) {
        std::vector<bool> sides;
        each_side(face, [&](const Side& side) {
            const auto& normals = about.at(side);
            sides.push_back(normals.size() != 2 || !(std::abs(dot(normals.front(), normals.back())) > 0.951));
        });
        out.push_back(std::move(sides));
    }
    return out;
}

// Levels for values from the finite ones: those given, else about ten round numbers.
auto levels_for(std::vector<double> given, const std::vector<double>& values) -> std::vector<double> {
    if (!given.empty()) {
        return given;
    }
    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (const double v : values) {
        if (usable(v)) {
            lo = std::min(lo, v);
            hi = std::max(hi, v);
        }
    }
    if (const auto ticks = plot::linear_ticks(lo, hi, 10)) {
        for (const plot::Tick& t : *ticks) {
            if (t.value > lo && t.value < hi) {
                given.push_back(t.value);
            }
        }
    }
    return given;
}

auto levels_problem(const std::vector<double>& levels) -> std::optional<MathError> {
    if (levels.size() > 200) {
        return MathError::not_implemented;
    }
    const bool good = std::ranges::all_of(levels, [](double v) { return usable(v); }) &&
                      std::ranges::is_sorted(levels, std::ranges::less_equal{});
    return good ? std::nullopt : std::optional{MathError::domain_error};
}

auto any_usable(const std::vector<Vec3>& points) -> bool {
    return std::ranges::any_of(points, [](const Vec3& p) { return usable(p); });
}

auto data_problem(const std::vector<Vec3>& points) -> std::optional<MathError> {
    if (points.size() > plot::kMaxData) {
        return MathError::not_implemented;
    }
    return any_usable(points) ? std::nullopt : std::optional{MathError::domain_error};
}

// Coloured by the look, or as the next of the series unless it says by what.
auto series_look(Stage3& s, const Look& look) -> std::optional<Color> {
    std::optional<Color> color;
    if (look.color || !look.color_by) {
        color = next_color(s, look);
    }
    name_layer(s, look, color);
    return color;
}

auto strands_values(const Look& look, const std::vector<std::vector<Vec3>>& lines) -> std::vector<std::vector<double>> {
    std::vector<std::vector<double>> out;
    if (look.color_by) {
        for (const auto& line : lines) {
            out.push_back(values_by(look, line));
        }
    }
    return out;
}

// Arrows about their places, scaled so that the longest fits a cell; coloured by the length.
auto add_arrows(Stage3& s, const std::vector<Vec3>& places, const VectorField3& f, Vec3 cell, const Look& look) -> void {
    std::vector<std::pair<Vec3, Vec3>> found;
    double most = 0.0;  // of a component in cells
    for (const Vec3& p : places) {
        const Vec3 v = f(p);
        if (usable(v) && !(v == Vec3{})) {
            found.emplace_back(p, v);
            most = std::max({most, std::abs(v.x) / cell.x, std::abs(v.y) / cell.y, std::abs(v.z) / cell.z});
        }
    }
    Arrows arrows{.spans = {}, .values = {}, .look = look, .color = look.color};
    for (const auto& [p, v] : found) {
        const Vec3 half{0.48 * (v.x / most), 0.48 * (v.y / most), 0.48 * (v.z / most)};
        arrows.spans.push_back({p - half, p + half});
        arrows.values.push_back(look.color_by ? look.color_by(p) : length(v));
    }
    name_layer(s, look, look.color);
    s.layers.emplace_back(std::move(arrows));
}

}  // namespace

auto fail(Stage3& s, MathError e) -> void { s.problem = s.problem ? s.problem : std::optional{e}; }

auto settle(Stage3& s, const Result<void>& done) -> void {
    std::ignore = done.transform_error([&s](MathError e) {
        fail(s, e);
        return e;
    });
}

auto next_color(Stage3& s, const Look& look) -> Color {
    const Color out = look.color.value_or(plot::series_color(s.series));
    ++s.series;
    return out;
}

auto name_layer(Stage3& s, const Look& look, const std::optional<Color>& color) -> void {
    if (!look.label.empty()) {
        const Color middle = plot::colormap(s.options.colormap, 0.5).value_or(Color{});
        s.legend.push_back({look.label, color.value_or(middle)});
    }
}

auto add_mesh(Stage3& s, const Mesh& m, const Look& look, std::optional<Color> color, std::size_t lines)
    -> void {
    if (const auto bad = mesh_problem(m)) {
        return fail(s, *bad);
    }
    Body body{.vertices = m.vertices, .facets = {}, .values = m.values, .look = look, .color = color};
    if (look.color_by) {
        body.values = values_by(look, m.vertices);
    }
    const auto sharp = lines == 1 ? sharp_sides(m) : std::vector<std::vector<bool>>{};
    std::size_t n = 0;
    for (const auto& face : m.faces) {
        Facet f{.corners = face, .sides = {}, .value = {}, .color = {}};
        if (lines < 2) {
            f.sides = lines == 1 ? sharp.at(n) : std::vector<bool>(face.size(), false);
        }
        if (!m.face_values.empty()) {
            f.value = m.face_values.at(n);
        }
        body.facets.push_back(std::move(f));
        ++n;
    }
    s.layers.emplace_back(std::move(body));
}

// --- Surfaces ------------------------------------------------------------------------------------------

auto Plot3::surface(const plot::Grid& grid, const Look& look) -> Plot3& {
    if (const auto bad = grid_problem(grid)) {
        fail(stage_, *bad);
        return *this;
    }
    add_net(stage_, grid_points(grid), grid.columns, grid.rows, look, true);
    return *this;
}

auto Plot3::surface(const plot::Field& f, double x0, double x1, double y0, double y1, const Look& look,
                    std::size_t points) -> Plot3& {
    if (!f) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    const auto place = [&](double u, double v) { return Vec3{u, v, f(u, v)}; };
    add_patch(stage_, place, x0, x1, y0, y1, points, points, look, true);
    return *this;
}

auto Plot3::parametric(const Patch3& f, double u0, double u1, double v0, double v1, const Look& look, std::size_t nu,
                       std::size_t nv) -> Plot3& {
    if (!f) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    add_patch(stage_, f, u0, u1, v0, v1, nu, nv, look, false);
    return *this;
}

auto Plot3::spherical(const plot::Field& r, double theta0, double theta1, double phi0, double phi1, const Look& look,
                      std::size_t points) -> Plot3& {
    if (!r) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    const auto place = [&](double theta, double phi) {
        const double size = r(theta, phi);
        return Vec3{size * std::sin(theta) * std::cos(phi), size * std::sin(theta) * std::sin(phi),
                    size * std::cos(theta)};
    };
    add_patch(stage_, place, theta0, theta1, phi0, phi1, points, points, look, false);
    return *this;
}

auto Plot3::revolution(const plot::Function& r, const plot::Function& z, double t0, double t1, double angle0,
                       double angle1, const Look& look, std::size_t points) -> Plot3& {
    if (!r || !z) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    const auto place = [&](double t, double angle) {
        const double reach = r(t);
        return Vec3{reach * std::cos(angle), reach * std::sin(angle), z(t)};
    };
    add_patch(stage_, place, t0, t1, angle0, angle1, points, points, look, false);
    return *this;
}

auto Plot3::mesh(const Mesh& mesh, const Look& look) -> Plot3& {
    std::optional<Color> color = look.color;
    if (!color && mesh.values.empty() && mesh.face_values.empty() && !look.color_by) {
        color = next_color(stage_, look);
    }
    name_layer(stage_, look, color);
    add_mesh(stage_, mesh, look, color, look.mesh.value_or(1));
    return *this;
}

auto Plot3::plane(Vec3 normal, double offset, const Box3& box, const Look& look) -> Plot3& {
    settle(stage_, slice_mesh(PlaneSlice{normal, offset}, box, 2).transform([&](const Mesh& m) { mesh(m, look); }));
    return *this;
}

auto Plot3::complex_surface(const plot::ComplexFunction& f, double re0, double re1, double im0, double im1,
                            std::size_t points) -> Plot3& {
    if (!f) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    const auto value = [&](double x, double y) {
        const std::complex<double> w = f({x, y});
        return std::pair{std::hypot(w.real(), w.imag()), std::atan2(w.imag(), w.real())};
    };
    const std::size_t before = stage_.layers.size();
    add_patch(stage_, [&](double x, double y) { return Vec3{x, y, value(x, y).first}; }, re0, re1, im0, im1, points,
              points, {.mesh = 0, .label = {}, .color_by = {}}, true);
    if (stage_.layers.size() == before) {
        return *this;
    }
    if (std::holds_alternative<Body>(stage_.layers.back())) {
        Body& body = std::get<Body>(stage_.layers.back());
        body.color = graphics::kWhite;  // each face has its own
        for (Facet& facet : body.facets) {
            const Vec3 middle = (body.vertices.at(facet.corners.at(0)) + body.vertices.at(facet.corners.at(2))) * 0.5;
            const double turn = value(middle.x, middle.y).second / (2.0 * std::numbers::pi);
            const double hue = std::floor((turn - std::floor(turn)) * 96.0) / 96.0;
            facet.color = plot::colormap("hsv", hue).value_or(Color{128, 128, 128, 255});
        }
    }
    return *this;
}

// --- Level sets, solids and slices ---------------------------------------------------------------------

auto Plot3::isosurface(const Volume& volume, std::span<const double> levels, const Look& look) -> Plot3& {
    if (levels.empty() || levels.size() > 20) {
        fail(stage_, levels.empty() ? MathError::domain_error : MathError::not_implemented);
        return *this;
    }
    std::optional<Color> color = look.color;
    if (!color && !look.color_by && levels.size() == 1) {
        color = next_color(stage_, look);
    }
    name_layer(stage_, look, color);
    settle(stage_, try_for_each(levels, [&](double level) {
               return isosurface_mesh(volume, level).transform([&](Mesh made) {
                   if (!color && !look.color_by) {
                       made.face_values.assign(made.faces.size(), level);
                   }
                   add_mesh(stage_, made, look, color, look.mesh.value_or(0));
               });
           }));
    return *this;
}

auto Plot3::isosurface(const Scalar3& f, const Box3& box, double level, const Look& look, std::size_t cells) -> Plot3& {
    const std::size_t n = std::min(cells, kMaxVolumePoints) + 1;
    settle(stage_, sample_volume(f, box, n, n, n).transform([&](const Volume& v) { isosurface(v, std::array{level}, look); }));
    return *this;
}

auto Plot3::region(const std::function<bool(Vec3)>& inside, const Box3& box, const Look& look, std::size_t cells)
    -> Plot3& {
    if (!inside || !good_box(box) || cells < 2 || cells > 100) {
        fail(stage_, cells > 100 ? MathError::not_implemented : MathError::domain_error);
        return *this;
    }
    const auto color = series_look(stage_, look);
    add_mesh(stage_, solid_region(inside, box, cells), look, color, look.mesh.value_or(0));
    return *this;
}

namespace {

auto valued_slice(const Scalar3& f, const Slice& slice, const Box3& box, std::size_t n) -> Result<Mesh> {
    return slice_mesh(slice, box, n).transform([&](Mesh net) {
        for (const Vec3& p : net.vertices) {
            net.values.push_back(usable(p) ? f(p) : std::numeric_limits<double>::quiet_NaN());
        }
        return net;
    });
}

}  // namespace

auto Plot3::slice_density(const Scalar3& f, const Box3& box, const std::vector<Slice>& slices, const Look& look)
    -> Plot3& {
    if (!f || slices.empty()) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    settle(stage_, try_for_each(slices, [&](const Slice& slice) {
               return valued_slice(f, slice, box, 40).transform([&](const Mesh& net) {
                   add_mesh(stage_, net, look, look.color, look.mesh.value_or(0));
               });
           }));
    return *this;
}

auto Plot3::slice_contour(const Scalar3& f, const Box3& box, const std::vector<Slice>& slices,
                          std::vector<double> levels, const Look& look) -> Plot3& {
    if (!f || slices.empty()) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    if (const auto bad = levels_problem(levels)) {
        fail(stage_, *bad);
        return *this;
    }
    const auto cut = try_transform(slices, [&](const Slice& slice) { return valued_slice(f, slice, box, 33); });
    settle(stage_, cut.transform([](const auto&) {}));
    const std::vector<Mesh> nets = cut.value_or(std::vector<Mesh>{});
    if (nets.empty()) {
        return *this;
    }
    std::vector<double> values;
    for (const Mesh& net : nets) {
        values.insert(values.end(), net.values.begin(), net.values.end());
    }
    levels = levels_for(std::move(levels), values);
    if (levels.empty()) {  // one value everywhere
        return slice_density(f, box, slices, look);
    }
    settle(stage_, try_for_each(nets, [&](const Mesh& net) {
               return level_bands(net, levels).transform([&](const Mesh& bands) {
                   add_mesh(stage_, bands, look, look.color, look.mesh.value_or(0));
               });
           }));
    Strands lines{.lines = {}, .values = {}, .look = {.width = 0.8, .label = {}, .color_by = {}}, .color = kThin};
    for (const Mesh& net : nets) {
        for (const double level : levels) {
            for (const auto& [a, b] : level_lines(net, level).value_or(std::vector<std::array<Vec3, 2>>{})) {
                lines.lines.push_back({a, b});
            }
        }
    }
    stage_.layers.emplace_back(std::move(lines));
    return *this;
}

auto Plot3::density(const Volume& volume, double opacity) -> Plot3& {
    if (const auto bad = volume_problem(volume)) {
        fail(stage_, *bad);
        return *this;
    }
    double lo = std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (const double v : volume.values) {
        if (usable(v)) {
            lo = std::min(lo, v);
            hi = std::max(hi, v);
        }
    }
    if (!(lo <= hi) || !(opacity > 0.0 && opacity <= 1.0)) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    constexpr std::size_t kLayers = 24;
    // The layers are across the axis nearest to the line of sight.
    const double a = stage_.options.camera.azimuth * std::numbers::pi / 180.0;
    const double e = stage_.options.camera.elevation * std::numbers::pi / 180.0;
    const std::array<double, 3> sight{std::abs(std::cos(a) * std::cos(e)), std::abs(std::sin(a) * std::cos(e)),
                                      std::abs(std::sin(e))};
    const std::size_t axis = sight[2] >= 0.6 ? 2 : sight[0] >= sight[1] ? 0 : 1;
    const Box3& box = volume.box;
    const auto place = [&](double across, double u, double v) {
        std::array<double, 3> t{};
        t.at(axis) = across;
        t.at((axis + 1) % 3) = u;
        t.at((axis + 2) % 3) = v;
        return Vec3{std::lerp(box.lo.x, box.hi.x, t[0]), std::lerp(box.lo.y, box.hi.y, t[1]),
                    std::lerp(box.lo.z, box.hi.z, t[2])};
    };
    Body body{.vertices = {}, .facets = {}, .values = {}, .look = {.label = {}, .color_by = {}}, .color = {},
              .lit = false};
    const double range = std::max(0.5 * hi - 0.5 * lo, 1e-300);
    for (std::size_t k = 0; k < kLayers; ++k) {
        const double across = (static_cast<double>(k) + 0.5) / static_cast<double>(kLayers);
        const std::size_t first = body.vertices.size();
        for (std::size_t j = 0; j <= kLayers; ++j) {
            for (std::size_t i = 0; i <= kLayers; ++i) {
                body.vertices.push_back(place(across, part_of(i, kLayers + 1), part_of(j, kLayers + 1)));
            }
        }
        for (std::size_t j = 0; j < kLayers; ++j) {
            for (std::size_t i = 0; i < kLayers; ++i) {
                const double half = 0.5 / static_cast<double>(kLayers);
                const double value = volume.between(
                    place(across, part_of(i, kLayers + 1) + half, part_of(j, kLayers + 1) + half));
                if (!usable(value)) {
                    continue;
                }
                const double part = std::floor((0.5 * value - 0.5 * lo) / range * 48.0 + 0.50003) / 48.0;
                Color color = plot::colormap(stage_.options.colormap, part).value_or(Color{});
                color.a = static_cast<std::uint8_t>(std::clamp(part, 0.0, 1.0) * opacity * 255.0 + 0.50003);
                if (color.a == 0) {
                    continue;
                }
                const std::size_t corner = first + j * (kLayers + 1) + i;
                body.facets.push_back({.corners = {corner, corner + 1, corner + kLayers + 2, corner + kLayers + 1},
                                       .sides = std::vector<bool>(4, false),
                                       .value = value,
                                       .color = color});
            }
        }
    }
    stage_.layers.emplace_back(std::move(body));
    return *this;
}

auto Plot3::voxels(const Volume& volume, const Look& look) -> Plot3& {
    if (const auto bad = volume_problem(volume)) {
        fail(stage_, *bad);
        return *this;
    }
    const auto [nx, ny, nz] = volume.counts;
    const auto full = [&](std::size_t i, std::size_t j, std::size_t k) {
        const double v = volume.at(i, j, k);  // also for the index before 0
        return usable(v) && v != 0.0;
    };
    const auto corner = [&](std::size_t i, std::size_t j, std::size_t k) {
        const auto at = [](double lo, double hi, std::size_t n, std::size_t count) {
            return std::lerp(lo, hi, static_cast<double>(n) / static_cast<double>(count));
        };
        return Vec3{at(volume.box.lo.x, volume.box.hi.x, i, nx), at(volume.box.lo.y, volume.box.hi.y, j, ny),
                    at(volume.box.lo.z, volume.box.hi.z, k, nz)};
    };
    Mesh mesh;
    const auto face = [&](std::array<Vec3, 4> corners, double value) {
        std::vector<std::size_t> indices;
        for (const Vec3& p : corners) {
            indices.push_back(mesh.vertices.size());
            mesh.vertices.push_back(p);
        }
        mesh.faces.push_back(std::move(indices));
        mesh.face_values.push_back(value);
    };
    for (std::size_t k = 0; k < nz; ++k) {
        for (std::size_t j = 0; j < ny; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                if (!full(i, j, k)) {
                    continue;
                }
                const double value = volume.at(i, j, k);
                const auto c = [&](std::size_t dx, std::size_t dy, std::size_t dz) {
                    return corner(i + dx, j + dy, k + dz);
                };
                // A face between two blocks is not seen.
                for (const std::size_t d : {0U, 1U}) {
                    if (!full(i + 2 * d - 1, j, k)) {
                        face({c(d, 0, 0), c(d, 1, 0), c(d, 1, 1), c(d, 0, 1)}, value);
                    }
                    if (!full(i, j + 2 * d - 1, k)) {
                        face({c(0, d, 0), c(1, d, 0), c(1, d, 1), c(0, d, 1)}, value);
                    }
                    if (!full(i, j, k + 2 * d - 1)) {
                        face({c(0, 0, d), c(1, 0, d), c(1, 1, d), c(0, 1, d)}, value);
                    }
                }
            }
        }
    }
    name_layer(stage_, look, look.color);
    add_mesh(stage_, mesh, look, look.color, look.mesh.value_or(2));
    return *this;
}

auto Plot3::contour(const plot::Grid& grid, std::vector<double> levels, ContourPlace place, const Look& look) -> Plot3& {
    const auto bad = grid_problem(grid);
    const auto wrong = bad ? bad : levels_problem(levels);
    if (wrong) {
        fail(stage_, *wrong);
        return *this;
    }
    Mesh net{.vertices = grid_points(grid), .faces = {}, .values = grid.values, .face_values = {}};
    for (Facet& f : net_facets(grid.columns, grid.rows, 0)) {
        net.faces.push_back(std::move(f.corners));
    }
    Strands lines{.lines = {}, .values = {}, .look = look, .color = look.color,
                  .on_floor = place == ContourPlace::floor};
    for (const double level : levels_for(std::move(levels), grid.values)) {
        for (const auto& [a, b] : level_lines(net, level).value_or(std::vector<std::array<Vec3, 2>>{})) {
            lines.lines.push_back({a, b});
            if (!look.color) {
                lines.values.push_back({level, level});
            }
        }
    }
    name_layer(stage_, look, look.color);
    stage_.layers.emplace_back(std::move(lines));
    return *this;
}

auto Plot3::floor_map(const plot::Grid& grid) -> Plot3& {
    if (const auto bad = grid_problem(grid)) {
        fail(stage_, *bad);
        return *this;
    }
    stage_.layers.emplace_back(Body{.vertices = grid_points(grid),
                                    .facets = net_facets(grid.columns, grid.rows, 0),
                                    .values = grid.values,
                                    .look = {.label = {}, .color_by = {}},
                                    .color = {},
                                    .on_floor = true,
                                    .lit = false});
    return *this;
}

// --- Fields ---------------------------------------------------------------------------------------------

auto Plot3::vector_field(const VectorField3& f, const Box3& box, std::size_t n, const Look& look) -> Plot3& {
    if (!f || !good_box(box) || n < 2 || n > 20) {
        fail(stage_, n > 20 ? MathError::not_implemented : MathError::domain_error);
        return *this;
    }
    const auto steps = static_cast<double>(n);
    const Vec3 cell{(box.hi.x - box.lo.x) / steps, (box.hi.y - box.lo.y) / steps, (box.hi.z - box.lo.z) / steps};
    std::vector<Vec3> places;
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                places.push_back({box.lo.x + cell.x * (static_cast<double>(i) + 0.5),
                                  box.lo.y + cell.y * (static_cast<double>(j) + 0.5),
                                  box.lo.z + cell.z * (static_cast<double>(k) + 0.5)});
            }
        }
    }
    add_arrows(stage_, places, f, cell, look);
    return *this;
}

auto Plot3::vectors(const std::vector<Vec3>& at, const std::vector<Vec3>& arrows, const Look& look) -> Plot3& {
    if (at.size() != arrows.size()) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    if (const auto bad = data_problem(at)) {
        fail(stage_, *bad);
        return *this;
    }
    Arrows out{.spans = {}, .values = {}, .look = look, .color = look.color};
    for (const auto& [p, v] : std::views::zip(at, arrows)) {
        out.spans.push_back({p, p + v});
        out.values.push_back(look.color_by ? look.color_by(p) : length(v));
    }
    name_layer(stage_, look, look.color);
    stage_.layers.emplace_back(std::move(out));
    return *this;
}

auto Plot3::slice_vectors(const VectorField3& f, const Box3& box, const std::vector<Slice>& slices, std::size_t n,
                          const Look& look) -> Plot3& {
    if (!f || slices.empty() || n < 2 || n > 40) {
        fail(stage_, n > 40 ? MathError::not_implemented : MathError::domain_error);
        return *this;
    }
    std::vector<Vec3> places;
    settle(stage_, try_for_each(slices, [&](const Slice& slice) {
               return slice_mesh(slice, box, n).transform([&](const Mesh& net) {
                   const std::set<std::size_t> used{std::from_range, net.faces | std::views::join};
                   for (const std::size_t v : used) {
                       places.push_back(net.vertices.at(v));
                   }
               });
           }));
    const auto steps = static_cast<double>(n - 1);
    add_arrows(stage_, places, f, (box.hi - box.lo) * (1.0 / steps), look);
    return *this;
}

auto Plot3::streamlines(const VectorField3& f, const Box3& box, const StreamOptions& options, const Look& look)
    -> Plot3& {
    if (!f || !good_box(box) || options.per_side < 1 || !(options.length > 0.0) || !any_usable({box.hi - box.lo})) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    if (options.per_side > 12 || options.length > 20.0 || options.seeds.size() > 1000) {
        fail(stage_, MathError::not_implemented);
        return *this;
    }
    // In units of the box, where a step has the same length in each direction.
    const Vec3 size = box.hi - box.lo;
    const auto place = [&](const Vec3& u) {
        return Vec3{box.lo.x + size.x * u.x, box.lo.y + size.y * u.y, box.lo.z + size.z * u.z};
    };
    const auto heading = [&](const Vec3& u) -> std::optional<Vec3> {
        const Vec3 v = f(place(u));
        const Vec3 way = unit_of({v.x / size.x, v.y / size.y, v.z / size.z});
        return usable(v) && !(way == Vec3{}) ? std::optional{way} : std::nullopt;
    };
    const auto inside = [](const Vec3& u) {
        return u.x >= 0.0 && u.x <= 1.0 && u.y >= 0.0 && u.y <= 1.0 && u.z >= 0.0 && u.z <= 1.0;
    };
    std::vector<Vec3> seeds;
    const bool spaced = options.seeds.empty();
    if (spaced) {
        const auto part = [&](std::size_t i) {
            return (static_cast<double>(i) + 0.5) / static_cast<double>(options.per_side);
        };
        for (std::size_t k = 0; k < options.per_side; ++k) {
            for (std::size_t j = 0; j < options.per_side; ++j) {
                for (std::size_t i = 0; i < options.per_side; ++i) {
                    seeds.push_back({part(i), part(j), part(k)});
                }
            }
        }
    } else {
        for (const Vec3& p : options.seeds) {
            if (!usable(p)) {
                fail(stage_, MathError::domain_error);
                return *this;
            }
            seeds.push_back({(p.x - box.lo.x) / size.x, (p.y - box.lo.y) / size.y, (p.z - box.lo.z) / size.z});
        }
    }
    constexpr double kStep = 0.015;
    // Lines from the grid stay out of the cells of other lines.
    constexpr double kCells = 18.0;
    std::map<std::array<int, 3>, std::size_t> owner;
    const auto cell = [](const Vec3& u) {
        const auto index = [](double v) { return static_cast<int>(std::floor(v * kCells)); };
        return std::array{index(u.x), index(u.y), index(u.z)};
    };
    Strands lines{.lines = {}, .values = {}, .look = look, .color = look.color};
    Arrows heads{.spans = {}, .values = {}, .shafts = false, .look = look, .color = look.color};
    const auto shown = [&](const Vec3& p) { return look.color_by ? look.color_by(p) : length(f(p)); };
    std::size_t number = 0;
    for (const Vec3& seed : seeds) {
        ++number;
        if (!inside(seed) || (spaced && owner.contains(cell(seed)))) {
            continue;
        }
        std::array<std::vector<Vec3>, 2> halves;
        for (const std::size_t side : {0U, 1U}) {
            const double h = side == 0 ? kStep : -kStep;
            Vec3 u = seed;
            const int most = static_cast<int>(options.length / kStep);
            for (int n = 0; n < most; ++n) {
                // The classical Runge-Kutta step for the direction field.
                const auto a = heading(u);
                const auto b = a ? heading(u + *a * (0.5 * h)) : std::nullopt;
                const auto c = b ? heading(u + *b * (0.5 * h)) : std::nullopt;
                const auto d = c ? heading(u + *c * h) : std::nullopt;
                if (!d) {
                    break;
                }
                u = u + (*a + *b * 2.0 + *c * 2.0 + *d) * (h / 6.0);
                if (!inside(u) || (n > 8 && length(u - seed) < kStep)) {
                    break;
                }
                if (spaced) {
                    const auto [entry, fresh] = owner.try_emplace(cell(u), number);
                    if (!fresh && entry->second != number) {
                        break;
                    }
                }
                halves.at(side).push_back(place(u));
            }
        }
        owner.try_emplace(cell(seed), number);
        std::vector<Vec3> line(halves[1].rbegin(), halves[1].rend());
        line.push_back(place(seed));
        line.insert(line.end(), halves[0].begin(), halves[0].end());
        if (line.size() < 4) {
            continue;
        }
        const std::size_t middle = line.size() / 2;
        if (options.arrows) {
            heads.spans.push_back({line.at(middle - 1), line.at(middle)});
            heads.values.push_back(shown(line.at(middle)));
        }
        if (!look.color) {
            std::vector<double> values;
            std::ranges::transform(line, std::back_inserter(values), shown);
            lines.values.push_back(std::move(values));
        }
        lines.lines.push_back(std::move(line));
    }
    name_layer(stage_, look, look.color);
    stage_.layers.emplace_back(std::move(lines));
    if (options.arrows) {
        stage_.layers.emplace_back(std::move(heads));
    }
    return *this;
}

auto Plot3::displacement(const VectorField3& f, const Box3& box, double scale, std::size_t n, const Look& look)
    -> Plot3& {
    if (!f || !good_box(box) || !usable(scale) || n < 1 || n > 60) {
        fail(stage_, n > 60 ? MathError::not_implemented : MathError::domain_error);
        return *this;
    }
    name_layer(stage_, look, look.color);
    const auto corner = [&](std::size_t axis, double at, double u, double v) {
        std::array<double, 3> t{};
        t.at(axis) = at;
        t.at((axis + 1) % 3) = u;
        t.at((axis + 2) % 3) = v;
        return Vec3{std::lerp(box.lo.x, box.hi.x, t[0]), std::lerp(box.lo.y, box.hi.y, t[1]),
                    std::lerp(box.lo.z, box.hi.z, t[2])};
    };
    Strands edges{.lines = {}, .values = {}, .look = {.width = 1.0, .label = {}, .color_by = {}},
                  .color = Color{128, 128, 128, 255}};
    for (std::size_t axis = 0; axis < 3; ++axis) {
        for (const double side : {0.0, 1.0}) {
            Body body{.vertices = {}, .facets = net_facets(n + 1, n + 1, look.mesh.value_or(1)), .values = {},
                      .look = look, .color = look.color};
            for (std::size_t j = 0; j <= n; ++j) {
                for (std::size_t i = 0; i <= n; ++i) {
                    const Vec3 p = corner(axis, side, part_of(i, n + 1), part_of(j, n + 1));
                    const Vec3 move = f(p);
                    body.vertices.push_back(p + move * scale);
                    body.values.push_back(look.color_by ? look.color_by(p) : length(move));
                }
            }
            stage_.layers.emplace_back(std::move(body));
            for (const double other : {0.0, 1.0}) {
                edges.lines.push_back({corner(axis, 0.0, side, other), corner(axis, 1.0, side, other)});
            }
        }
    }
    stage_.layers.emplace_back(std::move(edges));
    return *this;
}

// --- Points and lines -----------------------------------------------------------------------------------

auto Plot3::scatter(const std::vector<Vec3>& points, const Look& look) -> Plot3& {
    if (const auto bad = data_problem(points)) {
        fail(stage_, *bad);
        return *this;
    }
    const auto color = series_look(stage_, look);
    stage_.layers.emplace_back(Dots{points, values_by(look, points), {}, look, color});
    return *this;
}

auto Plot3::line(const std::vector<Vec3>& points, const Look& look) -> Plot3& {
    if (const auto bad = data_problem(points)) {
        fail(stage_, *bad);
        return *this;
    }
    const auto color = series_look(stage_, look);
    Strands out{.lines = {points}, .values = {}, .look = look, .color = color};
    out.values = strands_values(look, out.lines);
    stage_.layers.emplace_back(std::move(out));
    return *this;
}

auto Plot3::curve(const Curve3& f, double t0, double t1, const Look& look, std::size_t points) -> Plot3& {
    if (!f || !ascending(t0, t1) || points < 2 || points > 20'000) {
        fail(stage_, points > 20'000 ? MathError::not_implemented : MathError::domain_error);
        return *this;
    }
    std::vector<Vec3> out;
    for (std::size_t i = 0; i < points; ++i) {
        out.push_back(f(std::lerp(t0, t1, part_of(i, points))));
    }
    return line(out, look);
}

auto Plot3::bubbles(const std::vector<Vec3>& points, const std::vector<double>& sizes, const Look& look) -> Plot3& {
    const bool good = points.size() == sizes.size() && std::ranges::all_of(sizes, [](double v) { return v >= 0.0 && usable(v); });
    const auto bad = good ? data_problem(points) : std::optional{MathError::domain_error};
    if (bad) {
        fail(stage_, *bad);
        return *this;
    }
    const double most = std::max(std::ranges::max(sizes), 1e-300);
    std::vector<double> radii;
    for (const double v : sizes) {
        radii.push_back(30.0 * std::sqrt(v / most));
    }
    const auto color = series_look(stage_, look);
    stage_.layers.emplace_back(Dots{points, values_by(look, points), std::move(radii), look, color});
    return *this;
}

auto Plot3::stems(const std::vector<Vec3>& points, double base, const Look& look) -> Plot3& {
    const auto bad = usable(base) ? data_problem(points) : std::optional{MathError::domain_error};
    if (bad) {
        fail(stage_, *bad);
        return *this;
    }
    const auto color = series_look(stage_, look);
    Strands lines{.lines = {}, .values = {}, .look = look, .color = color};
    for (const Vec3& p : points) {
        lines.lines.push_back({{p.x, p.y, base}, p});
    }
    lines.values = strands_values(look, lines.lines);
    stage_.layers.emplace_back(std::move(lines));
    stage_.layers.emplace_back(Dots{points, values_by(look, points), {}, look, color});
    return *this;
}

auto Plot3::error_bars(const std::vector<Vec3>& points, const std::vector<Vec3>& errors, const Look& look) -> Plot3& {
    const bool good = points.size() == errors.size() &&
                      std::ranges::all_of(errors, [](const Vec3& e) { return e.x >= 0.0 && e.y >= 0.0 && e.z >= 0.0; });
    const auto bad = good ? data_problem(points) : std::optional{MathError::domain_error};
    if (bad) {
        fail(stage_, *bad);
        return *this;
    }
    const auto color = series_look(stage_, look);
    Strands lines{.lines = {}, .values = {}, .look = look, .color = color};
    for (const auto& [p, e] : std::views::zip(points, errors)) {
        for (const Vec3& half : {Vec3{e.x, 0.0, 0.0}, Vec3{0.0, e.y, 0.0}, Vec3{0.0, 0.0, e.z}}) {
            if (!(half == Vec3{})) {
                lines.lines.push_back({p - half, p + half});
            }
        }
    }
    lines.values = strands_values(look, lines.lines);
    stage_.layers.emplace_back(std::move(lines));
    stage_.layers.emplace_back(Dots{points, values_by(look, points), {}, look, color});
    return *this;
}

auto Plot3::arrow(Vec3 from, Vec3 to, const Look& look) -> Plot3& {
    if (!usable(from) || !usable(to) || from == to) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    const auto color = next_color(stage_, look);
    name_layer(stage_, look, color);
    stage_.layers.emplace_back(Arrows{.spans = {{from, to}}, .values = {}, .look = look, .color = color});
    return *this;
}

auto Plot3::label(Vec3 at, std::string text) -> Plot3& {
    if (!usable(at)) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    stage_.layers.emplace_back(Words{at, std::move(text)});
    return *this;
}

auto Plot3::triangulated(const std::vector<Vec3>& points, const Look& look) -> Plot3& {
    settle(stage_, triangulated_mesh(points).transform([&](const Mesh& made) {
               name_layer(stage_, look, look.color);
               add_mesh(stage_, made, look, look.color, look.mesh.value_or(2));
           }));
    return *this;
}

auto Plot3::fitted(const std::vector<Vec3>& points, std::size_t degree, const Look& look) -> Plot3& {
    const std::size_t terms = degree > 5 ? 0 : (degree + 1) * (degree + 2) / 2;
    if (terms == 0 || points.size() > 20'000) {
        fail(stage_, MathError::not_implemented);
        return *this;
    }
    if (points.size() < terms || points.empty() || !std::ranges::all_of(points, [](const Vec3& p) { return usable(p); })) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    const auto [x0, x1] = std::ranges::minmax(points | std::views::transform(&Vec3::x));
    const auto [y0, y1] = std::ranges::minmax(points | std::views::transform(&Vec3::y));
    if (!ascending(x0, x1) || !ascending(y0, y1)) {
        fail(stage_, MathError::domain_error);
        return *this;
    }
    // Powers of coordinates from -1 to 1, which keeps the columns apart.
    const auto basis = [=, lx = x0, hx = x1, ly = y0, hy = y1](double x, double y) {
        const double u = 2.0 * (x - lx) / (hx - lx) - 1.0;
        const double v = 2.0 * (y - ly) / (hy - ly) - 1.0;
        std::vector<double> row;
        double left = 1.0;
        for (std::size_t i = 0; i <= degree; ++i) {
            double both = left;
            for (std::size_t j = 0; i + j <= degree; ++j) {
                row.push_back(both);
                both *= v;
            }
            left *= u;
        }
        return row;
    };
    std::vector<std::vector<double>> rows;
    std::vector<double> heights;
    for (const Vec3& p : points) {
        rows.push_back(basis(p.x, p.y));
        heights.push_back(p.z);
    }
    settle(stage_, RealMatrix::from_rows(rows)
                       .and_then([&](const RealMatrix& a) { return minimum_norm_least_squares(a, heights, 0.0); })
                       .transform([&, lx = x0, hx = x1, ly = y0, hy = y1](const auto& solved) {
                           surface(
                               [&](double x, double y) {
                                   const std::vector<double> row = basis(x, y);
                                   return std::inner_product(row.begin(), row.end(), solved.x.begin(), 0.0);
                               },
                               lx, hx, ly, hy, look, 25);
                       }));
    return *this;
}

}  // namespace nimblecas::space_plot
