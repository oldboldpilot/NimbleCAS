// Surfaces and isosurfaces, in an orthographic view drawn back to front.
// @author Olumuyiwa Oluwasanmi

module nimblecas.plot;

import std;
import nimblecas.core;
import nimblecas.graphics;

namespace nimblecas::plot {

namespace {

using graphics::Anchor;
using graphics::Color;
using graphics::Line;
using graphics::Point;
using graphics::Polygon;
using graphics::Scene;
using graphics::Style;
using graphics::Text;

struct Space {
    double x;
    double y;
    double z;
};

// The box [-1,1] x [-1,1] x [-0.7,0.7] seen from the direction of the view.
struct Projection {
    double sin_a;
    double cos_a;
    double sin_e;
    double cos_e;
    Point centre;
    double size;

    [[nodiscard]] auto screen(Space p) const -> Point {
        const double across = -p.x * sin_a + p.y * cos_a;
        const double up = -(p.x * cos_a + p.y * sin_a) * sin_e + p.z * cos_e;
        return {centre.x + size * across, centre.y - size * up};
    }
    // Larger is nearer to the viewer.
    [[nodiscard]] auto depth(Space p) const -> double {
        return (p.x * cos_a + p.y * sin_a) * cos_e + p.z * sin_e;
    }
};

constexpr double kTall = 0.7;

struct Stage {
    Scene scene;
    Projection view;
    Theme colors;
};

auto stage(const View& view, const Options& o) -> Result<Stage> {
    if (!(o.width >= 160.0 && o.width <= 4096.0 && o.height >= 120.0 && o.height <= 4096.0) ||
        !(std::abs(view.azimuth) <= 3600.0) || !(view.elevation >= 0.0 && view.elevation <= 90.0) ||
        !colormap(o.colormap, 0.0)) {
        return make_error<Stage>(MathError::domain_error);
    }
    const double a = view.azimuth * std::numbers::pi / 180.0;
    const double e = view.elevation * std::numbers::pi / 180.0;
    const double top = o.title.empty() ? 8.0 : 30.0;
    Projection p{std::sin(a), std::cos(a), std::sin(e), std::cos(e), {o.width / 2.0, top + (o.height - top) / 2.0}, 1.0};
    // The box, turned any way about the vertical, is within 1.42 across and 2.2 up.
    p.size = std::min((o.width - 90.0) / 2.9, (o.height - top - 50.0) / 2.6);
    const Theme colors = theme(o.dark);
    Stage out{{.width = o.width, .height = o.height, .background = colors.background, .title = o.title,
               .elements = {}},
              p,
              colors};
    if (!o.title.empty()) {
        put_label(out.scene, {.at = {o.width / 2.0, 20.0}, .text = o.title, .size = 14.0, .color = colors.ink,
                              .anchor = Anchor::middle});
    }
    return out;
}

struct Limits {
    double lo;
    double hi;
    [[nodiscard]] auto unit(double v) const -> double { return (v - lo) / (hi - lo); }
    [[nodiscard]] auto box(double v) const -> double { return 2.0 * unit(v) - 1.0; }
};

auto limits(double lo, double hi) -> Limits {
    if (hi - lo >= std::max(std::max(std::abs(lo), std::abs(hi)) * 1e-9, 1e-290)) {
        return {lo, hi};
    }
    const double pad = std::max(std::abs(lo) * 0.5, 1.0);
    return {lo - pad, hi + pad};
}

// The floor grid and the two back walls, then, after the surface, the near edges with their ticks.
auto draw_walls(Stage& s) -> void {
    const Projection& v = s.view;
    const double back_x = v.cos_a >= 0.0 ? -1.0 : 1.0;
    const double back_y = v.sin_a >= 0.0 ? -1.0 : 1.0;
    const Style faint = Style::stroked(s.colors.faint, 1.0);
    for (const double t : {-1.0, -0.5, 0.0, 0.5, 1.0}) {
        s.scene.add(Line{v.screen({t, -1, -kTall}), v.screen({t, 1, -kTall}), faint});
        s.scene.add(Line{v.screen({-1, t, -kTall}), v.screen({1, t, -kTall}), faint});
        s.scene.add(Line{v.screen({back_x, t, -kTall}), v.screen({back_x, t, kTall}), faint});
        s.scene.add(Line{v.screen({t, back_y, -kTall}), v.screen({t, back_y, kTall}), faint});
        s.scene.add(Line{v.screen({back_x, -1, t * kTall}), v.screen({back_x, 1, t * kTall}), faint});
        s.scene.add(Line{v.screen({-1, back_y, t * kTall}), v.screen({1, back_y, t * kTall}), faint});
    }
}

auto draw_axes(Stage& s, const Limits& x, const Limits& y, const Limits& z, const Options& o) -> void {
    const Projection& v = s.view;
    const double near_x = v.cos_a >= 0.0 ? 1.0 : -1.0;
    const double near_y = v.sin_a >= 0.0 ? 1.0 : -1.0;
    const Style ink = Style::stroked(s.colors.ink, 1.0);
    const auto put = [&](Point at, const std::string& text, double size) {
        put_label(s.scene, {.at = {at.x, at.y + size * 0.35}, .text = graphics::fit_text(text, size, 120.0),
                            .size = size, .color = s.colors.ink, .anchor = Anchor::middle});
    };
    const auto numbers = [&](const Limits& range, const auto& place) {
        for (const double t : {0.0, 0.5, 1.0}) {
            put(place(2.0 * t - 1.0), short_number(std::lerp(range.lo, range.hi, t), 3), 10.0);
        }
    };
    s.scene.add(Line{v.screen({-1, near_y, -kTall}), v.screen({1, near_y, -kTall}), ink});
    s.scene.add(Line{v.screen({near_x, -1, -kTall}), v.screen({near_x, 1, -kTall}), ink});
    numbers(x, [&](double t) { return v.screen({t * 0.9, near_y * 1.22, -kTall - 0.08}); });
    numbers(y, [&](double t) { return v.screen({near_x * 1.22, t * 0.9, -kTall - 0.08}); });
    put(v.screen({0, near_y * 1.55, -kTall - 0.1}), o.x_label.empty() ? "x" : o.x_label, 12.0);
    put(v.screen({near_x * 1.55, 0, -kTall - 0.1}), o.y_label.empty() ? "y" : o.y_label, 12.0);
    // The vertical edge at the left of the picture.
    std::array<Space, 4> posts{{{-1, -1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 1, 0}}};
    const Space left = std::ranges::min(posts, {}, [&](Space p) { return v.screen(p).x; });
    s.scene.add(Line{v.screen({left.x, left.y, -kTall}), v.screen({left.x, left.y, kTall}), ink});
    for (const double t : {0.0, 0.5, 1.0}) {
        const Point at = v.screen({left.x, left.y, kTall * (2.0 * t - 1.0)});
        put_label(s.scene, {.at = {at.x - 6.0, at.y + 4.0}, .text = short_number(std::lerp(z.lo, z.hi, t), 3),
                            .size = 10.0, .color = s.colors.ink, .anchor = Anchor::end});
    }
}

// A colour darkened by the angle between the face and the light.
auto shade(Color c, const std::array<Space, 3>& t) -> Color {
    const Space a{t[1].x - t[0].x, t[1].y - t[0].y, t[1].z - t[0].z};
    const Space b{t[2].x - t[0].x, t[2].y - t[0].y, t[2].z - t[0].z};
    const Space n{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    const double length = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
    const double facing = length > 0.0 ? std::abs(n.x * 0.32 - n.y * 0.24 + n.z * 0.92) / length : 1.0;
    const double light = 0.55 + 0.45 * std::min(facing, 1.0);
    const auto scale = [light](std::uint8_t v) { return static_cast<std::uint8_t>(v * light + 0.50003); };
    return {scale(c.r), scale(c.g), scale(c.b), c.a};
}

// The indices 0 .. count-1, from the far end to the near one.
auto back_to_front(std::size_t count, double direction) -> std::vector<std::size_t> {
    std::vector<std::size_t> out(count);
    std::ranges::iota(out, std::size_t{0});
    if (direction < 0.0) {
        std::ranges::reverse(out);
    }
    return out;
}

}  // namespace

auto surface_plot(const Grid& g, const View& view, const Options& o, bool wireframe) -> Result<Scene> {
    if (g.columns > kMaxSurfaceGrid || g.rows > kMaxSurfaceGrid) {
        return make_error<Scene>(MathError::not_implemented);
    }
    if (g.columns < 2 || g.rows < 2 || g.values.size() != g.columns * g.rows || !usable(g.x0) || !usable(g.x1) ||
        !usable(g.y0) || !usable(g.y1) || !(g.x0 < g.x1) || !(g.y0 < g.y1)) {
        return make_error<Scene>(MathError::domain_error);
    }
    double least = 0.0;
    double most = 0.0;
    bool seen = false;
    for (const double v : g.values) {
        if (usable(v)) {
            least = seen ? std::min(least, v) : v;
            most = seen ? std::max(most, v) : v;
            seen = true;
        }
    }
    auto made = stage(view, o);
    if (!made) {
        return make_error<Scene>(made.error());
    }
    Stage& s = *made;
    const Limits x = limits(g.x0, g.x1);
    const Limits y = limits(g.y0, g.y1);
    const Limits z = limits(least, most);
    draw_walls(s);
    const auto point = [&](std::size_t i, std::size_t j) {
        return Space{x.box(g.x(i)), y.box(g.y(j)), kTall * z.box(g.at(i, j))};
    };
    for (const std::size_t j : back_to_front(g.rows - 1, s.view.sin_a)) {
        for (const std::size_t i : back_to_front(g.columns - 1, s.view.cos_a)) {
            const std::array<double, 4> h{g.at(i, j), g.at(i + 1, j), g.at(i + 1, j + 1), g.at(i, j + 1)};
            if (!std::ranges::all_of(h, usable)) {
                continue;
            }
            const std::array<Space, 4> c{point(i, j), point(i + 1, j), point(i + 1, j + 1), point(i, j + 1)};
            const double mean = z.unit(0.25 * h[0] + 0.25 * h[1] + 0.25 * h[2] + 0.25 * h[3]);
            Color color = wireframe ? s.colors.background
                                    : colormap(o.colormap, std::clamp(mean, 0.0, 1.0)).value_or(Color{});
            if (!wireframe) {
                color = shade(color, {c[0], c[1], c[2]});
            }
            const Color mesh = wireframe ? s.colors.ink : Color{0, 0, 0, 90};
            Polygon cell{.points = {}, .style = {.fill = color, .stroke = mesh, .width = 0.5, .dash = {}}};
            for (const Space& p : c) {
                cell.points.push_back(s.view.screen(p));
            }
            s.scene.add(std::move(cell));
        }
    }
    draw_axes(s, x, y, z, o);
    return std::move(s.scene);
}

auto isosurface_plot(const std::function<double(double, double, double)>& f, const Box3& box, double level,
                     std::size_t cells, const View& view, const Options& o) -> Result<Scene> {
    if (cells > 64) {
        return make_error<Scene>(MathError::not_implemented);
    }
    const auto side = [](double a, double b) { return usable(a) && usable(b) && a < b; };
    if (cells < 2 || !usable(level) || !side(box.x0, box.x1) || !side(box.y0, box.y1) || !side(box.z0, box.z1)) {
        return make_error<Scene>(MathError::domain_error);
    }
    auto made = stage(view, o);
    if (!made) {
        return make_error<Scene>(made.error());
    }
    Stage& s = *made;
    const Limits x = limits(box.x0, box.x1);
    const Limits y = limits(box.y0, box.y1);
    const Limits z = limits(box.z0, box.z1);
    draw_walls(s);
    const std::size_t n = cells + 1;
    const auto part = [cells](std::size_t i) { return static_cast<double>(i) / static_cast<double>(cells); };
    std::vector<double> values;
    values.reserve(n * n * n);
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                values.push_back(f(std::lerp(box.x0, box.x1, part(i)), std::lerp(box.y0, box.y1, part(j)),
                                   std::lerp(box.z0, box.z1, part(k))) -
                                 level);
            }
        }
    }
    const auto value = [&](std::size_t i, std::size_t j, std::size_t k) {
        const std::size_t index = (k * n + j) * n + i;
        return values[index];
    };
    // Six tetrahedra about the diagonal from corner 0 to corner 6.
    constexpr std::array<std::array<std::size_t, 4>, 6> tetrahedra{
        {{0, 1, 2, 6}, {0, 2, 3, 6}, {0, 3, 7, 6}, {0, 7, 4, 6}, {0, 4, 5, 6}, {0, 5, 1, 6}}};
    std::size_t triangles = 0;
    struct Face {
        double depth;
        std::array<Space, 3> corners;
    };
    for (const std::size_t k : back_to_front(cells, s.view.sin_e)) {
        for (const std::size_t j : back_to_front(cells, s.view.sin_a)) {
            for (const std::size_t i : back_to_front(cells, s.view.cos_a)) {
                const std::array<std::array<std::size_t, 3>, 8> at{{{i, j, k},
                                                                    {i + 1, j, k},
                                                                    {i + 1, j + 1, k},
                                                                    {i, j + 1, k},
                                                                    {i, j, k + 1},
                                                                    {i + 1, j, k + 1},
                                                                    {i + 1, j + 1, k + 1},
                                                                    {i, j + 1, k + 1}}};
                std::array<double, 8> w{};
                std::array<Space, 8> p{};
                for (std::size_t c = 0; c < 8; ++c) {
                    const auto& [a, b, d] = at.at(c);
                    w.at(c) = value(a, b, d);
                    p.at(c) = {2.0 * part(a) - 1.0, 2.0 * part(b) - 1.0, kTall * (2.0 * part(d) - 1.0)};
                }
                if (!std::ranges::all_of(w, usable) || std::ranges::all_of(w, [](double v) { return v >= 0.0; }) ||
                    std::ranges::all_of(w, [](double v) { return v < 0.0; })) {
                    continue;
                }
                std::vector<Face> faces;
                const auto cross = [&](std::size_t a, std::size_t b) {
                    const double t = std::clamp(w.at(a) / (w.at(a) - w.at(b)), 0.0, 1.0);
                    return Space{std::lerp(p.at(a).x, p.at(b).x, t), std::lerp(p.at(a).y, p.at(b).y, t),
                                 std::lerp(p.at(a).z, p.at(b).z, t)};
                };
                const auto face = [&](Space a, Space b, Space c) {
                    faces.push_back({s.view.depth(a) + s.view.depth(b) + s.view.depth(c), {a, b, c}});
                };
                for (const auto& tet : tetrahedra) {
                    std::vector<std::size_t> up;
                    std::vector<std::size_t> down;
                    for (const std::size_t c : tet) {
                        (w.at(c) >= 0.0 ? up : down).push_back(c);
                    }
                    if (up.size() == 1 || down.size() == 1) {
                        const auto& one = up.size() == 1 ? up : down;
                        const auto& rest = up.size() == 1 ? down : up;
                        face(cross(one[0], rest[0]), cross(one[0], rest[1]), cross(one[0], rest[2]));
                    } else if (up.size() == 2) {
                        const Space a = cross(up[0], down[0]);
                        const Space b = cross(up[0], down[1]);
                        const Space c = cross(up[1], down[1]);
                        const Space d = cross(up[1], down[0]);
                        face(a, b, c);
                        face(a, c, d);
                    }
                }
                std::ranges::stable_sort(faces, {}, &Face::depth);
                triangles += faces.size();
                if (triangles > 60'000) {
                    return make_error<Scene>(MathError::not_implemented);
                }
                for (const Face& t : faces) {
                    const double height = (t.corners[0].z + t.corners[1].z + t.corners[2].z) / (6.0 * kTall) + 0.5;
                    const Color color = shade(
                        colormap(o.colormap, std::clamp(height, 0.0, 1.0)).value_or(Color{}), t.corners);
                    // The outline in the fill colour closes the hairlines between triangles.
                    s.scene.add(Polygon{.points = {s.view.screen(t.corners[0]), s.view.screen(t.corners[1]),
                                                   s.view.screen(t.corners[2])},
                                        .style = {.fill = color, .stroke = color, .width = 0.6, .dash = {}}});
                }
            }
        }
    }
    draw_axes(s, x, y, z, o);
    return std::move(s.scene);
}

}  // namespace nimblecas::plot
