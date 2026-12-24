// Exact polyhedra.
// @author Olumuyiwa Oluwasanmi

module nimblecas.polyhedra;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.computational_geometry.place;
import nimblecas.plane_geometry;
import nimblecas.polygon_geometry;
import nimblecas.root_sums;
import nimblecas.space_geometry;

namespace nimblecas::geometry {

namespace {

using Points = std::vector<SpacePoint>;
using Face = std::vector<std::size_t>;
using Pair = std::pair<std::size_t, std::size_t>;
constexpr std::size_t kMostCorners = 2000;
constexpr std::size_t kMostFaceCorners = 10000;
constexpr std::size_t kMostPoints = 1000;
constexpr std::size_t kHighestDegree = 12;

template <class T>
auto outside_domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto number(std::int64_t n) -> RootSum { return RootSum::from_int(n); }
auto fraction(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto plus(const SpacePoint& p, const SpacePoint& q) -> SpacePoint { return {.x = p.x + q.x, .y = p.y + q.y, .z = p.z + q.z}; }
auto minus(const SpacePoint& p, const SpacePoint& q) -> SpacePoint { return {.x = p.x - q.x, .y = p.y - q.y, .z = p.z - q.z}; }
auto times(const SpacePoint& p, const RootSum& s) -> SpacePoint { return {.x = p.x * s, .y = p.y * s, .z = p.z * s}; }
auto none(const SpacePoint& p) -> bool { return p == SpacePoint{}; }
auto before(const SpacePoint& p, const SpacePoint& q) -> bool {
    const auto x = p.x <=> q.x;
    const auto y = p.y <=> q.y;
    return x != 0 ? x < 0 : y != 0 ? y < 0 : p.z < q.z;
}

// f(corner, next corner) for each side of a face.
auto each_side(const Face& face, const auto& f) -> void {
    std::size_t last = face.back();
    for (const std::size_t corner : face) {
        f(last, corner);
        last = corner;
    }
}

// ---- What a checked polyhedron has -------------------------------------------------------------

struct Frame {
    Points normals;                     // of the faces, to the outside, of twice their area
    std::map<Pair, std::size_t> sides;  // the face at each side
};
auto normal_of(const Polyhedron& p, const Face& face) -> SpacePoint {
    SpacePoint sum;
    const SpacePoint& start = p.corners[face.front()];
    each_side(face, [&](std::size_t a, std::size_t b) { sum = plus(sum, space_cross(minus(p.corners[a], start), minus(p.corners[b], start))); });
    return sum;
}
auto frame_of(const Polyhedron& p) -> Result<Frame> {
    std::size_t count = 0;
    for (const Face& face : p.faces) {
        count += face.size();
    }
    if (p.corners.size() > kMostCorners || count > kMostFaceCorners || std::ranges::any_of(p.faces, [](const Face& face) { return face.size() > kMostCorners; })) {
        return make_error<Frame>(MathError::overflow);
    }
    Frame frame;
    bool good = !p.faces.empty();
    for (std::size_t i = 0; i < p.faces.size() && good; ++i) {
        const Face& face = p.faces[i];
        good = face.size() >= 3 && std::ranges::all_of(face, [&](std::size_t c) { return c < p.corners.size(); });
        if (!good) {
            break;
        }
        const SpacePoint normal = normal_of(p, face);
        const RootSum height = space_dot(normal, p.corners[face.front()]);
        good = !none(normal) && std::ranges::all_of(face, [&](std::size_t c) { return space_dot(normal, p.corners[c]) == height; });
        each_side(face, [&](std::size_t a, std::size_t b) { good = good && a != b && frame.sides.try_emplace(Pair{a, b}, i).second; });
        frame.normals.push_back(normal);
    }
    good = good && std::ranges::all_of(frame.sides, [&](const auto& side) { return frame.sides.contains(Pair{side.first.second, side.first.first}); });
    return good ? Result<Frame>{std::move(frame)} : outside_domain<Frame>();
}
// The face at a side that is known to be there.
auto face_at(const Frame& frame, std::size_t a, std::size_t b) -> std::size_t {
    const auto found = frame.sides.find(Pair{a, b});
    return found == frame.sides.end() ? 0 : found->second;
}
auto convex(const Polyhedron& p, const Frame& frame) -> bool {
    std::vector<bool> used(p.corners.size(), false);
    for (std::size_t i = 0; i < p.faces.size(); ++i) {
        const Face& face = p.faces[i];
        const SpacePoint& normal = frame.normals[i];
        std::vector<bool> own(p.corners.size(), false);
        for (const std::size_t c : face) {
            own[c] = true;
            used[c] = true;
        }
        const SpacePoint& start = p.corners[face.front()];
        for (std::size_t c = 0; c < p.corners.size(); ++c) {
            if (!own[c] && space_dot(normal, minus(p.corners[c], start)).sign() >= 0) {
                return false;
            }
        }
        // The other corners of the face are to the left of each side: it turns once, and to the left.
        bool left = true;
        each_side(face, [&](std::size_t a, std::size_t b) {
            const SpacePoint inward = space_cross(normal, minus(p.corners[b], p.corners[a]));
            left = left && std::ranges::all_of(face, [&](std::size_t c) { return c == a || c == b || space_dot(inward, minus(p.corners[c], p.corners[a])).sign() > 0; });
        });
        if (!left) {
            return false;
        }
    }
    return std::ranges::all_of(used, std::identity{});
}
// The faces round a corner, to the left as seen from outside, from that at the side to a given corner on;
// each with the other end of its second edge there.
auto ring(const Polyhedron& p, const Frame& frame, std::size_t corner, std::size_t start) -> std::vector<Pair> {
    std::vector<Pair> out;
    std::size_t to = start;
    do {
        const std::size_t at = face_at(frame, corner, to);
        const Face& face = p.faces[at];
        std::size_t next = to;
        std::size_t two_back = *std::next(face.rbegin());
        each_side(face, [&](std::size_t a, std::size_t b) {
            next = a == corner && b == to ? two_back : next;
            two_back = a;
        });
        out.emplace_back(at, next);
        to = next;
    } while (to != start);
    return out;
}

// ---- Hull --------------------------------------------------------------------------------------

// Wrapping: from one face over each of its edges to the next.
struct Wrap {
    const Points& points;
    std::vector<Face> faces;
    std::map<Pair, std::size_t> sides;
    bool whole = true;  // each face has an area, and each side is in one face

    // The corners of the hull of the points on the plane through a, across the normal, turning to the
    // left as seen from its tip. All other points are on the other side.
    [[nodiscard]] auto face_on(const SpacePoint& a, const SpacePoint& normal) const -> Face {
        Face on;
        for (std::size_t i = 0; i < points.size(); ++i) {
            if (space_dot(normal, minus(points[i], a)).is_zero()) {
                on.push_back(i);
            }
        }
        // points are sorted, so that the first one is a corner.
        Face face;
        std::size_t at = on.front();
        do {
            face.push_back(at);
            std::size_t next = at == on.front() ? on.back() : on.front();
            for (const std::size_t i : on) {
                const SpacePoint step = minus(points[next], points[at]);
                const SpacePoint other = minus(points[i], points[at]);
                const int turn = space_dot(normal, space_cross(step, other)).sign();
                if (turn < 0 || (turn == 0 && space_dot(minus(other, step), step).sign() > 0)) {
                    next = i;
                }
            }
            at = next;
        } while (at != on.front() && face.size() < on.size());
        return face;
    }
    // The normal of the face over the edge from a along u, if all points are on one side of a plane
    // through the edge with this normal. Nothing if they are all on it.
    [[nodiscard]] auto turned(const SpacePoint& a, const SpacePoint& u, const SpacePoint& normal) const -> std::optional<SpacePoint> {
        std::optional<SpacePoint> best;
        for (const SpacePoint& p : points) {
            const SpacePoint v = minus(p, a);
            if (space_dot(normal, v).is_zero()) {
                continue;
            }
            if (!best || space_dot(*best, v).sign() > 0) {
                best = space_cross(u, v);
            }
        }
        return best;
    }
    auto add(Face face) -> void {
        const std::size_t index = faces.size();
        each_side(face, [&](std::size_t a, std::size_t b) { whole = sides.try_emplace(Pair{a, b}, index).second && whole; });
        whole = whole && face.size() >= 3;
        faces.push_back(std::move(face));
    }
};

// ---- Measures ----------------------------------------------------------------------------------

// f(a, b, c) for the triangles of a fan in each face.
auto each_triangle(const Polyhedron& p, const auto& f) -> void {
    for (const Face& face : p.faces) {
        for (std::size_t i = 2; i < face.size(); ++i) {
            const std::size_t last = i - 1;
            f(p.corners[face.front()], p.corners[face[last]], p.corners[face[i]]);
        }
    }
}
// A form in three barycentric coordinates: its coefficients by the first two exponents.
using Form = std::vector<std::vector<RootSum>>;
auto times_linear(const Form& f, const std::array<RootSum, 3>& a) -> Form {
    Form out;
    for (std::size_t p = 0; p <= f.size(); ++p) {
        out.emplace_back(f.size() + 1 - p);
    }
    for (std::size_t p = 0; p < f.size(); ++p) {
        for (std::size_t q = 0; q < f[p].size(); ++q) {
            const std::size_t more_p = p + 1;
            const std::size_t more_q = q + 1;
            out[more_p][q] = out[more_p][q] + f[p][q] * a[0];
            out[p][more_q] = out[p][more_q] + f[p][q] * a[1];
            out[p][q] = out[p][q] + f[p][q] * a[2];
        }
    }
    return out;
}
auto factorial(std::size_t n) -> std::int64_t {
    std::int64_t f = 1;
    for (std::size_t i = 2; i <= n; ++i) {
        f *= static_cast<std::int64_t>(i);
    }
    return f;
}
// With the sign of the volume: each triangle makes a tetrahedron with the origin, where the integral of
// a product of powers of barycentric coordinates is known.
auto signed_moment(const Polyhedron& p, std::size_t i, std::size_t j, std::size_t k) -> RootSum {
    RootSum sum;
    each_triangle(p, [&](const SpacePoint& a, const SpacePoint& b, const SpacePoint& c) {
        const RootSum volume = six_volumes(SpacePoint{}, a, b, c);
        if (volume.is_zero()) {
            return;
        }
        Form form{{number(1)}};
        for (std::size_t n = 0; n < i; ++n) {
            form = times_linear(form, {a.x, b.x, c.x});
        }
        for (std::size_t n = 0; n < j; ++n) {
            form = times_linear(form, {a.y, b.y, c.y});
        }
        for (std::size_t n = 0; n < k; ++n) {
            form = times_linear(form, {a.z, b.z, c.z});
        }
        RootSum part;
        for (std::size_t s = 0; s < form.size(); ++s) {
            for (std::size_t t = 0; t < form[s].size(); ++t) {
                part = part + form[s][t].scale(BigRational::from_int(factorial(s) * factorial(t) * factorial(form.size() - 1 - s - t)));
            }
        }
        sum = sum + volume * part;
    });
    return sum.scale(fraction(1, factorial(i + j + k + 3)));
}

// ---- Uniform solids ----------------------------------------------------------------------------

// A corner a + b r for each coordinate, where r is the square root of 2 or the golden ratio.
struct Mixed {
    std::int64_t whole = 0;
    std::int64_t root = 0;
};
using Seed = std::array<Mixed, 3>;
enum class Swaps : std::uint8_t { cyclic, all };
enum class Signs : std::uint8_t { all, even };
struct Recipe {
    std::vector<Seed> seeds;
    bool golden = false;
    Swaps swaps = Swaps::cyclic;
    Signs signs = Signs::all;
};
auto recipe_of(UniformSolid solid) -> Recipe {
    constexpr Mixed zero{};
    constexpr Mixed one{.whole = 1, .root = 0};
    constexpr Mixed two{.whole = 2, .root = 0};
    constexpr Mixed three{.whole = 3, .root = 0};
    constexpr Mixed f{.whole = 0, .root = 1};         // the golden ratio
    constexpr Mixed inverse{.whole = -1, .root = 1};  // 1 / f
    constexpr Mixed square{.whole = 1, .root = 1};    // f^2, or 1 + sqrt(2)
    constexpr Mixed cube{.whole = 1, .root = 2};      // f^3, or 1 + 2 sqrt(2)
    constexpr Mixed twice{.whole = 0, .root = 2};
    constexpr Mixed longer{.whole = 2, .root = 1};
    switch (solid) {
        case UniformSolid::tetrahedron: return {.seeds = {{one, one, one}}, .signs = Signs::even};
        case UniformSolid::cube: return {.seeds = {{one, one, one}}};
        case UniformSolid::octahedron: return {.seeds = {{one, zero, zero}}};
        case UniformSolid::dodecahedron: return {.seeds = {{one, one, one}, {zero, inverse, f}}, .golden = true};
        case UniformSolid::icosahedron: return {.seeds = {{zero, one, f}}, .golden = true};
        case UniformSolid::truncated_tetrahedron: return {.seeds = {{three, one, one}}, .signs = Signs::even};
        case UniformSolid::cuboctahedron: return {.seeds = {{one, one, zero}}};
        case UniformSolid::truncated_cube: return {.seeds = {{one, square, square}}};
        case UniformSolid::truncated_octahedron: return {.seeds = {{zero, one, two}}, .swaps = Swaps::all};
        case UniformSolid::rhombicuboctahedron: return {.seeds = {{one, one, square}}};
        case UniformSolid::truncated_cuboctahedron: return {.seeds = {{one, square, cube}}, .swaps = Swaps::all};
        case UniformSolid::icosidodecahedron: return {.seeds = {{zero, zero, twice}, {one, f, square}}, .golden = true};
        case UniformSolid::truncated_dodecahedron: return {.seeds = {{zero, inverse, longer}, {inverse, f, twice}, {f, two, square}}, .golden = true};
        case UniformSolid::truncated_icosahedron: return {.seeds = {{zero, one, Mixed{.whole = 0, .root = 3}}, {one, longer, twice}, {f, two, cube}}, .golden = true};
        case UniformSolid::rhombicosidodecahedron: return {.seeds = {{one, one, cube}, {square, f, twice}, {longer, zero, square}}, .golden = true};
        case UniformSolid::truncated_icosidodecahedron:
            return {.seeds = {{inverse, inverse, Mixed{.whole = 3, .root = 1}}, {Mixed{.whole = -2, .root = 2}, f, cube}, {inverse, square, Mixed{.whole = -1, .root = 3}}, {Mixed{.whole = -1, .root = 2}, two, longer}, {f, three, twice}}, .golden = true};
    }
    return {};
}

auto positive(std::span<const PlanePoint> base) -> Result<std::vector<PlanePoint>> {
    return is_simple_outline(base).and_then([&](bool simple) {
        return simple ? polygon_area(base).transform([&](const RootSum& area) {
            std::vector<PlanePoint> out(base.begin(), base.end());
            if (area.sign() < 0) {
                std::ranges::reverse(out);
            }
            return out;
        })
                      : outside_domain<std::vector<PlanePoint>>();
    });
}
// The faces turned round.
auto turned_over(Polyhedron p) -> Polyhedron {
    for (Face& face : p.faces) {
        std::ranges::reverse(face);
    }
    return p;
}

}  // namespace

// ---- Making polyhedra --------------------------------------------------------------------------

auto convex_polyhedron(std::span<const SpacePoint> points) -> Result<Polyhedron> {
    if (points.size() > kMostPoints) {
        return make_error<Polyhedron>(MathError::overflow);
    }
    if (on_one_plane(points)) {
        return outside_domain<Polyhedron>();
    }
    Points sorted(points.begin(), points.end());
    std::ranges::sort(sorted, before);
    const auto same = std::ranges::unique(sorted);
    sorted.erase(same.begin(), same.end());
    Wrap wrap{.points = sorted, .faces = {}, .sides = {}, .whole = true};

    // All points are at x >= that of the first one, and on this plane at y >= that too. From it turn about
    // the line through the first point along z, and then, if only a line is on the plane found, about that line.
    const SpacePoint& first = sorted.front();
    const SpacePoint wall{.x = number(-1), .y = {}, .z = {}};
    const SpacePoint down{.x = {}, .y = {}, .z = number(-1)};
    SpacePoint normal = wrap.turned(first, down, wall).value_or(wall);
    Points on;
    std::ranges::copy_if(sorted, std::back_inserter(on), [&](const SpacePoint& p) { return space_dot(normal, minus(p, first)).is_zero(); });
    if (on_one_space_line(on)) {
        normal = wrap.turned(first, minus(on.back(), first), normal).value_or(normal);
    }
    wrap.add(wrap.face_on(first, normal));
    for (std::size_t i = 0; i < wrap.faces.size() && wrap.whole; ++i) {
        const Face face = wrap.faces[i];
        const SpacePoint& start = sorted[face[0]];
        const SpacePoint out = space_cross(minus(sorted[face[1]], start), minus(sorted[face[2]], start));
        each_side(face, [&](std::size_t a, std::size_t b) {
            if (!wrap.sides.contains(Pair{b, a})) {
                const auto next = wrap.turned(sorted[b], minus(sorted[a], sorted[b]), out);
                wrap.add(wrap.face_on(sorted[b], next.value_or(out)));
            }
        });
    }

    if (!wrap.whole) {
        return make_error<Polyhedron>(MathError::not_implemented);  // a check: no points are known for it
    }

    // Number the corners as they were given.
    Polyhedron result;
    std::vector<std::size_t> place(sorted.size(), sorted.size());
    std::vector<bool> corner(sorted.size(), false);
    for (const Face& face : wrap.faces) {
        for (const std::size_t c : face) {
            corner[c] = true;
        }
    }
    for (const SpacePoint& p : points) {
        const auto at = static_cast<std::size_t>(std::ranges::lower_bound(sorted, p, before) - sorted.begin());
        if (corner[at] && place[at] == sorted.size()) {
            place[at] = result.corners.size();
            result.corners.push_back(p);
        }
    }
    for (Face& face : wrap.faces) {
        for (std::size_t& c : face) {
            c = place[c];
        }
    }
    result.faces = std::move(wrap.faces);
    return result;
}
auto uniform_solid(UniformSolid solid) -> Result<Polyhedron> {
    const Recipe recipe = recipe_of(solid);
    return RootSum::root_of(BigRational::from_int(recipe.golden ? 5 : 2)).and_then([&](const RootSum& root) {
        const RootSum r = recipe.golden ? (root + number(1)).scale(fraction(1, 2)) : root;
        const auto value = [&](const Mixed& m) { return number(m.whole) + r.scale(BigRational::from_int(m.root)); };
        Points points;
        const auto with_signs = [&](const RootSum& x, const RootSum& y, const RootSum& z) {
            for (const int signs : std::views::iota(0, 8)) {
                const bool a = signs % 2 == 1;
                const bool b = signs / 2 % 2 == 1;
                const bool c = signs / 4 == 1;
                if (recipe.signs == Signs::all || (a != b) == c) {
                    points.push_back({.x = a ? -x : x, .y = b ? -y : y, .z = c ? -z : z});
                }
            }
        };
        const auto turned = [&](const RootSum& x, const RootSum& y, const RootSum& z) {
            with_signs(x, y, z);
            with_signs(y, z, x);
            with_signs(z, x, y);
        };
        for (const Seed& seed : recipe.seeds) {
            const auto [x, y, z] = std::array{value(seed[0]), value(seed[1]), value(seed[2])};
            turned(x, y, z);
            if (recipe.swaps == Swaps::all) {
                turned(y, x, z);
            }
        }
        return convex_polyhedron(points);
    });
}
auto prism_over(std::span<const PlanePoint> base, const RootSum& height) -> Result<Polyhedron> {
    if (height.is_zero()) {
        return outside_domain<Polyhedron>();
    }
    return positive(base).and_then([&](const std::vector<PlanePoint>& outline) -> Result<Polyhedron> {
        const std::size_t n = outline.size();
        if (n > kMostCorners / 2) {
            return make_error<Polyhedron>(MathError::overflow);
        }
        Polyhedron p;
        for (const RootSum& z : {RootSum{}, height}) {
            std::ranges::transform(outline, std::back_inserter(p.corners), [&](const PlanePoint& a) { return SpacePoint{.x = a.x, .y = a.y, .z = z}; });
        }
        Face bottom(n);
        std::ranges::iota(bottom, std::size_t{0});
        Face top(n);
        std::ranges::iota(top, n);
        each_side(bottom, [&](std::size_t a, std::size_t b) { p.faces.push_back({a, b, b + n, a + n}); });
        std::ranges::reverse(bottom);
        p.faces.push_back(std::move(bottom));
        p.faces.push_back(std::move(top));
        return height.sign() > 0 ? p : turned_over(std::move(p));
    });
}
auto pyramid_over(std::span<const PlanePoint> base, const SpacePoint& apex) -> Result<Polyhedron> {
    if (apex.z.is_zero()) {
        return outside_domain<Polyhedron>();
    }
    return positive(base).and_then([&](const std::vector<PlanePoint>& outline) -> Result<Polyhedron> {
        const std::size_t n = outline.size();
        if (n >= kMostCorners) {
            return make_error<Polyhedron>(MathError::overflow);
        }
        Polyhedron p;
        std::ranges::transform(outline, std::back_inserter(p.corners), [&](const PlanePoint& a) { return SpacePoint{.x = a.x, .y = a.y, .z = {}}; });
        p.corners.push_back(apex);
        Face bottom(n);
        std::ranges::iota(bottom, std::size_t{0});
        each_side(bottom, [&](std::size_t a, std::size_t b) { p.faces.push_back({a, b, n}); });
        std::ranges::reverse(bottom);
        p.faces.push_back(std::move(bottom));
        return apex.z.sign() > 0 ? p : turned_over(std::move(p));
    });
}
auto parallelepiped(const SpacePoint& origin, const SpacePoint& u, const SpacePoint& v, const SpacePoint& w) -> Result<Polyhedron> {
    const int sense = six_volumes(SpacePoint{}, u, v, w).sign();
    if (sense == 0) {
        return outside_domain<Polyhedron>();
    }
    // The corner a + 2 b + 4 c is origin + a u + b v + c w.
    Polyhedron p{.corners = {origin}, .faces = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}}};
    for (const SpacePoint& step : {u, v, w}) {
        const Points old = p.corners;
        std::ranges::transform(old, std::back_inserter(p.corners), [&](const SpacePoint& a) { return plus(a, step); });
    }
    return sense > 0 ? p : turned_over(std::move(p));
}
auto dual_polyhedron(const Polyhedron& p, const SpacePoint& centre) -> Result<Polyhedron> {
    return frame_of(p).and_then([&](const Frame& frame) {
        Result<Polyhedron> dual = convex(p, frame) ? Result<Polyhedron>{std::in_place} : outside_domain<Polyhedron>();
        for (std::size_t i = 0; i < p.faces.size() && dual; ++i) {
            const SpacePoint& normal = frame.normals[i];
            const RootSum height = space_dot(normal, minus(p.corners[p.faces[i].front()], centre));
            if (height.sign() <= 0) {
                return outside_domain<Polyhedron>();
            }
            dual = height.reciprocal().transform([&](const RootSum& r) {
                dual->corners.push_back(plus(centre, times(normal, r)));
                return *std::move(dual);
            });
        }
        return dual.transform([&](Polyhedron out) {
            for (std::size_t c = 0; c < p.corners.size(); ++c) {
                const auto start = frame.sides.lower_bound(Pair{c, 0});
                Face face;
                std::ranges::transform(ring(p, frame, c, start->first.second), std::back_inserter(face), [](const Pair& step) { return step.first; });
                out.faces.push_back(std::move(face));
            }
            return out;
        });
    });
}
auto truncated_polyhedron(const Polyhedron& p, const RootSum& t) -> Result<Polyhedron> {
    return frame_of(p).and_then([&](const Frame& frame) {
        if (t.sign() <= 0 || t + t > number(1) || !convex(p, frame)) {
            return outside_domain<Polyhedron>();
        }
        Points points;
        for (const auto& [side, face] : frame.sides) {
            points.push_back(space_point_between(p.corners[side.first], p.corners[side.second], t));
        }
        return convex_polyhedron(points);
    });
}

// ---- Shape -------------------------------------------------------------------------------------

auto polyhedron_edges(const Polyhedron& p) -> Result<std::vector<PolyhedronEdge>> {
    return frame_of(p).transform([](const Frame& frame) {
        std::vector<PolyhedronEdge> edges;
        for (const auto& [side, face] : frame.sides) {
            if (side.first < side.second) {
                edges.push_back({.corners = {side.first, side.second}, .faces = {face, face_at(frame, side.second, side.first)}});
            }
        }
        return edges;
    });
}
auto is_convex_polyhedron(const Polyhedron& p) -> Result<bool> {
    return frame_of(p).transform([&](const Frame& frame) { return convex(p, frame); });
}
auto place_in_polyhedron(const Polyhedron& p, const SpacePoint& at) -> Result<Place> {
    return frame_of(p).transform([&](const Frame& frame) {
        // Each face as a polygon in the two coordinates where it does not vanish, turning to the left if
        // its normal is positive in the third one.
        struct Flat {
            std::size_t axis = 0;
            std::vector<PlanePoint> outline;
        };
        const auto flat = [](const SpacePoint& a, std::size_t axis) {
            return axis == 0 ? PlanePoint{.x = a.y, .y = a.z} : axis == 1 ? PlanePoint{.x = a.z, .y = a.x} : PlanePoint{.x = a.x, .y = a.y};
        };
        std::vector<Flat> flats;
        for (std::size_t i = 0; i < p.faces.size(); ++i) {
            const SpacePoint& n = frame.normals[i];
            Flat f{.axis = !n.x.is_zero() ? std::size_t{0} : !n.y.is_zero() ? std::size_t{1} : std::size_t{2}, .outline = {}};
            std::ranges::transform(p.faces[i], std::back_inserter(f.outline), [&](std::size_t c) { return flat(p.corners[c], f.axis); });
            flats.push_back(std::move(f));
        }
        // How often face i goes round a point of its plane; nothing if it is on a side.
        const auto turns = [&](std::size_t i, const SpacePoint& q) -> std::optional<std::int64_t> {
            const auto counts = winding_counts(flats[i].outline, flat(q, flats[i].axis));
            return counts ? std::optional{counts->turns} : std::nullopt;
        };
        const auto height = [&](std::size_t i) { return space_dot(frame.normals[i], minus(p.corners[p.faces[i].front()], at)); };
        for (std::size_t i = 0; i < p.faces.size(); ++i) {
            if (height(i).is_zero() && turns(i, at) != 0) {
                return Place::boundary;
            }
        }
        // A ray through no side of a face: the direction (1, k, k^2) is on a plane for at most two k, so
        // that one is found.
        for (std::int64_t k = 1;; ++k) {
            const SpacePoint ray{.x = number(1), .y = number(k), .z = number(k * k)};
            std::int64_t count = 0;
            bool clear = true;
            for (std::size_t i = 0; i < p.faces.size() && clear; ++i) {
                const RootSum slope = space_dot(frame.normals[i], ray);
                const RootSum way = height(i);
                if (way.is_zero() || slope.sign() * way.sign() < 0) {
                    clear = !way.is_zero() || !slope.is_zero();
                    continue;
                }
                if (slope.is_zero()) {
                    continue;
                }
                const auto hit = way.divide(slope).transform([&](const RootSum& t) { return turns(i, plus(at, times(ray, t))); }).value_or(std::nullopt);
                clear = hit.has_value();
                const int third = (flats[i].axis == 0 ? frame.normals[i].x : flats[i].axis == 1 ? frame.normals[i].y : frame.normals[i].z).sign();
                count += hit.value_or(0) * third * slope.sign();
            }
            if (clear) {
                return count != 0 ? Place::inside : Place::outside;
            }
        }
    });
}
auto edge_angle(const Polyhedron& p, std::size_t from, std::size_t to) -> Result<PlaneAngle> {
    return frame_of(p).and_then([&](const Frame& frame) {
        if (!frame.sides.contains(Pair{from, to})) {
            return outside_domain<PlaneAngle>();
        }
        const SpacePoint& left = frame.normals[face_at(frame, from, to)];
        const SpacePoint& right = frame.normals[face_at(frame, to, from)];
        const SpacePoint edge = minus(p.corners[to], p.corners[from]);
        const RootSum sizes = space_dot(left, left) * space_dot(right, right);
        return sizes.root().and_then([&](const RootSum& size) {
            return space_dot(left, right).divide(size).and_then([&](const RootSum& cosine) {
                return (sizes * space_dot(edge, edge)).root().and_then([&](const RootSum& all) {
                    return space_dot(space_cross(left, right), edge).divide(all).transform([&](const RootSum& sine) { return PlaneAngle{.cosine = -cosine, .sine = sine}; });
                });
            });
        });
    });
}
auto corner_angle(const Polyhedron& p, std::size_t corner) -> Result<double> {
    return frame_of(p).and_then([&](const Frame& frame) -> Result<double> {
        const auto count = static_cast<std::size_t>(std::ranges::count_if(frame.sides, [&](const auto& side) { return side.first.first == corner; }));
        if (count == 0) {
            return outside_domain<double>();
        }
        const auto faces = ring(p, frame, corner, frame.sides.lower_bound(Pair{corner, 0})->first.second);
        if (faces.size() != count) {
            return outside_domain<double>();
        }
        Result<double> sum = 0.0;
        for (const auto& [face, other] : faces) {
            sum = sum.and_then([&](double s) { return edge_angle(p, corner, other).and_then(angle_in_radians).transform([&](double angle) { return s + (angle - std::numbers::pi); }); });
        }
        return sum.transform([](double s) { return s + 2 * std::numbers::pi; });
    });
}

// ---- Measures ----------------------------------------------------------------------------------

auto polyhedron_volume(const Polyhedron& p) -> Result<RootSum> {
    return frame_of(p).transform([&](const Frame&) { return signed_moment(p, 0, 0, 0); });
}
auto polyhedron_surface(const Polyhedron& p) -> Result<RootSum> {
    return frame_of(p).and_then([](const Frame& frame) {
        Result<RootSum> sum;
        for (const SpacePoint& normal : frame.normals) {
            sum = sum.and_then([&](const RootSum& s) { return space_dot(normal, normal).root().transform([&](const RootSum& twice) { return s + twice.scale(fraction(1, 2)); }); });
        }
        return sum;
    });
}
auto polyhedron_centroid(const Polyhedron& p) -> Result<SpacePoint> {
    return frame_of(p).and_then([&](const Frame&) {
        const RootSum volume = signed_moment(p, 0, 0, 0);
        return volume.is_zero() ? outside_domain<SpacePoint>() : volume.reciprocal().transform([&](const RootSum& r) { return times({.x = signed_moment(p, 1, 0, 0), .y = signed_moment(p, 0, 1, 0), .z = signed_moment(p, 0, 0, 1)}, r); });
    });
}
auto polyhedron_moment(const Polyhedron& p, std::size_t i, std::size_t j, std::size_t k) -> Result<RootSum> {
    return frame_of(p).and_then([&](const Frame&) -> Result<RootSum> {
        if (std::max({i, j, k}) > kHighestDegree || i + j + k > kHighestDegree) {
            return make_error<RootSum>(MathError::overflow);
        }
        const int sense = signed_moment(p, 0, 0, 0).sign();
        return sense == 0 ? outside_domain<RootSum>() : Result<RootSum>{signed_moment(p, i, j, k).scale(BigRational::from_int(sense))};
    });
}
auto polyhedron_inertia(const Polyhedron& p, const SpacePoint& about) -> Result<std::array<SpacePoint, 3>> {
    return frame_of(p).and_then([&](const Frame&) -> Result<std::array<SpacePoint, 3>> {
        Polyhedron moved = p;
        for (SpacePoint& c : moved.corners) {
            c = minus(c, about);
        }
        const int sense = signed_moment(moved, 0, 0, 0).sign();
        if (sense == 0) {
            return outside_domain<std::array<SpacePoint, 3>>();
        }
        const auto part = [&](std::size_t i, std::size_t j, std::size_t k) { return signed_moment(moved, i, j, k).scale(BigRational::from_int(sense)); };
        const RootSum xx = part(2, 0, 0);
        const RootSum yy = part(0, 2, 0);
        const RootSum zz = part(0, 0, 2);
        const RootSum xy = -part(1, 1, 0);
        const RootSum xz = -part(1, 0, 1);
        const RootSum yz = -part(0, 1, 1);
        return std::array{SpacePoint{.x = yy + zz, .y = xy, .z = xz}, SpacePoint{.x = xy, .y = xx + zz, .z = yz}, SpacePoint{.x = xz, .y = yz, .z = xx + yy}};
    });
}

}  // namespace nimblecas::geometry
