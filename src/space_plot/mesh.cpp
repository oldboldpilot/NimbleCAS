// Vectors, data in space, level sets and solids.
// @author Olumuyiwa Oluwasanmi

module nimblecas.space_plot;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.computational_geometry;
import nimblecas.polyhedra;
import nimblecas.root_sums;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::space_plot {

namespace {

constexpr double kNone = std::numeric_limits<double>::quiet_NaN();

auto along(const Vec3& a, const Vec3& b, double t) -> Vec3 {
    return {std::lerp(a.x, b.x, t), std::lerp(a.y, b.y, t), std::lerp(a.z, b.z, t)};
}

// Vertices by the pair of grid points they lie between, so that neighbours share them.
class Welder {
public:
    explicit Welder(std::size_t points) : points_(points) {}
    std::vector<Vec3> vertices;

    template <class Make>
    auto between(std::size_t a, std::size_t b, Make make) -> std::size_t {
        const auto [low, high] = std::minmax(a, b);
        const auto [entry, fresh] = known_.try_emplace(low * points_ + high, vertices.size());
        if (fresh) {
            vertices.push_back(make());
        }
        return entry->second;
    }

private:
    std::size_t points_;
    std::unordered_map<std::uint64_t, std::size_t> known_;
};

// Marching tetrahedra on a grid of nx x ny x nz points numbered as in a Volume. `state` is 1 inside, 0
// outside and -1 where the surface is not known; crossing(a, b) is the place between two points.
template <class State, class Crossing>
auto march(const std::array<std::size_t, 3>& counts, State state, Crossing crossing) -> Mesh {
    const auto [nx, ny, nz] = counts;
    Welder weld(nx * ny * nz);
    Mesh out;
    // Six tetrahedra about the diagonal from corner 0 to corner 6.
    constexpr std::array<std::array<std::size_t, 4>, 6> kTetrahedra{
        {{0, 1, 2, 6}, {0, 2, 3, 6}, {0, 3, 7, 6}, {0, 7, 4, 6}, {0, 4, 5, 6}, {0, 5, 1, 6}}};
    for (std::size_t k = 0; k + 1 < nz; ++k) {
        for (std::size_t j = 0; j + 1 < ny; ++j) {
            for (std::size_t i = 0; i + 1 < nx; ++i) {
                const auto index = [&](std::size_t dx, std::size_t dy, std::size_t dz) {
                    return ((k + dz) * ny + j + dy) * nx + i + dx;
                };
                const std::array<std::size_t, 8> at{index(0, 0, 0), index(1, 0, 0), index(1, 1, 0), index(0, 1, 0),
                                                    index(0, 0, 1), index(1, 0, 1), index(1, 1, 1), index(0, 1, 1)};
                std::array<int, 8> in{};
                std::ranges::transform(at, in.begin(), state);
                if (std::ranges::contains(in, -1) ||
                    std::ranges::all_of(in, [&](int v) { return v == in.front(); })) {
                    continue;
                }
                const auto cut = [&](std::size_t a, std::size_t b) {
                    const std::size_t from = at.at(a);
                    const std::size_t to = at.at(b);
                    return weld.between(from, to, [&] { return crossing(from, to); });
                };
                const auto face = [&](std::size_t a, std::size_t b, std::size_t c) {
                    if (a != b && b != c && a != c) {
                        out.faces.push_back({a, b, c});
                    }
                };
                for (const auto& tetrahedron : kTetrahedra) {
                    std::vector<std::size_t> up;
                    std::vector<std::size_t> down;
                    for (const std::size_t c : tetrahedron) {
                        (in.at(c) == 1 ? up : down).push_back(c);
                    }
                    if (up.size() == 1 || down.size() == 1) {
                        const auto& one = up.size() == 1 ? up : down;
                        const auto& rest = up.size() == 1 ? down : up;
                        face(cut(one[0], rest[0]), cut(one[0], rest[1]), cut(one[0], rest[2]));
                    } else if (up.size() == 2) {
                        const std::size_t a = cut(up[0], down[0]);
                        const std::size_t b = cut(up[0], down[1]);
                        const std::size_t c = cut(up[1], down[1]);
                        const std::size_t d = cut(up[1], down[0]);
                        face(a, b, c);
                        face(a, c, d);
                    }
                }
            }
        }
    }
    out.vertices = std::move(weld.vertices);
    return out;
}

// The triangles that a face counts as, with the values at their corners: itself, or a ring about its
// middle.
auto pieces_of(const Mesh& m, const std::vector<std::size_t>& face) -> std::vector<std::vector<Marked>> {
    std::vector<Marked> ring;
    for (const std::size_t v : face) {
        ring.push_back({m.vertices.at(v), m.values.at(v), false});
    }
    if (!std::ranges::all_of(ring, [](const Marked& k) { return usable(k.at) && usable(k.value); })) {
        return {};
    }
    if (ring.size() == 3) {
        return {ring};
    }
    Marked middle;
    const double part = 1.0 / static_cast<double>(ring.size());
    for (const Marked& k : ring) {
        middle.at = middle.at + k.at * part;
        middle.value += k.value * part;
    }
    std::vector<std::vector<Marked>> out;
    Marked before = ring.back();
    for (const Marked& k : ring) {
        out.push_back({before, k, middle});
        before = k;
    }
    return out;
}

auto round_problem(std::size_t sides) -> bool { return sides < 3 || sides > 200; }

// Two vectors at right angles to the axis and to each other, of length 1.
auto frame_of(const Vec3& axis) -> std::array<Vec3, 2> {
    const Vec3 a = unit_of(axis);
    const Vec3 other = std::abs(a.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
    const Vec3 u = unit_of(cross(other, a));
    return {u, cross(a, u)};
}

// Rings of points joined to a skin: quadrilaterals between ring r and r + 1.
auto join_rings(Mesh& m, std::size_t first, std::size_t rings, std::size_t sides, bool closed) -> void {
    const std::size_t bands = closed ? rings : rings - 1;
    for (std::size_t r = 0; r < bands; ++r) {
        const std::size_t here = first + r * sides;
        const std::size_t there = first + (r + 1) % rings * sides;
        for (std::size_t s = 0; s < sides; ++s) {
            const std::size_t t = (s + 1) % sides;
            m.faces.push_back({here + s, here + t, there + t, there + s});
        }
    }
}

// A lid of triangles about a point.
auto close_ring(Mesh& m, std::size_t first, std::size_t sides, Vec3 middle) -> void {
    const std::size_t centre = m.vertices.size();
    m.vertices.push_back(middle);
    for (std::size_t s = 0; s < sides; ++s) {
        m.faces.push_back({first + s, first + (s + 1) % sides, centre});
    }
}

auto refused(MathError e = MathError::domain_error) -> Result<Mesh> { return make_error<Mesh>(e); }

}  // namespace

// --- Vectors ----------------------------------------------------------------------------------------

auto dot(const Vec3& a, const Vec3& b) -> double { return a.x * b.x + a.y * b.y + a.z * b.z; }
auto cross(const Vec3& a, const Vec3& b) -> Vec3 {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
auto length(const Vec3& a) -> double { return std::hypot(a.x, a.y, a.z); }
auto unit_of(const Vec3& a) -> Vec3 {
    const double most = std::max({std::abs(a.x), std::abs(a.y), std::abs(a.z)});
    if (!(most > 0.0) || !std::isfinite(most)) {
        return {};
    }
    const Vec3 b{a.x / most, a.y / most, a.z / most};
    const double size = std::sqrt(dot(b, b));
    return {b.x / size, b.y / size, b.z / size};
}
auto usable(double v) -> bool { return std::abs(v) <= 1e300; }
auto usable(const Vec3& a) -> bool { return usable(a.x) && usable(a.y) && usable(a.z); }
auto ascending(double a, double b) -> bool { return usable(a) && usable(b) && a < b; }
auto good_box(const Box3& box) -> bool {
    return ascending(box.lo.x, box.hi.x) && ascending(box.lo.y, box.hi.y) && ascending(box.lo.z, box.hi.z);
}

auto cut_marked(const std::vector<Marked>& polygon, const std::function<double(const Marked&)>& g)
    -> std::vector<Marked> {
    std::vector<Marked> out;
    if (polygon.empty()) {
        return out;
    }
    Marked before = polygon.back();
    double was = g(before);
    bool last_leaves = false;  // the last corner is kept and the first is not
    for (const Marked& m : polygon) {
        const double is = g(m);
        if ((was < 0.0 && is > 0.0) || (was > 0.0 && is < 0.0)) {
            const double t = std::clamp(was / (was - is), 0.0, 1.0);
            out.push_back({along(before.at, m.at, t), std::lerp(before.value, m.value, t), before.side});
        }
        if (was >= 0.0 && is < 0.0) {
            // What follows the corner before, or the crossing just made, is the cut and no side.
            if (out.empty()) {
                last_leaves = true;
            } else {
                out.back().side = false;
            }
        }
        if (is >= 0.0) {
            out.push_back(m);
        }
        before = m;
        was = is;
    }
    if (last_leaves && !out.empty()) {
        out.back().side = false;
    }
    return out;
}

auto cut_to_box(std::vector<Marked> polygon, const Box3& box) -> std::vector<Marked> {
    const std::array<std::function<double(const Marked&)>, 6> depths{
        [&](const Marked& k) { return k.at.x - box.lo.x; }, [&](const Marked& k) { return box.hi.x - k.at.x; },
        [&](const Marked& k) { return k.at.y - box.lo.y; }, [&](const Marked& k) { return box.hi.y - k.at.y; },
        [&](const Marked& k) { return k.at.z - box.lo.z; }, [&](const Marked& k) { return box.hi.z - k.at.z; }};
    for (const auto& depth : depths) {
        if (std::ranges::any_of(polygon, [&](const Marked& k) { return depth(k) < 0.0; })) {
            polygon = cut_marked(polygon, depth);
        }
    }
    return polygon;
}

auto triangles_of(std::span<const Vec3> polygon) -> std::vector<std::array<std::size_t, 3>> {
    Vec3 normal;
    if (polygon.size() < 3) {
        return {};
    }
    Vec3 before = polygon.back();
    for (const Vec3& p : polygon) {
        normal = normal + cross(before - polygon.front(), p - polygon.front());
        before = p;
    }
    const auto turn = [&](std::size_t a, std::size_t b, std::size_t c) {
        return dot(normal, cross(polygon[b] - polygon[a], polygon[c] - polygon[a]));
    };
    std::vector<std::size_t> left(polygon.size());
    std::ranges::iota(left, std::size_t{0});
    std::vector<std::array<std::size_t, 3>> out;
    while (left.size() > 3) {
        const std::size_t n = left.size();
        std::size_t ear = n;  // one that holds no other corner; else one that turns the right way; else any
        std::size_t second = n;
        for (std::size_t i = 0; i < n && ear == n; ++i) {
            const std::size_t a = left.at((i + n - 1) % n);
            const std::size_t b = left.at(i);
            const std::size_t c = left.at((i + 1) % n);
            if (!(turn(a, b, c) > 0.0)) {
                continue;
            }
            second = second == n ? i : second;
            const bool empty = std::ranges::none_of(left, [&](std::size_t p) {
                return p != a && p != b && p != c && turn(a, b, p) >= 0.0 && turn(b, c, p) >= 0.0 &&
                       turn(c, a, p) >= 0.0;
            });
            ear = empty ? i : ear;
        }
        ear = ear < n ? ear : second < n ? second : 0;
        out.push_back({left.at((ear + n - 1) % n), left.at(ear), left.at((ear + 1) % n)});
        left.erase(std::next(left.begin(), static_cast<std::ptrdiff_t>(ear)));
    }
    out.push_back({left.at(0), left.at(1), left.at(2)});
    return out;
}

auto volume_problem(const Volume& v) -> std::optional<MathError> {
    std::size_t points = 1;
    for (const std::size_t n : v.counts) {
        if (n < 2) {
            return MathError::domain_error;
        }
        if (n > kMaxVolumePoints / points) {
            return MathError::not_implemented;
        }
        points *= n;
    }
    return good_box(v.box) && v.values.size() == points ? std::nullopt : std::optional{MathError::domain_error};
}

// --- Volumes ----------------------------------------------------------------------------------------

auto Volume::point(std::size_t i, std::size_t j, std::size_t k) const -> Vec3 {
    const auto part = [](double lo, double hi, std::size_t n, std::size_t count) {
        return count < 2 ? lo : std::lerp(lo, hi, static_cast<double>(n) / static_cast<double>(count - 1));
    };
    return {part(box.lo.x, box.hi.x, i, counts[0]), part(box.lo.y, box.hi.y, j, counts[1]),
            part(box.lo.z, box.hi.z, k, counts[2])};
}

auto Volume::at(std::size_t i, std::size_t j, std::size_t k) const -> double {
    if (i >= counts[0] || j >= counts[1] || k >= counts[2]) {
        return kNone;
    }
    const std::size_t index = (k * counts[1] + j) * counts[0] + i;
    return index < values.size() ? values[index] : kNone;
}

namespace {

// The cell of a coordinate and the place in it.
auto cell_of(double v, double lo, double hi, std::size_t count) -> std::optional<std::pair<std::size_t, double>> {
    if (count < 2 || !(v >= lo && v <= hi)) {
        return std::nullopt;
    }
    const double at = (v - lo) / (hi - lo) * static_cast<double>(count - 1);
    const double floor = std::clamp(std::floor(at), 0.0, static_cast<double>(count - 2));
    return std::pair{static_cast<std::size_t>(floor), at - floor};
}

// Trilinear between values(i, j, k), nullopt outside of the box.
template <class Values>
auto trilinear(const Box3& box, const std::array<std::size_t, 3>& counts, const Vec3& p, Values values)
    -> std::optional<double> {
    const auto x = cell_of(p.x, box.lo.x, box.hi.x, counts[0]);
    const auto y = cell_of(p.y, box.lo.y, box.hi.y, counts[1]);
    const auto z = cell_of(p.z, box.lo.z, box.hi.z, counts[2]);
    if (!x || !y || !z) {
        return std::nullopt;
    }
    double sum = 0.0;
    for (const std::size_t c : {0U, 1U, 2U, 3U, 4U, 5U, 6U, 7U}) {
        const std::size_t dx = c % 2;
        const std::size_t dy = c / 2 % 2;
        const std::size_t dz = c / 4;
        const double weight = (dx == 1 ? x->second : 1.0 - x->second) * (dy == 1 ? y->second : 1.0 - y->second) *
                              (dz == 1 ? z->second : 1.0 - z->second);
        if (weight != 0.0) {  // so that a hole does not spread to the points beside it
            sum += weight * values(x->first + dx, y->first + dy, z->first + dz);
        }
    }
    return sum;
}

}  // namespace

auto Volume::between(Vec3 p) const -> double {
    return trilinear(box, counts, p, [this](std::size_t i, std::size_t j, std::size_t k) { return at(i, j, k); })
        .value_or(kNone);
}

auto sample_volume(const Scalar3& f, const Box3& box, std::size_t nx, std::size_t ny, std::size_t nz)
    -> Result<Volume> {
    if (!f || !good_box(box) || nx < 2 || ny < 2 || nz < 2) {
        return make_error<Volume>(MathError::domain_error);
    }
    if (nx > kMaxVolumePoints || ny > kMaxVolumePoints / nx || nz > kMaxVolumePoints / (nx * ny)) {
        return make_error<Volume>(MathError::not_implemented);
    }
    Volume out{box, {nx, ny, nz}, {}};
    out.values.reserve(nx * ny * nz);
    for (std::size_t k = 0; k < nz; ++k) {
        for (std::size_t j = 0; j < ny; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                out.values.push_back(f(out.point(i, j, k)));
            }
        }
    }
    return out;
}

auto sampled_field(const Box3& box, std::array<std::size_t, 3> counts, const std::vector<Vec3>& vectors)
    -> Result<VectorField3> {
    Volume shape{box, counts, std::vector<double>(vectors.size())};
    if (const auto bad = volume_problem(shape)) {
        return make_error<VectorField3>(*bad);
    }
    return VectorField3{[box, counts, all = std::make_shared<const std::vector<Vec3>>(vectors)](Vec3 p) {
        const auto part = [&](auto member) {
            return trilinear(box, counts, p,
                             [&](std::size_t i, std::size_t j, std::size_t k) {
                                 const std::size_t index = (k * counts[1] + j) * counts[0] + i;
                                 return std::invoke(member, all->at(index));
                             })
                .value_or(kNone);
        };
        return Vec3{part(&Vec3::x), part(&Vec3::y), part(&Vec3::z)};
    }};
}

// --- Meshes and levels ------------------------------------------------------------------------------

auto mesh_problem(const Mesh& m) -> std::optional<MathError> {
    if (m.faces.size() > kMaxBufferedPieces || m.vertices.size() > 4 * kMaxBufferedPieces ||
        std::ranges::any_of(m.faces, [](const auto& f) { return f.size() > kMaxFaceCorners; })) {
        return MathError::not_implemented;
    }
    const bool good = (m.values.empty() || m.values.size() == m.vertices.size()) &&
                      (m.face_values.empty() || m.face_values.size() == m.faces.size()) &&
                      std::ranges::all_of(m.faces, [&](const auto& f) {
                          return f.size() >= 3 && std::ranges::all_of(f, [&](std::size_t v) { return v < m.vertices.size(); });
                      });
    return good ? std::nullopt : std::optional{MathError::domain_error};
}

auto isosurface_mesh(const Volume& v, double level) -> Result<Mesh> {
    if (const auto bad = volume_problem(v)) {
        return refused(*bad);
    }
    if (!usable(level)) {
        return refused();
    }
    const auto place = [&](std::size_t index) {
        return v.point(index % v.counts[0], index / v.counts[0] % v.counts[1], index / v.counts[0] / v.counts[1]);
    };
    return march(
        v.counts,
        [&](std::size_t index) {
            const double value = v.values.at(index);
            return !usable(value) ? -1 : value >= level ? 1 : 0;
        },
        [&](std::size_t a, std::size_t b) {
            // Halved, so that the difference of values near 1e300 stays finite.
            const double from = 0.5 * v.values.at(a) - 0.5 * level;
            const double to = 0.5 * v.values.at(b) - 0.5 * level;
            return along(place(a), place(b), std::clamp(from / (from - to), 0.0, 1.0));
        });
}

auto solid_region(const std::function<bool(Vec3)>& inside, const Box3& box, std::size_t cells) -> Mesh {
    // One layer more on each side, empty and drawn onto the side: it closes the solid.
    const std::size_t n = cells + 3;
    const auto coordinate = [&](std::size_t i, double lo, double hi) {
        const double t = (static_cast<double>(i) - 1.0) / static_cast<double>(cells);
        return std::lerp(lo, hi, std::clamp(t, 0.0, 1.0));
    };
    const auto split_index = [n](std::size_t index) {
        return std::array<std::size_t, 3>{index % n, index / n % n, index / n / n};
    };
    const auto place = [&](std::size_t index) {
        const auto [i, j, k] = split_index(index);
        return Vec3{coordinate(i, box.lo.x, box.hi.x), coordinate(j, box.lo.y, box.hi.y),
                    coordinate(k, box.lo.z, box.hi.z)};
    };
    std::vector<int> state(n * n * n, 0);
    std::size_t index = 0;
    for (int& s : state) {
        const bool rim = std::ranges::any_of(split_index(index), [n](std::size_t i) { return i == 0 || i + 1 == n; });
        s = !rim && inside(place(index)) ? 1 : 0;
        ++index;
    }
    return march({n, n, n}, [&](std::size_t i) { return state.at(i); },
                 [&](std::size_t a, std::size_t b) {
                     Vec3 in = place(state.at(a) == 1 ? a : b);
                     Vec3 out = place(state.at(a) == 1 ? b : a);
                     for (int step = 0; step < 14 && !(in == out); ++step) {
                         const Vec3 middle = along(in, out, 0.5);
                         (inside(middle) ? in : out) = middle;
                     }
                     return along(in, out, 0.5);
                 });
}

auto level_lines(const Mesh& m, double level) -> Result<std::vector<std::array<Vec3, 2>>> {
    using Lines = std::vector<std::array<Vec3, 2>>;
    if (const auto bad = mesh_problem(m)) {
        return make_error<Lines>(*bad);
    }
    if (!usable(level) || (m.values.empty() && !m.faces.empty())) {
        return make_error<Lines>(MathError::domain_error);
    }
    Lines out;
    for (const auto& face : m.faces) {
        for (const auto& triangle : pieces_of(m, face)) {
            std::vector<Vec3> ends;
            Marked before = triangle.back();
            for (const Marked& k : triangle) {
                if ((before.value >= level) != (k.value >= level)) {
                    const double from = 0.5 * before.value - 0.5 * level;
                    const double to = 0.5 * k.value - 0.5 * level;
                    ends.push_back(along(before.at, k.at, std::clamp(from / (from - to), 0.0, 1.0)));
                }
                before = k;
            }
            if (ends.size() == 2 && !(ends[0] == ends[1])) {
                out.push_back({ends[0], ends[1]});
            }
        }
    }
    return out;
}

auto level_bands(const Mesh& m, std::span<const double> levels) -> Result<Mesh> {
    if (const auto bad = mesh_problem(m)) {
        return refused(*bad);
    }
    if ((m.values.empty() && !m.faces.empty()) || levels.empty() || !std::ranges::all_of(levels, [](double v) { return usable(v); }) ||
        !std::ranges::is_sorted(levels, std::ranges::less_equal{})) {
        return refused();
    }
    if (levels.size() > 200) {
        return refused(MathError::not_implemented);
    }
    Mesh out;
    const auto add = [&](const std::vector<Marked>& polygon, double value) {
        if (polygon.size() < 3) {
            return;
        }
        std::vector<std::size_t> face;
        for (const Marked& k : polygon) {
            face.push_back(out.vertices.size());
            out.vertices.push_back(k.at);
        }
        out.faces.push_back(std::move(face));
        out.face_values.push_back(value);
    };
    for (const auto& face : m.faces) {
        for (std::vector<Marked> rest : pieces_of(m, face)) {
            double before = levels.front();
            for (const double level : levels) {
                const auto [least, most] = std::ranges::minmax(rest, {}, &Marked::value);
                if (most.value <= level) {
                    break;
                }
                if (least.value < level) {
                    add(cut_marked(rest, [level](const Marked& k) { return 0.5 * level - 0.5 * k.value; }),
                        0.5 * before + 0.5 * level);
                    rest = cut_marked(rest, [level](const Marked& k) { return 0.5 * k.value - 0.5 * level; });
                }
                before = level;
                if (rest.empty()) {
                    break;
                }
            }
            if (!rest.empty()) {
                const double most = std::ranges::max(rest, {}, &Marked::value).value;
                const auto above = std::ranges::lower_bound(levels, most);
                const double top = above == levels.end() ? levels.back() : *above;
                add(rest, 0.5 * before + 0.5 * top);
            }
        }
    }
    return out;
}

// --- Solids -----------------------------------------------------------------------------------------

auto cuboid_mesh(Vec3 lo, Vec3 hi) -> Result<Mesh> {
    if (!good_box({lo, hi})) {
        return refused();
    }
    return Mesh{.vertices = {lo, {hi.x, lo.y, lo.z}, {hi.x, hi.y, lo.z}, {lo.x, hi.y, lo.z}, {lo.x, lo.y, hi.z},
                             {hi.x, lo.y, hi.z}, hi, {lo.x, hi.y, hi.z}},
                .faces = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}},
                .values = {},
                .face_values = {}};
}

auto ellipsoid_mesh(Vec3 centre, Vec3 radii, std::size_t sides) -> Result<Mesh> {
    if (round_problem(sides) || !usable(centre) || !(radii.x > 0.0 && radii.y > 0.0 && radii.z > 0.0) ||
        !usable(centre + radii) || !usable(centre - radii)) {
        return refused();
    }
    const std::size_t rings = std::max<std::size_t>(sides / 2, 2) - 1;
    Mesh out;
    for (std::size_t r = 1; r <= rings; ++r) {
        const double theta = std::numbers::pi * static_cast<double>(r) / static_cast<double>(rings + 1);
        for (std::size_t s = 0; s < sides; ++s) {
            const double phi = 2.0 * std::numbers::pi * static_cast<double>(s) / static_cast<double>(sides);
            out.vertices.push_back(centre + Vec3{radii.x * std::sin(theta) * std::cos(phi),
                                                 radii.y * std::sin(theta) * std::sin(phi), radii.z * std::cos(theta)});
        }
    }
    join_rings(out, 0, rings, sides, false);
    close_ring(out, 0, sides, centre + Vec3{0.0, 0.0, radii.z});
    close_ring(out, (rings - 1) * sides, sides, centre - Vec3{0.0, 0.0, radii.z});
    return out;
}

auto sphere_mesh(Vec3 centre, double radius, std::size_t sides) -> Result<Mesh> {
    return ellipsoid_mesh(centre, {radius, radius, radius}, sides);
}

auto cylinder_mesh(Vec3 from, Vec3 to, double radius, std::size_t sides) -> Result<Mesh> {
    if (round_problem(sides) || !usable(from) || !usable(to) || from == to || !(radius > 0.0 && radius <= 1e299)) {
        return refused();
    }
    const auto [u, v] = frame_of(to * 0.5 - from * 0.5);
    Mesh out;
    for (const Vec3& end : {from, to}) {
        for (std::size_t s = 0; s < sides; ++s) {
            const double a = 2.0 * std::numbers::pi * static_cast<double>(s) / static_cast<double>(sides);
            out.vertices.push_back(end + u * (radius * std::cos(a)) + v * (radius * std::sin(a)));
        }
    }
    join_rings(out, 0, 2, sides, false);
    close_ring(out, 0, sides, from);
    close_ring(out, sides, sides, to);
    return out;
}

auto cone_mesh(Vec3 base, Vec3 apex, double radius, std::size_t sides) -> Result<Mesh> {
    auto out = cylinder_mesh(base, apex, radius, sides);
    if (!out) {
        return out;
    }
    out->vertices.resize(sides);
    out->faces.clear();
    close_ring(*out, 0, sides, base);
    close_ring(*out, 0, sides, apex);
    return out;
}

auto torus_mesh(Vec3 centre, double radius, double thickness, std::size_t sides) -> Result<Mesh> {
    if (round_problem(sides) || !usable(centre) || !(thickness > 0.0) || !(radius >= thickness) || !(radius <= 1e299)) {
        return refused();
    }
    const std::size_t around = std::max<std::size_t>(sides / 2, 3);
    Mesh out;
    for (std::size_t r = 0; r < sides; ++r) {
        const double phi = 2.0 * std::numbers::pi * static_cast<double>(r) / static_cast<double>(sides);
        for (std::size_t s = 0; s < around; ++s) {
            const double a = 2.0 * std::numbers::pi * static_cast<double>(s) / static_cast<double>(around);
            const double reach = radius + thickness * std::cos(a);
            out.vertices.push_back(centre + Vec3{reach * std::cos(phi), reach * std::sin(phi), thickness * std::sin(a)});
        }
    }
    join_rings(out, 0, sides, around, true);
    return out;
}

auto tube_mesh(std::span<const Vec3> line, double radius, std::size_t sides) -> Result<Mesh> {
    if (round_problem(sides) || !(radius > 0.0 && radius <= 1e299) ||
        !std::ranges::all_of(line, [](const Vec3& p) { return length(p) <= 1e299; })) {
        return refused();
    }
    std::vector<Vec3> path;
    for (const Vec3& p : line) {
        if (path.empty() || !(path.back() == p)) {
            path.push_back(p);
        }
    }
    if (path.size() < 2) {
        return refused();
    }
    if (path.size() > 10'000) {
        return refused(MathError::not_implemented);
    }
    const bool closed = path.size() > 3 && path.front() == path.back();
    if (closed) {
        path.pop_back();
    }
    const std::size_t n = path.size();
    const auto step = [&](std::size_t i) { return unit_of(path.at((i + 1) % n) - path.at(i)); };
    const auto tangent = [&](std::size_t i) {
        const bool first = i == 0 && !closed;
        const bool last = i + 1 == n && !closed;
        const Vec3 before = first ? step(i) : step((i + n - 1) % n);
        const Vec3 after = last ? before : step(i);
        const Vec3 sum = unit_of(before + after);
        return sum == Vec3{} ? after : sum;  // a turn right back
    };
    // The frame is carried along without turning about the line.
    std::vector<Vec3> across;
    across.push_back(frame_of(tangent(0))[0]);
    const auto carry = [&](const Vec3& u, const Vec3& t) {
        const Vec3 flat = u - t * dot(u, t);
        return length(flat) > 1e-6 ? unit_of(flat) : frame_of(t)[0];
    };
    for (std::size_t i = 1; i < n; ++i) {
        across.push_back(carry(across.back(), tangent(i)));
    }
    double twist = 0.0;  // what a closed frame lacks after one round, spread over it
    if (closed) {
        const Vec3 t = tangent(0);
        const Vec3 back = carry(across.back(), t);
        twist = std::atan2(dot(cross(back, across.front()), t), dot(back, across.front()));
    }
    Mesh out;
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 u = across.at(i);
        const Vec3 v = cross(tangent(i), u);
        const double start = twist * static_cast<double>(i) / static_cast<double>(n);
        for (std::size_t s = 0; s < sides; ++s) {
            const double a = start + 2.0 * std::numbers::pi * static_cast<double>(s) / static_cast<double>(sides);
            out.vertices.push_back(path.at(i) + u * (radius * std::cos(a)) + v * (radius * std::sin(a)));
        }
    }
    join_rings(out, 0, n, sides, closed);
    if (!closed) {
        close_ring(out, 0, sides, path.front());
        close_ring(out, (n - 1) * sides, sides, path.back());
    }
    return out;
}

auto sector_mesh(Vec3 centre, double inner, double outer, double from, double to, double height) -> Result<Mesh> {
    const double turn = to - from;
    if (!usable(centre) || !(inner >= 0.0) || !(outer > inner) || !(outer <= 1e299) || !(std::abs(from) <= 1e6) ||
        !(turn > 0.0) || !(turn <= 2.0 * std::numbers::pi * (1.0 + 1e-12)) || !(height > 0.0 && height <= 1e299)) {
        return refused();
    }
    const bool whole = turn >= 2.0 * std::numbers::pi * (1.0 - 1e-12);
    const auto steps = static_cast<std::size_t>(std::ceil(turn * 24.0 / std::numbers::pi));
    Mesh out;
    const std::size_t columns = whole ? steps : steps + 1;
    for (std::size_t s = 0; s < columns; ++s) {
        const double a = std::lerp(from, to, static_cast<double>(s) / static_cast<double>(steps));
        const Vec3 way{std::cos(a), std::sin(a), 0.0};
        const Vec3 up{0.0, 0.0, height};
        for (const Vec3& p : {way * inner, way * outer, way * outer + up, way * inner + up}) {
            out.vertices.push_back(centre + p);
        }
    }
    for (std::size_t s = 0; s < steps; ++s) {
        const std::size_t p = 4 * s;
        const std::size_t q = 4 * ((s + 1) % columns);
        if (inner > 0.0) {
            out.faces.push_back({p, p + 1, q + 1, q});
            out.faces.push_back({p + 3, p + 2, q + 2, q + 3});
            out.faces.push_back({p, q, q + 3, p + 3});
        } else {
            out.faces.push_back({p, p + 1, q + 1});
            out.faces.push_back({p + 3, p + 2, q + 2});
        }
        out.faces.push_back({p + 1, q + 1, q + 2, p + 2});
    }
    if (!whole) {
        const std::size_t e = 4 * steps;
        out.faces.push_back({0, 1, 2, 3});
        out.faces.push_back({e, e + 1, e + 2, e + 3});
    }
    return out;
}

auto polyhedron_mesh(const geometry::Polyhedron& solid) -> Result<Mesh> {
    return try_transform(solid.corners,
                         [](const auto& c) {
                             return zip_results(c.x.approximate(), c.y.approximate(), c.z.approximate())
                                 .transform(unpacked([](double x, double y, double z) { return Vec3{x, y, z}; }));
                         })
        .and_then([&](std::vector<Vec3> corners) -> Result<Mesh> {
            Mesh out{std::move(corners), solid.faces, {}, {}};
            if (const auto bad = mesh_problem(out)) {
                return refused(*bad);
            }
            return out;
        });
}

auto triangulated_mesh(std::span<const Vec3> points) -> Result<Mesh> {
    if (points.size() < 3 || !std::ranges::all_of(points, [](const Vec3& p) { return usable(p); })) {
        return refused();
    }
    if (points.size() > 20'000) {
        return refused(MathError::not_implemented);
    }
    const auto [x0, x1] = std::ranges::minmax(points | std::views::transform(&Vec3::x));
    const auto [y0, y1] = std::ranges::minmax(points | std::views::transform(&Vec3::y));
    // Each axis has its own unit, as on the page.
    const auto whole = [](double v, double lo, double hi) -> std::int64_t {
        const double t = hi > lo ? (0.5 * v - 0.5 * lo) / (0.5 * hi - 0.5 * lo) : 0.0;
        return static_cast<std::int64_t>(std::floor(t * 268'435'456.0 + 0.5));
    };
    Mesh out;
    std::vector<geometry::Point> places;
    std::set<std::pair<std::int64_t, std::int64_t>> taken;
    for (const Vec3& p : points) {
        const geometry::Point at{whole(p.x, x0, x1), whole(p.y, y0, y1)};
        if (taken.emplace(at.x, at.y).second) {
            places.push_back(at);
            out.vertices.push_back(p);
        }
    }
    return geometry::delaunay_triangulation(places).and_then([&](const auto& triangles) -> Result<Mesh> {
        if (triangles.empty()) {
            return refused();
        }
        for (const auto& t : triangles) {
            out.faces.push_back({t.begin(), t.end()});
        }
        return std::move(out);
    });
}

// --- Slices -----------------------------------------------------------------------------------------

auto centre_slices(const Box3& box) -> std::vector<Slice> {
    const auto middle = [](double a, double b) { return 0.5 * a + 0.5 * b; };
    return {AxisSlice{Axis3::x, middle(box.lo.x, box.hi.x)}, AxisSlice{Axis3::y, middle(box.lo.y, box.hi.y)},
            AxisSlice{Axis3::z, middle(box.lo.z, box.hi.z)}};
}

namespace {

// A net of n x n places of a surface, cut to the box.
auto net_in_box(const Patch3& at, double u0, double u1, double v0, double v1, const Box3& box, std::size_t n) -> Mesh {
    const auto part = [n](std::size_t i) { return static_cast<double>(i) / static_cast<double>(n - 1); };
    std::vector<Vec3> net;
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) {
            net.push_back(at(std::lerp(u0, u1, part(i)), std::lerp(v0, v1, part(j))));
        }
    }
    const auto inside = [&](const Vec3& p) {
        return p.x >= box.lo.x && p.x <= box.hi.x && p.y >= box.lo.y && p.y <= box.hi.y && p.z >= box.lo.z &&
               p.z <= box.hi.z;
    };
    Mesh out;
    out.vertices = net;
    for (std::size_t j = 0; j + 1 < n; ++j) {
        for (std::size_t i = 0; i + 1 < n; ++i) {
            const std::size_t first = j * n + i;
            const std::vector<std::size_t> face{first, first + 1, first + n + 1, first + n};
            std::vector<Marked> polygon;
            for (const std::size_t v : face) {
                polygon.push_back({net.at(v), 0.0, false});
            }
            if (!std::ranges::all_of(polygon, [](const Marked& k) { return usable(k.at); })) {
                continue;
            }
            if (std::ranges::all_of(polygon, inside, &Marked::at)) {
                out.faces.push_back(face);
                continue;
            }
            polygon = cut_to_box(std::move(polygon), box);
            if (polygon.size() < 3) {
                continue;
            }
            std::vector<std::size_t> part_face;
            for (const Marked& k : polygon) {
                part_face.push_back(out.vertices.size());
                out.vertices.push_back(k.at);
            }
            out.faces.push_back(std::move(part_face));
        }
    }
    return out;
}

}  // namespace

auto slice_mesh(const Slice& slice, const Box3& box, std::size_t n) -> Result<Mesh> {
    if (!good_box(box) || n < 2) {
        return refused();
    }
    if (n > 200) {
        return refused(MathError::not_implemented);
    }
    if (const auto patch = get_ref<PatchSlice>(slice)) {
        const PatchSlice& s = patch->get();
        if (!s.at || !ascending(s.u0, s.u1) || !ascending(s.v0, s.v1)) {
            return refused();
        }
        return net_in_box(s.at, s.u0, s.u1, s.v0, s.v1, box, n);
    }
    if (const auto axis = get_ref<AxisSlice>(slice)) {
        const auto [which, at] = axis->get();
        if (!usable(at)) {
            return refused();
        }
        switch (which) {
            case Axis3::x:
                return net_in_box([at](double u, double v) { return Vec3{at, u, v}; }, box.lo.y, box.hi.y, box.lo.z,
                                  box.hi.z, box, n);
            case Axis3::y:
                return net_in_box([at](double u, double v) { return Vec3{u, at, v}; }, box.lo.x, box.hi.x, box.lo.z,
                                  box.hi.z, box, n);
            default:
                return net_in_box([at](double u, double v) { return Vec3{u, v, at}; }, box.lo.x, box.hi.x, box.lo.y,
                                  box.hi.y, box, n);
        }
    }
    const PlaneSlice& plane = std::get<PlaneSlice>(slice);
    // In units of the box, where the net is square; the most upright coordinate is solved for.
    const Vec3 size = box.hi - box.lo;
    const Vec3 m{plane.normal.x * size.x, plane.normal.y * size.y, plane.normal.z * size.z};
    const double most = std::max({std::abs(m.x), std::abs(m.y), std::abs(m.z)});
    const double d = plane.offset - dot(plane.normal, box.lo);
    if (!usable(m) || !usable(size) || !(most > 0.0) || !usable(d)) {
        return refused();
    }
    const auto place = [box, size](double x, double y, double z) {
        return Vec3{box.lo.x + size.x * x, box.lo.y + size.y * y, box.lo.z + size.z * z};
    };
    Patch3 at;
    if (std::abs(m.z) == most) {
        at = [m, d, place](double u, double v) { return place(u, v, (d - m.x * u - m.y * v) / m.z); };
    } else if (std::abs(m.y) == most) {
        at = [m, d, place](double u, double v) { return place(u, (d - m.x * u - m.z * v) / m.y, v); };
    } else {
        at = [m, d, place](double u, double v) { return place((d - m.y * u - m.z * v) / m.x, u, v); };
    }
    return net_in_box(at, 0.0, 1.0, 0.0, 1.0, box, n);
}

}  // namespace nimblecas::space_plot
