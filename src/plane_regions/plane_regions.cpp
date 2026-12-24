// Exact regions of the plane with straight sides.
// @author Olumuyiwa Oluwasanmi

module nimblecas.plane_regions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.computational_geometry.place;
import nimblecas.plane_geometry;
import nimblecas.polygon_geometry;
import nimblecas.root_sums;

namespace nimblecas::geometry {

namespace {

using Points = std::vector<PlanePoint>;
using Loops = std::vector<Points>;
using Turns = std::array<std::int64_t, 2>;  // how often the lines of each operand go round a point
constexpr std::size_t kMostCorners = 2000;
constexpr std::size_t kMostCrossings = 100000;
constexpr std::size_t kHighestDegree = 24;

auto before(const PlanePoint& p, const PlanePoint& q) -> bool {
    const auto order = p.x <=> q.x;
    return order != 0 ? order < 0 : p.y < q.y;
}
auto loop_before(const Points& p, const Points& q) -> bool { return std::ranges::lexicographical_compare(p, q, before); }
auto after(std::size_t i, std::size_t n) -> std::size_t { return i + 1 == n ? 0 : i + 1; }
auto earlier(std::size_t i, std::size_t n) -> std::size_t { return i == 0 ? n - 1 : i - 1; }
auto added(const Turns& a, const Turns& b, std::int64_t sign) -> Turns { return {a[0] + sign * b[0], a[1] + sign * b[1]}; }
auto size_of(const RootSum& x) -> RootSum { return x.sign() < 0 ? -x : x; }
// Sorted, each once.
auto tidy_points(Points& points) -> void {
    std::ranges::sort(points, before);
    const auto rest = std::ranges::unique(points);
    points.erase(rest.begin(), rest.end());
}

// A side from its lesser to its greater end, and how often each operand has it in this direction.
struct Side {
    PlanePoint low;
    PlanePoint high;
    Turns count{};
    Points cuts;  // its ends and where others meet it
};
auto add_sides(const Loops& loops, std::size_t operand, std::vector<Side>& sides) -> void {
    for (const Points& loop : loops) {
        for (std::size_t i = 0; i < loop.size(); ++i) {
            const std::size_t next = after(i, loop.size());
            const PlanePoint& a = loop[i];
            const PlanePoint& b = loop[next];
            if (a == b) {
                continue;
            }
            const bool forward = before(a, b);
            Side side{.low = forward ? a : b, .high = forward ? b : a, .count = {}, .cuts = {a, b}};
            side.count[operand] = forward ? 1 : -1;
            sides.push_back(std::move(side));
        }
    }
}
// Equal sides become one, and those that cancel none.
auto merge_equal(std::vector<Side>& sides) -> void {
    std::ranges::sort(sides, [](const Side& a, const Side& b) { return a.low == b.low ? before(a.high, b.high) : before(a.low, b.low); });
    std::vector<Side> out;
    for (Side& side : sides) {
        if (!out.empty() && out.back().low == side.low && out.back().high == side.high) {
            out.back().count = added(out.back().count, side.count, 1);
        } else {
            out.push_back(std::move(side));
        }
    }
    std::erase_if(out, [](const Side& side) { return side.count == Turns{}; });
    sides = std::move(out);
}
// The rectangle around a side, by the ranks of its coordinates among those of all ends: whole numbers
// decide which sides can meet at all.
struct Box {
    std::size_t left = 0;
    std::size_t right = 0;
    std::size_t bottom = 0;
    std::size_t top = 0;
};
auto boxes_of(const std::vector<Side>& sides) -> std::vector<Box> {
    const auto ranks = [&](const auto& coordinate) {
        std::vector<RootSum> all;
        for (const Side& side : sides) {
            all.push_back(coordinate(side.low));
            all.push_back(coordinate(side.high));
        }
        std::ranges::sort(all);
        const auto rest = std::ranges::unique(all);
        all.erase(rest.begin(), rest.end());
        return all;
    };
    const auto x_of = [](const PlanePoint& p) -> const RootSum& { return p.x; };
    const auto y_of = [](const PlanePoint& p) -> const RootSum& { return p.y; };
    const std::vector<RootSum> xs = ranks(x_of);
    const std::vector<RootSum> ys = ranks(y_of);
    const auto rank = [](const std::vector<RootSum>& all, const RootSum& v) { return static_cast<std::size_t>(std::ranges::lower_bound(all, v) - all.begin()); };
    std::vector<Box> out;
    for (const Side& side : sides) {
        const std::size_t y = rank(ys, side.low.y);
        const std::size_t end = rank(ys, side.high.y);
        out.push_back({.left = rank(xs, side.low.x), .right = rank(xs, side.high.x), .bottom = std::min(y, end), .top = std::max(y, end)});
    }
    return out;
}
// Finds for each side the points where others meet it. The sides are in the order of their lesser ends.
auto cut(std::vector<Side>& sides) -> Result<void> {
    const std::vector<Box> boxes = boxes_of(sides);
    std::size_t crossings = 0;
    return try_for_each(std::views::iota(0UZ, sides.size()), [&](std::size_t i) -> Result<void> {
        Side& a = sides[i];
        const Box& box = boxes[i];
        return try_for_each(std::views::iota(std::size_t{i + 1}) | std::views::take_while([&](std::size_t j) { return j < sides.size() && boxes[j].left <= box.right; }), [&](std::size_t j) -> Result<void> {
            const Box& other = boxes[j];
            if (other.bottom > box.top || other.top < box.bottom) {
                return {};
            }
            Side& b = sides[j];
            // One after the other: they have only this end in common.
            if (other.left == box.right && box.left != box.right && other.left != other.right && a.high == b.low) {
                return {};
            }
            return common_segment(a.low, a.high, b.low, b.high).and_then([&](const auto& common) -> Result<void> {
                if (common.empty()) {
                    return {};
                }
                ++crossings;
                if (crossings > kMostCrossings) {
                    return make_error<void>(MathError::overflow);
                }
                for (const PlanePoint& p : common) {
                    if (p != a.low && p != a.high) {
                        a.cuts.push_back(p);
                    }
                    if (p != b.low && p != b.high) {
                        b.cuts.push_back(p);
                    }
                }
                return {};
            });
        });
    }).transform([&] {
        for (Side& side : sides) {
            tidy_points(side.cuts);
        }
    });
}

// The plane divided by the sides into areas. The sides are cut into pieces that meet only at their ends.
// A piece has two directions, with the numbers 2 i from its lesser end and 2 i + 1 from the other one.
class Division {
public:
    explicit Division(const std::vector<Side>& sides) {
        for (const Side& side : sides) {
            std::ranges::copy(side.cuts, std::back_inserter(corners_));
        }
        tidy_points(corners_);
        std::map<std::pair<std::size_t, std::size_t>, Turns> pieces;
        for (const Side& side : sides) {
            std::size_t from = index_of(side.cuts.front());
            for (const PlanePoint& p : side.cuts | std::views::drop(1)) {
                const std::size_t to = index_of(p);
                Turns& count = pieces[{from, to}];
                count = added(count, side.count, 1);
                from = to;
            }
        }
        out_.resize(corners_.size());
        for (const auto& [ends, count] : pieces) {
            // Those that cancel are no boundary.
            if (count != Turns{}) {
                add(ends.first, count);
                add(ends.second, added({}, count, -1));
            }
        }
        sort_directions();
        count_turns(sides);
    }

    // The loops around the areas that satisfy the condition, with these on the left.
    [[nodiscard]] auto loops_around(const auto& inside) const -> Loops {
        std::vector<bool> boundary(from_.size());
        for (std::size_t d = 0; d < boundary.size(); ++d) {
            const std::size_t back = twin(d);
            boundary[d] = inside(left_[d]) && !inside(left_[back]);
        }
        std::vector<bool> open = boundary;
        std::vector<std::optional<std::size_t>> position(corners_.size());  // in the path
        Loops loops;
        for (std::size_t start = 0; start < open.size(); ++start) {
            if (!open[start]) {
                continue;
            }
            std::vector<std::size_t> path{from_[start]};
            position[path.front()] = 0;
            for (std::size_t d = start; open[d];) {
                open[d] = false;
                const std::size_t v = head(d);
                if (const auto first = position[v]) {
                    // Back at a corner of the path: what lies between is a loop of its own.
                    loops.push_back(tidy_loop(std::span{path}.subspan(*first)));
                    while (path.back() != v) {
                        position[path.back()].reset();
                        path.pop_back();
                    }
                } else {
                    position[v] = path.size();
                    path.push_back(v);
                }
                d = beside(d);
                while (!boundary[d]) {
                    d = beside(twin(d));
                }
            }
            position[path.front()].reset();
        }
        std::ranges::sort(loops, loop_before);
        return loops;
    }

private:
    [[nodiscard]] static auto twin(std::size_t d) -> std::size_t { return d % 2 == 0 ? d + 1 : d - 1; }
    [[nodiscard]] auto index_of(const PlanePoint& p) const -> std::size_t { return static_cast<std::size_t>(std::ranges::lower_bound(corners_, p, before) - corners_.begin()); }
    [[nodiscard]] auto head(std::size_t d) const -> std::size_t {
        const std::size_t back = twin(d);
        return from_[back];
    }
    // The next direction around the area on the left: at the head the last one before the way back.
    [[nodiscard]] auto beside(std::size_t d) const -> std::size_t {
        const std::size_t back = twin(d);
        const std::size_t v = from_[back];
        const std::size_t i = earlier(place_[back], out_[v].size());
        return out_[v][i];
    }
    auto add(std::size_t from, const Turns& count) -> void {
        out_[from].push_back(from_.size());
        from_.push_back(from);
        count_.push_back(count);
    }
    // At each corner in the positive sense, from straight down on, this excluded.
    auto sort_directions() -> void {
        place_.resize(from_.size());
        for (std::size_t v = 0; v < out_.size(); ++v) {
            const PlanePoint& p = corners_[v];
            std::ranges::sort(out_[v], [&](std::size_t c, std::size_t d) {
                const std::size_t e = head(c);
                const std::size_t f = head(d);
                return (e < v) != (f < v) ? f < v : turn_of(p, corners_[e], corners_[f]) > 0;
            });
            for (std::size_t i = 0; i < out_[v].size(); ++i) {
                const std::size_t d = out_[v][i];
                place_[d] = i;
            }
        }
    }
    // The turns around the points on the left of each direction, from one area to the next.
    auto count_turns(const std::vector<Side>& sides) -> void {
        left_.resize(from_.size());
        std::vector<bool> known(from_.size());
        for (std::size_t v = 0; v < out_.size(); ++v) {
            if (out_[v].empty() || known[out_[v].back()]) {
                continue;
            }
            // The least of all corners that hang together with it. Just to the left of it there is no
            // piece, and the sides below count.
            const PlanePoint& p = corners_[v];
            Turns turns{};
            for (const Side& side : sides) {
                if (side.low.x < p.x && side.high.x >= p.x && turn_of(side.low, side.high, p) > 0) {
                    turns = added(turns, side.count, 1);
                }
            }
            std::vector<std::pair<std::size_t, Turns>> todo{{out_[v].back(), turns}};
            while (!todo.empty()) {
                const auto [d, here] = todo.back();
                todo.pop_back();
                if (!known[d]) {
                    known[d] = true;
                    left_[d] = here;
                    todo.emplace_back(beside(d), here);
                    todo.emplace_back(twin(d), added(here, count_[d], -1));
                }
            }
        }
    }
    // Without corners between their neighbours, from the least one on.
    [[nodiscard]] auto tidy_loop(std::span<const std::size_t> path) const -> Points {
        Points loop;
        for (std::size_t i = 0; i < path.size(); ++i) {
            const std::size_t last = path[earlier(i, path.size())];
            const std::size_t next = path[after(i, path.size())];
            const std::size_t v = path[i];
            if (turn_of(corners_[last], corners_[v], corners_[next]) != 0) {
                loop.push_back(corners_[v]);
            }
        }
        std::ranges::rotate(loop, std::ranges::min_element(loop, before));
        return loop;
    }

    Points corners_;                             // by x, then y
    std::vector<std::vector<std::size_t>> out_;  // the directions from each corner
    std::vector<std::size_t> from_;              // the corner where each direction begins
    std::vector<std::size_t> place_;             // where it is in the list of this corner
    std::vector<Turns> count_;                   // how often the operands go this way, less the other way
    std::vector<Turns> left_;
};

auto corners_of(const Loops& loops) -> std::size_t {
    std::size_t n = 0;
    for (const Points& loop : loops) {
        n += loop.size();
    }
    return n;
}
auto overlay(const Loops& a, const Loops& b, const auto& inside) -> Result<Loops> {
    if (corners_of(a) + corners_of(b) > kMostCorners) {
        return make_error<Loops>(MathError::overflow);
    }
    std::vector<Side> sides;
    add_sides(a, 0, sides);
    add_sides(b, 1, sides);
    merge_equal(sides);
    return cut(sides).transform([&] { return Division{sides}.loops_around(inside); });
}
// A loop goes round its area in the positive sense if it turns to the left at its least corner.
auto is_outer(const Points& loop) -> bool { return turn_of(loop.back(), loop.front(), loop[1]) > 0; }

auto sum_over(const Loops& loops, const auto& f) -> Result<RootSum> {
    Result<RootSum> sum;
    for (const Points& loop : loops) {
        sum = sum.and_then([&](const RootSum& s) { return f(loop).transform([&](const RootSum& v) { return s + v; }); });
    }
    return sum;
}
// Whether a hole is inside an outer loop. They can meet in points only: one of these points of a side of
// the hole is not on the loop.
auto is_around(const Points& loop, const Points& hole) -> Result<bool> {
    return try_find_first(std::views::iota(std::int64_t{2}), [&](std::int64_t k) -> Result<std::optional<bool>> {
        const auto part = BigRational::make(BigInt::from_i64(1), BigInt::from_i64(k)).value_or(BigRational{});
        const auto counts = winding_counts(loop, point_between(hole[0], hole[1], RootSum::from_rational(part)));
        if (counts) {
            return counts->turns > 0;
        }
        if (counts.error() != MathError::domain_error) {
            return std::unexpected(counts.error());
        }
        return {};
    }).and_then([&](auto decided) -> Result<bool> { return *std::move(decided); });
}

}  // namespace

struct RegionMaker {
    static auto of(Loops loops) -> PlaneRegion {
        PlaneRegion region;
        region.loops_ = std::move(loops);
        return region;
    }
    static auto combine(const PlaneRegion& a, const PlaneRegion& b, const auto& inside) -> Result<PlaneRegion> {
        return overlay(a.loops(), b.loops(), [&](const Turns& t) { return inside(t[0] > 0, t[1] > 0); }).transform(of);
    }
};

auto PlaneRegion::make(std::span<const std::vector<PlanePoint>> outlines, FillRule rule) -> Result<PlaneRegion> {
    if (std::ranges::any_of(outlines, [](const Points& p) { return p.size() < 3; })) {
        return make_error<PlaneRegion>(MathError::domain_error);
    }
    const auto inside = [&](const Turns& t) { return rule == FillRule::odd ? t[0] % 2 != 0 : rule == FillRule::nonzero ? t[0] != 0 : t[0] > 0; };
    return overlay(Loops(outlines.begin(), outlines.end()), {}, inside).transform(RegionMaker::of);
}

// ---- Sets --------------------------------------------------------------------------------------

auto plane_union(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion> {
    return RegionMaker::combine(a, b, [](bool in_a, bool in_b) { return in_a || in_b; });
}
auto plane_intersection(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion> {
    return RegionMaker::combine(a, b, [](bool in_a, bool in_b) { return in_a && in_b; });
}
auto plane_difference(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion> {
    return RegionMaker::combine(a, b, [](bool in_a, bool in_b) { return in_a && !in_b; });
}
auto plane_symmetric_difference(const PlaneRegion& a, const PlaneRegion& b) -> Result<PlaneRegion> {
    return RegionMaker::combine(a, b, [](bool in_a, bool in_b) { return in_a != in_b; });
}
auto region_beside_line(const PlaneRegion& a, const PlaneLine& l) -> Result<PlaneRegion> {
    return foot_on_line(l, {}).and_then([&](const PlanePoint& foot) {
        // A rectangle from the foot along the line and to its side 1, by s times the normal n. A corner p
        // is within it for s > |p - foot| / |n|, and |p - foot| <= far, 1 / |n| <= (|a| + |b|) / |n|^2.
        RootSum far;
        for (const Points& loop : a.loops()) {
            for (const PlanePoint& p : loop) {
                far = std::max(far, size_of(p.x - foot.x) + size_of(p.y - foot.y));
            }
        }
        return (far * (size_of(l.a) + size_of(l.b))).divide(l.a * l.a + l.b * l.b).and_then([&](const RootSum& bound) {
            const RootSum s = bound + RootSum::from_int(1);
            const RootSum x = l.a * s;
            const RootSum y = l.b * s;
            const PlanePoint p{.x = foot.x + y, .y = foot.y - x};
            const PlanePoint q{.x = foot.x - y, .y = foot.y + x};
            const Loops half{{p, {.x = p.x + x, .y = p.y + y}, {.x = q.x + x, .y = q.y + y}, q}};
            return PlaneRegion::make(half, FillRule::nonzero).and_then([&](const PlaneRegion& b) { return plane_intersection(a, b); });
        });
    });
}
auto is_region_within(const PlaneRegion& a, const PlaneRegion& b) -> Result<bool> {
    return plane_difference(a, b).transform([](const PlaneRegion& rest) { return rest.is_empty(); });
}
auto regions_meet(const PlaneRegion& a, const PlaneRegion& b) -> Result<bool> {
    return plane_intersection(a, b).and_then([&](const PlaneRegion& common) -> Result<bool> {
        if (!common.is_empty()) {
            return true;
        }
        // Then they can only touch, and one of them does it with a corner.
        const auto touches = [](const PlaneRegion& r, const PlaneRegion& s) -> Result<bool> {
            for (const Points& loop : r.loops()) {
                for (const PlanePoint& p : loop) {
                    const auto place = locate_in_region(s, p);
                    if (!place || *place != Place::outside) {
                        return place.transform([](Place) { return true; });
                    }
                }
            }
            return false;
        };
        return touches(a, b).and_then([&](bool yes) { return yes ? Result<bool>{true} : touches(b, a); });
    });
}

// ---- Points, parts and holes -------------------------------------------------------------------

auto locate_in_region(const PlaneRegion& a, const PlanePoint& p) -> Result<Place> {
    std::int64_t turns = 0;
    return try_find_first(a.loops(), [&](const Points& loop) -> Result<std::optional<Place>> {
        const auto counts = winding_counts(loop, p);
        if (!counts) {
            // A loop has at least 3 corners, so that this error means a point on a side.
            return counts.error() == MathError::domain_error ? Result<Place>{Place::boundary} : std::unexpected(counts.error());
        }
        turns += counts->turns;
        return {};
    }).and_then([&](auto decided) -> Result<Place> {
        if (decided) {
            return *std::move(decided);
        }
        return turns > 0 ? Place::inside : Place::outside;
    });
}
auto region_parts(const PlaneRegion& a) -> Result<std::vector<PlaneRegion>> {
    using Parts = std::vector<PlaneRegion>;
    std::vector<Loops> parts;
    std::vector<RootSum> areas;
    return try_for_each(a.loops(), [&](const Points& loop) -> Result<void> {
        return is_outer(loop) ? polygon_area(loop).transform([&](const auto& area) {
                parts.push_back({loop});
                areas.push_back(area);
            }) : Result<void>{};
    }).and_then([&]() -> Result<Parts> {
        return try_for_each(a.loops(), [&](const Points& hole) -> Result<void> {
            if (is_outer(hole)) {
                return {};
            }
            // It belongs to the smallest outer loop around it.
            std::optional<std::size_t> best;
            return try_for_each(std::views::iota(0UZ, parts.size()), [&](std::size_t i) -> Result<void> {
                if (best && areas[i] >= areas[*best]) {
                    return {};
                }
                return is_around(parts[i].front(), hole).transform([&](const auto& around) { best = around ? std::optional{i} : best; });
            }).transform([&] {
                if (best) {
                    parts[*best].push_back(hole);
                }
            });
        }).and_then([&]() -> Result<Parts> {
            Parts out;
            for (Loops& part : parts) {
                std::ranges::sort(part, loop_before);
                out.push_back(RegionMaker::of(std::move(part)));
            }
            return std::move(out);
        });
    });
}
auto without_holes(const PlaneRegion& a) -> Result<PlaneRegion> {
    Loops outer;
    std::ranges::copy_if(a.loops(), std::back_inserter(outer), is_outer);
    return PlaneRegion::make(outer, FillRule::positive);
}
auto holes_of_region(const PlaneRegion& a) -> Result<PlaneRegion> {
    return without_holes(a).and_then([&](const PlaneRegion& whole) { return plane_difference(whole, a); });
}

// ---- Measures ----------------------------------------------------------------------------------

auto plane_region_area(const PlaneRegion& a) -> Result<RootSum> {
    return sum_over(a.loops(), [](const Points& p) { return polygon_area(p); });
}
auto plane_region_perimeter(const PlaneRegion& a) -> Result<RootSum> {
    return sum_over(a.loops(), [](const Points& p) { return polygon_perimeter(p); });
}
auto plane_region_centroid(const PlaneRegion& a) -> Result<PlanePoint> {
    if (a.is_empty()) {
        return make_error<PlanePoint>(MathError::domain_error);
    }
    return plane_region_area(a).and_then([](const RootSum& area) { return area.reciprocal(); }).and_then([&](const RootSum& r) {
        return plane_region_moment(a, 1, 0).and_then([&](const RootSum& x) {
            return plane_region_moment(a, 0, 1).transform([&](const RootSum& y) { return PlanePoint{.x = x * r, .y = y * r}; });
        });
    });
}
auto plane_region_moment(const PlaneRegion& a, std::size_t i, std::size_t j) -> Result<RootSum> {
    if (i > kHighestDegree || j > kHighestDegree || i + j > kHighestDegree) {
        return make_error<RootSum>(MathError::overflow);
    }
    return sum_over(a.loops(), [&](const Points& p) { return polygon_moment(p, i, j).transform([&](const RootSum& m) { return is_outer(p) ? m : -m; }); });
}

}  // namespace nimblecas::geometry
