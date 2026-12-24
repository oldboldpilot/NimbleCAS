// Fuzz tests for nimblecas.plane_regions (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Two sources beside the module: the winding numbers of the given outlines at points that are on no side,
// and squares of a grid, whose parts and holes are found by going from square to square.

import std;
import nimblecas.core;
import nimblecas.plane_regions;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.computational_geometry;
import nimblecas.plane_geometry;
import nimblecas.polygon_geometry;
import nimblecas.root_sums;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::geometry;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Points = std::vector<PlanePoint>;
using Loops = std::vector<Points>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n, i64 d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(i64 n, i64 d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto at(i64 x, i64 y) -> PlanePoint { return plane_point(q(x), q(y)); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto next_of(std::size_t i, std::size_t n) -> std::size_t { return i + 1 == n ? 0 : i + 1; }
auto before(const PlanePoint& p, const PlanePoint& r) -> bool { return p.x != r.x ? p.x < r.x : p.y < r.y; }

auto outline(const Numbers& n) -> Points {
    Points p;
    for (std::size_t i = 0; i + 1 < n.size(); i += 2) {
        p.push_back(at(n.at(i), n.at(i + 1)));
    }
    return p;
}
auto share_a_side(const Points& p, const Points& o) -> bool {
    for (std::size_t k = 0; k < p.size(); ++k) {
        for (std::size_t l = 0; l < o.size(); ++l) {
            if (common_segment(p.at(k), p.at(next_of(k, p.size())), o.at(l), o.at(next_of(l, o.size()))).transform([](const auto& ends) { return ends.size() > 1; }).value_or(false)) {
                return true;
            }
        }
    }
    return false;
}
// What the interface says about the loops.
auto well_formed(const PlaneRegion& r) -> bool {
    const Loops& loops = r.loops();
    for (std::size_t i = 0; i < loops.size(); ++i) {
        const Points& p = loops.at(i);
        if (is_simple_outline(p) != true || std::ranges::min_element(p, before) != p.begin() || (i > 0 && !std::ranges::lexicographical_compare(loops.at(i - 1), p, before))) {
            return false;
        }
        for (std::size_t j = 0; j < i; ++j) {
            if (share_a_side(p, loops.at(j))) {
                return false;
            }
        }
    }
    return true;
}
// No line with small whole coefficients goes through this point.
auto free_point(i64 x, i64 y) -> PlanePoint { return plane_point(q(1000 * x + 501, 1000), q(1000000 * y + 500017, 1000000)); }

auto outlines(const Numbers& m, const Numbers& n, const Numbers& cells, i64 a, i64 b, i64 c) -> fuzz::Verdict {
    const Points p = outline(m);
    const Points o = outline(n);
    if (p.size() < 3 || o.size() < 3) {
        return holds(PlaneRegion::make(Loops{p, o}, FillRule::odd) == kDomain, "too few corners");
    }
    const Loops both{p, o};
    const auto odd = PlaneRegion::make(both, FillRule::odd);
    const auto nonzero = PlaneRegion::make(both, FillRule::nonzero);
    const auto positive = PlaneRegion::make(both, FillRule::positive);
    if (!odd || !nonzero || !positive) { return "make gives an error"; }
    const auto first = PlaneRegion::make(Loops{p}, FillRule::nonzero);
    const auto second = PlaneRegion::make(Loops{o}, FillRule::odd);
    if (!first || !second) { return "make gives an error"; }
    const auto sum = plane_union(*first, *second);
    const auto common = plane_intersection(*first, *second);
    const auto rest = plane_difference(*first, *second);
    const auto one = plane_symmetric_difference(*first, *second);
    if (!sum || !common || !rest || !one) { return "plane_union, plane_intersection, plane_difference or plane_symmetric_difference gives an error"; }
    const PlaneLine line{.a = z(a), .b = z(b), .c = z(c)};
    const auto side = region_beside_line(*first, line);
    if ((a == 0 && b == 0) != (side == kDomain)) {
        return "no line";
    }
    if (!std::ranges::all_of(std::array{*odd, *nonzero, *positive, *first, *second, *sum, *common, *rest, *one}, well_formed)) {
        return "the loops";
    }
    const auto in = [](const PlaneRegion& r, const PlanePoint& x) { return locate_in_region(r, x) == Place::inside; };
    for (std::size_t i = 0; i + 1 < cells.size(); i += 2) {
        const PlanePoint x = free_point(cells.at(i), cells.at(i + 1));
        const auto winding_counts_result = winding_counts(p, x);
        if (!winding_counts_result) { return "winding_counts gives an error"; }
        const i64 u = winding_counts_result->turns;
        const auto winding_counts_result_2 = winding_counts(o, x);
        if (!winding_counts_result_2) { return "winding_counts gives an error"; }
        const i64 v = winding_counts_result_2->turns;
        const bool in_p = u != 0;
        const bool in_o = v % 2 != 0;
        if (in(*odd, x) != ((u + v) % 2 != 0) || in(*nonzero, x) != (u + v != 0) || in(*positive, x) != (u + v > 0)) {
            return "a rule";
        }
        if (in(*sum, x) != (in_p || in_o) || in(*common, x) != (in_p && in_o) || in(*rest, x) != (in_p && !in_o) || in(*one, x) != (in_p != in_o)) {
            return "a set";
        }
        if (side && in(*side, x) != (in_p && side_of_line(line, x) == 1)) {
            return "beside a line";
        }
    }
    const auto area = [](const PlaneRegion& r) { return plane_region_area(r); };
    const auto area_result = area(*sum);
    const auto area_result_2 = area(*common);
    const auto area_result_3 = area(*first);
    const auto area_result_4 = area(*second);
    if (!area_result || !area_result_2 || !area_result_3 || !area_result_4) { return "area gives an error"; }
    if (*area_result + *area_result_2 != *area_result_3 + *area_result_4) {
        return "areas";
    }
    const auto area_result_5 = area(*rest);
    const auto area_result_6 = area(*common);
    const auto area_result_7 = area(*first);
    if (!area_result_5 || !area_result_6 || !area_result_7) { return "area gives an error"; }
    if (*area_result_5 + *area_result_6 != *area_result_7) {
        return "areas";
    }
    const auto area_result_8 = area(*one);
    const auto area_result_9 = area(*common);
    const auto area_result_10 = area(*sum);
    if (!area_result_8 || !area_result_9 || !area_result_10) { return "area gives an error"; }
    if (*area_result_8 + *area_result_9 != *area_result_10) {
        return "areas";
    }
    if (is_simple_outline(p) == true) {
        const auto signs = polygon_area(p);
        if (!signs) { return "polygon_area gives an error"; }
        if (area(*first) != (signs->sign() < 0 ? -*signs : *signs)) {
            return "area of an outline";
        }
    }
    if (is_region_within(*common, *first) != true || is_region_within(*first, *second) != rest->is_empty() || plane_union(*rest, *common) != *first || plane_difference(*sum, *second) != *rest || plane_union(*second, *first) != *sum) {
        return "laws";
    }
    if (side) {
        const auto other = region_beside_line(*first, {.a = z(-a), .b = z(-b), .c = z(-c)});
        if (!other) { return "region_beside_line gives an error"; }
        if (plane_union(*side, *other) != *first) {
            return "both sides";
        }
        const auto plane_intersection_result = plane_intersection(*side, *other);
        if (!plane_intersection_result) { return "plane_intersection gives an error"; }
        if (!plane_intersection_result->is_empty()) {
            return "both sides";
        }
    }
    const auto whole = without_holes(*nonzero);
    const auto holes = holes_of_region(*nonzero);
    if (!whole || !holes) { return "without_holes or holes_of_region gives an error"; }
    PlaneRegion again;
    RootSum total;
    std::size_t loops = 0;
    const auto region_parts_result = region_parts(*nonzero);
    if (!region_parts_result) { return "region_parts gives an error"; }
    for (const PlaneRegion& part : *region_parts_result) {
        const auto plane_union_result = plane_union(again, part);
        if (!plane_union_result) { return "plane_union gives an error"; }
        again = *plane_union_result;
        const auto area_result_11 = area(part);
        if (!area_result_11) { return "area gives an error"; }
        total = total + *area_result_11;
        loops += part.loops().size();
        if (!well_formed(part)) {
            return "a part";
        }
        const auto region_parts_result_2 = region_parts(part);
        if (!region_parts_result_2) { return "region_parts gives an error"; }
        if (region_parts_result_2->size() != 1) {
            return "a part";
        }
    }
    return holds(again == *nonzero && total == area(*nonzero) && loops == nonzero->loops().size() && zip_results(area(*whole), area(*nonzero), area(*holes)).transform(unpacked([](const auto& all, const auto& kept, const auto& cut) { return all == kept + cut; })).value_or(false) && plane_union(*nonzero, *holes) == *whole, "parts and holes");
}

// ---- Squares -----------------------------------------------------------------------------------

constexpr std::size_t kSquares = 5;
constexpr std::size_t kEdge = 7;  // with an empty row on each side
using Cells = std::array<std::array<bool, kEdge>, kEdge>;
using Cell = std::pair<std::size_t, std::size_t>;

auto cells_of(const Numbers& n) -> Cells {
    Cells c{};
    for (std::size_t i = 0; i < n.size(); ++i) {
        c.at(1 + i / kSquares).at(1 + i % kSquares) = n.at(i) > 0;
    }
    return c;
}
auto region_of(const Cells& c) -> PlaneRegion {
    Loops boxes;
    for (std::size_t i = 0; i < kEdge; ++i) {
        for (std::size_t j = 0; j < kEdge; ++j) {
            if (c.at(i).at(j)) {
                const auto x = static_cast<i64>(i) - 1;
                const auto y = static_cast<i64>(j) - 1;
                boxes.push_back({at(x, y), at(x + 1, y), at(x + 1, y + 1), at(x, y + 1)});
            }
        }
    }
    return PlaneRegion::make(boxes, FillRule::nonzero).transform([&](const auto& value) -> PlaneRegion { return value; }).value_or(PlaneRegion{});
}
// The squares that hang together with this one over sides, all full or all empty.
auto area_at(const Cells& c, const Cell& start) -> Cells {
    Cells out{};
    std::vector<Cell> todo{start};
    const bool full = c.at(start.first).at(start.second);
    while (!todo.empty()) {
        const auto [x, y] = todo.back();
        todo.pop_back();
        if (x >= kEdge || y >= kEdge || c.at(x).at(y) != full || out.at(x).at(y)) {
            continue;
        }
        out.at(x).at(y) = true;
        todo.insert(todo.end(), {{x + 1, y}, {x, y + 1}});
        if (x > 0) {
            todo.emplace_back(x - 1, y);
        }
        if (y > 0) {
            todo.emplace_back(x, y - 1);
        }
    }
    return out;
}
auto parts_of(const Cells& c) -> std::vector<Cells> {
    std::vector<Cells> parts;
    for (std::size_t x = 0; x < kEdge; ++x) {
        for (std::size_t y = 0; y < kEdge; ++y) {
            if (c.at(x).at(y) && std::ranges::none_of(parts, [&](const Cells& p) { return p.at(x).at(y); })) {
                parts.push_back(area_at(c, {x, y}));
            }
        }
    }
    return parts;
}
auto merged(const Cells& a, const Cells& b, const auto& rule) -> Cells {
    Cells out{};
    for (std::size_t x = 0; x < kEdge; ++x) {
        std::ranges::transform(a.at(x), b.at(x), out.at(x).begin(), rule);
    }
    return out;
}
auto power(i64 x, i64 k) -> i64 {
    i64 out = 1;
    for (i64 i = 0; i < k; ++i) {
        out *= x;
    }
    return out;
}
auto square_sets(const Numbers& m, const Numbers& n) -> fuzz::Verdict {
    const Cells a = cells_of(m);
    const Cells b = cells_of(n);
    const PlaneRegion r = region_of(a);
    const PlaneRegion s = region_of(b);
    const Cells rest = merged(a, b, [](bool in_a, bool in_b) { return in_a && !in_b; });
    if (plane_union(r, s) != region_of(merged(a, b, std::logical_or{})) || plane_intersection(r, s) != region_of(merged(a, b, std::logical_and{})) || plane_difference(r, s) != region_of(rest) || plane_symmetric_difference(r, s) != region_of(merged(a, b, std::not_equal_to{}))) {
        return "sets";
    }
    bool touch = false;
    for (std::size_t x = 1; x + 1 < kEdge; ++x) {
        for (std::size_t y = 1; y + 1 < kEdge; ++y) {
            for (std::size_t k = x - 1; k < x + 2; ++k) {
                for (std::size_t l = y - 1; l < y + 2; ++l) {
                    touch = touch || (a.at(x).at(y) && b.at(k).at(l));
                }
            }
        }
    }
    return holds(regions_meet(r, s) == touch && is_region_within(r, s) == (rest == Cells{}), "touching");
}
auto square_measures(const Numbers& m, i64 i, i64 j) -> fuzz::Verdict {
    const Cells a = cells_of(m);
    const PlaneRegion r = region_of(a);
    i64 count = 0;
    i64 sides = 0;
    RootSum moment;
    for (std::size_t x = 1; x + 1 < kEdge; ++x) {
        for (std::size_t y = 1; y + 1 < kEdge; ++y) {
            if (!a.at(x).at(y)) {
                continue;
            }
            const auto u = static_cast<i64>(x) - 1;
            const auto v = static_cast<i64>(y) - 1;
            ++count;
            moment = moment + z((power(u + 1, i + 1) - power(u, i + 1)) * (power(v + 1, j + 1) - power(v, j + 1)), (i + 1) * (j + 1));
            sides += (a.at(x - 1).at(y) ? 0 : 1) + (a.at(x + 1).at(y) ? 0 : 1) + (a.at(x).at(y - 1) ? 0 : 1) + (a.at(x).at(y + 1) ? 0 : 1);
        }
    }
    if (plane_region_area(r) != z(count) || plane_region_perimeter(r) != z(sides) || plane_region_moment(r, static_cast<std::size_t>(i), static_cast<std::size_t>(j)) != moment || plane_region_moment(r, 20, static_cast<std::size_t>(5 + j)) != std::unexpected(MathError::overflow)) {
        return "measures";
    }
    const auto centroid = plane_region_centroid(r);
    if (count == 0 ? centroid != kDomain : centroid->x * z(count) != plane_region_moment(r, 1, 0) || centroid->y * z(count) != plane_region_moment(r, 0, 1)) {
        return "centroid";
    }
    const auto want = parts_of(a);
    const auto parts = region_parts(r);
    if (!parts) { return "region_parts gives an error"; }
    if (parts->size() != want.size() || !std::ranges::all_of(want, [&](const Cells& p) { return std::ranges::contains(*parts, region_of(p)); })) {
        return "parts";
    }
    // A square is enclosed if one part alone keeps it from the edge; outer loops belong to one part.
    Cells filled = a;
    for (const Cells& part : want) {
        filled = merged(filled, area_at(part, {0, 0}), [](bool full, bool outside) { return full || !outside; });
    }
    return holds(without_holes(r) == region_of(filled) && holes_of_region(r) == region_of(merged(filled, a, [](bool full, bool in_a) { return full && !in_a; })), "holes");
}

}  // namespace

auto main() -> int {
    const auto corners = fuzz::vectors_of(fuzz::integers(0, 6), 4, 12);
    const auto places = fuzz::vectors_of(fuzz::integers(-1, 6), 12, 12);
    const auto cells = fuzz::vectors_of(fuzz::integers(0, 1), 25, 25);
    const auto many = fuzz::vectors_of(fuzz::integers(-1, 6), 25, 25);
    const auto few = fuzz::vectors_of(fuzz::integers(-20, 1), 25, 25);
    const auto small = fuzz::integers(-3, 3);
    const auto constant = fuzz::integers(-9, 9);
    const auto degree = fuzz::integers(0, 3);
    return fuzz::Suite("fuzz: nimblecas.plane_regions", 25)
        .function("make", outlines, corners, corners, places, small, small, constant)
        .function("plane_union", outlines, corners, corners, places, small, small, constant)
        .function("plane_intersection", outlines, corners, corners, places, small, small, constant)
        .function("plane_difference", square_sets, cells, cells)
        .function("plane_symmetric_difference", square_sets, cells, cells)
        .function("region_beside_line", outlines, corners, corners, places, small, small, constant)
        .function("is_region_within", square_sets, cells, many)
        .function("regions_meet", square_sets, few, few)
        .function("locate_in_region", outlines, corners, corners, places, small, small, constant)
        .function("region_parts", square_measures, cells, degree, degree)
        .function("without_holes", square_measures, many, degree, degree)
        .function("holes_of_region", outlines, corners, corners, places, small, small, constant)
        .function("plane_region_area", outlines, corners, corners, places, small, small, constant)
        .function("plane_region_perimeter", square_measures, cells, degree, degree)
        .function("plane_region_centroid", square_measures, many, degree, degree)
        .function("plane_region_moment", square_measures, cells, degree, degree)
        .run();
}
