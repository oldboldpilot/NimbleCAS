// Exact measures of polygons.
// @author Olumuyiwa Oluwasanmi

module nimblecas.polygon_geometry;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.plane_geometry;
import nimblecas.root_sums;

namespace nimblecas::geometry {

namespace {

using Outline = std::span<const PlanePoint>;
using Points = std::vector<PlanePoint>;
constexpr std::size_t kMostCorners = 2000;
constexpr std::size_t kHighestDegree = 24;

auto cross(const PlanePoint& p, const PlanePoint& q) -> RootSum { return p.x * q.y - p.y * q.x; }
auto before(const PlanePoint& p, const PlanePoint& q) -> bool {
    const auto order = p.x <=> q.x;
    return order != 0 ? order < 0 : p.y < q.y;
}
// p, or the reason why it cannot be used.
auto counted(Outline p, std::size_t least) -> Result<Outline> {
    return p.size() < least ? make_error<Outline>(MathError::domain_error) : p.size() > kMostCorners ? make_error<Outline>(MathError::overflow) : Result<Outline>{p};
}
auto after(std::size_t i, std::size_t n) -> std::size_t { return i + 1 == n ? 0 : i + 1; }
auto earlier(std::size_t i, std::size_t n) -> std::size_t { return i == 0 ? n - 1 : i - 1; }
// f(corner, next corner) for each side.
auto each_side(Outline p, const auto& f) -> void {
    for (std::size_t i = 0; i < p.size(); ++i) {
        const std::size_t next = after(i, p.size());
        f(p[i], p[next]);
    }
}
auto between(const PlanePoint& a, const PlanePoint& b, const PlanePoint& p) -> bool {
    return ((p.x - a.x) * (p.x - b.x) + (p.y - a.y) * (p.y - b.y)).sign() <= 0;
}
auto on_side(const PlanePoint& a, const PlanePoint& b, const PlanePoint& p) -> bool { return turn_of(a, b, p) == 0 && between(a, b, p); }
auto meet(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c, const PlanePoint& d) -> bool {
    const int ac = turn_of(a, b, c);
    const int ad = turn_of(a, b, d);
    const int ca = turn_of(c, d, a);
    const int cb = turn_of(c, d, b);
    return (ac * ad < 0 && ca * cb < 0) || (ac == 0 && between(a, b, c)) || (ad == 0 && between(a, b, d)) || (ca == 0 && between(c, d, a)) || (cb == 0 && between(c, d, b));
}
auto simple(Outline p) -> bool {
    for (std::size_t i = 0; i < p.size(); ++i) {
        const std::size_t next = after(i, p.size());
        const std::size_t last = after(next, p.size());
        if (turn_of(p[i], p[next], p[last]) == 0) {
            return false;
        }
        for (std::size_t j = next + 1; next != 0 && j < p.size(); ++j) {
            const std::size_t end = after(j, p.size());
            if (end == i) {
                continue;
            }
            if (meet(p[i], p[next], p[j], p[end])) {
                return false;
            }
        }
    }
    return true;
}
auto twice_signed_area(Outline p) -> RootSum {
    RootSum sum;
    each_side(p, [&](const PlanePoint& a, const PlanePoint& b) { sum = sum + cross(a, b); });
    return sum;
}

// a^0 to a^n
auto powers(const RootSum& a, std::size_t n) -> std::vector<RootSum> {
    std::vector<RootSum> out{RootSum::from_int(1)};
    while (out.size() <= n) {
        out.push_back(out.back() * a);
    }
    return out;
}
auto binomial(std::size_t n, std::size_t k) -> std::int64_t {
    std::int64_t c = 1;
    for (std::size_t i = 0; i < k; ++i) {
        c = c * static_cast<std::int64_t>(n - i) / static_cast<std::int64_t>(i + 1);
    }
    return c;
}
// The integral of x^i y^j with the sign of the area. Each side makes a triangle with the origin, where
// the integral of a product of powers of the barycentric coordinates is known.
auto signed_moment(Outline p, std::size_t i, std::size_t j) -> RootSum {
    RootSum sum;
    each_side(p, [&](const PlanePoint& a, const PlanePoint& b) {
        const RootSum area = cross(a, b);
        if (area.is_zero()) {
            return;
        }
        const auto ax = powers(a.x, i);
        const auto bx = powers(b.x, i);
        const auto ay = powers(a.y, j);
        const auto by = powers(b.y, j);
        RootSum part;
        for (std::size_t k = 0; k <= i; ++k) {
            for (std::size_t l = 0; l <= j; ++l) {
                const std::size_t kk = i - k;
                const std::size_t ll = j - l;
                const BigRational weight = BigRational::from_int(binomial(k + l, l)).multiply(BigRational::from_int(binomial(kk + ll, ll)));
                part = part + (ax[k] * bx[kk] * ay[l] * by[ll]).scale(weight);
            }
        }
        sum = sum + area * part;
    });
    const auto n = static_cast<std::int64_t>(i + j);
    const BigInt below = BigInt::from_i64((n + 1) * (n + 2)) * BigInt::from_i64(binomial(i + j, i));
    return sum.scale(BigRational::make(BigInt::from_i64(1), below).value_or(BigRational{}));
}

auto outside(const PlaneCircle& k, const PlanePoint& p) -> bool { return squared_distance(p, k.centre) > k.squared_radius; }

}  // namespace

// ---- Shape -------------------------------------------------------------------------------------

auto is_simple_outline(std::span<const PlanePoint> polygon) -> Result<bool> { return counted(polygon, 3).transform(simple); }
auto is_convex_outline(std::span<const PlanePoint> polygon) -> Result<bool> {
    return counted(polygon, 3).transform([](Outline p) {
        const int sense = turn_of(p[0], p[1], p[2]);
        for (std::size_t i = 0; i < p.size(); ++i) {
            const std::size_t next = after(i, p.size());
            const std::size_t last = after(next, p.size());
            if (sense == 0 || turn_of(p[i], p[next], p[last]) != sense) {
                return false;
            }
        }
        return simple(p);
    });
}
auto tidy_outline(std::span<const PlanePoint> polygon) -> Result<std::vector<PlanePoint>> {
    return counted(polygon, 3).and_then([](Outline p) -> Result<Points> {
        const int sense = twice_signed_area(p).sign();
        if (sense == 0) {
            return make_error<Points>(MathError::domain_error);
        }
        // The area stays the same, so that at least three corners stay.
        Points out(p.begin(), p.end());
        for (bool changed = true; changed;) {
            changed = false;
            for (std::size_t i = 0; i < out.size();) {
                const std::size_t last = earlier(i, out.size());
                const std::size_t next = after(i, out.size());
                if (on_side(out[last], out[next], out[i])) {
                    out.erase(std::next(out.begin(), static_cast<std::ptrdiff_t>(i)));
                    changed = true;
                } else {
                    ++i;
                }
            }
        }
        if (sense < 0) {
            std::ranges::reverse(out);
        }
        std::ranges::rotate(out, std::ranges::min_element(out, before));
        return out;
    });
}
auto inner_angles(std::span<const PlanePoint> polygon) -> Result<std::vector<PlaneAngle>> {
    return counted(polygon, 3).and_then([](Outline p) -> Result<std::vector<PlaneAngle>> {
        if (!simple(p)) {
            return make_error<std::vector<PlaneAngle>>(MathError::domain_error);
        }
        const bool positive = twice_signed_area(p).sign() > 0;
        Result<std::vector<PlaneAngle>> angles{std::in_place};
        for (std::size_t i = 0; i < p.size() && angles; ++i) {
            const std::size_t next = after(i, p.size());
            const std::size_t last = earlier(i, p.size());
            angles = (positive ? angle_at(p[next], p[i], p[last]) : angle_at(p[last], p[i], p[next])).transform([&](const PlaneAngle& v) {
                angles->push_back(v);
                return *std::move(angles);
            });
        }
        return angles;
    });
}
auto winding_counts(std::span<const PlanePoint> polygon, const PlanePoint& p) -> Result<WindingCounts> {
    return counted(polygon, 3).and_then([&](Outline sides) -> Result<WindingCounts> {
        WindingCounts counts;
        bool on = false;
        each_side(sides, [&](const PlanePoint& a, const PlanePoint& b) {
            on = on || on_side(a, b, p);
            const bool from_above = a.y > p.y;
            const bool to_above = b.y > p.y;
            // Up, with the point on the left, or down with the point on the right.
            if (from_above != to_above && turn_of(a, b, p) == (to_above ? 1 : -1)) {
                counts.turns += to_above ? 1 : -1;
                ++counts.crossings;
            }
        });
        return on ? make_error<WindingCounts>(MathError::domain_error) : Result<WindingCounts>{counts};
    });
}
auto regular_outline(const PlanePoint& centre, const PlanePoint& corner, std::size_t corners) -> Result<std::vector<PlanePoint>> {
    if (corners < 3 || centre == corner) {
        return make_error<Points>(MathError::domain_error);
    }
    if (24 % corners != 0) {
        return make_error<Points>(MathError::not_implemented);
    }
    Points out;
    const RootSum x = corner.x - centre.x;
    const RootSum y = corner.y - centre.y;
    for (std::size_t i = 0; i < corners; ++i) {
        const PlaneAngle v = angle_of_steps(static_cast<std::int64_t>(24 / corners * i));
        out.push_back({.x = centre.x + x * v.cosine - y * v.sine, .y = centre.y + x * v.sine + y * v.cosine});
    }
    return out;
}

// ---- Measures ----------------------------------------------------------------------------------

auto polygon_area(std::span<const PlanePoint> polygon) -> Result<RootSum> {
    return counted(polygon, 3).transform([](Outline p) { return signed_moment(p, 0, 0); });
}
auto polygon_perimeter(std::span<const PlanePoint> polygon) -> Result<RootSum> {
    return counted(polygon, 3).and_then([](Outline p) {
        Result<RootSum> sum;
        each_side(p, [&](const PlanePoint& a, const PlanePoint& b) {
            sum = sum.and_then([&](const RootSum& s) { return distance_between(a, b).transform([&](const RootSum& d) { return s + d; }); });
        });
        return sum;
    });
}
auto polygon_centroid(std::span<const PlanePoint> polygon) -> Result<PlanePoint> {
    return counted(polygon, 3).and_then([](Outline p) {
        return signed_moment(p, 0, 0).reciprocal().transform([&](const RootSum& r) { return PlanePoint{.x = signed_moment(p, 1, 0) * r, .y = signed_moment(p, 0, 1) * r}; }).transform_error([](MathError e) {
            return e == MathError::division_by_zero ? MathError::domain_error : e;
        });
    });
}
auto polygon_moment(std::span<const PlanePoint> polygon, std::size_t i, std::size_t j) -> Result<RootSum> {
    return counted(polygon, 3).and_then([&](Outline p) -> Result<RootSum> {
        if (i > kHighestDegree || j > kHighestDegree || i + j > kHighestDegree) {
            return make_error<RootSum>(MathError::overflow);
        }
        const int sense = twice_signed_area(p).sign();
        return sense == 0 ? make_error<RootSum>(MathError::domain_error) : Result<RootSum>{signed_moment(p, i, j).scale(BigRational::from_int(sense))};
    });
}
auto second_moments(std::span<const PlanePoint> polygon, const PlanePoint& p) -> Result<SecondMoments> {
    return counted(polygon, 3).and_then([&](Outline sides) {
        Points moved;
        std::ranges::transform(sides, std::back_inserter(moved), [&](const PlanePoint& a) { return PlanePoint{.x = a.x - p.x, .y = a.y - p.y}; });
        return polygon_moment(moved, 0, 2).and_then([&](const RootSum& yy) {
            return polygon_moment(moved, 2, 0).and_then([&](const RootSum& xx) {
                return polygon_moment(moved, 1, 1).transform([&](const RootSum& xy) { return SecondMoments{.about_x = yy, .about_y = xx, .product = xy}; });
            });
        });
    });
}

// ---- What encloses points ----------------------------------------------------------------------

auto plane_bounds(std::span<const PlanePoint> points) -> Result<PlaneBounds> {
    return counted(points, 1).transform([](Outline p) {
        PlaneBounds box{.low = p.front(), .high = p.front()};
        for (const PlanePoint& a : p) {
            box.low = {.x = std::min(box.low.x, a.x), .y = std::min(box.low.y, a.y)};
            box.high = {.x = std::max(box.high.x, a.x), .y = std::max(box.high.y, a.y)};
        }
        return box;
    });
}
auto smallest_circle(std::span<const PlanePoint> points) -> Result<PlaneCircle> {
    return counted(points, 1).and_then([](Outline given) {
        // Point by point (Welzl): one outside of the circle so far is on the next one. In a random
        // order few are; the order is fixed here, so that the time is the same in each run.
        Points p(given.begin(), given.end());
        std::mt19937_64 random{1};
        for (std::size_t n = p.size(); n > 1; --n) {
            const std::size_t last = n - 1;
            const std::size_t other = random() % n;
            std::swap(p[last], p[other]);
        }
        Result<PlaneCircle> k = PlaneCircle{.centre = p.front(), .squared_radius = {}};
        for (std::size_t a = 1; a < p.size() && k; ++a) {
            if (!outside(*k, p[a])) {
                continue;
            }
            k = PlaneCircle{.centre = p[a], .squared_radius = {}};
            for (std::size_t b = 0; b < a && k; ++b) {
                if (!outside(*k, p[b])) {
                    continue;
                }
                k = circle_on_diameter(p[a], p[b]);
                for (std::size_t c = 0; c < b && k; ++c) {
                    if (outside(*k, p[c])) {
                        k = circle_through(p[a], p[b], p[c]);
                    }
                }
            }
        }
        return k;
    });
}

}  // namespace nimblecas::geometry
