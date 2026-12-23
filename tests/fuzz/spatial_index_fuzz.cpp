// Fuzz tests for nimblecas.spatial_index (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every answer is compared with a look at all points. Many coordinates are small integers, so that
// points lie on each other, on splitting planes and on the borders of boxes.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.spatial_index;

using namespace nimblecas;
using namespace nimblecas::spatial;

namespace {

using i64 = std::int64_t;
using u64 = std::uint64_t;
using Numbers = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto good(const Point& p, std::size_t d) -> bool {
    return p.size() == d && std::ranges::all_of(p, [](double x) { return std::abs(x) <= 1e150; });
}
// Points of dimension d from a list of numbers; what is left over is dropped.
auto points_of(const Numbers& raw, std::size_t d) -> std::vector<Point> {
    std::vector<Point> out;
    for (auto rest = std::span(raw); rest.size() >= d; rest = rest.subspan(d)) {
        out.emplace_back(rest.begin(), rest.begin() + static_cast<std::ptrdiff_t>(d));
    }
    return out;
}
auto inside(const Point& p, const Box& box) -> bool {
    return std::ranges::all_of(std::views::zip(box.low, p, box.high), [](const auto& t) { return std::get<0>(t) <= std::get<1>(t) && std::get<1>(t) <= std::get<2>(t); });
}
auto chosen(const std::vector<Point>& points, auto rule) -> Indices {
    return std::views::iota(std::size_t{0}, points.size()) | std::views::filter([&](std::size_t i) { return rule(points[i]); }) | std::ranges::to<Indices>();
}
auto square(const Point& p, const Point& q) -> double {
    double sum = 0;
    for (const auto& [x, y] : std::views::zip(p, q)) {
        sum += (x - y) * (x - y);
    }
    return sum;
}

auto trees(const Numbers& raw, i64 dimensions, const Numbers& ends, double radius, i64 wanted) -> fuzz::Verdict {
    const auto d = static_cast<std::size_t>(dimensions);
    const auto points = points_of(raw, d);
    const auto tree = KdTree::make(points);
    if (!std::ranges::all_of(points, [&](const Point& p) { return good(p, d); })) {
        return holds(!tree, "accepted a bad point");
    }
    const Box box{.low = Point(ends.begin(), ends.begin() + dimensions), .high = Point(ends.begin() + 4, ends.begin() + 4 + dimensions)};
    const auto found = tree->within(box);
    const auto flat = RangeTree::make(points);
    if (flat.has_value() != (points.empty() || d == 2)) {
        return "RangeTree::make";
    }
    if (!good(box.low, d) || !good(box.high, d)) {
        return holds(!found && (d != 2 || (!flat->count(box) && !flat->within(box))) && (good(box.low, d) || !tree->nearest(box.low)), "accepted a bad box");
    }
    const Indices want = chosen(points, [&](const Point& p) { return inside(p, box); });
    if (found != want || (flat && d == 2 && (flat->count(box) != want.size() || flat->within(box) != want || flat->size() != points.size()))) {
        return "box";
    }
    const auto circle = tree->within_distance(box.low, radius);
    if (!(radius >= 0 && radius <= 1e150)) {
        return holds(!circle, "accepted a bad radius");
    }
    if (circle != chosen(points, [&](const Point& p) { return square(p, box.low) <= radius * radius; })) {
        return "circle";
    }
    std::vector<std::pair<double, std::size_t>> by_distance;
    for (std::size_t i = 0; i < points.size(); ++i) {
        by_distance.emplace_back(square(points[i], box.low), i);
    }
    std::ranges::sort(by_distance);
    by_distance.resize(std::min(by_distance.size(), static_cast<std::size_t>(wanted)));
    return holds(tree->size() == points.size() && std::ranges::equal(*tree->nearest(box.low, static_cast<std::size_t>(wanted)), by_distance,
                                                                     [](const Neighbour& a, const auto& b) { return a.index == b.second && a.distance == std::sqrt(b.first); }), "nearest");
}
auto intervals(const Numbers& raw, double low, double high) -> fuzz::Verdict {
    const auto points = points_of(raw, 2);
    std::vector<std::pair<double, double>> list;
    for (const Point& p : points) {
        list.emplace_back(p[0], p[1]);
    }
    const auto tree = IntervalTree::make(list);
    if (!std::ranges::all_of(points, [](const Point& p) { return good(p, 2) && p[0] <= p[1]; })) {
        return holds(!tree, "accepted a bad interval");
    }
    const auto found = tree->meeting(low, high);
    if (!good({low, high}, 2)) {
        return holds(!found, "accepted a bad question");
    }
    return holds(tree->size() == list.size() && found == chosen(points, [&](const Point& p) { return low <= high && p[0] <= high && low <= p[1]; }) &&
                     tree->containing(low) == chosen(points, [&](const Point& p) { return p[0] <= low && low <= p[1]; }), "intervals");
}
auto grids(const Numbers& raw, i64 dimensions, i64 capacity, const Numbers& ends) -> fuzz::Verdict {
    const auto d = static_cast<std::size_t>(dimensions);
    auto grid = GridFile::make(d, static_cast<std::size_t>(capacity));
    if (capacity == 0) {
        return holds(!grid, "accepted empty buckets");
    }
    std::vector<std::pair<Point, u64>> model;
    std::size_t step = 0;
    for (const Point& p : points_of(raw, d)) {
        // Each fourth step takes something away, the others name points modulo 3.
        const u64 name = ++step % 3;
        const bool insert = step % 4 != 0;
        const auto done = insert ? grid->insert(p, name) : grid->erase(p, name);
        if (!good(p, d)) {
            if (done) {
                return "accepted a bad point";
            }
            continue;
        }
        const auto there = std::ranges::find(model, std::pair{p, name});
        if (done != ((there == model.end()) == insert)) {
            return "a step reports the wrong thing";
        }
        if (insert && there == model.end()) {
            model.emplace_back(p, name);
        } else if (!insert && there != model.end()) {
            model.erase(there);
        }
        if (!grid->valid() || grid->size() != model.size()) {
            return "an invariant is broken";
        }
    }
    const auto names = [&](const Box& box) {
        auto out = model | std::views::filter([&](const auto& m) { return inside(m.first, box); }) | std::views::values | std::ranges::to<std::vector<u64>>();
        std::ranges::sort(out);
        return out;
    };
    const Box box{.low = Point(ends.begin(), ends.begin() + dimensions), .high = Point(ends.begin() + 4, ends.begin() + 4 + dimensions)};
    if (!good(box.low, d) || !good(box.high, d)) {
        return holds(!grid->within(box), "accepted a bad box");
    }
    return holds(grid->within(box) == names(box) && grid->at(box.low) == names({.low = box.low, .high = box.low}) && grid->cells() >= grid->buckets(), "search");
}
auto inverted(const std::vector<i64>& program, i64 question) -> fuzz::Verdict {
    const auto keys_of = [](i64 bits) {
        std::set<std::string> keys;
        for (int i = 0; i < 4; ++i) {
            if ((bits >> i & 1) != 0) {
                keys.insert(std::string(1, static_cast<char>('a' + i)));
            }
        }
        return keys;
    };
    InvertedFile file;
    std::map<u64, std::set<std::string>> model;
    for (const i64 step : program) {
        const auto record = static_cast<u64>(step / 32);
        if (step % 32 >= 16) {
            if (file.erase(record) != (model.erase(record) == 1)) {
                return "erase";
            }
        } else if (file.insert(record, keys_of(step % 16)) != model.insert_or_assign(record, keys_of(step % 16)).second) {
            return "insert";
        }
    }
    const auto all = keys_of(question % 16);
    const auto any = keys_of(question / 16 % 16);
    const auto none = keys_of(question / 256);
    std::vector<u64> want;
    std::vector<u64> with_a;
    for (const auto& [record, keys] : model) {
        const auto has = [&](const std::string& k) { return keys.contains(k); };
        if (std::ranges::all_of(all, has) && (any.empty() || std::ranges::any_of(any, has)) && std::ranges::none_of(none, has)) {
            want.push_back(record);
        }
        if (has("a")) {
            with_a.push_back(record);
        }
        if (file.keys_of(record) != keys) {
            return "keys";
        }
    }
    return holds(file.matching(all, any, none) == want && file.with("a") == with_a && file.with("z").empty() && file.size() == model.size() && file.keys_of(99).empty(), "matching");
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::mapped(fuzz::integers(-4, 4), [](i64 x) { return static_cast<double>(x); });
    const auto number = fuzz::mixed(small, fuzz::reals(-4, 4), 0.3);
    const auto wild = fuzz::mixed(number, fuzz::any_real(), 0.03);
    return fuzz::Suite("fuzz: nimblecas.spatial_index", 1500)
        .law("KdTree", trees, fuzz::vectors_of(number, 0, 90), fuzz::integers(1, 4), fuzz::vectors_of(number, 8, 8), fuzz::reals(0, 5), fuzz::integers(0, 12))
        .law("RangeTree", trees, fuzz::vectors_of(number, 0, 90), fuzz::integers(2, 2), fuzz::vectors_of(number, 8, 8), fuzz::reals(0, 5), fuzz::integers(0, 60))
        .law("any_numbers", trees, fuzz::vectors_of(wild, 0, 12), fuzz::integers(1, 3), fuzz::vectors_of(wild, 8, 8), wild, fuzz::integers(0, 5))
        .law("IntervalTree", intervals, fuzz::mapped(fuzz::vectors_of(number, 0, 60), [](Numbers x) {
                 for (std::size_t i = 1; i < x.size(); i += 2) {
                     x[i] = x.at(i - 1) + std::abs(x[i]);
                 }
                 return x;
             }), number, number)
        .law("any_intervals", intervals, fuzz::vectors_of(wild, 0, 4), wild, wild)
        .law("GridFile", grids, fuzz::vectors_of(number, 0, 120), fuzz::integers(1, 4), fuzz::integers(0, 5), fuzz::vectors_of(number, 8, 8))
        .law("GridFile_any", grids, fuzz::vectors_of(wild, 0, 60), fuzz::integers(1, 2), fuzz::integers(1, 2), fuzz::vectors_of(wild, 8, 8))
        .law("InvertedFile", inverted, fuzz::vectors_of(fuzz::integers(0, 319), 0, 25), fuzz::integers(0, 4095))
        .run();
}
