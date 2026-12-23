// Searching for points, intervals and records by several keys at once.
// @author Olumuyiwa Oluwasanmi

module nimblecas.spatial_index;

import std;
import nimblecas.core;

namespace nimblecas::spatial {

namespace {

constexpr double kMostCoordinate = 1e150;
constexpr std::size_t kMostCells = std::size_t{1} << 20;

auto good(double x) -> bool { return std::abs(x) <= kMostCoordinate; }  // false for NaN
auto good(const Point& p, std::size_t dimensions) -> bool {
    return p.size() == dimensions && std::ranges::all_of(p, [](double x) { return good(x); });
}
auto inside(const Point& p, const Box& box) -> bool {
    for (std::size_t i = 0; i < p.size(); ++i) {
        if (p[i] < box.low.at(i) || p[i] > box.high.at(i)) {
            return false;
        }
    }
    return true;
}
auto is_empty(const Box& box) -> bool {
    return std::ranges::any_of(std::views::zip(box.low, box.high), [](const auto& side) { return std::get<0>(side) > std::get<1>(side); });
}
auto square_distance(const Point& p, const Point& q) -> double {
    double sum = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        sum += (p[i] - q.at(i)) * (p[i] - q.at(i));
    }
    return sum;
}
auto numbers(std::size_t n) -> Indices { return std::views::iota(std::size_t{0}, n) | std::ranges::to<Indices>(); }
auto sorted(Indices x) -> Indices {
    std::ranges::sort(x);
    return x;
}

}  // namespace

// ---- Trees of points ---------------------------------------------------------------------------------

auto KdTree::make(std::vector<Point> points) -> Result<KdTree> {
    if (points.size() > std::size_t{1} << 26) {
        return make_error<KdTree>(MathError::overflow);
    }
    const std::size_t dimensions = points.empty() ? 1 : points.front().size();
    if (dimensions == 0 || !std::ranges::all_of(points, [&](const Point& p) { return good(p, dimensions); })) {
        return make_error<KdTree>(MathError::domain_error);
    }
    return KdTree(std::move(points));
}

KdTree::KdTree(std::vector<Point> points) : points_(std::move(points)), order_(numbers(points_.size())), axis_(points_.size()) {
    // No recursion is needed: the parts do not depend on each other.
    std::vector<Part> parts{{0, order_.size()}};
    while (!parts.empty()) {
        const auto [first, last] = parts.back();
        parts.pop_back();
        if (last - first < 2) {
            continue;
        }
        const auto part = std::span(order_).subspan(first, last - first);
        std::size_t widest = 0;
        double width = -1;
        for (std::size_t axis = 0; axis < points_.front().size(); ++axis) {
            const auto [low, high] = std::ranges::minmax(part | std::views::transform([&](std::size_t i) { return points_[i].at(axis); }));
            if (high - low > width) {
                width = high - low;
                widest = axis;
            }
        }
        const std::size_t middle = first + (last - first) / 2;
        std::ranges::nth_element(part, part.begin() + static_cast<std::ptrdiff_t>(middle - first), {}, [&](std::size_t i) { return points_[i].at(widest); });
        axis_[middle] = widest;
        parts.push_back({first, middle});
        parts.push_back({middle + 1, last});
    }
}

// A tree without points takes points of any dimension.
auto KdTree::fits(const Point& p) const -> bool { return good(p, points_.empty() ? p.size() : points_.front().size()); }

auto KdTree::within(const Box& box) const -> Result<Indices> {
    if (!fits(box.low) || !fits(box.high) || box.low.size() != box.high.size()) {
        return make_error<Indices>(MathError::domain_error);
    }
    Indices found;
    std::vector<Part> parts{{0, order_.size()}};
    while (!parts.empty()) {
        const auto [first, last] = parts.back();
        parts.pop_back();
        if (first == last) {
            continue;
        }
        const std::size_t middle = first + (last - first) / 2;
        const Point& p = points_[order_[middle]];
        const std::size_t axis = axis_[middle];
        if (inside(p, box)) {
            found.push_back(order_[middle]);
        }
        if (box.low.at(axis) <= p[axis]) {
            parts.push_back({first, middle});
        }
        if (box.high.at(axis) >= p[axis]) {
            parts.push_back({middle + 1, last});
        }
    }
    return sorted(std::move(found));
}

auto KdTree::within_distance(const Point& centre, double radius) const -> Result<Indices> {
    if (!fits(centre) || !good(radius) || radius < 0) {
        return make_error<Indices>(MathError::domain_error);
    }
    Indices found;
    std::vector<Part> parts{{0, order_.size()}};
    while (!parts.empty()) {
        const auto [first, last] = parts.back();
        parts.pop_back();
        if (first == last) {
            continue;
        }
        const std::size_t middle = first + (last - first) / 2;
        const Point& p = points_[order_[middle]];
        const std::size_t axis = axis_[middle];
        if (square_distance(p, centre) <= radius * radius) {
            found.push_back(order_[middle]);
        }
        // The other side is out of reach if the splitting plane is.
        const double beyond = centre.at(axis) - p[axis];
        const bool near = beyond * beyond <= radius * radius;
        if (beyond <= 0 || near) {
            parts.push_back({first, middle});
        }
        if (beyond >= 0 || near) {
            parts.push_back({middle + 1, last});
        }
    }
    return sorted(std::move(found));
}

auto KdTree::nearest(const Point& centre, std::size_t k) const -> Result<std::vector<Neighbour>> {
    if (!fits(centre)) {
        return make_error<std::vector<Neighbour>>(MathError::domain_error);
    }
    using Found = std::pair<double, std::size_t>;
    std::priority_queue<Found> best;  // the worst of them on top
    struct Side {
        Part part;
        double least;  // no point of the part is nearer, as a square
    };
    std::vector<Side> sides;
    if (k > 0) {
        sides.push_back({.part = {0, order_.size()}, .least = 0});
    }
    while (!sides.empty()) {
        const auto [part, least] = sides.back();
        sides.pop_back();
        if (part.first == part.last || (best.size() == k && least > best.top().first)) {
            continue;
        }
        const std::size_t middle = part.first + (part.last - part.first) / 2;
        const Point& p = points_[order_[middle]];
        const Found here{square_distance(p, centre), order_[middle]};
        if (best.size() < k) {
            best.push(here);
        } else if (here < best.top()) {
            best.pop();
            best.push(here);
        }
        const std::size_t axis = axis_[middle];
        const double beyond = centre.at(axis) - p[axis];
        const Side low{.part = {part.first, middle}, .least = beyond > 0 ? std::max(least, beyond * beyond) : least};
        const Side high{.part = {middle + 1, part.last}, .least = beyond < 0 ? std::max(least, beyond * beyond) : least};
        // The nearer side is on top.
        sides.push_back(beyond < 0 ? high : low);
        sides.push_back(beyond < 0 ? low : high);
    }
    std::vector<Neighbour> out;
    for (; !best.empty(); best.pop()) {
        out.push_back({.index = best.top().second, .distance = std::sqrt(best.top().first)});
    }
    std::ranges::reverse(out);
    return out;
}

// ---- Counting in the plane --------------------------------------------------------------------------

auto RangeTree::make(std::span<const Point> points) -> Result<RangeTree> {
    if (points.size() > std::size_t{1} << 24) {
        return make_error<RangeTree>(MathError::overflow);
    }
    if (!std::ranges::all_of(points, [](const Point& p) { return good(p, 2); })) {
        return make_error<RangeTree>(MathError::domain_error);
    }
    Indices order = numbers(points.size());
    std::ranges::stable_sort(order, {}, [&](std::size_t i) { return points[i].front(); });
    RangeTree tree;
    tree.levels_.emplace_back();
    for (const std::size_t i : order) {
        tree.x_.push_back(points[i].front());
        tree.levels_.front().push_back({.y = points[i].back(), .index = i});
    }
    for (std::size_t block = 1; block < points.size(); block *= 2) {
        std::vector<Entry> merged;
        const std::span<const Entry> below = tree.levels_.back();
        for (std::size_t at = 0; at < below.size(); at += 2 * block) {
            const auto pair = below.subspan(at, std::min(2 * block, below.size() - at));
            const std::size_t half = std::min(block, pair.size());
            std::ranges::merge(pair.first(half), pair.subspan(half), std::back_inserter(merged));
        }
        tree.levels_.push_back(std::move(merged));
    }
    return tree;
}

auto RangeTree::cover(const Box& box, const auto& visit) const -> void {
    auto first = static_cast<std::size_t>(std::ranges::lower_bound(x_, box.low.front()) - x_.begin());
    const auto last = static_cast<std::size_t>(std::ranges::upper_bound(x_, box.high.front()) - x_.begin());
    // The places from first to last are the greatest blocks that fit, one after the other.
    while (first < last) {
        const auto level = static_cast<std::size_t>(std::min(std::countr_zero(first), std::bit_width(last - first) - 1));
        const std::size_t block = std::size_t{1} << level;
        const auto entries = std::span(levels_.at(level)).subspan(first, block);
        const auto low = std::ranges::lower_bound(entries, box.low.back(), {}, &Entry::y);
        const auto high = std::ranges::upper_bound(entries, box.high.back(), {}, &Entry::y);
        if (low < high) {
            visit(std::ranges::subrange(low, high));
        }
        first += block;
    }
}

auto RangeTree::count(const Box& box) const -> Result<std::size_t> {
    if (!good(box.low, 2) || !good(box.high, 2)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    std::size_t total = 0;
    cover(box, [&](const auto& entries) { total += entries.size(); });
    return total;
}
auto RangeTree::within(const Box& box) const -> Result<Indices> {
    return count(box).transform([&](std::size_t) {
        Indices found;
        cover(box, [&](const auto& entries) { found.append_range(entries | std::views::transform(&Entry::index)); });
        return sorted(std::move(found));
    });
}

// ---- Intervals ---------------------------------------------------------------------------------------

auto IntervalTree::make(std::vector<std::pair<double, double>> intervals) -> Result<IntervalTree> {
    if (intervals.size() > std::size_t{1} << 26) {
        return make_error<IntervalTree>(MathError::overflow);
    }
    if (!std::ranges::all_of(intervals, [](const auto& i) { return good(i.first) && good(i.second) && i.first <= i.second; })) {
        return make_error<IntervalTree>(MathError::domain_error);
    }
    return IntervalTree(std::move(intervals));
}

IntervalTree::IntervalTree(std::vector<std::pair<double, double>> intervals) : intervals_(std::move(intervals)), order_(numbers(intervals_.size())), reach_(intervals_.size()) {
    std::ranges::stable_sort(order_, {}, [&](std::size_t i) { return intervals_[i].first; });
    // The depth is that of a balanced tree.
    const auto build = [&](const auto& self, std::size_t first, std::size_t last) -> double {
        if (first == last) {
            return -std::numeric_limits<double>::infinity();
        }
        const std::size_t middle = first + (last - first) / 2;
        const double sides = std::max(self(self, first, middle), self(self, middle + 1, last));
        return reach_[middle] = std::max(intervals_[order_[middle]].second, sides);
    };
    build(build, 0, order_.size());
}

auto IntervalTree::meeting(double low, double high) const -> Result<Indices> {
    if (!good(low) || !good(high)) {
        return make_error<Indices>(MathError::domain_error);
    }
    Indices found;
    std::vector<std::pair<std::size_t, std::size_t>> parts;
    if (low <= high) {
        parts.emplace_back(0, order_.size());
    }
    while (!parts.empty()) {
        const auto [first, last] = parts.back();
        parts.pop_back();
        const std::size_t middle = first + (last - first) / 2;
        if (first == last || reach_[middle] < low) {
            continue;
        }
        parts.emplace_back(first, middle);
        const auto& [from, to] = intervals_[order_[middle]];
        if (from <= high) {
            parts.emplace_back(middle + 1, last);
            if (to >= low) {
                found.push_back(order_[middle]);
            }
        }
    }
    return sorted(std::move(found));
}

// ---- Grid files --------------------------------------------------------------------------------------

auto GridFile::make(std::size_t dimensions, std::size_t capacity) -> Result<GridFile> {
    return dimensions == 0 || dimensions > 16 || capacity == 0 ? make_error<GridFile>(MathError::domain_error)
                                                               : Result<GridFile>{GridFile(dimensions, capacity)};
}
GridFile::GridFile(std::size_t dimensions, std::size_t capacity) : capacity_(capacity), lines_(dimensions) {
    buckets_.push_back({.first = Cell(dimensions, 0), .last = Cell(dimensions, 1), .entries = {}});
}
auto GridFile::fits(const Point& p) const -> bool { return good(p, lines_.size()); }

auto GridFile::cell_of(const Point& p) const -> Cell {
    Cell cell;
    for (const auto& [x, lines] : std::views::zip(p, lines_)) {
        cell.push_back(static_cast<std::size_t>(std::ranges::upper_bound(lines, x) - lines.begin()));
    }
    return cell;
}
auto GridFile::place(const Cell& cell) const -> std::size_t {
    std::size_t at = 0;
    for (const auto& [c, lines] : std::views::zip(cell, lines_)) {
        at = at * (lines.size() + 1) + c;
    }
    return at;
}
auto GridFile::each_cell(const Cell& first, const Cell& last, const auto& visit) -> void {
    Cell cell = first;
    while (true) {
        visit(cell);
        std::size_t axis = cell.size();
        while (axis > 0 && ++cell.at(axis - 1) == last.at(axis - 1)) {
            --axis;
            cell.at(axis) = first.at(axis);
        }
        if (axis == 0) {
            return;
        }
    }
}

auto GridFile::draw_line(std::size_t axis, double at) -> void {
    auto& lines = lines_.at(axis);
    const auto before = std::ranges::lower_bound(lines, at);
    const auto cut = static_cast<std::size_t>(before - lines.begin());  // the slice that is divided
    lines.insert(before, at);
    for (Bucket& b : buckets_) {
        b.first.at(axis) += b.first.at(axis) > cut ? 1 : 0;
        b.last.at(axis) += b.last.at(axis) > cut ? 1 : 0;
    }
    directory_.assign(std::ranges::fold_left(lines_, std::size_t{1}, [](std::size_t n, const auto& l) { return n * (l.size() + 1); }), 0);
    for (std::size_t i = 0; i < buckets_.size(); ++i) {
        each_cell(buckets_[i].first, buckets_[i].last, [&](const Cell& c) { directory_.at(place(c)) = i; });
    }
}

auto GridFile::split(std::size_t bucket) -> bool {
    // An old line is taken if it has points on both sides, the one that divides them most evenly.
    // Otherwise a new one is drawn at the median of the widest axis, or right above it.
    struct Cut {
        std::size_t axis;
        std::size_t slice;
    };
    std::optional<Cut> old;
    std::optional<std::pair<std::size_t, double>> fresh;
    std::size_t balance = 0;
    double width = 0;
    const Bucket& full = buckets_.at(bucket);
    for (std::size_t axis = 0; axis < lines_.size(); ++axis) {
        std::vector<double> x = full.entries | std::views::transform([&](const Entry& e) { return e.point.at(axis); }) | std::ranges::to<std::vector<double>>();
        std::ranges::sort(x);
        for (std::size_t slice = full.first.at(axis) + 1; slice < full.last.at(axis); ++slice) {
            const auto below = static_cast<std::size_t>(std::ranges::lower_bound(x, lines_.at(axis).at(slice - 1)) - x.begin());
            if (const std::size_t lesser = std::min(below, x.size() - below); lesser > balance) {
                balance = lesser;
                old = Cut{.axis = axis, .slice = slice};
            }
        }
        if (x.back() - x.front() > width) {
            width = x.back() - x.front();
            const double median = x.at(x.size() / 2);
            fresh = std::pair{axis, median > x.front() ? median : *std::ranges::upper_bound(x, median)};
        }
    }
    if (!old) {
        if (!fresh || directory_.size() > kMostCells / 2) {
            return false;
        }
        draw_line(fresh->first, fresh->second);
        const auto& lines = lines_.at(fresh->first);
        old = Cut{.axis = fresh->first, .slice = static_cast<std::size_t>(std::ranges::find(lines, fresh->second) - lines.begin()) + 1};
    }
    Bucket upper = buckets_.at(bucket);
    Bucket& lower = buckets_.at(bucket);
    upper.first.at(old->axis) = lower.last.at(old->axis) = old->slice;
    const double line = lines_.at(old->axis).at(old->slice - 1);
    std::erase_if(upper.entries, [&](const Entry& e) { return e.point.at(old->axis) < line; });
    std::erase_if(lower.entries, [&](const Entry& e) { return e.point.at(old->axis) >= line; });
    each_cell(upper.first, upper.last, [&](const Cell& c) { directory_.at(place(c)) = buckets_.size(); });
    buckets_.push_back(std::move(upper));
    return true;
}

auto GridFile::insert(const Point& point, std::uint64_t name) -> Result<bool> {
    if (!fits(point)) {
        return make_error<bool>(MathError::domain_error);
    }
    Entry entry{.point = point, .name = name};
    std::size_t bucket = directory_.at(place(cell_of(point)));
    if (std::ranges::contains(buckets_.at(bucket).entries, entry)) {
        return false;
    }
    buckets_.at(bucket).entries.push_back(std::move(entry));
    ++count_;
    while (buckets_.at(bucket).entries.size() > capacity_ && split(bucket)) {
        bucket = directory_.at(place(cell_of(point)));
    }
    return true;
}
auto GridFile::erase(const Point& point, std::uint64_t name) -> Result<bool> {
    if (!fits(point)) {
        return make_error<bool>(MathError::domain_error);
    }
    const bool gone = std::erase(buckets_.at(directory_.at(place(cell_of(point)))).entries, Entry{.point = point, .name = name}) > 0;
    count_ -= gone ? 1 : 0;
    return gone;
}
auto GridFile::at(const Point& point) const -> Result<std::vector<std::uint64_t>> { return within({.low = point, .high = point}); }

auto GridFile::within(const Box& box) const -> Result<std::vector<std::uint64_t>> {
    using Names = std::vector<std::uint64_t>;
    if (!fits(box.low) || !fits(box.high)) {
        return make_error<Names>(MathError::domain_error);
    }
    Names found;
    if (is_empty(box)) {
        return found;
    }
    Cell last = cell_of(box.high);
    std::ranges::for_each(last, [](std::size_t& c) { ++c; });
    std::set<std::size_t> met;
    each_cell(cell_of(box.low), last, [&](const Cell& c) { met.insert(directory_.at(place(c))); });
    for (const std::size_t b : met) {
        for (const Entry& e : buckets_.at(b).entries) {
            if (inside(e.point, box)) {
                found.push_back(e.name);
            }
        }
    }
    std::ranges::sort(found);
    return found;
}

auto GridFile::valid() const -> bool {
    std::size_t cells = 0;
    std::size_t entries = 0;
    for (std::size_t i = 0; i < buckets_.size(); ++i) {
        const Bucket& b = buckets_[i];
        bool right = true;
        each_cell(b.first, b.last, [&](const Cell& c) {
            ++cells;
            right = right && directory_.at(place(c)) == i;
        });
        const bool alike = std::ranges::all_of(b.entries, [&](const Entry& e) { return e.point == b.entries.front().point; });
        if (!right || !std::ranges::all_of(b.entries, [&](const Entry& e) { return directory_.at(place(cell_of(e.point))) == i; }) ||
            (b.entries.size() > capacity_ && !alike && directory_.size() <= kMostCells / 2)) {
            return false;
        }
        entries += b.entries.size();
    }
    return cells == directory_.size() && entries == count_ && std::ranges::all_of(lines_, [](const auto& l) { return std::ranges::is_sorted(l); });
}

// ---- Inverted files ----------------------------------------------------------------------------------

auto InvertedFile::insert(std::uint64_t record, std::set<std::string> keys) -> bool {
    const bool fresh = !erase(record);
    for (const std::string& key : keys) {
        lists_[key].insert(record);
    }
    records_.emplace(record, std::move(keys));
    return fresh;
}
auto InvertedFile::erase(std::uint64_t record) -> bool {
    const auto found = records_.find(record);
    if (found == records_.end()) {
        return false;
    }
    for (const std::string& key : found->second) {
        const auto list = lists_.find(key);
        list->second.erase(record);
        if (list->second.empty()) {
            lists_.erase(list);
        }
    }
    records_.erase(found);
    return true;
}
auto InvertedFile::with(std::string_view key) const -> std::vector<std::uint64_t> {
    const auto list = lists_.find(key);
    return list == lists_.end() ? std::vector<std::uint64_t>{} : list->second | std::ranges::to<std::vector<std::uint64_t>>();
}
auto InvertedFile::keys_of(std::uint64_t record) const -> std::set<std::string> {
    const auto found = records_.find(record);
    return found == records_.end() ? std::set<std::string>{} : found->second;
}
auto InvertedFile::matching(const std::set<std::string>& all, const std::set<std::string>& any, const std::set<std::string>& none) const -> std::vector<std::uint64_t> {
    std::vector<std::uint64_t> candidates;
    if (!all.empty()) {
        const auto length = [&](const std::string& key) {
            const auto list = lists_.find(key);
            return list == lists_.end() ? 0 : list->second.size();
        };
        candidates = with(*std::ranges::min_element(all, {}, length));
    } else if (!any.empty()) {
        std::set<std::uint64_t> joined;
        std::ranges::for_each(any, [&](const std::string& key) { joined.insert_range(with(key)); });
        candidates.assign_range(joined);
    } else {
        candidates.assign_range(records_ | std::views::keys);
    }
    std::erase_if(candidates, [&](std::uint64_t record) {
        const auto& keys = records_.at(record);
        const auto has = [&](const std::string& key) { return keys.contains(key); };
        return !std::ranges::all_of(all, has) || (!any.empty() && std::ranges::none_of(any, has)) || std::ranges::any_of(none, has);
    });
    return candidates;
}

}  // namespace nimblecas::spatial
