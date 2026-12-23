// NimbleCAS spatial_index: searching for points, intervals and records by several keys at once.
// @author Olumuyiwa Oluwasanmi
//
// Coordinates are finite and at most 1e150 in absolute value, so that squares of distances fit; other
// ones are a domain_error, and so are points of different dimensions. Points and intervals are named
// by their index in the list the structure was made from. Lists of names ascend.

export module nimblecas.spatial_index;

import std;
import nimblecas.core;

export namespace nimblecas::spatial {

using Point = std::vector<double>;
using Indices = std::vector<std::size_t>;
// The points p with low[i] <= p[i] <= high[i]; none if some low[i] is above high[i].
struct Box {
    Point low;
    Point high;
    auto operator==(const Box&) const -> bool = default;
};
struct Neighbour {
    std::size_t index{};
    double distance{};
    auto operator==(const Neighbour&) const -> bool = default;
};

// A binary tree of points in any dimension (Bentley): each node splits its points at the median of
// the coordinate in which they are spread most. Made once, in time O(n lg^2 n).
class KdTree {
public:
    // domain_error for points without coordinates; overflow above 2^26 points.
    [[nodiscard]] static auto make(std::vector<Point> points) -> Result<KdTree>;
    [[nodiscard]] auto size() const -> std::size_t { return points_.size(); }
    [[nodiscard]] auto within(const Box& box) const -> Result<Indices>;
    [[nodiscard]] auto within_distance(const Point& centre, double radius) const -> Result<Indices>;
    // The k nearest ones, or all if there are fewer, by distance and then by index. Differences below
    // about 1e-160 count as 0.
    [[nodiscard]] auto nearest(const Point& centre, std::size_t k = 1) const -> Result<std::vector<Neighbour>>;

private:
    struct Part {
        std::size_t first;
        std::size_t last;
    };
    explicit KdTree(std::vector<Point> points);
    [[nodiscard]] auto fits(const Point& p) const -> bool;
    std::vector<Point> points_;
    Indices order_;  // the node of a part is in its middle, lesser points before it
    std::vector<std::size_t> axis_;  // of the node at each place
};

// Points in the plane, for counting: a rectangle takes O(lg^2 n) steps, however many points are in it.
class RangeTree {
public:
    // domain_error for points that do not have two coordinates; overflow above 2^24 points.
    [[nodiscard]] static auto make(std::span<const Point> points) -> Result<RangeTree>;
    [[nodiscard]] auto size() const -> std::size_t { return x_.size(); }
    [[nodiscard]] auto count(const Box& box) const -> Result<std::size_t>;
    [[nodiscard]] auto within(const Box& box) const -> Result<Indices>;

private:
    struct Entry {
        double y;
        std::size_t index;
        auto operator<=>(const Entry&) const = default;
    };
    // Calls visit(entries) for lists whose entries in the box are asked for together.
    auto cover(const Box& box, const auto& visit) const -> void;
    std::vector<double> x_;                    // sorted
    std::vector<std::vector<Entry>> levels_;   // level h: the entries by x, sorted by y in blocks of 2^h
};

// Closed intervals. A tree by their lower ends, in which each part knows its greatest upper end.
class IntervalTree {
public:
    // domain_error for an interval whose lower end is above the upper one; overflow above 2^26.
    [[nodiscard]] static auto make(std::vector<std::pair<double, double>> intervals) -> Result<IntervalTree>;
    [[nodiscard]] auto size() const -> std::size_t { return intervals_.size(); }
    // Those that contain x, or have a point in common with [low, high]: O(lg n) steps for each.
    [[nodiscard]] auto containing(double x) const -> Result<Indices> { return meeting(x, x); }
    [[nodiscard]] auto meeting(double low, double high) const -> Result<Indices>;

private:
    explicit IntervalTree(std::vector<std::pair<double, double>> intervals);
    std::vector<std::pair<double, double>> intervals_;
    Indices order_;               // by the lower end; the root of a part is in its middle
    std::vector<double> reach_;   // the greatest upper end in the part of each root
};

// A grid whose lines are set where the points are (Nievergelt, Hinterberger and Sevcik): each cell
// leads to a bucket, and cells that are not full share one. Points come and go; a point is found with
// one look at the directory and one bucket.
class GridFile {
public:
    // Buckets are split when they have more than `capacity` points. domain_error unless there are
    // 1 to 16 dimensions and capacity > 0.
    [[nodiscard]] static auto make(std::size_t dimensions, std::size_t capacity = 32) -> Result<GridFile>;
    // The same point may come with different names. False if this name is at this point already.
    auto insert(const Point& point, std::uint64_t name) -> Result<bool>;
    // False if it is not there. The lines stay.
    auto erase(const Point& point, std::uint64_t name) -> Result<bool>;
    [[nodiscard]] auto at(const Point& point) const -> Result<std::vector<std::uint64_t>>;
    [[nodiscard]] auto within(const Box& box) const -> Result<std::vector<std::uint64_t>>;
    [[nodiscard]] auto size() const -> std::size_t { return count_; }
    [[nodiscard]] auto cells() const -> std::size_t { return directory_.size(); }
    [[nodiscard]] auto buckets() const -> std::size_t { return buckets_.size(); }
    // Whether each bucket serves a box of cells, holds only points of it, and is not too full; only
    // points that agree in all coordinates, or a directory of 2^20 cells, are an excuse.
    [[nodiscard]] auto valid() const -> bool;

private:
    using Cell = std::vector<std::size_t>;
    struct Entry {
        Point point;
        std::uint64_t name;
        auto operator==(const Entry&) const -> bool = default;
    };
    struct Bucket {
        Cell first;  // the box of cells, from first to before last
        Cell last;
        std::vector<Entry> entries;
    };
    GridFile(std::size_t dimensions, std::size_t capacity);
    [[nodiscard]] auto fits(const Point& p) const -> bool;
    [[nodiscard]] auto cell_of(const Point& p) const -> Cell;
    [[nodiscard]] auto place(const Cell& cell) const -> std::size_t;
    // Calls visit(cell) for each cell of a box.
    static auto each_cell(const Cell& first, const Cell& last, const auto& visit) -> void;
    auto draw_line(std::size_t axis, double at) -> void;
    auto split(std::size_t bucket) -> bool;
    std::size_t capacity_;
    std::vector<std::vector<double>> lines_;  // of each axis; a point on a line is above it
    Indices directory_{0};                    // the bucket of each cell, the last coordinate fastest
    std::vector<Bucket> buckets_;
    std::size_t count_ = 0;
};

// Records with any number of keys, found by combinations of keys (6.5): for each key the list of the
// records that have it.
class InvertedFile {
public:
    // Replaces the keys of a record that is there. Returns whether it is new.
    auto insert(std::uint64_t record, std::set<std::string> keys) -> bool;
    auto erase(std::uint64_t record) -> bool;
    [[nodiscard]] auto size() const -> std::size_t { return records_.size(); }
    [[nodiscard]] auto with(std::string_view key) const -> std::vector<std::uint64_t>;
    [[nodiscard]] auto keys_of(std::uint64_t record) const -> std::set<std::string>;  // empty if absent
    // The records with every key of `all`, at least one of `any` unless that is empty, and none of
    // `none`. The rarest key of `all` comes first.
    [[nodiscard]] auto matching(const std::set<std::string>& all, const std::set<std::string>& any = {},
                                const std::set<std::string>& none = {}) const -> std::vector<std::uint64_t>;

private:
    std::map<std::uint64_t, std::set<std::string>> records_;
    std::map<std::string, std::set<std::uint64_t>, std::less<>> lists_;
};

}  // namespace nimblecas::spatial
