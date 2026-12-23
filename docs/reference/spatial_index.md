# nimblecas.spatial_index

Searches points, intervals and records by several keys at once. Namespace `nimblecas::spatial`.

Source: Knuth, *The Art of Computer Programming*, volume 3, section 6.5. The structures are
named after their inventors: Bentley (k-d tree); Nievergelt, Hinterberger and Sevcik (grid file).

## API

| Name | Purpose |
| :--- | :--- |
| `Point` | `std::vector<double>`. |
| `Indices` | `std::vector<std::size_t>`. Points and intervals are named by their index. |
| `Box` | Corners `low` and `high`. A point is in it if `low[i] <= p[i] <= high[i]`. |
| `Neighbour` | An index and a distance. |
| `KdTree` | Points in any dimension, split at medians (Bentley). |
| `RangeTree` | Points in the plane, for counting rectangles. |
| `IntervalTree` | Closed intervals, found by a point or by a range. |
| `GridFile` | Named points on grid lines set where the points are. Points come and go. |
| `InvertedFile` | Records with keys, found by combinations of keys (6.5). |

- `KdTree`: `make`, `size`, `within`, `within_distance`, `nearest`.
- `RangeTree`: `make`, `size`, `count`, `within`.
- `IntervalTree`: `make`, `size`, `containing`, `meeting`.
- `GridFile`: `make`, `insert`, `erase`, `at`, `within`, `size`, `cells`, `buckets`, `valid`.
- `InvertedFile`: `insert`, `erase`, `size`, `with`, `keys_of`, `matching`.

## Signatures

Declarations as in `src/spatial_index/spatial_index.cppm`, without their comments.

```cpp
using Point = std::vector<double>;
using Indices = std::vector<std::size_t>;
struct Box { Point low; Point high; };
struct Neighbour { std::size_t index; double distance; };
Result<KdTree> KdTree::make(std::vector<Point> points);
std::size_t KdTree::size() const;
Result<Indices> KdTree::within(const Box& box) const;
Result<Indices> KdTree::within_distance(const Point& centre, double radius) const;
Result<std::vector<Neighbour>> KdTree::nearest(const Point& centre, std::size_t k = 1) const;
Result<RangeTree> RangeTree::make(std::span<const Point> points);
std::size_t RangeTree::size() const;
Result<std::size_t> RangeTree::count(const Box& box) const;
Result<Indices> RangeTree::within(const Box& box) const;
Result<IntervalTree> IntervalTree::make(std::vector<std::pair<double, double>> intervals);
std::size_t IntervalTree::size() const;
Result<Indices> IntervalTree::containing(double x) const;
Result<Indices> IntervalTree::meeting(double low, double high) const;
Result<GridFile> GridFile::make(std::size_t dimensions, std::size_t capacity = 32);
Result<bool> GridFile::insert(const Point& point, std::uint64_t name);
Result<bool> GridFile::erase(const Point& point, std::uint64_t name);
Result<std::vector<std::uint64_t>> GridFile::at(const Point& point) const;
Result<std::vector<std::uint64_t>> GridFile::within(const Box& box) const;
std::size_t GridFile::size() const;
std::size_t GridFile::cells() const;
std::size_t GridFile::buckets() const;
bool GridFile::valid() const;
bool InvertedFile::insert(std::uint64_t record, std::set<std::string> keys);
bool InvertedFile::erase(std::uint64_t record);
std::size_t InvertedFile::size() const;
std::vector<std::uint64_t> InvertedFile::with(std::string_view key) const;
std::set<std::string> InvertedFile::keys_of(std::uint64_t record) const;
std::vector<std::uint64_t> InvertedFile::matching(const std::set<std::string>& all, const std::set<std::string>& any = {}, const std::set<std::string>& none = {}) const;
```

## Limits

- A coordinate is bad if it is NaN, infinite, or above 1e150 in absolute value.
- Points in one tree must have the same number of coordinates.
- `KdTree::nearest` counts differences below about 1e-160 as 0. It orders by distance, then index.
- `GridFile::insert` returns false if that name is already at that point. `erase` keeps the lines.
- `IntervalTree::meeting` with low above high finds nothing.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `KdTree::make`: a point with no coordinates, a bad one, or unequal sizes. |
| `domain_error` | `KdTree::within`: a corner of the wrong size, or a bad one. |
| `domain_error` | `KdTree::within_distance`: a bad centre, or a radius that is bad or below 0. |
| `domain_error` | `KdTree::nearest`: a centre that does not fit the points. |
| `domain_error` | `RangeTree::make`: a point without two coordinates, or a bad one. |
| `domain_error` | `RangeTree::count` or `within`: a corner without two coordinates, or a bad one. |
| `domain_error` | `IntervalTree::make`: a bad end, or a low end above its high end. |
| `domain_error` | `IntervalTree::containing` or `meeting`: a bad coordinate. |
| `domain_error` | `GridFile::make`: 0 or over 16 dimensions, or capacity 0. |
| `domain_error` | `GridFile::insert`, `erase` or `at`: a point that does not fit. |
| `domain_error` | `GridFile::within`: a corner that does not fit. |
| `overflow` | `KdTree::make`: more than 2^26 points. |
| `overflow` | `RangeTree::make`: more than 2^24 points. |
| `overflow` | `IntervalTree::make`: more than 2^26 intervals. |

## Example

From `tests/spatial_index_tests.cpp`, in the `intervals` test:

```cpp
const auto tree = IntervalTree::make({{15, 20}, {10, 30}, {17, 19}, {5, 20}, {12, 15}, {30, 40}}).value();
t.expect(tree.containing(15).value() == Indices{0, 1, 3, 4} && tree.containing(30).value() == Indices{1, 5} && tree.containing(4)->empty(), "points");
t.expect(tree.meeting(14, 16).value() == Indices{0, 1, 3, 4} && tree.meeting(21, 23).value() == Indices{1} && tree.meeting(9, 8)->empty(), "intervals");
```

`containing(15)` finds the intervals 0, 1, 3 and 4, and `meeting(21, 23)` finds only interval 1. (Indentation is removed.)

## See also

- [search_structures.md](search_structures.md)
- [Documentation hub](../Index.md)
