// NimbleCAS backtracking: exact cover by dancing links, and puzzles that are exact covers.
// @author Olumuyiwa Oluwasanmi

module nimblecas.backtracking;

import std;
import nimblecas.core;

namespace nimblecas {
namespace {

constexpr std::size_t kMaxCells = std::size_t{1} << 26;

using Cover = std::vector<std::size_t>;

// Knuth's Algorithm X on doubly linked lists whose links are positions in arrays. Cell i for i <
// items is the head of the vertical list of item i; the cells of an option are consecutive.
class DancingLinks {
public:
    explicit DancingLinks(const ExactCoverProblem& problem)
        : items_(problem.primary + problem.secondary), left_(items_ + 1), right_(items_ + 1),
          size_(items_, 0), cells_(items_) {
        for (std::size_t i = 0; i < items_; ++i) {
            cells_[i] = {.up = i, .down = i, .item = i, .option = 0};
            left_[i] = right_[i] = i;  // a secondary item never needs to be chosen
        }
        // The list of primary items still to be covered; its head is the position after them all.
        std::size_t last = items_;
        for (std::size_t i = 0; i < problem.primary; ++i) {
            right_[last] = i;
            left_[i] = last;
            last = i;
        }
        right_[last] = items_;
        left_[items_] = last;
        for (std::size_t o = 0; o < problem.options.size(); ++o) {
            const auto& option = problem.options[o];
            const std::size_t first = cells_.size();
            if (std::ranges::any_of(option, [&](std::size_t i) { return i < problem.primary; })) {
                for (const std::size_t i : option) {
                    const std::size_t at = cells_.size();
                    const std::size_t up = cells_[i].up;
                    cells_.push_back({.up = up, .down = i, .item = i, .option = o});
                    cells_[up].down = at;
                    cells_[i].up = at;
                    ++size_[i];
                }
            }
            extent_.push_back({first, cells_.size()});
        }
    }

    [[nodiscard]] auto run(const SearchLimits& limits) -> Enumeration<Cover> {
        Enumeration<Cover> found;
        std::vector<std::size_t> chosen;  // a cell of each option taken, or the head of its item
        const auto descend = [&] {        // branches on the scarcest item
            const std::size_t item = scarcest();
            cover(item);
            chosen.push_back(item);
        };
        const auto report = [&] {
            if (limits.keep) {
                Cover options;
                for (const std::size_t cell : chosen) {
                    options.push_back(cells_[cell].option);
                }
                std::ranges::sort(options);
                found.solutions.push_back(std::move(options));
            }
            return ++found.count < limits.solutions;
        };
        if (limits.solutions == 0) {
            found.stop = SearchStop::limit_reached;
            return found;
        }
        if (right_[items_] == items_) {  // nothing to cover: the empty set of options does it
            found.stop = report() ? SearchStop::exhausted : SearchStop::limit_reached;
            return found;
        }
        descend();
        while (!chosen.empty()) {
            // Replace the current option of the deepest item by its next one.
            std::size_t& cell = chosen.back();
            const std::size_t item = cells_[cell].item;
            if (cell != item) {
                release(cell);
            }
            cell = cells_[cell].down;
            if (cell == item) {
                uncover(item);
                chosen.pop_back();
                continue;
            }
            if (found.nodes >= limits.nodes) {
                found.stop = SearchStop::budget_spent;
                return found;
            }
            ++found.nodes;
            take(cell);
            if (right_[items_] != items_) {
                descend();
            } else if (!report()) {
                found.stop = SearchStop::limit_reached;
                return found;
            }
        }
        return found;
    }

private:
    struct Cell {
        std::size_t up;
        std::size_t down;
        std::size_t item;
        std::size_t option;
    };

    [[nodiscard]] auto scarcest() const -> std::size_t {
        std::size_t best = right_[items_];
        for (std::size_t i = best; i != items_; i = right_[i]) {
            if (size_[i] < size_[best]) {
                best = i;
            }
        }
        return best;
    }

    // Calls f with the other cells of the option of a cell, first to last or last to first.
    template <class F>
    auto each_other(std::size_t cell, F f) const -> void {
        const auto [first, last] = extent_[cells_[cell].option];
        for (std::size_t c = first; c < last; ++c) {
            if (c != cell) {
                f(c);
            }
        }
    }
    template <class F>
    auto each_other_back(std::size_t cell, F f) const -> void {
        const auto [first, last] = extent_[cells_[cell].option];
        for (std::size_t c = last; c-- > first;) {
            if (c != cell) {
                f(c);
            }
        }
    }

    // Takes the item, and every option that contains it, out of all lists.
    auto cover(std::size_t item) -> void {
        right_[left_[item]] = right_[item];
        left_[right_[item]] = left_[item];
        for (std::size_t c = cells_[item].down; c != item; c = cells_[c].down) {
            each_other(c, [&](std::size_t other) {
                const Cell x = cells_[other];
                cells_[x.up].down = x.down;
                cells_[x.down].up = x.up;
                --size_[x.item];
            });
        }
    }
    // Undoes cover, in the opposite order.
    auto uncover(std::size_t item) -> void {
        for (std::size_t c = cells_[item].up; c != item; c = cells_[c].up) {
            each_other_back(c, [&](std::size_t other) {
                const Cell x = cells_[other];
                cells_[x.up].down = other;
                cells_[x.down].up = other;
                ++size_[x.item];
            });
        }
        right_[left_[item]] = item;
        left_[right_[item]] = item;
    }
    auto take(std::size_t cell) -> void {
        each_other(cell, [&](std::size_t other) { cover(cells_[other].item); });
    }
    auto release(std::size_t cell) -> void {
        each_other_back(cell, [&](std::size_t other) { uncover(cells_[other].item); });
    }

    std::size_t items_;
    std::vector<std::size_t> left_;
    std::vector<std::size_t> right_;
    std::vector<std::size_t> size_;
    std::vector<Cell> cells_;
    std::vector<std::pair<std::size_t, std::size_t>> extent_;
};

auto has_duplicate(std::vector<std::size_t> v) -> bool {
    std::ranges::sort(v);
    return std::ranges::adjacent_find(v) != v.end();
}

// The same enumeration with every solution rewritten.
template <class T, class F>
auto rewritten(const Enumeration<Cover>& found, F f) -> Enumeration<T> {
    Enumeration<T> out{
        .solutions = {}, .count = found.count, .stop = found.stop, .nodes = found.nodes};
    for (const Cover& cover : found.solutions) {
        out.solutions.push_back(f(cover));
    }
    return out;
}

// --- Pieces --------------------------------------------------------------------------------

using Shape = std::vector<LatticeCell>;  // ascending, the first cell at the origin

auto placed(const Shape& shape, LatticeCell at) -> Shape {
    Shape moved = shape;
    for (LatticeCell& c : moved) {
        c = {c.row + at.row, c.column + at.column};
    }
    return moved;
}

auto orientations(const TilingPiece& piece) -> std::set<Shape> {
    std::set<Shape> shapes;
    for (const bool mirrored : {false, true}) {
        Shape shape = piece.cells;
        if (mirrored) {
            if (!piece.reflections) {
                break;
            }
            std::ranges::for_each(shape, [](LatticeCell& c) { c.column = -c.column; });
        }
        for (int turn = 0; turn < (piece.rotations ? 4 : 1); ++turn) {
            Shape normal = shape;
            std::ranges::sort(normal);
            const LatticeCell corner = normal.front();
            shapes.insert(placed(normal, {-corner.row, -corner.column}));
            std::ranges::for_each(shape, [](LatticeCell& c) { c = {c.column, -c.row}; });
        }
    }
    return shapes;
}

auto acceptable(std::span<const LatticeCell> cells) -> bool {
    constexpr std::int64_t kFar = std::int64_t{1} << 30;
    Shape sorted(cells.begin(), cells.end());
    std::ranges::sort(sorted);
    return std::ranges::adjacent_find(sorted) == sorted.end() &&
           std::ranges::all_of(sorted, [](const LatticeCell& c) {
               return c.row >= -kFar && c.row <= kFar && c.column >= -kFar && c.column <= kFar;
           });
}

}  // namespace

auto exact_cover(const ExactCoverProblem& problem, const SearchLimits& limits)
    -> Result<Enumeration<Cover>> {
    std::size_t cells = 0;
    for (const auto& option : problem.options) {
        cells += option.size();
        if (std::ranges::any_of(option,
                                [&](std::size_t i) {
                                    return i >= problem.primary && i - problem.primary >= problem.secondary;
                                }) ||
            has_duplicate(option)) {
            return std::unexpected(MathError::domain_error);
        }
    }
    if (cells > kMaxCells || problem.primary > kMaxCells || problem.secondary > kMaxCells) {
        return std::unexpected(MathError::not_implemented);
    }
    return DancingLinks(problem).run(limits);
}

auto n_queens(std::size_t n, const SearchLimits& limits) -> Result<Enumeration<Cover>> {
    if (n > 1000) {
        return std::unexpected(MathError::not_implemented);
    }
    ExactCoverProblem problem{.primary = 2 * n, .secondary = 4 * n, .options = {}};
    for (std::size_t row = 0; row < n; ++row) {
        for (std::size_t column = 0; column < n; ++column) {
            problem.options.push_back(
                {row, n + column, 2 * n + row + column, 4 * n + row + (n - 1 - column)});
        }
    }
    return exact_cover(problem, limits).transform([&](const Enumeration<Cover>& found) {
        return rewritten<Cover>(found, [&](const Cover& cover) {
            return Cover(std::from_range,
                         cover | std::views::transform([&](std::size_t o) { return o % n; }));
        });
    });
}

auto sudoku(std::span<const std::int64_t> cells, std::size_t box_rows, std::size_t box_columns,
            const SearchLimits& limits) -> Result<Enumeration<std::vector<std::int64_t>>> {
    if (box_rows == 0 || box_columns == 0) {
        return std::unexpected(MathError::domain_error);
    }
    if (box_rows > 36 || box_columns > 36 || box_rows * box_columns > 36) {
        return std::unexpected(MathError::not_implemented);
    }
    const std::size_t n = box_rows * box_columns;
    if (cells.size() != n * n || std::ranges::any_of(cells, [&](std::int64_t c) {
            return c < 0 || c > static_cast<std::int64_t>(n);
        })) {
        return std::unexpected(MathError::domain_error);
    }
    // Each cell has a symbol, and each row, column and box has each symbol.
    ExactCoverProblem problem{.primary = 4 * n * n, .secondary = 0, .options = {}};
    std::vector<std::pair<std::size_t, std::int64_t>> meaning;  // of each option
    for (std::size_t cell = 0; cell < cells.size(); ++cell) {
        const std::size_t row = cell / n;
        const std::size_t column = cell % n;
        const std::size_t box = row / box_rows * box_rows + column / box_columns;
        for (std::size_t symbol = 0; symbol < n; ++symbol) {
            const auto name = static_cast<std::int64_t>(symbol + 1);
            if (cells[cell] == 0 || cells[cell] == name) {
                problem.options.push_back({cell, (n + row) * n + symbol, (2 * n + column) * n + symbol,
                                           (3 * n + box) * n + symbol});
                meaning.emplace_back(cell, name);
            }
        }
    }
    return exact_cover(problem, limits).transform([&](const Enumeration<Cover>& found) {
        return rewritten<std::vector<std::int64_t>>(found, [&](const Cover& cover) {
            std::vector<std::int64_t> grid(cells.size());
            for (const std::size_t o : cover) {
                grid[meaning[o].first] = meaning[o].second;
            }
            return grid;
        });
    });
}

auto polyomino_tilings(std::span<const LatticeCell> region, std::span<const TilingPiece> pieces,
                       const SearchLimits& limits)
    -> Result<Enumeration<std::vector<PiecePlacement>>> {
    if (!acceptable(region) || std::ranges::any_of(pieces, [](const TilingPiece& p) {
            return p.cells.empty() || !acceptable(p.cells);
        })) {
        return std::unexpected(MathError::domain_error);
    }
    std::map<LatticeCell, std::size_t> number;
    for (const LatticeCell& c : region) {
        number.emplace(c, number.size());
    }
    // The items: the cells, the pieces that must be used, the pieces that may be used once.
    std::vector<std::optional<std::size_t>> item(pieces.size());
    std::size_t items = region.size();
    ExactCoverProblem problem;
    for (const PieceUse use : {PieceUse::exactly_once, PieceUse::at_most_once}) {
        for (std::size_t p = 0; p < pieces.size(); ++p) {
            if (pieces[p].use == use) {
                item[p] = items++;
            }
        }
        (use == PieceUse::exactly_once ? problem.primary : problem.secondary) = items - problem.primary;
    }
    std::vector<PiecePlacement> placements;
    std::size_t covered = 0;
    for (std::size_t p = 0; p < pieces.size(); ++p) {
        for (const Shape& shape : orientations(pieces[p])) {
            for (const LatticeCell& at : region) {
                Shape moved = placed(shape, at);
                std::vector<std::size_t> option;
                for (const LatticeCell& c : moved) {
                    const auto found = number.find(c);
                    if (found == number.end()) {
                        break;
                    }
                    option.push_back(found->second);
                }
                if (option.size() != moved.size()) {
                    continue;
                }
                covered += moved.size() + 1;
                if (covered > kMaxCells) {
                    return std::unexpected(MathError::not_implemented);
                }
                if (item[p]) {
                    option.push_back(*item[p]);
                }
                problem.options.push_back(std::move(option));
                placements.push_back({.piece = p, .cells = std::move(moved)});
            }
        }
    }
    return exact_cover(problem, limits).transform([&](const Enumeration<Cover>& found) {
        return rewritten<std::vector<PiecePlacement>>(found, [&](const Cover& cover) {
            return std::vector<PiecePlacement>(
                std::from_range,
                cover | std::views::transform([&](std::size_t o) { return placements[o]; }));
        });
    });
}

}  // namespace nimblecas
