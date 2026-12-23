// Hook formulas, insertion, jeu de taquin and longest increasing subsequences.
// @author Olumuyiwa Oluwasanmi

module nimblecas.tableaux;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas::tableaux {

namespace {

auto big(std::size_t v) -> BigInt { return BigInt::from_u64(v); }

auto cells(const Shape& shape) -> std::size_t {
    return std::ranges::fold_left(shape, std::size_t{0}, std::plus{});
}

// The number of cells, or why the shape is refused.
auto check(const Shape& shape) -> Result<std::size_t> {
    if (!is_shape(shape)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    std::size_t n = 0;
    for (const std::size_t row : shape) {
        if (row > kMaxCells - n) {
            return make_error<std::size_t>(MathError::overflow);
        }
        n += row;
    }
    return n;
}

auto require(bool condition) -> Result<void> {
    return condition ? Result<void>{} : make_error<void>(MathError::domain_error);
}

// The quotient of two products that is known to be an integer. Cancelling each divisor against
// each factor leaves a divisor prime to all of them, which is therefore 1.
auto quotient(std::vector<std::size_t> over, const std::vector<std::size_t>& under) -> BigInt {
    for (std::size_t d : under) {
        for (std::size_t& f : over) {
            if (d == 1) {
                break;
            }
            const std::size_t g = std::gcd(f, d);
            f /= g;
            d /= g;
        }
    }
    BigInt out = big(1);
    for (const std::size_t f : over) {
        out = out.multiply(big(f));
    }
    return out;
}

auto flat(const std::vector<std::vector<std::size_t>>& rows) -> std::vector<std::size_t> {
    return rows | std::views::join | std::ranges::to<std::vector>();
}

// Uniform in 0 .. bound - 1.
auto below(std::mt19937_64& random, std::uint64_t bound) -> std::uint64_t {
    const std::uint64_t limit = random.max() - random.max() % bound;
    std::uint64_t draw = random();
    while (draw >= limit) {
        draw = random();
    }
    return draw % bound;
}

auto insert_into(Tableau& tableau, Entry value) -> std::size_t {
    for (std::size_t r = 0; r < tableau.size(); ++r) {
        auto& row = tableau[r];
        const auto place = std::ranges::upper_bound(row, value);
        if (place == row.end()) {
            row.push_back(value);
            return r;
        }
        std::swap(*place, value);
    }
    tableau.push_back({value});
    return tableau.size() - 1;
}

// The row ends in a corner.
auto extract_from(Tableau& tableau, std::size_t row) -> Entry {
    auto from = tableau.begin() + static_cast<std::ptrdiff_t>(row);
    Entry value = from->back();
    from->pop_back();
    if (from->empty()) {
        tableau.pop_back();  // only the last row can become empty
    }
    for (std::size_t r = row; r-- > 0;) {
        // The last entry less than the value had pushed it down.
        auto& above = tableau[r];
        std::swap(*std::prev(std::ranges::lower_bound(above, value)), value);
    }
    return value;
}

auto is_corner(const Tableau& tableau, std::size_t row) -> bool {
    return row < tableau.size() &&
           (row + 1 == tableau.size() || tableau.at(row + 1).size() < tableau[row].size());
}

// Moves the hole at `column` (absolute) of `row` to the outer border and removes that cell.
// Returns the row it leaves from. Row i of `rows` starts at column inner[i].
auto settle(Tableau& rows, const std::vector<std::size_t>& inner, std::size_t row,
            std::size_t column) -> std::size_t {
    const auto entry = [&](std::size_t r, std::size_t c) -> std::optional<Entry> {
        if (r >= rows.size() || c < inner[r] || c - inner[r] >= rows[r].size()) {
            return std::nullopt;
        }
        return rows[r].at(c - inner[r]);
    };
    while (true) {
        const auto right = entry(row, column + 1);
        const auto below_it = entry(row + 1, column);
        auto& hole = rows.at(row).at(column - inner.at(row));
        if (below_it && (!right || *below_it <= *right)) {
            hole = *below_it;
            ++row;
        } else if (right) {
            hole = *right;
            ++column;
        } else {
            rows.at(row).pop_back();
            return row;
        }
    }
}

// Patience sorting: for each length the position where the best subsequence so far ends.
auto longest(const std::vector<Entry>& sequence, const auto& find) -> std::vector<std::size_t> {
    constexpr auto kNone = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> ends;
    std::vector<std::size_t> previous(sequence.size(), kNone);
    for (std::size_t i = 0; i < sequence.size(); ++i) {
        const auto place = find(ends, sequence[i]);
        if (place != ends.begin()) {
            previous[i] = *std::prev(place);
        }
        if (place == ends.end()) {
            ends.push_back(i);
        } else {
            *place = i;
        }
    }
    std::vector<std::size_t> out;
    for (std::size_t i = ends.empty() ? kNone : ends.back(); i != kNone; i = previous.at(i)) {
        out.push_back(i);
    }
    std::ranges::reverse(out);
    return out;
}

}  // namespace

// ---- Shapes ----------------------------------------------------------------------------------

auto is_shape(const Shape& shape) -> bool {
    return (shape.empty() || shape.back() > 0) && std::ranges::is_sorted(shape, std::greater{});
}

auto conjugate(const Shape& shape) -> Result<Shape> {
    return check(shape).transform([&](std::size_t) {
        Shape columns(shape.empty() ? 0 : shape.front());
        for (const std::size_t row : shape) {
            for (std::size_t& c : columns | std::views::take(row)) {
                ++c;
            }
        }
        return columns;
    });
}

auto hook_lengths(const Shape& shape) -> Result<std::vector<std::vector<std::size_t>>> {
    return conjugate(shape).transform([&](const Shape& columns) {
        std::vector<std::vector<std::size_t>> hooks;
        for (std::size_t r = 0; r < shape.size(); ++r) {
            auto& row = hooks.emplace_back();
            for (std::size_t c = 0; c < shape[r]; ++c) {
                row.push_back(shape[r] - c + columns[c] - r - 1);
            }
        }
        return hooks;
    });
}

auto count_standard(const Shape& shape) -> Result<BigInt> {
    return hook_lengths(shape).transform([&](const auto& hooks) {
        const auto under = flat(hooks);
        std::vector<std::size_t> over(under.size());
        std::iota(over.begin(), over.end(), std::size_t{1});
        return quotient(std::move(over), under);
    });
}

auto count_semistandard(const Shape& shape, std::size_t largest) -> Result<BigInt> {
    return hook_lengths(shape).and_then([&](const auto& hooks) -> Result<BigInt> {
        if (shape.size() > largest) {
            return BigInt{};  // a column needs that many different entries
        }
        if (largest > std::numeric_limits<std::size_t>::max() - kMaxCells) {
            return make_error<BigInt>(MathError::overflow);
        }
        std::vector<std::size_t> over;
        for (std::size_t r = 0; r < shape.size(); ++r) {
            for (std::size_t c = 0; c < shape[r]; ++c) {
                over.push_back(largest + c - r);
            }
        }
        return quotient(std::move(over), flat(hooks));
    });
}

auto kostka_number(const Shape& shape, const std::vector<std::size_t>& content) -> Result<BigInt> {
    return check(shape).and_then([&](std::size_t n) -> Result<BigInt> {
        std::size_t total = 0;
        for (const std::size_t c : content) {
            if (c > n - total) {
                return make_error<BigInt>(MathError::domain_error);
            }
            total += c;
        }
        if (total != n) {
            return make_error<BigInt>(MathError::domain_error);
        }
        // The cells with the greatest entry form a horizontal strip: no two in one column. Peeling
        // the strips off leaves smaller shapes, counted with the ways to reach them.
        std::map<Shape, BigInt> ways{{shape, big(1)}};
        std::size_t steps = 0;
        for (const std::size_t strip : content | std::views::reverse) {
            std::map<Shape, BigInt> next;
            for (const auto& [from, count] : ways) {
                Shape inner = from;
                // Row r may shrink down to the length of the row below it, so the rows below can
                // give up at most that many cells of the `left` ones still to take.
                const auto peel = [&](const auto& self, std::size_t r, std::size_t left) -> void {
                    if (++steps > kMaxKostkaSteps) {
                        return;
                    }
                    if (r == from.size()) {
                        auto& total_ways = next.try_emplace(inner, BigInt{}).first->second;
                        total_ways = total_ways.add(count);
                        return;
                    }
                    const std::size_t floor = r + 1 < from.size() ? from.at(r + 1) : 0;
                    for (std::size_t take = left - std::min(left, floor);
                         take <= std::min(left, from[r] - floor); ++take) {
                        inner[r] = from[r] - take;
                        self(self, r + 1, left - take);
                    }
                    inner[r] = from[r];
                };
                if (from.empty() ? strip == 0 : strip <= from.front()) {
                    peel(peel, 0, strip);
                }
                if (steps > kMaxKostkaSteps) {
                    return make_error<BigInt>(MathError::not_implemented);
                }
            }
            ways = std::move(next);
        }
        // Every cell is gone, so at most one shape is left: rows of length zero.
        return ways.empty() ? BigInt{} : ways.begin()->second;
    });
}

auto count_involutions(std::size_t n) -> Result<BigInt> {
    if (n > 5000) {
        return make_error<BigInt>(MathError::overflow);
    }
    // The last element is fixed, or exchanged with one of the others.
    BigInt before = big(1);
    BigInt current = big(1);
    for (std::size_t k = 2; k <= n; ++k) {
        BigInt next = current.add(before.multiply(big(k - 1)));
        before = std::exchange(current, std::move(next));
    }
    return current;
}

// ---- Tableaux --------------------------------------------------------------------------------

auto shape_of(const Tableau& tableau) -> Shape {
    return tableau | std::views::transform([](const auto& row) { return row.size(); }) |
           std::ranges::to<Shape>();
}

auto is_semistandard(const Tableau& tableau) -> bool {
    return is_shape(shape_of(tableau)) &&
           is_semistandard_skew({.inner = Shape(tableau.size()), .rows = tableau});
}

auto is_standard(const Tableau& tableau) -> bool {
    if (!is_semistandard(tableau)) {
        return false;
    }
    auto entries = reading_word(tableau);
    std::ranges::sort(entries);
    return std::ranges::equal(entries, std::views::iota(Entry{1}, std::ssize(entries) + 1));
}

auto reading_word(const Tableau& tableau) -> std::vector<Entry> {
    std::vector<Entry> word;
    for (const auto& row : tableau | std::views::reverse) {
        word.insert(word.end(), row.begin(), row.end());
    }
    return word;
}

auto standard_tableaux(const Shape& shape) -> Result<std::vector<Tableau>> {
    return count_standard(shape).and_then([&](const BigInt& count) -> Result<std::vector<Tableau>> {
        if (count > big(kMaxListed)) {
            return make_error<std::vector<Tableau>>(MathError::overflow);
        }
        const std::size_t n = cells(shape);
        std::vector<Tableau> out;
        Tableau current;
        // 1, 2, ... each go to the end of a row that stays within the shape and below the row above.
        const auto place = [&](const auto& self, std::size_t next) -> void {
            if (next > n) {
                out.push_back(current);
                return;
            }
            for (std::size_t r = 0; r < shape.size() && r <= current.size(); ++r) {
                const std::size_t length = r < current.size() ? current[r].size() : 0;
                if (length == shape[r] || (r > 0 && current.at(r - 1).size() == length)) {
                    continue;
                }
                if (r == current.size()) {
                    current.emplace_back();
                }
                current[r].push_back(static_cast<Entry>(next));
                self(self, next + 1);
                current[r].pop_back();
                if (current[r].empty()) {
                    current.pop_back();
                }
            }
        };
        place(place, 1);
        return out;
    });
}

auto random_standard(const Shape& shape, std::uint64_t seed) -> Result<Tableau> {
    return check(shape).transform([&](std::size_t n) {
        std::mt19937_64 random(seed);
        Tableau out;
        for (const std::size_t row : shape) {
            out.emplace_back(row);
        }
        Shape left = shape;
        for (std::size_t value = n; value > 0; --value) {
            // From a random cell, jump to a random other cell of its hook until a corner is reached.
            std::size_t pick = below(random, value);
            std::size_t r = 0;
            for (; pick >= left.at(r); ++r) {
                pick -= left[r];
            }
            std::size_t c = pick;
            while (true) {
                const std::size_t arm = left.at(r) - c - 1;
                std::size_t leg = 0;
                while (r + leg + 1 < left.size() && left.at(r + leg + 1) > c) {
                    ++leg;
                }
                if (arm + leg == 0) {
                    break;
                }
                const std::size_t step = below(random, arm + leg) + 1;
                if (step <= arm) {
                    c += step;
                } else {
                    r += step - arm;
                }
            }
            out.at(r).at(c) = static_cast<Entry>(value);
            --left.at(r);
        }
        return out;
    });
}

// ---- Insertion and the correspondence --------------------------------------------------------

auto insert(Tableau tableau, Entry value) -> Result<Inserted> {
    return require(is_semistandard(tableau)).transform([&] {
        const std::size_t row = insert_into(tableau, value);
        return Inserted{.tableau = std::move(tableau), .row = row};
    });
}

auto extract(Tableau tableau, std::size_t row) -> Result<Extracted> {
    return require(is_corner(tableau, row) && is_semistandard(tableau)).transform([&] {
        const Entry value = extract_from(tableau, row);
        return Extracted{.tableau = std::move(tableau), .value = value};
    });
}

auto correspondence(const Biword& columns) -> Result<TableauPair> {
    return require(std::ranges::is_sorted(columns)).transform([&] {
        TableauPair pair;
        for (const auto& [upper, lower] : columns) {
            const std::size_t row = insert_into(pair.insertion, lower);
            if (row == pair.recording.size()) {
                pair.recording.emplace_back();
            }
            pair.recording.at(row).push_back(upper);
        }
        return pair;
    });
}

auto inverse_correspondence(TableauPair pair) -> Result<Biword> {
    return require(is_semistandard(pair.insertion) && is_semistandard(pair.recording) &&
                   shape_of(pair.insertion) == shape_of(pair.recording))
        .transform([&] {
            Biword columns;
            while (!pair.recording.empty()) {
                // The cell added last has the greatest record; among equal ones, the rightmost.
                std::size_t row = 0;
                for (std::size_t r = 1; r < pair.recording.size(); ++r) {
                    row = pair.recording[r].back() > pair.recording[row].back() ? r : row;
                }
                const Entry upper = pair.recording[row].back();
                pair.recording[row].pop_back();
                if (pair.recording[row].empty()) {
                    pair.recording.pop_back();
                }
                columns.emplace_back(upper, extract_from(pair.insertion, row));
            }
            std::ranges::reverse(columns);
            return columns;
        });
}

auto from_sequence(const std::vector<Entry>& sequence) -> TableauPair {
    Biword columns;
    for (const Entry v : sequence) {
        columns.emplace_back(std::ssize(columns) + 1, v);
    }
    return correspondence(columns).value_or(TableauPair{});  // the positions are in order
}

auto to_sequence(TableauPair pair) -> Result<std::vector<Entry>> {
    return require(is_standard(pair.recording))
        .and_then([&] { return inverse_correspondence(std::move(pair)); })
        .transform([](const Biword& columns) {
            return columns | std::views::values | std::ranges::to<std::vector<Entry>>();
        });
}

auto involution_of(const Tableau& tableau) -> Result<std::vector<Entry>> {
    return to_sequence({.insertion = tableau, .recording = tableau});
}

// ---- Jeu de taquin ---------------------------------------------------------------------------

auto is_semistandard_skew(const SkewTableau& tableau) -> bool {
    const auto& [inner, rows] = tableau;
    if (inner.size() != rows.size() || !std::ranges::is_sorted(inner, std::greater{}) ||
        !std::ranges::all_of(rows, [](const auto& row) { return std::ranges::is_sorted(row); })) {
        return false;
    }
    for (std::size_t r = 1; r < rows.size(); ++r) {
        const auto& upper = rows.at(r - 1);
        const std::size_t shift = inner.at(r - 1) - inner[r];  // the row starts this much earlier
        if (rows[r].size() <= shift) {
            continue;  // the row ends before the one above begins
        }
        if (rows[r].size() - shift > upper.size()) {
            return false;
        }
        const auto under = rows[r] | std::views::drop(shift);
        if (!std::ranges::equal(under, upper | std::views::take(std::ranges::ssize(under)),
                                std::greater{})) {
            return false;
        }
    }
    return true;
}

auto slide(SkewTableau tableau, std::size_t row) -> Result<SkewTableau> {
    auto& inner = tableau.inner;
    const auto is_inner_corner = [&] {
        return inner[row] > 0 && (row + 1 == inner.size() || inner.at(row + 1) < inner[row]);
    };
    return require(is_semistandard_skew(tableau) && row < inner.size() && is_inner_corner())
        .transform([&] {
            --inner[row];
            auto& start = tableau.rows[row];
            start.insert(start.begin(), Entry{});  // the hole
            settle(tableau.rows, inner, row, inner[row]);
            return std::move(tableau);
        });
}

auto rectify(SkewTableau tableau) -> Result<Tableau> {
    std::size_t holes = 0;
    for (const std::size_t length : tableau.inner) {
        if (length > kMaxCells - holes) {
            return make_error<Tableau>(MathError::overflow);
        }
        holes += length;
    }
    return require(is_semistandard_skew(tableau)).transform([&] {
        auto& [inner, rows] = tableau;
        // The last row with an inner cell always ends in a corner.
        for (std::size_t row = inner.size(); row-- > 0;) {
            while (inner[row] > 0) {
                --inner[row];
                rows[row].insert(rows[row].begin(), Entry{});
                settle(rows, inner, row, inner[row]);
            }
        }
        std::erase_if(rows, [](const auto& row) { return row.empty(); });
        return std::move(rows);
    });
}

auto evacuation(const Tableau& tableau, Entry largest) -> Result<Tableau> {
    const auto in_range = [&](Entry e) { return e >= 1 && e <= largest; };
    return require(is_semistandard(tableau) &&
                   std::ranges::all_of(tableau | std::views::join, in_range))
        .transform([&] {
            Tableau out = tableau;
            Tableau rest = tableau;
            const std::vector<std::size_t> inner(tableau.size());
            while (!rest.empty() && !rest.front().empty()) {
                // The least entry leaves, and its complement takes the cell that becomes free.
                const Entry least = rest.front().front();
                const std::size_t row = settle(rest, inner, 0, 0);
                out.at(row).at(rest.at(row).size()) = largest - least + 1;
            }
            return out;
        });
}

// ---- Increasing subsequences -----------------------------------------------------------------

auto longest_increasing(const std::vector<Entry>& sequence) -> std::vector<std::size_t> {
    return longest(sequence, [&](std::vector<std::size_t>& ends, Entry v) {
        return std::ranges::lower_bound(ends, v, {}, [&](std::size_t i) { return sequence.at(i); });
    });
}

auto longest_nondecreasing(const std::vector<Entry>& sequence) -> std::vector<std::size_t> {
    return longest(sequence, [&](std::vector<std::size_t>& ends, Entry v) {
        return std::ranges::upper_bound(ends, v, {}, [&](std::size_t i) { return sequence.at(i); });
    });
}

}  // namespace nimblecas::tableaux
