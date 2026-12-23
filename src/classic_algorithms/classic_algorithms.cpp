// Huffman codes, models of storage allocation, decks, circles and squares.
// @author Olumuyiwa Oluwasanmi

module nimblecas.classic_algorithms;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.finite_field;

namespace nimblecas::classic {

// ---- Huffman codes --------------------------------------------------------------------------------

auto huffman_code(std::span<const std::uint64_t> weights, std::size_t radix) -> Result<PrefixCode> {
    const std::size_t n = weights.size();
    if (n == 0 || radix < 2) {
        return make_error<PrefixCode>(MathError::domain_error);
    }
    // Each union takes `radix` trees; the first one makes up for a number that does not fit. Among
    // equal weights the oldest tree goes first, which keeps the longest word short.
    using Entry = std::pair<std::uint64_t, Index>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<>> heap;
    for (std::size_t i = 0; i < n; ++i) {
        heap.emplace(weights[i], i);
    }
    Indices parent(n);
    std::uint64_t cost = 0;
    std::size_t take = (n - 1) % (radix - 1) == 0 ? radix : (n - 1) % (radix - 1) + 1;
    while (heap.size() > 1) {
        std::uint64_t sum = 0;
        const Index node = parent.size();
        for (std::size_t i = 0; i < take; ++i) {
            const auto [weight, tree] = heap.top();
            heap.pop();
            sum += weight;
            if (sum < weight) {
                return make_error<PrefixCode>(MathError::overflow);
            }
            parent[tree] = node;
        }
        cost += sum;
        if (cost < sum) {
            return make_error<PrefixCode>(MathError::overflow);
        }
        parent.push_back(node);
        heap.emplace(sum, node);
        take = radix;
    }
    Indices depth(parent.size());
    for (std::size_t i = parent.size(); i-- > 0;) {
        depth[i] = parent[i] > i ? depth[parent[i]] + 1 : 0;
    }
    if (n == 1) {
        depth[0] = 0;
    }
    // Words in order: add one to the last word, and lengthen it by zeros.
    Indices symbols = std::views::iota(Index{0}, n) | std::ranges::to<Indices>();
    std::ranges::stable_sort(symbols, {}, [&](Index s) { return depth[s]; });
    PrefixCode code{.words = std::vector<Indices>(n), .cost = cost};
    Indices word;
    for (const Index s : symbols) {
        if (s != symbols.front()) {
            const auto digit = std::ranges::find_if(word | std::views::reverse, [&](Index d) { return d + 1 < radix; }).base();
            std::ranges::fill(digit, word.end(), Index{0});
            ++*std::prev(digit);
        }
        word.resize(depth[s]);
        code.words[s] = word;
    }
    return code;
}

namespace {

auto prefix_free(const PrefixCode& code) -> bool {
    auto words = code.words;
    std::ranges::sort(words);  // a prefix comes just before some word that it begins
    return std::ranges::none_of(words, &Indices::empty) &&
           std::ranges::none_of(words | std::views::pairwise, [](const auto& pair) {
               return std::ranges::starts_with(std::get<1>(pair), std::get<0>(pair));
           });
}

}  // namespace

auto encode(const PrefixCode& code, std::span<const Index> symbols) -> Result<Indices> {
    if (!prefix_free(code) || std::ranges::any_of(symbols, [&](Index s) { return s >= code.words.size(); })) {
        return make_error<Indices>(MathError::domain_error);
    }
    Indices digits;
    for (const Index s : symbols) {
        digits.append_range(code.words[s]);
    }
    return digits;
}

auto decode(const PrefixCode& code, std::span<const Index> digits) -> Result<Indices> {
    if (!prefix_free(code)) {
        return make_error<Indices>(MathError::domain_error);
    }
    std::map<std::pair<Index, Index>, Index> next;  // from a node of the tree by a digit
    std::map<Index, Index> symbol_at;
    for (std::size_t s = 0; s < code.words.size(); ++s) {
        Index node = 0;
        for (const Index d : code.words[s]) {
            node = next.try_emplace({node, d}, next.size() + 1).first->second;
        }
        symbol_at.emplace(node, s);
    }
    Indices symbols;
    Index node = 0;
    for (const Index d : digits) {
        const auto edge = next.find({node, d});
        if (edge == next.end()) {
            return make_error<Indices>(MathError::domain_error);
        }
        node = edge->second;
        if (const auto symbol = symbol_at.find(node); symbol != symbol_at.end()) {
            symbols.push_back(symbol->second);
            node = 0;
        }
    }
    return node == 0 ? Result<Indices>{std::move(symbols)} : make_error<Indices>(MathError::domain_error);
}

// ---- Storage allocation ------------------------------------------------------------------------------

FitPool::FitPool(std::size_t capacity, FitPolicy policy) : capacity_(capacity), policy_(policy) {
    if (capacity > 0) {
        free_.emplace(0, capacity);
    }
}

auto FitPool::allocate(std::size_t size) -> Result<std::size_t> {
    if (size == 0) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    const auto fits = [&](const auto& hole) { return hole.second >= size; };
    auto best = free_.end();
    switch (policy_) {
        case FitPolicy::first_fit: best = std::ranges::find_if(free_, fits); break;
        case FitPolicy::next_fit:
            best = std::find_if(free_.lower_bound(rover_), free_.end(), fits);
            best = best == free_.end() ? std::ranges::find_if(free_, fits) : best;
            break;
        case FitPolicy::best_fit:
        case FitPolicy::worst_fit:
            for (auto hole = free_.begin(); hole != free_.end(); ++hole) {
                const bool better = best == free_.end() || (policy_ == FitPolicy::best_fit ? hole->second < best->second : hole->second > best->second);
                if (fits(*hole) && better) {
                    best = hole;
                }
            }
            break;
    }
    if (best == free_.end()) {
        return make_error<std::size_t>(MathError::overflow);
    }
    const auto [start, length] = *best;
    free_.erase(best);
    if (length > size) {
        free_.emplace(start + size, length - size);
    }
    used_.emplace(start, size);
    rover_ = start + size;
    return start;
}

auto FitPool::release(std::size_t start) -> Result<void> {
    const auto block = used_.find(start);
    if (block == used_.end()) {
        return make_error<void>(MathError::domain_error);
    }
    auto hole = free_.emplace(*block).first;
    used_.erase(block);
    if (const auto after = std::next(hole); after != free_.end() && hole->first + hole->second == after->first) {
        hole->second += after->second;
        free_.erase(after);
    }
    if (hole != free_.begin()) {
        if (const auto before = std::prev(hole); before->first + before->second == hole->first) {
            before->second += hole->second;
            free_.erase(hole);
        }
    }
    return {};
}

auto FitPool::holes() const -> std::vector<Block> {
    return free_ | std::views::transform([](const auto& hole) { return Block{.start = hole.first, .size = hole.second}; }) |
           std::ranges::to<std::vector<Block>>();
}
auto FitPool::in_use() const -> std::size_t { return std::ranges::fold_left(used_ | std::views::values, std::size_t{0}, std::plus{}); }

auto FitPool::valid() const -> bool {
    // Holes and blocks cover everything without gaps, and no hole follows a hole.
    std::size_t at = 0;
    for (bool after_hole = false; at < capacity_;) {
        const auto hole = free_.find(at);
        const auto block = used_.find(at);
        if ((hole == free_.end()) == (block == used_.end()) || (hole != free_.end() && after_hole)) {
            return false;
        }
        after_hole = hole != free_.end();
        at += after_hole ? hole->second : block->second;
    }
    return at == capacity_ && in_use() + std::ranges::fold_left(free_ | std::views::values, std::size_t{0}, std::plus{}) == capacity_;
}

auto BuddyPool::make(std::size_t order) -> Result<BuddyPool> {
    return order > 40 ? make_error<BuddyPool>(MathError::domain_error) : Result<BuddyPool>{BuddyPool{order}};
}

auto BuddyPool::allocate(std::size_t size) -> Result<Block> {
    if (size == 0) {
        return make_error<Block>(MathError::domain_error);
    }
    const auto order = static_cast<std::size_t>(std::bit_width(size - 1));
    std::size_t k = order;
    while (k < free_.size() && free_[k].empty()) {
        ++k;
    }
    if (k >= free_.size()) {
        return make_error<Block>(MathError::overflow);
    }
    const std::size_t start = *free_[k].begin();
    free_[k].erase(free_[k].begin());
    while (k > order) {  // keep the lower half, free the upper one
        --k;
        free_[k].insert(start + (std::size_t{1} << k));
    }
    used_.emplace(start, order);
    return Block{.start = start, .size = std::size_t{1} << order};
}

auto BuddyPool::release(std::size_t start) -> Result<void> {
    const auto block = used_.find(start);
    if (block == used_.end()) {
        return make_error<void>(MathError::domain_error);
    }
    std::size_t k = block->second;
    used_.erase(block);
    while (k + 1 < free_.size() && free_[k].erase(start ^ std::size_t{1} << k) == 1) {
        start &= ~(std::size_t{1} << k);
        ++k;
    }
    free_[k].insert(start);
    return {};
}

auto BuddyPool::holes() const -> std::vector<Block> {
    std::vector<Block> out;
    for (std::size_t k = 0; k < free_.size(); ++k) {
        out.append_range(free_[k] | std::views::transform([&](std::size_t start) { return Block{.start = start, .size = std::size_t{1} << k}; }));
    }
    std::ranges::sort(out);
    return out;
}
auto BuddyPool::in_use() const -> std::size_t {
    return std::ranges::fold_left(used_ | std::views::values, std::size_t{0}, [](std::size_t sum, std::size_t k) { return sum + (std::size_t{1} << k); });
}

auto BuddyPool::valid() const -> bool {
    auto blocks = holes();
    for (const Block& hole : blocks) {  // two free buddies would have joined
        const auto k = static_cast<std::size_t>(std::countr_zero(hole.size));
        if (k + 1 < free_.size() && free_[k].contains(hole.start ^ hole.size)) {
            return false;
        }
    }
    blocks.append_range(used_ | std::views::transform([](const auto& b) { return Block{.start = b.first, .size = std::size_t{1} << b.second}; }));
    std::ranges::sort(blocks);
    std::size_t at = 0;
    for (const Block& b : blocks) {
        if (b.start != at || b.start % b.size != 0) {
            return false;
        }
        at += b.size;
    }
    return at == std::size_t{1} << (free_.size() - 1);
}

// ---- Circles and decks -------------------------------------------------------------------------------

auto josephus_order(std::size_t n, std::uint64_t m) -> Result<Indices> {
    if (m == 0) {
        return make_error<Indices>(MathError::domain_error);
    }
    if (n > std::size_t{1} << 26) {
        return make_error<Indices>(MathError::overflow);
    }
    // A binary tree of counts, whose node i has the children 2i and 2i + 1, finds the k-th person
    // that is left.
    const std::size_t leaves = std::bit_ceil(std::max<std::size_t>(n, 1));
    Indices count(2 * leaves);
    std::fill_n(count.begin() + static_cast<std::ptrdiff_t>(leaves), n, Index{1});
    for (std::size_t i = leaves; i-- > 1;) {
        count[i] = count.at(2 * i) + count.at(2 * i + 1);
    }
    Indices order;
    std::size_t place = 0;
    for (std::size_t left = n; left > 0; --left) {
        place = (place + static_cast<std::size_t>((m - 1) % left)) % left;
        std::size_t node = 1;
        for (std::size_t rest = place; node < leaves;) {
            --count[node];
            node *= 2;
            if (rest >= count[node]) {
                rest -= count[node];
                ++node;
            }
        }
        --count[node];
        order.push_back(node - leaves);
    }
    return order;
}

auto josephus_survivor(std::uint64_t n, std::uint64_t m) -> Result<std::uint64_t> {
    if (n == 0 || m == 0) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    if (n > std::uint64_t{1} << 62) {
        return make_error<std::uint64_t>(MathError::overflow);
    }
    if (m == 1) {
        return n - 1;
    }
    // With one person more the survivor moves by m, modulo the size of the circle. As long as it
    // does not pass the end, many such steps are made at once.
    std::uint64_t place = 0;
    std::uint64_t rounds = 0;
    for (std::uint64_t size = 1; size < n;) {
        if (++rounds > std::uint64_t{1} << 26) {
            return make_error<std::uint64_t>(MathError::not_converged);
        }
        if (const std::uint64_t steps = std::min((size - place - 1) / (m - 1), n - size); steps > 0) {
            size += steps;
            place += steps * m;
        } else {
            ++size;
            place = (place + m % size) % size;
        }
    }
    return place;
}

auto perfect_shuffle(std::size_t cards, Shuffle kind) -> Result<Indices> {
    if (cards % 2 != 0) {
        return make_error<Indices>(MathError::domain_error);
    }
    if (cards > kMostCards) {
        return make_error<Indices>(MathError::overflow);
    }
    Indices from;
    for (std::size_t i = 0; i < cards / 2; ++i) {
        const std::array pair{i, i + cards / 2};
        from.push_back(pair.at(kind == Shuffle::in ? 1 : 0));
        from.push_back(pair.at(kind == Shuffle::in ? 0 : 1));
    }
    return from;
}

auto shuffle_order(std::size_t cards, Shuffle kind) -> Result<std::uint64_t> {
    if (cards % 2 != 0) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    if (cards > kMostCards) {
        return make_error<std::uint64_t>(MathError::overflow);
    }
    // Place x goes to 2x modulo cards - 1, or place x - 1 to 2x - 1 modulo cards + 1.
    const std::size_t modulus = kind == Shuffle::in ? cards + 1 : std::max<std::size_t>(cards, 2) - 1;
    std::uint64_t order = 1;
    for (std::size_t power = 2 % modulus; power != 1 % modulus; ++order) {
        power = power >= modulus - power ? power - (modulus - power) : 2 * power;
    }
    return order;
}

auto shuffles_to_place(std::size_t cards, std::size_t place) -> Result<std::vector<Shuffle>> {
    if (cards % 2 != 0 || place >= cards) {
        return make_error<std::vector<Shuffle>>(MathError::domain_error);
    }
    std::vector<Shuffle> out;
    for (int bit = std::bit_width(place); bit-- > 0;) {
        out.push_back((place >> bit & 1) != 0 ? Shuffle::in : Shuffle::out);
    }
    return out;
}

// ---- Squares ----------------------------------------------------------------------------------------

namespace {

// Up and to the right from the middle of the top row, or down one if that place is taken. Returns
// the places of 1, 2, ..., n^2 for an odd n.
auto siamese(std::size_t n) -> std::vector<std::pair<std::size_t, std::size_t>> {
    std::vector<std::pair<std::size_t, std::size_t>> places;
    std::size_t row = 0;
    std::size_t column = n / 2;
    for (std::size_t k = 1; k <= n * n; ++k) {
        places.emplace_back(row, column);
        if (k % n == 0) {
            row = (row + 1) % n;
        } else {
            row = (row + n - 1) % n;
            column = (column + 1) % n;
        }
    }
    return places;
}

auto empty_square(std::size_t n) -> Square { return Square(n, std::vector<std::uint64_t>(n)); }

}  // namespace

auto magic_square(std::size_t n) -> Result<Square> {
    if (n == 0 || n == 2) {
        return make_error<Square>(MathError::domain_error);
    }
    if (n > 4000) {
        return make_error<Square>(MathError::overflow);
    }
    Square out = empty_square(n);
    std::uint64_t k = 0;
    if (n % 2 == 1) {
        for (const auto& [row, column] : siamese(n)) {
            out[row][column] = ++k;
        }
    } else if (n % 4 == 0) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                ++k;
                const bool diagonal = i % 4 == j % 4 || i % 4 + j % 4 == 3;
                out[i][j] = diagonal ? n * n + 1 - k : k;
            }
        }
    } else {
        // Each cell of an odd square becomes four, filled in an order that depends on the row.
        using Order = std::array<std::pair<std::size_t, std::size_t>, 4>;
        constexpr Order kL{{{0, 1}, {1, 0}, {1, 1}, {0, 0}}};
        constexpr Order kU{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
        constexpr Order kX{{{0, 0}, {1, 1}, {1, 0}, {0, 1}}};
        const std::size_t half = n / 2;
        const std::size_t m = half / 2;
        for (const auto& [row, column] : siamese(half)) {
            const bool middle = column == m;
            const bool l = row < m || (row == m && !middle) || (row == m + 1 && middle);
            const bool u = (row == m + 1 && !middle) || (row == m && middle);
            for (const auto& [down, right] : l ? kL : u ? kU : kX) {
                out.at(2 * row + down).at(2 * column + right) = ++k;
            }
        }
    }
    return out;
}

auto is_magic_square(const Square& square) -> bool {
    const std::size_t n = square.size();
    if (n == 0 || std::ranges::any_of(square, [&](const auto& row) { return row.size() != n; })) {
        return false;
    }
    std::vector<bool> seen(n * n);
    std::vector<std::uint64_t> columns(n);
    std::set<std::uint64_t> sums;
    std::uint64_t down = 0;
    std::uint64_t up = 0;
    for (std::size_t i = 0; i < n; ++i) {
        std::uint64_t sum = 0;
        for (std::size_t j = 0; j < n; ++j) {
            const std::uint64_t x = square[i][j];
            if (x == 0 || x > n * n || seen.at(x - 1)) {
                return false;
            }
            seen.at(x - 1) = true;
            sum += x;
            columns[j] += x;
        }
        sums.insert(sum);
        down += square[i][i];
        up += square[i].at(n - 1 - i);
    }
    sums.insert_range(columns);
    sums.insert(down);
    sums.insert(up);
    return sums.size() == 1;
}

auto is_latin(const Square& square) -> bool {
    const std::size_t n = square.size();
    if (std::ranges::any_of(square, [&](const auto& row) { return row.size() != n; })) {
        return false;
    }
    std::vector<std::vector<bool>> in_row(n, std::vector<bool>(n));
    auto in_column = in_row;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const std::uint64_t x = square[i][j];
            if (x >= n || in_row[i][x] || in_column[j][x]) {
                return false;
            }
            in_row[i][x] = in_column[j][x] = true;
        }
    }
    return true;
}

auto are_orthogonal(const Square& a, const Square& b) -> Result<bool> {
    if (a.size() != b.size() || !is_latin(a) || !is_latin(b)) {
        return make_error<bool>(MathError::domain_error);
    }
    std::set<std::pair<std::uint64_t, std::uint64_t>> pairs;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        for (const auto& [p, q] : std::views::zip(x, y)) {
            pairs.emplace(p, q);
        }
    }
    return pairs.size() == a.size() * a.size();
}

auto orthogonal_latin_squares(std::size_t q) -> Result<std::vector<Square>> {
    using Squares = std::vector<Square>;
    if (q > 128) {
        return make_error<Squares>(MathError::overflow);
    }
    // The smallest divisor of a prime power is its prime.
    std::size_t p = 2;
    while (p < q && q % p != 0) {
        ++p;
    }
    std::size_t power = p;
    std::size_t degree = 1;
    for (; power < q; power *= p) {
        ++degree;
    }
    if (q < 2 || power != q) {
        return make_error<Squares>(MathError::domain_error);
    }
    return gf::Field::extension(p, degree).and_then([&](const gf::Field& field) {
        // Row x and column y of square a have the element a x + y.
        const auto number = [](std::size_t i) { return BigInt::from_u64(i); };
        std::map<std::string, std::uint64_t> index;
        for (std::size_t i = 0; i < q; ++i) {
            index.emplace(number(i).to_string(), i);
        }
        const auto table = [&](const auto& operation) {
            Result<Square> out = empty_square(q);
            for (std::size_t i = 0; i < q; ++i) {
                for (std::size_t j = 0; j < q; ++j) {
                    out = out.and_then([&](Square square) {
                        return field.from_index(number(i))
                            .and_then([&](const auto& x) { return field.from_index(number(j)).and_then([&](const auto& y) { return operation(x, y); }); })
                            .and_then([&](const auto& z) { return field.index_of(z); })
                            .transform([&](const BigInt& z) {
                                square[i][j] = index.at(z.to_string());
                                return std::move(square);
                            });
                    });
                }
            }
            return out;
        };
        return table([&](const auto& x, const auto& y) { return field.multiply(x, y); }).and_then([&](const Square& times) {
            return table([&](const auto& x, const auto& y) { return field.add(x, y); }).transform([&](const Square& plus) {
                Squares out;
                for (std::size_t a = 1; a < q; ++a) {
                    out.push_back(times[a] | std::views::transform([&](std::uint64_t ax) { return plus[ax]; }) | std::ranges::to<Square>());
                }
                return out;
            });
        });
    });
}

namespace {

using Mask = std::uint64_t;

class MateSearch {
public:
    MateSearch(const Square& square, std::size_t budget) : square_(square), budget_(budget), through_(square.size()), used_(square.size()) {}
    auto run() -> Result<std::optional<Square>> {
        // A mate gives each of its symbols to the cells of a transversal: one in each row and
        // column, with all symbols different. They cover the square without a common cell.
        Indices columns;
        const bool done = transversals(columns, 0, 0) && (n() == 0 || cover(0) || budget_ > 0);
        if (!done) {
            return make_error<std::optional<Square>>(MathError::not_converged);
        }
        if (chosen_.size() != n()) {
            return std::optional<Square>{};
        }
        Square mate = empty_square(n());
        for (std::size_t s = 0; s < n(); ++s) {
            for (std::size_t row = 0; row < n(); ++row) {
                mate[row][chosen_[s][row]] = s;
            }
        }
        return std::optional{std::move(mate)};
    }

private:
    [[nodiscard]] auto n() const -> std::size_t { return square_.size(); }
    auto spend() -> bool { return budget_ > 0 && --budget_ > 0; }

    // All transversals, by their column in the first row. False if the budget is used up.
    auto transversals(Indices& columns, Mask taken, Mask symbols) -> bool {
        const std::size_t row = columns.size();
        if (row == n()) {
            if (row > 0) {
                through_[columns.front()].push_back(columns);
            }
            return true;
        }
        for (std::size_t j = 0; j < n(); ++j) {
            const Mask column = Mask{1} << j;
            const Mask symbol = Mask{1} << square_[row][j];
            if ((taken & column) != 0 || (symbols & symbol) != 0) {
                continue;
            }
            if (!spend()) {
                return false;
            }
            columns.push_back(j);
            const bool enough = transversals(columns, taken | column, symbols | symbol);
            columns.pop_back();
            if (!enough) {
                return false;
            }
        }
        return true;
    }

    auto cover(std::size_t first) -> bool {
        if (first == n()) {
            return true;
        }
        for (const Indices& t : through_[first]) {
            if (!spend()) {
                return false;
            }
            if (std::ranges::any_of(std::views::zip(used_, t), [](const auto& cell) { return (std::get<0>(cell) >> std::get<1>(cell) & 1) != 0; })) {
                continue;
            }
            flip(t);
            chosen_.push_back(t);
            if (cover(first + 1)) {
                return true;
            }
            chosen_.pop_back();
            flip(t);
        }
        return false;
    }
    auto flip(const Indices& t) -> void {
        for (const auto& [mask, column] : std::views::zip(used_, t)) {
            mask ^= Mask{1} << column;
        }
    }

    const Square& square_;
    std::size_t budget_;
    std::vector<std::vector<Indices>> through_;
    std::vector<Mask> used_;  // the columns that are covered, in each row
    std::vector<Indices> chosen_;
};

}  // namespace

auto orthogonal_mate(const Square& square, std::size_t budget) -> Result<std::optional<Square>> {
    if (!is_latin(square)) {
        return make_error<std::optional<Square>>(MathError::domain_error);
    }
    if (square.size() > 64) {
        return make_error<std::optional<Square>>(MathError::overflow);
    }
    return MateSearch(square, budget).run();
}

}  // namespace nimblecas::classic
