// Fuzz tests for nimblecas.tableaux (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The bijections are inverted, counted and compared with each other: insertion against jeu de
// taquin, evacuation against reversed words, the formulas against lists made here.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.tableaux;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::tableaux;

namespace {

using i64 = std::int64_t;
using Word = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(i64 v) -> BigInt { return BigInt::from_i64(v); }
auto shape_from(Word raw) -> Shape {
    std::ranges::sort(raw, std::greater{});
    std::erase(raw, 0);
    return raw | std::views::transform([](i64 v) { return static_cast<std::size_t>(v); }) | std::ranges::to<Shape>();
}
auto cells(const Shape& s) -> std::size_t { return std::ranges::fold_left(s, std::size_t{0}, std::plus{}); }

// Every filling with 1 .. largest that is semistandard, cell by cell.
auto fillings(const Shape& shape, i64 largest) -> std::vector<Tableau> {
    std::vector<Tableau> out;
    Tableau current(shape.size());
    const auto fill = [&](const auto& self, std::size_t r) -> void {
        if (r == shape.size()) {
            out.push_back(current);
            return;
        }
        auto& row = current[r];
        if (row.size() == shape[r]) {
            self(self, r + 1);
            return;
        }
        const i64 left = row.empty() ? 1 : row.back();
        const i64 above = r == 0 ? 1 : current.at(r - 1).at(row.size()) + 1;
        for (i64 v = std::max(left, above); v <= largest; ++v) {
            row.push_back(v);
            self(self, r);
            row.pop_back();
        }
    };
    fill(fill, 0);
    return out;
}

auto sequences(const Word& w) -> fuzz::Verdict {
    const TableauPair pair = from_sequence(w);
    if (!is_semistandard(pair.insertion) || !is_standard(pair.recording) ||
        shape_of(pair.insertion) != shape_of(pair.recording)) {
        return "not a pair of tableaux";
    }
    if (to_sequence(pair) != w) {
        return "not inverted";
    }
    // The first row is a longest subsequence without a descent, the first column one that descends.
    Word negated = w;
    std::ranges::transform(negated, negated.begin(), std::bit_not{});  // reverses the order of all integers
    const Shape shape = shape_of(pair.insertion);
    const auto rows = longest_increasing(negated);
    const auto columns = longest_nondecreasing(w);
    return holds(rows.size() == shape.size() && columns.size() == (shape.empty() ? 0 : shape.front()),
                 "Schensted's theorem");
}
auto subsequence(const Word& w) -> fuzz::Verdict {
    const auto best = [&](const auto& follows) {
        std::vector<std::size_t> length(w.size(), 1);
        std::size_t most = 0;
        for (std::size_t i = 0; i < w.size(); ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                length[i] = follows(w[j], w[i]) ? std::max(length[i], length[j] + 1) : length[i];
            }
            most = std::max(most, length[i]);
        }
        return most;
    };
    const auto legal = [&](const std::vector<std::size_t>& at, const auto& follows) {
        return std::ranges::adjacent_find(at, [&](std::size_t i, std::size_t j) {
                   return i >= j || !follows(w.at(i), w.at(j));
               }) == at.end();
    };
    const auto strict = longest_increasing(w);
    const auto weak = longest_nondecreasing(w);
    return holds(legal(strict, std::less{}) && legal(weak, std::less_equal{}) &&
                     strict.size() == best(std::less{}) && weak.size() == best(std::less_equal{}),
                 "not a longest subsequence");
}
auto insertion(const Word& w, i64 value, i64 pick) -> fuzz::Verdict {
    const Tableau before = from_sequence(w).insertion;
    const auto after = insert(before, value);
    if (!after || !is_semistandard(after->tableau)) {
        return "insertion";
    }
    auto grown = shape_of(before);
    grown.resize(std::max(grown.size(), after->row + 1));
    ++grown.at(after->row);
    const auto undone = extract(after->tableau, after->row);
    if (shape_of(after->tableau) != grown || !undone || undone->tableau != before || undone->value != value) {
        return "extract does not undo insert";
    }
    // From any corner, insertion undoes extraction.
    const auto row = static_cast<std::size_t>(pick);
    const Shape shape = shape_of(before);
    const bool corner = row < shape.size() && (row + 1 == shape.size() || shape.at(row + 1) < shape[row]);
    const auto taken = extract(before, row);
    if (taken.has_value() != corner) {
        return "corner misjudged";
    }
    return holds(!corner || insert(taken->tableau, taken->value) == Inserted{.tableau = before, .row = row},
                 "insert does not undo extract");
}
auto biwords(const Word& picks) -> fuzz::Verdict {
    Biword columns = picks | std::views::transform([](i64 p) { return std::pair{p / 5, p % 5}; }) |
                     std::ranges::to<Biword>();
    if (!std::ranges::is_sorted(columns) && correspondence(columns)) {
        return "accepted columns out of order";
    }
    std::ranges::sort(columns);
    const auto pair = correspondence(columns);
    if (!pair || inverse_correspondence(*pair) != columns) {
        return "not inverted";
    }
    Biword turned = columns;
    for (auto& [upper, lower] : turned) {
        std::swap(upper, lower);
    }
    std::ranges::sort(turned);
    return holds(correspondence(turned) == TableauPair{.insertion = pair->recording, .recording = pair->insertion},
                 "exchanging the lines does not exchange the tableaux");
}
auto malformed_pairs(const Word& a, const Word& b) -> fuzz::Verdict {
    const Tableau p = from_sequence(a).insertion;
    const Tableau q = from_sequence(b).insertion;
    const auto columns = inverse_correspondence({.insertion = p, .recording = q});
    if (shape_of(p) != shape_of(q)) {
        return holds(!columns, "accepted two shapes");
    }
    return holds(columns && correspondence(*columns) == TableauPair{.insertion = p, .recording = q}, "not onto");
}

auto shapes(const Word& raw) -> fuzz::Verdict {
    const Shape shape = shape_from(raw);
    const auto columns = conjugate(shape);
    if (!is_shape(shape) || !columns || !is_shape(*columns) || conjugate(*columns) != shape) {
        return "conjugate is not an involution";
    }
    const auto hooks = hook_lengths(shape);
    for (std::size_t r = 0; r < shape.size(); ++r) {
        for (std::size_t c = 0; c < shape[r]; ++c) {
            std::size_t hook = shape[r] - c;
            for (std::size_t k = r + 1; k < shape.size(); ++k) {
                hook += shape[k] > c ? 1 : 0;
            }
            if (hooks->at(r).at(c) != hook) {
                return "hook length";
            }
        }
    }
    if (count_standard(shape) != count_standard(*columns)) {
        return "count of the conjugate";
    }
    // Removing the greatest entry leaves a tableau of a smaller shape.
    BigInt sum = shape.empty() ? big(1) : BigInt{};
    for (std::size_t r = 0; r < shape.size(); ++r) {
        if (r + 1 == shape.size() || shape.at(r + 1) < shape[r]) {
            Shape less = shape;
            --less[r];
            std::erase(less, 0U);
            sum = sum.add(*count_standard(less));
        }
    }
    return holds(count_standard(shape) == sum, "recurrence of the counts");
}
auto bad_shapes(const Word& raw) -> fuzz::Verdict {
    const auto shape = raw | std::views::transform([](i64 v) { return static_cast<std::size_t>(v); }) |
                       std::ranges::to<Shape>();
    const bool legal = std::ranges::is_sorted(raw, std::greater{}) && !std::ranges::contains(raw, 0);
    return holds(is_shape(shape) == legal && hook_lengths(shape).has_value() == legal &&
                     count_semistandard(shape, 3).has_value() == legal &&
                     random_standard(shape, 1).has_value() == legal, "shape misjudged");
}
auto lists(const Word& raw) -> fuzz::Verdict {
    const Shape shape = shape_from(raw);
    const auto all = standard_tableaux(shape);
    if (!all || count_standard(shape) != big(std::ssize(*all))) {
        return "the list does not have the length of the formula";
    }
    const std::set<Tableau> different(all->begin(), all->end());
    return holds(different.size() == all->size() && std::ranges::all_of(*all, [&](const Tableau& t) {
                     return is_standard(t) && shape_of(t) == shape;
                 }), "a repeated or wrong tableau");
}
auto random_tableau(const Word& raw, i64 seed) -> fuzz::Verdict {
    const Shape shape = shape_from(raw);
    const auto t = random_standard(shape, static_cast<std::uint64_t>(seed));
    return holds(t && is_standard(*t) && shape_of(*t) == shape, "not a standard tableau of the shape");
}
auto semistandard_counts(const Word& raw, i64 largest) -> fuzz::Verdict {
    const Shape shape = shape_from(raw);
    const auto all = fillings(shape, largest);
    if (count_semistandard(shape, static_cast<std::size_t>(largest)) != big(std::ssize(all))) {
        return "hook content formula";
    }
    std::map<std::vector<std::size_t>, i64> by_content;
    for (const Tableau& t : all) {
        std::vector<std::size_t> content(static_cast<std::size_t>(largest));
        for (const i64 v : t | std::views::join) {
            ++content.at(static_cast<std::size_t>(v - 1));
        }
        ++by_content[content];
    }
    for (const auto& [content, count] : by_content) {
        if (kostka_number(shape, content) != big(count)) {
            return "Kostka number";
        }
    }
    return fuzz::pass();
}
auto kostka_symmetry(const Word& raw, const Word& content, i64 turn) -> fuzz::Verdict {
    const Shape shape = shape_from(raw);
    auto c = content | std::views::transform([](i64 v) { return static_cast<std::size_t>(v); }) |
             std::ranges::to<std::vector<std::size_t>>();
    const auto k = kostka_number(shape, c);
    if (cells(shape) != cells(c)) {
        return holds(!k, "accepted a content of another size");
    }
    if (!c.empty()) {
        std::ranges::rotate(c, c.begin() + turn % std::ssize(c));
    }
    return holds(k && kostka_number(shape, c) == k, "depends on the order of the content");
}
auto kostka_recounts(const Word& content) -> fuzz::Verdict {
    // Words with a given content correspond to pairs (semistandard, standard) of one shape.
    const auto c = content | std::views::transform([](i64 v) { return static_cast<std::size_t>(v); }) |
                   std::ranges::to<std::vector<std::size_t>>();
    Word w;
    for (std::size_t i = 0; i < c.size(); ++i) {
        w.insert(w.end(), c[i], static_cast<i64>(i));
    }
    i64 words = 0;
    std::set<Shape> reached;
    do {
        ++words;
        reached.insert(shape_of(from_sequence(w).insertion));
    } while (std::ranges::next_permutation(w).found);
    BigInt sum;
    for (const Shape& s : reached) {
        sum = sum.add(kostka_number(s, c)->multiply(*count_standard(s)));
    }
    return holds(sum == big(words), "sum of K f over the shapes is not the number of words");
}

// A skew tableau: the entries of a semistandard filling outside an inner shape.
auto skew(const Word& w, const Word& cut) -> SkewTableau {
    SkewTableau out;
    const Tableau whole = from_sequence(w).insertion;
    std::size_t limit = std::numeric_limits<std::size_t>::max();
    for (std::size_t r = 0; r < whole.size(); ++r) {
        const std::size_t wish = r < cut.size() ? static_cast<std::size_t>(cut[r]) : 0;
        limit = std::min({limit, wish, whole[r].size()});
        out.inner.push_back(limit);
        out.rows.emplace_back(whole[r].begin() + static_cast<std::ptrdiff_t>(limit), whole[r].end());
    }
    return out;
}
auto jeu_de_taquin(const Word& w, const Word& cut, i64 seed) -> fuzz::Verdict {
    SkewTableau s = skew(w, cut);
    if (!is_semistandard_skew(s)) {
        return "a skew part of a tableau is not semistandard";
    }
    const Tableau want = from_sequence(reading_word(s.rows)).insertion;
    if (rectify(s) != want) {
        return "rectification is not the insertion tableau of the reading word";
    }
    // Slides in another order lead to the same place, one cell at a time.
    auto random = static_cast<std::size_t>(seed);
    while (std::ranges::any_of(s.inner, [](std::size_t i) { return i > 0; })) {
        const std::size_t row = random++ % s.inner.size();
        const auto next = slide(s, row);
        const bool corner = s.inner[row] > 0 && (row + 1 == s.inner.size() || s.inner.at(row + 1) < s.inner[row]);
        if (next.has_value() != corner) {
            return "inner corner misjudged";
        }
        if (next) {
            if (!is_semistandard_skew(*next) || reading_word(next->rows).size() != reading_word(s.rows).size()) {
                return "a slide broke the tableau";
            }
            s = *next;
        }
    }
    std::erase_if(s.rows, [](const auto& row) { return row.empty(); });
    return holds(s.rows == want, "the order of the slides matters");
}
auto evacuates(const Word& w, i64 slack) -> fuzz::Verdict {
    const Tableau t = from_sequence(w).insertion;
    const i64 largest = (w.empty() ? 1 : std::ranges::max(w)) + slack;
    const auto e = evacuation(t, largest);
    if (slack < 0) {
        return holds(e.has_value() == w.empty(), "accepted an entry above the largest");
    }
    Word turned = w;
    std::ranges::reverse(turned);
    std::ranges::transform(turned, turned.begin(), [&](i64 v) { return largest + 1 - v; });
    return holds(e == from_sequence(turned).insertion && evacuation(*e, largest) == t, "Schuetzenberger's theorem");
}
auto predicates(const Word& flat, const Word& lengths) -> fuzz::Verdict {
    Tableau t;
    auto rest = std::span(flat);
    for (const i64 l : lengths) {
        const auto take = std::min(static_cast<std::size_t>(l), rest.size());
        t.emplace_back(rest.begin(), rest.begin() + static_cast<std::ptrdiff_t>(take));
        rest = rest.subspan(take);
    }
    bool semi = is_shape(shape_of(t));
    for (std::size_t r = 0; semi && r < t.size(); ++r) {
        semi = std::ranges::is_sorted(t[r]);
        for (std::size_t c = 0; semi && r > 0 && c < t[r].size(); ++c) {
            semi = t.at(r - 1).at(c) < t[r][c];
        }
    }
    Word all = reading_word(t);
    // Inserting the reading word gives the tableau back.
    if (is_semistandard(t) != semi || (semi && from_sequence(all).insertion != t)) {
        return "semistandard misjudged";
    }
    std::ranges::sort(all);
    const bool standard = semi && std::ranges::equal(all, std::views::iota(i64{1}, std::ssize(all) + 1));
    const auto involution = involution_of(t);
    if (is_standard(t) != standard || involution.has_value() != standard) {
        return "standard misjudged";
    }
    if (!standard) {
        return fuzz::pass();
    }
    // An involution, whose fixed points are the columns of odd length.
    i64 fixed = 0;
    for (std::size_t i = 0; i < involution->size(); ++i) {
        const i64 image = involution->at(i);
        fixed += std::cmp_equal(image, i + 1) ? 1 : 0;
        if (std::cmp_not_equal(involution->at(static_cast<std::size_t>(image - 1)), i + 1)) {
            return "not an involution";
        }
    }
    return holds(fixed == std::ranges::count_if(*conjugate(shape_of(t)), [](std::size_t c) { return c % 2 == 1; }),
                 "fixed points and odd columns");
}
auto total_counts(i64 n) -> fuzz::Verdict {
    // Over the partitions of n: the counts add up to the involutions, their squares to n!.
    BigInt sum;
    BigInt squares;
    Shape shape;
    const auto visit = [&](const auto& self, std::size_t left, std::size_t most) -> void {
        if (left == 0) {
            const BigInt f = *count_standard(shape);
            sum = sum.add(f);
            squares = squares.add(f.multiply(f));
            return;
        }
        for (std::size_t part = std::min(left, most); part > 0; --part) {
            shape.push_back(part);
            self(self, left - part, part);
            shape.pop_back();
        }
    };
    visit(visit, static_cast<std::size_t>(n), static_cast<std::size_t>(n));
    BigInt factorial = big(1);
    for (i64 k = 2; k <= n; ++k) {
        factorial = factorial.multiply(big(k));
    }
    return holds(count_involutions(static_cast<std::size_t>(n)) == sum && squares == factorial, "sums over the shapes");
}

// ---- Arguments of any size -----------------------------------------------------------------------

auto any_size(const std::vector<std::uint64_t>& raw, std::uint64_t n, const Word& w) -> fuzz::Verdict {
    Shape shape = raw | std::views::transform([](std::uint64_t x) { return static_cast<std::size_t>(x); }) | std::ranges::to<Shape>();
    std::ranges::sort(shape, std::greater{});
    // The same numbers as inner lengths; short rows below them.
    SkewTableau skew{.inner = shape, .rows = Tableau(shape.size())};
    for (std::size_t i = 0; i < std::min(w.size(), skew.rows.size()); ++i) {
        skew.rows.at(i).push_back(w[i]);
    }
    const auto small = [&] {
        std::size_t sum = 0;
        for (const std::size_t row : shape) {
            sum = row > kMaxCells - sum ? kMaxCells + 1 : sum + row;
            if (sum > kMaxCells) {
                return false;
            }
        }
        return true;
    }();
    // Two rows share a column only if they begin at the same one, or next to it.
    bool good = true;
    for (std::size_t i = 1; i < shape.size(); ++i) {
        if (shape[i] == shape.at(i - 1) && !skew.rows[i].empty()) {
            good = good && !skew.rows.at(i - 1).empty() && skew.rows.at(i - 1).front() < skew.rows[i].front();
        }
    }
    if (is_semistandard_skew(skew) != good || rectify(skew).has_value() != (good && small)) {
        return "skew";
    }
    static_cast<void>(slide(skew, static_cast<std::size_t>(n)));
    if (good && !shape.empty() && shape.back() > 0 && !slide(skew, shape.size() - 1)) {
        return "slide";
    }
    std::erase(shape, 0U);
    if (conjugate(shape).has_value() != small || hook_lengths(shape).has_value() != small || random_standard(shape, n).has_value() != small) {
        return "shape";
    }
    if (!small || shape.size() < 6) {
        static_cast<void>(count_semistandard(shape, static_cast<std::size_t>(n)));
        static_cast<void>(kostka_number(shape, {static_cast<std::size_t>(n), static_cast<std::size_t>(n)}));
        static_cast<void>(standard_tableaux(shape));
    }
    const auto extracted = extract(Tableau{{1, 2}, {3}}, static_cast<std::size_t>(n));
    return holds(extracted.has_value() == (n < 2) && (n <= 5000 || !count_involutions(static_cast<std::size_t>(n))), "extract or involutions");
}

}  // namespace

auto main() -> int {
    const auto words = fuzz::vectors_of(fuzz::integers(1, 9), 0, 14);
    const auto wide = fuzz::vectors_of(fuzz::Arbitrary<i64>::make(), 0, 25);
    const auto shape = fuzz::vectors_of(fuzz::integers(0, 9), 0, 8);
    const auto small = fuzz::vectors_of(fuzz::integers(0, 4), 0, 3);
    const auto cuts = fuzz::vectors_of(fuzz::integers(0, 4), 0, 5);
    const auto size = fuzz::mixed(fuzz::Arbitrary<std::uint64_t>::make(), fuzz::mapped(fuzz::integers(0, 60), [](i64 v) { return static_cast<std::uint64_t>(v); }), 0.6);
    return fuzz::Suite("fuzz: nimblecas.tableaux", 400)
        .function("from_sequence", sequences, wide)
        .function("to_sequence", sequences, words)
        .function("longest_increasing", subsequence, wide)
        .function("longest_nondecreasing", subsequence, words)
        .function("insert", insertion, words, fuzz::integers(0, 10), fuzz::integers(0, 5))
        .function("extract", insertion, words, fuzz::integers(0, 10), fuzz::integers(0, 5))
        .function("correspondence", biwords, fuzz::vectors_of(fuzz::integers(0, 24), 0, 14))
        .function("inverse_correspondence", malformed_pairs, fuzz::vectors_of(fuzz::integers(1, 3), 0, 4),
                  fuzz::vectors_of(fuzz::integers(1, 3), 0, 4))
        .function("conjugate", shapes, shape)
        .function("hook_lengths", shapes, shape)
        .function("count_standard", shapes, shape)
        .function("is_shape", bad_shapes, small)
        .function("standard_tableaux", lists, small)
        .function("random_standard", random_tableau, shape, fuzz::integers(0, 1000000))
        .function("count_semistandard", semistandard_counts, small, fuzz::integers(0, 4))
        .function("kostka_number", kostka_symmetry, small, small, fuzz::integers(0, 5))
        .law("kostka_recounts", kostka_recounts, fuzz::vectors_of(fuzz::integers(0, 2), 0, 4))
        .function("slide", jeu_de_taquin, words, cuts, fuzz::integers(0, 9))
        .function("rectify", jeu_de_taquin, wide, cuts, fuzz::integers(0, 9))
        .function("is_semistandard_skew", jeu_de_taquin, words, cuts, fuzz::integers(0, 9))
        .function("evacuation", evacuates, words, fuzz::integers(-1, 3))
        .function("is_semistandard", predicates, fuzz::vectors_of(fuzz::integers(1, 5), 0, 6),
                  fuzz::vectors_of(fuzz::integers(0, 3), 0, 3))
        .function("is_standard", predicates, fuzz::vectors_of(fuzz::integers(1, 3), 0, 3),
                  fuzz::vectors_of(fuzz::integers(1, 2), 0, 3))
        .function("involution_of", predicates, fuzz::vectors_of(fuzz::integers(1, 4), 0, 4),
                  fuzz::vectors_of(fuzz::integers(1, 3), 0, 3))
        .function("reading_word", predicates, words, fuzz::vectors_of(fuzz::integers(0, 5), 0, 4))
        .function("shape_of", predicates, words, fuzz::vectors_of(fuzz::integers(0, 5), 0, 4))
        .function("count_involutions", total_counts, fuzz::integers(0, 14))
        .law("any_size", any_size, fuzz::vectors_of(size, 0, 4), size, wide)
        .run();
}
