// Alignments with scores: of whole sequences, of parts, with affine costs of gaps, of many.
// @author Olumuyiwa Oluwasanmi

module nimblecas.sequence_alignment;

import std;
import nimblecas.core;

namespace nimblecas::alignment {

namespace {

constexpr std::int64_t kLargest = std::int64_t{1} << 20;
constexpr std::uint64_t kCells = std::uint64_t{1} << 25;
constexpr std::int64_t kNever = std::numeric_limits<std::int64_t>::min() / 2;
constexpr std::size_t kMostTexts = 8192;

auto byte_of(char c) -> std::size_t { return static_cast<unsigned char>(c); }

// How an alignment can come to a cell: with a pair of bytes, with a gap in the second or the first
// text, or by a start there.
enum class Step : std::uint8_t { pair, below, above, start };
// The best scores of the alignments that end in a cell, by the last column.
struct Cell {
    std::int64_t pair = kNever;
    std::int64_t below = kNever;  // a byte of the first text over a gap
    std::int64_t above = kNever;
};
struct Choice {
    std::int64_t score = kNever;
    Step step = Step::start;
};
struct Trace {
    Step pair = Step::start;  // the column before, if the last one is a pair
    Step below = Step::start;
    Step above = Step::start;
};
auto better(Choice a, Choice b) -> Choice { return b.score > a.score ? b : a; }

auto may_start(Ends ends, std::size_t i, std::size_t j) -> bool {
    return ends == Ends::local || (i == 0 && j == 0) || (ends == Ends::overlap && (i == 0 || j == 0));
}
auto best_of(const Cell& c, bool start) -> Choice {
    return better(better(better({.score = start ? 0 : kNever, .step = Step::start}, {.score = c.pair, .step = Step::pair}), {.score = c.below, .step = Step::below}), {.score = c.above, .step = Step::above});
}
struct Best {
    Choice choice;
    std::size_t i = 0;
    std::size_t j = 0;
};
// The table, row by row; keep(i, j, trace) is told the way to each cell. All bytes have scores.
template <typename Keep>
auto scan(std::string_view a, std::string_view b, const Scoring& scoring, Ends ends, Keep keep) -> Best {
    const std::int64_t further = scoring.gap(2).value_or(0) - scoring.gap(1).value_or(0);
    const std::int64_t open = scoring.gap(1).value_or(0);
    const auto longer = [&](const Cell& from, bool start, std::int64_t same, Step step) {
        // A new gap after anything, or one place more in the same gap.
        const Choice fresh = best_of(from, start);
        return better({.score = fresh.score - open, .step = fresh.step}, {.score = same - further, .step = step});
    };
    std::vector<Cell> row(b.size() + 1);
    Best best;
    for (std::size_t i = 0; i <= a.size(); ++i) {
        Cell diagonal;  // of the row before, one to the left
        Cell left;
        for (std::size_t j = 0; j <= b.size(); ++j) {
            Cell& here = row[j];
            const Cell up = here;
            Cell now;
            Trace trace;
            if (i > 0 && j > 0) {
                const Choice before = best_of(diagonal, may_start(ends, i - 1, j - 1));
                now.pair = before.score + scoring.pair(a.at(i - 1), b.at(j - 1)).value_or(0);
                trace.pair = before.step;
            }
            if (i > 0) {
                const Choice before = longer(up, may_start(ends, i - 1, j), up.below, Step::below);
                now.below = before.score;
                trace.below = before.step;
            }
            if (j > 0) {
                const Choice before = longer(left, may_start(ends, i, j - 1), left.above, Step::above);
                now.above = before.score;
                trace.above = before.step;
            }
            keep(trace);
            const bool end = ends == Ends::local || (i == a.size() && j == b.size()) || (ends == Ends::overlap && (i == a.size() || j == b.size()));
            const Choice last = best_of(now, may_start(ends, i, j));
            if (end && last.score > best.choice.score) {
                best = {.choice = last, .i = i, .j = j};
            }
            diagonal = up;
            left = now;
            here = now;
        }
    }
    return best;
}
auto cells(std::string_view a, std::string_view b) -> std::uint64_t {
    // More than 2^32 in one text is too much for every limit.
    constexpr std::uint64_t kLong = std::uint64_t{1} << 32;
    return a.size() >= kLong || b.size() >= kLong ? std::numeric_limits<std::uint64_t>::max() : (a.size() + 1) * (b.size() + 1);
}
auto check(std::string_view a, std::string_view b, const Scoring& scoring, std::uint64_t most) -> Result<void> {
    if (cells(a, b) > most) {
        return make_error<void>(MathError::overflow);
    }
    return scoring.knows(a) && scoring.knows(b) ? Result<void>{} : make_error<void>(MathError::domain_error);
}
auto align_checked(std::string_view a, std::string_view b, const Scoring& scoring, Ends ends) -> Alignment {
    std::vector<Trace> traces;
    traces.reserve(cells(a, b));
    const Best best = scan(a, b, scoring, ends, [&](Trace t) { traces.push_back(t); });
    Alignment out{.score = best.choice.score, .first_end = best.i, .second_end = best.j};
    std::size_t i = best.i;
    std::size_t j = best.j;
    for (Step step = best.choice.step; step != Step::start;) {
        const Trace t = traces.at(i * (b.size() + 1) + j);
        out.first.push_back(step == Step::above ? '-' : a.at(i - 1));
        out.second.push_back(step == Step::below ? '-' : b.at(j - 1));
        i -= step == Step::above ? 0 : 1;
        j -= step == Step::below ? 0 : 1;
        step = step == Step::pair ? t.pair : step == Step::below ? t.below : t.above;
    }
    out.first_begin = i;
    out.second_begin = j;
    std::ranges::reverse(out.first);
    std::ranges::reverse(out.second);
    return out;
}

}  // namespace

// ---- Scores ------------------------------------------------------------------------------------

auto Scoring::table(std::string_view letters, const std::vector<std::vector<std::int64_t>>& scores, std::int64_t gap_open, std::int64_t gap_extend) -> Result<Scoring> {
    if (gap_open < 0 || gap_extend < 0 || letters.size() > 255 || scores.size() != letters.size() || !std::ranges::all_of(scores, [&](const auto& row) { return row.size() == letters.size(); })) {
        return make_error<Scoring>(MathError::domain_error);
    }
    if (std::max(gap_open, gap_extend) > kLargest || std::ranges::any_of(scores | std::views::join, [](std::int64_t s) { return s > kLargest || s < -kLargest; })) {
        return make_error<Scoring>(MathError::overflow);
    }
    Scoring out;
    out.scores_ = scores;
    out.open_ = gap_open;
    out.extend_ = gap_extend;
    std::uint8_t place = 0;
    for (const char c : letters) {
        auto& at = out.place_[byte_of(c)];
        if (at || c == '-') {
            return make_error<Scoring>(MathError::domain_error);
        }
        at = place++;
    }
    for (std::size_t i = 0; i < scores.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (scores[i][j] != scores[j][i]) {
                return make_error<Scoring>(MathError::domain_error);
            }
        }
    }
    return out;
}
auto Scoring::simple(std::int64_t match, std::int64_t mismatch, std::int64_t gap_open, std::int64_t gap_extend) -> Result<Scoring> {
    std::string letters;
    for (int c = std::numeric_limits<char>::min(); c <= std::numeric_limits<char>::max(); ++c) {
        if (static_cast<char>(c) != '-') {
            letters.push_back(static_cast<char>(c));
        }
    }
    std::vector<std::vector<std::int64_t>> scores(letters.size(), std::vector<std::int64_t>(letters.size(), mismatch));
    for (std::size_t i = 0; i < scores.size(); ++i) {
        scores[i][i] = match;
    }
    return table(letters, scores, gap_open, gap_extend);
}
auto Scoring::pair(char a, char b) const -> Result<std::int64_t> {
    const auto x = place_[byte_of(a)];
    const auto y = place_[byte_of(b)];
    return x && y ? Result<std::int64_t>{scores_[*x][*y]} : make_error<std::int64_t>(MathError::domain_error);
}
auto Scoring::gap(std::uint64_t places) const -> Result<std::int64_t> {
    if (places >= std::uint64_t{1} << 40) {
        return make_error<std::int64_t>(MathError::overflow);
    }
    return places == 0 ? 0 : open_ + static_cast<std::int64_t>(places) * extend_;
}
auto Scoring::knows(std::string_view text) const -> bool {
    return std::ranges::all_of(text, [&](char c) { return place_[byte_of(c)].has_value(); });
}

// ---- Two texts ---------------------------------------------------------------------------------

auto align(std::string_view a, std::string_view b, const Scoring& scoring, Ends ends) -> Result<Alignment> {
    return check(a, b, scoring, kCells).transform([&] { return align_checked(a, b, scoring, ends); });
}
auto alignment_score(std::string_view a, std::string_view b, const Scoring& scoring, Ends ends) -> Result<std::int64_t> {
    // The shorter text gives the length of the row.
    return check(a, b, scoring, std::uint64_t{1} << 32).transform([&] {
        return a.size() < b.size() ? scan(b, a, scoring, ends, [](Trace) {}).choice.score : scan(a, b, scoring, ends, [](Trace) {}).choice.score;
    });
}
auto score_of_rows(std::string_view first, std::string_view second, const Scoring& scoring) -> Result<std::int64_t> {
    if (first.size() >= std::uint64_t{1} << 32) {
        return make_error<std::int64_t>(MathError::overflow);
    }
    if (first.size() != second.size()) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    const std::int64_t open = scoring.gap(1).value_or(0);
    const std::int64_t further = scoring.gap(2).value_or(0) - open;
    Result<std::int64_t> sum = 0;
    Step last = Step::pair;
    for (const auto [a, b] : std::views::zip(first, second)) {
        const Step step = a == '-' ? Step::above : b == '-' ? Step::below : Step::pair;
        const bool good = (a == '-' || scoring.pair(a, a)) && (b == '-' || scoring.pair(b, b)) && (a != '-' || b != '-');
        if (!good) {
            return make_error<std::int64_t>(MathError::domain_error);
        }
        const Result<std::int64_t> part = step == Step::pair ? scoring.pair(a, b) : Result<std::int64_t>{step == last ? -further : -open};
        sum = sum.and_then([&](std::int64_t s) { return part.transform([&](std::int64_t p) { return s + p; }); });
        last = step;
    }
    return sum;
}

// ---- Many texts --------------------------------------------------------------------------------

auto align_many(std::span<const std::string> texts, const Scoring& scoring) -> Result<std::vector<std::string>> {
    using Rows = std::vector<std::string>;
    if (texts.empty() || !std::ranges::all_of(texts, [&](const std::string& t) { return scoring.knows(t); })) {
        return make_error<Rows>(MathError::domain_error);
    }
    if (texts.size() > kMostTexts) {
        return make_error<Rows>(MathError::overflow);
    }
    std::uint64_t work = 0;
    std::vector<std::int64_t> sums(texts.size());
    for (std::size_t i = 0; i < texts.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            const std::uint64_t part = cells(texts[i], texts[j]);
            if (part > kCells - work) {
                return make_error<Rows>(MathError::overflow);
            }
            work += part;
            const std::int64_t score = scan(texts[i], texts[j], scoring, Ends::global, [](Trace) {}).choice.score;
            sums[i] += score;
            sums[j] += score;
        }
    }
    const auto centre = static_cast<std::size_t>(std::ranges::max_element(sums) - sums.begin());
    const std::string& middle = texts[centre];
    // Each text as what stands before each byte of the centre and at its end, and below the byte.
    struct Parts {
        std::vector<std::string> before;
        std::string below;
    };
    std::vector<Parts> parts;
    std::vector<std::size_t> room(middle.size() + 1);
    for (const std::string& text : texts) {
        // The centre with itself, without a gap, whatever the scores are.
        const Alignment both = &text == &middle ? Alignment{.first = middle, .second = middle} : align_checked(middle, text, scoring, Ends::global);
        Parts p{.before = std::vector<std::string>(1), .below = {}};
        for (const auto [m, t] : std::views::zip(both.first, both.second)) {
            if (m == '-') {
                p.before.back().push_back(t);
            } else {
                p.below.push_back(t);
                p.before.emplace_back();
            }
        }
        for (const auto& [r, s] : std::views::zip(room, p.before)) {
            r = std::max(r, s.size());
        }
        parts.push_back(std::move(p));
    }
    Rows out;
    for (const Parts& p : parts) {
        std::string row;
        for (std::size_t i = 0; i < room.size(); ++i) {
            row += p.before[i];
            row.append(room[i] - p.before[i].size(), '-');
            if (i < p.below.size()) {
                row.push_back(p.below[i]);
            }
        }
        out.push_back(std::move(row));
    }
    return out;
}
auto consensus(std::span<const std::string> rows) -> Result<std::string> {
    if (rows.empty() || !std::ranges::all_of(rows, [&](const std::string& r) { return r.size() == rows.front().size(); })) {
        return make_error<std::string>(MathError::domain_error);
    }
    std::string out;
    for (std::size_t i = 0; i < rows.front().size(); ++i) {
        std::map<std::size_t, std::uint64_t> count;
        for (const std::string& r : rows) {
            ++count[byte_of(r[i])];
        }
        // Twice the number, and one more for a letter: it wins against as many gaps.
        const auto weight = [](const auto& entry) { return 2 * entry.second + (entry.first == byte_of('-') ? 0 : 1); };
        out.push_back(static_cast<char>(std::ranges::max_element(count, {}, weight)->first));
    }
    return out;
}

}  // namespace nimblecas::alignment
