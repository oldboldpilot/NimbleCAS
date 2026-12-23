// Fuzz tests for nimblecas.sequence_alignment (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Against the recursion that tries gaps of every length, over an alphabet of three letters.

import std;
import nimblecas.core;
import nimblecas.sequence_alignment;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::alignment;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Texts = std::vector<std::string>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
constexpr std::string_view kLetters = "abc";
auto text_of(const Numbers& raw) -> std::string {
    std::string out;
    std::ranges::for_each(raw, [&](i64 x) { out.push_back(kLetters.at(static_cast<std::size_t>(x))); });
    return out;
}
// Six scores of pairs and two costs.
auto scoring_of(const Numbers& s) -> Scoring {
    return *Scoring::table(kLetters, {{s.at(0), s.at(1), s.at(2)}, {s.at(1), s.at(3), s.at(4)}, {s.at(2), s.at(4), s.at(5)}}, std::abs(s.at(6)), std::abs(s.at(7)));
}
auto plain(const std::string& row) -> std::string {
    std::string out = row;
    std::erase(out, '-');
    return out;
}
// The largest score: each cell from every gap that can end there.
auto by_all_gaps(const std::string& a, const std::string& b, const Scoring& s, Ends ends) -> i64 {
    std::map<std::pair<std::size_t, std::size_t>, i64> table;
    std::optional<i64> best;
    for (std::size_t i = 0; i <= a.size(); ++i) {
        for (std::size_t j = 0; j <= b.size(); ++j) {
            std::vector<i64> ways;
            if ((i == 0 && j == 0) || ends == Ends::local || (ends == Ends::overlap && (i == 0 || j == 0))) {
                ways.push_back(0);
            }
            if (i > 0 && j > 0) {
                ways.push_back(table.at({i - 1, j - 1}) + *s.pair(a.at(i - 1), b.at(j - 1)));
            }
            for (std::size_t k = 1; k <= i; ++k) {
                ways.push_back(table.at({i - k, j}) - *s.gap(k));
            }
            for (std::size_t k = 1; k <= j; ++k) {
                ways.push_back(table.at({i, j - k}) - *s.gap(k));
            }
            const i64 here = std::ranges::max(ways);
            table.emplace(std::pair{i, j}, here);
            if ((i == a.size() && j == b.size()) || ends == Ends::local || (ends == Ends::overlap && (i == a.size() || j == b.size()))) {
                best = std::max(best.value_or(here), here);
            }
        }
    }
    return *best;
}
auto two(const Numbers& ra, const Numbers& rb, const Numbers& rs, i64 kind) -> fuzz::Verdict {
    const std::string a = text_of(ra);
    const std::string b = text_of(rb);
    const Scoring s = scoring_of(rs);
    const auto ends = static_cast<Ends>(kind);
    const auto got = align(a, b, s, ends);
    const i64 want = by_all_gaps(a, b, s, ends);
    if (got->score != want || alignment_score(a, b, s, ends) != want || alignment_score(b, a, s, ends) != want) {
        return std::format("score {}, not {}", got->score, want);
    }
    if (score_of_rows(got->first, got->second, s) != want) {
        return "the rows have another score";
    }
    if (got->first_begin > got->first_end || got->second_begin > got->second_end || plain(got->first) != a.substr(got->first_begin, got->first_end - got->first_begin) || plain(got->second) != b.substr(got->second_begin, got->second_end - got->second_begin)) {
        return "the rows are not the texts";
    }
    switch (ends) {
        case Ends::global: return holds(got->first_begin == 0 && got->second_begin == 0 && got->first_end == a.size() && got->second_end == b.size(), "not all");
        case Ends::overlap: return holds((got->first_begin == 0 || got->second_begin == 0) && (got->first_end == a.size() || got->second_end == b.size()), "not an overlap");
        default: return holds(want >= 0, "negative");
    }
}
auto rows_score(const Numbers& ra, const Numbers& rb, const Numbers& rs) -> fuzz::Verdict {
    const auto letter = [](i64 x) { return "abc-?"[static_cast<std::size_t>(x)]; };
    std::string a;
    std::string b;
    std::ranges::for_each(ra, [&](i64 x) { a.push_back(letter(x)); });
    std::ranges::for_each(rb, [&](i64 x) { b.push_back(letter(x)); });
    const Scoring s = scoring_of(rs);
    bool good = a.size() == b.size() && !a.contains('?') && !b.contains('?');
    i64 sum = 0;
    if (good) {
        for (const auto [x, y] : std::views::zip(a, b)) {
            good = good && (x != '-' || y != '-');
            sum += x != '-' && y != '-' ? *s.pair(x, y) : 0;
        }
        for (const std::string& row : {a, b}) {
            for (std::size_t i = 0; i < row.size(); ++i) {
                const std::size_t end = std::min(row.find_first_not_of('-', i), row.size());
                if (end > i) {
                    sum -= *s.gap(end - i);
                    i = end;
                }
            }
        }
    }
    const auto got = score_of_rows(a, b, s);
    return holds(good ? got == sum : !got, "score_of_rows");
}
auto many(const std::vector<Numbers>& raw, const Numbers& rs) -> fuzz::Verdict {
    Texts texts;
    std::ranges::for_each(raw, [&](const Numbers& r) { texts.push_back(text_of(r)); });
    const Scoring s = scoring_of(rs);
    const auto rows = align_many(texts, s);
    if (texts.empty()) {
        return holds(!rows && !consensus(texts), "no text");
    }
    std::vector<i64> sums;
    for (std::size_t i = 0; i < texts.size(); ++i) {
        i64 sum = 0;
        for (std::size_t j = 0; j < texts.size(); ++j) {
            sum += i == j ? 0 : by_all_gaps(texts[i], texts[j], s, Ends::global);
        }
        sums.push_back(sum);
    }
    const auto centre = static_cast<std::size_t>(std::ranges::max_element(sums) - sums.begin());
    if (rows->size() != texts.size()) {
        return "how many";
    }
    for (std::size_t i = 0; i < texts.size(); ++i) {
        const std::string& row = rows->at(i);
        if (plain(row) != texts[i] || row.size() != rows->front().size()) {
            return "a row";
        }
        // With the centre, without the columns of two gaps, it is one of the best.
        std::string x;
        std::string y;
        for (const auto [p, q] : std::views::zip(rows->at(centre), row)) {
            if (p != '-' || q != '-') {
                x.push_back(p);
                y.push_back(q);
            }
        }
        if (i != centre && score_of_rows(x, y, s) != by_all_gaps(texts[centre], texts[i], s, Ends::global)) {
            return "not the best with the centre";
        }
    }
    const auto common = consensus(*rows);
    for (std::size_t c = 0; c < rows->front().size(); ++c) {
        const auto count = [&](char x) { return std::ranges::count(*rows, x, [&](const std::string& r) { return r.at(c); }); };
        if (count('-') == std::ssize(*rows)) {
            return "a column of gaps";
        }
        const char got = common->at(c);
        for (const char x : std::string_view{"-abc"}) {
            // Nothing is more frequent; of as many the first letter, and a gap last.
            if (count(x) > count(got) || (count(x) == count(got) && x != got && (got == '-' || (x != '-' && x < got)))) {
                return "consensus";
            }
        }
    }
    return holds(common->size() == rows->front().size(), "length");
}
auto tables(const std::string& letters, const Numbers& raw, i64 open, i64 extend, const std::string& text) -> fuzz::Verdict {
    const std::size_t n = letters.size();
    std::vector<Numbers> scores(n, Numbers(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            scores[i][j] = raw.at((i * j + i + j) % raw.size());
        }
    }
    const auto got = Scoring::table(letters, scores, open, extend);
    const i64 most = i64{1} << 20;
    const bool good = open >= 0 && extend >= 0 && std::set<char>(letters.begin(), letters.end()).size() == n && !letters.contains('-');
    const bool small = open <= most && extend <= most && std::ranges::all_of(scores | std::views::join, [&](i64 x) { return x >= -most && x <= most; });
    if (got.has_value() != (good && small)) {
        return "which tables";
    }
    if (!got) {
        return holds(!good || got.transform([](const Scoring&) { return 0; }) == std::unexpected(MathError::overflow), "the error");
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (got->pair(letters[i], letters[j]) != scores[i][j]) {
                return "pair";
            }
        }
    }
    const bool known = std::ranges::all_of(text, [&](char c) { return letters.contains(c); });
    if (n > 1) {
        ++scores[0][1];
        if (Scoring::table(letters, scores, open, extend)) {
            return "not symmetric";
        }
    }
    return holds(got->knows(text) == known && align(text, letters, *got).has_value() == known && alignment_score(letters, text, *got).has_value() == known && align_many(Texts{letters, text}, *got).has_value() == known && got->gap(3) == open + 3 * extend, "knows");
}
auto simple(i64 match, i64 mismatch, i64 open, i64 extend, i64 places, i64 x, i64 y) -> fuzz::Verdict {
    const auto got = Scoring::simple(match, mismatch, open, extend);
    const i64 most = i64{1} << 20;
    const auto small = [&](i64 v) { return v >= -most && v <= most; };
    if (got.has_value() != (small(match) && small(mismatch) && open >= 0 && extend >= 0 && small(open) && small(extend))) {
        return "which";
    }
    if (!got) {
        return fuzz::pass();
    }
    const char a = static_cast<char>(x);
    const char b = static_cast<char>(y);
    const bool known = a != '-' && b != '-';
    const auto pair = got->pair(a, b);
    const auto n = static_cast<std::uint64_t>(places);
    const auto gap = got->gap(n);
    return holds(pair.has_value() == known && (!known || *pair == (a == b ? match : mismatch)) && gap.has_value() == (n < std::uint64_t{1} << 40) && (!gap || *gap == (n == 0 ? 0 : open + places * extend)), "simple");
}

}  // namespace

auto main() -> int {
    const auto text = fuzz::vectors_of(fuzz::integers(0, 2), 0, 9);
    const auto scores = fuzz::vectors_of(fuzz::integers(-6, 6), 8, 8);
    const auto any = fuzz::mixed(fuzz::integers(-9, 9), fuzz::mixed(fuzz::integers(-(i64{1} << 20) - 1, (i64{1} << 20) + 1), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.3), 0.2);
    const auto cost = fuzz::mixed(fuzz::integers(0, 9), any, 0.1);
    return fuzz::Suite("fuzz: nimblecas.sequence_alignment", 500)
        .function("align", two, text, text, scores, fuzz::integers(0, 2))
        .function("alignment_score", two, text, text, scores, fuzz::integers(0, 2))
        .function("score_of_rows", rows_score, fuzz::vectors_of(fuzz::mixed(fuzz::integers(0, 3), fuzz::integers(0, 4), 0.1), 0, 3), fuzz::vectors_of(fuzz::mixed(fuzz::integers(0, 3), fuzz::integers(0, 4), 0.1), 0, 3), scores)
        .function("align_many", many, fuzz::vectors_of(fuzz::vectors_of(fuzz::integers(0, 2), 0, 6), 0, 6), scores)
        .function("consensus", many, fuzz::vectors_of(fuzz::vectors_of(fuzz::integers(0, 2), 0, 3), 0, 9), scores)
        .law("Scoring_table", tables, fuzz::any_string(4), fuzz::vectors_of(fuzz::mixed(fuzz::integers(-9, 9), any, 0.05), 1, 9), cost, cost, fuzz::any_string(3))
        .law("Scoring_simple", simple, any, any, cost, cost, any, fuzz::integers(0, 255), fuzz::integers(0, 255))
        .run();
}
