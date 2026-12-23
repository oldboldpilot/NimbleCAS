// Error-correcting codes over small fields.
// @author Olumuyiwa Oluwasanmi

module nimblecas.coding_theory;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigcombinatorics;
import nimblecas.table_field;

namespace nimblecas::codes {

namespace {

constexpr std::size_t kMostLength = 4096;
constexpr std::size_t kMostEntries = std::size_t{1} << 20;    // of a list of words that is given
constexpr std::size_t kMostSymbols = std::size_t{1} << 28;    // of a list of words that is walked through
constexpr std::size_t kMostSyndromes = std::size_t{1} << 24;  // times the lightest errors

auto big(std::uint64_t x) -> BigInt { return BigInt::from_u64(x); }

// b^e, or nothing above the bound.
auto small_power(std::uint64_t b, std::size_t e, std::uint64_t bound) -> std::optional<std::uint64_t> {
    std::uint64_t out = 1;
    for (; e > 0; --e) {
        if (out > bound / b) {
            return std::nullopt;
        }
        out *= b;
    }
    return out;
}

// word += c * other, from the place `from` on.
auto add_multiple(const gf::TableField& f, Word& word, std::uint32_t c, std::span<const std::uint32_t> other) -> void {
    if (c != 0) {
        for (auto&& [x, y] : std::views::zip(word, other)) {
            if (y != 0) {
                x = f.add(x, f.multiply(c, y));
            }
        }
    }
}
auto inner_product(const gf::TableField& f, std::span<const std::uint32_t> a, std::span<const std::uint32_t> b) -> std::uint32_t {
    std::uint32_t sum = 0;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        sum = f.add(sum, f.multiply(x, y));
    }
    return sum;
}
// Reduced echelon form without rows of 0.
auto reduced(const gf::TableField& f, std::size_t length, std::vector<Word> rows) -> std::vector<Word> {
    std::size_t rank = 0;
    for (std::size_t column = 0; column < length && rank < rows.size(); ++column) {
        const auto below = std::span(rows).subspan(rank);
        const auto pivot = std::ranges::find_if(below, [&](const Word& r) { return r.at(column) != 0; });
        if (pivot == below.end()) {
            continue;
        }
        std::swap(*pivot, below.front());
        const Word unit = [&] {
            Word r(length);
            add_multiple(f, r, *f.inverse(below.front().at(column)), below.front());
            return r;
        }();
        rows.at(rank) = unit;
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (i != rank) {
                add_multiple(f, rows[i], f.negate(rows[i].at(column)), unit);
            }
        }
        ++rank;
    }
    rows.resize(rank);
    return rows;
}

// The weights of all words that the rows span.
auto list_weights(const gf::TableField& f, std::size_t length, const std::vector<Word>& rows) -> std::vector<BigInt> {
    std::vector<std::uint64_t> count(length + 1);
    Word word(length);
    Word digits(rows.size());
    while (true) {
        ++count.at(static_cast<std::size_t>(std::ranges::count_if(word, [](std::uint32_t x) { return x != 0; })));
        // The next message: one digit changes by a known amount, the ones before it go back to 0.
        std::size_t i = 0;
        for (; i < digits.size() && digits[i] + 1 == f.order(); ++i) {
            add_multiple(f, word, f.negate(digits[i]), rows[i]);
            digits[i] = 0;
        }
        if (i == digits.size()) {
            break;
        }
        add_multiple(f, word, f.subtract(digits[i] + 1, digits[i]), rows[i]);
        ++digits[i];
    }
    return count | std::views::transform(big) | std::ranges::to<std::vector<BigInt>>();
}

}  // namespace

auto hamming_distance(std::span<const std::uint32_t> a, std::span<const std::uint32_t> b) -> Result<std::size_t> {
    return a.size() != b.size() ? make_error<std::size_t>(MathError::domain_error)
                                : static_cast<std::size_t>(std::ranges::count_if(std::views::zip(a, b), [](const auto& t) { return std::get<0>(t) != std::get<1>(t); }));
}

// ---- Linear codes ------------------------------------------------------------------------------

LinearCode::LinearCode(gf::TableField field, std::size_t length, std::vector<Word> rows) : field_(std::move(field)), length_(length), rows_(std::move(rows)) {
    for (const Word& row : rows_) {
        leading_.push_back(static_cast<std::size_t>(std::ranges::find(row, 1U) - row.begin()));
    }
}
auto LinearCode::fits(std::span<const std::uint32_t> word, std::size_t length) const -> bool {
    return word.size() == length && std::ranges::all_of(word, [&](std::uint32_t x) { return x < field_.order(); });
}
auto LinearCode::make(gf::TableField field, std::size_t length, std::vector<Word> spanning) -> Result<LinearCode> {
    if (length > kMostLength || spanning.size() > kMostEntries / std::max<std::size_t>(length, 1)) {
        return make_error<LinearCode>(MathError::overflow);
    }
    LinearCode empty(std::move(field), length, {});
    if (length == 0 || !std::ranges::all_of(spanning, [&](const Word& w) { return empty.fits(w, length); })) {
        return make_error<LinearCode>(MathError::domain_error);
    }
    auto rows = reduced(empty.field_, length, std::move(spanning));
    return LinearCode(std::move(empty.field_), length, std::move(rows));
}
auto LinearCode::dual() const -> LinearCode {
    // The basis is reduced from the right: each row has its 1 at a last place, where the others are 0.
    // Each other place then begins a word of the dual, and these words are in reduced form.
    auto turned = rows_;
    std::ranges::for_each(turned, [](Word& row) { std::ranges::reverse(row); });
    turned = reduced(field_, length_, std::move(turned));
    std::map<std::size_t, Word> ending;
    for (Word& row : turned) {
        const auto first = static_cast<std::size_t>(std::ranges::find(row, 1U) - row.begin());
        std::ranges::reverse(row);
        ending.emplace(length_ - 1 - first, std::move(row));
    }
    std::vector<Word> rows;
    for (std::size_t column = 0; column < length_; ++column) {
        if (!ending.contains(column)) {
            Word row(length_);
            row[column] = 1;
            for (const auto& [place, r] : ending) {
                row.at(place) = field_.negate(r.at(column));
            }
            rows.push_back(std::move(row));
        }
    }
    return {field_, length_, std::move(rows)};
}
auto LinearCode::encode(std::span<const std::uint32_t> message) const -> Result<Word> {
    if (!fits(message, dimension())) {
        return make_error<Word>(MathError::domain_error);
    }
    Word out(length_);
    for (const auto& [c, row] : std::views::zip(message, rows_)) {
        add_multiple(field_, out, c, row);
    }
    return out;
}
auto LinearCode::message_of(std::span<const std::uint32_t> codeword) const -> Result<Word> {
    if (!fits(codeword, length_)) {
        return make_error<Word>(MathError::domain_error);
    }
    const Word message = leading_ | std::views::transform([&](std::size_t place) { return codeword[place]; }) | std::ranges::to<Word>();
    return encode(message).and_then([&](const Word& w) { return std::ranges::equal(w, codeword) ? Result<Word>{message} : make_error<Word>(MathError::domain_error); });
}
auto LinearCode::contains(std::span<const std::uint32_t> word) const -> Result<bool> {
    return fits(word, length_) ? Result<bool>{message_of(word).has_value()} : make_error<bool>(MathError::domain_error);
}
auto LinearCode::weight_distribution() const -> Result<std::vector<BigInt>> {
    using Weights = std::vector<BigInt>;
    if (small_power(field_.order(), dimension(), kMostSymbols / length_)) {
        return list_weights(field_, length_, rows_);
    }
    if (!small_power(field_.order(), length_ - dimension(), kMostSymbols / length_)) {
        return make_error<Weights>(MathError::overflow);
    }
    return dual_weights(field_.order(), list_weights(field_, length_, dual().rows_));
}
auto LinearCode::minimum_distance() const -> Result<std::size_t> {
    if (rows_.empty()) {
        return make_error<std::size_t>(MathError::undefined_value);
    }
    return weight_distribution().transform([](const std::vector<BigInt>& weights) {
        const auto nonzero = weights | std::views::drop(1);
        return static_cast<std::size_t>(std::ranges::find_if(nonzero, [](const BigInt& a) { return !a.is_zero(); }) - nonzero.begin()) + 1;
    });
}
auto LinearCode::extended() const -> Result<LinearCode> {
    auto rows = rows_;
    for (Word& row : rows) {
        row.push_back(field_.negate(std::ranges::fold_left(row, 0U, [&](std::uint32_t a, std::uint32_t b) { return field_.add(a, b); })));
    }
    return make(field_, length_ + 1, std::move(rows));
}
auto LinearCode::punctured(std::size_t i) const -> Result<LinearCode> {
    if (i >= length_) {
        return make_error<LinearCode>(MathError::domain_error);
    }
    auto rows = rows_;
    std::ranges::for_each(rows, [&](Word& row) { row.erase(row.begin() + static_cast<std::ptrdiff_t>(i)); });
    return make(field_, length_ - 1, std::move(rows));
}
auto LinearCode::shortened(std::size_t i) const -> Result<LinearCode> {
    // The dual of the punctured dual.
    return dual().punctured(i).transform([](const LinearCode& code) { return code.dual(); });
}

// ---- Decoding by syndromes ---------------------------------------------------------------------

auto SyndromeDecoder::make(const LinearCode& code) -> Result<SyndromeDecoder> {
    const auto& f = code.field();
    const auto count = small_power(f.order(), code.length() - code.dimension(), kMostSyndromes / (code.length() * f.order()));
    if (!count) {
        return make_error<SyndromeDecoder>(MathError::overflow);
    }
    SyndromeDecoder out(code.dual());
    const auto& checks = out.checks_.generator();
    // The syndromes of the errors with one symbol 1, as lists of digits.
    std::vector<Word> columns;
    for (std::size_t place = 0; place < code.length(); ++place) {
        columns.push_back(checks | std::views::transform([&](const Word& row) { return row.at(place); }) | std::ranges::to<Word>());
    }
    const auto number = [&](const Word& digits) { return static_cast<std::size_t>(std::ranges::fold_left(digits, std::uint64_t{0}, [&](std::uint64_t sum, std::uint32_t c) { return sum * f.order() + c; })); };
    // Errors by weight: one more symbol at a time leads to every syndrome on a shortest way.
    out.last_error_.resize(static_cast<std::size_t>(*count));
    out.last_error_.front() = {.symbol = 1, .place = 0};
    std::vector<Word> reached{Word(checks.size())};
    for (std::size_t weight = 1; !reached.empty(); ++weight) {
        std::vector<Word> next;
        Word to;
        for (const Word& from : reached) {
            for (std::size_t place = 0; place < columns.size(); ++place) {
                for (std::uint32_t symbol = 1; symbol < f.order(); ++symbol) {
                    to = from;
                    add_multiple(f, to, symbol, columns[place]);
                    Step& step = out.last_error_.at(number(to));
                    if (step.symbol == 0) {
                        step = {.symbol = symbol, .place = static_cast<std::uint32_t>(place)};
                        next.push_back(to);
                    }
                }
            }
        }
        out.radius_ = next.empty() ? out.radius_ : weight;
        reached = std::move(next);
    }
    return out;
}

auto SyndromeDecoder::decode(std::span<const std::uint32_t> word) const -> Result<Decoded> {
    const auto& f = checks_.field();
    if (word.size() != checks_.length() || !std::ranges::all_of(word, [&](std::uint32_t x) { return x < f.order(); })) {
        return make_error<Decoded>(MathError::domain_error);
    }
    Decoded out{.codeword = Word(word.begin(), word.end()), .errors = {}};
    while (true) {
        std::uint64_t syndrome = 0;
        for (const Word& row : checks_.generator()) {
            syndrome = syndrome * f.order() + inner_product(f, row, out.codeword);
        }
        if (syndrome == 0) {
            std::ranges::sort(out.errors);
            return out;
        }
        const auto [symbol, place] = last_error_.at(static_cast<std::size_t>(syndrome));
        out.codeword.at(place) = f.subtract(out.codeword.at(place), symbol);
        out.errors.push_back(place);
    }
}

// ---- Families ----------------------------------------------------------------------------------

auto hamming_code(std::uint64_t q, std::size_t r) -> Result<LinearCode> {
    return gf::TableField::make(q).and_then([&](const gf::TableField& f) {
        if (r < 2) {
            return make_error<LinearCode>(MathError::domain_error);
        }
        const auto count = small_power(q, r, kMostEntries);
        if (!count) {
            return make_error<LinearCode>(MathError::overflow);
        }
        // The columns of the checks are all words whose first symbol other than 0 is 1.
        const auto length = static_cast<std::size_t>((*count - 1) / (q - 1));
        std::vector<Word> checks(r);
        for (std::uint64_t i = 1; i < *count; ++i) {
            std::uint64_t top = i;
            while (top >= q) {
                top /= q;
            }
            if (top == 1) {
                std::uint64_t rest = i;
                for (Word& row : checks) {
                    row.push_back(static_cast<std::uint32_t>(rest % q));
                    rest /= q;
                }
            }
        }
        return LinearCode::make(f, length, std::move(checks)).transform([](const LinearCode& c) { return c.dual(); });
    });
}
auto golay_code_binary() -> Result<LinearCode> {
    return BchCode::make(2, 23, 5).and_then([](const BchCode& c) { return c.linear_code(); });
}
auto golay_code_ternary() -> Result<LinearCode> {
    return BchCode::make(3, 11, 4, 3).and_then([](const BchCode& c) { return c.linear_code(); });
}
auto reed_muller_code(std::size_t r, std::size_t m) -> Result<LinearCode> {
    if (m > 12) {
        return make_error<LinearCode>(MathError::overflow);
    }
    if (r > m || m == 0) {
        return make_error<LinearCode>(MathError::domain_error);
    }
    const std::uint32_t length = 1U << m;
    std::vector<Word> rows;
    for (std::uint32_t monomial = 0; monomial < length; ++monomial) {
        if (static_cast<std::size_t>(std::popcount(monomial)) <= r) {
            if (rows.size() >= kMostEntries / length) {
                return make_error<LinearCode>(MathError::overflow);
            }
            rows.push_back(std::views::iota(0U, length) | std::views::transform([&](std::uint32_t x) { return (x & monomial) == monomial ? 1U : 0U; }) | std::ranges::to<Word>());
        }
    }
    return gf::TableField::make(2).and_then([&](const gf::TableField& f) { return LinearCode::make(f, length, std::move(rows)); });
}

// ---- Cyclic codes ------------------------------------------------------------------------------

auto cyclotomic_cosets(std::uint64_t q, std::size_t n) -> Result<std::vector<std::vector<std::size_t>>> {
    using Cosets = std::vector<std::vector<std::size_t>>;
    if (n > kMostLength) {
        return make_error<Cosets>(MathError::overflow);
    }
    if (n == 0 || q < 2 || std::gcd(q, static_cast<std::uint64_t>(n)) != 1) {
        return make_error<Cosets>(MathError::domain_error);
    }
    Cosets out;
    std::vector<bool> seen(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (!seen[i]) {
            out.emplace_back();
            for (std::size_t j = i; !seen[j]; j = static_cast<std::size_t>(j * (q % n) % n)) {
                seen[j] = true;
                out.back().push_back(j);
            }
        }
    }
    return out;
}

auto BchCode::make(std::uint64_t q, std::size_t n, std::size_t designed_distance, std::size_t first) -> Result<BchCode> {
    return gf::TableField::make(q).and_then([&](const gf::TableField& f) {
        return cyclotomic_cosets(q, n).and_then([&](const std::vector<std::vector<std::size_t>>& cosets) {
            if (designed_distance < 2 || designed_distance > n) {
                return make_error<BchCode>(MathError::domain_error);
            }
            // The coset of 1 is as long as the degree of the least field with an element of order n.
            const std::size_t degree = cosets.at(1).size();
            const auto order = small_power(q, degree, 65536);
            if (!order) {
                return make_error<BchCode>(MathError::overflow);
            }
            return gf::TableField::make(*order).and_then([&](const gf::TableField& large) {
                return large.embedding_of(f).transform([&](const Word& into) {
                    BchCode out(f, large);
                    out.into_ = into;
                    out.length_ = n;
                    out.distance_ = designed_distance;
                    out.first_ = first % n;
                    Word g{1};
                    for (const auto& coset : cosets) {
                        const bool wanted = std::ranges::any_of(coset, [&](std::size_t i) { return (i + n - out.first_) % n < designed_distance - 1; });
                        for (const std::size_t i : wanted ? coset : std::vector<std::size_t>{}) {
                            // g times x - a^i
                            Word longer(g.size() + 1);
                            std::ranges::copy(g, longer.begin() + 1);
                            add_multiple(large, longer, large.negate(out.root(i)), g);
                            g = std::move(longer);
                        }
                    }
                    for (const std::uint32_t c : g) {
                        out.generator_.push_back(static_cast<std::uint32_t>(std::ranges::find(into, c) - into.begin()));
                    }
                    return out;
                });
            });
        });
    });
}

auto BchCode::root(std::uint64_t i) const -> std::uint32_t { return large_.exponential(static_cast<std::int64_t>(i % length_ * ((large_.order() - 1) / length_))); }

auto BchCode::syndromes(std::span<const std::uint32_t> word) const -> Word {
    Word out;
    for (std::size_t j = 0; j + 1 < distance_; ++j) {
        const std::uint32_t x = root(first_ + j);
        out.push_back(std::ranges::fold_right(word, 0U, [&](std::uint32_t c, std::uint32_t sum) { return large_.add(large_.multiply(sum, x), into_.at(c)); }));
    }
    return out;
}

auto BchCode::encode(std::span<const std::uint32_t> message) const -> Result<Word> {
    if (message.size() != dimension() || !std::ranges::all_of(message, [&](std::uint32_t x) { return x < field_.order(); })) {
        return make_error<Word>(MathError::domain_error);
    }
    // The remainder of x^(n-k) message is taken away.
    const std::size_t checks = length_ - message.size();
    Word out(checks);
    out.append_range(message);
    Word rest = out;
    for (std::size_t top = length_; top > checks; --top) {
        const std::uint32_t c = field_.negate(rest.back());
        const auto part = std::span(rest).subspan(rest.size() - generator_.size());
        for (auto&& [x, g] : std::views::zip(part, generator_)) {
            x = field_.add(x, field_.multiply(c, g));
        }
        rest.pop_back();
    }
    std::ranges::transform(rest, out.begin(), [&](std::uint32_t x) { return field_.negate(x); });
    return out;
}

auto BchCode::decode(std::span<const std::uint32_t> word, std::span<const std::size_t> erased) const -> Result<Decoded> {
    const std::set<std::size_t> gone(erased.begin(), erased.end());
    if (word.size() != length_ || !std::ranges::all_of(word, [&](std::uint32_t x) { return x < field_.order(); }) || gone.size() != erased.size() || (!gone.empty() && *gone.rbegin() >= length_)) {
        return make_error<Decoded>(MathError::domain_error);
    }
    if (gone.size() >= distance_) {
        return make_error<Decoded>(MathError::undefined_value);
    }
    const Word s = syndromes(word);
    // The locator has the roots a^-i for the places i of the errors; it starts with the erased ones,
    // and the shortest recurrence for the syndromes that it divides is found step by step.
    Word locator{1};
    for (const std::size_t place : gone) {
        Word longer = locator;
        longer.push_back(0);
        for (std::size_t i = 0; i < locator.size(); ++i) {
            longer.at(i + 1) = large_.subtract(longer.at(i + 1), large_.multiply(locator[i], root(place)));
        }
        locator = std::move(longer);
    }
    Word before = locator;
    std::size_t length = gone.size();
    for (std::size_t step = gone.size(); step < s.size(); ++step) {
        before.insert(before.begin(), 0);
        std::uint32_t defect = 0;
        for (std::size_t i = 0; i < std::min(locator.size(), step + 1); ++i) {
            defect = large_.add(defect, large_.multiply(locator[i], s.at(step - i)));
        }
        if (defect == 0) {
            continue;
        }
        const Word old = locator;
        locator.resize(std::max(locator.size(), before.size()));
        add_multiple(large_, locator, large_.negate(defect), before);
        if (2 * length <= step + gone.size()) {
            length = step + 1 + gone.size() - length;
            before.assign(old.size(), 0);
            add_multiple(large_, before, *large_.inverse(defect), old);
        }
    }
    while (locator.back() == 0) {
        locator.pop_back();
    }
    // The errors from the product of locator and syndromes, taken modulo x^(d-1).
    Word evaluator(s.size());
    for (std::size_t i = 0; i < std::min(locator.size(), s.size()); ++i) {
        for (std::size_t j = i; j < s.size(); ++j) {
            evaluator[j] = large_.add(evaluator[j], large_.multiply(locator[i], s.at(j - i)));
        }
    }
    const auto value_at = [&](const Word& f, std::uint32_t x) { return std::ranges::fold_right(f, 0U, [&](std::uint32_t c, std::uint32_t sum) { return large_.add(large_.multiply(sum, x), c); }); };
    Word derivative;
    for (std::size_t i = 1; i < locator.size(); ++i) {
        derivative.push_back(large_.multiply(locator[i], static_cast<std::uint32_t>(i % large_.characteristic())));
    }
    Decoded out{.codeword = Word(word.begin(), word.end()), .errors = {}};
    for (std::size_t place = 0; place < length_; ++place) {
        const std::uint32_t x = root(length_ - place);
        const std::uint32_t slope = value_at(derivative, x);
        if (value_at(locator, x) != 0 || slope == 0) {
            continue;
        }
        // The error is -a^(i (1 - first)) evaluator / derivative.
        const std::uint32_t scale = root((length_ + 1 - first_) % length_ * place);
        const std::uint32_t error = large_.negate(large_.multiply(scale, large_.multiply(value_at(evaluator, x), *large_.inverse(slope))));
        const auto symbol = static_cast<std::uint32_t>(std::ranges::find(into_, error) - into_.begin());
        if (symbol == field_.order()) {
            return make_error<Decoded>(MathError::undefined_value);
        }
        if (symbol != 0) {
            out.codeword[place] = field_.subtract(out.codeword[place], symbol);
            out.errors.push_back(place);
        }
    }
    const auto unknown = static_cast<std::size_t>(std::ranges::count_if(out.errors, [&](std::size_t i) { return !gone.contains(i); }));
    const bool found = 2 * unknown + gone.size() < distance_ && std::ranges::all_of(syndromes(out.codeword), [](std::uint32_t x) { return x == 0; });
    return found ? Result<Decoded>{std::move(out)} : make_error<Decoded>(MathError::undefined_value);
}

auto BchCode::linear_code() const -> Result<LinearCode> {
    std::vector<Word> rows;
    if (dimension() > kMostEntries / length_) {
        return make_error<LinearCode>(MathError::overflow);
    }
    for (std::size_t shift = 0; shift < dimension(); ++shift) {
        Word row(length_);
        std::ranges::copy(generator_, row.begin() + static_cast<std::ptrdiff_t>(shift));
        rows.push_back(std::move(row));
    }
    return LinearCode::make(field_, length_, std::move(rows));
}
auto reed_solomon_code(std::uint64_t q, std::size_t k) -> Result<BchCode> {
    return k == 0 || q < 3 || k >= q - 1 ? make_error<BchCode>(MathError::domain_error)
                                         : BchCode::make(q, static_cast<std::size_t>(q - 1), static_cast<std::size_t>(q - k));
}

// ---- Weights and bounds ------------------------------------------------------------------------

namespace {

auto check(std::uint64_t q, std::size_t n) -> Result<std::int64_t> {
    if (q < 2) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    return n > 4096 ? make_error<std::int64_t>(MathError::overflow) : Result<std::int64_t>{static_cast<std::int64_t>(n)};
}
auto check(std::uint64_t q, std::size_t n, std::size_t d) -> Result<std::int64_t> {
    return check(q, n).and_then([&](std::int64_t m) { return d == 0 || d > n ? make_error<std::int64_t>(MathError::domain_error) : Result<std::int64_t>{m}; });
}

}  // namespace

auto krawtchouk(std::uint64_t q, std::size_t n, std::size_t j, std::size_t i) -> Result<BigInt> {
    return check(q, n).and_then([&](std::int64_t) -> Result<BigInt> {
        if (std::max(i, j) > n) {
            return make_error<BigInt>(MathError::domain_error);
        }
        Result<BigInt> sum = big(0);
        BigInt power = big(q - 1).pow(j - std::min(i, j));
        for (std::size_t s = std::min(i, j) + 1; sum && s-- > 0;) {
            sum = binomial(static_cast<std::int64_t>(i), static_cast<std::int64_t>(s)).and_then([&](const BigInt& a) {
                return binomial(static_cast<std::int64_t>(n - i), static_cast<std::int64_t>(j - s)).transform([&](const BigInt& b) {
                    const BigInt term = power.multiply(a).multiply(b);
                    return s % 2 == 0 ? sum->add(term) : sum->subtract(term);
                });
            });
            power = power.multiply(big(q - 1));
        }
        return sum;
    });
}

auto dual_weights(std::uint64_t q, std::span<const BigInt> weights) -> Result<std::vector<BigInt>> {
    using Weights = std::vector<BigInt>;
    if (weights.size() > 513) {
        return make_error<Weights>(MathError::overflow);
    }
    const BigInt total = std::ranges::fold_left(weights, big(0), [](const BigInt& a, const BigInt& b) { return a.add(b); });
    if (q < 2 || total.is_zero() || total.is_negative()) {
        return make_error<Weights>(MathError::domain_error);
    }
    // The sum of A_i (1 - x)^i (1 + (q-1) x)^(n-i), by Horner's scheme in both powers.
    Weights sum{big(0)};
    Weights power{big(1)};
    for (const BigInt& a : weights | std::views::reverse) {
        // sum = sum (1 - x) + a power
        Weights next = sum;
        next.push_back(big(0));
        for (std::size_t j = 0; j < sum.size(); ++j) {
            next.at(j + 1) = next.at(j + 1).subtract(sum[j]);
        }
        next.resize(power.size());
        for (auto&& [x, p] : std::views::zip(next, power)) {
            x = x.add(a.multiply(p));
        }
        sum = std::move(next);
        Weights longer = power;
        longer.push_back(big(0));
        for (std::size_t j = 0; j < power.size(); ++j) {
            longer.at(j + 1) = longer.at(j + 1).add(power[j].multiply(big(q - 1)));
        }
        power = std::move(longer);
    }
    Weights out;
    for (const BigInt& x : sum) {
        const auto parts = x.divmod(total);
        if (!parts || !parts->second.is_zero() || x.is_negative()) {
            return make_error<Weights>(MathError::domain_error);
        }
        out.push_back(parts->first);
    }
    return out;
}

auto ball_size(std::uint64_t q, std::size_t n, std::size_t r) -> Result<BigInt> {
    return check(q, n).transform([&](std::int64_t) {
        BigInt sum = big(1);
        BigInt term = big(1);
        for (std::size_t i = 1; i <= std::min(r, n); ++i) {
            term = *(term * big(n + 1 - i) * big(q - 1)).divide(big(i));  // exact, and i > 0
            sum = sum.add(term);
        }
        return sum;
    });
}
auto singleton_bound(std::uint64_t q, std::size_t n, std::size_t d) -> Result<BigInt> {
    return check(q, n, d).transform([&](std::int64_t) { return big(q).pow(n + 1 - d); });
}
auto hamming_bound(std::uint64_t q, std::size_t n, std::size_t d) -> Result<BigInt> {
    return check(q, n, d).and_then([&](std::int64_t) { return ball_size(q, n, (d - 1) / 2); }).and_then([&](const BigInt& ball) { return big(q).pow(n).divide(ball); });
}
auto gilbert_bound(std::uint64_t q, std::size_t n, std::size_t d) -> Result<BigInt> {
    return check(q, n, d).and_then([&](std::int64_t) { return ball_size(q, n, d - 1); }).and_then([&](const BigInt& ball) { return (big(q).pow(n) + ball - big(1)).divide(ball); });
}
auto plotkin_bound(std::uint64_t q, std::size_t n, std::size_t d) -> Result<BigInt> {
    return check(q, n, d).and_then([&](std::int64_t) {
        const BigInt excess = big(q) * big(d) - big(q - 1) * big(n);
        return excess.is_zero() || excess.is_negative() ? make_error<BigInt>(MathError::undefined_value) : (big(q) * big(d)).divide(excess);
    });
}
auto griesmer_bound(std::uint64_t q, std::size_t k, std::size_t d) -> Result<std::uint64_t> {
    if (q < 2 || k == 0 || d == 0) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    // The sum of d / q^i, rounded up, for i < k. From the first 1 on all terms are 1.
    std::uint64_t sum = 0;
    std::uint64_t term = d;
    std::uint64_t left = k;
    for (; left > 0 && term > 1; --left) {
        if (sum > std::numeric_limits<std::uint64_t>::max() - term) {
            return make_error<std::uint64_t>(MathError::overflow);
        }
        sum += term;
        term = (term - 1) / q + 1;
    }
    return sum > std::numeric_limits<std::uint64_t>::max() - left ? make_error<std::uint64_t>(MathError::overflow) : Result<std::uint64_t>{sum + left};
}

// ---- Convolutional codes -----------------------------------------------------------------------

ConvolutionalCode::ConvolutionalCode(std::vector<std::uint32_t> generators)
    : generators_(std::move(generators)), memory_(static_cast<std::size_t>(std::bit_width(std::ranges::max(generators_))) - 1) {}

auto ConvolutionalCode::make(std::vector<std::uint32_t> generators) -> Result<ConvolutionalCode> {
    if (generators.empty() || std::ranges::contains(generators, 0U)) {
        return make_error<ConvolutionalCode>(MathError::domain_error);
    }
    if (generators.size() > 64 || std::ranges::max(generators) >= 1U << 17) {
        return make_error<ConvolutionalCode>(MathError::overflow);
    }
    return ConvolutionalCode(std::move(generators));
}
auto ConvolutionalCode::encode(std::span<const std::uint32_t> bits) const -> Result<Word> {
    if (std::ranges::any_of(bits, [](std::uint32_t b) { return b > 1; })) {
        return make_error<Word>(MathError::domain_error);
    }
    Word out;
    std::uint32_t remembered = 0;
    const std::uint32_t mask = (1U << memory_) - 1;
    const auto feed = [&](std::uint32_t bit) {
        const std::uint32_t all = remembered << 1 | bit;
        out.append_range(generators_ | std::views::transform([&](std::uint32_t g) { return static_cast<std::uint32_t>(std::popcount(all & g)) & 1U; }));
        remembered = all & mask;
    };
    std::ranges::for_each(bits, feed);
    for (std::size_t i = 0; i < memory_; ++i) {
        feed(0);
    }
    return out;
}
auto ConvolutionalCode::decode(std::span<const std::uint32_t> word) const -> Result<Word> {
    const std::size_t steps = word.size() / generators_.size();
    if (word.size() % generators_.size() != 0 || steps < memory_ || std::ranges::any_of(word, [](std::uint32_t b) { return b > 1; })) {
        return make_error<Word>(MathError::domain_error);
    }
    const std::uint32_t states = 1U << memory_;
    if (steps > (std::size_t{1} << 27) / states) {
        return make_error<Word>(MathError::overflow);
    }
    // For each state the distance of a best way to it, and the bit that this way forgot last.
    constexpr std::size_t kFar = std::numeric_limits<std::size_t>::max() / 2;
    std::vector<std::size_t> distance(states, kFar);
    distance.front() = 0;
    std::vector<std::vector<bool>> forgotten;
    for (std::size_t step = 0; step < steps; ++step) {
        const auto part = word.subspan(step * generators_.size(), generators_.size());
        std::vector<std::size_t> next(states, kFar);
        forgotten.emplace_back(states);
        const std::uint32_t inputs = step + memory_ < steps ? 2 : 1;
        for (std::uint32_t all = 0; all < 2 * states; ++all) {
            // All = the state before and the bit that comes in.
            const std::uint32_t from = all >> 1;
            if ((all & 1) >= inputs || distance[from] == kFar) {
                continue;
            }
            std::size_t cost = distance[from];
            for (const auto& [g, bit] : std::views::zip(generators_, part)) {
                cost += (static_cast<std::uint32_t>(std::popcount(all & g)) & 1U) != bit ? 1 : 0;
            }
            const std::uint32_t to = all & (states - 1);
            if (cost < next[to]) {
                next[to] = cost;
                forgotten.back()[to] = (all & states) != 0;
            }
        }
        distance = std::move(next);
    }
    // Back from the state 0 at the end.
    Word out;
    std::uint32_t state = 0;
    for (const auto& bits : forgotten | std::views::reverse) {
        const std::uint32_t all = state | (bits[state] ? states : 0);
        out.push_back(all & 1);
        state = all >> 1;
    }
    std::ranges::reverse(out);
    out.resize(steps - memory_);
    return out;
}

}  // namespace nimblecas::codes
