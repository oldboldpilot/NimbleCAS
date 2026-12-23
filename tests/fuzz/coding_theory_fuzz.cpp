// Fuzz tests for nimblecas.coding_theory (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Small codes are compared with a list of all their words; decoders with a look at every codeword.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.coding_theory;
import nimblecas.fuzz;
import nimblecas.table_field;

using namespace nimblecas;
using namespace nimblecas::codes;
using nimblecas::gf::TableField;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto big(std::uint64_t x) -> BigInt { return BigInt::from_u64(x); }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }

// n symbols below q from the numbers, which are used again and again.
auto word_of(const Numbers& raw, std::size_t n, std::size_t from, std::uint32_t q) -> Word {
    Word out(n);
    for (std::size_t i = 0; i < n && !raw.empty(); ++i) {
        out[i] = static_cast<std::uint32_t>(raw.at((from + i) % raw.size())) % q;
    }
    return out;
}
auto code_of(i64 q, i64 n, i64 k, const Numbers& raw) -> LinearCode {
    std::vector<Word> rows;
    for (std::size_t i = 0; i < size(k); ++i) {
        rows.push_back(word_of(raw, size(n), i * size(n), static_cast<std::uint32_t>(q)));
    }
    return *LinearCode::make(*TableField::make(static_cast<std::uint64_t>(q)), size(n), rows);
}
// All words with n symbols.
auto words(std::uint32_t q, std::size_t n) -> std::vector<Word> {
    std::vector<Word> out{{}};
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<Word> longer;
        for (const Word& w : out) {
            for (std::uint32_t x = 0; x < q; ++x) {
                longer.push_back(w);
                longer.back().push_back(x);
            }
        }
        out = std::move(longer);
    }
    return out;
}
auto codewords(const LinearCode& code) -> std::vector<Word> {
    return words(code.field().order(), code.dimension()) | std::views::transform([&](const Word& m) { return *code.encode(m); }) | std::ranges::to<std::vector<Word>>();
}
auto nearest(const std::vector<Word>& all, const Word& w) -> std::size_t {
    return std::ranges::min(all | std::views::transform([&](const Word& c) { return *hamming_distance(c, w); }));
}
auto weight(const Word& w) -> std::size_t { return static_cast<std::size_t>(std::ranges::count_if(w, [](std::uint32_t x) { return x != 0; })); }

const auto kFields = std::vector<i64>{2, 2, 3, 4, 5};

auto linear(i64 q, i64 n, i64 k, const Numbers& raw, const Numbers& other) -> fuzz::Verdict {
    const auto code = code_of(q, n, k, raw);
    const auto& f = code.field();
    const auto dual = code.dual();
    if (code.length() != size(n) || code.dimension() + dual.dimension() != size(n) || dual.dual() != code) {
        return "dual";
    }
    const auto dot = [&](const Word& a, const Word& b) {
        std::uint32_t sum = 0;
        for (const auto& [x, y] : std::views::zip(a, b)) {
            sum = f.add(sum, f.multiply(x, y));
        }
        return sum;
    };
    for (std::size_t i = 0; i < size(k); ++i) {
        const Word given = word_of(raw, size(n), i * size(n), f.order());
        if (code.contains(given) != true || std::ranges::any_of(dual.generator(), [&](const Word& r) { return dot(r, given) != 0; })) {
            return "a given word is missing";
        }
    }
    const Word w = word_of(other, size(n), 0, f.order());
    const bool inside = std::ranges::all_of(dual.generator(), [&](const Word& r) { return dot(r, w) == 0; });
    if (code.contains(w) != inside || code.message_of(w).has_value() != inside || (inside && code.message_of(w).and_then([&](const Word& m) { return code.encode(m); }) != w)) {
        return "membership";
    }
    const auto weights = code.weight_distribution();
    std::vector<BigInt> want(size(n) + 1, big(0));
    const auto all = codewords(code);
    for (const Word& c : all) {
        want.at(weight(c)) = want.at(weight(c)) + big(1);
    }
    if (weights != want || dual_weights(static_cast<std::uint64_t>(q), want) != dual.weight_distribution()) {
        return "weights";
    }
    const auto d = code.minimum_distance();
    if (code.dimension() == 0) {
        return holds(!d, "distance of nothing");
    }
    const auto n_ = size(n);
    const auto u = static_cast<std::uint64_t>(q);
    const BigInt count = big(all.size());
    const auto plotkin = plotkin_bound(u, n_, *d);
    return holds(want.at(*d) > big(0) && std::ranges::all_of(want | std::views::take(*d) | std::views::drop(1), [](const BigInt& a) { return a.is_zero(); }) && *singleton_bound(u, n_, *d) >= count &&
                     *hamming_bound(u, n_, *d) >= count && (!plotkin || *plotkin >= count) && *griesmer_bound(u, code.dimension(), *d) <= n_, "distance or a bound");
}
auto changed(i64 q, i64 n, i64 k, const Numbers& raw, i64 place) -> fuzz::Verdict {
    const auto code = code_of(q, n, k, raw);
    const auto i = size(place);
    const auto punctured = code.punctured(i);
    const auto shortened = code.shortened(i);
    if (i >= size(n) || n == 1) {
        return holds(!punctured && !shortened, "accepted a place outside");
    }
    std::set<Word> without;
    std::set<Word> zero_there;
    std::set<Word> longer;
    for (Word c : codewords(code)) {
        const bool zero = c.at(i) == 0;
        Word sum = c;
        sum.push_back(code.field().negate(std::ranges::fold_left(c, 0U, [&](std::uint32_t a, std::uint32_t b) { return code.field().add(a, b); })));
        longer.insert(sum);
        c.erase(c.begin() + place);
        without.insert(c);
        if (zero) {
            zero_there.insert(c);
        }
    }
    const auto as_set = [](const LinearCode& c) { return codewords(c) | std::ranges::to<std::set<Word>>(); };
    return holds(as_set(*punctured) == without && as_set(*shortened) == zero_there && as_set(*code.extended()) == longer, "changed codes");
}
auto syndromes(i64 q, i64 n, i64 k, const Numbers& raw, const Numbers& other) -> fuzz::Verdict {
    const auto code = code_of(q, n, k, raw);
    const auto decoder = SyndromeDecoder::make(code);
    const auto all = codewords(code);
    const Word w = word_of(other, size(n), 0, code.field().order());
    const auto got = decoder->decode(w);
    std::size_t radius = 0;
    if (size(n) * std::bit_width(code.field().order()) < 11) {
        for (const Word& x : words(code.field().order(), size(n))) {
            radius = std::max(radius, nearest(all, x));
        }
        if (radius != decoder->covering_radius()) {
            return "covering radius";
        }
    }
    return holds(got.has_value() && code.contains(got->codeword) == true && hamming_distance(got->codeword, w) == nearest(all, w) && got->errors.size() == nearest(all, w) &&
                     std::ranges::all_of(got->errors, [&](std::size_t i) { return got->codeword.at(i) != w[i]; }) && !decoder->decode(Word(size(n) + 1)) && !decoder->decode(Word(size(n), code.field().order())), "not nearest");
}

struct Parameters {
    i64 q, n;
};
const auto kCyclic = std::vector<Parameters>{{2, 7}, {2, 9}, {2, 15}, {2, 21}, {2, 31}, {3, 8}, {3, 13}, {4, 15}, {4, 5}, {4, 21}, {5, 24}, {5, 6}, {7, 6}, {8, 7}, {8, 63}, {9, 8}, {9, 10}, {11, 10}, {16, 15}, {16, 17}, {25, 24}, {32, 31}, {64, 63}, {256, 255}};

auto bch(i64 which, i64 distance, i64 first, const Numbers& raw, const std::vector<i64>& hits, i64 erasures) -> fuzz::Verdict {
    const auto [q, n] = kCyclic.at(size(which));
    const auto code = BchCode::make(static_cast<std::uint64_t>(q), size(n), size(distance), size(first));
    if (distance > n || distance < 2) {
        return holds(!code, "accepted a distance");
    }
    const auto symbols = static_cast<std::uint32_t>(q);
    const Word message = word_of(raw, code->dimension(), 0, symbols);
    const auto sent = code->encode(message);
    if (!sent || !std::ranges::equal(*sent | std::views::drop(size(n) - message.size()), message) || code->encode(Word(message.size() + 1))) {
        return "encode";
    }
    // A shift of a codeword is one, and so is the word itself.
    Word shifted = *sent;
    std::ranges::rotate(shifted, shifted.begin() + 1);
    if (code->decode(*sent) != Decoded{.codeword = *sent, .errors = {}} || code->decode(shifted) != Decoded{.codeword = shifted, .errors = {}}) {
        return "a codeword is not accepted";
    }
    // Errors at some places, the first of which are told to the decoder.
    Word got = *sent;
    std::vector<std::size_t> erased;
    std::set<std::size_t> wrong;
    const auto field = *TableField::make(static_cast<std::uint64_t>(q));
    for (const i64 h : hits) {
        const std::size_t place = size(h) % size(n);
        if (std::ranges::contains(erased, place) || wrong.contains(place)) {
            continue;
        }
        const auto change = static_cast<std::uint32_t>(h / 1000) % symbols;
        got[place] = field.add(got[place], change);
        if (erased.size() < size(erasures)) {
            erased.push_back(place);
        } else if (change != 0) {
            wrong.insert(place);
        }
    }
    const auto back = code->decode(got, erased);
    if (2 * wrong.size() + erased.size() < size(distance)) {
        return holds(back.has_value() && back->codeword == *sent && back->errors.size() == *hamming_distance(got, *sent), "not corrected");
    }
    if (!back) {
        return holds(back == std::unexpected(MathError::undefined_value), "which error");
    }
    // Another codeword can be within reach, but it must be a codeword that is within reach.
    const auto far = static_cast<std::size_t>(std::ranges::count_if(back->errors, [&](std::size_t i) { return !std::ranges::contains(erased, i); }));
    return holds(code->decode(back->codeword) == Decoded{.codeword = back->codeword, .errors = {}} && 2 * far + erased.size() < size(distance) && back->errors.size() == *hamming_distance(got, back->codeword), "a wrong correction");
}
// As many errors and erased places as the distance allows, so that every case must be corrected.
auto bch_within(i64 which, i64 distance, i64 first, const Numbers& raw, const std::vector<i64>& hits, i64 erasures) -> fuzz::Verdict {
    const i64 d = std::min(distance, kCyclic.at(size(which)).n);
    const i64 s = std::min(erasures, d - 1);
    std::set<i64> places;
    std::vector<i64> kept;
    for (const i64 h : hits) {
        if (static_cast<i64>(kept.size()) < s + (d - 1 - s) / 2 && places.insert(h % kCyclic.at(size(which)).n).second) {
            kept.push_back(h);
        }
    }
    return bch(which, d, first, raw, kept, s);
}
auto bch_distance(i64 which, i64 distance, i64 first) -> fuzz::Verdict {
    const auto [q, n] = kCyclic.at(size(which));
    const auto code = BchCode::make(static_cast<std::uint64_t>(q), size(n), size(distance), size(first));
    if (!code || code->dimension() == 0) {
        return fuzz::skip();
    }
    const auto linear_code = code->linear_code();
    if (std::min(code->dimension(), size(n) - code->dimension()) * std::bit_width(static_cast<std::uint64_t>(q - 1)) > 14) {
        return holds(linear_code.has_value(), "too long");
    }
    const auto d = linear_code->minimum_distance();
    return holds(linear_code->dimension() == code->dimension() && code->designed_distance() == size(distance) && code->length() == size(n) && linear_code->contains(*code->encode(Word(code->dimension(), 1))) == true &&
                     (d == std::unexpected(MathError::overflow) || *d >= size(distance)), "the distance is less than designed");
}
auto cosets(i64 q, i64 n) -> fuzz::Verdict {
    const auto got = cyclotomic_cosets(static_cast<std::uint64_t>(q), size(n));
    if (n <= 0 || n > 4096 || q < 2 || std::gcd(q, n) != 1) {
        return holds(!got, "accepted");
    }
    std::set<std::size_t> all;
    std::size_t count = 0;
    for (const auto& c : *got) {
        count += c.size();
        for (std::size_t i = 0; i < c.size(); ++i) {
            all.insert(c[i]);
            if (c.at((i + 1) % c.size()) != (c[i] * (size(q) % size(n))) % size(n) || c[i] < c.front()) {
                return "not an orbit";
            }
        }
    }
    return holds(count == size(n) && all.size() == count && *all.rbegin() + 1 == count, "not a partition");
}
auto families(i64 q, i64 r, i64 m) -> fuzz::Verdict {
    const auto hamming = hamming_code(static_cast<std::uint64_t>(q), size(r));
    const bool power = std::ranges::contains(std::vector<i64>{2, 3, 4, 5, 7, 8, 9}, q);
    if (hamming.has_value() != (power && r >= 2)) {
        return "which Hamming codes";
    }
    if (hamming && (hamming->dimension() + size(r) != hamming->length() || (hamming->length() < 14 && (hamming->minimum_distance() != 3U || SyndromeDecoder::make(*hamming)->covering_radius() != 1)))) {
        return "Hamming code";
    }
    const auto muller = reed_muller_code(size(r), size(m));
    if (muller.has_value() != (m > 0 && r <= m)) {
        return "which Reed-Muller codes";
    }
    if (!muller) {
        return fuzz::pass();
    }
    const auto dual = r < m ? muller->dual() == *reed_muller_code(size(m - r - 1), size(m)) : muller->dual().dimension() == 0;
    if (std::min(muller->dimension(), muller->length() - muller->dimension()) > 11) {
        return holds(dual, "dual of a Reed-Muller code");  // too many words for a fuzz test
    }
    const auto d = muller->minimum_distance();
    return holds(dual && (d == std::unexpected(MathError::overflow) || d == std::size_t{1} << (m - r)), "Reed-Muller code");
}
auto solomon(i64 q, i64 k) -> fuzz::Verdict {
    const auto code = reed_solomon_code(static_cast<std::uint64_t>(q), size(k));
    const bool power = TableField::make(static_cast<std::uint64_t>(q)).has_value();
    return holds(code.has_value() == (power && k > 0 && k < q - 1) && (!code || (code->dimension() == size(k) && code->length() == size(q - 1) && code->designed_distance() == size(q - k))), "parameters");
}
auto polynomials(i64 q, i64 n, i64 i, i64 j) -> fuzz::Verdict {
    const auto u = static_cast<std::uint64_t>(q);
    const auto value = [&](i64 a, i64 b) { return krawtchouk(u, size(n), size(a), size(b)); };
    if (q < 2 || i > n || j > n) {
        return holds(!value(j, i), "accepted");
    }
    // K_j(i) is a coefficient of (1 - x)^i (1 + (q-1) x)^(n-i).
    std::vector<BigInt> product{big(1)};
    for (i64 s = 0; s < n; ++s) {
        const BigInt c = s < i ? BigInt::from_i64(-1) : BigInt::from_i64(q - 1);
        product.push_back(big(0));
        for (std::size_t p = product.size() - 1; p > 0; --p) {
            product[p] = product[p] + c * product.at(p - 1);
        }
    }
    // A ball is a sum of values at 0.
    BigInt ball = big(0);
    for (i64 s = 0; s <= j; ++s) {
        ball = ball + *value(s, 0);
    }
    return holds(value(j, i) == product.at(size(j)) && ball_size(u, size(n), size(j)) == ball && ball_size(u, size(n), size(n + j)) == BigInt::from_i64(q).pow(static_cast<std::uint64_t>(n)), "polynomial or ball");
}
auto bounds(i64 q, i64 n, i64 d) -> fuzz::Verdict {
    const auto u = static_cast<std::uint64_t>(q);
    const auto all = std::array{singleton_bound(u, size(n), size(d)), hamming_bound(u, size(n), size(d)), gilbert_bound(u, size(n), size(d))};
    if (q < 2 || n > 4096 || d <= 0 || d > n) {
        return holds(std::ranges::none_of(all, [](const auto& b) { return b.has_value(); }) && !plotkin_bound(u, size(n), size(d)), "accepted");
    }
    // What is known to exist is not above what is possible.
    const auto plotkin = plotkin_bound(u, size(n), size(d));
    const BigInt room = BigInt::from_i64(q).pow(static_cast<std::uint64_t>(n));
    return holds(*all.at(2) <= *all.at(0) && *all.at(2) <= *all.at(1) && plotkin.has_value() == (q * d > (q - 1) * n) && (!plotkin || *all.at(2) <= *plotkin) && *all.at(2) * *ball_size(u, size(n), size(d - 1)) >= room &&
                     *all.at(1) * *ball_size(u, size(n), size((d - 1) / 2)) <= room, "bounds");
}
auto griesmer(std::uint64_t q, std::uint64_t k, std::uint64_t d) -> fuzz::Verdict {
    const auto got = griesmer_bound(q, static_cast<std::size_t>(k), static_cast<std::size_t>(d));
    if (q < 2 || k == 0 || d == 0) {
        return holds(!got, "accepted");
    }
    double sum = 0;
    std::uint64_t exact = 0;
    double power = 1;
    std::uint64_t left = d;
    for (std::uint64_t i = 0; i < std::min<std::uint64_t>(k, 64); ++i) {
        sum += std::ceil(static_cast<double>(d) / power);
        exact += left;
        power *= static_cast<double>(q);
        left = left / q + (left % q != 0 ? 1 : 0);
    }
    sum += static_cast<double>(k - std::min<std::uint64_t>(k, 64));
    exact += k - std::min<std::uint64_t>(k, 64);
    return holds(sum < 1.8e19 ? got == exact : (sum < 1.9e19 || !got), "length");
}
auto convolution(const Numbers& generators, const Numbers& raw, const Numbers& hits) -> fuzz::Verdict {
    const auto g = generators | std::views::transform([](i64 x) { return static_cast<std::uint32_t>(x); }) | std::ranges::to<Word>();
    const auto code = ConvolutionalCode::make(g);
    if (g.empty() || std::ranges::contains(g, 0U)) {
        return holds(!code, "accepted");
    }
    const Word bits = word_of(raw, raw.size(), 0, 2);
    const auto sent = code->encode(bits);
    if (sent->size() != g.size() * (bits.size() + code->memory())) {
        return "length";
    }
    // Each output bit is a coefficient of a product modulo 2.
    for (std::size_t place = 0; place < sent->size(); ++place) {
        const std::size_t time = place / g.size();
        std::uint32_t sum = 0;
        for (std::size_t i = 0; i < 32; ++i) {
            sum += (g.at(place % g.size()) >> i & 1) != 0 && time >= i && time - i < bits.size() ? bits.at(time - i) : 0;
        }
        if (sum % 2 != sent->at(place)) {
            return "encode";
        }
    }
    Word got = *sent;
    for (const i64 h : hits) {
        if (!got.empty()) {
            got.at(size(h) % got.size()) ^= 1;
        }
    }
    const auto back = code->decode(got);
    if (!back || back->size() != bits.size()) {
        return "decode";
    }
    std::size_t best = got.size();
    for (const Word& m : words(2, bits.size())) {
        best = std::min(best, *hamming_distance(*code->encode(m), got));
    }
    got.push_back(0);
    return holds(hamming_distance(*code->encode(*back), *sent).has_value() && *hamming_distance(*code->encode(*back), Word(got.begin(), got.end() - 1)) == best && (g.size() == 1 || !code->decode(got)), "not nearest");
}
auto distance(const Numbers& a, const Numbers& b) -> fuzz::Verdict {
    const Word x = word_of(a, a.size(), 0, 4);
    const Word y = word_of(b, b.size(), 0, 4);
    if (x.size() != y.size()) {
        return holds(!hamming_distance(x, y), "accepted");
    }
    std::size_t count = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        count += x[i] != y[i] ? 1 : 0;
    }
    return holds(hamming_distance(x, y) == count, "distance");
}
auto golay(i64) -> fuzz::Verdict {
    // One look is enough: they have no arguments.
    static const bool right = golay_code_binary()->minimum_distance() == 7U && golay_code_ternary()->minimum_distance() == 5U;
    return holds(right, "Golay codes");
}
// No size may lead to an exception or to work without end.
auto any_size(std::uint64_t a, std::uint64_t b, std::uint64_t c, std::uint64_t d) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(b);
    const auto k = static_cast<std::size_t>(c);
    std::size_t some = 0;
    const auto use = [&](const auto& r) { some += r.has_value() ? 1U : 0U; };
    use(hamming_code(a, n));
    use(reed_muller_code(n, k));
    use(cyclotomic_cosets(a, n));
    if (n < 300 || n > 4096) {
        use(BchCode::make(a, n, k, static_cast<std::size_t>(d)));
        use(reed_solomon_code(b, k));
    }
    use(krawtchouk(a, n, k, static_cast<std::size_t>(d)));
    use(griesmer_bound(a, n, k));
    if (n < 600 || n > 4096) {
        use(ball_size(a, n, k));
        use(singleton_bound(a, n, k));
        use(hamming_bound(a, n, k));
        use(gilbert_bound(a, n, k));
        use(plotkin_bound(a, n, k));
    }
    const auto code = reed_muller_code(1, static_cast<std::size_t>(d % 13));
    if (code) {
        use(SyndromeDecoder::make(*code).transform([](const SyndromeDecoder& x) { return x.covering_radius(); }));
        use(code->weight_distribution());
        use(code->punctured(n));
    }
    use(ConvolutionalCode::make({static_cast<std::uint32_t>(a), static_cast<std::uint32_t>(b)}).and_then([](const ConvolutionalCode& x) { return x.decode(Word(200)); }));
    return holds(some < 100, "never");
}

}  // namespace

auto main() -> int {
    const auto raw = fuzz::vectors_of(fuzz::integers(0, 59), 1, 40);
    const auto field = fuzz::one_of(kFields);
    const auto which = fuzz::integers(0, static_cast<i64>(kCyclic.size()) - 1);
    const auto distances = fuzz::integers(1, 20);
    const auto sizes = fuzz::mapped(fuzz::mixed(fuzz::mixed(fuzz::integers(0, 20), fuzz::integers(0, 5000), 0.1), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.3), [](i64 x) { return static_cast<std::uint64_t>(x); });
    return fuzz::Suite("fuzz: nimblecas.coding_theory", 150)
        .law("LinearCode", linear, field, fuzz::integers(1, 7), fuzz::integers(0, 4), raw, raw)
        .law("LinearCode_changed", changed, field, fuzz::integers(1, 6), fuzz::integers(0, 4), raw, fuzz::integers(0, 6))
        .law("SyndromeDecoder", syndromes, field, fuzz::integers(1, 7), fuzz::integers(0, 4), raw, raw)
        .law("BchCode", bch, which, distances, fuzz::integers(0, 300), raw, fuzz::vectors_of(fuzz::integers(0, 999999), 0, 12), fuzz::integers(0, 6))
        .law("BchCode_within", bch_within, fuzz::integers(4, static_cast<i64>(kCyclic.size()) - 1), fuzz::integers(6, 24), fuzz::integers(0, 300), raw, fuzz::vectors_of(fuzz::integers(1000, 999999), 14, 24), fuzz::integers(0, 9))
        .law("BchCode_distance", bch_distance, fuzz::integers(0, 12), distances, fuzz::integers(0, 40))
        .function("hamming_distance", distance, fuzz::vectors_of(fuzz::integers(0, 3), 0, 5), fuzz::vectors_of(fuzz::integers(0, 3), 0, 5))
        .function("cyclotomic_cosets", cosets, fuzz::integers(0, 40), fuzz::mixed(fuzz::integers(0, 100), fuzz::integers(-3, 5000), 0.1))
        .function("hamming_code", families, fuzz::integers(0, 10), fuzz::integers(0, 3), fuzz::integers(0, 4))
        .function("reed_muller_code", families, fuzz::integers(2, 2), fuzz::integers(0, 7), fuzz::integers(0, 6))
        .function("reed_solomon_code", solomon, fuzz::integers(0, 40), fuzz::integers(0, 40))
        .function("golay_code_binary", golay, fuzz::integers(0, 0))
        .function("golay_code_ternary", golay, fuzz::integers(0, 0))
        .function("krawtchouk", polynomials, fuzz::integers(0, 9), fuzz::integers(0, 14), fuzz::integers(0, 15), fuzz::integers(0, 15))
        .function("ball_size", polynomials, fuzz::integers(2, 9), fuzz::integers(0, 14), fuzz::integers(0, 0), fuzz::integers(0, 14))
        .function("dual_weights", linear, field, fuzz::integers(1, 6), fuzz::integers(1, 3), raw, raw)
        .function("singleton_bound", bounds, fuzz::integers(0, 9), fuzz::integers(0, 40), fuzz::integers(0, 41))
        .function("hamming_bound", bounds, fuzz::integers(2, 3), fuzz::integers(1, 60), fuzz::integers(1, 30))
        .function("plotkin_bound", bounds, fuzz::integers(2, 5), fuzz::integers(1, 12), fuzz::integers(1, 12))
        .function("gilbert_bound", bounds, fuzz::integers(2, 9), fuzz::integers(1, 30), fuzz::integers(1, 30))
        .function("griesmer_bound", griesmer, fuzz::mixed(fuzz::mapped(fuzz::integers(0, 9), [](i64 x) { return static_cast<std::uint64_t>(x); }), sizes, 0.2), sizes, sizes)
        .law("ConvolutionalCode", convolution, fuzz::vectors_of(fuzz::integers(0, 31), 0, 3), fuzz::vectors_of(fuzz::integers(0, 1), 0, 8), fuzz::vectors_of(fuzz::integers(0, 99), 0, 6))
        .law("any_size", any_size, sizes, sizes, sizes, sizes)
        .run();
}
