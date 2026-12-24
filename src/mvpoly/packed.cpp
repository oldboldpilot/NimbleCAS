// Products and exact quotients of polynomials whose monomials are packed into machine words.
// @author Olumuyiwa Oluwasanmi
//
// M. Monagan, R. Pearce, Sparse polynomial division using a heap, J. Symbolic Comput. 46 (2011) 807. A monomial is its total degree
// and one field of bits for each variable, the last variable in the highest bits: products are sums of words, and the order of
// the terms is an order of words. Each field has a spare bit, by which one subtraction tells whether a monomial divides another one.

module nimblecas.mvpoly;

import nimblecas.railway;

namespace nimblecas {
namespace {

// The words of a monomial. Most have few variables and small exponents.
template <std::size_t N>
struct Key {
    std::array<std::uint64_t, N> words{};  // the total degree, then the fields

    auto operator==(const Key&) const -> bool = default;
    // Whether this one comes first: the greater degree, then the smaller power of the last variable.
    [[nodiscard]] auto before(const Key& o) const -> bool {
        return words.front() != o.words.front() ? words.front() > o.words.front() : words < o.words;
    }
    [[nodiscard]] auto plus(const Key& o) const -> Key {
        Key out;
        std::ranges::transform(words, o.words, out.words.begin(), std::plus{});
        return out;
    }
    [[nodiscard]] auto minus(const Key& o) const -> Key {
        Key out;
        std::ranges::transform(words, o.words, out.words.begin(), std::minus{});
        return out;
    }
};

// The place of the field of each variable.
struct Layout {
    std::vector<std::string> names;
    std::size_t bits = 0;      // of a field, with the spare one
    std::size_t in_word = 0;   // fields in a word

    [[nodiscard]] auto words() const -> std::size_t { return 1 + (names.size() + in_word - 1) / in_word; }
    // For the k-th variable from the last one: its word and the distance from the lowest bit.
    [[nodiscard]] auto place(std::size_t k) const -> std::pair<std::size_t, std::size_t> { return {1 + k / in_word, (in_word - 1 - k % in_word) * bits}; }
};

auto layout_of(const MvPoly& a, const MvPoly& b, std::uint64_t greatest) -> Layout {
    Layout out;
    std::ranges::set_union(a.variables(), b.variables(), std::back_inserter(out.names));
    out.bits = static_cast<std::size_t>(std::bit_width(greatest)) + 1;
    out.in_word = 64 / out.bits;
    return out;
}

template <std::size_t N>
struct Packed {
    std::vector<Key<N>> keys;
    std::vector<BigInt> c;
    BigRational scale = BigRational::from_int(1);  // of the polynomial, whose other coefficients are whole
};

template <std::size_t N>
auto packed(const MvPoly& p, const Layout& layout) -> Packed<N> {
    Packed<N> out;
    BigInt below = BigInt::from_i64(1);
    for (const MvTerm& t : p.terms()) {
        const BigInt& d = t.coeff.denominator();
        if (!(d == BigInt::from_i64(1))) {
            below = below.multiply(d.divide(BigInt::gcd(below, d)).value_or(d));
        }
        Key<N> key;
        auto name = layout.names.rbegin();
        std::size_t k = 0;
        for (const auto& [v, e] : t.mon.powers | std::views::reverse) {
            while (*name != v) {
                ++name;
                ++k;
            }
            const auto [word, shift] = layout.place(k);
            key.words.front() += e;
            key.words.at(word) += static_cast<std::uint64_t>(e) << shift;
        }
        out.keys.push_back(key);
    }
    for (const MvTerm& t : p.terms()) {
        out.c.push_back(t.coeff.denominator() == below ? t.coeff.numerator() : t.coeff.numerator().multiply(below.divide(t.coeff.denominator()).value_or(below)));
    }
    out.scale = BigRational::make(BigInt::from_i64(1), below).value_or(out.scale);
    return out;
}

template <std::size_t N>
auto unpacked_terms(const std::vector<Key<N>>& keys, const std::vector<BigInt>& c, const BigRational& scale, const Layout& layout) -> std::vector<MvTerm> {
    const std::uint64_t mask = (std::uint64_t{1} << (layout.bits - 1)) - 1;
    const std::size_t n = layout.names.size();
    std::vector<MvTerm> out;
    out.reserve(keys.size());
    for (const auto& [key, number] : std::views::zip(keys, c)) {
        MvTerm t{{}, BigRational::from_bigint(number).multiply(scale)};
        for (std::size_t i = 0; i < n; ++i) {
            const auto [word, shift] = layout.place(n - 1 - i);
            if (const std::uint64_t e = key.words.at(word) >> shift & mask; e != 0) {
                t.mon.powers.emplace_back(layout.names.at(i), static_cast<std::size_t>(e));
            }
        }
        out.push_back(std::move(t));
    }
    return out;
}

// The products of term i of one factor and term j of the other one, the next one of each i, greatest monomial on top.
template <std::size_t N>
class Merge {
public:
    struct Entry {
        Key<N> key;
        std::size_t i;
        std::size_t j;
    };
    auto push(const Key<N>& key, std::size_t i, std::size_t j) -> void {
        heap_.push_back({key, i, j});
        std::ranges::push_heap(heap_, later);
    }
    [[nodiscard]] auto pop() -> Entry {
        std::ranges::pop_heap(heap_, later);
        const Entry out = heap_.back();
        heap_.pop_back();
        return out;
    }
    [[nodiscard]] auto empty() const -> bool { return heap_.empty(); }
    [[nodiscard]] auto top() const -> const Key<N>& { return heap_.front().key; }

private:
    static auto later(const Entry& a, const Entry& b) -> bool { return b.key.before(a.key); }
    std::vector<Entry> heap_;
};

template <std::size_t N>
auto product_of(const MvPoly& p, const MvPoly& q, const Layout& layout) -> std::vector<MvTerm> {
    const auto a = packed<N>(p, layout);  // the shorter one
    const auto b = packed<N>(q, layout);
    std::vector<Key<N>> keys;
    std::vector<BigInt> c;
    Merge<N> next;
    next.push(a.keys.front().plus(b.keys.front()), 0, 0);
    while (!next.empty()) {
        const Key<N> key = next.top();
        BigInt sum;
        while (!next.empty() && next.top() == key) {
            const auto e = next.pop();
            sum = sum.add(a.c.at(e.i).multiply(b.c.at(e.j)));
            if (e.j + 1 < b.keys.size()) {
                next.push(a.keys.at(e.i).plus(b.keys.at(e.j + 1)), e.i, e.j + 1);
            }
            // The row below starts when this one has left its first term.
            if (e.j == 0 && e.i + 1 < a.keys.size()) {
                next.push(a.keys.at(e.i + 1).plus(b.keys.front()), e.i + 1, 0);
            }
        }
        if (!sum.is_zero()) {
            keys.push_back(key);
            c.push_back(std::move(sum));
        }
    }
    return unpacked_terms(keys, c, a.scale.multiply(b.scale), layout);
}

template <std::size_t N>
auto quotient_of(const MvPoly& p, const MvPoly& q, const Layout& layout) -> Result<std::vector<MvTerm>> {
    const auto a = packed<N>(p, layout);
    auto b = packed<N>(q, layout);
    // By the lemma of Gauss a quotient by a polynomial without a common factor of its coefficients is whole, if there is one.
    const BigInt content = std::ranges::fold_left(b.c, BigInt{}, [](const BigInt& g, const BigInt& n) { return BigInt::gcd(g, n); });
    if (!(content == BigInt::from_i64(1))) {
        std::ranges::transform(b.c, b.c.begin(), [&](const BigInt& n) { return n.divide(content).value_or(n); });
    }
    Key<N> spare;
    for (std::size_t k = 0; k < layout.names.size(); ++k) {
        const auto [word, shift] = layout.place(k);
        spare.words.at(word) |= std::uint64_t{1} << (shift + layout.bits - 1);
    }
    const Key<N>& lead = b.keys.front();
    const auto divided = [&](const Key<N>& key) -> std::optional<Key<N>> {
        if (key.words.front() < lead.words.front()) {
            return std::nullopt;
        }
        bool fits = true;
        for (const auto& [x, y, s] : std::views::zip(key.words, lead.words, spare.words) | std::views::drop(1)) {
            fits = fits && (((x | s) - y) & s) == s;
        }
        return fits ? std::optional{key.minus(lead)} : std::nullopt;
    };
    std::vector<Key<N>> keys;
    std::vector<BigInt> c;
    Merge<N> next;  // the terms of the quotient so far times those of b after the first
    std::size_t at = 0;
    std::size_t work = 0;
    while (at < a.keys.size() || !next.empty()) {
        const Key<N> key = at < a.keys.size() && (next.empty() || !next.top().before(a.keys.at(at))) ? a.keys.at(at) : next.top();
        BigInt rest;
        if (at < a.keys.size() && a.keys.at(at) == key) {
            rest = a.c.at(at);
            ++at;
        }
        while (!next.empty() && next.top() == key) {
            const auto e = next.pop();
            rest = rest.subtract(c.at(e.i).multiply(b.c.at(e.j)));
            if (e.j + 1 < b.keys.size()) {
                next.push(keys.at(e.i).plus(b.keys.at(e.j + 1)), e.i, e.j + 1);
            }
            ++work;
        }
        if (++work > kMaxMvDivisionWork) {
            return make_error<std::vector<MvTerm>>(MathError::not_implemented);
        }
        if (rest.is_zero()) {
            continue;
        }
        const auto monomial = divided(key);
        const auto number = rest.divmod(b.c.front());
        if (!monomial || !number.transform([](const auto& qr) { return qr.second.is_zero(); }).value_or(false)) {
            return make_error<std::vector<MvTerm>>(MathError::domain_error);
        }
        keys.push_back(*monomial);
        c.push_back(number.transform([](const auto& qr) { return qr.first; }).value_or(rest));
        if (b.keys.size() > 1) {
            next.push(monomial->plus(b.keys.at(1)), keys.size() - 1, 1);
        }
    }
    return BigRational::from_bigint(content).multiply(b.scale).reciprocal().transform([&](const BigRational& below) { return unpacked_terms(keys, c, a.scale.multiply(below), layout); });
}

// f<N> for the least N of 2, 4, 8, ... words that holds the monomials.
template <std::size_t N = 2>
auto with_words(std::size_t words, const auto& f) {
    if constexpr (N < 64) {
        if (words > N) {
            return with_words<N * 2>(words, f);
        }
    }
    return f.template operator()<N>();
}

auto greatest_exponent(const MvPoly& p) -> std::uint64_t {
    std::uint64_t out = 0;
    for (const MvTerm& t : p.terms()) {
        for (const auto& [_, e] : t.mon.powers) {
            out = std::max<std::uint64_t>(out, e);
        }
    }
    return out;
}

constexpr std::uint64_t kGreatest = std::uint64_t{1} << 31U;

}  // namespace

auto packed_product(const MvPoly& a, const MvPoly& b) -> std::optional<std::vector<MvTerm>> {
    const std::uint64_t m = greatest_exponent(a);
    const std::uint64_t n = greatest_exponent(b);
    if (m >= kGreatest || n >= kGreatest) {
        return std::nullopt;
    }
    const Layout layout = layout_of(a, b, m + n);
    if (layout.words() > 64) {
        return std::nullopt;
    }
    const bool swapped = a.terms().size() > b.terms().size();
    return with_words(layout.words(), [&]<std::size_t N>() { return product_of<N>(swapped ? b : a, swapped ? a : b, layout); });
}

auto packed_quotient(const MvPoly& a, const MvPoly& b) -> std::optional<Result<std::vector<MvTerm>>> {
    const std::uint64_t greatest = std::max(greatest_exponent(a), greatest_exponent(b));
    if (greatest >= kGreatest) {
        return std::nullopt;
    }
    // A product of a term of the quotient and one of b can have exponents that a does not have, but not beyond its degree.
    const auto degrees = std::max<std::uint64_t>(a.total_degree(), b.total_degree());
    const Layout layout = layout_of(a, b, degrees);
    if (degrees >= kGreatest || layout.words() > 64) {
        return std::nullopt;
    }
    return with_words(layout.words(), [&]<std::size_t N>() { return quotient_of<N>(a, b, layout); });
}

}  // namespace nimblecas
