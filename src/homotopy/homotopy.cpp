// nimblecas.homotopy: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.homotopy;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.homology;
import nimblecas.surfaces;

namespace nimblecas::topology {
namespace {

auto number(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

// --- Linear algebra over Z/2 -------------------------------------------------

auto add_to(Cochain& a, const Cochain& b) -> void {
    for (auto [x, y] : std::views::zip(a, b)) {
        x = static_cast<std::uint8_t>(x ^ y);
    }
}
auto zero_cochain(const Cochain& a) -> bool {
    return std::ranges::all_of(a, [](std::uint8_t v) { return v == 0; });
}
// Rows in echelon form, each with a record of which inputs made it.
class BitEchelon {
public:
    auto reduce(Cochain& v, Cochain& tag) const -> void {
        for (const auto& row : rows_) {
            if (v.at(row.pivot) != 0) {
                add_to(v, row.value);
                add_to(tag, row.tag);
            }
        }
    }
    // False, and the combination in `tag`, when v lies in the span already.
    auto insert(Cochain v, Cochain& tag) -> bool {
        reduce(v, tag);
        const auto pivot = std::ranges::find(v, std::uint8_t{1});
        if (pivot == v.end()) {
            return false;
        }
        const auto at = static_cast<std::size_t>(pivot - v.begin());
        rows_.push_back({std::move(v), tag, at});
        return true;
    }

private:
    struct Row {
        Cochain value;
        Cochain tag;
        std::size_t pivot;
    };
    std::vector<Row> rows_;
};

auto coboundaries(const SimplicialSet& x, std::size_t p) -> Result<BitEchelon> {
    BitEchelon out;
    Cochain none;
    std::size_t s = 0;
    return try_repeat([&] { return p > 0 && s < x.count(p - 1); }, [&]() -> Result<void> {
        Cochain e(x.count(p - 1), 0);
        e[s] = 1;
        return coboundary(x, e, p - 1).transform([&](const auto& image) {
            out.insert(image, none);
            ++s;
        });
    }).and_then([&]() -> Result<BitEchelon> { return std::move(out); });
}

// --- Linear algebra over Z/p -------------------------------------------------

// A value already reduced into [0, p).
auto residue(const BigInt& v) -> std::uint32_t {
    std::uint32_t out = 0;
    for (const char digit : v.to_string()) {
        out = out * 10 + static_cast<std::uint32_t>(digit - '0');
    }
    return out;
}

auto mod_rank(ModMatrix m, std::uint32_t p) -> std::size_t {
    std::size_t rank = 0;
    const std::size_t cols = m.empty() ? 0 : m.front().size();
    for (std::size_t c = 0; c < cols && rank < m.size(); ++c) {
        std::size_t pivot = rank;
        while (pivot < m.size() && m[pivot][c] == 0) {
            ++pivot;
        }
        if (pivot == m.size()) {
            continue;
        }
        std::swap(m[pivot], m[rank]);
        // Fermat: the inverse is the (p - 2)-nd power.
        std::uint64_t inverse = 1;
        std::uint64_t base = m[rank][c];
        for (std::uint32_t e = p - 2; e > 0; e >>= 1U) {
            inverse = (e & 1U) != 0 ? inverse * base % p : inverse;
            base = base * base % p;
        }
        for (std::size_t r = rank + 1; r < m.size(); ++r) {
            const std::uint64_t factor = m[r][c] * inverse % p;
            for (auto [t, s] : std::views::zip(m[r], m[rank])) {
                t = static_cast<std::uint32_t>((t + (p - factor) * s) % p);
            }
        }
        ++rank;
    }
    return rank;
}

// --- The free graded-commutative algebra over Q ------------------------------

using Word = std::vector<std::size_t>;  // generator indices in increasing order
using Element = std::map<Word, BigRational>;

auto one() -> BigRational { return BigRational::from_int(1); }

auto add_term(Element& e, const Word& w, const BigRational& c) -> void {
    const auto [at, fresh] = e.emplace(w, c);
    if (!fresh) {
        at->second = at->second.add(c);
    }
    if (at->second.numerator().is_zero()) {
        e.erase(at);
    }
}
// Sorts a product of generators: the sign of the odd ones passing each other, and zero when an
// odd generator occurs twice.
auto normalize(Word w, const std::vector<std::size_t>& degrees)
    -> std::optional<std::pair<Word, int>> {
    int sign = 1;
    for (std::size_t i = 1; i < w.size(); ++i) {
        for (std::size_t j = i; j > 0 && w.at(j - 1) > w[j]; --j) {
            if (degrees.at(w.at(j - 1)) % 2 == 1 && degrees.at(w[j]) % 2 == 1) {
                sign = -sign;
            }
            std::swap(w.at(j - 1), w[j]);
        }
    }
    for (const auto [a, b] : std::views::adjacent<2>(w)) {
        if (a == b && degrees.at(a) % 2 == 1) {
            return std::nullopt;
        }
    }
    return std::pair{std::move(w), sign};
}
auto add_product(Element& out, const Element& a, const Element& b, const BigRational& scale,
                 const std::vector<std::size_t>& degrees) -> void {
    for (const auto& [x, c] : a) {
        for (const auto& [y, d] : b) {
            Word w = x;
            w.insert(w.end(), y.begin(), y.end());
            if (const auto n = normalize(std::move(w), degrees)) {
                const BigRational value = c.multiply(d).multiply(scale);
                add_term(out, n->first,
                         n->second > 0 ? value : BigRational::from_int(0).subtract(value));
            }
        }
    }
}
// All normal words of one degree; false past the limit.
auto words_of(std::size_t degree, const std::vector<std::size_t>& degrees, std::vector<Word>& out)
    -> bool {
    Word w;
    const auto visit = [&](this const auto& self, std::size_t left, std::size_t first) -> bool {
        if (left == 0) {
            out.push_back(w);
            return out.size() <= kMaxModelBasis;
        }
        for (std::size_t g = first; g < degrees.size(); ++g) {
            if (degrees[g] > left) {
                continue;
            }
            w.push_back(g);
            const bool fine = self(left - degrees[g], degrees[g] % 2 == 1 ? g + 1 : g);
            w.pop_back();
            if (!fine) {
                return false;
            }
        }
        return true;
    };
    return visit(degree, 0);
}

// Vectors keyed by word, in echelon form on their greatest word, each with its combination.
class Echelon {
public:
    auto reduce(Element& v, Element& tag) const -> void {
        // A row only touches words below its pivot, so one descending pass is enough.
        for (auto row = rows_.rbegin(); row != rows_.rend(); ++row) {
            const auto at = v.find(row->first);
            if (at == v.end()) {
                continue;
            }
            const BigRational factor =
                BigRational::from_int(0).subtract(at->second);
            for (const auto& [w, c] : row->second.first) {
                add_term(v, w, c.multiply(factor));
            }
            for (const auto& [w, c] : row->second.second) {
                add_term(tag, w, c.multiply(factor));
            }
        }
    }
    auto insert(Element v, Element& tag) -> bool {
        reduce(v, tag);
        if (v.empty()) {
            return false;
        }
        const auto [pivot, lead] = *v.rbegin();
        const auto inverse = one().divide(lead);
        if (!inverse) {
            return false;
        }
        for (auto& [w, c] : v) {
            c = c.multiply(*inverse);
        }
        Element scaled = tag;
        for (auto& [w, c] : scaled) {
            c = c.multiply(*inverse);
        }
        rows_.emplace(pivot, std::pair{std::move(v), std::move(scaled)});
        return true;
    }

private:
    std::map<Word, std::pair<Element, Element>> rows_;
};

struct Model {
    std::vector<std::size_t> degrees;
    std::vector<Element> differential;  // in model words
    std::vector<Element> image;         // in the words of the presentation
};

auto differential_of(const Model& m, const Word& w) -> Element {
    Element out;
    std::size_t before = 0;
    for (std::size_t i = 0; i < w.size(); ++i) {
        // d is a derivation of degree one.
        const Element left{{Word(w.begin(), std::next(w.begin(), static_cast<std::ptrdiff_t>(i))),
                            BigRational::from_int(before % 2 == 0 ? 1 : -1)}};
        const Element right{
            {Word(std::next(w.begin(), static_cast<std::ptrdiff_t>(i) + 1), w.end()), one()}};
        Element head;
        add_product(head, left, m.differential[w[i]], one(), m.degrees);
        add_product(out, head, right, one(), m.degrees);
        before += m.degrees[w[i]];
    }
    return out;
}
auto image_of(const Model& m, const Element& e, const std::vector<std::size_t>& target)
    -> Element {
    Element out;
    for (const auto& [w, c] : e) {
        Element product{{Word{}, c}};
        for (const std::size_t g : w) {
            Element next;
            add_product(next, product, m.image[g], one(), target);
            product = std::move(next);
        }
        for (const auto& [x, d] : product) {
            add_term(out, x, d);
        }
    }
    return out;
}

// The ideal of the relations in one degree of the presentation's free algebra.
auto ideal(const std::vector<Element>& relations, const std::vector<std::size_t>& relation_degrees,
           const std::vector<std::size_t>& target, std::size_t degree) -> Result<Echelon> {
    Echelon out;
    Element none;
    for (std::size_t r = 0; r < relations.size(); ++r) {
        if (relation_degrees[r] > degree) {
            continue;
        }
        std::vector<Word> cofactors;
        if (!words_of(degree - relation_degrees[r], target, cofactors)) {
            return make_error<Echelon>(MathError::not_implemented);
        }
        for (const Word& w : cofactors) {
            Element product;
            add_product(product, Element{{w, one()}}, relations[r], one(), target);
            out.insert(std::move(product), none);
        }
    }
    return out;
}

// The cycles of one degree of the model.
auto cycles(const Model& m, std::size_t degree) -> Result<std::vector<Element>> {
    std::vector<Word> basis;
    if (!words_of(degree, m.degrees, basis)) {
        return make_error<std::vector<Element>>(MathError::not_implemented);
    }
    Echelon images;
    std::vector<Element> out;
    for (const Word& w : basis) {
        Element tag{{w, one()}};
        if (!images.insert(differential_of(m, w), tag)) {
            out.push_back(std::move(tag));
        }
    }
    return out;
}

auto group(std::size_t rank, std::initializer_list<std::int64_t> torsion) -> AbelianGroup {
    AbelianGroup out{rank, {}};
    for (const std::int64_t d : torsion) {
        out.torsion.push_back(number(d));
    }
    return out;
}

}  // namespace

// --- Simplicial sets ---------------------------------------------------------

auto SimplexRef::nondegenerate(std::size_t dimension, std::size_t index) -> SimplexRef {
    SimplexRef out{std::vector<std::size_t>(dimension + 1), index};
    std::ranges::iota(out.collapse, std::size_t{0});
    return out;
}
auto SimplexRef::point(std::size_t dimension, std::size_t vertex) -> SimplexRef {
    return {std::vector<std::size_t>(dimension + 1, 0), vertex};
}

auto SimplicialSet::count(std::size_t n) const -> std::size_t {
    return n == 0 ? vertices_ : (n <= faces_.size() ? faces_.at(n - 1).size() : 0);
}
auto SimplicialSet::top() const -> int {
    return vertices_ == 0 ? -1 : static_cast<int>(faces_.size());
}
auto SimplicialSet::valid(const SimplexRef& x) const -> bool {
    if (x.collapse.empty() || x.collapse.front() != 0 || x.base >= count(x.collapse.back())) {
        return false;
    }
    return std::ranges::all_of(std::views::adjacent<2>(x.collapse), [](const auto& pair) {
        const auto [a, b] = pair;
        return b == a || b == a + 1;
    });
}
auto SimplicialSet::face(const SimplexRef& x, std::size_t i) const -> Result<SimplexRef> {
    if (!valid(x) || x.dimension() == 0 || i > x.dimension()) {
        return make_error<SimplexRef>(MathError::domain_error);
    }
    SimplexRef out = x;
    const std::size_t value = out.collapse[i];
    out.collapse.erase(std::next(out.collapse.begin(), static_cast<std::ptrdiff_t>(i)));
    if (std::ranges::contains(out.collapse, value)) {
        return out;
    }
    // The vertex `value` of the base is gone: take that face of the base and compose.
    const std::size_t k = x.collapse.back();
    const SimplexRef inner = faces_.at(k - 1).at(x.base).at(value);
    for (std::size_t& v : out.collapse) {
        v = inner.collapse.at(v > value ? v - 1 : v);
    }
    out.base = inner.base;
    return out;
}
auto SimplicialSet::degeneracy(const SimplexRef& x, std::size_t j) const -> Result<SimplexRef> {
    if (!valid(x) || j > x.dimension()) {
        return make_error<SimplexRef>(MathError::domain_error);
    }
    SimplexRef out = x;
    out.collapse.insert(std::next(out.collapse.begin(), static_cast<std::ptrdiff_t>(j)),
                        x.collapse[j]);
    return out;
}

auto SimplicialSet::make(std::size_t vertices, FaceTable faces) -> Result<SimplicialSet> {
    SimplicialSet out;
    out.vertices_ = vertices;
    out.faces_ = std::move(faces);
    std::size_t total = vertices;
    for (const auto& level : out.faces_) {
        total += level.size();
    }
    if (total > kMaxSimplices || out.faces_.size() > kMaxCupDimension) {
        return make_error<SimplicialSet>(MathError::not_implemented);
    }
    for (std::size_t n = 1; n <= out.faces_.size(); ++n) {
        for (std::size_t s = 0; s < out.count(n); ++s) {
            const auto& list = out.faces_.at(n - 1).at(s);
            const bool shaped = list.size() == n + 1 &&
                                std::ranges::all_of(list, [&](const SimplexRef& f) {
                                    return f.collapse.size() == n && out.valid(f);
                                });
            if (!shaped) {
                return make_error<SimplicialSet>(MathError::domain_error);
            }
            const auto x = SimplexRef::nondegenerate(n, s);
            for (std::size_t j = 1; n >= 2 && j <= n; ++j) {
                for (std::size_t i = 0; i < j; ++i) {
                    const auto left = out.face(list[j], i);
                    const auto right = out.face(list[i], j - 1);
                    if (!left || !right || *left != *right) {
                        return make_error<SimplicialSet>(MathError::domain_error);
                    }
                }
            }
        }
    }
    return out;
}

auto SimplicialSet::from_complex(const SimplicialComplex& k) -> Result<SimplicialSet> {
    FaceTable faces;
    for (int n = 1; n <= k.dimension(); ++n) {
        faces.emplace_back();
        for (const Simplex& s : k.faces(n)) {
            std::vector<SimplexRef> list;
            for (std::size_t i = 0; i < s.size(); ++i) {
                Simplex f = s;
                f.erase(std::next(f.begin(), static_cast<std::ptrdiff_t>(i)));
                list.push_back(SimplexRef::nondegenerate(static_cast<std::size_t>(n) - 1,
                                                         k.index_of(f).value_or(0)));
            }
            faces.back().push_back(std::move(list));
        }
    }
    return make(k.faces(0).size(), std::move(faces));
}
auto SimplicialSet::sphere(std::size_t n) -> Result<SimplicialSet> {
    if (n == 0 || n > kMaxCupDimension) {
        return make_error<SimplicialSet>(n == 0 ? MathError::domain_error
                                                : MathError::not_implemented);
    }
    FaceTable faces(n);
    faces.back().push_back(std::vector<SimplexRef>(n + 1, SimplexRef::point(n - 1, 0)));
    return make(1, std::move(faces));
}
auto SimplicialSet::real_projective_space(std::size_t n) -> Result<SimplicialSet> {
    if (n > kMaxCupDimension) {
        return make_error<SimplicialSet>(MathError::not_implemented);
    }
    // The only nondegenerate k-simplex is [1|...|1]. An inner face adds two neighbours to 0,
    // which is the degeneracy s_{i-1} of [1|...|1] two shorter.
    FaceTable faces;
    for (std::size_t k = 1; k <= n; ++k) {
        std::vector<SimplexRef> list;
        for (std::size_t i = 0; i <= k; ++i) {
            SimplexRef f = SimplexRef::nondegenerate(k - 1, 0);
            if (i != 0 && i != k) {
                for (std::size_t v = i; v < f.collapse.size(); ++v) {
                    f.collapse[v] -= 1;
                }
            }
            list.push_back(std::move(f));
        }
        faces.push_back({std::move(list)});
    }
    return make(1, std::move(faces));
}

auto SimplicialSet::chain_complex() const -> Result<ChainComplex> {
    if (vertices_ == 0) {
        return ChainComplex{};
    }
    std::vector<std::size_t> cells;
    std::vector<IntMatrix> boundaries;
    for (std::size_t n = 0; n <= faces_.size(); ++n) {
        if (count(n) > kMaxMatrixSize) {
            return make_error<ChainComplex>(MathError::not_implemented);
        }
        cells.push_back(count(n));
    }
    for (std::size_t n = 1; n <= faces_.size(); ++n) {
        IntMatrix d = IntMatrix::zero(count(n - 1), count(n));
        for (std::size_t s = 0; s < count(n); ++s) {
            for (std::size_t i = 0; i <= n; ++i) {
                const SimplexRef& f = faces_.at(n - 1).at(s).at(i);
                if (!f.degenerate()) {
                    BigInt& t = d.data.at(f.base).at(s);
                    t = t + number(i % 2 == 0 ? 1 : -1);
                }
            }
        }
        boundaries.push_back(std::move(d));
    }
    return ChainComplex::make(std::move(cells), std::move(boundaries));
}

// --- Cochains over Z/2 -------------------------------------------------------

auto coboundary(const SimplicialSet& x, const Cochain& u, std::size_t p) -> Result<Cochain> {
    if (u.size() != x.count(p)) {
        return make_error<Cochain>(MathError::domain_error);
    }
    if (std::cmp_greater(p, x.top())) {
        return Cochain{};  // no simplices above the top, and p + 1 may not fit
    }
    Cochain out(x.count(p + 1), 0);
    return try_for_each(std::views::iota(0UZ, out.size()), [&](std::size_t s) -> Result<void> {
        const auto simplex = SimplexRef::nondegenerate(p + 1, s);
        return try_for_each(std::views::iota(0UZ, p + 1 + 1), [&](std::size_t i) -> Result<void> {
            return x.face(simplex, i).transform([&](const auto& f) {
                if (!f.degenerate()) {
                    out[s] = static_cast<std::uint8_t>(out[s] ^ (u[f.base] & 1U));
                }
            });
        });
    }).and_then([&]() -> Result<Cochain> { return std::move(out); });
}

auto cup_i(const SimplicialSet& x, const Cochain& u, std::size_t p, const Cochain& v,
           std::size_t q, std::size_t i) -> Result<Cochain> {
    if (u.size() != x.count(p) || v.size() != x.count(q) || i > std::min(p, q)) {
        return make_error<Cochain>(MathError::domain_error);
    }
    const std::size_t n = p + q - i;
    if (n > kMaxCupDimension) {
        return make_error<Cochain>(MathError::not_implemented);
    }
    Cochain out(x.count(n), 0);
    // The value of w on the face of the simplex without the listed vertices (increasing).
    const auto value = [&](std::size_t s, const std::vector<std::size_t>& removed,
                           const Cochain& w) -> unsigned {
        SimplexRef f = SimplexRef::nondegenerate(n, s);
        for (auto at = removed.rbegin(); at != removed.rend(); ++at) {
            const auto next = x.face(f, *at);
            if (!next) {
                return 0U;
            }
            f = *next;
        }
        return f.degenerate() ? 0U : w[f.base] & 1U;
    };
    for (std::uint32_t mask = 0; !out.empty() && mask < (1U << (n + 1)); ++mask) {
        if (static_cast<std::size_t>(std::popcount(mask)) != n - i) {
            continue;
        }
        std::vector<std::size_t> even;
        std::vector<std::size_t> odd;
        std::size_t position = 0;
        for (std::size_t vertex = 0; vertex <= n; ++vertex) {
            if (((mask >> vertex) & 1U) != 0) {
                ++position;
                ((vertex + position) % 2 == 0 ? even : odd).push_back(vertex);
            }
        }
        if (even.size() != n - p || odd.size() != n - q) {
            continue;
        }
        for (std::size_t s = 0; s < out.size(); ++s) {
            out[s] = static_cast<std::uint8_t>(out[s] ^ (value(s, even, u) & value(s, odd, v)));
        }
    }
    return out;
}

auto steenrod_square(const SimplicialSet& x, const Cochain& u, std::size_t p, std::size_t k)
    -> Result<Cochain> {
    const auto d = coboundary(x, u, p);
    if (!d || !zero_cochain(*d)) {
        return make_error<Cochain>(MathError::domain_error);
    }
    if (p > kMaxCupDimension || k > kMaxCupDimension) {
        return make_error<Cochain>(MathError::not_implemented);
    }
    if (k > p) {
        return Cochain(x.count(p + k), 0);
    }
    return cup_i(x, u, p, u, p, p - k);
}

auto is_coboundary(const SimplicialSet& x, const Cochain& u, std::size_t p) -> Result<bool> {
    if (u.size() != x.count(p)) {
        return make_error<bool>(MathError::domain_error);
    }
    return coboundaries(x, p).and_then([&](const auto& image) -> Result<bool> {
        Cochain v = u;
        Cochain none;
        image.reduce(v, none);
        return zero_cochain(v);
    });
}

auto cohomology_basis(const SimplicialSet& x, std::size_t p) -> Result<std::vector<Cochain>> {
    using Out = std::vector<Cochain>;
    if (x.count(p) > kMaxMatrixSize) {
        return make_error<Out>(MathError::not_implemented);
    }
    return coboundaries(x, p).and_then([&](auto span) -> Result<Out> {
        BitEchelon images;
        Out out;
        Cochain none;
        return try_for_each(std::views::iota(0UZ, x.count(p)), [&](std::size_t s) -> Result<void> {
            Cochain e(x.count(p), 0);
            e[s] = 1;
            return coboundary(x, e, p).transform([&](auto image) {
                Cochain tag = e;
                // A dependency among the images is a cocycle; keep it if it is new modulo coboundaries.
                if (!images.insert(std::move(image), tag) && span.insert(tag, none)) {
                    out.push_back(std::move(tag));
                }
            });
        }).and_then([&]() -> Result<Out> { return std::move(out); });
    });
}

// --- Maps, cones and the Hopf invariant --------------------------------------

auto mapping_cone(const SimplicialComplex& from, const SimplicialComplex& to,
                  const std::vector<std::size_t>& images) -> Result<SimplicialComplex> {
    const auto source = from.vertices();
    const auto target = to.vertices();
    if (images.size() != source.size() || target.empty() ||
        !std::ranges::all_of(images, [&](std::size_t v) {
            return std::ranges::binary_search(target, v);
        })) {
        return make_error<SimplicialComplex>(MathError::domain_error);
    }
    const auto position = [&](std::size_t v) {
        return static_cast<std::size_t>(std::ranges::lower_bound(source, v) - source.begin());
    };
    const std::size_t offset = target.back() + 1;
    const std::size_t apex = offset + source.size();
    std::vector<Simplex> facets = to.facets();
    for (const Simplex& s : from.facets()) {
        // Vertices ordered so that the map is monotone.
        std::vector<std::pair<std::size_t, std::size_t>> ordered;
        Simplex image;
        for (const std::size_t v : s) {
            const std::size_t at = position(v);
            ordered.emplace_back(images[at], at);
            image.push_back(images[at]);
        }
        std::ranges::sort(ordered);
        std::ranges::sort(image);
        image.erase(std::ranges::unique(image).begin(), image.end());
        if (!to.index_of(image)) {
            return make_error<SimplicialComplex>(MathError::domain_error);
        }
        for (std::size_t i = 0; i < ordered.size(); ++i) {
            std::set<std::size_t> cell;
            for (std::size_t j = 0; j <= i; ++j) {
                cell.insert(ordered[j].first);
            }
            for (std::size_t j = i; j < ordered.size(); ++j) {
                cell.insert(offset + ordered[j].second);
            }
            facets.emplace_back(cell.begin(), cell.end());
        }
        Simplex cone;
        for (const std::size_t v : s) {
            cone.push_back(offset + position(v));
        }
        cone.push_back(apex);
        facets.push_back(std::move(cone));
    }
    return SimplicialComplex::from_facets(std::move(facets));
}

auto hopf_invariant(const SimplicialComplex& cone, std::size_t n) -> Result<BigInt> {
    if (n == 0 || n > kMaxSimplexSize) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return cone.chain_complex().and_then([&](const auto& chains) -> Result<BigInt> {
        const int degree = static_cast<int>(n);
        return zip_results(cohomology(chains, degree), cohomology(chains, 2 * degree)).and_then(unpacked([&](const auto& low, const auto& high) -> Result<BigInt> {
            if (low.orders != Chain{BigInt{}} || high.orders != Chain{BigInt{}}) {
                return make_error<BigInt>(MathError::domain_error);
            }
            const Chain& a = low.generators.front();
            return cup_product(cone, a, degree, a, degree).and_then([&](const auto& square) { return class_of(high, square); }).and_then([&](const auto& coefficients) -> Result<BigInt> { return coefficients.front(); });
        }));
    });
}

// --- Pairs and Hurewicz ------------------------------------------------------

auto pair_sequence(const SimplicialComplex& x, const SimplicialComplex& a, std::uint32_t p)
    -> Result<PairSequence> {
    return zip_results(x.chain_complex(), a.chain_complex(), relative_chain_complex(x, a)).and_then(unpacked([&](const auto& whole, const auto& part, const auto& relative) -> Result<PairSequence> {
        PairSequence out{p, {}, {}};
        // The column of a map: the class in `into` of a chain.
        const auto matrix = [](const ModGroup& into, const std::vector<Chain>& images)
            -> Result<ModMatrix> {
            ModMatrix m(into.rank(), std::vector<std::uint32_t>(images.size(), 0));
            return try_for_each(std::views::iota(0UZ, images.size()), [&](std::size_t c) -> Result<void> {
                return class_of_mod(into, images[c]).transform([&](const auto& coefficients) {
                    for (std::size_t r = 0; r < m.size(); ++r) {
                        m[r][c] = residue(coefficients[r]);
                    }
                });
            }).and_then([&]() -> Result<ModMatrix> { return std::move(m); });
        };
        std::optional<ModGroup> below;  // H_{n-1}(A)
        return try_for_each(std::views::iota(0, std::max<int>(0, x.dimension() + 1)), [&](int n) -> Result<void> {
            return zip_results(homology_mod(part, n, p), homology_mod(whole, n, p), homology_mod(relative, n, p)).and_then(unpacked([&](const auto& ha, const auto& hx, const auto& hr) -> Result<void> {
                // The cells of the relative complex are the faces of X outside A, in order.
                std::vector<std::size_t> outside;
                for (std::size_t s = 0; s < x.faces(n).size(); ++s) {
                    if (!a.index_of(x.faces(n)[s])) {
                        outside.push_back(s);
                    }
                }
                std::vector<Chain> included;
                for (const Chain& z : ha.generators) {
                    Chain image(x.faces(n).size());
                    for (std::size_t s = 0; s < z.size(); ++s) {
                        image.at(x.index_of(a.faces(n)[s]).value_or(0)) = z[s];
                    }
                    included.push_back(std::move(image));
                }
                std::vector<Chain> projected;
                for (const Chain& z : hx.generators) {
                    Chain image;
                    for (const std::size_t s : outside) {
                        image.push_back(z.at(s));
                    }
                    projected.push_back(std::move(image));
                }
                return zip_results(matrix(hx, included), matrix(hr, projected)).and_then(unpacked([&](const auto& i, const auto& j) -> Result<void> {
                    ModMatrix connecting;
                    const auto branch = [&]() -> Result<void> {
                        if (below) {
                            std::vector<Chain> boundaries;
                            return try_for_each(hr.generators, [&](const Chain& z) -> Result<void> {
                                Chain lift(x.faces(n).size());
                                for (std::size_t s = 0; s < outside.size(); ++s) {
                                    lift.at(outside[s]) = z.at(s);
                                }
                                return multiply(whole.boundary(n), lift).transform([&](const auto& d) {
                                    Chain in_a;
                                    for (const Simplex& s : a.faces(n - 1)) {
                                        in_a.push_back(d.at(x.index_of(s).value_or(0)));
                                    }
                                    boundaries.push_back(std::move(in_a));
                                });
                            }).and_then([&] { return matrix(*below, boundaries); }).transform(assign_to(connecting));
                        }
                        return {};
                    };
                    return branch().transform([&] {
                        out.dimensions.push_back({ha.rank(), hx.rank(), hr.rank()});
                        out.maps.push_back({i, j, std::move(connecting)});
                        below = ha;
                    });
                }));
            }));
        }).and_then([&]() -> Result<PairSequence> { return std::move(out); });
    }));
}

auto is_exact(const PairSequence& s) -> bool {
    if (s.p < 2 || s.maps.size() != s.dimensions.size()) {
        return false;
    }
    // The maps from the top degree down, in the order of the sequence: i, j, connecting.
    std::vector<ModMatrix> maps;
    std::size_t incoming = 0;  // rank of the connecting map from the degree above
    for (std::size_t n = s.dimensions.size(); n-- > 0;) {
        const auto& d = s.dimensions[n];
        const std::size_t i = mod_rank(s.maps[n][0], s.p);
        const std::size_t j = mod_rank(s.maps[n][1], s.p);
        const std::size_t c = mod_rank(s.maps[n][2], s.p);
        if (incoming + i != d[0] || i + j != d[1] || j + c != d[2]) {
            return false;
        }
        incoming = c;
        maps.insert(maps.end(), s.maps[n].begin(), s.maps[n].end());
    }
    // Ranks alone do not show that the compositions vanish.
    const auto vanishes = [&](const ModMatrix& after, const ModMatrix& before) {
        for (const auto& row : after) {
            const std::size_t cols = before.empty() ? 0 : before.front().size();
            for (std::size_t c = 0; c < cols; ++c) {
                std::uint64_t sum = 0;
                for (std::size_t k = 0; k < row.size() && k < before.size(); ++k) {
                    sum = (sum + std::uint64_t{row[k]} * before[k].at(c)) % s.p;
                }
                if (sum != 0) {
                    return false;
                }
            }
        }
        return true;
    };
    for (std::size_t k = 0; k + 1 < maps.size(); ++k) {
        if (!vanishes(maps.at(k + 1), maps.at(k))) {
            return false;
        }
    }
    return true;
}

auto hurewicz(const SimplicialComplex& k, std::size_t budget)
    -> Result<std::optional<HurewiczGroup>> {
    using Out = std::optional<HurewiczGroup>;
    return simply_connected(k, budget).and_then([&](const auto& simple) -> Result<Out> {
        if (simple != Triviality::trivial) {
            return make_error<Out>(simple == Triviality::nontrivial ? MathError::domain_error
                                                                     : MathError::not_implemented);
        }
        return k.chain_complex().and_then([&](const auto& chains) -> Result<Out> {
            return try_find_first(std::views::iota(2, std::max<int>(2, k.dimension() + 1)), [&](int n) -> Result<std::optional<Out>> {
                return homology(chains, n).and_then([&](const auto& h) -> Result<std::optional<Out>> {
                    if (!h.orders.empty()) {
                        return Out{HurewiczGroup{static_cast<std::size_t>(n), {h.rank(), h.torsion()}}};
                    }
                    return {};
                });
            }).and_then([&](auto decided) -> Result<Out> {
                if (decided) {
                    return *std::move(decided);
                }
                return Out{};
            });
        });
    });
}

// --- Minimal models ----------------------------------------------------------

auto sullivan_model(const CohomologyPresentation& h, std::size_t up_to) -> Result<MinimalModel> {
    const auto bad = [](MathError e) { return make_error<MinimalModel>(e); };
    if (std::ranges::any_of(h.degrees, [](std::size_t d) { return d < 2; })) {
        return bad(MathError::domain_error);
    }
    if (up_to > kMaxModelDegree || h.degrees.size() > kMaxModelBasis) {
        return bad(MathError::not_implemented);
    }
    std::vector<Element> relations;
    std::vector<std::size_t> relation_degrees;
    for (const GradedPolynomial& r : h.relations) {
        Element e;
        std::optional<std::size_t> degree;
        for (const GradedTerm& t : r) {
            std::size_t d = 0;
            for (const std::size_t g : t.factors) {
                if (g >= h.degrees.size() || h.degrees[g] > kMaxModelDegree) {
                    return bad(MathError::domain_error);
                }
                d += h.degrees[g];
            }
            if (degree && *degree != d) {
                return bad(MathError::domain_error);
            }
            degree = d;
            if (const auto n = normalize(t.factors, h.degrees)) {
                add_term(e, n->first,
                         n->second > 0 ? t.coefficient
                                       : BigRational::from_int(0).subtract(t.coefficient));
            }
        }
        if (!e.empty()) {
            relations.push_back(std::move(e));
            relation_degrees.push_back(degree.value_or(0));
        }
    }
    if (std::ranges::contains(relation_degrees, std::size_t{0})) {
        return bad(MathError::domain_error);  // 1 = 0
    }

    Model m;
    MinimalModel out;
    out.ranks.assign(up_to + 1, 0);
    const auto adjoin = [&](std::size_t degree, Element d, Element image) {
        GradedPolynomial printed;
        for (const auto& [w, c] : d) {
            printed.push_back({c, w});
        }
        out.generators.push_back({degree, std::move(printed)});
        ++out.ranks[degree];
        m.degrees.push_back(degree);
        m.differential.push_back(std::move(d));
        m.image.push_back(std::move(image));
    };
    for (std::size_t n = 2; n <= up_to; ++n) {
        // Surjective in degree n: a closed generator for every class not yet reached.
        auto reached = ideal(relations, relation_degrees, h.degrees, n);
        const auto closed = cycles(m, n);
        std::vector<Word> basis;
        if (!reached || !closed || !words_of(n, h.degrees, basis)) {
            return bad(MathError::not_implemented);
        }
        Element none;
        for (const Element& z : *closed) {
            reached->insert(image_of(m, z, h.degrees), none);
        }
        for (const Word& w : basis) {
            if (reached->insert(Element{{w, one()}}, none)) {
                adjoin(n, {}, Element{{w, one()}});
            }
        }
        // Injective in degree n + 1: a generator bounding each class sent to zero.
        const auto next = cycles(m, n + 1);
        const auto relations_next = ideal(relations, relation_degrees, h.degrees, n + 1);
        std::vector<Word> lower;
        if (!next || !relations_next || !words_of(n, m.degrees, lower)) {
            return bad(MathError::not_implemented);
        }
        Echelon bounded;
        for (const Word& w : lower) {
            bounded.insert(differential_of(m, w), none);
        }
        Echelon images;
        std::vector<Element> killed;
        for (const Element& z : *next) {
            Element value = image_of(m, z, h.degrees);
            Element ignored;
            relations_next->reduce(value, ignored);
            Element tag = z;
            if (!images.insert(std::move(value), tag)) {
                killed.push_back(std::move(tag));
            }
        }
        for (Element& z : killed) {
            if (bounded.insert(z, none)) {
                adjoin(n, std::move(z), {});
            }
        }
        if (m.degrees.size() > kMaxModelBasis) {
            return bad(MathError::not_implemented);
        }
    }
    return out;
}

// --- Homotopy groups of spheres ----------------------------------------------

auto sphere_homotopy_group(std::size_t i, std::size_t n) -> Result<AbelianGroup> {
    if (i == 0 || n == 0) {
        return make_error<AbelianGroup>(MathError::domain_error);
    }
    if (n == 1) {
        return group(i == 1 ? 1 : 0, {});
    }
    if (i < n) {
        return group(0, {});
    }
    const std::size_t k = i - n;
    if (k > kMaxStem) {
        return make_error<AbelianGroup>(MathError::not_implemented);
    }
    switch (k) {
        case 0:
            return group(1, {});
        case 1:
            return n == 2 ? group(1, {}) : group(0, {2});
        case 2:
            return group(0, {2});
        case 3:
            return n == 2   ? group(0, {2})
                   : n == 3 ? group(0, {12})
                   : n == 4 ? group(1, {12})
                            : group(0, {24});
        case 4:
            return n == 2   ? group(0, {12})
                   : n == 3 ? group(0, {2})
                   : n == 4 ? group(0, {2, 2})
                   : n == 5 ? group(0, {2})
                            : group(0, {});
        case 5:
            return n == 2   ? group(0, {2})
                   : n == 3 ? group(0, {2})
                   : n == 4 ? group(0, {2, 2})
                   : n == 5 ? group(0, {2})
                   : n == 6 ? group(1, {})
                            : group(0, {});
        case 6:
            return n == 2   ? group(0, {2})
                   : n == 3 ? group(0, {3})
                   : n == 4 ? group(0, {3, 24})
                            : group(0, {2});
        default:
            return n == 2   ? group(0, {3})
                   : n == 3 ? group(0, {15})
                   : n == 4 ? group(0, {15})
                   : n == 5 ? group(0, {30})
                   : n == 6 ? group(0, {60})
                   : n == 7 ? group(0, {120})
                   : n == 8 ? group(1, {120})
                            : group(0, {240});
    }
}

}  // namespace nimblecas::topology
