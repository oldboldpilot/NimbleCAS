// NimbleCAS permutation groups: Schreier-Sims, structure, character tables and Polya counting.
// @author Olumuyiwa Oluwasanmi

module nimblecas.permutation_group;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.finite_field;
import nimblecas.integers;

namespace nimblecas::permgroup {
namespace {

using u64 = std::uint64_t;
using Images = std::vector<Point>;

constexpr std::size_t kMaxColours = 64;
constexpr std::size_t kMaxContentStates = 1000000;
constexpr std::uint64_t kMaxColourCount = 1000000;

auto identity_images(std::size_t n) -> Images {
    return std::ranges::to<Images>(std::views::iota(Point{0}, static_cast<Point>(n)));
}
// a first, then b.
auto compose(const Images& a, const Images& b) -> Images {
    return std::ranges::to<Images>(a | std::views::transform([&](Point i) { return b[i]; }));
}
auto invert(const Images& a) -> Images {
    Images r(a.size());
    Point i = 0;
    for (const Point image : a) {
        r[image] = i++;
    }
    return r;
}
auto is_identity_images(const Images& a) -> bool {
    Point i = 0;
    return std::ranges::all_of(a, [&](Point image) { return image == i++; });
}

}  // namespace

namespace detail {

// A stabilizer chain over the whole base b_0 .. b_{n-1}: level i fixes b_0 .. b_{i-1}, and holds a
// representative t with b_i^t = p for every point p of the orbit of b_i.
struct Chain {
    struct Level {
        std::vector<std::optional<Images>> reps;
        std::vector<Images> inverses;  // of the representatives, for sifting in place
        std::vector<Point> orbit;
        std::vector<Images> generators;
    };
    std::vector<Point> base;
    std::vector<Level> levels;

    // `first` lists the points that head the base; the others follow in ascending order.
    explicit Chain(std::size_t n, std::span<const Point> first = {}) {
        std::vector<bool> used(n, false);
        const auto take = [&](Point p) {
            if (!used[p]) {
                used[p] = true;
                base.push_back(p);
            }
        };
        std::ranges::for_each(first, take);
        std::ranges::for_each(std::views::iota(Point{0}, static_cast<Point>(n)), take);
        for (const Point b : base) {
            Level level{.reps = std::vector<std::optional<Images>>(n),
                        .inverses = std::vector<Images>(n), .orbit = {b}, .generators = {}};
            level.reps[b] = identity_images(n);
            level.inverses[b] = identity_images(n);
            levels.push_back(std::move(level));
        }
    }

    [[nodiscard]] auto contains(std::size_t from, Images g) const -> bool {
        for (auto i = from; i < levels.size(); ++i) {
            const Point image = g[base[i]];
            if (image == base[i]) {
                continue;
            }
            if (!levels[i].reps[image]) {
                return false;
            }
            const Images& back = levels[i].inverses[image];
            for (Point& x : g) {
                x = back[x];
            }
        }
        return is_identity_images(g);
    }

    // Knuth's incremental Schreier-Sims: g, which fixes the first i base points, joins level i.
    auto add(std::size_t i, const Images& g) -> void {
        if (contains(i, g)) {
            return;
        }
        auto& level = levels[i];
        level.generators.push_back(g);
        const std::size_t known = level.orbit.size();
        for (std::size_t k = 0; k < known; ++k) {
            extend(i, compose(*level.reps[level.orbit[k]], g));
        }
    }
    // h is an element of the group of level i.
    auto extend(std::size_t i, const Images& h) -> void {
        auto& level = levels[i];
        const Point image = h[base[i]];
        if (!level.reps[image]) {
            level.reps[image] = h;
            level.inverses[image] = invert(h);
            level.orbit.push_back(image);
            for (std::size_t s = 0; s < level.generators.size(); ++s) {
                extend(i, compose(h, level.generators[s]));
            }
            return;
        }
        const Images schreier = compose(h, level.inverses[image]);
        if (!is_identity_images(schreier)) {
            add(i + 1, schreier);
        }
    }

    [[nodiscard]] auto order() const -> BigInt {
        BigInt r = BigInt::from_u64(1);
        for (const auto& level : levels) {
            r = r.multiply(BigInt::from_u64(level.orbit.size()));
        }
        return r;
    }
};

}  // namespace detail

namespace {

using detail::Chain;

// Collects the generators of a subgroup, keeping only those that enlarge it.
struct Builder {
    std::shared_ptr<Chain> chain;
    std::vector<Images> generators;

    explicit Builder(std::size_t n) : chain(std::make_shared<Chain>(n)) {}
    auto add(const Images& g) -> bool {
        if (chain->contains(0, g)) {
            return false;
        }
        chain->add(0, g);
        generators.push_back(g);
        return true;
    }
};

auto small_order(const BigInt& order) -> bool {
    return order <= BigInt::from_u64(kMaxElements);
}

// v < 2^64.
auto to_u64(const BigInt& v) -> u64 {
    u64 r = 0;
    for (const char c : v.to_string()) {
        r = 10 * r + static_cast<u64>(c - '0');
    }
    return r;
}

auto element_order_small(const Permutation& g) -> u64 {
    u64 r = 1;
    for (const auto& [length, count] : g.cycle_type()) {
        r = std::lcm(r, static_cast<u64>(length));
    }
    return r;
}

// Division for divisors that are not 0 by the course of the computation. It is total: a = q b + r
// holds for b = 0 too, with the quotient 0 and the remainder a.
auto quotient(const BigInt& a, const BigInt& b) -> BigInt { return a.divide(b).value_or(BigInt{}); }
auto remainder(const BigInt& a, const BigInt& b) -> BigInt { return a.mod(b).value_or(a); }

// g^m for m >= 0 of any size: each cycle turns by m modulo its length.
auto big_power(const Permutation& g, const BigInt& m) -> Images {
    Images r = g.images();
    Point i = 0;
    for (Point& image : r) {
        image = i++;
    }
    for (const auto& cycle : g.cycles()) {
        const u64 length = cycle.size();
        const u64 turn = to_u64(remainder(m, BigInt::from_u64(length)));
        auto source = cycle.begin();
        auto target = cycle.begin() + static_cast<std::ptrdiff_t>(turn);
        for (; source != cycle.end(); ++source, ++target) {
            if (target == cycle.end()) {
                target = cycle.begin();
            }
            r[*source] = *target;
        }
    }
    return r;
}

// All elements of the group of a chain, ascending.
auto enumerate(const Chain& chain, std::size_t n) -> std::vector<Images> {
    std::vector<Images> all{identity_images(n)};
    for (const auto& level : chain.levels) {
        if (level.orbit.size() == 1) {
            continue;
        }
        std::vector<Images> next;
        next.reserve(all.size() * level.orbit.size());
        for (const Point p : level.orbit) {
            for (const Images& g : all) {
                next.push_back(compose(*level.reps[p], g));
            }
        }
        all = std::move(next);
    }
    std::ranges::sort(all);
    return all;
}

auto index_in(const std::vector<Images>& sorted, const Images& g) -> std::size_t {
    return static_cast<std::size_t>(std::ranges::lower_bound(sorted, g) - sorted.begin());
}

// ---- Linear algebra over F_p, p < 2^32 --------------------------------------------------------

using Vector = std::vector<u64>;
using Rows = std::vector<Vector>;

struct Mod {
    u64 p;
    [[nodiscard]] auto add(u64 a, u64 b) const -> u64 { return (a + b) % p; }
    [[nodiscard]] auto sub(u64 a, u64 b) const -> u64 { return (a + p - b) % p; }
    [[nodiscard]] auto mul(u64 a, u64 b) const -> u64 { return (a * b) % p; }
    [[nodiscard]] auto pow(u64 a, u64 e) const -> u64 {
        u64 r = 1;
        for (; e > 0; e >>= 1U, a = mul(a, a)) {
            if ((e & 1U) != 0) {
                r = mul(r, a);
            }
        }
        return r;
    }
    [[nodiscard]] auto inv(u64 a) const -> u64 { return pow(a, p - 2); }
    // row <- row - c * other
    auto eliminate(Vector& row, u64 c, const Vector& other) const -> void {
        for (auto&& [a, b] : std::views::zip(row, other)) {
            a = sub(a, mul(c, b));
        }
    }
    [[nodiscard]] auto dot(const Vector& a, const Vector& b) const -> u64 {
        u64 r = 0;
        for (auto&& [x, y] : std::views::zip(a, b)) {
            r = add(r, mul(x, y));
        }
        return r;
    }
};

// Reduced row echelon form; returns the pivot columns. Zero rows are dropped.
auto reduce_rows(const Mod& f, Rows& rows) -> std::vector<std::size_t> {
    std::vector<std::size_t> pivots;
    const std::size_t width = rows.empty() ? 0 : rows.front().size();
    std::size_t rank = 0;
    for (std::size_t column = 0; column < width && rank < rows.size(); ++column) {
        std::size_t found = rank;
        while (found < rows.size() && rows[found][column] == 0) {
            ++found;
        }
        if (found == rows.size()) {
            continue;
        }
        std::swap(rows[rank], rows[found]);
        const u64 scale = f.inv(rows[rank][column]);
        for (u64& a : rows[rank]) {
            a = f.mul(a, scale);
        }
        for (std::size_t r = 0; r < rows.size(); ++r) {
            if (r != rank && rows[r][column] != 0) {
                f.eliminate(rows[r], rows[r][column], rows[rank]);
            }
        }
        pivots.push_back(column);
        ++rank;
    }
    rows.resize(rank);
    return pivots;
}

// A basis of { v : m v = 0 } for a square matrix.
auto null_space(const Mod& f, Rows m) -> Rows {
    const std::size_t n = m.size();
    const auto pivots = reduce_rows(f, m);
    Rows basis;
    for (std::size_t free = 0; free < n; ++free) {
        if (std::ranges::contains(pivots, free)) {
            continue;
        }
        Vector v(n, 0);
        v[free] = 1;
        for (auto&& [row, pivot] : std::views::zip(m, pivots)) {
            v[pivot] = f.sub(0, row[free]);
        }
        basis.push_back(std::move(v));
    }
    return basis;
}

// det(x I - a), constant term first, by Faddeev-LeVerrier; needs p > the size of a.
auto characteristic_polynomial(const Mod& f, const Rows& a) -> Vector {
    const std::size_t n = a.size();
    Vector c(n + 1, 0);
    c.back() = 1;
    Rows m(n, Vector(n, 0));
    for (std::size_t k = 1; k <= n; ++k) {
        // m_k = a m_{k-1} + c_{n-k+1} I, and c_{n-k} = -tr(a m_k) / k.
        Rows next(n, Vector(n, 0));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t l = 0; l < n; ++l) {
                    next[i][j] = f.add(next[i][j], f.mul(a[i][l], m[l][j]));
                }
            }
        }
        const std::size_t top = n + 1 - k;
        for (std::size_t i = 0; i < n; ++i) {
            next[i][i] = f.add(next[i][i], c[top]);
        }
        m = std::move(next);
        u64 trace = 0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t l = 0; l < n; ++l) {
                trace = f.add(trace, f.mul(a[i][l], m[l][i]));
            }
        }
        const std::size_t degree = n - k;
        c[degree] = f.mul(f.sub(0, trace), f.inv(static_cast<u64>(k)));
    }
    return c;
}

// The e-th cyclotomic polynomial, constant term first.
auto cyclotomic_polynomial(std::size_t e) -> std::vector<std::int64_t> {
    std::map<std::size_t, std::vector<std::int64_t>> known;
    for (std::size_t d = 1; d <= e; ++d) {
        if (e % d != 0) {
            continue;
        }
        std::vector<std::int64_t> value(d + 1, 0);
        value.front() = -1;
        value.back() = 1;
        for (const auto& [k, phi] : known) {
            if (d % k != 0) {
                continue;
            }
            // Exact division of value by the monic phi.
            std::vector<std::int64_t> quotient(value.size() - phi.size() + 1, 0);
            for (std::size_t shift = quotient.size(); shift-- > 0;) {
                const auto window = std::span{value}.subspan(shift, phi.size());
                const std::int64_t top = window.back();
                quotient[shift] = top;
                for (auto&& [a, b] : std::views::zip(window, phi)) {
                    a -= top * b;
                }
            }
            value = std::move(quotient);
        }
        known.emplace(d, std::move(value));
    }
    return known.at(e);
}

auto totient(std::size_t e) -> std::size_t {
    std::size_t count = 0;
    for (std::size_t k = 1; k <= e; ++k) {
        count += std::gcd(k, e) == 1 ? 1U : 0U;
    }
    return count;
}

auto prime_divisors(u64 n) -> std::vector<std::pair<u64, std::uint32_t>> {
    std::vector<std::pair<u64, std::uint32_t>> out;
    for (u64 d = 2; d * d <= n; ++d) {
        if (n % d == 0) {
            out.emplace_back(d, 0);
            while (n % d == 0) {
                n /= d;
                ++out.back().second;
            }
        }
    }
    if (n > 1) {
        out.emplace_back(n, 1);
    }
    return out;
}

}  // namespace

// ---- Permutation ------------------------------------------------------------------------------

auto Permutation::make(std::vector<Point> images) -> Result<Permutation> {
    if (images.size() > kMaxPoints) {
        return make_error<Permutation>(MathError::overflow);
    }
    std::vector<bool> seen(images.size(), false);
    for (const Point image : images) {
        if (image >= images.size() || seen[image]) {
            return make_error<Permutation>(MathError::domain_error);
        }
        seen[image] = true;
    }
    return Permutation{std::move(images)};
}

auto Permutation::identity(std::size_t n) -> Result<Permutation> {
    if (n > kMaxPoints) {
        return make_error<Permutation>(MathError::overflow);
    }
    return Permutation{identity_images(n)};
}

auto Permutation::from_cycles(std::size_t n, const std::vector<std::vector<Point>>& cycles)
    -> Result<Permutation> {
    if (n > kMaxPoints) {
        return make_error<Permutation>(MathError::overflow);
    }
    Images images = identity_images(n);
    std::vector<bool> seen(n, false);
    for (const auto& cycle : cycles) {
        for (const Point p : cycle) {
            if (p >= n || seen[p]) {
                return make_error<Permutation>(MathError::domain_error);
            }
            seen[p] = true;
        }
        auto next = cycle.begin();
        for (const Point p : cycle) {
            ++next;
            images[p] = next == cycle.end() ? cycle.front() : *next;
        }
    }
    return Permutation{std::move(images)};
}

auto Permutation::image(Point i) const -> Result<Point> {
    if (i >= images_.size()) {
        return make_error<Point>(MathError::domain_error);
    }
    return images_[i];
}
auto Permutation::is_identity() const -> bool { return is_identity_images(images_); }

auto Permutation::then(const Permutation& next) const -> Result<Permutation> {
    if (next.degree() != degree()) {
        return make_error<Permutation>(MathError::domain_error);
    }
    return Permutation{compose(images_, next.images_)};
}
auto Permutation::inverse() const -> Permutation { return Permutation{invert(images_)}; }

auto Permutation::power(std::int64_t k) const -> Permutation {
    const BigInt exponent = BigInt::from_i64(k);
    return k >= 0 ? Permutation{big_power(*this, exponent)}
                  : Permutation{big_power(inverse(), exponent.negate())};
}

auto Permutation::conjugate_by(const Permutation& h) const -> Result<Permutation> {
    if (h.degree() != degree()) {
        return make_error<Permutation>(MathError::domain_error);
    }
    return Permutation{compose(compose(invert(h.images_), images_), h.images_)};
}

auto Permutation::cycles() const -> std::vector<std::vector<Point>> {
    std::vector<std::vector<Point>> out;
    std::vector<bool> seen(images_.size(), false);
    for (Point start = 0; start < images_.size(); ++start) {
        if (seen[start] || images_[start] == start) {
            continue;
        }
        std::vector<Point> cycle;
        for (Point p = start; !seen[p]; p = images_[p]) {
            seen[p] = true;
            cycle.push_back(p);
        }
        out.push_back(std::move(cycle));
    }
    return out;
}

auto Permutation::cycle_type() const -> std::map<std::size_t, std::size_t> {
    std::map<std::size_t, std::size_t> type;
    std::size_t moved = 0;
    for (const auto& cycle : cycles()) {
        ++type[cycle.size()];
        moved += cycle.size();
    }
    if (moved < degree()) {
        type[1] = degree() - moved;
    }
    return type;
}

auto Permutation::order() const -> BigInt {
    BigInt r = BigInt::from_u64(1);
    for (const auto& [length, count] : cycle_type()) {
        const BigInt l = BigInt::from_u64(length);
        r = quotient(r.multiply(l), BigInt::gcd(r, l));
    }
    return r;
}

auto Permutation::sign() const -> int {
    std::size_t transpositions = 0;
    for (const auto& cycle : cycles()) {
        transpositions += cycle.size() - 1;
    }
    return transpositions % 2 == 0 ? 1 : -1;
}

auto Permutation::to_string() const -> std::string {
    std::string out;
    for (const auto& cycle : cycles()) {
        out += '(';
        for (const Point p : cycle) {
            out += std::format("{}{}", out.back() == '(' ? "" : " ", p);
        }
        out += ')';
    }
    return out.empty() ? "()" : out;
}

// ---- Group ------------------------------------------------------------------------------------

namespace {

auto images_of(const std::vector<Permutation>& list) -> std::vector<Images> {
    return std::ranges::to<std::vector<Images>>(
        list | std::views::transform([](const Permutation& g) { return g.images(); }));
}

}  // namespace

// Permutations from images that are bijections by their construction, and groups from permutations
// of one admitted degree: nothing is left that make could refuse.
struct detail::Trusted {
    static auto permutation(Images images) -> Permutation { return Permutation{std::move(images)}; }
    static auto group(std::size_t degree, std::vector<Permutation> generators) -> Group {
        auto chain = std::make_shared<Chain>(degree);
        for (const Permutation& g : generators) {
            chain->add(0, g.images());
        }
        return Group{degree, std::move(generators), std::move(chain)};
    }
};

namespace {
auto wrap(const Images& images) -> Permutation { return detail::Trusted::permutation(images); }
auto wrap_all(const std::vector<Images>& list) -> std::vector<Permutation> {
    return std::ranges::to<std::vector<Permutation>>(list | std::views::transform(wrap));
}
// The least generating list is not sought: redundant elements are dropped in order.
auto subgroup(std::size_t degree, const std::vector<Images>& generators) -> Group {
    Builder builder(degree);
    for (const Images& g : generators) {
        builder.add(g);
    }
    return detail::Trusted::group(degree, wrap_all(builder.generators));
}
// g^-1 x g
auto conjugate(const Images& x, const Images& g) -> Images { return compose(compose(invert(g), x), g); }
// The points reached from p, ascending.
auto orbit_of(const std::vector<Permutation>& generators, std::size_t degree, Point p) -> std::vector<Point> {
    std::vector<Point> found{p};
    std::vector<bool> seen(degree, false);
    seen[p] = true;
    for (std::size_t head = 0; head < found.size(); ++head) {
        for (const Permutation& g : generators) {
            const Point q = g.images()[found[head]];
            if (!seen[q]) {
                seen[q] = true;
                found.push_back(q);
            }
        }
    }
    std::ranges::sort(found);
    return found;
}
// The smallest normal subgroup of g with the elements, which lie in g.
auto closure_of(const Group& g, const std::vector<Images>& elements) -> Group {
    Builder closure(g.degree());
    for (const Images& x : elements) {
        closure.add(x);
    }
    const auto conjugators = images_of(g.generators());
    for (std::size_t head = 0; head < closure.generators.size(); ++head) {
        for (const Images& c : conjugators) {
            closure.add(conjugate(closure.generators[head], c));
        }
    }
    return detail::Trusted::group(g.degree(), wrap_all(closure.generators));
}
// The subgroup generated by the commutators of h and k, of the same degree.
auto commutators_of(const Group& h, const Group& k) -> Group {
    std::vector<Images> commutators;
    for (const Images& a : images_of(h.generators())) {
        for (const Images& b : images_of(k.generators())) {
            commutators.push_back(compose(compose(invert(a), invert(b)), compose(a, b)));
        }
    }
    std::vector<Permutation> joined = h.generators();
    joined.insert(joined.end(), k.generators().begin(), k.generators().end());
    return closure_of(detail::Trusted::group(h.degree(), std::move(joined)), commutators);
}
}  // namespace

auto Group::make(std::size_t degree, std::vector<Permutation> generators) -> Result<Group> {
    if (degree > kMaxGroupPoints) {
        return make_error<Group>(MathError::overflow);
    }
    if (!std::ranges::all_of(generators,
                             [degree](const Permutation& g) { return g.degree() == degree; })) {
        return make_error<Group>(MathError::domain_error);
    }
    return detail::Trusted::group(degree, std::move(generators));
}

auto Group::order() const -> BigInt { return chain_->order(); }

auto Group::contains(const Permutation& g) const -> bool {
    return g.degree() == degree_ && chain_->contains(0, g.images());
}

auto Group::base() const -> std::vector<Point> {
    std::vector<Point> out;
    for (auto&& [point, level] : std::views::zip(chain_->base, chain_->levels)) {
        if (level.orbit.size() > 1) {
            out.push_back(point);
        }
    }
    return out;
}

auto Group::strong_generators() const -> std::vector<Permutation> {
    std::set<Images> all;
    for (const auto& level : chain_->levels) {
        all.insert(level.generators.begin(), level.generators.end());
    }
    return wrap_all(std::ranges::to<std::vector<Images>>(all));
}

auto Group::word(const Permutation& g) const -> Result<std::vector<std::size_t>> {
    using Word = std::vector<std::size_t>;
    if (!contains(g)) {
        return make_error<Word>(MathError::domain_error);
    }
    if (!small_order(order())) {
        return make_error<Word>(MathError::not_implemented);
    }
    // Breadth first over the Cayley graph; positive words suffice in a finite group.
    struct Step {
        Images element;
        std::size_t parent;
        std::size_t generator;
    };
    std::vector<Step> steps{{identity_images(degree_), 0, 0}};
    std::set<Images> seen{steps.front().element};
    const auto generators = images_of(generators_);
    for (std::size_t head = 0; head < steps.size(); ++head) {
        if (steps[head].element == g.images()) {
            Word word;
            for (std::size_t at = head; at != 0; at = steps[at].parent) {
                word.push_back(steps[at].generator);
            }
            std::ranges::reverse(word);
            return word;
        }
        std::size_t label = 1;
        for (const Images& s : generators) {
            Images next = compose(steps[head].element, s);
            if (seen.insert(next).second) {
                steps.push_back({std::move(next), head, label});
            }
            ++label;
        }
    }
    return make_error<Word>(MathError::domain_error);  // not reached: g is in the group
}

auto Group::orbit(Point p) const -> Result<std::vector<Point>> {
    if (p >= degree_) {
        return make_error<std::vector<Point>>(MathError::domain_error);
    }
    return orbit_of(generators_, degree_, p);
}

auto Group::orbits() const -> std::vector<std::vector<Point>> {
    std::vector<std::vector<Point>> out;
    std::vector<bool> seen(degree_, false);
    for (Point p = 0; p < degree_; ++p) {
        if (!seen[p]) {
            out.push_back(orbit_of(generators_, degree_, p));
            for (const Point q : out.back()) {
                seen[q] = true;
            }
        }
    }
    return out;
}

auto Group::is_transitive() const -> bool { return orbits().size() == 1; }

auto Group::stabilizer(std::span<const Point> points) const -> Result<Group> {
    if (!std::ranges::all_of(points, [this](Point p) { return p < degree_; })) {
        return make_error<Group>(MathError::domain_error);
    }
    // A chain whose base starts with the points: the levels below them generate the stabilizer.
    const std::set<Point> fixed(points.begin(), points.end());
    const auto first = std::ranges::to<std::vector<Point>>(fixed);
    Chain chain(degree_, first);
    for (const Permutation& g : generators_) {
        chain.add(0, g.images());
    }
    std::vector<Images> below;
    for (const auto& level : chain.levels | std::views::drop(first.size())) {
        below.insert(below.end(), level.generators.begin(), level.generators.end());
    }
    return subgroup(degree_, below);
}

auto Group::random_element(std::uint64_t seed) const -> Permutation {
    std::mt19937_64 random(seed);
    Images g = identity_images(degree_);
    for (const auto& level : chain_->levels) {
        const u64 size = level.orbit.size();
        // Rejection keeps the draw uniform.
        const u64 limit = std::numeric_limits<u64>::max() - std::numeric_limits<u64>::max() % size;
        u64 draw = random();
        while (draw >= limit) {
            draw = random();
        }
        const u64 at = draw % size;
        g = compose(*level.reps[level.orbit[at]], g);
    }
    return wrap(g);
}

auto Group::elements() const -> Result<std::vector<Permutation>> {
    if (!small_order(order())) {
        return make_error<std::vector<Permutation>>(MathError::not_implemented);
    }
    return wrap_all(enumerate(*chain_, degree_));
}

auto Group::is_subgroup(const Group& h) const -> bool {
    return h.degree_ == degree_ && std::ranges::all_of(h.generators_, [this](const Permutation& g) {
               return contains(g);
           });
}

auto Group::is_normal(const Group& h) const -> Result<bool> {
    if (!is_subgroup(h)) {
        return make_error<bool>(MathError::domain_error);
    }
    return std::ranges::all_of(h.generators_, [&](const Permutation& x) {
        return std::ranges::all_of(generators_, [&](const Permutation& g) {
            return h.chain_->contains(0, conjugate(x.images(), g.images()));
        });
    });
}

auto Group::normal_closure(const std::vector<Permutation>& elements) const -> Result<Group> {
    if (!std::ranges::all_of(elements, [this](const Permutation& x) { return contains(x); })) {
        return make_error<Group>(MathError::domain_error);
    }
    return closure_of(*this, images_of(elements));
}

auto Group::commutator_subgroup(const Group& h, const Group& k) const -> Result<Group> {
    if (!is_subgroup(h) || !is_subgroup(k)) {
        return make_error<Group>(MathError::domain_error);
    }
    return commutators_of(h, k);
}

auto Group::derived_subgroup() const -> Group { return commutators_of(*this, *this); }

auto Group::derived_series() const -> std::vector<Group> {
    std::vector<Group> series{*this};
    for (Group next = derived_subgroup(); next.order() != series.back().order();
         next = next.derived_subgroup()) {
        series.push_back(next);
    }
    return series;
}

auto Group::lower_central_series() const -> std::vector<Group> {
    std::vector<Group> series{*this};
    for (Group next = derived_subgroup(); next.order() != series.back().order();
         next = commutators_of(series.back(), *this)) {
        series.push_back(next);
    }
    return series;
}

auto Group::is_abelian() const -> bool {
    return std::ranges::all_of(generators_, [this](const Permutation& a) {
        return std::ranges::all_of(generators_, [&](const Permutation& b) {
            return compose(a.images(), b.images()) == compose(b.images(), a.images());
        });
    });
}

auto Group::is_solvable() const -> bool {
    return derived_series().back().order() == BigInt::from_u64(1);
}
auto Group::is_nilpotent() const -> bool {
    return lower_central_series().back().order() == BigInt::from_u64(1);
}

auto Group::is_simple() const -> Result<bool> {
    const BigInt size = order();
    if (size == BigInt::from_u64(1)) {
        return false;
    }
    if (is_abelian()) {
        return integers::primality(size).transform(
            [](integers::Primality kind) { return kind != integers::Primality::not_prime; });
    }
    if (derived_subgroup().order() != size) {
        return false;
    }
    return conjugacy_classes().transform([&](const std::vector<ConjugacyClass>& classes) {
        return std::ranges::all_of(classes, [&](const ConjugacyClass& c) {
            return c.representative.is_identity() || closure_of(*this, {c.representative.images()}).order() == size;
        });
    });
}

auto Group::composition_series() const -> Result<std::vector<Group>> {
    using Series = std::vector<Group>;
    const Group trivial = detail::Trusted::group(degree_, {});
    const auto derived = derived_series();
    if (derived.back().order() == BigInt::from_u64(1)) {
        // Refine each abelian quotient D_i / D_{i+1} into steps of prime index.
        Series series{trivial};
        for (const Group& above : derived | std::views::reverse) {
            for (const Permutation& generator : above.generators_) {
                while (!series.back().contains(generator)) {
                    // The order of the generator modulo the subgroup reached, a divisor of its own.
                    BigInt m = generator.order();
                    std::set<u64> primes;
                    for (const auto& [length, count] : generator.cycle_type()) {
                        for (const auto& [p, e] : prime_divisors(length)) {
                            primes.insert(p);
                        }
                    }
                    for (const u64 p : primes) {
                        const BigInt bp = BigInt::from_u64(p);
                        while (remainder(m, bp).is_zero() &&
                               series.back().chain_->contains(0, big_power(generator, quotient(m, bp)))) {
                            m = quotient(m, bp);
                        }
                    }
                    const u64 p = *std::ranges::find_if(primes, [&](u64 q) {
                        return remainder(m, BigInt::from_u64(q)).is_zero();
                    });
                    std::vector<Permutation> next = series.back().generators_;
                    next.push_back(wrap(big_power(generator, quotient(m, BigInt::from_u64(p)))));
                    series.push_back(detail::Trusted::group(degree_, std::move(next)));
                }
            }
        }
        return series;
    }
    // Otherwise take a maximal proper normal subgroup, found through the class representatives.
    return conjugacy_classes().and_then([&](const std::vector<ConjugacyClass>& classes) {
        Group normal = trivial;
        for (const ConjugacyClass& c : classes) {
            if (normal.contains(c.representative)) {
                continue;
            }
            std::vector<Images> with = images_of(normal.generators_);
            with.push_back(c.representative.images());
            Group closure = closure_of(*this, with);
            if (closure.order() != order()) {
                normal = std::move(closure);
            }
        }
        return normal.composition_series();
    }).transform([&](Series series) {
        series.push_back(*this);
        return series;
    });
}

auto Group::composition_factors() const -> Result<std::vector<CompositionFactor>> {
    return composition_series().and_then([](const std::vector<Group>& series) {
        return try_transform(series | std::views::adjacent<2>, [](const auto& step) {
            const auto& [below, above] = step;
            return above.order().divide(below.order()).and_then([](const BigInt& index) {
                // A non-abelian simple group never has prime order.
                return integers::primality(index).transform([&](integers::Primality kind) {
                    return CompositionFactor{index, kind != integers::Primality::not_prime};
                });
            });
        });
    });
}

auto Group::sylow_subgroup(std::uint64_t p) const -> Result<Group> {
    const auto kind = integers::primality(BigInt::from_u64(p));
    if (!kind || *kind == integers::Primality::not_prime) {
        return make_error<Group>(!kind ? kind.error() : MathError::domain_error);
    }
    const BigInt prime = BigInt::from_u64(p);
    BigInt target = BigInt::from_u64(1);
    for (BigInt rest = order(); remainder(rest, prime).is_zero(); rest = quotient(rest, prime)) {
        target = target.multiply(prime);
    }
    Group sylow = detail::Trusted::group(degree_, {});
    if (target == BigInt::from_u64(1)) {
        return sylow;
    }
    if (!small_order(order())) {
        return make_error<Group>(MathError::not_implemented);
    }
    const auto all = enumerate(*chain_, degree_);
    // While P is not Sylow, p divides |N(P) / P|, so some p-element outside P normalizes it.
    while (sylow.order() != target) {
        for (const Images& g : all) {
            u64 cofactor = element_order_small(wrap(g));
            while (cofactor % p == 0) {
                cofactor /= p;
            }
            const Permutation part = wrap(g).power(static_cast<std::int64_t>(cofactor));
            if (sylow.contains(part) ||
                !std::ranges::all_of(sylow.generators_, [&](const Permutation& x) {
                    return sylow.chain_->contains(0, conjugate(x.images(), part.images()));
                })) {
                continue;
            }
            std::vector<Permutation> next = sylow.generators_;
            next.push_back(part);
            sylow = detail::Trusted::group(degree_, std::move(next));
            break;
        }
    }
    return sylow;
}

auto Group::centralizer(const Group& h) const -> Result<Group> {
    if (h.degree_ != degree_) {
        return make_error<Group>(MathError::domain_error);
    }
    if (!small_order(order())) {
        return make_error<Group>(MathError::not_implemented);
    }
    Builder found(degree_);
    const auto theirs = images_of(h.generators_);
    for (const Images& g : enumerate(*chain_, degree_)) {
        if (std::ranges::all_of(theirs, [&](const Images& x) {
                return compose(g, x) == compose(x, g);
            })) {
            found.add(g);
        }
    }
    return make(degree_, wrap_all(found.generators));
}

auto Group::normalizer(const Group& h) const -> Result<Group> {
    if (h.degree_ != degree_) {
        return make_error<Group>(MathError::domain_error);
    }
    if (!small_order(order())) {
        return make_error<Group>(MathError::not_implemented);
    }
    Builder found(degree_);
    const auto theirs = images_of(h.generators_);
    for (const Images& g : enumerate(*chain_, degree_)) {
        const Images back = invert(g);
        if (std::ranges::all_of(theirs, [&](const Images& x) {
                return h.chain_->contains(0, compose(compose(back, x), g));
            })) {
            found.add(g);
        }
    }
    return make(degree_, wrap_all(found.generators));
}

auto Group::center() const -> Result<Group> { return centralizer(*this); }

namespace {

struct Classes {
    std::vector<Images> elements;       // ascending
    std::vector<std::size_t> class_of;  // for each element
    std::vector<ConjugacyClass> classes;
};

auto classify(const Chain& chain, std::size_t degree, const std::vector<Images>& generators)
    -> Classes {
    Classes out{.elements = enumerate(chain, degree), .class_of = {}, .classes = {}};
    const std::size_t none = out.elements.size();
    out.class_of.assign(out.elements.size(), none);
    std::vector<ConjugacyClass> found;
    for (std::size_t start = 0; start < out.elements.size(); ++start) {
        if (out.class_of[start] != none) {
            continue;
        }
        std::vector<std::size_t> members{start};
        out.class_of[start] = found.size();
        for (std::size_t head = 0; head < members.size(); ++head) {
            for (const Images& g : generators) {
                const std::size_t next = index_in(
                    out.elements, compose(compose(invert(g), out.elements[members[head]]), g));
                if (out.class_of[next] == none) {
                    out.class_of[next] = found.size();
                    members.push_back(next);
                }
            }
        }
        const Permutation representative = wrap(out.elements[start]);
        found.push_back({representative, members.size(),
                         static_cast<std::size_t>(element_order_small(representative))});
    }
    // Put the classes in their documented order.
    auto order = std::ranges::to<std::vector<std::size_t>>(
        std::views::iota(std::size_t{0}, found.size()));
    std::ranges::sort(order, {}, [&](std::size_t i) {
        return std::tie(found[i].element_order, found[i].size, found[i].representative);
    });
    std::vector<std::size_t> place(found.size());
    std::size_t next = 0;
    for (const std::size_t i : order) {
        place[i] = next++;
        out.classes.push_back(found[i]);
    }
    for (std::size_t& c : out.class_of) {
        c = place[c];
    }
    return out;
}

}  // namespace

auto Group::conjugacy_classes() const -> Result<std::vector<ConjugacyClass>> {
    if (!small_order(order())) {
        return make_error<std::vector<ConjugacyClass>>(MathError::not_implemented);
    }
    return classify(*chain_, degree_, images_of(generators_)).classes;
}

auto Group::character_table() const -> Result<CharacterTable> {
    if (!small_order(order())) {
        return make_error<CharacterTable>(MathError::not_implemented);
    }
    const Classes data = classify(*chain_, degree_, images_of(generators_));
    const std::size_t r = data.classes.size();
    if (r > kMaxClasses) {
        return make_error<CharacterTable>(MathError::not_implemented);
    }
    const u64 size = data.elements.size();
    std::size_t exponent = 1;
    for (const ConjugacyClass& c : data.classes) {
        exponent = std::lcm(exponent, c.element_order);
    }
    // A prime p = 1 mod e, so that F_p has the e-th roots of unity, above twice the largest
    // possible degree and above the number of classes.
    u64 p = exponent + 1;
    while (p <= kMaxClasses || p * p <= 4 * size || prime_divisors(p).front().first != p) {
        p += exponent;
    }
    const Mod f{p};
    const auto class_of = [&](const Images& g) { return data.class_of[index_in(data.elements, g)]; };

    std::vector<std::vector<Images>> members(r);
    for (auto&& [g, c] : std::views::zip(data.elements, data.class_of)) {
        members[c].push_back(g);
    }
    // Split F_p^r into the common eigenspaces of the class matrices.
    std::vector<Rows> spaces(1, Rows(r, Vector(r, 0)));
    for (std::size_t i = 0; i < r; ++i) {
        spaces.front()[i][i] = 1;
    }
    return gf::Field::extension(p, 1).and_then([&](const auto& prime_field) -> Result<CharacterTable> {
        const gf::PolynomialRing ring(prime_field);
        std::size_t i = 1;
        return try_repeat([&] { return i < r && spaces.size() < r; }, [&]() -> Result<void> {
            // a[j][k] counts the x in class i with x^-1 z_k in class j.
            Rows a(r, Vector(r, 0));
            for (const Images& x : members[i]) {
                const Images back = invert(x);
                std::size_t k = 0;
                for (const ConjugacyClass& c : data.classes) {
                    ++a[class_of(compose(back, c.representative.images()))][k++];
                }
            }
            std::vector<Rows> split;
            return try_for_each(spaces, [&](Rows& basis) -> Result<void> {
                if (basis.size() == 1) {
                    split.push_back(std::move(basis));
                    return {};
                }
                const auto pivots = reduce_rows(f, basis);
                const std::size_t d = basis.size();
                // The action on the space, in its own basis: the pivot entries are the coordinates.
                Rows action(d, Vector(d, 0));
                std::size_t column = 0;
                for (const Vector& b : basis) {
                    std::size_t row = 0;
                    for (const std::size_t pivot : pivots) {
                        action[row++][column] = f.dot(a[pivot], b);
                    }
                    ++column;
                }
                const auto chi = characteristic_polynomial(f, action);
                return ring.roots(std::ranges::to<gf::FieldPoly>(
                    chi | std::views::transform([](u64 c) { return gf::Element{c}; }))).transform([&](const auto& roots) {
                    for (const gf::Element& root : roots) {
                        Rows shifted = action;
                        for (std::size_t k = 0; k < d; ++k) {
                            shifted[k][k] = f.sub(shifted[k][k], root.front());
                        }
                        Rows part;
                        for (const Vector& v : null_space(f, std::move(shifted))) {
                            Vector full(r, 0);
                            for (auto&& [coefficient, b] : std::views::zip(v, basis)) {
                                f.eliminate(full, f.sub(0, coefficient), b);
                            }
                            part.push_back(std::move(full));
                        }
                        split.push_back(std::move(part));
                    }
                });
            }).transform([&] {
                spaces = std::move(split);
                ++i;
            });
        }).and_then([&]() -> Result<CharacterTable> {
            if (spaces.size() != r) {
                return make_error<CharacterTable>(MathError::not_converged);
            }

            // The powers of each representative, by class.
            std::vector<std::vector<std::size_t>> power_class;
            std::vector<std::size_t> inverse_class;
            for (const ConjugacyClass& c : data.classes) {
                std::vector<std::size_t> row;
                Images g = identity_images(degree_);
                for (std::size_t j = 0; j < c.element_order; ++j) {
                    row.push_back(class_of(g));
                    g = compose(g, c.representative.images());
                }
                power_class.push_back(std::move(row));
                inverse_class.push_back(class_of(invert(c.representative.images())));
            }
            return prime_field.primitive_element().and_then([&](const auto& primitive) -> Result<CharacterTable> {
                const u64 root = f.pow(primitive.front(), (p - 1) / exponent);
                const auto phi = cyclotomic_polynomial(exponent);
                CharacterTable table{.classes = data.classes, .exponent = exponent, .characters = {}};
                std::vector<std::pair<u64, std::vector<Cyclotomic>>> rows;
                for (Rows& space : spaces) {
                    Vector& omega = space.front();
                    const u64 normal = f.inv(omega.front());
                    for (u64& v : omega) {
                        v = f.mul(v, normal);
                    }
                    // sum omega(K) omega(K^-1) / |K| = |G| / d^2.
                    u64 sum = 0;
                    for (std::size_t k = 0; k < r; ++k) {
                        sum = f.add(sum, f.mul(f.mul(omega[k], omega[inverse_class[k]]),
                                               f.inv(data.classes[k].size % p)));
                    }
                    const u64 square = f.mul(size % p, f.inv(sum));
                    u64 degree = 1;
                    while (degree * degree <= size && degree * degree % p != square) {
                        ++degree;
                    }
                    Vector chi;
                    for (std::size_t k = 0; k < r; ++k) {
                        chi.push_back(f.mul(f.mul(degree, omega[k]), f.inv(data.classes[k].size % p)));
                    }
                    // The multiplicity of each eigenvalue of g is a Fourier coefficient of chi on <g>.
                    std::vector<Cyclotomic> values;
                    for (const auto& powers : power_class) {
                        const std::size_t o = powers.size();
                        const std::size_t step = exponent / o;
                        std::vector<std::int64_t> poly(exponent, 0);
                        for (std::size_t s = 0; s < o; ++s) {
                            const u64 back = f.pow(root, (exponent - (s * step) % exponent) % exponent);
                            u64 total = 0;
                            u64 twiddle = 1;
                            for (const std::size_t c : powers) {
                                total = f.add(total, f.mul(chi[c], twiddle));
                                twiddle = f.mul(twiddle, back);
                            }
                            const u64 multiplicity = f.mul(total, f.inv(o % p));
                            if (multiplicity > degree) {
                                return make_error<CharacterTable>(MathError::not_converged);
                            }
                            const std::size_t at = s * step;
                            poly[at] += static_cast<std::int64_t>(multiplicity);
                        }
                        // Reduce modulo the cyclotomic polynomial, from the top.
                        const std::size_t length = phi.size() - 1;
                        for (std::size_t top = exponent; top-- > length;) {
                            const std::int64_t c = poly[top];
                            const std::size_t shift = top - length;
                            for (auto&& [out, b] : std::views::zip(std::span{poly}.subspan(shift), phi)) {
                                out -= c * b;
                            }
                        }
                        poly.resize(length);
                        values.push_back(std::move(poly));
                    }
                    rows.emplace_back(degree, std::move(values));
                }
                const auto is_trivial = [](const std::vector<Cyclotomic>& row) {
                    return std::ranges::all_of(row, [](const Cyclotomic& v) {
                        return v.front() == 1 &&
                               std::ranges::all_of(v | std::views::drop(1), [](std::int64_t c) { return c == 0; });
                    });
                };
                std::ranges::sort(rows, {}, [&](const auto& row) {
                    return std::tuple{!is_trivial(row.second), row.first, row.second};
                });
                for (auto& [degree, values] : rows) {
                    table.characters.push_back(std::move(values));
                }
                return std::move(table);
            });
        });
    });
}

auto Group::cycle_index() const -> Result<std::vector<CycleTerm>> {
    if (!small_order(order())) {
        return make_error<std::vector<CycleTerm>>(MathError::not_implemented);
    }
    std::map<std::map<std::size_t, std::size_t>, std::size_t> counts;
    for (const Images& g : enumerate(*chain_, degree_)) {
        ++counts[wrap(g).cycle_type()];
    }
    std::vector<CycleTerm> terms;
    for (const auto& [type, count] : counts) {
        terms.push_back({type, count});
    }
    return terms;
}

auto Group::count_colourings(std::uint64_t k) const -> Result<BigInt> {
    if (k > kMaxColourCount) {
        return make_error<BigInt>(MathError::overflow);
    }
    return cycle_index().and_then([&](const auto& terms) -> Result<BigInt> {
        BigInt total;
        for (const CycleTerm& term : terms) {
            std::size_t cycles = 0;
            for (const auto& [length, number] : term.type) {
                cycles += number;
            }
            total = total.add(BigInt::from_u64(term.count).multiply(BigInt::from_u64(k).pow(cycles)));
        }
        return total.divide(order());
    });
}

auto Group::count_colourings_with_content(std::span<const std::size_t> content) const
    -> Result<BigInt> {
    if (content.size() > kMaxColours) {
        return make_error<BigInt>(MathError::overflow);
    }
    std::size_t total_points = 0;
    std::size_t states = 1;
    for (const std::size_t c : content) {
        if (c > degree_) {
            return make_error<BigInt>(MathError::domain_error);
        }
        total_points += c;
        states *= c + 1;
        if (states > kMaxContentStates) {
            return make_error<BigInt>(MathError::overflow);
        }
    }
    if (total_points != degree_) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return cycle_index().and_then([&](const auto& terms) -> Result<BigInt> {
        BigInt total;
        for (const CycleTerm& term : terms) {
            // Ways to give each cycle one colour so that the colours are used as often as asked,
            // keyed by the points each colour still needs.
            std::map<std::vector<std::size_t>, BigInt> ways{
                {std::vector<std::size_t>(content.begin(), content.end()), BigInt::from_u64(1)}};
            for (const auto& [length, number] : term.type) {
                for (std::size_t cycle = 0; cycle < number; ++cycle) {
                    std::map<std::vector<std::size_t>, BigInt> next;
                    for (const auto& [left, count] : ways) {
                        for (std::size_t colour = 0; colour < left.size(); ++colour) {
                            if (left[colour] >= length) {
                                auto rest = left;
                                rest[colour] -= length;
                                BigInt& slot = next[rest];
                                slot = slot.add(count);
                            }
                        }
                    }
                    ways = std::move(next);
                }
            }
            for (const auto& [left, count] : ways) {
                total = total.add(count.multiply(BigInt::from_u64(term.count)));
            }
        }
        return total.divide(order());
    });
}

auto approximate(const Cyclotomic& value, std::size_t exponent)
    -> Result<std::complex<double>> {
    if (exponent == 0 || exponent > kMaxElements || value.size() != totient(exponent)) {
        return make_error<std::complex<double>>(MathError::domain_error);
    }
    std::complex<double> sum;
    std::size_t k = 0;
    for (const std::int64_t c : value) {
        sum += static_cast<double>(c) *
               std::polar(1.0, 2.0 * std::numbers::pi * static_cast<double>(k++) /
                                   static_cast<double>(exponent));
    }
    return sum;
}

// ---- Named groups -----------------------------------------------------------------------------

namespace {

using Cycles = std::vector<std::vector<Point>>;

// The tables number the points from 1.
auto from_one_based(Cycles cycles) -> Cycles {
    for (auto& cycle : cycles) {
        for (Point& p : cycle) {
            --p;
        }
    }
    return cycles;
}

auto whole_cycle(std::size_t n) -> std::vector<Point> {
    return std::ranges::to<std::vector<Point>>(
        std::views::iota(Point{0}, static_cast<Point>(n)));
}

auto named(std::size_t degree, const std::vector<Cycles>& generators) -> Result<Group> {
    return try_transform(generators, [degree](const Cycles& cycles) { return Permutation::from_cycles(degree, cycles); })
        .and_then([degree](std::vector<Permutation> list) { return Group::make(degree, std::move(list)); });
}

auto size_ok(std::size_t n) -> Result<void> {
    if (n == 0) {
        return std::unexpected(MathError::domain_error);
    }
    if (n > kMaxGroupPoints) {
        return std::unexpected(MathError::overflow);
    }
    return {};
}

}  // namespace

auto symmetric_group(std::size_t n) -> Result<Group> {
    return size_ok(n).and_then([&]() -> Result<Group> {
        if (n == 1) {
            return Group::make(1, {});
        }
        return named(n, {{{0, 1}}, {whole_cycle(n)}});
    });
}

auto alternating_group(std::size_t n) -> Result<Group> {
    return size_ok(n).and_then([&] {
        // A 3-cycle and a long cycle of odd length.
        std::vector<std::vector<std::vector<Point>>> generators;
        if (n >= 3) {
            auto rest = whole_cycle(n);
            if (n % 2 == 0) {
                rest.erase(rest.begin());
            }
            generators = {{{0, 1, 2}}, {rest}};
        }
        return named(n, generators);
    });
}

auto cyclic_group(std::size_t n) -> Result<Group> {
    return size_ok(n).and_then([&] { return named(n, {{whole_cycle(n)}}); });
}

auto dihedral_group(std::size_t n) -> Result<Group> {
    return size_ok(n).and_then([&]() -> Result<Group> {
        if (n == 1) {
            return named(2, {{{0, 1}}});
        }
        if (n == 2) {
            return named(4, {{{0, 1}}, {{2, 3}}});
        }
        std::vector<std::vector<Point>> mirror;
        for (Point i = 1, j = static_cast<Point>(n) - 1; i < j; ++i, --j) {
            mirror.push_back({i, j});
        }
        return named(n, {{whole_cycle(n)}, mirror});
    });
}

auto quaternion_group() -> Result<Group> {
    // Right multiplication by i and by j on 1, -1, i, -i, j, -j, k, -k.
    return Group::make(8, {wrap({2, 3, 1, 0, 7, 6, 4, 5}), wrap({4, 5, 6, 7, 1, 0, 3, 2})});
}

auto mathieu_group(std::size_t n) -> Result<Group> {
    const Cycles turn = from_one_based({{3, 7, 11, 8}, {4, 10, 5, 6}});
    const Cycles five = from_one_based(
        {{3, 17, 10, 7, 9}, {4, 13, 14, 19, 5}, {8, 18, 11, 12, 23}, {15, 20, 22, 21, 16}});
    // One cycle of the first points.
    const auto line = [](std::size_t points) { return Cycles{whole_cycle(points)}; };
    if (n == 11) {
        return named(11, {line(11), turn});
    }
    if (n == 12) {
        return named(12, {line(11), turn, from_one_based({{1, 12}, {2, 11}, {3, 6}, {4, 8}, {5, 9}, {7, 10}})});
    }
    if (n == 22 || n == 23) {
        auto m23 = named(23, {line(23), five});
        if (n == 23) {
            return m23;
        }
        // The stabilizer of the last point, on the other 22.
        const std::array<Point, 1> last{22};
        return m23.and_then([&](const Group& g) { return g.stabilizer(last); }).and_then([](const Group& fixed) {
            std::vector<Permutation> shorter;
            for (const Permutation& g : fixed.generators()) {
                Images images = g.images();
                images.pop_back();
                shorter.push_back(wrap(images));
            }
            return Group::make(22, std::move(shorter));
        });
    }
    if (n == 24) {
        return named(24, {line(23), five,
                          from_one_based({{1, 24}, {2, 23}, {3, 12}, {4, 16}, {5, 18}, {6, 10},
                                          {7, 20}, {8, 14}, {9, 21}, {11, 17}, {13, 22}, {15, 19}})});
    }
    return make_error<Group>(MathError::domain_error);
}

auto direct_product(const Group& g, const Group& h) -> Result<Group> {
    const std::size_t degree = g.degree() + h.degree();
    if (degree > kMaxGroupPoints) {
        return make_error<Group>(MathError::overflow);
    }
    std::vector<Permutation> generators;
    const auto offset = static_cast<Point>(g.degree());
    for (const Permutation& a : g.generators()) {
        Images images = identity_images(degree);
        std::ranges::copy(a.images(), images.begin());
        generators.push_back(wrap(images));
    }
    for (const Permutation& b : h.generators()) {
        Images images = identity_images(offset);
        for (const Point p : b.images()) {
            images.push_back(p + offset);
        }
        generators.push_back(wrap(images));
    }
    return Group::make(degree, std::move(generators));
}

}  // namespace nimblecas::permgroup
