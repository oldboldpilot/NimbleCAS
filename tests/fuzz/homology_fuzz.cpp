// Fuzz tests for nimblecas.homology (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Complexes are drawn as a list of vertex bitmasks, so a failing one shrinks facet by facet. The
// laws are the theorems that tie independent computations together: Smith form against the
// determinantal divisors, homology over Z against ranks mod p, chain complexes with a homology
// planted in advance, and suspension, wedge, join and product against their formulas.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.homology;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::topology;

namespace {

using Masks = std::vector<std::int64_t>;
constexpr std::array<std::uint32_t, 3> kPrimes{2, 3, 5};

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto zero_chain(const Chain& c) -> bool {
    return std::ranges::all_of(c, [](const BigInt& v) { return v.is_zero(); });
}

// The complex whose facets are the sets of bits of the masks.
auto complex_of(const Masks& masks) -> SimplicialComplex {
    std::vector<Simplex> facets;
    for (const std::int64_t mask : masks) {
        Simplex s;
        for (std::size_t v = 0; v < 8 && s.size() < 4; ++v) {
            if ((mask >> v) % 2 == 1) {
                s.push_back(v);
            }
        }
        if (!s.empty()) {
            facets.push_back(std::move(s));
        }
    }
    return SimplicialComplex::from_facets(std::move(facets)).value_or(SimplicialComplex{});
}
auto chains(const SimplicialComplex& k) -> ChainComplex {
    return k.chain_complex().value_or(ChainComplex{});
}

// The orders of H_k (or of the reduced group), sorted; "?" when refused.
auto shape(const Result<HomologyGroup>& h) -> std::string { return h ? h->to_string() : "?"; }
auto betti(const ChainComplex& c, std::uint32_t p) -> std::vector<std::size_t> {
    return betti_numbers(c, p).value_or(std::vector<std::size_t>{});
}
auto reduced_betti(const SimplicialComplex& k, std::uint32_t p) -> std::vector<std::size_t> {
    auto b = betti(chains(k), p);
    if (!b.empty()) {
        --b.front();
    }
    return b;
}
auto at(const std::vector<std::size_t>& v, int k) -> std::size_t {
    return k < 0 || static_cast<std::size_t>(k) >= v.size() ? 0 : v[static_cast<std::size_t>(k)];
}

// --- Matrices ----------------------------------------------------------------

struct Shape {
    std::size_t rows;
    std::size_t cols;
};
auto draw_matrix(std::uint64_t seed, Shape shape_of, std::int64_t bound) -> IntMatrix {
    fuzz::Source source(seed);
    IntMatrix m = IntMatrix::zero(shape_of.rows, shape_of.cols);
    for (Chain& row : m.data) {
        for (BigInt& v : row) {
            if (source.chance(0.6)) {
                v = big(static_cast<std::int64_t>(source.below(
                            static_cast<std::uint64_t>(2 * bound + 1))) - bound);
            }
        }
    }
    return m;
}
// Every choice of k of the numbers 0 .. n - 1.
auto choices(std::size_t n, std::size_t k) -> std::vector<std::vector<std::size_t>> {
    std::vector<std::vector<std::size_t>> out;
    for (std::uint32_t mask = 0; mask < (1U << n); ++mask) {
        if (static_cast<std::size_t>(std::popcount(mask)) == k) {
            out.emplace_back();
            for (std::size_t i = 0; i < n; ++i) {
                if ((mask >> i) % 2 == 1) {
                    out.back().push_back(i);
                }
            }
        }
    }
    return out;
}
// By expansion along the first row: independent of any elimination.
auto determinant(const std::vector<Chain>& m) -> BigInt {
    if (m.empty()) {
        return big(1);
    }
    BigInt sum;
    for (std::size_t j = 0; j < m.size(); ++j) {
        if (m.front()[j].is_zero()) {
            continue;
        }
        std::vector<Chain> minor;
        for (std::size_t i = 1; i < m.size(); ++i) {
            minor.push_back(m[i]);
            minor.back().erase(std::next(minor.back().begin(), static_cast<std::ptrdiff_t>(j)));
        }
        const BigInt term = m.front()[j] * determinant(minor);
        sum = j % 2 == 0 ? sum + term : sum - term;
    }
    return sum;
}
auto minor_gcd(const IntMatrix& a, std::size_t k) -> BigInt {
    BigInt g;
    for (const auto& rows : choices(a.rows, k)) {
        for (const auto& cols : choices(a.cols, k)) {
            std::vector<Chain> m;
            for (const std::size_t r : rows) {
                m.emplace_back();
                for (const std::size_t c : cols) {
                    m.back().push_back(a.data[r][c]);
                }
            }
            g = BigInt::gcd(g, determinant(m));
        }
    }
    return g;
}

auto smith(std::uint64_t seed, std::int64_t rows, std::int64_t cols, std::int64_t bound)
    -> fuzz::Verdict {
    const auto a = draw_matrix(
        seed, {static_cast<std::size_t>(rows), static_cast<std::size_t>(cols)}, bound);
    const auto s = smith_normal_form(a);
    if (!s) {
        return "refused";
    }
    const auto ua = multiply(s->u, a);
    const auto uav = ua ? multiply(*ua, s->v) : ua;
    if (!uav || *uav != s->d) {
        return "u a v != d";
    }
    const auto u = multiply(s->u, s->u_inverse);
    const auto v = multiply(s->v_inverse, s->v);
    if (!u || *u != IntMatrix::identity(a.rows) || !v || *v != IntMatrix::identity(a.cols)) {
        return "not unimodular";
    }
    IntMatrix diagonal = IntMatrix::zero(a.rows, a.cols);
    BigInt previous = big(1);
    BigInt product = big(1);
    for (std::size_t i = 0; i < s->rank; ++i) {
        const BigInt d = s->invariant_factors.at(i);
        if (d.sign() <= 0 || !d.mod(previous)->is_zero()) {
            return "no divisibility chain";
        }
        diagonal.data[i][i] = d;
        previous = d;
        product = product * d;
        // d_1 ... d_k is the gcd of the k by k minors.
        if (product != minor_gcd(a, i + 1)) {
            return "not the determinantal divisors";
        }
    }
    if (diagonal != s->d) {
        return "d is not the diagonal of the factors";
    }
    return holds(s->rank == std::min(a.rows, a.cols) || minor_gcd(a, s->rank + 1).is_zero(),
                 "rank too small");
}

auto matrix_operations(std::uint64_t seed, std::int64_t n, std::int64_t m, std::int64_t l)
    -> fuzz::Verdict {
    const Shape first{static_cast<std::size_t>(n), static_cast<std::size_t>(m)};
    const Shape second{static_cast<std::size_t>(m), static_cast<std::size_t>(l)};
    const auto a = draw_matrix(seed, first, 9);
    const auto b = draw_matrix(seed + 1, second, 9);
    const auto ab = multiply(a, b);
    const auto ba = multiply(b.transposed(), a.transposed());
    if (!ab || !ba || ab->transposed() != *ba) {
        return "(a b)^T != b^T a^T";
    }
    for (std::size_t c = 0; c < b.cols; ++c) {
        const auto column = multiply(a, b.column(c));
        if (!column || *column != ab->column(c)) {
            return "a times a column of b";
        }
    }
    if (IntMatrix::zero(a.rows, a.cols) != draw_matrix(seed, first, 0) || !IntMatrix::zero(2, 2).is_zero()) {
        return "zero";
    }
    const auto again = multiply(IntMatrix::identity(a.rows), a);
    return holds(again && *again == a && a.transposed().transposed() == a, "identity");
}
auto rows_of(std::uint64_t seed, std::int64_t n) -> fuzz::Verdict {
    fuzz::Source source(seed);
    std::vector<std::vector<std::int64_t>> rows(static_cast<std::size_t>(n));
    for (auto& row : rows) {
        row.resize(source.below(3), 7);
    }
    const bool even = std::ranges::all_of(rows, [](const auto& r) { return r.size() == 1; });
    const auto m = IntMatrix::from_rows(rows, 1);
    return holds(m.has_value() == even, "accepted ragged rows, or refused good ones");
}

// The determinant against expansion along a row, and the inertia of p^T d p against that of d.
auto determinants(std::uint64_t seed, std::int64_t n) -> fuzz::Verdict {
    const auto size = static_cast<std::size_t>(n);
    const auto a = draw_matrix(seed, {size, size}, 9);
    const auto d = determinant(a);
    return holds(d && *d == determinant(a.data), "determinant");
}
auto inertias(std::uint64_t seed, std::int64_t n) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto size = static_cast<std::size_t>(n);
    IntMatrix form = IntMatrix::zero(size, size);
    Inertia expected;
    for (std::size_t i = 0; i < size; ++i) {
        const std::int64_t v = static_cast<std::int64_t>(source.below(5)) - 2;
        form.data[i][i] = big(v);
        ++(v > 0 ? expected.positive : v < 0 ? expected.negative : expected.zero);
    }
    // Unimodular changes of basis keep the inertia and hide the diagonal.
    for (int step = 0; step < 12 && size > 1; ++step) {
        const std::size_t i = source.below(size);
        const std::size_t j = (i + 1 + source.below(size - 1)) % size;
        IntMatrix p = IntMatrix::identity(size);
        p.data[i][j] = big(source.chance(0.5) ? 1 : -1);
        const auto left = multiply(p.transposed(), form);
        form = left ? multiply(*left, p).value_or(form) : form;
    }
    const auto found = inertia(form);
    return holds(found && *found == expected &&
                     found->signature() == static_cast<std::int64_t>(expected.positive) -
                                               static_cast<std::int64_t>(expected.negative),
                 "Sylvester's law of inertia");
}

// Zero diagonals: hyperbolic planes in a shuffled basis, one positive and one negative each.
auto planes(std::uint64_t seed, std::int64_t pairs, std::int64_t spare) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto count = static_cast<std::size_t>(pairs);
    const std::size_t size = 2 * count + static_cast<std::size_t>(spare);
    std::vector<std::size_t> order(size);
    std::ranges::iota(order, std::size_t{0});
    for (std::size_t i = size; i > 1; --i) {
        std::swap(order.at(i - 1), order.at(source.below(i)));
    }
    IntMatrix form = IntMatrix::zero(size, size);
    for (std::size_t i = 0; i < count; ++i) {
        const std::int64_t v = (source.chance(0.5) ? 1 : -1) *
                               (1 + static_cast<std::int64_t>(source.below(3)));
        const std::size_t x = order.at(2 * i);
        const std::size_t y = order.at(2 * i + 1);
        form.data.at(x).at(y) = big(v);
        form.data.at(y).at(x) = big(v);
    }
    const auto found = inertia(form);
    return holds(found && *found == Inertia{count, count, size - 2 * count},
                 "inertia of hyperbolic planes");
}

// --- Planted homology --------------------------------------------------------

struct Planted {
    Result<ChainComplex> complex = make_error<ChainComplex>(MathError::not_implemented);
    std::vector<std::vector<std::int64_t>> torsion;  // of H_k
    std::vector<std::size_t> free;                   // of H_k
};
// Each degree gets free cycles and pairs x -> d y; then every basis is changed at random by
// elementary operations, which changes the matrices and not the homology.
auto plant(std::uint64_t seed) -> Planted {
    fuzz::Source source(seed);
    constexpr std::size_t kDegrees = 4;
    Planted out;
    out.free.resize(kDegrees);
    out.torsion.resize(kDegrees);
    std::vector<std::size_t> cells(kDegrees, 0);
    struct Pair {
        std::size_t degree, source, target;
        std::int64_t value;
    };
    std::vector<Pair> pairs;
    for (std::size_t k = 0; k < kDegrees; ++k) {
        out.free[k] = source.below(3);
        cells[k] += out.free[k];
    }
    for (std::size_t k = 1; k < kDegrees; ++k) {
        for (std::uint64_t i = source.below(3); i > 0; --i) {
            // Orders that divide one another, so that they are the invariant factors.
            const std::int64_t value = std::array<std::int64_t, 3>{1, 2, 4}.at(source.below(3));
            pairs.push_back({k, cells[k]++, cells.at(k - 1)++, value});
            if (value > 1) {
                out.torsion.at(k - 1).push_back(value);
            }
        }
    }
    std::vector<IntMatrix> d;
    for (std::size_t k = 1; k < kDegrees; ++k) {
        d.push_back(IntMatrix::zero(cells.at(k - 1), cells[k]));
    }
    for (const Pair& p : pairs) {
        d.at(p.degree - 1).data.at(p.target).at(p.source) = big(p.value);
    }
    for (std::size_t k = 0; k < kDegrees; ++k) {
        for (int step = 0; step < 8 && cells[k] > 1; ++step) {
            const std::size_t i = source.below(cells[k]);
            const std::size_t j = (i + 1 + source.below(cells[k] - 1)) % cells[k];
            const BigInt q = big(source.chance(0.5) ? 1 : -1);
            // New basis: e_j += q e_i. Columns of d_k follow it, rows of d_(k+1) undo it.
            if (k >= 1) {
                for (Chain& row : d.at(k - 1).data) {
                    row[j] = row[j] + q * row[i];
                }
            }
            if (k + 1 < kDegrees) {
                Chain& row_i = d.at(k).data.at(i);
                const Chain& row_j = d.at(k).data.at(j);
                for (auto [x, y] : std::views::zip(row_i, row_j)) {
                    x = x - q * y;
                }
            }
        }
    }
    for (auto& t : out.torsion) {
        std::ranges::sort(t);
    }
    out.complex = ChainComplex::make(cells, std::move(d));
    return out;
}
auto planted_text(const Planted& p, std::size_t free, const std::vector<std::int64_t>& torsion)
    -> std::string {
    HomologyGroup expected;
    for (const std::int64_t d : torsion) {
        expected.orders.push_back(big(d));
    }
    expected.orders.resize(expected.orders.size() + free);
    return expected.to_string();
}
auto planted(std::uint64_t seed) -> fuzz::Verdict {
    const auto p = plant(seed);
    if (!p.complex) {
        return "the planted complex was refused";
    }
    const ChainComplex& c = *p.complex;
    for (int k = 0; k <= c.top(); ++k) {
        const auto i = static_cast<std::size_t>(k);
        const auto h = homology(c, k);
        if (shape(h) != planted_text(p, p.free[i], p.torsion[i])) {
            return std::format("H_{} is {}, not {}", k, shape(h),
                               planted_text(p, p.free[i], p.torsion[i]));
        }
        const std::vector<std::int64_t> below =
            k > 0 ? p.torsion.at(i - 1) : std::vector<std::int64_t>{};
        const auto dual = cohomology(c, k);
        if (shape(dual) != planted_text(p, p.free[i], below)) {
            return std::format("H^{} is {}", k, shape(dual));
        }
        if (h->rank() != p.free[i] || h->torsion().size() != p.torsion[i].size()) {
            return "rank or torsion";
        }
        for (const std::uint32_t q : kPrimes) {
            const auto divisible = [&](const std::vector<std::int64_t>& t) {
                return static_cast<std::size_t>(
                    std::ranges::count_if(t, [&](std::int64_t d) { return d % q == 0; }));
            };
            const std::size_t expected = p.free[i] + divisible(p.torsion[i]) + divisible(below);
            if (at(betti(c, q), k) != expected) {
                return "universal coefficients, ranks";
            }
            const auto m = homology_mod(c, k, q);
            const auto w = cohomology_mod(c, k, q);
            if (!m || !w || m->rank() != expected || w->rank() != expected) {
                return "universal coefficients, representatives";
            }
        }
        if (at(betti(c, 0), k) != p.free[i]) {
            return "rank over Q";
        }
    }
    return fuzz::pass();
}

// --- Representatives ---------------------------------------------------------

auto unit(std::size_t n, std::size_t i) -> Chain {
    Chain out(n);
    out.at(i) = big(1);
    return out;
}
// Each representative is a cycle of its own class, and adding a boundary does not change that.
auto representatives(const ChainComplex& c, int k, bool dual, std::uint64_t seed)
    -> fuzz::Verdict {
    const auto h = dual ? cohomology(c, k) : homology(c, k);
    if (!h) {
        return "refused";
    }
    const IntMatrix in = dual ? c.boundary(k).transposed() : c.boundary(k + 1);
    fuzz::Source source(seed);
    Chain noise(in.cols);
    for (BigInt& v : noise) {
        v = big(static_cast<std::int64_t>(source.below(7)) - 3);
    }
    const auto boundary = multiply(in, noise);
    if (!boundary) {
        return "shape";
    }
    for (std::size_t i = 0; i < h->generators.size(); ++i) {
        Chain cycle = h->generators[i];
        for (auto [x, y] : std::views::zip(cycle, *boundary)) {
            x = x + y;
        }
        const auto found = class_of(*h, cycle);
        if (!found || *found != unit(h->generators.size(), i)) {
            return "a generator is not in its own class";
        }
    }
    for (const std::uint32_t p : kPrimes) {
        const auto m = dual ? cohomology_mod(c, k, p) : homology_mod(c, k, p);
        if (!m) {
            return "refused mod p";
        }
        for (std::size_t i = 0; i < m->generators.size(); ++i) {
            Chain cycle = m->generators[i];
            for (auto [x, y] : std::views::zip(cycle, *boundary)) {
                x = x + y + big(p);
            }
            const auto found = class_of_mod(*m, cycle);
            if (!found || *found != unit(m->rank(), i)) {
                return "a generator mod p is not in its own class";
            }
        }
    }
    return fuzz::pass();
}
auto classes(const Masks& masks, std::int64_t k, bool dual, std::uint64_t seed) -> fuzz::Verdict {
    return representatives(chains(complex_of(masks)), static_cast<int>(k), dual, seed);
}
auto planted_classes(std::uint64_t seed, std::int64_t k, bool dual) -> fuzz::Verdict {
    const auto p = plant(seed);
    return p.complex ? representatives(*p.complex, static_cast<int>(k), dual, seed + 7)
                     : fuzz::Verdict{"refused"};
}
// A chain with a boundary has no class.
auto not_cycles(const Masks& masks, std::uint64_t seed) -> fuzz::Verdict {
    const auto c = chains(complex_of(masks));
    if (c.top() < 1) {
        return fuzz::skip();
    }
    const Chain chain = draw_matrix(seed, {1, c.cells(1)}, 3).data.front();
    const auto boundary = multiply(c.boundary(1), chain);
    const auto h = homology(c, 1);
    const auto m = homology_mod(c, 1, 5);
    if (!boundary || !h || !m) {
        return "refused";
    }
    const bool cycle = zero_chain(*boundary);
    const bool cycle_mod = std::ranges::all_of(*boundary, [](const BigInt& v) {
        return v.mod(big(5))->is_zero();
    });
    return holds(class_of(*h, chain).has_value() == cycle &&
                     class_of_mod(*m, chain).has_value() == cycle_mod,
                 "a class for a chain that is not a cycle, or none for a cycle");
}

// --- Complexes ---------------------------------------------------------------

auto closure(const Masks& masks) -> fuzz::Verdict {
    const auto k = complex_of(masks);
    std::size_t total = 0;
    for (int d = 0; d <= k.dimension(); ++d) {
        total += k.faces(d).size();
        for (std::size_t i = 0; i < k.faces(d).size(); ++i) {
            if (k.index_of(k.faces(d)[i]) != std::optional<std::size_t>{i}) {
                return "index_of";
            }
        }
    }
    const auto again = SimplicialComplex::from_facets(k.facets());
    if (!again || *again != k || total != k.size() || k.vertices().size() != k.faces(0).size()) {
        return "the facets do not generate the complex";
    }
    const auto c = k.chain_complex();
    if (!c || c->top() != k.dimension()) {
        return "no chain complex";
    }
    for (int d = 2; d <= c->top(); ++d) {
        const auto square = multiply(c->boundary(d - 1), c->boundary(d));
        if (!square || !square->is_zero()) {
            return "the boundary of a boundary is not 0";
        }
    }
    return fuzz::pass();
}
auto euler(const Masks& masks) -> fuzz::Verdict {
    const auto c = chains(complex_of(masks));
    for (const std::uint32_t p : {0U, 2U, 3U, 7U}) {
        const auto b = betti(c, p);
        std::int64_t sum = 0;
        for (std::size_t i = 0; i < b.size(); ++i) {
            sum += (i % 2 == 0 ? 1 : -1) * static_cast<std::int64_t>(b[i]);
        }
        if (b.size() != static_cast<std::size_t>(c.top() + 1) || sum != euler_characteristic(c)) {
            return "Euler characteristic";
        }
    }
    return fuzz::pass();
}
auto suspended(const Masks& masks) -> fuzz::Verdict {
    const auto k = complex_of(masks);
    const auto s = suspension(k);
    if (k.dimension() < 0) {
        return fuzz::skip();
    }
    if (!s) {
        return "refused";
    }
    const auto a = chains(k);
    const auto b = chains(*s);
    for (int d = 0; d <= k.dimension(); ++d) {
        if (shape(reduced_homology(a, d)) != shape(reduced_homology(b, d + 1))) {
            return std::format("reduced H_{} of X is not H_{} of its suspension", d, d + 1);
        }
    }
    return holds(shape(reduced_homology(b, 0)) == "0", "a suspension is connected");
}
auto wedged(const Masks& first, const Masks& second) -> fuzz::Verdict {
    const auto a = complex_of(first);
    const auto b = complex_of(second);
    if (a.dimension() < 0 || b.dimension() < 0) {
        return fuzz::skip();
    }
    const auto w = wedge(a, a.vertices().back(), b, b.vertices().front());
    const auto u = disjoint_union(a, b);
    if (!w || !u) {
        return "refused";
    }
    for (const std::uint32_t p : {0U, 2U}) {
        const auto of_a = betti(chains(a), p);
        const auto of_b = betti(chains(b), p);
        const auto of_w = betti(chains(*w), p);
        const auto of_u = betti(chains(*u), p);
        for (int d = 0; d <= 3; ++d) {
            const std::size_t sum = at(of_a, d) + at(of_b, d);
            if (at(of_w, d) != sum - (d == 0 ? 1 : 0)) {  // one component fewer
                return "wedge";
            }
            if (at(of_u, d) != sum) {
                return "disjoint union";
            }
        }
    }
    return fuzz::pass();
}
// Reduced b_(n+1)(X * Y) = sum over i + j = n of reduced b_i(X) reduced b_j(Y), over a field.
auto joined(const Masks& first, const Masks& second) -> fuzz::Verdict {
    const auto a = complex_of(first);
    const auto b = complex_of(second);
    if (a.dimension() < 0 || b.dimension() < 0) {
        return fuzz::skip();
    }
    const auto j = join(a, b);
    if (!j) {
        return fuzz::skip();
    }
    for (const std::uint32_t p : {2U, 3U}) {
        const auto x = reduced_betti(a, p);
        const auto y = reduced_betti(b, p);
        const auto z = reduced_betti(*j, p);
        for (int n = 0; n <= j->dimension(); ++n) {
            std::size_t sum = 0;
            for (int i = 0; i < n; ++i) {
                sum += at(x, i) * at(y, n - 1 - i);
            }
            if (at(z, n) != sum) {
                return "join";
            }
        }
    }
    return fuzz::pass();
}
auto multiplied(const Masks& first, const Masks& second) -> fuzz::Verdict {
    const auto a = complex_of(first);
    const auto b = complex_of(second);
    const auto p = product(a, b);
    if (!p) {
        return "refused";
    }
    const auto of_a = chains(a);
    const auto of_b = chains(b);
    const auto tensor = tensor_product(of_a, of_b);
    if (p->size() > 400) {
        return fuzz::skip();
    }
    if (!tensor) {
        return "the tensor complex, which is smaller, is refused";
    }
    const auto c = chains(*p);
    if (euler_characteristic(c) != euler_characteristic(of_a) * euler_characteristic(of_b)) {
        return "Euler characteristic of a product";
    }
    const auto betti_a = betti(of_a, 2);
    const auto betti_b = betti(of_b, 2);
    const auto betti_c = betti(c, 2);
    for (int n = 0; n <= c.top(); ++n) {
        const auto direct = shape(homology(c, n));
        const auto expected = shape(homology(*tensor, n));
        if (direct != expected) {
            return std::format("H_{}: the triangulated product has {}, the tensor complex {}", n,
                               direct, expected);
        }
        std::size_t sum = 0;
        for (int i = 0; i <= n; ++i) {
            sum += at(betti_a, i) * at(betti_b, n - i);
        }
        if (at(betti_c, n) != sum) {
            return "Kuenneth";
        }
    }
    return fuzz::pass();
}
auto planted_product(std::uint64_t first, std::uint64_t second) -> fuzz::Verdict {
    const auto a = plant(first);
    const auto b = plant(second);
    if (!a.complex || !b.complex) {
        return "refused";
    }
    const auto t = tensor_product(*a.complex, *b.complex);
    if (!t) {
        return t == std::unexpected(MathError::not_implemented) ? fuzz::skip() : fuzz::Verdict{"the product is refused"};
    }
    for (const std::uint32_t p : {2U, 3U}) {
        const auto z = betti(*t, p);
        for (int n = 0; n <= t->top(); ++n) {
            std::size_t sum = 0;
            for (int i = 0; i <= n; ++i) {
                sum += at(betti(*a.complex, p), i) * at(betti(*b.complex, p), n - i);
            }
            if (at(z, n) != sum) {
                return "Kuenneth";
            }
        }
    }
    return fuzz::pass();
}
auto subdivided(const Masks& masks) -> fuzz::Verdict {
    const auto k = complex_of(masks);
    const auto sd = barycentric_subdivision(k);
    if (!sd || sd->carrier.size() != k.size()) {
        return "refused";
    }
    const auto a = chains(k);
    const auto b = chains(sd->complex);
    for (int d = 0; d <= k.dimension(); ++d) {
        if (shape(homology(a, d)) != shape(homology(b, d))) {
            return "subdivision changed the homology";
        }
    }
    return fuzz::pass();
}
auto relative(const Masks& masks, std::int64_t keep) -> fuzz::Verdict {
    const auto k = complex_of(masks);
    Masks some;
    for (std::size_t i = 0; i < masks.size(); ++i) {
        if ((keep >> i) % 2 == 1) {
            some.push_back(masks[i]);
        }
    }
    // A facet of the part must lie in the whole, which cutting a mask to 4 vertices ensures.
    const auto l = complex_of(some);
    const auto r = relative_chain_complex(k, l);
    if (!r) {
        return "refused a subcomplex";
    }
    for (const std::uint32_t p : {0U, 2U}) {
        const auto b = betti(*r, p);
        std::int64_t sum = 0;
        for (std::size_t i = 0; i < b.size(); ++i) {
            sum += (i % 2 == 0 ? 1 : -1) * static_cast<std::int64_t>(b[i]);
        }
        if (sum != euler_characteristic(chains(k)) - euler_characteristic(chains(l))) {
            return "Euler characteristic of a pair";
        }
    }
    // Relative to one point, homology is the reduced homology.
    if (k.dimension() >= 0) {
        const auto point = SimplicialComplex::from_facets({{k.vertices().front()}});
        const auto rel = relative_chain_complex(k, point.value_or(SimplicialComplex{}));
        const auto c = chains(k);
        for (int d = 0; rel && d <= k.dimension(); ++d) {
            if (shape(homology(*rel, d)) != shape(reduced_homology(c, d))) {
                return "H(X, point) is not the reduced homology";
            }
        }
    }
    return fuzz::pass();
}

// --- Cup product -------------------------------------------------------------

auto draw_cochain(std::uint64_t seed, std::size_t n) -> Chain {
    return draw_matrix(seed, {1, n}, 3).data.front();
}
auto coboundary(const ChainComplex& c, const Chain& a, int p) -> Chain {
    return multiply(c.boundary(p + 1).transposed(), a).value_or(Chain{});
}
// d(a u b) = da u b + (-1)^p a u db.
auto leibniz(const Masks& masks, std::int64_t p64, std::int64_t q64, std::uint64_t seed)
    -> fuzz::Verdict {
    const auto k = complex_of(masks);
    const int p = static_cast<int>(p64);
    const int q = static_cast<int>(q64);
    if (p + q + 1 > k.dimension()) {
        return fuzz::skip();
    }
    const auto c = chains(k);
    const Chain a = draw_cochain(seed, k.faces(p).size());
    const Chain b = draw_cochain(seed + 1, k.faces(q).size());
    const auto ab = cup_product(k, a, p, b, q);
    const auto left = cup_product(k, coboundary(c, a, p), p + 1, b, q);
    const auto right = cup_product(k, a, p, coboundary(c, b, q), q + 1);
    if (!ab || !left || !right) {
        return "refused";
    }
    const Chain d = coboundary(c, *ab, p + q);
    for (std::size_t i = 0; i < d.size(); ++i) {
        const BigInt other = p % 2 == 0 ? (*right)[i] : (*right)[i].negate();
        if (d[i] != (*left)[i] + other) {
            return "Leibniz rule";
        }
    }
    return fuzz::pass();
}
// On cohomology a b = (-1)^(pq) b a. The product space has products that are not zero.
auto commutes(const Masks& first, const Masks& second) -> fuzz::Verdict {
    const auto x = product(complex_of(first), complex_of(second));
    if (!x || x->size() > 300 || x->dimension() < 2) {
        return fuzz::skip();
    }
    const auto c = chains(*x);
    const auto one = cohomology(c, 1);
    const auto two = cohomology(c, 2);
    if (!one || !two) {
        return "refused";
    }
    for (const Chain& a : one->generators) {
        for (const Chain& b : one->generators) {
            const auto ab = cup_product(*x, a, 1, b, 1);
            const auto ba = cup_product(*x, b, 1, a, 1);
            if (!ab || !ba) {
                return "refused";
            }
            Chain sum = *ab;
            for (auto [s, t] : std::views::zip(sum, *ba)) {
                s = s + t;
            }
            const auto found = class_of(*two, sum);
            if (!found || !zero_chain(*found)) {
                return "a b != -b a in H^2";
            }
        }
    }
    return fuzz::pass();
}

// --- Pseudomanifolds and cubes -----------------------------------------------

auto fundamental_class(const Masks& masks) -> fuzz::Verdict {
    const auto k = complex_of(masks);
    const auto r = examine_pseudomanifold(k);
    if (!r.pseudomanifold) {
        return fuzz::skip();
    }
    const auto c = chains(k);
    const int d = k.dimension();
    if (d < 1) {
        return fuzz::skip();
    }
    const auto top = homology(c, d);
    const auto mod = homology_mod(c, d, 2);
    if (!top || !mod) {
        return "refused";
    }
    if (r.closed && mod->rank() != 1) {
        return "H_d mod 2 of a closed pseudomanifold is not Z/2";
    }
    if (top->rank() != (r.closed && r.orientable ? 1U : 0U)) {
        return "H_d over Z does not match orientability";
    }
    if (r.closed && r.orientable) {
        Chain cycle;
        for (const int s : r.orientation) {
            cycle.push_back(big(s));
        }
        const auto boundary = multiply(c.boundary(d), cycle);
        return holds(boundary && zero_chain(*boundary), "the orientation is not a cycle");
    }
    return fuzz::pass();
}
// Unions of boundaries of simplices and their suspensions give many pseudomanifolds.
auto spheres(std::int64_t n, std::int64_t times) -> fuzz::Verdict {
    const auto s = sphere(static_cast<std::size_t>(n));
    if (!s) {
        return "refused";
    }
    SimplicialComplex k = *s;
    int d = static_cast<int>(n);
    for (std::int64_t i = 0; i < times; ++i, ++d) {
        k = suspension(k).value_or(SimplicialComplex{});
    }
    const auto r = examine_pseudomanifold(k);
    if (!r.closed || !r.orientable) {
        return "a sphere is a closed orientable pseudomanifold";
    }
    const auto c = chains(k);
    for (int i = 0; i <= d; ++i) {
        const std::string expected = d == 0 ? "Z^2" : (i == 0 || i == d ? "Z" : "0");
        if (shape(homology(c, i)) != expected) {
            return "homology of a sphere";
        }
    }
    return fuzz::pass();
}
auto round_shapes(std::int64_t n) -> fuzz::Verdict {
    const auto c = circle(static_cast<std::size_t>(n));
    if (n < 3) {
        return holds(!c, "a circle with fewer than 3 vertices");
    }
    return holds(c && examine_pseudomanifold(*c).closed && shape(homology(chains(*c), 1)) == "Z",
                 "not a circle");
}
auto standard(std::int64_t which) -> fuzz::Verdict {
    const std::array<SimplicialComplex, 4> spaces{torus(), klein_bottle(), projective_plane(),
                                                  complex_projective_plane()};
    const std::array<std::int64_t, 4> chi{0, 0, 1, 3};
    const auto i = static_cast<std::size_t>(which);
    return holds(examine_pseudomanifold(spaces.at(i)).closed &&
                     euler_characteristic(chains(spaces.at(i))) == chi.at(i),
                 "a standard space");
}
// The reduced groups agree with the unreduced ones above degree 0, and b_0 drops by one.
auto reduced(const Masks& masks) -> fuzz::Verdict {
    const auto k = complex_of(masks);
    const auto c = chains(k);
    const auto h = reduced_homology(c, 0);
    if (k.dimension() < 0) {
        return holds(!h, "the empty space has no augmentation");
    }
    const auto full = homology(c, 0);
    return holds(h && full && h->rank() + 1 == full->rank(), "reduced H_0");
}
auto dual_groups(const Masks& masks, std::int64_t k) -> fuzz::Verdict {
    const auto c = chains(complex_of(masks));
    const auto d = static_cast<int>(k);
    const auto up = cohomology(c, d);
    const auto here = homology(c, d);
    const auto below = homology(c, d - 1);
    const auto mod = cohomology_mod(c, d, 3);
    const auto b = betti_numbers(c, 3);
    if (!up || !here || !below || !mod || !b) {
        return "refused";
    }
    return holds(up->rank() == here->rank() && up->torsion() == below->torsion() &&
                     mod->rank() == at(*b, d) && !betti_numbers(c, 9),
                 "universal coefficients for cohomology");
}
auto apart(const Masks& first, const Masks& second) -> fuzz::Verdict {
    const auto a = complex_of(first);
    const auto b = complex_of(second);
    const auto u = disjoint_union(a, b);
    return holds(u && u->size() == a.size() + b.size() &&
                     euler_characteristic(chains(*u)) ==
                         euler_characteristic(chains(a)) + euler_characteristic(chains(b)),
                 "disjoint union");
}
// The cubes of a small grid, one for each bit of the mask in each dimension.
auto cubes(std::uint64_t seed, std::int64_t space, std::int64_t count) -> fuzz::Verdict {
    fuzz::Source source(seed);
    std::vector<Cube> list;
    for (std::int64_t i = 0; i < count; ++i) {
        Cube c;
        for (std::int64_t axis = 0; axis < space; ++axis) {
            c.corner.push_back(static_cast<std::int64_t>(source.below(3)) - 1);
            c.extends.push_back(source.chance(0.7));
        }
        list.push_back(std::move(c));
    }
    const auto complex = cubical_complex(list);
    if (!complex) {
        return "refused";
    }
    const auto b = betti(*complex, 2);
    std::int64_t sum = 0;
    for (std::size_t i = 0; i < b.size(); ++i) {
        sum += (i % 2 == 0 ? 1 : -1) * static_cast<std::int64_t>(b[i]);
    }
    if (sum != euler_characteristic(*complex)) {
        return "Euler characteristic";
    }
    // A subset of the plane or of space has no torsion below codimension 1, and none here at all.
    for (int k = 0; k <= complex->top(); ++k) {
        const auto h = homology(*complex, k);
        if (!h || !h->torsion().empty()) {
            return "torsion in a cubical set of dimension at most 3";
        }
    }
    return fuzz::pass();
}

// The grid of cubes [0, a] x [0, b]: a disk, so only H_0.
auto block(std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    std::vector<Cube> list;
    for (std::int64_t x = 0; x < a; ++x) {
        for (std::int64_t y = 0; y < b; ++y) {
            list.push_back({{x, y}, {true, true}});
        }
    }
    const auto complex = cubical_complex(list);
    if (!complex) {
        return "refused";
    }
    return holds(complex->cells(2) == static_cast<std::size_t>(a * b) &&
                     complex->cells(0) == static_cast<std::size_t>((a + 1) * (b + 1)) &&
                     betti(*complex, 0) == std::vector<std::size_t>{1, 0, 0},
                 "a rectangle of squares");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto yes = fuzz::Arbitrary<bool>::make();
    const auto masks = fuzz::vectors_of(integers(1, 127), 0, 6);
    const auto small = fuzz::vectors_of(integers(1, 31), 1, 4);
    const auto dense = fuzz::vectors_of(integers(1, 31), 3, 9);
    return fuzz::Suite("fuzz: nimblecas.homology", 150)
        .function("smith_normal_form", smith, seeds, integers(0, 5), integers(0, 5), integers(0, 9))
        .function("multiply", matrix_operations, seeds, integers(0, 4), integers(1, 4), integers(0, 4))
        .function("from_rows", rows_of, seeds, integers(0, 3))
        .function("determinant", determinants, seeds, integers(0, 5))
        .function("inertia", inertias, seeds, integers(0, 6))
        .law("hyperbolic_planes", planes, seeds, integers(1, 3), integers(0, 2))
        .function("homology", planted, seeds)
        .function("class_of", classes, masks, integers(-1, 4), yes, seeds)
        .function("class_of_mod", planted_classes, seeds, integers(0, 3), yes)
        .function("homology_mod", not_cycles, masks, seeds)
        .function("chain_complex", closure, masks)
        .function("euler_characteristic", euler, masks)
        .function("suspension", suspended, masks)
        .function("wedge", wedged, masks, masks)
        .function("join", joined, small, small)
        .function("product", multiplied, small, small)
        .function("tensor_product", planted_product, seeds, seeds)
        .function("barycentric_subdivision", subdivided, fuzz::vectors_of(integers(1, 63), 0, 4))
        .function("relative_chain_complex", relative, masks, integers(0, 127))
        .function("cup_product", leibniz, masks, integers(0, 2), integers(0, 2), seeds)
        .law("cup_commutes", commutes, dense, small)
        .function("examine_pseudomanifold", fundamental_class,
                  fuzz::mixed(fuzz::vectors_of(integers(1, 31), 1, 9),
                              fuzz::one_of(std::vector<Masks>{{7, 11, 13, 14}, {3, 6, 12, 9},
                                                              {15, 23, 27, 29, 30}}),
                              0.2))
        .function("reduced_homology", reduced, masks)
        .function("cohomology", dual_groups, masks, integers(-1, 4))
        .function("cohomology_mod", dual_groups, masks, integers(0, 3))
        .function("betti_numbers", dual_groups, masks, integers(0, 3))
        .function("disjoint_union", apart, masks, masks)
        .function("klein_bottle", standard, integers(1, 1))
        .function("projective_plane", standard, integers(2, 2))
        .function("complex_projective_plane", standard, integers(3, 3))
        .function("sphere", spheres, integers(0, 3), integers(0, 2))
        .function("circle", round_shapes, integers(0, 12))
        .function("torus klein_bottle projective_plane complex_projective_plane", standard,
                  integers(0, 3))
        .function("cubical_complex", cubes, seeds, integers(1, 3), integers(0, 8))
        .function("cubical_complex block", block, integers(1, 4), integers(1, 4))
        .run();
}
