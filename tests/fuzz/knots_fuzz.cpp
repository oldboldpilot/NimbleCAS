// Fuzz tests for nimblecas.knots (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Links are drawn as braid words. The invariants must survive the moves that do not change the
// link (braid relations, conjugation, stabilization, Reidemeister I on the diagram), and the
// independent computations must agree: Fox calculus with the Seifert matrix, Goeritz with
// V + V^T, the state sum with HOMFLY-PT, and the skein relations.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.homology;
import nimblecas.knots;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::topology;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

struct Braid {
    std::vector<int> word;
    std::size_t strands;
};
// Each letter is a number in -3 .. 3 without 0, folded into the strands present.
auto braid_of(const std::vector<std::int64_t>& letters, std::int64_t strands) -> Braid {
    Braid out{{}, static_cast<std::size_t>(strands)};
    for (const std::int64_t l : letters) {
        if (l != 0 && strands > 1) {
            const auto i = static_cast<int>((std::abs(l) - 1) % (strands - 1) + 1);
            out.word.push_back(l > 0 ? i : -i);
        }
    }
    return out;
}
auto closure(const Braid& b) -> Link { return Link::from_braid(b.word, b.strands).value_or(Link{}); }

struct Invariants {
    LaurentPolynomial jones;
    LaurentPolynomial alexander;
    std::int64_t signature{};
    BigInt determinant;
    HomflyPolynomial homfly;
    std::size_t components{};
    std::size_t homomorphisms{};  // of the link group into S_3
};
// The number of homomorphisms from the group into S_3, by trying every value of the generators.
auto into_s3(const KnotGroup& g) -> std::size_t {
    using P = std::array<std::uint8_t, 3>;
    const std::array<P, 6> elements{P{0, 1, 2}, P{1, 0, 2}, P{2, 1, 0},
                                    P{0, 2, 1}, P{1, 2, 0}, P{2, 0, 1}};
    const auto compose = [](const P& a, const P& b) {
        return P{a.at(b[0]), a.at(b[1]), a.at(b[2])};
    };
    const auto inverse = [](const P& a) {
        P out{};
        for (std::uint8_t i = 0; i < 3; ++i) {
            out.at(a.at(i)) = i;
        }
        return out;
    };
    // A relator is tested as soon as all its generators have values.
    std::vector<std::vector<std::size_t>> due(g.generators);
    for (std::size_t r = 0; r < g.relators.size(); ++r) {
        std::size_t last = 0;
        for (const int letter : g.relators[r]) {
            last = std::max(last, static_cast<std::size_t>(std::abs(letter)) - 1);
        }
        due.at(last).push_back(r);
    }
    std::size_t total = 0;
    std::vector<std::size_t> value(g.generators, 0);
    const auto visit = [&](this const auto& self, std::size_t at) -> void {
        if (at == g.generators) {
            ++total;
            return;
        }
        for (std::size_t e = 0; e < elements.size(); ++e) {
            value[at] = e;
            const bool fine = std::ranges::all_of(due[at], [&](std::size_t r) {
                P product{0, 1, 2};
                for (const int letter : g.relators[r]) {
                    const auto generator = static_cast<std::size_t>(std::abs(letter)) - 1;
                    const P& x = elements.at(value.at(generator));
                    product = compose(product, letter > 0 ? x : inverse(x));
                }
                return product == P{0, 1, 2};
            });
            if (fine) {
                self(at + 1);
            }
        }
    };
    visit(0);
    return total;
}
auto invariants(const Link& k) -> std::optional<Invariants> {
    const auto v = jones_polynomial(k);
    const auto d = alexander_polynomial(k);
    const auto s = signature(k);
    const auto n = determinant(k);
    const auto g = wirtinger_presentation(k);
    if (!v || !d || !s || !n || !g || g->generators > 12) {
        return std::nullopt;
    }
    return Invariants{*v, *d, *s, *n, {}, k.components(), into_s3(*g)};
}
auto invariants(const Braid& b) -> std::optional<Invariants> {
    auto out = invariants(closure(b));
    const auto p = homfly_polynomial(b.word, b.strands);
    if (!out || !p) {
        return std::nullopt;
    }
    out->homfly = *p;
    return out;
}
auto same(const Invariants& a, const Invariants& b) -> fuzz::Verdict {
    if (a.components != b.components || a.homomorphisms != b.homomorphisms) {
        return std::format("the group of the link: {} and {} maps to S_3", a.homomorphisms,
                           b.homomorphisms);
    }
    if (a.jones != b.jones) {
        return "Jones: " + a.jones.to_string("s") + " and " + b.jones.to_string("s");
    }
    if (a.alexander != b.alexander &&
        (a.components == 1 || a.alexander.add(b.alexander) != LaurentPolynomial{})) {
        return "Alexander: " + a.alexander.to_string("s") + " and " + b.alexander.to_string("s");
    }
    if (a.signature != b.signature) {
        return std::format("signature {} and {}", a.signature, b.signature);
    }
    return holds(a.determinant == b.determinant, "determinant");
}

// One move of Markov's theorem or a braid relation, chosen by the seed.
auto moved(const Braid& b, std::uint64_t seed) -> Braid {
    fuzz::Source source(seed);
    Braid out = b;
    auto& w = out.word;
    const auto position = [&] { return static_cast<std::ptrdiff_t>(source.below(w.size() + 1)); };
    const auto insert = [&](const std::vector<int>& letters) {
        w.insert(std::next(w.begin(), position()), letters.begin(), letters.end());
    };
    switch (source.below(5)) {
        case 0:  // conjugation
            if (!w.empty()) {
                const auto by = static_cast<std::ptrdiff_t>(source.below(w.size()));
                std::ranges::rotate(w, std::next(w.begin(), by));
            }
            break;
        case 1:  // stabilization
            w.push_back(source.chance(0.5) ? static_cast<int>(out.strands)
                                           : -static_cast<int>(out.strands));
            ++out.strands;
            break;
        case 2:  // free insertion (Reidemeister II)
            if (out.strands > 1) {
                const int i = 1 + static_cast<int>(source.below(out.strands - 1));
                const int g = source.chance(0.5) ? i : -i;
                insert({g, -g});
            }
            break;
        case 3:  // the braid relation inserted as a trivial word (Reidemeister III)
            if (out.strands > 2) {
                const int i = 1 + static_cast<int>(source.below(out.strands - 2));
                insert({i, i + 1, i, -(i + 1), -i, -(i + 1)});
            }
            break;
        default:  // far generators commute
            if (out.strands > 3) {
                insert({1, 3, -1, -3});
            }
            break;
    }
    return out;
}
auto markov(const std::vector<std::int64_t>& letters, std::int64_t strands, std::uint64_t seed)
    -> fuzz::Verdict {
    const Braid b = braid_of(letters, strands);
    const auto before = invariants(b);
    const auto after = invariants(moved(b, seed));
    if (!before || !after) {
        return fuzz::skip();
    }
    if (before->homfly != after->homfly) {
        return "HOMFLY-PT";
    }
    return same(*before, *after);
}

// A kink on one edge of the diagram, in each of its four forms.
auto kinked(const Link& k, std::uint64_t seed) -> std::optional<Link> {
    fuzz::Source source(seed);
    auto pd = k.pd();
    if (pd.empty()) {
        return std::nullopt;
    }
    // The head of an edge is where it enters a crossing.
    const std::size_t c = source.below(pd.size());
    const std::size_t over_entry = k.sign(c).value_or(1) > 0 ? 3 : 1;
    const std::size_t place = source.chance(0.5) ? 0 : over_entry;
    std::size_t next = 0;
    for (const PdCrossing& x : pd) {
        next = std::max(next, std::ranges::max(x) + 1);
    }
    const std::size_t e = pd[c].at(place);
    const std::size_t f = next;
    const std::size_t g = next + 1;
    pd[c].at(place) = f;
    const std::array<PdCrossing, 4> forms{PdCrossing{e, g, g, f}, PdCrossing{e, f, g, g},
                                          PdCrossing{g, e, f, g}, PdCrossing{g, g, f, e}};
    pd.push_back(forms.at(source.below(4)));
    const auto out = Link::from_pd(pd, k.free_loops());
    return out ? std::optional{*out} : std::nullopt;
}
auto reidemeister_one(const std::vector<std::int64_t>& letters, std::int64_t strands,
                      std::uint64_t seed) -> fuzz::Verdict {
    const Link k = closure(braid_of(letters, strands));
    if (k.crossings() == 0) {
        return fuzz::skip();
    }
    const auto l = kinked(k, seed);
    if (!l) {
        return "a kink was refused";
    }
    const auto before = invariants(k);
    const auto after = invariants(*l);
    if (!before || !after) {
        return fuzz::skip();
    }
    const auto sign = l->writhe() - k.writhe();
    if (std::abs(sign) != 1) {
        return "a kink changes the writhe by one";
    }
    // <kink D> = -A^(+-3) <D>.
    const auto b = kauffman_bracket(k);
    const auto c = kauffman_bracket(*l);
    if (!b || !c) {
        return "no bracket";
    }
    if (*c != b->multiply(LaurentPolynomial::monomial(big(-1), 3 * sign))) {
        return "bracket of a kink";
    }
    return same(*before, *after);
}

auto mirrored(const std::vector<std::int64_t>& letters, std::int64_t strands) -> fuzz::Verdict {
    const Link k = closure(braid_of(letters, strands));
    const auto m = k.mirror();
    if (!m) {
        return "no mirror";
    }
    const auto x = invariants(k);
    const auto y = invariants(*m);
    if (!x || !y) {
        return fuzz::skip();
    }
    LaurentPolynomial reversed;
    for (const auto& [e, c] : x->jones.terms) {
        reversed.terms.emplace(-e, c);
    }
    if (y->jones != reversed) {
        return "V(mirror)(t) = V(1/t)";
    }
    return holds(y->signature == -x->signature && y->determinant == x->determinant &&
                     m->writhe() == -k.writhe(),
                 "mirror");
}

// The Seifert matrix is a second route to the Alexander polynomial and to the signature.
auto seifert(const std::vector<std::int64_t>& letters, std::int64_t strands) -> fuzz::Verdict {
    const Braid b = braid_of(letters, strands);
    const Link k = closure(b);
    const auto v = seifert_matrix(b.word, b.strands);
    const auto x = invariants(k);
    if (!v || !x) {
        return fuzz::skip();
    }
    const std::size_t n = v->rows;
    const IntMatrix flipped = v->transposed();
    const auto combine = [&](std::int64_t factor) {
        IntMatrix m = *v;
        for (auto [row, other] : std::views::zip(m.data, flipped.data)) {
            for (auto [t, s] : std::views::zip(row, other)) {
                t = t + big(factor) * s;
            }
        }
        return m;
    };
    const IntMatrix symmetric = combine(1);
    const auto s = inertia(symmetric);
    const auto d = determinant(symmetric);
    if (!s || !d) {
        return "no inertia";
    }
    if (s->signature() != x->signature) {
        return std::format("Goeritz {} and Seifert {}", x->signature, s->signature());
    }
    if (d->abs() != x->determinant) {
        return "determinant";
    }
    // Delta(u) u^n = +- det(V - u^2 V^T) at s = u, Delta being symmetric of top degree at most n.
    for (const std::int64_t u : {2, 3, 5}) {
        const auto value = determinant(combine(-u * u));
        if (!value) {
            return "no determinant";
        }
        BigInt sum;
        for (const auto& [e, c] : x->alexander.terms) {
            const std::int64_t shifted = e + static_cast<std::int64_t>(n);
            if (shifted < 0) {
                return "Alexander polynomial too broad for the Seifert surface";
            }
            sum = sum + c * big(u).pow(static_cast<std::uint64_t>(shifted));
        }
        if (sum.abs() != value->abs()) {
            return "Fox calculus and Seifert matrix give different Alexander polynomials";
        }
    }
    return fuzz::pass();
}

// HOMFLY-PT specializes to Jones (v = t) and Alexander-Conway (v = 1), z = s - 1/s.
auto specializations(const std::vector<std::int64_t>& letters, std::int64_t strands)
    -> fuzz::Verdict {
    const auto x = invariants(braid_of(letters, strands));
    if (!x) {
        return fuzz::skip();
    }
    const auto z = LaurentPolynomial::monomial(big(1), 1).add(
        LaurentPolynomial::monomial(big(-1), -1));
    // Everything is multiplied by z^low so that no negative power of z is left.
    int low = 0;
    for (const auto& [power, c] : x->homfly.terms) {
        low = std::max(low, -power.second);
    }
    const auto power_of_z = [&](int e) {
        auto out = LaurentPolynomial::monomial(big(1), 0);
        for (int i = 0; i < e; ++i) {
            out = out.multiply(z);
        }
        return out;
    };
    LaurentPolynomial jones;
    LaurentPolynomial conway;
    for (const auto& [power, c] : x->homfly.terms) {
        const auto base = power_of_z(power.second + low);
        jones = jones.add(base.multiply(LaurentPolynomial::monomial(c, 2 * power.first)));
        conway = conway.add(base.multiply(LaurentPolynomial::monomial(c, 0)));
    }
    if (jones != x->jones.multiply(power_of_z(low))) {
        return "HOMFLY-PT at v = t is not the Jones polynomial";
    }
    const auto expected = x->alexander.multiply(power_of_z(low));
    return holds(conway == expected ||
                     (x->components > 1 && conway.add(expected) == LaurentPolynomial{}),
                 "HOMFLY-PT at v = 1 is not the Alexander polynomial: " + conway.to_string("s") +
                     " and " + expected.to_string("s"));
}

// t^-1 V(+) - t V(-) = (t^1/2 - t^-1/2) V(0), and the same for HOMFLY-PT.
auto skein(const std::vector<std::int64_t>& letters, std::int64_t strands, std::uint64_t seed)
    -> fuzz::Verdict {
    const Braid b = braid_of(letters, strands);
    if (b.word.empty()) {
        return fuzz::skip();
    }
    fuzz::Source source(seed);
    const std::size_t at = source.below(b.word.size());
    Braid plus = b;
    Braid minus = b;
    Braid smooth = b;
    plus.word.at(at) = std::abs(b.word.at(at));
    minus.word.at(at) = -std::abs(b.word.at(at));
    smooth.word.erase(std::next(smooth.word.begin(), static_cast<std::ptrdiff_t>(at)));
    const auto p = jones_polynomial(closure(plus));
    const auto m = jones_polynomial(closure(minus));
    const auto o = jones_polynomial(closure(smooth));
    if (!p || !m || !o) {
        return "no Jones polynomial";
    }
    const auto left = p->multiply(LaurentPolynomial::monomial(big(1), -2))
                          .add(m->multiply(LaurentPolynomial::monomial(big(-1), 2)));
    const auto right = o->multiply(LaurentPolynomial::monomial(big(1), 1).add(
        LaurentPolynomial::monomial(big(-1), -1)));
    if (left != right) {
        return "skein relation of the Jones polynomial";
    }
    const auto x = homfly_polynomial(plus.word, b.strands);
    const auto y = homfly_polynomial(minus.word, b.strands);
    const auto w = homfly_polynomial(smooth.word, b.strands);
    if (!x || !y || !w) {
        return "no HOMFLY-PT";
    }
    std::map<std::pair<int, int>, BigInt> difference;
    const auto collect = [&](const HomflyPolynomial& q, int dv, int dz, int factor) {
        for (const auto& [power, c] : q.terms) {
            const std::pair<int, int> shifted{power.first + dv, power.second + dz};
            BigInt& t = difference[shifted];
            t = t + big(factor) * c;
        }
    };
    collect(*x, -1, 0, 1);
    collect(*y, 1, 0, -1);
    collect(*w, 0, 1, -1);
    return holds(std::ranges::all_of(difference, [](const auto& e) { return e.second.is_zero(); }),
                 "skein relation of HOMFLY-PT");
}

// Components, signs and linking numbers against the permutation of the braid.
auto permutation(const std::vector<std::int64_t>& letters, std::int64_t strands)
    -> fuzz::Verdict {
    const Braid b = braid_of(letters, strands);
    const Link k = closure(b);
    // strand[place] follows the strands up the braid.
    std::vector<std::size_t> strand(b.strands);
    std::ranges::iota(strand, std::size_t{0});
    for (const int g : b.word) {
        const auto i = static_cast<std::size_t>(std::abs(g));
        std::swap(strand.at(i - 1), strand.at(i));
    }
    // The closure joins the strand ending at a place to the one starting there.
    std::vector<std::size_t> cycle(b.strands, b.strands);
    std::size_t cycles = 0;
    for (std::size_t start = 0; start < b.strands; ++start) {
        if (cycle[start] != b.strands) {
            continue;
        }
        for (std::size_t i = start; cycle[i] == b.strands; i = strand[i]) {
            cycle[i] = cycles;
        }
        ++cycles;
    }
    if (k.components() != cycles || k.crossings() != b.word.size()) {
        return "components";
    }
    std::int64_t writhe = 0;
    std::map<std::pair<std::size_t, std::size_t>, std::int64_t> between;
    std::ranges::iota(strand, std::size_t{0});
    for (const int g : b.word) {
        const auto i = static_cast<std::size_t>(std::abs(g));
        const int s = g > 0 ? 1 : -1;
        writhe += s;
        const auto x = cycle.at(strand.at(i - 1));
        const auto y = cycle.at(strand.at(i));
        if (x != y) {
            between[{std::min(x, y), std::max(x, y)}] += s;
        }
        std::swap(strand.at(i - 1), strand.at(i));
    }
    if (k.writhe() != writhe) {
        return "writhe";
    }
    for (std::size_t c = 0; c < k.crossings(); ++c) {
        if (k.sign(c) != Result<int>{b.word[c] > 0 ? 1 : -1}) {
            return "sign";
        }
    }
    // The numbering of components differs, so the linking numbers are compared as a multiset.
    std::vector<std::int64_t> expected;
    std::vector<std::int64_t> found;
    for (std::size_t x = 0; x < cycles; ++x) {
        for (std::size_t y = x + 1; y < cycles; ++y) {
            expected.push_back(between[{x, y}] / 2);
            const auto l = k.linking_number(x, y);
            if (!l) {
                return "no linking number";
            }
            found.push_back(*l);
        }
    }
    std::ranges::sort(expected);
    std::ranges::sort(found);
    return holds(found == expected && !k.linking_number(0, 0), "linking numbers");
}

// Values at t = 1 and t = -1, genus bounds, and the diagram read back.
auto special_values(const std::vector<std::int64_t>& letters, std::int64_t strands)
    -> fuzz::Verdict {
    const Link k = closure(braid_of(letters, strands));
    const auto x = invariants(k);
    if (!x) {
        return fuzz::skip();
    }
    if (x->jones.at_unit(1) != Result<BigInt>{big(-2).pow(x->components - 1)}) {
        return "V(1) = (-2)^(components - 1)";
    }
    // t = -1 is s = i.
    BigInt real;
    BigInt imaginary;
    for (const auto& [e, c] : x->jones.terms) {
        const auto r = ((e % 4) + 4) % 4;
        BigInt& part = r % 2 == 0 ? real : imaginary;
        part = r < 2 ? part + c : part - c;
    }
    if (real * real + imaginary * imaginary != x->determinant * x->determinant) {
        return "|V(-1)| is not the determinant";
    }
    if (x->components == 1) {
        if (x->alexander.at_unit(1) != Result<BigInt>{big(1)}) {
            return "Delta(1) = 1";
        }
        const auto g = genus_bounds(k);
        if (!g || g->lower > g->upper) {
            return "genus bounds";
        }
        if (static_cast<std::size_t>(std::abs(x->signature)) > 2 * g->upper) {
            return "|signature| <= 2 genus";
        }
    }
    const auto again = Link::from_pd(k.pd(), k.free_loops());
    if (!again || again->components() != k.components() || again->free_loops() != k.free_loops() ||
        again->writhe() != k.writhe()) {
        return "the diagram read back";
    }
    // A code does not orient a component that only passes over; where the signs come back, so
    // must the Seifert circles.
    bool same_signs = true;
    for (std::size_t c = 0; c < k.crossings(); ++c) {
        same_signs = same_signs && again->sign(c) == k.sign(c);
    }
    if (same_signs ? again->seifert_circles() != k.seifert_circles() : k.components() == 1) {
        return "the orientation read back";
    }
    return holds((k.seifert_circles() + k.crossings()) % 2 == k.components() % 2, "parity");
}

// Arbitrary codes: refused, or a diagram on which the invariants agree with one another.
auto codes(std::uint64_t seed, std::int64_t n) -> fuzz::Verdict {
    fuzz::Source source(seed);
    std::vector<std::size_t> ends;
    for (std::int64_t e = 0; e < 2 * n; ++e) {
        ends.push_back(static_cast<std::size_t>(e));
        ends.push_back(static_cast<std::size_t>(e));
    }
    for (std::size_t i = ends.size(); i > 1; --i) {
        std::swap(ends.at(i - 1), ends.at(source.below(i)));
    }
    std::vector<PdCrossing> pd;
    for (auto it = ends.begin(); it != ends.end(); std::advance(it, 4)) {
        PdCrossing x{};
        std::ranges::copy_n(it, 4, x.begin());
        pd.push_back(x);
    }
    const auto k = Link::from_pd(pd);
    if (!k) {
        return holds(k == std::unexpected(MathError::domain_error), "refused oddly");
    }
    if (n == 0) {
        return fuzz::pass();
    }
    const auto x = invariants(*k);
    if (!x) {
        return fuzz::skip();
    }
    if (x->jones.at_unit(1) != Result<BigInt>{big(-2).pow(x->components - 1)}) {
        return "V(1) of a random diagram";
    }
    if (x->components != 1) {
        return fuzz::pass();
    }
    const auto at_minus_one = x->alexander.at_unit(-1);
    return holds(x->alexander.at_unit(1) == Result<BigInt>{big(1)} && at_minus_one &&
                     at_minus_one->abs() == x->determinant,
                 "Alexander and Goeritz of a random diagram");
}

auto ring(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto draw = [&] {
        LaurentPolynomial p;
        for (std::uint64_t i = source.below(4); i > 0; --i) {
            p = p.add(LaurentPolynomial::monomial(
                big(static_cast<std::int64_t>(source.below(7)) - 3),
                static_cast<std::int64_t>(source.below(9)) - 4));
        }
        return p;
    };
    const auto a = draw();
    const auto b = draw();
    const auto c = draw();
    if (a.multiply(b.add(c)) != a.multiply(b).add(a.multiply(c)) || a.multiply(b) != b.multiply(a)) {
        return "ring laws";
    }
    for (const int x : {1, -1}) {
        if (*a.multiply(b).at_unit(x) != *a.at_unit(x) * *b.at_unit(x)) {
            return "evaluation";
        }
    }
    const bool nonzero =
        std::ranges::all_of(a.terms, [](const auto& t) { return !t.second.is_zero(); });
    return holds(nonzero && !a.at_unit(2) && a.is_zero() == (a.to_string("s") == "0"),
                 "polynomial");
}
auto printing(const std::vector<std::int64_t>& letters, std::int64_t strands) -> fuzz::Verdict {
    const Braid b = braid_of(letters, strands);
    const auto p = homfly_polynomial(b.word, b.strands);
    return holds(p && !p->to_string().empty() && !p->terms.empty(), "HomflyPolynomial::to_string");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto letters = fuzz::vectors_of(integers(-3, 3), 0, 8);
    const auto strands = integers(1, 4);
    return fuzz::Suite("fuzz: nimblecas.knots", 200)
        .function("from_braid", permutation, letters, strands)
        .function("jones_polynomial", markov, letters, strands, seeds)
        .function("kauffman_bracket", reidemeister_one, letters, strands, seeds)
        .function("mirror", mirrored, letters, strands)
        .function("seifert_matrix", seifert, letters, strands)
        .function("homfly_polynomial", specializations, letters, strands)
        .law("skein", skein, letters, strands, seeds)
        .function("alexander_polynomial", special_values, letters, strands)
        .function("signature", seifert, letters, integers(4, 5))
        .function("determinant", special_values, letters, integers(2, 5))
        .function("genus_bounds", special_values, letters, integers(2, 3))
        .function("wirtinger_presentation", markov, letters, integers(2, 3), seeds)
        .function("from_pd", codes, seeds, integers(0, 4))
        .function("monomial", ring, seeds)
        .function("to_string", printing, letters, strands)
        .run();
}
