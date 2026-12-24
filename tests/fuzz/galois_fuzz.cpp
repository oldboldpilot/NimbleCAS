// Fuzz tests for nimblecas.galois (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The independent check is Chebotarev's theorem: for a prime that does not divide the
// discriminant, the degrees of the factors of f modulo p are the cycle type of an element of the
// group, and every cycle type of the group occurs for some prime.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.finite_field;
import nimblecas.permutation_group;
import nimblecas.galois;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::galois;

namespace {

using i64 = std::int64_t;
using Picks = std::vector<i64>;
using Type = std::map<std::size_t, std::size_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(i64 v) -> BigInt { return BigInt::from_i64(v); }
auto ints(const Picks& c) -> std::vector<BigInt> {
    return std::ranges::to<std::vector<BigInt>>(
        c | std::views::transform([](i64 v) { return big(v); }));
}
auto rational(const std::vector<BigInt>& c) -> BigRationalPoly {
    return BigRationalPoly::from_coeffs(std::ranges::to<std::vector<BigRational>>(
        c | std::views::transform([](const BigInt& v) { return BigRational::from_bigint(v); })));
}
auto monic(Picks c) -> std::vector<BigInt> {
    c.push_back(1);
    return ints(c);
}

auto primes() -> const std::map<std::uint64_t, gf::PolynomialRing>& {
    static const auto rings = [] {
        std::map<std::uint64_t, gf::PolynomialRing> out;
        for (std::uint64_t p = 2; p < 1000; ++p) {
            if (const auto field = gf::Field::extension(p, 1)) {
                out.emplace(p, gf::PolynomialRing(*field));
            }
        }
        return out;
    }();
    return rings;
}

// The factor degrees modulo a prime, or nothing when a factor repeats.
auto pattern(const std::vector<BigInt>& f, std::uint64_t p, const gf::PolynomialRing& ring)
    -> std::optional<Type> {
    const BigInt modulus = BigInt::from_u64(p);
    gf::FieldPoly reduced;
    for (const BigInt& c : f) {
        BigInt r = c.mod(modulus).value_or(BigInt::from_i64(-987654321));
        r = r.is_negative() ? r.add(modulus) : r;
        reduced.push_back({std::stoull(r.to_string())});
    }
    // distinct_degree refuses a repeated factor.
    const auto monic = ring.monic(reduced);
    if (!monic) {
        return Type{{0, 1}};  // no element has this cycle type
    }
    const auto parts = ring.distinct_degree(*monic);
    if (!parts) {
        return std::nullopt;
    }
    Type type;
    for (const auto& [product, degree] : *parts) {
        type[degree] += (product.size() - 1) / degree;
    }
    return type;
}

auto chebotarev(const std::vector<BigInt>& f, const GaloisGroup& g) -> fuzz::Verdict {
    std::set<Type> allowed;
    const auto elements = g.group.elements();
    if (!elements) { return "elements gives an error"; }
    for (const auto& x : *elements) {
        allowed.insert(x.cycle_type());
    }
    std::set<Type> seen;
    const std::size_t degree = f.size() - 1;
    for (const auto& [p, ring] : primes()) {
        if (const auto type = pattern(f, p, ring)) {
            if (!allowed.contains(*type)) {
                return std::format("{}: a factorization type outside the group modulo {}", g.name,
                                   p);
            }
            seen.insert(*type);
        }
    }
    // All but the identity, which is rare in a large group.
    allowed.erase(Type{{1, degree}});
    return holds(std::ranges::includes(seen, allowed),
                 std::format("{}: the group has a cycle type that no prime shows", g.name));
}

auto judged(const std::vector<BigInt>& f) -> fuzz::Verdict {
    const auto g = galois_group(rational(f));
    if (!g) {
        const auto irreducible = is_irreducible(rational(f));
        return g == std::unexpected(MathError::domain_error) && irreducible == false
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused: {}", to_string_view(g.error()))};
    }
    if (g->order != g->group.order() || g->solvable != g->group.is_solvable() ||
        !g->group.is_transitive() ||
        g->discriminant != discriminant(g->polynomial)) {
        return "inconsistent";
    }
    return chebotarev(g->polynomial, *g);
}

auto random_polynomials(const Picks& c) -> fuzz::Verdict { return judged(monic(c)); }

// Families with a small group, which random coefficients almost never give.
auto special_families(i64 kind, i64 a, i64 b) -> fuzz::Verdict {
    switch (kind) {
        case 0:  // biquadratic: inside D4
            return judged(monic({b, 0, a, 0}));
        case 1:  // pure quartic
            return judged(monic({a, 0, 0, 0}));
        case 2:  // Shanks's cyclic cubic
            return judged(monic({-1, -(a + 3), -a}));
        case 3:  // pure quintic
            return judged(monic({a, 0, 0, 0, 0}));
        case 4:  // Emma Lehmer's cyclic quintic
            return judged(monic({1, a * a * a + 4 * a * a + 10 * a + 10,
                                 a * a * a * a + 5 * a * a * a + 11 * a * a + 15 * a + 5,
                                 -(2 * a * a * a + 6 * a * a + 10 * a + 10), a * a}));
        case 5:  // x^4 - 2a(1 + b^2) x^2 + a^2 b^2 (1 + b^2) is cyclic
            return judged(monic({a * a * b * b * (1 + b * b), 0, -2 * a * (1 + b * b), 0}));
        default:  // trinomial quintics
            return judged(monic({b, a, 0, 0, 0}));
    }
}

// The group does not change under x -> x + k, x -> k x and x -> 1/x. One of them in each case:
// every group costs up to a second in a debug build.
auto substitutions(const Picks& c, i64 k, i64 kind) -> fuzz::Verdict {
    const auto f = monic(c);
    const auto g = galois_group(rational(f));
    if (!g) {
        return fuzz::skip();
    }
    auto other = f;
    if (kind == 0) {  // f(x + k) by repeated synthetic division
        for (std::size_t i = 0; i + 1 < other.size(); ++i) {
            for (std::size_t j = other.size() - 1; j-- > i;) {
                const std::size_t above = j + 1;
                other[j] = other[j].add(other[above].multiply(big(k)));
            }
        }
        if (discriminant(other) != discriminant(f)) {
            return "discriminant of a shift";
        }
    } else if (kind == 1) {
        BigInt power = big(1);
        for (BigInt& v : other) {
            v = v.multiply(power);
            power = power.multiply(big(k == 0 ? 1 : k));
        }
    } else if (kind == 2 && f.size() > 2) {
        std::ranges::reverse(other);
    } else {
        return holds(is_solvable_by_radicals(rational(f)) == g->solvable, "solvability disagrees");
    }
    const auto h = galois_group(rational(other));
    return holds(h && h->name == g->name, "the group changed under a substitution");
}

auto irreducibility(const Picks& a, const Picks& b) -> fuzz::Verdict {
    const auto f = monic(a);
    const auto g = monic(b);
    const auto product = rational(f).multiply(rational(g));
    if (product.degree() <= 5 && f.size() > 1 && g.size() > 1 &&
        is_irreducible(product) != false) {
        return "a product is irreducible";
    }
    if (f.size() < 2) {
        return holds(!is_irreducible(rational(f)), "a constant");
    }
    // Irreducible modulo a prime implies irreducible.
    const auto irreducible = is_irreducible(rational(f));
    if (!irreducible) {
        return "no answer";
    }
    for (const std::uint64_t p : {2, 3, 5, 7, 11, 13}) {
        const auto type = pattern(f, p, primes().at(p));
        if (type && *type == Type{{f.size() - 1, 1}} && !*irreducible) {
            return "irreducible modulo p, called reducible";
        }
    }
    return fuzz::pass();
}

auto form(const Picks& numerators, const Picks& denominators) -> fuzz::Verdict {
    std::vector<BigRational> c;
    for (auto&& [n, d] : std::views::zip(numerators, denominators)) {
        c.push_back(*BigRational::make(big(n), big(d)));
    }
    const auto f = BigRationalPoly::from_coeffs(c);
    const auto g = integral_form(f);
    if (f.degree() < 1 || f.degree() > 5) {
        return holds(!g, "accepted a bad degree");
    }
    if (!g || g->back() != big(1) || static_cast<i64>(g->size()) != f.degree() + 1) {
        return "not monic of the same degree";
    }
    // g(k x) is k^n times monic f for some integer k >= 1.
    const auto m = f.monic();
    if (!m) { return "monic gives an error"; }
    for (i64 k = 1; k <= 3600; ++k) {
        bool same = true;
        BigRational scale = BigRational::from_int(1);
        for (std::size_t i = static_cast<std::size_t>(f.degree()) + 1; i-- > 0;) {
            same = same && BigRational::from_bigint(g->at(i)) == m->coefficient(i).multiply(scale);
            scale = scale.multiply(BigRational::from_int(k));
        }
        if (same) {
            return fuzz::pass();
        }
    }
    return "not a scaling of f";
}

// A polynomial with known integer roots has the resolvent with the known values.
auto resolvents(const Picks& roots, const Picks& exponents) -> fuzz::Verdict {
    const std::size_t n = roots.size();
    std::vector<BigInt> f{big(1)};
    for (const i64 r : roots) {
        std::vector<BigInt> next(f.size() + 1);
        auto low = next.begin();
        for (const BigInt& c : f) {
            *low = low->subtract(c.multiply(big(r)));
            ++low;
            *low = low->add(c);
        }
        f = std::move(next);
    }
    std::vector<std::vector<std::uint32_t>> theta(1);
    for (std::size_t i = 0; i < n; ++i) {
        theta.front().push_back(
            static_cast<std::uint32_t>(i < exponents.size() ? exponents.at(i) : 0));
    }
    // The values under all numberings of the roots, one for each distinct monomial.
    std::vector<std::size_t> places;
    for (std::size_t i = 0; i < n; ++i) {
        places.push_back(i);
    }
    std::map<std::vector<std::uint32_t>, BigInt> values;
    do {
        std::vector<std::uint32_t> image(n);
        for (auto&& [place, e] : std::views::zip(places, theta.front())) {
            image.at(place) = e;
        }
        BigInt value = big(1);
        for (auto&& [r, e] : std::views::zip(roots, image)) {
            value = value.multiply(big(r).pow(e));
        }
        values.emplace(image, value);
    } while (std::ranges::next_permutation(places).found);
    const auto got = resolvent(f, theta);
    if (!got || got->size() != values.size() + 1) {
        return "wrong degree";
    }
    std::set<BigInt> want;
    for (const auto& [image, value] : values) {
        want.insert(value);
    }
    const auto found = integer_roots(*got);
    std::set<BigInt> distinct;
    for (const i64 r : roots) {
        distinct.insert(big(r));
    }
    const auto own = integer_roots(f);
    return holds(found && std::ranges::equal(*found, want) && own &&
                     std::ranges::equal(*own, distinct),
                 "wrong roots");
}

}  // namespace

auto main() -> int {
    const auto coefficient = fuzz::integers(-6, 6);
    return fuzz::Suite("fuzz: nimblecas.galois", 40)
        .law("random_polynomials", random_polynomials, fuzz::vectors_of(coefficient, 1, 5))
        .law("special_families", special_families, fuzz::integers(0, 6), fuzz::integers(-12, 12),
             fuzz::integers(-20, 20))
        .law("substitutions", substitutions, fuzz::vectors_of(coefficient, 1, 5),
             fuzz::integers(-3, 3), fuzz::integers(0, 3))
        .law("irreducibility", irreducibility, fuzz::vectors_of(coefficient, 0, 4),
             fuzz::vectors_of(coefficient, 0, 4))
        .law("form", form, fuzz::vectors_of(coefficient, 0, 7),
             fuzz::vectors_of(fuzz::integers(1, 6), 7, 7))
        .law("resolvents", resolvents, fuzz::vectors_of(coefficient, 1, 4),
             fuzz::vectors_of(fuzz::integers(0, 3), 0, 4))
        .function("resolvent", resolvent,
                  fuzz::mapped(fuzz::vectors_of(coefficient, 0, 4), monic),
                  fuzz::vectors_of(fuzz::vectors_of(
                                       fuzz::mapped(fuzz::integers(0, 5),
                                                    [](i64 v) {
                                                        return static_cast<std::uint32_t>(v);
                                                    }),
                                       2, 3),
                                   1, 2))
        // The contract alone, on any rational coefficients.
        .function("galois_group",
                  [](const std::vector<BigInt>& c) {
                      return galois_group(rational(c)).transform(
                          [](const GaloisGroup& g) { return g.name; });
                  },
                  fuzz::mapped(fuzz::vectors_of(coefficient, 0, 7), ints))
        .function("is_irreducible",
                  [](const std::vector<BigInt>& c) { return is_irreducible(rational(c)); },
                  fuzz::mapped(fuzz::vectors_of(coefficient, 0, 7), ints))
        .function("is_solvable_by_radicals",
                  [](const std::vector<BigInt>& c) { return is_solvable_by_radicals(rational(c)); },
                  fuzz::mapped(fuzz::vectors_of(coefficient, 0, 7), ints))
        .function("integral_form",
                  [](const std::vector<BigInt>& c) { return integral_form(rational(c)); },
                  fuzz::mapped(fuzz::vectors_of(coefficient, 0, 7), ints))
        .function("discriminant", discriminant,
                  fuzz::mapped(fuzz::vectors_of(coefficient, 0, 7), ints))
        .function("integer_roots", integer_roots,
                  fuzz::mapped(fuzz::vectors_of(coefficient, 0, 7), ints))
        .run();
}
