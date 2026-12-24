// Fuzz tests for nimblecas.permutation_group (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Groups on at most six points are compared with their closure under multiplication, listed here,
// and every subgroup, class and colouring count with its definition applied to that list.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.permutation_group;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::permgroup;

namespace {

using i64 = std::int64_t;
using Picks = std::vector<i64>;
using Set = std::set<Permutation>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto size_of(const BigInt& v) -> std::size_t { return std::stoull(v.to_string()); }

// The permutation of n points of a given rank (the factorial number system).
auto unrank(std::size_t n, i64 rank) -> Result<Permutation> {
    std::vector<Point> left;
    for (Point i = 0; i < n; ++i) {
        left.push_back(i);
    }
    std::vector<Point> images;
    auto r = static_cast<std::size_t>(rank);
    while (!left.empty()) {
        const auto at = left.begin() + static_cast<std::ptrdiff_t>(r % left.size());
        r /= left.size();
        images.push_back(*at);
        left.erase(at);
    }
    return Permutation::make(std::move(images));
}
auto times(const Permutation& a, const Permutation& b) -> Result<Permutation> { return a.then(b); }

auto closure(std::size_t n, const std::vector<Permutation>& generators) -> Set {
    return Permutation::identity(n).transform([&](const auto& id) -> Set {
        Set seen{id};
        std::vector<Permutation> queue{id};
        for (std::size_t head = 0; head < queue.size(); ++head) {
            for (const auto& g : generators) {
                auto next = times(queue[head], g);
                if (!next) {
                    return {};  // the closure of nothing: never a group
                }
                if (seen.insert(*next).second) {
                    queue.push_back(*std::move(next));
                }
            }
        }
        return seen;
    }).value_or(Set{});
}
auto list_of(const Group& g) -> Set { return closure(g.degree(), g.generators()); }

struct Sample {
    Group group;
    Set all;
};
auto sample(i64 degree, const Picks& picks) -> Result<Sample> {
    const auto n = static_cast<std::size_t>(degree);
    return try_transform(picks, [&](i64 p) { return unrank(n, p); }).and_then([&](const std::vector<Permutation>& generators) {
        return Group::make(n, generators).transform([&](const Group& group) { return Sample{group, closure(n, generators)}; });
    });
}
auto equals(const Result<Group>& g, const Set& want) -> bool { return g && list_of(*g) == want; }
auto filter(const Set& all, const auto& keep) -> Set {
    return std::ranges::to<Set>(all | std::views::filter(keep));
}
auto commutators(const Set& a, const Set& b, std::size_t n) -> Set {
    std::vector<Permutation> list;
    Set seen;
    for (const auto& x : a) {
        for (const auto& y : b) {
            const auto c = zip_results(times(x.inverse(), y.inverse()), times(x, y)).and_then(unpacked([&](const auto& first, const auto& second) { return times(first, second); })).value_or(x);
            if (seen.insert(c).second) {
                list.push_back(c);
            }
        }
    }
    return closure(n, list);
}
auto is_normal_in(const Set& sub, const Set& all) -> bool {
    return std::ranges::all_of(sub, [&](const Permutation& x) {
        return std::ranges::all_of(all, [&](const Permutation& g) {
            return x.conjugate_by(g).transform([&](const auto& value) { return sub.contains(value); }).value_or(false);
        });
    });
}

auto elements_and_orbits(i64 n, const Picks& picks, i64 other, i64 point) -> fuzz::Verdict {
    const auto sample_result = sample(n, picks);
    if (!sample_result) { return "sample gives an error"; }
    const auto& [g, all] = *sample_result;
    const auto h = unrank(static_cast<std::size_t>(n), other);
    if (!h) { return "unrank gives an error"; }
    if (size_of(g.order()) != all.size() || g.contains(*h) != all.contains(*h)) {
        return "order or membership";
    }
    const auto elements = g.elements();
    if (!elements || !std::ranges::equal(*elements, all)) {
        return "elements";
    }
    const auto p = static_cast<Point>(point % n);
    std::set<Point> orbit;
    for (const auto& x : all) {
        orbit.insert(x.images().at(p));
    }
    const auto found = g.orbit(p);
    if (!found || !std::ranges::equal(*found, orbit)) {
        return "orbit";
    }
    const auto orbits = g.orbits();
    std::size_t total = 0;
    for (const auto& o : orbits) {
        total += o.size();
    }
    if (total != static_cast<std::size_t>(n) || g.is_transitive() != (orbits.size() == 1)) {
        return "orbits";
    }
    const std::array<Point, 2> points{p, static_cast<Point>((point / 7) % n)};
    if (!equals(g.stabilizer(points), filter(all, [&](const Permutation& x) {
                    return x.images().at(points[0]) == points[0] &&
                           x.images().at(points[1]) == points[1];
                }))) {
        return "stabilizer";
    }
    const auto random = g.random_element(static_cast<std::uint64_t>(other));
    return holds(all.contains(random) && closure(g.degree(), g.strong_generators()) == all &&
                     g.base().size() <= g.degree() && g.degree() == static_cast<std::size_t>(n),
                 "random element or strong generators");
}

auto words(i64 n, const Picks& picks, i64 other) -> fuzz::Verdict {
    const auto made = sample(n, picks);
    if (!made) { return "sample gives an error"; }
    const auto& [g, all] = *made;
    const auto h = unrank(static_cast<std::size_t>(n), other);
    if (!h) { return "unrank gives an error"; }
    const auto word = g.word(*h);
    if (!all.contains(*h)) {
        return holds(!word, "a word for an element outside");
    }
    if (!word) {
        return "no word";
    }
    auto product = Permutation::identity(g.degree());
    if (!product) { return "identity gives an error"; }
    for (const std::size_t letter : *word) {
        const auto times_result = times(*product, g.generators().at(letter - 1));
        if (!times_result) { return "times gives an error"; }
        *product = *times_result;
    }
    return holds(*product == *h, "the word does not give the element");
}

auto subgroups(i64 n, const Picks& picks, const Picks& others) -> fuzz::Verdict {
    const auto made_too = sample(n, picks);
    if (!made_too) { return "sample gives an error"; }
    const auto& [g, all] = *made_too;
    const auto other_made = sample(n, others);
    if (!other_made) { return "sample gives an error"; }
    const auto& [h, sub] = *other_made;
    const bool inside = std::ranges::includes(all, sub);
    if (g.is_subgroup(h) != inside) {
        return "is_subgroup";
    }
    const auto commute = [](const Permutation& a, const Permutation& b) {
        return zip_results(times(a, b), times(b, a)).transform(unpacked([&](const auto& first, const auto& second) { return first == second; }));
    };
    if (!equals(g.centralizer(h), filter(all, [&](const Permutation& x) {
                    return std::ranges::all_of(sub, [&](const auto& y) { return commute(x, y).transform([&](const auto& value) { return value; }).value_or(false); });
                })) ||
        !equals(g.normalizer(h), filter(all, [&](const Permutation& x) {
                    return std::ranges::all_of(sub, [&](const auto& y) {
                        return y.conjugate_by(x).transform([&](const auto& value) { return sub.contains(value); }).value_or(false);
                    });
                }))) {
        return "centralizer or normalizer";
    }
    if (!equals(g.center(), filter(all, [&](const Permutation& x) {
                    return std::ranges::all_of(all, [&](const auto& y) { return commute(x, y).transform([&](const auto& value) { return value; }).value_or(false); });
                }))) {
        return "center";
    }
    if (!inside) {
        return holds(!g.is_normal(h) && !g.commutator_subgroup(g, h), "accepted an outsider");
    }
    if (g.is_normal(h) != is_normal_in(sub, all)) {
        return "is_normal";
    }
    std::vector<Permutation> conjugates;
    for (const auto& y : sub) {
        for (const auto& x : all) {
            const auto conjugate_by_result = y.conjugate_by(x);
            if (!conjugate_by_result) { return "conjugate_by gives an error"; }
            conjugates.push_back(*conjugate_by_result);
        }
    }
    const Set distinct(conjugates.begin(), conjugates.end());
    if (!equals(g.normal_closure(h.generators()),
                closure(g.degree(), {distinct.begin(), distinct.end()}))) {
        return "normal_closure";
    }
    return holds(equals(g.commutator_subgroup(g, h), commutators(all, sub, g.degree())),
                 "commutator_subgroup");
}

auto series(i64 n, const Picks& picks) -> fuzz::Verdict {
    const auto made = sample(n, picks);
    if (!made) { return "sample gives an error"; }
    const auto& [g, all] = *made;
    const auto derived = commutators(all, all, g.degree());
    if (list_of(g.derived_subgroup()) != derived) {
        return "derived_subgroup";
    }
    Set last = all;
    for (Set next = derived; next.size() != last.size(); next = commutators(next, next, g.degree())) {
        last = next;
    }
    Set lower = all;
    for (Set next = derived; next.size() != lower.size();
         next = commutators(lower, all, g.degree())) {
        lower = next;
    }
    const auto ds = g.derived_series();
    const auto lcs = g.lower_central_series();
    const bool abelian = derived.size() == 1;
    return holds(list_of(ds.back()) == last && list_of(lcs.back()) == lower &&
                     g.is_solvable() == (last.size() == 1) &&
                     g.is_nilpotent() == (lower.size() == 1) && g.is_abelian() == abelian,
                 "series");
}

auto composition(i64 n, const Picks& picks) -> fuzz::Verdict {
    const auto made = sample(n, picks);
    if (!made) { return "sample gives an error"; }
    const auto& [g, all] = *made;
    const auto chain = g.composition_series();
    const auto factors = g.composition_factors();
    if (!chain || !factors || chain->size() != factors->size() + 1 ||
        chain->front().order() != BigInt::from_i64(1) || list_of(chain->back()) != all) {
        return "no series";
    }
    auto factor = factors->begin();
    for (const auto& [low, high] : *chain | std::views::adjacent<2>) {
        const Set below = list_of(low);
        const Set above = list_of(high);
        if (below.size() >= above.size() || !std::ranges::includes(above, below) ||
            !is_normal_in(below, above) ||
            size_of(factor->order) != above.size() / below.size()) {
            return "not a subnormal chain";
        }
        // Simple quotient: the normal closure of the lower term and any new element is the upper.
        for (const auto& x : above) {
            if (below.contains(x)) {
                continue;
            }
            std::vector<Permutation> with = low.generators();
            with.push_back(x);
            if (!equals(high.normal_closure(with), above)) {
                return "a quotient that is not simple";
            }
        }
        const auto index = size_of(factor->order);
        const bool prime = std::ranges::none_of(std::views::iota(std::size_t{2}, index),
                                                [&](std::size_t d) { return index % d == 0; });
        if (factor->abelian != prime) {
            return "abelian";
        }
        ++factor;
    }
    const auto simple = g.is_simple();
    return holds(simple && *simple == (factors->size() == 1), "is_simple");
}

auto sylow(i64 n, const Picks& picks, i64 p) -> fuzz::Verdict {
    const auto made = sample(n, picks);
    if (!made) { return "sample gives an error"; }
    const auto& [g, all] = *made;
    const auto s = g.sylow_subgroup(static_cast<std::uint64_t>(p));
    if (p < 2 || std::ranges::any_of(std::views::iota(i64{2}, p), [p](i64 d) { return p % d == 0; })) {
        return holds(!s, "not a prime");
    }
    std::size_t part = 1;
    for (std::size_t rest = all.size(); rest % static_cast<std::size_t>(p) == 0;
         rest /= static_cast<std::size_t>(p)) {
        part *= static_cast<std::size_t>(p);
    }
    return holds(s && list_of(*s).size() == part && g.is_subgroup(*s), "not a Sylow subgroup");
}

auto classes(i64 n, const Picks& picks) -> fuzz::Verdict {
    const auto made = sample(n, picks);
    if (!made) { return "sample gives an error"; }
    const auto& [g, all] = *made;
    const auto found = g.conjugacy_classes();
    if (!found) {
        return "no classes";
    }
    std::set<Set> want;
    for (const auto& x : all) {
        Set orbit;
        for (const auto& h : all) {
            const auto conjugate_by_result = x.conjugate_by(h);
            if (!conjugate_by_result) { return "conjugate_by gives an error"; }
            orbit.insert(*conjugate_by_result);
        }
        want.insert(std::move(orbit));
    }
    std::set<Permutation> representatives;
    for (const auto& c : *found) {
        representatives.insert(c.representative);
        const auto it = std::ranges::find_if(
            want, [&](const Set& s) { return s.contains(c.representative); });
        if (it == want.end() || it->size() != c.size || *it->begin() != c.representative ||
            c.representative.order() != BigInt::from_u64(c.element_order)) {
            return "a wrong class";
        }
    }
    return holds(found->size() == want.size() && representatives.size() == want.size(),
                 "classes are missing");
}

auto characters(i64 n, const Picks& picks) -> fuzz::Verdict {
    const auto made = sample(n, picks);
    if (!made) { return "sample gives an error"; }
    const auto& [g, all] = *made;
    const auto table = g.character_table();
    if (!table) {
        return "no table";
    }
    const auto& kinds = table->classes;
    if (table->characters.size() != kinds.size()) {
        return "not square";
    }
    std::vector<std::vector<std::complex<double>>> rows;
    for (const auto& row : table->characters) {
        std::vector<std::complex<double>> values;
        for (const auto& v : row) {
            const auto approximate_result = approximate(v, table->exponent);
            if (!approximate_result) { return "approximate gives an error"; }
            values.push_back(*approximate_result);
        }
        rows.push_back(std::move(values));
    }
    const auto order = static_cast<double>(all.size());
    // Row orthogonality.
    for (const auto& a : rows) {
        for (const auto& b : rows) {
            std::complex<double> sum;
            for (auto&& [x, y, c] : std::views::zip(a, b, kinds)) {
                sum += x * std::conj(y) * static_cast<double>(c.size);
            }
            if (std::abs(sum / order - (&a == &b ? 1.0 : 0.0)) > 1e-8) {
                return "rows are not orthonormal";
            }
        }
    }
    // The number of fixed points is a character: a non-negative integer combination.
    for (const auto& a : rows) {
        std::complex<double> sum;
        for (auto&& [x, c] : std::views::zip(a, kinds)) {
            std::size_t fixed = 0;
            for (Point i = 0; i < g.degree(); ++i) {
                fixed += c.representative.images().at(i) == i ? 1U : 0U;
            }
            sum += std::conj(x) * static_cast<double>(c.size * fixed);
        }
        const auto m = sum / order;
        if (std::abs(m - std::round(m.real())) > 1e-8 || m.real() < -1e-8) {
            return "the permutation character does not decompose";
        }
    }
    // chi(x) chi(y) is a sum of characters: the tensor product decomposes.
    const auto& last = rows.back();
    for (const auto& a : rows) {
        std::complex<double> sum;
        for (auto&& [x, y, c] : std::views::zip(a, last, kinds)) {
            sum += std::conj(x) * y * y * static_cast<double>(c.size);
        }
        const auto m = sum / order;
        if (std::abs(m - std::round(m.real())) > 1e-8 || m.real() < -1e-8) {
            return "a tensor product does not decompose";
        }
    }
    return fuzz::pass();
}

auto colourings(i64 n, const Picks& picks, i64 k, i64 split) -> fuzz::Verdict {
    const auto made = sample(n, picks);
    if (!made) { return "sample gives an error"; }
    const auto& [g, all] = *made;
    const auto size = static_cast<std::size_t>(n);
    const auto colours = static_cast<std::size_t>(k);
    std::size_t total = 1;
    for (std::size_t i = 0; i < size; ++i) {
        total *= colours;
    }
    const std::vector<std::size_t> content{static_cast<std::size_t>(split % (n + 1)),
                                           size - static_cast<std::size_t>(split % (n + 1))};
    std::set<std::vector<std::size_t>> orbits;
    std::set<std::vector<std::size_t>> with_content;
    for (std::size_t code = 0; code < total; ++code) {
        std::vector<std::size_t> colouring;
        for (std::size_t i = 0, rest = code; i < size; ++i, rest /= colours) {
            colouring.push_back(rest % colours);
        }
        std::vector<std::size_t> least = colouring;
        for (const auto& x : all) {
            const auto moved = std::ranges::to<std::vector<std::size_t>>(
                x.images() |
                std::views::transform([&](Point i) { return colouring.at(i); }));
            least = std::min(least, moved);
        }
        orbits.insert(least);
        if (colours == 2 && static_cast<std::size_t>(std::ranges::count(least, 0U)) == content[0]) {
            with_content.insert(least);
        }
    }
    const auto counted = g.count_colourings(colours);
    if (!counted || size_of(*counted) != orbits.size()) {
        return "count_colourings";
    }
    if (colours == 2) {
        const auto exact = g.count_colourings_with_content(content);
        if (!exact || size_of(*exact) != with_content.size()) {
            return "count_colourings_with_content";
        }
    }
    const auto index = g.cycle_index();
    std::size_t sum = 0;
    for (const auto& term : *index) {
        sum += term.count;
    }
    return holds(sum == all.size(), "cycle_index");
}

auto permutations(i64 n, i64 a, i64 b, i64 e) -> fuzz::Verdict {
    const auto size = static_cast<std::size_t>(n);
    const auto x = unrank(size, a);
    const auto y = unrank(size, b);
    const auto id = Permutation::identity(size);
    if (!x || !y || !id) { return "unrank or identity gives an error"; }
    auto power = *id;
    for (i64 i = 0; i < std::abs(e); ++i) {
        const auto times_result = times(power, e < 0 ? x->inverse() : *x);
        if (!times_result) { return "times gives an error"; }
        power = *times_result;
    }
    if (x->power(e) != power || times(*x, x->inverse()) != *id) {
        return "power or inverse";
    }
    for (Point i = 0; i < size; ++i) {
        if (times(*x, *y).and_then([&](const auto& value) { return value.image(i); }) != y->images().at(x->images().at(i))) {
            return "then";
        }
    }
    const auto times_result_2 = times(y->inverse(), *x).and_then([&](const auto& value) { return times(value, *y); });
    if (!times_result_2) { return "times gives an error"; }
    if (x->conjugate_by(*y) != *times_result_2) {
        return "conjugate_by";
    }
    i64 order = 1;
    for (auto z = *x; !z.is_identity(); z = times(z, *x).value_or(x->inverse().is_identity() ? *x : x->inverse())) {
        ++order;
    }
    std::size_t inversions = 0;
    for (std::size_t i = 0; i < size; ++i) {
        for (std::size_t j = i + 1; j < size; ++j) {
            inversions += x->images().at(i) > x->images().at(j) ? 1U : 0U;
        }
    }
    std::size_t points = 0;
    for (const auto& [length, count] : x->cycle_type()) {
        points += length * count;
    }
    return holds(x->order() == BigInt::from_i64(order) &&
                     x->sign() == (inversions % 2 == 0 ? 1 : -1) && points == size &&
                     Permutation::from_cycles(size, x->cycles()) == *x && x->degree() == size &&
                     Permutation::make(x->images()) == *x && !x->to_string().empty(),
                 "order, sign or cycles");
}

// Larger groups: the orders of named groups and of a product.
auto named(i64 n, i64 m) -> fuzz::Verdict {
    const auto size = static_cast<std::size_t>(n);
    const auto factorial = [](i64 k) {
        BigInt r = BigInt::from_i64(1);
        for (i64 i = 2; i <= k; ++i) {
            r = r.multiply(BigInt::from_i64(i));
        }
        return r;
    };
    const auto s = symmetric_group(size);
    const auto a = alternating_group(size);
    const auto c = cyclic_group(static_cast<std::size_t>(m));
    const auto d = dihedral_group(static_cast<std::size_t>(m));
    if (!s || !a || !c || !d) {
        return "refused";
    }
    const auto product = direct_product(*s, *c);
    const auto q = quaternion_group();
    const auto mathieu = mathieu_group(size);
    return holds(s->order() == factorial(n) &&
                     a->order() == (n < 2 ? factorial(n) : factorial(n).divide(BigInt::from_i64(2)).value_or(BigInt::from_i64(-987654321))) &&
                     c->order() == BigInt::from_i64(m) && d->order() == BigInt::from_i64(2 * m) &&
                     product && product->order() == factorial(n).multiply(BigInt::from_i64(m)) &&
                     q && q->order() == BigInt::from_i64(8) &&
                     mathieu.has_value() == (n == 11 || n == 12 || n == 22 || n == 23 || n == 24),
                 "a named group has the wrong order");
}

auto sizes(i64 lo, i64 hi) -> fuzz::Domain<std::size_t> {
    return fuzz::mapped(fuzz::integers(lo, hi), [](i64 v) { return static_cast<std::size_t>(v); });
}

}  // namespace

auto main() -> int {
    const auto degree = fuzz::integers(1, 6);
    const auto rank = fuzz::integers(0, 719);
    const auto picks = fuzz::vectors_of(rank, 0, 3);
    return fuzz::Suite("fuzz: nimblecas.permutation_group", 150)
        .law("elements_and_orbits", elements_and_orbits, degree, picks, rank, rank)
        .law("words", words, degree, picks, rank)
        .law("subgroups", subgroups, fuzz::integers(1, 5), picks, picks)
        .law("series", series, fuzz::integers(1, 5), picks)
        .law("composition", composition, fuzz::integers(1, 5), picks)
        .law("sylow", sylow, degree, picks, fuzz::integers(0, 7))
        .law("classes", classes, fuzz::integers(1, 5), picks)
        .law("characters", characters, degree, picks)
        .law("colourings", colourings, degree, picks, fuzz::integers(1, 3), rank)
        .law("permutations", permutations, fuzz::integers(0, 8), rank, rank,
             fuzz::integers(-30, 30))
        .law("named", named, fuzz::integers(1, 25), fuzz::integers(1, 25))
        // The contract alone: no throw and the same answer twice, also outside the valid sizes.
        .function("symmetric_group", symmetric_group, sizes(0, 20))
        .function("alternating_group", alternating_group, sizes(0, 20))
        .function("cyclic_group", cyclic_group, sizes(0, 140))
        .function("dihedral_group", dihedral_group, sizes(0, 140))
        .function("mathieu_group", mathieu_group, sizes(0, 26))
        .function("approximate", approximate,
                  fuzz::vectors_of(fuzz::integers(-9, 9), 0, 8), sizes(0, 30))
        .excluded("quaternion_group", "takes no arguments; the law named checks it")
        .excluded("direct_product", "takes two groups; the law named checks it")
        .run();
}
