// Fuzz tests for nimblecas.abelian_group (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Small finite groups are listed element by element, so that orders, kernels, images and subgroups
// can be counted. Modules of a matrix are compared with nimblecas.bigfrobenius, which computes the
// invariant factors separately.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.bigmatrix;
import nimblecas.bigmatrix.matrix;
import nimblecas.bigfrobenius;
import nimblecas.abelian_group;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.matrix;
import nimblecas.ratpoly;

using namespace nimblecas;
using namespace nimblecas::abelian;

namespace {

using i64 = std::int64_t;
using Picks = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(i64 v) -> BigInt { return BigInt::from_i64(v); }
auto small_value(const BigInt& v) -> i64 { return std::stoll(v.to_string()); }

// n entries drawn from the picks, repeating them.
auto vector_of(const Picks& picks, std::size_t from, std::size_t n) -> Vector {
    Vector out;
    for (std::size_t i = from; i < from + n; ++i) {
        out.push_back(big(picks.empty() ? 0 : picks.at(i % picks.size())));
    }
    return out;
}
auto rows_of(const Picks& picks, std::size_t rows, std::size_t cols) -> std::vector<Vector> {
    std::vector<Vector> out;
    for (std::size_t r = 0; r < rows; ++r) {
        out.push_back(vector_of(picks, r * cols, cols));
    }
    return out;
}

// The elements of a finite group, by their coordinates.
auto listing(const AbelianGroup& g) -> std::vector<Vector> {
    std::vector<Vector> all{Vector{}};
    for (const BigInt& d : g.invariant_factors()) {
        std::vector<Vector> next;
        for (const Vector& v : all) {
            for (i64 k = 0; k < small_value(d); ++k) {
                next.push_back(v);
                next.back().push_back(big(k));
            }
        }
        all = std::move(next);
    }
    return std::ranges::to<std::vector<Vector>>(
        all | std::views::transform([&](const Vector& c) { return g.element(c).value_or(Vector{}); }));
}
auto add(Vector a, const Vector& b) -> Vector {
    for (auto&& [x, y] : std::views::zip(a, b)) {
        x = x.add(y);
    }
    return a;
}
// The set of coordinates of the subgroup the elements generate, by closure.
auto span_of(const AbelianGroup& g, const std::vector<Vector>& gens) -> std::set<std::string> {
    const auto key = [&](const Vector& x) {
        std::string out;
        const auto coordinates = g.coordinates(x).value_or(Vector{big(-1), big(-1), big(-1)});  // of no element
        for (const BigInt& c : coordinates) {
            out += c.to_string() + " ";
        }
        return out;
    };
    std::vector<Vector> queue{Vector(g.generators())};
    std::set<std::string> seen{key(queue.front())};
    for (std::size_t head = 0; head < queue.size(); ++head) {
        for (const Vector& s : gens) {
            Vector next = add(queue[head], s);
            if (seen.insert(key(next)).second) {
                queue.push_back(std::move(next));
            }
        }
    }
    return seen;
}

// A finite group on n generators: n relations from the picks and m times each generator.
auto finite_group(std::size_t n, const Picks& picks, i64 m) -> Result<AbelianGroup> {
    auto relations = rows_of(picks, 1, n);
    for (std::size_t i = 0; i < n; ++i) {
        Vector row(n);
        row.at(i) = big(m);
        relations.push_back(std::move(row));
    }
    return AbelianGroup::from_relations(n, std::move(relations));
}

auto decomposition(i64 n, i64 m, const Picks& picks) -> fuzz::Verdict {
    const auto un = static_cast<std::size_t>(n);
    const auto relations = rows_of(picks, static_cast<std::size_t>(m), un);
    const auto g = AbelianGroup::from_relations(un, relations);
    if (!g) {
        return "refused";
    }
    BigInt previous = big(1);
    for (const BigInt& d : g->invariant_factors()) {
        if (d <= big(1)) {
            return "not a divisor chain";
        }
        const auto mod_result = d.mod(previous);
        if (!mod_result) { return "mod gives an error"; }
        if (!mod_result->is_zero()) {
            return "not a divisor chain";
        }
        previous = d;
    }
    for (const Vector& r : relations) {
        if (g->is_zero(r) != true) {
            return "a relation is not 0";
        }
    }
    const auto x = vector_of(picks, 1, un);
    const auto c = g->coordinates(x);
    if (!c) {
        return "coordinates";
    }
    if (c->size() != g->invariant_factors().size() + g->rank()) {
        return "coordinates";
    }
    const auto element_result = g->element(*c);
    if (!element_result) { return "element gives an error"; }
    if (g->equal(*element_result, x) != true) {
        return "coordinates";
    }
    // The order annihilates, and no proper divisor of it does.
    const auto order = g->element_order(x);
    if (!order) {
        return "no order";
    }
    if (*order) {
        const auto times = [&](const BigInt& k) {
            Vector y = x;
            for (BigInt& e : y) {
                e = e.multiply(k);
            }
            return g->is_zero(y);
        };
        if (times(**order) != true) {
            return "the order does not annihilate";
        }
        for (i64 p = 2; p <= small_value(**order) && p < 1000; ++p) {
            const auto mod_result_2 = (**order).mod(big(p));
            if (!mod_result_2) { return "mod gives an error"; }
            if (mod_result_2->is_zero()) {
                const auto divide_result = (**order).divide(big(p));
                if (!divide_result) { return "divide gives an error"; }
                if (times(*divide_result) != false) {
                    return "the order is not least";
                }
            }
        }
    }
    const auto divisors = g->elementary_divisors();
    if (!divisors) {
        return "no elementary divisors";
    }
    BigInt product = big(1);
    for (const BigInt& d : *divisors) {
        product = product.multiply(d);
    }
    BigInt torsion = big(1);
    for (const BigInt& d : g->invariant_factors()) {
        torsion = torsion.multiply(d);
    }
    const bool finite = g->is_finite();
    return holds(product == torsion && g->order().has_value() == finite &&
                     g->exponent().has_value() == finite && (!finite || *g->order() == torsion) &&
                     g->is_trivial() == (finite && torsion == big(1)) && g->is_isomorphic_to(*g) &&
                     !g->to_string().empty() && g->generators() == un &&
                     g->relations() == relations,
                 "inconsistent");
}

auto subgroups(i64 n, i64 m, const Picks& picks, const Picks& more) -> fuzz::Verdict {
    const auto un = static_cast<std::size_t>(n);
    const auto g = finite_group(un, picks, m);
    if (!g) { return "finite_group gives an error"; }
    const auto gens = rows_of(more, 2, un);
    const auto all = listing(*g);
    const auto sub = span_of(*g, gens);
    const auto s = g->subgroup(gens);
    const auto q = g->quotient(gens);
    if (!s || !q) {
        return "refused";
    }
    // The order of an element is the size of the subgroup it generates.
    const auto order = g->element_order(gens.front());
    if (!order || *order != std::optional{big(static_cast<i64>(span_of(*g, {gens.front()}).size()))}) {
        return "element_order";
    }
    return holds(g->order() == big(static_cast<i64>(all.size())) &&
                     s->order() == big(static_cast<i64>(sub.size())) &&
                     q->order() == big(static_cast<i64>(all.size() / sub.size())),
                 "wrong subgroup or quotient");
}

auto homomorphisms(i64 n, i64 m, const Picks& picks, const Picks& images) -> fuzz::Verdict {
    const auto un = static_cast<std::size_t>(n);
    const auto g = finite_group(un, picks, m);
    const auto h = finite_group(2, images, m);
    if (!g || !h) { return "finite_group gives an error"; }
    const auto rows = rows_of(images, un, 2);
    const auto f = Homomorphism::make(*g, *h, rows);
    const auto image_of = [&](const Vector& x) {
        Vector y(2);
        for (auto&& [c, row] : std::views::zip(x, rows)) {
            for (auto&& [out, e] : std::views::zip(y, row)) {
                out = out.add(c.multiply(e));
            }
        }
        return y;
    };
    const bool defined = std::ranges::all_of(
        g->relations(), [&](const Vector& r) { return h->is_zero(image_of(r)).transform([&](const auto& value) { return value; }).value_or(false); });
    if (f.has_value() != defined) {
        return "well-definedness";
    }
    if (!f) {
        return fuzz::skip();
    }
    const auto all = listing(*g);
    const auto kernel = std::ranges::count_if(
        all, [&](const Vector& x) { return h->is_zero(image_of(x)) == true; });
    const auto image = span_of(*h, rows).size();
    const auto k = f->kernel();
    const auto i = f->image();
    const auto c = f->cokernel();
    const auto gens = f->kernel_generators();
    if (!k || !i || !c || !gens) {
        return "refused";
    }
    if (k->order() != big(kernel) || i->order() != big(static_cast<i64>(image)) ||
        c->order()->multiply(*i->order()) != *h->order() ||
        span_of(*g, *gens).size() != static_cast<std::size_t>(kernel)) {
        return "kernel, image or cokernel";
    }
    const bool injective = kernel == 1;
    const bool surjective = big(static_cast<i64>(image)) == *h->order();
    if (f->is_injective() != injective || f->is_surjective() != surjective ||
        f->is_isomorphism() != (injective && surjective)) {
        return "injective or surjective";
    }
    const auto y = vector_of(images, 1, 2);
    const auto x = f->preimage(y);
    const bool reached = std::ranges::any_of(
        all, [&](const Vector& a) { return h->equal(image_of(a), y) == true; });
    return holds(x.transform([&](const auto& got) { return got.has_value() == reached &&
                     (!reached || f->apply(*got).and_then([&](const auto& back) { return h->equal(back, y); }) == true) &&
                     f->source().is_isomorphic_to(*g) && f->target().is_isomorphic_to(*h); }).value_or(false),
                 "preimage");
}

auto sums(const Picks& a, const Picks& b, i64 rank) -> fuzz::Verdict {
    const auto orders = [](const Picks& p) {
        return std::ranges::to<std::vector<BigInt>>(
            p | std::views::transform([](i64 v) { return big(v); }));
    };
    const auto x = AbelianGroup::from_orders(orders(a), static_cast<std::size_t>(rank));
    const auto y = AbelianGroup::from_orders(orders(b));
    auto joined = orders(a);
    for (const BigInt& d : orders(b)) {
        joined.push_back(d);
    }
    const auto both = AbelianGroup::from_orders(joined, static_cast<std::size_t>(rank));
    const auto positive = [](const Picks& p) {
        return std::ranges::all_of(p, [](i64 v) { return v >= 1; });
    };
    if (!positive(a) || !positive(b)) {
        return holds(x.has_value() == positive(a) && y.has_value() == positive(b),
                     "accepted a bad order");
    }
    const auto sum = direct_sum(*x, *y);
    return holds(sum && both && sum->is_isomorphic_to(*both), "direct sum");
}

auto matrix_modules(const Matrix& a, const Matrix& change) -> fuzz::Verdict {
    const auto m = to_bigmatrix(a);
    if (!m) { return "to_bigmatrix gives an error"; }
    const auto module = PolynomialModule::from_matrix(*m);
    const auto reference = invariant_factors(*m);
    if (!module || !reference) {
        return fuzz::skip();
    }
    std::vector<BigRationalPoly> nontrivial;
    for (const auto& f : *reference) {
        if (f.degree() > 0) {
            nontrivial.push_back(f);
        }
    }
    if (!std::ranges::equal(module->invariant_factors(), nontrivial,
                            [](const auto& x, const auto& y) { return x.is_equal(y); })) {
        return "disagrees with bigfrobenius";
    }
    const auto canonical = rational_canonical(*m);
    if (!canonical || are_similar(*m, *canonical) != true ||
        rational_canonical(*canonical) != *canonical) {
        return "canonical form";
    }
    // P^-1 A P is similar to A.
    const auto p = to_bigmatrix(change);
    if (!p) { return "to_bigmatrix gives an error"; }
    if (p->rows() == m->rows() && p->cols() == m->cols() && p->rank() == static_cast<i64>(m->rows())) {
        const auto conjugate = m->multiply(*p).and_then([&](const auto& value) { return p->solve(value); });
        if (!conjugate) { return "multiply gives an error"; }
        if (are_similar(*m, *conjugate) != true || rational_canonical(*conjugate) != *canonical) {
            return "not invariant under a change of basis";
        }
    }
    BigRationalPoly characteristic = BigRationalPoly::constant(BigRational::from_int(1));
    for (const auto& f : nontrivial) {
        characteristic = characteristic.multiply(f);
    }
    return holds(characteristic.degree() == static_cast<i64>(m->rows()) &&
                     module->dimension() == m->rows() && module->rank() == 0 &&
                     module->is_isomorphic_to(*module) &&
                     module->annihilator().is_equal(nontrivial.empty()
                                                        ? BigRationalPoly::constant(
                                                              BigRational::from_int(1))
                                                        : nontrivial.back()),
                 "dimension or annihilator");
}

// Small integer matrices only: the factorization over Q that this uses (nimblecas.bigfactor,
// Kronecker's method) takes seconds on larger coefficients.
auto elementary(const Matrix& a) -> fuzz::Verdict {
    const auto from_matrix_result = to_bigmatrix(a);
    if (!from_matrix_result) { return "to_bigmatrix gives an error"; }
    const auto module = PolynomialModule::from_matrix(*from_matrix_result);
    if (!module) {
        return fuzz::skip();
    }
    const auto parts = module->elementary_divisors();
    if (!parts) {
        return fuzz::skip();
    }
    BigRationalPoly product = BigRationalPoly::constant(BigRational::from_int(1));
    for (const auto& part : *parts) {
        if (part.prime.leading_coefficient() != BigRational::from_int(1) || part.exponent == 0 ||
            !part.is_equal(part)) {
            return "a bad divisor";
        }
        for (std::size_t i = 0; i < part.exponent; ++i) {
            product = product.multiply(part.prime);
        }
    }
    BigRationalPoly characteristic = BigRationalPoly::constant(BigRational::from_int(1));
    for (const auto& f : module->invariant_factors()) {
        characteristic = characteristic.multiply(f);
    }
    return holds(product.is_equal(characteristic), "the elementary divisors do not multiply up");
}

// Row and column operations do not change the module a presentation defines.
auto presentations(const std::vector<BigRationalPoly>& a, const BigRationalPoly& factor,
                   i64 shape) -> fuzz::Verdict {
    const std::size_t n = 2 + static_cast<std::size_t>(shape % 2);
    std::vector<std::vector<BigRationalPoly>> rows(2, std::vector<BigRationalPoly>(n));
    std::size_t next = 0;
    for (auto& row : rows) {
        for (auto& entry : row) {
            entry = next < a.size() ? a.at(next) : BigRationalPoly::zero();
            ++next;
        }
    }
    const auto module = PolynomialModule::from_relations(n, rows);
    auto changed = rows;
    for (auto&& [x, y] : std::views::zip(changed.at(0), changed.at(1))) {
        x = x.add(factor.multiply(y));
    }
    for (auto& row : changed) {
        row.at(1) = row.at(1).add(factor.multiply(row.at(0)));
    }
    std::swap(changed.at(0), changed.at(1));
    const auto other = PolynomialModule::from_relations(n, changed);
    if (!module || !other) {
        return fuzz::skip();
    }
    for (auto i = module->invariant_factors().begin();
         i != module->invariant_factors().end() && std::next(i) != module->invariant_factors().end();
         ++i) {
        const auto divide_result = std::next(i)->divide(*i);
        if (!divide_result) { return "divide gives an error"; }
        if (!divide_result->remainder.is_zero()) {
            return "not a divisor chain";
        }
    }
    return holds(module->is_isomorphic_to(*other) && module->rank() >= n - 2,
                 "the presentation changed the module");
}

}  // namespace

auto main() -> int {
    const auto entry = fuzz::integers(-12, 12);
    const auto picks = fuzz::vectors_of(entry, 0, 12);
    const auto n = fuzz::integers(1, 4);
    const auto m = fuzz::integers(1, 6);
    const auto orders = fuzz::vectors_of(fuzz::integers(0, 40), 0, 4);
    const auto square = fuzz::square_matrices(4, fuzz::small_rationals(2));
    const auto low = fuzz::mapped(
        fuzz::rational_polys(2, fuzz::small_rationals(3)),
        [](const RationalPoly& p) { return to_bigratpoly(p); });
    return fuzz::Suite("fuzz: nimblecas.abelian_group", 300)
        .law("decomposition", decomposition, fuzz::integers(1, 5), fuzz::integers(0, 5),
             fuzz::vectors_of(entry, 0, 25))
        .law("subgroups", subgroups, fuzz::integers(1, 3), m, picks, picks)
        .law("homomorphisms", homomorphisms, fuzz::integers(1, 3), m, picks, picks)
        .law("sums", sums, orders, orders, fuzz::integers(0, 2))
        .law("matrix_modules", matrix_modules, square, square)
        .law("elementary", elementary,
             fuzz::square_matrices(3, fuzz::mapped(fuzz::integers(-2, 2),
                                                   [](i64 v) {
                                                       return Rational::from_int(v);
                                                   })))
        .law("presentations", presentations, fuzz::vectors_of(low, 0, 6), low, n)
        .function("direct_sum",
                  [](i64 a, i64 b) {
                      return zip_results(AbelianGroup::from_orders({big(a)}), AbelianGroup::from_orders({big(b)}))
                          .and_then(unpacked([](const AbelianGroup& x, const AbelianGroup& y) { return direct_sum(x, y); }))
                          .transform([](const AbelianGroup& g) { return g.to_string(); });
                  },
                  fuzz::integers(1, 100), fuzz::integers(1, 100))
        .function("rational_canonical", rational_canonical,
                  fuzz::mapped(square, [](const Matrix& a) {
                      return to_bigmatrix(a).value_or(BigMatrix{});
                  }))
        .function("are_similar", are_similar,
                  fuzz::mapped(square, [](const Matrix& a) {
                      return to_bigmatrix(a).value_or(BigMatrix{});
                  }),
                  fuzz::mapped(square, [](const Matrix& a) {
                      return to_bigmatrix(a).value_or(BigMatrix{});
                  }))
        .run();
}
