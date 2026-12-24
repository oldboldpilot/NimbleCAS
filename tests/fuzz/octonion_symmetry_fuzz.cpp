// Fuzz tests for nimblecas.octonion_symmetry (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Automorphisms are drawn as products of conjugations by u = t + v with N(v) = 3 t^2. They must keep every
// product, the inner product and the form of degree 3, and make zero divisors of the sedenions from basic
// triples. Conversions of tables are compared with the products of both tables.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.cayley_dickson_laws;
import nimblecas.fuzz;
import nimblecas.octonion_symmetry;

using namespace nimblecas;

namespace {

using E = CayleyDickson<BigRational>;
using Units8 = std::array<BigRational, 8>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto octonions() -> CayleyDicksonAlgebra { return CayleyDicksonAlgebra::standard(3).value_or(CayleyDicksonAlgebra{}); }
auto octonion(const std::vector<BigRational>& c) -> E { return E::make(octonions(), c).value_or(E{}); }

auto small_octonions() -> fuzz::Domain<E> {
    return {.draw = [](fuzz::Source& s) {
        const double keep = s.unit();
        std::vector<BigRational> c(8);
        std::ranges::generate(c, [&] {
            const auto v = static_cast<std::int64_t>(s.below(9)) - 4;
            return whole(s.chance(keep) ? v : 0);
        });
        return octonion(c);
    }};
}
auto imaginary(const E& x) -> E {
    std::vector<BigRational> c = x.coefficients();
    c.front() = {};
    return octonion(c);
}

// The product of a few conjugations by 1 + (+-e_i +-e_j +-e_k), and of one by a unit map.
struct Rotation {
    BigMatrix map = BigMatrix::identity(8);
    [[nodiscard]] auto to_string() const -> std::string { return map.to_string(); }
};
auto rotations() -> fuzz::Domain<Rotation> {
    return {.draw = [](fuzz::Source& s) {
        Rotation out;
        const std::uint64_t count = s.below(4);
        for (std::uint64_t k = 0; k < count; ++k) {
            std::vector<BigRational> c(8);
            c[0] = whole(1);
            for (int terms = 0; terms < 3;) {
                const std::size_t i = s.below(7) + 1;
                if (c[i].is_zero()) {
                    c[i] = whole(s.chance(0.5) ? 1 : -1);
                    ++terms;
                }
            }
            out.map = conjugation_automorphism(octonion(c)).and_then([&](const BigMatrix& m) { return out.map.multiply(m); }).value_or(out.map);
        }
        return out;
    }};
}

auto image(const Rotation& f, const E& x) -> E { return map_element(f.map, x).value_or(E{}); }

auto keeps_products(const Rotation& f, const E& x, const E& y) -> fuzz::Verdict {
    if (x.multiply(y).and_then([&](const E& p) { return map_element(f.map, p); }) != image(f, x).multiply(image(f, y))) {
        return "f(x y) != f(x) f(y)";
    }
    if (image(f, x).inner(image(f, y)) != x.inner(y)) {
        return "the inner product";
    }
    if (is_automorphism(octonions(), f.map) != true) {
        return "is_automorphism";
    }
    return holds(triple_of_automorphism(f.map).and_then(automorphism_from_triple) == f.map, "not the automorphism of its triple");
}

auto conjugation(const E& x, const E& y, const E& z) -> fuzz::Verdict {
    const auto by_x = conjugation_automorphism(x);
    const auto image_of = [&](const E& v) { return zip_results(x.multiply(v), x.inverse()).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); }); };
    const auto product = y.multiply(z).and_then(image_of);
    const auto images = zip_results(image_of(y), image_of(z)).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
    if (!by_x) {
        return fuzz::skip();
    }
    return holds(product == images && by_x.and_then([&](const BigMatrix& m) { return map_element(m, y); }) == image_of(y), "y -> x y x^-1");
}

auto cross_product(const Rotation& f, const E& p, const E& q, const E& w) -> fuzz::Verdict {
    const E u = imaginary(p);
    const E v = imaginary(q);
    const E c = imaginary(w);
    const auto cross = octonion_cross_product(u, v);
    if (cross.and_then([&](const E& x) { return x.inner(u); }) != BigRational{} || cross.and_then([&](const E& x) { return x.inner(v); }) != BigRational{}) {
        return "not orthogonal to its factors";
    }
    // |u x v|^2 = |u|^2 |v|^2 - <u, v>^2
    const auto gram = zip_results(u.norm_squared(), v.norm_squared(), u.inner(v)).transform([](const auto& n) {
        return std::get<0>(n).multiply(std::get<1>(n)).subtract(std::get<2>(n).multiply(std::get<2>(n)));
    });
    if (cross.and_then([](const E& x) { return x.norm_squared(); }) != gram) {
        return "the length";
    }
    const auto form = associative_form(u, v, c);
    if (form != associative_form(v, c, u) || form.transform([](const BigRational& a) { return a.negate(); }) != associative_form(v, u, c)) {
        return "the form does not alternate";
    }
    return holds(form == associative_form(image(f, u), image(f, v), image(f, c)), "the form is not kept");
}

auto triples(const Rotation& f, std::int64_t p, std::int64_t q) -> fuzz::Verdict {
    const auto unit = [](std::size_t i) { return E::basis(octonions(), i).value_or(E{}); };
    const auto scaled = [](const E& x, std::int64_t s) { return x.scale(whole(s)).value_or(E{}); };
    const OctonionTriple basic{image(f, unit(1)), image(f, unit(2)), image(f, unit(4))};
    if (is_basic_triple(basic) != true || automorphism_from_triple(basic) != f.map) {
        return "the images of e1, e2, e4";
    }
    const OctonionTriple stretched{scaled(basic.a, p), scaled(basic.b, p), scaled(basic.c, q)};
    const bool unit_norms = std::abs(p) == 1 && std::abs(q) == 1;
    if (is_orthogonal_triple(stretched) != true || is_basic_triple(stretched) != unit_norms || automorphism_from_triple(stretched).has_value() != unit_norms) {
        return "a stretched triple";
    }
    const auto product = zero_product_from_triple(stretched);
    if (p == 0 || q == 0) {
        return holds(product == std::unexpected(MathError::domain_error), "a zero product from 0");
    }
    if (product.and_then([](const ZeroProduct& z) { return z.x.multiply(z.y); }).transform(&E::is_zero) != true) {
        return "x y != 0";
    }
    return holds(product.and_then(triple_of_zero_product).transform([&](const OctonionTriple& t) {
        return t.a == stretched.a && t.b == stretched.b && t.c == stretched.c;
    }) == true, "the triple of the zero product");
}

// Every y with x y = 0 comes from a triple, for x = e_a + s e_b and a random y of the annihilator.
auto all_zero_products(std::int64_t pick, std::int64_t p, std::int64_t q) -> fuzz::Verdict {
    const auto sedenions = CayleyDicksonAlgebra::standard(4).value_or(CayleyDicksonAlgebra{});
    return basis_zero_products(sedenions).and_then([&](const std::vector<ZeroProduct>& all) {
        const std::size_t place = static_cast<std::size_t>(pick) % all.size();
        const E x = all[place].x;
        return left_annihilator(x).transform([&](const std::vector<E>& basis) -> fuzz::Verdict {
            const auto y = zip_results(basis.front().scale(whole(p)), basis.back().scale(whole(q))).and_then([](const auto& f) { return std::get<0>(f).add(std::get<1>(f)); });
            return y.transform([&](const E& v) -> fuzz::Verdict {
                const auto triple = triple_of_zero_product({x, v});
                if (v.is_zero()) {
                    return holds(!triple.has_value(), "y = 0");
                }
                return holds(triple.and_then(zero_product_from_triple).transform([&](const ZeroProduct& z) { return z.x == x && z.y == v; }) == true, "not from its triple");
            }).value_or("no y");
        });
    }).value_or("no answer");
}

auto conversions(std::int64_t p, std::int64_t q, std::int64_t pick, const E& x, const E& y) -> fuzz::Verdict {
    static const auto kTables = octonion_tables();
    const OctonionTable& from = kTables[static_cast<std::size_t>(p)];
    const OctonionTable& to = kTables[static_cast<std::size_t>(q)];
    const auto all = table_conversions(from, to);
    const UnitMap map = all[static_cast<std::size_t>(pick)];
    Units8 a;
    Units8 b;
    std::ranges::copy(x.coefficients(), a.begin());
    std::ranges::copy(y.coefficients(), b.begin());
    for (const UnitMap& f : {map, table_conversion(from, to)}) {
        const auto product = zip_results(convert_units(a, f), convert_units(b, f)).transform([&](const auto& c) { return to.multiply(std::get<0>(c), std::get<1>(c)); });
        if (convert_units(from.multiply(a, b), f) != product) {
            return "f(x y) != f(x) f(y)";
        }
    }
    if (OctonionTable::make(from.lines()) != from || std::set(all.begin(), all.end()).size() != 1344) {
        return "lines or the number of conversions";
    }
    // The table of this module is that of the algebra.
    Units8 plain;
    std::ranges::copy(x.multiply(y).value_or(E{}).coefficients(), plain.begin());
    return holds(OctonionTable{}.multiply(a, b) == plain, "the default table");
}

auto lines(const std::vector<std::int64_t>& v) -> fuzz::Verdict {
    std::array<FanoLine, 7> l{};
    for (const auto& [i, a] : v | std::views::enumerate) {
        const auto [line, place] = std::div(static_cast<int>(i), 3);
        l[static_cast<std::size_t>(line)][static_cast<std::size_t>(place)] = static_cast<std::size_t>(a);
    }
    // Rarely a table, but never a crash; a table answers as an alternative algebra does.
    return OctonionTable::make(l).transform([](const OctonionTable& t) {
        return holds(std::ranges::contains(octonion_tables(), t), "not one of the 480");
    }).value_or(fuzz::pass());
}

auto counts(std::int64_t place) -> fuzz::Verdict {
    const auto planes = fano_planes();
    const auto tables = octonion_tables();
    const auto on_plane = std::ranges::count_if(tables, [&](const OctonionTable& t) {
        auto plain = t.lines();
        std::ranges::for_each(plain, [](FanoLine& line) { std::ranges::sort(line); });
        std::ranges::sort(plain);
        return plain == planes[static_cast<std::size_t>(place)];
    });
    return holds(planes.size() == 30 && tables.size() == 480 && on_plane == 16, "16 tables on each plane");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.octonion_symmetry", 60)
        .law("fano_planes", counts, fuzz::integers(0, 29))
        .law("octonion_tables", counts, fuzz::integers(0, 29))
        .law("lines_of_a_table", lines, fuzz::vectors_of(fuzz::integers(0, 9), 21, 21))
        .law("table_conversions", conversions, fuzz::integers(0, 479), fuzz::integers(0, 479), fuzz::integers(0, 1343), small_octonions(), small_octonions())
        .law("table_conversion", conversions, fuzz::integers(0, 479), fuzz::integers(0, 479), fuzz::integers(0, 1343), small_octonions(), small_octonions())
        .law("convert_units", conversions, fuzz::integers(0, 479), fuzz::integers(0, 479), fuzz::integers(0, 1343), small_octonions(), small_octonions())
        .law("map_element", keeps_products, rotations(), small_octonions(), small_octonions())
        .law("triple_of_automorphism", keeps_products, rotations(), small_octonions(), small_octonions())
        .law("conjugation_automorphism", [](const Rotation& f, std::int64_t t, std::int64_t s, const E& y, const E& z) {
            // t + s v with N(v) = 3, turned by f.
            const E v = image(f, octonion({whole(0), whole(1), whole(0), whole(-1), whole(0), whole(0), whole(1), whole(0)}));
            std::vector<BigRational> c = v.scale(whole(s)).value_or(E{}).coefficients();
            c.front() = whole(t);
            const E x = octonion(c);
            const bool allowed = (std::abs(t) == std::abs(s) || s == 0) && t != 0;
            return conjugation_automorphism(x).has_value() == allowed ? conjugation(x, y, z) : fuzz::Verdict{"which u are allowed"};
        }, rotations(), fuzz::integers(-3, 3), fuzz::integers(-3, 3), small_octonions(), small_octonions())
        .law("octonion_cross_product", cross_product, rotations(), small_octonions(), small_octonions(), small_octonions())
        .law("associative_form", cross_product, rotations(), small_octonions(), small_octonions(), small_octonions())
        .law("is_orthogonal_triple", triples, rotations(), fuzz::integers(-3, 3), fuzz::integers(-3, 3))
        .law("is_basic_triple", triples, rotations(), fuzz::integers(-1, 1), fuzz::integers(-1, 1))
        .law("automorphism_from_triple", triples, rotations(), fuzz::integers(-1, 1), fuzz::integers(-1, 1))
        .law("zero_product_from_triple", triples, rotations(), fuzz::integers(-3, 3), fuzz::integers(-3, 3))
        .law("triple_of_zero_product", all_zero_products, fuzz::integers(0, 1000), fuzz::integers(-3, 3), fuzz::integers(-3, 3))
        .law("table_cyclic", [](std::int64_t i, std::int64_t j) {
            const auto next = [](std::int64_t k) { return static_cast<std::size_t>(k % 7 + 1); };
            const OctonionTable t = OctonionTable::cyclic();
            return holds(i == j || t.product(static_cast<std::size_t>(i), static_cast<std::size_t>(j)).transform([&](const SignedUnit& p) {
                return t.product(next(i), next(j)) == SignedUnit{p.sign, p.index % 7 + 1};
            }) == true, "cycling");
        }, fuzz::integers(1, 7), fuzz::integers(1, 7))
        .run();
}
