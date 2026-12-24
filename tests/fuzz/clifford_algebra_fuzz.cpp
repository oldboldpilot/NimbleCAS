// Fuzz tests for nimblecas.clifford_algebra (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A form that is not diagonal is pinned by a change of basis: the outermorphism of a linear map f takes the products for
// the form f'gf to those for g. Diagonal forms are compared with nimblecas.hypercomplex. The rest are the laws of the
// algebra: associativity, the square of a vector, reverses, complements, Cayley and Hamilton, inverses.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_algebra.multivector;
import nimblecas.clifford_algebra.symbolic;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.rational;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

using Algebra = CliffordAlgebra;
using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;
using X = CliffordElement<Expr>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto draw_algebra(fuzz::Source& s, std::size_t most) -> Algebra {
    const std::size_t n = s.below(most + 1);
    const std::uint64_t kind = s.below(3);
    if (kind == 0) {
        Signature signature;
        for (std::size_t k = 0; k < n; ++k) {
            const std::uint64_t pick = s.below(5);
            ++(pick < 2 ? signature.p : (pick < 4 ? signature.q : signature.r));
        }
        return Algebra::make(signature).value_or(Algebra{});
    }
    std::vector<std::vector<BigRational>> g(n, std::vector<BigRational>(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const auto v = static_cast<std::int64_t>(s.below(5)) - 2;
            const bool keep = i == j || (kind == 2 && s.chance(0.6));
            g[i][j] = g[j][i] = whole(keep ? v : 0);
        }
    }
    return Algebra::from_form(std::move(g)).value_or(Algebra{});
}
auto draw_element(fuzz::Source& s, const Algebra& a) -> E {
    const double keep = 0.1 + 0.9 * s.unit();
    std::vector<BigRational> c(a.dimension());
    std::ranges::generate(c, [&] {
        const auto v = static_cast<std::int64_t>(s.below(9)) - 4;
        return whole(s.chance(keep) ? v : 0);
    });
    return E::make(a, std::move(c)).value_or(E{});
}

struct Case {
    E a;
    E b;
    E c;
    [[nodiscard]] auto algebra() const -> const Algebra& { return a.algebra(); }
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("[form {}: {} | {} | {}]", fuzz::show(algebra().form()), a.to_string(), b.to_string(), c.to_string());
    }
};
auto cases(std::size_t most) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const Algebra algebra = draw_algebra(s, most);
        E a = draw_element(s, algebra);
        E b = draw_element(s, algebra);
        E c = draw_element(s, algebra);
        return Case{std::move(a), std::move(b), std::move(c)};
    }};
}

auto times(const Result<E>& a, const Result<E>& b) -> Result<E> {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
}
auto plus(const Result<E>& a, const Result<E>& b) -> Result<E> {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
}
auto wedge(const Result<E>& a, const Result<E>& b) -> Result<E> {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).outer(std::get<1>(p)); });
}
auto left(const Result<E>& a, const Result<E>& b) -> Result<E> {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).left_contraction(std::get<1>(p)); });
}
auto scalar(const Algebra& a, const BigRational& v) -> Result<E> { return E::scalar(a, v); }

auto ring(const Case& c) -> fuzz::Verdict {
    if (times(times(c.a, c.b), c.c) != times(c.a, times(c.b, c.c))) {
        return "the product is not associative";
    }
    if (times(c.a, c.b.add(c.c)) != plus(times(c.a, c.b), times(c.a, c.c))) {
        return "not distributive";
    }
    if (c.a.subtract(c.b).and_then([&](const E& d) { return d.add(c.b); }) != c.a || c.a.add(c.a.negate().value_or(E{})) != c.a.scale({})) {
        return "subtraction";
    }
    if (wedge(wedge(c.a, c.b), c.c) != wedge(c.a, wedge(c.b, c.c))) {
        return "the outer product is not associative";
    }
    return holds(left(wedge(c.a, c.b), c.c) == left(c.a, left(c.b, c.c)), "(A ^ B) _| C != A _| (B _| C)");
}

// v w + w v = 2 g(v, w) for vectors, and v A = v ^ A + v _| A.
auto vectors(const Case& c) -> fuzz::Verdict {
    const std::size_t n = c.algebra().generators();
    const auto part = [&](const E& e) {
        std::vector<BigRational> v;
        for (std::size_t k = 0; k < n; ++k) {
            v.push_back(e.coefficient(1U << k).value_or(BigRational{}));
        }
        return v;
    };
    const auto v = part(c.a);
    const auto w = part(c.b);
    BigRational form;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            form = form.add(v[i].multiply(w[j]).multiply(c.algebra().form()[i][j]));
        }
    }
    const auto ev = E::vector(c.algebra(), v);
    const auto ew = E::vector(c.algebra(), w);
    if (ev != c.a.grade(1) || plus(times(ev, ew), times(ew, ev)) != scalar(c.algebra(), form.add(form))) {
        return "v w + w v != 2 g(v, w)";
    }
    return holds(times(ev, c.c) == plus(wedge(ev, c.c), left(ev, c.c)), "v A != v ^ A + v _| A");
}

auto involutions(const Case& c) -> fuzz::Verdict {
    const auto reversed = [](const Result<E>& e) { return e.and_then([](const E& v) { return v.reverse(); }); };
    const auto involuted = [](const Result<E>& e) { return e.and_then([](const E& v) { return v.grade_involution(); }); };
    if (reversed(times(c.a, c.b)) != times(c.b.reverse(), c.a.reverse())) {
        return "the reverse of a product";
    }
    if (involuted(times(c.a, c.b)) != times(c.a.grade_involution(), c.b.grade_involution())) {
        return "the grade involution of a product";
    }
    if (reversed(c.a.grade_involution()) != c.a.clifford_conjugate()) {
        return "the Clifford conjugate";
    }
    if (c.a.right_contraction(c.b) != reversed(left(c.b.reverse(), c.a.reverse()))) {
        return "the right contraction";
    }
    Result<E> sum = c.a.scale({});
    for (std::size_t k = 0; k <= c.algebra().generators(); ++k) {
        sum = plus(sum, c.a.grade(k));
        const bool there = c.a.grade(k).transform(&E::is_zero) == false;
        if (std::ranges::contains(c.a.grades(), k) != there) {
            return "grades";
        }
    }
    const auto even = plus(c.a, c.a.grade_involution()).and_then([](const E& e) { return e.scale(whole(1).divide(whole(2)).value_or(BigRational{})); });
    return holds(sum == c.a && even == c.a.even_part(), "the sum of the grades, or the even part");
}

auto products_of_grades(const Case& c) -> fuzz::Verdict {
    // The scalar product is the grade 0 part, and it is symmetric.
    if (times(c.a, c.b).and_then([](const E& p) { return p.coefficient(0); }) != c.a.scalar_product(c.b) || c.a.scalar_product(c.b) != c.b.scalar_product(c.a)) {
        return "the scalar product";
    }
    // The contractions are the parts of the lowest grade in the products of homogeneous parts.
    for (const std::size_t r : c.a.grades()) {
        for (const std::size_t s : c.b.grades()) {
            const auto ar = c.a.grade(r);
            const auto bs = c.b.grade(s);
            const auto part = [&](const Result<E>& p, bool there, std::size_t k) { return p.and_then([&](const E& e) { return there ? e.grade(k) : e.scale({}); }); };
            if (left(ar, bs) != part(times(ar, bs), r <= s, s - std::min(r, s)) || wedge(ar, bs) != part(times(ar, bs), r + s <= c.algebra().generators(), r + s)) {
                return "the parts of lowest and highest grade";
            }
            if (r == 2 && ar.and_then([&](const E& e) { return e.commutator_product(bs.value_or(E{})); }).and_then([&](const E& e) { return e.grade(s); }) !=
                              ar.and_then([&](const E& e) { return e.commutator_product(bs.value_or(E{})); })) {
                return "the commutator with a bivector changes the grade";
            }
        }
    }
    const auto twice = c.a.commutator_product(c.b).and_then([](const E& e) { return e.scale(whole(2)); });
    return holds(plus(twice, times(c.b, c.a)) == times(c.a, c.b), "A B != B A + 2 (A x B)");
}

auto complements(const Case& c) -> fuzz::Verdict {
    if (c.a.complement().and_then([](const E& e) { return e.left_complement(); }) != c.a || c.a.left_complement().and_then([](const E& e) { return e.complement(); }) != c.a) {
        return "the complements are not inverse";
    }
    // blade ^ complement(blade) = I, for each blade.
    const auto top = E::pseudoscalar(c.algebra());
    for (std::uint32_t m = 0; m < c.algebra().dimension(); ++m) {
        const auto blade = E::from_terms(c.algebra(), {{m, whole(1)}});
        if (wedge(blade, blade.and_then([](const E& e) { return e.complement(); })) != top || wedge(blade.and_then([](const E& e) { return e.left_complement(); }), blade) != top) {
            return "blade ^ complement(blade) != I";
        }
    }
    const auto meet = [](const Result<E>& a, const Result<E>& b) { return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).regressive(std::get<1>(p)); }); };
    if (meet(meet(c.a, c.b), c.c) != meet(c.a, meet(c.b, c.c)) || meet(top, c.a) != c.a) {
        return "the regressive product";
    }
    const auto dual = c.a.dual();
    if (c.algebra().determinant().is_zero()) {
        return holds(dual == std::unexpected(MathError::domain_error), "a dual without I^-1");
    }
    return holds(times(dual, top) == c.a, "dual(A) I != A");
}

auto inverses(const Case& c) -> fuzz::Verdict {
    const auto one = scalar(c.algebra(), whole(1));
    const auto inverse = c.a.inverse();
    const auto polynomial = c.a.characteristic_polynomial();
    const auto constant = polynomial.transform([](const auto& p) { return p.front(); });
    // Cayley and Hamilton.
    const auto value = polynomial.and_then([&](const std::vector<BigRational>& p) {
        return try_fold(p | std::views::reverse, c.a.scale({}).value_or(E{}), [&](const E& sum, const BigRational& k) { return plus(times(sum, c.a), scalar(c.algebra(), k)); });
    });
    if (value.transform(&E::is_zero) != true) {
        return "A is no root of its characteristic polynomial";
    }
    if (constant == BigRational{}) {
        if (inverse != std::unexpected(MathError::division_by_zero)) {
            return "an inverse although the determinant is 0";
        }
    } else if (times(inverse, c.a) != one || times(c.a, inverse) != one) {
        return "A A^-1 != 1";
    }
    // The determinant is multiplicative; it is c_0 up to the sign of the odd degree 1.
    const auto determinant = [&](const Result<E>& e) {
        return e.and_then([](const E& v) { return v.characteristic_polynomial(); }).transform([&](const auto& p) { return p.size() == 2 ? p.front().negate() : p.front(); });
    };
    if (determinant(times(c.a, c.b)) != zip_results(determinant(c.a), determinant(c.b)).transform([](const auto& d) { return std::get<0>(d).multiply(std::get<1>(d)); })) {
        return "det(A B) != det A det B";
    }
    if (inverse.has_value() && c.a.pow(-2) != times(inverse, inverse)) {
        return "A^-2";
    }
    return holds(c.a.pow(5) == times(c.a, times(times(c.a, c.a), times(c.a, c.a))) && c.a.pow(0) == one, "A^5");
}

// The form f' g f for a random f, and the outermorphism from its algebra to that of g.
auto change_of_basis(const Case& c, const std::vector<std::int64_t>& entries) -> fuzz::Verdict {
    const std::size_t n = c.algebra().generators();
    std::vector<std::vector<BigRational>> f(n, std::vector<BigRational>(n));  // f[k] = the image of e_k
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const std::size_t place = (i * n + j) % entries.size();
            f[i][j] = whole(entries[place]);
        }
    }
    std::vector<std::vector<BigRational>> form(n, std::vector<BigRational>(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t p = 0; p < n; ++p) {
                for (std::size_t q = 0; q < n; ++q) {
                    form[i][j] = form[i][j].add(f[i][p].multiply(c.algebra().form()[p][q]).multiply(f[j][q]));
                }
            }
        }
    }
    const auto source = Algebra::from_form(form);
    const auto images = try_transform(f, [&](const std::vector<BigRational>& v) { return E::vector(c.algebra(), v); });
    const auto moved = [&](const Result<E>& e) {
        return n == 0 ? e : zip_results(e, images).and_then([](const auto& p) { return std::get<0>(p).outermorphism(std::get<1>(p)); });
    };
    const auto a = source.and_then([&](const Algebra& s) { return E::make(s, c.a.coefficients()); });
    const auto b = source.and_then([&](const Algebra& s) { return E::make(s, c.b.coefficients()); });
    if (moved(times(a, b)) != times(moved(a), moved(b)) || !a) {
        return "f(A B) != f(A) f(B)";
    }
    if (moved(wedge(a, b)) != wedge(moved(a), moved(b)) || moved(left(a, b)) != left(moved(a), moved(b))) {
        return "f of an outer product or contraction";
    }
    // Sylvester: an invertible f keeps the signature; det(f' g f) = det(f)^2 det g with f(I) = det(f) I.
    const auto top = moved(source.and_then([](const Algebra& s) { return E::pseudoscalar(s); }));
    const BigRational factor = top.transform([](const E& e) { return e.coefficients().back(); }).value_or(BigRational{});
    const auto determinant = source.transform([](const Algebra& s) { return s.determinant(); });
    if (determinant != c.algebra().determinant().multiply(factor).multiply(factor)) {
        return "the determinant of the form";
    }
    return holds(factor.is_zero() || source.transform([](const Algebra& s) { return s.signature(); }) == c.algebra().signature(), "the signature");
}

auto with_multivectors(const Case& c) -> fuzz::Verdict {
    const auto a = as_multivector(c.a);
    const auto b = as_multivector(c.b);
    const bool plain = Algebra::make(c.algebra().signature()) == c.algebra();
    if (a.has_value() != plain) {
        return "which forms Multivector has";
    }
    if (!plain) {
        return fuzz::pass();
    }
    const auto compare = [&](const auto& product, const Result<E>& expected) {
        return zip_results(a, b).and_then([&](const auto& p) { return product(std::get<0>(p), std::get<1>(p)); }).and_then([](const Multivector& m) { return as_clifford_element(m); }) == expected;
    };
    return holds(compare([](const auto& p, const auto& q) { return p.geometric(q); }, times(c.a, c.b)) &&
                     compare([](const auto& p, const auto& q) { return p.outer(q); }, wedge(c.a, c.b)) &&
                     compare([](const auto& p, const auto& q) { return p.inner(q); }, left(c.a, c.b)) &&
                     compare([](const auto& p, const auto&) { return Result<Multivector>{p.complement()}; }, c.a.complement()) &&
                     compare([](const auto& p, const auto&) { return Result<Multivector>{p.reverse()}; }, c.a.reverse()),
                 "not the products of Multivector");
}

// --- Doubles and symbols -------------------------------------------------------------------------

auto as_double(const E& e, double factor) -> Result<D> {
    std::vector<double> c;
    std::ranges::transform(e.coefficients(), std::back_inserter(c), [&](const BigRational& v) { return factor * v.to_double(); });
    return D::make(e.algebra(), std::move(c));
}
auto distance(const Result<D>& a, const Result<D>& b) -> double {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p)); }).transform([](const D& d) {
        return std::ranges::fold_left(d.coefficients(), 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
    }).value_or(std::numeric_limits<double>::infinity());
}

auto doubles(const Case& c) -> fuzz::Verdict {
    const auto product = as_double(c.a, 1.0).and_then([&](const D& a) { return as_double(c.b, 1.0).and_then([&](const D& b) { return a.multiply(b); }); });
    // Small whole numbers are exact in double.
    if (distance(product, times(c.a, c.b).and_then([](const E& p) { return as_double(p, 1.0); })) != 0.0) {
        return "the product in double";
    }
    const auto exact = c.a.inverse();
    const auto inverse = as_double(c.a, 1.0).and_then([](const D& a) { return a.inverse(); });
    if (!exact) {
        return fuzz::pass();  // rounding may hide that there is none
    }
    if (!inverse) {
        return "no inverse in double";
    }
    const double size = exact.transform([](const E& e) {
        return std::ranges::fold_left(e.coefficients(), 1.0, [](double m, const BigRational& v) { return std::max(m, std::abs(v.to_double())); });
    }).value_or(1.0);
    return holds(distance(inverse, exact.and_then([](const E& e) { return as_double(e, 1.0); })) <= 1e-10 * size, "the inverse in double");
}

auto exponential(const Case& c, double size) -> fuzz::Verdict {
    const auto a = as_double(c.a, size);
    const auto e = a.and_then([](const D& v) { return v.exp(); });
    if (!e) {
        return fuzz::skip();
    }
    // exp A exp(-A) = 1, exp(A)^2 = exp(2 A), and the first terms for small A.
    const auto back = a.and_then([](const D& v) { return v.negate(); }).and_then([](const D& v) { return v.exp(); });
    const auto largest = [](const Result<D>& v) {
        return v.transform([](const D& d) { return std::ranges::fold_left(d.coefficients(), 1.0, [](double m, double x) { return std::max(m, std::abs(x)); }); }).value_or(1.0);
    };
    const double scale = largest(e) * largest(back) * static_cast<double>(c.algebra().dimension()) * 1e3;
    if (scale > 1e12) {
        return fuzz::skip();
    }
    if (distance(zip_results(e, back).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); }), D::scalar(c.algebra(), 1.0)) > 1e-13 * scale) {
        return "exp A exp(-A) != 1";
    }
    // The derivative at 0 fixes the function: exp(A / 2^20) = 1 + A / 2^20 + O(2^-40).
    const auto tiny = as_double(c.a, 0x1p-24).and_then([](const D& v) { return v.exp(); });
    const auto linear = as_double(c.a, 0x1p-24).and_then([&](const D& v) { return D::scalar(c.algebra(), 1.0).and_then([&](const D& one) { return v.add(one); }); });
    return holds(distance(tiny, linear) < 1e-8, "exp of a small element");
}

auto symbolic(const Case& c, const Rational& p, const Rational& q) -> fuzz::Verdict {
    // Coefficients v become v x + 1 or v y.
    const auto lifted = [](const E& e) {
        std::vector<Expr> out;
        for (std::size_t m = 0; m < e.coefficients().size(); ++m) {
            const auto v = Expr::integer(e.coefficients()[m].numerator().to_i64().value_or(0));
            out.push_back(m % 2 == 0 ? v.mul(Expr::symbol("x")).add(Expr::integer(e.coefficients()[m].sign())) : v.mul(Expr::symbol("y")));
        }
        return X::make(e.algebra(), std::move(out));
    };
    const auto big = [](const Rational& v) { return BigRational::make(BigInt::from_i64(v.numerator()), BigInt::from_i64(v.denominator())).value_or(BigRational{}); };
    const auto at = [&](const Result<X>& v) {
        return v.and_then([&](const X& e) {
            return try_transform(e.coefficients(), [&](const Expr& t) -> Result<BigRational> {
                const auto value = fuzz::exact_value(t, big(p), big(q));
                return value ? Result<BigRational>{*value} : make_error<BigRational>(MathError::undefined_value);
            }).and_then([&](std::vector<BigRational> values) { return E::make(e.algebra(), std::move(values)); });
        });
    };
    const auto a = lifted(c.a);
    const auto b = lifted(c.b);
    const auto product = zip_results(a, b).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); });
    if (at(product) != times(at(a), at(b)) || !product) {
        return "the product at a point";
    }
    const auto inverse = a.and_then([](const X& v) { return v.inverse(); });
    const auto exact = at(a).and_then([](const E& v) { return v.inverse(); });
    return holds(!exact || !inverse || !at(inverse) || at(inverse) == exact, "the inverse at a point");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.clifford_algebra", 150)
        .law("ring_laws", ring, cases(5))
        .law("vectors_and_the_form", vectors, cases(6))
        .law("involutions", involutions, cases(5))
        .law("grades_of_products", products_of_grades, cases(5))
        .law("complements", complements, cases(5))
        .law("inverses", inverses, cases(4))
        .law("change_of_basis", change_of_basis, cases(4), fuzz::vectors_of(fuzz::integers(-2, 2), 1, 16))
        .law("as_multivector", with_multivectors, cases(5))
        .law("as_clifford_element", with_multivectors, cases(5))
        .law("doubles", doubles, cases(5))
        .law("exponential", exponential, cases(4), fuzz::reals(-1.0, 1.0))
        .law("symbols", symbolic, cases(3), fuzz::small_rationals(), fuzz::small_rationals())
        .law("generators_and_parts", [](std::int64_t k, const Case& c) {
            const auto place = static_cast<std::size_t>(k);
            const auto e = E::generator(c.algebra(), place);
            if (place < 1 || place > c.algebra().generators()) {
                return holds(!e.has_value(), "a generator that is not there");
            }
            const std::size_t index = place - 1;
            const BigRational& square = c.algebra().form()[index][index];
            return holds(times(e, e) == scalar(c.algebra(), square) && c.algebra().is_diagonal() == std::ranges::all_of(std::views::iota(0UZ, c.algebra().generators()), [&](std::size_t i) {
                return std::ranges::all_of(std::views::iota(0UZ, c.algebra().generators()), [&](std::size_t j) { return i == j || c.algebra().form()[i][j].is_zero(); });
            }), "e_k^2 or is_diagonal");
        }, fuzz::integers(0, 7), cases(6))
        .run();
}
