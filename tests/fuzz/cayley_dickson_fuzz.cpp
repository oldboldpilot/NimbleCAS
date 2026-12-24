// Fuzz tests for nimblecas.cayley_dickson (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The product is pinned by the doubling formula on halves, which is written out here again, and by the
// full table; the other functions by the identities of quadratic, flexible algebras that hold for every
// gamma: x conj(x) = N(x), (x y) x = x (y x), powers without brackets, exp(log x) = x.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.cayley_dickson.quaternion;
import nimblecas.cayley_dickson.symbolic;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.quaternion;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

using Algebra = CayleyDicksonAlgebra;
using E = CayleyDickson<BigRational>;
using D = CayleyDickson<double>;
using X = CayleyDickson<Expr>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// The gammas: mostly 1 and -1, which take the fast paths, at times small fractions.
auto draw_algebra(fuzz::Source& s, std::size_t max_steps) -> Algebra {
    const std::size_t steps = s.below(max_steps + 1);
    const std::uint64_t kind = s.below(4);
    std::vector<BigRational> gammas;
    for (std::size_t k = 0; k < steps; ++k) {
        const std::uint64_t pick = s.below(12);
        const auto numerator = static_cast<std::int64_t>(s.below(5)) + 1;
        const auto denominator = static_cast<std::int64_t>(s.below(3)) + 1;
        const bool general = kind == 3 || (kind == 2 && pick < 4);
        const std::int64_t sign = kind == 0 || pick % 2 == 0 ? -1 : 1;
        gammas.push_back(BigRational::make(BigInt::from_i64(sign * (general ? numerator : 1)), BigInt::from_i64(general ? denominator : 1))
                             .value_or(whole(-1)));
    }
    return Algebra::make(std::move(gammas)).value_or(Algebra{});
}

auto draw_exact(fuzz::Source& s, const Algebra& a) -> E {
    const bool sparse = s.chance(0.3);
    std::vector<BigRational> c(a.dimension());
    std::ranges::generate(c, [&] {
        const auto numerator = static_cast<std::int64_t>(s.below(19)) - 9;
        const auto denominator = static_cast<std::int64_t>(s.below(4)) + 1;
        const bool drop = sparse && s.chance(0.7);
        return BigRational::make(BigInt::from_i64(drop ? 0 : numerator), BigInt::from_i64(denominator)).value_or(BigRational{});
    });
    return E::make(a, std::move(c)).value_or(E{});
}
auto draw_double(fuzz::Source& s, const Algebra& a, double size) -> D {
    std::vector<double> c(a.dimension());
    std::ranges::generate(c, [&] {
        const double v = (2.0 * s.unit() - 1.0) * size;
        const bool drop = s.chance(0.2);
        return drop ? 0.0 : v;
    });
    return D::make(a, std::move(c)).value_or(D{});
}

// Three elements of one algebra.
template <class T>
struct Triple {
    T x;
    T y;
    T z;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("[{}: {} | {} | {}]", x.algebra().name(), x.to_string(), y.to_string(), z.to_string());
    }
};
auto exact_triples(std::size_t max_steps) -> fuzz::Domain<Triple<E>> {
    return {.draw = [=](fuzz::Source& s) {
        const Algebra a = draw_algebra(s, max_steps);
        return Triple<E>{draw_exact(s, a), draw_exact(s, a), draw_exact(s, a)};
    }};
}
auto double_triples(std::size_t max_steps, double size) -> fuzz::Domain<Triple<D>> {
    return {.draw = [=](fuzz::Source& s) {
        const Algebra a = draw_algebra(s, max_steps);
        return Triple<D>{draw_double(s, a, size), draw_double(s, a, size), draw_double(s, a, size)};
    }};
}

auto length(const D& x) -> double {
    return std::sqrt(std::ranges::fold_left(x.coefficients(), 0.0, [](double sum, double v) { return sum + v * v; }));
}
// The length of the difference, or infinity.
auto gap(const Result<D>& a, const Result<D>& b) -> double {
    return zip_results(a, b)
        .and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p)); })
        .transform(length)
        .value_or(std::numeric_limits<double>::infinity());
}
// The largest product of gammas in absolute value, which bounds the numbers of the table.
auto table_size(const Algebra& a) -> double {
    return std::ranges::fold_left(a.gammas(), 1.0, [](double m, const BigRational& g) { return m * std::max(1.0, std::abs(g.to_double())); });
}

// The doubling formula, from the products of the halves.
auto doubling(const Triple<E>& t) -> fuzz::Verdict {
    if (t.x.algebra().steps() == 0) {
        return holds(t.x.multiply(t.y) == E::scalar(Algebra{}, t.x.coefficients().front().multiply(t.y.coefficients().front())), "numbers");
    }
    const BigRational gamma = t.x.algebra().gammas().back();
    const auto expected = zip_results(t.x.halves(), t.y.halves()).and_then([&](const auto& h) {
        const auto& [a, b] = std::get<0>(h);
        const auto& [c, d] = std::get<1>(h);
        const auto times = [](const Result<E>& p, const Result<E>& q) {
            return zip_results(p, q).and_then([](const auto& f) { return std::get<0>(f).multiply_by_table(std::get<1>(f)); });
        };
        const auto plus = [](const Result<E>& p, const Result<E>& q) {
            return zip_results(p, q).and_then([](const auto& f) { return std::get<0>(f).add(std::get<1>(f)); });
        };
        const auto first = plus(times(a, c), times(d.conjugate(), b).and_then([&](const E& v) { return v.scale(gamma); }));
        const auto second = plus(times(d, a), times(b, c.conjugate()));
        return zip_results(first, second).and_then([&](const auto& f) { return E::join(std::get<0>(f), std::get<1>(f), gamma); });
    });
    if (t.x.multiply(t.y) != expected) {
        return "the fast product is not the doubling formula";
    }
    return holds(t.x.multiply_by_table(t.y) == expected, "the product by the table is not the doubling formula");
}

auto ring_laws(const Triple<E>& t) -> fuzz::Verdict {
    const auto sum = t.y.add(t.z);
    const auto left = sum.and_then([&](const E& s) { return t.x.multiply(s); });
    const auto right = zip_results(t.x.multiply(t.y), t.x.multiply(t.z)).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
    if (left != right || !left) {
        return "not distributive";
    }
    if (sum.and_then([&](const E& s) { return s.subtract(t.z); }) != t.y || t.x.add(t.x.negate().value_or(E{})) != E::scalar(t.x.algebra(), {})) {
        return "subtraction";
    }
    // conj(x y) = conj(y) conj(x)
    const auto bars = zip_results(t.y.conjugate(), t.x.conjugate()).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
    return holds(t.x.multiply(t.y).and_then([](const E& p) { return p.conjugate(); }) == bars, "the conjugate of a product");
}

auto quadratic(const Triple<E>& t) -> fuzz::Verdict {
    const E& x = t.x;
    const auto as_element = [&](const Result<BigRational>& v) {
        return v.and_then([&](const BigRational& c) { return E::scalar(x.algebra(), c); });
    };
    if (x.conjugate().and_then([&](const E& bar) { return x.multiply(bar); }) != as_element(x.norm_squared())) {
        return "x conj(x) is not the norm";
    }
    if (x.conjugate().and_then([&](const E& bar) { return x.add(bar); }) != as_element(x.trace())) {
        return "x + conj(x) is not the trace";
    }
    // 2 <x, y> = trace of x conj(y)
    if (t.y.conjugate().and_then([&](const E& bar) { return x.multiply(bar); }).and_then([](const E& p) { return p.trace(); }) !=
        x.inner(t.y).transform([](const BigRational& v) { return v.add(v); })) {
        return "the inner product";
    }
    const auto inverse = x.inverse();
    if (x.norm_squared() == BigRational{}) {
        return holds(inverse == std::unexpected(MathError::division_by_zero), "inverted an element of norm 0");
    }
    return holds(inverse.and_then([&](const E& i) { return i.multiply(x); }) == as_element(whole(1)), "x^-1 x");
}

auto flexible(const Triple<E>& t) -> fuzz::Verdict {
    const E zero = E::scalar(t.x.algebra(), {}).value_or(E{});
    if (t.x.associator(t.y, t.x) != zero) {
        return "(x y) x != x (y x)";
    }
    if (t.x.algebra().steps() <= 3 && (t.x.left_alternator(t.y) != zero || t.x.right_alternator(t.y) != zero)) {
        return "octonions are alternative";
    }
    if (t.x.algebra().steps() <= 2 && t.x.associator(t.y, t.z) != zero) {
        return "quaternions are associative";
    }
    // (x x) y - x (x y) and (y x) x - y (x x), written out.
    const auto xx = t.x.multiply(t.x);
    const auto left = zip_results(xx.and_then([&](const E& s) { return s.multiply(t.y); }),
                                  t.x.multiply(t.y).and_then([&](const E& p) { return t.x.multiply(p); }))
                          .and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p)); });
    const auto right = zip_results(t.y.multiply(t.x).and_then([&](const E& p) { return p.multiply(t.x); }),
                                   xx.and_then([&](const E& s) { return t.y.multiply(s); }))
                           .and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p)); });
    return holds(left == t.x.left_alternator(t.y) && right == t.x.right_alternator(t.y), "the alternators");
}

auto commutators(const Triple<E>& t) -> fuzz::Verdict {
    const auto back = t.y.commutator(t.x).and_then([](const E& c) { return c.negate(); });
    if (t.x.commutator(t.y) != back) {
        return "[x, y] != -[y, x]";
    }
    return holds(t.x.commutator(t.y).and_then([&](const E& c) { return t.y.multiply(t.x).and_then([&](const E& p) { return p.add(c); }); }) ==
                     t.x.multiply(t.y),
                 "x y != y x + [x, y]");
}

auto powers(const Triple<E>& t, std::int64_t n) -> fuzz::Verdict {
    Result<E> product = E::scalar(t.x.algebra(), whole(1));
    for (std::int64_t k = 0; k < std::abs(n); ++k) {
        product = product.and_then([&](const E& p) { return p.multiply(t.x); });
    }
    if (n < 0) {
        product = product.and_then([](const E& p) { return p.inverse(); });
    }
    return holds(t.x.pow(n) == product, "pow is not the repeated product");
}

auto matrices(const Triple<E>& t) -> fuzz::Verdict {
    const auto of = [&](const Result<std::vector<std::vector<BigRational>>>& m) {
        return m.and_then([&](const auto& rows) {
            std::vector<BigRational> c;
            for (const auto& row : rows) {
                BigRational sum;
                for (std::size_t j = 0; j < row.size(); ++j) {
                    sum = sum.add(row[j].multiply(t.y.coefficients()[j]));
                }
                c.push_back(sum);
            }
            return E::make(t.x.algebra(), std::move(c));
        });
    };
    return holds(of(t.x.left_matrix()) == t.x.multiply(t.y) && of(t.x.right_matrix()) == t.y.multiply(t.x), "matrix times column");
}

auto division(const Triple<E>& t) -> fuzz::Verdict {
    const auto left = t.y.divide_left(t.x);
    const auto right = t.y.divide_right(t.x);
    if (left == std::unexpected(MathError::division_by_zero) || right == std::unexpected(MathError::division_by_zero)) {
        // Definite algebras up to dimension 8 divide by everything but 0.
        return holds(t.x.is_zero() || !t.x.algebra().is_definite() || t.x.algebra().steps() > 3, "refused to divide");
    }
    if (left.and_then([&](const E& q) { return t.x.multiply(q); }) != t.y) {
        return "x (x \\ y) != y";
    }
    return holds(right.and_then([&](const E& q) { return q.multiply(t.x); }) == t.y, "(y / x) x != y");
}

// The numbers of the basis agree with the product of basis elements.
auto basis(const Triple<E>& t, std::int64_t p, std::int64_t q) -> fuzz::Verdict {
    const Algebra& a = t.x.algebra();
    const auto i = static_cast<std::size_t>(p);
    const auto j = static_cast<std::size_t>(q);
    if (i >= a.dimension() || j >= a.dimension()) {
        return holds(!a.basis_product(i, j).has_value() && (i < a.dimension() || !a.basis_norm(i).has_value()), "an index out of range");
    }
    const auto product = zip_results(E::basis(a, i), E::basis(a, j)).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); });
    const auto expected = a.basis_product(i, j).and_then([&](const BasisProduct& b) {
        return E::basis(a, b.index).and_then([&](const E& e) { return e.scale(b.factor); });
    });
    if (product != expected || !product) {
        return "basis_product";
    }
    if (a.multiplication_table().transform([&](const auto& table) { return table[i][j]; }) != a.basis_product(i, j)) {
        return "multiplication_table";
    }
    return holds(E::basis(a, i).and_then([](const E& e) { return e.norm_squared(); }) == a.basis_norm(i), "basis_norm");
}

auto parts(const Triple<E>& t) -> fuzz::Verdict {
    const Algebra& a = t.x.algebra();
    if (a.is_standard() && !a.is_definite()) {
        return "standard but not definite";
    }
    if (a.name().empty() || Algebra::make(a.gammas()) != a) {
        return "name or gammas";
    }
    if (a.steps() == 0) {
        return holds(!t.x.halves().has_value(), "halves of a number");
    }
    return holds(t.x.halves().and_then([&](const auto& h) { return E::join(h.first, h.second, a.gammas().back()); }) == t.x, "join of the halves");
}

auto named_algebras(std::size_t steps) -> fuzz::Verdict {
    const auto standard = Algebra::standard(steps);
    const auto split = Algebra::split(steps);
    if (steps > Algebra::kMaxSteps || steps == 0) {
        return holds(standard.has_value() == (steps == 0) && split == std::unexpected(MathError::domain_error), "a number of steps out of range");
    }
    return holds(zip_results(standard, split).transform([&](const auto& a) {
        const auto& [plain, other] = a;
        return plain.is_standard() && plain.steps() == steps && other.steps() == steps && other.dimension() == plain.dimension() &&
               !other.is_definite() && other.gammas().back() == whole(1) && other.name() != plain.name() &&
               std::ranges::equal(other.gammas() | std::views::take(steps - 1), plain.gammas() | std::views::take(steps - 1));
    }).value_or(false), "standard or split");
}

auto quaternion_types(const Triple<E>& t) -> fuzz::Verdict {
    if (!t.x.algebra().is_standard() || (t.x.algebra().steps() != 2 && t.x.algebra().steps() != 3)) {
        return holds(!as_quaternion(t.x).has_value() && !as_octonion(t.x).has_value(), "converted another algebra");
    }
    if (t.x.algebra().steps() == 2) {
        return holds(zip_results(as_quaternion(t.x), as_quaternion(t.y))
                             .and_then([](const auto& q) { return std::get<0>(q).multiply(std::get<1>(q)); })
                             .and_then([](const Quaternion<BigRational>& p) { return as_cayley_dickson(p); }) == t.x.multiply(t.y),
                     "quaternions");
    }
    return holds(zip_results(as_octonion(t.x), as_octonion(t.y))
                         .and_then([](const auto& q) { return as_cayley_dickson(std::get<0>(q).multiply(std::get<1>(q))); }) ==
                     t.x.multiply(t.y),
                 "octonions");
}

// --- Doubles -------------------------------------------------------------------------------------

auto double_product(const Triple<D>& t) -> fuzz::Verdict {
    const double size = length(t.x) * length(t.y) * table_size(t.x.algebra());
    if (gap(t.x.multiply(t.y), t.x.multiply_by_table(t.y)) > 1e-14 * size) {
        return "the fast product differs from the table";
    }
    return fuzz::pass();
}

auto double_exp_log(const Triple<D>& t) -> fuzz::Verdict {
    const auto log = t.x.log();
    if (!log) {
        return t.x.algebra().is_definite() && t.x.algebra().steps() > 0 && !t.x.is_zero() ? fuzz::Verdict{"no logarithm"} : fuzz::skip();
    }
    // Away from the null cone, where the logarithm is large.
    const double condition = 1.0 + log.transform(length).value_or(0.0);
    if (condition > 100.0) {
        return fuzz::skip();
    }
    if (gap(log.and_then([](const D& l) { return l.exp(); }), t.x) > 1e-12 * condition * condition * length(t.x)) {
        return "exp(log x) != x";
    }
    const auto half = t.x.power(0.5);
    return holds(gap(half.and_then([](const D& h) { return h.multiply(h); }), t.x) <=
                     1e-12 * condition * condition * table_size(t.x.algebra()) * (length(t.x) + half.transform(length).transform([](double v) { return v * v; }).value_or(0.0)),
                 "(x^(1/2))^2 != x");
}

// exp by its power series, exactly summed products of doubles.
auto double_exp(const Triple<D>& t) -> fuzz::Verdict {
    Result<D> term = D::scalar(t.x.algebra(), 1.0);
    Result<D> sum = term;
    double size = 1.0;
    for (int k = 1; k < 80; ++k) {
        term = term.and_then([&](const D& v) { return v.multiply(t.x); }).and_then([&](const D& v) { return v.scale(1.0 / k); });
        sum = zip_results(sum, term).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
        size = std::max(size, term.transform(length).value_or(size));
    }
    return holds(gap(t.x.exp(), sum) <= 1e-13 * size * table_size(t.x.algebra()), "exp is not its series");
}

auto double_polar(const Triple<D>& t) -> fuzz::Verdict {
    return t.x.polar()
        .transform([&](const CayleyDicksonPolar& p) -> fuzz::Verdict {
            if (p.angle < 0.0 || p.angle > 30.0 || length(p.axis) > 1e3) {
                return p.angle < 0.0 ? fuzz::Verdict{"an angle below 0"} : fuzz::skip();
            }
            if (t.x.plane() != p.plane) {
                return "another plane";
            }
            const auto back = p.axis.scale(p.angle).and_then([](const D& v) { return v.exp(); }).and_then([&](const D& e) { return e.scale(p.modulus); });
            return holds(gap(back, t.x) <= 1e-9 * length(t.x), "modulus exp(angle axis) != x");
        })
        .value_or(fuzz::skip());
}

auto double_evaluate(const Triple<D>& t) -> fuzz::Verdict {
    const auto cube = [](std::complex<double> z) { return z * z * z - 2.0 * z + 0.5; };
    const auto expected = t.x.pow(3).and_then([&](const D& c) {
        return t.x.scale(-2.0).and_then([&](const D& m) { return c.add(m); }).and_then([&](const D& s) {
            return D::scalar(t.x.algebra(), 0.5).and_then([&](const D& h) { return s.add(h); });
        });
    });
    const double size = 1.0 + length(t.x) * table_size(t.x.algebra());
    return holds(gap(t.x.evaluate(cube), expected) <= 1e-9 * size * size * size, "evaluate(z^3 - 2 z + 1/2)");
}

auto double_norms(const Triple<D>& t) -> fuzz::Verdict {
    const auto square = t.x.norm_squared();
    const auto norm = t.x.norm();
    if (!norm) {
        return holds(square.transform([](double v) { return v < 0.0; }).value_or(false), "no norm");
    }
    const double size = length(t.x) * length(t.x) * table_size(t.x.algebra());
    if (!fuzz::agree(norm.transform([](double v) { return v * v; }), square, 1e-13, size)) {
        const auto inverse = t.x.inverse();
        const double large = inverse.transform(length).value_or(0.0);
        if (inverse && large * length(t.x) * table_size(t.x.algebra()) < 1e3 &&
            gap(inverse.and_then([&](const D& i) { return t.x.multiply(i); }), D::scalar(t.x.algebra(), 1.0)) > 1e-10) {
            return "x x^-1 != 1";
        }
        return fuzz::pass();
    }
    return "norm^2 is not norm_squared";
}

auto double_division(const Triple<D>& t) -> fuzz::Verdict {
    const auto left = t.y.divide_left(t.x);
    if (!left) {
        return fuzz::skip();
    }
    const double size = length(t.x) * left.transform(length).value_or(0.0) * table_size(t.x.algebra()) + length(t.y);
    return holds(gap(left.and_then([&](const D& q) { return t.x.multiply(q); }), t.y) <= 1e-12 * size, "x (x \\ y) != y");
}

// --- Symbols -------------------------------------------------------------------------------------

auto draw_symbolic(fuzz::Source& s, const Algebra& a) -> X {
    std::vector<Expr> c;
    for (std::size_t i = 0; i < a.dimension(); ++i) {
        const auto factor = static_cast<std::int64_t>(s.below(7)) - 3;
        const std::uint64_t kind = s.below(4);
        const Expr symbol = Expr::symbol(kind == 0 ? "x" : "y");
        c.push_back(kind < 2 ? Expr::integer(factor).mul(symbol) : Expr::integer(factor));
    }
    return X::make(a, std::move(c)).value_or(X{});
}
auto symbolic_triples() -> fuzz::Domain<Triple<X>> {
    return {.draw = [](fuzz::Source& s) {
        const Algebra a = draw_algebra(s, 3);
        return Triple<X>{draw_symbolic(s, a), draw_symbolic(s, a), draw_symbolic(s, a)};
    }};
}
// The value at x and y of each coefficient.
auto at_point(const Result<X>& v, const BigRational& x, const BigRational& y) -> Result<E> {
    return v.and_then([&](const X& e) {
        return try_transform(e.coefficients(),
                             [&](const Expr& c) -> Result<BigRational> {
                                 const auto value = fuzz::exact_value(c, x, y);
                                 return value ? Result<BigRational>{*value} : make_error<BigRational>(MathError::undefined_value);
                             })
            .and_then([&](std::vector<BigRational> c) { return E::make(e.algebra(), std::move(c)); });
    });
}
auto symbolic(const Triple<X>& t, const Rational& p, const Rational& q) -> fuzz::Verdict {
    const auto big = [](const Rational& v) {
        return BigRational::make(BigInt::from_i64(v.numerator()), BigInt::from_i64(v.denominator())).value_or(BigRational{});
    };
    const BigRational x = big(p);
    const BigRational y = big(q);
    const auto exact = zip_results(at_point(t.x, x, y), at_point(t.y, x, y));
    const auto product = exact.and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); });
    if (at_point(t.x.multiply(t.y), x, y) != product || !product) {
        return "the product at a point";
    }
    if (at_point(t.x.pow(3), x, y) != at_point(t.x, x, y).and_then([](const E& e) { return e.pow(3); })) {
        return "the cube at a point";
    }
    const auto inverse = at_point(t.x, x, y).and_then([](const E& e) { return e.inverse(); });
    return holds(!inverse || !t.x.inverse() || at_point(t.x.inverse(), x, y) == inverse, "the inverse at a point");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.cayley_dickson", 300)
        .law("halves_and_join", parts, exact_triples(7))
        .law("product_is_the_doubling_formula", doubling, exact_triples(6))
        .law("ring_laws", ring_laws, exact_triples(6))
        .law("quadratic_algebra", quadratic, exact_triples(6))
        .law("associators", flexible, exact_triples(5))
        .law("commutators", commutators, exact_triples(5))
        .law("powers", powers, exact_triples(5), fuzz::integers(-6, 9))
        .law("matrices", matrices, exact_triples(5))
        .law("division", division, exact_triples(4))
        .law("basis_and_tables", basis, exact_triples(5), fuzz::integers(0, 40), fuzz::integers(0, 40))
        .law("as_quaternion", quaternion_types, exact_triples(4))
        .law("as_octonion", quaternion_types, exact_triples(4))
        .law("as_cayley_dickson", quaternion_types, exact_triples(4))
        .law("named_algebras", named_algebras, fuzz::Arbitrary<std::size_t>::make())
        .law("double_product_by_table", double_product, double_triples(9, 3.0))
        .law("exp_is_its_series", double_exp, double_triples(5, 1.0))
        .law("exp_of_log", double_exp_log, double_triples(5, 2.0))
        .law("polar_form", double_polar, double_triples(5, 2.0))
        .law("evaluate_a_polynomial", double_evaluate, double_triples(5, 2.0))
        .law("norm_of_doubles", double_norms, double_triples(5, 2.0))
        .law("double_division", double_division, double_triples(5, 2.0))
        .law("symbols_at_a_point", symbolic, symbolic_triples(), fuzz::small_rationals(), fuzz::small_rationals())
        .run();
}
