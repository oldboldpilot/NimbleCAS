// Fuzz tests for nimblecas.lie (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are those of a Lie algebra (antisymmetry, Jacobi), and the defining equations of
// the coordinates: the structure constants and ad must rebuild the brackets they came from.
// The Killing form is checked against the known 4 tr(XY) on sl_2 and against invariance.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;
import nimblecas.lie;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;

using namespace nimblecas;

namespace {

auto I(std::int64_t v) -> Rational { return Rational::from_int(v); }

auto mat(std::vector<std::vector<std::int64_t>> rows) -> Matrix {
    std::vector<std::vector<Rational>> out;
    for (const auto& row : rows) {
        std::vector<Rational> r;
        for (const std::int64_t v : row) {
            r.push_back(I(v));
        }
        out.push_back(std::move(r));
    }
    return *Matrix::from_rows(std::move(out));
}

// e, h, f of sl_2.
auto sl2() -> std::vector<Matrix> {
    return {mat({{0, 1}, {0, 0}}), mat({{1, 0}, {0, -1}}), mat({{0, 0}, {1, 0}})};
}

auto combine(const std::vector<Matrix>& basis, const std::vector<std::int64_t>& c)
    -> std::optional<Matrix> {
    Matrix sum = Matrix::zero(2, 2);
    auto weight = c.begin();
    for (const Matrix& x : basis) {
        const std::int64_t w = weight == c.end() ? 1 : *weight++;
        const auto term = x.scale(I(w));
        if (!term) {
            return std::nullopt;
        }
        const auto next = sum.add(*term);
        if (!next) {
            return std::nullopt;
        }
        sum = *next;
    }
    return sum;
}

auto jacobi(const Matrix& a, const Matrix& b, const Matrix& c) -> fuzz::Verdict {
    const auto ab = lie_bracket(a, b);
    const auto ba = lie_bracket(b, a);
    const auto bc = lie_bracket(b, c);
    const auto ca = lie_bracket(c, a);
    if (!ab || !ba || !bc || !ca) {
        return fuzz::skip();
    }
    const auto anti = ab->add(*ba);
    if (!anti || !(*anti == Matrix::zero(anti->rows(), anti->cols()))) {
        return "not antisymmetric";
    }
    const auto x = lie_bracket(a, *bc);
    const auto y = lie_bracket(b, *ca);
    const auto z = lie_bracket(c, *ab);
    if (!x || !y || !z) {
        return fuzz::skip();
    }
    const auto xy = x->add(*y);
    if (!xy) {
        return fuzz::skip();
    }
    const auto sum = xy->add(*z);
    if (!sum) {
        return fuzz::skip();
    }
    return *sum == Matrix::zero(sum->rows(), sum->cols()) ? fuzz::pass()
                                                          : fuzz::Verdict{"Jacobi identity"};
}

// A basis of sl_2 made from e, h, f by scalings and a shear is one too.
auto coordinates(std::int64_t u, std::int64_t v, std::int64_t shear,
                 const std::vector<std::int64_t>& cx, const std::vector<std::int64_t>& cy,
                 const std::vector<std::int64_t>& cz) -> fuzz::Verdict {
    if (u == 0 || v == 0) {
        return fuzz::skip();
    }
    const auto standard = sl2();
    auto basis = standard;
    const auto e = standard.at(0).scale(I(u));
    const auto f = standard.at(2).scale(I(v));
    const auto h = standard.at(0).scale(I(shear));
    if (!e || !f || !h || !standard.at(1).add(*h)) {
        return fuzz::skip();
    }
    basis = {*e, *standard.at(1).add(*h), *f};
    const auto c = structure_constants(basis);
    if (!c) {
        return c == std::unexpected(MathError::overflow)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("sl2 refused: {}", to_string_view(c.error()))};
    }
    for (std::size_t i = 0; i < c->dimension(); ++i) {
        for (std::size_t j = 0; j < c->dimension(); ++j) {
            std::optional<Matrix> sum = Matrix::zero(2, 2);
            for (std::size_t k = 0; k < c->dimension() && sum; ++k) {
                const auto term = basis.at(k).scale(c->at(i, j, k));
                const auto next = term ? sum->add(*term) : term;
                sum = next ? std::optional{*next} : std::nullopt;
            }
            const auto bracket = lie_bracket(basis.at(i), basis.at(j));
            if (!sum || !bracket) {
                return fuzz::skip();
            }
            if (!(*sum == *bracket)) {
                return "the constants do not rebuild the bracket";
            }
        }
    }
    const auto x = combine(standard, cx);
    const auto y = combine(standard, cy);
    const auto z = combine(standard, cz);
    if (!x || !y || !z) {
        return fuzz::skip();
    }
    const auto ad = adjoint_matrix(*x, basis);
    const auto killing = killing_form(*x, *y, basis);
    const auto xy = x->multiply(*y);
    if (!ad || !killing || !xy) {
        return fuzz::skip();
    }
    // Column j of ad holds the coordinates of [X, X_j].
    for (std::size_t j = 0; j < ad->cols(); ++j) {
        std::optional<Matrix> sum = Matrix::zero(2, 2);
        for (std::size_t k = 0; k < ad->rows() && sum; ++k) {
            const auto term = basis.at(k).scale(ad->at(k, j));
            const auto next = term ? sum->add(*term) : term;
            sum = next ? std::optional{*next} : std::nullopt;
        }
        const auto bracket = lie_bracket(*x, basis.at(j));
        if (sum && bracket && !(*sum == *bracket)) {
            return "a column of ad does not rebuild the bracket";
        }
    }
    // K(X, Y) = 4 tr(XY) on sl_2, whatever the basis.
    const auto trace = xy->trace();
    const auto want = trace ? trace->multiply(I(4)) : trace;
    if (want && !(*killing == *want)) {
        return std::format("Killing form {} not {}", killing->to_string(), want->to_string());
    }
    const auto zx = lie_bracket(*z, *x);
    const auto yz = lie_bracket(*y, *z);
    if (!zx || !yz) {
        return fuzz::skip();
    }
    const auto left = killing_form(*zx, *y, basis);
    const auto right = killing_form(*x, *yz, basis);
    return left && right && !(*left == *right) ? fuzz::Verdict{"not invariant"} : fuzz::pass();
}

// For nilpotent L = [[0, a], [0, 0]] the series is exact: exp(tL) f exp(-tL).
auto series(std::int64_t a, const Matrix& f, const Rational& t, std::int64_t order)
    -> fuzz::Verdict {
    if (f.rows() != 2 || f.cols() != 2) {
        return fuzz::skip();
    }
    const Matrix l = mat({{0, a}, {0, 0}});
    const auto got = lie_series(l, f, t, order);
    if (order < 0) {
        return got == std::unexpected(MathError::domain_error) ? fuzz::pass()
                                                              : fuzz::Verdict{"order"};
    }
    const auto at = t.multiply(I(a));
    if (!at) {
        return fuzz::skip();
    }
    const auto minus = at->negate();
    if (!minus) {
        return fuzz::skip();
    }
    const auto up = Matrix::from_rows({{I(1), *at}, {I(0), I(1)}});
    const auto down = Matrix::from_rows({{I(1), *minus}, {I(0), I(1)}});
    const auto left = up->multiply(f);
    if (!left) {
        return fuzz::skip();
    }
    const auto want = left->multiply(*down);
    if (!want || order < 2) {
        return fuzz::skip();
    }
    if (!got) {
        return got == std::unexpected(MathError::overflow) ? fuzz::skip()
                                                  : fuzz::Verdict{"a nilpotent series refused"};
    }
    return *got == *want ? fuzz::pass() : fuzz::Verdict{"exp(tL) f exp(-tL)"};
}

auto constants(const std::vector<Matrix>& basis) -> Result<std::size_t> {
    return structure_constants(basis).transform([](const StructureConstants& c) {
        const std::size_t n = c.dimension();
        return n == 0 ? 0 : n + static_cast<std::size_t>(c.at(0, 0, n - 1).is_zero());
    });
}

auto made(std::size_t n, const Rational& v) -> bool {
    const std::size_t d = n % 4;
    const StructureConstants c{d, std::vector<Rational>(d * d * d, v)};
    return c.dimension() == d && (d == 0 || c.at(d - 1, 0, d - 1) == v) &&
           StructureConstants{}.dimension() == 0;
}

}  // namespace

auto main() -> int {
    const auto entry = fuzz::mixed(fuzz::small_rationals(5), fuzz::rationals(), 0.2);
    const auto two = fuzz::matrices(2, 2, 2, 2, entry);
    const auto any = fuzz::mixed(two, fuzz::matrices(1, 3, 1, 3, entry), 0.3);
    const auto bases = fuzz::vectors_of(fuzz::matrices(2, 2, 2, 2, fuzz::small_rationals(2)),
                                        0, 6);
    const auto sl2_bases = fuzz::mixed(bases, fuzz::one_of(std::vector<std::vector<Matrix>>{
                                                  sl2()}),
                                       0.5);
    const auto in_sl2 = fuzz::mapped(fuzz::integers(-3, 3), [](std::int64_t v) {
        return *combine(sl2(), {v, v + 1, 2 - v});
    });
    const auto members = fuzz::mixed(two, in_sl2, 0.6);
    const auto orders = fuzz::mixed(fuzz::integers(-2, 8), fuzz::coefficients(), 0.3);
    const auto small = fuzz::integers(-4, 4);
    const auto weights = fuzz::vectors_of(fuzz::integers(-5, 5), 3, 3);
    const auto terms = fuzz::mixed(fuzz::integers(-2, 12), fuzz::coefficients(), 0.2);
    return fuzz::Suite("fuzz: nimblecas.lie", 150)
        .function("lie_bracket", lie_bracket, any, any)
        .function("structure_constants", constants, sl2_bases)
        .function("adjoint_matrix", adjoint_matrix, members, sl2_bases)
        .function("killing_form", killing_form, members, members, sl2_bases)
        .function("exponential_map", exponential_map, any, terms)
        .function("lie_series", lie_series, any, any, entry, orders)
        .function("adjoint_action_series", adjoint_action_series, any, any, orders)
        .function("made", made, fuzz::Arbitrary<std::size_t>::make(), entry)
        .law("jacobi", jacobi, two, two, two)
        .law("coordinates", coordinates, small, small, small, weights, weights, weights)
        .law("series", series, small, two, entry, orders)
        .run();
}
