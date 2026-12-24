// Fuzz tests for nimblecas.operator_theory (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are the defining inequalities and identities: a generation verdict against the norm of the
// exponential, an error bound against the error, a verdict about a symbol against its values.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.matrix_functions;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.operator_theory;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.ratpoly;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto ratio_value(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

using C = std::complex<double>;
constexpr double pi = std::numbers::pi;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto distance(const ZMatrix& a, const ZMatrix& b) -> double { return a.minus(b).norm1(); }
auto number(const Rational& r) -> double { return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator()); }
auto numeric(const Matrix& a) -> ZMatrix {
    ZMatrix out = ZMatrix::zero(a.rows(), a.cols());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            out(i, j) = number(a.at(i, j));
        }
    }
    return out;
}
auto norm(const ZMatrix& a, OperatorNorm which) -> double {
    return which == OperatorNorm::one        ? a.norm1()
           : which == OperatorNorm::infinity ? a.transposed().norm1()
                                             : std::sqrt(std::max(0.0, hermitian_eigen(a.adjoint().times(a)).transform([](const auto& parts) { return parts.values.back(); }).value_or(std::numeric_limits<double>::infinity())));
}
auto random_matrix(std::uint64_t seed, std::size_t n, double size) -> ZMatrix {
    fuzz::Source s(seed);
    ZMatrix a = ZMatrix::zero(n, n);
    for (C& e : a.data) {
        const double re = 2 * s.unit() - 1;
        const double im = s.chance(0.3) ? 2 * s.unit() - 1 : 0.0;
        e = size * C{re, im};
    }
    return a;
}
auto random_unit(fuzz::Source& s, std::size_t n) -> ZMatrix {
    ZMatrix v = ZMatrix::zero(n, 1);
    for (C& e : v.data) {
        const double re = 2 * s.unit() - 1;
        const double im = 2 * s.unit() - 1;
        e = {re, im};
    }
    return v.scaled(1 / v.frobenius());
}
auto norms() -> fuzz::Domain<int> {
    return fuzz::mapped(fuzz::integers(0, 2), [](std::int64_t k) { return static_cast<int>(k); });
}

// Lumer and Phillips against |exp(tA)|, Hille and Yosida against the resolvent, both ways.
auto growth(const Matrix& a, const Rational& omega, const Rational& above, std::int64_t n, int which) -> fuzz::Verdict {
    const auto kind = static_cast<OperatorNorm>(which);
    const auto verdict = is_quasi_contraction_generator(a, omega, kind);
    if (!verdict) {
        return "refused";
    }
    const ZMatrix z = numeric(a);
    double worst = -std::numeric_limits<double>::infinity();
    for (const double t : {1e-4, 0.03, 0.5}) {
        const auto expm_pade13_result = expm_pade13(z.scaled(t));
        if (!expm_pade13_result) { return "expm_pade13 gives an error"; }
        const double grown = norm(expm_pade13_result->value, kind) * std::exp(-number(omega) * t);
        if (*verdict && grown > 1 + 1e-10) {
            return std::format("the norm is {} at t = {}", grown, t);
        }
        worst = std::max(worst, (grown - 1) / t);
    }
    // The logarithmic norm is the slope at 0, so a refused omega is exceeded for small t.
    if (const auto mu = logarithmic_norm(a, kind); mu && (*verdict != (number(*mu) <= number(omega)) || (!*verdict && worst < number(*mu) - number(omega) - 0.05 * (1 + z.norm1())))) {
        return "the logarithmic norm";
    }
    if (kind == OperatorNorm::two) {
        return fuzz::pass();
    }
    const auto constant = omega.add(above).and_then([&](const Rational& lambda) { return hille_yosida_constant(a, omega, lambda, n, kind); });
    if (!constant) {
        return *verdict && constant != std::unexpected(MathError::overflow) ? fuzz::Verdict{"a resolvent is missing"} : fuzz::pass();
    }
    return holds(!*verdict || number(*constant) <= 1 + 1e-15, "Hille-Yosida");
}
// A_lambda - A = A^2 R(lambda), F(t, n) = F(t/n, 1)^n, and the second resolvent identity.
auto approximation(const Matrix& a, const Matrix& b, const Rational& lambda, std::int64_t n) -> fuzz::Verdict {
    const Matrix one = Matrix::identity(a.rows());
    if (const auto y = yosida_approximation(a, lambda)) {
        // A_lambda (lambda - A) = lambda A.
        const auto left = one.scale(lambda).and_then([&](const Matrix& l) { return l.subtract(a); }).and_then([&](const Matrix& m) { return y->multiply(m); });
        if (left && left != a.scale(lambda)) {
            return "Yosida";
        }
    }
    if (const auto f = exponential_formula(a, lambda, n)) {
        Result<Matrix> back = *f;
        const auto factor = lambda.divide(Rational::from_int(n)).and_then([&](const Rational& h) { return a.scale(h); }).and_then([&](const Matrix& m) {
            return one.subtract(m);
        });
        for (std::int64_t k = 0; k < n && back && factor; ++k) {
            back = back->multiply(*factor);
        }
        if (back && factor && *back != one) {
            return "the exponential formula";
        }
    }
    if (a.rows() != b.rows()) {
        return fuzz::pass();
    }
    const auto gap = resolvent_gap(a, b, lambda, OperatorNorm::one);
    const auto same = resolvent_gap(a, a, lambda, OperatorNorm::infinity);
    if (!gap) {
        return fuzz::pass();
    }
    const ZMatrix unit = ZMatrix::identity(a.rows()).scaled(number(lambda));
    const auto ra = dense_solve(unit.minus(numeric(a)), ZMatrix::identity(a.rows()));
    const auto rb = dense_solve(unit.minus(numeric(b)), ZMatrix::identity(a.rows()));
    const double want = ra && rb ? distance(*ra, *rb) : std::nan("");
    return holds(same == Rational{} && std::abs(number(*gap) - want) <= 1e-7 * (1 + ra->norm1() * ra->norm1() + rb->norm1() * rb->norm1()),
                 std::format("the gap of the resolvents: {} and {}", number(*gap), want));
}

auto value(const RationalPoly& p, double x) -> double {
    double out = 0.0;
    for (const Rational& c : p.coefficients() | std::views::reverse) {
        out = out * x + number(c);
    }
    return out;
}
// Every flag against the values of the symbol.
auto symbols(const RationalPoly& re, const RationalPoly& im, int which) -> fuzz::Verdict {
    const auto where = static_cast<SymbolDomain>(which);
    const auto r = classify_symbol({.re = re, .im = im}, where);
    if (!r) {
        return "refused";
    }
    double top = -std::numeric_limits<double>::infinity();
    const double low = where == SymbolDomain::naturals ? 0 : -60;
    for (double x = low; x <= 60; x += where == SymbolDomain::reals ? 1.0 / 128 : 1.0) {
        top = std::max(top, value(re, x));
    }
    const auto ratio = [&](double x, double power) {  // |im|^power / (1 + top - re), which must stay bounded
        return std::pow(std::abs(value(im, x)), power) / (1 + std::max(top, 0.0) - value(re, x));
    };
    const auto bounded = [&](double power) {
        const double right = ratio(1e7, power) / ratio(1e6, power);
        const double left = where == SymbolDomain::naturals ? 0.0 : ratio(-1e7, power) / ratio(-1e6, power);
        return im.is_zero() || (right < 3 && left < 3);
    };
    const bool above = value(re, 1e6) <= 1e5 && (where == SymbolDomain::naturals || value(re, -1e6) <= 1e5);
    const bool sampled = top <= 1e-9;
    if (r->generates != above || (r->generates && (r->analytic != bounded(1) || r->cosine != bounded(2)))) {
        return "the families";
    }
    if (!r->generates) {
        return holds(!r->contraction && !r->group && !r->analytic && !r->cosine, "families without a semigroup");
    }
    if (r->contraction && !sampled) {
        return std::format("a contraction, but the real part reaches {}", top);
    }
    // Between sample points at distance 1/128 a maximum exceeds the samples by about |re''| / 2^17.
    return holds(r->contraction || where == SymbolDomain::reals ? r->contraction || top > -1e-2 : !sampled, "no contraction");
}
auto transform(const RationalPoly& p, double k) -> fuzz::Verdict {
    const auto s = symbol_of_operator(p);
    if (!s) {
        return "refused";
    }
    C want = 0.0;
    for (const Rational& c : p.coefficients() | std::views::reverse) {
        want = want * C{0, k} + number(c);
    }
    return holds(std::abs(C{value(s->re, k), value(s->im, k)} - want) <= 1e-9 * (1 + std::abs(want)) * std::pow(1 + std::abs(k), 6), "the symbol at k");
}
auto catalogue(std::int64_t k) -> fuzz::Verdict {
    const auto which = static_cast<StandardOperator>(k);
    const auto facts = standard_operator(which);
    if (k > 13) {
        return holds(!facts && !verify_standard_operator(which), "no such operator");
    }
    const auto& g = facts->generation;
    return holds(facts && g.contraction == g.generates && (!g.analytic || g.generates) && (!g.cosine || g.analytic) && !(g.self_adjoint && g.skew_adjoint) &&
                     verify_standard_operator(which) == (which == StandardOperator::backward_heat ? Proof::undecided : Proof::yes),
                 "an entry");
}
// The index is minus the winding number, here by adding up small turns.
auto toeplitz(const RationalPoly& p, std::int64_t lowest) -> fuzz::Verdict {
    const auto r = toeplitz_fredholm(p, lowest);
    if (!r) {
        return "refused";
    }
    double smallest = std::numeric_limits<double>::infinity();
    double turn = 0.0;
    std::optional<C> last;
    constexpr int steps = 4096;
    for (int k = 0; k <= steps; ++k) {
        const C z = std::polar(1.0, 2 * pi * k / steps);
        C v = 0.0;
        for (const Rational& c : p.coefficients() | std::views::reverse) {
            v = v * z + number(c);
        }
        v *= std::pow(z, static_cast<double>(lowest));
        smallest = std::min(smallest, std::abs(v));
        turn += last ? std::arg(v / *last) : 0.0;
        last = v;
    }
    if (!r->fredholm) {
        return holds(p.is_zero() || smallest < 0.05 * 64, "a zero on the circle");
    }
    if (smallest < 0.05) {
        return fuzz::skip();
    }
    return holds(r->index == -std::llround(turn / 2 / pi) && r->index == r->kernel - r->cokernel && std::min(r->kernel, r->cokernel) == 0,
                 std::format("index {} and {} turns", r->index, turn / 2 / pi));
}
auto ranks(const Matrix& a) -> fuzz::Verdict {
    const auto r = fredholm_data(a);
    const auto transpose_result = a.transpose();
    if (!transpose_result) { return "transpose gives an error"; }
    const auto s = fredholm_data(*transpose_result);
    return holds(r.fredholm && r.index == -s.index && r.kernel == s.cokernel && r.index == r.kernel - r.cokernel && r.kernel >= 0, "the transpose");
}
// k(x, y) = p x + q y has rank 2: the determinant is that of the matrix of moments.
auto integral(double p, double q, double a, double width, double z) -> fuzz::Verdict {
    const double b = a + width;
    const auto kernel = [=](double x, double y) { return p * x + q * y; };
    const double m0 = b - a;
    const double m1 = (b * b - a * a) / 2;
    const double m2 = (b * b * b - a * a * a) / 3;
    // K x^0 = p m0 x + q m1, K x^1 = p m1 x + q m2.
    const double want = (1 - z * p * m1) * (1 - z * q * m1) - z * z * p * q * m0 * m2;
    const auto d = fredholm_determinant(kernel, a, b, z, 6);
    const auto values = integral_operator_eigenvalues(kernel, a, b, 6);
    if (!d || !values) {
        return "refused";
    }
    const double scale = 1 + std::abs(z) * (std::abs(p) + std::abs(q)) * width * (std::abs(a) + width);
    const C sum = std::ranges::fold_left(*values, C{}, std::plus{});
    return holds(std::abs(d->value - want) <= 1e-12 * scale * scale && d->change <= 1e-11 * scale * scale && std::abs(sum - (p + q) * m1) <= 1e-12 * scale * (1 + std::abs(sum)) / std::min(1.0, std::abs(z) + 1e-300),
                 std::format("rank 2: {} and {}", d->value, want));
}
auto products(std::uint64_t seed, std::int64_t size, double t, std::int64_t n) -> fuzz::Verdict {
    const auto dimension = static_cast<std::size_t>(size);
    const ZMatrix a = random_matrix(seed, dimension, 1);
    const ZMatrix b = random_matrix(seed + 1, dimension, 1);
    const auto expm_pade13_result = expm_pade13(a.plus(b).scaled(t));
    if (!expm_pade13_result) { return "expm_pade13 gives an error"; }
    const ZMatrix want = expm_pade13_result->value;
    const double rounding = 1e-13 * static_cast<double>(n) * std::exp(t * (a.norm1() + b.norm1()));
    const auto lie = lie_trotter_product(a, b, t, n);
    const auto strang = strang_product(a, b, t, n);
    const auto single = lie_trotter_product(a, b, t / static_cast<double>(n), 1);
    const auto chernoff = chernoff_product([&](double h) { return lie_trotter_product(a, b, h, 1).transform([](const ProductFormula& p) { return p.value; }); }, t, n);
    if (!lie || !strang || !single || !chernoff) {
        return "refused";
    }
    if (distance(lie->value, want) > lie->error_bound + rounding || distance(strang->value, want) > strang->error_bound + rounding) {
        return "a bound is exceeded";
    }
    const auto defect = chernoff_defect([&](double h) { return strang_product(a, b, h, 1).transform([](const ProductFormula& p) { return p.value; }); }, a.plus(b), 1e-3);
    const auto bound = semigroup_perturbation_bound(a, b, t);
    return expm_pade13(a.scaled(t)).transform([&](const auto& got) -> fuzz::Verdict { return holds(distance(*chernoff, lie->value) <= rounding && defect && *defect <= 1e-3 * std::pow(a.norm1() + b.norm1(), 2) * 2 && bound &&
                     distance(want, got.value) <= *bound + rounding,
                 "Chernoff or the perturbation"); }).value_or(fuzz::Verdict{"expm_pade13 gives an error"});
}
// Powers add, the subordinated operators form a semigroup, and d'Alembert's equation.
auto functions(std::uint64_t seed, std::int64_t size, double alpha, double beta, double t) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(size);
    const ZMatrix r = random_matrix(seed, n, 1);
    const ZMatrix a = r.plus(ZMatrix::identity(n).scaled(static_cast<double>(n) + 0.5));  // the range lies right of 0.5
    const auto x = fractional_power(a, alpha);
    const auto y = fractional_power(a, beta);
    const auto z = fractional_power(a, alpha + beta);
    const auto whole = fractional_power(a, 1);
    if (!x || !y || !z || !whole) {
        return "refused";
    }
    const double size_of = x->norm1() * y->norm1();
    if (distance(x->times(*y), *z) > 1e-11 * size_of || distance(*whole, a) > 1e-11 * a.norm1()) {
        return "the powers";
    }
    const double order = std::clamp(std::abs(alpha) / 2, 0.01, 1.0);
    const auto s = subordinate_semigroup(a, order, t);
    const auto s2 = subordinate_semigroup(a, order, 2 * t);
    if (!s || !s2 || distance(s->times(*s), *s2) > 1e-11) {
        return "the semigroup";
    }
    const auto c = cosine_family(r, t);
    const auto c1 = cosine_family(r, beta);
    const auto plus = cosine_family(r, t + beta);
    const auto minus = cosine_family(r, t - beta);
    if (!c || !c1 || !plus || !minus) {
        return "refused";
    }
    const double scale = 1e-11 * (1 + plus->cosine.norm1() + minus->cosine.norm1() + c->cosine.norm1() * c1->cosine.norm1());
    // C(t)^2 - A S(t)^2 = 1.
    const ZMatrix energy = c->cosine.times(c->cosine).minus(r.times(c->sine).times(c->sine));
    return holds(distance(plus->cosine.plus(minus->cosine), c->cosine.times(c1->cosine).scaled(2)) <= scale &&
                     distance(energy, ZMatrix::identity(n)) <= 1e-11 * (1 + std::pow(c->cosine.norm1(), 2)),
                 "the cosine family");
}
auto contours(std::uint64_t seed, std::int64_t size, double radius) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(size);
    const ZMatrix a = random_matrix(seed, n, 1);
    const double all = 2 * a.norm1() + 0.1;
    const auto e = dunford_integral(a, [](C z) { return std::exp(z); }, 0, all, 128);
    if (!e || e->eigenvalues != n) {
        return "the exponential by a contour";
    }
    const auto expm_pade13_result = expm_pade13(a);
    if (!expm_pade13_result) { return "expm_pade13 gives an error"; }
    if (distance(e->value, expm_pade13_result->value) > 1e-10 * std::exp(all)) {
        return "the exponential by a contour";
    }
    const auto p = riesz_projection(a, 0, radius, 2048);
    if (!p || p->change > 1e-9) {
        return p || p == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    C trace = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        trace += p->value(i, i);
    }
    const double scale = 1e-7 * (1 + std::pow(p->value.norm1(), 2));
    return holds(distance(p->value.times(p->value), p->value) <= scale && std::abs(trace - static_cast<double>(p->eigenvalues)) <= scale &&
                     distance(p->value.times(a), a.times(p->value)) <= scale,
                 "a projection");
}
auto range(std::uint64_t seed, std::int64_t size, std::int64_t angles) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(size);
    const auto count = static_cast<std::size_t>(angles);
    const ZMatrix a = random_matrix(seed, n, 2);
    const auto samples = numerical_range(a, count);
    const auto radius = numerical_radius(a, count);
    if (!samples || !radius) {
        return "refused";
    }
    fuzz::Source s(seed);
    const ZMatrix shifted = a.minus(ZMatrix::identity(n).scaled(2.0 * static_cast<double>(n) + 1));
    const auto angle = sector_angle(shifted);
    double attained = 0.0;
    for (int k = 0; k < 40; ++k) {
        const ZMatrix v = random_unit(s, n);
        const C z = v.adjoint().times(a).times(v)(0, 0);
        const C w = v.adjoint().times(shifted).times(v)(0, 0);
        attained = std::max(attained, std::abs(std::arg(-w)));
        for (const auto& line : *samples) {
            if ((std::polar(1.0, -line.angle) * z).real() > line.support + 1e-12) {
                return "a value outside";
            }
        }
        if (std::abs(z) > radius->upper + 1e-12) {
            return "a value beyond the radius";
        }
    }
    const bool on_boundary = std::ranges::all_of(*samples, [](const NumericalRangeSample& p) {
        return std::abs((std::polar(1.0, -p.angle) * p.point).real() - p.support) <= 1e-11;
    });
    return holds(on_boundary && angle && attained <= *angle + 1e-12 && *angle < pi / 2 && (n > 1 || std::abs(attained - *angle) < 1e-12), "the boundary or the sector");
}
// Nothing gives NaN, whatever the numbers.
auto hostile(double x, double y, double z, std::int64_t n) -> fuzz::Verdict {
    ZMatrix a = ZMatrix::zero(2, 2);
    a(0, 0) = x;
    a(0, 1) = y;
    a(1, 1) = z;
    const auto sound = [](const auto& r) { return !r || r->is_finite(); };
    const auto product = lie_trotter_product(a, a.transposed(), z, n);
    const auto better = strang_product(a, a.transposed(), z, n);
    const auto wave = cosine_family(a, y);
    const auto contour = dunford_integral(a, [](C w) { return std::exp(w); }, C{x, y}, z, static_cast<std::size_t>(std::max<std::int64_t>(n, 0)));
    const auto radius = numerical_radius(a, 12);
    const auto angle = sector_angle(a);
    const auto determinant = fredholm_determinant([](double u, double v) { return u + v; }, x, y, z, 4);
    const auto defect = chernoff_defect([&](double) -> Result<ZMatrix> { return a; }, a, y);
    const auto bound = semigroup_perturbation_bound(a, a, x);
    return holds(sound(fractional_power(a, x)) && sound(subordinate_semigroup(a, y, x)) && (!product || product->value.is_finite()) &&
                     (!better || better->value.is_finite()) && (!wave || (wave->cosine.is_finite() && wave->sine.is_finite())) &&
                     (!contour || contour->value.is_finite()) && (!radius || (std::isfinite(radius->upper) && radius->lower >= 0)) &&
                     (!angle || std::isfinite(*angle)) && (!determinant || std::isfinite(determinant->value)) && (!defect || std::isfinite(*defect)) &&
                     (!bound || std::isfinite(*bound)) && !lie_trotter_product({}, {}, 1, 1) && !numerical_range({}, 8) && !dunford_integral(a, {}, 0, 1, 8) &&
                     !chernoff_product({}, 1, 1) && !fredholm_determinant({}, 0, 1, 1, 4),
                 "not a number");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto wild = fuzz::Arbitrary<double>::make();
    const auto small = fuzz::square_matrices(4, fuzz::small_rationals());
    const auto rational = fuzz::small_rationals();
    const auto positive = fuzz::mapped(integers(1, 60), [](std::int64_t k) { return ratio_value(k, 6); });
    const auto polynomial = fuzz::rational_polys(4, rational);
    return fuzz::Suite("fuzz: nimblecas.operator_theory", 60)
        .function("logarithmic_norm", growth, small, rational, positive, integers(1, 3), norms())
        .function("is_quasi_contraction_generator", growth, small, rational, positive, integers(1, 3), norms())
        .function("hille_yosida_constant", growth, small, rational, positive, integers(1, 3), norms())
        .function("yosida_approximation", approximation, small, small, positive, integers(1, 4))
        .function("exponential_formula", approximation, small, small, positive, integers(1, 4))
        .function("resolvent_gap", approximation, small, small, positive, integers(1, 4))
        .function("symbol_of_operator", transform, polynomial, reals(-3, 3))
        .function("classify_symbol", symbols, polynomial, polynomial, norms())
        .function("standard_operator", catalogue, integers(0, 15))
        .function("verify_standard_operator", catalogue, integers(0, 15))
        .function("fredholm_data", ranks)
        .function("toeplitz_fredholm", toeplitz, polynomial, integers(-4, 4))
        .function("fredholm_determinant", integral, reals(-3, 3), reals(-3, 3), reals(-2, 2), reals(0.1, 2), reals(-2, 2))
        .function("integral_operator_eigenvalues", integral, reals(-3, 3), reals(-3, 3), reals(-2, 2), reals(0.1, 2), reals(-2, 2))
        .function("lie_trotter_product", products, seeds, integers(1, 5), reals(0, 1), integers(1, 40))
        .function("strang_product", products, seeds, integers(1, 5), reals(0, 1), integers(1, 40))
        .function("chernoff_product", products, seeds, integers(1, 5), reals(0, 1), integers(1, 40))
        .function("chernoff_defect", products, seeds, integers(1, 5), reals(0, 1), integers(1, 40))
        .function("semigroup_perturbation_bound", products, seeds, integers(1, 5), reals(0, 1), integers(1, 40))
        .function("fractional_power", functions, seeds, integers(1, 5), reals(-2, 2), reals(-2, 2), reals(0, 2))
        .function("subordinate_semigroup", functions, seeds, integers(1, 5), reals(-2, 2), reals(-2, 2), reals(0, 2))
        .function("cosine_family", functions, seeds, integers(1, 5), reals(-2, 2), reals(-2, 2), reals(0, 2))
        .function("dunford_integral", contours, seeds, integers(1, 5), reals(0.2, 1.5))
        .function("riesz_projection", contours, seeds, integers(1, 5), reals(0.2, 1.5))
        .function("numerical_range", range, seeds, integers(1, 5), integers(3, 24))
        .function("numerical_radius", range, seeds, integers(1, 5), integers(3, 24))
        .function("sector_angle", range, seeds, integers(1, 5), integers(3, 24))
        .law("any matrix", [](const Matrix& a, const Rational& u, const Rational& v, std::int64_t n, int which) {
            const auto kind = static_cast<OperatorNorm>(which);
            (void)logarithmic_norm(a, kind);
            (void)is_quasi_contraction_generator(a, u, kind);
            (void)hille_yosida_constant(a, u, v, n, kind);
            (void)yosida_approximation(a, u);
            (void)exponential_formula(a, u, n);
            (void)resolvent_gap(a, a, v, kind);
            return fuzz::pass();
        }, fuzz::Arbitrary<Matrix>::make(), fuzz::rationals(), fuzz::rationals(), fuzz::Arbitrary<std::int64_t>::make(), norms())
        .law("any numbers", hostile, wild, wild, wild, fuzz::Arbitrary<std::int64_t>::make())
        .run();
}
