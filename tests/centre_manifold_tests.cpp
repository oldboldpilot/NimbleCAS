// Tests for nimblecas.centre_manifold: centre manifolds solved by hand (Carr, Applications of
// Centre Manifold Theory; Guckenheimer and Holmes, section 3.2), the pitchfork of Lorenz at r = 1,
// u' = -sigma u^3 / (beta (sigma + 1)), and the logistic map at r = 3.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.centre_manifold;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto q(std::int64_t num, std::int64_t den = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(num), BigInt::from_i64(den)).value();
}
auto k(std::int64_t num, std::int64_t den = 1) -> MvPoly { return MvPoly::constant(q(num, den)); }
auto x(std::size_t p = 1) -> MvPoly { return MvPoly::variable("x", p); }
auto y(std::size_t p = 1) -> MvPoly { return MvPoly::variable("y", p); }
auto z(std::size_t p = 1) -> MvPoly { return MvPoly::variable("z", p); }

auto coefficient(const std::vector<ExactSeriesTerm>& terms, std::size_t component,
                 const std::vector<unsigned>& at) -> GaussianRational {
    for (const auto& t : terms) {
        if (t.component == component && t.exponents == at) {
            return t.coefficient;
        }
    }
    return {};
}
auto is(const GaussianRational& v, const BigRational& re, const BigRational& im = BigRational{}) -> bool {
    return v.re.subtract(re).is_zero() && v.im.subtract(im).is_zero();
}

auto centre_manifolds(TestContext& t) -> void {
    const std::vector<std::string> xy{"x", "y"};
    // x' = x y, y' = -y + x^2: h = x^2 - 2 x^4, x' = x^3 - 2 x^5.
    const std::vector<MvPoly> carr{x() * y(), x(2) - y()};
    const auto r = exact_reduction(carr, xy, {.order = 5});
    t.expect(r && r->kept == 1 && is(coefficient(r->manifold, 1, {2}), q(1)) &&
                 is(coefficient(r->manifold, 1, {4}), q(-2)) && is(coefficient(r->reduced, 0, {3}), q(1)) &&
                 is(coefficient(r->reduced, 0, {5}), q(-2)),
             "Carr's example");

    const std::vector<std::string> xyz{"x", "y", "z"};
    const std::vector<MvPoly> lorenz{k(10) * y() - k(10) * x(), x() - y() - x() * z(), x() * y() - k(8, 3) * z()};
    const auto l = exact_reduction(lorenz, xyz);
    t.expect(l && l->kept == 1 && is(coefficient(l->reduced, 0, {3}), q(-15, 44)) &&
                 is(coefficient(l->manifold, 2, {2}), q(3, 8)),
             "Lorenz at r = 1");

    // u -> -u - 3 u^2, the logistic map at r = 3 about its fixed point.
    const std::vector<std::string> u{"x"};
    const std::vector<MvPoly> logistic{k(-1) * x() - k(3) * x(2)};
    const auto m = exact_reduction(logistic, u, {.kind = ReductionKind::map});
    t.expect(m && is(coefficient(m->reduced, 0, {1}), q(-1)) && is(coefficient(m->reduced, 0, {2}), q(0)) &&
                 is(coefficient(m->reduced, 0, {3}), q(9)),
             "flip");
}

auto normal_forms_of_oscillators(TestContext& t) -> void {
    const std::vector<std::string> xy{"x", "y"};
    const MvPoly r2 = x(2) + y(2);
    // x = i (z1 - z2), y = z1 + z2, so x^2 + y^2 = 4 z1 z2.
    const std::vector<MvPoly> cubic{k(-1) * y() - x() * r2, x() - y() * r2};
    const auto a = exact_reduction(cubic, xy, {.order = 5});
    const auto ha = a ? hopf_coefficients(*a) : make_error<std::vector<GaussianRational>>(a.error());
    t.expect(ha && ha->size() == 2 && is(ha->at(0), q(-4)) && is(ha->at(1), q(0)), "Hopf");
    const std::vector<MvPoly> quintic{k(-1) * y() - x() * r2 * r2, x() - y() * r2 * r2};
    const auto b = exact_reduction(quintic, xy, {.order = 5});
    const auto hb = b ? hopf_coefficients(*b) : make_error<std::vector<GaussianRational>>(b.error());
    t.expect(hb && is(hb->at(0), q(0)) && is(hb->at(1), q(-16)), "Bautin");

    const std::vector<TaylorTerm> terms{{0, {0, 1}, -2.0}, {1, {1, 0}, 2.0}, {0, {3, 0}, -1.0},
                                        {0, {1, 2}, -1.0}, {1, {2, 1}, -1.0}, {1, {0, 3}, -1.0}};
    const auto n = numeric_reduction(terms, 2);
    const auto hn = n ? hopf_coefficients(*n) : make_error<std::vector<std::complex<double>>>(n.error());
    t.expect(hn && std::abs(n->eigenvalues[0] - std::complex<double>{0, 2}) < 1e-12 &&
                 std::abs(hn->at(0).real() / std::norm(n->manifold.front().coefficient) + 4.0) < 1e-9,
             "numeric Hopf");
}

auto whole_space(TestContext& t) -> void {
    // x' = x, y' = 2 y + x^2: the resonance 2 = 1 + 1 cannot be removed.
    const std::vector<std::string> xy{"x", "y"};
    const std::vector<MvPoly> node{x(), k(2) * y() + x(2)};
    const auto r = exact_reduction(node, xy, {.whole_space = true});
    t.expect(r && r->kept == 2 && is(coefficient(r->reduced, 1, {2, 0}), q(1)), "resonant node");
    // Without the resonance the term goes into the change of coordinates.
    const std::vector<MvPoly> free{x(), k(3) * y() + x(2)};
    const auto s = exact_reduction(free, xy, {.whole_space = true});
    t.expect(s && is(coefficient(s->reduced, 1, {2, 0}), q(0)) && is(coefficient(s->manifold, 1, {2, 0}), q(-1)),
             "linearisable");
}

auto errors(TestContext& t) -> void {
    const std::vector<std::string> xy{"x", "y"};
    const auto fails = [&](std::vector<MvPoly> f, MathError e, ReductionOptions o = {}) {
        const auto r = exact_reduction(f, xy, o);
        return !r && r.error() == e;
    };
    t.expect(fails({y(), MvPoly{}}, MathError::not_implemented), "Jordan block");
    t.expect(fails({y(), k(2) * x()}, MathError::not_implemented), "irrational");
    t.expect(fails({k(-1) * x(), k(-1) * y()}, MathError::domain_error), "no centre");
    t.expect(fails({x() + k(1), y()}, MathError::domain_error), "origin not at rest");
    t.expect(fails({x(), z()}, MathError::domain_error), "unknown variable");
    t.expect(fails({x(), y()}, MathError::not_implemented, {.order = 8, .whole_space = true}), "order");
    t.expect(fails({x(), y()}, MathError::domain_error, {.order = 1}), "order 1");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.centre_manifold")
        .test("centre manifolds", centre_manifolds)
        .test("oscillators", normal_forms_of_oscillators)
        .test("whole space", whole_space)
        .test("errors", errors)
        .run();
}
