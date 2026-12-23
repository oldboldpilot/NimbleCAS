// Tests for nimblecas.knots with values from the Knot Atlas (planar diagram codes, Jones and
// Alexander polynomials of 3_1, 4_1, 5_1, L2a1, L6a4) and Lickorish, An Introduction to Knot
// Theory (1997), for the sign of the signature.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.homology;
import nimblecas.knots;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::topology;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
// A polynomial in s = t^(1/2) (or in A) from (exponent, coefficient) pairs.
auto poly(std::initializer_list<std::pair<std::int64_t, std::int64_t>> terms) -> LaurentPolynomial {
    LaurentPolynomial out;
    for (const auto& [e, c] : terms) {
        out.terms.emplace(e, big(c));
    }
    return out;
}
auto link(const std::vector<PdCrossing>& pd) -> Link { return Link::from_pd(pd).value_or(Link{}); }
auto braid(const std::vector<int>& word, std::size_t strands) -> Link {
    return Link::from_braid(word, strands).value_or(Link{});
}

const std::vector<PdCrossing> kTrefoil{{1, 4, 2, 5}, {3, 6, 4, 1}, {5, 2, 6, 3}};
const std::vector<PdCrossing> kFigureEight{{4, 2, 5, 1}, {8, 6, 1, 5}, {6, 3, 7, 4}, {2, 7, 3, 8}};
const std::vector<PdCrossing> kCinqfoil{
    {1, 6, 2, 7}, {3, 8, 4, 9}, {5, 10, 6, 1}, {7, 2, 8, 3}, {9, 4, 10, 5}};

struct Expected {
    std::int64_t writhe;
    LaurentPolynomial jones;
    LaurentPolynomial alexander;
    std::int64_t signature;
    std::int64_t determinant;
    std::size_t genus;
};
auto check(TestContext& t, const Link& k, const Expected& e, std::string_view name) -> void {
    const auto say = [&](std::string_view what) { return std::format("{}: {}", name, what); };
    t.expect(k.components() == 1 && k.writhe() == e.writhe, say("writhe"));
    const auto v = jones_polynomial(k);
    t.expect(v && *v == e.jones, say("Jones " + (v ? v->to_string("s") : std::string{"refused"})));
    const auto d = alexander_polynomial(k);
    t.expect(d && *d == e.alexander, say("Alexander " + (d ? d->to_string("s") : std::string{"-"})));
    t.expect(signature(k) == Result<std::int64_t>{e.signature}, say("signature"));
    t.expect(determinant(k) == Result<BigInt>{big(e.determinant)}, say("determinant"));
    const auto g = genus_bounds(k);
    t.expect(g && g->lower == e.genus && g->upper == e.genus, say("genus"));
}

auto knots(TestContext& t) -> void {
    check(t, link(kTrefoil),
          {-3, poly({{-8, -1}, {-6, 1}, {-2, 1}}), poly({{-2, 1}, {0, -1}, {2, 1}}), 2, 3, 1},
          "3_1");
    check(t, link(kFigureEight),
          {0, poly({{-4, 1}, {-2, -1}, {0, 1}, {2, -1}, {4, 1}}),
           poly({{-2, -1}, {0, 3}, {2, -1}}), 0, 5, 1},
          "4_1");
    check(t, link(kCinqfoil),
          {-5, poly({{-14, -1}, {-12, 1}, {-10, -1}, {-8, 1}, {-4, 1}}),
           poly({{-4, 1}, {-2, -1}, {0, 1}, {2, -1}, {4, 1}}), 4, 5, 2},
          "5_1");
    // The right-handed trefoil is the closure of s1^3 and has signature -2.
    check(t, braid({1, 1, 1}, 2),
          {3, poly({{2, 1}, {6, 1}, {8, -1}}), poly({{-2, 1}, {0, -1}, {2, 1}}), -2, 3, 1},
          "right trefoil");
    const auto unknot = braid({}, 1);
    t.expect(jones_polynomial(unknot) == Result<LaurentPolynomial>{poly({{0, 1}})}, "unknot");
    t.expect(alexander_polynomial(unknot) == Result<LaurentPolynomial>{poly({{0, 1}})}, "unknot");
}
auto links(TestContext& t) -> void {
    const auto hopf = link({{4, 1, 3, 2}, {2, 3, 1, 4}});
    t.expect(hopf.components() == 2 && hopf.linking_number(0, 1) == Result<std::int64_t>{-1},
             "Hopf linking number");
    t.expect(jones_polynomial(hopf) == Result<LaurentPolynomial>{poly({{-5, -1}, {-1, -1}})},
             "Hopf Jones");
    const auto borromean = braid({1, -2, 1, -2, 1, -2}, 3);
    t.expect(borromean.components() == 3 &&
                 borromean.linking_number(0, 1) == Result<std::int64_t>{0} &&
                 borromean.linking_number(1, 2) == Result<std::int64_t>{0},
             "Borromean linking numbers");
    t.expect(jones_polynomial(borromean) ==
                 Result<LaurentPolynomial>{poly(
                     {{-6, -1}, {-4, 3}, {-2, -2}, {0, 4}, {2, -2}, {4, 3}, {6, -1}})},
             "Borromean Jones");
    t.expect(determinant(borromean) == Result<BigInt>{big(16)}, "Borromean determinant");
    const auto unlink = braid({}, 2);
    t.expect(jones_polynomial(unlink) == Result<LaurentPolynomial>{poly({{-1, -1}, {1, -1}})},
             "two circles");
    t.expect(alexander_polynomial(unlink) == Result<LaurentPolynomial>{LaurentPolynomial{}},
             "split link");
    // <D> of the positive Hopf diagram is -A^4 - A^-4.
    t.expect(kauffman_bracket(braid({1, 1}, 2)) ==
                 Result<LaurentPolynomial>{poly({{-4, -1}, {4, -1}})},
             "Hopf bracket");
}
auto homfly(TestContext& t) -> void {
    const auto check_word = [&](const std::vector<int>& word, std::size_t strands,
                                std::map<std::pair<int, int>, std::int64_t> terms,
                                std::string_view name) {
        HomflyPolynomial expected;
        for (const auto& [power, c] : terms) {
            expected.terms.emplace(power, big(c));
        }
        const auto p = homfly_polynomial(word, strands);
        t.expect(p && *p == expected, name);
    };
    check_word({1}, 2, {{{0, 0}, 1}}, "unknot");
    check_word({1, 1, 1}, 2, {{{2, 0}, 2}, {{4, 0}, -1}, {{2, 2}, 1}}, "right trefoil");
    check_word({1, -2, 1, -2}, 3, {{{-2, 0}, 1}, {{0, 0}, -1}, {{2, 0}, 1}, {{0, 2}, -1}},
               "figure eight");
    check_word({}, 2, {{{-1, -1}, 1}, {{1, -1}, -1}}, "two circles");
    t.expect(!homfly_polynomial({1}, 9), "too many strands");
    t.expect(!homfly_polynomial({2}, 2), "no such generator");
}
auto diagrams(TestContext& t) -> void {
    t.expect(!Link::from_pd({{1, 2, 3, 4}}), "an edge used once");
    // The only crossing of a virtual trefoil-like code cannot be drawn in the sphere.
    t.expect(!Link::from_pd({{1, 2, 3, 4}, {2, 1, 4, 3}, {5, 5, 6, 6}}) ||
                 !Link::from_pd({{1, 3, 2, 4}, {4, 2, 1, 3}}),
             "a bad code");
    t.expect(!Link::from_pd({{1, 2, 1, 2}}), "one crossing of two loops is not planar");
    t.expect(!Link::from_braid({0}, 2), "generator 0");
    t.expect(!jones_polynomial(Link{}), "the empty link");
    t.expect(!genus_bounds(braid({}, 2)), "genus of a link");
    t.expect(braid({1, 1, 1}, 2).seifert_circles() == 2, "two Seifert circles");
    const auto group = wirtinger_presentation(link(kTrefoil));
    t.expect(group && group->generators == 3 && group->relators.size() == 3, "Wirtinger");
    // Collins's matrix for s1^3: V + V^T is negative definite.
    const auto v = seifert_matrix({1, 1, 1}, 2);
    t.expect(v && *v == IntMatrix::from_rows({{-1, 1}, {0, -1}}, 2), "Seifert matrix");
    t.expect(poly({{-2, -1}, {0, 3}}).to_string("t") == "-t^-2 + 3", "printing");
    const auto right = jones_polynomial(braid({1, 1, 1}, 2));
    t.expect(right && right->to_string("s") == "s^2 + s^6 - s^8", "Jones as text");
    const auto p = homfly_polynomial({1, 1, 1}, 2);
    t.expect(p && p->to_string() == "2v^2 + v^2z^2 - v^4", "HOMFLY-PT as text");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.knots")
        .test("knots of the table", knots)
        .test("links", links)
        .test("HOMFLY-PT", homfly)
        .test("diagrams", diagrams)
        .run();
}
