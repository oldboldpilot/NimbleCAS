// Tests for nimblecas.umbral with published polynomials and numbers.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigpowerseries;
import nimblecas.umbral;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// A polynomial from its coefficients, lowest first, as "1/6 -1 1".
auto poly(std::string_view text) -> BigRationalPoly {
    std::vector<BigRational> out;
    for (const auto word : text | std::views::split(' ')) {
        out.push_back(BigRational::from_string(std::string_view{word}).value_or(BigRational::from_int(-987654321)));
    }
    return BigRationalPoly::from_coeffs(std::move(out));
}
auto number(std::int64_t n) -> BigRational { return BigRational::from_int(n); }

auto expect(TestContext& t, const Result<ShefferSequence>& s, std::size_t n, std::string_view expected,
            std::string_view what) -> void {
    const auto p = s ? s->polynomials() : make_error<std::vector<BigRationalPoly>>(s.error());
    t.expect(p && p->size() == s->order() && p->at(n).is_equal(poly(expected)), what);
}
auto basic(const Result<BigPowerSeries>& f) -> Result<ShefferSequence> { return f.and_then(ShefferSequence::basic); }

auto basic_sequences(TestContext& t) -> void {
    expect(t, basic(derivative_delta(5)), 4, "0 0 0 0 1", "powers");
    expect(t, basic(forward_delta(5)), 4, "0 -6 11 -6 1", "falling factorials");
    expect(t, basic(backward_delta(5)), 4, "0 6 11 6 1", "rising factorials");
    expect(t, basic(central_delta(5)), 3, "0 -1/4 0 1", "central factorials: x (x^2 - 1/4)");
    expect(t, basic(touchard_delta(5)), 4, "0 1 7 6 1", "Touchard polynomials: S(4, k)");
    expect(t, basic(abel_delta(number(1), 5)), 3, "0 9 -6 1", "Abel polynomials: x (x - 3)^2");
}
auto named_sequences(TestContext& t) -> void {
    // DLMF Tables 24.2.2 and 18.6: B_4, E_3, He_4, and 3! L_3 and 2! L_2^(1).
    expect(t, bernoulli_sequence(5), 4, "-1/30 0 1 -2 1", "Bernoulli");
    expect(t, euler_sequence(5), 3, "1/4 0 -3/2 1", "Euler");
    expect(t, hermite_sequence(5), 4, "3 0 -6 0 1", "Hermite");
    expect(t, hermite_sequence(2), 1, "0 1", "Hermite, the shortest");
    expect(t, laguerre_sequence(number(0), 4), 3, "6 -18 9 -1", "Laguerre");
    expect(t, laguerre_sequence(number(1), 3), 2, "6 -6 1", "associated Laguerre");
}
auto connections(TestContext& t) -> void {
    const auto powers = basic(derivative_delta(6));
    const auto falling = basic(forward_delta(6));
    const auto rising = basic(backward_delta(6));
    if (!powers || !falling || !rising) {
        t.expect(false, "sequences exist");
        return;
    }
    expect(t, powers->connection_to(*falling), 4, "0 1 7 6 1", "Stirling numbers of the second kind");
    expect(t, falling->connection_to(*powers), 4, "0 -6 11 -6 1", "and of the first kind");
    expect(t, rising->connection_to(*falling), 4, "0 24 36 12 1", "Lah numbers");
    expect(t, falling->inverse(), 4, "0 1 7 6 1", "the inverse of the falling factorials is Touchard");
}
auto riordan(TestContext& t) -> void {
    // Pascal's triangle is (1 / (1 - t), t / (1 - t)); its square has the entries C(n, k) 2^(n - k).
    const std::vector<BigRational> ones(6, number(1));
    std::vector<BigRational> shifted = ones;
    shifted.front() = number(0);
    const auto d = BigPowerSeries::from_coeffs(ones, 6);
    const auto h = BigPowerSeries::from_coeffs(shifted, 6);
    const auto pascal = zip_results(d, h).and_then(unpacked([](const auto& first, const auto& second) { return RiordanArray::make(first, second); }));
    const auto rows = pascal ? pascal->rows() : make_error<std::vector<std::vector<BigRational>>>(pascal.error());
    t.expect(rows && rows->at(4) == std::vector{number(1), number(4), number(6), number(4), number(1)}, "Pascal");
    const auto square = pascal.and_then([](const auto& p) { return p.multiply(p); }).and_then([](const auto& p) {
        return p.rows();
    });
    t.expect(square && square->at(3) == std::vector{number(8), number(12), number(6), number(1)}, "its square");
    const auto inverse = pascal.and_then([](const auto& p) { return p.inverse(); }).and_then([](const auto& p) {
        return p.rows();
    });
    t.expect(inverse && inverse->at(3) == std::vector{number(-1), number(3), number(-3), number(1)}, "its inverse");
}
auto operators(TestContext& t) -> void {
    const auto shift = forward_delta(5).and_then([](const auto& f) {
        return BigPowerSeries::one(5).and_then([&f](const auto& one) { return f.add(one); });
    });
    const auto moved = shift.and_then([](const auto& e) { return apply_operator(e, poly("0 0 0 1")); });
    t.expect(moved && moved->is_equal(poly("1 3 3 1")), "exp(D) x^3 = (x + 1)^3");
    // D = log(1 + Delta) = Delta - Delta^2 / 2 + Delta^3 / 3 - ...
    const auto newton = derivative_delta(5).and_then([](const auto& d) {
        return forward_delta(5).and_then([&d](const auto& delta) { return expand_operator(d, delta); });
    });
    t.expect_that(touchard_delta(5), [&](const auto& value) { return newton && newton->to_string() == value.to_string(); }, "D in powers of the difference");
    t.expect(!apply_operator(*shift, poly("0 0 0 0 0 1")), "a degree beyond the order is refused");
}
auto recognition(TestContext& t) -> void {
    const std::vector hermite{poly("1"), poly("0 1"), poly("-1 0 1"), poly("0 -3 0 1")};
    const auto found = ShefferSequence::recognise(hermite);
    t.expect(found && *found == hermite_sequence(4), "He_0 .. He_3");
    // Legendre polynomials are not a Sheffer sequence, under any scaling of this kind.
    const std::vector legendre{poly("1"), poly("0 1"), poly("-1/2 0 3/2"), poly("0 -3/2 0 5/2")};
    t.expect(!ShefferSequence::recognise(legendre), "Legendre is refused");
}
auto umbrae(TestContext& t) -> void {
    // The Bernoulli umbra: B_n(1) = sum C(n, k) B_k, and (B + 1)^4 - B^4 = 0.
    std::vector<BigRational> moments;
    const auto sequence = bernoulli_sequence(6).and_then([](const auto& s) { return s.polynomials(); });
    for (const auto& p : sequence.value_or(std::vector<BigRationalPoly>{})) {
        moments.push_back(p.coefficient(0));
    }
    const auto up = umbral_evaluate(poly("1 4 6 4 1"), moments);
    t.expect(up && moments.size() == 6 && *up == moments[4], "(B + 1)^4 = B^4");
    // Bell numbers convolved with themselves are the moments of a Poisson variable of mean 2.
    const std::vector bell{number(1), number(1), number(2), number(5), number(15)};
    t.expect(umbral_sum(bell, bell) == std::vector{number(1), number(2), number(6), number(22), number(94)},
             "Touchard at 2");
    t.expect(!umbral_evaluate(poly("0 0 0 0 0 0 1"), moments), "a missing moment");
    // The series t - t^2 has the generating function of the Catalan numbers as its reversion.
    const auto catalan = BigPowerSeries::from_coeffs({number(0), number(1), number(-1)}, 6).and_then(series_reversion);
    t.expect(catalan && std::ranges::equal(catalan->coefficients(), std::array{0, 1, 1, 2, 5, 14}, {}, {}, number), "Catalan numbers");
}
auto refusals(TestContext& t) -> void {
    t.with(zip_results(BigPowerSeries::one(4), BigPowerSeries::variable(4)), "one and variable give values", [&](const auto& made) {
        const auto& [one, x] = made;
        t.expect_that(derivative_delta(5), [&](const auto& value) {
            return !ShefferSequence::make(one, one) && !ShefferSequence::make(x, x) && !ShefferSequence::basic(one) && !series_reversion(one) && !RiordanArray::make(x, x) && !RiordanArray::make(one, value);
        }, "not delta series");
    });
    t.expect(!forward_delta(1) && !hermite_sequence(129) && !bernoulli_sequence(0), "orders out of range");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.umbral")
        .test("basic_sequences", basic_sequences)
        .test("named_sequences", named_sequences)
        .test("connections", connections)
        .test("riordan", riordan)
        .test("operators", operators)
        .test("recognition", recognition)
        .test("umbrae", umbrae)
        .test("refusals", refusals)
        .run();
}
