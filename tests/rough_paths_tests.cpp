// Tests for nimblecas.rough_paths. The logarithm of exp(x) exp(y) is the series of Baker, Campbell and Hausdorff; the
// other values are worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.expr_points;
import nimblecas.reader;
import nimblecas.rough_paths;
import nimblecas.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Points = std::vector<std::vector<BigRational>>;

auto q(std::string_view text) -> BigRational { return BigRational::from_string(text).value(); }
auto e(std::string_view text) -> Expr { return parse(text).value(); }
auto path(std::initializer_list<std::initializer_list<std::string_view>> rows) -> Points {
    Points out;
    for (const auto& row : rows) {
        std::ranges::transform(row, std::back_inserter(out.emplace_back()), q);
    }
    return out;
}
auto is(const WordSum& got, const std::map<LetterWord, std::string_view>& want) -> bool {
    return std::ranges::equal(got, want, [](const auto& a, const auto& b) { return a.first == b.first && a.second == q(b.second); });
}

auto signatures(TestContext& t) -> void {
    const auto line = path_signature(path({{"1", "1"}, {"3", "4"}}), 3).value();
    t.expect(line.coefficient({0, 1, 1}) == q("3") && line.coefficient({0, 0}) == q("2"), "a straight line: products over n!");
    const auto corner = path({{"0", "0"}, {"1", "0"}, {"1", "1"}});
    t.expect(is(log_signature(corner, 4).value(),
                {{{0}, "1"}, {{0, 0, 1}, "1/12"}, {{0, 0, 1, 1}, "1/24"}, {{0, 1}, "1/2"}, {{0, 1, 1}, "1/12"}, {{1}, "1"}}),
             "Baker, Campbell and Hausdorff to order 4");
    const auto square = path({{"0", "0"}, {"1", "0"}, {"1", "1"}, {"0", "1"}, {"0", "0"}});
    t.expect(is(log_signature(square, 2).value(), {{{0, 1}, "1"}}), "a closed path has its area");
    const auto back = path({{"0", "0"}, {"2", "1"}, {"5", "5"}, {"2", "1"}, {"0", "0"}});
    t.expect(path_signature(back, 5).value() == TensorSeries::unit(2, 5).value(), "a path that returns on itself has the signature 1");
    const auto mean = expected_brownian_signature(2, 4, q("3")).value();
    t.expect(is(mean.terms(), {{{}, "1"}, {{0, 0}, "3/2"}, {{0, 0, 0, 0}, "9/8"}, {{0, 0, 1, 1}, "9/8"}, {{1, 1}, "3/2"}, {{1, 1, 0, 0}, "9/8"}, {{1, 1, 1, 1}, "9/8"}}),
             "Brownian motion");
}
auto algebra(TestContext& t) -> void {
    t.expect(is(shuffle_product({0, 1}, {0}).value(), {{{0, 0, 1}, "2"}, {{0, 1, 0}, "1"}}), "a shuffle");
    t.expect(shuffle_product(LetterWord(8, 0), LetterWord(8, 0)).value().at(LetterWord(16, 0)) == q("12870"), "C(16, 8) shuffles");
    const auto basis = lyndon_basis(2, 4).value();
    t.expect(basis == std::vector<LetterWord>{{0}, {0, 0, 0, 1}, {0, 0, 1}, {0, 0, 1, 1}, {0, 1}, {0, 1, 1}, {0, 1, 1, 1}, {1}}, "the words of Lyndon");
    t.expect(is(lyndon_bracket(2, 3, {0, 0, 1}).value().terms(), {{{0, 0, 1}, "1"}, {{0, 1, 0}, "-2"}, {{1, 0, 0}, "1"}}), "[0, [0, 1]]");
    const auto symmetric = TensorSeries::make(2, 2, {{{0, 1}, q("1")}, {{1, 0}, q("1")}}).value();
    t.expect(lyndon_coordinates(symmetric) == std::unexpected(MathError::domain_error), "a series that is not Lie");
    t.expect(!is_group_like(symmetric.add(TensorSeries::unit(2, 2).value()).value()), "and one that is no signature");
    const auto x = TensorSeries::make(1, 3, {{{}, q("2")}, {{0}, q("4")}}).value();
    t.expect(is(x.inverse().value().terms(), {{{}, "1/2"}, {{0}, "-1"}, {{0, 0}, "2"}, {{0, 0, 0}, "-4"}}), "1 / (2 + 4 x)");
}
auto equations(TestContext& t) -> void {
    // dY = dX_0 + Y dX_1: y -> y + 1, then y -> e y; the bracket of the fields 1 and y is 1.
    const RoughEquation affine{.variables = {"y"}, .fields = {{e("1")}, {e("y")}}};
    const auto field = log_ode_field(affine, {{{0}, q("1")}, {{0, 1}, q("1/2")}, {{1}, q("1")}}).value();
    t.expect(testing::same_values(field.front(), e("3/2 + y")), "the field of the log-ODE");
    const auto corner = path({{"0", "0"}, {"1", "0"}, {"1", "1"}});
    const std::vector<double> start{2.0};
    const auto pieces = solve_rough_equation(affine, start, corner, {.depth = 2, .window = 1}).value();
    t.expect(std::abs(pieces.value.front() - 3.0 * std::numbers::e) < 1e-8 && pieces.difference.front() < 1e-8, "segment by segment it is exact");
    // In one step the error falls with the depth: log(e^x e^y) has terms of all orders.
    double before = 1.0;
    for (const std::size_t depth : {2UZ, 3UZ, 5UZ, 7UZ}) {
        const auto whole = solve_rough_equation(affine, start, corner, {.depth = depth, .window = 2}).value();
        const double error = std::abs(whole.value.front() - 3.0 * std::numbers::e);
        t.expect(error < before / 2, std::format("depth {}: error {}", depth, error));
        before = error;
    }
    // A turn by 90 degrees of the plane after a stretch: the order of the matrices.
    const auto a = BigMatrix::from_rows({{q("0"), q("1")}, {q("0"), q("0")}}).value();
    const auto b = BigMatrix::from_rows({{q("0"), q("0")}, {q("1"), q("0")}}).value();
    const std::vector<BigMatrix> matrices{a, b};
    const auto flow = linear_rde_flow(matrices, path_signature(corner, 4).value()).value();
    t.expect(flow == BigMatrix::from_rows({{q("1"), q("1")}, {q("1"), q("2")}}).value(), "exp(B) exp(A)");
}
auto refusals(TestContext& t) -> void {
    const auto bad = std::unexpected(MathError::domain_error);
    const auto large = std::unexpected(MathError::not_implemented);
    t.expect(path_signature(Points{}, 2) == bad && path_signature(Points{{}}, 2) == bad && path_signature(path({{"1"}, {"1", "2"}}), 2) == bad, "points");
    t.expect(TensorSeries::unit(17, 1) == large && TensorSeries::unit(2, 13) == large && TensorSeries::unit(16, 5) == large, "sizes");
    t.expect(TensorSeries::make(2, 1, {{{2}, q("1")}}) == bad && TensorSeries::make(2, 1, {{{0, 0}, q("1")}}) == bad, "words");
    t.expect(TensorSeries::unit(2, 2)->exponential() == bad && TensorSeries::make(2, 2, {})->inverse() == bad && TensorSeries::make(2, 2, {})->logarithm() == bad, "constants");
    const RoughEquation root{.variables = {"y"}, .fields = {{e("ln(y)")}}};
    t.expect(!solve_rough_equation(root, std::vector<double>{-1.0}, path({{"0"}, {"1"}}), {}), "a field that is not defined there");
    t.expect(!solve_rough_equation(root, std::vector<double>{1.0}, path({{"0"}, {"1"}}), {.depth = 2, .window = 0}), "no window");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.rough_paths")
        .test("signatures", signatures)
        .test("algebra", algebra)
        .test("equations", equations)
        .test("refusals", refusals)
        .run();
}
