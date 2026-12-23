// Tests for nimblecas.matroids. Known values: the Fano plane has 28 bases and 7 lines, a complete graph
// K_n has n^(n-2) spanning trees (Cayley), and the polynomial of Tutte of K_4 is
// x^3 + 3x^2 + 2x + 4xy + 2y + 3y^2 + y^3.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.matroids;
import nimblecas.bigint;
import nimblecas.table_field;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::matroids;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }
auto complete(std::size_t n) -> Matroid {
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = a + 1; b < n; ++b) {
            edges.emplace_back(a, b);
        }
    }
    return graphic_matroid(n, edges).value();
}
auto fano() -> Matroid {
    return linear_matroid(gf::TableField::make(2).value(), {{0, 0, 1}, {0, 1, 0}, {0, 1, 1}, {1, 0, 0}, {1, 0, 1}, {1, 1, 0}, {1, 1, 1}}).value();
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.matroids")
        .test("the Fano plane",
              [](TestContext& t) {
                  const auto f = fano();
                  t.expect(f.size() == 7 && f.rank() == 3 && bases(f)->size() == 28 && is_matroid(f) == true, "bases");
                  const auto lines = circuits(f).value();
                  t.expect(std::ranges::count(lines, 3U, &Elements::size) == 7 && lines.size() == 14, "circuits");
                  t.expect(flats(f)->size() == 16 && f.closure(Elements{0, 1}) == Elements{0, 1, 2} && f.dual().rank() == 4 && bases(f.dual())->size() == 28, "flats and dual");
              })
        .test("graphs",
              [](TestContext& t) {
                  // The edges 01 02 03 12 13 23.
                  const auto k4 = complete(4);
                  t.expect(bases(complete(5))->size() == 125 && k4.fundamental_circuit(Elements{0, 1, 2}, 5) == Elements{1, 2, 5} && k4.fundamental_circuit(Elements{0, 1}, 5) == Elements{}, "trees and circuits");
                  const auto p = tutte_polynomial(k4).value();
                  t.expect(p[3][0] == big(1) && p[2][0] == big(3) && p[1][0] == big(2) && p[1][1] == big(4) && p[0][1] == big(2) && p[0][2] == big(3) && p[0][3] == big(1) && p[0][0] == big(0), "polynomial");
                  t.expect(heaviest_basis(k4, std::vector<double>{6, 5, 1, 4, 2, 3}) == Elements{0, 1, 5} && !heaviest_basis(k4, std::vector<double>{1}), "the heaviest tree");
                  const auto two = graphic_matroid(6, {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 3}, {4, 5}, {5, 5}}).value();
                  t.expect(connected_components(two) == std::vector<Elements>{{0, 1, 2}, {3, 4}, {5}, {6}}, "components");
              })
        .test("other kinds",
              [](TestContext& t) {
                  t.expect(uniform_matroid(2, 4)->rank_of(Elements{3, 0, 1}) == 2U && !uniform_matroid(3, 2) && bases(uniform_matroid(2, 4).value())->size() == 6, "uniform");
                  const auto jobs = transversal_matroid(4, {{0, 1}, {0, 1, 2}}).value();
                  t.expect(jobs.is_independent(Elements{0, 1}) == true && jobs.is_independent(Elements{0, 2}) == true && jobs.is_independent(Elements{3}) == false && jobs.rank() == 2, "transversal");
                  const auto parts = partition_matroid(5, {{0, 1, 2}, {3, 4}}, {2, 1}).value();
                  t.expect(parts.rank() == 3 && parts.basis_of(Elements{4, 3, 2}) == Elements{2, 3} && !partition_matroid(3, {{0, 1}}, {1}), "partition");
                  t.expect(matroid_from_bases(4, {{0, 1}, {2, 3}}).has_value() == false && matroid_from_bases(3, {{0, 1}, {1, 2}})->is_independent(Elements{0, 2}) == false, "bases");
                  t.expect(direct_sum(jobs, parts)->rank() == 5 && complete(4).minor(Elements{0}, Elements{5})->rank() == 2 && !complete(4).minor(Elements{0}, Elements{0}), "sum and minor");
              })
        .test("two matroids",
              [](TestContext& t) {
                  // A tree with all colours: the triangle 012 and the edge 23.
                  const auto g = graphic_matroid(4, {{0, 1}, {1, 2}, {2, 0}, {2, 3}}).value();
                  const auto colours = partition_matroid(4, {{0, 1}, {2}, {3}}, {1, 1, 1}).value();
                  t.expect(matroid_intersection(g, colours)->set.size() == 3, "a colourful tree");
                  // K_4 is the union of two spanning trees, K_5 is not.
                  const auto trees = matroid_partition(std::vector{complete(4), complete(4)}).value();
                  t.expect(trees[0].size() == 3 && trees[1].size() == 3, "two trees");
                  const auto five = matroid_partition(std::vector{complete(5), complete(5)}).value();
                  t.expect(five[0].size() + five[1].size() == 8 && !matroid_partition({}), "ten edges");
              })
        .run();
}
