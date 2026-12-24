// Tests for nimblecas.matroids. Known values: the Fano plane has 28 bases and 7 lines, a complete graph
// K_n has n^(n-2) spanning trees (Cayley), and the polynomial of Tutte of K_4 is
// x^3 + 3x^2 + 2x + 4xy + 2y + 3y^2 + y^3.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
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
auto complete(std::size_t n) -> Result<Matroid> {
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = a + 1; b < n; ++b) {
            edges.emplace_back(a, b);
        }
    }
    return graphic_matroid(n, edges);
}
auto fano() -> Result<Matroid> {
    return gf::TableField::make(2).and_then([&](const auto& value) { return linear_matroid(value, {{0, 0, 1}, {0, 1, 0}, {0, 1, 1}, {1, 0, 0}, {1, 0, 1}, {1, 1, 0}, {1, 1, 1}}); });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.matroids")
        .test("the Fano plane",
              [](TestContext& t) {
                  t.with(fano(), "fano gives a value", [&](const auto& f) {
                      t.expect_that(bases(f), [&](const auto& value) { return f.size() == 7 && f.rank() == 3 && value.size() == 28 && is_matroid(f) == true; }, "bases");
                      t.with(circuits(f), "circuits gives a value", [&](const auto& lines) {
                          t.expect(std::ranges::count(lines, 3U, &Elements::size) == 7 && lines.size() == 14, "circuits");
                      });
                      t.expect_that(zip_results(flats(f), bases(f.dual())), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first.size() == 16 && f.closure(Elements{0, 1}) == Elements{0, 1, 2} && f.dual().rank() == 4 && second.size() == 28;
                      }, "flats and dual");
                  });
              })
        .test("graphs",
              [](TestContext& t) {
                  // The edges 01 02 03 12 13 23.
                  t.with(complete(4), "complete gives a value", [&](const auto& k4) {
                      t.expect_that(complete(5).and_then([&](const auto& value) { return bases(value); }), [&](const auto& got) {
                          return got.size() == 125 && k4.fundamental_circuit(Elements{0, 1, 2}, 5) == Elements{1, 2, 5} && k4.fundamental_circuit(Elements{0, 1}, 5) == Elements{};
                      }, "trees and circuits");
                      t.with(tutte_polynomial(k4), "tutte_polynomial gives a value", [&](const auto& p) {
                          t.expect(p[3][0] == big(1) && p[2][0] == big(3) && p[1][0] == big(2) && p[1][1] == big(4) && p[0][1] == big(2) && p[0][2] == big(3) && p[0][3] == big(1) && p[0][0] == big(0), "polynomial");
                      });
                      t.expect(heaviest_basis(k4, std::vector<double>{6, 5, 1, 4, 2, 3}) == Elements{0, 1, 5} && !heaviest_basis(k4, std::vector<double>{1}), "the heaviest tree");
                  });
                  t.with(graphic_matroid(6, {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 3}, {4, 5}, {5, 5}}), "graphic_matroid gives a value", [&](const auto& two) {
                      t.expect(connected_components(two) == std::vector<Elements>{{0, 1, 2}, {3, 4}, {5}, {6}}, "components");
                  });
              })
        .test("other kinds",
              [](TestContext& t) {
                  t.expect_that(zip_results(uniform_matroid(2, 4), uniform_matroid(2, 4).and_then([&](const auto& value) { return bases(value); })), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.rank_of(Elements{3, 0, 1}) == 2U && !uniform_matroid(3, 2) && second.size() == 6;
                  }, "uniform");
                  t.with(transversal_matroid(4, {{0, 1}, {0, 1, 2}}), "transversal_matroid gives a value", [&](const auto& jobs) {
                      t.expect(jobs.is_independent(Elements{0, 1}) == true && jobs.is_independent(Elements{0, 2}) == true && jobs.is_independent(Elements{3}) == false && jobs.rank() == 2, "transversal");
                      t.with(partition_matroid(5, {{0, 1, 2}, {3, 4}}, {2, 1}), "partition_matroid gives a value", [&](const auto& parts) {
                          t.expect(parts.rank() == 3 && parts.basis_of(Elements{4, 3, 2}) == Elements{2, 3} && !partition_matroid(3, {{0, 1}}, {1}), "partition");
                          t.expect_that(matroid_from_bases(3, {{0, 1}, {1, 2}}), [&](const auto& value) {
                              return matroid_from_bases(4, {{0, 1}, {2, 3}}).has_value() == false && value.is_independent(Elements{0, 2}) == false;
                          }, "bases");
                          t.expect_that(zip_results(direct_sum(jobs, parts), complete(4).and_then([&](const auto& value) { return value.minor(Elements{0}, Elements{5}); }), complete(4)), [&](const auto& made) {
                              const auto& [first, second, third] = made;
                              return first.rank() == 5 && second.rank() == 2 && !third.minor(Elements{0}, Elements{0});
                          }, "sum and minor");
                      });
                  });
              })
        .test("two matroids",
              [](TestContext& t) {
                  // A tree with all colours: the triangle 012 and the edge 23.
                  t.with(graphic_matroid(4, {{0, 1}, {1, 2}, {2, 0}, {2, 3}}), "graphic_matroid gives a value", [&](const auto& g) {
                      t.with(partition_matroid(4, {{0, 1}, {2}, {3}}, {1, 1, 1}), "partition_matroid gives a value", [&](const auto& colours) {
                          t.expect_that(matroid_intersection(g, colours), [&](const auto& value) { return value.set.size() == 3; }, "a colourful tree");
                      });
                  });
                  // K_4 is the union of two spanning trees, K_5 is not.
                  t.with(complete(4).and_then([&](const auto& value) { return matroid_partition(std::vector{value, value}); }), "complete gives a value", [&](const auto& trees) {
                      t.expect(trees[0].size() == 3 && trees[1].size() == 3, "two trees");
                  });
                  t.with(complete(5).and_then([&](const auto& value) { return matroid_partition(std::vector{value, value}); }), "complete gives a value", [&](const auto& five) {
                      t.expect(five[0].size() + five[1].size() == 8 && !matroid_partition({}), "ten edges");
                  });
              })
        .run();
}
