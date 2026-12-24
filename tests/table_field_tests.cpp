// Tests for nimblecas.table_field.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.table_field;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::gf::TableField;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

auto main() -> int {
    return TestSuite("nimblecas.table_field")
        .test("a prime field",
              [](TestContext& t) {
                  t.with(TableField::make(7), "make gives a value", [&](const auto& f) {
                      t.expect(f.add(5, 4) == 2 && f.negate(3) == 4 && f.subtract(2, 5) == 4 && f.multiply(3, 5) == 1 && f.inverse(3) == 5U && f.power(3, 6) == 1U && f.power(3, -1) == 5U, "integers modulo 7");
                      t.expect(f.order() == 7 && f.characteristic() == 7 && f.degree() == 1 && f.add(12, 11) == 2, "arguments are taken modulo 7");
                      t.expect(f.inverse(7) == std::unexpected(MathError::division_by_zero) && f.power(0, -2) == std::unexpected(MathError::division_by_zero) && f.power(0, 0) == 1U && f.logarithm(0) == std::unexpected(MathError::domain_error), "zero");
                  });
              })
        .test("extensions",
              [](TestContext& t) {
                  // GF(4) = {0, 1, x, x + 1} with x^2 = x + 1.
                  t.with(TableField::make(4), "make gives a value", [&](const auto& four) {
                      t.expect(four.multiply(2, 2) == 3 && four.multiply(2, 3) == 1 && four.add(2, 3) == 1 && four.degree() == 2, "four elements");
                      t.with(TableField::make(16), "make gives a value", [&](const auto& sixteen) {
                          t.with(sixteen.embedding_of(four), "embedding_of gives a value", [&](const auto& inside) {
                              t.expect(inside.at(0) == 0 && inside.at(1) == 1 && sixteen.multiply(inside.at(2), inside.at(2)) == inside.at(3), "four in sixteen");
                          });
                          t.expect_that(four.embedding_of(*TableField::make(2)), [&](const auto& value) {
                              return !TableField::make(8)->embedding_of(four) && !four.embedding_of(sixteen) && !value.empty();
                          }, "which field is in which");
                      });
                  });
                  t.with(TableField::make(9), "make gives a value", [&](const auto& nine) {
                      std::set<std::uint32_t> all;
                      for (std::int64_t e = 0; e < 8; ++e) {
                          all.insert(nine.exponential(e));
                      }
                      t.expect(all.size() == 8 && !all.contains(0), "the powers of a primitive element");
                  });
              })
        .test("which orders",
              [](TestContext& t) {
                  for (const std::uint64_t q : {0ULL, 1ULL, 6ULL, 12ULL, 100ULL, 65535ULL}) {
                      t.expect(!TableField::make(q), std::format("{}", q));
                  }
                  t.expect(TableField::make(65536).has_value() && TableField::make(65521).has_value() && TableField::make(59049).has_value() && !TableField::make(65537), "up to 65536");
              })
        .run();
}
