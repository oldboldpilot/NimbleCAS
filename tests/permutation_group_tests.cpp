// Known answers for nimblecas.permutation_group. Sources: the ATLAS of Finite Groups (orders, class
// numbers and character degrees of A5, M11, M12, M22, M23, M24), OEIS A000029 (bracelets), A000031
// (necklaces) and A000088 (graphs), and hand derivations.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.permutation_group;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::permgroup;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto n64(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto perm(std::size_t n, const std::vector<std::vector<Point>>& cycles) -> Result<Permutation> {
    return Permutation::from_cycles(n, cycles);
}
auto order_is(const Result<Group>& g, std::int64_t want) -> bool {
    return g && g->order() == n64(want);
}
auto degrees(const CharacterTable& t) -> std::vector<std::int64_t> {
    std::vector<std::int64_t> out;
    for (const auto& row : t.characters) {
        out.push_back(row.front().front());
    }
    return out;
}
auto factor_orders(const Group& g) -> std::vector<std::int64_t> {
    std::vector<std::int64_t> out;
    const auto factors = g.composition_factors();
    if (factors) {
        for (const auto& f : *factors) {
            out.push_back(std::stoll(f.order.to_string()));
        }
    }
    return out;
}
// The action of S_n on the edges of the complete graph.
auto edge_group(Point n) -> Result<Group> {
    std::map<std::pair<Point, Point>, Point> index;
    for (Point i = 0; i < n; ++i) {
        for (Point j = i + 1; j < n; ++j) {
            const auto next = static_cast<Point>(index.size());
            index.emplace(std::pair{i, j}, next);
        }
    }
    return symmetric_group(n).and_then([&](const Group& vertices) -> Result<Group> {
        std::vector<Permutation> generators;
        for (const Permutation& g : vertices.generators()) {
            std::vector<Point> images(index.size());
            for (const auto& [edge, k] : index) {
                const Point a = g.images().at(edge.first);
                const Point b = g.images().at(edge.second);
                images.at(k) = index.at(std::minmax(a, b));
            }
            if (auto made = Permutation::make(std::move(images))) {
            generators.push_back(*std::move(made));
        } else {
            return make_error<Group>(MathError::undefined_value);
        }
        }
        return Group::make(index.size(), std::move(generators));
    });
}
// Rotations of the cube acting on its faces: up, down, front, back, left, right.
auto cube_faces() -> Result<Group> {
    return zip_results(perm(6, {{2, 4, 3, 5}}), perm(6, {{0, 2, 1, 3}})).and_then(unpacked([&](const auto& first, const auto& second) { return Group::make(6, {first, second}); }));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.permutation_group")
        .test("permutations",
              [](TestContext& t) {
                  t.with(zip_results(perm(5, {{0, 1, 2}}), perm(5, {{2, 3}})), "perm gives a value", [&](const auto& made) {
                      const auto& [a, b] = made;
                      t.expect(a.image(0) == Point{1}, "0 -> 1");
                      t.expect(!a.image(5), "out of range");
                      t.expect_that(a.then(b), [&](const auto& value) { return value.to_string() == "(0 1 3 2)"; }, "left to right");
                      t.expect(a.inverse().to_string() == "(0 2 1)", "inverse");
                      t.expect(a.power(-1) == a.inverse() && a.power(3).is_identity(), "powers");
                      t.expect(a.power(std::numeric_limits<std::int64_t>::min()) == a, "huge power");
                      t.expect_that(a.conjugate_by(b), [&](const auto& value) { return value.to_string() == "(0 1 3)"; }, "conjugate");
                      t.expect(a.order() == n64(3) && a.sign() == 1 && b.sign() == -1, "order, sign");
                      t.expect(a.cycle_type() == std::map<std::size_t, std::size_t>{{1, 2}, {3, 1}},
                               "type");
                      t.expect(a.cycles() == std::vector<std::vector<Point>>{{0, 1, 2}}, "cycles");
                      t.expect_that(Permutation::identity(3), [&](const auto& value) { return value.to_string() == "()"; }, "identity");
                      t.expect(!Permutation::make({0, 0}), "not injective");
                      t.expect(!Permutation::make({1, 2}), "out of range");
                      t.expect(!Permutation::from_cycles(3, {{0, 1}, {1, 2}}), "overlap");
                      t.expect_that(perm(3, {}), [&](const auto& value) { return !a.then(value); }, "degrees");
                  });
                  t.expect(Permutation::identity(5000) == std::unexpected(MathError::overflow), "size");
              })
        .test("orders",
              [](TestContext& t) {
                  t.expect(order_is(symmetric_group(1), 1), "S1");
                  t.expect(order_is(symmetric_group(10), 3628800), "S10");
                  t.expect(order_is(alternating_group(10), 1814400), "A10");
                  t.expect(order_is(alternating_group(2), 1), "A2");
                  t.expect(order_is(cyclic_group(12), 12), "C12");
                  t.expect(order_is(dihedral_group(1), 2), "D1");
                  t.expect(order_is(dihedral_group(2), 4), "D2");
                  t.expect(order_is(dihedral_group(7), 14), "D7");
                  t.expect(order_is(quaternion_group(), 8), "Q8");
                  t.expect(order_is(mathieu_group(11), 7920), "M11");
                  t.expect(order_is(mathieu_group(12), 95040), "M12");
                  t.expect(order_is(mathieu_group(22), 443520), "M22");
                  t.expect(order_is(mathieu_group(23), 10200960), "M23");
                  t.expect(order_is(mathieu_group(24), 244823040), "M24");
                  t.expect(!mathieu_group(10), "M10");
                  BigInt factorial = n64(1);
                  for (std::int64_t k = 2; k <= 40; ++k) {
                      factorial = factorial.multiply(n64(k));
                  }
                  t.expect_that(symmetric_group(40), [&](const auto& value) { return value.order() == factorial; }, "S40");
                  t.expect(!symmetric_group(0) && !symmetric_group(129), "limits");
                  t.expect_that(zip_results(cyclic_group(3), symmetric_group(3)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return order_is(direct_product(first, second), 18);
                  }, "C3 x S3");
              })
        .test("membership_and_orbits",
              [](TestContext& t) {
                  t.with(alternating_group(5), "alternating_group gives a value", [&](const Group& a5) {
                      t.expect_that(perm(5, {{0, 1, 2}}), [&](const auto& value) { return a5.contains(value); }, "even");
                      t.expect_that(perm(5, {{0, 1}}), [&](const auto& value) { return !a5.contains(value); }, "odd");
                      t.expect(a5.is_transitive() && a5.degree() == 5, "transitive");
                      const std::array<Point, 2> two{0, 1};
                      t.expect(order_is(a5.stabilizer(two), 3), "stabilizer of two points");
                      const std::array<Point, 1> bad{9};
                      t.expect(!a5.stabilizer(bad), "no such point");
                  });
                  t.with(mathieu_group(24), "mathieu_group gives a value", [&](const auto& m24) {
                      const std::array<Point, 5> five{0, 1, 2, 3, 4};
                      // M24 is 5-transitive: |M24| / (24 23 22 21 20) = 48.
                      t.expect(order_is(m24.stabilizer(five), 48), "5-transitive");
                  });
                  t.with(perm(6, {{0, 1}, {2, 3}}).and_then([&](const auto& value) { return Group::make(6, {value}); }), "perm gives a value", [&](const Group& g) {
                      t.expect(g.orbits() == std::vector<std::vector<Point>>{{0, 1}, {2, 3}, {4}, {5}},
                               "orbits");
                      t.expect(g.orbit(3) == std::vector<Point>{2, 3}, "orbit");
                      t.expect(!g.orbit(6), "no point 6");
                      t.expect(g.base() == std::vector<Point>{0}, "base");
                      t.expect(g.strong_generators() == g.generators(), "strong generators");
                  });
                  t.with(symmetric_group(3), "symmetric_group gives a value", [&](const Group& s3) {
                      t.with(perm(3, {{0, 2}}), "perm gives a value", [&](const auto& value) {
                          const auto word = s3.word(value);
                          t.expect(word == std::vector<std::size_t>{1, 2}, "(0 1) then (0 1 2)");
                      });
                      t.expect_that(perm(4, {}), [&](const auto& value) { return !s3.word(value); }, "not in the group");
                      t.expect_that(s3.elements(), [&](const auto& value) { return value.size() == 6; }, "elements");
                      t.expect(s3.contains(s3.random_element(1)), "random");
                  });
                  t.expect_that(symmetric_group(9), [&](const auto& value) {
                      return value.elements() == std::unexpected(MathError::not_implemented);
                  }, "too large to list");
                  t.expect_that(perm(4, {}), [&](const auto& value) { return !Group::make(3, {value}); }, "wrong degree");
              })
        .test("structure",
              [](TestContext& t) {
                  t.with(zip_results(symmetric_group(4), symmetric_group(5), alternating_group(5)), "symmetric_group and alternating_group give values", [&](const auto& made) {
                      const auto& [s4, s5, a5] = made;
                      t.expect(order_is(s4.derived_subgroup(), 12), "S4' = A4");
                      t.expect(s4.derived_series().size() == 4, "S4 > A4 > V4 > 1");
                      t.expect(s4.is_solvable() && !s4.is_nilpotent() && !s4.is_abelian(), "S4");
                      t.expect(!s5.is_solvable(), "S5");
                      t.expect_that(dihedral_group(8), [&](const auto& value) { return value.is_nilpotent(); }, "a 2-group");
                      t.expect_that(dihedral_group(6), [&](const auto& value) { return !value.is_nilpotent(); }, "D6");
                      t.expect_that(dihedral_group(8), [&](const auto& value) { return value.lower_central_series().size() == 4; }, "class 3");
                      t.expect(factor_orders(s4) == std::vector<std::int64_t>{2, 2, 3, 2}, "S4");
                      t.expect(factor_orders(s5) == std::vector<std::int64_t>{60, 2}, "S5");
                      t.expect_that(cyclic_group(12), [&](const auto& value) { return factor_orders(value).size() == 3; }, "C12");
                      t.expect_that(s5.composition_factors(), [&](const auto& value) { return value.front().abelian == false; }, "A5");
                      t.expect_that(s5.composition_series(), [&](const auto& value) { return value.size() == 3; }, "1 < A5 < S5");
                      t.expect(a5.is_simple() == true && s4.is_simple() == false, "simple");
                      t.expect_that(cyclic_group(7), [&](const auto& value) { return value.is_simple() == true; }, "C7");
                      t.expect_that(cyclic_group(8), [&](const auto& value) { return value.is_simple() == false; }, "C8");
                      t.expect_that(symmetric_group(1), [&](const auto& value) { return value.is_simple() == false; }, "1");
                      t.expect_that(mathieu_group(11), [&](const auto& value) { return value.is_simple() == true; }, "M11");
                      t.expect_that(alternating_group(4), [&](const auto& value) { return s4.is_subgroup(value); }, "A4 in S4");
                      t.expect_that(alternating_group(4), [&](const auto& value) { return s4.is_normal(value) == true; }, "normal");
                      t.with(perm(4, {{0, 1}}).and_then([&](const auto& value) { return Group::make(4, {value}); }), "perm gives a value", [&](const Group& swap) {
                          t.expect(s4.is_normal(swap) == false, "not normal");
                          t.expect(!swap.is_normal(s4), "not a subgroup");
                          t.expect_that(perm(4, {{0, 1}, {2, 3}}), [&](const auto& value) { return order_is(s4.normal_closure({value}), 4); }, "V4");
                          t.expect(order_is(s4.commutator_subgroup(s4, s4), 12), "[S4, S4]");
                          t.expect(order_is(s4.centralizer(swap), 4), "centralizer");
                          t.expect(order_is(s4.normalizer(swap), 4), "normalizer");
                      });
                      t.expect(order_is(s4.center(), 1), "trivial centre");
                      t.expect_that(dihedral_group(6), [&](const auto& value) { return order_is(value.center(), 2); }, "centre of D6");
                      t.expect(order_is(s4.sylow_subgroup(2), 8), "Sylow 2");
                      t.expect(order_is(s4.sylow_subgroup(3), 3), "Sylow 3");
                      t.expect(order_is(s4.sylow_subgroup(5), 1), "Sylow 5");
                      t.expect_that(mathieu_group(12), [&](const auto& value) { return order_is(value.sylow_subgroup(2), 64); }, "M12");
                      t.expect(!s4.sylow_subgroup(4), "4 is not prime");
                  });
              })
        .test("classes_and_characters",
              [](TestContext& t) {
                  t.with(symmetric_group(6), "symmetric_group gives a value", [&](const auto& value) {
                      const auto classes = value.conjugacy_classes();
                      t.expect(classes && classes->size() == 11, "p(6) = 11");
                  });
                  t.with(symmetric_group(3), "symmetric_group gives a value", [&](const auto& value) {
                      const auto s3 = value.character_table();
                      t.expect(s3 && s3->characters ==
                                         std::vector<std::vector<Cyclotomic>>{
                                             {{1, 0}, {1, 0}, {1, 0}},
                                             {{1, 0}, {-1, 0}, {1, 0}},
                                             {{2, 0}, {0, 0}, {-1, 0}}},
                               "S3 (e = 6, the transpositions come first)");
                  });
                  t.with(alternating_group(5), "alternating_group gives a value", [&](const auto& value) {
                      const auto a5 = value.character_table();
                      t.expect(a5 && degrees(*a5) == std::vector<std::int64_t>{1, 3, 3, 4, 5}, "A5");
                      // The characters of degree 3 are (1 +- sqrt 5)/2 on the 5-cycles.
                      if (a5) {
                          const auto value = approximate(a5->characters.at(1).at(3), a5->exponent);
                          const double golden = std::numbers::phi;
                          t.expect(value && (std::abs(*value - golden) < 1e-12 ||
                                             std::abs(*value - (1.0 - golden)) < 1e-12),
                                   "golden ratio");
                      }
                  });
                  t.with(cyclic_group(4), "cyclic_group gives a value", [&](const auto& value) {
                      const auto c4 = value.character_table();
                      t.expect(c4 && c4->exponent == 4 && c4->characters.size() == 4, "C4");
                  });
                  t.with(quaternion_group(), "quaternion_group gives a value", [&](const auto& value) {
                      const auto q8 = value.character_table();
                      t.expect(q8 && degrees(*q8) == std::vector<std::int64_t>{1, 1, 1, 1, 2}, "Q8");
                  });
                  t.with(mathieu_group(11), "mathieu_group gives a value", [&](const auto& value) {
                      const auto m11 = value.character_table();
                      t.expect(m11 && degrees(*m11) == std::vector<std::int64_t>{1, 10, 10, 10, 11, 16,
                                                                                 16, 44, 45, 55},
                               "M11");
                  });
                  t.with(mathieu_group(12), "mathieu_group gives a value", [&](const auto& value) {
                      const auto m12 = value.character_table();
                      t.expect(m12 && degrees(*m12) ==
                                          std::vector<std::int64_t>{1, 11, 11, 16, 16, 45, 54, 55, 55,
                                                                    55, 66, 99, 120, 144, 176},
                               "M12");
                  });
                  t.expect_that(mathieu_group(22), [&](const auto& value) {
                      return value.character_table() == std::unexpected(MathError::not_implemented);
                  }, "too large");
                  t.expect_that(cyclic_group(101), [&](const auto& value) {
                      return value.character_table() == std::unexpected(MathError::not_implemented);
                  }, "too many classes");
                  t.expect(!approximate({1}, 0) && !approximate({1}, 5), "bad value");
              })
        .test("polya",
              [](TestContext& t) {
                  const std::vector<std::int64_t> necklaces{2, 3, 4, 6, 8, 14, 20, 36, 60, 108};
                  const std::vector<std::int64_t> bracelets{2, 3, 4, 6, 8, 13, 18, 30, 46, 78};
                  for (std::size_t n = 1; n <= necklaces.size(); ++n) {
                      t.expect_that(cyclic_group(n), [&](const auto& value) {
                          return value.count_colourings(2) == n64(necklaces.at(n - 1));
                      }, std::format("necklaces {}", n));
                  }
                  for (std::size_t n = 3; n <= bracelets.size(); ++n) {
                      t.expect_that(dihedral_group(n), [&](const auto& value) {
                          return value.count_colourings(2) == n64(bracelets.at(n - 1));
                      }, std::format("bracelets {}", n));
                  }
                  const std::vector<std::int64_t> graphs{2, 4, 11, 34, 156};
                  for (Point n = 2; n <= 6; ++n) {
                      t.expect_that(edge_group(n), [&](const auto& value) { return value.count_colourings(2) == n64(graphs.at(n - 2)); }, std::format("graphs {}", n));
                  }
                  t.expect_that(cube_faces(), [&](const auto& value) { return value.order() == n64(24); }, "cube rotations");
                  t.expect_that(cube_faces(), [&](const auto& value) { return value.count_colourings(2) == n64(10); }, "cube, 2 colours");
                  t.expect_that(cube_faces(), [&](const auto& value) { return value.count_colourings(3) == n64(57); }, "cube, 3 colours");
                  const std::array<std::size_t, 2> half{3, 3};
                  t.expect_that(cyclic_group(6), [&](const auto& value) { return value.count_colourings_with_content(half) == n64(4); }, "C6");
                  t.expect_that(dihedral_group(6), [&](const auto& value) { return value.count_colourings_with_content(half) == n64(3); }, "D6");
                  const std::array<std::size_t, 2> short_count{3, 2};
                  t.expect_that(cyclic_group(6), [&](const auto& value) { return !value.count_colourings_with_content(short_count); }, "sum");
                  t.with(cyclic_group(4), "cyclic_group gives a value", [&](const auto& value) {
                      const auto index = value.cycle_index();
                      t.expect(index && *index == std::vector<CycleTerm>{{{{1, 4}}, 1},
                                                                         {{{2, 2}}, 1},
                                                                         {{{4, 1}}, 2}},
                               "Z(C4)");
                  });
                  t.expect_that(cyclic_group(3), [&](const auto& value) { return value.count_colourings(1000001) == std::unexpected(MathError::overflow); }, "colours");
              })
        .run();
}
