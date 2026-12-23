// Tests for nimblecas.ztransform: symbolic unilateral Z-transform & rational inverse.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.ztransform;
import nimblecas.testing;

using nimblecas::Expr;
using nimblecas::MathError;
using nimblecas::inverse_ztransform;
using nimblecas::simplify;
using nimblecas::z_transform;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

auto main() -> int {
    const Expr n = Expr::symbol("n");
    const Expr z = Expr::symbol("z");

    return TestSuite("nimblecas.ztransform")
        .test("elementary_forward_z_transforms",
              [&](TestContext& t) {
                  // Z{1} = z / (z - 1)
                  auto z1 = z_transform(Expr::integer(1), "n", "z");
                  auto exp1 = simplify(Expr::product({z, Expr::power(Expr::sum({z, Expr::integer(-1)}), Expr::integer(-1))}));
                  t.expect(z1.has_value() && exp1.has_value() && z1->is_equivalent_to(*exp1), "Z{1} == z/(z-1)");

                  // Z{2^n} = z / (z - 2)
                  auto z2 = z_transform(Expr::power(Expr::integer(2), n), "n", "z");
                  auto exp2 = simplify(Expr::product({z, Expr::power(Expr::sum({z, Expr::integer(-2)}), Expr::integer(-1))}));
                  t.expect(z2.has_value() && exp2.has_value() && z2->is_equivalent_to(*exp2), "Z{2^n} == z/(z-2)");

                  // Z{n} = z / (z - 1)^2
                  auto zn = z_transform(n, "n", "z");
                  auto expn = simplify(Expr::product({z, Expr::power(Expr::sum({z, Expr::integer(-1)}), Expr::integer(-2))}));
                  t.expect(zn.has_value() && expn.has_value() && zn->is_equivalent_to(*expn), "Z{n} == z/(z-1)^2");

                  // Z{delta(n - 3)} = z^(-3)
                  auto zd = z_transform(Expr::apply("dirac", {Expr::sum({n, Expr::integer(-3)})}), "n", "z");
                  auto expd = simplify(Expr::power(z, Expr::integer(-3)));
                  t.expect(zd.has_value() && expd.has_value() && zd->is_equivalent_to(*expd), "Z{delta(n-3)} == z^(-3)");
              })
        .test("exact_rational_inverse_z_transform",
              [&](TestContext& t) {
                  // Z^{-1}{ z / (z - 3) } == 3^n
                  auto f3 = Expr::product({z, Expr::power(Expr::sum({z, Expr::integer(-3)}), Expr::integer(-1))});
                  auto inv3 = inverse_ztransform(f3, "z", "n");
                  auto exp3 = simplify(Expr::power(Expr::integer(3), n));
                  t.expect(inv3.has_value() && exp3.has_value() && inv3->is_equivalent_to(*exp3),
                           "Z^-1{z/(z-3)} == 3^n");

                  // Z^{-1}{ z / (z - 1)^2 } == n
                  auto fn = Expr::product({z, Expr::power(Expr::sum({z, Expr::integer(-1)}), Expr::integer(-2))});
                  auto invn = inverse_ztransform(fn, "z", "n");
                  t.expect(invn.has_value() && invn->is_equivalent_to(n),
                           "Z^-1{z/(z-1)^2} == n");

                  // Z^{-1}{ 5 } == 5 * delta(n)
                  auto inv5 = inverse_ztransform(Expr::integer(5), "z", "n");
                  auto exp5 = simplify(Expr::product({Expr::integer(5), Expr::apply("dirac", {n})}));
                  t.expect(inv5.has_value() && exp5.has_value() && inv5->is_equivalent_to(*exp5),
                           "Z^-1{5} == 5*delta(n)");

                  // Improper rational z -> not_implemented
                  auto imp = inverse_ztransform(z, "z", "n");
                  t.expect(!imp.has_value() && imp == std::unexpected(MathError::not_implemented),
                           "improper z -> not_implemented");
              })
        .test("huge_powers_and_shifts_are_refused",
              [](TestContext& t) {
                  const Expr z = Expr::symbol("z");
                  const Expr n = Expr::symbol("n");
                  const auto refused = std::unexpected(MathError::not_implemented);
                  t.expect(inverse_ztransform(
                               Expr::power(Expr::sum({z, Expr::integer(1)}),
                                           Expr::integer(100'000'000)),
                               "z", "n") == refused,
                           "(z + 1)^100000000 is not expanded");
                  const Expr shifted = Expr::sum(
                      {n, Expr::integer(std::numeric_limits<std::int64_t>::min()),
                       Expr::integer(-1)});
                  t.expect(z_transform(Expr::apply("heaviside", {shifted}), "n", "z") == refused,
                           "a shift beyond 64 bits");
              })
        .run();
}
