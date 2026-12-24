// Comparison of expressions by their values, for the tests of symbolic modules: a result may be
// written in many ways, and equal values at several points are what the tests ask for.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.expr_points;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.testing;

export namespace nimblecas::testing {

// The names of the symbols of e.
auto symbols_of(const Expr& e, std::set<std::string>& out) -> void;

// Equal values at `points` points, where each symbol of either has a value in (0.2, 0.2 + spread) that
// depends on its name's place only. Both must have a value at each point.
[[nodiscard]] auto same_values(const Expr& a, const Expr& b, double spread = 1.0, double tolerance = 1e-8, int points = 4) -> bool;
[[nodiscard]] auto same_values(const Result<Expr>& a, const Expr& b, double spread = 1.0, double tolerance = 1e-8) -> bool;

// The result, compared with an expression in the syntax of the reader.
auto expect_values(TestContext& t, const Result<Expr>& got, std::string_view want, std::string_view what, double spread = 1.0) -> void;

}  // namespace nimblecas::testing
