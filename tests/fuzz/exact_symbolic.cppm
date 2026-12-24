// Expressions for fuzz tests.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.fuzz_exact.symbolic;

import std;
import nimblecas.fuzz;
import nimblecas.symbolic;

export namespace nimblecas::fuzz {

// Expression trees in x and y with the elementary functions, at most `depth` deep.
[[nodiscard]] auto expressions(int depth) -> Domain<Expr>;

template <>
struct Arbitrary<Expr> {
    static auto make() -> Domain<Expr> { return expressions(3); }
};

}  // namespace nimblecas::fuzz
