// Tests for the nimblecas.special completions of backlog BL-002b.
// @author Olumuyiwa Oluwasanmi
//
// Expected values are independent: computed with mpmath 1.3.0 / scipy 1.16.3 at
// 30-digit working precision and rounded, never copied from this implementation.

import std;
import nimblecas.core;
import nimblecas.special;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

auto main() -> int {
    return TestSuite("nimblecas.special (BL-002b)").run();
}
