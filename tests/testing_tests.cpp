// Tests for nimblecas.testing: a case that throws is reported and the run goes on.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.testing;

using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

struct Report {
    int code;
    std::string text;
};

// Runs a suite with its output kept instead of printed, so that the failures meant to happen
// here do not read as failures of this program.
[[nodiscard]] auto run_quietly(const TestSuite& suite) -> Report {
    std::ostringstream kept;
    const int code = suite.run(kept);
    return {code, kept.str()};
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.testing")
        .test("a throwing case fails and the next one runs",
              [](TestContext& t) {
                  bool after = false;
                  TestSuite inner("inner");
                  inner
                      .test("reads an empty expected",
                            [](TestContext& c) {
                                const std::expected<int, int> none = std::unexpected(1);
                                c.expect(none.value() == 0, "not reached");
                            })
                      .test("throws a number", [](TestContext&) { throw 7; })
                      .test("comes after", [&after](TestContext& c) {
                          after = true;
                          c.expect(true, "runs");
                      });
                  const Report r = run_quietly(inner);
                  t.expect(after, "the case after them ran");
                  t.expect_eq(r.code, 1, "the program still reports failure");
                  t.expect(r.text.contains("[FAIL] reads an empty expected"), r.text);
                  t.expect(r.text.contains("- threw "), "what was thrown is said");
                  t.expect(r.text.contains("threw a non-standard exception"), r.text);
                  t.expect(r.text.contains("inner: 1 passed, 2 failed"), r.text);
              })
        .run();
}
