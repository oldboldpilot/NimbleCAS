// NimbleCAS internal test framework.
// @author Olumuyiwa Oluwasanmi
//
// Code Policy Rule 39 forbids external test frameworks (GTest/Catch2). This module
// provides a minimal, fluent test runner: a TestSuite collects named cases, each of
// which receives a TestContext to record expectations. run() reports a summary and
// returns a process exit code (0 = all passed) for ctest integration.

export module nimblecas.testing;

import std;

export namespace nimblecas::testing {

// Accumulates the outcome of the expectations made inside a single test case.
class TestContext {
public:
    auto expect(bool condition, std::string_view what) -> TestContext& {
        ++checks_;
        if (!condition) {
            failures_.emplace_back(what);
        }
        return *this;
    }

    template <typename A, typename B>
    auto expect_eq(const A& actual, const B& expected, std::string_view what) -> TestContext& {
        return expect(actual == expected, what);
    }

    template <typename A, typename B>
    auto expect_ne(const A& lhs, const B& rhs, std::string_view what) -> TestContext& {
        return expect(!(lhs == rhs), what);
    }

    // The railway for a std::expected: `use(value)` runs when there is a value, and a missing one is
    // the failure `what`. So no test reads a value or an error that is not there.
    template <typename Expected, typename Use>
    auto with(const Expected& result, std::string_view what, const Use& use) -> TestContext& {
        expect(result.has_value(), what);
        std::ignore = result.transform([&](const auto& value) {
            use(value);
            return true;
        });
        return *this;
    }

    // The result holds a value that `holds` accepts.
    template <typename Expected, typename Predicate>
    auto expect_that(const Expected& result, const Predicate& holds, std::string_view what) -> TestContext& {
        return expect(result.transform([&](const auto& value) { return static_cast<bool>(holds(value)); }).value_or(false), what);
    }

    // The result holds this error.
    template <typename Expected, typename Error>
    auto expect_error(const Expected& result, const Error& error, std::string_view what) -> TestContext& {
        return expect(result == std::unexpected(error), what);
    }

    [[nodiscard]] auto ok() const noexcept -> bool { return failures_.empty(); }
    [[nodiscard]] auto checks() const noexcept -> std::size_t { return checks_; }
    [[nodiscard]] auto failures() const noexcept -> std::span<const std::string> {
        return failures_;
    }

private:
    std::size_t checks_{};
    std::vector<std::string> failures_;
};

// Collects and runs a group of test cases with a fluent registration API.
class TestSuite {
public:
    using TestFn = std::function<void(TestContext&)>;

    explicit TestSuite(std::string name) : name_(std::move(name)) {}

    auto test(std::string name, TestFn fn) -> TestSuite& {
        cases_.emplace_back(std::move(name), std::move(fn));
        return *this;
    }

    // Runs every case, prints a per-case and overall summary, and returns an exit
    // code (0 = all passed) suitable for returning from main(). The summary goes to `out`.
    [[nodiscard]] auto run(std::ostream& out = std::cout) const -> int {
        std::size_t passed = 0;
        std::size_t failed = 0;
        for (const auto& [case_name, fn] : cases_) {
            // The name goes out, and is FLUSHED, before the case runs.
            //
            // A case that crashes the process — a stack overflow is the realistic one — takes
            // the buffered output with it, so a suite that dies leaves no trace of which case
            // did it. Announcing the case first turns "the suite crashed" into "the suite
            // crashed in THIS case", which is the difference between a five-minute fix and an
            // afternoon of bisecting.
            std::print(out, "  [ .. ] {}\r", case_name);
            out.flush();
            TestContext ctx;
            // A case that throws (value() of an expected that holds an error does) is a
            // failed case, not the end of the program and its remaining cases.
            try {
                fn(ctx);
            } catch (const std::exception& e) {
                ctx.expect(false, std::format("threw {}", e.what()));
            } catch (...) {
                ctx.expect(false, "threw a non-standard exception");
            }
            if (ctx.ok()) {
                ++passed;
                std::println(out, "  [PASS] {} ({} checks)", case_name, ctx.checks());
            } else {
                ++failed;
                std::println(out, "  [FAIL] {}", case_name);
                for (std::string_view failure : ctx.failures()) {
                    std::println(out, "         - {}", failure);
                }
            }
        }
        std::println(out, "{}: {} passed, {} failed", name_, passed, failed);
        out.flush();
        return failed == 0 ? 0 : 1;
    }

private:
    std::string name_;
    std::vector<std::pair<std::string, TestFn>> cases_;
};

}  // namespace nimblecas::testing
