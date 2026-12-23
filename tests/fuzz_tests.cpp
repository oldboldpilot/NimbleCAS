// Tests for nimblecas.fuzz: the fuzzer must catch planted defects, or a green run means nothing.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The report of a fuzz suite; empty when it passes.
auto run(const fuzz::Suite& suite) -> std::string {
    std::string report;
    for (const auto& failure : suite.failures()) {
        report += failure + "\n";
    }
    return report;
}

auto honest_sqrt(double x) -> Result<double> {
    return x >= 0.0 && std::isfinite(x) ? Result<double>{std::sqrt(x)}
                                        : make_error<double>(MathError::domain_error);
}
auto leaks_nan(double x) -> Result<double> { return std::sqrt(x); }
auto wrong_at_integers(double x) -> Result<double> {
    return x == std::floor(x) && x > 5.0 ? 2.0 * x : x;
}
auto throws(int n) -> Result<double> {
    return std::vector<double>{1.0, 2.0}.at(static_cast<std::size_t>(n));
}
auto always_refuses(double) -> Result<double> {
    return make_error<double>(MathError::not_implemented);
}
struct Pair {
    double first;
    double second;
};
auto hides_infinity(double x) -> Result<Pair> { return Pair{1.0, 1.0 / x}; }

auto accepts_an_honest_function(TestContext& t) -> void {
    const auto r = run(fuzz::Suite("s").function("honest_sqrt", honest_sqrt));
    t.expect(r.empty(), r);
}

auto catches_planted_defects(TestContext& t) -> void {
    const auto caught = [&](const fuzz::Suite& suite, std::string_view reason) {
        const auto r = run(suite);
        t.expect(r.contains(reason), std::format("{}: {}", reason, r));
    };
    caught(fuzz::Suite("s").function("leaks_nan", leaks_nan), "non-finite value as a success");
    caught(fuzz::Suite("s").function(
               "checked", [](double) { return fuzz::Verdict{"differs from the reference"}; },
               fuzz::any_real()),
           "differs from the reference");
    caught(fuzz::Suite("s").function("hides_infinity", hides_infinity), "non-finite");
    caught(fuzz::Suite("s").function("throws", throws), "threw");
    // A domain whose drawing throws is reported with the seed, not left to end the program.
    const auto no_argument = fuzz::mapped(fuzz::integers(0, 3), [](std::int64_t) {
        const std::expected<double, int> none = std::unexpected(1);
        return none.value();
    });
    caught(fuzz::Suite("s").function("honest_sqrt", honest_sqrt, no_argument), "[seed");
    caught(fuzz::Suite("s").function("always_refuses", always_refuses), "reached a value");
    int calls = 0;
    caught(fuzz::Suite("s").function("drifts", [&calls](double) -> Result<double> {
        return static_cast<double>(++calls);
    }, fuzz::reals(0.0, 1.0)), "second call gave a different value");
}

// A law that generic arguments would almost never break: the structured domain must find it,
// and the shrinker must reduce it to the smallest counterexample.
auto finds_and_shrinks(TestContext& t) -> void {
    const auto r = run(fuzz::Suite("s").law("identity", [](double x) {
        return fuzz::agree(wrong_at_integers(x), Result<double>{x}, 1e-12);
    }, fuzz::reals(0.0, 100.0)));
    t.expect(r.contains("identity(6.0)"), r);
    const auto v = run(fuzz::Suite("s").law("short", [](const std::vector<double>& values) {
        return values.size() < 3 ? fuzz::pass() : fuzz::Verdict{"too long"};
    }, fuzz::vectors_of(fuzz::reals(-5.0, 5.0), 0, 10)));
    t.expect(v.contains("short({0.0, 0.0, 0.0})"), v);
    // The largest number, rounded up to fewer digits, is out of range: the shrinker must not throw.
    const auto large = run(fuzz::Suite("s").law("large", [](double x) { return x > 1.79e308 ? fuzz::Verdict{"large"} : fuzz::pass(); },
                                                fuzz::one_of(std::vector{std::numeric_limits<double>::max()})));
    t.expect(large.contains("large("), large);
}

auto is_reproducible(TestContext& t) -> void {
    const auto once = [] {
        return run(fuzz::Suite("s").function("leaks_nan", leaks_nan));
    };
    t.expect_eq(once(), once(), "the same seed gives the same report");
}

auto a_skipped_law_is_not_a_pass(TestContext& t) -> void {
    const auto r = run(fuzz::Suite("s").law("vacuous", [](double) { return fuzz::skip(); },
                                            fuzz::reals(0.0, 1.0)));
    t.expect(!r.empty(), "a law that skips every case fails");
}

auto domains_stay_inside(TestContext& t) -> void {
    fuzz::Source source(7);
    const auto real = fuzz::reals(-3.0, 8.0);
    const auto size = fuzz::magnitudes(-4.0, 3.0);
    const auto whole = fuzz::integers(-2, 5);
    const auto extreme = fuzz::integers(std::numeric_limits<std::int64_t>::min(),
                                        std::numeric_limits<std::int64_t>::max());
    std::size_t integral = 0;
    bool inside = true;
    std::set<std::int64_t> seen;
    for (int i = 0; i < 5000; ++i) {
        const double x = real.draw(source);
        const double m = size.draw(source);
        const auto n = whole.draw(source);
        (void)extreme.draw(source);
        inside = inside && x >= -3.0 && x <= 8.0 && m >= 0.99e-4 && m <= 1.01e3 && n >= -2 && n <= 5;
        integral += x == std::floor(x) ? 1U : 0U;
        seen.insert(n);
    }
    t.expect(inside, "every draw is in range");
    t.expect(integral > 500, "integers are drawn often");
    t.expect_eq(seen.size(), std::size_t{8}, "every small integer is reached");
}

auto prints_source_literals(TestContext& t) -> void {
    t.expect_eq(fuzz::show_real(2.0), std::string{"2.0"}, "2.0");
    t.expect_eq(fuzz::show_real(0.1), std::string{"0.1"}, "0.1");
    t.expect_eq(fuzz::show_string("a\"\n"), std::string{"\"a\\\"\\012\""}, "escapes");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.fuzz")
        .test("accepts_an_honest_function", accepts_an_honest_function)
        .test("catches_planted_defects", catches_planted_defects)
        .test("finds_and_shrinks", finds_and_shrinks)
        .test("is_reproducible", is_reproducible)
        .test("a_skipped_law_is_not_a_pass", a_skipped_law_is_not_a_pass)
        .test("domains_stay_inside", domains_stay_inside)
        .test("prints_source_literals", prints_source_literals)
        .run();
}
