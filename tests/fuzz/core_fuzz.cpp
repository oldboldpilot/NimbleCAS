// Fuzz tests for nimblecas.core: laws of the error helpers, CowPtr, variant access and number parsing.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;

namespace fuzz = nimblecas::fuzz;
using namespace nimblecas;

namespace {

auto holds(bool ok, std::string_view what) -> fuzz::Verdict {
    return ok ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

constexpr std::array kErrors{MathError::division_by_zero, MathError::undefined_value, MathError::overflow,
                             MathError::domain_error,     MathError::syntax_error,    MathError::not_implemented,
                             MathError::gpu_error,        MathError::inexact,         MathError::not_converged,
                             MathError::distributed_error};

auto error_of(std::int64_t x) -> MathError {
    return kErrors.at(static_cast<std::size_t>(x < 0 ? -(x + 1) : x) % kErrors.size());
}
// Fails for the multiples of 5, with an error that names the element.
auto step(std::int64_t x) -> Result<std::int64_t> {
    return x % 5 == 0 ? make_error<std::int64_t>(error_of(x / 5)) : Result<std::int64_t>{x / 2};
}

auto errors(std::int64_t x) -> fuzz::Verdict {
    const MathError e = error_of(x);
    const auto r = make_error<std::string>(e);
    const auto same_text = std::ranges::count(kErrors, to_string_view(e), to_string_view);
    return holds(!r && r.error() == e && same_text == 1 && to_string_view(e) != "unknown error", "an error keeps its name");
}
auto transform_law(const std::vector<std::int64_t>& xs) -> fuzz::Verdict {
    std::size_t calls = 0;
    const auto all = try_transform(xs, [&](std::int64_t x) {
        ++calls;
        return step(x);
    });
    const auto bad = std::ranges::find_if(xs, [](std::int64_t x) { return x % 5 == 0; });
    if (bad != xs.end()) {
        return holds(!all && all.error() == error_of(*bad / 5) && std::cmp_equal(calls, bad - xs.begin() + 1), "stops at the first error");
    }
    return holds(all && calls == xs.size() && std::ranges::equal(*all, xs, {}, {}, [](std::int64_t x) { return x / 2; }), "every value in order");
}
auto fold_law(const std::vector<std::int64_t>& xs, std::int64_t start) -> fuzz::Verdict {
    const auto joined = try_fold(xs, std::to_string(start), [](std::string text, std::int64_t x) {
        return step(x).transform([&](std::int64_t half) { return std::move(text) + "," + std::to_string(half); });
    });
    const auto each = try_transform(xs, step);
    if (!each) {
        return holds(!joined && joined.error() == each.error(), "the same error as try_transform");
    }
    std::string expected = std::to_string(start);
    for (const std::int64_t half : *each) {
        expected += "," + std::to_string(half);
    }
    return holds(joined && *joined == expected, "a left fold");
}
auto zip_law(std::int64_t a, std::int64_t b, std::int64_t c) -> fuzz::Verdict {
    const auto zipped = zip_results(step(a), step(b).transform([](std::int64_t x) { return std::to_string(x); }), step(c));
    const auto chained = step(a).and_then([&](std::int64_t x) {
        return step(b).and_then([&](std::int64_t y) {
            return step(c).transform([&](std::int64_t z) { return std::tuple{x, std::to_string(y), z}; });
        });
    });
    return holds(zipped == chained, "the nested chain");
}
auto variants(std::int64_t x, bool number) -> fuzz::Verdict {
    const std::variant<std::int64_t, std::string> v =
        number ? std::variant<std::int64_t, std::string>{x} : std::variant<std::int64_t, std::string>{std::to_string(x)};
    const auto copy = as<std::int64_t>(v);
    const auto ref = get_ref<std::int64_t>(v);
    const auto text = get_ref<std::string>(v);
    return holds(copy.has_value() == number && ref.has_value() == number && text.has_value() != number &&
                     (!number || (**copy == x && ref->get() == x)) && (number || text->get() == std::to_string(x)),
                 "exactly the alternative that is held");
}
auto cow(const std::vector<std::int64_t>& xs, std::int64_t added) -> fuzz::Verdict {
    const auto original = CowPtr<std::vector<std::int64_t>>::make(xs);
    auto copy = original;
    const bool shared = original.use_count() == 2 && std::ranges::equal(copy.read(), xs);
    copy.write().push_back(added);
    return holds(shared && original.read() == xs && copy.read().size() == xs.size() + 1 && copy.read().back() == added &&
                     original.use_count() == 1 && copy.use_count() == 1,
                 "a write is not seen by the other handle");
}
auto numbers(std::int64_t x, double y, std::int64_t base) -> fuzz::Verdict {
    const std::string decimal = std::format("{}z", x);
    std::int64_t back = 0;
    const ParsedNumber whole = parse_number(decimal, back);
    double real = 0.0;
    const std::string shortest = std::format("{}", y);
    const ParsedNumber fraction = parse_number(shortest, real);
    const std::string digits = base == 2 ? std::format("{:b}", x) : base == 8 ? std::format("{:o}", x) : std::format("{:x}", x);
    std::int64_t other = 0;
    const ParsedNumber in_base = parse_number(digits, other, static_cast<int>(base));
    const ParsedNumber nothing = parse_number("z", other, 10);
    return holds(whole.ec == std::errc{} && whole.length + 1 == decimal.size() && back == x && fraction.ec == std::errc{} &&
                     fraction.length == shortest.size() && real == y && in_base.ec == std::errc{} && other == x &&
                     nothing.ec == std::errc::invalid_argument,
                 "text and back");
}
auto environment(std::uint64_t name) -> fuzz::Verdict {
    return holds(!environment_variable(std::format("NIMBLECAS_NOT_SET_{}", name)) && environment_variable("PATH"), "set and not set");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto any = fuzz::Arbitrary<std::int64_t>::make();
    const auto list = fuzz::vectors_of(integers(-60, 60), 0, 12);
    return fuzz::Suite("fuzz: nimblecas.core", 400)
        .function("make_error", errors, any)
        .function("to_string_view", errors, any)
        .function("try_transform", transform_law, list)
        .function("try_fold", fold_law, list, any)
        .function("zip_results", zip_law, any, any, any)
        .function("as", variants, any, fuzz::Arbitrary<bool>::make())
        .function("get_ref", variants, any, fuzz::Arbitrary<bool>::make())
        .function("CowPtr::make", cow, list, any)
        .function("CowPtr::read", cow, list, any)
        .function("CowPtr::write", cow, list, any)
        .function("CowPtr::use_count", cow, list, any)
        .function("parse_number", numbers, any, fuzz::reals(-1e300, 1e300), fuzz::one_of(std::vector<std::int64_t>{2, 8, 16}))
        .function("environment_variable", environment, fuzz::Arbitrary<std::uint64_t>::make())
        .run();
}
