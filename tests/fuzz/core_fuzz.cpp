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
// Checked arithmetic, to compare the operators with a chain of the member functions.
struct Checked {
    std::int64_t v{0};
    [[nodiscard]] static auto make(std::int64_t x) -> Result<Checked> {
        return x > 40 || x < -40 ? make_error<Checked>(MathError::overflow) : Result<Checked>{Checked{x}};
    }
    [[nodiscard]] auto add(const Checked& o) const -> Result<Checked> { return make(v + o.v); }
    [[nodiscard]] auto subtract(const Checked& o) const -> Result<Checked> { return make(v - o.v); }
    [[nodiscard]] auto multiply(const Checked& o) const -> Result<Checked> { return make(v * o.v); }
    [[nodiscard]] auto divide(const Checked& o) const -> Result<Checked> {
        return o.v == 0 ? make_error<Checked>(MathError::division_by_zero) : make(v / o.v);
    }
    [[nodiscard]] auto negate() const -> Result<Checked> { return v == 40 ? make_error<Checked>(MathError::inexact) : make(-v); }
    auto operator==(const Checked&) const -> bool = default;
};

auto for_each_law(const std::vector<std::int64_t>& xs) -> fuzz::Verdict {
    std::vector<std::int64_t> seen;
    const auto done = try_for_each(xs, [&](std::int64_t x) { return step(x).transform([&](std::int64_t half) { seen.push_back(half); }); });
    const auto each = try_transform(xs, step);
    const auto before = std::ranges::find_if(xs, [](std::int64_t x) { return x % 5 == 0; }) - xs.begin();
    return holds(done == each.transform([](const auto&) {}) && std::ranges::equal(seen, xs | std::views::take(before), {}, {}, [](std::int64_t x) { return x / 2; }),
                 "try_transform without the values");
}
auto find_law(const std::vector<std::int64_t>& xs, std::int64_t bound) -> fuzz::Verdict {
    std::size_t calls = 0;
    const auto found = try_find_first(xs, [&](std::int64_t x) {
        ++calls;
        return step(x).transform([&](std::int64_t half) { return half > bound ? std::optional{half} : std::nullopt; });
    });
    const auto decides = std::ranges::find_if(xs, [&](std::int64_t x) { return x % 5 == 0 || x / 2 > bound; });
    if (decides == xs.end()) {
        return holds(found == Result<std::optional<std::int64_t>>{std::nullopt} && calls == xs.size(), "nothing found");
    }
    const auto expected = step(*decides).transform([](std::int64_t half) { return std::optional{half}; });
    return holds(found == expected && std::cmp_equal(calls, decides - xs.begin() + 1), "the element that decides");
}
auto while_law(std::int64_t start, std::int64_t most) -> fuzz::Verdict {
    using State = std::pair<std::int64_t, std::int64_t>;
    const auto end = try_while(State{start, 0}, [&](const State& s) { return s.second < most; }, [](State s) {
        return step(s.first).transform([&](std::int64_t half) { return State{half, s.second + 1}; });
    });
    const auto folded = try_fold(std::views::iota(std::int64_t{0}, most), start, [](std::int64_t x, std::int64_t) { return step(x); });
    return holds(end.transform([](const State& s) { return s.first; }) == folded, "the fold over the steps");
}
auto repeat_law(const std::vector<std::int64_t>& xs) -> fuzz::Verdict {
    std::vector<std::int64_t> seen;
    auto left = xs.begin();
    const auto end = try_repeat([&] { return left != xs.end(); }, [&] { return step(*left++).transform([&](std::int64_t half) { seen.push_back(half); }); });
    std::vector<std::int64_t> expected;
    const auto each = try_for_each(xs, [&](std::int64_t x) { return step(x).transform([&](std::int64_t half) { expected.push_back(half); }); });
    return holds(end == each && seen == expected, "a step for each element up to the first error");
}
auto tuple_law(std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    const auto combine = [](std::int64_t x, std::int64_t y) { return step(x / 2 - 2 * (y / 4)); };
    const auto joined = zip_results(step(a), step(b)).and_then(unpacked(combine));
    const auto chained = step(a).and_then([&](std::int64_t x) { return step(b).and_then([&](std::int64_t y) { return combine(x, y); }); });
    std::int64_t kept = 7;
    const auto stored = joined.transform(assign_to(kept));
    return holds(joined == chained && stored.has_value() == joined.has_value() && kept == joined.value_or(7), "the nested chain");
}
auto arithmetic_law(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d) -> fuzz::Verdict {
    const Checked p{a};
    const Checked q{b};
    const Checked r{c};
    const Checked s{d};
    // Each operator with a result on both sides, on the left and on the right.
    const auto same = [&](const auto& combine, const auto& member) {
        const auto left = p.add(q);
        const auto right = r.multiply(s);
        const auto on = [&](const Checked& x) { return [&, x](const Checked& y) { return member(x, y); }; };
        return combine(left, right) == left.and_then([&](const Checked& x) { return right.and_then(on(x)); }) &&
               combine(left, s) == left.and_then([&](const Checked& x) { return member(x, s); }) && combine(p, right) == right.and_then(on(p));
    };
    return holds(same(std::plus{}, [](const Checked& x, const Checked& y) { return x.add(y); }) &&
                     same(std::minus{}, [](const Checked& x, const Checked& y) { return x.subtract(y); }) &&
                     same(std::multiplies{}, [](const Checked& x, const Checked& y) { return x.multiply(y); }) &&
                     same(std::divides{}, [](const Checked& x, const Checked& y) { return x.divide(y); }) &&
                     -p.add(q) == p.add(q).and_then([](const Checked& x) { return x.negate(); }),
                 "the chain of member functions");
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
        .function("try_for_each", for_each_law, list)
        .function("try_find_first", find_law, list, integers(-30, 40))
        .function("try_while", while_law, any, integers(0, 9))
        .function("try_repeat", repeat_law, list)
        .function("unpacked", tuple_law, any, any)
        .function("assign_to", tuple_law, any, any)
        .function("arithmetic on the railway", arithmetic_law, integers(-9, 9), integers(-40, 40), integers(-9, 9), integers(-9, 9))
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
