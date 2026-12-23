// Fuzz tests for nimblecas.csp_compile.
// @author Olumuyiwa Oluwasanmi
//
// The reference solvers are compared with enumeration. The emitted text is not compiled here.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.csp;
import nimblecas.csp_compile;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::csp_compile;

namespace {

using Codes = std::vector<std::int64_t>;
using Values = std::vector<std::int64_t>;

constexpr auto kMin = std::numeric_limits<std::int64_t>::min();
constexpr auto kMax = std::numeric_limits<std::int64_t>::max();

auto item(const Values& v, std::size_t i) -> std::int64_t {
    return *std::next(v.begin(), static_cast<std::ptrdiff_t>(i));
}

// What a constraint means, without overflow.
auto means(const WireConstraint& c, const Values& values) -> bool {
    const auto big = [](std::int64_t v) { return BigInt::from_i64(v); };
    const auto difference = [&] {
        return big(values.front()).subtract(big(values.back()));
    };
    switch (c.kind) {
        case ConstraintKind::not_equal:
            return values.front() != values.back();
        case ConstraintKind::equal:
            return values.front() == values.back();
        case ConstraintKind::less_equal:
            return difference().add(big(c.params.front())) <= BigInt{};
        case ConstraintKind::abs_diff_ne:
            return difference().abs() != big(c.params.front());
        case ConstraintKind::all_different:
            return std::set<std::int64_t>(values.begin(), values.end()).size() == values.size();
        case ConstraintKind::linear_eq:
        case ConstraintKind::linear_le: {
            BigInt sum;
            auto coefficient = c.params.begin();
            for (const std::int64_t v : values) {
                sum = sum.add(big(*coefficient++).multiply(big(v)));
            }
            const BigInt rhs = big(c.params.back());
            return c.kind == ConstraintKind::linear_eq ? sum == rhs : sum <= rhs;
        }
        case ConstraintKind::table_allowed:
            for (std::span<const std::int64_t> rest{c.params}; rest.size() >= values.size();
                 rest = rest.subspan(values.size())) {
                if (std::ranges::equal(rest.first(values.size()), values)) {
                    return true;
                }
            }
            return false;
    }
    return false;
}

auto judged(const WireConstraint& c, const Values& assignment) -> bool {
    Values values;
    for (const std::size_t i : c.scope) {
        values.push_back(item(assignment, i));
    }
    return means(c, values);
}

// Every assignment, ascending.
auto product(const std::vector<Values>& domains) -> std::vector<Values> {
    std::vector<Values> out{{}};
    for (const Values& domain : domains) {
        std::vector<Values> next;
        for (const Values& prefix : out) {
            for (const std::int64_t v : domain) {
                Values longer = prefix;
                longer.push_back(v);
                next.push_back(std::move(longer));
            }
        }
        out = std::move(next);
    }
    return out;
}

auto solutions(const WireCsp& w) -> std::vector<Values> {
    std::vector<Values> out = product(w.domains);
    std::erase_if(out, [&](const Values& a) {
        return !std::ranges::all_of(w.constraints,
                                    [&](const WireConstraint& c) { return judged(c, a); });
    });
    return out;
}

constexpr std::array<ConstraintKind, 8> kKinds{
    ConstraintKind::not_equal,     ConstraintKind::equal,     ConstraintKind::less_equal,
    ConstraintKind::abs_diff_ne,   ConstraintKind::all_different,
    ConstraintKind::linear_eq,     ConstraintKind::linear_le, ConstraintKind::table_allowed};

// A well formed problem on up to 4 variables from a list of codes.
auto problem(const Codes& codes, std::size_t variables) -> WireCsp {
    WireCsp w;
    auto next = codes.begin();
    const auto take = [&](std::int64_t bound) {
        const std::int64_t code = next == codes.end() ? 1 : *next++;
        return code % bound;
    };
    for (std::size_t i = 0; i < variables; ++i) {
        Values domain;
        const std::int64_t mask = 1 + take(31);
        for (std::int64_t v = 0; v < 5; ++v) {
            if ((mask >> v) % 2 != 0) {
                domain.push_back(v - 2);
            }
        }
        w.domains.push_back(std::move(domain));
    }
    while (next != codes.end() && variables >= 2) {
        WireConstraint c;
        c.kind = kKinds.at(static_cast<std::size_t>(take(8)));
        const std::size_t arity =
            fixed_arity(c.kind).value_or(2 + static_cast<std::size_t>(take(2)));
        const auto start = static_cast<std::size_t>(take(4));
        for (std::size_t k = 0; k < std::min(arity, variables); ++k) {
            c.scope.push_back((start + k) % variables);
        }
        if (c.kind == ConstraintKind::less_equal || c.kind == ConstraintKind::abs_diff_ne) {
            c.params = {take(5) - 2};
        } else if (c.kind == ConstraintKind::linear_eq || c.kind == ConstraintKind::linear_le) {
            for (std::size_t k = 0; k <= c.scope.size(); ++k) {
                c.params.push_back(take(7) - 3);
            }
        } else if (c.kind == ConstraintKind::table_allowed) {
            for (std::size_t k = 0; k < c.scope.size() * 4; ++k) {
                c.params.push_back(take(5) - 2);
            }
        }
        w.constraints.push_back(std::move(c));
    }
    return w;
}

auto references(const Codes& codes, std::size_t variables, std::uint64_t seed) -> fuzz::Verdict {
    const WireCsp w = problem(codes, variables);
    const std::vector<Values> all = solutions(w);
    std::uint64_t space = 1;
    for (const Values& d : w.domains) {
        space *= d.size();
    }
    const auto size = search_space(w);
    const auto first = reference_exhaustive(w);
    if (!size || *size != space || !first || first->has_value() == all.empty() ||
        (!all.empty() && **first != all.front())) {
        return "exhaustive";
    }
    const auto local = reference_min_conflicts(w, 3, 40, 200, seed);
    if (!local || (*local && std::ranges::find(all, **local) == all.end())) {
        return "local search returned a non-solution";
    }
    for (const Values& a : product(w.domains)) {
        const auto count = conflict_count(w, a);
        const auto broken = static_cast<std::uint64_t>(
            std::ranges::count_if(w.constraints, [&](const WireConstraint& c) {
                Values values;
                for (const std::size_t i : c.scope) {
                    values.push_back(a.at(i));
                }
                return !means(c, values);
            }));
        if (!count || *count != broken) {
            return "conflict count";
        }
    }
    return fuzz::pass();
}

[[nodiscard]] auto identifier(std::string_view s) -> bool {
    const auto letter = [](char c) {
        return c == '_' || (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
    };
    return !s.empty() && letter(s.front()) && std::ranges::all_of(s, [&](char c) {
        return letter(c) || (c >= '0' && c <= '9');
    });
}

// emit succeeds exactly for usable options, and its text defines the entry point it names.
auto emission(const Codes& codes, std::size_t variables, std::int64_t target,
              std::int64_t strategy, const std::string& prefix) -> fuzz::Verdict {
    const WireCsp w = problem(codes, variables);
    EmitOptions opts;
    opts.target = static_cast<Target>(target);
    opts.strategy = static_cast<Strategy>(strategy);
    opts.name_prefix = prefix;
    const auto text = emit(w, opts);
    const bool usable = identifier(prefix);
    if (text.has_value() != usable) {
        return "accepted or refused wrongly";
    }
    const bool compilable = is_compilable_for(w, opts).has_value();
    if (compilable != (usable && opts.target != Target::triton)) {
        return "is_compilable_for";
    }
    return !text || text->contains(entry_point_name(opts) + "(") ? fuzz::pass()
                                                                 : fuzz::Verdict{"entry point"};
}

// Sizes beyond what can be carried out are refused at once.
auto too_much(std::uint64_t count) -> fuzz::Verdict {
    WireCsp wide;
    wide.domains.assign(30, Values{0, 1});
    const WireCsp one{{Values{0, 1}, Values{0, 1}}, {}};
    return !reference_exhaustive(wide) && !reference_min_conflicts(one, 2, count, 0, 1) &&
                   !reference_min_conflicts(one, count, 2, 0, 1)
               ? fuzz::pass()
               : fuzz::Verdict{"carried out"};
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 1'000'000), 0, 20);
    const auto variables = fuzz::mapped(fuzz::integers(1, 4), [](std::int64_t v) {
        return static_cast<std::size_t>(v);
    });
    const auto seed = fuzz::mapped(fuzz::integers(0, 1'000'000), [](std::int64_t v) {
        return static_cast<std::uint64_t>(v);
    });
    const auto prefixes = fuzz::one_of(std::vector<std::string>{
        "nc_csp", "a", "_b9", "", "9a", "a b", "a;b", "x\n", "v-1", "A_Z"});
    const auto options = [](std::int64_t target, std::int64_t strategy, std::uint64_t n) {
        EmitOptions opts;
        opts.target = static_cast<Target>(target);
        opts.strategy = static_cast<Strategy>(strategy);
        opts.shards = static_cast<std::size_t>(n);
        opts.walkers = static_cast<std::size_t>(n);
        opts.max_steps = n;
        return opts;
    };
    const auto counts = fuzz::one_of(std::vector<std::uint64_t>{
        0, 1, 7, 65536, 65537, std::numeric_limits<std::uint64_t>::max()});
    const auto targets = fuzz::integers(0, 2);
    const auto strategies = fuzz::integers(0, 1);

    return fuzz::Suite("fuzz: nimblecas.csp_compile", 150)
        .function("is_compilable_for",
                  [options](const Codes& c, std::int64_t t, std::int64_t s, std::uint64_t n) {
                      return is_compilable_for(problem(c, 3), options(t, s, n))
                          .transform([] { return true; });
                  },
                  codes, targets, strategies, counts)
        .function("search_space", [](const Codes& c) { return search_space(problem(c, 4)); },
                  codes)
        .function("emit",
                  [options](const Codes& c, std::int64_t t, std::int64_t s, std::uint64_t n) {
                      return emit(problem(c, 3), options(t, s, n));
                  },
                  codes, targets, strategies, counts)
        .function("entry_point_name",
                  [options](std::int64_t t, std::int64_t s) {
                      return entry_point_name(options(t, s, 1));
                  },
                  targets, strategies)
        .function("reference_exhaustive",
                  [](const Codes& c) { return reference_exhaustive(problem(c, 3)); }, codes)
        .function("reference_min_conflicts",
                  [](const Codes& c, std::uint64_t n) {
                      return reference_min_conflicts(problem(c, 3), 2,
                                                     std::min<std::uint64_t>(n, 30), 100, 5);
                  },
                  codes, counts)
        .function("conflict_count",
                  [](const Codes& c, const Values& a) {
                      return conflict_count(problem(c, 3), a);
                  },
                  codes, fuzz::vectors_of(fuzz::integers(-2, 2), 2, 4))
        .law("references", references, codes, variables, seed)
        .law("emission", emission, codes, variables, targets, strategies, prefixes)
        .law("too_much", too_much,
             fuzz::one_of(std::vector<std::uint64_t>{
                 kMaxReferenceSteps + 1, std::uint64_t{1} << 62U,
                 std::numeric_limits<std::uint64_t>::max()}))
        .run();
}
