// Fuzz tests for nimblecas.csp (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every solver is compared with a loop over the whole product of the domains, the constraints
// being judged here over the big integers.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.csp;
import nimblecas.fuzz;

using namespace nimblecas;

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

auto solvers(const Codes& codes, std::size_t variables, std::uint64_t limit) -> fuzz::Verdict {
    const WireCsp w = problem(codes, variables);
    const auto csp = as_csp(w);
    if (!validate(w) || !csp || w.num_vars() != variables) {
        return "a well formed problem refused";
    }
    const std::vector<Values> all = solutions(w);
    const auto first = [&](const Result<std::optional<Values>>& got) {
        return got && got->has_value() == !all.empty() && (all.empty() || **got == all.front());
    };
    if (!first(backtracking_search(*csp))) {
        return "backtracking_search";
    }
    if (!first(backtracking_search_fc(*csp))) {
        return "backtracking_search_fc";
    }
    if (!first(parallel_search(*csp))) {
        return "parallel_search";
    }
    const auto count = solution_count(*csp, limit);
    const std::uint64_t want = limit == 0 ? all.size() : std::min<std::uint64_t>(limit, all.size());
    if (!count || *count != want) {
        return "solution_count";
    }
    // AC-3 keeps every solution, and each value left has a partner under each constraint.
    const auto pruned = ac3(*csp);
    if (!pruned) {
        return "ac3";
    }
    if (!pruned->has_value()) {
        return all.empty() ? fuzz::pass() : fuzz::Verdict{"ac3 lost every solution"};
    }
    const std::vector<Values>& domains = **pruned;
    for (const Values& s : all) {
        std::size_t i = 0;
        for (const std::int64_t v : s) {
            if (!std::ranges::contains(*std::next(domains.begin(),
                                                  static_cast<std::ptrdiff_t>(i++)),
                                       v)) {
                return "ac3 removed a value of a solution";
            }
        }
    }
    for (const BinaryConstraint& c : csp->binary) {
        const Values& dx = *std::next(domains.begin(), static_cast<std::ptrdiff_t>(c.x));
        const Values& dy = *std::next(domains.begin(), static_cast<std::ptrdiff_t>(c.y));
        const bool supported =
            std::ranges::all_of(dx,
                                [&](std::int64_t a) {
                                    return std::ranges::any_of(
                                        dy, [&](std::int64_t b) { return c.allowed(a, b); });
                                }) &&
            std::ranges::all_of(dy, [&](std::int64_t b) {
                return std::ranges::any_of(dx,
                                           [&](std::int64_t a) { return c.allowed(a, b); });
            });
        if (!supported) {
            return "ac3 left a value without a partner";
        }
    }
    return fuzz::pass();
}

// Constraints of a variable with itself, which only the functional form can say.
auto self(std::int64_t table, std::int64_t extra) -> fuzz::Verdict {
    const auto allowed = [](std::int64_t t) {
        return [t](std::int64_t a, std::int64_t b) { return (t >> (a * 4 + b)) % 2 != 0; };
    };
    const Csp csp{{{0, 1, 2, 3}, {0, 1, 2, 3}},
                  {BinaryConstraint{0, 0, allowed(table)},
                   BinaryConstraint{0, 1, allowed(extra)}},
                  {}};
    const auto got = ac3(csp);
    if (!got) {
        return "refused";
    }
    if (!got->has_value()) {
        return fuzz::pass();
    }
    const Values& x = (*got)->front();
    const auto loop = allowed(table);
    return std::ranges::all_of(x,
                               [&](std::int64_t a) {
                                   return std::ranges::any_of(
                                              x, [&](std::int64_t b) { return loop(a, b); }) &&
                                          std::ranges::any_of(
                                              x, [&](std::int64_t b) { return loop(b, a); });
                               })
               ? fuzz::pass()
               : fuzz::Verdict{"not arc consistent"};
}

// With a small budget a search gives the true answer or says it has not converged.
auto budgeted(const Codes& codes, std::size_t variables, std::uint64_t nodes) -> fuzz::Verdict {
    const WireCsp w = problem(codes, variables);
    const auto csp = as_csp(w);
    if (!csp) {
        return "refused";
    }
    const std::vector<Values> all = solutions(w);
    const auto honest = [&](const Result<std::optional<Values>>& got) {
        return got ? got->has_value() == !all.empty() && (all.empty() || **got == all.front())
                   : got == std::unexpected(MathError::not_converged);
    };
    const auto count = solution_count(*csp, 0, nodes);
    const bool counted =
        count ? *count == all.size() : count == std::unexpected(MathError::not_converged);
    return honest(backtracking_search(*csp, nodes)) &&
                   honest(backtracking_search_fc(*csp, nodes)) &&
                   honest(parallel_search(*csp, nodes)) && counted
               ? fuzz::pass()
               : fuzz::Verdict{"a wrong answer on a spent budget"};
}

// A domain that is not a strictly increasing list is refused by every entry point.
auto domains(const Values& domain) -> fuzz::Verdict {
    const bool good = !domain.empty() && std::ranges::adjacent_find(
                                             domain, std::ranges::greater_equal{}) == domain.end();
    const WireCsp w{{domain}, {}};
    const Csp csp{{domain}, {}, {}};
    return validate(w).has_value() == good && ac3(csp).has_value() == good &&
                   backtracking_search(csp).has_value() == good &&
                   solution_count(csp, 0).has_value() == good &&
                   parallel_search(csp).has_value() == good
               ? fuzz::pass()
               : fuzz::Verdict{"domain check"};
}

// The prefixes partition the problem.
auto partition(const Codes& codes, std::size_t variables, std::size_t fixed) -> fuzz::Verdict {
    const WireCsp w = problem(codes, variables);
    const auto count = prefix_count(w, fixed);
    if (fixed > variables) {
        return count == std::unexpected(MathError::domain_error) ? fuzz::pass()
                                                                 : fuzz::Verdict{"too many"};
    }
    if (!count) {
        return "prefix_count";
    }
    std::vector<Values> found;
    for (std::uint64_t i = 0; i < *count; ++i) {
        const auto prefix = prefix_assignment(w, fixed, i);
        const auto part = prefix ? restrict_prefix(w, *prefix) : make_error<WireCsp>(
                                                                     MathError::domain_error);
        if (!part) {
            return "a prefix refused";
        }
        const auto here = solutions(*part);
        found.insert(found.end(), here.begin(), here.end());
    }
    if (prefix_assignment(w, fixed, *count) != std::unexpected(MathError::domain_error)) {
        return "an index past the end";
    }
    return found == solutions(w) ? fuzz::pass() : fuzz::Verdict{"not a partition"};
}

// With extreme numbers a constraint is refused, or means what it says.
auto extremes(std::size_t kind, const Values& values, const Values& params) -> fuzz::Verdict {
    WireCsp w{{}, {WireConstraint{kKinds.at(kind), {}, params}}};
    for (const std::int64_t v : values) {
        w.constraints.front().scope.push_back(w.domains.size());
        w.domains.push_back({v});
    }
    if (!validate(w)) {
        return fuzz::pass();
    }
    const WireConstraint& c = w.constraints.front();
    return holds(c, values) == means(c, values) ? fuzz::pass() : fuzz::Verdict{"holds"};
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 1'000'000), 0, 24);
    const auto variables = fuzz::mapped(fuzz::integers(1, 4), [](std::int64_t v) {
        return static_cast<std::size_t>(v);
    });
    const auto fixed = fuzz::mapped(fuzz::integers(0, 5),
                                    [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto limit = fuzz::mapped(fuzz::integers(0, 5),
                                    [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto table = fuzz::integers(0, 65535);
    const auto extreme = fuzz::one_of(std::vector<std::int64_t>{
        kMin, kMin + 1, -(kMax / 2), -3, -1, 0, 1, 2, 5, kMax / 2, kMax - 1, kMax});
    const auto pair = fuzz::vectors_of(extreme, 2, 2);
    const auto params = fuzz::vectors_of(extreme, 0, 4);
    const auto kind = fuzz::mapped(fuzz::integers(0, 7),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    // Anything, well formed or not.
    const auto raw = [](std::size_t k, const Values& domain, const Values& params_,
                        std::size_t a, std::size_t b) {
        return WireCsp{{domain, {0, 1}}, {WireConstraint{kKinds.at(k), {a, b}, params_}}};
    };
    const auto index = fuzz::mapped(fuzz::integers(0, 2),
                                    [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto domain = fuzz::vectors_of(extreme, 0, 3);
    return fuzz::Suite("fuzz: nimblecas.csp", 200)
        .function("fixed_arity",
                  [](std::size_t k) { return fixed_arity(kKinds.at(k)); }, kind)
        .function("validate",
                  [raw](std::size_t k, const Values& d, const Values& p, std::size_t a,
                        std::size_t b) {
                      return validate(raw(k, d, p, a, b)).transform([] { return true; });
                  },
                  kind, domain, params, index, index)
        .function("as_csp",
                  [raw](std::size_t k, const Values& d, const Values& p, std::size_t a,
                        std::size_t b) {
                      return as_csp(raw(k, d, p, a, b)).transform([](const Csp& c) {
                          return c.binary.size() + c.general.size();
                      });
                  },
                  kind, domain, params, index, index)
        .function("holds",
                  [](std::size_t k, const Values& p, const Values& v) {
                      const WireConstraint c{kKinds.at(k), {0, 1}, p.empty() ? Values{0, 0, 0} : p};
                      // Only what validate accepts may be evaluated; here the sizes are wrong.
                      return holds(c, std::span<const std::int64_t>(v).first(1));
                  },
                  kind, params, pair)
        .function("ac3",
                  [](const Codes& c) { return as_csp(problem(c, 3)).and_then(ac3); }, codes)
        .function("backtracking_search",
                  [](const Codes& c) {
                      return as_csp(problem(c, 3)).and_then(
                          [](const Csp& csp) { return backtracking_search(csp); });
                  },
                  codes)
        .function("backtracking_search_fc",
                  [](const Codes& c) {
                      return as_csp(problem(c, 3)).and_then(
                          [](const Csp& csp) { return backtracking_search_fc(csp); });
                  },
                  codes)
        .function("parallel_search",
                  [](const Codes& c) {
                      return as_csp(problem(c, 3)).and_then(
                          [](const Csp& csp) { return parallel_search(csp); });
                  },
                  codes)
        .function("solution_count",
                  [](const Codes& c, std::uint64_t cap) {
                      return as_csp(problem(c, 3)).and_then(
                          [cap](const Csp& csp) { return solution_count(csp, cap); });
                  },
                  codes, limit)
        .function("prefix_count",
                  [](const Codes& c, std::size_t k) { return prefix_count(problem(c, 3), k); },
                  codes, fixed)
        .function("prefix_assignment",
                  [](const Codes& c, std::size_t k, std::uint64_t i) {
                      return prefix_assignment(problem(c, 3), k, i);
                  },
                  codes, fixed, limit)
        .function("restrict_prefix",
                  [](const Codes& c, const Values& v) {
                      return restrict_prefix(problem(c, 3), v).transform(
                          [](const WireCsp& p) { return p.num_vars() + p.domains.size(); });
                  },
                  codes, fuzz::vectors_of(fuzz::integers(-2, 2), 0, 4))
        .function("WireConstraint::operator==",
                  [](std::size_t a, std::size_t b) {
                      return WireConstraint{kKinds.at(a), {0, 1}, {}} ==
                             WireConstraint{kKinds.at(b), {0, 1}, {}};
                  },
                  kind, kind)
        .law("solvers", solvers, codes, variables, limit)
        .law("budgeted", budgeted, codes, variables,
             fuzz::mapped(fuzz::integers(0, 60),
                          [](std::int64_t v) { return static_cast<std::uint64_t>(v); }))
        .law("domains", domains, fuzz::vectors_of(fuzz::integers(-2, 2), 0, 3))
        .law("self", self, table, table)
        .law("partition", partition, codes, variables, fixed)
        .law("extremes", extremes, kind, pair, params)
        .run();
}
