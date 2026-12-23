// Fuzz tests for nimblecas.csp_dist.
// @author Olumuyiwa Oluwasanmi
//
// Distributed solving and counting against enumeration, and the wire forms against round trips
// and damaged bytes.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.csp;
import nimblecas.csp_dist;
import nimblecas.taskdag;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::csp_dist;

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

auto distributed(const Codes& codes, std::size_t variables, std::size_t fixed,
                 std::uint64_t limit) -> fuzz::Verdict {
    const WireCsp w = problem(codes, variables);
    const std::vector<Values> all = solutions(w);
    const auto serial = serial_executor();
    const auto parallel = local_parallel_executor();
    const bool shape = fixed >= 1 && fixed <= variables;
    const auto first = solve_distributed(w, fixed, *serial);
    const auto again = solve_distributed(w, fixed, *parallel);
    const auto count = count_distributed(w, fixed, limit, *serial);
    if (!shape) {
        return !first && !again && !count ? fuzz::pass() : fuzz::Verdict{"a bad split"};
    }
    if (!first || !again || !count) {
        return "refused";
    }
    if (first->has_value() == all.empty() || (!all.empty() && **first != all.front()) ||
        *again != *first) {
        return "not the first solution";
    }
    if (count->exact ? count->count != all.size()
                     : limit == 0 || count->count > all.size() || count->count < limit) {
        return "count";
    }
    TaskRegistry registry;
    std::uint64_t tasks = 1;
    for (std::size_t i = 0; i < fixed; ++i) {
        tasks *= w.domains.at(i).size();
    }
    if (!register_ops(registry)) {
        return "register";
    }
    const auto solving = build_prefix_graph(registry, w, fixed);
    const auto counting = build_count_graph(registry, w, fixed, limit);
    return solving && counting && solving->size() == tasks && counting->size() == tasks
               ? fuzz::pass()
               : fuzz::Verdict{"one task for each prefix"};
}

[[nodiscard]] auto same(const WireCsp& a, const WireCsp& b) -> bool {
    return a.domains == b.domains && a.constraints == b.constraints;
}

// A round trip is exact; a shortened or lengthened payload is refused, and a changed byte
// gives an error or another well formed value, never a crash.
auto wire(const Codes& codes, std::size_t variables, std::uint64_t where, std::int64_t byte)
    -> fuzz::Verdict {
    const WireCsp w = problem(codes, variables);
    const auto bytes = encode_csp(w);
    if (!bytes) {
        return "encode";
    }
    const auto back = decode_csp(*bytes);
    if (!back || !same(*back, w)) {
        return "round trip";
    }
    Payload longer = *bytes;
    longer.push_back(std::byte{0});
    Payload shorter = *bytes;
    shorter.pop_back();
    if (decode_csp(longer) || decode_csp(shorter)) {
        return "accepted the wrong length";
    }
    Payload changed = *bytes;
    changed.at(where % changed.size()) = static_cast<std::byte>(byte);
    if (const auto other = decode_csp(changed); other && !validate(*other)) {
        return "decoded a malformed problem";
    }
    const auto all = solutions(w);
    const std::optional<Values> answer =
        all.empty() ? std::optional<Values>{} : std::optional{all.front()};
    const auto packed = encode_solution(answer);
    if (!packed) {
        return "encode solution";
    }
    const auto unpacked = decode_solution(*packed);
    Payload extended = *packed;
    extended.push_back(std::byte{0});
    Payload cut = *packed;
    cut.pop_back();
    return unpacked && *unpacked == answer && !decode_solution(extended) && !decode_solution(cut)
               ? fuzz::pass()
               : fuzz::Verdict{"solution round trip"};
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 1'000'000), 0, 20);
    const auto variables = fuzz::mapped(fuzz::integers(1, 4), [](std::int64_t v) {
        return static_cast<std::size_t>(v);
    });
    const auto fixed = fuzz::mapped(fuzz::integers(0, 5), [](std::int64_t v) {
        return static_cast<std::size_t>(v);
    });
    const auto limit = fuzz::mapped(fuzz::integers(0, 4), [](std::int64_t v) {
        return static_cast<std::uint64_t>(v);
    });
    const auto where = fuzz::mapped(fuzz::integers(0, 1'000'000), [](std::int64_t v) {
        return static_cast<std::uint64_t>(v);
    });
    // Real payloads, one byte of which is overwritten in every third case.
    const auto damage = [](Payload p, const Values& v) {
        if (v.size() > 2 && v.at(0) % 3 == 0) {
            p.at(static_cast<std::size_t>(v.at(1)) % p.size()) =
                static_cast<std::byte>(v.at(2) % 256);
        }
        return p;
    };
    const auto bytes = fuzz::mapped(codes, [damage](const Codes& v) {
        return damage(encode_csp(problem(v, 3)).value_or(Payload{std::byte{0}}), v);
    });
    const auto answers = fuzz::mapped(codes, [damage](const Codes& v) {
        return damage(encode_solution(std::optional{v}).value_or(Payload{std::byte{0}}), v);
    });
    const auto sizes = [](const Result<TaskGraph>& g) {
        return g.transform([](const TaskGraph& t) { return t.size(); });
    };

    return fuzz::Suite("fuzz: nimblecas.csp_dist", 80)
        .function("encode_csp", [](const Codes& c) { return encode_csp(problem(c, 3)); }, codes)
        .function("decode_csp",
                  [](const Payload& p) {
                      return decode_csp(p).transform(
                          [](const WireCsp& w) { return w.domains; });
                  },
                  bytes)
        .function("encode_solution",
                  [](const Values& v) { return encode_solution(std::optional{v}); },
                  fuzz::vectors_of(fuzz::integers(-9, 9), 0, 5))
        .function("decode_solution", [](const Payload& p) { return decode_solution(p); },
                  answers)
        .function("register_ops",
                  [](bool twice) {
                      TaskRegistry r;
                      auto done = register_ops(r);
                      if (twice) {
                          done = register_ops(r);
                      }
                      return done.transform([] { return true; });
                  },
                  fuzz::Arbitrary<bool>::make())
        .function("build_prefix_graph",
                  [sizes](const Codes& c, std::size_t k) {
                      TaskRegistry r;
                      return register_ops(r).and_then(
                          [&] { return sizes(build_prefix_graph(r, problem(c, 3), k)); });
                  },
                  codes, fixed)
        .function("build_count_graph",
                  [sizes](const Codes& c, std::size_t k, std::uint64_t l) {
                      TaskRegistry r;
                      return register_ops(r).and_then(
                          [&] { return sizes(build_count_graph(r, problem(c, 3), k, l)); });
                  },
                  codes, fixed, limit)
        .function("solve_distributed",
                  [](const Codes& c, std::size_t k) {
                      const auto e = serial_executor();
                      return solve_distributed(problem(c, 3), k, *e);
                  },
                  codes, fixed)
        .function("count_distributed",
                  [](const Codes& c, std::size_t k, std::uint64_t l) {
                      const auto e = serial_executor();
                      return count_distributed(problem(c, 3), k, l, *e).transform(
                          [](const CountResult& r) { return std::pair{r.count, r.exact}; });
                  },
                  codes, fixed, limit)
        .law("distributed", distributed, codes, variables, fixed, limit)
        .law("wire", wire, codes, variables, where, fuzz::integers(0, 255))
        .run();
}
