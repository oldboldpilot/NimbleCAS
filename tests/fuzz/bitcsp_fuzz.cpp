// Fuzz tests for nimblecas.bitcsp (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Arc consistency is compared with a plain loop to the fixpoint over sets of values, and the
// queen counts with the known sequence.

import std;
import nimblecas.bitcsp;
import nimblecas.bitset;
import nimblecas.core;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::int64_t>;

struct Model {
    std::vector<std::set<int>> domains;
    struct Constraint {
        std::size_t x;
        std::size_t y;
        std::int64_t table;  // bit (u * 4 + v) says whether (u, v) is allowed
    };
    std::vector<Constraint> constraints;
};

auto allows(std::int64_t table, int u, int v) -> bool { return (table >> (u * 4 + v)) % 2 != 0; }

// Up to 3 variables over 4 values, and constraints between any two, or one with itself.
auto model_of(const Codes& codes, std::size_t variables) -> Model {
    Model m;
    m.domains.assign(variables, {0, 1, 2, 3});
    for (const std::int64_t code : codes) {
        const auto x = static_cast<std::size_t>(code % 3) % variables;
        const auto y = static_cast<std::size_t>(code / 3 % 3) % variables;
        m.constraints.push_back({x, y, code / 9});
    }
    return m;
}

auto compiled(const Model& m) -> BitCsp {
    BitCsp csp;
    for (const auto& domain : m.domains) {
        Bitset bits{4};
        for (const int v : domain) {
            bits.set(static_cast<std::size_t>(v));
        }
        csp.domains.push_back(std::move(bits));
    }
    for (const auto& c : m.constraints) {
        csp.constraints.push_back(make_bit_constraint(
            c.x, c.y, 4, 4, [&](int u, int v) { return allows(c.table, u, v); }));
    }
    return csp;
}

// Removes unsupported values until nothing changes.
auto fixpoint(Model m) -> std::optional<std::vector<std::set<int>>> {
    bool changed = true;
    while (changed) {
        changed = false;
        for (const auto& c : m.constraints) {
            auto& dx = m.domains.at(c.x);
            auto& dy = m.domains.at(c.y);
            changed |= std::erase_if(dx, [&](int u) {
                           return std::ranges::none_of(
                               dy, [&](int v) { return allows(c.table, u, v); });
                       }) != 0;
            changed |= std::erase_if(dy, [&](int v) {
                           return std::ranges::none_of(
                               dx, [&](int u) { return allows(c.table, u, v); });
                       }) != 0;
            if (dx.empty() || dy.empty()) {
                return std::nullopt;
            }
        }
    }
    return m.domains;
}

auto consistency(const Codes& codes, std::size_t variables) -> fuzz::Verdict {
    const Model m = model_of(codes, variables);
    const auto got = ac3_bitset(compiled(m));
    const auto want = fixpoint(m);
    if (!got || got->has_value() != want.has_value()) {
        return "emptiness";
    }
    if (!want) {
        return fuzz::pass();
    }
    return std::ranges::equal(**got, *want,
                              [](const Bitset& bits, const std::set<int>& values) {
                                  return std::ranges::equal(bits.set_bits(), values, {}, {},
                                                            [](int v) {
                                                                return static_cast<std::size_t>(v);
                                                            });
                              })
               ? fuzz::pass()
               : fuzz::Verdict{"domains differ"};
}

auto queens(int n, bool parallel) -> fuzz::Verdict {
    // OEIS A000170.
    constexpr std::array<std::uint64_t, 10> known{1, 1, 0, 0, 2, 10, 4, 40, 92, 352};
    const auto got = count_nqueens(n, parallel);
    if (n < 1 || n > 32) {
        return got == std::unexpected(MathError::domain_error) ? fuzz::pass()
                                                               : fuzz::Verdict{"range"};
    }
    if (n > kMaxCountedQueens) {
        return got == std::unexpected(MathError::not_implemented) ? fuzz::pass()
                                                                  : fuzz::Verdict{"budget"};
    }
    if (n >= 10) {
        return fuzz::skip();
    }
    return got && *got == known.at(static_cast<std::size_t>(n)) ? fuzz::pass()
                                                                : fuzz::Verdict{"count"};
}

// Any shape is answered, and tables past the limits are not built.
auto shaped(std::size_t x, std::size_t y, std::size_t kx, std::size_t ky) -> fuzz::Verdict {
    std::size_t calls = 0;
    const BitConstraint c = make_bit_constraint(x, y, kx, ky, [&](int, int) {
        ++calls;
        return true;
    });
    const bool built = kx <= kMaxBitConstraintRange && ky <= kMaxBitConstraintRange &&
                       (ky == 0 || kx <= kMaxBitConstraintPairs / ky);
    if (c.x != x || c.y != y || calls != (built ? kx * ky : 0) ||
        c.support_x_given_y.size() != (built ? ky : 0)) {
        return "tables";
    }
    const auto got = ac3_bitset(BitCsp{{Bitset{3}, Bitset{3}}, {c}});
    return got.has_value() == (x < 2 && y < 2 && kx == 3 && ky == 3) ? fuzz::pass()
                                                                     : fuzz::Verdict{"shape"};
}

auto solved(const Codes& codes, std::size_t variables) -> Result<std::size_t> {
    return ac3_bitset(compiled(model_of(codes, std::max<std::size_t>(variables, 1))))
        .transform([](const auto& d) { return d ? d->size() : std::size_t{0}; });
}

}  // namespace

auto main() -> int {
    // Tables of 16 bits, most of them permissive.
    const auto code = fuzz::integers(0, 9 * 65536 - 1);
    const auto codes = fuzz::vectors_of(code, 0, 5);
    const auto size = fuzz::mapped(fuzz::integers(1, 3),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto small = fuzz::mapped(fuzz::integers(0, 4),
                                    [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto range = fuzz::mixed(small, fuzz::Arbitrary<std::size_t>::make(), 0.2);
    const auto board = fuzz::mixed(fuzz::integers(-2, 9), fuzz::integers(17, 40), 0.3);
    const auto n = fuzz::mapped(board, [](std::int64_t v) { return static_cast<int>(v); });
    return fuzz::Suite("fuzz: nimblecas.bitcsp", 300)
        .function("make_bit_constraint",
                  [](std::size_t kx, std::size_t ky) {
                      return make_bit_constraint(0, 1, kx, ky, [](int u, int v) { return u != v; })
                          .support_y_given_x.size();
                  },
                  range, range)
        .function("ac3_bitset", solved, codes, size)
        .function("count_nqueens", count_nqueens, n, fuzz::Arbitrary<bool>::make())
        .law("consistency", consistency, codes, size)
        .law("queens", queens, n, fuzz::Arbitrary<bool>::make())
        .law("shaped", shaped, range, range, range, range)
        .run();
}
