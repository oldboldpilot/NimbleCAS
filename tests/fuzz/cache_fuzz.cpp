// Fuzz tests for nimblecas.cache (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A memo must answer every key with the value computed for that key, whatever else it holds
// and however few shards it has.

import std;
import nimblecas.core;
import nimblecas.cache;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

// A transform that tells keys apart, and fails for some of them.
auto transform(const Expr& e) -> Result<Expr> {
    if (e.structural_hash() % 5 == 0) {
        return make_error<Expr>(MathError::not_implemented);
    }
    return Expr::sum({e, Expr::integer(1)});
}

auto replay(const std::vector<Expr>& keys, std::size_t shards) -> fuzz::Verdict {
    ExprMemo memo(shards);
    std::vector<Expr> seen;
    std::size_t computed = 0;
    for (const Expr& key : keys) {
        const bool known = std::ranges::any_of(
            seen, [&](const Expr& s) { return s.is_equivalent_to(key); });
        const std::size_t before = computed;
        const auto got = memo.get_or_compute(key, [&] -> Result<Expr> {
            ++computed;
            return transform(key);
        });
        const auto want = transform(key);
        if (got.has_value() != want.has_value() ||
            (got ? !got->is_equivalent_to(*want) : got.error_or(MathError::syntax_error) !=
                                                       MathError::not_implemented)) {
            return std::format("wrong answer for {}", key.to_string());
        }
        if (computed != before + (known ? 0 : 1)) {
            return "computed again, or not at all";
        }
        if (!known) {
            seen.push_back(key);
        }
        // The value form answers too, even for a key that holds an error.
        const Expr value = memo.get_or_compute_value(key, [&] { return key; });
        if (!value.is_equivalent_to(got ? *got : key)) {
            return "get_or_compute_value";
        }
    }
    return memo.size() == seen.size() ? fuzz::pass() : fuzz::Verdict{"size"};
}

auto made(std::size_t shards) -> std::size_t { return ExprMemo(shards).size(); }

}  // namespace

auto main() -> int {
    const auto count = fuzz::mapped(fuzz::integers(0, 9),
                                    [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto shards = fuzz::mixed(count, fuzz::Arbitrary<std::size_t>::make(), 0.2);
    // Keys from a small pool, so that they are met again.
    const auto pool = fuzz::mapped(fuzz::integers(0, 11), [](std::int64_t v) {
        const Expr x = Expr::symbol(v % 2 == 0 ? "x" : "y");
        return Expr::power(x, Expr::integer(v / 2));
    });
    const auto keys = fuzz::mapped(
        fuzz::vectors_of(fuzz::integers(0, 11), 0, 30), [](const std::vector<std::int64_t>& v) {
            std::vector<Expr> out;
            for (const std::int64_t i : v) {
                out.push_back(Expr::power(Expr::symbol(i % 2 == 0 ? "x" : "y"),
                                          Expr::integer(i / 2)));
            }
            return out;
        });
    return fuzz::Suite("fuzz: nimblecas.cache", 150)
        .function("ExprMemo", made, shards)
        .function("get_or_compute",
                  [](const Expr& e) {
                      ExprMemo memo;
                      return memo.get_or_compute(e, [&] { return transform(e); });
                  },
                  pool)
        .function("get_or_compute_value",
                  [](const Expr& e) {
                      ExprMemo memo;
                      return memo.get_or_compute_value(e, [&] { return e; });
                  },
                  fuzz::expressions(2))
        .law("replay", replay, keys, shards)
        .run();
}
