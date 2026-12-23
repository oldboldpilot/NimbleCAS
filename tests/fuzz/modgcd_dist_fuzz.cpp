// Fuzz tests for nimblecas.modgcd_dist.
// @author Olumuyiwa Oluwasanmi
//
// The distributed GCD must agree with Polynomial::gcd up to the usual sign/scale freedom,
// and the serial and local-parallel executors must return bit-identical results.

import std;
import nimblecas.core;
import nimblecas.polynomial;
import nimblecas.taskdag;
import nimblecas.modgcd_dist;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;

[[nodiscard]] auto make_poly(const Ints& c) -> Polynomial {
    return Polynomial{c};
}

[[nodiscard]] auto registry() -> TaskRegistry {
    TaskRegistry reg;
    std::ignore = register_modgcd_ops(reg);
    return reg;
}

// gcd() returns an exact answer (same content, same primitive part), so this allows only
// the sign freedom of a GCD.
[[nodiscard]] auto associates(const Polynomial& a, const Polynomial& b) -> bool {
    if (a.is_zero() || b.is_zero()) {
        return a.is_zero() && b.is_zero();
    }
    if (a.is_equal(b)) {
        return true;
    }
    const auto negated = b.scale(-1);
    return negated && a.is_equal(*negated);
}

auto agreement(const Ints& a, const Ints& b, std::int64_t scale_a, std::int64_t scale_b)
    -> fuzz::Verdict {
    // A nonzero common content on each side, so a content bug (not just a primitive-part one)
    // shows up too.
    Ints sa = a;
    Ints sb = b;
    for (std::int64_t& v : sa) {
        if (__builtin_mul_overflow(v, scale_a, &v)) {
            return fuzz::skip();
        }
    }
    for (std::int64_t& v : sb) {
        if (__builtin_mul_overflow(v, scale_b, &v)) {
            return fuzz::skip();
        }
    }
    const Polynomial pa = make_poly(sa);
    const Polynomial pb = make_poly(sb);
    const TaskRegistry reg = registry();
    const auto serial = serial_executor();
    const auto got = modular_gcd_with(pa, pb, *serial, reg);
    const auto want = pa.gcd(pb);
    if (!want) {
        return fuzz::skip();
    }
    if (!got) {
        return std::format("refused: {}", static_cast<int>(got.error()));
    }
    if (!associates(*got, *want)) {
        return "disagrees with Polynomial::gcd";
    }
    const auto parallel = local_parallel_executor();
    const auto again = modular_gcd_with(pa, pb, *parallel, reg);
    if (!again || !again->is_equal(*got)) {
        return "serial and local-parallel executors differ";
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    const auto entry =
        fuzz::mixed(fuzz::integers(-20, 20), fuzz::one_of(Ints{least, -most, most}), 0.15);
    const auto coefficients = fuzz::vectors_of(entry, 0, 6);
    const auto budgets =
        fuzz::one_of(std::vector<std::size_t>{0, 1, 2, 256, std::numeric_limits<std::size_t>::max()});

    return fuzz::Suite("fuzz: nimblecas.modgcd_dist", 150)
        .function("register_modgcd_ops",
                  [](std::int64_t) {
                      TaskRegistry reg;
                      return register_modgcd_ops(reg).has_value();
                  },
                  fuzz::integers(0, 0))
        .function("modular_gcd_with",
                  [](const Ints& a, const Ints& b, std::size_t budget) {
                      const TaskRegistry reg = registry();
                      const auto exec = serial_executor();
                      return modular_gcd_with(make_poly(a), make_poly(b), *exec, reg, budget)
                          .transform([](const Polynomial& p) { return p.degree(); });
                  },
                  coefficients, coefficients, budgets)
        .law("agreement", agreement, coefficients, coefficients, fuzz::integers(1, 6),
             fuzz::integers(1, 6))
        .run();
}
