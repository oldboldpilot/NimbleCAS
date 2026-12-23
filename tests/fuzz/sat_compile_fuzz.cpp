// Fuzz tests for nimblecas.sat_compile.
// @author Olumuyiwa Oluwasanmi
//
// reference_solve and reference_walksat are checked against a brute-force search over small
// formulas, and every model either solver returns is checked with sat::verify_assignment.

import std;
import nimblecas.core;
import nimblecas.sat;
import nimblecas.sat_compile;
import nimblecas.fuzz;

using namespace nimblecas;
using nimblecas::sat_compile::CompileOptions;
using nimblecas::sat_compile::is_compilable;
using nimblecas::sat_compile::is_compilable_for;
using nimblecas::sat_compile::compile;
using nimblecas::sat_compile::max_variables;
using nimblecas::sat_compile::model_of;
using nimblecas::sat_compile::reference_solve;
using nimblecas::sat_compile::reference_walksat;
using nimblecas::sat_compile::Strategy;
using nimblecas::sat_compile::Target;
using nimblecas::sat_compile::WalkResult;

namespace {

using Ints = std::vector<std::int64_t>;

[[nodiscard]] auto cnf_of(std::size_t num_vars, const Ints& literals, std::size_t clause_size)
    -> Cnf {
    std::vector<std::vector<std::int64_t>> clauses;
    std::vector<std::int64_t> current;
    for (const std::int64_t raw : literals) {
        const auto var = static_cast<std::int64_t>(1 + (std::abs(raw) % static_cast<std::int64_t>(
                                                             std::max<std::size_t>(num_vars, 1))));
        current.push_back(raw % 2 == 0 ? var : -var);
        if (current.size() >= std::max<std::size_t>(clause_size, 1)) {
            clauses.push_back(current);
            current.clear();
        }
    }
    if (!current.empty()) {
        clauses.push_back(current);
    }
    return Cnf{.num_vars = std::max<std::size_t>(num_vars, 1), .clauses = std::move(clauses)};
}

// Brute force over every assignment, for the small cnf that the law restricts itself to.
[[nodiscard]] auto brute_force(const Cnf& cnf) -> std::optional<std::uint64_t> {
    const auto total = std::uint64_t{1} << cnf.num_vars;
    for (std::uint64_t a = 0; a < total; ++a) {
        if (verify_assignment(cnf, model_of(a, cnf.num_vars))) {
            return a;
        }
    }
    return std::nullopt;
}

auto exhaustive_law(std::size_t num_vars, const Ints& literals, std::size_t clause_size)
    -> fuzz::Verdict {
    const Cnf cnf = cnf_of(num_vars, literals, clause_size);
    const auto want = brute_force(cnf);
    const auto got = reference_solve(cnf, std::numeric_limits<std::uint64_t>::max());
    if (!got) {
        return "refused";
    }
    if (want.has_value() != got->has_value()) {
        return "satisfiability disagrees with brute force";
    }
    if (*got && !verify_assignment(cnf, model_of(**got, cnf.num_vars))) {
        return "reference_solve's own assignment fails the formula";
    }
    return fuzz::pass();
}

auto walksat_law(std::size_t num_vars, const Ints& literals, std::size_t clause_size,
                 std::uint32_t noise, std::uint64_t seed) -> fuzz::Verdict {
    const Cnf cnf = cnf_of(num_vars, literals, clause_size);
    const auto got = reference_walksat(cnf, 8, 2000, noise % 101, seed);
    if (!got) {
        return fuzz::skip();
    }
    if (got->found && (got->model.size() != cnf.num_vars || !verify_assignment(cnf, got->model))) {
        return "a found model fails the formula";
    }
    // Noise 0 and plenty of flips on a tiny satisfiable formula should always find one.
    const auto exists = brute_force(cnf).has_value();
    if (exists && num_vars <= 6 && noise % 101 == 0 && !got->found) {
        return "noise-free walksat missed an easy satisfiable formula";
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto sizes = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 5, max_variables, max_variables + 1, 1000, std::numeric_limits<std::size_t>::max()});
    const auto small_sizes = fuzz::integers(1, 6);
    const auto literals = fuzz::vectors_of(fuzz::integers(-1000, 1000), 0, 24);
    const auto clause_sizes = fuzz::integers(1, 4);

    return fuzz::Suite("fuzz: nimblecas.sat_compile", 300)
        .function("is_compilable_for",
                  [](std::size_t n, const Ints& lits, std::size_t cs, std::int64_t strategy) {
                      return is_compilable_for(cnf_of(n, lits, cs),
                                               strategy % 2 == 0 ? Strategy::exhaustive
                                                                  : Strategy::walksat)
                          .has_value();
                  },
                  sizes, literals, clause_sizes, fuzz::integers(0, 1))
        .function("is_compilable",
                  [](std::size_t n, const Ints& lits, std::size_t cs) {
                      return is_compilable(cnf_of(n, lits, cs)).has_value();
                  },
                  sizes, literals, clause_sizes)
        .function("compile",
                  [](std::size_t n, const Ints& lits, std::size_t cs, std::int64_t target) {
                      CompileOptions opts;
                      opts.target = target % 2 == 0 ? Target::cpp : Target::cuda;
                      return compile(cnf_of(n, lits, cs), opts)
                          .transform([](const std::string& s) { return s.size(); });
                  },
                  small_sizes, literals, clause_sizes, fuzz::integers(0, 1))
        .function("reference_solve",
                  [](std::size_t n, const Ints& lits, std::size_t cs, std::uint64_t blocks) {
                      return reference_solve(cnf_of(n, lits, cs), blocks)
                          .transform([](const auto& r) { return r.has_value(); });
                  },
                  sizes, literals, clause_sizes,
                  fuzz::one_of(std::vector<std::uint64_t>{0, 1, 1000}))
        .function("model_of",
                  [](std::uint64_t a, std::size_t n) { return model_of(a, n % 64).size(); },
                  fuzz::integers(0, std::numeric_limits<std::int64_t>::max()), sizes)
        .function("reference_walksat",
                  [](std::size_t n, const Ints& lits, std::size_t cs, std::uint32_t walkers,
                     std::uint64_t flips, std::uint32_t noise, std::uint64_t seed) {
                      return reference_walksat(cnf_of(n, lits, cs), walkers % 16, flips % 5000,
                                               noise % 101, seed)
                          .transform([](const WalkResult& w) { return w.found; });
                  },
                  small_sizes, literals, clause_sizes, fuzz::integers(0, 20),
                  fuzz::integers(0, 20000), fuzz::integers(0, 100),
                  fuzz::integers(0, std::numeric_limits<std::int64_t>::max()))
        .law("exhaustive", exhaustive_law, small_sizes, literals, clause_sizes)
        .law("walksat", walksat_law, small_sizes, literals, clause_sizes,
             fuzz::integers(0, 100), fuzz::integers(0, std::numeric_limits<std::int64_t>::max()))
        .run();
}
