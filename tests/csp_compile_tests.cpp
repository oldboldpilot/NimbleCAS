// Tests for nimblecas.csp_compile: a finite-domain CSP emitted as C++23, CUDA or Triton source.
// @author Olumuyiwa Oluwasanmi
//
// The emitter cannot compile or run its own output, so "the text looks right" would be no claim
// at all. What is tested instead is threefold. First, the SEMANTICS the emitted code implements,
// through the in-process reference implementations: `reference_exhaustive` must agree with
// `nimblecas.csp`'s own backtracking search on the same problem, assignment for assignment.
// Second, the HONEST REFUSALS -- a problem or option combination the emitter cannot serve must
// come back as the documented MathError rather than as plausible-looking source. Third, the
// structural invariants the module documents about its output: determinism, the entry-point
// name, and that the completeness or incompleteness of the strategy is stated in the text so a
// reader of the generated file cannot mistake one for the other.

import std;
import nimblecas.core;
import nimblecas.csp;
import nimblecas.csp_compile;
import nimblecas.testing;

using nimblecas::as_csp;
using nimblecas::backtracking_search;
using nimblecas::ConstraintKind;
using nimblecas::MathError;
using nimblecas::WireConstraint;
using nimblecas::WireCsp;
using nimblecas::csp_compile::conflict_count;
using nimblecas::csp_compile::emit;
using nimblecas::csp_compile::EmitOptions;
using nimblecas::csp_compile::entry_point_name;
using nimblecas::csp_compile::is_compilable_for;
using nimblecas::csp_compile::max_parallelism;
using nimblecas::csp_compile::max_search_space;
using nimblecas::csp_compile::reference_exhaustive;
using nimblecas::csp_compile::reference_min_conflicts;
using nimblecas::csp_compile::search_space;
using nimblecas::csp_compile::Strategy;
using nimblecas::csp_compile::Target;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

[[nodiscard]] auto range_domain(std::int64_t k) -> std::vector<std::int64_t> {
    std::vector<std::int64_t> d;
    d.reserve(static_cast<std::size_t>(k));
    for (std::int64_t v = 0; v < k; ++v) {
        d.push_back(v);
    }
    return d;
}

[[nodiscard]] auto wire_queens(std::int64_t n) -> WireCsp {
    WireCsp w;
    const auto un = static_cast<std::size_t>(n);
    for (std::size_t i = 0; i < un; ++i) {
        w.domains.push_back(range_domain(n));
    }
    std::vector<std::size_t> all;
    all.reserve(un);
    for (std::size_t i = 0; i < un; ++i) {
        all.push_back(i);
    }
    w.constraints.push_back(WireConstraint{
        .kind = ConstraintKind::all_different, .scope = std::move(all), .params = {}});
    for (std::size_t i = 0; i < un; ++i) {
        for (std::size_t j = i + 1; j < un; ++j) {
            w.constraints.push_back(WireConstraint{
                .kind = ConstraintKind::abs_diff_ne,
                .scope = {i, j},
                .params = {static_cast<std::int64_t>(j - i)}});
        }
    }
    return w;
}

// The SAME n-queens problem, but with the rows written as pairwise not-equals instead of one
// all_different. The solution sets are identical -- all_different IS pairwise not-equal -- but
// the two models give local search very different landscapes, which is what this encoding is
// here to exercise. See the module header on constraint granularity.
[[nodiscard]] auto wire_queens_pairwise(std::int64_t n) -> WireCsp {
    WireCsp w;
    const auto un = static_cast<std::size_t>(n);
    for (std::size_t i = 0; i < un; ++i) {
        w.domains.push_back(range_domain(n));
    }
    for (std::size_t i = 0; i < un; ++i) {
        for (std::size_t j = i + 1; j < un; ++j) {
            w.constraints.push_back(WireConstraint{
                .kind = ConstraintKind::not_equal, .scope = {i, j}, .params = {}});
            w.constraints.push_back(WireConstraint{
                .kind = ConstraintKind::abs_diff_ne,
                .scope = {i, j},
                .params = {static_cast<std::int64_t>(j - i)}});
        }
    }
    return w;
}

// Three variables that must be pairwise distinct over a two-value domain: unsatisfiable, and
// small enough that an exhaustive scan settles it instantly.
[[nodiscard]] auto pigeonhole_3_2() -> WireCsp {
    WireCsp w;
    w.domains = {range_domain(2), range_domain(2), range_domain(2)};
    w.constraints.push_back(WireConstraint{
        .kind = ConstraintKind::all_different, .scope = {0, 1, 2}, .params = {}});
    return w;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.csp_compile")
        .test("the_exhaustive_reference_returns_what_backtracking_search_returns",
              [](TestContext& t) {
                  // The emitted exhaustive scan claims to produce the lexicographically-first
                  // assignment. That is only meaningful if it is the SAME assignment the
                  // in-process solver returns, so the two are compared directly.
                  for (const std::int64_t n : {4, 5, 6}) {
                      const auto w = wire_queens(n);
                      auto csp = as_csp(w);
                      t.expect(csp.has_value(), "the problem converts to a functional Csp");
                      if (!csp) {
                          continue;
                      }
                      const auto want = backtracking_search(*csp);
                      const auto got = reference_exhaustive(w);
                      t.expect(want.has_value() && got.has_value(), "both searches succeed");
                      t.expect(want.value_or(std::nullopt) == got.value_or(std::nullopt),
                               "the exhaustive scan agrees with backtracking_search exactly");
                  }
              })
        .test("the_exhaustive_scan_settles_unsatisfiability_as_a_proof",
              [](TestContext& t) {
                  // Completeness is the whole reason this strategy exists: its silence has to
                  // mean "there is none", not "I gave up".
                  const auto w = pigeonhole_3_2();
                  auto r = reference_exhaustive(w);
                  t.expect(r.has_value(), "the scan succeeds");
                  t.expect(r.has_value() && !r->has_value(),
                           "and reports no solution, having examined every assignment");
                  auto space = search_space(w);
                  t.expect(space.has_value() && *space == 8,
                           "2 x 2 x 2 = 8 assignments, all of them examined");
              })
        .test("min_conflicts_finds_a_solution_and_never_claims_unsatisfiability",
              [](TestContext& t) {
                  // Local search is incomplete, and the test asserts both halves of that: it
                  // solves a satisfiable instance, and on an UNSATISFIABLE one it returns the
                  // same empty answer it returns when it merely runs out of steps -- which is
                  // exactly why that answer means UNKNOWN and must never be read as a proof.
                  // The PAIRWISE model is used here deliberately. Local search steers by the
                  // number of violated constraints, so one all_different over every column --
                  // violated or not, saying nothing about whether two queens collide or five --
                  // gives the walk no gradient to descend. The pairwise encoding has the
                  // identical solution set and a count that falls as the assignment improves.
                  const auto w = wire_queens_pairwise(8);
                  auto r = reference_min_conflicts(w, 8, 20000, 200, 0x1234ULL);
                  t.expect(r.has_value(), "the search succeeds");
                  t.expect(r.has_value() && r->has_value(),
                           "and finds a solution to 8-queens");
                  if (r.has_value() && r->has_value()) {
                      auto c = conflict_count(w, std::span<const std::int64_t>(**r));
                      t.expect(c.has_value() && *c == 0,
                               "the assignment it returns violates no constraint");
                  }

                  const auto unsat = pigeonhole_3_2();
                  auto u = reference_min_conflicts(unsat, 4, 500, 200, 0x99ULL);
                  t.expect(u.has_value() && !u->has_value(),
                           "on an unsatisfiable problem it returns the empty answer -- which is "
                           "UNKNOWN, indistinguishable from running out of steps, and is why "
                           "this strategy can never be used to prove unsatisfiability");
              })
        .test("min_conflicts_is_reproducible_from_its_seed",
              [](TestContext& t) {
                  const auto w = wire_queens_pairwise(8);
                  const auto a = reference_min_conflicts(w, 4, 20000, 200, 0xABCDULL);
                  const auto b = reference_min_conflicts(w, 4, 20000, 200, 0xABCDULL);
                  t.expect(a.has_value() && b.has_value(), "both runs succeed");
                  t.expect(a.value_or(std::nullopt) == b.value_or(std::nullopt),
                           "the same seed gives the identical assignment");
              })
        .test("conflict_count_is_zero_exactly_on_a_solution",
              [](TestContext& t) {
                  const auto w = wire_queens(4);
                  auto sol = reference_exhaustive(w);
                  t.expect(sol.has_value() && sol->has_value(), "4-queens has a solution");
                  if (!sol.has_value() || !sol->has_value()) {
                      return;
                  }
                  auto zero = conflict_count(w, std::span<const std::int64_t>(**sol));
                  t.expect(zero.has_value() && *zero == 0, "a solution violates nothing");

                  // Every queen on row 0: the all_different constraint and every diagonal
                  // constraint between adjacent columns are violated.
                  const std::vector<std::int64_t> all_same{0, 0, 0, 0};
                  auto many = conflict_count(w, std::span<const std::int64_t>(all_same));
                  t.expect(many.has_value() && *many > 0,
                           "an assignment with every queen in one row violates constraints");

                  const std::vector<std::int64_t> wrong_size{0, 0};
                  auto bad = conflict_count(w, std::span<const std::int64_t>(wrong_size));
                  t.expect(!bad.has_value() && bad == std::unexpected(MathError::domain_error),
                           "an assignment of the wrong length is a domain_error, not a count");
              })
        .test("emission_succeeds_for_every_supported_target_and_strategy",
              [](TestContext& t) {
                  const auto w = wire_queens(5);
                  for (const auto target : {Target::cpp, Target::cuda}) {
                      for (const auto strategy : {Strategy::exhaustive, Strategy::min_conflicts}) {
                          EmitOptions opts;
                          opts.target = target;
                          opts.strategy = strategy;
                          auto src = emit(w, opts);
                          t.expect(src.has_value(), "emission succeeds");
                          t.expect(src.has_value() && !src->empty(), "and returns real text");
                          t.expect(src.has_value() &&
                                       src->contains(entry_point_name(opts)),
                                   "the text defines the entry point the module names");
                      }
                  }
                  EmitOptions tri;
                  tri.target = Target::triton;
                  auto ts = emit(w, tri);
                  t.expect(ts.has_value(), "the Triton scorer emits");
                  t.expect(ts.has_value() && ts->contains("@triton.jit"),
                           "and is a real Triton kernel");
                  t.expect(ts.has_value() && ts->contains("conflicts_ptr"),
                           "that writes a conflict count rather than a solution");

                  // The per-walker result buffers must be SIZED. An empty vector here would
                  // make the emitted walk write through a null data() pointer -- a defect that
                  // no amount of reading the emitter would reveal, since the size arrives as a
                  // format argument.
                  EmitOptions mc;
                  mc.target = Target::cpp;
                  mc.strategy = Strategy::min_conflicts;
                  auto ms = emit(wire_queens(5), mc);
                  t.expect(ms.has_value() &&
                               ms->contains("std::vector<std::int64_t>(5)"),
                           "each walker's result buffer is sized to the variable count");
              })
        .test("the_cpp_target_emits_only_policy_conforming_source",
              [](TestContext& t) {
                  // config/cpp_details.txt applied to the code this module WRITES. The emitted
                  // solver used to be C -- `#include` headers, `const long long*` parameters,
                  // C arrays, leading return types -- inside a repository that is C++23.
                  const auto w = wire_queens(5);
                  for (const Strategy s : {Strategy::exhaustive, Strategy::min_conflicts}) {
                      EmitOptions opts;
                      opts.target = Target::cpp;
                      opts.strategy = s;
                      const auto src = emit(w, opts);
                      t.expect(src.has_value(), "the C++ target emits");
                      if (!src.has_value()) {
                          continue;
                      }
                      t.expect(src->contains("import std;"), "Rules 11/12/41: import std");
                      t.expect(!src->contains("#include <"),
                               "Rules 11/12/41: no standard header in the C++ target");
                      t.expect(!src->contains("long long*"),
                               "Rule 3: no raw pointers in the emitted signatures");
                      t.expect(!src->contains("unsigned long long"),
                               "Rule 48: the widths are named, not spelled out in C keywords");
                      t.expect(src->contains("std::span<std::int64_t> out"),
                               "Rule 24: an assignment arrives as a span, which carries its size");
                      t.expect(src->contains("[[nodiscard]] inline auto"),
                               "Rules 10/31: trailing return types, and results that must not be "
                               "dropped say so");
                      t.expect(!src->contains("(void)"),
                               "and nothing is discarded C-style; the dead local that needed it "
                               "is gone");
                  }

                  // CUDA is deliberately exempt and must NOT be changed to match: device code
                  // has neither `import std` nor std::span.
                  EmitOptions cu;
                  cu.target = Target::cuda;
                  const auto cs = emit(w, cu);
                  t.expect(cs.has_value(), "the CUDA target still emits");
                  if (cs.has_value()) {
                      t.expect(cs->contains("#include <cstdint>"),
                               "CUDA keeps headers, because nvcc has no import std");
                      t.expect(cs->contains("__device__ __constant__ long long"),
                               "and keeps plain constant arrays, which device code can address");
                  }
              })
        .test("the_emitted_text_states_which_guarantee_it_carries",
              [](TestContext& t) {
                  // A reader of the generated file must not have to guess whether a false
                  // return is a proof or an admission of ignorance.
                  const auto w = wire_queens(4);
                  EmitOptions ex;
                  ex.target = Target::cpp;
                  ex.strategy = Strategy::exhaustive;
                  auto a = emit(w, ex);
                  t.expect(a.has_value() && a->contains("COMPLETE"),
                           "the exhaustive output says it is complete");
                  t.expect(a.has_value() && a->contains("PROOF"),
                           "and that a false return is a proof");

                  EmitOptions mc;
                  mc.target = Target::cpp;
                  mc.strategy = Strategy::min_conflicts;
                  auto b = emit(w, mc);
                  t.expect(b.has_value() && b->contains("INCOMPLETE"),
                           "the local-search output says it is incomplete");
                  t.expect(b.has_value() && b->contains("UNKNOWN"),
                           "and that a false return means unknown, not unsatisfiable");

                  // On a device a search can also fail to run, which is a third outcome.
                  for (EmitOptions o : {ex, mc}) {
                      o.target = Target::cuda;
                      const auto device = emit(w, o);
                      t.expect(device.has_value() && device->contains("nc_outcome::exhausted") &&
                                   device->contains("nc_outcome::failed") &&
                                   device->contains("nc_kernels_ran()"),
                               "the CUDA launcher keeps a failure apart from a finished search");
                  }
              })
        .test("the_emitted_text_is_well_formed_for_the_language_it_targets",
              [](TestContext& t) {
                  // Three defects an adversarial review found, each of which produced text that
                  // looked plausible and could not have been compiled. They are regression
                  // tested here because "it emitted something" is not the property that matters.
                  const auto w = wire_queens(5);  // uses abs_diff_ne, the diagonal constraint

                  // 1. Triton is PYTHON. A C-style ternary would not parse.
                  EmitOptions tri;
                  tri.target = Target::triton;
                  auto ts = emit(w, tri);
                  t.expect(ts.has_value(), "the Triton scorer emits");
                  t.expect(ts.has_value() && !ts->contains(" ? "),
                           "and contains no C-style ternary, which Python cannot parse");
                  t.expect(ts.has_value() && ts->contains("tl.abs"),
                           "using tl.abs for the magnitude instead");

                  // 2. The CUDA min_conflicts path must define the symbol entry_point_name
                  //    promises, not only a kernel whose name merely resembles it.
                  EmitOptions cu;
                  cu.target = Target::cuda;
                  cu.strategy = Strategy::min_conflicts;
                  auto cs = emit(w, cu);
                  t.expect(cs.has_value(), "the CUDA local search emits");
                  t.expect(cs.has_value() &&
                               cs->contains("auto " + entry_point_name(cu) +
                                            "(nc_span<long long> out) -> nc_outcome"),
                           "and defines a host launcher with exactly the promised name");
                  t.expect(cs.has_value() && cs->contains("cudaMemcpy"),
                           "which actually copies the results back");
                  // ...and the kernel that launcher LAUNCHES must exist. It did not: the
                  // definition came out as `<entry>_kernel_kernel`, because the format string
                  // appended `_kernel` and so did the argument, while the launch site named
                  // `<entry>_kernel`. nvcc: `identifier "..." is undefined`. This target had
                  // therefore never compiled, and asserting the launcher's own name -- which
                  // the line above does -- could not have revealed it.
                  t.expect(cs.has_value() &&
                               cs->contains("__global__ void " + entry_point_name(cu) + "_kernel("),
                           "and defines the kernel it launches");
                  t.expect(cs.has_value() && !cs->contains("_kernel_kernel"),
                           "with the suffix applied once, not twice");

                  // 3. INT64_MIN cannot be written as a plain decimal literal in C or C++:
                  //    -9223372036854775808 is unary minus applied to a value that does not fit.
                  WireCsp extreme;
                  extreme.domains = {{std::numeric_limits<std::int64_t>::min(), 0},
                                     {std::numeric_limits<std::int64_t>::min(), 1}};
                  extreme.constraints.push_back(WireConstraint{
                      .kind = ConstraintKind::not_equal, .scope = {0, 1}, .params = {}});
                  EmitOptions ex;
                  ex.target = Target::cpp;
                  auto es = emit(extreme, ex);
                  t.expect(es.has_value(), "a domain containing INT64_MIN emits");
                  t.expect(es.has_value() &&
                               !es->contains("-9223372036854775808"),
                           "without the decimal spelling of INT64_MIN, which is ill-formed");
                  t.expect(es.has_value() &&
                               es->contains("(-9223372036854775807LL - 1)"),
                           "spelling it as a representable expression instead");
              })
        .test("emission_is_deterministic",
              [](TestContext& t) {
                  const auto w = wire_queens(6);
                  for (const auto target : {Target::cpp, Target::cuda, Target::triton}) {
                      EmitOptions opts;
                      opts.target = target;
                      const auto a = emit(w, opts);
                      const auto b = emit(w, opts);
                      t.expect(a.has_value() && b.has_value(), "both emissions succeed");
                      t.expect(a.value_or("x") == b.value_or("y"),
                               "the same problem emits byte-identical source");
                  }
              })
        .test("a_search_space_beyond_the_cap_is_refused_rather_than_emitted",
              [](TestContext& t) {
                  // Emitting an exhaustive scan of a space that cannot be walked would be
                  // promising something the generated code could never deliver.
                  WireCsp big;
                  for (int i = 0; i < 20; ++i) {
                      big.domains.push_back(range_domain(10));  // 10^20, past uint64 and the cap
                  }
                  big.constraints.push_back(WireConstraint{
                      .kind = ConstraintKind::not_equal, .scope = {0, 1}, .params = {}});
                  EmitOptions opts;
                  opts.strategy = Strategy::exhaustive;
                  auto r = emit(big, opts);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::overflow),
                           "a space past the cap is an honest overflow, not source");

                  // The same problem IS compilable with local search, which has no such ceiling.
                  EmitOptions mc;
                  mc.strategy = Strategy::min_conflicts;
                  t.expect(is_compilable_for(big, mc).has_value(),
                           "local search has no search-space ceiling and accepts it");
                  t.expect(max_search_space > 0, "the cap is a real published constant");
              })
        .test("malformed_problems_and_nonsensical_options_are_refused",
              [](TestContext& t) {
                  WireCsp bad;
                  bad.domains = {range_domain(3), range_domain(3)};
                  bad.constraints.push_back(WireConstraint{
                      .kind = ConstraintKind::not_equal, .scope = {0, 9}, .params = {}});
                  EmitOptions opts;
                  auto r = emit(bad, opts);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::domain_error),
                           "an out-of-range scope is refused");

                  const auto w = wire_queens(4);
                  EmitOptions zero_shards;
                  zero_shards.strategy = Strategy::exhaustive;
                  zero_shards.shards = 0;
                  t.expect(!is_compilable_for(w, zero_shards).has_value(),
                           "zero shards is refused");

                  EmitOptions zero_walkers;
                  zero_walkers.strategy = Strategy::min_conflicts;
                  zero_walkers.walkers = 0;
                  t.expect(!is_compilable_for(w, zero_walkers).has_value(),
                           "zero walkers is refused");

                  EmitOptions injected;
                  injected.name_prefix = "x; int y";
                  t.expect(!is_compilable_for(w, injected).has_value(),
                           "a prefix that is not an identifier is refused");

                  EmitOptions bad_noise;
                  bad_noise.strategy = Strategy::min_conflicts;
                  bad_noise.noise_per_1024 = 2000;
                  t.expect(!is_compilable_for(w, bad_noise).has_value(),
                           "a noise probability above 1024/1024 is refused");

                  // An absurd shard count would overflow the emitted range arithmetic
                  // (`space * s / shards`) and emit code creating that many threads.
                  EmitOptions too_many;
                  too_many.strategy = Strategy::exhaustive;
                  too_many.shards = max_parallelism + 1;
                  t.expect(!is_compilable_for(w, too_many).has_value(),
                           "a shard count past max_parallelism is refused");
                  EmitOptions too_many_walkers;
                  too_many_walkers.strategy = Strategy::min_conflicts;
                  too_many_walkers.walkers = max_parallelism + 1;
                  t.expect(!is_compilable_for(w, too_many_walkers).has_value(),
                           "and so is a walker count past it");

                  EmitOptions no_prefix;
                  no_prefix.name_prefix = "";
                  t.expect(!emit(w, no_prefix).has_value(), "an empty symbol prefix is refused");
              })
        .test("triton_refuses_to_pretend_it_emits_a_solver",
              [](TestContext& t) {
                  // The Triton target produces a scorer. Asking `is_compilable_for` about a
                  // STRATEGY on that target is asking for something it does not produce, and
                  // saying so beats emitting a kernel that quietly is not what was requested.
                  const auto w = wire_queens(4);
                  EmitOptions opts;
                  opts.target = Target::triton;
                  opts.strategy = Strategy::exhaustive;
                  auto r = is_compilable_for(w, opts);
                  t.expect(!r.has_value() && r == std::unexpected(MathError::not_implemented),
                           "a strategy on the Triton target is not_implemented");
                  t.expect(entry_point_name(opts) ==
                               std::string("nc_csp_conflict_kernel"),
                           "and the Triton entry point is named as a scorer, not a solver");
              })
        .test("every_constraint_kind_reaches_the_emitted_text",
              [](TestContext& t) {
                  // A kind the emitter silently dropped would produce source that solves a
                  // DIFFERENT, weaker problem -- the worst possible failure for this module.
                  WireCsp w;
                  w.domains = {range_domain(4), range_domain(4), range_domain(4)};
                  w.constraints = {
                      WireConstraint{.kind = ConstraintKind::not_equal, .scope = {0, 1}, .params = {}},
                      WireConstraint{.kind = ConstraintKind::equal, .scope = {1, 2}, .params = {}},
                      WireConstraint{.kind = ConstraintKind::less_equal, .scope = {0, 2}, .params = {1}},
                      WireConstraint{.kind = ConstraintKind::abs_diff_ne, .scope = {0, 2}, .params = {2}},
                      WireConstraint{
                          .kind = ConstraintKind::all_different, .scope = {0, 1, 2}, .params = {}},
                      WireConstraint{
                          .kind = ConstraintKind::linear_eq, .scope = {0, 1}, .params = {1, 1, 3}},
                      WireConstraint{
                          .kind = ConstraintKind::linear_le, .scope = {0, 1}, .params = {1, 1, 5}},
                      WireConstraint{.kind = ConstraintKind::table_allowed,
                                     .scope = {0, 1},
                                     .params = {0, 1, 2, 3}},
                  };
                  EmitOptions opts;
                  auto src = emit(w, opts);
                  t.expect(src.has_value(), "a problem using every kind emits");
                  if (!src) {
                      return;
                  }
                  for (const std::string_view name : {"not_equal", "equal", "less_equal", "abs_diff_ne",
                                           "all_different", "linear_eq", "linear_le",
                                           "table_allowed"}) {
                      t.expect(src->contains(name),
                               "the emitted source accounts for every constraint kind");
                  }
              })
        .run();
}
