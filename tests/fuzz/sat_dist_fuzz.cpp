// Fuzz tests for nimblecas.sat_dist (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// On small formulas the answers are compared with the trial of all assignments. Damaged payloads give an
// error or an answer that is true.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.fuzz_damage;
import nimblecas.sat;
import nimblecas.sat_dist;
import nimblecas.taskdag;

using namespace nimblecas;
using namespace nimblecas::sat_dist;

namespace {

using i64 = std::int64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

// Each number is a clause: three digits, each a variable, with its sign from the last digit.
auto formula(const std::vector<i64>& clauses, i64 variables) -> Cnf {
    Cnf cnf{.num_vars = static_cast<std::size_t>(variables), .clauses = {}};
    for (i64 code : clauses) {
        std::vector<i64> clause;
        i64 signs = code % 10;
        for (code /= 10; code > 0; code /= 10, signs /= 2) {
            const i64 v = code % 10 % variables + 1;
            clause.push_back(signs % 2 == 0 ? v : -v);
        }
        cnf.clauses.push_back(std::move(clause));
    }
    return cnf;
}
auto satisfiable(const Cnf& cnf) -> bool {
    for (std::uint32_t bits = 0; bits < (1U << cnf.num_vars); ++bits) {
        std::vector<bool> model;
        for (std::size_t v = 0; v < cnf.num_vars; ++v) {
            model.push_back(((bits >> v) & 1U) != 0);
        }
        if (verify_assignment(cnf, model)) {
            return true;
        }
    }
    return false;
}
auto is_right(const Cnf& cnf, const SatResult& r) -> bool {
    switch (r.verdict) {
        case SatVerdict::satisfiable: return verify_assignment(cnf, r.model);
        case SatVerdict::unsatisfiable: return !satisfiable(cnf);
        case SatVerdict::unknown: return true;
    }
    return false;
}

auto cubes(const std::vector<i64>& clauses, i64 variables, i64 fixed) -> fuzz::Verdict {
    const Cnf cnf = formula(clauses, variables);
    const auto exec = serial_executor();
    const auto r = solve_cubes_distributed(cnf, static_cast<std::size_t>(fixed), 0, *exec);
    if (fixed > variables) {
        return holds(r == std::unexpected(MathError::domain_error), "more fixed variables than there are");
    }
    return holds(r && r->verdict != SatVerdict::unknown && is_right(cnf, *r), "a wrong answer from the cubes");
}
auto portfolio(const std::vector<i64>& clauses, i64 variables, i64 shards) -> fuzz::Verdict {
    const Cnf cnf = formula(clauses, variables);
    const auto exec = serial_executor();
    const auto r = solve_portfolio_distributed(cnf, 7, static_cast<std::size_t>(shards), *exec);
    return holds(shards > static_cast<i64>(max_portfolio_shards) ? r == std::unexpected(MathError::domain_error) : r && is_right(cnf, *r), "a wrong answer from the portfolio");
}
auto round_trip(const std::vector<i64>& clauses, i64 variables, i64 place, i64 bits) -> fuzz::Verdict {
    const Cnf cnf = formula(clauses, variables);
    const SatResult result{.verdict = SatVerdict::satisfiable, .model = std::vector<bool>(static_cast<std::size_t>(variables), bits % 2 == 0)};
    return zip_results(encode_cnf(cnf), encode_result(result)).and_then(unpacked([&](const Payload& a, const Payload& b) {
        const auto changed = decode_cnf(fuzz::damaged(a, place, bits));
        const auto other = decode_result(fuzz::damaged(b, place, bits));
        const bool bounded = (!changed || changed->num_vars <= max_wire_vars) && (!other || other->model.size() <= b.size());
        return zip_results(decode_cnf(a), decode_result(b)).transform(unpacked([&](const Cnf& c, const SatResult& r) {
            return holds(bounded && c.num_vars == cnf.num_vars && c.clauses == cnf.clauses && r.verdict == result.verdict && r.model == result.model, "something else came back");
        }));
    })).value_or(fuzz::Verdict{"what was written cannot be read"});
}
auto lying_workers(const std::vector<i64>& clauses, i64 variables, i64 place, i64 bits) -> fuzz::Verdict {
    const Cnf cnf = formula(clauses, variables);
    fuzz::DamagingExecutor exec{place, bits};
    // A lie about "unsatisfiable" cannot be seen; a model is always checked.
    const auto checked = [&](const Result<SatResult>& r) { return !r || r->verdict != SatVerdict::satisfiable || verify_assignment(cnf, r->model); };
    return holds(checked(solve_cubes_distributed(cnf, 1, 0, exec)) && checked(solve_portfolio_distributed(cnf, 3, 2, exec)), "a model that is none");
}
auto damaged_arguments(const std::vector<i64>& clauses, i64 variables, i64 place, i64 bits) -> fuzz::Verdict {
    TaskRegistry reg;
    return register_ops(reg).and_then([&] { return encode_cnf(formula(clauses, variables)); }).transform([&](const Payload& cnf) {
        for (const std::string_view op : {portfolio_op_id, cube_op_id}) {
            for (const Payload& second : {Payload(8), Payload(24), Payload{}}) {
                TaskGraph graph;
                const auto run = graph.add_named_task(reg, OpId{op}, {fuzz::damaged(cnf, place, bits), second}).and_then([&](const auto&) { return serial_executor()->run(graph); });
                if (!run || (run->outputs.front() && !decode_result(*run->outputs.front()))) {
                    return fuzz::Verdict{"the worker wrote what cannot be read"};
                }
            }
        }
        return fuzz::pass();
    }).value_or(fuzz::Verdict{"a good formula was refused"});
}

}  // namespace

auto main() -> int {
    const auto clauses = fuzz::vectors_of(fuzz::integers(10, 9'999), 0, 12);
    const auto variables = fuzz::integers(1, 5);
    const auto places = fuzz::integers(0, 999);
    // Few variables in a damaged formula: many would only cost time.
    const auto bits = fuzz::mixed(fuzz::integers(0, 1'000), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::min() + 9), 0.3);
    return fuzz::Suite("fuzz: nimblecas.sat_dist")
        .law("cubes", cubes, clauses, variables, fuzz::integers(1, 6))
        .law("portfolio", portfolio, clauses, variables, fuzz::mixed(fuzz::integers(1, 4), fuzz::integers(65'537, std::numeric_limits<i64>::max()), 0.1))
        .law("round_trip", round_trip, clauses, variables, places, bits)
        .law("lying_workers", lying_workers, clauses, variables, places, bits)
        .law("damaged_arguments", damaged_arguments, clauses, variables, places, bits)
        .excluded("encode_cnf", "law round_trip")
        .excluded("decode_cnf", "law round_trip")
        .excluded("encode_result", "law round_trip")
        .excluded("decode_result", "law round_trip")
        .excluded("register_ops", "law damaged_arguments")
        .excluded("cube_of", "law cubes")
        .excluded("build_cube_graph", "law cubes")
        .excluded("build_portfolio_graph", "law portfolio")
        .excluded("solve_cubes_distributed", "law cubes")
        .excluded("solve_portfolio_distributed", "law portfolio")
        .run();
}
