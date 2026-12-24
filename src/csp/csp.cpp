// Implementation of nimblecas.csp.
// @author Olumuyiwa Oluwasanmi

module nimblecas.csp;

import std;
import nimblecas.core;
import nimblecas.parallel;

namespace nimblecas {

[[nodiscard]] auto strictly_increasing(const std::vector<std::int64_t>& values) -> bool {
    return std::ranges::adjacent_find(values, std::ranges::greater_equal{}) == values.end();
}

// The values left to try, and whether one was wanted after the last.
struct NodeBudget {
    std::uint64_t left;
    bool spent{false};
    [[nodiscard]] auto take() -> bool {
        if (left == 0) {
            spent = true;
            return false;
        }
        --left;
        return true;
    }
};

// Structural validation shared by every entry point. Returns the offending MathError, or
// std::nullopt when the CSP is well formed. An unsatisfiable-but-well-formed CSP is NOT a
// fault here — that is decided by the solvers.
[[nodiscard]] auto csp_validate(const Csp& csp) -> std::optional<MathError> {
    const std::size_t n = csp.domains.size();
    if (n == 0) {
        return MathError::domain_error;  // empty variable set
    }
    for (const auto& dom : csp.domains) {
        if (dom.empty() || !strictly_increasing(dom)) {
            return MathError::domain_error;
        }
    }
    for (const auto& bc : csp.binary) {
        if (bc.x >= n || bc.y >= n) {
            return MathError::domain_error;  // binary constraint references an out-of-range variable
        }
    }
    for (const auto& c : csp.general) {
        if (c.scope.empty()) {
            return MathError::domain_error;  // a constraint over no variables is malformed
        }
        for (const std::size_t idx : c.scope) {
            if (idx >= n) {
                return MathError::domain_error;  // general scope references an out-of-range variable
            }
        }
    }
    return std::nullopt;
}

// Consistency check for the constraints that become fully assigned exactly when the
// variables 0..depth are bound and `focus` (<= depth) is their latest addition. A constraint
// is "activated" the moment its highest-index variable is assigned; checking only at
// activation visits each constraint once per relevant node without redundant re-tests.
[[nodiscard]] auto ok_activated(const Csp& csp, const std::vector<std::int64_t>& assign,
                                std::size_t depth, std::size_t focus) -> bool {
    for (const auto& bc : csp.binary) {
        if ((bc.x == focus || bc.y == focus) && bc.x <= depth && bc.y <= depth &&
            !bc.allowed(assign[bc.x], assign[bc.y])) {
            return false;
        }
    }
    for (const auto& c : csp.general) {
        bool has_focus = false;
        std::size_t max_idx = 0;
        for (const std::size_t idx : c.scope) {
            has_focus = has_focus || (idx == focus);
            max_idx = std::max(max_idx, idx);
        }
        if (has_focus && max_idx <= depth) {  // whole scope now assigned
            std::vector<std::int64_t> vals;
            vals.reserve(c.scope.size());
            for (const std::size_t idx : c.scope) {
                vals.push_back(assign[idx]);
            }
            if (!c.allowed(std::span<const std::int64_t>(vals))) {
                return false;
            }
        }
    }
    return true;
}

// Verifies that a COMPLETE assignment satisfies every constraint. Used as an internal
// correctness guard on returned solutions (a failure here would be a solver bug).
[[nodiscard]] auto satisfies_all(const Csp& csp, const std::vector<std::int64_t>& assign)
    -> bool {
    for (const auto& bc : csp.binary) {
        if (!bc.allowed(assign[bc.x], assign[bc.y])) {
            return false;
        }
    }
    for (const auto& c : csp.general) {
        std::vector<std::int64_t> vals;
        vals.reserve(c.scope.size());
        for (const std::size_t idx : c.scope) {
            vals.push_back(assign[idx]);
        }
        if (!c.allowed(std::span<const std::int64_t>(vals))) {
            return false;
        }
    }
    return true;
}

// Plain backtracking over the static variable order. Fills `assign` and returns true on the
// first complete, consistent extension of the current prefix.
[[nodiscard]] auto backtrack_rec(const Csp& csp, std::size_t depth,
                                 std::vector<std::int64_t>& assign, NodeBudget& budget) -> bool {
    if (depth == csp.domains.size()) {
        return true;
    }
    for (const std::int64_t v : csp.domains[depth]) {  // ascending → lexicographic-first search
        if (!budget.take()) {
            return false;
        }
        assign[depth] = v;
        if (ok_activated(csp, assign, depth, depth) &&
            backtrack_rec(csp, depth + 1, assign, budget)) {
            return true;
        }
    }
    return false;
}

using Found = Result<std::optional<std::vector<std::int64_t>>>;

[[nodiscard]] auto search_first_static(const Csp& csp, std::uint64_t node_budget) -> Found {
    std::vector<std::int64_t> assign(csp.domains.size(), 0);
    NodeBudget budget{node_budget};
    if (backtrack_rec(csp, 0, assign, budget)) {
        return std::optional{std::move(assign)};
    }
    if (budget.spent) {
        return make_error<std::optional<std::vector<std::int64_t>>>(MathError::not_converged);
    }
    return std::optional<std::vector<std::int64_t>>{};
}

// Forward-checking prune: with variables 0..depth assigned (depth just bound to
// assign[depth]), filter every future variable's domain in `domains` down to the values
// still consistent with the assigned prefix. Returns false if any future domain empties.
[[nodiscard]] auto fc_prune(const Csp& csp, const std::vector<std::int64_t>& assign,
                            std::size_t depth,
                            std::vector<std::vector<std::int64_t>>& domains) -> bool {
    const std::size_t n = domains.size();
    for (std::size_t f = depth + 1; f < n; ++f) {
        std::vector<std::int64_t> kept;
        kept.reserve(domains[f].size());
        for (const std::int64_t b : domains[f]) {
            bool ok = true;
            // Binary constraints between f and the just-assigned variable `depth`. Earlier
            // assignments were already reflected in the inherited (pruned) domains, so it
            // suffices to test against `depth`.
            for (const auto& bc : csp.binary) {
                // The two orientations are mutually exclusive here: f > depth, so a single
                // constraint cannot have f and depth on both sides at once. Naming them makes
                // that plain and keeps the two directions symmetric.
                const bool forward = bc.x == f && bc.y == depth;
                const bool backward = bc.y == f && bc.x == depth;
                if (!forward && !backward) {
                    continue;
                }
                const bool permitted =
                    forward ? bc.allowed(b, assign[depth]) : bc.allowed(assign[depth], b);
                if (!permitted) {
                    ok = false;
                    break;
                }
            }
            // General constraints for which f is the ONLY unassigned variable can also be
            // checked now (every other scope member is already bound).
            if (ok) {
                for (const auto& c : csp.general) {
                    bool has_f = false;
                    bool others_assigned = true;
                    for (const std::size_t idx : c.scope) {
                        if (idx == f) {
                            has_f = true;
                        } else if (idx > depth) {
                            others_assigned = false;
                        }
                    }
                    if (has_f && others_assigned) {
                        std::vector<std::int64_t> vals;
                        vals.reserve(c.scope.size());
                        for (const std::size_t idx : c.scope) {
                            vals.push_back(idx == f ? b : assign[idx]);
                        }
                        if (!c.allowed(std::span<const std::int64_t>(vals))) {
                            ok = false;
                            break;
                        }
                    }
                }
            }
            if (ok) {
                kept.push_back(b);
            }
        }
        if (kept.empty()) {
            return false;  // dead end: a future variable has no legal value
        }
        domains[f] = std::move(kept);
    }
    return true;
}

// Forward-checking backtracking over the static variable order (see the header note on why
// MRV is intentionally not used). `domains` carries the progressively pruned live domains.
[[nodiscard]] auto fc_rec(const Csp& csp, std::size_t depth, std::vector<std::int64_t>& assign,
                          std::vector<std::vector<std::int64_t>>& domains, NodeBudget& budget)
    -> bool {
    if (depth == domains.size()) {
        return true;
    }
    for (const std::int64_t v : domains[depth]) {  // pruned domain, still ascending
        if (!budget.take()) {
            return false;
        }
        assign[depth] = v;
        if (!ok_activated(csp, assign, depth, depth)) {
            continue;
        }
        std::vector<std::vector<std::int64_t>> next = domains;  // private copy for this branch
        next[depth] = {v};
        if (fc_prune(csp, assign, depth, next) &&
            fc_rec(csp, depth + 1, assign, next, budget)) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] auto search_first_fc(const Csp& csp, std::uint64_t node_budget) -> Found {
    std::vector<std::int64_t> assign(csp.domains.size(), 0);
    std::vector<std::vector<std::int64_t>> domains = csp.domains;
    NodeBudget budget{node_budget};
    if (fc_rec(csp, 0, assign, domains, budget)) {
        return std::optional{std::move(assign)};
    }
    if (budget.spent) {
        return make_error<std::optional<std::vector<std::int64_t>>>(MathError::not_converged);
    }
    return std::optional<std::vector<std::int64_t>>{};
}

// Enumerates consistent complete assignments, incrementing `count`, stopping early once the
// (non-zero) `limit` is reached.
auto count_rec(const Csp& csp, std::size_t depth, std::vector<std::int64_t>& assign,
               std::uint64_t limit, std::uint64_t& count, NodeBudget& budget) -> void {
    if (limit != 0 && count >= limit) {
        return;
    }
    if (depth == csp.domains.size()) {
        ++count;
        return;
    }
    for (const std::int64_t v : csp.domains[depth]) {
        if (!budget.take()) {
            return;
        }
        assign[depth] = v;
        if (ok_activated(csp, assign, depth, depth)) {
            count_rec(csp, depth + 1, assign, limit, count, budget);
            if (limit != 0 && count >= limit) {
                return;
            }
        }
    }
}

auto ac3(const Csp& csp) -> Result<std::optional<std::vector<std::vector<std::int64_t>>>> {
    using Ret = std::optional<std::vector<std::vector<std::int64_t>>>;
    if (const auto err = csp_validate(csp)) {
        return make_error<Ret>(*err);
    }

    std::vector<std::vector<std::int64_t>> domains = csp.domains;

    // Each binary constraint contributes two directed arcs; `rev` records which endpoint is
    // being revised so allowed(x, y) is evaluated with the values in the right slots.
    struct Arc {
        std::size_t ci;
        bool rev;
        std::size_t from;
        std::size_t to;
    };
    std::vector<Arc> arcs;
    arcs.reserve(csp.binary.size() * 2);
    for (std::size_t ci = 0; ci < csp.binary.size(); ++ci) {
        const auto& bc = csp.binary[ci];
        arcs.push_back(Arc{ci, false, bc.x, bc.y});
        arcs.push_back(Arc{ci, true, bc.y, bc.x});
    }

    // FIFO worklist seeded in arc-index order; `queued` prevents duplicate enqueues. Both the
    // seed order and the re-queue scan below run in ascending arc index, so the fixed point
    // reached is independent of any scheduling — the determinism guarantee.
    std::deque<std::size_t> work;
    std::vector<char> queued(arcs.size(), 0);
    for (std::size_t i = 0; i < arcs.size(); ++i) {
        work.push_back(i);
        queued[i] = 1;
    }

    while (!work.empty()) {
        const std::size_t idx = work.front();
        work.pop_front();
        queued[idx] = 0;
        const Arc arc = arcs[idx];
        const auto& bc = csp.binary[arc.ci];

        // Revise D[from]: keep a only if some b in D[to] supports it under the constraint.
        std::vector<std::int64_t> kept;
        kept.reserve(domains[arc.from].size());
        bool changed = false;
        for (const std::int64_t a : domains[arc.from]) {
            bool supported = false;
            for (const std::int64_t b : domains[arc.to]) {
                const bool ok = arc.rev ? bc.allowed(b, a) : bc.allowed(a, b);
                if (ok) {
                    supported = true;
                    break;
                }
            }
            if (supported) {
                kept.push_back(a);
            } else {
                changed = true;
            }
        }

        if (changed) {
            domains[arc.from] = std::move(kept);
            if (domains[arc.from].empty()) {
                return Ret{std::nullopt};  // arc-inconsistent: a valid empty (not an error)
            }
            // Re-queue every arc that reads INTO `from` (its neighbours may lose support),
            // except the reverse arc of THIS SAME constraint. The classic "skip Xj"
            // optimisation is sound only per-constraint: a value was dropped from D[from]
            // because it had no support under constraint `arc.ci`, so it cannot have been the
            // support for any value under that same constraint's reverse arc. It CAN, however,
            // have supported a value under a *different* constraint on the same ordered pair,
            // so we must exclude only the same-constraint reverse (arc.ci, from<->to), not
            // every arc coming from `arc.to` — otherwise AC-3 can return non-arc-consistent
            // domains when two binary constraints share a variable pair.
            for (std::size_t k = 0; k < arcs.size(); ++k) {
                // A constraint of a variable with itself has no reverse arc to spare.
                const bool same_constraint_reverse =
                    arc.from != arc.to && arcs[k].ci == arc.ci && arcs[k].from == arc.to;
                if (arcs[k].to == arc.from && !same_constraint_reverse && queued[k] == 0) {
                    work.push_back(k);
                    queued[k] = 1;
                }
            }
        }
    }

    return Ret{std::move(domains)};
}

namespace {

[[nodiscard]] auto search_validate(const Csp& csp) -> std::optional<MathError> {
    if (const auto error = csp_validate(csp)) {
        return error;
    }
    if (csp.domains.size() > kMaxCspVariables) {
        return MathError::not_implemented;  // the search recurses once a variable
    }
    return std::nullopt;
}

// A returned assignment must satisfy every constraint.
[[nodiscard]] auto checked(const Csp& csp, Found found) -> Found {
    if (found && *found && !satisfies_all(csp, **found)) {
        return make_error<std::optional<std::vector<std::int64_t>>>(MathError::undefined_value);
    }
    return found;
}

}  // namespace

auto backtracking_search(const Csp& csp, std::uint64_t node_budget)
    -> Result<std::optional<std::vector<std::int64_t>>> {
    using Ret = std::optional<std::vector<std::int64_t>>;
    if (const auto err = search_validate(csp)) {
        return make_error<Ret>(*err);
    }
    return checked(csp, search_first_static(csp, node_budget));
}

auto backtracking_search_fc(const Csp& csp, std::uint64_t node_budget)
    -> Result<std::optional<std::vector<std::int64_t>>> {
    using Ret = std::optional<std::vector<std::int64_t>>;
    if (const auto err = search_validate(csp)) {
        return make_error<Ret>(*err);
    }
    return checked(csp, search_first_fc(csp, node_budget));
}

auto solution_count(const Csp& csp, std::uint64_t limit, std::uint64_t node_budget)
    -> Result<std::uint64_t> {
    if (const auto err = search_validate(csp)) {
        return make_error<std::uint64_t>(*err);
    }
    std::vector<std::int64_t> assign(csp.domains.size(), 0);
    std::uint64_t count = 0;
    NodeBudget budget{node_budget};
    count_rec(csp, 0, assign, limit, count, budget);
    if (budget.spent) {
        return make_error<std::uint64_t>(MathError::not_converged);
    }
    return count;
}

auto parallel_search(const Csp& csp, std::uint64_t node_budget)
    -> Result<std::optional<std::vector<std::int64_t>>> {
    using Ret = std::optional<std::vector<std::int64_t>>;
    if (const auto err = search_validate(csp)) {
        return make_error<Ret>(*err);
    }

    const std::vector<std::int64_t>& d0 = csp.domains.front();

    // Each worker is a pure function of its first-variable value: it copies the CSP (sharing
    // nothing mutable) and solves the subtree with variable 0 fixed.
    const std::vector<Found> results = nimblecas::parallel::transform_index(
        d0.size(), [&csp, &d0, node_budget](std::size_t j) -> Found {
            Csp sub = csp;
            sub.domains.front() = {d0.at(j)};
            return search_first_static(sub, node_budget);
        });

    // In index order: an earlier value that ran out leaves "first" unknown.
    for (const Found& candidate : results) {
        if (!candidate || *candidate) {
            return checked(csp, candidate);
        }
    }
    return Ret{std::nullopt};
}

// ---------------------------------------------------------------------------
// The declarative layer.
// ---------------------------------------------------------------------------

namespace {

// Adds two non-negative bounds, saturating at INT64_MAX rather than wrapping. Used only by
// the validation-time overflow analysis, where saturation means "certainly too big".
[[nodiscard]] auto add_bound(std::int64_t a, std::int64_t b) noexcept -> std::int64_t {
    if (a > std::numeric_limits<std::int64_t>::max() - b) {
        return std::numeric_limits<std::int64_t>::max();
    }
    return a + b;
}

// The largest |coef * value| over a domain, or nullopt if it cannot fit in std::int64_t.
// Computed by division rather than by multiplying and inspecting the result, because the
// multiplication that overflows is itself undefined behaviour.
[[nodiscard]] auto term_bound(std::int64_t coef, const std::vector<std::int64_t>& domain)
    -> std::optional<std::int64_t> {
    if (coef == 0) {
        return std::int64_t{0};
    }
    // |INT64_MIN| is not representable; treat it as the overflow it certainly is.
    if (coef == std::numeric_limits<std::int64_t>::min()) {
        return std::nullopt;
    }
    const std::int64_t abs_coef = coef < 0 ? -coef : coef;
    std::int64_t max_abs_value = 0;
    for (const std::int64_t v : domain) {
        if (v == std::numeric_limits<std::int64_t>::min()) {
            return std::nullopt;
        }
        max_abs_value = std::max(max_abs_value, v < 0 ? -v : v);
    }
    if (max_abs_value > std::numeric_limits<std::int64_t>::max() / abs_coef) {
        return std::nullopt;
    }
    return abs_coef * max_abs_value;
}

// Whether `a - b` is representable for every a in `x` and b in `y`, AND whether the negation
// of that difference is too.
//
// The second half matters as much as the first: `abs_diff_ne` takes the magnitude of the
// difference by negating it when it is negative, and INT64_MIN has no positive counterpart, so
// a difference of exactly INT64_MIN would be undefined behaviour at the point it is negated
// rather than at the point it is computed.
[[nodiscard]] auto difference_fits(const std::vector<std::int64_t>& x,
                                   const std::vector<std::int64_t>& y) -> bool {
    const auto [x_lo, x_hi] = std::ranges::minmax(x);
    const auto [y_lo, y_hi] = std::ranges::minmax(y);
    // The extremes of the difference are (max x - min y) and (min x - max y); if both are
    // representable then every difference between them is. Each is tested without performing
    // the subtraction that might overflow.
    if (y_lo < 0 && x_hi > std::numeric_limits<std::int64_t>::max() + y_lo) {
        return false;  // max x - min y overflows upward
    }
    if (y_hi > 0 && x_lo < std::numeric_limits<std::int64_t>::min() + y_hi) {
        return false;  // min x - max y overflows downward
    }
    // Both extremes are now known representable, so this subtraction is itself safe. Exclude a
    // smallest difference of exactly INT64_MIN, which has no positive counterpart to negate --
    // and since INT64_MIN is the least value there is, no other difference can reach it either.
    return (x_lo - y_hi) != std::numeric_limits<std::int64_t>::min();
}

}  // namespace

auto fixed_arity(ConstraintKind kind) noexcept -> std::optional<std::size_t> {
    switch (kind) {
        case ConstraintKind::not_equal:
        case ConstraintKind::equal:
        case ConstraintKind::less_equal:
        case ConstraintKind::abs_diff_ne:
            return std::size_t{2};
        case ConstraintKind::all_different:
        case ConstraintKind::linear_eq:
        case ConstraintKind::linear_le:
        case ConstraintKind::table_allowed:
            return std::nullopt;
    }
    return std::nullopt;
}

auto validate(const WireCsp& w) -> Result<void> {
    const std::size_t n = w.domains.size();
    if (n == 0) {
        return make_error<void>(MathError::domain_error);  // empty variable set
    }
    for (const auto& dom : w.domains) {
        if (dom.empty() || !strictly_increasing(dom)) {
            return make_error<void>(MathError::domain_error);
        }
    }
    for (const auto& c : w.constraints) {
        if (c.scope.size() < 2) {
            return make_error<void>(MathError::domain_error);  // no constraint below arity 2
        }
        if (const auto want = fixed_arity(c.kind); want.has_value() && c.scope.size() != *want) {
            return make_error<void>(MathError::domain_error);  // wrong arity for this kind
        }
        for (const std::size_t idx : c.scope) {
            if (idx >= n) {
                return make_error<void>(MathError::domain_error);  // scope out of range
            }
        }
        // A repeated variable in one scope would make the constraint's reading depend on which
        // occurrence a solver bound first. Refuse it rather than silently pick a reading.
        auto sorted = c.scope;
        std::ranges::sort(sorted);
        if (std::ranges::adjacent_find(sorted) != sorted.end()) {
            return make_error<void>(MathError::domain_error);  // duplicate variable in scope
        }
        switch (c.kind) {
            case ConstraintKind::not_equal:
            case ConstraintKind::equal:
            case ConstraintKind::all_different:
                if (!c.params.empty()) {
                    return make_error<void>(MathError::domain_error);  // takes no parameters
                }
                break;
            case ConstraintKind::less_equal:
            case ConstraintKind::abs_diff_ne: {
                if (c.params.size() != 1) {
                    return make_error<void>(MathError::domain_error);  // takes exactly one
                }
                // Both kinds evaluate `values[0] - values[1]`, and both negate: `less_equal`
                // compares against -k, and `abs_diff_ne` negates the difference to take its
                // magnitude. Signed overflow in any of those is undefined behaviour in the
                // evaluator and a wrong answer in emitted code, where there is nowhere to
                // report it. As with the linear kinds, the check happens ONCE here so that
                // evaluation -- in a search inner loop, and in generated CUDA -- never has to.
                if (c.params[0] == std::numeric_limits<std::int64_t>::min()) {
                    return make_error<void>(MathError::overflow);  // -k is not representable
                }
                if (!difference_fits(w.domains[c.scope[0]], w.domains[c.scope[1]])) {
                    return make_error<void>(MathError::overflow);
                }
                break;
            }
            case ConstraintKind::linear_eq:
            case ConstraintKind::linear_le: {
                if (c.params.size() != c.scope.size() + 1) {
                    return make_error<void>(MathError::domain_error);  // coefficients, then rhs
                }
                // Bound the weighted sum ONCE here, so evaluation never has to.
                std::int64_t bound = 0;
                for (const auto i : std::views::iota(std::size_t{0}, c.scope.size())) {
                    const auto t = term_bound(c.params[i], w.domains[c.scope[i]]);
                    if (!t.has_value()) {
                        return make_error<void>(MathError::overflow);
                    }
                    bound = add_bound(bound, *t);
                }
                // Saturation means the accumulator itself could leave int64's range.
                //
                // The right-hand side deliberately does NOT enter this bound. `holds` compares
                // the finished sum against it with `==` or `<=` and never forms `sum - rhs`, so
                // an rhs of any magnitude is harmless. Folding |rhs| in here would refuse
                // perfectly safe constraints -- a weighted sum bounded by 20 tested against an
                // rhs near INT64_MAX is trivially decidable, and rejecting it would be a false
                // refusal rather than a conservative one.
                if (bound == std::numeric_limits<std::int64_t>::max()) {
                    return make_error<void>(MathError::overflow);
                }
                break;
            }
            case ConstraintKind::table_allowed: {
                if (c.params.empty() || c.params.size() % c.scope.size() != 0) {
                    return make_error<void>(MathError::domain_error);  // ragged tuple table
                }
                break;
            }
        }
    }
    return {};
}

auto holds(const WireConstraint& c, std::span<const std::int64_t> values) -> bool {
    if (values.size() != c.scope.size()) {
        return false;  // a shape fault cannot be "satisfied"
    }
    switch (c.kind) {
        case ConstraintKind::not_equal:
            return values[0] != values[1];
        case ConstraintKind::equal:
            return values[0] == values[1];
        case ConstraintKind::less_equal:
            return values[0] - values[1] <= -c.params[0];
        case ConstraintKind::abs_diff_ne: {
            const std::int64_t d = values[0] - values[1];
            return (d < 0 ? -d : d) != c.params[0];
        }
        case ConstraintKind::all_different: {
            for (const auto i : std::views::iota(std::size_t{0}, values.size())) {
                for (const auto j : std::views::iota(i + 1, values.size())) {
                    if (values[i] == values[j]) {
                        return false;
                    }
                }
            }
            return true;
        }
        case ConstraintKind::linear_eq:
        case ConstraintKind::linear_le: {
            std::int64_t sum = 0;  // validate() has already proved this cannot overflow
            for (const auto i : std::views::iota(std::size_t{0}, values.size())) {
                sum += c.params[i] * values[i];
            }
            const std::int64_t rhs = c.params.back();
            return c.kind == ConstraintKind::linear_eq ? sum == rhs : sum <= rhs;
        }
        case ConstraintKind::table_allowed: {
            const std::size_t width = c.scope.size();
            for (std::size_t row = 0; row + width <= c.params.size(); row += width) {
                bool match = true;
                for (const auto k : std::views::iota(std::size_t{0}, width)) {
                    if (c.params[row + k] != values[k]) {
                        match = false;
                        break;
                    }
                }
                if (match) {
                    return true;
                }
            }
            return false;
        }
    }
    return false;
}

auto as_csp(const WireCsp& w) -> Result<Csp> {
    if (auto ok = validate(w); !ok.has_value()) {
        return make_error<Csp>(ok.error());
    }
    Csp out;
    out.domains = w.domains;
    for (const auto& c : w.constraints) {
        // all_different IS pairwise not-equal. Expanding it into binary constraints gives AC-3
        // -- which propagates over binary constraints only -- something to prune with; leaving
        // it general would be semantically identical and strictly weaker.
        if (c.kind == ConstraintKind::all_different) {
            for (const auto i : std::views::iota(std::size_t{0}, c.scope.size())) {
                for (const auto j : std::views::iota(i + 1, c.scope.size())) {
                    out.binary.push_back(BinaryConstraint{
                        .x = c.scope[i],
                        .y = c.scope[j],
                        .allowed = [](std::int64_t a, std::int64_t b) { return a != b; }});
                }
            }
            continue;
        }
        if (c.scope.size() == 2) {
            out.binary.push_back(
                BinaryConstraint{.x = c.scope[0],
                                 .y = c.scope[1],
                                 .allowed = [c](std::int64_t a, std::int64_t b) {
                                     const std::array<std::int64_t, 2> vals{a, b};
                                     return holds(c, std::span<const std::int64_t>(vals));
                                 }});
            continue;
        }
        out.general.push_back(Constraint{
            .scope = c.scope,
            .allowed = [c](std::span<const std::int64_t> vals) { return holds(c, vals); }});
    }
    return out;
}

auto prefix_count(const WireCsp& w, std::size_t fixed_vars) -> Result<std::uint64_t> {
    if (auto ok = validate(w); !ok.has_value()) {
        return make_error<std::uint64_t>(ok.error());
    }
    if (fixed_vars > w.domains.size()) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    std::uint64_t total = 1;
    for (const auto i : std::views::iota(std::size_t{0}, fixed_vars)) {
        const auto size = static_cast<std::uint64_t>(w.domains[i].size());
        if (total > std::numeric_limits<std::uint64_t>::max() / size) {
            return make_error<std::uint64_t>(MathError::overflow);
        }
        total *= size;
    }
    return total;
}

auto prefix_assignment(const WireCsp& w, std::size_t fixed_vars, std::uint64_t index)
    -> Result<std::vector<std::int64_t>> {
    using Ret = std::vector<std::int64_t>;
    const auto total = prefix_count(w, fixed_vars);
    if (!total.has_value()) {
        return make_error<Ret>(total.error());
    }
    if (index >= *total) {
        return make_error<Ret>(MathError::domain_error);
    }
    // Mixed-radix decode with the LAST fixed variable varying fastest, so ascending index
    // enumerates the prefixes in ascending lexicographic order -- the same order the serial
    // search visits them in, which is what makes "lowest index wins" the right merge rule.
    Ret out(fixed_vars, 0);
    std::uint64_t rest = index;
    for (const auto i : std::views::iota(std::size_t{0}, fixed_vars) | std::views::reverse) {
        const auto size = static_cast<std::uint64_t>(w.domains[i].size());
        out[i] = w.domains[i][static_cast<std::size_t>(rest % size)];
        rest /= size;
    }
    return out;
}

auto restrict_prefix(const WireCsp& w, std::span<const std::int64_t> assignment)
    -> Result<WireCsp> {
    if (auto ok = validate(w); !ok.has_value()) {
        return make_error<WireCsp>(ok.error());
    }
    if (assignment.size() > w.domains.size()) {
        return make_error<WireCsp>(MathError::domain_error);
    }
    WireCsp out = w;
    for (const auto i : std::views::iota(std::size_t{0}, assignment.size())) {
        const auto& dom = w.domains[i];
        if (std::ranges::find(dom, assignment[i]) == dom.end()) {
            return make_error<WireCsp>(MathError::domain_error);  // value not in that domain
        }
        out.domains[i] = {assignment[i]};
    }
    return out;
}

}  // namespace nimblecas
