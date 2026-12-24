// Fuzz tests for nimblecas.conic_programming (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Programs built around a known optimum, programs with drawn numbers whose answer of any kind is checked from its
// certificate alone, linear programs against the exact simplex method, and traces against eigenvalues.

import std;
import nimblecas.core;
import nimblecas.conic_programming;
import nimblecas.fuzz;
import nimblecas.lp;
import nimblecas.ratpoly.rational;
import nimblecas.statbase;

using namespace nimblecas;

namespace {

using Vector = std::vector<double>;

auto dot(std::span<const double> a, std::span<const double> b) -> double {
    return std::transform_reduce(a.begin(), a.end(), b.begin(), 0.0);
}
auto largest(std::span<const double> x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
}
auto trace(const RealMatrix& a, const RealMatrix& b) -> double {
    double sum = 0.0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        sum += dot(a.row(i), b.row(i));
    }
    return sum;
}
auto add(RealMatrix& a, double factor, const RealMatrix& b) -> void {
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (auto [x, y] : std::views::zip(a.row(i), b.row(i))) {
            x += factor * y;
        }
    }
}
auto least_eigenvalue(const RealMatrix& a) -> double {
    return symmetric_eigen(a).transform([](const SymmetricEigen& s) { return s.values.back(); }).value_or(-std::numeric_limits<double>::infinity());
}

// Numbers for a program: small integers, so that equal rows and zeros occur, or reals.
class Draw {
public:
    explicit Draw(std::int64_t seed) : engine_(static_cast<std::uint64_t>(seed)), whole_(seed % 3 == 0) {}
    [[nodiscard]] auto number() -> double { return whole_ ? static_cast<double>(static_cast<std::int64_t>(engine_() % 7) - 3) : 3.0 * unit_(engine_); }
    [[nodiscard]] auto positive() -> double { return whole_ ? static_cast<double>(1 + engine_() % 3) : 0.2 + std::abs(3.0 * unit_(engine_)); }
    [[nodiscard]] auto below(std::size_t n) -> std::size_t { return static_cast<std::size_t>(engine_() % n); }
    [[nodiscard]] auto list(std::size_t n) -> Vector {
        Vector x(n);
        std::ranges::generate(x, [this] { return number(); });
        return x;
    }
    [[nodiscard]] auto matrix(std::size_t rows, std::size_t cols) -> RealMatrix {
        RealMatrix a(rows, cols);
        for (std::size_t i = 0; i < rows; ++i) {
            std::ranges::generate(a.row(i), [this] { return number(); });
        }
        return a;
    }
    [[nodiscard]] auto symmetric(std::size_t n) -> RealMatrix {
        const RealMatrix a = matrix(n, n);
        RealMatrix s = real_transpose(a);
        add(s, 1.0, a);
        return s;
    }

private:
    std::mt19937_64 engine_;
    bool whole_;
    std::uniform_real_distribution<double> unit_{-1.0, 1.0};
};

// The constraints without their constant parts and without the objective.
auto shapes(Draw& draw, std::size_t n) -> ConicProgram {
    ConicProgram p{.objective = Vector(n)};
    const std::size_t rows = draw.below(5);
    p.g = draw.matrix(rows, n);
    p.bound = Vector(rows);
    for (std::size_t k = draw.below(3); k > 0; --k) {
        const std::size_t size = draw.below(4);
        p.norms.push_back({.a = draw.matrix(size, n), .b = Vector(size), .c = draw.list(n), .d = 0.0});
    }
    for (std::size_t k = draw.below(3); k > 0; --k) {
        const std::size_t order = 1 + draw.below(4);
        p.matrices.push_back({.constant = RealMatrix(order, order), .coefficients = {}});
        for (std::size_t j = 0; j < n; ++j) {
            p.matrices.back().coefficients.push_back(draw.symmetric(order));
        }
    }
    const std::size_t equations = draw.below(n);
    p.e = draw.matrix(equations, n);
    p.value = Vector(equations);
    return p;
}

// What x and the multipliers say, computed from the program alone.
struct Audit {
    double violation = 0.0;       // of x
    double objective = 0.0;       // of x
    double dual_objective = 0.0;  // of the multipliers
    double slope = 0.0;           // of the Lagrangian
    double outside = 0.0;         // by how much the multipliers miss their cones
};
auto audit(const ConicProgram& p, const ConicSolution& s, const Vector& x, double constant, double weight) -> Audit {
    Audit out{.objective = dot(p.objective, x)};
    Vector slope(x.size());
    const auto miss = [&out](double v) { out.violation = std::max(out.violation, v); };
    const auto push = [&slope](double factor, std::span<const double> row) {
        for (auto [v, a] : std::views::zip(slope, row)) {
            v += factor * a;
        }
    };
    push(weight, p.objective);
    for (std::size_t i = 0; i < s.inequality_multipliers.size(); ++i) {
        const double z = s.inequality_multipliers[i];
        push(z, p.g.row(i));
        out.dual_objective -= z * p.bound[i];
        out.outside = std::max(out.outside, -z);
    }
    for (std::size_t i = 0; i < p.bound.size(); ++i) {
        miss(dot(p.g.row(i), x) - constant * p.bound[i]);
    }
    for (std::size_t i = 0; i < p.value.size(); ++i) {
        miss(std::abs(dot(p.e.row(i), x) - constant * p.value[i]));
        if (!s.equality_multipliers.empty()) {
            push(s.equality_multipliers[i], p.e.row(i));
            out.dual_objective -= s.equality_multipliers[i] * p.value[i];
        }
    }
    for (std::size_t k = 0; k < p.norms.size(); ++k) {
        const NormConstraint& c = p.norms[k];
        double square = 0.0;
        double dual_square = 0.0;
        for (std::size_t i = 0; i < c.b.size(); ++i) {
            const double v = dot(c.a.row(i), x) + constant * c.b[i];
            square += v * v;
            if (!s.norm_multipliers.empty()) {
                const double u = std::span{s.norm_multipliers[k]}.subspan(1)[i];
                dual_square += u * u;
                push(-u, c.a.row(i));
                out.dual_objective -= u * c.b[i];
            }
        }
        miss(std::sqrt(square) - dot(c.c, x) - constant * c.d);
        if (!s.norm_multipliers.empty()) {
            const double t = s.norm_multipliers[k].front();
            push(-t, c.c);
            out.dual_objective -= t * c.d;
            out.outside = std::max(out.outside, std::sqrt(dual_square) - t);
        }
    }
    for (std::size_t k = 0; k < p.matrices.size(); ++k) {
        const MatrixInequality& c = p.matrices[k];
        RealMatrix sum(c.constant.rows(), c.constant.rows());
        add(sum, constant, c.constant);
        for (const auto& [v, a] : std::views::zip(x, c.coefficients)) {
            add(sum, v, a);
        }
        miss(-least_eigenvalue(sum));
        if (!s.matrix_multipliers.empty()) {
            const RealMatrix& z = s.matrix_multipliers[k];
            for (auto [v, a] : std::views::zip(slope, c.coefficients)) {
                v -= trace(a, z);
            }
            out.dual_objective -= trace(c.constant, z);
            out.outside = std::max(out.outside, -least_eigenvalue(z));
        }
    }
    out.slope = largest(slope);
    return out;
}
auto terms(const ConicSolution& s) -> double {
    double sum = 1.0 + largest(s.x) + largest(s.inequality_multipliers) + largest(s.equality_multipliers);
    for (const Vector& z : s.norm_multipliers) {
        sum += largest(z);
    }
    for (const RealMatrix& z : s.matrix_multipliers) {
        sum += std::sqrt(trace(z, z));
    }
    return sum;
}
// Empty, or what is wrong with an answer of any kind.
auto fault(const ConicProgram& p, const ConicSolution& s) -> std::string {
    const double allowed = 1e-6 * terms(s);
    switch (s.status) {
        case ConicStatus::optimal: {
            const Audit a = audit(p, s, s.x, 1.0, 1.0);
            const double gap = std::abs(a.objective - a.dual_objective);
            if (a.violation > allowed || a.slope > allowed || a.outside > allowed || gap > allowed * terms(s)) {
                return std::format("optimal, but violation {:g}, slope {:g}, outside {:g}, gap {:g}", a.violation, a.slope, a.outside, gap);
            }
            if (std::abs(a.violation - s.violation) > 1e-10 * terms(s) || std::abs(a.slope - s.dual_violation) > 1e-10 * terms(s) ||
                std::abs(a.objective - s.objective) > 1e-10 * terms(s) || std::abs(gap - s.gap) > 1e-10 * terms(s) * terms(s)) {
                return "the numbers reported are not those of the point";
            }
            return {};
        }
        case ConicStatus::infeasible: {
            const Audit a = audit(p, s, Vector(p.objective.size()), 0.0, 0.0);
            // The weights add up to 0 <= -1.
            return s.x.empty() && std::abs(a.dual_objective - 1.0) < allowed && a.slope < allowed && a.outside < allowed
                       ? ""
                       : std::format("no certificate: {} slope {:g} outside {:g}", a.dual_objective, a.slope, a.outside);
        }
        case ConicStatus::unbounded: {
            const Audit a = audit(p, {}, s.ray, 0.0, 1.0);
            return s.x.empty() && std::abs(a.objective + 1.0) < 1e-9 && a.violation < 1e-6 * (1.0 + largest(s.ray))
                       ? ""
                       : std::format("no ray: {} violation {:g}", a.objective, a.violation);
        }
    }
    return "no status";
}

// x and multipliers are drawn first, complementary, and the constants and the objective made to fit.
auto planted(std::int64_t seed, std::int64_t unknowns) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(unknowns);
    Draw draw(seed);
    ConicProgram p = shapes(draw, n);
    const Vector x = draw.list(n);
    const auto push = [&p](double factor, std::span<const double> row) {
        for (auto [v, a] : std::views::zip(p.objective, row)) {
            v += factor * a;
        }
    };
    for (std::size_t i = 0; i < p.bound.size(); ++i) {
        const bool active = draw.below(2) == 0;
        p.bound[i] = dot(p.g.row(i), x) + (active ? 0.0 : draw.positive());
        push(active ? -draw.positive() : 0.0, p.g.row(i));
    }
    for (std::size_t i = 0; i < p.value.size(); ++i) {
        p.value[i] = dot(p.e.row(i), x);
        push(draw.number(), p.e.row(i));
    }
    for (NormConstraint& k : p.norms) {
        // The value at x is (|u|, u) with the multiplier t (|u|, -u), or it is inside and there is none.
        const Vector u = draw.list(k.b.size());
        const double size = std::sqrt(dot(u, u));
        const bool active = size > 0.0 && draw.below(2) == 0;
        const double t = active ? draw.positive() : 0.0;
        for (std::size_t i = 0; i < k.b.size(); ++i) {
            k.b[i] = u[i] - dot(k.a.row(i), x);
            push(-t * u[i], k.a.row(i));
        }
        k.d = size + (active ? 0.0 : draw.positive()) - dot(k.c, x);
        push(t * size, k.c);
    }
    for (MatrixInequality& k : p.matrices) {
        const std::size_t order = k.constant.rows();
        // The value at x and the multiplier have the same eigenvectors, those of a drawn matrix.
        const auto frame = symmetric_eigen(draw.symmetric(order));
        if (!frame) {
            return fuzz::skip();
        }
        RealMatrix z(order, order);
        for (std::size_t j = 0; j < order; ++j) {
            const Vector v = frame->vectors.column(j);
            const bool active = draw.below(2) == 0;
            RealMatrix part(order, order);
            for (std::size_t a = 0; a < order; ++a) {
                for (std::size_t b = 0; b < order; ++b) {
                    part.set(a, b, v[a] * v[b]);
                }
            }
            add(active ? z : k.constant, draw.positive(), part);
        }
        for (std::size_t j = 0; j < n; ++j) {
            add(k.constant, -x[j], k.coefficients[j]);
            p.objective[j] += trace(k.coefficients[j], z);
        }
    }
    const auto s = solve_conic(p);
    if (!s) {
        return std::format("no answer: {}", to_string_view(s.error()));
    }
    if (s->status != ConicStatus::optimal) {
        return std::format("there is an optimum {} at {}, not status {}; ray {}", dot(p.objective, x), x, static_cast<int>(s->status), s->ray);
    }
    if (const std::string wrong = fault(p, *s); !wrong.empty()) {
        return wrong;
    }
    const double known = dot(p.objective, x);
    if (std::abs(s->objective - known) > 1e-6 * (1.0 + largest(p.objective)) * terms(*s)) {
        return std::format("{} instead of {}", s->objective, known);
    }
    return fuzz::pass();
}
// Any numbers at all: whatever the answer, it proves itself.
auto proves(std::int64_t seed, std::int64_t unknowns) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(unknowns);
    Draw draw(seed);
    ConicProgram p = shapes(draw, n);
    p.objective = draw.list(n);
    p.bound = draw.list(p.bound.size());
    p.value = draw.list(p.value.size());
    for (NormConstraint& k : p.norms) {
        k.b = draw.list(k.b.size());
        k.d = draw.number();
    }
    for (MatrixInequality& k : p.matrices) {
        k.constant = draw.symmetric(k.constant.rows());
    }
    const auto s = solve_conic(p);
    if (!s) {
        const auto kind = s.transform([](const auto&) { return 0; });
        // Whole numbers make programs without a point inside, which have no answer about once in 2000.
        return seed % 3 == 0 && kind == std::unexpected(MathError::not_converged) ? fuzz::skip() : fuzz::Verdict{std::format("no answer: {}", to_string_view(s.error()))};
    }
    const std::string wrong = fault(p, *s);
    return wrong.empty() ? fuzz::pass() : fuzz::Verdict{wrong};
}
auto exact(const std::vector<std::int64_t>& numbers, std::int64_t rows, std::int64_t cols) -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(rows);
    const auto n = static_cast<std::size_t>(cols);
    std::size_t next = 0;
    const auto take = [&] {
        const std::int64_t v = numbers.at(next % numbers.size()) + static_cast<std::int64_t>(next % 5) - 2;
        ++next;
        return v;
    };
    ConicProgram p{.objective = Vector(n), .g = RealMatrix(m + n, n), .bound = Vector(m + n)};
    std::vector<std::vector<Rational>> a(m, std::vector<Rational>(n));
    std::vector<Rational> b(m);
    std::vector<Rational> c(n);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const std::int64_t v = take();
            a[i][j] = Rational::from_int(v);
            p.g.set(i, j, static_cast<double>(v));
        }
        const std::int64_t v = std::abs(take());
        b[i] = Rational::from_int(v);
        p.bound[i] = static_cast<double>(v);
    }
    for (std::size_t j = 0; j < n; ++j) {
        const std::int64_t v = take();
        c[j] = Rational::from_int(v);
        p.objective[j] = -static_cast<double>(v);
        p.g.row(m + j)[j] = -1.0;
    }
    const auto known = maximize(a, b, c);
    if (!known) {
        return fuzz::skip();
    }
    const auto s = solve_conic(p);
    if (!s) {
        return std::format("no answer: {}", to_string_view(s.error()));
    }
    if (const std::string wrong = fault(p, *s); !wrong.empty()) {
        return wrong;
    }
    if (known->status != LpStatus::optimal) {
        return s->status == ConicStatus::unbounded ? fuzz::pass() : fuzz::Verdict{"it has no bound"};
    }
    const double value = static_cast<double>(known->value.numerator()) / static_cast<double>(known->value.denominator());
    if (s->status != ConicStatus::optimal || std::abs(-s->objective - value) > 1e-7 * (1.0 + std::abs(value))) {
        return std::format("{} instead of {}", -s->objective, value);
    }
    return fuzz::pass();
}
// The least trace of cost X with trace(B X) = 1 for B = b' b + 1 is the least eigenvalue of the pencil; for B = 1 that of the cost.
auto eigenvalue(std::int64_t seed, std::int64_t order, double factor) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(order);
    Draw draw(seed);
    const RealMatrix cost = draw.symmetric(n);
    RealMatrix one(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        one.set(i, i, 1.0);
    }
    const auto s = minimize_trace({.cost = cost, .constraints = {one}, .values = {factor}});
    if (!s) {
        return std::format("no answer: {}", to_string_view(s.error()));
    }
    if (factor < 0.0) {
        return s->status == ConicStatus::infeasible ? fuzz::pass() : fuzz::Verdict{"a negative trace"};
    }
    const double known = factor * least_eigenvalue(cost);
    if (s->status != ConicStatus::optimal || std::abs(s->objective - known) > 1e-7 * (1.0 + std::abs(factor)) * (1.0 + largest(draw.list(1)))) {
        return std::format("{} instead of {}", s->objective, known);
    }
    if (std::abs(trace(one, s->x) - factor) > 1e-7 * (1.0 + factor) || s->violation > 1e-7 * (1.0 + factor) || least_eigenvalue(s->x) < -1e-7 * (1.0 + factor)) {
        return "x is not feasible";
    }
    return std::abs(factor * s->multipliers.front() - known) < 1e-6 * (1.0 + factor) ? fuzz::pass() : fuzz::Verdict{"the multiplier"};
}
// Numbers of any kind end in an answer with finite numbers or an error.
auto contract(const Vector& numbers, std::int64_t rows, std::int64_t cols, double tolerance) -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(rows);
    const auto n = static_cast<std::size_t>(cols);
    std::size_t next = 0;
    const auto take = [&] { return numbers.at(next++ % numbers.size()); };
    ConicProgram p{.objective = Vector(n), .g = RealMatrix(m, n), .bound = Vector(m)};
    std::ranges::generate(p.objective, take);
    std::ranges::generate(p.bound, take);
    for (std::size_t i = 0; i < m; ++i) {
        std::ranges::generate(p.g.row(i), take);
    }
    const auto s = solve_conic(p, {.tolerance = tolerance});
    if (!s) {
        return fuzz::pass();
    }
    const auto finite = [](const Vector& x) { return std::ranges::all_of(x, [](double v) { return std::isfinite(v); }); };
    return finite(s->x) && finite(s->ray) && finite(s->inequality_multipliers) && std::isfinite(s->objective) && std::isfinite(s->gap)
               ? fuzz::pass()
               : fuzz::Verdict{"not finite"};
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    using fuzz::vectors_of;
    const auto seeds = integers(0, 1'000'000'000);
    return fuzz::Suite("fuzz: nimblecas.conic_programming", 300)
        .law("planted", planted, seeds, integers(1, 5))
        .law("proves", proves, seeds, integers(1, 5))
        .law("exact", exact, vectors_of(integers(-6, 6), 1, 40), integers(1, 6), integers(1, 5))
        .law("eigenvalue", eigenvalue, seeds, integers(1, 6), reals(-1.0, 5.0))
        .law("contract", contract, vectors_of(fuzz::any_real(), 1, 12), integers(0, 3), integers(0, 3), reals(-1e-3, 0.02))
        .excluded("solve_conic", "planted, proves, exact and contract")
        .excluded("minimize_trace", "eigenvalue")
        .run();
}
