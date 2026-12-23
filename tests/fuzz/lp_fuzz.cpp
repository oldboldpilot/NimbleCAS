// Fuzz tests for nimblecas.lp (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The answer is compared with every vertex of the region, found here by solving each choice of
// n tight constraints over the big rationals. A region with x >= 0 has a vertex, so a bounded
// maximum is at one; and it is unbounded exactly when a direction d >= 0 of entries summing to
// 1, with A d <= 0, has c . d > 0.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.lp;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

using Vec = std::vector<Rational>;
using Big = std::vector<BigRational>;

auto widen(const Rational& r) -> BigRational {
    return BigRationalPoly::from_ratpoly(RationalPoly::constant(r)).coefficient(0);
}

// a . x <= rhs
struct Half {
    Big a;
    BigRational rhs;
};

auto dot(const Big& a, const Big& x) -> BigRational {
    BigRational sum;
    auto other = x.begin();
    for (const BigRational& v : a) {
        sum = sum.add(v.multiply(*other++));
    }
    return sum;
}

// The solution of the square system, when it has exactly one.
auto solve(std::vector<Half> rows) -> std::optional<Big> {
    const std::size_t n = rows.size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        while (p < n && rows.at(p).a.at(k).is_zero()) {
            ++p;
        }
        if (p == n) {
            return std::nullopt;
        }
        std::swap(rows.at(p), rows.at(k));
        for (std::size_t i = 0; i < n; ++i) {
            if (i == k || rows.at(i).a.at(k).is_zero()) {
                continue;
            }
            const BigRational f = *rows.at(i).a.at(k).divide(rows.at(k).a.at(k));
            for (std::size_t j = 0; j < n; ++j) {
                rows.at(i).a.at(j) = rows.at(i).a.at(j).subtract(f.multiply(rows.at(k).a.at(j)));
            }
            rows.at(i).rhs = rows.at(i).rhs.subtract(f.multiply(rows.at(k).rhs));
        }
    }
    Big x;
    for (std::size_t k = 0; k < n; ++k) {
        x.push_back(*rows.at(k).rhs.divide(rows.at(k).a.at(k)));
    }
    return x;
}

// The greatest c . x over the vertices of the rows that satisfy all of them.
auto best(const std::vector<Half>& rows, const Big& c) -> std::optional<BigRational> {
    std::optional<BigRational> out;
    for (std::uint64_t mask = 0; mask < (std::uint64_t{1} << rows.size()); ++mask) {
        if (static_cast<std::size_t>(std::popcount(mask)) != c.size()) {
            continue;
        }
        std::vector<Half> tight;
        std::uint64_t bits = mask;
        for (const Half& h : rows) {
            if (bits % 2 != 0) {
                tight.push_back(h);
            }
            bits /= 2;
        }
        const auto x = solve(std::move(tight));
        if (!x || !std::ranges::all_of(rows, [&](const Half& h) {
                return dot(h.a, *x).subtract(h.rhs).sign() <= 0;
            })) {
            continue;
        }
        const BigRational value = dot(c, *x);
        if (!out || value.subtract(*out).sign() > 0) {
            out = value;
        }
    }
    return out;
}

auto at(const Vec& pool, std::size_t i) -> Rational {
    return *std::next(pool.begin(), static_cast<std::ptrdiff_t>(i % pool.size()));
}

auto vertices(const Vec& pool, const Vec& bounds, std::size_t m, std::size_t n)
    -> fuzz::Verdict {
    std::vector<Vec> a;
    Vec b;
    Vec c;
    for (std::size_t i = 0; i < m; ++i) {
        Vec row;
        for (std::size_t j = 0; j < n; ++j) {
            row.push_back(at(pool, i * 5 + j));
        }
        a.push_back(std::move(row));
        const Rational r = at(bounds, i);
        const auto positive = r.numerator() < 0 ? r.negate() : Result<Rational>{r};
        if (!positive) {
            return fuzz::skip();
        }
        b.push_back(*positive);
    }
    for (std::size_t j = 0; j < n; ++j) {
        c.push_back(at(pool, m * 5 + j));
    }
    const auto got = maximize(a, b, c);
    if (!got) {
        return got == std::unexpected(MathError::overflow) ? fuzz::skip()
                                                           : fuzz::Verdict{"refused"};
    }
    Big objective;
    for (const Rational& v : c) {
        objective.push_back(widen(v));
    }
    std::vector<Half> region;
    std::vector<Half> cone;
    auto bound = b.begin();
    for (const Vec& row : a) {
        Half h;
        for (const Rational& v : row) {
            h.a.push_back(widen(v));
        }
        cone.push_back(h);
        h.rhs = widen(*bound++);
        region.push_back(std::move(h));
    }
    Half upper{Big(n, BigRational::from_int(1)), BigRational::from_int(1)};
    Half lower{Big(n, BigRational::from_int(-1)), BigRational::from_int(-1)};
    cone.push_back(upper);
    cone.push_back(lower);
    for (std::size_t j = 0; j < n; ++j) {
        Half h{Big(n), {}};
        h.a.at(j) = BigRational::from_int(-1);
        region.push_back(h);
        cone.push_back(std::move(h));
    }
    const auto ray = best(cone, objective);
    const bool unbounded = ray && ray->sign() > 0;
    if ((got->status == LpStatus::unbounded) != unbounded) {
        return "boundedness";
    }
    if (unbounded) {
        return got->solution.empty() ? fuzz::pass() : fuzz::Verdict{"a solution"};
    }
    Big x;
    for (const Rational& v : got->solution) {
        x.push_back(widen(v));
    }
    const auto want = best(region, objective);
    const bool feasible = x.size() == n && std::ranges::all_of(region, [&](const Half& h) {
                              return dot(h.a, x).subtract(h.rhs).sign() <= 0;
                          });
    return want && feasible && dot(objective, x) == *want && widen(got->value) == *want
               ? fuzz::pass()
               : fuzz::Verdict{"not the maximum"};
}

auto run(const std::vector<Vec>& a, const Vec& b, const Vec& c)
    -> Result<std::pair<std::string, std::size_t>> {
    return maximize(a, b, c).transform([](const LpSolution& s) {
        return std::pair{s.value.to_string() +
                             (s.status == LpStatus::optimal ? " optimal" : " unbounded"),
                         s.solution.size()};
    });
}

}  // namespace

auto main() -> int {
    const auto entry = fuzz::mixed(fuzz::small_rationals(4), fuzz::rationals(), 0.1);
    const auto pool = fuzz::vectors_of(entry, 1, 20);
    const auto rows = fuzz::mapped(fuzz::integers(0, 3),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto columns = fuzz::mapped(fuzz::integers(1, 3),
                                      [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto vector = fuzz::vectors_of(entry, 0, 3);
    const auto matrix = fuzz::vectors_of(vector, 0, 3);
    return fuzz::Suite("fuzz: nimblecas.lp", 250)
        .function("maximize", run, matrix, vector, vector)
        .law("vertices", vertices, pool, pool, rows, columns)
        .run();
}
