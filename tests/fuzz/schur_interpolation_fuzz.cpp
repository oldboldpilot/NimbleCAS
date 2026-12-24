// Fuzz tests for nimblecas.schur_interpolation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Whether there is a solution, and one alone, is decided here once more by the Pick matrix, eliminated exactly. Every solution has to have the
// given Taylor coefficients, exactly, and to be a function into the disc: its values on the circle and its Schur parameters are looked at.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.exact_complex;
import nimblecas.fuzz;
import nimblecas.schur_interpolation;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto over(std::int64_t re, std::int64_t im, std::int64_t d) -> ExactComplex {
    const auto part = [&](std::int64_t v) { return BigRational::make(BigInt::from_i64(v), BigInt::from_i64(d)).value_or(BigRational{}); };
    return {part(re), part(im)};
}
auto one() -> ExactComplex { return exact_complex(1); }
auto constant(const ExactComplex& c) -> ExactComplexPoly { return ExactComplexPoly{{c}}; }

struct Case {
    std::vector<DiscCondition> conditions;
    ExactComplexQuotient g;
    [[nodiscard]] auto to_string() const -> std::string {
        std::string out;
        for (const DiscCondition& c : conditions) {
            out += std::format("[{}:", c.point.to_string());
            for (const ExactComplex& v : c.taylor) {
                out += " " + v.to_string() + ",";
            }
            out += "] ";
        }
        return out + "g = " + g.numerator.to_string();
    }
};
// A point of the open disc with parts of the form n / 7.
auto inside(fuzz::Source& s) -> ExactComplex {
    while (true) {
        const auto x = static_cast<std::int64_t>(s.below(13)) - 6;
        const auto y = static_cast<std::int64_t>(s.below(13)) - 6;
        if (x * x + y * y < 49) {
            return over(x, y, 7);
        }
    }
}
// A finite Blaschke product of degree below 4 with a constant of modulus 1.
auto blaschke(fuzz::Source& s) -> ExactComplexQuotient {
    ExactComplexQuotient out{constant(over(3, 4, 5)), constant(one())};
    const std::uint64_t degree = s.below(4);
    for (std::uint64_t k = 0; k < degree; ++k) {
        const ExactComplex a = inside(s);
        out = {out.numerator * ExactComplexPoly{{-a, one()}}, out.denominator * ExactComplexPoly{{one(), -a.conjugate()}}};
    }
    return out;
}
// Conditions from a Blaschke product times 1, 1/2 or 101/100, or free ones.
auto cases(std::size_t most) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        Case c;
        const std::uint64_t kind = s.below(5);
        const ExactComplexQuotient b = blaschke(s);
        const ExactComplex factor = kind == 0 ? over(1, 0, 2) : kind == 1 ? over(101, 0, 100) : one();
        const std::uint64_t points = s.below(4) + 1;
        for (std::uint64_t k = 0; k < points; ++k) {
            DiscCondition d{inside(s), {}};
            const std::size_t count = most == 1 ? 1 : static_cast<std::size_t>(s.below(most)) + 1;
            if (kind < 4) {
                d.taylor = taylor_series({b.numerator.scaled(factor), b.denominator}, d.point, count).value_or(std::vector<ExactComplex>{});
            } else {
                for (std::size_t j = 0; j < count; ++j) {
                    d.taylor.push_back(inside(s));
                }
            }
            if (std::ranges::none_of(c.conditions, [&](const DiscCondition& e) { return e.point == d.point; })) {
                c.conditions.push_back(std::move(d));
            }
        }
        // g = v z or a constant, both in the Schur class.
        const ExactComplex v = inside(s);
        c.g = {s.below(2) == 0 ? constant(v) : ExactComplexPoly{{ExactComplex{}, v}}, constant(one())};
        return c;
    }};
}

// 1 for positive definite, 0 for semidefinite, -1 else: the entries (1 - w_i conj(w_j)) / (1 - z_i conj(z_j)), by elimination.
auto definite(const std::vector<DiscCondition>& c) -> int {
    std::vector<std::vector<ExactComplex>> m;
    for (const DiscCondition& a : c) {
        std::vector<ExactComplex> row;
        for (const DiscCondition& b : c) {
            const ExactComplex below = one() - a.point * b.point.conjugate();
            row.push_back((one() - a.taylor.front() * b.taylor.front().conjugate()) * below.inverse().value_or(ExactComplex{}));
        }
        m.push_back(std::move(row));
    }
    int sign = 1;
    while (!m.empty()) {
        const std::vector<ExactComplex> first = m.front();
        const int pivot = first.front().re.sign();
        const bool zero = std::ranges::all_of(first, [](const ExactComplex& v) { return v.is_zero(); });
        if (pivot < 0 || (pivot == 0 && !zero)) {
            return -1;
        }
        sign = pivot == 0 ? 0 : sign;
        const ExactComplex inverse = first.front().inverse().value_or(ExactComplex{});
        m.erase(m.begin());
        for (auto& row : m) {
            const ExactComplex f = row.front() * inverse;
            std::ranges::transform(row, first, row.begin(), [&](const ExactComplex& a, const ExactComplex& b) { return a - f * b; });
            row.erase(row.begin());
        }
    }
    return sign;
}

auto pick(const Case& c) -> fuzz::Verdict {
    const int sign = definite(c.conditions);
    return holds(schur_interpolation(c.conditions).transform([&](const SchurSolutions& s) { return s.solvable == (sign >= 0) && s.unique == (sign == 0); }) == true, "the Pick matrix says something else");
}

auto solutions(const Case& c) -> fuzz::Verdict {
    const auto s = schur_interpolation(c.conditions);
    const auto f = s.and_then([&](const SchurSolutions& v) { return schur_solution(v, c.g); });
    if (s.transform([](const SchurSolutions& v) { return v.solvable; }) != true) {
        return holds(s.has_value() && f == std::unexpected(MathError::domain_error), "a solution where there is none");
    }
    for (const DiscCondition& d : c.conditions) {
        if (f.and_then([&](const ExactComplexQuotient& v) { return taylor_series(v, d.point, d.taylor.size()); }) != d.taylor) {
            return "a condition is not kept";
        }
    }
    // |f|^2 <= 1 at the points (3 + 4 i)^k / 5^k of the circle, and = 1 for a unique one.
    const bool unique = s.transform([](const SchurSolutions& v) { return v.unique; }) == true;
    ExactComplex on = one();
    for (int k = 0; k < 7; ++k) {
        on = on * over(3, 4, 5);
        const auto size = f.and_then([&](const ExactComplexQuotient& v) { return value_at(v, on); }).transform([](const ExactComplex& v) { return v.norm(); });
        if (size.transform([&](const BigRational& v) { return unique ? v == BigRational::from_int(1) : v <= BigRational::from_int(1); }) != true) {
            return "not a function into the disc";
        }
    }
    const auto degree = [](const ExactComplexQuotient& v) { return std::max(v.numerator.degree(), v.denominator.degree()); };
    if (unique && f.transform(degree) != s.transform([](const SchurSolutions& v) { return std::ssize(v.parameters) - 1; }).transform([](std::ptrdiff_t v) { return static_cast<std::int64_t>(v); })) {
        return "the degree of the only solution";
    }
    return holds(f.and_then([](const ExactComplexQuotient& v) { return is_blaschke_product(v); }) == unique, "whether it is a Blaschke product");
}

auto parameters(const Case& c, std::int64_t count) -> fuzz::Verdict {
    // Numbers of the disc, as parameters: they come back, and the function is in the class.
    std::vector<ExactComplex> p;
    for (const DiscCondition& d : c.conditions) {
        p.push_back(d.point);
    }
    const auto wanted = static_cast<std::size_t>(count);
    auto longer = p;
    longer.resize(std::max(wanted, p.size()));
    longer.resize(wanted);
    if (from_schur_parameters(p).and_then([&](const ExactComplexQuotient& f) { return schur_parameters(f, wanted); }) != longer) {
        return "there and back";
    }
    p.push_back(over(-4, 3, 5));
    const auto b = from_schur_parameters(p);
    if (b.and_then([](const ExactComplexQuotient& f) { return schur_parameters(f, 20); }) != p || b.and_then(is_blaschke_product) != true) {
        return "a last one of modulus 1";
    }
    // The shift by w takes the value w to 0, and back with -w.
    const ExactComplex w = c.conditions.front().point;
    const auto shifted = b.and_then([&](const ExactComplexQuotient& f) { return frostman_shift(f, w); });
    return holds(shifted.and_then(is_blaschke_product) == true && shifted.and_then([&](const ExactComplexQuotient& f) { return frostman_shift(f, -w); }) == b, "the shift of Frostman");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.schur_interpolation", 100)
        .law("pick_matrix", pick, cases(1))
        .law("schur_interpolation", solutions, cases(3))
        .law("schur_solution", solutions, cases(1))
        .law("schur_parameters", parameters, cases(1), fuzz::integers(0, 9))
        .law("from_schur_parameters", parameters, cases(1), fuzz::integers(0, 9))
        .law("frostman_shift", parameters, cases(1), fuzz::integers(0, 9))
        .law("is_blaschke_product", solutions, cases(2))
        .run();
}
