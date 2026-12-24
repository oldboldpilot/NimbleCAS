// The algorithm of Schur for the interpolation of Nevanlinna and Pick: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.schur_interpolation;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.exact_complex;

namespace nimblecas {
namespace {

using Series = std::vector<ExactComplex>;  // the coefficients of h^0, h^1, .., cut off at its length

constexpr std::size_t kMostConditions = 500;

auto one() -> ExactComplex { return exact_complex(1); }
auto constant(const ExactComplex& c) -> ExactComplexPoly { return ExactComplexPoly{{c}}; }
// -1, 0, 1 for |c| below, at and above 1.
auto side(const ExactComplex& c) -> int {
    const auto order = c.norm() <=> BigRational::from_int(1);
    return order < 0 ? -1 : order > 0 ? 1 : 0;
}

// p(h) q(h), as long as p.
auto product(const Series& p, const Series& q) -> Series {
    Series out(p.size());
    auto start = out.begin();
    for (const ExactComplex& a : p) {
        auto to = start++;
        for (const ExactComplex& b : q | std::views::take(out.end() - to)) {
            *to = *to + a * b;
            ++to;
        }
    }
    return out;
}
// p / q; q(0) is not 0.
auto quotient(const Series& p, const Series& q) -> Series {
    const ExactComplex first = q.front().inverse().value_or(ExactComplex{});
    Series out;
    for (const ExactComplex& v : p) {
        ExactComplex sum = v;
        auto earlier = out.rbegin();
        for (const ExactComplex& b : q | std::views::drop(1) | std::views::take(std::ssize(out))) {
            sum = sum - b * *earlier;
            ++earlier;
        }
        out.push_back(sum * first);
    }
    return out;
}

// (f - c) / ((1 - conj(c) f) b) near q, with b(z) = (z - a) / (1 - conj(a) z); one coefficient less where q = a, as f - c is 0 there.
auto next_series(const Series& f, const ExactComplex& q, const ExactComplex& a, const ExactComplex& c) -> Series {
    const bool here = q == a;
    Series top = f;
    top.front() = top.front() - c;
    Series below;
    for (const ExactComplex& v : f) {
        below.push_back(-(c.conjugate() * v));
    }
    below.front() = below.front() + one();
    if (here) {
        top.erase(top.begin());
        below.pop_back();
    }
    if (top.empty()) {
        return top;
    }
    top = product(top, {one() - a.conjugate() * q, -a.conjugate()});
    return quotient(top, here ? below : product(below, {q - a, one()}));
}

// The substitution g = (c (1 - conj(a) z) + (z - a) g') / ((1 - conj(a) z) + conj(c) (z - a) g').
auto step(const SchurSolutions& s, const ExactComplex& a, const ExactComplex& c) -> SchurSolutions {
    const ExactComplexPoly zero{{-a, one()}};
    const ExactComplexPoly pole{{one(), -a.conjugate()}};
    SchurSolutions out = s;
    out.a = (s.a + s.b.scaled(c.conjugate())) * zero;
    out.b = (s.a.scaled(c) + s.b) * pole;
    out.c = (s.c + s.d.scaled(c.conjugate())) * zero;
    out.d = (s.c.scaled(c) + s.d) * pole;
    return out;
}
auto everything() -> SchurSolutions {
    SchurSolutions s;
    s.solvable = true;
    s.a = constant(one());
    s.d = constant(one());
    return s;
}
auto nothing(std::vector<ExactComplex> parameters) -> SchurSolutions {
    SchurSolutions s;
    s.parameters = std::move(parameters);
    return s;
}
auto is_constant(const Series& f, const ExactComplex& c) -> bool {
    return f.empty() || (f.front() == c && std::ranges::all_of(f | std::views::drop(1), [](const ExactComplex& v) { return v.is_zero(); }));
}

}  // namespace

auto schur_interpolation(std::span<const DiscCondition> conditions) -> Result<SchurSolutions> {
    std::size_t count = 0;
    for (auto at = conditions.begin(); at != conditions.end(); ++at) {
        const bool twice = std::any_of(conditions.begin(), at, [&](const DiscCondition& c) { return c.point == at->point; });
        if (twice || side(at->point) >= 0 || at->taylor.empty()) {
            return make_error<SchurSolutions>(MathError::domain_error);
        }
        count += at->taylor.size();
    }
    if (count > kMostConditions) {
        return make_error<SchurSolutions>(MathError::not_implemented);
    }
    std::vector<DiscCondition> left(conditions.begin(), conditions.end());
    SchurSolutions out = everything();
    while (!left.empty()) {
        const ExactComplex a = left.front().point;
        const ExactComplex c = left.front().taylor.front();
        out.parameters.push_back(c);
        if (side(c) >= 0) {
            out.unique = side(c) == 0 && std::ranges::all_of(left, [&](const DiscCondition& d) { return is_constant(d.taylor, c); });
            return out.unique ? out : nothing(out.parameters);
        }
        for (DiscCondition& d : left) {
            d.taylor = next_series(d.taylor, d.point, a, c);
        }
        if (left.front().taylor.empty()) {
            left.erase(left.begin());
        }
        out = step(out, a, c);
    }
    return out;
}

auto schur_solution(const SchurSolutions& s, const ExactComplexQuotient& g) -> Result<ExactComplexQuotient> {
    if (!s.solvable || (s.unique && s.parameters.empty())) {
        return make_error<ExactComplexQuotient>(MathError::domain_error);
    }
    const ExactComplexQuotient used = s.unique ? ExactComplexQuotient{constant(s.parameters.back()), constant(one())} : g;
    return reduced(used).and_then([&](const ExactComplexQuotient& h) {
        const bool large = h.numerator.degree() == 0 && h.denominator.degree() == 0 && side(h.numerator.coefficients().front()) > 0;
        return large ? make_error<ExactComplexQuotient>(MathError::domain_error)
                     : reduced({s.a * h.numerator + s.b * h.denominator, s.c * h.numerator + s.d * h.denominator});
    });
}

auto schur_parameters(const ExactComplexQuotient& f, std::size_t count) -> Result<std::vector<ExactComplex>> {
    using Parameters = std::vector<ExactComplex>;
    if (count > kMostConditions) {
        return make_error<Parameters>(MathError::not_implemented);
    }
    return reduced(f).and_then([&](ExactComplexQuotient rest) -> Result<Parameters> {
        Parameters out;
        while (out.size() < count) {
            // The denominator has the value 1 at 0, unless that is a pole.
            const ExactComplex c = rest.numerator.at({});
            if (rest.denominator.at({}).is_zero() || side(c) > 0) {
                return make_error<Parameters>(MathError::domain_error);
            }
            const ExactComplexPoly top = rest.numerator - rest.denominator.scaled(c);
            out.push_back(c);
            if (side(c) == 0) {
                return top.is_zero() ? Result<Parameters>{out} : make_error<Parameters>(MathError::domain_error);
            }
            // Divided by z, with the value 1 of the new denominator at 0.
            const ExactComplex scale = (one() - c * c.conjugate()).inverse().value_or(ExactComplex{});
            const ExactComplexPoly shifted{top.coefficients() | std::views::drop(1) | std::ranges::to<std::vector>()};
            rest = {shifted.scaled(scale), (rest.denominator - rest.numerator.scaled(c.conjugate())).scaled(scale)};
        }
        return out;
    });
}

auto from_schur_parameters(std::span<const ExactComplex> parameters) -> Result<ExactComplexQuotient> {
    if (parameters.size() > kMostConditions) {
        return make_error<ExactComplexQuotient>(MathError::not_implemented);
    }
    if (parameters.empty()) {
        return ExactComplexQuotient{};
    }
    const auto before = parameters.first(parameters.size() - 1);
    if (side(parameters.back()) > 0 || std::ranges::any_of(before, [](const ExactComplex& c) { return side(c) >= 0; })) {
        return make_error<ExactComplexQuotient>(MathError::domain_error);
    }
    SchurSolutions s = everything();
    for (const ExactComplex& c : before) {
        s = step(s, {}, c);
    }
    return schur_solution(s, {constant(parameters.back()), constant(one())});
}

auto is_blaschke_product(const ExactComplexQuotient& f) -> Result<bool> {
    return reduced(f).and_then([](const ExactComplexQuotient& r) -> Result<bool> {
        const std::int64_t degree = std::max(r.numerator.degree(), r.denominator.degree());
        if (degree >= static_cast<std::int64_t>(kMostConditions)) {
            return make_error<bool>(MathError::not_implemented);
        }
        // Exactly these end with a parameter of modulus 1, after as many others as the degree.
        return schur_parameters(r, static_cast<std::size_t>(degree) + 1)
            .transform([](const std::vector<ExactComplex>& p) { return side(p.back()) == 0; })
            .or_else([](MathError) -> Result<bool> { return false; });
    });
}
auto frostman_shift(const ExactComplexQuotient& f, const ExactComplex& w) -> Result<ExactComplexQuotient> {
    return side(w) >= 0 ? make_error<ExactComplexQuotient>(MathError::domain_error)
                        : reduced({f.numerator - f.denominator.scaled(w), f.denominator - f.numerator.scaled(w.conjugate())});
}

}  // namespace nimblecas
