// Implementation of nimblecas.polynomial.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro, which import std does not have

module nimblecas.polynomial;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.simd;
import nimblecas.parallel;

namespace nimblecas {
namespace {

[[nodiscard]] auto add_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_add_overflow(a, b, &out);
}
[[nodiscard]] auto sub_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_sub_overflow(a, b, &out);
}
[[nodiscard]] auto mul_ov(std::int64_t a, std::int64_t b, std::int64_t& out) -> bool {
    return __builtin_mul_overflow(a, b, &out);
}

// std::gcd is UB if |m| or |n| is unrepresentable (i.e. INT64_MIN); guard it.
[[nodiscard]] auto checked_gcd(std::int64_t a, std::int64_t b) -> std::optional<std::int64_t> {
    constexpr std::int64_t int64_min = std::numeric_limits<std::int64_t>::min();
    if (a == int64_min || b == int64_min) {
        return std::nullopt;
    }
    return std::gcd(a, b);
}

}  // namespace

auto Polynomial::constant(std::int64_t c) -> Polynomial {
    if (c == 0) {
        return Polynomial{};
    }
    return Polynomial{std::vector<std::int64_t>{c}};
}

auto Polynomial::monomial(std::int64_t coeff, std::size_t degree) -> Polynomial {
    if (coeff == 0) {
        return Polynomial{};
    }
    // Guard the degree+1 wrap (degree == SIZE_MAX would index an empty vector). Any
    // such degree is unrepresentable anyway (the allocation would dwarf memory).
    assert(degree < std::numeric_limits<std::size_t>::max() && "monomial degree too large");
    std::vector<std::int64_t> c(degree + 1, 0);
    c[degree] = coeff;
    return Polynomial{std::move(c)};
}

auto Polynomial::add(const Polynomial& other) const -> Result<Polynomial> {
    std::vector<std::int64_t> r(std::max(coeffs_.size(), other.coeffs_.size()), 0);
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        r[i] = coeffs_[i];
    }
    for (std::size_t i = 0; i < other.coeffs_.size(); ++i) {
        if (add_ov(r[i], other.coeffs_[i], r[i])) {
            return make_error<Polynomial>(MathError::overflow);
        }
    }
    return Polynomial{std::move(r)};
}

auto Polynomial::subtract(const Polynomial& other) const -> Result<Polynomial> {
    std::vector<std::int64_t> r(std::max(coeffs_.size(), other.coeffs_.size()), 0);
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        r[i] = coeffs_[i];
    }
    for (std::size_t i = 0; i < other.coeffs_.size(); ++i) {
        if (sub_ov(r[i], other.coeffs_[i], r[i])) {
            return make_error<Polynomial>(MathError::overflow);
        }
    }
    return Polynomial{std::move(r)};
}

auto Polynomial::scale(std::int64_t s) const -> Result<Polynomial> {
    if (s == 0) {
        return Polynomial{};
    }
    std::vector<std::int64_t> r(coeffs_.size(), 0);
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        if (mul_ov(coeffs_[i], s, r[i])) {
            return make_error<Polynomial>(MathError::overflow);
        }
    }
    return Polynomial{std::move(r)};
}

auto Polynomial::multiply(const Polynomial& other) const -> Result<Polynomial> {
    if (is_zero() || other.is_zero()) {
        return Polynomial{};
    }
    std::vector<std::int64_t> r(coeffs_.size() + other.coeffs_.size() - 1, 0);
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        for (std::size_t j = 0; j < other.coeffs_.size(); ++j) {
            std::int64_t product = 0;
            if (mul_ov(coeffs_[i], other.coeffs_[j], product) ||
                add_ov(r[i + j], product, r[i + j])) {
                return make_error<Polynomial>(MathError::overflow);
            }
        }
    }
    return Polynomial{std::move(r)};
}

auto Polynomial::content() const -> Result<std::int64_t> {
    std::int64_t g = 0;
    for (const std::int64_t c : coeffs_) {
        auto next = checked_gcd(g, c);
        if (!next) {
            return make_error<std::int64_t>(MathError::overflow);
        }
        g = *next;  // gcd(0, c) = |c|, so g stays >= 0
    }
    return g;
}

auto Polynomial::primitive_part() const -> Result<Polynomial> {
    if (is_zero()) {
        return Polynomial{};
    }
    // g > 0 divides every coefficient.
    return content().and_then([this](std::int64_t g) {
        const Polynomial p{coeffs_ | std::views::transform([g](std::int64_t c) { return c / g; }) | std::ranges::to<std::vector>()};
        return p.leading_coefficient() < 0 ? p.scale(-1) : Result<Polynomial>{p};
    });
}

auto Polynomial::pseudo_remainder(const Polynomial& divisor) const -> Result<Polynomial> {
    if (divisor.is_zero()) {
        return make_error<Polynomial>(MathError::division_by_zero);
    }
    if (degree() < divisor.degree()) {
        return *this;  // already the remainder (scaling power is d^0 = 1)
    }
    const std::int64_t d = divisor.leading_coefficient();
    const std::int64_t n = divisor.degree();
    std::int64_t e = degree() - n + 1;  // total scaling exponent lc(divisor)^e
    Polynomial r = *this;
    while (!r.is_zero() && r.degree() >= n) {
        // r <- d*r - lc(r) * x^(deg r - n) * divisor
        const auto s = Polynomial::monomial(r.leading_coefficient(),
                                      static_cast<std::size_t>(r.degree() - n));
        auto dr = r.scale(d);
        if (!dr) {
            return dr;
        }
        auto sb = s.multiply(divisor);
        if (!sb) {
            return sb;
        }
        auto next = dr->subtract(*sb);
        if (!next) {
            return next;
        }
        r = *next;
        --e;
    }
    for (; e > 0; --e) {  // apply the remaining lc(divisor)^e factor
        auto scaled = r.scale(d);
        if (!scaled) {
            return scaled;
        }
        r = *scaled;
    }
    return r;
}

auto Polynomial::gcd(const Polynomial& other) const -> Result<Polynomial> {
    const auto normalized = [](const Polynomial& p) -> Result<Polynomial> {
        return p.leading_coefficient() < 0 ? p.scale(-1) : Result<Polynomial>{p};
    };
    if (is_zero()) {
        return normalized(other);
    }
    if (other.is_zero()) {
        return normalized(*this);
    }
    // gcd of contents times the primitive gcd (primitive Euclidean PRS).
    auto ca = content();
    auto cb = other.content();
    if (!ca || !cb) {
        return make_error<Polynomial>(MathError::overflow);
    }
    auto d = checked_gcd(*ca, *cb);
    if (!d) {
        return make_error<Polynomial>(MathError::overflow);
    }
    auto a = primitive_part();
    auto b = other.primitive_part();
    if (!a || !b) {
        return make_error<Polynomial>(a ? b.error() : a.error());
    }
    Polynomial pa = *a;
    Polynomial pb = *b;
    while (!pb.is_zero()) {
        auto r = pa.pseudo_remainder(pb);
        if (!r) {
            return r;
        }
        pa = pb;
        auto prim = r->primitive_part();
        if (!prim) {
            return prim;
        }
        pb = *prim;
    }
    return pa.scale(*d);  // primitive gcd scaled by the content gcd
}

auto Polynomial::derivative() const -> Result<Polynomial> {
    if (coeffs_.size() <= 1) {
        return Polynomial{};  // derivative of a constant / zero is 0
    }
    std::vector<std::int64_t> r(coeffs_.size() - 1, 0);
    for (std::size_t i = 1; i < coeffs_.size(); ++i) {
        if (mul_ov(coeffs_[i], static_cast<std::int64_t>(i), r[i - 1])) {
            return make_error<Polynomial>(MathError::overflow);
        }
    }
    return Polynomial{std::move(r)};
}

auto Polynomial::divide_exact(const Polynomial& divisor) const -> Result<Polynomial> {
    if (divisor.is_zero()) {
        return make_error<Polynomial>(MathError::division_by_zero);
    }
    if (is_zero()) {
        return Polynomial{};
    }
    if (degree() < divisor.degree()) {
        return make_error<Polynomial>(MathError::domain_error);  // non-zero, lower degree
    }
    const std::int64_t lc_b = divisor.leading_coefficient();
    const std::int64_t nb = divisor.degree();
    std::vector<std::int64_t> quotient(static_cast<std::size_t>(degree() - nb) + 1, 0);
    Polynomial r = *this;
    while (!r.is_zero() && r.degree() >= nb) {
        const std::int64_t lc_r = r.leading_coefficient();
        // INT64_MIN / -1 is not an int64, and the hardware traps on it.
        if (lc_b == -1 && lc_r == std::numeric_limits<std::int64_t>::min()) {
            return make_error<Polynomial>(MathError::overflow);
        }
        if (lc_r % lc_b != 0) {
            return make_error<Polynomial>(MathError::domain_error);  // not exact over Z
        }
        const std::int64_t q = lc_r / lc_b;
        const std::size_t k = static_cast<std::size_t>(r.degree() - nb);
        quotient[k] = q;
        auto qb = Polynomial::monomial(q, k).multiply(divisor);
        if (!qb) {
            return qb;
        }
        auto next = r.subtract(*qb);
        if (!next) {
            return next;
        }
        r = *next;
    }
    if (!r.is_zero()) {
        return make_error<Polynomial>(MathError::domain_error);  // remainder != 0
    }
    return Polynomial{std::move(quotient)};
}

auto Polynomial::square_free_factorization() const
    -> Result<std::vector<std::pair<Polynomial, std::int64_t>>> {
    std::vector<std::pair<Polynomial, std::int64_t>> factors;
    if (degree() <= 0) {
        return factors;  // constants have no square-free factors
    }
    // Yun's method: b and d start from a = gcd(f, f') as f / a and f' / a - (f / a)'. Then gcd(b, d) is the product of
    // the factors of multiplicity i, and both go on divided by it.
    struct State {
        Polynomial b;
        Polynomial d;
        std::int64_t i;
    };
    const auto divided = [](const Polynomial& b, const Polynomial& d, const Polynomial& g, std::int64_t i) {
        return zip_results(b.divide_exact(g), d.divide_exact(g)).and_then(unpacked([i](Polynomial next, const Polynomial& c) {
            return next.derivative().and_then([&](const Polynomial& slope) { return c.subtract(slope); }).transform([&](Polynomial rest) { return State{.b = std::move(next), .d = std::move(rest), .i = i}; });
        }));
    };
    const auto start = [&](const Polynomial& f) {
        return f.derivative().and_then([&](const Polynomial& slope) { return f.gcd(slope).and_then([&](const Polynomial& a) { return divided(f, slope, a, 1); }); });
    };
    const auto step = [&](State s) {
        return s.b.gcd(s.d).and_then([&](const Polynomial& a) {
            if (a.degree() > 0) {
                factors.emplace_back(a, s.i);
            }
            return divided(s.b, s.d, a, s.i + 1);
        });
    };
    return primitive_part()
        .and_then(start)
        .and_then([&](State s) { return try_while(std::move(s), [](const State& at) { return at.b.degree() > 0; }, step); })
        .transform([&](const State&) { return std::move(factors); });
}

auto Polynomial::evaluate(std::int64_t x) const -> Result<std::int64_t> {
    std::int64_t acc = 0;
    for (std::size_t k = coeffs_.size(); k-- > 0;) {  // high degree -> low
        if (mul_ov(acc, x, acc) || add_ov(acc, coeffs_[k], acc)) {
            return make_error<std::int64_t>(MathError::overflow);
        }
    }
    return acc;
}

auto Polynomial::evaluate_batch_into(std::span<const float> xs, std::span<float> out) const
    -> bool {
    if (out.size() < xs.size()) {
        return false;
    }
    const std::span<float> acc = out.subspan(0, xs.size());
    if (coeffs_.empty()) {
        std::ranges::fill(acc, 0.0f);  // zero polynomial
        return true;
    }
    // Horner: seed with the leading coefficient, then fold in the rest high -> low.
    std::ranges::fill(acc, static_cast<float>(coeffs_.back()));
    for (std::size_t k = coeffs_.size() - 1; k-- > 0;) {
        simd::horner_step(acc, xs, static_cast<float>(coeffs_[k]));  // acc = acc*x + c_k
    }
    return true;
}

auto Polynomial::evaluate_batch(std::span<const float> xs) const -> std::vector<float> {
    std::vector<float> out(xs.size());
    static_cast<void>(evaluate_batch_into(xs, out));  // size always sufficient here
    return out;
}

auto Polynomial::evaluate_batch_parallel_into(std::span<const float> xs, std::span<float> out,
                                              std::size_t grain) const -> bool {
    if (out.size() < xs.size()) {
        return false;
    }
    const std::size_t n = xs.size();
    // for_ranges partitions [0, n) into disjoint sub-ranges (serial below `grain`), so every
    // shard writes a disjoint slice of `out` and reads a disjoint slice of `xs` — no data race,
    // no reduction. Each shard runs the identical serial SIMD Horner, so the union of results is
    // bit-identical to a single evaluate_batch_into over the whole span.
    parallel::for_ranges(n, grain, [&](std::size_t begin, std::size_t end) {
        static_cast<void>(evaluate_batch_into(xs.subspan(begin, end - begin),
                                              out.subspan(begin, end - begin)));
    });
    return true;
}

auto Polynomial::evaluate_batch_parallel(std::span<const float> xs, std::size_t grain) const
    -> std::vector<float> {
    std::vector<float> out(xs.size());
    static_cast<void>(evaluate_batch_parallel_into(xs, out, grain));  // size always sufficient
    return out;
}

auto Polynomial::to_string(std::string_view var) const -> std::string {
    if (coeffs_.empty()) {
        return "0";
    }
    std::string out;
    bool first = true;
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        if (coeffs_[i] == 0) {
            continue;
        }
        if (!first) {
            out += " + ";
        }
        first = false;
        if (i == 0) {
            out += std::format("{}", coeffs_[i]);
        } else if (i == 1) {
            out += std::format("{}*{}", coeffs_[i], var);
        } else {
            out += std::format("{}*{}^{}", coeffs_[i], var, i);
        }
    }
    return out;
}

}  // namespace nimblecas
