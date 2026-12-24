// Zeros of polynomials with a proof for each: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.polynomial_zeros;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.exact_complex;

namespace nimblecas {
namespace {

using balls::Ball;
using balls::ComplexArithmetic;
using balls::ComplexBall;
using balls::Radius;

constexpr std::int64_t kMostDegree = 150;
constexpr std::int64_t kMostPrecision = 10'000;
constexpr std::int64_t kMostBits = 60'000;

auto rounded(const ComplexArithmetic& a, const ExactComplex& c) -> ComplexBall { return {a.rational(c.re), a.rational(c.im)}; }
auto middle(const ComplexBall& z) -> ComplexBall { return {Ball{z.re.m, z.re.e, {}}, Ball{z.im.m, z.im.e, {}}}; }
auto exact(const Radius& r) -> Ball { return Ball{BigInt::from_u64(r.m), r.e, {}}; }
// Whether v is above 0 for certain.
auto positive(const Ball& v) -> bool { return v.has_sign() && !v.exact_zero() && !v.negative(); }

struct Values {
    ComplexBall value;
    ComplexBall slope;
};
auto horner(const ComplexArithmetic& a, const std::vector<ComplexBall>& c, const ComplexBall& z) -> Values {
    Values v;
    for (const ComplexBall& k : c | std::views::reverse) {
        v.slope = a.add(a.multiply(v.slope, z), v.value);
        v.value = a.add(a.multiply(v.value, z), k);
    }
    return v;
}

// First points on circles whose radii are the slopes of the upper hull of the points (k, log2 |c_k|), as many on each as its edge is long (D. Bini 1996).
auto first_points(const std::vector<ComplexBall>& c) -> std::vector<ComplexBall> {
    struct Vertex {
        double k = 0.0;
        double size = 0.0;
    };
    std::vector<Vertex> hull;
    double k = 0.0;
    for (const ComplexBall& v : c) {
        if (!v.exact_zero()) {
            const Vertex next{k, static_cast<double>(upper_bound(v).top())};
            const auto above = [&](const Vertex& a, const Vertex& b) { return (b.size - a.size) * (next.k - a.k) > (next.size - a.size) * (b.k - a.k); };
            while (hull.size() > 1 && !above(*std::prev(hull.end(), 2), hull.back())) {
                hull.pop_back();
            }
            hull.push_back(next);
        }
        k += 1.0;
    }
    std::vector<ComplexBall> out;
    double edge = 0.0;
    std::optional<Vertex> last;
    for (const Vertex& to : hull) {
        const Vertex from = last.value_or(to);
        last = to;
        edge += 1.0;
        const double count = to.k - from.k;
        const double exponent = count > 0.0 ? (from.size - to.size) / count : 0.0;
        const double whole = std::floor(exponent);
        for (double n = 0.0; n < count; n += 1.0) {
            const double angle = 2.0 * std::numbers::pi * (n / count) + 0.7 + 0.31 * edge;
            const double radius = std::exp2(exponent - whole);
            const ComplexBall z = balls::complex_ball({radius * std::cos(angle), radius * std::sin(angle)});
            const auto by = static_cast<std::int64_t>(whole);
            out.push_back({scaled(z.re, by), scaled(z.im, by)});
        }
    }
    return out;
}

// One step of Aberth for all points; whether every correction was below 2^-aim max(1, |z|).
auto improve(const ComplexArithmetic& a, const std::vector<ComplexBall>& c, std::vector<ComplexBall>& z, std::int64_t aim) -> bool {
    bool small = true;
    for (std::size_t i = 0; i < z.size(); ++i) {
        const Values v = horner(a, c, z[i]);
        const ComplexBall newton = middle(a.divide(middle(v.value), middle(v.slope)));
        if (v.value.exact_zero()) {
            continue;
        }
        ComplexBall sum;
        for (std::size_t j = 0; j < z.size(); ++j) {
            const ComplexBall gap = middle(a.subtract(z[i], z[j]));
            sum = j == i || gap.exact_zero() ? sum : middle(a.add(sum, a.divide(balls::complex_ball(1), gap)));
        }
        const ComplexBall step = middle(a.divide(newton, middle(a.subtract(balls::complex_ball(1), a.multiply(newton, sum)))));
        if (!newton.usable() || !step.usable() || step.failure()) {
            // At a zero of the derivative, or a point twice: a little aside.
            z[i] = middle(a.add(a.multiply(z[i], balls::complex_ball({1.0, 0x1p-10})), balls::complex_ball({0x1p-12, 0x1p-11})));
            small = false;
            continue;
        }
        z[i] = middle(a.subtract(z[i], step));
        small = small && upper_bound(step).top() < std::max<std::int64_t>(upper_bound(z[i]).top(), 0) - aim;
    }
    return small;
}

// The discs of Braess and Hadeler, if they are proved to be apart and their radii are at most 2^-prec max(1, |z|). The factor n is needed for points that are not
// yet near the zeros: 1.0625 and -1.0625 for z^2 - 1 would have the radius 0.0607 without it, and the zeros are 0.0625 away.
auto proved(const ComplexArithmetic& a, const std::vector<ComplexBall>& c, const std::vector<ComplexBall>& z, std::int64_t prec) -> std::optional<std::vector<ComplexBall>> {
    std::vector<ComplexBall> out;
    std::vector<Ball> radii;
    for (std::size_t i = 0; i < z.size(); ++i) {
        ComplexBall below = c.back();
        for (std::size_t j = 0; j < z.size(); ++j) {
            below = j == i ? below : a.multiply(below, a.subtract(z[i], z[j]));
        }
        // The value at a good point is an error of rounding only, a ball about 0: its upper bound is what counts, and always there.
        const ComplexBall value = horner(a, c, z[i]).value;
        if (!value.usable()) {
            return std::nullopt;
        }
        const Ball bound = a.real().divide(a.real().multiply(exact(upper_bound(value)), balls::whole(std::ssize(z))), a.modulus(below));
        if (!bound.usable()) {
            return std::nullopt;
        }
        const Radius r = upper_bound(bound);
        if (r.top() > std::max<std::int64_t>(upper_bound(z[i]).top() - 2, 0) - prec) {
            return std::nullopt;
        }
        radii.push_back(exact(r));
        out.push_back(widened(z[i], r));
    }
    for (std::size_t i = 0; i < z.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            const Ball gap = a.modulus(a.subtract(z[i], z[j]));
            // Eight times the radii: the boxes about the discs do not meet, and see sorted_zeros.
            if (!positive(a.real().subtract(gap, scaled(a.real().add(radii[i], radii[j]), 3)))) {
                return std::nullopt;
            }
        }
    }
    return out;
}

// The zeros of a polynomial without multiple ones and not 0 at 0.
auto simple_zeros(const ExactComplexPoly& p, std::int64_t prec) -> Result<std::vector<ComplexBall>> {
    using Zeros = std::vector<ComplexBall>;
    if (p.degree() < 1) {
        return Zeros{};
    }
    const auto coefficients = [&](const ComplexArithmetic& a) { return p.coefficients() | std::views::transform([&](const ExactComplex& c) { return rounded(a, c); }) | std::ranges::to<std::vector>(); };
    Zeros z = first_points(coefficients(ComplexArithmetic{64}));
    for (std::int64_t bits = 64 + 4 * p.degree(); bits <= kMostBits; bits *= 2) {
        const ComplexArithmetic a{bits};
        const auto c = coefficients(a);
        // Not only to the precision asked for: close zeros need more to be told apart.
        for (int n = 0; n < 200 && !improve(a, c, z, bits / 2); ++n) {
        }
        if (auto found = proved(a, c, z, prec)) {
            return *std::move(found);
        }
    }
    return make_error<Zeros>(MathError::not_converged);
}

auto refusal(const ExactComplexPoly& p, std::int64_t prec) -> std::optional<MathError> {
    if (p.is_zero() || prec < 2) {
        return MathError::domain_error;
    }
    return p.degree() > kMostDegree || prec > kMostPrecision ? std::optional{MathError::not_implemented} : std::nullopt;
}
// p without its zeros at 0, and how many these are.
auto without_origin(const ExactComplexPoly& p) -> std::pair<ExactComplexPoly, std::int64_t> {
    const auto first = std::ranges::find_if(p.coefficients(), [](const ExactComplex& c) { return !c.is_zero(); });
    return {ExactComplexPoly{std::vector<ExactComplex>(first, p.coefficients().end())}, first - p.coefficients().begin()};
}
auto by_place(std::vector<PolynomialZero> zeros) -> std::vector<PolynomialZero> {
    // -1, 0, 1 for a below, not told from, and above b.
    const auto side = [](const Ball& a, const Ball& b) {
        const Ball gap = balls::Arithmetic{96}.subtract(a, b);
        return !gap.has_sign() || gap.exact_zero() ? 0 : gap.negative() ? -1 : 1;
    };
    // An insertion: "not told apart" is no order that a sort could use.
    for (auto at = zeros.begin(); at != zeros.end(); ++at) {
        for (auto to = at; to != zeros.begin(); --to) {
            const auto before = std::prev(to);
            const int x = side(to->at.re, before->at.re);
            if (x > 0 || (x == 0 && side(to->at.im, before->at.im) >= 0)) {
                break;
            }
            std::iter_swap(to, before);
        }
    }
    return zeros;
}

auto parts_with_multiplicity(const ExactComplexPoly& p) -> std::vector<std::pair<ExactComplexPoly, std::int64_t>> {
    std::vector<std::pair<ExactComplexPoly, std::int64_t>> out;
    std::int64_t k = 0;
    for (ExactComplexPoly& q : by_multiplicity(p)) {
        ++k;
        if (q.degree() > 0) {
            out.emplace_back(std::move(q), k);
        }
    }
    return out;
}

// |z| - 1 for all z of a disc: -1, 1, or 0 where that is not certain.
auto side_of_circle(const ComplexBall& z) -> int {
    // Enough bits for the norm of the middle to be exact: from the last bit of both parts to the first one of 1 or more.
    std::int64_t lowest = 0;
    for (const Ball& part : {z.re, z.im}) {
        lowest = part.m.is_zero() ? lowest : std::min(lowest, part.e);
    }
    const ComplexArithmetic a{2 * (std::max<std::int64_t>({z.re.top(), z.im.top(), 1}) - lowest) + 64};
    const Ball gap = a.real().subtract(a.norm(z), balls::whole(1));
    return !gap.has_sign() || gap.exact_zero() ? 0 : gap.negative() ? -1 : 1;
}
// The zeros of q, none of them 0, on their sides. Where `mirrored` holds, 1 / conj(z) is a zero with each zero z, and else no zero is on the circle.
//
// There a zero z whose box meets the circle is on it. With the radius r <= 1/8 of its disc, z is at most (1 + sqrt(2)) r away from the circle, so
// | |z| - 1 | <= 2.42 r, and its mirror image is at most 2.42 r (1 + 1 / |z|) <= 5.9 r away from z. If that were another zero, the middles of the two discs with the
// radii r and r' would be less than 5.9 r + r + r' apart; but they are more than 8 (r + r') apart.
auto sorted_zeros(const ExactComplexPoly& q, bool mirrored, std::int64_t prec) -> Result<std::vector<std::pair<ComplexBall, int>>> {
    using Sorted = std::vector<std::pair<ComplexBall, int>>;
    for (std::int64_t bits = std::max<std::int64_t>(prec, 3); bits <= kMostBits / 2; bits *= 2) {
        const auto zeros = simple_zeros(q, bits);
        const auto sorted = zeros.transform([&](const std::vector<ComplexBall>& z) -> std::optional<Sorted> {
            Sorted out;
            for (const ComplexBall& v : z) {
                const int side = side_of_circle(v);
                if (side == 0 && !mirrored) {
                    return std::nullopt;
                }
                out.emplace_back(v, side);
            }
            return out;
        });
        if (!sorted) {
            return sorted.transform([](const std::optional<Sorted>&) { return Sorted{}; });
        }
        if (const auto& found = sorted.value_or(std::nullopt)) {
            return *found;
        }
    }
    return make_error<Sorted>(MathError::not_converged);
}

// The Gaussian integer nearest to z, when the ball is small enough to hold one at most.
auto nearest_whole(const ComplexBall& z) -> std::optional<ExactComplex> {
    const auto part = [](const Ball& v) -> std::optional<BigRational> {
        if (!v.usable() || v.r.top() > -3) {
            return std::nullopt;
        }
        // The middle and a half, rounded down.
        const BigInt twice = v.e >= -1 ? v.m.shifted_left(static_cast<std::uint64_t>(v.e + 1)) : v.m;
        const std::int64_t e = std::min<std::int64_t>(v.e, -1);
        const BigInt moved = twice.add(BigInt::from_i64(1).shifted_left(static_cast<std::uint64_t>(-1 - e)));
        const BigInt unit = BigInt::from_i64(1).shifted_left(static_cast<std::uint64_t>(-e));
        const BigInt rest = moved.mod(unit).value_or(BigInt{});
        const BigInt positive_rest = rest.is_negative() ? rest.add(unit) : rest;
        return BigRational::make(moved.subtract(positive_rest), unit).value_or(BigRational{});
    };
    const auto re = part(z.re);
    const auto im = part(z.im);
    return re && im ? std::optional{ExactComplex{*re, *im}} : std::nullopt;
}

}  // namespace

auto zero_discs(const ExactComplexPoly& p, const std::vector<ComplexBall>& points) -> Result<std::vector<ComplexBall>> {
    using Discs = std::vector<ComplexBall>;
    if (p.degree() < 1 || std::ssize(points) != p.degree() || !std::ranges::all_of(points, [](const ComplexBall& z) { return z.usable(); })) {
        return make_error<Discs>(MathError::domain_error);
    }
    if (p.degree() > kMostDegree) {
        return make_error<Discs>(MathError::not_implemented);
    }
    const Discs middles = points | std::views::transform(middle) | std::ranges::to<std::vector>();
    // The number of bits matters for points that are better than this only.
    for (std::int64_t bits = 128; bits <= 16'384; bits *= 2) {
        const ComplexArithmetic a{bits};
        const auto c = p.coefficients() | std::views::transform([&](const ExactComplex& v) { return rounded(a, v); }) | std::ranges::to<std::vector>();
        if (auto found = proved(a, c, middles, -kMostBits)) {
            return *std::move(found);
        }
    }
    return make_error<Discs>(MathError::not_converged);
}

auto polynomial_zeros(const ExactComplexPoly& p, std::int64_t prec) -> Result<std::vector<PolynomialZero>> {
    using Zeros = std::vector<PolynomialZero>;
    if (const auto e = refusal(p, prec)) {
        return make_error<Zeros>(*e);
    }
    const auto [rest, at_origin] = without_origin(p);
    Zeros start;
    if (at_origin > 0) {
        start.push_back({ComplexBall{}, at_origin});
    }
    return try_fold(parts_with_multiplicity(rest), std::move(start), [&](Zeros found, const auto& part) {
        return simple_zeros(part.first, prec).transform([&](const std::vector<ComplexBall>& z) {
            for (const ComplexBall& v : z) {
                found.push_back({v, part.second});
            }
            return found;
        });
    }).transform(by_place);
}

auto zeros_by_circle(const ExactComplexPoly& p, std::int64_t prec) -> Result<ZerosByCircle> {
    if (const auto e = refusal(p, prec)) {
        return make_error<ZerosByCircle>(*e);
    }
    const auto [rest, at_origin] = without_origin(p);
    ZerosByCircle start;
    if (at_origin > 0) {
        start.inside.push_back({ComplexBall{}, at_origin});
    }
    // Each part once more in two: the zeros whose mirror image is a zero too, and the others.
    std::vector<std::tuple<ExactComplexPoly, std::int64_t, bool>> parts;
    for (const auto& [q, k] : parts_with_multiplicity(rest)) {
        const ExactComplexPoly image = q.reversed(q.degree()).value_or(ExactComplexPoly{});
        const ExactComplexPoly shared = common_divisor(q, image);
        parts.emplace_back(shared, k, true);
        parts.emplace_back(q.divide(shared).transform([](const auto& d) { return d.first; }).value_or(ExactComplexPoly{}), k, false);
    }
    return try_fold(parts, std::move(start), [&](ZerosByCircle found, const auto& part) {
        const auto& [q, k, mirrored] = part;
        return sorted_zeros(q, mirrored, prec).transform([&, multiplicity = k](const auto& zeros) {
            for (const auto& [z, side] : zeros) {
                (side < 0 ? found.inside : side == 0 ? found.on : found.outside).push_back({z, multiplicity});
            }
            return found;
        });
    }).transform([](const ZerosByCircle& z) { return ZerosByCircle{by_place(z.inside), by_place(z.on), by_place(z.outside)}; });
}

auto inside_factor(const ExactComplexPoly& p) -> Result<std::optional<ExactComplexPoly>> {
    using Found = std::optional<ExactComplexPoly>;
    // With whole coefficients, the leading one being c, c times the factor has whole coefficients if any rational ones (Gauss).
    BigInt common = BigInt::from_i64(1);
    for (const ExactComplex& c : p.coefficients()) {
        for (const BigInt& d : {c.re.denominator(), c.im.denominator()}) {
            common = common.multiply(d.divide(BigInt::gcd(common, d)).value_or(d));
        }
    }
    const ExactComplexPoly whole = p.scaled({BigRational::from_bigint(common), {}});
    for (std::int64_t prec = 64; prec <= kMostPrecision; prec *= 2) {
        const ComplexArithmetic a{2 * prec + 64};
        const auto found = zeros_by_circle(p, prec).and_then([&](const ZerosByCircle& zeros) -> Result<std::optional<Found>> {
            std::vector<ComplexBall> product{rounded(a, whole.coefficients().back())};
            for (const PolynomialZero& z : zeros.inside) {
                for (std::int64_t k = 0; k < z.multiplicity; ++k) {
                    ComplexBall before;
                    for (ComplexBall& c : product) {
                        const ComplexBall next = a.subtract(before, a.multiply(c, z.at));
                        before = std::exchange(c, next);
                    }
                    product.push_back(before);
                }
            }
            std::vector<ExactComplex> guess;
            for (const ComplexBall& c : product) {
                const auto n = nearest_whole(c);
                if (!n) {
                    return std::optional<Found>{};
                }
                guess.push_back(*n);
            }
            // Whole coefficients would be these, as a ball holds one at most. And a divisor of this degree with all zeros inside is the factor.
            const ExactComplexPoly factor{guess};
            const bool divides = whole.divide(factor).transform([](const auto& d) { return d.second.is_zero(); }).value_or(false);
            if (!divides) {
                return std::optional{Found{}};
            }
            return zeros_by_circle(factor, prec).transform([&](const ZerosByCircle& v) {
                const bool inside = v.on.empty() && v.outside.empty();
                return std::optional{inside ? Found{factor.scaled(factor.coefficients().back().inverse().value_or(ExactComplex{}))} : Found{}};
            });
        });
        if (!found) {
            return found.transform([](const std::optional<Found>&) { return Found{}; });
        }
        if (const auto& decided = found.value_or(std::nullopt)) {
            return *decided;
        }
    }
    return make_error<Found>(MathError::not_converged);
}

}  // namespace nimblecas
