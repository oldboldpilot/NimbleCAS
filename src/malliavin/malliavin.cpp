// The implementation of nimblecas.malliavin.
// @author Olumuyiwa Oluwasanmi

module nimblecas.malliavin;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxIntervals = 64;
constexpr std::size_t kMaxChaos = 40;
constexpr std::size_t kMaxTerms = 20000;

auto number(std::size_t n) -> BigRational { return BigRational::from_int(static_cast<std::int64_t>(n)); }
auto one() -> BigRational { return BigRational::from_int(1); }
auto factorial_of(std::size_t n) -> BigRational {
    return std::ranges::fold_left(std::views::iota(std::size_t{1}, n + 1), one(),
                                  [](const BigRational& p, std::size_t k) { return p.multiply(number(k)); });
}
auto power(const BigRational& x, std::size_t n) -> BigRational {
    BigRational out = one();
    for (std::size_t i = 0; i < n; ++i) {
        out = out.multiply(x);
    }
    return out;
}
auto quotient(const BigRational& a, const BigRational& b) -> BigRational { return a.divide(b).value_or(BigRational{}); }  // b > 0

// The chaos of an index; everything above the largest counts as one more than it.
auto order_of(const ChaosIndex& p) -> std::size_t {
    return std::ranges::fold_left(p, std::size_t{0}, [](std::size_t sum, std::size_t q) {
        return std::min(sum + std::min(q, kMaxChaos + 1), kMaxChaos + 1);
    });
}
template <class Key>
auto accumulate(std::map<Key, BigRational>& terms, const Key& key, const BigRational& c) -> void {
    if (c.is_zero()) {
        return;
    }
    const auto [place, fresh] = terms.try_emplace(key, c);
    if (!fresh) {
        place->second = place->second.add(c);
        if (place->second.is_zero()) {
            terms.erase(place);
        }
    }
}

auto check(std::span<const BigRational> lengths) -> Result<void> {
    if (lengths.empty() || std::ranges::any_of(lengths, [](const BigRational& d) { return d.sign() <= 0; })) {
        return make_error<void>(MathError::domain_error);
    }
    return lengths.size() > kMaxIntervals ? make_error<void>(MathError::not_implemented) : Result<void>{};
}
auto check(const ChaosTerms& terms, std::size_t intervals) -> Result<void> {
    if (std::ranges::any_of(terms, [&](const auto& term) { return term.first.size() != intervals; })) {
        return make_error<void>(MathError::domain_error);
    }
    const bool large = terms.size() > kMaxTerms || std::ranges::any_of(terms, [](const auto& term) { return order_of(term.first) > kMaxChaos; });
    return large ? make_error<void>(MathError::not_implemented) : Result<void>{};
}

// One interval of the product of two basis elements, or of the change of basis: the powers and factors.
using Line = std::vector<std::pair<std::size_t, BigRational>>;
// Adds the sum over the choices of one entry in each line; false when there are too many.
auto expand_lines(const std::vector<Line>& lines, const BigRational& factor, ChaosTerms& out) -> bool {
    std::vector<std::pair<ChaosIndex, BigRational>> partial{{{}, factor}};
    for (const Line& line : lines) {
        std::vector<std::pair<ChaosIndex, BigRational>> next;
        for (const auto& [index, c] : partial) {
            for (const auto& [p, d] : line) {
                next.emplace_back(index, c.multiply(d));
                next.back().first.push_back(p);
            }
        }
        if (next.size() > kMaxTerms) {
            return false;
        }
        partial = std::move(next);
    }
    std::ranges::for_each(partial, [&](const auto& term) { accumulate(out, term.first, term.second); });
    return out.size() <= kMaxTerms;
}

// x^k in H (sign 1), or H_k in powers of x (sign -1): sum_j sign^j k! / (2^j j! (k - 2 j)!) d^j.
auto change_basis(const ChaosTerms& terms, std::span<const BigRational> lengths, int sign) -> Result<ChaosTerms> {
    ChaosTerms out;
    for (const auto& [index, c] : terms) {
        std::vector<Line> lines;
        for (const auto& [k, d] : std::views::zip(index, lengths)) {
            Line line;
            BigRational weight = one();
            for (std::size_t j = 0; 2 * j <= k; ++j) {
                const std::size_t left = k - 2 * j;
                line.emplace_back(left, weight);
                if (left >= 2) {
                    const auto step = quotient(d.multiply(number(left * (left - 1))), number(2 * (j + 1)));
                    weight = weight.multiply(sign > 0 ? step : step.negate());
                }
            }
            lines.push_back(std::move(line));
        }
        if (!expand_lines(lines, c, out)) {
            return make_error<ChaosTerms>(MathError::not_implemented);
        }
    }
    return out;
}

auto same_intervals(const WienerFunctional& a, const WienerFunctional& b) -> Result<void> {
    return a.lengths() == b.lengths() ? Result<void>{} : make_error<void>(MathError::domain_error);
}
auto products_fit(const WienerFunctional& a, const WienerFunctional& b) -> Result<void> {
    return same_intervals(a, b).and_then([&] {
        return a.degree() + b.degree() > kMaxChaos ? make_error<void>(MathError::not_implemented) : Result<void>{};
    });
}
auto process_on_grid(const StepProcess& u) -> Result<void> {
    const bool good = !u.empty() && u.size() == u.front().lengths().size() &&
                      std::ranges::all_of(u, [&](const WienerFunctional& v) { return v.lengths() == u.front().lengths(); });
    return good ? Result<void>{} : make_error<void>(MathError::domain_error);
}
// The functional with each coefficient times a factor that depends on the chaos.
template <class F>
auto weighted(const WienerFunctional& f, F weight) -> WienerFunctional {
    WienerFunctional out = f.scale(BigRational{});
    ChaosTerms terms;
    for (const auto& [index, c] : f.chaos()) {
        accumulate(terms, index, c.multiply(weight(order_of(index))));
    }
    return WienerFunctional::from_chaos(f.lengths(), terms).value_or(std::move(out));  // valid, as f is
}

}  // namespace

// --- The functional --------------------------------------------------------------------------

auto WienerFunctional::from_chaos(std::vector<BigRational> lengths, const ChaosTerms& terms) -> Result<WienerFunctional> {
    return check(lengths).and_then([&] { return check(terms, lengths.size()); }).transform([&] {
        ChaosTerms kept = terms;
        std::erase_if(kept, [](const auto& term) { return term.second.is_zero(); });
        return WienerFunctional(std::move(lengths), std::move(kept));
    });
}
auto WienerFunctional::from_monomials(std::vector<BigRational> lengths, const ChaosTerms& monomials) -> Result<WienerFunctional> {
    return check(lengths)
        .and_then([&] { return check(monomials, lengths.size()); })
        .and_then([&] { return change_basis(monomials, lengths, 1); })
        .transform([&](ChaosTerms terms) { return WienerFunctional(std::move(lengths), std::move(terms)); });
}
auto WienerFunctional::wiener_integral(std::vector<BigRational> lengths, std::span<const BigRational> h) -> Result<WienerFunctional> {
    if (h.size() != lengths.size()) {
        return make_error<WienerFunctional>(MathError::domain_error);
    }
    return check(lengths).and_then([&] {
        ChaosTerms terms;
        for (const auto& [i, value] : std::views::enumerate(h)) {
            ChaosIndex index(h.size(), 0);
            index.at(static_cast<std::size_t>(i)) = 1;
            terms.emplace(std::move(index), value);
        }
        return from_chaos(std::move(lengths), terms);
    });
}

auto WienerFunctional::monomials() const -> Result<ChaosTerms> { return change_basis(terms_, lengths_, -1); }
auto WienerFunctional::degree() const -> std::size_t {
    return std::ranges::fold_left(terms_, std::size_t{0}, [](std::size_t d, const auto& term) { return std::max(d, order_of(term.first)); });
}
auto WienerFunctional::chaos_part(std::size_t n) const -> WienerFunctional {
    ChaosTerms part = terms_;
    std::erase_if(part, [n](const auto& term) { return order_of(term.first) != n; });
    return {lengths_, std::move(part)};
}

auto WienerFunctional::add(const WienerFunctional& other) const -> Result<WienerFunctional> {
    return same_intervals(*this, other).and_then([&] {
        ChaosTerms sum = terms_;
        std::ranges::for_each(other.terms_, [&](const auto& term) { accumulate(sum, term.first, term.second); });
        return from_chaos(lengths_, sum);
    });
}
auto WienerFunctional::subtract(const WienerFunctional& other) const -> Result<WienerFunctional> {
    return add(other.scale(BigRational::from_int(-1)));
}
auto WienerFunctional::scale(const BigRational& factor) const -> WienerFunctional {
    ChaosTerms out;
    std::ranges::for_each(terms_, [&](const auto& term) { accumulate(out, term.first, term.second.multiply(factor)); });
    return {lengths_, std::move(out)};
}
auto WienerFunctional::multiply(const WienerFunctional& other) const -> Result<WienerFunctional> {
    return products_fit(*this, other).and_then([&]() -> Result<WienerFunctional> {
        ChaosTerms out;
        for (const auto& [p, c] : terms_) {
            for (const auto& [q, e] : other.terms_) {
                // H_a H_b = sum_r r! C(a, r) C(b, r) d^r H_(a + b - 2 r).
                std::vector<Line> lines;
                for (const auto& [a, b, d] : std::views::zip(p, q, lengths_)) {
                    Line line;
                    BigRational weight = one();
                    for (std::size_t r = 0; r <= std::min(a, b); ++r) {
                        line.emplace_back(a + b - 2 * r, weight);
                        weight = quotient(weight.multiply(number((a - r) * (b - r))).multiply(d), number(r + 1));
                    }
                    lines.push_back(std::move(line));
                }
                if (!expand_lines(lines, c.multiply(e), out)) {
                    return make_error<WienerFunctional>(MathError::not_implemented);
                }
            }
        }
        return WienerFunctional(lengths_, std::move(out));
    });
}
auto WienerFunctional::wick_multiply(const WienerFunctional& other) const -> Result<WienerFunctional> {
    return products_fit(*this, other).and_then([&]() -> Result<WienerFunctional> {
        ChaosTerms out;
        for (const auto& [p, c] : terms_) {
            for (const auto& [q, e] : other.terms_) {
                ChaosIndex sum;
                std::ranges::transform(p, q, std::back_inserter(sum), std::plus{});
                accumulate(out, sum, c.multiply(e));
                if (out.size() > kMaxTerms) {
                    return make_error<WienerFunctional>(MathError::not_implemented);
                }
            }
        }
        return WienerFunctional(lengths_, std::move(out));
    });
}

auto WienerFunctional::mean() const -> BigRational {
    const auto found = terms_.find(ChaosIndex(lengths_.size(), 0));
    return found == terms_.end() ? BigRational{} : found->second;
}
auto WienerFunctional::inner_product(const WienerFunctional& other) const -> Result<BigRational> {
    return same_intervals(*this, other).transform([&] {
        BigRational sum;
        for (const auto& [index, c] : terms_) {
            const auto match = other.terms_.find(index);
            if (match == other.terms_.end()) {
                continue;
            }
            BigRational norm = c.multiply(match->second);
            for (const auto& [p, d] : std::views::zip(index, lengths_)) {
                norm = norm.multiply(factorial_of(p)).multiply(power(d, p));
            }
            sum = sum.add(norm);
        }
        return sum;
    });
}
auto WienerFunctional::variance() const -> BigRational {
    return inner_product(*this).value_or(BigRational{}).subtract(mean().multiply(mean()));
}
auto WienerFunctional::conditional_mean(std::size_t k) const -> Result<WienerFunctional> {
    if (k > lengths_.size()) {
        return make_error<WienerFunctional>(MathError::domain_error);
    }
    ChaosTerms kept = terms_;
    std::erase_if(kept, [&](const auto& term) {
        return std::ranges::any_of(term.first | std::views::drop(k), [](std::size_t p) { return p > 0; });
    });
    return WienerFunctional(lengths_, std::move(kept));
}

// --- Multiple integrals ----------------------------------------------------------------------

auto multiple_wiener_integral(std::vector<BigRational> lengths, const ChaosKernel& f) -> Result<WienerFunctional> {
    if (f.order > kMaxChaos || f.values.size() > kMaxTerms || lengths.size() > kMaxIntervals) {
        return make_error<WienerFunctional>(MathError::not_implemented);
    }
    ChaosTerms terms;
    for (const auto& [blocks, value] : f.values) {
        if (blocks.size() != f.order || std::ranges::any_of(blocks, [&](std::size_t i) { return i >= lengths.size(); })) {
            return make_error<WienerFunctional>(MathError::domain_error);
        }
        ChaosIndex index(lengths.size(), 0);
        std::ranges::for_each(blocks, [&](std::size_t i) { ++index.at(i); });
        accumulate(terms, index, value);
    }
    return WienerFunctional::from_chaos(std::move(lengths), terms);
}

auto chaos_kernel(const WienerFunctional& f, std::size_t n) -> Result<ChaosKernel> {
    ChaosKernel out{.order = n, .values = {}};
    const auto part = f.chaos_part(n);
    for (const auto& [index, c] : part.chaos()) {
        // The coefficient is shared by the n! / p! orders of the blocks.
        std::vector<std::size_t> blocks;
        BigRational ways = factorial_of(n);
        for (const auto& [i, p] : std::views::enumerate(index)) {
            blocks.insert(blocks.end(), p, static_cast<std::size_t>(i));
            ways = quotient(ways, factorial_of(p));
        }
        const BigRational value = quotient(c, ways);
        do {
            out.values.emplace(blocks, value);
            if (out.values.size() > kMaxTerms) {
                return make_error<ChaosKernel>(MathError::not_implemented);
            }
        } while (std::ranges::next_permutation(blocks).found);
    }
    return out;
}

auto contract_kernels(std::span<const BigRational> lengths, const ChaosKernel& f, const ChaosKernel& g, std::size_t r) -> Result<ChaosKernel> {
    const auto good = [&](const ChaosKernel& k) {
        return k.order >= r && std::ranges::all_of(k.values, [&](const auto& entry) {
                   return entry.first.size() == k.order && std::ranges::all_of(entry.first, [&](std::size_t i) { return i < lengths.size(); });
               });
    };
    if (!good(f) || !good(g)) {
        return make_error<ChaosKernel>(MathError::domain_error);
    }
    if (f.order > kMaxChaos || g.order > kMaxChaos || f.values.size() > kMaxTerms || g.values.size() > kMaxTerms ||
        f.values.size() * g.values.size() > kMaxTerms * 100) {
        return make_error<ChaosKernel>(MathError::not_implemented);
    }
    ChaosKernel out{.order = (f.order - r) + (g.order - r), .values = {}};
    for (const auto& [a, u] : f.values) {
        const auto head = static_cast<std::ptrdiff_t>(f.order - r);
        for (const auto& [b, v] : g.values) {
            const auto split = static_cast<std::ptrdiff_t>(g.order - r);
            if (!std::ranges::equal(a | std::views::drop(head), b | std::views::drop(split))) {
                continue;
            }
            BigRational weight = u.multiply(v);
            for (const std::size_t i : a | std::views::drop(head)) {
                weight = weight.multiply(lengths[i]);
            }
            std::vector<std::size_t> key(a.begin(), std::next(a.begin(), head));
            key.insert(key.end(), b.begin(), std::next(b.begin(), split));
            accumulate(out.values, key, weight);
        }
    }
    return out;
}

// --- The operators ---------------------------------------------------------------------------

auto malliavin_derivative(const WienerFunctional& f) -> Result<StepProcess> {
    StepProcess out;
    return try_for_each(std::views::iota(0UZ, f.lengths().size()), [&](std::size_t i) -> Result<void> {
        ChaosTerms terms;
        for (const auto& [index, c] : f.chaos()) {
            if (const std::size_t p = index.at(i); p > 0) {
                ChaosIndex lower = index;
                --lower.at(i);
                accumulate(terms, lower, c.multiply(number(p)));
            }
        }
        return WienerFunctional::from_chaos(f.lengths(), terms).transform([&](auto value) { out.push_back(std::move(value)); });
    }).and_then([&]() -> Result<StepProcess> { return std::move(out); });
}

auto skorokhod_integral(const StepProcess& u) -> Result<WienerFunctional> {
    return process_on_grid(u).and_then([&] {
        ChaosTerms terms;
        for (const auto& [i, value] : std::views::enumerate(u)) {
            for (const auto& [index, c] : value.chaos()) {
                ChaosIndex higher = index;
                ++higher.at(static_cast<std::size_t>(i));
                accumulate(terms, higher, c);
            }
        }
        return WienerFunctional::from_chaos(u.front().lengths(), terms);
    });
}

auto malliavin_bracket(const WienerFunctional& f, const WienerFunctional& g) -> Result<WienerFunctional> {
    return same_intervals(f, g).and_then([&] { return malliavin_derivative(f); }).and_then([&](const StepProcess& df) {
        return malliavin_derivative(g).and_then([&](const StepProcess& dg) {
            Result<WienerFunctional> sum = f.scale(BigRational{});
            for (const auto& [a, b, d] : std::views::zip(df, dg, f.lengths())) {
                sum = sum.and_then([&](const WienerFunctional& so_far) {
                    return a.multiply(b).and_then([&](const WienerFunctional& product) { return so_far.add(product.scale(d)); });
                });
            }
            return sum;
        });
    });
}

auto ornstein_uhlenbeck_operator(const WienerFunctional& f) -> WienerFunctional {
    return weighted(f, [](std::size_t n) { return number(n).negate(); });
}
auto ornstein_uhlenbeck_inverse(const WienerFunctional& f) -> WienerFunctional {
    return weighted(f, [](std::size_t n) { return n == 0 ? BigRational{} : quotient(one(), number(n)).negate(); });
}
auto ornstein_uhlenbeck_semigroup(const WienerFunctional& f, const BigRational& r) -> WienerFunctional {
    return weighted(f, [&](std::size_t n) { return power(r, n); });
}
auto stein_discrepancy(const WienerFunctional& f) -> Result<BigRational> {
    return malliavin_bracket(f, ornstein_uhlenbeck_inverse(f)).transform([](const WienerFunctional& g) { return g.variance(); });
}

auto clark_ocone_integrand(const WienerFunctional& f) -> Result<StepProcess> {
    // E[H_k(W_i, d_i) | F_t] is H_k of the increment and the time up to t, with the same coefficient.
    return malliavin_derivative(f).and_then([](const StepProcess& derivative) {
        Result<StepProcess> out{StepProcess{}};
        for (const auto& [i, value] : std::views::enumerate(derivative)) {
            out = std::move(out).and_then([&](StepProcess so_far) {
                return value.conditional_mean(static_cast<std::size_t>(i) + 1).transform([&](WienerFunctional v) {
                    so_far.push_back(std::move(v));
                    return so_far;
                });
            });
        }
        return out;
    });
}
auto running_ito_integral(const StepProcess& u) -> Result<WienerFunctional> {
    return process_on_grid(u).and_then([&]() -> Result<WienerFunctional> {
        ChaosTerms terms;
        for (const auto& [place, value] : std::views::enumerate(u)) {
            const auto i = static_cast<std::size_t>(place);
            if (value.conditional_mean(i + 1) != value) {
                return make_error<WienerFunctional>(MathError::domain_error);
            }
            for (const auto& [index, c] : value.chaos()) {
                // The integral of H_k(W_s, s) dW is H_(k + 1) / (k + 1).
                ChaosIndex higher = index;
                ++higher.at(i);
                accumulate(terms, higher, quotient(c, number(higher.at(i))));
            }
        }
        return WienerFunctional::from_chaos(u.front().lengths(), terms);
    });
}

// --- White noise -----------------------------------------------------------------------------

auto s_transform(const WienerFunctional& f, std::span<const BigRational> h) -> Result<BigRational> {
    if (h.size() != f.lengths().size()) {
        return make_error<BigRational>(MathError::domain_error);
    }
    BigRational sum;
    for (const auto& [index, c] : f.chaos()) {
        BigRational term = c;
        for (const auto& [p, d, v] : std::views::zip(index, f.lengths(), h)) {
            term = term.multiply(power(d.multiply(v), p));
        }
        sum = sum.add(term);
    }
    return sum;
}

auto wick_exponential(std::vector<BigRational> lengths, std::span<const BigRational> h, std::size_t order) -> Result<WienerFunctional> {
    return WienerFunctional::wiener_integral(std::move(lengths), h).and_then([&](const WienerFunctional& w) -> Result<WienerFunctional> {
        if (order > kMaxChaos) {
            return make_error<WienerFunctional>(MathError::not_implemented);
        }
        Result<WienerFunctional> term = WienerFunctional::from_chaos(w.lengths(), {{ChaosIndex(w.lengths().size(), 0), one()}});
        Result<WienerFunctional> sum = term;
        for (std::size_t n = 1; n <= order && sum; ++n) {
            term = term.and_then([&](const WienerFunctional& t) { return t.wick_multiply(w); }).transform([&](const WienerFunctional& t) {
                return t.scale(quotient(one(), number(n)));
            });
            sum = sum.and_then([&](const WienerFunctional& so_far) {
                return term.and_then([&](const WienerFunctional& t) { return so_far.add(t); });
            });
        }
        return sum;
    });
}

}  // namespace nimblecas
