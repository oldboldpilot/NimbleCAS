// The implementation of nimblecas.free_probability.
// @author Olumuyiwa Oluwasanmi

module nimblecas.free_probability;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigpowerseries;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.umbral;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxMoments = 64;
constexpr std::size_t kMaxPartitioned = 12;
constexpr std::size_t kMaxPoints = 1000;

auto one() -> BigRational { return BigRational::from_int(1); }
auto check(std::size_t n) -> Result<void> {
    return n == 0 ? make_error<void>(MathError::domain_error) : n > kMaxMoments ? make_error<void>(MathError::not_implemented) : Result<void>{};
}

// The series `constant` + c_1 z + c_2 z^2 + .. times z^shift, known to the order given.
auto series_of(std::span<const BigRational> c, const BigRational& constant, std::size_t shift, std::size_t order) -> Result<BigPowerSeries> {
    std::vector<BigRational> out(shift);
    out.push_back(constant);
    out.insert(out.end(), c.begin(), c.end());
    out.resize(order);
    return BigPowerSeries::from_coeffs(std::move(out), order);
}
// The coefficients from z^from on, n of them.
auto coefficients_of(const BigPowerSeries& s, std::size_t from, std::size_t n) -> MomentList {
    return s.coefficients() | std::views::drop(from) | std::views::take(n) | std::ranges::to<MomentList>();
}

auto is_noncrossing(const std::vector<std::size_t>& block_of) -> bool {
    // Reading from the left, a block that is closed over by a later one may not come back.
    std::vector<std::size_t> open;
    std::set<std::size_t> seen;
    for (const std::size_t b : block_of) {
        if (seen.insert(b).second) {
            open.push_back(b);
            continue;
        }
        while (!open.empty() && open.back() != b) {
            open.pop_back();
        }
        if (open.empty()) {
            return false;
        }
    }
    return true;
}
// Which block each point is in. Nothing when the blocks are no noncrossing partition.
auto block_numbers(const SetPartition& partition, std::size_t points) -> std::optional<std::vector<std::size_t>> {
    std::vector<std::size_t> out(points, partition.size());
    for (const auto& [number, block] : std::views::enumerate(partition)) {
        if (block.empty() || !std::ranges::is_sorted(block)) {
            return std::nullopt;
        }
        for (const std::size_t p : block) {
            if (p >= points || out.at(p) != partition.size()) {
                return std::nullopt;
            }
            out.at(p) = static_cast<std::size_t>(number);
        }
    }
    return is_noncrossing(out) ? std::optional{out} : std::nullopt;  // no point is left out, by the count
}

auto product_over(const SetPartition& partition, std::span<const BigRational> values) -> BigRational {
    return std::ranges::fold_left(partition, one(), [&](const BigRational& p, const auto& block) { return p.multiply(values.first(block.size()).back()); });
}

// m_n(a b) = sum over the noncrossing p of k_p(a) m_K(p)(b).
auto product_by_partitions(std::span<const BigRational> a, std::span<const BigRational> b) -> Result<MomentList> {
    return free_cumulants(a).and_then([&](const MomentList& k) -> Result<MomentList> {
        MomentList out;
        return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, a.size() + 1)), [&](std::size_t n) -> Result<void> {
            return noncrossing_partitions(n).and_then([&](const auto& partitions) -> Result<void> {
                BigRational sum;
                return try_for_each(partitions, [&](const SetPartition& p) -> Result<void> {
                    return kreweras_complement(p).transform([&](const auto& complement) { sum = sum.add(product_over(p, k).multiply(product_over(complement, b))); });
                }).transform([&] { out.push_back(sum); });
            });
        }).and_then([&]() -> Result<MomentList> { return std::move(out); });
    });
}

}  // namespace

auto noncrossing_partitions(std::size_t n) -> Result<std::vector<SetPartition>> {
    if (n > kMaxPartitioned) {
        return make_error<std::vector<SetPartition>>(MathError::not_implemented);
    }
    std::vector<SetPartition> out;
    SetPartition partition;
    // Each point starts a block or joins an open one, which closes the blocks opened after it.
    const auto place = [&](this const auto& self, std::size_t point, const std::vector<std::size_t>& open) -> void {
        if (point == n) {
            out.push_back(partition);
            return;
        }
        for (std::size_t kept = open.size(); kept > 0; --kept) {
            const std::vector<std::size_t> still(open.begin(), std::next(open.begin(), static_cast<std::ptrdiff_t>(kept)));
            partition.at(still.back()).push_back(point);
            self(point + 1, still);
            partition.at(still.back()).pop_back();
        }
        std::vector<std::size_t> more = open;
        more.push_back(partition.size());
        partition.push_back({point});
        self(point + 1, more);
        partition.pop_back();
    };
    place(0, {});
    return out;
}

auto kreweras_complement(const SetPartition& partition) -> Result<SetPartition> {
    std::size_t points = 0;
    for (const auto& block : partition) {
        points = std::min(points + std::min(block.size(), kMaxPoints + 1), kMaxPoints + 1);
    }
    if (points > kMaxPoints) {
        return make_error<SetPartition>(MathError::not_implemented);
    }
    if (!block_numbers(partition, points)) {
        return make_error<SetPartition>(MathError::domain_error);
    }
    // As permutations with the blocks for cycles, the complement is the inverse of p after the shift i -> i + 1.
    std::vector<std::size_t> before(points);
    for (const auto& block : partition) {
        before.at(block.front()) = block.back();
        for (const auto& [i, next] : std::views::zip(block, block | std::views::drop(1))) {
            before.at(next) = i;
        }
    }
    SetPartition out;
    std::vector<bool> done(points, false);
    for (std::size_t start = 0; start < points; ++start) {
        if (done.at(start)) {
            continue;
        }
        std::vector<std::size_t>& block = out.emplace_back();
        for (std::size_t i = start; !done.at(i); i = before.at((i + 1) % points)) {
            done.at(i) = true;
            block.push_back(i);
        }
        std::ranges::sort(block);
    }
    return out;
}

auto free_cumulants(std::span<const BigRational> moments) -> Result<MomentList> {
    // With M(z) = 1 + m_1 z + .. and C(z) = 1 + k_1 z + ..: M(z) = C(z M(z)), so C = M composed with the inverse of z M.
    return check(moments.size()).and_then([&] {
        const std::size_t order = moments.size() + 1;
        return series_of(moments, one(), 1, order).and_then(series_reversion).and_then([&](const BigPowerSeries& inverse) {
            return series_of(moments, one(), 0, order).and_then([&](const BigPowerSeries& m) { return m.compose(inverse); });
        });
    }).transform([&](const BigPowerSeries& c) { return coefficients_of(c, 1, moments.size()); });
}
auto moments_from_free_cumulants(std::span<const BigRational> cumulants) -> Result<MomentList> {
    // z M(z) is the inverse of w / C(w).
    return check(cumulants.size()).and_then([&] {
        const std::size_t order = cumulants.size() + 2;
        return series_of(cumulants, one(), 0, order).and_then([&](const BigPowerSeries& c) { return c.inverse(); }).and_then([&](const BigPowerSeries& r) {
            return BigPowerSeries::variable(order).and_then([&](const BigPowerSeries& w) { return w.multiply(r); });
        }).and_then(series_reversion);
    }).transform([&](const BigPowerSeries& zm) { return coefficients_of(zm, 2, cumulants.size()); });
}

auto r_transform(std::span<const BigRational> moments) -> Result<BigPowerSeries> {
    return free_cumulants(moments).and_then([](const MomentList& k) {
        return k.size() < 2 ? make_error<BigPowerSeries>(MathError::not_implemented) : BigPowerSeries::from_coeffs(k, k.size());
    });
}
auto free_s_transform(std::span<const BigRational> moments) -> Result<MomentList> {
    return check(moments.size()).and_then([&]() -> Result<MomentList> {
        if (moments.front().is_zero()) {
            return make_error<MomentList>(MathError::undefined_value);
        }
        const std::size_t order = moments.size() + 1;
        return series_of(moments, BigRational{}, 0, order).and_then(series_reversion).transform([&](const BigPowerSeries& chi) {
            // (1 + z) chi(z) / z.
            MomentList out;
            for (std::size_t i = 1; i < order; ++i) {
                out.push_back(chi.coefficient(i).add(chi.coefficient(i - 1)));
            }
            return out;
        });
    });
}
auto moments_from_free_s_transform(std::span<const BigRational> coefficients) -> Result<MomentList> {
    return check(coefficients.size()).and_then([&]() -> Result<MomentList> {
        if (coefficients.front().is_zero()) {
            return make_error<MomentList>(MathError::undefined_value);
        }
        // chi = z S(z) / (1 + z).
        MomentList chi;
        BigRational last;
        for (const BigRational& c : coefficients) {
            last = c.subtract(last);
            chi.push_back(last);
        }
        return series_of(chi, BigRational{}, 0, chi.size() + 1).and_then(series_reversion).transform([&](const BigPowerSeries& psi) {
            return coefficients_of(psi, 1, chi.size());
        });
    });
}

auto semicircle_moments(const BigRational& mean, const BigRational& variance, std::size_t n) -> Result<MomentList> {
    return check(n).and_then([&]() -> Result<MomentList> {
        if (variance.sign() < 0) {
            return make_error<MomentList>(MathError::domain_error);
        }
        MomentList k(n);
        k.front() = mean;
        if (n > 1) {
            k.at(1) = variance;
        }
        return moments_from_free_cumulants(k);
    });
}
auto free_poisson_moments(const BigRational& rate, const BigRational& jump, std::size_t n) -> Result<MomentList> {
    return check(n).and_then([&]() -> Result<MomentList> {
        if (rate.sign() < 0) {
            return make_error<MomentList>(MathError::domain_error);
        }
        MomentList k;
        BigRational next = rate;
        for (std::size_t i = 0; i < n; ++i) {
            next = next.multiply(jump);
            k.push_back(next);
        }
        return moments_from_free_cumulants(k);
    });
}

auto free_additive_convolution(std::span<const BigRational> a, std::span<const BigRational> b) -> Result<MomentList> {
    const std::size_t n = std::min(a.size(), b.size());
    return free_cumulants(a.first(n)).and_then([&](const MomentList& k) {
        return free_cumulants(b.first(n)).and_then([&](const MomentList& l) {
            MomentList sum;
            std::ranges::transform(k, l, std::back_inserter(sum), [](const BigRational& x, const BigRational& y) { return x.add(y); });
            return moments_from_free_cumulants(sum);
        });
    });
}
auto free_multiplicative_convolution(std::span<const BigRational> a, std::span<const BigRational> b) -> Result<MomentList> {
    const std::size_t n = std::min(a.size(), b.size());
    return check(n).and_then([&]() -> Result<MomentList> {
        if (a.front().is_zero() || b.front().is_zero()) {
            return product_by_partitions(a.first(n), b.first(n));
        }
        return free_s_transform(a.first(n)).and_then([&](const MomentList& s) {
            return free_s_transform(b.first(n)).and_then([&](const MomentList& u) {
                MomentList product(n);
                for (const auto& [i, x] : std::views::enumerate(s)) {
                    for (auto&& [out, y] : std::views::zip(product | std::views::drop(i), u)) {
                        out = out.add(x.multiply(y));
                    }
                }
                return moments_from_free_s_transform(product);
            });
        });
    });
}
auto free_convolution_power(std::span<const BigRational> moments, const BigRational& t) -> Result<MomentList> {
    return free_cumulants(moments).and_then([&](MomentList k) {
        std::ranges::for_each(k, [&](BigRational& x) { x = x.multiply(t); });
        return moments_from_free_cumulants(k);
    });
}

auto free_ito_formula(const BigRationalPoly& p, std::span<const BigRational> moments) -> Result<FreeIto> {
    const auto degree = static_cast<std::size_t>(std::max<std::int64_t>(p.degree(), 0));
    if (degree > kMaxMoments) {
        return make_error<FreeIto>(MathError::not_implemented);
    }
    if (moments.size() + 2 < degree) {
        return make_error<FreeIto>(MathError::domain_error);
    }
    FreeIto out;
    std::vector<BigRational> drift(degree);
    for (std::size_t n = 1; n <= degree; ++n) {
        const BigRational c = p.coefficient(n);
        if (c.is_zero()) {
            continue;
        }
        for (std::size_t i = 0; i < n; ++i) {
            out.noise.emplace(std::pair{i, n - 1 - i}, c);
        }
        for (std::size_t j = 0; j + 2 <= n; ++j) {
            const BigRational m = j == 0 ? one() : moments.first(j).back();
            const auto ways = BigRational::from_int(static_cast<std::int64_t>(n - 1 - j));
            BigRational& entry = drift.at(n - 2 - j);
            entry = entry.add(c.multiply(ways).multiply(m));
        }
    }
    out.drift = BigRationalPoly::from_coeffs(std::move(drift));
    return out;
}

}  // namespace nimblecas
