// Transforms of finite signals, thresholding and best basis of nimblecas.wavelet_design.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wavelet_design;

import std;
import nimblecas.core;
import nimblecas.wavelets;

namespace nimblecas::wavelet_design {
namespace {

using RVector = std::vector<double>;
using Bank = wavelets::FilterBank;

constexpr std::size_t kMaxSamples = std::size_t{1} << 20U;

[[nodiscard]] auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
[[nodiscard]] auto admit(std::span<const double> x) -> std::optional<MathError> {
    if (x.size() > kMaxSamples) {
        return MathError::not_implemented;
    }
    if (x.empty() || !all_finite(x)) {
        return MathError::domain_error;
    }
    return std::nullopt;
}

// The inverses below are transposes, right only for an orthonormal bank.
[[nodiscard]] auto orthonormal(const Bank& bank) -> bool {
    const std::size_t length = bank.analysis_lo.size();
    if (length < 2 || length % 2 != 0 || length > 128 || bank.analysis_hi.size() != length ||
        bank.synthesis_lo != bank.analysis_lo || bank.synthesis_hi != bank.analysis_hi) {
        return false;
    }
    const std::array<std::span<const double>, 2> filters{bank.analysis_lo, bank.analysis_hi};
    for (std::size_t a = 0; a < 2; ++a) {
        for (std::size_t b = 0; b < 2; ++b) {
            for (std::size_t lag = 0; lag < length; lag += 2) {
                double sum = 0.0;
                for (std::size_t k = 0; k + lag < length; ++k) {
                    sum += filters.at(a)[k] * filters.at(b).subspan(k + lag, 1).front();
                }
                const double want = a == b && lag == 0 ? 1.0 : 0.0;
                if (!(std::abs(sum - want) <= 1e-7)) {
                    return false;
                }
            }
        }
    }
    return true;
}

[[nodiscard]] auto extended(std::span<const double> x, std::int64_t i, Extension mode) -> double {
    const auto n = static_cast<std::int64_t>(x.size());
    const auto at = [&x](std::int64_t j) { return x[static_cast<std::size_t>(j)]; };
    if (i >= 0 && i < n) {
        return at(i);
    }
    switch (mode) {
        case Extension::zero:
            return 0.0;
        case Extension::constant:
            return at(i < 0 ? 0 : n - 1);
        case Extension::periodic:
            return at(((i % n) + n) % n);
        case Extension::symmetric: {
            const std::int64_t r = ((i % (2 * n)) + 2 * n) % (2 * n);
            return at(r < n ? r : 2 * n - 1 - r);
        }
    }
    return 0.0;
}

[[nodiscard]] auto coefficient_count(std::size_t n, std::size_t length) -> std::size_t {
    return (n + length - 1) / 2;
}

[[nodiscard]] auto entropy_cost(const RVector& c) -> double {
    double cost = 0.0;
    for (double v : c) {
        const double e = v * v;
        if (e > 0.0) {
            cost -= e * std::log(e);
        }
    }
    return cost;
}

// Every detail band thresholded at the noise level sigma.
[[nodiscard]] auto shrunk(Pyramid pyramid, double sigma, Rule rule, Shrink kind) -> Result<Pyramid> {
    Result<Pyramid> state = std::move(pyramid);
    for (std::size_t level = 0; state && level < state->details.size(); ++level) {
        state = std::move(state).and_then([sigma, rule, kind, level](Pyramid p) {
            return threshold_value(p.details[level], sigma, rule)
                .and_then([&p, level, kind](double t) {
                    return apply_threshold(p.details[level], t, kind);
                })
                .transform([&p, level](RVector detail) {
                    p.details[level] = std::move(detail);
                    return std::move(p);
                });
        });
    }
    return state;
}

using Tree = std::vector<std::vector<RVector>>;

// The periodic packet tree, level by level.
[[nodiscard]] auto full_tree(std::span<const double> x, const Bank& bank, std::size_t depth)
    -> Result<Tree> {
    Result<Tree> tree = Tree{{RVector(x.begin(), x.end())}};
    for (std::size_t level = 1; level <= depth; ++level) {
        tree = std::move(tree).and_then([&bank](Tree t) {
            Result<std::vector<RVector>> next = std::vector<RVector>{};
            for (const RVector& node : t.back()) {
                next = std::move(next).and_then([&node, &bank](std::vector<RVector> bands) {
                    return wavelets::dwt(node, bank).transform(
                        [&bands](wavelets::DwtLevel split) {
                            bands.push_back(std::move(split.approx));
                            bands.push_back(std::move(split.detail));
                            return std::move(bands);
                        });
                });
            }
            return std::move(next).transform([&t](std::vector<RVector> bands) {
                t.push_back(std::move(bands));
                return std::move(t);
            });
        });
    }
    return tree;
}

// The cheaper of each node and its two children, from the bottom up.
[[nodiscard]] auto cheapest(const Tree& tree) -> Result<Basis> {
    struct Choice {
        std::vector<PacketNode> nodes;
        double cost;
    };
    const std::size_t depth = tree.size() - 1;
    std::vector<Choice> below;
    for (std::size_t level = depth + 1; level-- > 0;) {
        std::vector<Choice> here;
        for (std::size_t i = 0; i < tree[level].size(); ++i) {
            const double own = entropy_cost(tree[level][i]);
            if (!std::isfinite(own)) {
                return make_error<Basis>(MathError::overflow);
            }
            if (level < depth && below.at(2 * i).cost + below.at(2 * i + 1).cost < own) {
                Choice joined = std::move(below.at(2 * i));
                Choice& right = below.at(2 * i + 1);
                joined.cost += right.cost;
                std::ranges::move(right.nodes, std::back_inserter(joined.nodes));
                here.push_back(std::move(joined));
            } else {
                here.push_back({{PacketNode{level, i, tree[level][i]}}, own});
            }
        }
        below = std::move(here);
    }
    return Basis{std::move(below.front().nodes), below.front().cost};
}

// Adds a node to the stack and merges siblings on top of it into their parent.
[[nodiscard]] auto merged_onto(std::vector<PacketNode> stack, const PacketNode& node,
                               const Bank& bank) -> Result<std::vector<PacketNode>> {
    stack.push_back(node);
    Result<std::vector<PacketNode>> state = std::move(stack);
    const auto siblings = [](const std::vector<PacketNode>& s) {
        if (s.size() < 2) {
            return false;
        }
        const PacketNode& right = s.back();
        const PacketNode& left = s.at(s.size() - 2);
        return right.level == left.level && left.level != 0 && left.index % 2 == 0 &&
               right.index == left.index + 1;
    };
    while (state && siblings(*state)) {
        state = std::move(state).and_then([&bank](std::vector<PacketNode> s) {
            const PacketNode& right = s.back();
            const PacketNode& left = s.at(s.size() - 2);
            return wavelets::idwt(left.coefficients, right.coefficients, bank)
                .and_then([&s, &left](RVector joined) -> Result<std::vector<PacketNode>> {
                    if (!all_finite(joined)) {
                        return make_error<std::vector<PacketNode>>(MathError::overflow);
                    }
                    PacketNode parent{left.level - 1, left.index / 2, std::move(joined)};
                    s.pop_back();
                    s.back() = std::move(parent);
                    return std::move(s);
                });
        });
    }
    return state;
}

}  // namespace

auto decompose(std::span<const double> x, const Bank& bank, std::size_t levels, Extension mode)
    -> Result<Pyramid> {
    if (auto bad = admit(x)) {
        return make_error<Pyramid>(*bad);
    }
    if (levels == 0 || levels > 32 || !orthonormal(bank)) {
        return make_error<Pyramid>(MathError::domain_error);
    }
    const std::size_t length = bank.analysis_lo.size();
    Pyramid out;
    RVector current(x.begin(), x.end());
    for (std::size_t level = 0; level < levels; ++level) {
        const std::size_t count = coefficient_count(current.size(), length);
        RVector approx(count, 0.0);
        RVector detail(count, 0.0);
        const auto offset = static_cast<std::int64_t>(length / 2 - 1);
        for (std::size_t c = 0; c < count; ++c) {
            const std::int64_t first = 2 * (static_cast<std::int64_t>(c) - offset);
            for (std::size_t k = 0; k < length; ++k) {
                const double v = extended(current, first + static_cast<std::int64_t>(k), mode);
                approx[c] += bank.analysis_lo[k] * v;
                detail[c] += bank.analysis_hi[k] * v;
            }
        }
        if (!all_finite(approx) || !all_finite(detail)) {
            return make_error<Pyramid>(MathError::overflow);
        }
        out.lengths.push_back(current.size());
        out.details.push_back(std::move(detail));
        current = std::move(approx);
    }
    out.approx = std::move(current);
    return out;
}

auto reconstruct(const Pyramid& pyramid, const Bank& bank) -> Result<RVector> {
    const std::size_t levels = pyramid.details.size();
    if (levels == 0 || levels > 32 || pyramid.lengths.size() != levels || !orthonormal(bank)) {
        return make_error<RVector>(MathError::domain_error);
    }
    const std::size_t length = bank.analysis_lo.size();
    if (auto bad = admit(pyramid.approx)) {
        return make_error<RVector>(*bad);
    }
    RVector current = pyramid.approx;
    for (std::size_t level = levels; level-- > 0;) {
        const RVector& detail = pyramid.details[level];
        const std::size_t n = pyramid.lengths[level];
        if (n == 0 || n > kMaxSamples || current.size() != coefficient_count(n, length) ||
            detail.size() != current.size() || !all_finite(detail)) {
            return make_error<RVector>(MathError::domain_error);
        }
        RVector x(n, 0.0);
        const auto offset = static_cast<std::int64_t>(length / 2 - 1);
        for (std::size_t c = 0; c < current.size(); ++c) {
            const std::int64_t first = 2 * (static_cast<std::int64_t>(c) - offset);
            for (std::size_t k = 0; k < length; ++k) {
                const std::int64_t m = first + static_cast<std::int64_t>(k);
                if (m >= 0 && m < static_cast<std::int64_t>(n)) {
                    x[static_cast<std::size_t>(m)] +=
                        bank.analysis_lo[k] * current[c] + bank.analysis_hi[k] * detail[c];
                }
            }
        }
        if (!all_finite(x)) {
            return make_error<RVector>(MathError::overflow);
        }
        current = std::move(x);
    }
    return current;
}

auto stationary_decompose(std::span<const double> x, const Bank& bank, std::size_t levels)
    -> Result<Stationary> {
    if (auto bad = admit(x)) {
        return make_error<Stationary>(*bad);
    }
    if (levels == 0 || levels > 30 || !orthonormal(bank)) {
        return make_error<Stationary>(MathError::domain_error);
    }
    Result<Stationary> state = Stationary{.details = {}, .approx = RVector(x.begin(), x.end())};
    for (std::size_t level = 1; level <= levels; ++level) {
        state = std::move(state).and_then([&bank, level](Stationary s) {
            return wavelets::swt(s.approx, bank, level)
                .and_then([&s](wavelets::SwtLevel next) -> Result<Stationary> {
                    if (!all_finite(next.approx) || !all_finite(next.detail)) {
                        return make_error<Stationary>(MathError::overflow);
                    }
                    s.details.push_back(std::move(next.detail));
                    s.approx = std::move(next.approx);
                    return std::move(s);
                });
        });
    }
    return state;
}

auto stationary_reconstruct(const Stationary& s, const Bank& bank) -> Result<RVector> {
    if (auto bad = admit(s.approx)) {
        return make_error<RVector>(*bad);
    }
    const std::size_t n = s.approx.size();
    if (s.details.empty() || s.details.size() > 30 || !orthonormal(bank) ||
        !std::ranges::all_of(s.details, [n](const RVector& d) {
            return d.size() == n && all_finite(d);
        })) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector current = s.approx;
    for (std::size_t level = s.details.size(); level-- > 0;) {
        const std::size_t dilation = (std::size_t{1} << level) % n;
        const RVector& detail = s.details[level];
        RVector x(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            std::size_t at = i;
            for (std::size_t k = 0; k < bank.analysis_lo.size(); ++k) {
                x[at] += 0.5 * (bank.analysis_lo[k] * current[i] + bank.analysis_hi[k] * detail[i]);
                at = (at + dilation) % n;
            }
        }
        if (!all_finite(x)) {
            return make_error<RVector>(MathError::overflow);
        }
        current = std::move(x);
    }
    return current;
}

auto apply_threshold(std::span<const double> values, double threshold, Shrink kind)
    -> Result<RVector> {
    if (auto bad = admit(values)) {
        return make_error<RVector>(*bad);
    }
    if (!(threshold >= 0.0) || !std::isfinite(threshold)) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector out;
    for (double v : values) {
        const bool keep = std::abs(v) > threshold;
        out.push_back(!keep ? 0.0 : kind == Shrink::hard ? v : v - std::copysign(threshold, v));
    }
    return out;
}

auto noise_deviation(std::span<const double> detail) -> Result<double> {
    if (auto bad = admit(detail)) {
        return make_error<double>(*bad);
    }
    RVector size;
    for (double v : detail) {
        size.push_back(std::abs(v));
    }
    std::ranges::sort(size);
    const std::size_t n = size.size();
    const double median = n % 2 == 1 ? size.at(n / 2)
                                     : 0.5 * size.at(n / 2 - 1) + 0.5 * size.at(n / 2);
    const double sigma = median / 0.6744897501960817;
    if (!std::isfinite(sigma)) {
        return make_error<double>(MathError::overflow);
    }
    return sigma;
}

auto threshold_value(std::span<const double> detail, double sigma, Rule rule) -> Result<double> {
    if (auto bad = admit(detail)) {
        return make_error<double>(*bad);
    }
    if (!(sigma >= 0.0) || !std::isfinite(sigma)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto n = static_cast<double>(detail.size());
    if (sigma == 0.0) {
        return 0.0;
    }
    if (rule == Rule::universal) {
        const double t = sigma * std::sqrt(2.0 * std::log(n));
        return std::isfinite(t) ? Result<double>{t} : make_error<double>(MathError::overflow);
    }
    RVector squares;
    double mean = 0.0;
    double largest = 0.0;
    for (double v : detail) {
        const double u = v / sigma;
        squares.push_back(u * u);
        mean += u * u / n;
        largest = std::max(largest, std::abs(u));
    }
    if (!std::isfinite(mean)) {
        return make_error<double>(MathError::overflow);
    }
    if (rule == Rule::bayes) {
        const double signal = std::sqrt(std::max(0.0, mean - 1.0));
        const double t = signal > 0.0 ? std::min(largest, 1.0 / signal) : largest;
        return t * sigma;
    }
    // SURE(t) = n - 2 #{u^2 <= t^2} + sum min(u^2, t^2), minimized over 0 and the |u_i|.
    std::ranges::sort(squares);
    double best = n;
    double best_square = 0.0;
    double below = 0.0;
    for (std::size_t i = 0; i < squares.size(); ++i) {
        below += squares[i];
        const auto count = static_cast<double>(i + 1);
        const double risk = n - 2.0 * count + below + (n - count) * squares[i];
        const bool last_of_tie = i + 1 == squares.size() || squares.at(i + 1) != squares[i];
        if (last_of_tie && risk < best) {
            best = risk;
            best_square = squares[i];
        }
    }
    return std::sqrt(best_square) * sigma;
}

auto denoise(std::span<const double> x, const Bank& bank, std::size_t levels, Rule rule,
             Shrink kind) -> Result<RVector> {
    return decompose(x, bank, levels, Extension::symmetric)
        .and_then([rule, kind](Pyramid pyramid) {
            return noise_deviation(pyramid.details.front())
                .and_then([&pyramid, rule, kind](double sigma) {
                    return shrunk(std::move(pyramid), sigma, rule, kind);
                });
        })
        .and_then([&bank](const Pyramid& pyramid) { return reconstruct(pyramid, bank); });
}

auto best_basis(std::span<const double> x, const Bank& bank, std::size_t depth) -> Result<Basis> {
    if (auto bad = admit(x)) {
        return make_error<Basis>(*bad);
    }
    if (depth > 16 || !orthonormal(bank) || x.size() % (std::size_t{1} << depth) != 0) {
        return make_error<Basis>(MathError::domain_error);
    }
    return full_tree(x, bank, depth).and_then(cheapest);
}

auto from_basis(const Basis& basis, const Bank& bank) -> Result<RVector> {
    if (basis.nodes.empty() || basis.nodes.size() > (std::size_t{1} << 16U) || !orthonormal(bank)) {
        return make_error<RVector>(MathError::domain_error);
    }
    // Left to right, two siblings on a stack merge into their parent.
    Result<std::vector<PacketNode>> stack = std::vector<PacketNode>{};
    std::size_t total = 0;
    for (const PacketNode& node : basis.nodes) {
        total += node.coefficients.size();
        if (auto bad = admit(node.coefficients)) {
            return make_error<RVector>(*bad);
        }
        if (node.level > 16 || total > kMaxSamples) {
            return make_error<RVector>(MathError::domain_error);
        }
        stack = std::move(stack).and_then([&node, &bank](std::vector<PacketNode> s) {
            return merged_onto(std::move(s), node, bank);
        });
    }
    return std::move(stack).and_then([](std::vector<PacketNode> s) -> Result<RVector> {
        if (s.size() != 1 || s.front().level != 0 || s.front().index != 0) {
            return make_error<RVector>(MathError::domain_error);
        }
        return std::move(s.front().coefficients);
    });
}

}  // namespace nimblecas::wavelet_design
