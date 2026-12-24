// The implementation of nimblecas.infinite_products.
// @author Olumuyiwa Oluwasanmi

module nimblecas.infinite_products;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expr_operators;
import nimblecas.singularities;
import nimblecas.complex_expressions;

namespace nimblecas {
namespace {

using C = std::complex<double>;

constexpr std::int64_t kMostShift = 1000;

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto inverse(const Expr& e) -> Expr { return Expr::power(e, num(-1)); }
auto pi_symbol() -> Expr { return Expr::symbol("pi"); }
auto finite(C z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

auto whole(const Expr& e) -> std::optional<std::int64_t> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    const auto n = c ? get_ref<std::int64_t>(c->get().value) : std::nullopt;
    return n ? std::optional{n->get()} : std::nullopt;
}
auto real_value(const Expr& e) -> std::optional<double> {
    const auto v = eval_complex(e, {});
    return v && std::abs(v->imag()) < 1e-12 * (1 + std::abs(*v)) ? std::optional{v->real()} : std::nullopt;
}

// Zeros and poles, each as often as its order.
struct Points {
    std::vector<Expr> zeros;
    std::vector<Expr> poles;
};
auto points_of(const Expr& f, std::string_view n) -> Result<Points> {
    constexpr double everywhere = 1e9;
    return zip_results(isolated_singularities(f, n, {}, everywhere), complex_zeros(f, n, {}, everywhere)).transform([](const auto& found) {
        const auto& [singular, zeros] = found;
        Points out;
        for (const Singularity& s : singular) {
            out.poles.append_range(std::views::repeat(s.point, std::max<std::int64_t>(-s.order, 0)));
        }
        for (const ComplexZero& z : zeros) {
            out.zeros.append_range(std::views::repeat(z.point, z.multiplicity));
        }
        return out;
    });
}

// A quotient of gamma functions of the arguments above and below, times a factor.
class GammaQuotient {
public:
    GammaQuotient(std::vector<Expr> above, std::vector<Expr> below) : above_(std::move(above)), below_(std::move(below)) {}

    [[nodiscard]] auto value() -> Result<Expr> {
        // First what cancels, so that no factorials are multiplied out for nothing.
        return cancel()
            .and_then([&] { return shift_real(above_, true); })
            .and_then([&] { return shift_real(below_, false); })
            .and_then([&] { return cancel(); })
            .and_then([&] { return reflect(above_, true); })
            .and_then([&] { return reflect(below_, false); })
            .and_then([&] {
                const auto gammas = [](const std::vector<Expr>& args) {
                    return Expr::product(args | std::views::transform([](const Expr& a) {
                                             return a == num(1) ? num(1) : a == *Expr::rational(1, 2) ? Expr::power(pi_symbol(), *Expr::rational(1, 2)) : Expr::apply("gamma", {a});
                                         }) | std::ranges::to<std::vector<Expr>>());
                };
                return cartesian_form(factor_ * gammas(above_) / gammas(below_));
            });
    }

private:
    auto multiply(const Expr& e, bool above) -> void { factor_ = above ? factor_ * e : factor_ / e; }

    // gamma(u + m) = u (u + 1) ... (u + m - 1) gamma(u).
    auto rising(const Expr& u, std::int64_t m, bool above) -> Result<void> {
        if (std::abs(m) > kMostShift) {
            return make_error<void>(MathError::not_implemented);
        }
        for (std::int64_t k = std::min<std::int64_t>(m, 0); k < std::max<std::int64_t>(m, 0); ++k) {
            multiply(u + num(k), above == (m > 0));
        }
        return {};
    }
    // Real arguments go to (0, 1].
    auto shift_real(std::vector<Expr>& args, bool above) -> Result<void> {
        for (Expr& a : args) {
            const auto v = real_value(a);
            if (!v || std::abs(*v) > static_cast<double>(kMostShift)) {
                continue;
            }
            const auto known = whole(a);
            const std::int64_t m = known ? *known - 1 : static_cast<std::int64_t>(std::ceil(*v)) - 1;
            const auto low = cartesian_form(a - num(m));
            if (!low) {
                return make_error<void>(low.error());
            }
            if (const auto done = rising(*low, m, above); !done) {
                return done;
            }
            a = *low;
        }
        return {};
    }
    // gamma(u + m) above and gamma(u) below.
    auto cancel() -> Result<void> {
        for (auto a = above_.begin(); a != above_.end();) {
            auto other = below_.begin();
            std::optional<std::int64_t> distance;
            for (; other != below_.end(); ++other) {
                const auto d = cartesian_form(*a - *other);
                distance = d ? whole(*d) : std::nullopt;
                if (distance) {
                    break;
                }
            }
            if (!distance) {
                ++a;
                continue;
            }
            if (const auto done = rising(*other, *distance, true); !done) {
                return done;
            }
            below_.erase(other);
            a = above_.erase(a);
        }
        return {};
    }
    // gamma(u) gamma(1 - u) = pi / sin(pi u).
    auto reflect(std::vector<Expr>& args, bool above) -> Result<void> {
        for (std::size_t k = 0; k < args.size();) {
            const Expr u = args[k];
            std::optional<std::int64_t> sum;
            std::size_t other = k + 1;
            for (; other < args.size(); ++other) {
                const auto s = cartesian_form(u + args[other]);
                sum = s ? whole(*s) : std::nullopt;
                if (sum) {
                    break;
                }
            }
            if (!sum || u == num(1)) {
                ++k;
                continue;
            }
            if (const auto done = rising(num(1) - u, *sum - 1, above); !done) {
                return done;
            }
            multiply(pi_symbol() / Expr::apply("sin", {pi_symbol() * u}), above);
            args.erase(std::next(args.begin(), static_cast<std::ptrdiff_t>(other)));
            args.erase(std::next(args.begin(), static_cast<std::ptrdiff_t>(k)));
        }
        return {};
    }

    std::vector<Expr> above_;
    std::vector<Expr> below_;
    Expr factor_ = num(1);
};

// log(1 + w) without loss for a small w.
auto log_of(C v) -> C {
    const C w = v - 1.0;
    return std::abs(w) < 1e-3 ? w * (1.0 - w * (0.5 - w * (1.0 / 3 - w * (0.25 - w * (0.2 - w / 6.0))))) : std::log(v);
}

}  // namespace

auto rational_product(const Expr& f, std::string_view n, std::int64_t from) -> Result<Expr> {
    if (n.empty() || n == "i" || std::abs(from) > 1'000'000) {
        return make_error<Expr>(MathError::domain_error);
    }
    const std::array<std::string, 1> names{std::string{n}};
    const auto rational = [&](this const auto& self, const Expr& e) -> bool {
        const auto all = [&](const std::vector<Expr>& items) { return std::ranges::all_of(items, self); };
        if (e == Expr::symbol(names.front()) || get_ref<ConstantNode>(e.node().value)) {
            return true;
        }
        if (const auto s = get_ref<AddNode>(e.node().value)) {
            return all(s->get().terms);
        }
        if (const auto m = get_ref<MulNode>(e.node().value)) {
            return all(m->get().factors);
        }
        const auto p = get_ref<PowerNode>(e.node().value);
        return p && whole(p->get().exponent) && self(p->get().base);
    };
    const Expr symbol = Expr::symbol(names.front());
    const auto simple = simplify(f);
    if (!simple || !rational(*simple)) {
        return make_error<Expr>(simple ? MathError::domain_error : simple.error());
    }
    // It converges when f = 1 + O(1/n^2): with f(1/t) = 1 + 0 t + ...
    const auto far = laurent_coefficients(substitute(*simple, symbol, inverse(symbol)), n, num(0), -1, 1);
    const auto points = points_of(*simple, n);
    if (!far || !points) {
        return make_error<Expr>(!far ? far.error() : points.error());
    }
    const auto on_the_way = [&](const Expr& p) {
        const auto k = whole(p);
        return k && *k >= from;
    };
    const auto pole = singularity_at(substitute(*simple, symbol, inverse(symbol)), n, num(0));
    if (!pole) {
        return make_error<Expr>(pole.error());
    }
    if (std::ranges::any_of(points->poles, on_the_way) || pole->order != 0 || (*far)[1] != num(1) || (*far)[2] != num(0)) {
        return make_error<Expr>(MathError::domain_error);
    }
    if (std::ranges::any_of(points->zeros, on_the_way)) {
        return num(0);
    }
    const auto arguments = [&](const std::vector<Expr>& at) { return try_transform(at, [&](const Expr& p) { return cartesian_form(num(from) - p); }); };
    return zip_results(arguments(points->poles), arguments(points->zeros)).and_then([](const auto& args) {
        const auto& [above, below] = args;
        return GammaQuotient(above, below).value();
    });
}

auto infinite_product(const ProductFactor& factor, std::int64_t from) -> Result<ProductValue> {
    constexpr std::int64_t first_count = 16;
    constexpr int levels = 13;
    if (!factor || std::abs(from) > 1'000'000'000'000) {
        return make_error<ProductValue>(MathError::domain_error);
    }
    C sum{};
    C lost{};  // what rounding took from the sum (Kahan)
    double size = 0.0;
    std::int64_t done = 0;
    std::vector<C> row;
    ProductValue best{{}, std::numeric_limits<double>::infinity()};
    for (int level = 0; level < levels; ++level) {
        for (const std::int64_t end = first_count << level; done < end; ++done) {
            const C v = factor(from + done);
            if (!finite(v)) {
                return make_error<ProductValue>(MathError::domain_error);
            }
            if (v == 0.0) {
                return ProductValue{{}, 0.0};
            }
            const C term = log_of(v) - lost;
            const C next = sum + term;
            lost = (next - sum) - term;
            sum = next;
            size = std::max(size, std::abs(sum));
        }
        // Richardson's table in 1/N, whose rows are kept one at a time.
        std::vector<C> now{sum};
        for (const auto [k, old] : std::views::enumerate(row)) {
            const double scale = std::exp2(static_cast<double>(k + 1)) - 1.0;
            now.push_back(now.back() + (now.back() - old) / scale);
        }
        // The factors come rounded, each on its own.
        const double rounding = 1e-15 * (1.0 + size) + 2e-16 * std::sqrt(static_cast<double>(done));
        for (const auto& [a, b] : std::views::zip(now, row)) {
            const double change = std::abs(a - b) + rounding;
            if (level >= 3 && change < best.error) {
                best = {a, change};
            }
        }
        row = std::move(now);
    }
    // A sum that still moves like a diverging one can hide in one entry of the table; the last two rows
    // of partial sums have to be near the limit, too.
    const C value = std::exp(best.value);
    const bool settled = best.error <= 1e-7 && std::abs(row.front() - best.value) <= 1e-2;
    return settled && finite(value) ? Result<ProductValue>{ProductValue{value, best.error * std::abs(value)}} : make_error<ProductValue>(MathError::not_converged);
}

auto weierstrass_factor(std::complex<double> z, std::size_t p) -> Result<std::complex<double>> {
    if (p > 64 || !finite(z)) {
        return make_error<C>(MathError::domain_error);
    }
    C sum{};
    if (std::abs(z) < 0.5) {
        // ln E_p = -(z^(p+1)/(p+1) + z^(p+2)/(p+2) + ...), where nothing cancels.
        C power = std::pow(z, static_cast<int>(p));
        for (std::size_t k = p + 1; k < p + 60; ++k) {
            power *= z;
            sum -= power / static_cast<double>(k);
        }
        return std::exp(sum);
    }
    C power{1.0, 0.0};
    for (std::size_t k = 1; k <= p; ++k) {
        power *= z;
        sum += power / static_cast<double>(k);
    }
    const C value = (1.0 - z) * std::exp(sum);
    return finite(value) ? Result<C>{value} : make_error<C>(MathError::domain_error);
}

auto canonical_product(const ProductFactor& zero, std::size_t p, std::complex<double> z) -> Result<ProductValue> {
    if (!zero || p > 64 || !finite(z)) {
        return make_error<ProductValue>(MathError::domain_error);
    }
    const C none{std::numeric_limits<double>::quiet_NaN(), 0.0};
    return infinite_product([&](std::int64_t n) {
        const C a = zero(n);
        return a == 0.0 ? none : weierstrass_factor(z / a, p).value_or(none);
    }, 1);
}

auto blaschke_product(std::span<const std::complex<double>> zeros, std::complex<double> z) -> Result<std::complex<double>> {
    if (!finite(z) || std::abs(z) > 1.0 + 1e-12) {
        return make_error<C>(MathError::domain_error);
    }
    return try_fold(zeros, C{1.0, 0.0}, [&](C so_far, C a) -> Result<C> {
        const double r = std::abs(a);
        if (!finite(a) || r >= 1.0) {
            return make_error<C>(MathError::domain_error);
        }
        const C next = a == 0.0 ? so_far * z : so_far * (r / a) * ((a - z) / (1.0 - std::conj(a) * z));
        return finite(next) ? Result<C>{next} : make_error<C>(MathError::domain_error);
    });
}

auto elementary_product(std::string_view function, std::string_view z, std::string_view n) -> Result<ElementaryProduct> {
    const auto reserved = [](std::string_view s) { return s.empty() || s == "i" || s == "pi" || s == "e"; };
    if (z == n || reserved(z) || reserved(n)) {
        return make_error<ElementaryProduct>(MathError::domain_error);
    }
    const Expr x = Expr::symbol(std::string{z});
    const Expr k = Expr::symbol(std::string{n});
    const Expr ratio = x * x / (pi_symbol() * pi_symbol());
    const Expr at_whole = ratio / (k * k);
    const Expr at_half = ratio / Expr::power(k - inverse(num(2)), num(2));
    if (function == "sin") {
        return ElementaryProduct{x, num(1) - at_whole, 1};
    }
    if (function == "sinh") {
        return ElementaryProduct{x, num(1) + at_whole, 1};
    }
    if (function == "cos") {
        return ElementaryProduct{num(1), num(1) - at_half, 1};
    }
    if (function == "cosh") {
        return ElementaryProduct{num(1), num(1) + at_half, 1};
    }
    if (function == "gamma") {
        return ElementaryProduct{inverse(x), Expr::power(num(1) + inverse(k), x) / (num(1) + x / k), 1};
    }
    return make_error<ElementaryProduct>(MathError::not_implemented);
}

}  // namespace nimblecas
