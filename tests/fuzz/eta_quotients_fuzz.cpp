// Fuzz tests for nimblecas.eta_quotients (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Level, character and orders at the cusps are checked with values: f is computed at z and at its image under a matrix of the group, and
// near a cusp. Relations are made from known ones by multiplication and rescaling.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.integers;
import nimblecas.fuzz;
import nimblecas.q_products;
import nimblecas.eta_quotients;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto close(const Result<C>& a, const Result<C>& b, double tolerance) -> bool {
    return zip_results(a, b).transform([&](const auto& p) { return std::abs(std::get<0>(p) - std::get<1>(p)) <= tolerance * std::abs(std::get<1>(p)); }).value_or(false);
}

struct Case {
    EtaQuotient f;
    EtaQuotient g;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("[{} | {}]", f.to_string(), g.to_string()); }
};
auto cases() -> fuzz::Domain<Case> {
    return {.draw = [](fuzz::Source& s) {
        static constexpr std::array<std::int64_t, 9> kDivisors{1, 2, 3, 4, 5, 6, 8, 9, 12};
        const auto draw = [&] {
            std::map<std::int64_t, std::int64_t> e;
            const std::uint64_t count = s.below(4);
            for (std::uint64_t k = 0; k < count; ++k) {
                const auto d = kDivisors.at(static_cast<std::size_t>(s.below(kDivisors.size())));
                e[d] = static_cast<std::int64_t>(s.below(13)) - 6;
            }
            return EtaQuotient::make(std::move(e)).value_or(EtaQuotient{});
        };
        EtaQuotient f = draw();
        EtaQuotient g = draw();
        return Case{std::move(f), std::move(g)};
    }};
}

auto algebra(const Case& c) -> fuzz::Verdict {
    const auto product = c.f.multiply(c.g);
    const auto times = [](const QSeries& x, const QSeries& y) {
        QSeries out(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) {
            for (const auto& [to, from] : std::views::zip(std::span{out}.subspan(i), y)) {
                to = to + x[i] * from;
            }
        }
        return out;
    };
    if (product.and_then([](const EtaQuotient& h) { return h.series(12); }) != zip_results(c.f.series(12), c.g.series(12)).transform([&](const auto& p) { return times(std::get<0>(p), std::get<1>(p)); })) {
        return "the series of a product";
    }
    if (product.transform(&EtaQuotient::weight) != c.f.weight().add(c.g.weight()) || product.transform(&EtaQuotient::leading_power) != c.f.leading_power().add(c.g.leading_power())) {
        return "weights and powers add up";
    }
    if (c.f.pow(3) != c.f.multiply(c.f).and_then([&](const EtaQuotient& s) { return s.multiply(c.f); }) || c.f.pow(-1).and_then([&](const EtaQuotient& i) { return i.multiply(c.f); }) != EtaQuotient{}) {
        return "powers";
    }
    const C z{0.17, 0.9};
    return holds(close(c.f.rescaled(3).and_then([&](const EtaQuotient& h) { return eta_quotient_value(h, z); }), eta_quotient_value(c.f, 3.0 * z), 1e-12), "f(3z)");
}

// The transformation law for the matrix (a b; N c' d) with a small d.
auto level(const Case& c, std::int64_t d) -> fuzz::Verdict {
    const auto law = eta_level(c.f);
    if (law.has_value() != (c.f.weight().is_integer() && c.f.leading_power().is_integer())) {
        return "which have a level";
    }
    return law.transform([&](const EtaLevel& l) -> fuzz::Verdict {
        if (std::gcd(l.level, d) != 1 || d % 2 == 0) {
            return fuzz::skip();
        }
        // a d - b N = 1.
        std::int64_t a = 1;
        while ((a * d - 1) % l.level != 0) {
            ++a;
        }
        const std::int64_t b = (a * d - 1) / l.level;
        const auto n = static_cast<double>(l.level);
        const double k = c.f.weight().to_double();
        // Near the point where the imaginary part is the same on both sides.
        const C z{(-static_cast<double>(d) + 0.1) / n, 1.1 / n};
        const C j = n * z + static_cast<double>(d);
        const C image = (static_cast<double>(a) * z + static_cast<double>(b)) / j;
        const auto symbol = integers::kronecker_symbol(l.discriminant, BigInt::from_i64(d)).value_or(0);
        const auto right = eta_quotient_value(c.f, z).transform([&](const C& v) { return static_cast<double>(symbol) * std::pow(j, static_cast<int>(k)) * v; });
        return holds(close(eta_quotient_value(c.f, image), right, 1e-7), "the transformation law");
    }).value_or(fuzz::pass());
}

auto cusps(const Case& c, std::int64_t multiple) -> fuzz::Verdict {
    const auto common = std::ranges::fold_left(c.f.exponents() | std::views::keys, multiple, [](std::int64_t a, std::int64_t d) { return std::lcm(a, d); });
    const auto list = eta_cusps(c.f, common);
    return list.transform([&](const std::vector<EtaCusps>& v) -> fuzz::Verdict {
        BigRational sum;
        std::int64_t widths = 0;
        for (const EtaCusps& e : v) {
            sum = sum.add(e.order.multiply(whole(e.count)));
            widths += e.count * e.width;
        }
        const auto index = gamma0_index(common);
        if (index != BigInt::from_i64(widths)) {
            return "the widths";
        }
        // The formula for the number of zeros: k / 12 times the index.
        if (sum.multiply(whole(12)) != c.f.weight().multiply(whole(widths))) {
            return "the number of zeros";
        }
        if (v.back().order != c.f.leading_power() || is_holomorphic(c.f) != std::ranges::all_of(v, [](const EtaCusps& e) { return e.order.sign() >= 0; }) || is_cuspidal(c.f) != std::ranges::all_of(v, [](const EtaCusps& e) { return e.order.sign() > 0; })) {
            return "infinity, or the signs of the orders";
        }
        // At z = 1/d + i t the size of f is t^(-k) exp(-2 pi order / (width d^2 t)). The point is so near to the cusp that the next term of each
        // eta is below exp(-25); a cusp where an eta is out of the range of double tells nothing.
        for (const EtaCusps& e : v) {
            const auto size = [&](double t) {
                Result<double> total = c.f.weight().to_double() * std::log(t);
                for (const auto& [m, r] : c.f.exponents()) {
                    const auto eta = eta_quotient_value(EtaQuotient::make({{m, 1}}).value_or(EtaQuotient{}), {1.0 / static_cast<double>(e.denominator), t});
                    total = zip_results(total, eta).and_then([&](const auto& p) { return std::abs(std::get<1>(p)) > 1e-300 ? Result<double>{std::get<0>(p) + static_cast<double>(r) * std::log(std::abs(std::get<1>(p)))} : make_error<double>(MathError::overflow); });
                }
                return total;
            };
            const auto d = static_cast<double>(e.denominator);
            const double unit = 1.0 / (d * d * static_cast<double>(e.width));
            const double t = unit / (8.0 * static_cast<double>(std::gcd(e.denominator, common / e.denominator)));
            const auto order = zip_results(size(t), size(2.0 * t)).transform([&](const auto& p) { return (std::get<1>(p) - std::get<0>(p)) * t / (std::numbers::pi * unit); });
            if (order.transform([&](double s) { return std::abs(s - e.order.to_double()) < 1e-6; }).value_or(true) != true) {
                return std::format("the order at 1/{}: {} and not {}", e.denominator, e.order.to_double(), order.value_or(0.0));
            }
        }
        return fuzz::pass();
    }).value_or(fuzz::Verdict{"no cusps"});
}

auto fricke(const Case& c, std::int64_t multiple) -> fuzz::Verdict {
    const auto common = std::ranges::fold_left(c.f.exponents() | std::views::keys, multiple, [](std::int64_t a, std::int64_t d) { return std::lcm(a, d); });
    const auto n = static_cast<double>(common);
    const C z = C{0.2, 1.1} / std::sqrt(n);
    return fricke_image(c.f, common).transform([&](const EtaFricke& w) -> fuzz::Verdict {
        const auto right = eta_quotient_value(w.image, z).transform([&](const C& v) { return std::pow(z / C{0.0, 1.0}, c.f.weight().to_double()) * std::sqrt(w.square.to_double()) * v; });
        if (!close(eta_quotient_value(c.f, -1.0 / (n * z)), right, 1e-10)) {
            return "the values";
        }
        return holds(fricke_image(w.image, common).transform([](const EtaFricke& b) { return b.image; }) == c.f, "an involution");
    }).value_or(fuzz::Verdict{"no image"});
}

auto relations(const Case& c, std::int64_t scale, std::int64_t number) -> fuzz::Verdict {
    const auto eta = [](std::map<std::int64_t, std::int64_t> e) { return EtaQuotient::make(std::move(e)); };
    // Jacobi's identity, rescaled and multiplied by a small quotient; two such sums; and one with a wrong number.
    const auto factor = c.f.exponents().size() > 1 ? EtaQuotient{} : c.f;
    const auto term = [&](std::int64_t k, Result<EtaQuotient> f) {
        return EtaTerm{whole(k), f.and_then([&](const EtaQuotient& q) { return q.rescaled(scale); }).and_then([&](const EtaQuotient& q) { return q.multiply(factor); }).value_or(EtaQuotient{})};
    };
    std::vector<EtaTerm> terms{term(1, eta({{1, -8}, {2, 20}, {4, -8}})), term(-1, eta({{1, 8}, {2, -4}})), term(-16, eta({{2, -4}, {4, 8}})), {whole(number), c.g}, {whole(-number), c.g}};
    if (eta_relation(terms).transform([](const EtaRelation& v) { return v.holds; }) != true) {
        return "the identity of Jacobi";
    }
    terms.push_back({whole(number), terms.front().quotient});
    return holds(eta_relation(terms).transform([](const EtaRelation& v) { return v.holds; }) == (number == 0), "a wrong identity");
}

// The list holds what a search by exponents finds.
auto lists(std::int64_t level, std::int64_t weight, bool trivial) -> fuzz::Verdict {
    const auto list = holomorphic_eta_quotients(level, weight, trivial);
    if (!list) {
        return holds(list == std::unexpected(MathError::not_implemented), "an error");
    }
    const auto fits = [&](const EtaQuotient& f) {
        return f.weight() == whole(weight) && is_holomorphic(f) && eta_level(f).transform([&](const EtaLevel& l) { return level % l.level == 0 && (!trivial || l.discriminant == BigInt::from_i64(1)); }).value_or(false);
    };
    const auto right = list.transform([&](const std::vector<EtaQuotient>& v) { return std::ranges::all_of(v, fits) && std::ranges::adjacent_find(v, std::greater_equal{}) == v.end(); });
    if (right != true) {
        return "one that does not belong";
    }
    // Exponents of eta(z) and eta(level z) alone.
    for (std::int64_t a = -2 * weight; a <= 26 * weight; ++a) {
        const auto f = level == 1 ? EtaQuotient::make({{1, a}}) : EtaQuotient::make({{1, a}, {level, 2 * weight - a}});
        if (f.transform([&](const EtaQuotient& q) { return fits(q) && !list.transform([&](const auto& v) { return std::ranges::contains(v, q); }).value_or(false); }).value_or(false)) {
            return "one is missing";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.eta_quotients", 100)
        .law("algebra", algebra, cases())
        .law("eta_level", level, cases(), fuzz::integers(-15, 15))
        .law("eta_cusps", cusps, cases(), fuzz::integers(1, 6))
        .law("gamma0_index", cusps, cases(), fuzz::integers(1, 6))
        .law("is_holomorphic", cusps, cases(), fuzz::integers(1, 6))
        .law("is_cuspidal", cusps, cases(), fuzz::integers(1, 6))
        .law("fricke_image", fricke, cases(), fuzz::integers(1, 6))
        .law("eta_quotient_value", fricke, cases(), fuzz::integers(1, 6))
        .law("eta_relation", relations, cases(), fuzz::integers(1, 3), fuzz::integers(-3, 3))
        .law("holomorphic_eta_quotients", lists, fuzz::integers(1, 14), fuzz::integers(1, 4), fuzz::one_of(std::vector<bool>{true, false}))
        .run();
}
