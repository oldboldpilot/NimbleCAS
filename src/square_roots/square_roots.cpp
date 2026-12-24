// The implementation of nimblecas.square_roots.
// @author Olumuyiwa Oluwasanmi

module nimblecas.square_roots;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.root_sums;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;

namespace nimblecas {
namespace {

using Q = BigRational;

constexpr std::size_t kMostNested = 4;
constexpr std::int64_t kMostExponent = 64;

auto whole(std::int64_t n) -> Q { return Q::from_int(n); }

// An element of the field that k nested roots s_1, ..., s_k make over the sums of roots: the coefficients
// of the 2^k products of nested roots, where bit j - 1 of the place says that s_j is in the product. The
// upper half is what multiplies s_k.
using Element = std::vector<RootSum>;

auto is_zero(std::span<const RootSum> a) -> bool { return std::ranges::all_of(a, &RootSum::is_zero); }

// The integer sqrt(n) as a product of roots of primes, as far as those below 1000 go.
auto root_expression(const BigInt& n) -> Result<Expr> {
    return exact_expr(Q::from_bigint(n)).transform([](const Expr& e) {
        const Expr half = Expr::power(Expr::integer(2), Expr::integer(-1));
        std::int64_t rest = std::get<std::int64_t>(get_ref<ConstantNode>(e.node().value)->get().value);
        Expr out = Expr::integer(1);
        for (std::int64_t p = 2; p < 1000 && p * p <= rest; ++p) {
            if (rest % p == 0) {  // once only: a radicand holds no such square
                rest /= p;
                out = out * Expr::power(Expr::integer(p), half);
            }
        }
        return rest == 1 ? out : out * Expr::power(Expr::integer(rest), half);
    });
}
auto sum_expression(const RootSum& x) -> Result<Expr> {
    return try_fold(x.terms(), Expr::integer(0), [](const Expr& so_far, const RootTerm& t) {
        return zip_results(exact_expr(t.coefficient), root_expression(t.radicand)).transform([&](const auto& parts) { return so_far + std::get<0>(parts) * std::get<1>(parts); });
    });
}

class Tower {
public:
    [[nodiscard]] auto sum(const Element& a, const Element& b) const -> Element {
        Element out(std::max(a.size(), b.size()));
        for (auto&& [x, y] : std::views::zip(out, a)) {
            x = y;
        }
        for (auto&& [x, y] : std::views::zip(out, b)) {
            x = x + y;
        }
        return out;
    }

    [[nodiscard]] auto product(const Element& a, const Element& b) const -> Element {
        if (a.size() < b.size()) {
            return product(b, a);
        }
        if (is_zero(a) || is_zero(b)) {
            return {RootSum{}};
        }
        if (a.size() == 1) {
            return {a.front() * b.front()};
        }
        const auto [a0, a1] = halves(a);
        if (b.size() < a.size()) {
            return joined(product(a0, b), product(a1, b), a0.size());
        }
        const auto [b0, b1] = halves(b);
        return joined(sum(product(a0, b0), product(product(a1, b1), radicand(a))), sum(product(a0, b1), product(a1, b0)), a0.size());
    }

    // A norm of 0 for an element that is not written as 0 shows that a root was taken for a new one that is not:
    // then nothing is decided.
    [[nodiscard]] auto inverse(const Element& a) const -> Result<Element> {
        if (a.size() == 1) {
            return a.front().reciprocal().transform([](const RootSum& r) { return Element{r}; });
        }
        const auto [a0, a1] = halves(a);
        if (is_zero(a1)) {
            return inverse(a0);
        }
        const Element minus = negated(a1);
        const Element norm = sum(product(a0, a0), product(product(minus, a1), radicand(a)));
        if (is_zero(norm)) {
            return make_error<Element>(MathError::not_implemented);
        }
        return inverse(norm).transform([&](const Element& n) {
            return joined(product(a0, n), product(minus, n), a0.size());
        });
    }

    // Exact: a0 + a1 s with parts of different signs has the sign of the part with the larger square.
    [[nodiscard]] auto sign(const Element& a) const -> int {
        if (a.size() == 1) {
            return a.front().sign();
        }
        const auto [a0, a1] = halves(a);
        const int s0 = sign(a0);
        const int s1 = sign(a1);
        if (s0 == s1 || s1 == 0) {
            return s0;
        }
        return s0 == 0 ? s1 : s0 * sign(sum(product(a0, a0), negated(product(product(a1, a1), radicand(a)))));
    }

    [[nodiscard]] auto root(const Element& a) -> Result<Element> {
        if (is_zero(a)) {
            return Element{RootSum{}};
        }
        if (sign(a) < 0) {
            return make_error<Element>(MathError::domain_error);
        }
        if (const auto known = root_in_field(a, radicands_.size())) {
            return *known;
        }
        if (radicands_.size() >= kMostNested) {
            return make_error<Element>(MathError::not_implemented);
        }
        radicands_.push_back(a);
        return generator(radicands_.size() - 1);
    }

    [[nodiscard]] auto expression(const Element& a) const -> Result<Expr> {
        const Expr half = Expr::power(Expr::integer(2), Expr::integer(-1));
        return try_fold(std::views::enumerate(a), Expr::integer(0), [&](const Expr& so_far, const auto& item) -> Result<Expr> {
            const auto& [place, c] = item;
            if (c.is_zero()) {
                return so_far;
            }
            Result<Expr> term = sum_expression(c);
            for (std::size_t k = 0; k < radicands_.size(); ++k) {
                if (((static_cast<std::size_t>(place) >> k) & 1U) != 0) {
                    term = term.and_then([&](const Expr& t) { return expression(radicands_[k]).transform([&](const Expr& r) { return t * Expr::power(r, half); }); });
                }
            }
            return term.transform([&](const Expr& t) { return so_far + t; });
        }).and_then([](const Expr& e) { return expand(e); });
    }

private:
    static auto halves(const Element& a) -> std::pair<Element, Element> {
        const auto middle = std::next(a.begin(), std::ssize(a) / 2);
        return {Element(a.begin(), middle), Element(middle, a.end())};
    }
    static auto joined(Element low, Element high, std::size_t size) -> Element {
        low.resize(size);
        high.resize(size);
        low.append_range(high);
        return low;
    }
    static auto negated(Element a) -> Element {
        std::ranges::for_each(a, [](RootSum& x) { x = -x; });
        return a;
    }
    // The positive root of an element > 0 of the field with the first k nested roots, if it is found there.
    // With s the last of them and r = s^2: the root of a0 is one of the smaller field, or s times one;
    // that of a0 + a1 s is p + a1 / (2 p) s with p^2 = (a0 +- n) / 2 and n^2 = a0^2 - a1^2 r.
    [[nodiscard]] auto root_in_field(Element a, std::size_t k) const -> std::optional<Element> {
        if (k == 0) {
            const auto r = a.front().root();
            return r ? std::optional{Element{*r}} : std::nullopt;
        }
        a.resize(std::size_t{1} << k);
        const auto [a0, a1] = halves(a);
        const Element& r = radicand(a);
        const auto positive = [&](const Element& x) { return sign(x) > 0 ? root_in_field(x, k - 1) : std::nullopt; };
        if (is_zero(a1)) {
            if (const auto low = positive(a0)) {
                return low;
            }
            const auto times = positive(product(a0, r));
            const auto down = inverse(r);
            return times && down ? std::optional{product(product(*times, *down), generator(k - 1))} : std::nullopt;
        }
        const Element norm = sum(product(a0, a0), negated(product(product(a1, a1), r)));
        const auto n = is_zero(norm) ? std::optional{Element{RootSum{}}} : positive(norm);
        if (!n) {
            return std::nullopt;
        }
        const Element half{RootSum::from_rational(whole(2).reciprocal().value_or(Q{}))};
        for (const Element& side : {*n, negated(*n)}) {
            const auto p = positive(product(sum(a0, side), half));
            const auto down = p ? inverse(*p) : make_error<Element>(MathError::domain_error);
            if (down) {
                const Element out = joined(*p, product(product(a1, half), *down), a0.size());
                return sign(out) < 0 ? negated(out) : out;
            }
        }
        return std::nullopt;
    }
    // The radicand of the last root that an element of this size may contain.
    [[nodiscard]] auto radicand(const Element& a) const -> const Element& {
        return radicands_.at(static_cast<std::size_t>(std::bit_width(a.size())) - 2);
    }
    [[nodiscard]] static auto generator(std::size_t k) -> Element {
        Element out(std::size_t{2} << k);
        out.at(std::size_t{1} << k) = RootSum::from_int(1);
        return out;
    }

    std::vector<Element> radicands_;
};

auto rational_of(const Expr& e) -> std::optional<Q> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto n = get_ref<std::int64_t>(c->get().value)) {
        return whole(n->get());
    }
    if (const auto f = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        const auto r = Q::make(BigInt::from_i64(f->get().first), BigInt::from_i64(f->get().second));
        return r ? std::optional{*r} : std::nullopt;
    }
    return std::nullopt;
}

// 2 c for an exponent c = n/2.
auto doubled(const Expr& c) -> std::optional<std::int64_t> {
    const auto q = rational_of(c);
    if (!q) {
        return std::nullopt;
    }
    const Q twice = q->multiply(whole(2));
    const Q bound = whole(2 * kMostExponent);
    return twice.is_integer() && twice <= bound && twice.negate() <= bound ? std::optional{static_cast<std::int64_t>(twice.to_double())} : std::nullopt;
}

struct PowerParts {
    Expr base;
    std::int64_t twice;  // the exponent times 2
};
// base^(n/2), or sqrt(base).
auto root_power(const Expr& e) -> std::optional<PowerParts> {
    if (const auto f = get_ref<FunctionNode>(e.node().value)) {
        return f->get().name == "sqrt" && f->get().args.size() == 1 ? std::optional{PowerParts{f->get().args.front(), 1}} : std::nullopt;
    }
    const auto p = get_ref<PowerNode>(e.node().value);
    const auto n = p ? doubled(p->get().exponent) : std::nullopt;
    return n ? std::optional{PowerParts{p->get().base, *n}} : std::nullopt;
}

auto element_of(const Expr& e, Tower& tower) -> Result<Element> {
    if (const auto q = rational_of(e)) {
        return Element{RootSum::from_rational(*q)};
    }
    if (const auto s = get_ref<AddNode>(e.node().value)) {
        return try_fold(s->get().terms, Element{RootSum{}}, [&](const Element& a, const Expr& t) {
            return element_of(t, tower).transform([&](const Element& b) { return tower.sum(a, b); });
        });
    }
    if (const auto m = get_ref<MulNode>(e.node().value)) {
        return try_fold(m->get().factors, Element{RootSum::from_int(1)}, [&](const Element& a, const Expr& t) {
            return element_of(t, tower).transform([&](const Element& b) { return tower.product(a, b); });
        });
    }
    const auto p = root_power(e);
    if (!p) {
        return make_error<Element>(MathError::not_implemented);
    }
    const std::int64_t n = p->twice;
    return element_of(p->base, tower).and_then([&](const Element& base) -> Result<Element> {
        if (is_zero(base) && n <= 0) {
            return make_error<Element>(n == 0 ? MathError::undefined_value : MathError::division_by_zero);
        }
        const auto up = [&](const Element& b, std::int64_t count) {
            Element out{RootSum::from_int(1)};
            for (std::int64_t k = 0; k < count; ++k) {
                out = tower.product(out, b);
            }
            return out;
        };
        const std::int64_t size = std::abs(n);
        const auto start = size % 2 == 0 ? Result<Element>{base} : tower.root(base);
        return start.and_then([&](const Element& b) -> Result<Element> {
            const Element out = up(b, size % 2 == 0 ? size / 2 : size);
            if (n >= 0) {
                return out;
            }
            return tower.inverse(out);
        });
    });
}

}  // namespace

auto is_square_root_number(const Expr& e) -> bool {
    if (rational_of(e)) {
        return true;
    }
    if (const auto s = get_ref<AddNode>(e.node().value)) {
        return std::ranges::all_of(s->get().terms, is_square_root_number);
    }
    if (const auto m = get_ref<MulNode>(e.node().value)) {
        return std::ranges::all_of(m->get().factors, is_square_root_number);
    }
    const auto p = root_power(e);
    return p && is_square_root_number(p->base);
}

auto square_root_form(const Expr& e) -> Result<Expr> {
    if (is_square_root_number(e)) {
        Tower tower;
        return element_of(e, tower).and_then([&](const Element& a) { return tower.expression(a); });
    }
    const auto each = [](const std::vector<Expr>& items) { return try_transform(items, square_root_form); };
    // The numbers among the parts, taken together, and the other parts.
    const auto gathered = [&](const std::vector<Expr>& items, auto make) -> Result<Expr> {
        std::vector<Expr> numbers;
        std::vector<Expr> others;
        std::ranges::partition_copy(items, std::back_inserter(numbers), std::back_inserter(others), is_square_root_number);
        return each(others).and_then([&](std::vector<Expr> rest) -> Result<Expr> {
            if (numbers.empty()) {
                return make(std::move(rest));
            }
            return square_root_form(make(std::move(numbers))).transform([&](const Expr& n) {
                rest.push_back(n);
                return make(std::move(rest));
            });
        });
    };
    // A sum with the numbers in front of equal terms added.
    const auto collected = [&](const std::vector<Expr>& terms) -> Result<Expr> {
        std::vector<std::pair<Expr, std::vector<Expr>>> groups;
        for (const Expr& t : terms) {
            const auto form = square_root_form(t);
            if (!form) {
                return form;
            }
            std::vector<Expr> numbers{Expr::integer(1)};
            std::vector<Expr> others;
            const auto m = get_ref<MulNode>(form->node().value);
            std::ranges::partition_copy(m ? m->get().factors : std::vector<Expr>{*form}, std::back_inserter(numbers), std::back_inserter(others), is_square_root_number);
            const auto rest = simplify(Expr::product(std::move(others)));
            if (!rest) {
                return rest;
            }
            const auto place = std::ranges::find(groups, *rest, [](const auto& g) -> const Expr& { return g.first; });
            auto& group = place == groups.end() ? groups.emplace_back(*rest, std::vector<Expr>{}) : *place;
            group.second.push_back(Expr::product(std::move(numbers)));
        }
        return try_transform(groups, [](const auto& g) {
            return square_root_form(Expr::sum(g.second)).transform([&](const Expr& c) { return c * g.first; });
        }).transform([](std::vector<Expr> all) { return Expr::sum(std::move(all)); });
    };
    return std::visit(
               [&]<class T>(const T& node) -> Result<Expr> {
                   if constexpr (std::same_as<T, AddNode>) {
                       return collected(node.terms);
                   } else if constexpr (std::same_as<T, MulNode>) {
                       return gathered(node.factors, [](std::vector<Expr> t) { return Expr::product(std::move(t)); });
                   } else if constexpr (std::same_as<T, PowerNode>) {
                       return square_root_form(node.base).and_then([&](const Expr& b) {
                           return square_root_form(node.exponent).transform([&](const Expr& c) { return Expr::power(b, c); });
                       });
                   } else if constexpr (std::same_as<T, FunctionNode>) {
                       return each(node.args).transform([&](std::vector<Expr> args) { return Expr::apply(node.name, std::move(args)); });
                   } else {
                       return e;
                   }
               },
               e.node().value)
        .and_then([](const Expr& f) { return simplify(f); });
}

}  // namespace nimblecas
