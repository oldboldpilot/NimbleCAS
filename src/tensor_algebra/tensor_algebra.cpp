// Tensor fields over Expr: algebra, curvature, derivatives and coordinate changes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.tensor_algebra;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.tensor;
import nimblecas.tensor_algebra.zero;

namespace nimblecas {
namespace {

using Index = std::vector<std::size_t>;

[[nodiscard]] auto fail(MathError e) -> std::unexpected<MathError> { return std::unexpected{e}; }

[[nodiscard]] auto zero_expr() -> Expr { return Expr::integer(0); }

[[nodiscard]] auto is_literal_zero(const Expr& e) -> bool { return e == zero_expr(); }

[[nodiscard]] auto negated(const Expr& e) -> Expr {
    return Expr::product({Expr::integer(-1), e});
}

[[nodiscard]] auto component_count(std::size_t dim, std::size_t rank) -> Result<std::size_t> {
    if (rank > kMaxTensorRank || dim > kMaxTensorDimension) {
        return fail(MathError::not_implemented);
    }
    std::size_t count = 1;
    for (std::size_t i = 0; i < rank; ++i) {
        count *= dim;
    }
    if (count > kMaxTensorComponents) {
        return fail(MathError::not_implemented);
    }
    return count;
}

[[nodiscard]] auto distinct_names(const std::vector<std::string>& names) -> bool {
    const std::set<std::string> unique(names.begin(), names.end());
    return !names.empty() && unique.size() == names.size() && !unique.contains("");
}

[[nodiscard]] auto offset_of(std::size_t dim, std::span<const std::size_t> index) -> std::size_t {
    std::size_t offset = 0;
    for (const std::size_t i : index) {
        offset = offset * dim + i;
    }
    return offset;
}

// The next multi-index, the last position fastest; false after the last one.
auto advance(Index& index, std::size_t dim) -> bool {
    for (std::size_t& i : index | std::views::reverse) {
        if (++i < dim) {
            return true;
        }
        i = 0;
    }
    return false;
}

[[nodiscard]] auto component(const Tensor& t, std::span<const std::size_t> index) -> const Expr& {
    return t.components().at(offset_of(t.dimension(), index));
}

// A tensor whose components are f(index), each a sum of terms. An empty sum is 0.
template <class F>
[[nodiscard]] auto build(const std::vector<std::string>& coords, std::vector<Position> positions,
                         F f) -> Result<Tensor> {
    const auto count = component_count(coords.size(), positions.size());
    if (!count) {
        return fail(count.error());
    }
    std::vector<Expr> out;
    out.reserve(*count);
    Index index(positions.size(), 0);
    do {
        Result<std::vector<Expr>> terms = f(index);
        if (!terms) {
            return fail(terms.error());
        }
        std::erase_if(*terms, is_literal_zero);
        if (terms->empty()) {
            out.push_back(zero_expr());
            continue;
        }
        auto value = tidy(terms->size() == 1 ? terms->front() : Expr::sum(std::move(*terms)));
        if (!value) {
            return fail(value.error());
        }
        out.push_back(std::move(*value));
    } while (advance(index, coords.size()));
    return Tensor::make(coords, std::move(positions), std::move(out));
}

using Terms = Result<std::vector<Expr>>;

[[nodiscard]] auto product_term(std::vector<Expr> factors) -> Expr {
    return std::ranges::any_of(factors, is_literal_zero) ? zero_expr()
                                                         : Expr::product(std::move(factors));
}

[[nodiscard]] auto check_metric(const Metric& m) -> Result<bool> {
    const std::size_t n = m.coords.size();
    if (!distinct_names(m.coords) || m.g.size() != n ||
        !std::ranges::all_of(m.g, [n](const auto& row) { return row.size() == n; })) {
        return fail(MathError::domain_error);
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (!(m.g.at(i).at(j) == m.g.at(j).at(i))) {
                const auto a = simplify(m.g.at(i).at(j));
                const auto b = simplify(m.g.at(j).at(i));
                if (!a || !b || !(*a == *b)) {
                    return fail(MathError::domain_error);
                }
            }
        }
    }
    return true;
}

[[nodiscard]] auto matrix_tensor(const std::vector<std::string>& coords, const ExprMatrix& g,
                                 Position position) -> Result<Tensor> {
    return build(coords, {position, position}, [&](const Index& i) -> Terms {
        return std::vector<Expr>{g.at(i[0]).at(i[1])};
    });
}

[[nodiscard]] auto differentiate_all(const Tensor& t) -> Result<std::vector<std::vector<Expr>>> {
    std::vector<std::vector<Expr>> out;
    for (const std::string& x : t.coords()) {
        std::vector<Expr> row;
        for (const Expr& c : t.components()) {
            auto d = differentiate(c, x);
            if (!d) {
                return fail(d.error());
            }
            row.push_back(std::move(*d));
        }
        out.push_back(std::move(row));
    }
    return out;
}

// Swaps index i of `t` through `matrix`: result_{..a..} = sum_b matrix[a][b] t_{..b..}.
[[nodiscard]] auto transform_index(const Tensor& t, const ExprMatrix& matrix, std::size_t i,
                                   Position position) -> Result<Tensor> {
    auto positions = t.positions();
    positions.at(i) = position;
    return build(t.coords(), std::move(positions), [&](const Index& index) -> Terms {
        std::vector<Expr> terms;
        Index source = index;
        for (std::size_t b = 0; b < t.dimension(); ++b) {
            source.at(i) = b;
            terms.push_back(product_term({matrix.at(index.at(i)).at(b), component(t, source)}));
        }
        return terms;
    });
}

[[nodiscard]] auto average(const Tensor& t, std::span<const std::size_t> indices, bool alternate)
    -> Result<Tensor> {
    Index chosen(indices.begin(), indices.end());
    std::ranges::sort(chosen);
    if (std::ranges::adjacent_find(chosen) != chosen.end() ||
        (!chosen.empty() && chosen.back() >= t.rank()) ||
        !std::ranges::all_of(chosen, [&](std::size_t i) {
            return t.positions().at(i) == t.positions().at(chosen.front());
        })) {
        return fail(MathError::domain_error);
    }
    // Every ordering of the chosen slots, with its parity.
    std::vector<std::pair<Index, bool>> permutations;
    Index order(chosen.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    do {
        bool odd = false;
        for (std::size_t a = 0; a < order.size(); ++a) {
            for (std::size_t b = a + 1; b < order.size(); ++b) {
                odd ^= order.at(a) > order.at(b);
            }
        }
        permutations.emplace_back(order, odd);
    } while (std::ranges::next_permutation(order).found);
    const auto weight = Expr::rational(1, static_cast<std::int64_t>(permutations.size()));
    if (!weight) {
        return fail(weight.error());
    }
    return build(t.coords(), t.positions(), [&](const Index& index) -> Terms {
        std::vector<Expr> terms;
        for (const auto& [permutation, odd] : permutations) {
            Index source = index;
            for (std::size_t a = 0; a < chosen.size(); ++a) {
                source.at(chosen.at(a)) = index.at(chosen.at(permutation.at(a)));
            }
            const Expr& c = component(t, source);
            if (!is_literal_zero(c)) {
                terms.push_back(alternate && odd ? negated(c) : c);
            }
        }
        if (terms.empty()) {
            return terms;
        }
        return std::vector<Expr>{Expr::product({*weight, Expr::sum(std::move(terms))})};
    });
}

[[nodiscard]] auto symbol_sign(const Index& index) -> int {
    int sign = 1;
    for (std::size_t a = 0; a < index.size(); ++a) {
        for (std::size_t b = a + 1; b < index.size(); ++b) {
            if (index.at(a) == index.at(b)) {
                return 0;
            }
            if (index.at(a) > index.at(b)) {
                sign = -sign;
            }
        }
    }
    return sign;
}

[[nodiscard]] auto up_riemann(const Metric& m) -> Result<Tensor> {
    if (auto ok = check_metric(m); !ok) {
        return fail(ok.error());
    }
    const auto r = riemann_tensor(m);
    if (!r) {
        return fail(r.error());
    }
    return build(m.coords, {Position::up, Position::down, Position::down, Position::down},
                 [&](const Index& i) -> Terms {
                     return std::vector<Expr>{r->at(i[0]).at(i[1]).at(i[2]).at(i[3])};
                 });
}

[[nodiscard]] auto parallel_to(const Tensor& a, const Tensor& b) -> bool {
    return a.coords() == b.coords() && a.positions() == b.positions();
}

// Whether `name`, about to become a variable, is already a constant in one of the expressions.
[[nodiscard]] auto captures(const std::string& name, const std::vector<std::string>& coords,
                            std::span<const Expr> es) -> bool {
    return !std::ranges::contains(coords, name) &&
           !std::ranges::all_of(es, [&](const Expr& e) { return free_of(e, Expr::symbol(name)); });
}

[[nodiscard]] auto jacobian_matrices(const std::vector<std::string>& old_coords,
                                     const CoordinateMap& map)
    -> Result<std::pair<ExprMatrix, ExprMatrix>> {
    const std::size_t n = old_coords.size();
    if (map.coords.size() != n || map.old_in_new.size() != n || !distinct_names(map.coords)) {
        return fail(MathError::domain_error);
    }
    ExprMatrix forward;  // dx^i / dy^a
    for (const Expr& x : map.old_in_new) {
        std::vector<Expr> row;
        for (const std::string& y : map.coords) {
            auto d = differentiate(x, y);
            if (!d) {
                return fail(d.error());
            }
            auto value = tidy(*d);
            if (!value) {
                return fail(value.error());
            }
            row.push_back(std::move(*value));
        }
        forward.push_back(std::move(row));
    }
    const auto det = expr_determinant(forward);
    if (!det) {
        return fail(det.error());
    }
    const auto vanishes = prove_zero(*det);
    if (!vanishes) {
        return fail(vanishes.error());
    }
    if (*vanishes == Proof::yes) {
        return fail(MathError::domain_error);
    }
    // inverse_metric inverts any square matrix.
    auto inverse = inverse_metric(Metric{map.coords, forward});
    if (!inverse) {
        return fail(inverse.error());
    }
    for (auto& row : *inverse) {
        for (Expr& entry : row) {
            auto value = tidy(entry);
            if (!value) {
                return fail(value.error());
            }
            entry = std::move(*value);
        }
    }
    return std::pair{std::move(forward), std::move(*inverse)};
}

}  // namespace

auto Tensor::make(std::vector<std::string> coords, std::vector<Position> positions,
                  std::vector<Expr> components) -> Result<Tensor> {
    if (!distinct_names(coords)) {
        return fail(MathError::domain_error);
    }
    const auto count = component_count(coords.size(), positions.size());
    if (!count) {
        return fail(count.error());
    }
    if (components.size() != *count) {
        return fail(MathError::domain_error);
    }
    return Tensor{std::move(coords), std::move(positions), std::move(components)};
}

auto Tensor::zero(std::vector<std::string> coords, std::vector<Position> positions)
    -> Result<Tensor> {
    const auto count = component_count(coords.size(), positions.size());
    if (!count) {
        return fail(count.error());
    }
    return make(std::move(coords), std::move(positions), std::vector<Expr>(*count, zero_expr()));
}

auto Tensor::at(std::span<const std::size_t> indices) const -> Result<Expr> {
    if (indices.size() != rank() ||
        !std::ranges::all_of(indices, [&](std::size_t i) { return i < dimension(); })) {
        return fail(MathError::domain_error);
    }
    return components_.at(offset_of(dimension(), indices));
}

auto add(const Tensor& a, const Tensor& b) -> Result<Tensor> {
    if (!parallel_to(a, b)) {
        return fail(MathError::domain_error);
    }
    return build(a.coords(), a.positions(), [&](const Index& i) -> Terms {
        return std::vector<Expr>{component(a, i), component(b, i)};
    });
}

auto subtract(const Tensor& a, const Tensor& b) -> Result<Tensor> {
    if (!parallel_to(a, b)) {
        return fail(MathError::domain_error);
    }
    return build(a.coords(), a.positions(), [&](const Index& i) -> Terms {
        return std::vector<Expr>{component(a, i), negated(component(b, i))};
    });
}

auto scale(const Tensor& t, const Expr& factor) -> Result<Tensor> {
    return build(t.coords(), t.positions(), [&](const Index& i) -> Terms {
        return std::vector<Expr>{product_term({factor, component(t, i)})};
    });
}

auto outer(const Tensor& a, const Tensor& b) -> Result<Tensor> {
    if (a.coords() != b.coords()) {
        return fail(MathError::domain_error);
    }
    auto positions = a.positions();
    positions.append_range(b.positions());
    return build(a.coords(), std::move(positions), [&](const Index& i) -> Terms {
        const std::span<const std::size_t> all{i};
        return std::vector<Expr>{product_term(
            {component(a, all.first(a.rank())), component(b, all.subspan(a.rank()))})};
    });
}

auto contract(const Tensor& t, std::size_t i, std::size_t j) -> Result<Tensor> {
    if (i >= t.rank() || j >= t.rank() || i == j || t.positions().at(i) == t.positions().at(j)) {
        return fail(MathError::domain_error);
    }
    std::vector<Position> positions;
    Index kept;
    for (std::size_t a = 0; a < t.rank(); ++a) {
        if (a != i && a != j) {
            positions.push_back(t.positions().at(a));
            kept.push_back(a);
        }
    }
    return build(t.coords(), std::move(positions), [&](const Index& index) -> Terms {
        Index source(t.rank(), 0);
        for (const auto [slot, value] : std::views::zip(kept, index)) {
            source.at(slot) = value;
        }
        std::vector<Expr> terms;
        for (std::size_t d = 0; d < t.dimension(); ++d) {
            source.at(i) = d;
            source.at(j) = d;
            terms.push_back(component(t, source));
        }
        return terms;
    });
}

auto raise_index(const Tensor& t, const Metric& m, std::size_t i) -> Result<Tensor> {
    if (auto ok = check_metric(m); !ok) {
        return fail(ok.error());
    }
    if (m.coords != t.coords() || i >= t.rank() || t.positions().at(i) != Position::down) {
        return fail(MathError::domain_error);
    }
    const auto inverse = inverse_metric_tensor(m);
    if (!inverse) {
        return fail(inverse.error());
    }
    ExprMatrix matrix(m.dim(), std::vector<Expr>(m.dim(), zero_expr()));
    for (std::size_t a = 0; a < m.dim(); ++a) {
        for (std::size_t b = 0; b < m.dim(); ++b) {
            matrix.at(a).at(b) = component(*inverse, Index{a, b});
        }
    }
    return transform_index(t, matrix, i, Position::up);
}

auto lower_index(const Tensor& t, const Metric& m, std::size_t i) -> Result<Tensor> {
    if (auto ok = check_metric(m); !ok) {
        return fail(ok.error());
    }
    if (m.coords != t.coords() || i >= t.rank() || t.positions().at(i) != Position::up) {
        return fail(MathError::domain_error);
    }
    return transform_index(t, m.g, i, Position::down);
}

auto symmetrize(const Tensor& t, std::span<const std::size_t> indices) -> Result<Tensor> {
    return average(t, indices, false);
}

auto antisymmetrize(const Tensor& t, std::span<const std::size_t> indices) -> Result<Tensor> {
    return average(t, indices, true);
}

auto metric_tensor(const Metric& m) -> Result<Tensor> {
    if (auto ok = check_metric(m); !ok) {
        return fail(ok.error());
    }
    return matrix_tensor(m.coords, m.g, Position::down);
}

auto inverse_metric_tensor(const Metric& m) -> Result<Tensor> {
    if (auto ok = check_metric(m); !ok) {
        return fail(ok.error());
    }
    const auto det = metric_determinant(m);
    if (!det) {
        return fail(det.error());
    }
    const auto singular = prove_zero(*det);
    if (!singular || *singular == Proof::yes) {
        return fail(MathError::domain_error);
    }
    const auto inverse = inverse_metric(m);
    if (!inverse) {
        return fail(inverse.error());
    }
    return matrix_tensor(m.coords, *inverse, Position::up);
}

auto kronecker_delta(std::vector<std::string> coords) -> Result<Tensor> {
    return build(coords, {Position::up, Position::down}, [](const Index& i) -> Terms {
        return std::vector<Expr>{Expr::integer(i[0] == i[1] ? 1 : 0)};
    });
}

auto levi_civita_symbol(std::vector<std::string> coords, Position position) -> Result<Tensor> {
    if (!distinct_names(coords)) {
        return fail(MathError::domain_error);
    }
    return build(coords, std::vector<Position>(coords.size(), position),
                 [](const Index& i) -> Terms {
                     return std::vector<Expr>{Expr::integer(symbol_sign(i))};
                 });
}

auto levi_civita_tensor(const Metric& m, Position position, DeterminantSign sign)
    -> Result<Tensor> {
    if (auto ok = check_metric(m); !ok) {
        return fail(ok.error());
    }
    const auto symbol = levi_civita_symbol(m.coords, position);
    if (!symbol) {
        return fail(symbol.error());
    }
    const auto det = metric_determinant(m);
    if (!det) {
        return fail(det.error());
    }
    const auto singular = prove_zero(*det);
    if (!singular || *singular == Proof::yes) {
        return fail(MathError::domain_error);
    }
    const bool negative = sign == DeterminantSign::negative;
    const auto size = tidy(negative ? negated(*det) : *det);
    if (!size) {
        return fail(size.error());
    }
    const auto half = Expr::rational(position == Position::down ? 1 : -1, 2);
    Expr factor = Expr::power(*size, *half);
    if (negative && position == Position::up) {
        factor = negated(factor);
    }
    return scale(*symbol, factor);
}

auto christoffel_symbols(const Metric& m) -> Result<Tensor> {
    if (auto ok = check_metric(m); !ok) {
        return fail(ok.error());
    }
    const auto gamma = christoffel(m);
    if (!gamma) {
        return fail(gamma.error());
    }
    return build(m.coords, {Position::up, Position::down, Position::down},
                 [&](const Index& i) -> Terms {
                     return std::vector<Expr>{gamma->at(i[0]).at(i[1]).at(i[2])};
                 });
}

auto riemann_curvature(const Metric& m) -> Result<Tensor> {
    const auto up = up_riemann(m);
    if (!up) {
        return up;
    }
    return lower_index(*up, m, 0);
}

auto ricci_curvature(const Metric& m) -> Result<Tensor> {
    const auto up = up_riemann(m);
    if (!up) {
        return up;
    }
    return contract(*up, 0, 2);
}

auto weyl_tensor(const Metric& m) -> Result<Tensor> {
    if (auto ok = check_metric(m); !ok) {
        return fail(ok.error());
    }
    const std::size_t n = m.dim();
    if (n < 3) {
        return fail(MathError::domain_error);
    }
    const auto up = up_riemann(m);
    if (!up) {
        return up;
    }
    const auto riemann = lower_index(*up, m, 0);
    const auto ricci = contract(*up, 0, 2);
    const auto inverse = inverse_metric_tensor(m);
    if (!riemann || !ricci || !inverse) {
        return fail(!riemann ? riemann.error() : !ricci ? ricci.error() : inverse.error());
    }
    std::vector<Expr> trace;
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = 0; b < n; ++b) {
            trace.push_back(
                product_term({component(*inverse, Index{a, b}), component(*ricci, Index{a, b})}));
        }
    }
    const auto scalar = tidy(Expr::sum(std::move(trace)));
    const auto one = static_cast<std::int64_t>(n - 2);
    const auto first = Expr::rational(-1, one);
    const auto second = Expr::rational(1, static_cast<std::int64_t>(n - 1) * one);
    if (!scalar || !first || !second) {
        return fail(MathError::overflow);
    }
    const auto g = [&](std::size_t a, std::size_t b) { return m.g.at(a).at(b); };
    const auto r = [&](std::size_t a, std::size_t b) { return component(*ricci, Index{a, b}); };
    return build(m.coords, riemann->positions(), [&](const Index& i) -> Terms {
        const std::size_t a = i[0];
        const std::size_t b = i[1];
        const std::size_t c = i[2];
        const std::size_t d = i[3];
        return std::vector<Expr>{
            component(*riemann, i),
            product_term({*first, g(a, c), r(b, d)}),
            product_term({negated(*first), g(a, d), r(b, c)}),
            product_term({negated(*first), g(b, c), r(a, d)}),
            product_term({*first, g(b, d), r(a, c)}),
            product_term({*second, *scalar, g(a, c), g(b, d)}),
            product_term({negated(*second), *scalar, g(a, d), g(b, c)})};
    });
}

auto kretschmann_scalar(const Metric& m) -> Result<Expr> {
    const auto down = riemann_curvature(m);
    if (!down) {
        return fail(down.error());
    }
    Tensor raised = *down;
    for (std::size_t i = 0; i < 4; ++i) {
        auto next = raise_index(raised, m, i);
        if (!next) {
            return fail(next.error());
        }
        raised = std::move(*next);
    }
    std::vector<Expr> terms;
    for (const auto& [a, b] : std::views::zip(down->components(), raised.components())) {
        if (auto t = product_term({a, b}); !is_literal_zero(t)) {
            terms.push_back(std::move(t));
        }
    }
    return tidy(Expr::sum(std::move(terms)));
}

auto covariant_derivative(const Tensor& t, const Metric& m) -> Result<Tensor> {
    if (m.coords != t.coords()) {
        return fail(MathError::domain_error);
    }
    const auto gamma = christoffel_symbols(m);
    if (!gamma) {
        return gamma;
    }
    const auto derivatives = differentiate_all(t);
    if (!derivatives) {
        return fail(derivatives.error());
    }
    std::vector<Position> positions{Position::down};
    positions.append_range(t.positions());
    return build(t.coords(), std::move(positions), [&](const Index& index) -> Terms {
        const std::size_t c = index.front();
        const Index inner(std::next(index.begin()), index.end());
        std::vector<Expr> terms{derivatives->at(c).at(offset_of(t.dimension(), inner))};
        for (std::size_t slot = 0; slot < t.rank(); ++slot) {
            const std::size_t a = inner.at(slot);
            Index source = inner;
            for (std::size_t d = 0; d < t.dimension(); ++d) {
                source.at(slot) = d;
                if (t.positions().at(slot) == Position::up) {
                    terms.push_back(product_term(
                        {component(*gamma, Index{a, c, d}), component(t, source)}));
                } else {
                    terms.push_back(product_term({Expr::integer(-1),
                                                  component(*gamma, Index{d, c, a}),
                                                  component(t, source)}));
                }
            }
        }
        return terms;
    });
}

auto lie_derivative(const Tensor& t, std::span<const Expr> field) -> Result<Tensor> {
    const std::size_t n = t.dimension();
    if (field.size() != n) {
        return fail(MathError::domain_error);
    }
    const auto derivatives = differentiate_all(t);
    if (!derivatives) {
        return fail(derivatives.error());
    }
    ExprMatrix dx;  // dx[a][b] = d_b X^a
    for (const Expr& component_of_x : field) {
        std::vector<Expr> row;
        for (const std::string& y : t.coords()) {
            auto d = differentiate(component_of_x, y);
            if (!d) {
                return fail(d.error());
            }
            row.push_back(std::move(*d));
        }
        dx.push_back(std::move(row));
    }
    const std::vector<Expr> x(field.begin(), field.end());
    return build(t.coords(), t.positions(), [&](const Index& index) -> Terms {
        std::vector<Expr> terms;
        for (std::size_t c = 0; c < n; ++c) {
            terms.push_back(
                product_term({x.at(c), derivatives->at(c).at(offset_of(n, index))}));
        }
        for (std::size_t slot = 0; slot < t.rank(); ++slot) {
            const std::size_t a = index.at(slot);
            Index source = index;
            for (std::size_t d = 0; d < n; ++d) {
                source.at(slot) = d;
                if (t.positions().at(slot) == Position::up) {
                    terms.push_back(product_term(
                        {Expr::integer(-1), dx.at(a).at(d), component(t, source)}));
                } else {
                    terms.push_back(product_term({dx.at(d).at(a), component(t, source)}));
                }
            }
        }
        return terms;
    });
}

auto killing_residual(const Metric& m, std::span<const Expr> field) -> Result<Tensor> {
    const auto g = metric_tensor(m);
    return g ? lie_derivative(*g, field) : g;
}

auto is_killing_field(const Metric& m, std::span<const Expr> field) -> Result<Proof> {
    const auto residual = killing_residual(m, field);
    if (!residual) {
        return fail(residual.error());
    }
    return prove_all_zero(residual->components());
}

auto parallel_transport(const Metric& m, const TransportPath& path) -> Result<std::vector<Expr>> {
    const std::size_t n = m.coords.size();
    if (path.parameter.empty() || path.point.size() != n || path.vector.size() != n) {
        return fail(MathError::domain_error);
    }
    const auto gamma = christoffel_symbols(m);
    if (!gamma) {
        return fail(gamma.error());
    }
    for (const auto& row : m.g) {
        if (captures(path.parameter, m.coords, row)) {
            return fail(MathError::domain_error);
        }
    }
    std::vector<std::pair<std::string, Expr>> along;
    std::vector<Expr> velocity;
    for (const auto& [name, x] : std::views::zip(m.coords, path.point)) {
        along.emplace_back(name, x);
        auto d = differentiate(x, path.parameter);
        if (!d) {
            return fail(d.error());
        }
        velocity.push_back(std::move(*d));
    }
    std::vector<Expr> out;
    for (std::size_t a = 0; a < n; ++a) {
        auto dv = differentiate(path.vector.at(a), path.parameter);
        if (!dv) {
            return fail(dv.error());
        }
        std::vector<Expr> terms{std::move(*dv)};
        for (std::size_t b = 0; b < n; ++b) {
            for (std::size_t c = 0; c < n; ++c) {
                const Expr g = substitute_symbols(component(*gamma, Index{a, b, c}), along);
                if (auto t = product_term({g, velocity.at(b), path.vector.at(c)});
                    !is_literal_zero(t)) {
                    terms.push_back(std::move(t));
                }
            }
        }
        auto value = tidy(Expr::sum(std::move(terms)));
        if (!value) {
            return fail(value.error());
        }
        out.push_back(std::move(*value));
    }
    return out;
}

auto change_coordinates(const Tensor& t, const CoordinateMap& map) -> Result<Tensor> {
    const auto matrices = jacobian_matrices(t.coords(), map);
    if (!matrices) {
        return fail(matrices.error());
    }
    const auto& [forward, inverse] = *matrices;
    for (const std::string& name : map.coords) {
        if (captures(name, t.coords(), t.components())) {
            return fail(MathError::domain_error);
        }
    }
    std::vector<std::pair<std::string, Expr>> values;
    for (const auto& [name, x] : std::views::zip(t.coords(), map.old_in_new)) {
        values.emplace_back(name, x);
    }
    std::vector<Expr> components;
    for (const Expr& c : t.components()) {
        auto value = tidy(substitute_symbols(c, values));
        if (!value) {
            return fail(value.error());
        }
        components.push_back(std::move(*value));
    }
    auto out = Tensor::make(map.coords, t.positions(), std::move(components));
    if (!out) {
        return out;
    }
    // A lower index takes J^i_a = dx^i/dy^a, an upper one (J^-1)^a_i.
    ExprMatrix transposed(forward.size(), std::vector<Expr>(forward.size(), zero_expr()));
    for (std::size_t i = 0; i < forward.size(); ++i) {
        for (std::size_t a = 0; a < forward.size(); ++a) {
            transposed.at(a).at(i) = forward.at(i).at(a);
        }
    }
    for (std::size_t slot = 0; slot < t.rank(); ++slot) {
        const Position p = t.positions().at(slot);
        auto next = transform_index(*out, p == Position::up ? inverse : transposed, slot, p);
        if (!next) {
            return next;
        }
        out = std::move(next);
    }
    return out;
}

auto change_coordinates(const Metric& m, const CoordinateMap& map) -> Result<Metric> {
    const auto g = metric_tensor(m);
    if (!g) {
        return fail(g.error());
    }
    const auto moved = change_coordinates(*g, map);
    if (!moved) {
        return fail(moved.error());
    }
    ExprMatrix out(m.dim(), std::vector<Expr>(m.dim(), zero_expr()));
    for (std::size_t a = 0; a < m.dim(); ++a) {
        for (std::size_t b = 0; b < m.dim(); ++b) {
            // One triangle for both, so that the result is symmetric as written.
            out.at(a).at(b) = component(*moved, Index{std::min(a, b), std::max(a, b)});
        }
    }
    return make_metric(map.coords, std::move(out));
}

}  // namespace nimblecas
