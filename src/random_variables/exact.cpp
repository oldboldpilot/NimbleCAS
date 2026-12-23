// Finite variables with rational probabilities.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_variables;

import std;
import nimblecas.core;
import nimblecas.bigrational;

namespace nimblecas {

namespace {

const BigRational kZero = BigRational::from_int(0);
const BigRational kOne = BigRational::from_int(1);

auto total(std::span<const BigRational> xs) -> BigRational {
    return std::ranges::fold_left(xs, kZero, [](const BigRational& a, const BigRational& b) { return a.add(b); });
}
auto is_probability_vector(std::span<const BigRational> ps) -> bool {
    return std::ranges::all_of(ps, [](const BigRational& p) { return p.sign() >= 0; }) && total(ps) == kOne;
}
auto power(const BigRational& x, std::size_t n) -> BigRational {
    BigRational y = kOne;
    for (std::size_t i = 0; i < n; ++i) {
        y = y.multiply(x);
    }
    return y;
}
auto add_to(std::map<BigRational, BigRational>& table, const BigRational& x, const BigRational& p) -> void {
    const auto [at, fresh] = table.try_emplace(x, p);
    if (!fresh) {
        at->second = at->second.add(p);
    }
}
// (1 + e) log(1 + e) - e, which is not negative, without a loss near 0.
auto divergence_term(double e) -> double {
    if (e > 1e300) {
        return 0.0;  // because p / q <= 1 / p, this p is below 1e-300
    }
    if (std::abs(e) > 0.1) {
        return e <= -1.0 ? 1.0 : (1.0 + e) * std::log1p(e) - e;
    }
    double sum = 0.0;
    double power = e * e;
    for (int k = 2; k < 20; ++k) {
        sum += power / (k * (k - 1));
        power *= -e;
    }
    return sum;
}

}  // namespace

auto ExactVariable::joined(std::map<BigRational, BigRational> table) -> ExactVariable {
    ExactVariable v;
    for (auto& [x, p] : table) {
        if (!p.is_zero()) {
            v.values_.push_back(x);
            v.probabilities_.push_back(std::move(p));
        }
    }
    return v;
}

auto ExactVariable::make(std::vector<BigRational> values, std::vector<BigRational> probabilities)
    -> Result<ExactVariable> {
    if (values.size() != probabilities.size() || !is_probability_vector(probabilities)) {
        return make_error<ExactVariable>(MathError::domain_error);
    }
    std::map<BigRational, BigRational> table;
    for (const auto& [x, p] : std::views::zip(values, probabilities)) {
        add_to(table, x, p);
    }
    return joined(std::move(table));
}

auto ExactVariable::uniform(std::vector<BigRational> values) -> Result<ExactVariable> {
    const auto count = BigRational::from_int(static_cast<std::int64_t>(values.size()));
    return count.reciprocal()
        .transform_error([](MathError) { return MathError::domain_error; })
        .and_then([&](const BigRational& share) {
            std::vector<BigRational> shares(values.size(), share);
            return make(std::move(values), std::move(shares));
        });
}

auto ExactVariable::values() const -> const std::vector<BigRational>& { return values_; }
auto ExactVariable::probabilities() const -> const std::vector<BigRational>& { return probabilities_; }

auto ExactVariable::expectation(const RationalMap& g) const -> BigRational {
    BigRational sum;
    for (const auto& [x, p] : std::views::zip(values_, probabilities_)) {
        sum = sum.add(p.multiply(g(x)));
    }
    return sum;
}
auto ExactVariable::mean() const -> BigRational {
    return expectation([](const BigRational& x) { return x; });
}
auto ExactVariable::variance() const -> BigRational { return central_moment(2); }
auto ExactVariable::raw_moment(std::size_t n) const -> BigRational {
    return expectation([n](const BigRational& x) { return power(x, n); });
}
auto ExactVariable::central_moment(std::size_t n) const -> BigRational {
    return expectation([n, m = mean()](const BigRational& x) { return power(x.subtract(m), n); });
}
auto ExactVariable::probability(const RationalEvent& event) const -> BigRational {
    return expectation([&](const BigRational& x) { return event(x) ? kOne : kZero; });
}
auto ExactVariable::cdf(const BigRational& x) const -> BigRational {
    return probability([&](const BigRational& v) { return v <= x; });
}
auto ExactVariable::given(const RationalEvent& event) const -> Result<ExactVariable> {
    return probability(event)
        .reciprocal()
        .transform([&](const BigRational& scale) {
            std::map<BigRational, BigRational> table;
            for (const auto& [x, p] : std::views::zip(values_, probabilities_)) {
                if (event(x)) {
                    table.emplace(x, p.multiply(scale));
                }
            }
            return joined(std::move(table));
        })
        .transform_error([](MathError) { return MathError::domain_error; });
}
auto ExactVariable::image(const RationalMap& g) const -> ExactVariable {
    std::map<BigRational, BigRational> table;
    for (const auto& [x, p] : std::views::zip(values_, probabilities_)) {
        add_to(table, g(x), p);
    }
    return joined(std::move(table));
}
auto ExactVariable::to_distribution() const -> Result<Distribution> {
    const auto numeric = [](const std::vector<BigRational>& xs) {
        return xs | std::views::transform([](const BigRational& x) { return x.to_double(); }) |
               std::ranges::to<std::vector>();
    };
    return finite_distribution(numeric(values_), numeric(probabilities_));
}

auto combine_independent(const ExactVariable& x, const ExactVariable& y, const RationalMap2& g) -> ExactVariable {
    return ExactJoint::independent(x, y).image(g);
}

auto sum_of_copies(const ExactVariable& x, std::size_t count) -> Result<ExactVariable> {
    if (count == 0 || count > 10'000) {
        return make_error<ExactVariable>(count == 0 ? MathError::domain_error : MathError::not_implemented);
    }
    const auto plus = [](const BigRational& a, const BigRational& b) { return a.add(b); };
    // Binary powering.
    std::optional<ExactVariable> sum;
    ExactVariable block = x;
    for (std::size_t left = count; left > 0; left /= 2) {
        if (left % 2 == 1) {
            sum = sum ? combine_independent(*sum, block, plus) : block;
        }
        if (left > 1) {
            block = combine_independent(block, block, plus);
        }
    }
    return *sum;  // set, because count has a highest bit
}

// --- Joint tables ---

auto ExactJoint::make(std::vector<BigRational> xs, std::vector<BigRational> ys,
                      std::vector<std::vector<BigRational>> table) -> Result<ExactJoint> {
    const auto distinct = [](std::vector<BigRational> v) {
        std::ranges::sort(v);
        return std::ranges::adjacent_find(v) == v.end();
    };
    const bool fits = table.size() == xs.size() &&
                      std::ranges::all_of(table, [&](const auto& row) { return row.size() == ys.size(); });
    if (!fits || !distinct(xs) || !distinct(ys) ||
        !is_probability_vector(table | std::views::join | std::ranges::to<std::vector>())) {
        return make_error<ExactJoint>(MathError::domain_error);
    }
    ExactJoint joint;
    joint.xs_ = std::move(xs);
    joint.ys_ = std::move(ys);
    joint.table_ = std::move(table);
    return joint;
}

auto ExactJoint::independent(const ExactVariable& x, const ExactVariable& y) -> ExactJoint {
    ExactJoint joint;
    joint.xs_ = x.values();
    joint.ys_ = y.values();
    for (const BigRational& p : x.probabilities()) {
        joint.table_.push_back(y.probabilities() |
                               std::views::transform([&](const BigRational& q) { return p.multiply(q); }) |
                               std::ranges::to<std::vector>());
    }
    return joint;
}

auto ExactJoint::rows() const { return std::views::zip(xs_, table_); }

auto ExactJoint::image(const RationalMap2& g) const -> ExactVariable {
    std::map<BigRational, BigRational> table;
    for (const auto& [x, row] : rows()) {
        for (const auto& [y, p] : std::views::zip(ys_, row)) {
            if (!p.is_zero()) {  // g need not be defined where nothing can happen
                add_to(table, g(x, y), p);
            }
        }
    }
    return ExactVariable::joined(std::move(table));
}
auto ExactJoint::expectation(const RationalMap2& g) const -> BigRational { return image(g).mean(); }
auto ExactJoint::probability(const RationalEvent2& event) const -> BigRational {
    return expectation([&](const BigRational& x, const BigRational& y) { return event(x, y) ? kOne : kZero; });
}
auto ExactJoint::marginal_x() const -> ExactVariable {
    return image([](const BigRational& x, const BigRational&) { return x; });
}
auto ExactJoint::marginal_y() const -> ExactVariable {
    return image([](const BigRational&, const BigRational& y) { return y; });
}
auto ExactJoint::y_given_x(const BigRational& x) const -> Result<ExactVariable> {
    std::map<BigRational, BigRational> column;
    for (const auto& [at, row] : rows()) {
        if (at == x) {
            for (const auto& [y, p] : std::views::zip(ys_, row)) {
                column.emplace(y, p);
            }
        }
    }
    return total(column | std::views::values | std::ranges::to<std::vector>())
        .reciprocal()
        .transform([&](const BigRational& scale) {
            for (auto& p : column | std::views::values) {
                p = p.multiply(scale);
            }
            return ExactVariable::joined(std::move(column));
        })
        .transform_error([](MathError) { return MathError::domain_error; });
}
auto ExactJoint::x_given_y(const BigRational& y) const -> Result<ExactVariable> {
    ExactJoint turned;
    turned.xs_ = ys_;
    turned.ys_ = xs_;
    for (std::size_t j = 0; j < ys_.size(); ++j) {
        turned.table_.push_back(table_ | std::views::transform([j](const auto& row) { return row.at(j); }) |
                                std::ranges::to<std::vector>());
    }
    return turned.y_given_x(y);
}

auto ExactJoint::covariance() const -> BigRational {
    const BigRational a = marginal_x().mean();
    const BigRational b = marginal_y().mean();
    return expectation([&](const BigRational& x, const BigRational& y) { return x.subtract(a).multiply(y.subtract(b)); });
}
auto ExactJoint::squared_correlation() const -> Result<BigRational> {
    const BigRational c = covariance();
    return c.multiply(c)
        .divide(marginal_x().variance().multiply(marginal_y().variance()))
        .transform_error([](MathError) { return MathError::domain_error; });
}
auto ExactJoint::correlation() const -> Result<double> {
    const double sign = covariance().sign() < 0 ? -1.0 : 1.0;
    return squared_correlation().transform([sign](const BigRational& r) { return sign * std::sqrt(r.to_double()); });
}
auto ExactJoint::is_independent() const -> bool {
    const auto columns = marginal_y();
    return std::ranges::all_of(marginal_x().values(), [&](const BigRational& x) {
        return y_given_x(x)
            .transform([&](const ExactVariable& row) {
                return row.values() == columns.values() && row.probabilities() == columns.probabilities();
            })
            .value_or(false);
    });
}
auto ExactJoint::mutual_information() const -> double {
    // With p = q (1 + e) for the product q of the marginal probabilities, the sum of p log(p / q) is that of
    // q ((1 + e) log(1 + e) - e), because p and q have the same total. No term of it is negative.
    const auto columns = marginal_y();
    double sum = 0.0;
    for (const auto& [x, row] : rows()) {
        const BigRational across = total(row);
        for (const auto& [y, p] : std::views::zip(ys_, row)) {
            const BigRational product = across.multiply(columns.probability([&](const BigRational& v) { return v == y; }));
            // A product of 0 means a row or a column without probability.
            sum += product.to_double() *
                   p.subtract(product).divide(product).transform([](const BigRational& e) { return divergence_term(e.to_double()); }).value_or(0.0);
        }
    }
    return sum;
}

auto ExactJoint::explained_variance_y() const -> BigRational {
    const BigRational mean = marginal_y().mean();
    return marginal_x().expectation([&](const BigRational& x) {
        return power(y_given_x(x).transform([](const ExactVariable& y) { return y.mean(); }).value_or(mean).subtract(mean), 2);
    });
}
auto ExactJoint::residual_variance_y() const -> BigRational {
    return marginal_x().expectation([&](const BigRational& x) {
        return y_given_x(x).transform([](const ExactVariable& y) { return y.variance(); }).value_or(kZero);
    });
}

}  // namespace nimblecas
