// Implementation of nimblecas.system_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.system_arguments;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.rewrite;
import nimblecas.expr_operators;
import nimblecas.library;
import nimblecas.library.symbolic;
import nimblecas.linear_systems;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxSize = 2000;  // nodes of an expression

}  // namespace

auto Conversion<lti::RealMatrix>::from(const Value& v) -> std::optional<lti::RealMatrix> {
    const auto rows = Conversion<std::vector<std::vector<double>>>::from(v);
    const auto out = rows ? lti::from_rows(*rows) : make_error<lti::RealMatrix>(MathError::domain_error);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<lti::RealMatrix>::to(const lti::RealMatrix& x) -> Value {
    std::vector<std::vector<double>> rows;
    for (std::size_t i = 0; i < x.rows; ++i) {
        rows.emplace_back();
        for (std::size_t j = 0; j < x.cols; ++j) {
            rows.back().push_back(x.at(i, j));
        }
    }
    return Conversion<std::vector<std::vector<double>>>::to(rows);
}

auto Conversion<lti::TransferFunction>::from(const Value& v) -> std::optional<lti::TransferFunction> {
    const auto kept = [](const Result<lti::TransferFunction>& g) { return g ? std::optional{*g} : std::nullopt; };
    if (has_only_members(v, {"num", "den", "dt", "delay"})) {
        const auto num = member_as<std::vector<double>>(v, "num");
        const auto den = member_as<std::vector<double>>(v, "den");
        const auto dt = has_member(v, "dt") ? member_as<double>(v, "dt") : std::optional{0.0};
        const auto delay = has_member(v, "delay") ? member_as<double>(v, "delay") : std::optional{0.0};
        return num && den && dt && delay ? kept(lti::make_transfer(*num, *den, *dt, *delay)) : std::nullopt;
    }
    const auto e = as_expression(v);
    if (!e || e->size() > kMaxSize) {
        return std::nullopt;
    }
    const auto polynomial = [](const Expr& part) {
        return polynomial_terms(part, std::array{std::string{"s"}}).and_then([](const PolynomialTerms& terms) {
            return try_fold(terms, std::vector<double>{0.0}, [](std::vector<double> out, const auto& term) {
                return eval_double(term.second, std::unordered_map<std::string, double>{}).transform([&](double c) {
                    const std::size_t power = term.first.front();
                    out.resize(std::max(out.size(), power + 1), 0.0);
                    out.at(power) = c;
                    return std::move(out);
                });
            });
        });
    };
    return kept(rational_form(*e).and_then([&](const RationalForm& f) {
        return zip_results(polynomial(f.numerator), polynomial(f.denominator)).and_then(unpacked([](std::vector<double> num, std::vector<double> den) {
            return lti::make_transfer(std::move(num), std::move(den));
        }));
    }));
}
auto Conversion<lti::TransferFunction>::to(const lti::TransferFunction& x) -> Value {
    const auto list = [](const std::vector<double>& c) { return Conversion<std::vector<double>>::to(c); };
    return Value{Record{{"num", list(x.num)}, {"den", list(x.den)}, {"dt", Value{x.dt}}, {"delay", Value{x.delay}}}};
}

}  // namespace nimblecas
