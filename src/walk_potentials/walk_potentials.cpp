// NimbleCAS potentials of random walks.
// @author Olumuyiwa Oluwasanmi

module nimblecas.walk_potentials;

import std;
import nimblecas.core;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.constants;
import nimblecas.lattice_green;
import nimblecas.matrix;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.stochastic;

namespace nimblecas::green {
namespace {

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto times(const PlanePotential& p, std::int64_t factor) -> PlanePotential { return {p.rational.multiply(whole(factor)), p.over_pi.multiply(whole(factor))}; }
auto minus(const PlanePotential& a, const PlanePotential& b) -> PlanePotential { return {a.rational.subtract(b.rational), a.over_pi.subtract(b.over_pi)}; }
auto halved(const PlanePotential& p) -> Result<PlanePotential> {
    return zip_results(p.rational.divide(whole(2)), p.over_pi.divide(whole(2))).transform(unpacked([](BigRational a, BigRational b) { return PlanePotential{std::move(a), std::move(b)}; }));
}

}  // namespace

auto deviation_matrix(const Matrix& p) -> Result<Matrix> {
    return zip_results(fundamental_matrix(p), stationary_distribution(p)).and_then(unpacked([&](const Matrix& z, const std::vector<Rational>& pi) {
        return Matrix::from_rows(std::vector<std::vector<Rational>>(p.rows(), pi)).and_then([&](const Matrix& w) { return z.subtract(w); });
    }));
}
auto kemeny_constant(const Matrix& p) -> Result<Rational> { return deviation_matrix(p).and_then([](const Matrix& d) { return d.trace(); }); }

auto PlanePotential::to_double() const -> Result<double> {
    // The parts have about as many digits as they lose, since a(x) is of the size of log|x|.
    const std::int64_t bits = 128 + std::max<std::int64_t>(0, rational.numerator().bit_length() - rational.denominator().bit_length()) + std::max<std::int64_t>(0, over_pi.numerator().bit_length() - over_pi.denominator().bit_length());
    const auto number = [&](const BigRational& r) { return zip_results(BigFloat::from_bigint(r.numerator(), bits), BigFloat::from_bigint(r.denominator(), bits)).and_then(unpacked([&](const BigFloat& a, const BigFloat& b) { return a.divide(b, bits); })); };
    return zip_results(number(rational), number(over_pi), pi(bits)).and_then(unpacked([&](const BigFloat& a, const BigFloat& b, const BigFloat& circle) { return b.divide(circle, bits).and_then([&](const BigFloat& c) { return a.add(c, bits); }); })).transform([](const BigFloat& v) { return v.to_double(); });
}

auto square_walk_potential(std::int64_t x, std::int64_t y) -> Result<PlanePotential> {
    constexpr std::int64_t kFarthest = 300;
    if (x < -kFarthest || x > kFarthest || y < -kFarthest || y > kFarthest) {
        return std::unexpected(MathError::not_implemented);
    }
    const auto far = static_cast<std::size_t>(std::max(std::abs(x), std::abs(y)));
    const auto near = static_cast<std::size_t>(std::min(std::abs(x), std::abs(y)));
    // Columns a(m, 0), .., a(m, m). On the diagonal a(m, m) = 4 / pi (1 + 1 / 3 + .. + 1 / (2 m - 1)), and off the origin a is the mean of its neighbours: at (m, n) with n < m that gives
    // a(m + 1, n), and at (m, m) the value a(m + 1, m).
    struct Columns {
        std::vector<PlanePotential> before;
        std::vector<PlanePotential> now;
    };
    return try_fold(std::views::iota(std::size_t{0}, far), Columns{.before = {}, .now = {PlanePotential{}}}, [](Columns c, std::size_t m) {
               const auto next_diagonal = whole(4).divide(whole(2 * static_cast<std::int64_t>(m) + 1)).transform([&](const BigRational& step) { return PlanePotential{{}, c.now.back().over_pi.add(step)}; });
               // At the origin the mean of the neighbours is 1 more than a(0, 0) = 0.
               const auto beside = m == 0 ? Result<PlanePotential>{PlanePotential{whole(1), {}}} : halved(minus(times(c.now.back(), 4), times(*std::next(c.now.rbegin()), 2)));
               return zip_results(next_diagonal, beside).transform(unpacked([&](const PlanePotential& diagonal, const PlanePotential& edge) {
                   std::vector<PlanePotential> next;
                   for (const std::size_t n : std::views::iota(std::size_t{0}, m)) {
                       // a(m - 1, n) for n = m .. is not needed, and below the axis a(m, -1) = a(m, 1).
                       const std::size_t up = n + 1;
                       const std::size_t down = n == 0 ? 1 : n - 1;
                       next.push_back(minus(minus(minus(times(c.now[n], 4), c.before[n]), c.now[up]), c.now[down]));
                   }
                   next.push_back(edge);
                   next.push_back(diagonal);
                   return Columns{.before = std::move(c.now), .now = std::move(next)};
               }));
           })
        .transform([&](const Columns& c) { return c.now[near]; });
}

auto cubic_return_probability() -> Result<double> {
    // The mean number of visits is <0| (1 - P)^-1 |0> = 6 G(6) for the hopping 1.
    return onsite_green(LatticeKind::cubic, 1.0, 0.0, 6.0).transform([](std::complex<double> g) { return 1.0 - 1.0 / (6.0 * g.real()); });
}

}  // namespace nimblecas::green
