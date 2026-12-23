// NimbleCAS special functions -- internal partition: double-double arithmetic.
// @author Olumuyiwa Oluwasanmi
//
// Shared by the implementation units whose power series cancel. Nothing here is exported
// (Code Policy Rules 64 and 66): importers of nimblecas.special cannot see it.

module nimblecas.special:dd;

import std;

namespace nimblecas::dd {

// Rounding unit assumed when a double-double sum is certified (the true one is near 2^-104).
inline constexpr double kDdUnit = 1e-30;

struct Dd {
    double hi{0.0};
    double lo{0.0};
};

[[nodiscard]] auto quick_sum(double a, double b) noexcept -> Dd {
    const double s = a + b;
    return {s, b - (s - a)};
}

[[nodiscard]] auto two_sum(double a, double b) noexcept -> Dd {
    const double s = a + b;
    const double v = s - a;
    return {s, (a - (s - v)) + (b - v)};
}

[[nodiscard]] auto two_prod(double a, double b) noexcept -> Dd {
    const double p = a * b;
    return {p, std::fma(a, b, -p)};
}

[[nodiscard]] auto operator-(Dd a) noexcept -> Dd { return {-a.hi, -a.lo}; }

[[nodiscard]] auto operator+(Dd a, Dd b) noexcept -> Dd {
    const Dd s = two_sum(a.hi, b.hi);
    const Dd t = two_sum(a.lo, b.lo);
    const Dd u = quick_sum(s.hi, s.lo + t.hi);
    return quick_sum(u.hi, u.lo + t.lo);
}

[[nodiscard]] auto operator-(Dd a, Dd b) noexcept -> Dd { return a + (-b); }

[[nodiscard]] auto operator*(Dd a, Dd b) noexcept -> Dd {
    const Dd p = two_prod(a.hi, b.hi);
    return quick_sum(p.hi, p.lo + a.hi * b.lo + a.lo * b.hi);
}

[[nodiscard]] auto operator/(Dd a, Dd b) noexcept -> Dd {
    const double q1 = a.hi / b.hi;
    const Dd r1 = a - b * Dd{q1};
    const double q2 = r1.hi / b.hi;
    const Dd r2 = r1 - b * Dd{q2};
    const double q3 = r2.hi / b.hi;
    return quick_sum(q1, q2) + Dd{q3};
}

}  // namespace nimblecas::dd
