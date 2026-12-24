// Low-precision positions of the planets (plan94), the Sun and the Moon (moon98), as in ERFA.
// @author Olumuyiwa Oluwasanmi

module nimblecas.astro_time;

import std;
import nimblecas.core;
import nimblecas.astrodynamics;

namespace nimblecas::astro {
namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * std::numbers::pi;
constexpr double kArcsec = std::numbers::pi / 648000.0;
constexpr double kDegree = std::numbers::pi / 180.0;
constexpr double kJ2000 = 2451545.0;
constexpr double kAstronomicalUnit = 149597870700.0;  // metres

// Years since J2000, or an error when the date is unusable or outside [first, last].
auto years_within(const JulianDate& d, double first, double last) -> Result<double> {
    if (!std::isfinite(d.day) || !std::isfinite(d.fraction)) {
        return make_error<double>(MathError::domain_error);
    }
    const double years = ((d.day - kJ2000) + d.fraction) / 365.25;
    if (!(years >= first - 2000.0 && years <= last - 2000.0)) {
        return make_error<double>(MathError::not_implemented);
    }
    return years;
}

// a0 + a1 t + a2 t^2
auto quadratic(const std::array<double, 3>& c, double t) -> double { return c[0] + (c[1] + c[2] * t) * t; }
auto arcseconds(const std::array<double, 3>& c, double t) -> double {
    return (3600.0 * c[0] + (c[1] + c[2] * t) * t) * kArcsec;
}
auto angle_pm(double a) -> double { return std::remainder(a, kTwoPi); }

auto plan94(std::size_t planet, double t) -> Result<State> {
    constexpr double kGauss = 0.017202098950;
    constexpr double kSinEps = 0.3977771559319137;  // IAU 1976 obliquity of J2000
    constexpr double kCosEps = 0.9174820620691818;

    double a = quadratic(detail::planet_a.at(planet), t);
    double l = arcseconds(detail::planet_l.at(planet), t);
    const double e = quadratic(detail::planet_e.at(planet), t);
    const double perihelion = angle_pm(arcseconds(detail::planet_peri.at(planet), t));
    const double inclination = arcseconds(detail::planet_inc.at(planet), t);
    const double node = angle_pm(arcseconds(detail::planet_node.at(planet), t));

    const double mu = 0.35953620 * t;
    const auto& kp = detail::planet_kp.at(planet);
    const auto& ca = detail::planet_ca.at(planet);
    const auto& sa = detail::planet_sa.at(planet);
    const auto& kq = detail::planet_kq.at(planet);
    const auto& cl = detail::planet_cl.at(planet);
    const auto& sl = detail::planet_sl.at(planet);
    for (std::size_t k = 0; k < 8; ++k) {
        a += (ca.at(k) * std::cos(kp.at(k) * mu) + sa.at(k) * std::sin(kp.at(k) * mu)) * 1e-7;
        l += (cl.at(k) * std::cos(kq.at(k) * mu) + sl.at(k) * std::sin(kq.at(k) * mu)) * 1e-7;
    }
    a += t * (ca[8] * std::cos(kp[8] * mu) + sa[8] * std::sin(kp[8] * mu)) * 1e-7;
    for (std::size_t k = 8; k < 10; ++k) {
        l += t * (cl.at(k) * std::cos(kq.at(k) * mu) + sl.at(k) * std::sin(kq.at(k) * mu)) * 1e-7;
    }
    l = std::fmod(l, kTwoPi);

    const double mean = l - perihelion;
    return eccentric_from_mean(mean, e).and_then([&](const auto& eccentric) -> Result<State> {
        const double half = 0.5 * eccentric;
        const double nu = 2.0 * std::atan2(std::sqrt((1.0 + e) / (1.0 - e)) * std::sin(half), std::cos(half));
        const double r = a * (1.0 - e * std::cos(eccentric));
        const double speed = kGauss * std::sqrt((1.0 + 1.0 / detail::planet_inverse_mass.at(planet)) / (a * a * a));

        const double si = std::sin(0.5 * inclination);
        const double q = si * std::cos(node);
        const double p = si * std::sin(node);
        const double longitude = nu + perihelion;
        const double s = std::sin(longitude);
        const double c = std::cos(longitude);
        const double tilt = 2.0 * (p * c - q * s);
        const double factor = a / std::sqrt(1.0 - e * e);
        const double ci = std::cos(0.5 * inclination);
        const double ms = (e * std::sin(perihelion) + s) * factor;
        const double mc = (e * std::cos(perihelion) + c) * factor;
        const double pq = 2.0 * p * q;

        // Ecliptic of J2000, then the equator.
        const auto equatorial = [&](double x, double y, double z) {
            return Vec3{x, y * kCosEps - z * kSinEps, y * kSinEps + z * kCosEps};
        };
        State out;
        out.r = equatorial(r * (c - tilt * p), r * (s + tilt * q), r * (-tilt * ci));
        out.v = equatorial(speed * ((-1.0 + 2.0 * p * p) * ms + pq * mc),
                           speed * ((1.0 - 2.0 * q * q) * mc - pq * ms), speed * (2.0 * ci * (p * ms + q * mc)));
        return std::move(out);
    });
}

}  // namespace

auto planet_state(Planet planet, const JulianDate& tdb) -> Result<State> {
    const auto index = static_cast<std::size_t>(planet);
    if (index >= 8) {
        return make_error<State>(MathError::domain_error);
    }
    return years_within(tdb, 1000.0, 3000.0).and_then([&](const auto& years) -> Result<State> { return plan94(index, years / 1000.0); });
}

auto sun_position(const JulianDate& tdb) -> Result<Vec3> {
    return planet_state(Planet::earth_moon_barycentre, tdb).transform([](const State& s) {
        return Vec3{-s.r[0], -s.r[1], -s.r[2]};
    });
}

auto moon_position(const JulianDate& tt) -> Result<Vec3> {
    return years_within(tt, 1950.0, 2100.0).and_then([&](const auto& years) -> Result<Vec3> {
        const double t = years / 100.0;
        // Simon et al. (1994): mean longitude, elongation, the two mean anomalies and the argument of
        // latitude, in degrees.
        const auto argument = [t](double a0, double a1, double a2, double a3, double a4) {
            return kDegree * std::fmod(a0 + (a1 + (a2 + (a3 + a4 * t) * t) * t) * t, 360.0);
        };
        const double mean = argument(218.31665436, 481267.88123421, -0.0015786, 1.0 / 538841.0, -1.0 / 65194000.0);
        const double d = argument(297.8501921, 445267.1114034, -0.0018819, 1.0 / 545868.0, 1.0 / 113065000.0);
        const double m = argument(357.5291092, 35999.0502909, -0.0001536, 1.0 / 24490000.0, 0.0);
        const double mp = argument(134.9633964, 477198.8675055, 0.0087414, 1.0 / 69699.0, -1.0 / 14712000.0);
        const double f = argument(93.2720950, 483202.0175233, -0.0036539, 1.0 / 3526000.0, 1.0 / 863310000.0);
        // Meeus's further arguments, due to Venus, Jupiter and the sidereal motion.
        const double a1 = kDegree * (119.75 + 131.849 * t);
        const double a2 = kDegree * (53.09 + 479264.290 * t);
        const double a3 = kDegree * (313.45 + 481266.484 * t);
        const double decrease = 1.0 + (-0.002516 - 0.0000074 * t) * t;

        double longitude = 0.003958 * std::sin(a1) + 0.001962 * std::sin(mean - f) + 0.000318 * std::sin(a2);
        double latitude = -0.002235 * std::sin(mean) + 0.000382 * std::sin(a3) + 0.000175 * std::sin(a1 - f) +
                          0.000175 * std::sin(a1 + f) + 0.000127 * std::sin(mean - mp) -
                          0.000115 * std::sin(mean + mp);
        double distance = 0.0;
        const auto weight = [decrease](double sun) {
            const double k = std::abs(sun);
            return k == 1.0 ? decrease : (k == 2.0 ? decrease * decrease : 1.0);
        };
        for (const auto& term : detail::moon_longitude | std::views::reverse) {
            const double angle = term[0] * d + term[1] * m + term[2] * mp + term[3] * f;
            longitude += term[4] * (std::sin(angle) * weight(term[1]));
            distance += term[5] * (std::cos(angle) * weight(term[1]));
        }
        for (const auto& term : detail::moon_latitude | std::views::reverse) {
            const double angle = term[0] * d + term[1] * m + term[2] * mp + term[3] * f;
            latitude += term[4] * (std::sin(angle) * weight(term[1]));
        }
        const double lambda = mean + kDegree * longitude;
        const double beta = latitude * kDegree;
        const double radius = (distance + 385000560.0) / kAstronomicalUnit;
        const double level = radius * std::cos(beta);
        const Vec3 ecliptic{level * std::cos(lambda), level * std::sin(lambda), radius * std::sin(beta)};

        // Mean ecliptic and equinox of date to GCRS: the inverse of the Fukushima-Williams rotations
        // without their last one.
        const JulianDate date = tt;
        const auto bias = bias_precession_matrix(date);
        const auto obliquity = mean_obliquity(date);
        if (!bias || !obliquity) {
            return make_error<Vec3>(MathError::not_implemented);
        }
        return equatorial_from_ecliptic(ecliptic, *obliquity).and_then([&](const Vec3& of_date) {
            return rotate_back(*bias, of_date);
        });
    });
}

}  // namespace nimblecas::astro
