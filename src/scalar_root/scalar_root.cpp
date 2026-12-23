// @author Olumuyiwa Oluwasanmi

module nimblecas.scalar_root;

import std;
import nimblecas.core;

namespace nimblecas {

auto bracketed_zero(const std::function<Result<double>(double)>& f, double lo, double hi, double absolute) -> Result<double> {
    if (!f || !std::isfinite(lo) || !std::isfinite(hi) || !(lo < hi) || !(absolute >= 0)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto value = [&](double x) {
        return f(x).and_then([](double y) { return std::isnan(y) ? make_error<double>(MathError::domain_error) : Result<double>{y}; });
    };
    struct Point {
        double x = 0.0;
        double y = 0.0;
    };
    Point a{.x = hi};  // the newest
    Point b{.x = lo};  // the other end
    for (Point& end : {std::ref(a), std::ref(b)}) {
        const auto y = value(end.x);
        if (!y) {
            return y;
        }
        end.y = *y;
        if (end.y == 0) {
            return end.x;
        }
    }
    if ((a.y > 0) == (b.y > 0)) {
        return make_error<double>(MathError::domain_error);
    }
    double t = 0.5;
    // Bisection alone needs at most 2100 steps between two doubles; interpolation is kept only while it halves.
    for (int round = 0; round < 4000; ++round) {
        const Point& best = std::abs(a.y) < std::abs(b.y) ? a : b;
        const double width = std::abs(b.x / 2 - a.x / 2) * 2;
        const double tolerance = std::max(4 * std::numeric_limits<double>::epsilon() * std::abs(best.x) / 2, absolute);
        const double middle = std::midpoint(a.x, b.x);
        if (width <= tolerance || middle == a.x || middle == b.x) {
            return best.x;
        }
        const double least = std::min(0.5, tolerance / width / 2);
        double x = a.x + std::clamp(t, least, 1 - least) * (b.x - a.x);
        if (!std::isfinite(x) || x == a.x || x == b.x) {
            x = middle;
        }
        const auto y = value(x);
        if (!y || *y == 0) {
            return y ? Result<double>{x} : y;
        }
        const bool same = (*y > 0) == (a.y > 0);
        const Point c = same ? a : b;  // the point that is dropped or was the other end
        if (!same) {
            b = a;
        }
        a = {.x = x, .y = *y};
        // The parabola through a, b, c as a function of y is monotone between them when these hold.
        const double xi = (a.x - b.x) / (c.x - b.x);
        const double phi = (a.y - b.y) / (c.y - b.y);
        t = 0.5;
        if (phi * phi < xi && (1 - phi) * (1 - phi) < 1 - xi) {
            const double guess = a.y / (b.y - a.y) * c.y / (b.y - c.y) + (c.x - a.x) / (b.x - a.x) * a.y / (c.y - a.y) * b.y / (c.y - b.y);
            t = std::isfinite(guess) ? guess : 0.5;
        }
    }
    return make_error<double>(MathError::not_converged);
}

}  // namespace nimblecas
