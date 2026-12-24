// Fuzz tests for nimblecas.finance.
// @author Olumuyiwa Oluwasanmi
//
// Exact time value of money against a balance rolled forward period by period, dates against
// std::chrono, solved rates put back into their equations, and bond risk figures against
// differences of the price.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigdecimal;
import nimblecas.finance;
import nimblecas.finance.date;
import nimblecas.finance.money;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::finance;

namespace {

using Q = BigRational;
using Doubles = std::vector<double>;

[[nodiscard]] auto q(std::int64_t v) -> Q { return Q::from_int(v); }

[[nodiscard]] auto ratio(std::int64_t n, std::int64_t d) -> Q {
    return q(n).divide(q(d == 0 ? 1 : d)).value_or(q(0));
}

[[nodiscard]] auto text(const Result<Q>& r) -> Result<std::string> {
    return r.transform([](const Q& x) { return x.to_string(); });
}

[[nodiscard]] auto timing_of(std::int64_t t) -> PaymentTiming {
    return t == 0 ? PaymentTiming::end : PaymentTiming::begin;
}

[[nodiscard]] auto basis_of(std::int64_t b) -> DayCount {
    constexpr std::array<DayCount, 5> all{DayCount::thirty_360, DayCount::actual_actual_isda,
                                          DayCount::actual_360, DayCount::actual_365,
                                          DayCount::thirty_360e};
    return all.at(static_cast<std::size_t>(b));
}

[[nodiscard]] auto day(std::int64_t serial) -> Date { return Date{serial}; }

[[nodiscard]] auto dates_of(const std::vector<std::int64_t>& v) -> std::vector<Date> {
    std::vector<Date> out;
    for (const std::int64_t s : v) {
        out.push_back(day(s));
    }
    return out;
}

[[nodiscard]] auto exacts(const std::vector<std::int64_t>& v) -> std::vector<Q> {
    std::vector<Q> out;
    for (const std::int64_t x : v) {
        out.push_back(ratio(x, 7));
    }
    return out;
}

[[nodiscard]] auto close(double a, double b, double tol) -> bool {
    return std::abs(a - b) <= tol * (1.0 + std::abs(a) + std::abs(b));
}

// The balance after n periods of a loan or deposit, one period at a time.
[[nodiscard]] auto rolled(const Q& rate, std::int64_t n, const Q& pmt_, const Q& pv_,
                          PaymentTiming timing) -> Q {
    Q b = pv_;
    const Q g = q(1).add(rate);
    for (std::int64_t i = 0; i < n; ++i) {
        b = timing == PaymentTiming::begin ? b.add(pmt_).multiply(g) : b.multiply(g).add(pmt_);
    }
    return b;
}

auto tvm(std::int64_t r, std::int64_t n, std::int64_t p, std::int64_t v, std::int64_t t)
    -> fuzz::Verdict {
    const Q rate_ = ratio(r, 40);
    const Q pmt_ = ratio(p, 3);
    const Q v_ = ratio(v, 3);
    const PaymentTiming timing = timing_of(t);
    const auto end = fv(rate_, n, pmt_, v_, timing);
    if (!end || !(*end == rolled(rate_, n, pmt_, v_, timing).negate())) {
        return "fv is not the rolled balance";
    }
    const auto start = pv(rate_, n, pmt_, *end, timing);
    if (start && !(*start == v_)) {
        return "pv does not give the start back";
    }
    if (rate_ == q(-1)) {
        return fuzz::pass();
    }
    const auto payment = pmt(rate_, n, v_, *end, timing);
    if (payment && !(rolled(rate_, n, *payment, v_, timing) == end->negate())) {
        return "pmt does not reach the target";
    }
    return fuzz::pass();
}

auto amortisation(std::int64_t r, std::int64_t n, std::int64_t v, std::int64_t a,
                  std::int64_t b, std::int64_t t) -> fuzz::Verdict {
    const std::int64_t first = 1 + a % n;
    const std::int64_t last = first + b % (n - first + 1);
    const Q rate_ = ratio(r, 40);
    const Q v_ = q(v);
    const PaymentTiming timing = timing_of(t);
    const auto payment = pmt(rate_, n, v_, q(0), timing);
    if (!payment) {
        return fuzz::skip();
    }
    // Simulate the loan: what each payment pays of interest.
    Q balance = v_;
    Q interest_sum = q(0);
    Q principal_sum = q(0);
    for (std::int64_t p = 1; p <= n; ++p) {
        const Q interest = timing == PaymentTiming::begin && p == 1
                               ? q(0)
                               : balance.multiply(rate_).negate();
        const Q principal = payment->subtract(interest);
        const auto i = ipmt(rate_, p, n, v_, q(0), timing);
        const auto pp = ppmt(rate_, p, n, v_, q(0), timing);
        if (!i || !pp || !(*i == interest) || !(*pp == principal)) {
            return "ipmt or ppmt differs from the simulated loan";
        }
        balance = balance.add(principal);
        if (p >= first && p <= last) {
            interest_sum = interest_sum.add(interest);
            principal_sum = principal_sum.add(principal);
        }
    }
    const auto ci = cumipmt(rate_, n, v_, first, last, timing);
    const auto cp = cumprinc(rate_, n, v_, first, last, timing);
    return ci && cp && *ci == interest_sum && *cp == principal_sum
               ? fuzz::pass()
               : fuzz::Verdict{"cumulative figures differ from the sums"};
}

auto present_values(const std::vector<std::int64_t>& flows, std::int64_t r) -> fuzz::Verdict {
    const Q rate_ = ratio(r, 20);
    const Q g = q(1).add(rate_);
    if (g.is_zero()) {
        return fuzz::skip();
    }
    const std::vector<Q> c = exacts(flows);
    // Horner from the last flow.
    Q acc = q(0);
    for (const Q& x : std::views::reverse(c)) {
        acc = acc.add(x).divide(g).value_or(q(0));
    }
    const auto got = npv(rate_, c);
    if (!got || !(*got == acc)) {
        return "npv";
    }
    CashflowSchedule s = CashflowSchedule::create();
    for (const Q& x : c) {
        std::ignore = s.flow(x);  // the builder adds to itself
    }
    const auto first_now = s.net_present_value(rate_);
    return first_now && *first_now == acc.multiply(g) && s.size() == c.size() &&
                   std::ranges::equal(s.amounts(), c)
               ? fuzz::pass()
               : fuzz::Verdict{"net_present_value"};
}

auto growing(std::int64_t r, std::int64_t g, std::int64_t n, std::int64_t p) -> fuzz::Verdict {
    const Q rate_ = ratio(r, 20);
    const Q grow = ratio(g, 20);
    const Q step = q(1).add(rate_);
    if (step.is_zero()) {
        return fuzz::skip();
    }
    Q sum = q(0);
    Q flow = q(p);
    Q discount = step;
    for (std::int64_t i = 0; i < n; ++i) {
        sum = sum.add(flow.divide(discount).value_or(q(0)));
        flow = flow.multiply(q(1).add(grow));
        discount = discount.multiply(step);
    }
    const auto got = growing_annuity_pv(rate_, grow, n, q(p));
    return got && *got == sum ? fuzz::pass() : fuzz::Verdict{"not the sum of the flows"};
}

auto depreciation(std::int64_t cost, std::int64_t salvage, std::int64_t life, std::int64_t a,
                  std::int64_t b, std::int64_t factor) -> fuzz::Verdict {
    const Q c = q(cost + salvage);
    const Q s = q(salvage);
    const std::int64_t mid = a % (life + 1);
    const std::int64_t end = mid + b % (life - mid + 1);
    const Q f = ratio(factor, 2);
    const auto line = sln(c, s, life);
    if (!line || !(line->multiply(q(life)) == q(cost))) {
        return "sln";
    }
    Q years = q(0);
    Q declining = q(0);
    for (std::int64_t p = 1; p <= life; ++p) {
        years = years.add(syd(c, s, life, p).value_or(q(0)));
        const auto d = ddb(c, s, life, p, f);
        if (!d) {
            return "ddb";
        }
        if (p <= end) {
            declining = declining.add(*d);
        }
    }
    if (!(years == q(cost))) {
        return "syd does not add up";
    }
    const auto plain = vdb(c, s, life, 0, end, f, true);
    if (!plain || !(*plain == declining)) {
        return "vdb without switching is not the sum of ddb";
    }
    const auto whole = vdb(c, s, life, 0, end, f);
    const auto head = vdb(c, s, life, 0, mid, f);
    const auto tail = vdb(c, s, life, mid, end, f);
    if (!whole || !head || !tail || !(*whole == head->add(*tail))) {
        return "vdb is not additive";
    }
    const auto all = vdb(c, s, life, 0, life, f);
    return factor == 0 || (all && *all == q(cost)) ? fuzz::pass()
                                                    : fuzz::Verdict{"vdb over the life"};
}

auto calendar(std::int64_t serial, std::int64_t other) -> fuzz::Verdict {
    const std::chrono::sys_days origin{std::chrono::year{1899} / 12 / 31};
    const std::chrono::year_month_day want{origin + std::chrono::days{serial}};
    const auto [y, m, d] = day(serial).ymd();
    if (y != static_cast<int>(want.year()) ||
        m != static_cast<int>(static_cast<unsigned>(want.month())) ||
        d != static_cast<int>(static_cast<unsigned>(want.day()))) {
        return "ymd";
    }
    const auto back = Date::of(y, m, d);
    if (!back || !(*back == day(serial)) || (day(serial) <=> day(other)) != (serial <=> other)) {
        return "of does not give the serial back";
    }
    if (other >= serial) {
        const auto f = year_fraction(day(serial), day(other), DayCount::actual_365);
        if (!f || !(*f == ratio(other - serial, 365))) {
            return "actual/365";
        }
    }
    return fuzz::pass();
}

// ISDA year fractions add up over adjoining spans and a calendar year is exactly one; ICMA
// shares of one coupon period add up to one over the frequency.
auto actual_actual(std::int64_t serial, std::int64_t first, std::int64_t second,
                   std::int64_t year, std::int64_t frequency) -> fuzz::Verdict {
    const Date a = day(serial);
    const Date b = day(serial + first);
    const Date c = day(serial + first + second);
    const auto span = [](const Date& from, const Date& to) {
        return year_fraction(from, to, DayCount::actual_actual_isda);
    };
    const auto ab = span(a, b);
    const auto bc = span(b, c);
    const auto ac = span(a, c);
    if (!ab || !bc || !ac || !(*ac == ab->add(*bc))) {
        return "ISDA fractions do not add up";
    }
    const int y = static_cast<int>(year);
    const auto january = Date::of(y, 1, 1);
    const auto next = Date::of(y + 1, 1, 1);
    if (!january || !next || !(span(*january, *next).value_or(q(0)) == q(1))) {
        return "a calendar year is not one";
    }
    if (first + second == 0) {
        return fuzz::skip();
    }
    const auto left = actual_actual_icma(a, b, a, c, frequency);
    const auto right = actual_actual_icma(b, c, a, c, frequency);
    if (!left || !right || !(left->add(*right) == ratio(1, frequency))) {
        return "ICMA shares of a period do not add up";
    }
    return fuzz::pass();
}

auto solved_rates(std::int64_t cost, const std::vector<std::int64_t>& inflows,
                  std::int64_t gap) -> fuzz::Verdict {
    Doubles v{-static_cast<double>(cost)};
    std::vector<Date> dates{day(40000)};
    for (const std::int64_t x : inflows) {
        v.push_back(static_cast<double>(x));
        dates.push_back(day(dates.back().serial + gap));
    }
    const auto value = [&](double r, double step) {
        double acc = 0.0;
        double scale = 0.0;
        double t = 0.0;
        for (const double x : v) {
            const double term = x * std::exp(-t * std::log1p(r));
            acc += term;
            scale += std::abs(term);
            t += step;
        }
        return std::abs(acc) <= 1e-7 * scale;
    };
    const auto a = irr(v);
    const auto b = xirr(v, dates);
    if (a && !value(*a, 1.0)) {
        return std::format("irr {} is not a root", *a);
    }
    if (b && !value(*b, static_cast<double>(gap) / 365.0)) {
        return std::format("xirr {} is not a root", *b);
    }
    double total = 0.0;
    for (const double x : v) {
        total += x;
    }
    // One sign change and more back than paid: there is a positive rate.
    if (total > 0.0 && (!a || *a <= 0.0)) {
        return "no rate where there is one";
    }
    return fuzz::pass();
}

auto closed_solutions(std::int64_t r, std::int64_t n, std::int64_t v, std::int64_t t)
    -> fuzz::Verdict {
    const double rate_ = static_cast<double>(r) / 1000.0;
    const double start = static_cast<double>(v);
    const PaymentTiming timing = timing_of(t);
    // One payment in advance settles the loan at once, whatever the rate.
    if (n == 1 && timing == PaymentTiming::begin) {
        return rate(n, -start, start, 0.0, timing) == std::unexpected(MathError::domain_error)
                   ? fuzz::pass()
                   : fuzz::Verdict{"a rate from an equation that holds none"};
    }
    const auto payment = pmt(ratio(r, 1000), n, q(v), q(0), timing);
    if (!payment) {
        return fuzz::skip();
    }
    const double each = payment->to_double();
    const auto periods = nper(rate_, each, start, 0.0, timing);
    if (!periods || !close(*periods, static_cast<double>(n), 1e-6)) {
        return "nper";
    }
    const auto back = rate(n, each, start, 0.0, timing);
    if (!back || !close(*back, rate_, 1e-7)) {
        return std::format("rate {} for {}", back.value_or(-9.0), rate_);
    }
    const double grown = start * std::pow(1.0 + rate_, static_cast<double>(n));
    const auto compound = rri(static_cast<double>(n), start, grown);
    const auto span_ = pduration(rate_, start, grown);
    if (!compound || !close(*compound, rate_, 1e-9) || !span_ ||
        !close(*span_, static_cast<double>(n), 1e-9)) {
        return "rri or pduration";
    }
    const auto yearly = effect(ratio(r, 1000), 12);
    const auto quoted = yearly ? nominal(yearly->to_double(), 12) : Result<double>{};
    return quoted && close(*quoted, rate_, 1e-10) ? fuzz::pass() : fuzz::Verdict{"nominal"};
}

// Whole coupon periods on a 30/360 calendar, where the price is an annuity in closed form.
auto bonds(std::int64_t years, std::int64_t c, std::int64_t y, std::int64_t which)
    -> fuzz::Verdict {
    const int f = which == 0 ? 1 : which == 1 ? 2 : 4;
    const auto settle = Date::of(2030, 3, 15);
    const auto maturity = Date::of(2030 + static_cast<int>(years), 3, 15);
    if (!settle || !maturity) {
        return "dates";
    }
    const double coupon = static_cast<double>(c) / 100.0;
    const double yld = static_cast<double>(y) / 100.0;
    const double n = static_cast<double>(years) * f;
    const double step = yld / f;
    const auto closed = [&](double at) {
        const double i = at / f;
        const double v = std::pow(1.0 + i, -n);
        const double annuity = i == 0.0 ? n : (1.0 - v) / i;
        return 100.0 * coupon / f * annuity + 100.0 * v;
    };
    const auto basis = DayCount::thirty_360;
    const auto price = bond_price(*settle, *maturity, coupon, yld, 100.0, f, basis);
    if (!price || !close(*price, closed(yld), 1e-10)) {
        return "price";
    }
    const auto back = bond_yield(*settle, *maturity, coupon, *price, 100.0, f, basis);
    if (!back || !close(*back, yld, 1e-8)) {
        return std::format("yield {} for {}", back.value_or(-9.0), yld);
    }
    const double h = 1e-5;
    const double slope = (closed(yld + h) - closed(yld - h)) / (2.0 * h);
    const double bend = (closed(yld + h) - 2.0 * closed(yld) + closed(yld - h)) / (h * h);
    const auto modified = bond_mduration(*settle, *maturity, coupon, yld, f, basis);
    const auto macaulay = bond_duration(*settle, *maturity, coupon, yld, f, basis);
    const auto convex = bond_convexity(*settle, *maturity, coupon, yld, f, basis);
    if (!modified || !macaulay || !close(*modified, -slope / *price, 1e-6) ||
        !close(*macaulay, *modified * (1.0 + step), 1e-12)) {
        return "duration";
    }
    if (!convex || !close(*convex, bend / *price, 1e-4)) {
        return std::format("convexity {} against {}", convex.value_or(-9.0), bend / *price);
    }
    const auto count = coupon_num(*settle, *maturity, f);
    return count && static_cast<double>(*count) == n ? fuzz::pass()
                                                     : fuzz::Verdict{"coupon_num"};
}

auto discounts(std::int64_t days, std::int64_t d, std::int64_t basis) -> fuzz::Verdict {
    const Date s = day(45000);
    const Date m = day(45000 + days);
    const double discount = static_cast<double>(d) / 1000.0;
    const DayCount b = basis_of(basis);
    const auto price = price_disc(s, m, discount, 100.0, b);
    const auto yf = year_fraction(s, m, b);
    if (!price || !yf) {
        return "price_disc";
    }
    if (yf->is_zero() || !(*price > 0.0)) {
        return fuzz::skip();
    }
    const auto same = disc(s, m, *price, 100.0, b);
    const auto yld = yield_disc(s, m, *price, 100.0, b);
    const auto in = intrate(s, m, *price, 100.0, b);
    const auto out = received(s, m, *price, discount, b);
    if (!same || !close(*same, discount, 1e-10) || !yld || !in || !close(*yld, *in, 1e-10) ||
        !out || !close(*out, 100.0, 1e-10)) {
        return "the discount figures disagree";
    }
    if (days > 366 || days == 0) {
        return fuzz::pass();
    }
    const auto bill = tbill_price(s, m, discount);
    if (!bill) {
        return "tbill_price";
    }
    const auto y = tbill_yield(s, m, *bill);
    const auto eq = tbill_eq(s, m, discount);
    const double t = static_cast<double>(days);
    return y && eq && close(*y, (100.0 - *bill) / *bill * 360.0 / t, 1e-12) &&
                   close(*eq, 365.0 * discount / (360.0 - discount * t), 1e-12)
               ? fuzz::pass()
               : fuzz::Verdict{"bills"};
}

auto swaps(const Doubles& forwards, std::int64_t fixed) -> fuzz::Verdict {
    const std::size_t n = forwards.size();
    Doubles accrual(n, 0.5);
    Doubles factor;
    double d = 1.0;
    for (const double f : forwards) {
        d /= 1.0 + 0.5 * f;
        factor.push_back(d);
    }
    const auto par = swap_par_rate(accrual, factor, forwards);
    if (!par) {
        return "swap_par_rate";
    }
    const auto zero = interest_rate_swap_value(1.0e6, *par, accrual, factor, forwards);
    const auto other = interest_rate_swap_value(1.0e6, static_cast<double>(fixed) / 100.0,
                                                accrual, factor, forwards);
    double want = 0.0;
    // With consistent forwards the floating leg is worth 1 - last discount factor.
    double annuity = 0.0;
    for (const double x : factor) {
        annuity += 0.5 * x;
    }
    want = 1.0e6 * (1.0 - factor.back() - static_cast<double>(fixed) / 100.0 * annuity);
    return zero && std::abs(*zero) < 1e-6 && other && std::abs(*other - want) < 1e-6
               ? fuzz::pass()
               : fuzz::Verdict{"swap value"};
}

}  // namespace

auto main() -> int {
    constexpr auto most = std::numeric_limits<std::int64_t>::max();
    constexpr auto least = std::numeric_limits<std::int64_t>::min();
    const auto periods = fuzz::one_of(std::vector<std::int64_t>{
        least, -3, 0, 1, 2, 5, 12, 360, 100'000, 100'001, most});
    const auto serials = fuzz::one_of(std::vector<std::int64_t>{
        least, -700'000, -693'594, 0, 1, 45'000, 45'090, 45'400, 46'000, 60'000, 2'958'465,
        2'958'466, most});
    const auto frequencies = fuzz::one_of(std::vector<std::int64_t>{-1, 0, 1, 2, 3, 4});
    const auto bases = fuzz::integers(0, 4);
    const auto timings = fuzz::integers(0, 1);
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const auto reals = fuzz::one_of(std::vector<double>{
        -inf, inf, nan, -1e300, 1e300, -2.0, -1.0, -0.5, 0.0, 1e-300, 0.01, 0.05, 0.1, 0.5,
        1.0, 2.0, 100.0, 1000.0});
    const auto rationals = fuzz::mapped(fuzz::integers(-60, 60), [](std::int64_t x) {
        return x % 7 == 0 ? x / 7 : x;
    });
    const auto tenths = fuzz::integers(-40, 40);
    const auto flows = fuzz::vectors_of(fuzz::integers(-50, 50), 0, 8);
    const auto values = fuzz::vectors_of(reals, 0, 5);
    const auto days = fuzz::vectors_of(serials, 0, 5);

    const auto three = [](auto f) {
        return [f](std::int64_t r, std::int64_t n, std::int64_t a, std::int64_t b,
                   std::int64_t t) {
            return text(f(ratio(r, 40), n, q(a), q(b), timing_of(t)));
        };
    };
    const auto serial_pair = [](auto f) {
        return [f](std::int64_t s, std::int64_t m, double x, double y, std::int64_t basis) {
            return f(day(s), day(m), x, y, basis_of(basis));
        };
    };

    return fuzz::Suite("fuzz: nimblecas.finance", 300)
        .function("year_fraction",
                  [](std::int64_t a, std::int64_t b, std::int64_t basis) {
                      return text(year_fraction(day(a), day(b), basis_of(basis)));
                  },
                  serials, serials, bases)
        .function("fv", three([](auto&&... x) { return fv(x...); }), tenths, periods, rationals,
                  rationals, timings)
        .function("pv", three([](auto&&... x) { return pv(x...); }), tenths, periods, rationals,
                  rationals, timings)
        .function("pmt", three([](auto&&... x) { return pmt(x...); }), tenths, periods,
                  rationals, rationals, timings)
        .function("ipmt",
                  [](std::int64_t r, std::int64_t p, std::int64_t n, std::int64_t v,
                     std::int64_t t) {
                      return text(ipmt(ratio(r, 40), p, n, q(v), q(0), timing_of(t)));
                  },
                  tenths, periods, periods, rationals, timings)
        .function("ppmt",
                  [](std::int64_t r, std::int64_t p, std::int64_t n, std::int64_t v,
                     std::int64_t t) {
                      return text(ppmt(ratio(r, 40), p, n, q(v), q(0), timing_of(t)));
                  },
                  tenths, periods, periods, rationals, timings)
        .function("cumipmt",
                  [](std::int64_t r, std::int64_t n, std::int64_t v, std::int64_t a,
                     std::int64_t b) {
                      return text(cumipmt(ratio(r, 40), n, q(v), a, b));
                  },
                  tenths, periods, rationals, periods, periods)
        .function("cumprinc",
                  [](std::int64_t r, std::int64_t n, std::int64_t v, std::int64_t a,
                     std::int64_t b) {
                      return text(cumprinc(ratio(r, 40), n, q(v), a, b));
                  },
                  tenths, periods, rationals, periods, periods)
        .function("npv",
                  [](std::int64_t r, const std::vector<std::int64_t>& v) {
                      return text(npv(ratio(r, 20), exacts(v)));
                  },
                  tenths, flows)
        .function("fvschedule",
                  [](std::int64_t p, const std::vector<std::int64_t>& v) {
                      return text(fvschedule(q(p), exacts(v)));
                  },
                  rationals, flows)
        .function("nper",
                  [](double a, double b, double c, double d, std::int64_t t) {
                      return nper(a, b, c, d, timing_of(t));
                  },
                  reals, reals, reals, reals, timings)
        .function("rate",
                  [](std::int64_t n, double b, double c, double d, double guess) {
                      return rate(n, b, c, d, PaymentTiming::end, guess);
                  },
                  periods, reals, reals, reals, reals)
        .function("irr", [](const Doubles& v, double g) { return irr(v, g); }, values, reals)
        .function("xnpv",
                  [](double r, const Doubles& v, const std::vector<std::int64_t>& d) {
                      return xnpv(r, v, dates_of(d));
                  },
                  reals, values, days)
        .function("xirr",
                  [](const Doubles& v, std::int64_t from, std::int64_t extra, double g) {
                      std::vector<Date> d;
                      for (std::size_t i = 0; i < v.size() + static_cast<std::size_t>(extra); ++i) {
                          d.push_back(day(from));
                          from = from < 2'900'000 ? from + 90 : from;
                      }
                      return xirr(v, d, g);
                  },
                  fuzz::vectors_of(fuzz::one_of(std::vector<double>{-100.0, -1.0, 1.0, 60.0,
                                                                    200.0, 0.0}),
                                   1, 5),
                  serials, timings,
                  fuzz::one_of(std::vector<double>{0.1, -2.0, 0.0,
                                                   std::numeric_limits<double>::quiet_NaN()}))
        .function("mirr",
                  [](const Doubles& v, double a, double b) { return mirr(v, a, b); }, values,
                  reals, reals)
        .function("effect",
                  [](std::int64_t r, std::int64_t n) { return text(effect(ratio(r, 40), n)); },
                  tenths, periods)
        .function("nominal", [](double r, std::int64_t n) { return nominal(r, n); }, reals,
                  periods)
        .function("rri", [](double a, double b, double c) { return rri(a, b, c); }, reals,
                  reals, reals)
        .function("pduration",
                  [](double a, double b, double c) { return pduration(a, b, c); }, reals, reals,
                  reals)
        .function("sln",
                  [](std::int64_t a, std::int64_t b, std::int64_t life) {
                      return text(sln(q(a), q(b), life));
                  },
                  rationals, rationals, periods)
        .function("syd",
                  [](std::int64_t a, std::int64_t b, std::int64_t life, std::int64_t per) {
                      return text(syd(q(a), q(b), life, per));
                  },
                  rationals, rationals, periods, periods)
        .function("ddb",
                  [](std::int64_t a, std::int64_t b, std::int64_t life, std::int64_t per,
                     std::int64_t f) { return text(ddb(q(a), q(b), life, per, ratio(f, 4))); },
                  rationals, rationals, periods, periods, tenths)
        .function("vdb",
                  [](std::int64_t a, std::int64_t life, std::int64_t from, std::int64_t to,
                     std::int64_t f) {
                      return text(vdb(q(a), q(1), life, from, to, ratio(f, 4)));
                  },
                  rationals, periods, periods, periods, tenths)
        .function("db",
                  [](double a, double b, std::int64_t life, std::int64_t p, std::int64_t m) {
                      return db(a, b, life, p, m);
                  },
                  reals, reals, periods, periods, fuzz::integers(0, 13))
        .function("dollarde",
                  [](std::int64_t a, std::int64_t f) { return text(dollarde(ratio(a, 100), f)); },
                  rationals, periods)
        .function("dollarfr",
                  [](std::int64_t a, std::int64_t f) { return text(dollarfr(ratio(a, 100), f)); },
                  rationals, periods)
        .function("bond_price",
                  [](std::int64_t s, std::int64_t m, double c, double y, std::int64_t f) {
                      return bond_price(day(s), day(m), c, y, 100.0, static_cast<int>(f),
                                        DayCount::actual_365);
                  },
                  serials, serials, reals, reals, frequencies)
        .function("bond_yield",
                  [](std::int64_t s, std::int64_t m, double c, double p, std::int64_t f) {
                      return bond_yield(day(s), day(m), c, p, 100.0, static_cast<int>(f),
                                        DayCount::thirty_360);
                  },
                  serials, serials, reals, reals, frequencies)
        .function("bond_duration",
                  [](std::int64_t s, std::int64_t m, double c, double y, std::int64_t f) {
                      return bond_duration(day(s), day(m), c, y, static_cast<int>(f),
                                           DayCount::actual_360);
                  },
                  serials, serials, reals, reals, frequencies)
        .function("bond_mduration",
                  [](std::int64_t s, std::int64_t m, double c, double y, std::int64_t f) {
                      return bond_mduration(day(s), day(m), c, y, static_cast<int>(f),
                                            DayCount::actual_actual_isda);
                  },
                  serials, serials, reals, reals, frequencies)
        .function("bond_convexity",
                  [](std::int64_t s, std::int64_t m, double c, double y, std::int64_t f) {
                      return bond_convexity(day(s), day(m), c, y, static_cast<int>(f),
                                            DayCount::thirty_360e);
                  },
                  serials, serials, reals, reals, frequencies)
        .function("disc", serial_pair([](auto s, auto m, double x, double y, DayCount b) {
                      return disc(s, m, x, y, b);
                  }),
                  serials, serials, reals, reals, bases)
        .function("intrate", serial_pair([](auto s, auto m, double x, double y, DayCount b) {
                      return intrate(s, m, x, y, b);
                  }),
                  serials, serials, reals, reals, bases)
        .function("received", serial_pair([](auto s, auto m, double x, double y, DayCount b) {
                      return received(s, m, x, y, b);
                  }),
                  serials, serials, reals, reals, bases)
        .function("price_disc", serial_pair([](auto s, auto m, double x, double y, DayCount b) {
                      return price_disc(s, m, x, y, b);
                  }),
                  serials, serials, reals, reals, bases)
        .function("yield_disc", serial_pair([](auto s, auto m, double x, double y, DayCount b) {
                      return yield_disc(s, m, x, y, b);
                  }),
                  serials, serials, reals, reals, bases)
        .function("tbill_price",
                  [](std::int64_t s, std::int64_t m, double x) {
                      return tbill_price(day(s), day(m), x);
                  },
                  serials, serials, reals)
        .function("tbill_yield",
                  [](std::int64_t s, std::int64_t m, double x) {
                      return tbill_yield(day(s), day(m), x);
                  },
                  serials, serials, reals)
        .function("tbill_eq",
                  [](std::int64_t s, std::int64_t m, double x) {
                      return tbill_eq(day(s), day(m), x);
                  },
                  serials, serials, reals)
        .function("ispmt",
                  [](std::int64_t r, std::int64_t p, std::int64_t n, std::int64_t v) {
                      return text(ispmt(ratio(r, 40), p, n, q(v)));
                  },
                  tenths, periods, periods, rationals)
        .function("growing_annuity_pv",
                  [](std::int64_t r, std::int64_t g, std::int64_t n, std::int64_t p) {
                      return text(growing_annuity_pv(ratio(r, 40), ratio(g, 40), n, q(p)));
                  },
                  tenths, tenths, periods, rationals)
        .function("perpetuity_pv",
                  [](std::int64_t r, std::int64_t p) {
                      return text(perpetuity_pv(ratio(r, 40), q(p)));
                  },
                  tenths, rationals)
        .function("growing_perpetuity_pv",
                  [](std::int64_t r, std::int64_t g, std::int64_t p) {
                      return text(growing_perpetuity_pv(ratio(r, 40), ratio(g, 40), q(p)));
                  },
                  tenths, tenths, rationals)
        .function("coupon_num",
                  [](std::int64_t s, std::int64_t m, std::int64_t f) {
                      return coupon_num(day(s), day(m), static_cast<int>(f));
                  },
                  serials, serials, frequencies)
        .function("accrued_interest",
                  [](std::int64_t s, std::int64_t m, double c, std::int64_t f) {
                      return accrued_interest(day(s), day(m), c, static_cast<int>(f),
                                              DayCount::actual_360);
                  },
                  serials, serials, reals, frequencies)
        .function("interest_rate_swap_value",
                  [](double n, double r, const Doubles& a, const Doubles& b) {
                      return interest_rate_swap_value(n, r, a, a, b);
                  },
                  reals, reals, values, values)
        .function("swap_par_rate",
                  [](const Doubles& a, const Doubles& b) { return swap_par_rate(a, a, b); },
                  values, values)
        .function("currency_swap_value",
                  [](double a, double b, double c) { return currency_swap_value(a, b, c); },
                  reals, reals, reals)
        .function("Date::of",
                  [](std::int64_t y, std::int64_t m, std::int64_t d) {
                      return Date::of(static_cast<int>(y), static_cast<int>(m),
                                      static_cast<int>(d))
                          .transform([](const Date& x) { return x.serial; });
                  },
                  fuzz::integers(-2, 10'001), fuzz::integers(-1, 13), fuzz::integers(-1, 32))
        .function("Date::ymd", [](std::int64_t s) { return day(s).ymd(); }, serials)
        .law("Date::on_calendar",
             [](std::int64_t s) {
                 const auto [y, m, d] = Date{s}.ymd();
                 const bool made = Date::of(y, m, d) == Date{s};  // ymd stops at the ends
                 return Date{s}.on_calendar() == made ? fuzz::pass() : fuzz::Verdict{std::format("the day {}", s)};
             },
             fuzz::integers(-800000, 3100000))
        .function("Date::operator<=>",
                  [](std::int64_t a, std::int64_t b) { return (day(a) <=> day(b)) < 0; }, serials,
                  serials)
        .function("Date::operator==",
                  [](std::int64_t a, std::int64_t b) { return day(a) == day(b); }, serials,
                  serials)
        .function("CashflowSchedule::create",
                  [](std::int64_t) { return CashflowSchedule::create().size(); }, periods)
        .function("CashflowSchedule::at",
                  [](std::int64_t s, std::int64_t a) {
                      CashflowSchedule c = CashflowSchedule::create();
                      return c.at(day(s), q(a)).size();
                  },
                  serials, rationals)
        .function("CashflowSchedule::flow",
                  [](std::int64_t a) {
                      CashflowSchedule c = CashflowSchedule::create();
                      return c.flow(q(a)).size();
                  },
                  rationals)
        .function("CashflowSchedule::size",
                  [](std::int64_t) { return CashflowSchedule::create().size(); }, periods)
        .function("CashflowSchedule::amounts",
                  [](std::int64_t a) {
                      CashflowSchedule c = CashflowSchedule::create();
                      return c.flow(q(a)).amounts().front().to_string();
                  },
                  rationals)
        .function("CashflowSchedule::net_present_value",
                  [](const std::vector<std::int64_t>& v, std::int64_t r) {
                      CashflowSchedule c = CashflowSchedule::create();
                      for (const Q& x : exacts(v)) {
                          std::ignore = c.flow(x);
                      }
                      return text(c.net_present_value(ratio(r, 20)));
                  },
                  flows, tenths)
        .function("CashflowSchedule::internal_rate_of_return",
                  [](const std::vector<std::int64_t>& v, double g) {
                      CashflowSchedule c = CashflowSchedule::create();
                      for (const Q& x : exacts(v)) {
                          std::ignore = c.flow(x);
                      }
                      return c.internal_rate_of_return(g);
                  },
                  flows, reals)
        .function("CashflowSchedule::extended_irr",
                  [](const std::vector<std::int64_t>& v, std::int64_t dated, double g) {
                      CashflowSchedule c = CashflowSchedule::create();
                      std::int64_t s = 45'000;
                      for (const Q& x : exacts(v)) {
                          if (dated == 1) {
                              std::ignore = c.at(day(s += 90), x);
                          } else {
                              std::ignore = c.flow(x);
                          }
                      }
                      return c.extended_irr(g);
                  },
                  flows, timings, reals)
        .function("TvmProblem::create",
                  [](std::int64_t) { return text(TvmProblem::create().solve_fv()); }, periods)
        .function("TvmProblem::rate",
                  [](std::int64_t r) {
                      return text(TvmProblem::create().rate(ratio(r, 40)).nper(3)
                                      .present_value(q(1)).solve_fv());
                  },
                  tenths)
        .function("TvmProblem::nper",
                  [](std::int64_t n) {
                      return text(TvmProblem::create().rate(ratio(1, 40)).nper(n)
                                      .present_value(q(1)).solve_fv());
                  },
                  periods)
        .function("TvmProblem::pmt",
                  [](std::int64_t a) {
                      return text(TvmProblem::create().nper(3).pmt(q(a)).solve_fv());
                  },
                  rationals)
        .function("TvmProblem::present_value",
                  [](std::int64_t a) {
                      return text(TvmProblem::create().nper(3).present_value(q(a)).solve_fv());
                  },
                  rationals)
        .function("TvmProblem::future_value",
                  [](std::int64_t a) {
                      return text(TvmProblem::create().nper(3).future_value(q(a)).solve_pv());
                  },
                  rationals)
        .function("TvmProblem::timing",
                  [](std::int64_t t) {
                      return text(TvmProblem::create().rate(ratio(1, 4)).nper(2).pmt(q(1))
                                      .timing(timing_of(t)).solve_fv());
                  },
                  timings)
        .function("TvmProblem::solve_fv",
                  [](std::int64_t n) { return text(TvmProblem::create().nper(n).solve_fv()); },
                  periods)
        .function("TvmProblem::solve_pv",
                  [](std::int64_t n) { return text(TvmProblem::create().nper(n).solve_pv()); },
                  periods)
        .function("TvmProblem::solve_pmt",
                  [](std::int64_t n) {
                      return text(TvmProblem::create().nper(n).present_value(q(5)).solve_pmt());
                  },
                  periods)
        .function("to_money",
                  [](std::int64_t a, std::int64_t scale) {
                      return to_money(TvmProblem::create().nper(2).present_value(ratio(a, 3)).solve_fv(), static_cast<std::int32_t>(scale), Rounding::half_up)
                          .transform([](const BigDecimal& d) { return d.to_string(); });
                  },
                  rationals, fuzz::integers(-3, 8))
        .function("to_money of a present value",
                  [](std::int64_t a, std::int64_t scale) {
                      return to_money(TvmProblem::create().nper(2).future_value(ratio(a, 3)).solve_pv(), static_cast<std::int32_t>(scale), Rounding::half_up)
                          .transform([](const BigDecimal& d) { return d.to_string(); });
                  },
                  rationals, fuzz::integers(-3, 8))
        .function("to_money of a payment",
                  [](std::int64_t a, std::int64_t n) {
                      return to_money(TvmProblem::create().nper(n).present_value(ratio(a, 3)).solve_pmt(), 2, Rounding::half_up)
                          .transform([](const BigDecimal& d) { return d.to_string(); });
                  },
                  rationals, periods)
        .law("tvm", tvm, tenths, fuzz::integers(0, 24), rationals, rationals, timings)
        .law("amortisation", amortisation, tenths, fuzz::integers(1, 18), rationals,
             fuzz::integers(0, 40), fuzz::integers(0, 40), timings)
        .law("present_values", present_values, flows, fuzz::integers(-19, 40))
        .law("growing", growing, fuzz::integers(-19, 20), fuzz::integers(-20, 20),
             fuzz::integers(0, 20), rationals)
        .law("depreciation", depreciation, fuzz::integers(0, 1000), fuzz::integers(0, 100),
             fuzz::integers(1, 15), fuzz::integers(0, 40), fuzz::integers(0, 40),
             fuzz::integers(0, 6))
        .law("actual_actual", actual_actual, fuzz::integers(-600'000, 2'900'000),
             fuzz::integers(0, 1500), fuzz::integers(0, 1500), fuzz::integers(1, 9998),
             fuzz::integers(1, 12))
        .function("actual_actual_icma",
                  [](std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d,
                     std::int64_t f) {
                      return text(actual_actual_icma(day(a), day(b), day(c), day(d), f));
                  },
                  serials, serials, serials, serials, frequencies)
        .law("calendar", calendar, fuzz::integers(-693'000, 2'958'000),
             fuzz::integers(-693'000, 2'958'000))
        .law("solved_rates", solved_rates, fuzz::integers(1, 100000),
             fuzz::vectors_of(fuzz::integers(0, 100000), 1, 10), fuzz::integers(1, 400))
        .law("closed_solutions", closed_solutions, fuzz::integers(1, 200), fuzz::integers(1, 60),
             fuzz::integers(1, 100000), timings)
        .law("bonds", bonds, fuzz::integers(1, 30), fuzz::integers(0, 15), fuzz::integers(1, 20),
             fuzz::integers(0, 2))
        .law("discounts", discounts, fuzz::integers(0, 900), fuzz::integers(0, 300), bases)
        .law("swaps", swaps,
             fuzz::vectors_of(fuzz::one_of(Doubles{0.0, 0.01, 0.02, 0.05, 0.1}), 1, 8),
             fuzz::integers(-5, 10))
        .run();
}
