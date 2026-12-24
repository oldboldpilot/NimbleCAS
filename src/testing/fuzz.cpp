// NimbleCAS internal fuzz tester -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz;

import std;
import nimblecas.core;
import nimblecas.testing;

namespace nimblecas::fuzz {
namespace {

constexpr std::uint64_t kDefaultSeed = 20261222;

// Simpler reals first: 0, small integers, then the value with ever fewer digits. A candidate is
// offered only when it is strictly simpler, so shrinking terminates.
[[nodiscard]] auto simpler_reals(double v) -> std::vector<double> {
    // Fewer characters to print is simpler; ties go to the smaller magnitude.
    const auto cost = [](double x) {
        return std::pair{std::format("{}", x).size(), std::isfinite(x) ? std::abs(x) : 1e308};
    };
    std::vector<double> out;
    const auto offer = [&](double x) {
        if (cost(x) < cost(v)) {
            out.push_back(x);
        }
    };
    if (!std::isfinite(v)) {
        return out;
    }
    for (const double x : {0.0, 1.0, -1.0, 2.0, 0.5}) {
        offer(x);
    }
    offer(std::trunc(v));
    offer(std::trunc(v / 2.0));
    offer(std::trunc(v) - std::copysign(1.0, v));
    if (v != 0.0) {
        for (const int digits : {1, 2, 3, 5, 8, 12}) {
            const double unit = std::pow(10.0, std::floor(std::log10(std::abs(v))) + 1.0 - digits);
            if (std::isnormal(unit)) {
                // Rounded up, the largest numbers leave the range: then there is nothing to offer.
                const std::string text = std::format("{:.{}g}", v, digits);
                double rounded = 0.0;
                if (parse_number(text, rounded).ec == std::errc{}) {
                    offer(rounded);
                }
            }
        }
    }
    return out;
}

// The MSVC library marks std::getenv deprecated in favour of a function no other platform has.
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
[[nodiscard]] auto environment_text(const std::string& name) -> std::string {
    return std::getenv(name.c_str()) ? std::string{std::getenv(name.c_str())} : std::string{};
}
#pragma clang diagnostic pop

// A decimal number, or nothing when the variable is unset, malformed or too large.
[[nodiscard]] auto environment(const std::string& name) -> std::optional<std::uint64_t> {
    const std::string text = environment_text(name);
    if (text.empty() || text.size() > 19 ||
        !std::ranges::all_of(text, [](char c) { return c >= '0' && c <= '9'; })) {
        return std::nullopt;
    }
    return std::stoull(text);
}

[[nodiscard]] auto within(double difference, double magnitude, double tolerance, double scale)
    -> bool {
    return difference <= tolerance * (scale > 0.0 ? scale : magnitude);
}

}  // namespace

auto Source::below(std::uint64_t bound) -> std::uint64_t {
    // The bias of the remainder is below 2^-40 for the bounds used here.
    return bits() % bound;
}
auto Source::unit() -> double { return std::ldexp(static_cast<double>(bits() >> 11U), -53); }
auto Source::chance(double probability) -> bool { return unit() < probability; }

auto finite(double v) -> bool { return std::isfinite(v); }

auto reals(double lo, double hi) -> Domain<double> {
    const auto inside = [lo, hi](double v) { return std::clamp(v, lo, hi); };
    return {.draw =
                [=](Source& s) {
                    const double generic = lo + (hi - lo) * s.unit();
                    const double whole = std::nearbyint(generic);
                    switch (s.below(10)) {
                        case 0:
                        case 1:
                            return inside(whole);
                        case 2:
                            return inside(whole + 0.5);
                        case 3: {
                            const double offset = std::pow(10.0, -14.0 + 12.0 * s.unit());
                            return inside(whole + (s.chance(0.5) ? offset : -offset));
                        }
                        case 4:
                            return s.chance(0.5) ? lo : hi;
                        case 5: {
                            // Close to 0 when 0 is in range, else close to the lower end.
                            const double offset = std::pow(10.0, -12.0 + 11.0 * s.unit());
                            const double base = lo <= 0.0 && hi >= 0.0 ? 0.0 : lo;
                            return inside(base + (s.chance(0.5) ? offset : -offset));
                        }
                        default:
                            return generic;
                    }
                },
            .simpler =
                [=](const double& v) {
                    auto out = simpler_reals(v);
                    std::erase_if(out, [=](double x) { return x < lo || x > hi; });
                    return out;
                }};
}

auto magnitudes(double lo, double hi, bool signed_values) -> Domain<double> {
    return {.draw =
                [=](Source& s) {
                    double v = std::pow(10.0, lo + (hi - lo) * s.unit());
                    if (s.chance(0.2) && v >= 1.0) {
                        v = std::nearbyint(v);
                    }
                    return signed_values && s.chance(0.5) ? -v : v;
                },
            .simpler =
                [=](const double& v) {
                    auto out = simpler_reals(v);
                    std::erase_if(out, [=](double x) {
                        return x == 0.0 || (x < 0.0 && !signed_values) ||
                               std::abs(x) < std::pow(10.0, lo) ||
                               std::abs(x) > std::pow(10.0, hi);
                    });
                    return out;
                }};
}

auto any_real() -> Domain<double> {
    using Limits = std::numeric_limits<double>;
    const auto special = one_of(std::vector<double>{
        0.0, -0.0, 1.0, -1.0, Limits::quiet_NaN(), Limits::infinity(), -Limits::infinity(),
        Limits::denorm_min(), -Limits::denorm_min(), Limits::min(), Limits::max(),
        Limits::lowest(), Limits::epsilon()});
    // Wide moderate values are the ones that turn a degree or an order into a long loop.
    auto ordinary = mixed(mixed(reals(-30.0, 30.0), magnitudes(-6.0, 12.0, true), 0.25),
                          magnitudes(-300.0, 300.0, true), 0.2);
    auto out = mixed(std::move(ordinary), special, 0.15);
    out.simpler = simpler_reals;
    return out;
}

auto integers(std::int64_t lo, std::int64_t hi) -> Domain<std::int64_t> {
    return {.draw =
                [=](Source& s) {
                    if (s.chance(0.1)) {
                        return s.chance(0.5) ? lo : hi;
                    }
                    const auto width = static_cast<std::uint64_t>(hi) - static_cast<std::uint64_t>(lo);
                    const std::uint64_t step =
                        width == std::numeric_limits<std::uint64_t>::max() ? s.bits()
                                                                           : s.below(width + 1);
                    return static_cast<std::int64_t>(static_cast<std::uint64_t>(lo) + step);
                },
            .simpler =
                [=](const std::int64_t& v) {
                    std::vector<std::int64_t> out;
                    const auto closer = [](std::int64_t x, std::int64_t y) {
                        // |x| < |y|, or the positive one of a pair; safe for the minimum.
                        const auto size = [](std::int64_t k) {
                            return k < 0 ? 0 - static_cast<std::uint64_t>(k)
                                         : static_cast<std::uint64_t>(k);
                        };
                        return size(x) < size(y) || (size(x) == size(y) && x > y);
                    };
                    for (const std::int64_t x :
                         {std::int64_t{0}, std::int64_t{1}, v / 2, v > 0 ? v - 1 : v + 1}) {
                        if (x >= lo && x <= hi && closer(x, v)) {
                            out.push_back(x);
                        }
                    }
                    return out;
                }};
}

auto any_string(std::size_t max_length) -> Domain<std::string> {
    return {.draw =
                [=](Source& s) {
                    // Mostly the characters a parser reacts to, sometimes arbitrary bytes.
                    constexpr std::string_view kSyntax = "()[]{}+-*/^_=.,;:'\"\\ 0123456789exyzE";
                    std::string text(s.below(max_length + 1), ' ');
                    std::ranges::generate(text, [&] {
                        return s.chance(0.9) ? kSyntax.at(s.below(kSyntax.size()))
                                             : static_cast<char>(s.below(256));
                    });
                    return text;
                },
            .simpler =
                [](const std::string& v) {
                    std::vector<std::string> out;
                    if (!v.empty()) {
                        out.push_back(v.substr(0, v.size() / 2));
                        out.push_back(v.substr(v.size() / 2));
                        for (std::size_t i = 0; i < v.size(); ++i) {
                            out.push_back(v);
                            out.back().erase(i, 1);
                        }
                        // The halves of a one-character string include the string itself.
                        std::erase(out, v);
                    }
                    return out;
                }};
}

auto complex_of(Domain<double> re, Domain<double> im) -> Domain<std::complex<double>> {
    return {.draw =
                [=](Source& s) {
                    const double x = re.draw(s);
                    const double y = im.draw(s);
                    return std::complex<double>{x, y};
                },
            .simpler =
                [=](const std::complex<double>& z) {
                    std::vector<std::complex<double>> out;
                    for (const double x : re.simpler(z.real())) {
                        out.emplace_back(x, z.imag());
                    }
                    for (const double y : im.simpler(z.imag())) {
                        out.emplace_back(z.real(), y);
                    }
                    return out;
                }};
}

auto show_real(double v) -> std::string {
    if (std::isnan(v)) {
        return "std::numeric_limits<double>::quiet_NaN()";
    }
    if (std::isinf(v)) {
        return v > 0.0 ? "std::numeric_limits<double>::infinity()"
                       : "-std::numeric_limits<double>::infinity()";
    }
    // The shortest text that reads back as the same double, as a floating literal.
    const std::string text = std::format("{}", v);
    return text.find_first_of(".e") == std::string::npos ? text + ".0" : text;
}

auto show_string(std::string_view v) -> std::string {
    std::string out = "\"";
    for (const char c : v) {
        if (c == '"' || c == '\\') {
            out += '\\';
            out += c;
        } else if (c >= ' ' && c <= '~') {
            out += c;
        } else {
            out += std::format("\\{:03o}", static_cast<unsigned char>(c));
        }
    }
    return out + '"';
}

// One case may run this long. With the checked standard library of Visual C++ (_DEBUG) code is
// several times slower, and the tests run side by side.
#ifdef _DEBUG
constexpr std::chrono::seconds kTimeLimit{60};
#else
constexpr std::chrono::seconds kTimeLimit{20};
#endif

auto Settings::from_environment(std::size_t default_iterations) -> Settings {
    return {.seed = environment("NIMBLECAS_FUZZ_SEED").value_or(kDefaultSeed),
            .iterations = static_cast<std::size_t>(
                environment("NIMBLECAS_FUZZ_ITERATIONS").value_or(default_iterations)),
            .trace = environment("NIMBLECAS_FUZZ_TRACE").value_or(0) != 0,
            .counts = environment("NIMBLECAS_FUZZ_COUNTS").value_or(0) != 0,
            .only = environment_text("NIMBLECAS_FUZZ_ONLY"),
            .time_limit = kTimeLimit};
}

Watchdog::Watchdog(std::chrono::seconds limit)
    : limit_(limit), started_(std::chrono::steady_clock::now()),
      thread_([this](const std::stop_token& stop) {
          std::unique_lock lock(mutex_);
          while (!stop.stop_requested()) {
              wake_.wait_for(lock, stop, std::chrono::milliseconds{250}, [] { return false; });
              if (!call_.empty() && std::chrono::steady_clock::now() - started_ > limit_) {
                  std::println(std::cout, "\n[HANG] {}: still running after {}", call_, limit_);
                  std::cout.flush();
                  std::_Exit(1);
              }
          }
      }) {}

auto Watchdog::watch(std::string call) -> void {
    const std::scoped_lock lock(mutex_);
    call_ = std::move(call);
    started_ = std::chrono::steady_clock::now();
}

Suite::Suite(std::string name, std::size_t default_iterations)
    : name_(std::move(name)), settings_(Settings::from_environment(default_iterations)) {}

auto Suite::run() const -> int {
    testing::TestSuite suite(name_);
    for (const auto& [name, test] : cases_) {
        suite.test(name, [&test](testing::TestContext& t) { test([&t](bool good, std::string_view what) { t.expect(good, what); }); });
    }
    return suite.run();
}

auto Suite::failures() const -> std::vector<std::string> {
    std::vector<std::string> out;
    for (const auto& [name, test] : cases_) {
        testing::TestContext context;
        test([&context](bool good, std::string_view what) { context.expect(good, what); });
        out.append_range(context.failures());
    }
    return out;
}

auto Suite::excluded(std::string_view /*name*/, std::string_view /*reason*/) -> Suite& {
    return *this;
}

auto Suite::case_seed(std::string_view name) const -> std::uint64_t {
    // FNV-1a of the name, mixed with the run's seed.
    std::uint64_t hash = 14695981039346656037ULL ^ settings_.seed;
    for (const char c : name) {
        hash = (hash ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
    }
    return hash;
}

auto agree(const Result<double>& a, const Result<double>& b, double tolerance, double scale)
    -> Verdict {
    if (!a || !b) {
        return skip();
    }
    const double size = std::max(std::abs(*a), std::abs(*b));
    return within(std::abs(*a - *b), size, tolerance, scale)
               ? pass()
               : Verdict{std::format("{:.17g} and {:.17g} disagree", *a, *b)};
}

auto agree_complex(const Result<std::complex<double>>& a, const Result<std::complex<double>>& b,
           double tolerance, double scale) -> Verdict {
    if (!a || !b) {
        return skip();
    }
    const double size = std::max(std::abs(*a), std::abs(*b));
    return within(std::abs(*a - *b), size, tolerance, scale)
               ? pass()
               : Verdict{std::format("{} and {} disagree", show(*a), show(*b))};
}

}  // namespace nimblecas::fuzz
