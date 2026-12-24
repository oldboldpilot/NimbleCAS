// The gcd of polynomials in several variables by sparse interpolation modulo primes.
// @author Olumuyiwa Oluwasanmi
//
// R. Zippel, Probabilistic algorithms for sparse polynomials, EUROSAM 1979. The gcd is found with one variable left and numbers for
// the others. The variables come back one after the other: at each new value of a variable the monomials are known from the last step,
// so that as many images as there are monomials suffice. The integers come from several primes. Chance decides only how long
// it takes: a result has divided both polynomials.

module nimblecas.mvpoly;

import nimblecas.railway;

namespace nimblecas {
namespace {

using Word = std::uint64_t;
using Powers = std::vector<std::uint32_t>;  // of the variables, the main one first
using Dense = std::vector<Word>;            // in the main variable, low degree first

constexpr std::size_t kMaxPrimes = 60;
constexpr int kTrials = 3;                   // of random numbers for one prime
constexpr std::size_t kMaxMonomials = 5000;  // of the gcd

// Arithmetic modulo a prime below 2^31.
struct Field {
    Word p = 2;

    [[nodiscard]] auto add(Word a, Word b) const -> Word { return (a + b) % p; }
    [[nodiscard]] auto subtract(Word a, Word b) const -> Word { return (a + p - b) % p; }
    [[nodiscard]] auto multiply(Word a, Word b) const -> Word { return a * b % p; }
    [[nodiscard]] auto power(Word a, Word n) const -> Word {
        Word out = 1;
        for (; n > 0; n /= 2) {
            out = n % 2 == 1 ? multiply(out, a) : out;
            a = multiply(a, a);
        }
        return out;
    }
    [[nodiscard]] auto inverse(Word a) const -> Word { return power(a, p - 2); }
    [[nodiscard]] auto of(const BigInt& n) const -> Word {
        const auto rest = n.divmod(BigInt::from_u64(p)).transform([](const auto& qr) { return qr.second.to_i64().value_or(0); }).value_or(0);
        return rest < 0 ? p - static_cast<Word>(-rest) : static_cast<Word>(rest);
    }
};

auto is_prime(Word n) -> bool {
    for (Word d = 3; d * d <= n; d += 2) {
        if (n % d == 0) {
            return false;
        }
    }
    return n % 2 == 1;
}

// Numbers from 1 to p - 1, the same ones in every run.
class Numbers {
public:
    [[nodiscard]] auto next(const Field& field) -> Word {
        state_ += 0x9E3779B97F4A7C15;
        Word z = state_;
        z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9;
        z = (z ^ (z >> 27U)) * 0x94D049BB133111EB;
        return (z ^ (z >> 31U)) % (field.p - 1) + 1;
    }

private:
    Word state_ = 0;
};

struct Term {
    Powers powers;
    Word c = 0;
};
// A polynomial with whole coefficients, and the same modulo the prime in use.
struct Input {
    std::vector<Powers> powers;
    std::vector<BigInt> numbers;
    std::vector<Word> c;

    [[nodiscard]] auto degree(std::size_t i) const -> std::uint32_t {
        return std::ranges::fold_left(powers, 0U, [&](std::uint32_t m, const Powers& e) { return std::max(m, e.at(i)); });
    }
    auto take_modulo(const Field& field) -> void {
        c = numbers | std::views::transform([&](const BigInt& n) { return field.of(n); }) | std::ranges::to<std::vector>();
    }
};

auto trim(Dense& f) -> void {
    while (!f.empty() && f.back() == 0) {
        f.pop_back();
    }
}
// The monic gcd; empty for two polynomials that are 0.
auto gcd_of_dense(const Field& field, Dense f, Dense g) -> Dense {
    trim(f);
    trim(g);
    while (!g.empty()) {
        const Word unit = field.inverse(g.back());
        while (f.size() >= g.size()) {
            const Word q = field.multiply(f.back(), unit);
            for (auto&& [a, b] : std::views::zip(f | std::views::drop(f.size() - g.size()), g)) {
                a = field.subtract(a, field.multiply(q, b));
            }
            trim(f);
            if (f.empty()) {
                break;
            }
        }
        std::swap(f, g);
    }
    if (!f.empty()) {
        const Word unit = field.inverse(f.back());
        std::ranges::transform(f, f.begin(), [&](Word c) { return field.multiply(c, unit); });
    }
    return f;
}

// The values of the monomials of a polynomial at the points (start_i ratio_i^s) for s = 0, 1, ...
class Sequence {
public:
    // The monomials are taken without the variable `main`, which stays.
    Sequence(const Field& field, const Input& f, std::span<const Word> start, std::span<const Word> ratio, std::size_t main) : field_(field), size_(f.degree(main) + 1) {
        const auto at = [&](const Powers& e, std::span<const Word> point) {
            Word out = 1;
            std::size_t i = 0;
            for (const auto& [k, x] : std::views::zip(e, point)) {
                out = i++ == main ? out : field.multiply(out, field.power(x, k));
            }
            return out;
        };
        for (const auto& [e, c] : std::views::zip(f.powers, f.c)) {
            terms_.push_back({e.at(main), field.multiply(c, at(e, start)), at(e, ratio)});
        }
    }
    [[nodiscard]] auto next() -> Dense {
        Dense out(size_);
        for (Moving& t : terms_) {
            Word& to = out.at(t.power);
            to = field_.add(to, t.value);
            t.value = field_.multiply(t.value, t.ratio);
        }
        return out;
    }

private:
    struct Moving {
        std::uint32_t power;
        Word value;
        Word ratio;
    };
    Field field_;
    std::size_t size_;
    std::vector<Moving> terms_;
};

// The c_k with sum c_k node_k^s = value_s for s = 0, ..., n - 1 and n different nodes.
auto vandermonde(const Field& field, std::span<const Word> nodes, std::span<const Word> values) -> Dense {
    Dense master{1};  // prod (z - node_k), low degree first
    for (const Word x : nodes) {
        master.insert(master.begin(), 0);
        for (auto&& [to, from] : std::views::zip(master, master | std::views::drop(1))) {
            to = field.subtract(to, field.multiply(x, from));
        }
    }
    Dense out;
    for (const Word x : nodes) {
        // The quotient by z - x, from the highest coefficient down, with its value at x and its product with the values.
        Word q = 0;
        Word at = 0;
        Word sum = 0;
        for (const auto& [m, y] : std::views::zip(master | std::views::drop(1) | std::views::reverse, values | std::views::reverse)) {
            q = field.add(m, field.multiply(x, q));
            at = field.add(q, field.multiply(x, at));
            sum = field.add(sum, field.multiply(q, y));
        }
        out.push_back(field.multiply(sum, field.inverse(at)));
    }
    return out;
}
// The coefficients of the polynomial of degree below n with n values at different points.
auto interpolated(const Field& field, std::span<const Word> points, std::span<const Word> values) -> Dense {
    Dense out;
    Dense product{1};
    for (const auto& [x, y] : std::views::zip(points, values)) {
        const auto at = [&](const Dense& f) { return std::ranges::fold_left(f | std::views::reverse, Word{0}, [&](Word sum, Word c) { return field.add(field.multiply(sum, x), c); }); };
        const Word step = field.multiply(field.subtract(y, at(out)), field.inverse(at(product)));
        out.resize(product.size());
        for (auto&& [to, c] : std::views::zip(out, product)) {
            to = field.add(to, field.multiply(step, c));
        }
        product.insert(product.begin(), 0);
        for (auto&& [to, from] : std::views::zip(product, product | std::views::drop(1))) {
            to = field.subtract(to, field.multiply(x, from));
        }
    }
    return out;
}

// gcd(f, g) times gamma over its leading coefficient in the main variable, which divides gamma.
class Lifting {
public:
    Lifting(Input f, Input g, Input gamma) : f_(std::move(f)), g_(std::move(g)), gamma_(std::move(gamma)), count_(f_.powers.front().size()) {}

    enum class Outcome : std::uint8_t { coprime, found, unlucky };

    // Modulo p, with the monomials of the last prime when there are some.
    [[nodiscard]] auto modulo(Word p) -> Outcome {
        const Field field{p};
        for (Input& input : {std::ref(f_), std::ref(g_), std::ref(gamma_)}) {
            input.take_modulo(field);
        }
        if (std::ranges::contains(gamma_.c, Word{0}) || std::ranges::all_of(f_.c, [](Word c) { return c == 0; }) || std::ranges::all_of(g_.c, [](Word c) { return c == 0; })) {
            return Outcome::unlucky;
        }
        if (!terms_.empty()) {
            std::vector<Word> point(count_, 1);
            return solve(field, terms_, point, count_) ? Outcome::found : Outcome::unlucky;
        }
        return from_nothing(field);
    }
    [[nodiscard]] auto terms() const -> const std::vector<Term>& { return terms_; }

private:
    [[nodiscard]] auto random_point(const Field& field) -> std::vector<Word> {
        std::vector<Word> out(count_);
        std::ranges::generate(out, [&] { return numbers_.next(field); });
        return out;
    }
    // The gcd at a point with one variable left.
    [[nodiscard]] auto image(const Field& field, std::span<const Word> point, std::size_t main) const -> Dense {
        const std::vector<Word> still(count_, 1);
        return gcd_of_dense(field, Sequence(field, f_, point, still, main).next(), Sequence(field, g_, point, still, main).next());
    }
    [[nodiscard]] auto from_nothing(const Field& field) -> Outcome {
        const std::vector<Word> point = random_point(field);
        // An image has at least the degree of the gcd, in each variable.
        std::vector<std::size_t> degrees;
        for (std::size_t i = 0; i < count_; ++i) {
            const Dense h = image(field, point, i);
            if (h.empty()) {
                return Outcome::unlucky;
            }
            degrees.push_back(h.size() - 1);
        }
        if (degrees.front() == 0) {
            return Outcome::coprime;
        }
        degree_ = degrees.front();
        const Dense h = image(field, point, 0);
        const std::vector<Word> still(count_, 1);
        const Word scale = value_of_gamma(field, point);
        std::vector<Term> known;
        for (const auto& [j, c] : std::views::enumerate(h)) {
            if (c != 0) {
                Powers e(count_);
                e.front() = static_cast<std::uint32_t>(j);
                known.push_back({std::move(e), field.multiply(c, scale)});
            }
        }
        std::vector<Word> numbers = point;
        for (std::size_t i = 1; i < count_; ++i) {
            if (!bring_back(field, known, numbers, i, degrees.at(i) + gamma_.degree(i))) {
                return Outcome::unlucky;
            }
        }
        terms_ = std::move(known);
        return Outcome::found;
    }
    [[nodiscard]] auto value_of_gamma(const Field& field, std::span<const Word> point) const -> Word {
        const std::vector<Word> still(count_, 1);
        return Sequence(field, gamma_, point, still, 0).next().front();
    }
    // known holds the variables below i; the values at `degree` other numbers for variable i give its powers.
    [[nodiscard]] auto bring_back(const Field& field, std::vector<Term>& known, std::vector<Word>& point, std::size_t i, std::size_t degree) -> bool {
        if (degree == 0) {
            return true;
        }
        const Word old = point.at(i);
        std::vector<Word> at{old};
        std::vector<std::vector<Word>> values = known | std::views::transform([](const Term& t) { return std::vector{t.c}; }) | std::ranges::to<std::vector>();
        while (at.size() <= degree) {
            const Word x = numbers_.next(field);
            if (std::ranges::contains(at, x)) {
                continue;
            }
            point.at(i) = x;
            std::vector<Term> there = known;
            if (!solve(field, there, point, i)) {
                return false;
            }
            at.push_back(x);
            for (auto&& [to, t] : std::views::zip(values, there)) {
                to.push_back(t.c);
            }
        }
        point.at(i) = old;
        std::vector<Term> out;
        for (const auto& [t, v] : std::views::zip(known, values)) {
            for (const auto& [k, c] : std::views::enumerate(interpolated(field, at, v))) {
                if (c != 0) {
                    out.push_back({t.powers, c});
                    out.back().powers.at(i) = static_cast<std::uint32_t>(k);
                }
            }
        }
        known = std::move(out);
        return known.size() <= kMaxMonomials;
    }
    // The coefficients of the monomials in the variables below `below`, where the others have the values in point.
    [[nodiscard]] auto solve(const Field& field, std::vector<Term>& terms, std::vector<Word> point, std::size_t below) -> bool {
        std::vector<Word> ratio(count_, 1);
        for (auto&& [i, r] : std::views::enumerate(ratio)) {
            if (i > 0 && static_cast<std::size_t>(i) < below) {
                r = numbers_.next(field);
                point.at(static_cast<std::size_t>(i)) = numbers_.next(field);
            }
        }
        // The nodes for each power of the main variable.
        std::map<std::uint32_t, std::vector<std::reference_wrapper<Term>>> groups;
        for (Term& t : terms) {
            groups[t.powers.front()].emplace_back(t);
        }
        std::size_t most = 0;
        std::map<std::uint32_t, std::vector<Word>> nodes;
        for (const auto& [j, group] : groups) {
            for (const Term& t : group) {
                Word node = 1;
                for (const auto& [k, r] : std::views::zip(t.powers, ratio) | std::views::drop(1)) {
                    node = field.multiply(node, field.power(r, k));
                }
                nodes[j].push_back(node);
            }
            std::vector<Word> sorted = nodes.at(j);
            std::ranges::sort(sorted);
            if (std::ranges::adjacent_find(sorted) != sorted.end()) {
                return false;
            }
            most = std::max(most, group.size());
        }
        Sequence f(field, f_, point, ratio, 0);
        Sequence g(field, g_, point, ratio, 0);
        Sequence gamma(field, gamma_, point, ratio, 0);
        std::map<std::uint32_t, std::vector<Word>> values;
        for (std::size_t s = 0; s < most; ++s) {
            const Dense h = gcd_of_dense(field, f.next(), g.next());
            const Word scale = gamma.next().front();
            if (h.size() != degree_ + 1 || scale == 0) {
                return false;
            }
            for (const auto& [j, group] : groups) {
                if (s < group.size()) {
                    values[j].push_back(field.multiply(h.at(j), scale));
                }
            }
        }
        for (const auto& [j, group] : groups) {
            for (const auto& [t, c] : std::views::zip(group, vandermonde(field, nodes.at(j), values.at(j)))) {
                // The monomial at the first point is in c.
                Word first = 1;
                for (const auto& [i, k] : std::views::enumerate(t.get().powers)) {
                    first = i > 0 && static_cast<std::size_t>(i) < below ? field.multiply(first, field.power(point.at(static_cast<std::size_t>(i)), k)) : first;
                }
                t.get().c = field.multiply(c, field.inverse(first));
            }
        }
        return true;
    }

    Input f_;
    Input g_;
    Input gamma_;
    std::size_t count_;
    std::size_t degree_ = 0;
    std::vector<Term> terms_;
    Numbers numbers_;
};

// Whole numbers, known modulo the product of the primes.
class Combined {
public:
    auto add(const std::vector<Term>& terms, const Field& field) -> void {
        if (numbers_.empty()) {
            numbers_.resize(terms.size());
        }
        const Word unit = field.inverse(field.of(modulus_));
        for (auto&& [n, t] : std::views::zip(numbers_, terms)) {
            const Word step = field.multiply(field.subtract(t.c, field.of(n)), unit);
            n = n.add(modulus_.multiply(BigInt::from_u64(step)));
        }
        modulus_ = modulus_.multiply(BigInt::from_u64(field.p));
    }
    // From -modulus/2 to modulus/2.
    [[nodiscard]] auto symmetric() const -> std::vector<BigInt> {
        return numbers_ | std::views::transform([&](const BigInt& n) { return n.add(n) > modulus_ ? n.subtract(modulus_) : n; }) | std::ranges::to<std::vector>();
    }

private:
    std::vector<BigInt> numbers_;
    BigInt modulus_ = BigInt::from_i64(1);
};

auto read_input(const MvPoly& p, const std::vector<std::string>& names) -> Input {
    Input out;
    for (const MvTerm& t : p.terms()) {
        out.powers.push_back(names | std::views::transform([&](const std::string& name) { return static_cast<std::uint32_t>(t.mon.degree_in(name)); }) | std::ranges::to<std::vector>());
        out.numbers.push_back(t.coeff.numerator());
    }
    return out;
}
auto to_polynomial(const std::vector<Term>& terms, const std::vector<BigInt>& numbers, const std::vector<std::string>& names) -> MvPoly {
    std::vector<MvTerm> out;
    for (const auto& [t, n] : std::views::zip(terms, numbers)) {
        MvTerm term{{}, BigRational::from_bigint(n)};
        for (const auto& [name, k] : std::views::zip(names, t.powers)) {
            term.mon.powers.emplace_back(name, k);
        }
        out.push_back(std::move(term));
    }
    return MvPoly::from_terms(std::move(out));
}
// The coefficients of the powers of a variable.
auto coefficients(const MvPoly& p, const std::string& name) -> std::vector<MvPoly> {
    std::map<std::size_t, std::vector<MvTerm>, std::greater<>> parts;
    for (const MvTerm& t : p.terms()) {
        parts[t.mon.degree_in(name)].push_back({t.mon.without_var(name), t.coeff});
    }
    return parts | std::views::values | std::views::transform([](std::vector<MvTerm>& terms) { return MvPoly::from_terms(std::move(terms)); }) | std::ranges::to<std::vector>();
}
// The gcd of several polynomials, the shortest ones first.
auto common_divisor(std::vector<MvPoly> all) -> Result<MvPoly> {
    std::ranges::sort(all, {}, [](const MvPoly& p) { return p.terms().size(); });
    return try_fold(all, MvPoly::zero(), [](const MvPoly& so_far, const MvPoly& c) { return !so_far.is_zero() && so_far.is_constant() ? Result<MvPoly>{so_far} : mvgcd(so_far, c); });
}
// Whole coefficients without a common factor.
auto whole(const MvPoly& p) -> MvPoly {
    const BigInt below = std::ranges::fold_left(p.terms(), BigInt::from_i64(1), [](const BigInt& m, const MvTerm& t) {
        const BigInt& d = t.coeff.denominator();
        return m.multiply(d.divide(BigInt::gcd(m, d)).value_or(d));
    });
    const MvPoly q = p.scalar_mul(BigRational::from_bigint(below));
    const BigInt above = std::ranges::fold_left(q.terms(), BigInt{}, [](const BigInt& g, const MvTerm& t) { return BigInt::gcd(g, t.coeff.numerator()); });
    return BigRational::from_bigint(above).reciprocal().transform([&](const BigRational& c) { return q.scalar_mul(c); }).value_or(q);
}

// The gcd of two polynomials whose coefficients in the first name have no common factor.
auto of_primitive(const MvPoly& f, const MvPoly& g, const std::vector<std::string>& names) -> Result<MvPoly> {
    const std::string& main = names.front();
    const MvPoly above_f = coefficients(f, main).front();
    const MvPoly above_g = coefficients(g, main).front();
    const auto number = [](const MvPoly& p) { return std::ranges::fold_left(p.terms(), BigInt{}, [](const BigInt& m, const MvTerm& t) { return BigInt::gcd(m, t.coeff.numerator()); }); };
    return mvgcd(above_f, above_g).and_then([&](const MvPoly& shared) -> Result<MvPoly> {
        const MvPoly gamma = whole(shared).scalar_mul(BigRational::from_bigint(BigInt::gcd(number(above_f), number(above_g))));
        Word p = Word{1} << 31U;
        const auto next_prime = [&] {
            do {
                --p;
            } while (!is_prime(p));
            return p;
        };
        Lifting lifting(read_input(f, names), read_input(g, names), read_input(gamma, names));
        for (int trial = 0; trial < kTrials; ++trial) {
            Combined combined;
            std::vector<BigInt> last;
            for (std::size_t k = 0; k < kMaxPrimes; ++k) {
                const Word prime = next_prime();
                const auto outcome = lifting.modulo(prime);
                if (outcome == Lifting::Outcome::coprime) {
                    return MvPoly::one();
                }
                if (outcome == Lifting::Outcome::unlucky) {
                    continue;
                }
                combined.add(lifting.terms(), Field{prime});
                std::vector<BigInt> numbers = combined.symmetric();
                if (numbers != std::exchange(last, numbers)) {
                    continue;
                }
                const MvPoly found = whole(to_polynomial(lifting.terms(), numbers, names));
                const auto divisor = gamma.is_constant() ? Result<MvPoly>{found} : common_divisor(coefficients(found, main)).and_then([&](const MvPoly& c) { return exact_divide(found, c); });
                if (divisor.transform([&](const MvPoly& h) { return divides(f, h) && divides(g, h); }).value_or(false)) {
                    return divisor;
                }
                break;  // a monomial was missed by chance
            }
            lifting = Lifting(read_input(f, names), read_input(g, names), read_input(gamma, names));
        }
        return make_error<MvPoly>(MathError::not_converged);
    });
}

}  // namespace

auto sparse_modular_gcd(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
    std::vector<std::string> names = a.variables();
    names.append_range(b.variables());
    std::ranges::sort(names);
    const auto rest = std::ranges::unique(names);
    names.erase(rest.begin(), rest.end());
    // The gcd has no variable that is in one of the two only: there the gcd of all coefficients is taken.
    const auto alone = std::ranges::find_if(names, [&](const std::string& name) { return a.degree_in(name) == 0 || b.degree_in(name) == 0; });
    if (alone != names.end()) {
        std::vector<MvPoly> all = coefficients(a, *alone);
        all.append_range(coefficients(b, *alone));
        return common_divisor(std::move(all));
    }
    // The main variable is the one with the shortest leading coefficients, then of the least degree.
    const auto cost = [&](const std::string& name) {
        return std::pair{coefficients(a, name).front().terms().size() * coefficients(b, name).front().terms().size(), std::min(a.degree_in(name), b.degree_in(name))};
    };
    std::ranges::iter_swap(names.begin(), std::ranges::min_element(names, {}, cost));
    const std::string main = names.front();
    return zip_results(common_divisor(coefficients(a, main)), common_divisor(coefficients(b, main))).and_then(unpacked([&](const MvPoly& in_a, const MvPoly& in_b) {
        return zip_results(mvgcd(in_a, in_b), exact_divide(a, in_a), exact_divide(b, in_b));
    })).and_then(unpacked([&](const MvPoly& content, const MvPoly& f, const MvPoly& g) {
        return of_primitive(whole(f), whole(g), names).transform([&](const MvPoly& h) { return h * content; });
    }));
}

}  // namespace nimblecas
