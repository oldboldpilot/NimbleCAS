// Fuzz tests for nimblecas.modgcd (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are division and a second algorithm: a gcd must divide both inputs and have
// the degree of the Euclidean gcd over the rationals. The codecs are checked by inverting them,
// on their own output and on damaged bytes.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigratpoly;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.modgcd;
import nimblecas.polynomial;

using namespace nimblecas;

namespace {

using Coefficients = std::vector<std::int64_t>;
using Bytes = std::vector<std::byte>;

auto polynomial(const Coefficients& c) -> Polynomial { return Polynomial{Coefficients{c}}; }

auto big(const Polynomial& p) -> BigRationalPoly {
    std::vector<BigRational> out;
    for (const std::int64_t c : p.coefficients()) {
        out.push_back(BigRational::from_int(c));
    }
    return BigRationalPoly::from_coeffs(std::move(out));
}

auto divides(const BigRationalPoly& d, const BigRationalPoly& p) -> bool {
    const auto qr = p.divide(d);
    return qr && qr->remainder.is_zero();
}

auto common(const Coefficients& shared, const Coefficients& left, const Coefficients& right)
    -> fuzz::Verdict {
    const auto g = polynomial(shared);
    const auto a = g.multiply(polynomial(left));
    const auto b = g.multiply(polynomial(right));
    if (!a || !b) {
        return fuzz::skip();
    }
    const auto got = modular_gcd(*a, *b);
    if (!got) {
        return got == std::unexpected(MathError::overflow)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused: {}", to_string_view(got.error()))};
    }
    if (a->is_zero() && b->is_zero()) {
        return got->is_zero() ? fuzz::pass() : fuzz::Verdict{"gcd(0, 0) is not 0"};
    }
    if (got->is_zero() || got->leading_coefficient() < 0) {
        return std::format("not normalised: {}", got->to_string());
    }
    const BigRationalPoly d = big(*got);
    if (!divides(d, big(*a)) || !divides(d, big(*b))) {
        return std::format("{} does not divide {} and {}", got->to_string(), a->to_string(),
                           b->to_string());
    }
    const auto rational = big(*a).gcd(big(*b));
    if (!rational || rational->degree() != got->degree()) {
        return std::format("degree of {} for {} and {}", got->to_string(), a->to_string(),
                           b->to_string());
    }
    // With one input zero the other is returned; otherwise the content is the gcd of the two.
    if (!a->is_zero() && !b->is_zero()) {
        const auto ca = a->content();
        const auto cb = b->content();
        const auto cg = got->content();
        if (ca && cb && cg && *cg != std::gcd(*ca, *cb)) {
            return std::format("content {} of {}", *cg, got->to_string());
        }
    }
    return fuzz::pass();
}

// The steps of the driver by hand: images, merged, give a common divisor or a proof of none.
auto merged(const Coefficients& shared, const Coefficients& left, const Coefficients& right)
    -> fuzz::Verdict {
    const auto g = polynomial(shared);
    const auto a = g.multiply(polynomial(left));
    const auto b = g.multiply(polynomial(right));
    if (!a || !b || a->degree() < 1 || b->degree() < 1) {
        return fuzz::skip();
    }
    const auto pa = a->primitive_part();
    const auto pb = b->primitive_part();
    if (!pa || !pb) {
        return fuzz::skip();
    }
    const std::int64_t gamma = std::gcd(pa->leading_coefficient(), pb->leading_coefficient());
    const auto bound = landau_mignotte_bound(*pa, *pb);
    if (!bound) {
        return fuzz::skip();
    }
    const auto rational = big(*a).gcd(big(*b));
    if (!rational) {
        return fuzz::skip();
    }
    PrimeSchedule schedule(pa->leading_coefficient(), pb->leading_coefficient());
    std::vector<ZpImage> images;
    for (int round = 0; round < 12; ++round) {
        const auto p = schedule.next();
        if (!p) {
            return "no prime";
        }
        auto image = gcd_image_mod_p(*pa, *pb, *p, gamma);
        if (!image || image->coeffs.empty()) {
            return "no image";
        }
        if (static_cast<std::int64_t>(image->coeffs.size()) - 1 < rational->degree()) {
            return "an image of lower degree than the gcd";
        }
        images.push_back(*std::move(image));
        const auto outcome = merge_images(images, gamma, *bound);
        if (!outcome) {
            return outcome == std::unexpected(MathError::overflow) ? fuzz::skip()
                                                          : fuzz::Verdict{"merge failed"};
        }
        if (std::holds_alternative<CoprimeProven>(*outcome)) {
            return rational->degree() == 0 ? fuzz::pass() : fuzz::Verdict{"not coprime"};
        }
        if (const auto candidate = get_ref<Candidate>(*outcome)) {
            const BigRationalPoly d = big(candidate->get().polynomial);
            return divides(d, big(*pa)) && divides(d, big(*pb)) &&
                           d.degree() == rational->degree()
                       ? fuzz::pass()
                       : fuzz::Verdict{"a wrong candidate"};
        }
    }
    return fuzz::skip();
}

auto damaged(Bytes bytes, std::size_t at, std::uint8_t value, std::size_t cut) -> Bytes {
    if (!bytes.empty()) {
        *std::next(bytes.begin(), static_cast<std::ptrdiff_t>(at % bytes.size())) =
            static_cast<std::byte>(value);
        bytes.resize(bytes.size() - std::min(cut, bytes.size()));
    }
    return bytes;
}

auto round_trips(const Coefficients& a, const Coefficients& b, std::uint64_t p,
                 std::int64_t gamma) -> fuzz::Verdict {
    const auto x = polynomial(a);
    const auto one = encode_polynomial(x);
    if (!one) {
        return "not encoded";
    }
    const auto back = decode_polynomial(*one);
    if (!back || !back->is_equal(x)) {
        return "polynomial changed";
    }
    Bytes appended{std::byte{7}};
    if (!encode_polynomial(x, appended)) {
        return "not appended";
    }
    std::size_t offset = 1;
    const auto inner = decode_polynomial(appended, offset);
    if (!inner || !inner->is_equal(x) || offset != appended.size()) {
        return "the inner block changed";
    }
    const ImageRequest request{.p = p, .gamma = gamma, .a = x, .b = polynomial(b)};
    const auto coded = encode_image_request(request);
    if (!coded) {
        return "request not encoded";
    }
    const auto read = decode_image_request(*coded);
    if (read && !(*read == request)) {
        return "request changed";
    }
    return fuzz::pass();
}

// Whatever a decoder accepts, encoding it again gives the same bytes (the two reserved bytes of
// a message aside).
auto canonical(const Coefficients& a, std::size_t at, std::uint8_t value, std::size_t cut)
    -> fuzz::Verdict {
    const auto x = polynomial(a);
    const auto unreserved = [](Bytes bytes) {
        if (bytes.size() >= 8) {
            std::ranges::fill(bytes | std::views::drop(6) | std::views::take(2), std::byte{});
        }
        return bytes;
    };
    const auto same = [&](const Bytes& left, const Bytes& right) {
        return unreserved(left) == unreserved(right);
    };
    const auto one = encode_polynomial(x);
    const auto request = encode_image_request(
        {.p = 1'073'741'827, .gamma = 1, .a = x, .b = x});
    std::vector<std::uint64_t> residues;
    for (const std::int64_t c : x.coefficients()) {
        residues.push_back(static_cast<std::uint64_t>(c) % 1'073'741'827);
    }
    const auto result = encode_image_result({.p = 1'073'741'827, .coeffs = residues});
    if (!one || !request) {
        return "not encoded";
    }
    const Bytes first = damaged(*one, at, value, cut);
    if (const auto got = decode_polynomial(first);
        got && encode_polynomial(*got) != Result<Bytes>{first}) {
        return "polynomial bytes accepted that are not canonical";
    }
    const Bytes second = damaged(*request, at, value, cut);
    if (const auto got = decode_image_request(second)) {
        const auto again = encode_image_request(*got);
        if (!again || !same(*again, second)) {
            return "request bytes accepted that are not canonical";
        }
    }
    if (result) {
        const Bytes third = damaged(*result, at, value, cut);
        if (const auto got = decode_image_result(third)) {
            const auto again = encode_image_result(*got);
            if (!again || !same(*again, third)) {
                return "result bytes accepted that are not canonical";
            }
        }
    }
    return fuzz::pass();
}

auto encoded(const Coefficients& a) -> Result<Bytes> { return encode_polynomial(polynomial(a)); }

auto decoded(const Bytes& bytes, std::size_t offset) -> Result<std::string> {
    std::size_t at = offset;
    const auto inner = decode_polynomial(bytes, at);
    const auto whole = decode_polynomial(bytes);
    return (whole ? whole : inner).transform([](const Polynomial& p) { return p.to_string(); });
}

auto request_coded(const Coefficients& a, const Coefficients& b, std::uint64_t p,
                   std::int64_t gamma) -> Result<Bytes> {
    return encode_image_request({.p = p, .gamma = gamma, .a = polynomial(a), .b = polynomial(b)});
}

auto request_read(const Bytes& bytes) -> Result<std::uint64_t> {
    return decode_image_request(bytes).transform([](const ImageRequest& r) { return r.p; });
}

auto result_coded(std::uint64_t p, const std::vector<std::uint64_t>& c) -> Result<Bytes> {
    return encode_image_result({.p = p, .coeffs = c});
}

auto result_read(const Bytes& bytes) -> Result<std::vector<std::uint64_t>> {
    return decode_image_result(bytes).transform([](const ZpImage& z) { return z.coeffs; });
}

auto bound_of(const Coefficients& a, const Coefficients& b) -> Result<std::string> {
    return landau_mignotte_bound(polynomial(a), polynomial(b))
        .transform([](const BigInt& v) { return v.to_string(); });
}

auto image_of(const Coefficients& a, const Coefficients& b, std::uint64_t p, std::int64_t gamma)
    -> Result<std::vector<std::uint64_t>> {
    return gcd_image_mod_p(polynomial(a), polynomial(b), p, gamma).transform([](const ZpImage& z) { return z.coeffs; });
}

auto merge_of(std::uint64_t p, const std::vector<std::uint64_t>& first, std::uint64_t q,
              const std::vector<std::uint64_t>& second, std::int64_t gamma, std::int64_t bound)
    -> Result<std::size_t> {
    const std::vector<ZpImage> images{{.p = p, .coeffs = first}, {.p = q, .coeffs = second}};
    return merge_images(images, gamma, BigInt::from_i64(bound))
        .transform([](const MergeOutcome& o) { return o.index(); });
}

auto driver(const Coefficients& a, const Coefficients& b, std::size_t budget)
    -> Result<std::string> {
    return modular_gcd(polynomial(a), polynomial(b), budget)
        .transform([](const Polynomial& p) { return p.to_string(); });
}

}  // namespace

auto main() -> int {
    const auto coefficient = fuzz::mixed(fuzz::integers(-9, 9), fuzz::coefficients(), 0.15);
    const auto any = fuzz::vectors_of(coefficient, 0, 6);
    const auto factor = fuzz::vectors_of(fuzz::mixed(fuzz::integers(-9, 9),
                                                     fuzz::integers(-100'000, 100'000), 0.2),
                                         0, 4);
    const auto prime = fuzz::mixed(
        fuzz::one_of(std::vector<std::uint64_t>{2, 3, 5, 7, 1'073'741'827, 2'147'483'647,
                                                2'305'843'009'213'693'951ULL,
                                                18'446'744'073'709'551'557ULL, 4, 1'073'741'825}),
        fuzz::Arbitrary<std::uint64_t>::make(), 0.3);
    const auto gamma = fuzz::mixed(fuzz::integers(-3, 9), fuzz::coefficients(), 0.2);
    const auto bytes = fuzz::vectors_of(
        fuzz::mapped(fuzz::integers(0, 255),
                     [](std::int64_t v) { return static_cast<std::byte>(v); }),
        0, 48);
    const auto residues = fuzz::vectors_of(fuzz::Arbitrary<std::uint64_t>::make(), 0, 4);
    const auto size = fuzz::Arbitrary<std::size_t>::make();
    const auto byte = fuzz::mapped(fuzz::integers(0, 255),
                                   [](std::int64_t v) { return static_cast<std::uint8_t>(v); });
    // The decoders need messages that are well formed now and then.
    const auto polynomial_bytes = fuzz::mixed(
        bytes, fuzz::mapped(any, [](const Coefficients& c) { return *encoded(c); }), 0.5);
    const auto request_bytes = fuzz::mixed(
        bytes, fuzz::mapped(factor, [](Coefficients c) {
            c.push_back(1);
            c.push_back(1);
            return *request_coded(c, c, 1'073'741'827, 1);
        }),
        0.5);
    const auto result_bytes = fuzz::mixed(
        bytes, fuzz::mapped(fuzz::integers(1, 1'000'000), [](std::int64_t v) {
            return *result_coded(1'073'741'827, {static_cast<std::uint64_t>(v), 1});
        }),
        0.5);
    return fuzz::Suite("fuzz: nimblecas.modgcd", 200)
        .function("encode_polynomial", encoded, any)
        .function("decode_polynomial", decoded, polynomial_bytes, size)
        .function("encode_image_request", request_coded, any, any, prime, gamma)
        .function("decode_image_request", request_read, request_bytes)
        .function("encode_image_result", result_coded, prime, residues)
        .function("decode_image_result", result_read, result_bytes)
        .function("landau_mignotte_bound", bound_of, any, any)
        .function("gcd_image_mod_p", image_of, any, any, prime, gamma)
        .function("merge_images", merge_of, prime, residues, prime, residues, gamma, gamma)
        .function("modular_gcd", driver, any, any, size)
        .law("common", common, factor, factor, factor)
        .law("merged", merged, factor, factor, factor)
        .law("round_trips", round_trips, any, any, prime, gamma)
        .law("canonical", canonical, any, size, byte, size)
        .run();
}
