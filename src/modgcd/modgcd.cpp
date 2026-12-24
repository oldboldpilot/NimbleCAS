// The implementation of nimblecas.modgcd.
// @author Olumuyiwa Oluwasanmi

module nimblecas.modgcd;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.polynomial;
import nimblecas.bigint;
import nimblecas.numbertheory;

namespace nimblecas {
namespace {

inline auto write_u16_le(std::uint16_t val, std::vector<std::byte>& out) -> void {
    // Widened first: uint16 promotes to int, so `val >> 8U` would be a signed shift of what
    // is only ever a byte pattern.
    const auto wide = static_cast<std::uint32_t>(val);
    out.push_back(static_cast<std::byte>(wide & 0xFFU));
    out.push_back(static_cast<std::byte>((wide >> 8U) & 0xFFU));
}

inline auto write_u32_le(std::uint32_t val, std::vector<std::byte>& out) -> void {
    out.push_back(static_cast<std::byte>(val & 0xFFU));
    out.push_back(static_cast<std::byte>((val >> 8U) & 0xFFU));
    out.push_back(static_cast<std::byte>((val >> 16U) & 0xFFU));
    out.push_back(static_cast<std::byte>((val >> 24U) & 0xFFU));
}

inline auto write_u64_le(std::uint64_t val, std::vector<std::byte>& out) -> void {
    for (unsigned i = 0; i < 8; ++i) {
        out.push_back(static_cast<std::byte>((val >> (i * 8U)) & 0xFFU));
    }
}

inline auto read_u16_le(std::span<const std::byte> bytes, std::size_t offset) -> std::uint16_t {
    // Assembled in uint32: uint16 promotes to int before any shift, which would make
    // this signed arithmetic on a byte pattern.
    return static_cast<std::uint16_t>(static_cast<std::uint32_t>(bytes[offset]) |
                                      (static_cast<std::uint32_t>(bytes[offset + 1]) << 8U));
}

inline auto read_u32_le(std::span<const std::byte> bytes, std::size_t offset) -> std::uint32_t {
    return static_cast<std::uint32_t>(bytes[offset]) |
           (static_cast<std::uint32_t>(bytes[offset + 1]) << 8U) |
           (static_cast<std::uint32_t>(bytes[offset + 2]) << 16U) |
           (static_cast<std::uint32_t>(bytes[offset + 3]) << 24U);
}

inline auto read_u64_le(std::span<const std::byte> bytes, std::size_t offset) -> std::uint64_t {
    std::uint64_t val = 0;
    for (unsigned i = 0; i < 8; ++i) {
        val |= (static_cast<std::uint64_t>(bytes[offset + i]) << (i * 8U));
    }
    return val;
}

// std::gcd guard for INT64_MIN
[[nodiscard]] auto checked_gcd(std::int64_t a, std::int64_t b) -> std::optional<std::int64_t> {
    constexpr std::int64_t int64_min = std::numeric_limits<std::int64_t>::min();
    if (a == int64_min || b == int64_min) {
        return std::nullopt;
    }
    return std::gcd(a, b);
}

// Convert BigInt to std::int64_t
[[nodiscard]] auto bigint_to_i64(const BigInt& x) -> std::optional<std::int64_t> {
    const std::string s = x.to_string();
    std::int64_t out = 0;
    const auto res = parse_number(s, out);
    if (res.ec != std::errc{} || res.length != s.size()) {
        return std::nullopt;
    }
    return out;
}

// Convert BigInt to std::uint64_t
[[nodiscard]] auto bigint_to_u64(const BigInt& x) -> std::optional<std::uint64_t> {
    if (x.is_negative()) {
        return std::nullopt;
    }
    const std::string s = x.to_string();
    std::uint64_t out = 0;
    const auto res = parse_number(s, out);
    if (res.ec != std::errc{} || res.length != s.size()) {
        return std::nullopt;
    }
    return out;
}

// Modular multiplication with unsigned __int128 to guard against overflow
[[nodiscard]] auto mod_mul(std::uint64_t a, std::uint64_t b, std::uint64_t p) noexcept -> std::uint64_t {
    return static_cast<std::uint64_t>((static_cast<unsigned __int128>(a) * b) % p);
}

// Modular exponentiation
[[nodiscard]] auto mod_pow(std::uint64_t base, std::uint64_t exp, std::uint64_t p) noexcept -> std::uint64_t {
    std::uint64_t res = 1 % p;
    base %= p;
    while (exp > 0) {
        if ((exp & 1U) != 0) {
            res = mod_mul(res, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1U;
    }
    return res;
}

// Modular inverse modulo a prime p via Fermat's Little Theorem
[[nodiscard]] auto mod_inv_prime(std::uint64_t a, std::uint64_t p) noexcept -> std::uint64_t {
    return mod_pow(a, p - 2, p);
}

// Miller-Rabin over the first twelve primes, which is exact for every 64-bit n. A composite
// modulus has leading coefficients without inverses, and the remainder loop then never ends.
[[nodiscard]] auto is_prime_u64(std::uint64_t n) noexcept -> bool {
    if (n < 2) {
        return false;
    }
    constexpr std::array<std::uint64_t, 12> bases{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (const std::uint64_t q : bases) {
        if (n % q == 0) {
            return n == q;
        }
    }
    const int twos = std::countr_zero(n - 1);
    const std::uint64_t odd = (n - 1) >> twos;
    return std::ranges::all_of(bases, [&](std::uint64_t base) {
        std::uint64_t x = mod_pow(base, odd, n);
        if (x == 1 || x == n - 1) {
            return true;
        }
        for (int i = 1; i < twos; ++i) {
            x = mod_mul(x, x, n);
            if (x == n - 1) {
                return true;
            }
        }
        return false;
    });
}

// Map an int64_t into canonical residue [0, p)
[[nodiscard]] auto to_zp_residue(std::int64_t c, std::uint64_t p) noexcept -> std::uint64_t {
    if (c < 0) {
        const std::uint64_t mag = 0ULL - static_cast<std::uint64_t>(c);
        const std::uint64_t r = mag % p;
        return (r == 0) ? 0ULL : (p - r);
    }
    return static_cast<std::uint64_t>(c) % p;
}

// Trim trailing zeros from a Z_p polynomial
auto trim_zp(std::vector<std::uint64_t>& coeffs) noexcept -> void {
    while (!coeffs.empty() && coeffs.back() == 0) {
        coeffs.pop_back();
    }
}

// Polynomial remainder in Z_p[x]: a mod b
[[nodiscard]] auto zp_poly_rem(std::vector<std::uint64_t> a,
                               const std::vector<std::uint64_t>& b,
                               std::uint64_t p) -> std::vector<std::uint64_t> {
    trim_zp(a);
    if (b.empty()) {
        return a;
    }
    const std::size_t deg_b = b.size() - 1;
    const std::uint64_t lc_b = b.back();
    const std::uint64_t inv_lc_b = mod_inv_prime(lc_b, p);

    while (!a.empty() && a.size() - 1 >= deg_b) {
        const std::size_t deg_a = a.size() - 1;
        const std::size_t shift = deg_a - deg_b;
        const std::uint64_t factor = mod_mul(a.back(), inv_lc_b, p);

        for (std::size_t i = 0; i <= deg_b; ++i) {
            const std::uint64_t sub = mod_mul(b[i], factor, p);
            const std::uint64_t cur = a[i + shift];
            a[i + shift] = (cur >= sub) ? (cur - sub) : (cur + p - sub);
        }
        trim_zp(a);
    }
    return a;
}

}  // namespace

// ---------------------------------------------------------------------------
// Polynomial Inner Block Codec
// ---------------------------------------------------------------------------

auto encode_polynomial(const Polynomial& poly, std::vector<std::byte>& out)
    -> Result<void> {
    const auto coeffs = poly.coefficients();
    const std::size_t n = coeffs.size();
    if (n > std::numeric_limits<std::uint32_t>::max()) {
        return make_error<void>(MathError::overflow);
    }
    const std::size_t added_size = 4 + n * 8;
    if (out.size() + added_size > k_max_payload_size) {
        return make_error<void>(MathError::overflow);
    }

    write_u32_le(static_cast<std::uint32_t>(n), out);
    for (const std::int64_t c : coeffs) {
        write_u64_le(std::bit_cast<std::uint64_t>(c), out);
    }
    return {};
}

auto encode_polynomial(const Polynomial& poly) -> Result<std::vector<std::byte>> {
    std::vector<std::byte> out;
    return encode_polynomial(poly, out).and_then([&]() -> Result<std::vector<std::byte>> { return std::move(out); });
}

auto decode_polynomial(std::span<const std::byte> bytes, std::size_t& offset)
    -> Result<Polynomial> {
    if (offset > bytes.size() || bytes.size() - offset < 4) {
        return make_error<Polynomial>(MathError::syntax_error);
    }
    const std::uint32_t n = read_u32_le(bytes, offset);
    offset += 4;

    if (n == 0) {
        return Polynomial{};
    }

    if (static_cast<std::size_t>(n) > (bytes.size() - offset) / 8) {
        return make_error<Polynomial>(MathError::syntax_error);
    }

    std::vector<std::int64_t> coeffs(n);
    for (std::size_t i = 0; i < n; ++i) {
        const std::uint64_t u = read_u64_le(bytes, offset);
        offset += 8;
        coeffs[i] = std::bit_cast<std::int64_t>(u);
    }

    // A nonzero count whose last coefficient is 0 is untrimmed and non-canonical
    if (coeffs.back() == 0) {
        return make_error<Polynomial>(MathError::syntax_error);
    }

    return Polynomial{std::move(coeffs)};
}

auto decode_polynomial(std::span<const std::byte> bytes) -> Result<Polynomial> {
    std::size_t offset = 0;
    return decode_polynomial(bytes, offset).and_then([&](auto res) -> Result<Polynomial> {
        if (offset != bytes.size()) {
            return make_error<Polynomial>(MathError::syntax_error);
        }
        return res;
    });
}

// ---------------------------------------------------------------------------
// ImageRequest Codec
// ---------------------------------------------------------------------------

auto encode_image_request(const ImageRequest& req) -> Result<std::vector<std::byte>> {
    const std::size_t na = req.a.coefficients().size();
    const std::size_t nb = req.b.coefficients().size();
    const std::size_t total_size = 4 + 2 + 2 + 8 + 8 + 4 + na * 8 + 4 + nb * 8;
    if (total_size > k_max_payload_size) {
        return make_error<std::vector<std::byte>>(MathError::overflow);
    }

    std::vector<std::byte> out;
    out.reserve(total_size);

    write_u32_le(k_image_request_magic, out);
    write_u16_le(1, out);  // version 1
    write_u16_le(0, out);  // reserved
    write_u64_le(req.p, out);
    write_u64_le(std::bit_cast<std::uint64_t>(req.gamma), out);

    return encode_polynomial(req.a, out).and_then([&] { return encode_polynomial(req.b, out); }).and_then([&]() -> Result<std::vector<std::byte>> { return std::move(out); });
}

auto decode_image_request(std::span<const std::byte> bytes) -> Result<ImageRequest> {
    if (bytes.size() < 24) {
        return make_error<ImageRequest>(MathError::syntax_error);
    }

    const std::uint32_t magic = read_u32_le(bytes, 0);
    if (magic != k_image_request_magic) {
        return make_error<ImageRequest>(MathError::syntax_error);
    }

    const std::uint16_t version = read_u16_le(bytes, 4);
    if (version != 1) {
        return make_error<ImageRequest>(MathError::syntax_error);
    }

    const std::uint64_t p = read_u64_le(bytes, 8);
    const std::uint64_t gamma_u = read_u64_le(bytes, 16);
    const std::int64_t gamma = std::bit_cast<std::int64_t>(gamma_u);

    std::size_t offset = 24;
    return decode_polynomial(bytes, offset).and_then([&](auto a_res) -> Result<ImageRequest> {
        return decode_polynomial(bytes, offset).and_then([&](auto b_res) -> Result<ImageRequest> {

            if (offset != bytes.size()) {
                return make_error<ImageRequest>(MathError::syntax_error);
            }

            // Validation checks per spec section 5.2
            if (p <= (1ULL << 30U) || p >= (1ULL << 31U)) {
                return make_error<ImageRequest>(MathError::domain_error);
            }
            if (gamma <= 0) {
                return make_error<ImageRequest>(MathError::domain_error);
            }
            if (a_res.is_zero() || a_res.degree() <= 0 || b_res.is_zero() || b_res.degree() <= 0) {
                return make_error<ImageRequest>(MathError::domain_error);
            }
            if (to_zp_residue(a_res.leading_coefficient(), p) == 0 ||
                to_zp_residue(b_res.leading_coefficient(), p) == 0) {
                return make_error<ImageRequest>(MathError::domain_error);
            }

            return ImageRequest{
                .p = p,
                .gamma = gamma,
                .a = std::move(a_res),
                .b = std::move(b_res),
            };
        });
    });
}

// ---------------------------------------------------------------------------
// ImageResult Codec
// ---------------------------------------------------------------------------

auto encode_image_result(const ZpImage& res) -> Result<std::vector<std::byte>> {
    if (res.coeffs.empty()) {
        return make_error<std::vector<std::byte>>(MathError::domain_error);
    }
    const std::size_t count = res.coeffs.size();
    if (count > std::numeric_limits<std::uint32_t>::max()) {
        return make_error<std::vector<std::byte>>(MathError::overflow);
    }
    const std::size_t total_size = 4 + 2 + 2 + 8 + 4 + count * 8;
    if (total_size > k_max_payload_size) {
        return make_error<std::vector<std::byte>>(MathError::overflow);
    }

    std::vector<std::byte> out;
    out.reserve(total_size);

    write_u32_le(k_image_result_magic, out);
    write_u16_le(1, out);  // version 1
    write_u16_le(0, out);  // reserved
    write_u64_le(res.p, out);
    write_u32_le(static_cast<std::uint32_t>(count), out);

    for (const std::uint64_t c : res.coeffs) {
        write_u64_le(c, out);
    }
    return out;
}

auto decode_image_result(std::span<const std::byte> bytes) -> Result<ZpImage> {
    if (bytes.size() < 20) {
        return make_error<ZpImage>(MathError::syntax_error);
    }

    const std::uint32_t magic = read_u32_le(bytes, 0);
    if (magic != k_image_result_magic) {
        return make_error<ZpImage>(MathError::syntax_error);
    }

    const std::uint16_t version = read_u16_le(bytes, 4);
    if (version != 1) {
        return make_error<ZpImage>(MathError::syntax_error);
    }

    const std::uint64_t p = read_u64_le(bytes, 8);
    const std::uint32_t count = read_u32_le(bytes, 16);

    if (count == 0) {
        return make_error<ZpImage>(MathError::syntax_error);
    }

    const std::size_t expected_size = 20 + static_cast<std::size_t>(count) * 8;
    if (bytes.size() != expected_size) {
        return make_error<ZpImage>(MathError::syntax_error);
    }

    std::vector<std::uint64_t> coeffs(count);
    std::size_t offset = 20;
    for (std::size_t i = 0; i < count; ++i) {
        const std::uint64_t val = read_u64_le(bytes, offset);
        offset += 8;
        if (val >= p) {
            return make_error<ZpImage>(MathError::domain_error);
        }
        coeffs[i] = val;
    }

    if (count > 1 && coeffs.back() == 0) {
        return make_error<ZpImage>(MathError::domain_error);
    }

    return ZpImage{
        .p = p,
        .coeffs = std::move(coeffs),
    };
}

// ---------------------------------------------------------------------------
// Landau-Mignotte Bound
// ---------------------------------------------------------------------------

auto landau_mignotte_bound(const Polynomial& A, const Polynomial& B)
    -> Result<BigInt> {
    if (A.is_zero() || B.is_zero() || A.degree() < 0 || B.degree() < 0) {
        return make_error<BigInt>(MathError::domain_error);
    }

    const std::int64_t dA = A.degree();
    const std::int64_t dB = B.degree();

    auto gamma_opt = checked_gcd(A.leading_coefficient(), B.leading_coefficient());
    if (!gamma_opt || *gamma_opt <= 0) {
        return make_error<BigInt>(MathError::domain_error);
    }
    const std::int64_t gamma = *gamma_opt;

    // Find infinity norms ‖A‖∞ and ‖B‖∞
    std::uint64_t max_a = 0;
    for (const std::int64_t c : A.coefficients()) {
        const std::uint64_t mag = (c < 0) ? (0ULL - static_cast<std::uint64_t>(c))
                                          : static_cast<std::uint64_t>(c);
        max_a = std::max(max_a, mag);
    }

    std::uint64_t max_b = 0;
    for (const std::int64_t c : B.coefficients()) {
        const std::uint64_t mag = (c < 0) ? (0ULL - static_cast<std::uint64_t>(c))
                                          : static_cast<std::uint64_t>(c);
        max_b = std::max(max_b, mag);
    }

    const BigInt term_A = BigInt::from_u64(static_cast<std::uint64_t>(dA + 1))
                              .multiply(BigInt::from_u64(max_a));
    const BigInt term_B = BigInt::from_u64(static_cast<std::uint64_t>(dB + 1))
                              .multiply(BigInt::from_u64(max_b));
    const BigInt min_term = (term_A < term_B) ? term_A : term_B;

    const std::uint64_t min_deg = static_cast<std::uint64_t>(std::min(dA, dB));
    const BigInt pow2 = BigInt::from_u64(2).pow(min_deg);
    const BigInt gamma_bi = BigInt::from_u64(static_cast<std::uint64_t>(gamma));

    return gamma_bi.multiply(pow2).multiply(min_term);
}

// ---------------------------------------------------------------------------
// GCD Image Modulo p Kernel
// ---------------------------------------------------------------------------

auto gcd_image_mod_p(const Polynomial& A, const Polynomial& B,
                     std::uint64_t p, std::int64_t gamma)
    -> Result<ZpImage> {
    if (!is_prime_u64(p) || gamma <= 0 || A.is_zero() || B.is_zero()) {
        return make_error<ZpImage>(MathError::domain_error);
    }

    const std::int64_t lcA = A.leading_coefficient();
    const std::int64_t lcB = B.leading_coefficient();
    if (to_zp_residue(lcA, p) == 0 || to_zp_residue(lcB, p) == 0) {
        return make_error<ZpImage>(MathError::domain_error);
    }

    std::vector<std::uint64_t> pa(A.coefficients().size());
    for (std::size_t i = 0; i < A.coefficients().size(); ++i) {
        pa[i] = to_zp_residue(A.coefficients()[i], p);
    }
    trim_zp(pa);

    std::vector<std::uint64_t> pb(B.coefficients().size());
    for (std::size_t i = 0; i < B.coefficients().size(); ++i) {
        pb[i] = to_zp_residue(B.coefficients()[i], p);
    }
    trim_zp(pb);

    while (!pb.empty()) {
        auto r = zp_poly_rem(std::move(pa), pb, p);
        pa = std::move(pb);
        pb = std::move(r);
    }

    if (pa.empty()) {
        return ZpImage{.p = p, .coeffs = {}};
    }

    // Make monic
    const std::uint64_t lc = pa.back();
    const std::uint64_t inv_lc = mod_inv_prime(lc, p);
    for (auto& c : pa) {
        c = mod_mul(c, inv_lc, p);
    }

    // Multiply by gamma mod p
    const std::uint64_t gamma_mod = to_zp_residue(gamma, p);
    for (auto& c : pa) {
        c = mod_mul(c, gamma_mod, p);
    }

    trim_zp(pa);
    return ZpImage{.p = p, .coeffs = std::move(pa)};
}

// ---------------------------------------------------------------------------
// Merge Images (Symmetric CRT Lift)
// ---------------------------------------------------------------------------

auto merge_images(std::span<const ZpImage> images, std::int64_t gamma,
                  const BigInt& b_lm) -> Result<MergeOutcome> {
    if (images.empty()) {
        return MergeOutcome{NeedMorePrimes{}};
    }
    if (gamma <= 0) {
        return make_error<MergeOutcome>(MathError::domain_error);
    }

    // Find d_min over all images seen so far
    std::size_t d_min = std::numeric_limits<std::size_t>::max();
    for (const auto& img : images) {
        if (img.coeffs.empty()) {
            return make_error<MergeOutcome>(MathError::domain_error);
        }
        const std::size_t deg = img.coeffs.size() - 1;
        if (deg < d_min) {
            d_min = deg;
        }
    }

    // Degree 0 image bounds deg(g) <= 0, proving primitive parts are coprime
    if (d_min == 0) {
        return MergeOutcome{CoprimeProven{}};
    }

    // Accept images with degree == d_min in prime-index order
    std::vector<std::reference_wrapper<const ZpImage>> accepted;
    accepted.reserve(images.size());
    BigInt M = BigInt::from_u64(1);
    for (const auto& img : images) {
        if (img.coeffs.size() - 1 == d_min) {
            accepted.push_back(img);
            M = M.multiply(BigInt::from_u64(img.p));
        }
    }

    const BigInt req_M = BigInt::from_u64(2).multiply(b_lm);
    if (!(M > req_M)) {
        return MergeOutcome{NeedMorePrimes{}};
    }

    // Use the minimal prefix of accepted images whose modulus product exceeds 2*B_lm
    std::vector<std::reference_wrapper<const ZpImage>> active_accepted;
    BigInt active_M = BigInt::from_u64(1);
    for (const ZpImage& img : accepted) {
        active_accepted.push_back(img);
        active_M = active_M.multiply(BigInt::from_u64(img.p));
        if (active_M > req_M) {
            break;
        }
    }

    const std::size_t num_coeffs = d_min + 1;
    std::vector<BigInt> moduli;
    moduli.reserve(active_accepted.size());
    for (const ZpImage& img : active_accepted) {
        moduli.push_back(BigInt::from_u64(img.p));
    }

    const BigInt one = BigInt::from_u64(1);
    const BigInt two = BigInt::from_u64(2);
    return active_M.subtract(one).divmod(two).and_then([&](const auto& half_m_res) -> Result<MergeOutcome> {
        const BigInt half_M = half_m_res.first;

        std::vector<BigInt> lifted_coeffs(num_coeffs);
        return try_for_each(std::views::iota(0UZ, num_coeffs), [&](std::size_t j) -> Result<void> {
            std::vector<BigInt> residues;
            residues.reserve(active_accepted.size());
            for (const ZpImage& img : active_accepted) {
                residues.push_back(BigInt::from_u64(img.coeffs[j]));
            }
            return crt(residues, moduli).transform([&](const auto& crt_res) {
                BigInt xj = crt_res;
                // Symmetric lift
                if (xj > half_M) {
                    lifted_coeffs[j] = xj.subtract(active_M);
                } else {
                    lifted_coeffs[j] = std::move(xj);
                }
            });
        }).and_then([&]() -> Result<MergeOutcome> {

            // Leading coefficient sanity check: must equal gamma exactly
            const BigInt gamma_bi = BigInt::from_i64(gamma);
            if (lifted_coeffs.back() != gamma_bi) {
                return make_error<MergeOutcome>(MathError::domain_error);
            }

            // Primitive part in BigInt
            BigInt content_bi = BigInt::from_u64(0);
            for (const auto& c : lifted_coeffs) {
                content_bi = BigInt::gcd(content_bi, c.abs());
            }
            if (content_bi.is_zero()) {
                return make_error<MergeOutcome>(MathError::domain_error);
            }

            for (auto& c : lifted_coeffs) {
                auto div_res = c.divmod(content_bi);
                if (!div_res || !div_res->second.is_zero()) {
                    return make_error<MergeOutcome>(MathError::domain_error);
                }
                c = div_res->first;
            }

            // Sign-normalise primitive part to positive leading coefficient
            if (lifted_coeffs.back().is_negative()) {
                for (auto& c : lifted_coeffs) {
                    c = c.negate();
                }
            }

            // Narrow to int64
            std::vector<std::int64_t> result_coeffs(num_coeffs);
            for (std::size_t j = 0; j < num_coeffs; ++j) {
                auto i64_opt = bigint_to_i64(lifted_coeffs[j]);
                if (!i64_opt) {
                    return make_error<MergeOutcome>(MathError::overflow);
                }
                result_coeffs[j] = *i64_opt;
            }

            return MergeOutcome{Candidate{Polynomial{std::move(result_coeffs)}}};
        });
    });
}

// ---------------------------------------------------------------------------
// In-process Reference Driver
// ---------------------------------------------------------------------------

PrimeSchedule::PrimeSchedule(std::int64_t lc_a, std::int64_t lc_b)
    : current_(BigInt::from_u64(1ULL << 30U)) {
    u_lc_a_ = (lc_a < 0) ? (0ULL - static_cast<std::uint64_t>(lc_a))
                         : static_cast<std::uint64_t>(lc_a);
    u_lc_b_ = (lc_b < 0) ? (0ULL - static_cast<std::uint64_t>(lc_b))
                         : static_cast<std::uint64_t>(lc_b);
}

auto PrimeSchedule::next() -> Result<std::uint64_t> {
    std::optional<Result<std::uint64_t>> decided;
    return try_repeat([&] { return !decided; }, [&]() -> Result<void> {
        return next_prime(current_, 0).and_then([&](const auto& next_res) -> Result<void> {
            current_ = next_res;
            auto p_opt = bigint_to_u64(current_);
            if (!p_opt) {
                return make_error<void>(MathError::overflow);
            }
            const std::uint64_t p = *p_opt;
            // The single-word window is exhausted. Walking past it would keep working in-process while
            // the image-request codec rejected the same prime as out-of-range, so stop here and say so.
            if (p >= (1ULL << 31U)) {
                return make_error<void>(MathError::overflow);
            }
            if (u_lc_a_ > 0 && (u_lc_a_ % p == 0)) {
                return {};
            }
            if (u_lc_b_ > 0 && (u_lc_b_ % p == 0)) {
                return {};
            }
            decided = p;
            return {};
        });
    }).and_then([&]() -> Result<std::uint64_t> { return *std::move(decided); });
}

auto modular_gcd(const Polynomial& a, const Polynomial& b, std::size_t max_primes)
    -> Result<Polynomial> {
    const auto normalized = [](const Polynomial& p) -> Result<Polynomial> {
        return p.leading_coefficient() < 0 ? p.scale(-1) : Result<Polynomial>{p};
    };
    if (a.is_zero()) {
        return normalized(b);
    }
    if (b.is_zero()) {
        return normalized(a);
    }

    // Content split
    auto ca = a.content();
    auto cb = b.content();
    if (!ca || !cb) {
        return make_error<Polynomial>(MathError::overflow);
    }
    auto d_opt = checked_gcd(*ca, *cb);
    if (!d_opt) {
        return make_error<Polynomial>(MathError::overflow);
    }
    const std::int64_t d = *d_opt;

    return zip_results(a.primitive_part(), b.primitive_part()).and_then(unpacked([&](const auto& a_prim, const auto& b_prim) -> Result<Polynomial> {
        const Polynomial A = a_prim;
        const Polynomial B = b_prim;

        // Constant primitive parts
        if (A.degree() == 0 || B.degree() == 0) {
            return Polynomial::constant(d);
        }

        // gamma = gcd(lc(A), lc(B))
        auto gamma_opt = checked_gcd(A.leading_coefficient(), B.leading_coefficient());
        if (!gamma_opt) {
            return make_error<Polynomial>(MathError::overflow);
        }
        const std::int64_t gamma = *gamma_opt;

        // Coefficient bound
        return landau_mignotte_bound(A, B).and_then([&](const auto& b_lm_res) -> Result<Polynomial> {
            const BigInt& b_lm = b_lm_res;

            // Sizing: least k with 2^k > 2 * B_lm
            const BigInt target_prod = BigInt::from_u64(2).multiply(b_lm);
            std::size_t k = 1;
            BigInt pow2 = BigInt::from_u64(2);
            while (!(pow2 > target_prod)) {
                pow2 = pow2.multiply(BigInt::from_u64(2));
                ++k;
            }
            const std::size_t m_target = std::max<std::size_t>(1, (k + 29) / 30);

            PrimeSchedule sched(A.leading_coefficient(), B.leading_coefficient());
            std::vector<ZpImage> all_images;
            std::size_t primes_consumed = 0;
            bool first_round = true;

            // How many images the next round asks for.
            const auto wanted = [&]() -> std::size_t {
                if (std::exchange(first_round, false)) {
                    return m_target + 2;
                }
                // Count accepted images with minimal degree so far
                std::size_t d_min = std::numeric_limits<std::size_t>::max();
                for (const auto& img : all_images) {
                    if (!img.coeffs.empty() && img.coeffs.size() - 1 < d_min) {
                        d_min = img.coeffs.size() - 1;
                    }
                }
                const auto m_accepted = std::ranges::count_if(all_images, [&](const ZpImage& img) { return img.coeffs.size() - 1 == d_min; });
                return static_cast<std::size_t>(std::max<std::int64_t>(static_cast<std::int64_t>(m_target) - m_accepted, 2) + 2);
            };
            std::optional<Polynomial> found;
            // What the images say so far: the gcd, or nothing yet.
            const auto judge = [&](const MergeOutcome& merged) -> Result<void> {
                if (std::holds_alternative<CoprimeProven>(merged)) {
                    found = Polynomial::constant(d);
                    return {};
                }
                const auto cand = get_ref<Candidate>(merged);
                if (!cand) {
                    return {};
                }
                // Trial division verification (§3.8)
                const Polynomial& g = cand->get().polynomial;
                if (A.divide_exact(g) && B.divide_exact(g)) {
                    // Exact candidate verified! Scale by content gcd d
                    return g.scale(d).transform([&](Polynomial scaled) { found = std::move(scaled); });
                }
                // Trial division failed: all accepted primes were unlucky.
                // Discard accepted set by clearing all images and continuing.
                all_images.clear();
                return {};
            };
            return try_repeat([&] { return !found && primes_consumed < max_primes; }, [&] {
                const std::size_t m_request = std::min(wanted(), max_primes - primes_consumed);
                primes_consumed += m_request;
                return try_for_each(std::views::iota(0UZ, m_request), [&](std::size_t) {
                    return sched.next().and_then([&](std::uint64_t p) { return gcd_image_mod_p(A, B, p, gamma); }).transform([&](ZpImage image) { all_images.push_back(std::move(image)); });
                }).and_then([&] { return merge_images(all_images, gamma, b_lm); }).and_then(judge);
            }).and_then([&] { return found ? Result<Polynomial>{*std::move(found)} : make_error<Polynomial>(MathError::not_converged); });
        });
    }));
}

}  // namespace nimblecas
