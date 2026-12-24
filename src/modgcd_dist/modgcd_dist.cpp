// The implementation of nimblecas.modgcd_dist.
// @author Olumuyiwa Oluwasanmi

module nimblecas.modgcd_dist;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.polynomial;
import nimblecas.bigint;
import nimblecas.numbertheory;
import nimblecas.taskdag;
import nimblecas.modgcd;

namespace nimblecas {
namespace {

// std::gcd guard for INT64_MIN
[[nodiscard]] auto checked_gcd(std::int64_t a, std::int64_t b) -> std::optional<std::int64_t> {
    constexpr std::int64_t int64_min = std::numeric_limits<std::int64_t>::min();
    if (a == int64_min || b == int64_min) {
        return std::nullopt;
    }
    return std::gcd(a, b);
}

// PrimeSchedule now comes from nimblecas.modgcd -- one schedule, shared by both drivers.

}  // namespace

// ---------------------------------------------------------------------------
// Operation Registration
// ---------------------------------------------------------------------------

auto register_modgcd_ops(TaskRegistry& reg) -> Result<void> {
    return reg.register_op("nimblecas.modgcd.image/v1", [](std::span<const Payload> args) -> Result<Payload> {
        if (args.size() != 1) {
            return make_error<Payload>(MathError::syntax_error);
        }
        return decode_image_request(args[0]).and_then([&](const auto& req_res) { return gcd_image_mod_p(req_res.a, req_res.b, req_res.p, req_res.gamma); }).and_then([&](const auto& img_res) { return encode_image_result(img_res); }).and_then([&](auto enc_res) -> Result<Payload> { return enc_res; });
    });
}

// ---------------------------------------------------------------------------
// Distributed Driver
// ---------------------------------------------------------------------------

auto modular_gcd_with(const Polynomial& a, const Polynomial& b,
                      Executor& exec, const TaskRegistry& reg,
                      std::size_t max_primes) -> Result<Polynomial> {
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
            const CostHint hint{
                .mean_seconds = 1e-6 * static_cast<double>(A.degree() + B.degree()),
                .variance = 0.0,
            };
            // The images for the primes of one round, computed as tasks.
            const auto images_of = [&](const std::vector<std::uint64_t>& primes) -> Result<void> {
                TaskGraph g;
                return try_for_each(primes, [&](std::uint64_t p) {
                    return encode_image_request(ImageRequest{.p = p, .gamma = gamma, .a = A, .b = B}).and_then([&](Payload request) {
                        return g.add_named_task(reg, "nimblecas.modgcd.image/v1", std::vector<Payload>{std::move(request)}, /*deps=*/{}, hint);
                    }).transform([](const auto&) {});
                }).and_then([&] { return exec.run(g); }).and_then([&](const auto& run) -> Result<void> {
                    if (run.outputs.size() != primes.size()) {
                        return make_error<void>(MathError::domain_error);
                    }
                    auto expected = primes.begin();
                    return try_for_each(run.outputs, [&](const Result<Payload>& out) {
                        return out.and_then(decode_image_result).and_then([&](ZpImage image) -> Result<void> {
                            if (image.p != *expected++) {
                                return make_error<void>(MathError::domain_error);
                            }
                            all_images.push_back(std::move(image));
                            return {};
                        });
                    });
                });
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
                return try_transform(std::views::iota(0UZ, m_request), [&](std::size_t) { return sched.next(); })
                    .and_then(images_of).and_then([&] { return merge_images(all_images, gamma, b_lm); }).and_then(judge);
            }).and_then([&] { return found ? Result<Polynomial>{*std::move(found)} : make_error<Polynomial>(MathError::not_converged); });
        });
    }));
}

}  // namespace nimblecas
