// NimbleCAS concurrent memo -- implementation unit of nimblecas.cache.
// @author Olumuyiwa Oluwasanmi

module nimblecas.cache;

import std;
import nimblecas.core;
import nimblecas.symbolic;

namespace nimblecas {

ExprMemo::ExprMemo(std::size_t shard_count) {
    // No shards would divide by zero; a wild count would fail to allocate.
    shard_count = std::clamp(shard_count, std::size_t{1}, kMaxExprMemoShards);
    shards_.reserve(shard_count);
    for (std::size_t i = 0; i < shard_count; ++i) {
        shards_.push_back(std::make_unique<Shard>());
    }
}

auto ExprMemo::get_or_compute(const Expr& key, const std::function<Result<Expr>()>& compute)
    -> Result<Expr> {
    const std::size_t h = key.structural_hash();
    Shard& shard = shard_for(h);

    // 1. Fast path: look up under the shard lock.
    {
        const std::lock_guard<std::mutex> lock(shard.mtx);
        if (const auto it = shard.buckets.find(h); it != shard.buckets.end()) {
            for (const auto& [cached_key, cached_value] : it->second) {
                if (cached_key.is_equivalent_to(key)) {
                    return cached_value;
                }
            }
        }
    }

    // 2. Compute WITHOUT the lock — `compute` may recurse into get_or_compute on
    //    other keys (other shards); holding this shard's lock would risk deadlock.
    Result<Expr> result = compute();

    // 3. Insert, double-checking in case another thread computed the same key.
    {
        const std::lock_guard<std::mutex> lock(shard.mtx);
        auto& bucket = shard.buckets[h];
        for (const auto& [cached_key, cached_value] : bucket) {
            if (cached_key.is_equivalent_to(key)) {
                return cached_value;
            }
        }
        bucket.emplace_back(key, result);
    }
    return result;
}

auto ExprMemo::get_or_compute_value(const Expr& key, const std::function<Expr()>& compute)
    -> Expr {
    auto result = get_or_compute(key, [&] -> Result<Expr> { return compute(); });
    // A memo shared with a failing transform may hold an error for this key.
    return result ? *std::move(result) : compute();
}

auto ExprMemo::size() const -> std::size_t {
    std::size_t total = 0;
    for (const auto& shard : shards_) {
        const std::lock_guard<std::mutex> lock(shard->mtx);
        for (const auto& [hash, bucket] : shard->buckets) {
            total += bucket.size();
        }
    }
    return total;
}

}  // namespace nimblecas
