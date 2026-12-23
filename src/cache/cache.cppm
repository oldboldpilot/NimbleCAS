// NimbleCAS concurrent hash-consing / memoization (ROADMAP 6.2; see
// docs/architecture/parallel-tree-computation.md section 5).
// @author Olumuyiwa Oluwasanmi
//
// A thread-safe memo for pure Expr -> Result<Expr> transforms (e.g. simplify,
// differentiate). Keyed by structural identity — the O(1) memoised structural_hash
// picks a shard and bucket, is_equivalent_to resolves collisions. Because Expr is
// immutable (COW), a memoised result is safe to share across threads, so each unique
// subexpression is transformed once even under parallel recursion. Sharding keeps
// concurrent lookups on distinct keys from contending.

module;

export module nimblecas.cache;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// The most shards an ExprMemo uses.
inline constexpr std::size_t kMaxExprMemoShards = 4096;

class ExprMemo {
public:
    // A shard count of 0 is raised to 1, and one above kMaxExprMemoShards cut to it.
    explicit ExprMemo(std::size_t shard_count = 64);

    // Returns the memoised result for `key`, computing it via `compute` on first
    // sight and caching it. `compute` MUST be a pure function of `key` (its result
    // may be reused for any structurally-equal expression). Safe for concurrent calls
    // — `compute` runs WITHOUT holding any shard lock, so it may recurse into
    // get_or_compute on other keys without risk of deadlock.
    [[nodiscard]] auto get_or_compute(const Expr& key,
                                      const std::function<Result<Expr>()>& compute)
        -> Result<Expr>;

    // Variant for total (non-failing) transforms such as raw differentiation.
    // A memo instance should be used with a single transform. Where the key holds an error
    // from another one, `compute` is called again and its value returned uncached.
    [[nodiscard]] auto get_or_compute_value(const Expr& key,
                                            const std::function<Expr()>& compute) -> Expr;

    // Number of distinct entries cached (for tests / introspection).
    [[nodiscard]] auto size() const -> std::size_t;

private:
    struct Shard {
        mutable std::mutex mtx;
        // structural_hash -> collision bucket of (key, memoised result)
        std::unordered_map<std::size_t, std::vector<std::pair<Expr, Result<Expr>>>> buckets;
    };
    std::vector<std::unique_ptr<Shard>> shards_;

    [[nodiscard]] auto shard_for(std::size_t hash) const -> Shard& {
        return *shards_[hash % shards_.size()];
    }
};

}  // namespace nimblecas
