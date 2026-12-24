// Known answers for nimblecas.search_structures. Sources: Knuth, The Art of Computer Programming,
// volume 3 (the probing costs of 6.4, the bounds on the height of balanced trees in 6.2.3); Cormen
// et al., Introduction to Algorithms, section 15.5 (the optimal binary search tree of five keys,
// expected cost 2.75); the rest by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.search_structures;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::structures;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Weights = std::vector<std::uint64_t>;
using Texts = std::vector<std::string>;

// Fills a set with 0 .. n-1 in order.
auto ascending(auto set, int n) {
    for (int i = 0; i < n; ++i) {
        set.insert(i);
    }
    return set;
}
struct SameHash {
    auto operator()(int) const -> std::size_t { return 7; }
};

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.search_structures")
        .test("searching",
              [](TestContext& t) {
                  const std::vector<int> v{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
                  t.expect(bisection_search(v, 7) == Search{.position = 3, .probes = 2}, "halving: 17, 7");
                  t.expect(uniform_search(v, 13).position == 5U && uniform_search(v, 13).probes == 1, "the sixth of twelve");
                  t.expect(fibonacci_search(v, 19) == Search{.position = 7, .probes = 1}, "F(6) = 8 comes first");
                  t.expect(galloping_search(v, 2) == Search{.position = 0, .probes = 1}, "the front is cheap");
                  t.expect(!bisection_search(v, 4).position && !uniform_search(v, 40).position &&
                               !fibonacci_search(v, 1).position && !galloping_search(v, 30).position, "misses");
                  const std::vector<std::int64_t> even{0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100};
                  t.expect(interpolation_search(even, 70) == Search{.position = 7, .probes = 1}, "evenly spaced");
                  constexpr auto kMin = std::numeric_limits<std::int64_t>::min();
                  constexpr auto kMax = std::numeric_limits<std::int64_t>::max();
                  t.expect(interpolation_search(std::vector{kMin, std::int64_t{0}, kMax}, kMax).position == 2U, "ends of int64");
              })
        .test("optimal search trees",
              [](TestContext& t) {
                  // Probabilities in units of 1/20: p = 3 2 1 2 4 (of 20), q = 1 2 1 1 1 2 (of 20).
                  // The textbook counts a miss one comparison deeper: 2.75 = 55/20 against 47/20.
                  t.with(optimal_search_tree(Weights{3, 2, 1, 2, 4}, Weights{1, 2, 1, 1, 1, 2}), "optimal_search_tree gives a value", [&](const auto& tree) {
                      t.expect_eq(tree.cost, 55U - 8U, "cost");
                      t.expect(tree.root == 1U, "the second key is the root");
                      t.expect(tree.nodes[1] == PlannedTree::Children{.left = 0, .right = 4}, "children 1 and 5");
                      t.expect(tree.nodes[4].left == 3U && tree.nodes[3].left == 2U, "4 below 5, 3 below 4");
                  });
                  t.expect_that(optimal_search_tree({}, Weights{9}), [&](const auto& value) { return value.cost == 0 && !value.root; }, "no key");
                  t.expect(!optimal_search_tree(Weights{1}, Weights{1}), "one miss too few");
                  t.expect(optimal_search_tree(Weights{std::numeric_limits<std::uint64_t>::max()}, Weights{1, 0}) ==
                               std::unexpected(MathError::overflow), "overflow");
              })
        .test("alphabetic trees",
              [](TestContext& t) {
                  // By hand: 1 and 1 join, then 2 and 3, and 5 with 5.
                  t.with(alphabetic_tree(Weights{1, 1, 3, 5}), "alphabetic_tree gives a value", [&](const auto& tree) {
                      t.expect(tree.levels == std::vector<std::size_t>{3, 3, 2, 1} && tree.cost == 2 + 5 + 10, "a chain");
                  });
                  // Huffman's tree would cost 2 + 5 + 8 = 15 by pairing the two ones, which are not neighbours.
                  t.with(alphabetic_tree(Weights{1, 3, 1, 3}), "alphabetic_tree gives a value", [&](const auto& value) {
                      t.expect_eq(value.cost, 16U, "order matters");
                  });
                  t.expect_that(alphabetic_tree(Weights{7}), [&](const auto& value) { return value.levels == std::vector<std::size_t>{0}; }, "one leaf");
                  t.expect(!alphabetic_tree({}), "no leaf");
              })
        .test("heights",
              [](TestContext& t) {
                  // 1000 keys in order: at least 10 levels; Knuth's bounds from above.
                  const auto avl = ascending(AvlTree<int>{}, 1000);
                  t.expect(avl.valid() && avl.height() == 10, "a balanced tree, height 10");
                  t.expect(avl.rank(500) == 500 && avl.select(999) == 999 && !avl.select(1000), "by position");
                  const auto red_black = ascending(RedBlackTree<int>{}, 1000);
                  t.expect(red_black.valid() && red_black.height() <= 19, "2 lg 1001");
                  auto splay = ascending(SplayTree<int>{}, 1000);
                  t.expect(splay.valid() && splay.height() == 1000, "in order: a path");
                  t.expect(splay.access(0) && splay.root() == 0 && splay.height() < 520, "splaying halves it");
                  t.expect(ascending(Treap<int>{7}, 1000).height() < 40, "a random tree");
                  t.expect(ascending(SkipList<int>{7}, 1000).valid(), "skip list");
                  t.with(BTree<int>::make(5), "make gives a value", [&](const auto& value) {
                      const auto b = ascending(value, 1000);
                      t.expect(b.valid() && b.height() <= 6 && b.height() >= 5, "order 5: log_3 500 + 1");
                  });
                  t.expect(BTree<int>::make(2) == std::unexpected(MathError::domain_error), "order 2");
              })
        .test("strings",
              [](TestContext& t) {
                  const Texts words{"", "tea", "ten", "to", "A", "in", "inn", "i"};
                  const Texts sorted{"", "A", "i", "in", "inn", "tea", "ten", "to"};
                  Trie trie;
                  PatriciaTree patricia;
                  TernarySearchTree ternary;
                  for (const auto& w : words) {
                      t.expect(trie.insert(w) && patricia.insert(w) && ternary.insert(w), "new");
                      t.expect(!trie.insert(w) && !patricia.insert(w) && !ternary.insert(w), "again");
                  }
                  t.expect(trie.elements() == sorted && patricia.elements() == sorted && ternary.elements() == sorted, "order");
                  t.expect_eq(trie.node_count(), 10U, "the empty prefix, A, i, in, inn, t, te, tea, ten, to");
                  t.expect(trie.with_prefix("te") == Texts{"tea", "ten"} && patricia.with_prefix("te") == Texts{"tea", "ten"} &&
                               patricia.with_prefix("tx").empty(), "prefix");
                  t.expect(trie.longest_prefix_of("inner") == "inn" && trie.longest_prefix_of("x") == "", "longest prefix");
                  t.expect(ternary.matching("t??") == Texts{"tea", "ten"} && ternary.matching("?") == Texts{"A", "i"}, "wildcards");
                  t.expect(trie.erase("inn") && trie.node_count() == 9 && trie.valid() && !trie.erase("inn"), "erase");
                  t.expect(patricia.erase("inn") && patricia.valid() && ternary.erase("inn") && ternary.valid(), "erase");
                  // Zero bytes count: "a" and "a\0" differ.
                  const std::string zero("a\0", 2);
                  t.expect(patricia.insert("a") && patricia.insert(zero) && patricia.contains(zero) && patricia.valid(), "a zero byte");
              })
        .test("hashing",
              [](TestContext& t) {
                  // The table for 6.4: loads 50, 75 and 90 percent.
                  const auto near = [](double a, double b) { return std::abs(a - b) < 1e-3; };
                  t.expect_that(zip_results(linear_probing_cost(0.5), linear_probing_cost(0.9)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return near(first.hit, 1.5) && near(first.miss, 2.5) && near(second.hit, 5.5) && near(second.miss, 50.5);
                  }, "linear");
                  t.expect_that(zip_results(double_hashing_cost(0.5), double_hashing_cost(0.9)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return near(first.hit, 1.386) && near(first.miss, 2.0) && near(second.hit, 2.558) && near(second.miss, 10.0);
                  }, "double");
                  t.expect_that(double_hashing_cost(6.91586192431196e-17), [&](const auto& value) { return value.hit == 1.0; }, "a tiny load");
                  t.expect(!linear_probing_cost(1.0) && !double_hashing_cost(-0.1), "load");
                  const auto linear = ascending(LinearProbingSet<int>{}, 6000);
                  double probes = 0;
                  for (int i = 0; i < 6000; ++i) {
                      probes += static_cast<double>(linear.probes(i)) / 6000;
                  }
                  const double load = 6000.0 / static_cast<double>(linear.capacity());
                  t.expect_that(linear_probing_cost(load), [&](const auto& value) { return std::abs(probes - value.hit) < 0.25; }, "measured against the analysis");
                  CuckooSet<int, SameHash> cuckoo;
                  t.expect(cuckoo.insert(1) == true && cuckoo.insert(2) == true && cuckoo.insert(1) == false, "two of one hash");
                  t.expect(cuckoo.insert(3) == std::unexpected(MathError::not_converged) && cuckoo.size() == 2 && cuckoo.valid(), "not three");
              })
        .test("Bloom filter",
              [](TestContext& t) {
                  t.expect(bloom_plan(1000, 0.01) == BloomPlan{.bits = 9594, .hashes = 7}, "1 percent: 9.6 bits a key");
                  t.expect(bloom_plan(1000, 0.3) == BloomPlan{.bits = 2522, .hashes = 2}, "30 percent");
                  // -100 ln 0.9 / ln^2 2 = 21.9 bits would give a rate of 0.99.
                  t.expect(bloom_plan(100, 0.9) == BloomPlan{.bits = 44, .hashes = 1}, "a rate above one half");
                  t.expect(bloom_plan(1, 0.5) == BloomPlan{.bits = 2, .hashes = 1}, "one key");
                  t.expect_that(bloom_error_rate({.bits = 9586, .hashes = 7}, 1000), [&](const auto& value) { return std::abs(value - 0.01) < 1e-4; }, "its rate");
                  // Two bits, two hash values, one key: one bit is set with probability 1/2, and
                  // then the rate is 1/4; otherwise 1. Together 5/8. The estimate says 9/16.
                  t.expect_that(bloom_error_rate_exact({.bits = 2, .hashes = 2}, 1), [&](const auto& value) { return std::abs(value - 0.625) < 1e-15; }, "exact");
                  t.expect_that(bloom_error_rate({.bits = 2, .hashes = 2}, 1), [&](const auto& value) { return std::abs(value - 0.5625) < 1e-15; }, "estimate");
                  t.expect(!bloom_plan(10, 0) && !bloom_plan(10, 1) && !BloomFilter<int>::make({.bits = 0, .hashes = 1}), "refused");
                  t.with(bloom_plan(1000, 0.01).and_then([&](const auto& value) { return BloomFilter<int>::make(value); }), "bloom_plan gives a value", [&](auto filter) {
                      for (int i = 0; i < 1000; ++i) {
                          filter.insert(i);
                      }
                      int wrong = 0;
                      for (int i = 1000; i < 101000; ++i) {
                          wrong += filter.may_contain(i) ? 1 : 0;
                      }
                      t.expect(wrong > 800 && wrong < 1200, "1000 of 100000 expected");
                  });
              })
        .test("disjoint sets and sums",
              [](TestContext& t) {
                  t.with(DisjointSets::make(6), "make gives a value", [&](auto sets) {
                      t.expect(sets.unite(0, 3) == true && sets.unite(3, 5) == true && sets.unite(5, 0) == false, "unite");
                      t.expect(sets.sets() == std::vector<std::vector<std::size_t>>{{0, 3, 5}, {1}, {2}, {4}}, "sets");
                      t.expect(sets.together(0, 5) == true && sets.set_size(5) == 3U && !sets.unite(0, 6), "sizes");
                  });
                  t.with(FenwickTree::from(std::vector<std::int64_t>{3, 1, 4, 1, 5, 9, 2, 6}), "from gives a value", [&](auto tree) {
                      t.expect(tree.prefix_sum(8) == 31 && tree.range_sum(2, 5) == 10, "sums");
                      t.expect(tree.add(4, -5).has_value() && tree.prefix_sum(5) == 9, "change");
                      t.expect(tree.count_reaching(9) == 4 && tree.count_reaching(27) == 9, "search by sum");
                      t.expect(!tree.add(8, 1) && !tree.prefix_sum(9) && !tree.range_sum(3, 2), "range");
                      t.expect(tree.add(0, std::numeric_limits<std::int64_t>::max()) == std::unexpected(MathError::overflow) &&
                                   tree.prefix_sum(8) == 26, "overflow changes nothing");
                  });
                  const auto join = [](const std::string& a, const std::string& b) { return a + b; };
                  SegmentTree<std::string, decltype(join)> text({"a", "b", "c", "d", "e"}, "", join);
                  t.expect(text.product(1, 4) == "bcd" && text.product(2, 2) == "" && !text.product(3, 6), "an order that matters");
                  t.expect(text.set(2, "X").has_value() && text.product(0, 5) == "abXde" && !text.set(5, ""), "set");
              })
        .test("digital trees and coalesced lists",
              [](TestContext& t) {
                  DigitalSearchTree tree;
                  constexpr std::uint64_t kTop = std::uint64_t{1} << 63;
                  // The first key is the root; the others go by their bits.
                  t.expect(tree.insert(5) && tree.insert(kTop) && tree.insert(1) && tree.insert(3) && !tree.insert(5) && tree.valid(), "insert");
                  t.expect(tree.probes(5) == 1 && tree.probes(kTop) == 2 && tree.probes(1) == 2 && tree.probes(3) == 3 && tree.probes(0) == 3, "probes");
                  t.expect(tree.erase(5) && !tree.erase(5) && tree.probes(3) == 1 && tree.elements() == std::vector<std::uint64_t>{1, 3, kTop}, "a leaf takes the place of the root");
                  for (std::uint64_t i = 0; i < 70; ++i) {
                      tree.insert(i == 64 ? 0 : i > 64 ? i : std::uint64_t{1} << i);
                  }
                  t.expect(tree.valid() && tree.probes(0) <= 65, "a long path");
                  CoalescedHashSet<int, SameHash> list;
                  for (int i = 0; i < 20; ++i) {
                      list.insert(i);
                  }
                  const auto all_probes = [&] { return list.elements() | std::views::transform([&](int i) { return list.probes(i); }) | std::ranges::to<std::set<std::size_t>>(); };
                  t.expect(list.valid() && all_probes().size() == 20 && *all_probes().rbegin() == 20 && list.erase(10) && all_probes().size() == 19 && *all_probes().rbegin() == 19 && list.valid(), "one list");
                  // Even a full table needs few probes: the analysis gives 1.69 for a hit and 1.79 for a miss.
                  CoalescedHashSet<int> full;
                  for (int i = 0; i < 4096; ++i) {
                      full.insert(i);
                  }
                  double hit = 0;
                  double miss = 0;
                  for (int i = 0; i < 4096; ++i) {
                      hit += full.probes(i) / 4096.0;
                      miss += full.probes(-1 - i) / 4096.0;
                  }
                  t.expect(full.capacity() == 4096 && std::abs(hit - 1.69) < 0.05 && std::abs(miss - 1.79) < 0.07, std::format("a full table: {} {}", hit, miss));
              })
        .test("limits",
              [](TestContext& t) {
                  constexpr std::size_t kHuge = std::numeric_limits<std::size_t>::max();
                  t.expect_that(FenwickTree::make(3), [&](const auto& value) {
                      return !DisjointSets::make(kHuge) && !FenwickTree::make(kHuge) && value.prefix_sum(3) == 0;
                  }, "elements");
                  // 57.5e9 bits, more than 32 bits count.
                  t.expect(bloom_plan(4'000'000'000, 0.001).has_value() == (sizeof(std::size_t) > 4), "plan");
                  t.expect(!BloomFilter<int>::make({.bits = kHuge, .hashes = 1}) && !BloomFilter<int>::make({.bits = 1, .hashes = kHuge}), "filter");
                  t.with(BTree<int>::make(kHuge), "make gives a value", [&](auto wide) {
                      t.expect(wide.insert(1) && wide.insert(2) && wide.erase(1) && wide.valid(), "an order that no node reaches");
                  });
                  // The two numbers are the same as doubles.
                  constexpr std::int64_t kFar = std::int64_t{1} << 60;
                  t.expect(interpolation_search(std::vector<std::int64_t>{kFar, kFar + 1}, kFar + 1).position == 1U, "close neighbours");
                  // A key much longer than any stack is deep.
                  const std::string key(1'000'000, 'x');
                  TernarySearchTree tree;
                  t.expect(tree.insert(key) && tree.contains(key) && tree.valid() && tree.matching(key).size() == 1 && tree.elements().front() == key &&
                               tree.erase(key) && tree.size() == 0 && tree.valid(), "a long key");
                  t.with(FenwickTree::from(std::vector<std::int64_t>{-5, -5, 1}), "from gives a value", [&](auto falling) {
                      t.expect(falling.count_reaching(std::numeric_limits<std::int64_t>::max()) == 4, "negative values");
                  });
              })
        .test("priority queues",
              [](TestContext& t) {
                  FibonacciHeap<int> heap;
                  const auto five = heap.push(5);
                  const auto nine = heap.push(9);
                  heap.push(7);
                  t.expect(heap.decrease(nine, 1).has_value() && heap.pop() == 1 && heap.pop() == 5, "decrease");
                  t.expect(!heap.decrease(nine, 0) && !heap.decrease(five, 0), "popped");
                  heap.push(3);
                  t.expect(!heap.decrease(five, 0) && heap.size() == 2, "the node is in use again, the handle is not good");
                  PairingHeap<int, std::greater<>> greatest;
                  const auto two = greatest.push(2);
                  greatest.push(4);
                  t.expect(!greatest.decrease(two, 1) && greatest.decrease(two, 6).has_value() && greatest.top() == 6, "another order");
                  LeftistHeap<int> a;
                  LeftistHeap<int> b;
                  a.push(4);
                  b.push(2);
                  b.push(8);
                  a.merge(b);
                  a.merge(a);
                  t.expect(a.size() == 3 && b.size() == 0 && a.pop() == 2 && a.pop() == 4 && a.pop() == 8 &&
                               a.pop() == std::unexpected(MathError::domain_error), "merge");
                  BinomialHeap<int> c;
                  for (const int i : {6, 3, 9, 1, 7}) {
                      c.push(i);
                  }
                  t.expect(c.valid() && c.pop() == 1 && c.pop() == 3 && c.valid() && c.size() == 3, "binomial");
              })
        .test("hash tables",
              [](TestContext& t) {
                  // All keys with one address: the k-th one is found after k looks.
                  const auto same = [&](auto set, std::string_view name) {
                      bool all = true;
                      for (int i = 0; i < 5; ++i) {
                          all = set.insert(i) && !set.insert(i) && all;
                      }
                      all = all && set.size() == 5 && set.valid() && !set.contains(9) && set.erase(1) && !set.erase(1) && !set.contains(1) && set.contains(4) && set.valid();
                      auto rest = set.elements();
                      std::ranges::sort(rest);
                      t.expect(all && rest == std::vector<int>{0, 2, 3, 4}, name);
                      return set;
                  };
                  const auto chained = same(ChainedHashSet<int, SameHash>{}, "chained");
                  t.expect(chained.longest_chain() == 4, "one list");
                  auto twice = same(DoubleHashingSet<int, SameHash>{}, "double hashing");
                  t.expect(twice.probes(0) == 1 && twice.probes(4) == 5 && twice.insert(7) && twice.probes(7) == 2 && twice.valid(), "the mark of 1 takes the next key");
                  auto robin = same(RobinHoodSet<int, SameHash>{}, "Robin Hood");
                  std::vector<std::size_t> looks;
                  for (const int i : {0, 2, 3, 4}) {
                      looks.push_back(robin.probes(i));
                  }
                  std::ranges::sort(looks);
                  t.expect(looks == std::vector<std::size_t>{1, 2, 3, 4}, "no gap after an erasure");
                  // 8 slots hold 6 keys with double hashing and 7 with Robin Hood's rule.
                  t.expect(ascending(DoubleHashingSet<int>{}, 6).capacity() == 8 && ascending(DoubleHashingSet<int>{}, 7).capacity() == 16 && ascending(RobinHoodSet<int>{}, 7).capacity() == 8 && ascending(RobinHoodSet<int>{}, 8).capacity() == 16, "growth");
                  // 6.4: at a load of 3/4 a successful search looks -ln(1/4) / (3/4) = 1.848 times with double hashing and (1 + 4) / 2 = 2.5 times with
                  // steps of one, in whatever order the keys stand there.
                  const auto average = [](const auto& set, int n) {
                      std::size_t sum = 0;
                      for (int i = 0; i < n; ++i) {
                          sum += set.probes(i);
                      }
                      return static_cast<double>(sum) / n;
                  };
                  const auto doubled = ascending(DoubleHashingSet<int>{}, 3 << 14);
                  const auto linear = ascending(RobinHoodSet<int>{}, 3 << 14);
                  t.expect(doubled.capacity() == 1U << 16 && std::abs(average(doubled, 3 << 14) - 1.848) < 0.03 && linear.capacity() == 1U << 16 && std::abs(average(linear, 3 << 14) - 2.5) < 0.1, "looks at a load of 3/4");
                  // As many keys as lists: the longest list of 2^16 has about 8 or 9 keys.
                  const auto lists = ascending(ChainedHashSet<int>{}, 1 << 16);
                  t.expect(lists.size() == 1U << 16 && lists.valid() && lists.longest_chain() >= 6 && lists.longest_chain() <= 12, "lists");
              })
        .run();
}
