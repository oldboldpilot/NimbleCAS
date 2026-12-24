// Known answers for nimblecas.sorting. Sources: Knuth, The Art of Computer Programming, volume 3
// (the inversion table of 5.1.1, the polyphase distributions of 5.4.2, the table of sorting
// networks in 5.3.4); OEIS A001855 (binary insertion), A001768 (merge insertion), A003070
// (ceil(lg n!)), A006282 (merge exchange); Stober and Weiss, 2023, for the minimum comparisons of
// 16 to 18 elements.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.sorting;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Indices = std::vector<std::size_t>;

auto every_permutation(std::size_t n, const auto& visit) -> void {
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    do {
        visit(p);
    } while (std::ranges::next_permutation(p).found);
}

struct Person {
    std::string name;
    int age{};
    auto operator==(const Person&) const -> bool = default;
};

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.sorting")
        .test("order and projection",
              [](TestContext& t) {
                  const std::vector<Person> people{{"Ada", 36}, {"Bo", 20}, {"Cy", 36}, {"Di", 7}};
                  const std::vector<Person> want{{"Ada", 36}, {"Cy", 36}, {"Bo", 20}, {"Di", 7}};
                  auto v = people;
                  sorting::merge_sort(v, std::ranges::greater{}, &Person::age);
                  t.expect(v == want, "merge sort, oldest first, stable");
                  v = people;
                  sorting::insertion_sort(v, std::ranges::greater{}, &Person::age);
                  t.expect(v == want, "insertion");
                  t.expect(sorting::sorted_order(people, std::ranges::greater{}, &Person::age) ==
                               Indices{0, 2, 1, 3}, "sorted order");
                  std::array<int, 3> fixed{3, 1, 2};
                  sorting::heap_sort(fixed);
                  t.expect(fixed == std::array{1, 2, 3}, "an array");
                  std::vector<std::unique_ptr<int>> owned;
                  for (const int i : {5, 3, 4, 1, 2, 9, 8, 7, 6, 11, 10}) {
                      owned.push_back(std::make_unique<int>(i));
                  }
                  sorting::quick_sort(owned, {}, [](const auto& p) { return *p; });
                  t.expect(*owned.front() == 1 && *owned.back() == 11, "elements that only move");
              })
        .test("distribution sorts",
              [](TestContext& t) {
                  std::vector<std::uint32_t> v{503, 87, 512, 61, 908, 170, 897, 275,
                                               653, 426, 154, 509, 612, 677, 765, 703};
                  const std::vector<std::uint32_t> want{61,  87,  154, 170, 275, 426, 503, 509,
                                                        512, 612, 653, 677, 703, 765, 897, 908};
                  auto a = v;
                  t.expect(sorting::radix_sort(a, 5).has_value() && a == want, "radix");
                  a = v;
                  sorting::radix_exchange_sort(a);
                  t.expect(a == want, "radix exchange");
                  a = v;
                  t.expect(sorting::counting_sort(a, 909).has_value() && a == want, "counting");
                  a = v;
                  t.expect(sorting::counting_sort(a, 908) == std::unexpected(MathError::domain_error) &&
                               a == v, "a key out of range changes nothing");
                  t.expect(!sorting::radix_sort(a, 0) && !sorting::radix_sort(a, 17), "digits");
                  std::vector<double> d{0.5, 0.0, 0.999, 0.25};
                  t.expect(sorting::bucket_sort(d).has_value() &&
                               d == std::vector{0.0, 0.25, 0.5, 0.999}, "buckets");
                  std::vector<double> bad{0.5, 1.0};
                  t.expect(!sorting::bucket_sort(bad), "1 is outside");
                  bad[1] = std::numeric_limits<double>::quiet_NaN();
                  t.expect(!sorting::bucket_sort(bad), "NaN is outside");
              })
        .test("gap sequences",
              [](TestContext& t) {
                  t.expect(sorting::halving_gaps(16) == Indices{8, 4, 2, 1}, "Shell");
                  t.expect(sorting::hibbard_gaps(20) == Indices{15, 7, 3, 1}, "Hibbard");
                  t.expect(sorting::ternary_gaps(100) == Indices{40, 13, 4, 1}, "(3^k-1)/2");
                  t.expect(sorting::pratt_gaps(13) == Indices{12, 9, 8, 6, 4, 3, 2, 1}, "Pratt");
                  t.expect(sorting::sedgewick_gaps(1000) ==
                               Indices{929, 505, 209, 109, 41, 19, 5, 1}, "Sedgewick");
                  t.expect(sorting::ciura_gaps(1600) ==
                               Indices{1577, 701, 301, 132, 57, 23, 10, 4, 1}, "Ciura");
                  std::vector<int> v{3, 1, 2};
                  t.expect(!sorting::shell_sort(v, Indices{2}) && !sorting::shell_sort(v, Indices{}) &&
                               !sorting::shell_sort(v, Indices{0, 1}), "gaps that do not sort");
              })
        .test("fewest comparisons",
              [](TestContext& t) {
                  const std::vector<std::uint64_t> insertion{0, 0, 1, 3, 5, 8, 11, 14, 17, 21, 25, 29, 33};
                  const std::vector<std::uint64_t> merge_insertion{
                      0, 0, 1, 3, 5, 7, 10, 13, 16, 19, 22, 26, 30, 34, 38, 42, 46, 50, 54, 58, 62, 66, 71};
                  const std::vector<std::uint64_t> bound{0,  0,  1,  3,  5,  7,  10, 13,
                                                         16, 19, 22, 26, 29, 33, 37, 41};
                  for (std::size_t n = 0; n < insertion.size(); ++n) {
                      t.with(sorting::binary_insertion_comparisons(n), "binary_insertion_comparisons gives a value", [&](const auto& value) {
                          t.expect_eq(value, insertion[n], "B(n)");
                      });
                  }
                  for (std::size_t n = 0; n < merge_insertion.size(); ++n) {
                      t.with(sorting::merge_insertion_comparisons(n), "merge_insertion_comparisons gives a value", [&](const auto& value) {
                          t.expect_eq(value, merge_insertion[n], "F(n)");
                      });
                      t.with(sorting::minimum_comparisons(n), "minimum_comparisons gives a value", [&](const auto& value) {
                          t.expect_eq(value, merge_insertion[n], "S(n)");
                      });
                  }
                  for (std::size_t n = 0; n < bound.size(); ++n) {
                      t.with(sorting::comparison_lower_bound(n), "comparison_lower_bound gives a value", [&](const auto& value) {
                          t.expect_eq(value, bound[n], "ceil(lg n!)");
                      });
                  }
                  // lg 1000! = 8529.398...
                  t.with(sorting::comparison_lower_bound(1000), "comparison_lower_bound gives a value", [&](const auto& value) {
                      t.expect_eq(value, 8530U, "ceil(lg 1000!)");
                  });
                  t.expect(sorting::minimum_comparisons(23) == std::unexpected(MathError::not_implemented), "open");
                  t.expect(sorting::comparison_lower_bound(5001) == std::unexpected(MathError::overflow), "limit");
              })
        .test("merge insertion attains its bound",
              [](TestContext& t) {
                  for (std::size_t n = 1; n <= 7; ++n) {
                      std::uint64_t worst = 0;
                      bool sorted = true;
                      every_permutation(n, [&](const std::vector<int>& p) {
                          const auto run = sorting::measure(
                              p, [](auto& r, auto less) { sorting::merge_insertion_sort(r, less); });
                          worst = std::max(worst, run.work.comparisons);
                          sorted = sorted && std::ranges::is_sorted(run.values);
                      });
                      t.expect(sorted, "sorted");
                      t.with(sorting::minimum_comparisons(n), "minimum_comparisons gives a value", [&](const auto& value) {
                          t.expect_eq(worst, value, "worst case is S(n)");
                      });
                  }
              })
        .test("work of the simple sorts",
              [](TestContext& t) {
                  const std::vector<int> down{6, 5, 4, 3, 2, 1};
                  const auto selection = sorting::measure(
                      down, [](auto& r, auto less) { sorting::selection_sort(r, less); });
                  t.expect(selection.work == sorting::WorkCount{.comparisons = 15, .moves = 9},
                           "selection: n(n-1)/2 comparisons, 3 exchanges");
                  const auto insertion = sorting::measure(
                      down, [](auto& r, auto less) { sorting::insertion_sort(r, less); });
                  t.expect(insertion.work == sorting::WorkCount{.comparisons = 15, .moves = 25},
                           "insertion: 15 inversions, and 2 more moves for each element");
                  const auto natural = sorting::measure(
                      std::vector{1, 2, 3, 4, 5},
                      [](auto& r, auto less) { sorting::natural_merge_sort(r, less); });
                  t.expect(natural.work == sorting::WorkCount{.comparisons = 4, .moves = 0},
                           "one run needs n - 1 comparisons");
              })
        .test("selection",
              [](TestContext& t) {
                  std::vector<int> v{7, 1, 5, 3, 9, 8, 2};
                  t.with(sorting::quick_select(v, 3), "quick_select gives a value", [&](const auto& value) {
                      t.expect_eq(value, 5, "median");
                  });
                  t.with(sorting::median_of_medians_select(v, 0), "median_of_medians_select gives a value", [&](const auto& value) {
                      t.expect_eq(value, 1, "least");
                  });
                  t.expect(!sorting::quick_select(v, 7) && !sorting::median_of_medians_select(v, 7), "rank");
                  t.expect(sorting::min_and_max(v) == std::pair{1, 9}, "extremes");
                  t.expect(sorting::least_two(v) == std::pair{1, 2}, "two least");
                  const std::vector<int> none;
                  t.expect(!sorting::min_and_max(none) && !sorting::least_two(none), "empty");
                  // The worst over all orders of 6: 6 - 2 + 3 and 9 - 2.
                  std::uint64_t two = 0;
                  std::uint64_t both = 0;
                  every_permutation(6, [&](const std::vector<int>& p) {
                      two = std::max(two, sorting::measure(p, [](auto& r, auto less) {
                                              static_cast<void>(sorting::least_two(r, less));
                                          }).work.comparisons);
                      both = std::max(both, sorting::measure(p, [](auto& r, auto less) {
                                                static_cast<void>(sorting::min_and_max(r, less));
                                            }).work.comparisons);
                  });
                  t.expect_eq(two, 7U, "n - 2 + ceil(lg n)");
                  t.expect_eq(both, 7U, "3n/2 - 2");
              })
        .test("merging",
              [](TestContext& t) {
                  t.expect(sorting::binary_merge(std::vector{2, 5}, std::vector{1, 2, 3, 9}) ==
                               std::vector{1, 2, 2, 3, 5, 9}, "binary merge");
                  t.expect(sorting::k_way_merge(std::vector<std::vector<int>>{{87, 503}, {}, {170, 908}, {154, 426, 653}, {612}}) ==
                               std::vector{87, 154, 170, 426, 503, 612, 653, 908}, "five runs");
                  t.expect(sorting::k_way_merge(std::vector<std::vector<int>>{}).empty(), "no runs");
                  // By hand, with room for 3.
                  t.expect(sorting::replacement_selection(std::vector{5, 1, 4, 2, 3, 9, 0, 6}, 3) ==
                               std::vector<std::vector<int>>{{1, 2, 3, 4, 5, 6, 9}, {0}}, "runs");
                  t.expect(!sorting::replacement_selection(std::vector{1}, 0), "no memory");
              })
        .test("polyphase",
              [](TestContext& t) {
                  const std::vector<std::vector<std::uint64_t>> levels{
                      {1, 0, 0, 0, 0}, {1, 1, 1, 1, 1}, {2, 2, 2, 2, 1},
                      {4, 4, 4, 3, 2}, {8, 8, 7, 6, 4}, {16, 15, 14, 12, 8}};
                  for (std::size_t l = 0; l < levels.size(); ++l) {
                      t.expect(sorting::polyphase_distribution(l, 6) == levels[l], "six tapes");
                  }
                  // Three tapes: consecutive Fibonacci numbers, F(93) being the last below 2^64.
                  t.expect_that(sorting::polyphase_distribution(92, 3), [&](const auto& value) { return value.front() == 12200160415121876738U; }, "F(93)");
                  t.expect(sorting::polyphase_distribution(93, 3) == std::unexpected(MathError::overflow), "F(94)");
                  t.expect(!sorting::polyphase_distribution(1, 2), "two tapes");
                  std::vector<std::vector<int>> runs;
                  for (int i = 33; i-- > 0;) {
                      runs.push_back({i, i + 40});
                  }
                  t.with(sorting::polyphase_merge(runs, 6), "polyphase_merge gives a value", [&](const auto& merged) {
                      t.expect(std::ranges::is_sorted(merged.values) && merged.values.size() == 66, "sorted");
                      t.expect(merged.phases == 4 && merged.dummy_runs == 0, "33 runs are level 4");
                  });
                  t.expect_that(sorting::external_sort(std::vector{3, 1, 2}, {.memory = 1, .tapes = 3}), [&](const auto& value) {
                      return value .values == std::vector{1, 2, 3};
                  }, "external");
                  t.expect(!sorting::external_sort(std::vector{3}, {.memory = 1, .tapes = 2}), "tapes");
              })
        .test("networks",
              [](TestContext& t) {
                  const std::vector<std::size_t> batcher{0,  0,  1,  3,  5,  9,  12, 16, 19,
                                                         26, 31, 37, 41, 48, 53, 59, 63};
                  for (std::size_t n = 0; n < batcher.size(); ++n) {
                      t.with(sorting::merge_exchange_network(n), "merge_exchange_network gives a value", [&](const auto& network) {
                          t.expect_eq(network.comparators.size(), batcher[n], "merge exchange");
                          t.expect(sorting::sorts_everything(network) == true, "it sorts");
                      });
                      t.expect_that(sorting::bitonic_network(n).and_then([&](const auto& value) { return sorting::sorts_everything(value); }), [&](const auto& got) {
                          return got;
                      }, "bitonic");
                      t.expect_that(sorting::odd_even_transposition_network(n).and_then([&](const auto& value) { return sorting::sorts_everything(value); }), [&](const auto& got) {
                          return got;
                      }, "transposition");
                  }
                  const std::vector<std::size_t> least{0, 0, 1, 3, 5, 9, 12, 16, 19, 25, 29};
                  for (std::size_t n = 0; n < least.size(); ++n) {
                      t.with(sorting::optimal_network(n), "optimal_network gives a value", [&](const auto& network) {
                          t.expect_eq(network.comparators.size(), least[n], "fewest");
                          t.expect(sorting::sorts_everything(network) == true, "the best networks sort");
                      });
                  }
                  t.expect(sorting::optimal_network(11) == std::unexpected(MathError::not_implemented), "11 lines");
                  // Sixteen lines: ten steps, and 80 comparators for the bitonic sorter.
                  t.with(sorting::merge_exchange_network(16).and_then([&](const auto& value) { return sorting::network_depth(value); }), "merge_exchange_network gives a value", [&](const auto& got) {
                      t.expect_eq(got, 10U, "depth");
                  });
                  t.with(sorting::bitonic_network(16), "bitonic_network gives a value", [&](const auto& value) {
                      t.expect_eq(value.comparators.size(), 80U, "bitonic size");
                  });
                  t.with(sorting::bitonic_network(16).and_then([&](const auto& value) { return sorting::network_depth(value); }), "bitonic_network gives a value", [&](const auto& got) {
                      t.expect_eq(got, 10U, "depth");
                  });
                  t.with(sorting::merge_exchange_network(8), "merge_exchange_network gives a value", [&](auto broken) {
                      broken.comparators.pop_back();
                      t.expect(sorting::sorts_everything(broken) == false, "18 comparators do not sort 8");
                      broken.comparators.push_back({3, 8});
                      t.expect(!sorting::network_depth(broken) && !sorting::sorts_everything(broken), "a line too many");
                  });
                  t.expect_that(sorting::merge_exchange_network(25), [&](const auto& value) {
                      return sorting::sorts_everything(value) == std::unexpected(MathError::not_implemented);
                  }, "2^25 inputs");
                  t.expect(!sorting::merge_exchange_network(4097), "limit");
              })
        .test("cascade merge",
              [](TestContext& t) {
                  using Runs = std::vector<std::uint64_t>;
                  t.expect(sorting::cascade_distribution(5, 6) == Runs{190, 175, 146, 105, 55} && sorting::cascade_distribution(2, 6) == Runs{5, 4, 3, 2, 1}, "six tapes");
                  t.expect(sorting::cascade_distribution(7, 3) == sorting::polyphase_distribution(7, 3), "with three tapes it is the polyphase merge");
                  std::vector<std::vector<int>> runs;
                  for (int i = 0; i < 671; ++i) {
                      runs.push_back({i * 37 % 671});
                  }
                  t.with(sorting::cascade_merge(runs, 6), "cascade_merge gives a value", [&](const auto& done) {
                      t.expect(done.phases == 5 && done.dummy_runs == 0 && std::ranges::equal(done.values, std::views::iota(0, 671)), "671 runs in five passes");
                      t.expect(done.elements_moved < 5 * 671, "the last tape of a pass is not copied");
                  });
                  t.expect(!sorting::cascade_layout(3, 2) && sorting::cascade_merge(runs, 5000) == std::unexpected(MathError::overflow) &&
                               sorting::cascade_layout(std::size_t{1} << 25, 3) == std::unexpected(MathError::overflow) && !sorting::cascade_distribution(1000, 6), "refused");
              })
        .test("limits",
              [](TestContext& t) {
                  constexpr std::size_t kHuge = std::numeric_limits<std::size_t>::max();
                  const auto refused = std::unexpected(MathError::overflow);
                  std::vector<int> v{2, 1};
                  t.expect(sorting::counting_sort(v, kHuge) == refused && v == std::vector<int>{2, 1}, "keys");
                  t.expect(sorting::polyphase_distribution(1, kHuge) == refused && !sorting::polyphase_layout(1, kHuge) &&
                               !sorting::polyphase_layout(kHuge, 3) && !sorting::external_sort(v, {.memory = 1, .tapes = kHuge}), "tapes");
                  const sorting::Network wide{.lines = kHuge, .comparators = {{0, 1}}};
                  t.expect(sorting::network_depth(wide) == refused && sorting::sorts_everything(wide) == refused, "lines");
              })
        .test("inversions",
              [](TestContext& t) {
                  // 5 9 1 8 2 6 4 7 3 with table 2 3 6 4 0 2 2 1 0, counted here from 0.
                  const Indices p{4, 8, 0, 7, 1, 5, 3, 6, 2};
                  const Indices table{2, 3, 6, 4, 0, 2, 2, 1, 0};
                  t.expect_that(sorting::inversion_table(p), [&](const auto& value) { return value == table; }, "table");
                  t.expect_that(sorting::from_inversion_table(table), [&](const auto& value) { return value == p; }, "back");
                  t.expect_eq(sorting::count_inversions(p), 20U, "their sum");
                  t.expect_eq(sorting::major_index(p), 2U + 4U + 6U + 8U, "descents at 2, 4, 6, 8");
                  t.expect(!sorting::inversion_table(Indices{0, 0}) && !sorting::from_inversion_table(Indices{0, 1}),
                           "bad input");
                  // Inversions and index have the same distribution (MacMahon).
                  std::map<std::uint64_t, int> by_inversions;
                  std::map<std::uint64_t, int> by_index;
                  every_permutation(6, [&](const std::vector<int>& q) {
                      ++by_inversions[sorting::count_inversions(q)];
                      ++by_index[sorting::major_index(q)];
                  });
                  t.expect(by_inversions == by_index && by_inversions[7] == 101, "720 permutations");
              })
        .test("sorts by name",
              [](TestContext& t) {
                  // The sixteen keys of Knuth's examples in 5.2; bubble sort makes 9 passes and 41 exchanges on them.
                  const std::vector<int> keys{503, 87, 512, 61, 908, 170, 897, 275, 653, 426, 154, 509, 612, 677, 765, 703};
                  const std::vector<int> want{61, 87, 154, 170, 275, 426, 503, 509, 512, 612, 653, 677, 703, 765, 897, 908};
                  const auto bubble = sorting::measure(keys, [](auto& r, auto less) { sorting::bubble_sort(r, less); });
                  t.expect(bubble.values == want && bubble.work.comparisons == 75, "bubble sort");
                  t.expect(sorting::measure(want, [](auto& r, auto less) { sorting::bubble_sort(r, less); }).work.comparisons == 15, "one pass over sorted keys");
                  const auto check = [&](std::string_view name, auto sort, bool stable) {
                      auto v = keys;
                      sort(v);
                      std::vector<int> none;
                      sort(none);
                      bool all = v == want && none.empty();
                      every_permutation(6, [&](std::vector<int> p) {
                          sort(p);
                          all = all && std::ranges::is_sorted(p);
                      });
                      std::vector<std::pair<int, int>> marked;
                      for (int i = 0; i < 100; ++i) {
                          marked.emplace_back(i * 37 % 5, i);
                      }
                      sort(marked, std::ranges::greater{}, &std::pair<int, int>::first);
                      all = all && std::ranges::is_sorted(marked, std::ranges::greater{}, &std::pair<int, int>::first);
                      const auto in_place = [](const auto& a, const auto& b) { return a.first != b.first || a.second < b.second; };
                      t.expect(all && (!stable || std::ranges::adjacent_find(marked, std::not_fn(in_place)) == marked.end()), name);
                  };
                  check("bubble sort, stable", [](auto& r, auto... order) { sorting::bubble_sort(r, order...); }, true);
                  check("binary insertion, stable", [](auto& r, auto... order) { sorting::binary_insertion_sort(r, order...); }, true);
                  check("bottom-up heapsort", [](auto& r, auto... order) { sorting::bottom_up_heap_sort(r, order...); }, false);
                  check("merging in place, stable", [](auto& r, auto... order) { sorting::in_place_merge_sort(r, order...); }, true);
                  // A001855: 11 comparisons at most for 6 elements, and some order needs them.
                  std::uint64_t most = 0;
                  every_permutation(6, [&](const std::vector<int>& p) { most = std::max<std::uint64_t>(most, sorting::measure(p, [](auto& r, auto less) { sorting::binary_insertion_sort(r, less); }).work.comparisons); });
                  t.expect(most == 11, "binary insertion of 6");
                  // Wegener: the holes that go down to a leaf save nearly half of the 2 n lg n comparisons.
                  std::vector<int> many(4096);
                  std::ranges::generate(many, [x = 1U]() mutable { return static_cast<int>((x = x * 69069 + 1) >> 8); });
                  const auto plain = sorting::measure(many, [](auto& r, auto less) { sorting::heap_sort(r, less); }).work.comparisons;
                  const auto lower = sorting::measure(many, [](auto& r, auto less) { sorting::bottom_up_heap_sort(r, less); }).work.comparisons;
                  t.expect(lower < 4096 * 13 && plain > 4096 * 20, "comparisons of the two heapsorts");
              })
        .test("an order and a network applied",
              [](TestContext& t) {
                  std::vector<char> letters{'a', 'b', 'c', 'd'};
                  t.expect(sorting::rearrange(letters, Indices{2, 0, 3, 1}).has_value() && letters == std::vector<char>{'c', 'a', 'd', 'b'}, "one cycle");
                  const auto refused = std::unexpected(MathError::domain_error);
                  t.expect(sorting::rearrange(letters, Indices{0, 1, 2, 2}) == refused && sorting::rearrange(letters, Indices{0, 1, 2}) == refused && sorting::rearrange(letters, Indices{0, 1, 2, 4}) == refused && letters == std::vector<char>{'c', 'a', 'd', 'b'}, "no permutation, no change");
                  // The best network for four lines (5.3.4), and its first four comparators.
                  sorting::Network network{.lines = 4, .comparators = {{0, 1}, {2, 3}, {0, 2}, {1, 3}}};
                  std::vector<int> v{4, 1, 3, 2};
                  t.expect(sorting::run_network(network, v).has_value() && v == std::vector<int>{1, 3, 2, 4}, "the middle is still open");
                  network.comparators.push_back({1, 2});
                  t.expect(sorting::run_network(network, v).has_value() && v == std::vector<int>{1, 2, 3, 4} && sorting::run_network(network, v, std::ranges::greater{}).has_value() && v == std::vector<int>{4, 3, 2, 1}, "sorted, both ways");
                  std::vector<int> three{3, 2, 1};
                  t.expect(sorting::run_network(network, three) == refused && three == std::vector<int>{3, 2, 1}, "another number of lines");
              })
        .run();
}
