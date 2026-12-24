// Known answers for nimblecas.classic_algorithms. Sources: OEIS A000081 and A000055 (numbers of
// rooted and free trees), A006257 and A032434 (Josephus), A002326 (shuffles), the magic squares of
// Lo Shu and of Conway's method for order 6, Tarry's theorem on the 36 officers, and the Huffman
// code of the letter counts 45, 13, 12, 16, 9, 5 in the textbook of Cormen et al.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.classic_algorithms;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::classic;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The value in a result that may also be "none", which is an error here.
auto present(const auto& result) {
    return result.and_then([](const auto& found) {
        using Found = std::remove_cvref_t<decltype(*found)>;
        return found ? Result<Found>{*found} : make_error<Found>(MathError::undefined_value);
    });
}

auto cyclic(std::size_t n) -> Square {
    Square s(n, std::vector<std::uint64_t>(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            s[i][j] = (i + j) % n;
        }
    }
    return s;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.classic_algorithms")
        .test("binary trees",
              [](TestContext& t) {
                  // 0 with the children 1 and 2; 3 is the right child of 1.
                  const BinaryTree tree{.left = {1, {}, {}, {}}, .right = {2, 3, {}, {}}, .root = 0};
                  t.expect(preorder(tree) == Indices{0, 1, 3, 2}, "preorder");
                  t.expect(inorder(tree) == Indices{1, 3, 0, 2}, "inorder");
                  t.expect(postorder(tree) == Indices{3, 1, 2, 0}, "postorder");
                  t.expect(level_order(tree) == Indices{0, 1, 2, 3}, "level order");
                  t.expect(tree_from_orders(Indices{0, 1, 3, 2}, Indices{1, 3, 0, 2}) == tree, "from two orders");
                  t.expect(!tree_from_orders(Indices{0, 1, 2}, Indices{2, 0, 1}) && !tree_from_orders(Indices{0, 0}, Indices{0, 0}), "no such tree");
                  t.expect(!is_tree({.left = {0}, .right = {{}}, .root = 0}) && !is_tree({.left = {{}}, .right = {{}}, .root = {}}), "no trees");
                  t.expect(tree.size() == 4 && same_shape(tree, {.left = {1, 3, {}, {}}, .right = {2, {}, {}, {}}, .root = 0}) == false, "shapes");
              })
        .test("threads",
              [](TestContext& t) {
                  ThreadedTree tree;
                  t.expect(tree.insert_left(9) == 0 && tree.insert_left(0) == 1 && tree.insert_right(1) == 2 && tree.insert_right(0) == 3, "insert");
                  t.expect_that(zip_results(tree.next(1), tree.next(2), tree.previous(3), tree.next(3)), [&](const auto& made) {
                      const auto& [first, second, third, fourth] = made;
                      return tree.first() == Link{1} && first == Link{2} && second == Link{0} && third == Link{0} && !fourth;
                  }, "walk");
                  t.expect(tree.insert_right(1) == 4, "between");
                  t.expect_that(zip_results(tree.next(1), tree.previous(2)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == Link{4} && second == Link{4};
                  }, "between");
                  t.expect(!tree.next(5) && !tree.insert_left(7) && tree.size() == 5, "refused");
              })
        .test("forests",
              [](TestContext& t) {
                  const Forest forest{.roots = {0, 3}, .children = {{1, 2}, {}, {}, {4}, {}}};
                  t.with(to_binary_tree(forest), "to_binary_tree gives a value", [&](const auto& tree) {
                      t.expect(tree.left == std::vector<Link>{1, {}, {}, 4, {}} && tree.right == std::vector<Link>{3, 2, {}, {}, {}}, "correspondence");
                      t.expect(to_forest(tree) == forest && preorder(forest) == Indices{0, 1, 2, 3, 4} && postorder(forest) == Indices{1, 2, 0, 4, 3}, "orders");
                  });
                  t.expect(!to_binary_tree({.roots = {0}, .children = {{0}}}), "no forest");
                  t.expect_that(zip_results(forest_isomorphism(forest, {.roots = {4, 2}, .children = {{}, {}, {1, 0}, {}, {3}}}), forest_isomorphism(forest, {.roots = {0}, .children = {{1, 4}, {2, 3}, {}, {}, {}}})), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.has_value() && !second;
                  }, "isomorphism");
                  t.expect_that(zip_results(free_tree_isomorphism(4, {{0, 1}, {1, 2}, {2, 3}}, {{2, 0}, {0, 3}, {3, 1}}), free_tree_isomorphism(4, {{0, 1}, {1, 2}, {2, 3}}, {{0, 1}, {0, 2}, {0, 3}})), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.has_value() && !second;
                  }, "path and star");
                  t.expect(!free_tree_isomorphism(4, {{0, 1}, {1, 2}, {2, 0}}, {{0, 1}, {0, 2}, {0, 3}}) && !free_tree_isomorphism(0, {}, {}) &&
                               !free_tree_isomorphism(3, {{0, 0}, {0, 1}}, {{0, 1}, {1, 2}}), "no tree");
              })
        .test("Huffman codes",
              [](TestContext& t) {
                  const std::vector<std::uint64_t> weights{45, 13, 12, 16, 9, 5};
                  t.with(huffman_code(weights), "huffman_code gives a value", [&](const auto& code) {
                      t.expect(code.cost == 224 && code.words.front() == Indices{0} && code.words.back() == Indices{1, 1, 1, 1}, "letters");
                      t.expect(encode(code, Indices{5, 0, 3}).and_then([&](const auto& value) { return decode(code, value); }) == Indices{5, 0, 3} && !decode(code, Indices{1, 1}) && !encode(code, Indices{6}), "round trip");
                  });
                  t.expect_that(huffman_code(std::vector<std::uint64_t>{1, 1, 1, 1}, 3), [&](const auto& value) {
                      return value.cost == 6;
                  }, "two of the first three digits stay short");
                  t.expect_that(huffman_code(std::vector<std::uint64_t>{7}), [&](const auto& value) {
                      return value.words == std::vector<Indices>{{}} && !huffman_code({}) && !huffman_code(weights, 1);
                  }, "edges");
                  t.expect(huffman_code(std::vector<std::uint64_t>{~0ULL, 1}) == std::unexpected(MathError::overflow), "overflow");
              })
        .test("storage",
              [](TestContext& t) {
                  const auto run = [](FitPolicy policy) {  // holes 0-9, 20-24, 40-99
                      FitPool pool(100, policy);
                      for (const std::size_t size : {10, 10, 5, 15}) {
                          (void)pool.allocate(size);
                      }
                      (void)pool.release(0);
                      (void)pool.release(20);
                      return pool.allocate(4);
                  };
                  t.expect(run(FitPolicy::first_fit) == 0 && run(FitPolicy::best_fit) == 20 && run(FitPolicy::worst_fit) == 40 && run(FitPolicy::next_fit) == 40, "policies");
                  FitPool pool(10, FitPolicy::first_fit);
                  t.expect(pool.allocate(11) == std::unexpected(MathError::overflow) && !pool.allocate(0) && !pool.release(0) && pool.valid() && pool.in_use() == 0, "refused");
                  t.expect(pool.holes() == std::vector<Block>{{.start = 0, .size = 10}}, "one hole");
                  t.with(BuddyPool::make(4), "make gives a value", [&](auto buddies) {
                      const auto first = buddies.allocate(3);  // the order counts
                      const auto second = buddies.allocate(1);
                      const auto third = buddies.allocate(8);
                      const auto starts = [](std::size_t at) { return [at](const Block& block) { return block.start == at; }; };
                      t.expect(first == Block{.start = 0, .size = 4}, "buddies").expect_that(second, starts(4), "buddies").expect_that(third, starts(8), "buddies");
                      t.expect(buddies.holes() == std::vector<Block>{{.start = 5, .size = 1}, {.start = 6, .size = 2}} && buddies.in_use() == 13 && buddies.valid(), "holes");
                      t.expect(buddies.release(4).has_value() && buddies.release(0).has_value() && buddies.holes().size() == 1 && !buddies.release(0) && !BuddyPool::make(41), "joined");
                  });
              })
        .test("circles, decks and cycles",
              [](TestContext& t) {
                  t.expect(josephus_order(8, 4) == Indices{3, 7, 4, 1, 0, 2, 6, 5}, "8 men, each fourth");
                  t.expect(josephus_survivor(41, 3) == 30 && josephus_survivor(100, 2) == 72 && josephus_survivor(1ULL << 60, 2) == 0, "survivors");
                  t.expect(!josephus_order(3, 0) && !josephus_survivor(0, 1), "refused");
                  t.expect(shuffle_order(52, Shuffle::out) == 8 && shuffle_order(52, Shuffle::in) == 52 && !shuffle_order(5, Shuffle::in), "52 cards");
                  t.expect(perfect_shuffle(4, Shuffle::out) == Indices{0, 2, 1, 3} && perfect_shuffle(4, Shuffle::in) == Indices{2, 0, 3, 1}, "4 cards");
                  t.expect(shuffles_to_place(52, 6) == std::vector{Shuffle::in, Shuffle::in, Shuffle::out}, "Elmsley");
                  const auto f = [](std::uint64_t x) { return (x * x + 1) % 101; };  // 3 10 0 1 2 5 26 71 93 65 85 55 97 17 88 69 15 24 72 34 46 97
                  t.with(zip_results(floyd_cycle(std::uint64_t{3}, f), brent_cycle(std::uint64_t{3}, f)), "floyd_cycle and brent_cycle give values", [&](const auto& made) {
                      const auto& [floyd, brent] = made;
                      t.expect(floyd.start == 12 && floyd.length == 9 && brent.start == 12 && brent.length == 9, "x^2 + 1 modulo 101");
                      t.expect(brent.evaluations < floyd.evaluations && brent_cycle(0, [](int x) { return x + 1; }, 100) == std::unexpected(MathError::not_converged), "evaluations");
                  });
              })
        .test("squares",
              [](TestContext& t) {
                  t.expect(magic_square(3) == Square{{8, 1, 6}, {3, 5, 7}, {4, 9, 2}}, "order 3");
                  t.expect_that(magic_square(6), [&](const auto& value) { return value.front() == std::vector<std::uint64_t>{32, 29, 4, 1, 24, 21}; }, "order 6");
                  t.expect_that(magic_square(4), [&](const auto& value) {
                      return value.front() == std::vector<std::uint64_t>{16, 2, 3, 13} && !magic_square(2);
                  }, "order 4");
                  t.expect(is_magic_square({{2, 7, 6}, {9, 5, 1}, {4, 3, 8}}) && !is_magic_square({{1, 2}, {3, 4}}), "check");
                  t.expect(is_latin(cyclic(5)) && !is_latin({{0, 1}, {0, 1}}) && are_orthogonal(cyclic(3), {{0, 1, 2}, {2, 0, 1}, {1, 2, 0}}) == true, "Latin");
                  t.expect_that(orthogonal_latin_squares(9), [&](const auto& value) { return value.size() == 8 && !orthogonal_latin_squares(6); }, "order 9");
                  t.expect_that(zip_results(orthogonal_mate(cyclic(6)), orthogonal_mate(cyclic(4))), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return !first && !second;
                  }, "even cyclic squares have no mate");
                  const Square officers{{0, 1, 2, 3, 4, 5}, {1, 0, 3, 2, 5, 4}, {2, 4, 0, 5, 1, 3}, {3, 5, 1, 4, 0, 2}, {4, 2, 5, 0, 3, 1}, {5, 3, 4, 1, 2, 0}};
                  t.expect_that(orthogonal_mate(officers), [&](const auto& value) { return is_latin(officers) && !value; }, "36 officers");
                  t.expect_that(present(orthogonal_mate(cyclic(7))).and_then([&](const auto& value) { return are_orthogonal(cyclic(7), value); }), [&](const auto& got) {
                      return got && orthogonal_mate(cyclic(9), 5) == std::unexpected(MathError::not_converged);
                  }, "order 7");
              })
        .test("limits",
              [](TestContext& t) {
                  constexpr std::size_t kHuge = std::numeric_limits<std::size_t>::max();
                  const auto refused = std::unexpected(MathError::overflow);
                  t.expect(josephus_order(kHuge, 2) == refused && josephus_survivor(std::numeric_limits<std::uint64_t>::max(), 2) == refused &&
                               josephus_survivor(1ULL << 62, 1ULL << 63) == std::unexpected(MathError::not_converged), "circle");
                  t.expect(perfect_shuffle(kHuge - 1, Shuffle::in) == refused && shuffle_order(kHuge - 1, Shuffle::in) == refused, "deck");
                  t.expect(!free_tree_isomorphism(kHuge, {{0, 1}}, {{0, 1}}) && !is_latin(Square(300000)), "nothing is set aside for what is not there");
                  t.with(BuddyPool::make(5), "make gives a value", [&](auto buddies) {
                      t.expect(buddies.allocate(kHuge) == refused && !BuddyPool::make(kHuge) && !FitPool(kHuge, FitPolicy::best_fit).allocate(0), "storage");
                  });
              })
        .test("threads removed",
              [](TestContext& t) {
                  ThreadedTree tree;
                  t.expect(tree.to_tree() == BinaryTree{}, "empty");
                  // The root 0 with the children 1 and 3; 4 comes between 1 and its right child 2.
                  t.expect(tree.insert_left(0) == 0U && tree.insert_left(0) == 1U && tree.insert_right(1) == 2U && tree.insert_right(0) == 3U && tree.insert_right(1) == 4U, "insert");
                  const BinaryTree want{.left = {1, {}, {}, {}, {}}, .right = {3, 4, {}, {}, 2}, .root = 0};
                  t.expect(tree.to_tree() == want && ThreadedTree::from(want).transform([](const ThreadedTree& u) { return u.to_tree(); }) == want, "the links alone");
              })
        .run();
}
