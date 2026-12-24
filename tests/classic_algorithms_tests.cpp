// Known answers for nimblecas.classic_algorithms. Sources: OEIS A000081 and A000055 (numbers of
// rooted and free trees), A006257 and A032434 (Josephus), A002326 (shuffles), the magic squares of
// Lo Shu and of Conway's method for order 6, Tarry's theorem on the 36 officers, and the Huffman
// code of the letter counts 45, 13, 12, 16, 9, 5 in the textbook of Cormen et al.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.classic_algorithms;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::classic;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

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
                  t.expect(preorder(tree).value() == Indices{0, 1, 3, 2}, "preorder");
                  t.expect(inorder(tree).value() == Indices{1, 3, 0, 2}, "inorder");
                  t.expect(postorder(tree).value() == Indices{3, 1, 2, 0}, "postorder");
                  t.expect(level_order(tree).value() == Indices{0, 1, 2, 3}, "level order");
                  t.expect(tree_from_orders(Indices{0, 1, 3, 2}, Indices{1, 3, 0, 2}).value() == tree, "from two orders");
                  t.expect(!tree_from_orders(Indices{0, 1, 2}, Indices{2, 0, 1}) && !tree_from_orders(Indices{0, 0}, Indices{0, 0}), "no such tree");
                  t.expect(!is_tree({.left = {0}, .right = {{}}, .root = 0}) && !is_tree({.left = {{}}, .right = {{}}, .root = {}}), "no trees");
                  t.expect(tree.size() == 4 && !same_shape(tree, {.left = {1, 3, {}, {}}, .right = {2, {}, {}, {}}, .root = 0}).value(), "shapes");
              })
        .test("threads",
              [](TestContext& t) {
                  ThreadedTree tree;
                  t.expect(tree.insert_left(9).value() == 0 && tree.insert_left(0).value() == 1 && tree.insert_right(1).value() == 2 && tree.insert_right(0).value() == 3, "insert");
                  t.expect(tree.first() == Link{1} && tree.next(1).value() == Link{2} && tree.next(2).value() == Link{0} && tree.previous(3).value() == Link{0} && !tree.next(3).value(), "walk");
                  t.expect(tree.insert_right(1).value() == 4 && tree.next(1).value() == Link{4} && tree.previous(2).value() == Link{4}, "between");
                  t.expect(!tree.next(5) && !tree.insert_left(7) && tree.size() == 5, "refused");
              })
        .test("forests",
              [](TestContext& t) {
                  const Forest forest{.roots = {0, 3}, .children = {{1, 2}, {}, {}, {4}, {}}};
                  const auto tree = to_binary_tree(forest).value();
                  t.expect(tree.left == std::vector<Link>{1, {}, {}, 4, {}} && tree.right == std::vector<Link>{3, 2, {}, {}, {}}, "correspondence");
                  t.expect(to_forest(tree).value() == forest && preorder(forest).value() == Indices{0, 1, 2, 3, 4} && postorder(forest).value() == Indices{1, 2, 0, 4, 3}, "orders");
                  t.expect(!to_binary_tree({.roots = {0}, .children = {{0}}}), "no forest");
                  t.expect(forest_isomorphism(forest, {.roots = {4, 2}, .children = {{}, {}, {1, 0}, {}, {3}}}).value().has_value() &&
                               !forest_isomorphism(forest, {.roots = {0}, .children = {{1, 4}, {2, 3}, {}, {}, {}}}).value(), "isomorphism");
                  t.expect(free_tree_isomorphism(4, {{0, 1}, {1, 2}, {2, 3}}, {{2, 0}, {0, 3}, {3, 1}}).value().has_value() &&
                               !free_tree_isomorphism(4, {{0, 1}, {1, 2}, {2, 3}}, {{0, 1}, {0, 2}, {0, 3}}).value(), "path and star");
                  t.expect(!free_tree_isomorphism(4, {{0, 1}, {1, 2}, {2, 0}}, {{0, 1}, {0, 2}, {0, 3}}) && !free_tree_isomorphism(0, {}, {}) &&
                               !free_tree_isomorphism(3, {{0, 0}, {0, 1}}, {{0, 1}, {1, 2}}), "no tree");
              })
        .test("Huffman codes",
              [](TestContext& t) {
                  const std::vector<std::uint64_t> weights{45, 13, 12, 16, 9, 5};
                  const auto code = huffman_code(weights).value();
                  t.expect(code.cost == 224 && code.words.front() == Indices{0} && code.words.back() == Indices{1, 1, 1, 1}, "letters");
                  t.expect(decode(code, encode(code, Indices{5, 0, 3}).value()).value() == Indices{5, 0, 3} && !decode(code, Indices{1, 1}) && !encode(code, Indices{6}), "round trip");
                  t.expect(huffman_code(std::vector<std::uint64_t>{1, 1, 1, 1}, 3)->cost == 6, "two of the first three digits stay short");
                  t.expect(huffman_code(std::vector<std::uint64_t>{7})->words == std::vector<Indices>{{}} && !huffman_code({}) && !huffman_code(weights, 1), "edges");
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
                      return pool.allocate(4).value();
                  };
                  t.expect(run(FitPolicy::first_fit) == 0 && run(FitPolicy::best_fit) == 20 && run(FitPolicy::worst_fit) == 40 && run(FitPolicy::next_fit) == 40, "policies");
                  FitPool pool(10, FitPolicy::first_fit);
                  t.expect(pool.allocate(11) == std::unexpected(MathError::overflow) && !pool.allocate(0) && !pool.release(0) && pool.valid() && pool.in_use() == 0, "refused");
                  t.expect(pool.holes() == std::vector<Block>{{.start = 0, .size = 10}}, "one hole");
                  auto buddies = BuddyPool::make(4).value();
                  t.expect(buddies.allocate(3).value() == Block{.start = 0, .size = 4} && buddies.allocate(1)->start == 4 && buddies.allocate(8)->start == 8, "buddies");
                  t.expect(buddies.holes() == std::vector<Block>{{.start = 5, .size = 1}, {.start = 6, .size = 2}} && buddies.in_use() == 13 && buddies.valid(), "holes");
                  t.expect(buddies.release(4).has_value() && buddies.release(0).has_value() && buddies.holes().size() == 1 && !buddies.release(0) && !BuddyPool::make(41), "joined");
              })
        .test("circles, decks and cycles",
              [](TestContext& t) {
                  t.expect(josephus_order(8, 4).value() == Indices{3, 7, 4, 1, 0, 2, 6, 5}, "8 men, each fourth");
                  t.expect(josephus_survivor(41, 3).value() == 30 && josephus_survivor(100, 2).value() == 72 && josephus_survivor(1ULL << 60, 2).value() == 0, "survivors");
                  t.expect(!josephus_order(3, 0) && !josephus_survivor(0, 1), "refused");
                  t.expect(shuffle_order(52, Shuffle::out).value() == 8 && shuffle_order(52, Shuffle::in).value() == 52 && !shuffle_order(5, Shuffle::in), "52 cards");
                  t.expect(perfect_shuffle(4, Shuffle::out).value() == Indices{0, 2, 1, 3} && perfect_shuffle(4, Shuffle::in).value() == Indices{2, 0, 3, 1}, "4 cards");
                  t.expect(shuffles_to_place(52, 6).value() == std::vector{Shuffle::in, Shuffle::in, Shuffle::out}, "Elmsley");
                  const auto f = [](std::uint64_t x) { return (x * x + 1) % 101; };  // 3 10 0 1 2 5 26 71 93 65 85 55 97 17 88 69 15 24 72 34 46 97
                  const auto floyd = floyd_cycle(std::uint64_t{3}, f).value();
                  const auto brent = brent_cycle(std::uint64_t{3}, f).value();
                  t.expect(floyd.start == 12 && floyd.length == 9 && brent.start == 12 && brent.length == 9, "x^2 + 1 modulo 101");
                  t.expect(brent.evaluations < floyd.evaluations && brent_cycle(0, [](int x) { return x + 1; }, 100) == std::unexpected(MathError::not_converged), "evaluations");
              })
        .test("squares",
              [](TestContext& t) {
                  t.expect(magic_square(3).value() == Square{{8, 1, 6}, {3, 5, 7}, {4, 9, 2}}, "order 3");
                  t.expect(magic_square(6)->front() == std::vector<std::uint64_t>{32, 29, 4, 1, 24, 21}, "order 6");
                  t.expect(magic_square(4)->front() == std::vector<std::uint64_t>{16, 2, 3, 13} && !magic_square(2), "order 4");
                  t.expect(is_magic_square({{2, 7, 6}, {9, 5, 1}, {4, 3, 8}}) && !is_magic_square({{1, 2}, {3, 4}}), "check");
                  t.expect(is_latin(cyclic(5)) && !is_latin({{0, 1}, {0, 1}}) && are_orthogonal(cyclic(3), {{0, 1, 2}, {2, 0, 1}, {1, 2, 0}}).value(), "Latin");
                  t.expect(orthogonal_latin_squares(9)->size() == 8 && !orthogonal_latin_squares(6), "order 9");
                  t.expect(!orthogonal_mate(cyclic(6)).value() && !orthogonal_mate(cyclic(4)).value(), "even cyclic squares have no mate");
                  const Square officers{{0, 1, 2, 3, 4, 5}, {1, 0, 3, 2, 5, 4}, {2, 4, 0, 5, 1, 3}, {3, 5, 1, 4, 0, 2}, {4, 2, 5, 0, 3, 1}, {5, 3, 4, 1, 2, 0}};
                  t.expect(is_latin(officers) && !orthogonal_mate(officers).value(), "36 officers");
                  t.expect(are_orthogonal(cyclic(7), orthogonal_mate(cyclic(7)).value().value()).value() && orthogonal_mate(cyclic(9), 5) == std::unexpected(MathError::not_converged), "order 7");
              })
        .test("limits",
              [](TestContext& t) {
                  constexpr std::size_t kHuge = std::numeric_limits<std::size_t>::max();
                  const auto refused = std::unexpected(MathError::overflow);
                  t.expect(josephus_order(kHuge, 2) == refused && josephus_survivor(std::numeric_limits<std::uint64_t>::max(), 2) == refused &&
                               josephus_survivor(1ULL << 62, 1ULL << 63) == std::unexpected(MathError::not_converged), "circle");
                  t.expect(perfect_shuffle(kHuge - 1, Shuffle::in) == refused && shuffle_order(kHuge - 1, Shuffle::in) == refused, "deck");
                  t.expect(!free_tree_isomorphism(kHuge, {{0, 1}}, {{0, 1}}) && !is_latin(Square(300000)), "nothing is set aside for what is not there");
                  auto buddies = BuddyPool::make(5).value();
                  t.expect(buddies.allocate(kHuge) == refused && !BuddyPool::make(kHuge) && !FitPool(kHuge, FitPolicy::best_fit).allocate(0), "storage");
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
