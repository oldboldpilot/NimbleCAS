# Coverage of The Art of Computer Programming

Which module has the main algorithms of each section of volumes 1 to 4B of Donald E. Knuth's *The Art
of Computer Programming*, and what is missing. The code follows no program text of the books; the
section numbers are given for orientation.

A function is named where it is exported. "Left out" says what a reader of the section would look for
in vain. Programs for MIX and MMIX, histories and exercises are not covered at all.

## Volume 1: Fundamental Algorithms

| Section | Topic | Module: functions | Left out |
| :--- | :--- | :--- | :--- |
| 1.1 | Euclid's algorithm | `numbertheory`: `extended_gcd` | |
| 1.2.5-1.2.8 | Factorials, binomials, harmonic and Fibonacci numbers | `bigcombinatorics`: `factorial`, `binomial`, `multinomial`, `stirling_first_unsigned`, `stirling_second`, `fibonacci`; `combinatorics`: `harmonic`, `generalized_harmonic` | |
| 1.2.9 | Generating functions | `recurrence`: `generating_function`, `closed_form`; `powerseries`: `PowerSeries` | |
| 1.2.11 | Asymptotics | `bernoulli_polynomials`: `bernoulli_number` | Euler's summation formula as a function |
| 1.3.2 | Josephus | `classic_algorithms`: `josephus_order`, `josephus_survivor`, `magic_square` | MIX and MMIX |
| 1.3.3 | Permutations and cycles | `permutation_group`: `Permutation` | Inversion in place |
| 2.2.3 | Topological order | `graph`: `topological_order` | |
| 2.2.2-2.2.6 | Stacks, lists, arrays | | The standard library has them; no polynomial arithmetic on circular lists, no sparse matrix on orthogonal lists |
| 2.3.1 | Binary trees, traversal, threads | `classic_algorithms`: `BinaryTree`, `preorder`, `inorder`, `postorder`, `level_order`, `ThreadedTree`, `same_shape`, `tree_from_orders` | Traversal by reversing links |
| 2.3.2 | Forests | `classic_algorithms`: `Forest`, `to_binary_tree`, `to_forest` | Differentiation is in `diff`, on expressions |
| 2.3.3 | Equivalence, other representations | `search_structures`: `DisjointSets`; `combinatorial_generation`: `parents_of` | Degree sequences as a tree format |
| 2.3.4.1-2.3.4.2 | Free and oriented trees | `graph`: `minimum_spanning_forest`, `euler_walk`, `spanning_tree_count`; `classic_algorithms`: `free_tree_isomorphism`, `forest_isomorphism` | |
| 2.3.4.4 | Enumeration of trees | `combinatorial_generation`: `rooted_trees`, `free_trees`; `bigcombinatorics`: `catalan` | Counting formulas for unlabelled trees |
| 2.3.4.5 | Path length, Huffman | `classic_algorithms`: `huffman_code`, `encode`, `decode` | |
| 2.3.5 | Lists and garbage collection | | Left out on purpose, see below |
| 2.4 | Multilinked structures | | Left out on purpose, see below |
| 2.5 | Dynamic storage | `classic_algorithms`: `FitPool`, `BuddyPool` | Fibonacci buddies, distributed fit; the 50 per cent rule is not measured |

Sections 2.3.5 and 2.4 treat storage that a program manages by hand: marking and compacting lists whose
cells point at each other, and records that are on several linked lists at once. The values of this
library own what they hold. They are copied and destroyed as wholes, no cell is reachable from two
owners, and structures link their nodes by an index into a list that they own; so there is nothing to
collect. A record that must be found in several ways is served by `spatial_index`: `InvertedFile` and
by `graph`, whose edges are on the lists of both ends. The allocators of section 2.5 are models for
study.

## Volume 2: Seminumerical Algorithms

| Section | Topic | Module: functions | Left out |
| :--- | :--- | :--- | :--- |
| 3.1 | Cycles of iterated functions | `classic_algorithms`: `floyd_cycle`, `brent_cycle` | Gosper's method |
| 3.2.1 | Linear congruential method | `random_tests`: `LinearCongruential`, `has_full_period`, `potency` | |
| 3.2.2 | Other methods | `random_tests`: `LaggedFibonacci`, `SubtractWithBorrow`, `CombinedCongruential`, `Shuffled` | Shift registers over general primes; inversive generators |
| 3.3.1-3.3.2 | Statistical tests | `random_tests`: `pearson_test`, `frequency_test`, `serial_test`, `gap_test`, `poker_test`, `coupon_collector_test`, `permutation_test`, `separate_runs_test`, `runs_test`, `maximum_test`, `collision_test`, `birthday_spacings_test`, `serial_correlation` | The Kolmogorov-Smirnov test (a matter for the statistics modules); the test on subsequences |
| 3.3.3 | Theoretical tests | `random_tests`: `potency` | Dedekind sums and the exact serial correlation |
| 3.3.4 | Spectral test | `random_tests`: `spectral_test`; `diophantine`: `shortest_vector` | |
| 3.4.1 | Other distributions | `rng`: `Rng`, `uniform_int`; `random_sampling`: `AliasTable`, `uniform_below` | The samplers for given laws are in `distributions` |
| 3.4.2 | Sampling and shuffling | `random_sampling`: `selection_sample`, `Reservoir`, `shuffle_in_place`, `random_permutation` | |
| 3.5-3.6 | What is random; summary | `rng`: `splitmix64` | The recommended generators of 3.6 |
| 4.1 | Number systems | `arithmetic_algorithms`: `to_balanced`, `to_negative_base`, `nonadjacent_form`, `evaluate_digits`, `to_mixed_radix`, `to_factorial_base` | Complex bases |
| 4.2 | Floating point | `doubledouble`: `two_sum`, `DoubleDouble`; `bigfloat`: `BigFloat` | Arithmetic on given formats by integers |
| 4.3.1 | Classical algorithms | `bigint`: `BigInt` | |
| 4.3.2 | Modular arithmetic | `arithmetic_algorithms`: `residues_of`, `garner_digits`, `Montgomery`; `numbertheory`: `crt` | |
| 4.3.3 | Fast multiplication | `arithmetic_algorithms`: `karatsuba_multiply`, `toom_multiply`, `transform_multiply`, `newton_divmod` | `BigInt` itself still multiplies in the classical way |
| 4.4 | Radix conversion | `arithmetic_algorithms`: `to_base`, `from_base`, `to_decimal`, `from_decimal` | Shortest decimal output of floating-point numbers |
| 4.5.1-4.5.3 | Fractions, greatest common divisor | `bigrational`: `BigRational`; `bigint`: `BigInt`; `contfrac`: `convergents`; `arithmetic_algorithms`: `binary_gcd`, `lehmer_gcd` | |
| 4.5.4 | Primes and factors | `integers`: `primality`, `certify_prime`, `factor`, `pollard_rho`, `pollard_p_minus_1`, `elliptic_curve_factor` | Quadratic sieve, factoring by continued fractions |
| 4.6.1-4.6.2 | Polynomials, their divisors and factors | `polynomial`: `Polynomial`; `finite_field`: `PolynomialRing`; `bigfactor`: `factor_over_Q`; `bigresultant`: `resultant`; `modgcd`: `modular_gcd` | |
| 4.6.3 | Powers | `arithmetic_algorithms`: `binary_chain`, `windowed_chain`, `power_tree_chain`, `optimal_chain`, `power_by_chain` | Vectorial chains |
| 4.6.4 | Values of polynomials | `doubledouble`: `dd_poly_eval`; `fft`: `fft`, `convolve` | Preconditioned coefficients; Strassen's matrix product; tensor rank |
| 4.7 | Power series | `bigpowerseries`: `BigPowerSeries`; `umbral`: `series_reversion` | Fast (Newton) versions |

## Volume 3: Sorting and Searching

| Section | Topic | Module: functions | Left out |
| :--- | :--- | :--- | :--- |
| 5.1.1 | Inversions | `sorting`: `count_inversions`, `inversion_table`, `from_inversion_table`, `major_index` | |
| 5.1.2-5.1.3 | Permutations of a multiset, runs | `combinatorial_generation`: `multiset_permutations`; `bigcombinatorics`: `eulerian_number` | The factorization of multiset permutations |
| 5.1.4 | Tableaux and involutions | `tableaux`: `insert`, `extract`, `correspondence`, `inverse_correspondence`, `count_standard`, `count_involutions`, `longest_increasing` | |
| 5.2.1 | Insertion | `sorting`: `insertion_sort`, `binary_insertion_sort`, `shell_sort` | List insertion |
| 5.2.2 | Exchanging | `sorting`: `bubble_sort`, `quick_sort`, `radix_exchange_sort`, `merge_exchange_network` | Cocktail-shaker sort |
| 5.2.3 | Selection | `sorting`: `selection_sort`, `heap_sort`, `bottom_up_heap_sort`, `LoserTree`; `search_structures`: `LeftistHeap`, `BinomialHeap` | |
| 5.2.4-5.2.5 | Merging, distribution | `sorting`: `merge_sort`, `natural_merge_sort`, `in_place_merge_sort`, `counting_sort`, `radix_sort`, `bucket_sort` | |
| 5.3.1 | Fewest comparisons | `sorting`: `merge_insertion_sort`, `merge_insertion_comparisons`, `comparison_lower_bound`, `minimum_comparisons` | Exhaustive proofs for single n |
| 5.3.2-5.3.3 | Fewest comparisons for merging, selection | `sorting`: `binary_merge`, `quick_select`, `median_of_medians_select`, `min_and_max`, `least_two` | Optimal strategies |
| 5.3.4 | Networks | `sorting`: `merge_exchange_network`, `bitonic_network`, `odd_even_transposition_network`, `optimal_network`, `sorts_everything` | Networks for merging and selection as such |
| 5.4 | External sorting | `sorting`: `external_sort`, `replacement_selection`, `polyphase_layout`, `polyphase_merge`, `cascade_merge`, `k_way_merge` | Reading backwards, oscillating sort, disk scheduling |
| 6.1-6.2.1 | Sequential and binary search | `search_structures`: `bisection_search`, `uniform_search`, `fibonacci_search`, `interpolation_search`, `galloping_search` | Self-organizing files |
| 6.2.2 | Binary trees | `search_structures`: `optimal_search_tree`, `alphabetic_tree`, `Treap`, `SplayTree` | |
| 6.2.3-6.2.4 | Balanced and multiway trees | `search_structures`: `AvlTree`, `RedBlackTree`, `BTree` | |
| 6.3 | Digital searching | `search_structures`: `Trie`, `PatriciaTree`, `TernarySearchTree`, `DigitalSearchTree`; `string_search`: `suffix_array` | |
| 6.4 | Hashing | `search_structures`: `ChainedHashSet`, `LinearProbingSet`, `DoubleHashingSet`, `RobinHoodSet`, `CuckooSet`, `CoalescedHashSet`, `linear_probing_cost`, `double_hashing_cost` | External hashing |
| 6.5 | Secondary keys | `spatial_index`: `KdTree`, `GridFile`, `RangeTree`, `IntervalTree`, `InvertedFile`; `search_structures`: `BloomFilter` | Combinatorial hashing |

String matching, which volume 3 only touches, is in `string_search`: `knuth_morris_pratt`,
`boyer_moore`, `PatternSet` and others.

## Volume 4A: Combinatorial Algorithms, Part 1

| Section | Topic | Module: functions | Left out |
| :--- | :--- | :--- | :--- |
| 7 | Introduction: Langford pairs, Latin squares, graphs | `combinatorial_generation`: `langford_pairings`; `classic_algorithms`: `orthogonal_mate`, `orthogonal_latin_squares`; `graph`: `Graph`, `bipartition` | The Stanford GraphBase |
| 7.1.1 | Boolean basics | `boolean_functions`: `TruthTable`, `prime_implicants`, `minimal_cover`, `threshold_form`, `least_model`, `is_monotone`, `is_horn`, `is_krom`, `algebraic_normal_form` | Median algebras; recognition of retracts |
| 7.1.2 | Boolean evaluation | `boolean_functions`: `Chain`, `optimum_chain` | The complete tables for four and five variables; constructions for large functions |
| 7.1.3 | Bitwise tricks | `boolean_functions`: `ruler`, `sideways_sum`, `delta_swap`, `gathered`, `scattered`, `transposed_8x8`, `next_same_weight`, `PermutationNetwork` | Bitmap graphics; broadword lower bounds |
| 7.1.4 | Binary decision diagrams | `boolean_functions`: `Bdd`, `Family` | A node table shared by many functions |
| 7.2.1.1 | Tuples | `combinatorial_generation`: `tuples`, `gray_tuples`, `gray_code`, `balanced_gray_code`, `de_bruijn_sequence`, `lyndon_words` | Gray codes with long runs |
| 7.2.1.2 | Permutations | `combinatorial_generation`: `permutations_of`, `plain_changes`, `heap_permutations`, `permutation_rank`, `permutation_unrank`, `topological_orders` | Alphametics |
| 7.2.1.3 | Combinations | `combinatorial_generation`: `combinations_of`, `revolving_door`, `homogeneous_combinations`, `combination_rank` | Shadows and the Kruskal-Katona theorem; multiset combinations |
| 7.2.1.4 | Partitions | `combinatorial_generation`: `partitions`, `partitions_into`; `bigcombinatorics`: `partition_count` | A Gray code for partitions |
| 7.2.1.5 | Set partitions | `combinatorial_generation`: `set_partitions`, `blocks_of`; `bigcombinatorics`: `bell` | Partitions of a multiset |
| 7.2.1.6 | Trees | `combinatorial_generation`: `nested_parentheses`, `binary_trees`, `parentheses_rank`, `free_trees` | All spanning trees of a graph; Gray codes for trees |

## Volume 4B: Combinatorial Algorithms, Part 2

| Section | Topic | Module: functions | Left out |
| :--- | :--- | :--- | :--- |
| 7.2.2 | Backtracking | `backtracking`: `backtrack`; `csp`: `backtracking_search`, `backtracking_search_fc`, `ac3` | Comma-free codes |
| 7.2.2.1 | Exact cover, dancing links | `backtracking`: `exact_cover`, `polyomino_tilings` | Colours, multiplicities and costs of the later variants |
| 7.2.2.2 | Satisfiability | `sat`: `dpll`, `cdcl`, `walksat`, `IncrementalSat`; `maxsat` for the weighted problem | Survey propagation, certificates of unsatisfiability |

The introduction to volume 4B on probability is a matter for the modules on distributions and
stochastic processes.

## See also

- [`nimblecas.sorting`](sorting.md), [`nimblecas.tableaux`](tableaux.md), [`nimblecas.search_structures`](search_structures.md), [`nimblecas.string_search`](string_search.md)
- [`nimblecas.combinatorial_generation`](combinatorial_generation.md), [`nimblecas.boolean_functions`](boolean_functions.md)
- [`nimblecas.random_tests`](random_tests.md), [`nimblecas.arithmetic_algorithms`](arithmetic_algorithms.md), [`nimblecas.classic_algorithms`](classic_algorithms.md)
- [Documentation hub](../Index.md)
