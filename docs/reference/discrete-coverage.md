# Discrete mathematics: what is here

Which topics of discrete mathematics the library has, in the order of the chapters of the *Handbook of
Discrete and Combinatorial Mathematics* (K. H. Rosen, editor, 2nd edition), and which are missing. Each
row names the modules (`nimblecas.` is left out) and the functions to start from; the pages of the
modules say more. A second table does the same for chapters 24, 26 and 27 of the
[Digital Library of Mathematical Functions](https://dlmf.nist.gov). For algorithms in the order of
Knuth's books see [taocp-coverage.md](taocp-coverage.md).

## The chapters of the handbook

| Topic | Functions | Missing |
| :--- | :--- | :--- |
| **1 Foundations** | | |
| Propositional logic | `sat`: `cdcl`, `dpll`; `boolean_functions`: `algebraic_normal_form`, `prime_implicants` | |
| Logic programs | `logic`: `solve`, `consult` | |
| Relations | `graph_algorithms`: `transitive_closure`, `transitive_reduction` | |
| **2 Counting** | | |
| Permutations, combinations, partitions, compositions | `combinatorial_generation`: `permutations_of`, `combinations_of`, `partitions`, `compositions`, `set_partitions`; `bigcombinatorics`: `binomial`, `multinomial`, `partition_count` | |
| Stirling, Bell, Euler, Catalan and other numbers | `bigcombinatorics`: `stirling_first_unsigned`, `stirling_second`, `bell`, `eulerian_number`, `catalan` | |
| Counting under a group | `permutation_group`: `cycle_index`, `count_colourings`, `count_colourings_with_content` | |
| Moebius inversion | `integers`: `moebius`, `dirichlet_inverse`; `posets`: `moebius`, `moebius_transform` | |
| Young tableaux | `tableaux`: `count_standard`, `correspondence`, `kostka_number` | |
| **3 Sequences** | | |
| Recurrences | `rsolve`: `solve_linear_recurrence`, `master_theorem`; `recurrence`: `closed_form` | |
| Generating functions | `recurrence`: `generating_function`; `umbral`: `series_reversion`; `combinatorial_classes`: `count_objects` | |
| Finite differences and sums | `umbral`: `forward_delta`, `umbral_sum`; `rsolve`: `gosper` | |
| Growth of coefficients | `combinatorial_classes`: `sequence_growth`, `tree_growth` | Other kinds of singularities |
| **4 Number theory** | | |
| Congruences, primes, factors | `integers`: `factor`, `primality`, `roots_mod`, `square_roots_mod`, `primitive_root`; `numbertheory`: `crt` | |
| Diophantine equations | `diophantine`: `solve_linear`, `pell_general`, `sum_of_two_squares` | |
| Continued fractions | `contfrac`: `convergents`, `quadratic_irrational_cf` | |
| **5 Algebraic structures** | | |
| Groups | `permutation_group`: `conjugacy_classes`, `composition_series`, `character_table`; `abelian_group`: `AbelianGroup` | |
| Polynomials and finite fields | `finite_field`: `Field`, `PolynomialRing`; `table_field`: `TableField` | |
| Lattices and Boolean algebras | `boolean_functions`: `minimal_cover`; `posets`: `examine_lattice`, `ideal_lattice` | |
| **6 Linear algebra** | `matdecomp`, `bigmatrix`, `normal_forms`, `matstruct` | |
| **7 Discrete probability** | | |
| Distributions, chains, walks | `stochastic`: `stationary_distribution`, `gamblers_ruin_probability`; `probmethod`: `lovasz_symmetric` | |
| Hidden Markov models | `hmm`: `viterbi`, `baum_welch` | |
| **8 Graphs** | | |
| Paths, circuits, connectivity, planarity, colouring, isomorphism | `graph`: `euler_walk`, `chromatic_polynomial`, `find_isomorphism`; `graph_algorithms`: `planarity`, `chordality`; `backtracking`: `hamiltonian_cycle`; `graph_realization`: `fewest_edge_colours`, `graph_with_degrees` | |
| Hypergraphs, extremal graphs, Ramsey numbers | `probmethod`: `ramsey_lower_bound`; `extremal_combinatorics`: `turan_graph`, `ramsey_upper_bound`, `least_shadow`, `find_sunflower` | |
| **9 Trees** | | |
| Kinds of trees, counting, traversal | `combinatorial_generation`: `free_trees`, `rooted_trees`, `binary_trees`; `classic_algorithms`: `preorder`, `free_tree_isomorphism`; `graph_realization`: `tree_code` | |
| Spanning trees | `graph`: `minimum_spanning_forest`, `spanning_tree_count` | |
| **10 Networks and flows** | `graph`: `max_flow`, `min_cost_flow`, `assignment`; `graph_algorithms`: `gomory_hu_tree`, `steiner_tree` | |
| **11 Partially ordered sets** | `posets`: `chain_decomposition`, `realizer`, `zeta_polynomial`, `count_linear_extensions`; `combinatorial_generation`: `topological_orders` | |
| **12 Combinatorial designs** | | |
| Block designs, Latin squares | `experiment`: `balanced_incomplete_blocks`; `classic_algorithms`: `orthogonal_latin_squares`; `designs`: `projective_geometry`, `singer_difference_set`, `steiner_triple_system`, `hadamard_matrix` | |
| Matroids | `matroids`: `linear_matroid`, `graphic_matroid`, `tutte_polynomial`, `matroid_intersection` | |
| **13 Geometry** | | |
| Lattice points, reduction | `diophantine`: `lll_reduce`, `shortest_vector` | |
| Computational geometry | `computational_geometry`: `convex_hull`, `delaunay_triangulation`, `voronoi_edges`, `triangulate_polygon`; `spatial_index`: `KdTree`, `RangeTree` | |
| **14 Coding theory** | | |
| Compression | `classic_algorithms`: `huffman_code`; `string_search`: `burrows_wheeler` | |
| Error-correcting codes | `coding_theory`: `LinearCode`, `BchCode`, `SyndromeDecoder`, `ConvolutionalCode`, `hamming_bound` | |
| **15 Cryptography** | `numbertheory`: `rsa_generate`; `algebraic_geometry`: `FiniteEllipticCurve`; `integers`: `discrete_log`; `cryptographic_protocols`: `shared_key`, `share_secret`, `commit`, `prove_knowledge` | Ciphers and hash functions for real use are not the task of this library |
| **16 Discrete optimization** | | |
| Linear programs | `lp`: `maximize`; `ipm` | |
| Integer programs | `search`: `knapsack_01`; `backtracking`: `branch_and_bound_best_first`, `minimum_set_cover`; `integer_programming`: `maximize_integer`, `pack_bins` | |
| Tours, matchings, games | `backtracking`: `travelling_salesman_held_karp`; `graph_algorithms`: `chinese_postman`, `maximum_weight_matching`; `game_search`: `minimax` | |
| **17 Theoretical computer science** | | |
| Automata, languages, grammars | `automata`: `Dfa`, `regular_expression`, `Grammar`, `TuringMachine`; `string_search`: `SuffixAutomaton` | |
| Complexity | `rsolve`: `master_theorem` | Classes of problems are not something to compute |
| **18 Information structures** | `search_structures`: `AvlTree`; `sorting`: `quick_sort`; `spatial_index` | |
| **19 Data mining** | `multivariate`: `k_means`, `dbscan`, `hierarchical_clustering`; `association_rules`: `frequent_sets`, `association_rules` | |
| **20 Bioinformatics** | `search`: `edit_distance`, `longest_common_subsequence`; `string_search`: `suffix_array`; `sequence_alignment`: `align`, `align_many`; `evolutionary_trees`: `neighbour_joining`, `fewest_changes`; `hmm` | |

## DLMF 24, 26 and 27

| Chapter | Functions | Missing |
| :--- | :--- | :--- |
| 24 Bernoulli and Euler numbers | `bernoulli_polynomials`: `bernoulli_number`, `bernoulli_polynomial`, `euler_polynomial`, `generalized_bernoulli_polynomial`, `character_bernoulli_number`, `genocchi_number`, `tangent_number`; `bigcombinatorics`: `euler_number`; `umbral`: `bernoulli_sequence`, `euler_sequence` | |
| 26 Combinatorial analysis | `bigcombinatorics`: `binomial`, `stirling_second`, `eulerian_number`; `combinatorial_generation`: `partitions`; `tableaux`: `count_standard`; `partition_functions`: `restricted_partitions`, `partitions_in_box`, `plane_partitions`, `delannoy_number`, `motzkin_number`, `narayana_number`, `schroeder_number` | |
| 27 Functions of number theory | `integers`: `totient`, `divisor_sigma`, `ramanujan_sum`, `prime_count`; `diophantine`: `gauss_sum`, `dirichlet_character` | |

## See also

- [taocp-coverage.md](taocp-coverage.md)
- [Documentation hub](../Index.md)
