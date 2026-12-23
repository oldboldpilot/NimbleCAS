# Times of simplify, differentiate and substitute

**Author:** Olumuyiwa Oluwasanmi

What the change of the tree walks (backlog BL-041) gained, and why a walk forks only once. The three
functions used to start a parallel loop at every node of a tree of 512 nodes or more, so loops nested.

**Machine.** A Windows 11 desktop with an Intel Core i9-13900K, 32 threads, that other builds shared:
the processors were 99 to 100 % busy
during the runs of the new code. Compiler clang 23 with the standard library of MSVC. Every figure
of the new code is the least of three rounds, in milliseconds of wall time; those of the old code are
from one run, whose load was not written down. Medians of nested loops scattered much more than these least values. Compare the columns
of a table with one another, and take differences below a factor of 1.5 as noise.

**Trees.** *deep*: a chain of 1201 nodes, depth 150. *wide*: one sum, 24 001 nodes. *blocks*: a sum of
products of middle size, 23 233 nodes. *huge*: 240 000 nodes. *binary*: balanced, 3241 nodes. *small*:
600 nodes.

## Before and after, Release

| Tree, function | Before: serial | Before: nested, as it was | After: outermost only, as it is |
| :--- | ---: | ---: | ---: |
| deep, differentiate | 18 162 | 19 531 | 4.8 |
| wide, differentiate | 98 | 73 | 54 |
| wide, simplify | 50 | 54 | 33 |
| blocks, differentiate | 136 | 83 | 26 |
| blocks, simplify | 34 | 27 | 6.0 |

`substitute` took 1 to 2 ms on these trees in every mode before the change.

The gain on the deep tree does not come from the loops. `simplify` sorted operands by their printed
forms and printed both of them anew for every comparison; `compare_printed` stops at the first
difference.

## Where to fork, new code, Release

| Tree, function | Serial | Outermost only | Nested |
| :--- | ---: | ---: | ---: |
| deep, differentiate | 4.8 | 4.8 | 12.5 |
| wide, differentiate | 126 | 54 | 67 |
| wide, simplify | 42 | 33 | 33 |
| blocks, differentiate | 121 | 26 | 30 |
| blocks, simplify | 20 | 6.0 | 3.6 |
| huge, differentiate | 1339 | 188 | 193 |
| huge, simplify | 238 | 29 | 29 |
| huge, substitute | 24 | 6.8 | 6.1 |
| binary, differentiate | 2.9 | 1.8 | 1.4 |
| small, differentiate | 2.3 | 1.1 | 1.2 |

## Where to fork, new code, Debug

| Tree, function | Serial | Outermost only | Nested |
| :--- | ---: | ---: | ---: |
| blocks, differentiate | 1033 | 5149 | 5918 |
| blocks, simplify | 168 | 983 | 997 |
| blocks, substitute | 26 | 127 | 128 |
| binary, differentiate | 28 | 38 | 135 |
| deep, differentiate | 59 | 34 | 275 |
| small, differentiate | 16 | 98 | 23 |

The debug heap of MSVC serves one thread at a time. On *blocks* the forked walk used 115 to 124 s of
processor time where the serial one used 1.2 to 1.7 s. Therefore `parallel::forks_subtree` is false in
those builds, and elsewhere true only for the outermost loop.

The results do not depend on the mode: 20 000 random expressions, simplified, differentiated twice and
substituted, gave the same text with the old and the new code.
