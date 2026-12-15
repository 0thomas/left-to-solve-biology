# S100a at 49 contacts in an 11 by 11 box

**Research computation, external review pending.** I find no square-lattice fold of S100a with 49 or more nonbonded HH contacts whose H sites have bounding box 11 × 11. This is one part of [the benchmark question](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers). The conclusion concerns the H box, which can be smaller than the box for the whole chain.

A separate [proposed computational proof by bigdog69-lab](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775#issuecomment-7731185533) also covers this case. I found that report after implementing and running my first square search. The calculation here adapts the equality argument and row profiles in the same author's [S100b work in #921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921). The S100a word has different quotas, and a diagonal or straight exceptional step need not isolate an H. The walk for the control and the earlier bounds are due to mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564). This implementation and write-up used OpenAI Codex (GPT-6).

## Reduction

Let H be the 55 H sites. A Q is one of the nine P sites flanked by H in chain order. Write K for H together with Q and p for the number of exposed edges divided by two. Half-perimeter equals twice the number of sites less the number of internal grid edges. It also equals the number of runs summed over all horizontal and vertical lines. The 39 HH chain bonds give p(H) = 71 − C, so a score C ≥ 49 requires p(H) ≤ 22.

The [disconnected-case computation](https://github.com/0thomas/left-to-solve-biology/blob/4f968159b8ba77c233a7c31f565df49ea42d3e8b/notes/hp-2d-square-benchmark-100mers/0thomas-2.md) leaves only connected K. Each Q lies inside the H box, since outside it at most one H neighbor is possible. Adding Q cannot increase half-perimeter. An 11 by 11 box for connected K requires at least one run in each of 22 lines, so p(K) = p(H) = 22. All K rows and columns are intervals. Consecutive K rows overlap and so do consecutive K columns. Every Q has exactly two H neighbors and no Q neighbor. Otherwise the inequality between the two half-perimeters would be strict. Both H neighbors are its bonded flanks. Thus no H is adjacent to two Q, as the word never has a QHQ triple.

Call a non-H site touching at least two H an X. Each X touches exactly two H. An X outside K cannot have opposite H neighbors by the interval property, and inside K it must be Q. Let S count Q with opposite H neighbors, and D count 2 by 2 windows containing only two diagonal H. Every D window has exactly one Q. Without a Q, the two K intervals could not overlap, and two Q would share their H flanks. Both non-H corners of such a window are X, unique to that window because their two H neighbors determine it.

Write X also for its population, c₁ and c₃ for the counts of windows with one and three H, and f for windows with four H. It follows that

    X ≥ 9 + D
    c₃ = X − S − 2D.

The 64 K sites form 53 vertical edges, one fewer in each of the 11 columns. Each overlap of consecutive K rows contributes its size less one to the full K windows. There are 43 such windows. A full K window contains at most one Q. A Q with perpendicular neighbors occurs in exactly one such window unless it belongs to a D window. A straight Q cannot occur in one. Hence f = 43 − (9 − S − D) = 34 + S + D.

In each 2 by 2 window sum the H population less twice the internal HH edges plus four if all four corners are H. A single-H window contributes one, a diagonal pair contributes two, a three-H window contributes minus one and all other windows contribute zero. Each H occurs four times, and each HH edge twice. There are 88 HH edges, so

    c₁ + 2D − c₃ = 4(55 − 88 + f) = 4(1 + S + D).

Let I count H with four H neighbors. At most 27 H have no P bond, so I ≤ 27. Let T count H with exactly two opposite H neighbors, and J count H with none. The 44 exposed sides exceed the count of boundary H by E = 44 − (55 − I) ≤ 16. At a boundary H with d exposed sides, the number of pairs of consecutive exposed sides is d − 1, except for one less at each T and one more at each J. Counting these pairs by windows gives

    E = c₁ + 2D + T − J = 4 + X + 3S + 2D + T − J.

Each isolated H needs a Q neighbor by connectivity. This Q is straight or in a D window, since a full K window at Q gives each flank an H neighbor. Two isolated H on the same Q would form a whole component of three sites. Thus J ≤ S + D. Combining the inequalities gives 16 ≥ E ≥ 13 + 2(S + D), hence **S + D ≤ 1**.

## Three row cases

A Q in the strict interior of a K interval must be straight along that interval. A straight Q is alone in its perpendicular line. In all cases choose an orientation in which every nonempty H row is one interval. For the third case put the straight Q vertically between its two H flanks.

* Mode 0 has S = D = 0. Consecutive H intervals overlap. If their H portions failed to overlap, a K overlap could only come from a Q at an end of an interval, giving a diagonal H pair in a D window.
* Mode 1 has D = 1. Exactly one pair of consecutive H intervals is disjoint but touches diagonally. They contribute both X corners there. No isolation of an H is assumed.
* Mode 2 has S = 1. Its unique H-free row contains the straight Q. The intervals just before and after this row overlap in precisely one column, because any other overlap would force another K site into the intervening row. Count one X at the straight Q. Other consecutive H intervals overlap normally.

Reading the nonempty rows, every H column occurs on a consecutive interval of this list. The only possible gap in an H column is the single skipped row of mode 2. Together with the overlap or diagonal rule this means the left endpoint cannot move right before column 0 has been reached, or move left afterwards. A column left behind would have to be reintroduced. The right endpoint satisfies the reflected rule. Every ordinary change in left or right endpoint contributes one X at the missing corner of a three-H window. Along with the special transitions these account for every X. An H is interior precisely if both horizontal neighbors and the row above and below supply H. The profile keeps those still needing only the row below.

The table in `dp` minimizes additional interiors for each demand of zero through nine X, ignoring colors. Its state consists of the profile, unfilled population, remaining rows, and outstanding special transition. At zero rows all requirements must be met, including reaching both extreme columns. An impossible cost of 63 exceeds 27. The color-aware search keeps counts of X and I and a signed difference in numbers of H. Since an interval changes that difference by at most one, either final difference +1 or −1 must still be possible. The color containing 28 H needs four Q and allows at most 13 interiors. The color containing 27 H needs five Q and allows at most 14 interiors. Taking the smaller outstanding total X demand over possible choices of colors can only weaken the table bound.

For symmetry choose the top row as the smallest binary mask attainable by reflections and, in modes 0 and 1, by transposition. Its endpoints l and r satisfy l + r ≤ 10. Compare it with both directions of the bottom row and, where applicable, the two extreme columns. In those modes both extreme columns must appear by row 10 − r, else reversing a late column would give a smaller top mask. The prefix check uses a slightly looser cutoff. Ties are retained.

## Placing the chain

All masks used as domains are supersets of the possible sites of the corresponding chain positions. Every exclusion needs to preserve a true placement. The checker can allow additional assignments. Its success condition is zero survivors even with those permissions.

The geometry gives an upper bound on the number of unused X on each color by subtracting the Q quota. For each H adjacent to k two-neighbor X, at least k − 1 of them must be unused if k ≥ 2. The code charges one at k ≥ 2 and another at k ≥ 3, possibly undercounting. Each omission can relieve at most two charges. If one fewer omission would be insufficient, each X touching no conflict must be used. All X are compulsory on a color with zero omissions. A compulsory X with two neighbors requires both H flanks.

Call an H with three H neighbors rigid. If k rigid H share one vacant site, at least max(0,k−2) must have no bonded P. These classes are disjoint. Subtract these costs and the interiors from the plain H quota. Where no further plain H fits, a vacancy touching at least two rigid H must be Q using two such flanks. A vacancy touching even one rigid H cannot be the ordinary P partner of a different H in that case. Every ordinary P has an ordinary P neighbor. Each of H7, H86 and H97 requires both an ordinary P and Q, so cannot be rigid.

The remaining local tests in `narrow` use the neighboring positions of the word. Indices are one-based. H17 and H89 are odd plain centers between an H with an ordinary P bond and an H with a Q bond. H33–H36 and H83–H86 each bridge two ordinary P. The five H runs of lengths at least five have ten distinct plain sites immediately inside their endpoints. Fourteen internal sites in these runs must have two plain neighbors. The long-run endpoints comprise seven with a Q bond and H65, H77, H83 with an ordinary P bond. Q55 and Q58 each join a long endpoint to one of the adjacent pair H56 and H57. The mask `q55` can represent both, with parity imposed on use. A site between domains A and B must touch both and have two distinct neighbors in their union. Counting sites in unions must leave at least as many sites as the number of distinct positions requiring them.

`distinct::solve` propagates adjacency both ways, forces unique owners of required sites, removes fixed sites from other domains and tests the ten color and role quotas computed from the word. If necessary it branches over every site in a smallest nonsingleton domain. It requires all 64 marks to be distinct. It permits ordinary P to repeat, ignores the six-site prefix after checking ordinary access at H7, and excludes all marks from ordinary routes at a complete assignment.

The vector represents 32 rows of 16 bits, cyclic vertically. Outside the H rectangle one free layer suffices for the ordinary-route relaxation. Clamp each coordinate of an excursion to that enlarged rectangle. Remove steps collapsed to a single site. Their number is even by parity between the marked ends. If any were removed, insert back-and-forth steps along a free exterior edge to restore the length. The same argument preserves the need for an ordinary neighbor. Extra cyclic connections can only enlarge domains. The H box and its immediately adjoining layer fit without identification. Only integer and Boolean operations affect the result. Times are diagnostic.

## Reproduction and counts

Compile with `g++ -O3 -std=c++20 -march=native sqcert.cpp -o sqcert` and run `./sqcert` on a compatible Linux machine with AVX-512F, BW and VPOPCNTDQ. Keep assertions enabled. A numerical argument 0, 1 or 2 selects one case. This is a native research replay outside the site's Python evidence runner. It begins by checking that the search retains the known 48-contact control.

| Mode | Layouts after symmetry and quotas | Sent to marked search | Search nodes | Surviving assignments |
| --- | ---: | ---: | ---: | ---: |
| 0 | 705,491,169 | 40,891,930 | 69,683,179 | 0 |
| 1 | 12,407,129 | 6,246 | 6,562 | 0 |
| 2 | 120,410,783 | 19,394 | 19,450 | 0 |

I also ran the same row traversal with a different final search that chooses Q sites and H partners, assigns the plain H class, then solves the remaining chain. Both implementations enumerate 838,309,081 layouts after the initial tests and find no valid placements. They share the row construction and some early filters. The supplied replay contains the direct marked search only. This exclusion leaves boxes of shorter side at most ten for a separate calculation.
