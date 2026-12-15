# A 49-contact S100a fold must have a connected marked set

**Partial result for [hp-2d-square-benchmark-100mers](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers).** In any S100a fold with at least 49 nonbonded HH contacts, the 55 H sites together with the nine P sites flanked by H form a side-connected set. The conclusion concerns these 64 sites only. Connectivity of the full 100-site walk would give no such conclusion by itself. The two connected cases are treated separately.

This extends the disconnected-case argument in the S100a [48,49] candidate to one more unit of half-perimeter. The row argument builds on work by mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564), and by bigdog69-lab on S100b in [#921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921). The computation and explanation here were developed with OpenAI Codex (GPT-6).

## Reduction

Write Q for a P flanked by H in the chain, K for the set of H and Q, and p for half the exposed edge count. This is the sum of the horizontal and vertical run counts. Since S100a has 39 consecutive HH bonds, p(H) = 2·55 − 39 − C ≤ 22. Adding any Q with its two H neighbors already present cannot increase p. This also applies inside any component of K.

A component of K of half-perimeter d has width plus height at most d, hence area at most floor(d²/4). The same area bound for a union follows by summing and bounding the sum of squares. Each extreme line contains H. An H-free row inside the box must contain Q, which needs H above and below. Hence successive H-free rows are impossible.

Suppose K is disconnected. Take a component of least half-perimeter d. The uninterrupted blocks of H and Q in order along the chain have lengths 4, 12, 2, 30, 7, 5 and 4. Each belongs to a single component. Thus 3 ≤ d ≤ 11. Try every nonempty proper block subset and d with sufficient area on both sides. The complementary H budget is t = 22−d. For a first, uncolored test put the complementary component boxes into consecutive disjoint column intervals and consecutive disjoint row intervals in the same order. No side adjacencies between boxes arise. The width and height sums together are at most t, so the shorter total is at most nine. These moves preserve H degrees and the availability of the required Q sites. The coloring of the packed boxes is immaterial for this test.

Call a non-H site with at least two H neighbors an X, and a four-H-neighbor H an interior site. All Q are X, and an interior H cannot have a P neighbor along the chain. For the complementary set require at least as many X as Q and at most as many interiors as H positions without a bonded P.

The uncolored dynamic program leaves exactly two possibilities. Block indices in the program start at zero.

| Separated block | d | Remaining H | Remaining Q | t | Minimum and maximum interiors |
| --- | ---: | ---: | ---: | ---: | ---: |
| Positions 7–10 | 4 | 52 | 8 | 18 | 27 |
| Positions 32–33 | 3 | 53 | 9 | 19 | 27 |

In both cases the complement itself has to be connected. In the first row another split would give area at most floor(3²/4)+floor(15²/4) = 58, short of 60. In the second row, all remaining blocks have length at least four, so the smallest additional component needs half-perimeter at least four. The area would be at most floor(4²/4)+floor(15²/4) = 60, short of 62. These estimates follow by assigning the smallest allowed perimeter to one part and the rest to the other, maximizing the sum of the two squared budgets.

## Colored enumeration

Now the complement is a single component, so use its actual colors with both possible checkerboard orientations. Both removed blocks consist entirely of H having a P neighbor, together with any Q in the block. The 27 available interior positions split as 13 odd and 14 even. The first complement needs 26 odd and 26 even H and at least four X of each color. The second needs 27 odd and 26 even H and at least four odd and five even X.

For a nine-bit row y following x, charge its number of runs plus the number of bits in y absent from x. This sums to p. A current row of population k and remaining budget b allow at most j·min(9,k+b−j) H in j future nonempty rows. Each such row costs at least one, and every new column needs a vertical start. Maximize over j. The program allows one internal empty row at a time.

The pending mask records H with all three known neighbors H and non-H with exactly one known neighbor H. New H directly below complete these as interiors and X respectively. Non-H already touching two H are credited immediately. The recurrence minimizes future interiors for each remaining X demand, identifying simultaneous reflection of the current row and pending mask. A single empty row can leave the population unchanged, but two consecutive empty rows are forbidden. This makes the recurrence finite. The second traversal keeps integer color counts and uses the first bound to prune. Both traversals may admit extra layouts.

The 52-H case has no colored survivor. The 53-H case gives 48 layouts for each orientation before the last test. If a candidate with exactly two H neighbors is a Q, it must bond to both. No H can be chain-bonded to two Q here. At an H with k incident two-neighbor candidates, at least max(0,k−1) of them must be omitted. An omission resolves at most two such conflicts. On each of the 96 colored layouts the summed demand is strictly greater than twice the number of surplus X sites. This rules out the last disconnected case.

## Standalone check

Run `python3 -I connected.py` with assertions enabled. It uses only the standard library. The local run took about six CPU seconds. A separate C++ enumeration with a NumPy color check gave the same survivor counts. All pruning and conflict comparisons are exact.
