# S100a on strips of width at most ten

Number the positions from 1. The witness starts at the origin. Each move changes one coordinate by one. The verifier checks 100 distinct sites and counts every HH lattice edge once, looking right and up. It subtracts the 39 consecutive HH bonds and obtains 48.

Write H for the set of 55 hydrophobic sites. For any finite set B let p(B) be half its exposed edge count, equivalently twice its population less its internal undirected edges. A fold with C ≥ 49 has

    p(H) = 2·55 − 39 − C = 71 − C ≤ 22.

Replace a P between two H along the chain by the symbol Q. The nine Q positions are 8, 19, 25, 38, 44, 55, 58, 87 and 98. Let K be the set of H and Q. Let X be all non-H sites with at least two H neighbors, and I the H sites with four H neighbors. Every Q lies in X. No H is chain-bonded to two Q. Every I must be a plain H in the table below. The checkerboard colors are named for the parity of the sequence positions they carry.

| Role | Odd | Even | Chain requirement |
| --- | ---: | ---: | --- |
| Plain H | 13 | 14 | No P or Q neighbor along the chain, including terminal H100 |
| HP | 5 | 5 | One H and one ordinary P |
| HQ | 8 | 7 | One H and one Q |
| Single H | 2 | 1 | One ordinary P and one Q |
| Q | 4 | 5 | Two H |

Thus the H quotas are 28 and 27. Subtract (4,5) from the X counts to obtain the allowed numbers of unused X sites. Subtract the I counts from (13,14) to obtain the allowed numbers of boundary plain H. These four nonnegative integers are the allowances used in all later tests.

## Bounding boxes

Use side adjacency. Each Q has two H flanks, so it cannot lie outside the box spanned by H. Adding a site with two neighbors does not increase half-perimeter. Thus H and K have the same box and p(K) ≤ p(H). The [component check](disconnected.md) leaves connected K only. Every column and row then contains at least one K run. Its width and height sum to at most 22. A row without H in this box must have Q with H immediately above and below. There cannot be two consecutive H-free rows. The same reasoning applies to columns.

Exchange axes so the width is at most the height. If the width is 11 we have precisely [the square case](square.md), whose search gives no placement. The rest of this note covers the shorter side of at most ten, including all p(H) ≤ 22.

## Row recurrence

Each row is a ten-bit mask. Write m(x) for its population and r(x) for its number of runs. Starting from the exterior zero mask, appending y after x costs

    r(y) + m(y AND NOT x).

This counts horizontal runs and starts of vertical runs. For a state with last population k and remaining budget d, any future j nonempty rows occupy at most j·min(10,k+d−j) H sites. Indeed each nonempty row costs at least one horizontal run, and every new column needs a vertical start. Maximize over 0 ≤ j ≤ d. The resulting area bound is used for pruning, allowing internal single zero rows.

`Strips` keeps population and budget remaining, the current row x, and one pending mask t. For H in x the pending bit records three H neighbors in the known directions. For non-H it records exactly one. Non-H sites that already have at least two H neighbors are counted immediately in their own row. Appending y completes pending sites in t AND y, counting I on x and X off x. The new row's immediate counts and pending bits come from its two horizontal neighbors and x. At zero remaining population no pending site can complete.

The table first marks reachable states, identifying simultaneous reflection of x and t. The backward pass minimizes additional I for every X demand from zero through nine. The recursion decreases population or appends a single zero row. Equal-population dependencies are processed in the required order, since a zero row must be followed by a nonzero row. The terminal cost is zero for zero demand and infeasible for positive demand. An infeasible cost of at least 63 is larger than every relevant cap.

For generating partial strips the code also counts H, X and I by color. It allows either assignment of the colors. The future X demand is the smaller deficit over the two assignments. The total I cap is 27. Exact color requirements are imposed at the join.

## Why the two strips cover every connected candidate

Let p be the actual half-perimeter of the full H layout. From the top, after row x with cost u paid, define

    D(x) = 2u − m(x) − r(x).

Between successive rows x and y the increase is r(x)+r(y)+m(x XOR y), strictly positive. Computing the analogous D from the bottom at the same row gives 2p−D(x), by counting that row twice. The outer rows alone have cost less than p because 55 H do not fit in one row. Choose the cut immediately after the last row with D ≤ p. The bottom strip measured from below ends with D < p. This gives a unique cut for a chosen vertical orientation.

If no row has D = p, reversing the vertical orientation just exchanges strips. Choose the orientation with at least 28 H in the top strip. In the equality case the row x at equality belongs to the top strip in either orientation, so the two possible top populations sum to 55+m(x). Choose top population A with 2A ≥ 55+m(x). This justifies retaining a strip whose D reaches the global budget 22 only when it meets that population condition. The generator keeps every intermediate strip with D ≤ 22 that can still satisfy the preceding area and color tests. Its table covers the needed costs because 2u ≤ 22 + m(x)+r(x) ≤ 33 and the integral cost u is at most 16. The maximum row count of stored strips is checked as they are generated.

Align the whole layout to the left of the ten-column strip. For horizontal symmetry, choose a reflection such that the bottom outer row does not exceed its reversal in the actual width. It then also does not exceed its ten-bit reversal. The generator applies the latter symmetry at the outer row of both strips. Top strips are restored in both orientations on loading. If their outer row is symmetric, both continuations were already generated. The bottom comparison is used at the actual width as described below. This width must be at most the height. At least one H must occupy column zero.

For two seam rows x and y, the full cost is the sum of strip costs minus m(x AND y). The cut tests use that full cost. Relative to the top seam, write e for the number of H on even local row-plus-column parity. The opposite strip starts one row farther down, so its corresponding count is 27−A+e+k, where k is zero for top even parity carrying odd sequence indices and one otherwise. Both choices are considered.

`End` groups strips by seam row, cost, use of column zero, pending bits and color counts. Its counts initially assume no H across the seam. The opposite row then completes exactly the pending I and X that acquire one more H neighbor. For the opposite row's X mask, a non-H cell with a horizontal H and no pending bit is already counted. Without a horizontal H, both vertical neighbors would be required. The exact counts give the four allowances. Pairing these groups is an index over physical strips. Every surviving pair of member lists is expanded as a Cartesian product in bounded batches.

## Necessary conditions for chain placement

A domain is a superset of possible sites for a residue or a union of such sets. Intersecting domains with necessary conditions and checking that a union has at least as many sites as the number of distinct positions needing it both preserve every true placement.

### Constraints at vacancies

* An X with exactly two H neighbors must use both as chain partners if it is Q. For each H with k such neighbors at least k−1 must be omitted when k ≥ 2. The code counts one conflict for k ≥ 2 and another for k ≥ 3. This undercounts at k = 4, which is safe. Each omission relieves at most two conflicts, all charged to the color of the omitted X. If the count exceeds twice the allowance, reject. If one fewer omission would be insufficient, a candidate that could relieve no counted conflict is required. An allowance of zero requires every X of its color. A required two-neighbor Q forces both incident H into Q-bonded roles. An H cannot be so forced twice.
* A rigid H has three H neighbors and exactly one adjacent non-H site. If it is not plain, it must bond to that site. With k rigid H sharing a vacant site, at least max(0,k−2) must be boundary plain. The sets of rigid H at different vacancies are disjoint. Subtract these costs from each color's boundary plain allowance. When the remaining allowance is zero, every forced minimum is attained and no other boundary plain H is possible. Any vacancy with two or more such rigid neighbors must then be Q, using two of them. A nonrigid H cannot be one of its partners. A vacancy touching even one such rigid H cannot serve as the ordinary P partner of a different H, since an ordinary P is bonded to at most one H.
* Each ordinary P in the sequence has an ordinary P neighbor. Excluding H and required Q, the program asks for an adjacent free site with another free neighbor for an H that needs an ordinary P. The single H role needs two distinct non-H neighbors. HP and HQ require an H neighbor. The tests may allow extra choices.
* After restricting Q domains, any X outside their union must be omitted. Recompute the conflict bound on the remaining X with the correspondingly reduced omission allowance. Boundary H left only a plain role must fit the plain quota.

### Sequence-specific tests

The labels in the program use the one-based chain indices for named sites. `neighbors` returns the union of the four adjacent masks. The helper `two` requires two distinct adjacent sites. In particular a site between sets A and B must touch both sets and have at least two neighbors in their union.

* H17 and H89 are distinct odd plain sites between HP and HQ. H7, H86 and H97 are the single H positions.
* The long runs of H are 20–24, 39–43, 45–54, 59–65 and 77–83. Their ten endpoints consist of seven HQ (four odd, three even) and the three odd HP sites H65, H77 and H83. Immediately inside these endpoints are ten different plain sites. Each touches a plain site with two plain neighbors. Fourteen sites in the five runs must themselves have two plain neighbors. The other plain positions are H17, H89 and H100.
* The nine Q require the adjacent chain patterns of the given word. For example Q87 lies between H86 and H88, and H88 touches H89. Q55 and Q58 each join a long-run endpoint to one of the mutually adjacent HQ positions H56 and H57. Q8, Q87 and Q98 touch a single H, so none can be committed to two rigid partners. A mask such as `q55` may represent both Q55 and Q58, separated by parity on use.
* H33 to H36 and H83 to H86 must each cross two ordinary P. The bridge tests propagate through two free sites and permit unknown exterior sites.
### How the implementation applies these tests

In `narrow`, the two counts `co` and `ce` charge one omission at each H incident to at least two degree-two X and another at each with at least three. In the color with allowance u and charge c, an X with no conflicting H neighbors is compulsory if c > 2(u−1). When c = 2u, even an X with only one such neighbor must be used. Missing one would allow at most 1 + 2(u−1) charges to be met. An H at a conflict on a color with u ≤ 1 must itself bond to Q. If an X with just two neighbors is required, both are locked to it. An H that would be locked twice is impossible. The operation `qmeet` forbids a locked site from filling a flank of a vacancy other than its compulsory one. Every compulsory two-neighbor vacancy is itself tested for two possible flanks.

The mask `tri` charges one unit at a vacancy shared by three or four rigid H. The mask `quad` charges a second unit for four. The remaining plain allowances are `ro` and `re`. At zero remaining allowance, only an interior H or a rigid H in an already charged group can be plain. The group mask `doub` forces a Q with two rigid flanks. `safe` removes ordinary sites reserved for rigid H from the choices for a nonrigid H. In `hp` a rigid H may still use its own vacancy. The separate `step` mask requires a free ordinary neighbor. A position requiring two P neighbors cannot use a rigid H.

H sites with neither a plain nor HP option must fill the 10 odd and eight even Q-bonded roles. Once a color has that many forced sites, all other sites of that color may be removed from those roles. The subsequent tests restrict every Q to sites touching two appropriate flanks. They use the long runs and named sites above. A union of possible sites for k distinct marked positions must have size at least k. The same test applies to all positions in a fixed color and role. An H outside every nonplain domain needs one of the 13 or 14 plain places.

`values` lists domains in chain order from H7 through H100. `lh` denotes the long HQ ends and `ph` the long HP ends. `nr` covers the ten plain positions just inside those ends, `deep` the other fourteen plain positions in those runs, and `duel` H56 and H57. Domain propagation along the chain enforces the checkerboard phases starting at H7. A mark between adjacent marks needs two distinct possible neighbors. If two consecutive marks have g ordinary sites between them, expand from one through g free steps and take one more neighbor step. The search permits repeated visits among ordinary P at this stage. It omits the prefix through P6 after testing ordinary access at H7.

The recursion in `distinct::solve` and its smaller copy `sd::solve` only removes choices. A site fixed to one mark is unavailable to all others. Each H and each compulsory Q must have an owner. If it has only one possible owner that mark is fixed to the site. Two distinct sites demanding the same owner make a placement impossible. The free ordinary sites omit all H, compulsory Q and already fixed marks. Propagate adjacency in both directions until stable. If any domains still have multiple sites, branch over all choices of a smallest such domain. These rules retain every actual walk. Failure of this recursion rules out that H set. Each success records the whole H set, irrespective of the particular assignment found first.

## Symmetries and the two vector sizes

The binary mask convention uses the least significant bit for the left edge of the rectangle. A bottom row b is preferred to its reversal when b ≤ rev_w(b), equivalent to b shifted left by 10−w being no larger than rev_10(b). `describe` computes a lower threshold `cap` on w. In the original run this shift used a 16-bit unsigned integer even for widths narrower than the row itself. This can wrap for an infeasible width and lower `cap`. It cannot remove a valid orientation. At every feasible width b fits in w bits, so the shifted value fits in ten. The replay retains this loose threshold for reproducibility. The count comparison in `recount.cpp` always uses the actual reversal at w.

Within a bottom-row reflection tie, compare the top row and then the remaining rows from the two outer ends. Keep the lexicographic minimum under that reflection. On a square the minimum of the first and last columns, read in either direction, cannot be strictly less than the minimum of the first and last rows in both directions if the row direction was chosen to minimize this quantity. The implementation compares the two top directions with the bottom in its preferred direction. This retains the preferred orientation even in the presence of extra bottom orientations. The transpose preserves p and the quotas and has its own valid cut. These are optional speedups. The search also requires width ≤ height and width + height ≤ 22.

Columns lie within 16 bits, offset by 3−k so the odd sequence positions are on even coordinate sums. In the large vector, the top seam has row number 13 and the bottom seam 14. The ten possible rows on either side occupy rows 4 through 23. The output shifts H columns by two and omits four initial rows, so parity is unchanged. Rows are cyclic. When the height is at most 14, the preliminary vector reduces row numbers modulo 16, preserving parity. There is no identification in the H rectangle plus its one-site exterior layer. The extra adjacency between exterior layers on a cylinder can only give extra ordinary paths. Each H degree, the degrees at X, and all rigid sites are computed with the correct nonperiodic neighbors.

One exterior layer suffices for reachability while repetitions are permitted. Clamp each coordinate of an ordinary excursion to the H box enlarged by one layer. Changed sites are all on the free exterior, since all Q are inside the original box. Each edge becomes either a step or a stay. Delete stays. Their number is even by parity between the fixed ends. Restore length by backtracking as needed along an exterior edge. A clamped excursion has an exterior site available for this. The requirement of an ordinary neighbor of an ordinary P is also preserved. The prefix access check uses just the first two free steps. Extra adjacencies between the two exterior layers in the cyclic representation cannot sharpen a test involving H or Q.

## Checking the last layouts

`gather.py` normalizes translations with the correct color phase and takes the least tuple over all eight grid symmetries. For each distinct H set, `endcheck.py` starts from scratch. It enumerates all choices of nine X for Q with the right color counts and every pair of H flanks at each, requiring 18 distinct flanks. For consecutive H positions the distance along the word gives the exact path length. A length of one requires an adjacent H. A length of two requires the paired flank, with its Q fixed by that pair. For longer gaps, compute reachability through the required number of ordinary steps avoiding the marked sites. Repetition is allowed for this reachability test. Site ownership, color, flank status and adjacency restrict the resulting H domains. Exhaustive branching visits every remaining one-to-one assignment.

There are seven ordinary P runs, including the prefix. For each assignment, enumerate the self-avoiding routes of each run in the infinite lattice avoiding all 64 marks. The prefix grows backwards from H7. Every other run must reach its second endpoint in exactly the specified number of steps. The remaining Manhattan distance is a lower bound, so longer detours outside the box are included when they fit. An exact recursive search chooses one route per run, requiring their site sets to be disjoint. Any success reconstructs a 99-step string, checks all 100 sites and scores the fold. Thus a true counterexample must be reported. `obstructions.py` also looks for short explanations in terms of one or two runs and reports the sites of unavoidable collisions.

## Arithmetic

All decisions use Boolean or integer operations. The witness check and last Python search use integral complex coordinates of magnitude well below 1,000. All coordinates and unit displacements are represented exactly. Only diagnostic timings use inexact division. The row recurrence uses infeasible cost 63, above the 27-interior limit. At most ten sites can be added per row. For p ≤ 22, each X accounts for at least two of at most 44 exposed H sides, so a complete layout has at most 22 X. More generally a strip of cost at most 16 has at most 16 such sites before joining.

The packed fields at the join are the two X counts and capacities 14 minus the two I counts. Subtracting seam completions from a capacity can make it negative. The first negative byte has its high bit set and the entry is rejected. For surviving entries there is no inter-byte borrow. The sums of like fields are less than 128. Adding 128 minus each threshold sets the corresponding high bit precisely on success without carrying. The differences give the four allowances. Group totals, row sequence counts and products of strip multiplicities are accumulated in 64 bits. Physical strip lists and their offsets fit in signed 32 bits. The joins use bounded blocks of group products.
