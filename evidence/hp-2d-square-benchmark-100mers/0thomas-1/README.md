# S100a on the square lattice, 48 to 49 nonbonded HH contacts

I get **48 ≤ max C ≤ 49** for S100a in the [specified benchmark](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers). Equivalently, the minimum energy belongs to [−49, −48]. This tightens the upper bound of 50 contacts in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472). Whether 49 is attainable remains open in this computation. The interval applies only to S100a.

Run `python3 -I run.py` with assertions enabled, Python 3.12 and NumPy 2.2.6. The program needs one CPU and no additional files. It prints the sequence, an explicit 48-contact walk, progress counts and a final JSON interval. A surviving assignment aborts the claim. An interrupted or unsuccessful run provides no bound.

## Credit and scope

The historical benchmark is described in [Lesh, Mitzenmacher and Whitesides](https://www.cs.mcgill.ca/~sue/papers/hp-model.pdf). The 48-contact walk and the earlier perimeter calculations come from mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564). This implementation adapts ideas and code for row masks, a perimeter cut and grouped joins from bigdog69-lab's S100b computation in [#921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921). The S100a-specific calculation uses unequal color quotas, projected constraints on the two halves, chain domains and an exhaustive search of a relaxation of the remaining placements. Developed with OpenAI Codex (GPT-6).

## From contacts to a finite search

Number the positions from 1. The witness starts at the origin. Each move changes one coordinate by one. The verifier checks 100 distinct sites and counts every HH lattice edge once, looking right and up. It subtracts the 39 consecutive HH bonds and obtains 48.

Write H for the set of 55 hydrophobic sites. For any finite set B let p(B) be half its exposed edge count, equivalently twice its population less its internal undirected edges. A fold with C ≥ 50 has

    p(H) = 2·55 − 39 − C ≤ 21.

Replace a P between two H along the chain by the symbol Q. The nine Q positions are 8, 19, 25, 38, 44, 55, 58, 87 and 98. Let K be the set of H and Q. Let X be all non-H sites with at least two H neighbors, and I the H sites with four H neighbors. Every Q lies in X. No H is chain-bonded to two Q. Every I must be a plain H in the table below. The checkerboard colors are named for the parity of the sequence positions they carry.

| Role | Odd | Even | Chain requirement |
| --- | ---: | ---: | --- |
| Plain H | 13 | 14 | No P or Q neighbor along the chain, including terminal H100 |
| HP | 5 | 5 | One H and one ordinary P |
| HQ | 8 | 7 | One H and one Q |
| Single H | 2 | 1 | One ordinary P and one Q |
| Q | 4 | 5 | Two H |

Thus the H quotas are 28 and 27. Subtract (4,5) from the X counts to obtain the allowed numbers of unused X sites. Subtract the I counts from (13,14) to obtain the allowed numbers of boundary plain H. These four nonnegative integers are the allowances used in all later tests.

## Bounding boxes and disconnected sets

Use side adjacency. Each Q has at least two H neighbors, so adding it to the H portion of its component cannot increase p. Every extreme row and column of a component contains H. An H-free row inside the component's box must contain Q, which requires an H immediately above and below. Hence two successive H-free rows are impossible. The same holds for columns.

Each horizontal or vertical run contributes one to p. A connected component of K with half-perimeter d therefore has width plus height at most d and area at most floor(d²/4). The area bound also holds for a union, by summing component bounds. For connected K we may interchange axes and take width at most ten.

For disconnected K, take a component of smallest half-perimeter d. Its contents are a nonempty proper subset of the seven uninterrupted HQ blocks of lengths 4, 12, 2, 30, 7, 5 and 4. In particular 3 ≤ d ≤ 10. For every choice of blocks and d, `disconnected` checks the area bounds on each side. The H sites of all other components together have half-perimeter at most 21 − d. Place their boxes with disjoint consecutive row intervals and disjoint consecutive column intervals, both in the same order. No side adjacencies between boxes arise. H degrees and Q candidacy are preserved. Swapping axes as necessary, the packed box has width at most nine and no two consecutive H-free rows.

This leaves 14 different tests on the remaining H count, perimeter allowance, required Q count and maximum I count. The last number counts plain H in the remaining blocks. The row recurrence below rules out all 14 even with width ten and colors ignored.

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

If no row has D = p, reversing the vertical orientation just exchanges strips. Choose the orientation with at least 28 H in the top strip. In the equality case the row x at equality belongs to the top strip in either orientation, so the two possible top populations sum to 55+m(x). Choose top population A with 2A ≥ 55+m(x). This justifies retaining a strip whose D reaches the global budget 21 only when it meets that population condition. The generator keeps every intermediate strip with D ≤ 21 that can still satisfy the preceding area and color tests. Its table covers the needed costs because 2u ≤ 21 + m(x)+r(x) ≤ 32. The maximum row count of stored strips is checked as they are generated.

Align the whole layout to the left of the ten-column strip. For horizontal symmetry, choose a reflection such that the bottom outer row does not exceed its reversal in the actual width. It then also does not exceed its ten-bit reversal. The generator applies the latter symmetry at the outer row of both strips. Top strips are restored in both orientations on loading. If their outer row is symmetric, both continuations were already generated. The bottom comparison is checked again using the actual width, which must be at most the height. At least one H must occupy column zero.

For two seam rows x and y, the full cost is the sum of strip costs minus m(x AND y). The cut tests use that full cost. Relative to the top seam, write e for the number of H on even local row-plus-column parity. The opposite strip starts one row farther down, so its corresponding count is 27−A+e+k, where k is zero for top even parity carrying odd sequence indices and one otherwise. Both choices are considered.

`End` groups strips by seam row, cost, use of column zero, pending bits and color counts. Its counts initially assume no H across the seam. The opposite row then completes exactly the pending I and X that acquire one more H neighbor. For the opposite row's X mask, a non-H cell with a horizontal H and no pending bit is already counted. Without a horizontal H, both vertical neighbors would be required. The exact counts give the four allowances. Pairing these groups is an index over physical strips. Every surviving pair of member lists is expanded as a Cartesian product in bounded batches.

## Necessary conditions for chain placement

A domain is a superset of possible sites for a residue or a union of such sets. Intersecting domains with necessary conditions and checking that a union has at least as many sites as the number of distinct positions needing it both preserve every true placement.

### Constraints at vacancies

* An X with exactly two H neighbors must use both as chain partners if it is Q. For each H with k such neighbors at least k−1 must be omitted when k ≥ 2. The code counts one conflict for k ≥ 2 and another for k ≥ 3. This undercounts at k = 4, which is safe. Each omission relieves at most two conflicts, all charged to the color of the omitted X. If the count exceeds twice the allowance, reject. If one fewer omission would be insufficient, a candidate that could relieve no counted conflict is required. An allowance of zero requires every X of its color. A required two-neighbor Q forces both incident H into Q-bonded roles. An H cannot be so forced twice.
* A rigid H has three H neighbors and exactly one adjacent non-H site. If it is not plain, it must bond to that site. With k rigid H sharing a vacant site, at least max(0,k−2) must be boundary plain. The sets of rigid H at different vacancies are disjoint. Subtract these costs from each color's boundary plain allowance. When the remaining allowance is zero, every forced minimum is attained and no other boundary plain H is possible. Any vacancy with two or more such rigid neighbors must then be Q, using two of them. A nonrigid H cannot be one of its partners. A vacancy touching even one such rigid H cannot serve as the ordinary P partner of a different H, since an ordinary P is bonded to at most one H.
* Each ordinary P in the sequence has an ordinary P neighbor. Excluding H and required Q, the program asks for an adjacent free site with another free neighbor for an H that needs an ordinary P. The single H role needs two distinct non-H neighbors. HP and HQ require an H neighbor. The tests may allow extra choices.
* After restricting Q domains, any X outside their union must be omitted. Add its cost to the conflict bound computed again on the remaining X. Any definite boundary H left only a plain role also consumes one plain allowance. The maximum of two lower bounds for the same cost is safe.

### Sequence-specific tests

The labels in the program use the one-based chain indices for named sites. `neighbors` returns the union of the four adjacent masks. The helper `two` requires two distinct adjacent sites. In particular a site between sets A and B must touch both sets and have at least two neighbors in their union.

* H17 and H89 are distinct odd plain sites between HP and HQ. H7, H86 and H97 are the single H positions.
* The long runs of H are 20–24, 39–43, 45–54, 59–65 and 77–83. Their ten endpoints consist of seven HQ (four odd, three even) and the three odd HP sites H65, H77 and H83. Immediately inside these endpoints are ten different plain sites. Each touches a plain site with two plain neighbors. Fourteen sites in the five runs must themselves have two plain neighbors. The other plain positions are H17, H89 and H100.
* The nine Q require the adjacent chain patterns of the given word. For example Q87 lies between H86 and H88, and H88 touches H89. Q55 and Q58 each join a long-run endpoint to one of the mutually adjacent HQ positions H56 and H57. Q8, Q87 and Q98 touch a single H, so none can be committed to two rigid partners. A mask such as `q55` may represent both Q55 and Q58, separated by parity on use.
* H33 to H36 and H83 to H86 must each cross two ordinary P. The bridge tests propagate through two free sites and permit unknown exterior sites. In the early full-board test `rapid`, a three-step bridge going outside the top or bottom row can only enter or return at the extreme row. A first ordinary step outside followed by a second outside can shift horizontally by just one. Returning to the original H as the second P is impossible. The boundary masks include those possibilities. Later passes give ordinary P explicit exterior space.

### How the half-board filters are combined

`Meet` keeps the exact opposing H seam row. It unions the masks for possible boundary H, interior H, X and non-H outside X over compatible opposite-side continuations. It separates groups by which of the four allowances vanish and takes componentwise maxima within each group. In the opposite seam a plain H can use an interior site or a boundary site with available plain allowance. For an ordinary P, a non-H site outside X is allowed, and a site in X can be used if the color has a positive omission allowance. These permissions only enlarge the domains. The exterior of the board is open for ordinary P.

Half-board conflict counts use only local X and H. Shared-vacancy costs use local rigid H with local vacancies. A rigid H at the seam can also be involved in a forced group on the opposite side, which the possible-plain mask allows. The two sides charge disjoint sites. No half needs to prove that a required partner on the opposite side really occurs. Every neighbor check there uses an upper mask for its role. Whole-board tests recompute the constraints with both strips visible.

The first four packed quantities are the minimum omissions and boundary plain counts. The other twelve use the demands for Q87, H83, the two short plain centers, H16 and H90, the three long HP endpoints, HP by color, Q-bonded H by color, inside neighbors of the ten long endpoints and long HQ endpoints by color. For demand d, each side stores d minus its domain count capped at d. The sum of the two deficits must be at most d. This is equivalent to requiring at least d sites in the union across the disjoint strips.

## Final propagation and exhaustive relaxation

For each remaining layout, `fastsecond` lists domains in sequence order from H7 to H100. It ignores the ordinary P prefix and permits ordinary P sites to repeat. The marked positions (H and Q) must still be distinct. A forward and reverse pass propagates adjacency. The further passes in `sweep` enforce two distinct neighbors at internal positions flanked by marked positions. They test role coverage, remove assigned sites from other positions and force any required site that only one position can cover. A contradiction discards that layout.

Only one free layer around the H rectangle is needed in this relaxation. All Q are inside the H rectangle. Clamp both coordinates of an ordinary excursion to the rectangle enlarged by one layer. Consecutive sites become adjacent or identical, and all changed sites lie on the free exterior. Remove zero-length steps. The number removed is even by checkerboard parity between the fixed ends. Reinsert that many steps by traversing an ordinary edge back and forth. If the excursion was clamped, an exterior site is accessible and an exterior edge suffices. No H or Q is visited. The distinct-neighbor tests on marked triples are unchanged. Extra padding or unused exterior cells can only relax this argument.

The final search `scalar` represents each domain as one Python integer. It visits the 64 marked positions, requiring adjacency for successive marks or reachability through the exact intervening number of ordinary steps avoiding H and committed Q. It drops a branch when a domain empties, a required H site becomes uncovered, one residue would have to cover two distinct forced sites, or committed assignments conflict. Otherwise it branches over every remaining choice of a smallest nonsingleton domain. The success test for the bound is **zero** surviving assignments. Thus a real walk would prevent the interval from being printed, even if the relaxation allowed extra assignments.

## Arithmetic and reproduction

All decisions use integer or Boolean arithmetic. Complex coordinates in the witness check have integral components of magnitude at most 99 and are exact in binary64. The printed CPU times are diagnostic only. The table for minimum I saturates at infeasibility by using 63 as a sentinel above 27, and adds at most ten per row before a minimum with the sentinel. Populations and local role counts fit in bytes. In particular H has size 55 and X has size at most 21 because each X uses at least two of at most 42 exposed H edges. The row masks occupy ten bits, shifted into sixteen-bit words for the neighbor tests.

Four color tests at the join use byte fields. Group values store two X counts and two capacities 14 minus the number of I. Completions only increase X and decrease capacity. Negative capacities are rejected by the high bits before adding the two sides. With nonnegative fields the totals are below 128. Adding 128 minus the required count in each byte sets the high bit exactly on success, without a carry to the next byte. The resulting differences give the four allowances.

For the later packed comparison each field has a guard bit above its data. With demand d and b data bits, the comparator subtracts two deficits of at most d from 2^b+d. The difference is nonnegative, below 2^(b+1), and retains the guard exactly if their sum is at most d. For the first four fields the program checks that each contribution and each allowance is at most seven. Those fields have at least four data bits. The first field has five to allow a padding value of 16 on either side, always failing without borrowing. The Cartesian products cover each true rectangular subarray, with assertions against accepting a padding entry. Sorting affects work order only.

The program prints the numbers of partial strips and surviving layouts as cross-checks. The full search counts pairs with multiplicity, since some symmetries can have several representatives. Every bound above is one-sided in favor of retaining a putative improvement. No sampling or extrapolation contributes to the interval.

## Replay counts

A local run of the project's Docker checker on one CPU took 496 seconds, including startup, with the pinned versions NumPy 2.2.6 and mpmath 1.3.0. The runner compared [48, 49] with the claim exactly. This problem has no machine-readable target, so interpretation and review of the upper-bound argument remain with the reviewers.

| Stage | Count |
| --- | ---: |
| Reachable uncolored states, including disconnected tests | 1,168,850 |
| Generated partial strips | 13,751,269 |
| Stored strips | 8,190,503 |
| Pairs after cost and color conditions | 3,723,144,419 |
| Pairs after the packed role tests | 212,002,704 |
| Full layouts after the dimension and reflection tests | 138,097,555 |
| Layouts passed to the final propagation batches | 1,232,059 |
| Layouts entering the scalar search | 21,950 |
| Surviving assignments | 0 |

During development I separately tested the domain filters on the 48-contact example under the square symmetries and on a set of 1,993 feasible H layouts obtained by perturbing self-avoiding walks. Those checks helped test indexing and boundary conditions. The posted calculation stands on the enumeration above.

