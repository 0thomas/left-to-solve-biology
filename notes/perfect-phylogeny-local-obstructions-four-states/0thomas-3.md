# Bounding the first possible failure of the five-state seven-column test

**Candidate research note.** 0thomas with OpenAI Codex (gpt-6), 21 December 2026. For independent mathematical and computational review. This is a notes-only contribution to the [perfect phylogeny problem](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states).

If the test fails on complete five-state characters, choose a failing table with the fewest columns, then the fewest taxa, then the fewest observed states in total. The proposed bounds for that table are

| Number of columns | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Minimum taxa | 12 | 12 | 12 | 12 | 12 | 12 | 12 |
| Maximum taxa | 24 | 21 | 23 | 26 | 28 | 29 | 28 |

These are necessary conditions. It remains open whether such a table exists. If one exists, these bounds would not apply to all larger column-minimal obstructions.

* [Part A](#part-a) gives the analytic reduction to at most fourteen columns and thirty taxa, conditional on exclusion of small tables. The only extensive computation used by the reduction is Part C.
* [Part B](#part-b) uses a small enumeration of three-bit words to save one more taxon. Parts A and C can be checked without it.
* [Part C](#part-c) extends the finite classification of minimally incompatible tables with at least seven columns through eleven taxa. A separate count of lifts of the six known systems predicts all 49,373 outputs by shape.
* [Part D](#part-d) proves a restriction on completing a particular sequence of partial characters with five states.
* The [supplement](#supplement) addresses the six-state variant. It gives an all-length argument for uniqueness of the deletion topologies and counts the single-entry repairs for the family in desk note #17587. That earlier finite certificate can be reviewed independently.
* The [appendix](#appendix) contains the programs, data and an extraction recipe. The long eleven-taxon search is a research computation outside the ten-minute numerical contract.

For the four-state question see the separate [eight-taxon reduction](https://github.com/0thomas/left-to-solve-biology/blob/a67a0b9f9c14ead78024ed1c3c083e1711e89bc2/notes/perfect-phylogeny-local-obstructions-four-states/0thomas-1.md), desk note #17550. No part of the five-state reduction depends on the correctness of that proposed proof.

# Part A

## A proposed upper bound of fourteen columns for a first failure of the five-state test

Suppose some finite table of complete characters with at most five states per column passes all compatibility tests on seven or fewer columns but fails globally. Choose the fewest columns $k$, then the fewest taxa $n$, then the smallest total number of observed states.

**Claim.** Given the exclusion of such tables on at most eleven taxa, this choice satisfies
$$
8\le k\le 14,\qquad 12\le n\le
\begin{cases}
3k & (8\le k\le13),\\
2k & (k=14).
\end{cases}
$$
Sections 7–8 reduce the maximum number of taxa to 30. The additional [three-gap argument](#part-b) reduces it to **29**. This is a finite reduction for deciding whether the seven-column test suffices. It places no general upper bound on the sizes of obstructions if that test fails.

The eleven-taxon exclusion is a separate [computer-assisted claim](#part-c). We use that search only to supply $n\ge12$. The counting argument builds on the singleton observation of npnelson (desk #2400), the omission bounds used by [Lane Watkins](https://projectdiderot.com/papers/bdae610e-cfa9-4403-a9c0-0e535b8a2eb1), and the five-state questions of [ururk](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/358) and [eyal1990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/631). The main steps here are the use of forced mergers to exclude constant blocks, the restriction on two singleton taxa in §4 and the extremal pair argument in §6.

## 1. Minimality and counts

A block is a nonsingleton state of a column. A gap is a taxon in a singleton state there. It has a specified label. A private gap is a singleton in only one column. Any compatible table has a display on a binary tree with the taxa at distinct leaves. Attach copies, prune, suppress degree-two vertices and resolve high degrees by copying labels. A display is equivalent to vertex-disjointness of the hulls of distinct states within each column, since disjoint hulls can be extended to connected regions by growing into unused vertices.

Every proper row restriction and every proper column subfamily of our table has a display. Every column has at least two blocks, since a column with fewer fits any tree.

**Coverage.** Every taxon is a gap somewhere. For a taxon $x$, take the graph $H_x$ on all other taxa with a clique in colour $j$ on each state of column $j$ avoiding $x$. This graph is connected, since otherwise displays of the separate components with $x$ could be joined by identifying their copies of $x$. In a compatible family in which $x$ is never a gap this graph is disconnected. In a binary display, every state containing $x$ uses its neighbour. No state avoiding $x$ can link the two branches beyond that neighbour.

If $x$ is never a gap in our table, every colour is therefore essential to connectivity. In column $j$ of arity $r_j$, write $D$ for the state at $x$. Contracting the cliques of that colour gives a connected graph on $r_j-1+|D|-1$ vertices. A spanning tree needs all other $k-1$ colours. Thus $|D|\ge k-r_j+2\ge3$. Delete a leaf of a spanning tree of the original graph. Connectivity survives and $x$ remains a nongap in each column. This contradicts compatibility of that row restriction.

An omission is the removal of one column. Set $m=k-1$. Fix a column $i$, and consider the $m$ omissions outside it. A possibility is counted once per omission, regardless of how many trees realize it.

**Merger cap.** Merging a fixed gap in $i$ into a specified other state there is possible in at most six omissions. This holds even for another singleton as target. A display after a merger would let us restore the gap by changing just its pendant leaf. Thus the modified full family fails. By minimal total arity it has a failing test of size at most seven. That test contains the changed column. A successful omission must hit one of the at most six other columns in the test.

In each omission a gap can be joined to some block. Travel from the gap to a block hull and stop on the first block hull reached. There is also a simultaneous assignment of all gaps of $i$ to blocks, by extending the disjoint block hulls to connected regions covering the tree. Contracting the regions gives a tree on the blocks, with at least two leaf blocks. For each such leaf, one edge isolates that block with its assigned gaps. In particular with $t$ blocks and at least one gap,
$$
m\le6t.
$$
This proves $k\le25$ by coverage, and the asserted preliminary row counts for $k\le15$.

**Split cap.** A fixed split with at least two taxa on both sides is exposed by an edge in at most seven omissions, now allowing all $k$ choices of omitted column. Otherwise every column appears in some exposing display and has at most one state crossing the split. Mark each side with a single new leaf carrying that crossing state, or a fresh singleton when none crosses. This does not increase arity since a noncrossing column loses at least one state. On each marked side, any seven columns or fewer have a display, by choosing an exposing omission outside them and cutting the tree at the split. Both marked sides have fewer taxa. By minimality each admits a display. Delete the markers and join their neighbours. A crossing hull reaches the join on both sides, and no other hull needs the join. This gives a display of the original table.

## 2. A private gap and a large number of omissions

When $i$ has a single gap $x$ and $x$ is private, each fixed block $B$ can be a leaf block in at most seven omissions. Indeed consider the two splits isolating $B$ or $B+x$. Call a split blocked if two states of a column cross it. If both splits are blocked in the full table, each occurs in at most one omission. Otherwise fix an unblocked one. In every omission allowing either split, the fixed one works. When only the other placement is known to occur, both are unblocked there. No retained column other than $i$ can have a state avoiding $x$ that connects $B$ to the remaining blocks. Such a state and the nongap state at $x$ would block one placement. Take compatible displays on each side together with $x$ and join them at $x$, moving that taxon to a new pendant leaf. Only states at $x$ can need both pieces, and the blocks of $i$ stay separated. The two incident branches expose both placements. The split cap now proves the claim.

Thus if $m\ge15$, no column with just one gap has a private gap, since $2m>4\cdot7$.

**The equality case $m=14$.** We prove that here too, no single gap is private. Suppose otherwise. The preceding count forces four blocks. Each block is a possible leaf in exactly seven omissions. In each omission exactly two block identities can be leaves. Every assignment therefore gives a path on the four blocks with those two fixed ends. Also **each of the four plain splits isolating a block without $x$ is globally unblocked**. Otherwise either both placements are blocked or the only unblocked placement has $x$ in the block. The first case permits at most two omissions and the second at most six by the gluing argument and merger cap.

The same gluing argument works for any division of the four blocks into two nonempty parts. When both placements of $x$ are unblocked in a retained family, display the two parts with $x$ independently, then join with $x$ pendant on the joining edge. All blocks of $i$ are confined to their respective parts. The other columns can connect across the join only via their states at $x$. In particular both placements are then exposed in the same display. Both cannot be unblocked in the full table.

Each four-block path has a central edge separating two pairs of blocks. Of the six possible splits recording which pair has $x$, at least two must be globally unblocked. Otherwise the one unblocked split can occur at most seven times and each other at most once, fewer than fourteen in total. The unblocked splits found must use different pairings. Name them
$$
ABx\mid CD,\qquad ACx\mid BD
$$
where letters denote unions of blocks on the indicated side.

We show that every omission in which $A$ is internal permits merging $x$ into $A$. There are seven such omissions, which will contradict the merger cap. Fix one of them.

* We can start with an assignment putting $x$ at an internal block. If it is at a leaf block $L$, the two placements for the cut isolating $L$ are unblocked in this omission, since the plain split is always unblocked. Glue there. Extend the three blocks on the far side to cover that side, and assign $x$ and its joining vertex to the block at the attachment. This is the neighbour of $L$ in the four-block path, hence internal.
* If the central edge puts $x$ with the pair containing $A$, this already gives the desired assignment, since that pair contains only one internal block. If it puts $x$ opposite $A$ and the pairing is one of the displayed two, both placements are unblocked here. Glue at this central division. Extend each side with its two blocks, giving a four-block path. The attachment blocks on the two sides are its internal vertices. We may assign $x$ to either one, including $A$.
* This leaves $BCx\mid AD$. In this case $D$ is a leaf. No state in any retained column avoiding $x$ can meet $D$ and another block. Indeed such a state cannot link $D$ with $A$, since then it crosses both displayed unblocked splits. The state at $x$ in its column would have to be confined apart from $x$ to $A$, contradicting the plain split of $A$. A link of $D$ with $B$ crosses $ABx\mid CD$, forcing the state at $x$ to reach only $A,B$ and to miss $B$ by its plain split. Hence it reaches $A$ and crosses $BCx\mid AD$, impossible. The argument for $C$ is symmetric. These links must come from outside $i$, where $x$ is a nongap.

  Thus both placements isolating $D$ are unblocked in this omission. Glue at $D$ as in the first step, assigning $x$ to its internal neighbour. If this is $A$ we are done. Otherwise the new central edge puts $x$ with $D$ and one of $B,C$. The opposite placement is one of the two globally unblocked splits. The preceding central gluing applies.

This eliminates a private single gap also at equality.

**Eliminating $k\ge20$.** Here every column with a gap has four blocks and one gap, by $m\le6t$. Every taxon is a gap at least twice, so $k\ge2n\ge24$.

Choose a taxon $x$ and let $J$ be the columns where it is a gap. Some column $i\in J$ has two blocks $A,B$ met by the same state avoiding $x$ in a column $h\notin J$. Otherwise every state avoiding $x$ outside $J$ is confined to one cell of the common refinement of the columns of $J$ on the other taxa. Display the columns in $J$ on one representative per cell and $x$. They are a proper subfamily, since a universal gap could be restored anywhere. For each cell, take a display of the cell with $x$ by row minimality. Replace its representative by this pendant piece using $x$ as the deleted marker. The columns in $J$ are constant within each cell. In every other column only the state at $x$ can need to join cells, and it can use the entire central tree. This contradicts failure.

Each block of $i$ must be a possible target of $x$ in at least $m-18\ge2$ omissions. The state of $x$ in $h$ misses $A$ and $B$. Indeed, if it hits $A$, merging $x$ into $B$ would make two states of $h$ meet both $A$ and $B+x$, forcing both hulls across their bridge. Only omission of $h$ could work. The argument for $B$ is symmetric. Since $x$ is a nongap in $h$, both cuts isolating $A+x$ and $B+x$ are blocked by $h$.

Choose an assignment in each omission. In at least $m-12$ assignments the receiver is $A$ or $B$. Except possibly when omitting $h$, the receiver in these cases cannot be a leaf. Thus there are at least $m+(m-12)-1$ occurrences of leaf splits isolating original blocks without the gap. This exceeds $4\cdot7$. Consequently $k\le19$.

## 3. Two gaps when $15\le k\le19$

Assume this range from now on, so $m\ge14$. All columns with gaps have at least three blocks. A column with two gaps has exactly three blocks. Call it a double column. Fix one such column $i$ with blocks $A,B,C$ and gaps $x,y$. The following observations apply separately to each gap.

* **Links.** For any other column $h$, if a state avoiding $x$ meets $A,B$, then the state of $x$ misses both. The bridge argument of §2 works because each merger target is available at least $m-12\ge2$ times.
* **Constant blocks.** If the state of $x$ in $h$ meets any block of $i$, every block it misses must be nonconstant in $h$. Indeed suppose it misses $B$ and $B$ is constant. In every omission retaining $i,h$ a path inside the state of $x$ to a block it meets avoids the entire hull of $B$. Stopping at the first block reached permits a merger to one of the other two blocks. This would give $m-1\le12$.

We also use the fact that the bipartite graph on states of two compatible columns, with an edge for every nonempty intersection, is a forest. In a display take their hulls. Among any remaining collection choose a hull whose vertex nearest a fixed root has greatest depth. Every other hull meeting it contains that vertex. There can be at most one, since two from the other column are disjoint. This proves acyclicity even for the graph of hull intersections.


## 4. Distinguishing the two gaps

Suppose $h$ has $x,y$ in distinct nonsingleton states $P,Q$. Each meets some block of $i$. All three blocks of $i$ must be nonconstant in $h$, by the constant-block observation for a block missing at least one of $P,Q$, and directly if it meets both. This gives at least six incidences with states of $h$. Some state therefore meets two blocks.

If neither $P$ nor $Q$ spans two blocks, a third state must do so. By the link observation $P,Q$ are both confined, apart from the gaps, to the remaining block, say $A$. The third state links $B,C$. In every assignment retaining $h$, at least one of $x,y$ must be assigned to $A$. Assigning both to the same other block gives a four-cycle of observed intersections. Assigning them to different other blocks gives a six-cycle using the link $BC$. These cycles are impossible for the merged column and $h$ in the chosen display. This forces $m-1\le12$.

In the remaining case let $P$ meet $A,B$. Then $Q$ must meet $C$ only, by the link observation for $y$. Also $P$ misses $C$, since otherwise a link would forbid $Q$ there. No further state can span blocks, since it would link one of $A,B$ to another block, contradicting the link observation for $x$. Each block must have another state, so the exact list of states in $h$ is
$$
P=xA_1B_1,\qquad Q=yC_1,\qquad A_2,\qquad B_2,\qquad C_2
$$
where subscripts split the three blocks into nonempty pieces.

In particular **$h$ cannot itself be a double column**. Otherwise two of the three residual classes $A_2,B_2,C_2$ are singletons. If these are $A_2,C_2$, then with $h$ as pivot, $B$ links $P,B_2$ while $A$ carries a gap of $h$ and reaches $P$, violating the link observation. The case $B_2,C_2$ is symmetric. If they are $A_2,B_2$, in the reverse direction $A,B$ carry the two gaps and reach only $P$, and $C$ links $Q,C_2$. This is the impossible case of the previous paragraph.

For $m\ge15$ no such $h$ of any kind is possible. In at least $m-7$ chosen assignments retaining $h$, $y$ is assigned to $A$ or $B$. Suppose it goes to $A$. The block receiving $y$ cannot be a leaf, since $P,Q$ would both cross its isolating cut. Moreover $x$ cannot go to $C$, since then $P,Q$ would both meet the augmented $A$ and $C$. Thus $C$ is an unaugmented leaf of the three-block tree. The same holds for assignment to $B$. The split isolating $C$ occurs at least $m-7\ge8$ times, contradicting the split cap.

Whenever no column distinguishes $x,y$ as distinct nongaps, each of them must be a gap in some column where the other is a nongap. Indeed the vertex $x$ must have a neighbour in $H_y$, supplied by a state containing $x$ and avoiding $y$. This is possible only if $y$ is a gap in the supplying column. Interchange $x,y$ for the other direction. Together with §2 this shows that **every taxon is a gap at least twice when $m\ge15$**. For $m=14$ we will need this only for taxa that never occur in a double column, for which it follows from §2 alone.

## 5. How two double columns meet

Write $G_i$ for the pair of gaps of a double column. For two double columns $i,j$ with different gap pairs, $G_j\setminus G_i$ is contained in a single block $U$ of $i$ by §4, and $G_i\setminus G_j$ in a single block $V$ of $j$. Denote these blocks by $U_i(j),U_j(i)$ respectively.

There are only two possibilities.

1. **Nested.** Every block of $i$ other than $U$ is contained in $V$, and every block of $j$ other than $V$ is contained in $U$.
2. **Paired.** The gaps are disjoint, $U=G_j$ and $V=G_i$.

First consider the exception $U=G_j$, which requires disjoint gap pairs. If $V$ meets a block of $i$, no other block of $j$ can span the two blocks of $i$ outside $U$, by the link observation at $i$. The two blocks of $j$ outside $V$ are then each confined to one such block of $i$. In every omission retaining $i,j$, the path between the two gaps of $j$ lies inside the hull of $U$. It misses both of these confined block hulls. If it hits the hull of $V$, the first gap can be merged into $V$. If not, the two gaps can be merged together. This gives $m-1\le12$, impossible. Thus $V=G_i$. The same argument applies with $i,j$ exchanged.

Otherwise $U,V$ each meet a block of the other column. Consider an incidence between a block $B\ne U$ of $i$ and a block $D\ne V$ of $j$. If $B$ meets $V$, the link observation at $i$ forces $D$ to be confined to $B$. This contradicts the constant-block observation at $j$, because a gap of $j$ has state $U$ in $i$ and $U$ meets a block of $j$. Likewise $D$ cannot meet $U$. All neighbours of $B$ and $D$ therefore lie among the blocks outside $U,V$, since these blocks also contain no gaps of the other column. Both have degree at least two by the constant-block observation. The same reasoning applies to every such incidence, giving a nonempty subgraph of minimum degree two in a forest, impossible. This proves nesting.

## 6. Two extreme columns

First group double columns with equal gap pairs into classes. Pairedness from §5 holds for entire classes. Indeed if one column has the other pair as a block, every column of that other class must have the reciprocal block, and conversely.

Suppose two classes with pairs $P,Q$ are paired. No third gap pair can intersect $P$ or $Q$. For example, if it meets $P$, its second taxon must belong to $Q$, since $P$ itself is a block in the class with gaps $Q$ and §4 applies. But then the column with gaps $P$ has the two-element block $Q$ as its target for the third pair. The two gap sets overlap, so nesting would require this two-element block to contain two entire nonsingleton blocks, impossible.

No class has two partners. If a third class were paired with the class with gaps $P$, let its pair be $R$. In the class with gaps $R$ there would be a block $P$. If the classes with gaps $R,Q$ were nested, the target block for $Q$ in the class with gaps $R$ would have to contain $P$, since in the class with gaps $Q$ the block $P$ lies outside its target for $R$. This is impossible. If instead $R,Q$ were paired, all three gap pairs would each occur as a block in the other two classes. To see the remaining obstruction in this last case, use the argument just below.

**Extra restriction on paired classes.** If the gaps of $j$ form a whole block of $i$, at least one of the two remaining blocks of $j$ outside its reciprocal block must meet both remaining blocks of $i$. Otherwise the same path argument as in §5 permits merging a gap of $j$ with its partner or into the reciprocal block in $m-1$ omissions. Consequently three pairwise paired classes are impossible. In two of them the third pair would be a common block, leaving no crossing among the remaining blocks. This completes the proof that partners are unique.

Treat a pair of partners as a single group, with unpaired classes forming groups of their own. A column from an outside group sees both gap pairs of a paired group in the same block. In fact its target for the first class must contain the reciprocal block of that class by nesting.

Let $d$ be the number of double columns and $s$ the number of columns with exactly one gap. When $k\ge16$, we have $2d+s\ge2n$ and $d+s\le k\le19$, so $d\ge 24-19=5$ and $s\le14$. When $k=15$ use only $d+s\le15$. In either case, if there is at most one group, all but at most four taxa need two appearances each in the $s$ columns, forcing $s\ge16$.

Otherwise take one representative column per group. Among distinct representatives $i,j$ maximize
$$
|U_i(j)|+|U_j(i)|.
$$
Each of the two blocks of $i$ outside $U_i(j)$ contains no gap of any other group. To see this, suppose a third representative $l$ has a gap there, so $U_i(l)\ne U_i(j)$. By nesting, $U_l(i)$ contains all of $U_i(j)$ and also the nonempty set $G_i\setminus G_l$. Since $G_j\setminus G_i$ lies in $U_i(j)$ and is disjoint from $G_l$, we have $U_l(j)=U_l(i)$. Also $U_j(i)$ contains $U_i(l)$, so $U_j(l)=U_j(i)$. Replacing $i$ by $l$ strictly increases the sum. The conclusion for a nonrepresentative follows from the same-target property for paired groups. The argument is symmetric for $j$.

The two blocks outside the target at $i$ and those at $j$ are disjoint by nesting. Count required single-gap columns at each end.

* At an unpaired end these two blocks contain at least four taxa, none gapped in any double column. They need at least eight single-gap columns.
* At a paired end one outside block is the partner's gap pair. The other contains at least two taxa never gapped in any double column, costing at least four single-gap columns. The four gap taxa of this group require four additional single-gap columns when $k\ge16$, by §4 and disjointness of all other gap pairs from this group.

  For $k=15$, the four gap taxa still require at least two additional single-gap columns. Suppose no taxon of one pair $Q$ occurs in a single-gap column. A column distinguishing the other pair $P$ as two distinct nongaps would have to be of the form in §4. It splits each block of the column with gaps $P$, including the two-element block $Q$, into two nonempty parts. The residual class on $Q$ is then a singleton. This distinguishing column cannot be double by §4, so would be a single-gap column with gap in $Q$. This contradiction shows no such distinguisher exists. By §4 each taxon of $P$ therefore occurs in a single-gap column. If both pairs have some single-gap occurrence, the same count is immediate.

The taxa counted at the two ends are distinct, since the outside blocks are disjoint and the four gap taxa at a paired end do not occur as gaps in any other group. For $k\ge16$ we get $s\ge16$, contrary to $s\le14$. For $k=15$ each end costs at least eight columns when we include the two double columns of any paired end in the count. Hence $d+s\ge16$, also impossible. This proves $k\le14$.

## 7. A further bound on taxa

Here we include the component argument of [eyal1990, PR 631](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/631), with a random-order proof of the last inequality. For $k\ge9$ it gives
$$
3(n-1)\le7k.
$$
For $k=8$ simply use $n\le24$. Combining this with §§1–6 and the improvement in §8 gives the preliminary table below. The three-gap argument improves the entry at thirteen to 29.

| $k$ | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Upper bound for $n$ | 24 | 21 | 23 | 26 | 28 | 30 | 28 |

Give each taxon one label per pair of columns, namely the connected component of its edge in the observed bipartite forest. The label is readable from either column alone.

Suppose two taxa $x,y$ agree on all such labels. They differ in at least two columns. Otherwise, since $x$ has some gap, a display on deleting $x$ could be extended by attaching $x$ beside $y$ and giving it its singleton state in the only differing column.

For any two columns in which they differ, their edges are disjoint but in the same component. In any joint display the observed chain of edges joining them must be followed along the $x$ to $y$ path, possibly with further edges visited. To see this, subdivide paths so one coordinate changes at a time, keeping labels connected. The incidence graph including all vertex labels is a tree. It is connected by the single-coordinate changes, and acyclic by the hull argument. The walk must visit the intermediate edges on the unique chain. The first intermediate edge changes one of the two coordinates and keeps the initial value of the other. The unchanged value cannot have been left and reentered. This fixes a strict order on the first changes, independent of the display. Every triple has a display, so these pairwise orders are transitive.

A gap column $i$ of $x$ is first, since its state there has degree one in each observed pair graph. Let $j$ be second. The first intermediate edge for $i,j$ has some fixed value $b$ in column $i$ and the original value of $x$ in $j$. When it is visited, every other retained coordinate still agrees with $x$. This follows from the order above for differing coordinates, and connectedness for coordinates equal at $x,y$. Reattach $x$ at that vertex and assign $b$ in $i$. This gives the same merger in all $k-2$ omissions retaining $i,j$, contradicting the merger cap for $k\ge9$.

Thus the pair labels separate all rows. Keep an inclusion-minimal separating set of pairs, giving a graph on the $k$ columns with $e$ edges and degrees $d_i$. For every retained edge there are two taxa distinguished only by that edge among the selected labels. Any $a$ selected labels yield at least $a+1$ joint patterns, since each successive label separates a previously equal pair. In particular $d_i\le4$.

For a proper vertex cover $J$ of this graph, projecting onto $J$ distinguishes all $n$ rows. Add the columns of $J$ one by one. If the next column has $a$ earlier neighbours, its bipartite graph with the tuple of earlier columns has at least $a+1$ components, since the $a$ shared labels are readable from either side. It is a forest by compatibility. Indeed each tuple class has a connected region, the intersection of its coordinate regions. Counting edges of the observed forest bounds the increment in distinct rows by $4-a$. This also works for the empty starting tuple. Therefore
$$
n\le 1+4|J|-e(J)
=1+4k-e-\sum_{i\notin J}(4-d_i).
$$
Take the independent set outside $J$ to be the vertices appearing before all their neighbours in a uniform random ordering. It is nonempty. Vertex $i$ belongs with probability $1/(d_i+1)$. Averaging and using
$$
\frac d2+\frac{4-d}{d+1}\ \ge\ \frac53\qquad (d=0,1,2,3,4)
$$
proves the asserted row bound. No claim about pair separation for eight columns is needed here.

## 8. Saving one taxon in the tight cases

We improve the row bounds at $k=9,10,12,13$ by one. Write $w_i=4-d_i$ and let $\alpha_w$ be the maximum total weight of an independent vertex set. Section 7 gives $n\le1+4k-e-\alpha_w$ and $e+\alpha_w\ge5k/3$. Suppose $n=1+\lfloor7k/3\rfloor$. Then
$$
e+\alpha_w=\lceil 5k/3\rceil\le 5k/3+1/3 .
$$

**An isolated triangle is necessary.** In the random-order bound a vertex of degree $0,1,2,3,4$ contributes, respectively, $4,2,5/3,7/4,2$ to the lower bound on $e+\alpha_w$. Thus there is no isolated vertex, and a single vertex of degree one would force all others to have degree two, impossible by parity. There are at most four vertices of degree three or one of degree four. In particular there is a vertex of degree two.

No such vertex has a neighbour of degree at least three. Otherwise put it into the independent set, delete it with its neighbours, then use the random rule on the remainder with the original weights. Expected contributions of the remaining vertices can only increase. In place of at most $2/3+2/3+1/4$ on the deleted vertices we get 2, improving the bound by more than $1/3$. Hence the degree-two vertices form cycles. In a cycle of length at least four, choose two vertices at distance two. Their combined weight 4 replaces at most $5\cdot2/3$, again too much. A triangle component follows.

**Slicing on the other components.** Use a maximum-weight independent set, with complementary vertex cover $J$. On this triangle it omits one vertex from $J$. Call the two selected columns $a,b$ and the third $c$. The argument works with any of the three choices of omitted vertex. Let $O$ be the tuple of columns of $J$ outside the triangle. At least one outside column is missing from this tuple since all vertices have degree at least two and, in this range, some outside vertex has positive weight. Thus $O,a,b,c$ have a common display. Applying the counting inequality of §7 to the actual projection onto $O$, and then adding $a,b$, the gain in distinct tuples is exactly seven. Indeed their joint contribution is at most $4+4-1=7$ and the full bound on $J$ is attained. Counting the pair first in the order instead shows its component label has exactly two values, since any third component would lower the bound. This holds for all three pairs.

Separate the rows into slices of equal $O$. In each slice, the three binary labels of the triangle distinguish its rows. Any two of the three columns read all three labels. If a slice has $q$ rows and $b'$ nonconstant triangle labels, put $d_a',d_b',d_c'$ equal to the three restricted arities minus one. For each pair its observed incidence graph is a forest with $q$ distinct edges and at least two components if that pair's label varies. Adding the three inequalities gives
$$
3(q-1)+b'\le 2(d_a'+d_b'+d_c').
$$
For each of the three columns, the sum of its restricted arities minus one per slice is at most four. This follows by counting edges of its forest with $O$, or by using the disjoint tuple regions of the common display. Since $\sum(q-1)=7$, we obtain $\sum b'\le3$. But $q\le2^{b'}$. The only way to gain seven with at most three varying bits in total is a single slice of eight rows using every binary triple.

**The eight-row contradiction.** Within this slice each column reads its two incident bits. It has at most five states, so it can split at most one of the four pairs of rows with identical incident bits. For each edge and each fixed value of its shared bit, one endpoint must split a pair at that value. Otherwise the four possible values of the other bits give a four-cycle. Thus the endpoints split at opposite values on each edge. Number the three bits cyclically so the columns read successive pairs. Flip each bit as needed to make the unique split cell in each column its ordered incident pair $(0,1)$.

Number the rows from 0 to 7 by their three-bit binary words. The three lists of nonsingleton states are
$$
(01,45,67),\qquad (04,26,37),\qquad(02,13,57).
$$
Here $01$ denotes the two-element set of leaves 0 and 1. Checking which subsets away from leaf 0 cut at most one pair per column gives just three legal two-against-six splits, isolating $13,45,26$, and four four-against-four splits, with sides $3457,1367,2567,3567$. There are no other nontrivial legal splits. At most one balanced split can occur in a tree, so this allows at most four nontrivial edges. An eight-leaf binary tree needs five. This contradiction proves the improvements.

The optional script [check_bound.py](#listing-1) checks this last cut list and the small incidence cases in §§2–5. It is separate from the eleven-taxon search.

# Part B

## Three gaps in a five-state column

Use the minimal counterexample, terminology and caps of [the fourteen-column bound](#part-a). Here is a further restriction on the cases just below that bound. The numerical tests in the first part use only eight placement frequencies. They do not enumerate trees.

**Claim.** When $k=13$, a column with three gaps has at most two private gaps. If two gaps are private, every display omitting a different column puts those two on the same side of each edge separating the two blocks. Furthermore, the twelve omissions divide equally between the two sides. At $k=12$ the number of disagreements in any choice of one such edge per omission is at most two.

## Counting placements

Let $i$ be the column, with blocks $A,B$ and gaps $x,y,z$. Label the sides of any edge separating the blocks by 0 for $A$ and 1 for $B$. In each omission outside $i$ select one display and one such edge. A word $v$ of three bits records the placements of the gaps. A side can absorb all its gaps simultaneously by a merger into its block, since the two enlarged hulls lie on different sides of an edge. By the merger cap, each bit takes each value at most six times. For twelve omissions both values occur six times and no omission can realize two different words.

Let $N_v$ count each word. The short program [gap_counts.py](#listing-2) does the following.

1. Enumerate four counts for the words of weight at most one, and the three zero margins in $[m-6,6]$, where $m=k-1$. These determine the remaining four counts. Keep nonnegative solutions. The first private gap uses the low bit, then the second uses the middle bit.
2. Keep the following information about each possible other column. Partition the gaps by its states. For each of these states record which of $A,B$ it meets. A class consisting of a private gap alone among the gaps must meet a block. Also record whether one additional state meets both blocks. At most one state in total can meet both, by pair compatibility with $i$. States avoiding the gaps that stay inside one block can be ignored.
3. For each such description find all words blocked by two states crossing their cut. Keep it in the pool if the total frequency of blocked words is at most one. A true column must pass this test, since it is absent in only one omission. For each private gap check connectivity of its graph $H$ using the entire pool, with each of $A,B$ contracted to one vertex. These contractions have edges supplied by $i$. Missing a connection in this enlarged graph excludes the frequencies.
4. Suppose every description in the pool that allows a chosen word also allows a flip of one specified private bit. In any corresponding omission we can realize the flip. Indeed both cuts are unblocked in the retained columns. Apart from $i$, no state avoiding this gap can cross between the two fixed sides, since the state at the gap is nonsingleton and would block one placement. Take compatible row restrictions to each fixed side with the gap added. Join at the gap and make it pendant. The blocks of $i$ stay separated and all other gaps of $i$ are singletons. This gives both cuts. Count an omission towards a given merger if the chosen bit matches the target or if such a flip is available. Reject if this exceeds six.

| Omissions | Private gaps required | Frequency vectors surviving | Maximum disagreements of first two bits | Maximum nonunanimous words when all private |
|---:|---:|---:|---:|---:|
| 12 | 2 | 7 | 0 | |
| 12 | 3 | 1 | 0 | 0 |
| 11 | 2 | 76 | 2 | |
| 11 | 3 | 16 | 2 | 3 |

The table counts vectors meeting necessary conditions only. Since we could have chosen any separating edge in any display, the zero disagreement statement for twelve omissions applies to every such edge.

For twelve omissions let $I_A,I_B$ be the sets of six omitted columns for which the private pair goes to $A,B$ respectively. For either $L=A,B$, merging either private gap into $L$ makes $\{i\}\cup I_L$ incompatible. Indeed a failing test of size at most seven exists by minimal total arity. It must include $i$ and every member of $I_L$ since each of those omissions works after the merger. The same holds for merging both gaps into $L$ at once.

## Ruling out three private gaps at thirteen columns

Assume all three are private, so all placements are unanimous. Both unanimous cuts are globally unblocked since each occurs six times. We will obtain a display of the test for a specific merger.

**Types of columns.** A column other than $i$ cannot put the three gaps into three distinct states. Each of the three would have to meet $A$ or $B$, and at most one can meet each block by the two unblocked cuts. If a column separates one gap from the other two, call it an isolating column and call that gap its isolated index. The state containing the isolated index meets at least one of $A,B$.

Two different isolated indices cannot both have states that meet $A$ in their respective columns. Choose an omission in $I_B$ retaining both columns. The path from each isolated index to its own witness in $A$ avoids the path between the other two gaps. Since $A$ is on the other side of a cut from all three gaps, the same statement holds with any common leaf of $A$ as witness. This would give two different quartet resolutions on four leaves. The same argument applies to $B$.

There must be at least two isolated indices, since otherwise two gaps always agree outside $i$ and one would be isolated in the other's graph $H$. Thus after relabelling there are exactly two types of isolating columns.

* In type X the index $x$ reaches $A$ only, and the state at $y,z$ meets at most $B$.
* In type Y the index $y$ reaches $B$ only, and the state at $x,z$ meets at most $A$.

Here a state may also meet neither block when it already contains two gaps. No further state of either type can span $A,B$, by the unanimous cuts.

Connectivity of $H_z$ now requires a column $S$ in which $x,y,z$ have a common state and a different state spans $A,B$. Indeed in the absence of such a column all links avoiding $z$ stay within $A+x$ or $B+y$. The common state in $S$ is exactly $\{x,y,z\}$, by the unanimous cuts. Write the spanning state as $C\cup D$ with nonempty $C\subseteq A,D\subseteq B$. The at most three remaining states stay inside the individual blocks.

**A forced split.** Fix columns $h,g$ of types X and Y. Consider any binary display of $i,h,g,S$. The separation of $A$ and $B$ puts the three gaps together, since the state $C\cup D$ already crosses it. Project the leaves to the subtree spanned by $x,y,z$, taking their nearest points. It is a trident with three arms at a median. The $A$ leaves sharing the $x$-state in $h$ project strictly onto the $x$ arm because their paths to $x$ must avoid the $y,z$ path. Likewise the $B$ leaves sharing the $y$-state in $g$ project strictly onto the $y$ arm. Every state of $S$ apart from the trident state projects to a single point since its hull misses the trident.

Take an omission in $I_A$ retaining these columns. All $B$ leaves then project to a single point on the $y$ arm and so does $C$, since $C,D$ have the same projection. Thus $A\setminus C$ contains the $A$ leaves sharing the $x$-state in $h$. Symmetrically an omission in $I_B$ shows that $B\setminus D$ is nonempty. With at most three remaining states, one of these two residual sets is a single state of $S$. By symmetry say it is $R=A\setminus C$. The preceding membership statement implies that in **every** such four-column display $R$ projects to a single point on the $x$ arm.

The hull of $R$ avoids the hull of $B$ by $i$ and avoids both the trident and the hull of $C\cup D$ by $S$. The latter hull joins the hull of $B$. If the gaps are with $A$, connect the trident to $B$ via the $y$ arm, which avoids the hull of $R$. If the gaps are with $B$, all of $A$ projects to a single point on the $x$ arm. Then $D$ projects there too and the hull of $B$ meets the trident since it also has a leaf projecting to the $y$ arm. In both cases the hull of the complement of $R$ misses its hull. Thus the split isolating $R$ is exposed in at least nine omissions, all those outside $i,h,g,S$. By the split cap $R$ is a singleton, say $\{r\}$.

**The final merger.** In every column except $i$, either $r$ is a singleton or $r$ shares the state of $x$. To see this for any given column take a display omitting a member of $I_A$ while retaining it and $h,g,S$. The projections of $C$ and $B$ are on the $y$ arm. Thus in any type X column the required $A$ leaf with $x$ can only be $r$. In type Y the $x,z$ path contains the median, so $r$ cannot be joined to $C,B$ or $y$ by a different state. In a common-gap column a different state joining $r$ to $C$ or $B$ would hit the trident.

Every column outside $i$ having $r$ as a singleton must belong to $I_A$. Otherwise, in all six omissions in $I_A$ and also when omitting $i$, move $r$ beside $x$ and merge it into the $x$-state in that column. The other columns outside $i$ are preserved by the preceding dichotomy. When $i$ is present, $r$ belongs to $A$ and the new location stays on the $A$ side of the separating cut. This violates the merger cap. In particular every column like $S$ with a separate spanning state lies in $I_A$.

Now display $\{i\}\cup I_B$ with the cut
$$
A+x+z\ \mid\ B+y.
$$
Use the left side with the actual leaf $y$ as marker and the right side with the actual leaf $z$ as marker. These are proper row restrictions. Delete the markers and join their neighbours. In type X only the $y,z$ state crosses, and both markers have that state. In type Y no state crosses and the markers are singletons in the respective restrictions. In a column with all gaps together only their common state crosses since there is no separate spanning state. In $i$ the markers are singletons and the blocks stay on their own sides. Thus the cut allows the merger of $y$ into $B$ in this test, contradicting the forced incompatible test established above. This proves the claim.

## A consequence for thirteen columns

We can now reduce the row bound from 30 to **29** when $k=13$. Here $D$ denotes the graph of all pairs of columns having disconnected observed incidence graph. Use $G$ for the inclusion-minimal separating subgraph chosen in §7 of the fourteen-column bound. Both graphs have the thirteen columns as vertices.

**A large degree in the full graph.** In any column with three gaps and two private ones, say $x,y$ private and $z$ shared, either some edge incident to this column in $D$ has at least three component values or its degree in $D$ is at least four.

To prove this, a column with connected incidence graph relative to $i$ has a state spanning $A,B$, since the three singleton vertices have degree one. All its states meet at least one of $A,B$. Every gap of $i$ must be in the spanning state. Otherwise the state containing it reaches just one side, and placing this gap on the opposite side would cause two crossings. This is impossible since that placement occurs six times. Such a column never blocks either private flip and never distinguishes $x,y$.

Some other column has $z$ as a singleton. This gives an isolated edge component. If there are only two component values, after removing $z$ the same argument shows that $x,y$ are together in a spanning state. This column also never blocks a private flip or distinguishes $x,y$.

At least one column distinguishes $x,y$, by connectivity of $H_x$. For any such column allowed by a surviving vector of the frequency test, whenever it allows a word of positive frequency **it cannot block both private flips of that word**. This additional assertion is checked directly by the same loop in gap_counts.py. If the full degree were at most three and all incident component counts two, there would be at most two neighbours other than the one sharing $z$. Keep the distinguisher and omit the other such neighbour, or any unrelated column if necessary. One private flip is then unblocked in every retained column. The gluing in step 4 makes the flip possible, contradicting rigidity.

**Two shapes for the separating graph.** Suppose $n=30$. Write $e=|E(G)|$, take the original weights $4-d_i$ from §8 and set $s=e+\alpha_w$. Then $22\le s\le23$ by §§7–8.

We use the following observation on a triangle component of $G$. Choose a maximum-weight independent set on all other components, with complementary tuple $O$ there. It can always be chosen nonempty outside the triangle. Thus $O$ and all three triangle columns have a common display. Adding two triangle vertices to $O$ gives the full number of rows for any choice of the two, since this is a cover. Their gain is at most six. If a pair has at least three component values, choose that pair. Even adding the second after $O$ and the first, the three values can be read from either side of the incidence forest. Otherwise the three labels are binary and a gain of seven is impossible by the slice and eight-row arguments of §8. In particular $s=23$ permits no triangle component, since then the entire upper bound $1+4k-s$ must be attained.

For clarity, the following elementary graph count classifies both cases. Away from whole triangle components, the surplus
$$
4s-7k=4\alpha_w-\sum_i (7-2d_i)
$$
is nonnegative, applied additively to those components. To see it, construct an independent set and charge the demands $7-2d_i$ against four times its weight. Keep the **original** degrees throughout.

* Vertices of degree four have zero weight and demand $-1$. Drop them, gaining one each. An isolated vertex gains nine. Select any original degree-one vertices still available one by one, removing each with its remaining neighbour if present. Each selection contributes twelve against at most ten.
* If an original degree-two vertex has at most one neighbour left, select it and remove it and any remaining neighbour, gaining at least two. If a degree-two vertex has two neighbours left with at least one of original degree three, selecting it pays eight against at most $3+3+1=7$. Repeat these operations while possible.
* Remaining original degree-two vertices form cycles of length $l\ge4$. Alternating vertices give a surplus of $l$ for even $l$ and $l-4$ for odd $l$.
* For remaining original degree-three vertices each selection pays four and eliminates at most four units of demand. Surplus zero is possible only for disjoint complete graphs on four vertices. In fact a vertex with at most two remaining neighbours gives a strict gain. In a cubic component other than a complete graph two nonadjacent neighbours of some vertex can be selected together, paying eight against at most seven.

If $s=22$ the total surplus is $-3$. A whole triangle has surplus $-1$. Four such components would leave an isolated vertex, so there are three and the remainder is a complete graph on four vertices.

If $s=23$ the total surplus is one, with no triangle component. The only possible graph consists of one five-cycle and two complete graphs on four vertices. Indeed a dropped degree-four vertex would have to be adjacent to the remainder, which must already consist of full cubic complete components. A degree-two removal gaining just one would remove two original degree-two vertices and one original degree-three vertex. Their total degree is odd, so again an edge would have to lead to that remainder. With no such removals the only way to gain one, other than the five-cycle, would be a cubic graph on thirteen vertices, impossible.

**The contradiction.** In both graph shapes, any two requested vertices can be included together in some minimum cost cover, meaning the complement of a maximum-weight independent set. This holds even on the five-cycle, because the three vertices left over contain a nonadjacent pair. If the two requested vertices are nonadjacent in $G$ but adjacent in $D$, putting them first in the counting order of §7 saves one unit. The same saving applies to any adjacent pair with three or more component values. When $s=23$ this is immediately impossible. When $s=22$ choose a triangle component disjoint from the requested pair and add its two selected columns last. The gain of at most six saves a second unit, again impossible. Thus $D=G$ and all its edges have exactly two component values.

The maximum degree is three. By the large-degree argument no column with three gaps can have two private gaps. Three private ones were already excluded. Hence in every column the number of gaps plus the number of private gaps is at most four. Each taxon contributes at least two to this sum across all columns by coverage. We get $60=2n\le4\cdot13$, impossible. Together with the previous bounds this proves $n\le29$.

# Part C

## Complete five-state characters on eleven taxa

**Statement tested.** Let a minimally incompatible family of complete characters with at most five states have at least seven columns. If it has an incompatible restriction on at most eleven taxa, it has exactly seven columns and is a positive row duplication of one of the six seven-taxon systems in [cores.txt](#listing-6), up to permutations of taxa, columns and state names within columns. Consequently an example improving the seven-column lower bound needs at least **twelve taxa**.

This extends the finite range of the classification by [s-d-h, PR 661](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/661), which gave the six systems and checked through ten taxa. It does not assert an unrestricted upper bound on obstruction size. The six systems include the classical [grid obstruction](https://arxiv.org/abs/1205.5779). The methods use the reference-tree and cluster ideas of [Wu and Peng](https://doi.org/10.5281/zenodo.24711094) and [retiredrats](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers). The changes include a filter on pivot-state cuts, a new minimal-cover search with a private row for every selected column and an independent count predicting the exact number of outputs of that search shape by shape.

## Why eleven rows suffice for this statement

Compatibility is preserved by restricting the taxon set. If a column-minimal obstruction remains incompatible on a restriction, it is still column-minimal there. Duplicate rows can be removed or restored without changing any compatibility decision, by pruning or adding a sibling with the same labels. Pad any smaller restriction to exactly eleven leaves. The search below checks exactly eleven. If the restriction is one of the six forms with multiplicities, any additional row in the original table must duplicate a row of that form. Otherwise retain just one of each of the seven rows plus that new row. This eight-row obstruction, padded to eleven, would contradict the same classification.

## Search

Every tree can be resolved to a binary tree with the taxa at the leaves by copying labels. A column is displayed exactly when the subtrees spanned by its state classes are vertex-disjoint. Disjoint hulls can be grown to connected regions covering the tree. On a binary tree the edge test is exact. If two hulls meet at an internal vertex, each uses at least two of its three incident edges and they share an edge. A split is therefore legal for a column when at most one class has leaves on both sides.

1. Choose a pivot column with the fewest labelled binary trees displaying it, allowing all ties. The support count depends only on the list of class sizes. A reference tree displays all the other columns, called companions, and rejects the pivot. Generate unrooted tree shapes by adding a leaf on every edge and taking one representative per shape. For each shape, enumerate partitions of eleven taxa into at most five nonempty classes. Take one rejected pivot per orbit of the shape's leaf automorphisms. The full companion set on that tree is preserved by these automorphisms.
2. Keep companions with support at least that of the pivot. Each pair of pivot states must also be separable by at least one legal split grouping whole pivot states. A joint display exists for each pair of columns by minimality. In such a display, contract the pivot state regions to get a tree on states. Any edge on the path between the two states gives the necessary split. Every split is considered once by orienting away from the state containing taxon zero.
3. For each possible side away from leaf zero that is legal for the pivot, compute the inclusion-maximal sets of remaining companions realizable below it. On a singleton keep the entire candidate set. For every unordered split into children intersect both child sets with the mask of companions legal at the parent side. Keep only the inclusion-maximal outcomes. Intersections preserve containment, so this pruning is exact. The result at the complement of leaf zero gives all maximal feasible companion sets with the pivot.
4. Complement each such set within the candidates to get a row of columns rejecting that possibility. A set of companions fails with the pivot exactly when it hits every row. It is minimal with the pivot exactly when every chosen companion has a private hit, a row hit by it alone. The reference tree witnesses deletion of the pivot. We seek **every minimal cover of size at least six**, including larger ones.
5. For each companion store the rows it accepts. It must reject some row and accept at least five rows, one private witness for each other chosen companion. Identify equal acceptance patterns, retaining every column as an alias. Two equal patterns can never both occur in a minimal cover. Branch on the first unhit row in the chosen ordering and try all its available hitters. Later branches exclude earlier choices to avoid duplicating a cover. A newly chosen column gets as private witnesses the previously unhit rows it hits. Intersect each earlier private set with the new acceptance pattern. Stop the branch if any private set vanishes or if fewer unhit rows remain than the number of additions still needed to reach six. Such additions would need distinct private witnesses. At a complete cover expand all aliases.
6. Report an exception if any expanded answer has over seven columns, over seven distinct rows or fewer than five states in any column. Report the total number of expanded answers as well. These tests are on the entire lifted table. The independent count below also rules out extra cases that might pass those three tests.

The full run uses 18 shapes covering 34,459,425 labelled binary trees, 422,005 possible columns and 2,673 columns displayed by each shape. There are 708,643 pivot cases after symmetry. [The per-shape records](#listing-14) give pivot counts, cover searches after preprocessing, partitions, displayed columns, search nodes, pattern covers and expanded covers. The first field is the zero-based shape number. The number of search nodes depends on how equal-sized masks are ordered.

Across the 18 shapes the code ran 677,462 cover searches and found 49,373 expanded answers, with **no exceptions**. The answers matched the separate prediction below on each shape. Shape 15 was also rerun with the maximal masks reversed before the cover search. The [second record](#listing-17) has a different node count and the same 5,820 answers. To repeat this additional check, insert a call to reverse the vector maximal_masks immediately before cover.solve in the generated C++ file, then compile manually with the flags in replay.py and use CHECK_ALL=1 on the shape-15 input.

## Checks computed separately

**Pivot case counts.** [check_orbits.py](#listing-10) computes the distinct partitions displayed by each shape by cutting at most four edges and reading the leaf components. Cutting connected character regions gives such a partition, and components with no leaves need no state. For a leaf permutation, count all fixed partitions into at most five classes by averaging over permutations of five colours. A leaf cycle of length d can start with any colour fixed by the d-th power of the colour permutation, and all later colours in that cycle are determined. Averaging over the leaf group counts the orbits. Subtract the orbits of the displayed partitions. The calculation also checks the group elements preserve the shape, and that the shape sizes weighted by eleven factorial divided by group order sum to the labelled tree count. See [orbits.txt](#listing-15).

**Positive cases.** [cores.py](#listing-5) starts from the six published matrices. In each line the first integer is the symmetry group order, followed by seven words, one per column. For each column the two repeated pairs specify a quartet. The program regenerates all 945 trees and checks all seven deletion counts of each example. It separately enumerates all seven-quartet obstructions containing one fixed quartet. There are 1,032 of these and 15,480 distinct labelled seven-row systems. The six permutation orbits are disjoint.

For eleven taxa take all positive multiplicities summing to eleven and identify them under each core's row symmetries. Each lifted system recovers its classes of duplicate rows, so no additional identifications are possible.

| Core | Symmetries | Unlabelled lifts | Row-labelled lifts |
|---:|---:|---:|---:|
| 1 | 2 | 110 | 161,247,240 |
| 2 | 2 | 110 | 161,247,240 |
| 3 | 14 | 20 | 23,035,320 |
| 4 | 1 | 210 | 322,494,480 |
| 5 | 2 | 110 | 161,247,240 |
| 6 | 2 | 120 | 161,247,240 |
| **Total** | | **680** | **990,518,760** |

**Predicting the cover totals.** [positive.py](#listing-7) does no cover search. For one labelled representative M of each of these 680 lifts, take every pivot p of minimum support and enumerate every tree T displaying its companions. This gives 924,559 choices before relabelling. The symmetry order of M is the number of core symmetries preserving the multiplicities times the product of the factorials of the multiplicities.

For each choice add the exact rational weight

$$
\frac{|\operatorname{Aut}(T,p)|}{|\operatorname{Aut}(M)|}
$$

to the total for its shape. To justify this, there are eleven factorial divided by the denominator distinct labellings of M. Across these labellings the choices occur uniformly among the labelled copies of their reference pair. The search takes one representative of this pair, whose orbit has size eleven factorial divided by the numerator. The ratio gives exactly the contribution to the count of expanded covers. This accounts for all ties and all symmetries. The sum is **49,373**. No completeness assumption about the six forms is made in producing this prediction. Every further isomorphism class would contribute at least one more expanded cover. The prediction is recorded in [predicted.out](#listing-16).

## Reproduction

Use Python 3.10 or later with assertions enabled and a C++17 compiler supporting the GNU integer bit operations. This is a research computation taking several CPU hours. It is separate from the ten-minute sandbox certificate for a specific six-state instance.

Supply [verify.cpp](https://github.com/retiredrats/left-to-solve-biology/blob/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers/verify.cpp) and [shapes.py](https://github.com/retiredrats/left-to-solve-biology/blob/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers/shapes.py) from retiredrats' pinned commit in a directory called `sources` here, or pass its absolute path with `--sources`. [replay.py](#listing-4) checks their hashes and the hash of the generated C++ main source before compiling. It uses no network access. The changes to the earlier source are in [make_fast.py](#listing-8) and the cover algorithm is in [cover.hpp](#listing-9).

```sh
python3 -I replay.py --controls
python3 -I replay.py --jobs 4
python3 -I replay.py --sizes 7 8 9 10 --jobs 4
```

The controls only need the shape generator. The second command runs the complete eleven-taxon search. Use `--resume` to reuse completed shape files from a previous run in the same directory. Smaller runs give the following checks against the earlier ten-taxon work.

| Taxa | Rejected pivots up to symmetry | Expanded covers |
|---:|---:|---:|
| 7 | 211 | 147 |
| 8 | 1,602 | 566 |
| 9 | 11,744 | 2,994 |
| 10 | 90,325 | 12,553 |

This code uses only exact finite set operations for the result. Times printed by the search are diagnostic. The inclusion and minimality arguments and the correspondence of the code with them require independent review.

# Part D

## Why five states fail for the triple construction

**Proposed finite obstruction lemma.** This addresses the attempt to compress the six-state construction of [flevmas, PR 113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113) to five states. The trees for the individual deletions are completely free. Only two partial classes per column are prescribed. Even if every other column can have arbitrarily many states, each internal forward column needs six. The statement concerns this pattern of incidences only. The general five-state threshold is open.

## Hypotheses

For an integer $h\ge3$, select distinct taxa $a_i,b_i,c_i$ for $0\le i\le h$ from any finite taxon set. In a column the notation $D\mid E$ means all of $D$ get one state and all of $E$ another, with those states distinct. Any further taxa in those two states are allowed. Require the following in $2h+2$ distinct columns.

| Column | Two prescribed sets |
|---|---|
| $S$ | $a_0 b_0 \mid c_0 b_1$ |
| $F_j$ | $a_j c_j \mid c_{j+1} b_{j+1}\cdots b_h$ |
| $G_j$ | $c_j a_{j+1} \mid b_0 b_{j+1}$ |
| $E$ | $a_h c_h \mid b_0 b_h$ |

Here $0\le j<h$. Concatenation means union. Suppose deleting any one of these columns gives a compatible family. Further taxa and columns may be present.

**Conclusion.** Every $F_j$ for $1\le j<h$ uses at least six observed states. If the hypotheses hold also with the chain reversed, every $G_j$ for $0\le j<h-1$ does too. In particular at least $2h-2$ columns need six states when retaining these incidences in both directions. The original complete construction meets these requirements. Reversal reverses the sequence $b_0,a_0,c_0,a_1,c_1,\ldots,a_h,c_h$ and separately $b_1,\ldots,b_h$, exchanging $S,E$ and $F_j,G_{h-1-j}$.

## Reducing to three successive stages

We use binary trees with distinct labelled leaves. Any display admits this refinement by copying vertex labels. The hull of a set is the union of paths joining its members. Two prescribed states must have disjoint hulls and hence be separable by an edge. A split below need only separate the displayed sets. All other leaves may lie on either side.

Fix $0\le t\le h-3$ and put $s=t+3$.

**Left boundary.** Whenever $S$ and both columns of each stage before $t$ are retained, the tree has an edge separating $a_t b_0\mid c_t b_{t+1}$. The start gives the induction base. At stage $j<t$, the path from $a_j$ to $c_j$ crosses the current edge. By $F_j$ it avoids the hull of $c_{j+1} b_{j+1}\cdots b_h$. That hull lies in one branch off the path on the side of $c_j$, since it contains $b_{j+1}$. Cutting at that branch leaves $a_j,b_0,c_j$ together opposite the hull. The path from $b_0$ to $b_{j+1}$ crosses the cut. By $G_j$ the path from $c_j$ to $a_{j+1}$ must avoid it, giving the induction step. Continuing to the very last stage would contradict $E$.

**Right boundary.** If the suffix from stage $s$ through the end is retained, an edge separates
$$
a_s c_s \mid b_0 b_w
$$
where $w=h$ for $s=h$ and $s+1\le w\le h$ otherwise. To prove this, root at $b_0$. The end starts the backward induction. At stage $r$ the clade already found contains $a_{r+1},c_{r+1}$ and excludes some $b_j$ for $j\ge r+1$. The clade supplied by $G_r$ contains $c_r,a_{r+1}$ and excludes $b_{r+1}$. The clades overlap and are nested. The larger one contains $c_r,c_{r+1}$ and excludes at least one $b_j$ with $j>r$. Its boundary edge consequently cuts the late state of $F_r$. It cannot cut the other prescribed state, so $a_r$ joins $c_r$ inside. This proves the assertion.

## One finite test for each boundary

Keep the twelve leaves in this order, with two more symbols $T=10$ and $U=11$ used in the table below.

| 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | T | U |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $a_t$ | $b_0$ | $c_t$ | $a_{t+1}$ | $b_{t+1}$ | $c_{t+1}$ | $a_{t+2}$ | $b_{t+2}$ | $c_{t+2}$ | $a_s$ | $b_s$ | $c_s$ |

When $s<h$ also keep $Z=12$, representing the $b_w$ in the right boundary. The eight columns tested are as follows. Square brackets around $Z$ mean include it in the longer case only.

| Index | Source | Partial column |
|---:|---|---|
| 0 | Left boundary | $01\mid24$ |
| 1 | $F_t$ | $02\mid457$ |
| 2 | $G_t$ | $23\mid4u$ |
| 3 | $F_{t+1}$ | $35\mid78T[Z]$ |
| 4 | $G_{t+1}$ | $56\mid7v$ |
| 5 | $F_{t+2}$ | $68\mid TU[Z]$ |
| 6 | $G_{t+2}$ | $89\mid Tw$ |
| 7 | Right boundary | $9U\mid Tz$ if $s=h$, otherwise $9U\mid Zz$ |

The needed anchors $u,v,w,z$ are all leaf 1. Here $w$ in the table denotes an anchor, independently of the subscript in the right boundary proof. In fact the finite exclusion holds for all 336 words from $\{0,1\}\times\{0,1,2,3\}\times\{0,1,2,3,5,6\}\times\{0,1,2,3,5,6,8\}$.

Test one pivot, index 3 or 5. Preserve its entire partition on the retained leaves. For all other columns retain just the two indicated sets as classes, giving all remaining leaves separate singleton states. Deleting any one of the eight columns must leave a display. For the six middle deletions use the corresponding original deletion. For the two boundary deletions use deletion of $S$ and $E$ respectively. Restrict its tree to the selected leaves. When the right boundary is deleted, any $b_w$ with $w>s$ can serve as $Z$ in the longer case. Otherwise take the one supplied by the proof. **The choice can vary between deletion trees.** All these possible leaves have the same pivot state by the hypotheses on $F_{t+1},F_{t+2}$. The weakened requirements in the other middle columns also hold for every such choice.

The result below excludes a pivot with at most five states. As $t$ ranges from 0 to $h-3$ the two pivots cover exactly $F_1,\ldots,F_{h-1}$.

## Calculation

Run `python3 -I five_barrier.py` with Python 3.10 or later and assertions enabled. It uses only integer operations.

| Leaves | Pivot | Partitions | Survive preliminary tests | Feasible |
|---:|---:|---:|---:|---:|
| 12 | 3 | 14,157 | 3 | 0 |
| 12 | 5 | 68,470 | 15 | 0 |
| 13 | 3 | 14,157 | 3 | 0 |
| 13 | 5 | 68,470 | 15 | 0 |

Root the binary tree at leaf 0. For a side away from the root, reject it if two states in one column meet both it and its complement. Conversely an intersection of state hulls in a binary tree uses an edge, because both hulls use at least two edges at an internal vertex they share. This makes the edge test exact. For each deletion and side, keep a bit mask of anchor words passing the edge test and admitting a tree below the side. Intersect the two child masks and take the union over all unordered bipartitions into children. A singleton always works. At the complement of leaf 0 this gives the words having a display. Intersect over the required deletions. The partial columns alone admit 226 words for all deletions in either size, a positive control.

Enumerate pivot partitions by treating each prescribed set as a unit and keeping them in distinct classes. Before testing a whole partition, test each extra leaf assigned to either principal class in isolation, and each pair within any further class as its own class, keeping the two principal sets. These weaker tests are necessary because each retained hull is a subset of a different original hull. All tests may skip deletion of the pivot, which can only relax the condition. No candidate survives.

This restriction is stronger than testing whether one can relabel a fixed list of deletion trees. It still leaves open different systems of partial splits, and even in this system gives no necessity for the specific six-state completions originally used.

# Supplement

## Unique deletion trees at every length of the four-step construction

This is a supplementary argument for review. It builds on the definitions and the direct displays in [the six-state certificate](https://github.com/0thomas/left-to-solve-biology/tree/6e9476d39a3bb4580987b705980faf8667971c7d/evidence/perfect-phylogeny-local-obstructions-four-states/0thomas-2). That certificate checks one finite instance. The extension to all lengths here uses a separate, short finite calculation and an insertion argument.

**Claim.** For every integer $h\ge1$ the construction on $5h+3$ labelled taxa has $4h+2$ columns using at most six states. It has no display, and each single-column deletion has just one unrooted binary tree topology. Among all single-entry substitutions to a different symbol from the six-state alphabet, exactly $20h+34$ work, at $10h+6$ positions. Every row and column has such a position.

The construction, incompatibility proof and explicit deletion trees are in [six/README.md](https://github.com/0thomas/left-to-solve-biology/blob/6e9476d39a3bb4580987b705980faf8667971c7d/evidence/perfect-phylogeny-local-obstructions-four-states/0thomas-2/README.md). We establish uniqueness before counting substitutions.

## 1. Subtree counts

Use the leaf at position 0 as outgroup. A side is a nonempty subset of positions $1,\ldots,n-1$. A side is allowed when it cuts at most one class in each retained column. For a fixed omission, or for the full input, write $C(S)$ for the number of binary rooted trees on $S$ in which every descendant side, including $S$, is allowed. Truncate counts at two. Disallowed sides have count zero, allowed singletons count one. Otherwise sum the products for disjoint child pairs with union $S$, requiring the first child to contain the least element of $S$. This counts each unordered split once. The count at the complement of the outgroup counts exactly the binary unrooted topologies.

Write $W=13$. If the first one of an allowed side is at $i$, every bit from $i+W$ onward agrees with the last bit. Indeed, if some $\ell\ge i+13$ differs from the last position, choose the least multiple of five $u\ge i+3$. Then $u+6\le\ell\le n-2$, and the first two columns of the group at $u$ both cut two states. Each has one state containing $0,i$ and another containing $\ell,n-1$. Even one omission cannot suffice.

Code a side starting at $i$ by its bits from $i$ through $i+W-1$ and the common suffix bit at $i+W$. Near the end use just the available positions. Let $P_i$ record the truncated counts on these codes, recording zero for every missing entry. Let $E_i$ be the set of locally allowed codes.

**Recursion of bounded range.** If $n-i\ge2W+1$, $P_i$ is a fixed function of
$$
E_i,\ P_{i+1},\ldots,P_{i+W}.
$$
For a side ending in all zeros, all descendant ones are in its window. For a side ending in all ones, exactly one child contains the last position. If the child containing $i$ has a constant zero suffix, the other child must contain $i+W$. Otherwise the child containing $i$ has a constant one suffix, so the other child starts strictly before $i+W$. In either case both child starts are between $i$ and $i+W$. Within $P_i$ process proper subsets before their supersets. Testing disjoint unions needs just the bits from $i$ through $i+2W$, as all three sets are constant thereafter. These observations give the same recurrence regardless of the total length beyond this range.

## 2. Inserting a complete group

Only very few columns can exclude a code in $E_i$. A state wholly in the zero prefix or wholly in the constant suffix cannot cross. Inspecting the four rows of the construction shows that a group starting at $u$ can exclude a code only if
$$
i-6\le u\le i+12.
$$
For $u<i-6$ all states except possibly the late block are in the zero prefix. For $u>i+12$ all except possibly the early block are in the constant suffix. The start needs $i\le1$, and the end needs $i+12\ge n-3$.

Insert a group before position $p$, a multiple of five, with $p\ge50$ and $n-p\ge50$. A group containing the omitted column, if any, must start at least 50 positions away from $p$. Keep the omitted group and step identified, shifting that group by five if it is to the right of the insertion. Start and end omissions remain start and end. Use primes for the longer instance.

We have
$$
E'_{i+5}=E_i\quad(i\ge p),\qquad E'_i=E_i\quad(1\le i\le p+4).
$$
For the first equality translate all relevant group starts by five. At the left boundary of this comparison the old groups start at least at $p-6$, so the translated groups exist and the early blocks still extend into the zero prefix. The right distances are unchanged. The start is inactive, and the end moves with the comparison. For the second equality keep the group starts fixed. They are at most $p+16$ here, so all relevant late blocks reaching the suffix still do so. Their largest exceptional offset from a group start is 11, and the end is inactive. In each comparison the only possible omitted group close to the window has the same relative position. In particular these comparisons also hold for the full matrix.

Backward evaluation from the right end now gives $P'_{i+5}=P_i$ for every $i\ge p$. This also works for the very last windows by matching their actual remaining lengths. Suppose the following finite test succeeds at $p$ in the shorter instance,
$$
P_i=P_{i+5}\qquad (p\le i<p+W).
$$
It follows that $P'_i=P_i$ for $p+5\le i<p+5+W$. By the bounded recurrence and the second equality for $E$, descend through all $i\le p+4$. The count at the full side is unchanged. The same test holds again at $p$ in the longer instance, because all entries it compares have been preserved. This permits any number of insertions.

## 3. Finite tests that cover all positions

Run `python3 -I all_lengths.py` alongside [the submitted program](https://github.com/0thomas/left-to-solve-biology/blob/6e9476d39a3bb4580987b705980faf8667971c7d/evidence/perfect-phylogeny-local-obstructions-four-states/0thomas-2/run.py). It computes the same subtree counts using the submitted split enumeration. For each code, masks keep track simultaneously of all cases with positive count and all cases with count at least two.

* Check all full matrices and all omissions up to $h=41$ for zero and unique counts respectively. For the full, start and end cases check the repeat test at $h=20$, $p=50$.
* For a deletion in group $j$ write $l=j$ and $r=h-1-j$. Check the four steps for each $0\le l,r\le20$. If $l=20$, check the repeat at $p=50$. If $r=20$, check it at $p=5j+50$.

To reach any prescribed pair, start at $(\min(l,20),\min(r,20))$. Increase the left count first if required. The right repeat, when needed too, shifts with the deleted group by the first equality for the profiles, so remains available. Then increase the right count. At each step the insertion and omission distances meet the stated margins. This proves the claimed extension to arbitrary lengths.

The expected output is

```text
41 heights, 3526 deletions, 171 repeat tests, 4 two-sided cases
```

## 4. Counting single-entry substitutions

A change in a column must work on its unique deletion tree. Use the explicit trees already proved to display each deletion. When two states cross a tree edge, any successful substitution must remove the only copy on one side of one of these crossing states. Singletons never obstruct other hulls.

The reversal in the construction exchanges the start with the end and interchanges steps 1 and 4 and steps 2 and 3. State names can be permuted within the six-symbol alphabet. We need only the start and the first two steps.

**Start.** On $B$ the edge to $((a_0,z_0),c_0)$ cuts both states. The complement has at least two taxa on both sides. Either endpoint of the start pair can change to any of the five other symbols, and these are all possibilities.

**Step 1.** Put $a=a_j$, $b=b_j$, $z=z_j$, $c=c_j$, $v=v_j$, $w=b_{j+1}$. On this deletion tree the relevant segment of the spine is
$$
\ldots,\ b,\ w,\ (z,c),\ v,\ \ldots .
$$
The edge after $w$ and the edge attaching $(z,c)$ both cut the pair state and the late state. The possible late-state repairs at these two edges would have to change $w$ and $c$ respectively. Thus only $a,z$ can work on both. Changing $a$ to any other state works. The early block ends before the pendant subtree containing $a$, and the late block starts at $w$. Joining $a$ to any of the former singletons stays between or inside these boundaries. Changing $z$ to the late state works, as does giving it any unused state. Joining it to an earlier state would intersect the late hull on leaving the cherry. There are three unused states precisely at $j=0$. Hence there are two positions and $6+3[j=0]$ replacements.

**Step 2.** The relevant segment on this deletion tree is
$$
\ldots,\ b,\ z,\ w,\ c,\ v,\ \ldots .
$$
The edge after $w$ cuts the pair $z,c$ and the late block. The latter has just $w$ to the left and at least two members to the right, except in the last group, when only $c_h$ is to the right. All six symbols occur. The exact choices follow by tracing the new path.

* The taxon $z$ may join the early or late block. It can also join $a$ when $j=0$, since the early block is then just $b$. Otherwise that path meets the early hull. Joining a later singleton would cross the late hull.
* The taxon $c$ may join just the late block. Every other join would use the spine vertex of $c$ inside the late hull.
* The taxon $w$ may join just the pair, whose path contains its spine vertex.
* In the last group $c_h$ can join the pair, $v$ or $a_h$. These choices all stay at or beyond the pair. Joining the early block or $a$ would cross the pair.

Thus there are $3+[j=h-1]$ positions and $4+[j=0]+3[j=h-1]$ changes. Summing with the reversed cases gives $10h+6$ positions and $20h+34$ changes. The pair endpoints cover every taxon except $b_1,\ldots,b_h$, and the changes at $w$ cover all those. Deleting a repaired row yields a display after deletion of that taxon.

This is a proposed mathematical extension. The original numerical certificate does not rely on the insertion argument, the formulas for the substitutions, or an assumption of uniqueness at any untested size.

# Appendix

Save the raw Markdown as note.md. Run this snippet in an empty working directory alongside the note. It extracts the numbered listings to relative paths and checks their SHA-256 values. The checks detect accidental copy errors. Inspect the sources and the external dependencies before running them.

```python
from pathlib import Path
from hashlib import sha256
import re
note = Path('note.md').read_text(encoding="utf-8")
blocks = re.findall(r"^File `([a-zA-Z0-9_./-]+)`  \nSHA-256 `([a-f0-9]{64})`\n\n```\w*\n(.*?)^```$",note,re.M | re.S)
assert len(blocks) == 19
for name, digest, body in blocks:
    p = Path(name)
    assert not p.is_absolute() and ".." not in p.parts
    assert sha256(body.encode()).hexdigest() == digest
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('xb') as f:
        f.write(body.encode())
```

For Parts A, B and D, run the following short checks with Python 3.10 or later.

```sh
python3 -I check_bound.py
python3 -I gap_counts.py
python3 -I five_barrier.py
```

For Part C use the two pinned source files in five/sources and work inside five as described there. The supplement uses the [six-state program](https://github.com/0thomas/left-to-solve-biology/blob/6e9476d39a3bb4580987b705980faf8667971c7d/evidence/perfect-phylogeny-local-obstructions-four-states/0thomas-2/run.py) in six/run.py with SHA-256 `214cfa0b6de8b5ad23b541cf087a69db2dab1fead8df041d136d37ee82bfbccc`. Run the following in the extraction directory.

```sh
python3 -I all_lengths.py
python3 -I check_formulas.py
```

The second script constructs the trees directly at the first twelve lengths, checks reversal of each split and column, and tests every possible replacement against the explicit trees.

## Listing 1

File `check_bound.py`  
SHA-256 `d5c079add8756b0ef3ce6be668bb99e9dfe323ac917c1663ce3de380078c599d`

```python
"""Finite audits of the local implications in five_bound.md. Python 3.10+.

This is optional. None of the incidence implications checked here replaces
the argument from full display trees to those incidence conditions.
"""
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction


ABC=(1,2,4)
ABCD=(1,2,4,8)


def forest(S):
    """S lists sets of left vertices neighbouring each right vertex."""
    sets=[]
    for s in S:
        current=s
        for t in sets[:]:
            if t&s:
                if (t&s).bit_count()>1:return False
                current |= t
                sets.remove(t)
        if current:
            sets.append(current)
    return True


def distinguish():
    # The first two states carry the two gaps. Other states are unordered.
    passes=[]
    for p,q in product(range(1,8),repeat=2):
        for r in range(4):
            for others in combinations_with_replacement(range(1,8),r):
                col=(p,q)+others
                if not forest(col):continue
                if any(sum(bool(v&a) for v in col)<2 for a in ABC):continue
                if any(u&v and v.bit_count()>1 for j,u in enumerate((p,q))
                       for k,v in enumerate(col) if j!=k):continue
                # If both gap states are confined to the same block,
                # a link of the other two forces a target there every time.
                if p==q and (7^p) in others:continue
                passes.append(col)
    assert len(passes)==6
    for p,q,*others in passes:
        assert sorted((p.bit_count(),q.bit_count()))==[1,2]
        assert p^q==7 and tuple(others)==ABC
        # A reverse double pivot would have two of these three residual
        # classes as gaps. Compute the reverse incidences directly.
        for u,v in combinations(others,2):
            c=[p,q,7^u^v]
            rev={a:sum(1<<j for j,s in enumerate(c) if s&a) for a in ABC}
            ok=any(i!=j and rev[i].bit_count()>1 and rev[i]&rev[j]
                   for i in ABC for j in (u,v))
            cycle=(rev[u]==rev[v] and (7^rev[u])==rev[7^u^v])
            assert ok or cycle
    print("distinguishing forms",len(passes),"reverse double cases ruled out",3*len(passes))


def transpose(rows):
    return [sum(1<<j for j,b in enumerate(rows) if b&a) for a in ABC]


def directed(rows,cols,overlap):
    # Row and column zero are the targets of the other gap set.
    if overlap and not rows[0]:return False
    if not cols[0]:
        # The gap pair is a block of the other column. Its path may
        # not avoid both non-target blocks in this pivot.
        return any(v.bit_count()>1 for v in rows[1:])
    for u,b in enumerate(rows):
        if u and not b&1 and b.bit_count()<2:return False
        if b&1 and any(b&(1<<k) and cols[k].bit_count()>1 for k in (1,2)):
            return False
    return True


def paired():
    for overlap in (False,True):
        ordinary=twins=0
        for a,b,c in product(range(8),range(1,8),range(1,8)):
            rows=[a,b,c]
            cols=transpose(rows)
            if not all(cols[1:]) or not forest(rows):continue
            if not directed(rows,cols,overlap) or not directed(cols,rows,overlap):continue
            if not a:
                assert not cols[0] and not overlap
                twins+=1
            else:
                assert b==c==cols[1]==cols[2]==1
                ordinary+=1
        assert (ordinary,twins)==(2,0 if overlap else 4)
        print("overlap",int(overlap),"nested patterns",ordinary,"paired patterns",twins)


def link_check():
    # K denotes the state containing x, and S another state touching D
    # and at least one other block. Their traces are subsets of A,B,C,D.
    seen=0
    for K,S in product(range(1,16),repeat=2):
        if not (S&8 and S&7):continue
        if K&S:continue  # a plain block split is blocked
        def both(side):
            return bool(K&~side and S&side and S&~side)
        if both(3) or both(5):continue  # ABx and ACx
        assert K==1 and both(6)  # BCx is blocked
        seen+=1
    assert seen==3
    print("possible link signatures at D",seen)


if __name__=="__main__":
    link_check()
    distinguish()
    paired()
    assert min(Fraction(d,2)+Fraction(4-d,d+1) for d in range(5))==Fraction(5,3)



def cube():
    triples=list(product(range(2),repeat=3))
    cols=[]
    for j in range(3):
        states={}
        for i,row in enumerate(triples):
            a,b,c=row[j],row[(j+1)%3],row[(j+2)%3]
            key=(a,b,c if (a,b)==(0,1) else -1)
            states[key]=states.get(key,0)|(1<<i)
        cols.append([v for v in states.values() if v.bit_count()>1])
    assert cols==[[3,48,192],[17,68,136],[5,10,160]]
    sides=[]
    for s in range(2,255,2):
        if not 2<=s.bit_count()<=6:continue
        if all(sum(bool(b&s and b&~s) for b in col)<=1 for col in cols):
            sides.append(''.join(str(i) for i in range(8) if s>>i&1))
    assert sides==['13','45','26','3457','1367','2567','3567']
    print("legal splits for the triangle",*sides)


if __name__=="__main__":
    cube()

```

## Listing 2

File `gap_counts.py`  
SHA-256 `bc9a5f6b42908ff0ce2bb471645b21d3dda4273290ad8d9083e60bd829dfefc9`

```python
"""Necessary gap-position tests for 11 and 12 omissions. Python 3.10+."""
from itertools import product
from collections import Counter

WORDS=range(8)


def columns(private):
    # Bits 0 and 1 designate the two blocks; bits 2,3,4 the three gaps.
    for name in ((0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)):
        for reach in product(range(4),repeat=max(name)+1):
            if any(not reach[name[i]] and name.count(name[i])==1
                   for i in range(private)):
                continue
            for extra in (0,1):
                if reach.count(3)+extra>1:
                    continue
                states=[b | sum(4<<i for i in range(3) if name[i]==j)
                        for j,b in enumerate(reach)]
                if extra:
                    states.append(3)
                bad=set()
                for w in WORDS:
                    side=1 | ((w^7)<<2)
                    if sum(bool(c&side and c&~side) for c in states)>1:
                        bad.add(w)
                yield bad,states


def connected(pool,i):
    edges=[s for bad,states in pool for s in states if not s&(4<<i)]
    group=1
    while True:
        old=group
        for edge in edges:
            if edge&group:
                group|=edge
        if group==old:
            return group==31-(4<<i)


def frequencies(m):
    # Counts of 000,001,010,100, followed by the marginal zero counts.
    for a,b,c,d in product(range(7),repeat=4):
        for p,q,r in product(range(m-6,7),repeat=3):
            e=p-a-b-c
            f=q-a-b-d
            g=r-a-c-d
            h=m-sum((a,b,c,d,e,f,g))
            if min(e,f,g,h)>=0:
                row=(a,b,c,e,d,f,g,h)
                assert sum(row)==m
                assert all(m-6<=sum(row[v] for v in WORDS if v>>j&1)<=6
                           for j in range(3))
                yield row


def survey(m,private):
    options=list(columns(private))
    for N in frequencies(m):
        pool=[(bad,states) for bad,states in options if sum(N[v] for v in bad)<=1]
        if not all(connected(pool,i) for i in range(private)):
            continue
        def can_flip(v,i):
            return all((v^1<<i) not in bad or v in bad for bad,states in pool)
        if all(sum(N[v] for v in WORDS if (v>>i&1)==b or can_flip(v,i))<=6
               for i in range(private) for b in (0,1)):
            if m==12 and private==2:
                for bad,states in pool:
                    if states[0]&8:  # x and y together
                        continue
                    assert not any(N[v] and v not in bad and
                                   (v^1) in bad and (v^2) in bad
                                   for v in WORDS)
            yield N


if __name__=="__main__":
    for m in (12,11):
        for private in (2,3):
            values=list(survey(m,private))
            different=Counter(sum(row[i] for i in (1,2,5,6)) for row in values)
            print(m,private,len(values),dict(sorted(different.items())))
            assert len(values)=={(12,2):7,(12,3):1,(11,2):76,(11,3):16}[m,private]
            assert max(different)==2*(12-m)
            if private==3:
                assert max(sum(row[1:7]) for row in values)==3*(12-m)

```

## Listing 3

File `five_barrier.py`  
SHA-256 `5464ab4aaaf1558d924cc32419c56b7c51371d468a3737cc10ce3a2bda2790d3`

```python
"""Can one of two forward columns be completed with five states?

Exact finite lemma for the triple-chain obstruction, with either a direct end
or a terminal condition projected from a longer chain. All 336 choices of
left anchors are checked. Python 3.10+ standard library.
"""
from functools import cache
from itertools import product, combinations


def mask(*taxa):
    return sum(1 << x for x in taxa)


def blocked(blocks, cut):
    return sum(bool(b & cut and b & ~cut) for b in blocks) >= 2


def partitions(units, cap):
    """All partitions into at most cap unlabelled classes."""
    if not units:
        yield ()
    elif cap:
        h, *tail = units
        for p in partitions(tail, cap):
            if len(p) < cap:
                yield (h,) + p
            for j in range(len(p)):
                yield p[:j] + (p[j] | h,) + p[j+1:]


@cache
def children(s):
    z = s & (s-1)
    pairs = []
    a = z
    while a:
        pairs.append((a, s ^ a))
        a = (a-1) & z
    return pairs


ANCHORS = ((0,1), (0,1,2,3), (0,1,2,3,5,6), (0,1,2,3,5,6,8))
CHOICES = list(product(*ANCHORS))
ALL = (1 << len(CHOICES))-1


class Test:
    def __init__(self, extended):
        self.n = 12 + int(extended)
        self.root = (1 << self.n)-2
        w = (12,) if extended else ()
        self.base = [
            (mask(0,1), mask(2,4)), (mask(0,2), mask(4,5,7)), (),
            (mask(3,5), mask(7,8,10,*w)), (), (mask(6,8), mask(10,11,*w)), (), ()
        ]
        # For (j,a,b,c) in this list, the anchor is the fourth leaf of
        # a b | c anchor. Set the corresponding bit when this cut is legal.
        varying = [(2,2,3,4), (4,5,6,7), (6,8,9,10), (7,9,11,12 if extended else 10)]
        self.allowed = [[0]*(self.root+1) for _ in range(8)]
        for s in range(2, self.root+1, 2):
            legal = [0 if blocked(p,s) else ALL for p in self.base]
            for j,(i,a,b,c) in enumerate(varying):
                if (s>>a ^ s>>b) & 1:
                    legal[i] = sum(1 << q for q, word in enumerate(CHOICES)
                                   if not ((s>>c ^ s>>word[j]) & 1))
            for omit in range(8):
                allowed = ALL
                for i, good in enumerate(legal):
                    if i != omit:
                        allowed &= good
                self.allowed[omit][s] = allowed

    def possible(self, pivot, blocks):
        """Mask for anchor choices admitting all relevant deletion trees."""
        live = ALL
        ok = [True]*(self.root+1)
        for s in range(2, self.root+1, 2):
            ok[s] = not blocked(blocks,s)
        for omit in range(8):
            if omit == pivot:
                continue
            row = self.allowed[omit]

            @cache
            def ways(s):
                if s & (s-1) == 0:
                    return live
                allowed = row[s] & live
                if not ok[s] or not allowed:
                    return 0
                found = 0
                for a,b in children(s):
                    x = ways(a) & allowed
                    if x & ~found:
                        found |= x & ways(b)
                        if found == allowed:
                            break
                return found

            live = ways(self.root)
            ways.cache_clear()
            if not live:
                break
        return live

    def check(self, i):
        p,q = self.base[i]
        spare = [1 << x for x in range(self.n) if not ((p|q) >> x & 1)]
        tests = []
        # Necessary tests on weaker columns. A class that contains p or q
        # is tested one extra unit at a time. Every other class is tested
        # one pair at a time, keeping p and q in their own classes.
        for b in spare:
            tests.append((p | b, True, self.possible(i,(p|b,q))))
            tests.append((q | b, True, self.possible(i,(p,q|b))))
        for a,b in combinations(spare,2):
            tests.append((a | b, False, self.possible(i,(p,q,a|b))))
        tried = left = viable = 0
        for col in partitions([p,q]+spare,5):
            if any(d & p and d & q for d in col):
                continue
            tried += 1
            keep = ALL
            for d in col:
                for pair, principal, possible in tests:
                    if pair & d == pair and bool(d & (p|q)) == principal:
                        keep &= possible
                if not keep:
                    break
            if keep:
                left += 1
                if self.possible(i, col):
                    viable += 1
        print(self.n, i, tried, left, viable)
        assert (tried,left,viable) == ((14157,3,0) if i == 3 else (68470,15,0))


if __name__ == '__main__':
    assert len(CHOICES) == 336
    print("taxa pivot candidates survivors feasible")
    for extended in (False,True):
        test = Test(extended)
        assert test.possible(-1,()).bit_count() == 226
        for i in (3,5):
            test.check(i)
```

## Listing 4

File `five/replay.py`  
SHA-256 `103f94cca7fc2170306f7834b8cd88b0b2398670da5497faf4b89d07a4fc7d2a`

```python
"""Reproduce the 11-taxon calculation. See README.md for pinned dependencies.

No automatic network access. The Python and C++ source inputs should be in
sources/ inside this directory, or supplied via --sources PATH.
"""
import argparse
import hashlib
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys


HERE = Path(__file__).resolve().parent
DIGESTS = {
    'verify.cpp':'73e055fd45edca6edeb7142eb0dc2c5ba98f3108da6e7f28ce604b4cb432e1aa',
    'shapes.py':'173a602137803392c860d1d51380fb84040032bba811242feecb0ae759d1ed48'
}
DERIVED = '31b519ffd2eb1ae0be9615b4c2b70f46abfc0a049c9ab7b7eb62815f9e8f1978'
PY = [sys.executable,'-I']


def run(args):
    print('+', *args, flush=True)
    env = os.environ.copy()
    env.pop('LIMIT',None)
    env['CHECK_ALL'] = '1'
    subprocess.run(args,cwd=HERE,env=env,check=True)


def check(p,h):
    if not p.is_file():
        raise FileNotFoundError(f'Provide {p.name} as specified in README.md')
    actual = hashlib.sha256(p.read_bytes()).hexdigest()
    if actual != h:
        raise ValueError(f'Unexpected SHA256 for {p}: {actual}')


def collect(n):
    directory=HERE/'runs'/str(n)
    out=[]
    for i in range(len(list(directory.glob('shape-*.txt')))):
        line=(directory/f'all-{i}.txt').read_text().split()
        assert len(line)==10 and line[0]=='NONE', (i,line)
        row=tuple(map(int,line[1:8]))
        assert row[5]==row[6]
        out.append(row)
    totals=[sum(col) for col in zip(*out)]
    print(n,totals[0],totals[1],totals[5],totals[6],flush=True)
    if n==11:
        expected=(HERE/'records'/'eleven.tsv').read_text().splitlines()[1:]
        assert len(expected)==len(out)==18
        for i,(row,line) in enumerate(zip(out,expected)):
            old=tuple(map(int,line.split()))
            # Node counts depend on the ordering of tied masks.
            assert old[:5]==(i,)+row[:4] and old[6:]==row[5:], (i,old,row)
        assert totals[0]==708643 and totals[6]==49373
    else:
        expected=(HERE/'records'/'cross5.out').read_text().splitlines()
        assert [n,totals[0],totals[1],totals[5],totals[6]]==list(map(int,expected[n-7].split()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources',type=Path,default=HERE/'sources')
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--sizes',nargs='+',type=int,choices=range(7,12),default=[11])
    parser.add_argument('--controls',action='store_true',help='Only run the independent count and shape tests')
    parser.add_argument('--resume',action='store_true',help='Use closed shape records already in runs/')
    opt=parser.parse_args()
    if not __debug__ or opt.jobs<1:
        parser.error('Enable assertions and supply a positive job count')
    os.chdir(HERE)
    for name,digest in DIGESTS.items():
        if opt.controls and name=='verify.cpp':
            continue
        p=opt.sources.resolve()/name
        check(p,digest)
        dest=HERE/'sources'/name
        if p!=dest.resolve():
            dest.parent.mkdir(exist_ok=True)
            if dest.exists():
                check(dest,digest)
            else:
                shutil.copyfile(p,dest)
    spec=importlib.util.spec_from_file_location('shapes',HERE/'sources'/'shapes.py')
    shapes=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(shapes)
    if not opt.controls:
        run(PY+['code/make_fast.py'])
        check(HERE/'code'/'fast.cpp',DERIVED)
        run(['g++','-std=c++17','-O3','-march=native','-DMASK_WORDS=42',
             'code/fast.cpp','-o','code/scan'])
    run(PY+['cores.py'])
    for n in opt.sizes:
        directory=HERE/'runs'/str(n)
        directory.mkdir(parents=True,exist_ok=True)
        reps=shapes.write_shapes(n,directory)
        if not opt.controls:
            keys=[str(i) for i in reversed(range(len(reps)))
                  if not opt.resume or not (directory/f'all-{i}.txt').is_file()]
            if keys:
                run(PY+['code/scan.py','code/scan',str(n),'5','6','all',str(opt.jobs)]+keys)
            collect(n)
        run(PY+['code/check_orbits.py',str(n),'5'])
        if n==11:
            run(PY+['positive.py',str(directory)])


if __name__=='__main__':
    main()

```

## Listing 5

File `five/cores.py`  
SHA-256 `d448ef85ddbe3ca9cd19855dee8d070d2e96816af3d38261409ba481acdb261e`

```python
"""Recheck the six quartet cores of s-d-h, PR 661, and count lifts to 11 leaves.

Input cores.txt holds those six matrices, with each column written as a word.
Here we already know there are seven distinct taxa and five states per column.
"""
from functools import cache
from itertools import combinations, permutations
from math import factorial
from pathlib import Path


def bits(s):
    while s:
        yield s & -s
        s &= s - 1


def quartet(a, b, c, d):
    return tuple(sorted(((1 << a) + (1 << b), (1 << c) + (1 << d))))


def parse(word):
    return tuple(sorted(sum(1 << i for i, x in enumerate(word) if x == v)
                        for v in set(word) if word.count(v) == 2))


@cache
def binary(s):
    if s.bit_count() == 1:
        return [(s,)]
    out = []
    rest = s & (s-1)
    a = rest
    while a:
        for l in binary(a):
            for r in binary(s ^ a):
                out.append(l + r + (s,))
        a = (a-1) & rest
    return out


def display(t, p):
    x,y = p
    return any(s & x == x and not s & y or s & y == y and not s & x
               for s in t)


def coverings(cols, initial):
    # For each reference tree, compile all six-companion minimal covers.
    # A companion is represented by the trees that display it.
    def go(trees, remaining, chosen, private):
        if len(chosen) == 6:
            if not trees:
                yield frozenset([initial] + chosen)
            return
        if trees.bit_count() < 6-len(chosen):
            return
        low = trees & -trees
        allowed = remaining.copy()
        for p in remaining:
            if cols[p] & low:
                continue
            allowed.remove(p)
            needed = [v & cols[p] for v in private]
            if 0 not in needed:
                yield from go(trees & cols[p], allowed, chosen+[p],
                              needed+[trees & ~cols[p]])
    return go(cols[initial], set(cols)-{initial}, [], [])


def weights(total, length):
    if length == 1:
        yield (total,)
    else:
        for k in range(1, total-length+2):
            for t in weights(total-k, length-1):
                yield (k,) + t


def stats():
    trees = binary(126)
    assert len(trees) == 945
    requirements = set()
    for a,b,c,d in combinations(range(7),4):
        requirements.update((quartet(a,b,c,d),quartet(a,c,b,d),quartet(a,d,b,c)))
    assert len(requirements) == 105
    good = {q:sum(1 << j for j,t in enumerate(trees) if display(t,q))
            for q in requirements}
    assert {v.bit_count() for v in good.values()} == {315}
    fixed = quartet(0,1,2,3)
    result = set()
    for j in range(len(trees)):
        if not (good[fixed] >> j & 1):
            pool = {q:m for q,m in good.items() if m >> j & 1 or q == fixed}
            assert len(pool) == 36
            result.update(coverings(pool,fixed))
    published = set()
    total = distinct = 0
    full = (1 << len(trees))-1
    print("class   symmetries   lifts (unlabelled, labelled)   deletion counts")
    for number, line in enumerate(Path(__file__).with_name('cores.txt').read_text().splitlines(),1):
        order,*words = line.split()
        form = tuple(map(parse,words))
        assert len(set(form)) == 7 and set(form) <= requirements
        def count(drop):
            masks = full
            for q in form:
                if q != drop:
                    masks &= good[q]
            return masks.bit_count()
        assert count(None) == 0
        counts = [count(q) for q in form]
        assert all(counts)
        sym = []
        images = set()
        for perm in permutations(range(7)):
            def image(pair):
                return sum(1 << perm[x.bit_length()-1] for x in bits(pair))
            image_form = frozenset(tuple(sorted(map(image,p))) for p in form)
            images.add(image_form)
            if set(form) == image_form:
                sym.append(perm)
        assert len(sym) == int(order) and len(sym)*len(images) == factorial(7)
        assert not published & images
        published |= images
        sizes = set()
        labelled = 0
        for w in weights(11,7):
            sizes.add(min(tuple(w[x] for x in p) for p in sym))
            ways = factorial(11)
            for x in w:
                ways //= factorial(x)
            labelled += ways
        assert labelled % len(sym) == 0
        total += labelled // len(sym)
        distinct += len(sizes)
        print(number,len(sym),len(sizes),labelled//len(sym),counts)
    assert len(result) == 1032 and result == {f for f in published if fixed in f}
    assert len(published) == 15480
    print("verified cores",len(result),len(published))
    print("eleven-taxon totals",distinct,total)


if __name__ == '__main__':
    stats()
```

## Listing 6

File `five/cores.txt`  
SHA-256 `1c04d16edf593e70e725d5888d7b29116db399316deb2e4073754d2697d363eb`

```text
2 0011234 0012134 0120334 0120344 0122341 0123244 0123441
2 0011234 0012134 0120334 0120344 0122344 0123241 0123441
14 0011234 0012134 0122304 0123241 0123403 0123441 0123443
1 0011234 0123124 0123143 0123240 0123410 0123423 0123443
2 0101234 0123042 0123043 0123412 0123413 0123442 0123443
2 0101234 0123042 0123143 0123403 0123412 0123442 0123443
```

## Listing 7

File `five/positive.py`  
SHA-256 `09a1a77be32c40635bdb86569324998a24af4a02070e66d3b81c9f0579efc434`

```python
"""Independent positive count via labelled extensions of the six published cores.

Predict the raw number of covers per shape, without running a cover search.
For usage see README.md. Standard library only.
"""
import importlib.util
import sys
from pathlib import Path
from collections import Counter
from itertools import permutations
from functools import cache, lru_cache
from math import factorial, prod
from fractions import Fraction


ROOT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('cores', ROOT / 'cores.py')
cores = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cores)
bits = cores.bits
N = 11
FULL = (1 << N)-1
OUT = FULL-1
EVERY = (1 << (OUT//2))-1
SHAPE = {}
ACTION = {}


def table(perm):
    p = [0]
    for v in perm:
        p += [x | 1<<v for x in p]
    return p


def canonical(tree):
    # The odd number of leaves guarantees a unique centroid. Orient every
    # edge toward its smaller leaf set and join rooted children bottom up.
    forest = {1<<i: ((),(i,)) for i in range(N)}
    def combine(blocks):
        kids = sorted(forest.pop(u) for u in blocks)
        return tuple(v for v,o in kids), sum((o for v,o in kids),())
    for s in sorted(s if s.bit_count() <= N//2 else FULL ^ s for s in tree):
        pair = [u for u in forest if u & s]
        assert len(pair)==2 and sum(pair)==s
        forest[s] = combine(pair)
    assert len(forest)==3
    return combine(list(forest))


def read_shapes(directory):
    for i in range(18):
        first,*others=(directory/f'shape-{i}.txt').read_text().splitlines()
        n,aut,*splits=map(int,first.split())
        shape,order=canonical(splits)
        assert n==N and len(others)==aut and shape not in SHAPE
        SHAPE[shape]=i
        ACTION[i]=[]
        for row in others:
            g=list(map(int,row.split()))
            ACTION[i].append(table([order.index(g[x]) for x in order]))


@cache
def stabilizer(i,blocks):
    return sum(all(f[b] in blocks for b in blocks) for f in ACTION[i])


@cache
def crossed(block):
    return sum(1 << (s//2-1) for s in range(2,OUT+1,2) if s&block and block&~s)


@cache
def accepting(col):
    seen = bad = 0
    for b in col:
        cut=crossed(b)
        bad |= seen & cut
        seen |= cut
    return EVERY ^ bad


@cache
def support(sizes):
    pos=0
    block=[]
    for n in sizes:
        block.append(((1<<n)-1)<<pos)
        pos+=n
    ok=accepting(tuple(block))
    @cache
    def w(s):
        if not (ok >> (s//2-1) & 1):
            return 0
        if s&(s-1)==0:
            return 1
        z=s&(s-1)
        a=z
        total=0
        while a:
            total+=w(a)*w(s^a)
            a=(a-1)&z
        return total
    return w(OUT)


def displays(allowed):
    # Iterate through all legal clusters, preserving every shape on them.
    valid = {}
    low = {}
    for bit in bits(allowed):
        s = 2*bit.bit_length()
        x = s & -s
        entry = []
        if s==x:
            entry=[()]
        else:
            extra=() if s==OUT else (s,)
            for a in low.get(x,()):
                if a&s!=a:
                    continue
                for u in valid[a]:
                    for v in valid.get(a^s,()):
                        entry.append(u+v+extra)
        if entry:
            valid[s]=entry
            low.setdefault(x,[]).append(s)
    return valid.get(OUT,())


def forms():
    for line in (ROOT/'cores.txt').read_text().splitlines():
        count,*words=line.split()
        form=set(map(cores.parse,words))
        aut=[]
        for g in permutations(range(7)):
            act=table(g)
            if {tuple(sorted((act[a],act[b]))) for a,b in form} == form:
                aut.append(g)
        assert len(aut)==int(count)
        for w in cores.weights(N,7):
            images=[tuple(w[v] for v in g) for g in aut]
            if min(images)!=w:
                continue
            order = images.count(w)*prod(factorial(x) for x in w)
            atoms=[1<<i for i in range(7)]
            j=7
            for i,size in enumerate(w):
                for _ in range(size-1):
                    atoms[i]|=1<<j
                    j+=1
            cols=[]
            for word in words:
                vals=tuple(sum(a for a,s in zip(atoms,word) if s==symbol)
                           for symbol in sorted(set(word)))
                cols.append(vals)
            yield order,cols


def verify(shape_dir):
    read_shapes(shape_dir)
    predicted=Counter()
    nforms=records=0
    for order,cols in forms():
        nforms+=1
        weights=[support(tuple(sorted(b.bit_count() for b in c))) for c in cols]
        for j,c in enumerate(cols):
            if weights[j]!=min(weights):
                continue
            ok=EVERY
            for other in cols:
                if other != c:
                    ok &= accepting(other)
            trees=displays(ok)
            assert trees
            for t in trees:
                assert len(t)==N-3
                assert not all(accepting(c) >> (s//2-1)&1 for s in t)
                code,seq=canonical(t)
                i=SHAPE[code]
                p=tuple(sorted(sum(1<<j for j,x in enumerate(seq) if b>>x&1) for b in c))
                predicted[i] += Fraction(stabilizer(i,p),order)
                records+=1
        if nforms%100==0:print("processed",nforms,records,flush=True)
    assert nforms==680
    for i in range(18):
        assert predicted[i].denominator==1
        print(i, predicted[i])
        path=shape_dir/f'all-{i}.txt'
        if path.exists():
            row=path.read_text().split()
            assert int(row[6])==int(row[7])==predicted[i],(path,row[7],predicted[i])
    print("forms",nforms,"trees",records,"expected records",sum(predicted.values()))


if __name__ == '__main__':
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path('runs/11'))
```

## Listing 8

File `five/code/make_fast.py`  
SHA-256 `c74b4c212118a3e5563b4cc722eff810283505f7711f83721a75a44547157a04`

```python
from pathlib import Path
src=Path('sources/verify.cpp').read_text()
src=src[:src.index('// Search for a minimal hitting set')]+'#include "cover.hpp"\n#include <ctime>\n'+src[src.index('void setup('):]
src=src[:src.index('      if (sample >= 0) {')]+'''      total_dp+=clock()-start;
      auto tp=clock();
      if(cover.solve(i,maximal_masks,eligible,threshold)){
        cout<<"FOUND "<<orbits<<" "<<cover.bad.size()<<"\\n";
        for(int t=0;t<n;t++){
          for(int c:cover.bad)
            for(int j=0;j<r;j++)
              if(parts[c][j]&(1<<t)) cout<<j+1;
          cout<<"\\n";
        }
        return 0;
      }
      total_cover+=clock()-tp;
      if(orbits % 1000==0 || orbits==100) cerr << "orbit "<<orbits<<" dp "<<total_dp/1e6<<" cover "<<total_cover/1e6<<" nodes "<<cover.nodes<<" F "<<maximal_masks.size()<<" elig "<<pop(eligible)<<"\\n";
      if(limit>0 && orbits>=limit) return 1;
    }
  cout<<"NONE "<<orbits<<" "<<cover.orbits<<" "<<parts.size()<<" "<<base_columns.size()<<" "<<cover.nodes<<" "<<cover.solutions<<" "<<cover.expanded<<" "<<total_dp/1e6<<" "<<total_cover/1e6<<"\\n";
}
'''
src=src.replace('  int orbits = 0, cover_checks = 0;', '''  long long total_dp=0,total_cover=0;
  int limit=getenv("LIMIT")?atoi(getenv("LIMIT")):0;
  cover.check_all=getenv("CHECK_ALL");
  int orbits = 0, cover_checks = 0;''')
src=src.replace('      Mask eligible{};', '''      auto start=clock();
      Mask eligible{};''')
src=src.replace('      auto maximal_masks = root_frontier(d, eligible);','''      // Two pivot states must be separable by at least one cut of
      // the pivot states on which at most one companion state crosses.
      const int blocks=r-count(d.begin(),d.begin()+r,0);
      Mask pairsep[5][5]{};
      for(int pat=2;pat<1<<blocks;pat+=2) {
        int s=0;
        for(int l=0;l<blocks;l++)if((pat>>l)&1)s|=d[l];
        for(int a=0;a<blocks;a++)for(int b=a+1;b<blocks;b++)if(((pat>>a)^(pat>>b))&1){
          for(int l=0;l<Words;l++)pairsep[a][b][l]|=split_accepts[s][l];
        }
      }
      for(int a=0;a<blocks;a++)for(int b=a+1;b<blocks;b++)
          for(int l=0;l<Words;l++)eligible[l]&=pairsep[a][b][l];
      auto maximal_masks = root_frontier(d, eligible);''')
Path('code/fast.cpp').write_text(src)
```

## Listing 9

File `five/code/cover.hpp`  
SHA-256 `380558a3d3a98c2c5e84951269fc1c0b634595cdda3bba1e5ac42520a0187d9b`

```cpp
// Cover the row universe by a *minimal* set of at least goal columns.
// Each column stores the rows where it is accepted (i.e., does not hit).
// Maintain a bitset of still uncovered rows, plus one bitset of private
// witnesses for each critical choice made so far.
struct Cover {
    int w, m, goal, pivot;
    vector<vector<int>> aliases;
    vector<vector<U>> acc;
    vector<vector<int>> choices;
    vector<int> selected, ban;
    vector<vector<U>> mem;
    uint64_t nodes=0, solutions=0, expanded=0;
    bool listing=false, check_all=false;
    vector<int> bad;
    uint64_t orbits=0;
    bool check_ans(vector<int>& all, int i){
        if(i==(int)selected.size()){
            ++expanded;
            // Keep a representative if the matrix has too many columns,
            // or if a threshold-size extremal matrix has too many distinct
            // rows or fails to use all states.
            bool low=false;
            int classes=0;
            for(int c:all) low|=!parts[c][r-1];
            for(int x=0;x<n;x++){
                int cell=full;
                for(int c:all){
                    for(int b:parts[c]) if(b>>x&1){cell&=b;break;}
                }
                if(__builtin_ctz(cell)==x) ++classes;
            }
            if(low||int(all.size())>goal+1||classes>r+2){
                bad=all;return true;
            }
            return false;
        }
        for(int c:aliases[selected[i]]){
            all.push_back(c);
            if(check_ans(all,i+1)) return true;
            all.pop_back();
        }
        return false;
    }
    bool report(){
        ++solutions;vector<int> all{pivot};
        if(!check_all){
            for(int s:selected)all.push_back(aliases[s][0]);
            bad=all;return true;
        }
        return check_ans(all,0);
    }
    bool dfs(int depth){
        ++nodes;
        const U* base=mem[depth].data();
        int at=-1;
        if(depth<goal){
            int minleft=goal-depth;
            for(int l=0;l<w;l++)if(base[l]){
                if(at<0)at=l*64+__builtin_ctzll(base[l]);
                minleft-=__builtin_popcountll(base[l]);
                if(minleft<=0) break;
            }
            if(minleft>0)return false;
        }else{
            for(int l=0;l<w;l++)if(base[l]){
                at=l*64+__builtin_ctzll(base[l]);
                break;
            }
            if(at<0)return report();
        }
        if(depth+1>=(int)mem.size())mem.emplace_back((depth+2)*w);
        U *next=mem[depth+1].data();
        auto &cand=choices[at];
        for(int c:cand){
            if(ban[c]) continue;
            ban[c]=depth+1;
            const U *a=acc[c].data();
            bool good=true;
            // Test the most recent requirement first.
            for(int i=depth;i>0;i--){
                U any=0;
                for(int l=0;l<w;l++) any|=(next[i*w+l]=base[i*w+l]&a[l]);
                if(!any){good=false;break;}
            }
            if(!good)continue;
            for(int l=0;l<w;l++){
                next[l]=base[l]&a[l];
                next[(depth+1)*w+l]=base[l]&~a[l];
            }
            selected.push_back(c);
            if(dfs(depth+1))return true;
            selected.pop_back();
        }
        for(int c:cand) if(ban[c]==depth+1)ban[c]=0;
        return false;
    }
    bool solve(int piv, const vector<Mask>& f, const Mask& eligible, int target){
        pivot=piv;goal=target;
        m=(int)f.size();w=(m+63)/64;
        if(m<goal)return false;
        aliases.clear();acc.clear();selected.clear();
        // Sort the allowed faces in decreasing size so that branching
        // normally sees a small row first.
        vector<int> order(m),sizes(m);
        iota(order.begin(),order.end(),0);
        for(int h=0;h<m;h++)sizes[h]=pop(f[h]);
        sort(order.begin(),order.end(),[&](int a,int b){return sizes[a]>sizes[b];});
        if(sizes[order[0]]==pop(eligible))return false;
        unordered_multimap<U,int> types;
        vector<U> a(w);
        Mask useful{};
        for(const auto& mask:f)for(int j=0;j<active_words;j++)useful[j]|=mask[j];
        for(int j=0;j<active_words;j++) for(U bits=useful[j];bits;bits&=bits-1){
            int off=__builtin_ctzll(bits), col=base_columns[j*64+off];
            fill(a.begin(),a.end(),0);int ct=0;
            for(int h=0;h<m;h++)if((f[order[h]][j]>>off)&1){
                a[h>>6]|=1ULL<<(h&63);++ct;
            }
            // Must reject some face and accept private faces of all
            // other chosen columns.
            if(ct==m||ct<target-1)continue;
            U hash=0;for(U v:a)hash=(hash^v)*11995408973635179863ULL;
            auto [b,e]=types.equal_range(hash);
            int k=-1;for(auto it=b;it!=e;it++)if(acc[it->second]==a){k=it->second;break;}
            if(k==-1){k=acc.size();types.emplace(hash,k);acc.push_back(a);aliases.emplace_back();}
            aliases[k].push_back(col);
        }
        int u=acc.size(); if(u<goal)return false;
        ++orbits;
        choices.resize(m);for(auto& x:choices)x.clear();
        for(int c=0;c<u;c++)for(int j=0;j<w;j++)
            for(U bits=~acc[c][j];bits;bits&=bits-1){
                int h=j*64+__builtin_ctzll(bits);if(h>=m)break;
                choices[h].push_back(c);
            }
        for(auto& row:choices)if(row.empty())return false;
        ban.assign(u,0);
        mem.clear();mem.reserve(32);mem.emplace_back(w,~U(0));
        if(m&63)mem[0].back()=(U(1)<<(m&63))-1;
        return dfs(0);
    }
};
Cover cover;
```

## Listing 10

File `five/code/check_orbits.py`  
SHA-256 `45c3b989279b25bb06f863c27d4adac5db81085da4e7a4978e5932b0056f1628`

```python
"""Independent orbit sizes via Burnside and edge cuts on the reference trees."""
from collections import Counter
from itertools import permutations, combinations
from functools import cache
from pathlib import Path
from math import factorial, prod
import sys


def cycles(g):
    free=set(range(len(g)))
    ret=[]
    while free:
        i=free.pop()
        v=g[i]
        m=1
        while v!=i:
            free.remove(v)
            v=g[v]
            m+=1
        ret.append(m)
    return tuple(sorted(ret))


@cache
def invariant_partition_count(parts,r):
    # Average fixed colourings over all permutations of the alphabet.
    def fixed(c):
        return prod(sum(d for d in c if i%d==0) for i in parts)
    t=sum(fixed(cycles(s)) for s in permutations(range(r)))
    assert t%factorial(r)==0
    return t//factorial(r)


def image(perm,n):
    table=[1<<i for i in perm]
    lookup=[0]
    for b in table:
        lookup += [b|p for p in lookup]
    return lookup


def read_shape(f,r):
    head,*rest=f.read_text().splitlines()
    n,a,*splits=map(int,head.split())
    group=[tuple(map(int,row.split())) for row in rest]
    assert len(set(group))==len(group)==a and len(set(splits))==n-3
    assert all(sorted(g)==list(range(n)) for g in group)
    U=(1<<n)-1
    # Delete up to r-1 edges and read all nonempty leaf components
    pools={()}
    full_splits=splits+[1<<i for i in range(n)]
    displayed=set()
    for i in range(r):
        for chosen in combinations(full_splits,i):
            labels=[sum((1<<j) for j,s in enumerate(chosen) if s>>t&1) for t in range(n)]
            classes={}
            for t,lab in enumerate(labels):
                classes[lab]=classes.get(lab,0)|(1<<t)
            displayed.add(tuple(sorted(classes.values())))
    total=fixedtotal=0
    for g in group:
        act=image(g,n)
        assert all(act[s] in splits or (U^act[s]) in splits for s in splits)
        total+=invariant_partition_count(cycles(g),r)
        fixedtotal+=sum(all(act[b] in p for b in p) for p in displayed)
    assert total%a==fixedtotal%a==0
    return a, len(displayed), total//a, fixedtotal//a, (total-fixedtotal)//a


def run(n,r):
    d=Path('runs')/str(n)
    num=len(list(d.glob('shape-*.txt')))
    print('shape aut displayed all visible rejected')
    total=0;trees=0
    for i in range(num):
        a,b,c,e,p=read_shape(d/f'shape-{i}.txt',r)
        print(i,a,b,c,e,p,flush=True)
        total+=p; trees+=factorial(n)//a
        f=d/f'all-{i}.txt'
        if f.exists():
            row=f.read_text().split()
            assert int(row[1])==p and int(row[4])==b
    assert trees==prod(range(1,2*n-4,2))
    print("totals",total,trees)
if __name__=="__main__":
    run(*map(int,sys.argv[1:]))
```

## Listing 11

File `five/code/scan.py`  
SHA-256 `fca55b656a7204bbb5a6bebcf1403161c4a259368ffcc543a558c7f2ad0e08dc`

```python
import os,subprocess,sys,concurrent.futures,datetime,time
from pathlib import Path
prog,n,r,threshold,exp,jobs,*shapes=sys.argv[1:]
def run_shape(s):
    idir=Path('runs')/n
    out=idir/(exp+f'-{s}.txt')
    label=out.stem
    with open(out.with_suffix('.log'),'w') as err:
        begin=time.monotonic()
        result=subprocess.run([prog,idir/f'shape-{s}.txt',r,threshold],text=True,stdout=subprocess.PIPE,stderr=err)
        if result.returncode: print(label,'Error',result.returncode,flush=True);return
        out.write_text(result.stdout)
        print(datetime.datetime.now().strftime('%H.%M.%S'),label,result.stdout.strip(),round(time.monotonic()-begin,2),flush=True)
if not shapes: shapes=map(str,range(len(list((Path('runs')/n).glob('shape-*.txt')))))
with concurrent.futures.ThreadPoolExecutor(int(jobs)) as w:list(w.map(run_shape,shapes))
```

## Listing 12

File `five/records/cores.out`  
SHA-256 `5fa505bb3a546f0b191de018578be86e88e3a693fef41c2165fb760e3d9d0121`

```text
class   symmetries   lifts (unlabelled, labelled)   deletion counts
1 2 110 161247240 [3, 1, 3, 3, 1, 1, 1]
2 2 110 161247240 [1, 3, 3, 3, 3, 3, 1]
3 14 20 23035320 [3, 3, 3, 3, 3, 3, 3]
4 1 210 322494480 [15, 1, 1, 1, 1, 1, 1]
5 2 110 161247240 [45, 3, 3, 3, 3, 1, 1]
6 2 120 161247240 [45, 3, 3, 3, 3, 1, 1]
verified cores 1032 15480
eleven-taxon totals 680 990518760
```

## Listing 13

File `five/records/cross5.out`  
SHA-256 `eb1fb504e667c0282db958f828a404f4fc1076e022a411866efdc87109665540`

```text
7 211 142 147 147
8 1602 1459 566 566
9 11744 10756 2994 2994
10 90325 85259 12553 12553
```

## Listing 14

File `five/records/eleven.tsv`  
SHA-256 `bd2567bf30455aa880aa63d54e0b8cf537b638d1f6447723d0215b08ef50bea2`

```text
shape	pivots	cover_calls	partitions	displayed	nodes	patterns	expanded
0	5391	4988	422005	2673	89673557	334	334
1	8551	8106	422005	2673	355555496	840	840
2	10480	9817	422005	2673	280991876	901	901
3	15989	15043	422005	2673	376192578	941	941
4	19098	18052	422005	2673	475159438	1345	1345
5	28767	27683	422005	2673	994550435	2059	2059
6	29335	27734	422005	2673	639019799	1382	1382
7	30970	29355	422005	2673	971185041	2343	2343
8	30970	29646	422005	2673	1142448850	2618	2618
9	30970	29381	422005	2673	1015212505	2497	2497
10	30970	29102	422005	2673	592039196	1655	1655
11	47257	44970	422005	2673	947597555	2191	2191
12	57089	54482	422005	2673	1680250304	3710	3710
13	47882	45638	422005	2673	1256939863	2640	2640
14	50555	48461	422005	2673	2586704807	4407	4407
15	77289	74872	422005	2673	4670613001	5820	5820
16	93540	89790	422005	2673	3431698717	6434	6434
17	93540	90342	422005	2673	4171220582	7256	7256
```

## Listing 15

File `five/records/orbits.txt`  
SHA-256 `a30e88f75ab691eba5227ead068c142ea9ae52edd9a0e70967c01770aa71dee3`

```text
shape aut displayed all visible rejected
0 256 2673 5611 220 5391
1 128 2673 8814 263 8551
2 128 2673 10883 403 10480
3 64 2673 16420 431 15989
4 64 2673 19714 616 19098
5 32 2673 29366 599 28767
6 32 2673 29990 655 29335
7 32 2673 31739 769 30970
8 32 2673 31739 769 30970
9 32 2673 31739 769 30970
10 32 2673 31739 769 30970
11 16 2673 48014 757 47257
12 16 2673 58255 1166 57089
13 16 2673 48695 813 47882
14 16 2673 51512 957 50555
15 8 2673 78199 910 77289
16 8 2673 94984 1444 93540
17 8 2673 94984 1444 93540
totals 708643 34459425
```

## Listing 16

File `five/records/predicted.out`  
SHA-256 `e6a9e49c77f126d1013836e87414d60d08402ea491b5ca4416b5e2c37e12aad6`

```text
processed 100 4160
processed 200 8548
processed 300 116638
processed 400 135032
processed 500 558851
processed 600 880779
0 334
1 840
2 901
3 941
4 1345
5 2059
6 1382
7 2343
8 2618
9 2497
10 1655
11 2191
12 3710
13 2640
14 4407
15 5820
16 6434
17 7256
forms 680 trees 924559 expected records 49373
```

## Listing 17

File `five/records/reversed-15.txt`  
SHA-256 `26ffbe5d9c8bccd2359460af1a9377a89720077b9b3e945871cfb579bf720db7`

```text
NONE 77289 74872 422005 2673 4685082024 5820 5820 427.204 3091.66
```

## Listing 18

File `all_lengths.py`  
SHA-256 `4a6cc6d1829c71e923dd9ef941ba94083691279ef464393eaeb373a348650f2f`

```python
"""Check the finite identities for the all-length uniqueness argument.

Run python3 -I all_lengths.py with the submitted run.py in the six directory.
"""
from collections import defaultdict
from pathlib import Path
import importlib.util
spec = importlib.util.spec_from_file_location('six_state', Path(__file__).with_name('six') / 'run.py')
six = importlib.util.module_from_spec(spec)
spec.loader.exec_module(six)
W = six.WIDTH
assert W == 13


def counts(n, cols):
    """Compute multiplicities truncated at two, retaining every subtree count."""
    k = len(cols)
    masks = {}
    groups = defaultdict(list)
    for s, d in sorted(six.splits(n, cols)):
        available = (1 << (k+1))-1 if d == k else 1 << d
        low = s & -s
        one = available if low == s else 0
        many = 0
        for a in groups[low]:
            if a | s != s:
                continue
            b = s - a
            b_ok, b_many = masks.get(b,(0,0))
            a_ok, a_many = masks[a]
            add = available & a_ok & b_ok
            many |= add & (a_many | b_many | one)
            one |= add
        if one:
            masks[s] = one, many
            groups[low].append(s)
    assert masks[(1 << n)-2] == ((1 << k)-1, 0)
    return masks,groups


def compare(masks, groups, start, wanted):
    # Code the W actual bits with one extra common bit for the far suffix.
    # An absent code means zero. Counts are restricted to the given cases.
    def profile(i):
        entries = {}
        for s in groups[1 << i]:
            value = tuple(x & wanted for x in masks[s])
            if not value[0]:
                continue
            t = (s >> i) & ((1 << (W+1))-1)
            assert t not in entries
            entries[t] = value
        return entries
    for i in range(start, start+W):
        assert profile(i) == profile(i+5), (start,i,wanted)


def run():
    full = 0
    deletion = 0
    repetitions = 0
    simultaneous = 0
    for h in range(1,42):
        n,cols = six.example(h)
        k = len(cols)
        masks,groups = counts(n,cols)
        full += 1
        deletion += k
        if h == 20:
            # First column, last column, full matrix.
            compare(masks, groups, 50, 1 | (1 << (k-1)) | (1 << k))
            repetitions += 3
        for j in range(h):
            left,right = j,h-1-j
            if max(left,right) > 20:
                continue
            cases = 15 << (4*j+1)
            if left == 20:
                compare(masks,groups,50,cases)
                repetitions += 4
            if right == 20:
                compare(masks,groups,5*j+50,cases)
                repetitions += 4
            if left == right == 20:
                simultaneous += 4
    print(full, "heights,", deletion, "deletions,", repetitions,
          "repeat tests,", simultaneous, "two-sided cases")


if __name__ == '__main__':
    run()
```

## Listing 19

File `check_formulas.py`  
SHA-256 `7b7d127dcd953d004a5093652abb00d8aa75d19d16473c10dce502b398f72289`

```python
"""Independent spot checks of the explicit six-state trees, reversals and repairs.

Reads the matrix from six/run.py. Constructs the displays from the spine
formulas, and tests every altered cell directly on each deletion tree.
"""
from pathlib import Path
import importlib.util
from itertools import chain
from functools import reduce
from sys import argv

spec=importlib.util.spec_from_file_location('six',Path(__file__).with_name('six')/'run.py')
six=importlib.util.module_from_spec(spec)
spec.loader.exec_module(six)


def present(t, n):
    cuts=set()
    universe=(1<<n)-1
    def traverse(t):
        if type(t)==int:
            return 1<<t
        p,q=map(traverse,t)
        assert not p&q
        for s in (p,q):
            if 2<=s.bit_count()<=n-2:cuts.add(min(s,universe^s))
        return p+q
    assert traverse(t)==universe and len(cuts)==n-3
    return cuts


def spine(branches):
    return reduce(lambda a,b:(a,b),branches)


def explicit(h):
    left=[0]
    right=[1]
    for j in range(h):
        u=5*j
        left.extend([u+1,u+2,(u+3,(u+4,u+5))])
        right.extend([u+6,((u,u+2),u+3),u+4])
    left.extend([5*h+1,5*h+2])
    right.extend([5*h,5*h+2])
    yield spine(right)
    for j in range(h):
        u=5*j
        z,c,v,w=u+2,u+3,u+4,u+6
        for core in ([w,(z,c),v],[z,w,c,v],[z,c,w,v],[z,(c,v),w]):
            yield spine(left[:3*j+2]+core+right[3*j+4:])
    yield spine(left)


def reverse(h):
    d={}
    for orbit in ([1]+[i for i in range(5*h+3) if i%5!=1],list(range(6,5*h+3,5))):
        for a,b in zip(orbit,reversed(orbit)):
            d[a]=b
    return d


def cross(cuts,col):
    for s in cuts:
        if sum(1 for b in col if b&s and b&~s)>=2:
            return True
    return False


def expected(j,h,col):
    def containing(x):return next(p for p,b in enumerate(col) if b>>x&1)
    def all_other(x):return [(x,p) for p in range(6) if p!=containing(x)]
    if not j:return set(all_other(0)+all_other(1))
    u,step=divmod(j-1,4)
    a=5*u
    z,c,v,w=a+2,a+3,a+4,a+6
    late=containing(w)
    if step==0:
        return set(all_other(a)+[(z,late)]+[(z,b) for b in range(len(col),6)])
    assert step==1
    pairs={(z,containing(a+1)),(z,late),(c,late),(w,containing(c))}
    if u==0:
        pairs.add((z,containing(a)))
    if u==h-1:
        pairs.update((5*h+2,containing(x)) for x in (z,v,5*h))
    return pairs


def check(h):
    n,cols=six.example(h)
    k=len(cols)
    d=reverse(h)
    def rev(s):return sum(1<<d[i] for i in range(n) if s>>i&1)
    trees=[present(t,n) for t in explicit(h)]
    assert len(trees)==k
    good=[]
    U=(1<<n)-1
    for j,(col,cuts) in enumerate(zip(cols,trees)):
        assert {rev(b) for b in col}==set(cols[-1-j])
        assert {min(rev(s),U^rev(s)) for s in cuts}==trees[-1-j]
        assert [p for p,c in enumerate(cols) if cross(cuts,c)]==[j]
        edits=set()
        for x in range(n):
            for to in range(6):
                if to<len(col) and col[to]>>x&1:continue
                altered=list(col)+[0]*(6-len(col))
                for i,b in enumerate(altered):
                    altered[i]=b&~(1<<x)
                altered[to]|=1<<x
                if not cross(cuts,altered):edits.add((x,to))
        good.append(edits)
        if j==0 or (j!=k-1 and (j-1)%4<2):
            assert edits==expected(j,h,col),(h,j,edits,expected(j,h,col))
    assert set(x for x,to in chain(*good))==set(range(n))
    count=sum(map(len,good))
    pos=sum(len(set(x for x,to in t)) for t in good)
    assert (pos,count)==(10*h+6,20*h+34)
    print(h,k,n,pos,count,flush=True)


if __name__=='__main__':
    print("h k n sites replacements")
    for h in list(map(int,argv[1:])) or range(1,13):
        check(h)

```
