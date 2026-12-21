# A six-state obstruction with a unique tree after every column deletion

This contribution addresses the [six-state part of the perfect phylogeny challenge](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states). The complete matrix has **12,290 columns and 15,363 taxa**. It has no display. Each single-column deletion has exactly one unrooted binary tree topology on the labelled leaves, and the certificate gives all those trees with their state labels. Every taxon is essential as well.

The exact interval $[12290,12290]$ counts the columns in this particular obstruction. It supplies a lower bound for explicit witnesses with at most six states and hence also at most seven. It gives no upper bound, and makes no numerical claim for four or five states. Uniqueness concerns topology. There can be different ways of extending states onto internal vertices.

## Construction and credit

The two alternating types of constraints come from [flevmas, PR 113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113). The earlier work already gives arbitrarily large six-state examples. [mt211211, PR 228](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/228) subdivides selected pairs. [woud420, PR 317](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/317) subdivides one direction uniformly with seven states. See also [Matthew Walters, PR 364](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/364) for a uniform six-state construction. The simultaneous deletion calculation and the question about single-entry changes build on [eyal1990, PR 635](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/635) and [cornels-lab, desk #17439](https://github.com/cornels-lab/left-to-solve-biology/tree/38cc90ce13dc664253c4d1b36b75d87ed2ff62bd/evidence/perfect-phylogeny-local-obstructions-four-states/cornels-lab-1).

Here **both directions have two steps**. The positioning of the extra leaves and the two different nestings of the deletion trees keep the alphabet at six. Each additional five taxa give four columns. A search on small cases using quartet constraints suggested the construction. All checks in the submission are independent of that search.

Take $h=3072$, $n=5h+3$ and $k=4h+2$. Index taxa and columns from zero. For $0\le j<h$ write the five taxa starting at $u=5j$ as $a_j,b_j,z_j,c_j,v_j$. The last three are $a_h,b_h,c_h$. For each column number the following blocks consecutively from one, omitting empty blocks. Give every remaining taxon its own new state in increasing order.

* Start with $\{a_0,b_0\}$ and its complement.
* Insert the four rows of the following table as columns at each $j=0,\ldots,h-1$ in order. Intervals are half open. An interval whose upper endpoint is at most its lower endpoint is empty.
* End with $\{a_h,c_h\}$ and its complement.

| Step | First block | Second block | Third block |
|---|---|---|---|
| 1 | $\{a_j,z_j\}$ | $[u+3,n)$ | $[0,u-2)$ |
| 2 | $\{z_j,c_j\}$ | $[u+6,n)$ | $[0,u)\cup\{b_j\}$ |
| 3 | $\{c_j,v_j\}$ | $[0,u)\cup\{b_j,b_{j+1}\}$ | $[u+7,n)$ |
| 4 | $\{v_j,a_{j+1}\}$ | $[0,u+4)\cup\{b_{j+1}\}$ | $[u+9,n)\setminus\{u+11\}$ |

## Direct proof that the full matrix fails

In any display, the minimal subtrees joining the observations of distinct states of one character must be vertex-disjoint. Conversely, pairwise disjoint state hulls can be extended to connected regions by growing into the unlabelled vertices. The extensions are independent between characters.

Throughout the following induction an edge has $a_j,b_0$ on its left and $c_j,b_{j+1}$ on its right. The start gives the initial edge. The paths from $a_j$ to $z_j$ and from $z_j$ to $c_j$ form a connected union crossing it. By steps 1 and 2 this union avoids the hull of $[u+6,n)$, which contains $b_{j+1}$ and $c_{j+1}$ and, when needed, $b_{j+2}$. That hull lies in one component off the union, on the right. Cut the edge attaching this component. The whole old left side and $c_j$ are on the new left.

The second blocks of steps 3 and 4 both contain $b_0,b_{j+1}$ and thus cross the new edge. Their respective first blocks cannot cross it. This keeps first $v_j$ and then $a_{j+1}$ with $c_j$ on the left. At the end, both $\{a_h,c_h\}$ and its complement would have to cross the final edge, which is impossible.

## Direct displays for all deletions

Here is a separate argument that works for any $h\ge1$. Join a list of subtrees from left to right, each time giving the accumulated tree and the next subtree a new parent. Suppress the final degree-two root. A parenthesized pair in a list denotes a rooted subtree already joined. Consider the two lists

* $A$ starts with $a_0$. For each $j$ append $b_j,z_j,(c_j,(v_j,a_{j+1}))$. Finish with $b_h,c_h$.
* $B$ starts with $b_0$. For each $j$ append $b_{j+1},((a_j,z_j),c_j),v_j$. Finish with $a_h,c_h$.

Omit the start using $B$ and the end using $A$. For a deletion in group $j$ use $A$ through $b_j$, then the indicated middle list, then $B$ strictly after $v_j$.

| Omitted step | Middle list |
|---|---|
| 1 | $b_{j+1},(z_j,c_j),v_j$ |
| 2 | $z_j,b_{j+1},c_j,v_j$ |
| 3 | $z_j,c_j,b_{j+1},v_j$ |
| 4 | $z_j,(c_j,v_j),b_{j+1}$ |

To check these lists, the start pair is a cherry whenever retained. There is a reversal symmetry. Reverse the sequence of taxa
$$
b_0,a_0,z_0,c_0,v_0,a_1,z_1,c_1,v_1,\ldots,a_h,c_h
$$
and independently reverse $b_1,\ldots,b_h$. This interchanges start and end and sends step $s$ of group $j$ to step $5-s$ of group $h-1-j$. Reversing the spine lists with this relabelling interchanges $A,B$ and the corresponding deletion trees, up to the order in a pair. It suffices to check steps 1 and 2.

* For step 1 the early block ends before the part containing $a_j$, since it excludes $c_{j-1},v_{j-1}$ when these exist. In the $A$ part the pair path runs from $a_j$ to $z_j$ before the late block begins. At a transition in this group with step 1 retained, $z_j$ precedes all members of that late block as well. In the $B$ part the pair is a cherry. The early block then ends before $b_{j+1}$, the first member of the late block in spine order.
* For step 2 the early block includes all earlier groups and $b_j$. In the $A$ part the path from $z_j$ to $c_j$ comes after this block and before $b_{j+1}$, where the late block begins. In the $B$ part the pair path is contained in the pendant subtree $((a_j,z_j),c_j)$, while the early block ends before $b_{j+1}$. At a transition in this group the pair is a cherry for omission 1, and its path lies between the early and late blocks for omissions 3 and 4.

Thus all retained state hulls are disjoint. The same construction explains the limiting ratio $k/n\to4/5$. The stronger topology and repair counts below are certified for the specified finite instance.

## Exact calculation

Run `python3 -I run.py > result.jsonl` under Python 3.12 without optimization flags. Only the standard library is needed. The program uses arbitrary-precision integers and finite enumeration. There is no rounding or numerical error.

We may attach copies to make taxa leaves, resolve high-degree vertices by copying labels and suppress degree-two vertices. An edge of a binary tree may cut at most one state of a displayed column. This condition on all edges also suffices. Two intersecting state hulls would meet at an internal vertex, using at least two of the three incident edges each, so some edge would cut both states.

### Enumerating possible edges

Orient the tree from taxon 0. Write the far side of an edge as a bit set $S$, with $0\notin S$. A defect is a column in which at least two states meet both sides. A usable split has at most one defect, since only one column can be omitted.

There is a short bound on the region to enumerate. Let $i$ be the first set bit. **All positions from $i+13$ to the last have the same bit.** Otherwise choose $\ell\ge i+13$ differing from the last position, and let $u$ be the first multiple of five at least $i+3$. Then $u+6\le\ell\le n-2$, so $u$ starts a group of the construction. In each of steps 1 and 2 at $u$ the early block contains $0,i$ and the late block contains $\ell,n-1$. This gives two defects.

Thus for each $i$ the program enumerates at most thirteen individual bits including the first one, plus the common bit of the suffix when present. Compress the prefix and suffix to a cell each. Distinct states projecting to the same set of cells are kept separately. A crossing state with extreme leaf positions $a,b$ must have $a<i+13$ and $b\ge i$. The loop constructing `active` keeps a column at $i$ whenever two nonsingleton states can both meet this test. Projected states on just one cell can be ignored. Memoization reuses the full enumeration for identical lists of projected tests. For $h=1,2,3$ the program compares against all $2^{n-1}-1$ nonempty subsets directly.

### Counting trees

There is one bit for every omission $d$ and an extra bit for the full input. A defect-free edge is available in all cases. A single defect allows just the corresponding omission. At a singleton the count is one where allowed. For every other set $S$, sum over unordered pairs of disjoint proper children with union $S$. Multiply the child counts and require the parent edge to be allowed. The child containing the least element of $S$ is considered first to avoid double counting. Both children are smaller as integers.

Two masks store whether counts are positive and whether they exceed one. For each child pair, the positive cases are the intersection of child and edge permissions. In those cases a count is multiple if either child has multiple choices or a previous pair already worked. This computes counts truncated at two, which is enough to prove uniqueness. Rooting at the edge to taxon zero gives each unrooted binary tree once. The result at all taxa except zero is

| Check | Count |
|---|---:|
| Nonempty sides with no defects | 52,219 |
| Nonempty sides with at most one defect | 113,653 |
| Binary displays with all columns retained | 0 |
| Binary displays for each of the 12,290 deletions | 1 |

### Full state labels

The program follows the successful child pairs from the root for all cases in parallel. In each deletion tree it labels a retained column by specifying the root state and every edge where the state changes. Such cuts must isolate unions of states. There are at most 31 nonempty unions missing taxon 0. Intersect these with the edges present in the tree and select cuts that distinguish previously indistinguishable states. Two rooted clusters are nested or disjoint, so a new cut separates at most one undistinguished class. All states can be distinguished in any display, since contracting the connected regions gives a tree on states. Once the classes are singletons there are exactly $r-1$ selected cuts for $r$ states. Each component after cutting has exactly one state, giving the edge labels. This assignment works unchanged in every tree containing the selected cuts.

The separate `check_certificate` routine decodes the output and checks the graph and labels for every omission, with case sets stored in integer masks. It checks the matrix, both children at every active internal vertex, a single incoming edge at every active nonroot vertex and all descendant leaf sets. Child IDs decrease strictly. For each retained column it checks that the specified change edges occur in all indicated trees. Removing the smaller descendant assignments from each changed subtree must give precisely the observed leaf set for its assigned state. The remaining leaves must be the state of taxon zero. The $r-1$ changes therefore give $r$ connected regions with distinct states. This verifies all **151,031,810** retained column assignments.

### Single-entry changes

Every successful change to column $d$ must work on its unique deletion tree. On this tree choose an edge defective in $d$. Such an edge exists by incompatibility. To repair it by changing one entry, the original observation must be the only copy of a crossing state on its side. Test every such leaf with all five different symbols from the six-state alphabet, including unused symbols. The state-separating cut calculation on this fixed tree is exact. For $h=1,2,3$ all changes are also tested directly against all edges, including the ones excluded by this filter.

The output has **61,474 successful replacements at 30,726 positions**. They cover every column and every row. Removing a changed row from its repaired display proves compatibility on the original data minus that row.

## Reading the certificate

The last line is the interval requested by the contract. The first line is a JSON object with the counts and the entire certificate. To recover the arrays, call `decode(json.loads(first_line)['certificate'])` from the supplied program. The string is Base64 of an XZ stream containing JSON. Each of the four arrays uses an integer difference code along its outer index. At the same nested index path add the most recent previously decoded integer, initially zero. Missing paths leave the previous integer unchanged. The sizes $n,k$ are ordinary integers.

All indices are zero-based except state labels, which start at one. Runs are flat lists of successive half-open interval endpoints. For example `[1,3,7,8]` denotes $\{1,2,7\}$.

* `matrix[j][s-1]` gives the runs of taxa carrying state $s$ in column $j$. Together these specify every matrix entry.
* `forks[t]` lists the alternatives for vertex $n+t$. Each entry gives the left child, right child and the runs of omissions using this pair. In tree $d$, take the entries covering $d$. Leaves are $0,\ldots,n-1$. The last vertex is the root inserted on the edge at taxon 0.
* `labels[j]` lists pairs of omission runs and change lists. In tree $d$ use the unique list covering $d$ for each $j\ne d$. The root carries the state of taxon 0. Each listed vertex gets its specified state. Every other vertex inherits its parent's state. This is a lossless encoding of the full labels.
* `repairs[j]` lists every successful pair of taxon and replacement state in column $j$.

Prepared by 0thomas with OpenAI Codex (gpt-6) for independent review.
