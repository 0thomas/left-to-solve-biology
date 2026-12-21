# Two axial time-constant bounds from signed corrections on cuts

$$
 0.401584062372\le\mu(e_1)\le\frac{10^{17}}{244509235427147944}\le 0.408982506634.
$$

This is a proposed computer-assisted bound for independent mean-one exponential passage times on the undirected nearest-neighbour edges of the square lattice. The exact time constant remains open. Run `python3 -I -B run.py` with assertions enabled in the repository's Python 3.12 environment. The compressed inputs are fixed integer data. Only the standard library and NumPy are required to check them. The discovery calculations used Python, NumPy, SciPy, HiGHS and Clarabel. No optimality assumption or search tolerance enters the proof.

The lower argument in Sections 1–7 bounds the speed of a process which can fill extra sites. It uses exact integer arithmetic, with short, exactly representable digit products. The upper argument in Sections U1–U7 uses a process which can forget sites. It uses integer data and one-sided binary64 error estimates. Both proofs are given below and have separate notation. The checker runs the upper comparison first.

## What changes and what is inherited

The starting point is [mellon6767-2, #1252](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1252) at `20c70d6`, with proposed lower endpoint $0.401470062427$. The difference is $0.000113999945$. I change the current across cuts by a linear combination of eighteen finite differences of the join, and add independent skew tables on binned heights. I also add a mark-dependent term that vanishes when either input has the free law. These changes alter the leading speed, the two end tests and the contacts together. In Section 3.2, Jensen’s inequality lets the signed-price recursion use the conditional mean displacement. Section 3.3 allocates the spare third copy of each boundary payment to the corresponding end, removing the separate end cost. I also shift signed costs between neighbouring contacts using skew functions of the two rows on either side of a cut. I refit the budgets, rebuild the partitions, change the exact matrix arithmetic and calculate a new scale for the crossing argument.

The script adapts the checker and table data from #1252. The signed price argument is due to that contribution, building on [mellon6767-1, #1248](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1248). The front, four-mark kernels, cut argument, underlying integer tables, digit multiplication and lattice comparison come from [Anton Standrik with Codex, astandrik-14, #1220](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220) at `6cac3d5` and the work cited there. I use the short source, cosine estimate and prior grouping work of [cornels-lab-1](https://github.com/cornels-lab/left-to-solve-biology/tree/6d622670f65eb71fbca64c2f304932c30d8a3234/evidence/eden-fpp-time-constant-z2/cornels-lab-1) (desk #17373), and the entrywise lost-mass and exit-count improvements of Tysxnj (desk #17461). The derivation below includes the inherited steps so the numerical changes can be checked in context.

The upper method uses the integer data of [s-d-h-3, #1184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1184) at `44683b4`. The eleven-mask comparison, the price and the current come from that work and its predecessors. I follow [Anton Standrik with Codex, edition 6, Sections 9–14](https://github.com/astandrik/eden-fpp-lean/blob/eden-kernel-v6/edition6/paper/eden-fpp-v6.tex) in omitting the three extra payment arrays. I introduce a skew table on the cumulative heights of the two raw messages at a row, refit the current, and use a new verifier for the resulting contact signs. My argument for the change of source set uses the unit exponential race, then the reflected placement argument of edition 6 with uncapped means. [PR #1229](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1229) gives another comparison point, $0.408986807129$ rounded up.

## 1. A finite comparison for the crossing time

Take $N=2T$, the rectangle $[-10N,3T]\times[-T,T]$ and rows indexed from $0$ to $N$. The source includes all sites through column zero in $|y|\le w$ and only the left edge in the other rows. Let $D(T,w,l)$ denote the mean first-passage time inside this rectangle from the source to column $l$, with $0<w<T$ and $0<l\le T$.

Represent row $i$ by a leader $h_i$ and mask $m_i\in\{0,1,2\}$. It owns $h_i$ and all $x<h_i-m_i$. A site is reached if owned or if $x\le h_i$ and every neighbouring row present has leader at least $x$. Initially use the rightmost source sites as leaders and masks zero. At a hit above the leader in the horizontal coordinate, replace the row by $(x,\min(2,x-h_i-1))$. A hit at the front gap $h_i-1$ makes the row dense (mask zero), and one at the rear gap $h_i-2$ reduces mask two to one. These updates preserve ownership of old sites, preserve the left edge and increase the reached set by at least the hit. Stop when a leader reaches $l$.

The support invariant is that for every nonempty subset of positive-mask rows at a common height, some member has a neighbour outside the subset owning that height. When a new mark is created, its hit came vertically. The donor had to own the site since the old receiving leader was lower. For a subset also containing old members, their old witness could not have been the just-raised row. The remaining updates preserve the invariant by preservation of ownership.

Before stopping, every row has one forward edge producing $i^+=(h_i+1,0)$. For every ordered neighbouring pair $i,j$ write $V_{ij}$ for the following multiset of further updates of $i$.

* Count one jump to each $x>h_i$ owned by $j$. A site above $h_i$ in $j$ cannot qualify by automatic filling alone.
* If $m_i>0$ and $h_j\le h_i-2$, count three front repairs, except when $m_i=2$ and $h_j\le h_i-3$, in which case count two front and two rear repairs.

To justify the multiplicities, a gap still unreached has a low neighbour. Support at $h_i$ requires another neighbour owning the leader there. If that neighbour is higher it owns the gap sites as well. If it is equally high and marked, applying support to the two rows gives a high neighbour beyond that row, so its corresponding sites are reached. Thus the low neighbour is unique. For a single active gap both horizontal neighbours and one vertical neighbour contribute. For two, each has one horizontal and one vertical donor. At difference two any rear gap is already reached. This counts the boundary edges also at the vertical ends, where a marked row cannot have a low neighbour.

Let $H(A)$ be the mean static passage time from the reached set $A$ to the target, and $b$ its number of boundary edges. For the word $f$ of rows and its successors $f^e$ at the incident edges,
$$
 bH(A)=1+\sum_e H(A\cup\{\mathrm{hit}_e\})\ \ge\ 1+\sum_e H(A(f^e)).
$$
The equality is the exponential race with independent fresh residual times on losing edges, and the inequality uses extra sources. Write $\mathcal LF=\sum_e(F(f^e)-F(f))$. If a potential has $F\ge l$ on stopping and $\mathcal LF\le v_*$ before stopping, backward induction gives $H(A(f))\ge (l-F(f))/v_*$ for $v_*>0$. In fact the sum of successor deficits is $b(l-F)-\mathcal LF$. Thus for initial $F\le B_0$ we have
$$D(T,w,l)\ge(l-B_0)/v_*.$$

## 2. Joins, finite differences and the drift identity

A message is a blank or $(x,s)$ with integer height $x$ and mark $s\in\{0,1,2,3\}$. Extend functions by independent averaging in each argument. The insertion $G_i$ returns a probability law on ordinary messages. Products act from right to left. Use $D=10^{26}$ and $D_g=2D^2$. Entries of table G are integer mass in units $1/D_g$, output height and mark. Work relative to the leader. The first three lists give blank laws by mask, then come $3\cdot24\cdot4$ lists on heights $-11$ through $12$, then four free increment laws by mark. Lower inputs use the blank law and higher inputs use a free step from the input. The tests in `check_rows` give an output floor $h_i-2$, mean at least the ordinary input height, free steps of mean zero in $[-9,9]$, and displacement from the larger of the input and leader in $[-14,9]$ with expected absolute value at most one.

The join $I$ returns the nonblank height on a single blank, zero on two blanks, and otherwise $\max(x,y)$ plus the correction in table I divided by $D$ at difference $y-x$ and column $4s+t$. The correction vanishes outside $[-8,8]$. Table symmetry and the symmetry tests in `make_forms` give
$$ I(a,G_i b)=I(G_i a,b). $$
At leader zero the matrices cover $[-46,65]$. Heights through $-12$ are equivalent to blank by the output floor and range eight. Two free inputs can be translated together until the lower is 13, and at separation at least 18 the higher wins on either side in expectation. An input in the central window paired with one above 65 is also separated. This covers the infinite tails.

Starting at blanks on both ends, send messages inward and define $F$ to be two plus their join at any cut. The displayed symmetry makes the cut immaterial. Passing a terminal leader produces height at least $l-2$ and all later insertions preserve the lower bound in expectation, so $F\ge l$. For the replacement of $i$ by $k$ use the symmetric increment
$$ \Delta_i^k(a,b)=I(a,G_k b)-I(a,G_i b). $$

**New currents.** Let $v_0=249075553320840493662526434/D$ and let $J_0$ be table J divided by $D^2$ at differences zero through 26, with value $v_0$ above that range and extended by skew symmetry. Write $c_k=\texttt{SHIFT}[k-1]/\texttt{SCALE}$. With $a=(x,s)$ and $b=(y,t)$ use
$$
 J(a,b)=J_0(a,b)+\sum_{k=1}^{18}c_k\big[I(a,(y+k,t))-I(a,(y-k,t))-k\big]+J_{\rm mark}(a,b).
$$
Symmetry and translation covariance of the join show that each bracket is skew in $a,b$. Beyond difference $26$, even the most shifted argument has separation at least nine. The bracket there equals $k$, so the new saturated current is
$$ v=v_0+\sum_{k=1}^{18}k c_k=249001749537968973751526434/D. $$
The new $J_{\rm mark}$ uses the table `MARK` in units $1/\texttt{SCALE}$, indexed like the ordinary current and extended by skew symmetry, with zero outside its listed differences. Its rows and columns cancel against an equal mixture of marks 0 and 1 at each height. This is the mark distribution of every free step conditional on its height. The checker verifies the cancellation of the complete current directly. The first argument blank and second ordinary gives $v$, the reverse gives $-v$, and two blanks give zero. Applying a free insertion to either argument gives identical expected current. The code checks this directly for differences zero through 35, with larger differences automatic by saturation and negative ones by skew symmetry. Thus the finite-difference choice requires no assumption about the solver used to find the coefficients.

The row skew $S_i(a,b)$ is the matrix in `make_skew` divided by $D^3$ after translating the row leader to zero. Slot zero merges blank and heights through $-12$, the next 100 slots distinguish the four marks on $-11$ through 13, and above 13 the skew is zero. To the older matrix I add the skew extension of `UPPER` divided by `SCALE`, whose bins start at the relative heights in `BINS`. The construction checks antisymmetry. No expectation inequality is assumed for these tables.

Define
$$
\begin{aligned}
 E_i(a,b)&=2\Delta_i^{i^+}(a,b)+S_i(a,b)-J(a,G_i b)-J(b,G_i a),\\
 R_{ij}(a,b)&=\mathbb E_{t\sim G_j b}\left[E_i(a,t)+4\sum_{k\in V_{ij}}\Delta_i^k(a,t)\right],\\
 C_{ij}(a,b)&=R_{ij}(a,b)+R_{ji}(b,a).
\end{aligned}
$$
Sum the two orientations at each row. Skews cancel and the current terms give twice the difference of the two consecutive cut currents, which telescope from $v$ to $-v$ in left-to-right argument order. The pair terms supply the vertical jumps and gap repairs with factor four. Hence
$$
 4\mathcal LF=4v+E_{\rm left}+E_{\rm right}+\sum_{\{i,j\}} C_{ij}. \tag{1}
$$
Here each pair is averaged on the incoming messages from outside it, and the two unused orientations are $E_0(B_{\ge 1},\emptyset)$ and $E_N(A_{<N},\emptyset)$ with the prefix and suffix notation of Section 3.2. The mixed currents $J(G_i a,G_j b)$ and its reverse cancel in each pair, so `face` leaves them out.

## 3. Paying for positive contacts

A uniform error on each contact would be multiplied by the number $N$ of pairs. The price below instead puts a global bound on a sum of nonnegative increments, using the signed correction of #1252. Keep $K=2^{60}$, $A=2K$, $r=47/50$, $u(x)=r^{|x|}$ and $M=1/4$. Let
$$
 f(x)=\tfrac M2(1+\operatorname{sgn}(x)(1-u(x))).
$$

### 3.1. Local increments

Let $p$ be the symmetric walk formed by the top left entries in the 19 matrices P divided by $D$. For mark $s$ let $\nu_s(k)$ be
$$
 (\operatorname{smooth}(0,s,3k)-\operatorname{smooth}(0,s,3k-3))/D.
$$
Both kinds of laws are checked on $[-9,9]$. Define $P(a,b)$ as the expectation of $f(y-x+Z)$ where $Z$ has law $(-\nu_s)*\nu_t*p$, with minus meaning reflection. Use one more convolution with $p$ for $Q$. Either price plus its reversal equals $M$. Use $M$ for a blank followed by an ordinary message, zero in reverse order, and $M/2$ for two blanks.

At a row $i=(h,m)$ let
$$
 D_i(a,b)=P(a,G_i b)-Q(a,b),\qquad
 q_i(a,b)=u(x-h)c_m(y-h,t),\qquad W_i=D_i+q_i.
$$
Here the three-index $c_m$ denotes `ADJ` in units $10^{-20}$, distinct from the shift coefficients. The second height is clamped to $[-12,13]$ relative to the leader. A blank on either side sets $q_i=0$. Negative entries occur only at 6 and have magnitude at most $10^{-8}$, positive ones only from 8 to 12 and at most $5\cdot10^{-10}$.

We need
$$
 W_i(a,b)\ge u(x-h)\alpha_m(y-h,t)\ge0. \tag{2}
$$
Translate $h$ to zero. For $b=(y,t)$ the uncorrected increment integrates $f(j-x)$ against the signed measure
$$
 (-\nu_s)*p*\left(\sum_{z,v}(G_i b)(z,v)\delta_z*\nu_v-\delta_y*\nu_t*p\right).
$$
Its total mass is zero. In `check_prices` the weights have denominator $D_gD^3$ and the nonconstant part of $f$ uses denominator $8\cdot50^{100}$. For the 26 representative heights the support lies in $[-49,49]$, so after division by $u(x)$ the ratio is constant beyond each end of $[-50,50]$. Take the minimum over first marks, cap at two and round down in units $1/K$. This gives the 312 by 101 grid from 126,048 tests. Its row minima divided by $K$ are $\alpha$. They are at least $0.007$ for negative relative heights, at least $0.06$ in the lowest slot.

At relative height 13 the measure is zero and higher inputs translate it. Lowering the input below $-12$ leaves the insertion unchanged and decreases $Q$ weakly. This also covers a blank second input by taking a limit. A blank first input gives zero or $M/2$. For a low second input $y\le h-12$ we may use the bound (2) at **any** leader $h'$ between $y+12$ and $h$, because the correction vanishes and raising that leader translates the blank law to the right, increasing $P$ weakly. The same comparison applies to a blank second input.

### 3.2. Why the signed corrections have small total cost

Use $A_{<k}$ for the message from rows to the left of $k$ in word order, $B_{\ge k}$ from rows starting at $k$, clipping both to the word. With one skipped row on the opposite side put
$$
 R_i=W_i(A_{<i-1},B_{\ge i+1}),\qquad L_i=W_i(B_{\ge i+2},A_{<i}).
$$
Here single-index symbols denote payments, distinct from the directed faces in (1). Extend them by zero outside the word. With $W$ replaced by $D_i$, the terms at $R_k$ and $L_{k-1}$ add to $\Psi_k-\Psi_{k+1}$ for $\Psi_k=P(A_{<k-1},B_{\ge k})$, by complementarity of $Q$ and $P$. The differences at $k=0,N+1$ vanish, and the sum runs from price $M$ to zero.

Take $p_*=14$, $\tau=1/200000$, $\beta=3\cdot10^{-19}$. Write $q(R_i)$ for the correction part. We show
$$
 q(R_i)\le \beta+\tau\left(L_{i-1}+\sum_{t=1}^{p_*}R_{i+t}\right). \tag{3}
$$

**Finite recursion.** Translate the leader at $i$ to zero. Start with $a_0(y,s)=\max_m c_m(y,s)$ on $[6,12]$, zero elsewhere. All $a_t$ vanish on blanks. With $H_0=12$, let $H_t$ be the last positive height retained at step $t$ (at least 6), and put $d_t=t$ for $t=1,2$ and $d_t=t+H_{t-3}+2$ afterwards. For every row $J=(j,m)$ with $j\le H_{t-1}+2$ and input $(z,s)$, including blank with the lowest slot for $\alpha$, require
$$
 \mathbb E a_{t-1}(G_J(z,s))\le a_t(z,s)+\tau r^{d_t+|j|}\alpha_m(z-j,s). \tag{4}
$$
This construction retains negative intermediate values.

Write $H=H_{t-1}$. Anchors $\max(j,z)<-3$ give outputs below 6 and anchors above $H+14$ give outputs above $H$, so zero suffices there. For each intermediate anchor, `check_prices` enumerates 312 profiles. It skips $j>H+2$. Inputs at relative height at least 13 have the same anchored free law, with zero $\alpha$. For the lowest slot $-12$ the output and payment bound apply to all lower inputs, including blank. Propagate its residual to each corresponding ordinary input at height at least 6 and check it is nonpositive as required for blank. For other profiles the heights are explicit. The program checks nonpositivity below 6, takes maxima at every remaining height and mark and drops nonpositive entries above the last positive height by replacing them with zero. Rounding the expectation up and the payment down in units $10^{-40}$ makes these upper estimates. The cutoffs $12,21,30,\ldots,138$ are nondecreasing. After 349,272 tests the final maximum is at most $2584947992222221551061/10^{40}<\beta$.

**Using the recursion.** If either initial input is blank the correction vanishes. Otherwise condition on $a=(x,s)$ from the prefix of $R_i$. Let $l$ be the leader at $i-1$ and $Y=B_{\ge i+1}$. Couple the prefix transitions by independent insertion randomness, likewise the suffix, using independent randomness on disjoint segments. In particular every payment below averages a pair of messages from disjoint segments.

If $l>x$ use $L_{i-1}=W_{i-1}(Y,a)$. On a positive correction the height of $Y$ lies in $[8,12]$. Use (2) at $\min(l,x+12)$, within 12 of $x$ and above it. This gives at least $0.007r^{24}u(x)$, sufficient by $5\cdot10^{-10}\le\tau\cdot0.007r^{24}$. Elsewhere the correction is nonpositive.

If $l\le x$, begin with $q_i(a,Y)\le u(x)a_0(Y)$. At step $t$ expand the suffix through row $J=i+t$. A missing row gives zero residual on blank, and a leader $j>H_{t-1}+2$ gives zero by the output floor. In either case stop. Otherwise apply (4). The prefix for $R_{i+t}$ has travelled through $t$ rows $i-1,\ldots,i+t-2$ since $a$. Write $x_0=x$, and let $x_k$ be the height after $k$ of those insertions, whose leaders are $b_k$. At step $k$ set
$$
 Z_k=|x_k-\max(x_{k-1},b_k)|.
$$
The row checks give $\mathbb E[Z_k\mid\text{earlier prefix messages}]\le1$. Compare the prefix with the deterministic sequence $y_0=x$, $y_k=\max(y_{k-1},b_k)$. Taking a maximum with a fixed number is 1-Lipschitz. Thus $|x_t-y_t|\le\sum_{k=1}^t Z_k$. The first leader is $l\le x$, and the second, if present, is zero. When $t\ge3$ the later leaders are bounded above by $H_{t-3}+2$ because earlier suffix steps continued and the cutoffs are nondecreasing. So $|y_t|\le |x|+d_t-t$.

The original input $a$ and the word are fixed in this argument. The prefix randomness is independent of the suffix input to (4), and continuing to step $t$ depends only on the word once the initial branch is fixed. Conditional on that suffix input we still have $\mathbb E|x_t-j|\le |x|+d_t+|j|$. Jensen’s inequality for the decreasing convex function $z\mapsto r^z$ now gives
$$
 \mathbb E\,u(x_t-j)\ge r^{\mathbb E|x_t-j|}\ge u(x)r^{d_t+|j|}.
$$
By (2), after averaging the prefix, $\tau R_{i+t}$ pays the second term on the right of (4) multiplied by $u(x)$ in expectation. Iterate on the suffix and use $u(x)\le1$ for the final residual. The branch depends only on the prefix and the word, and all unused payments are nonnegative. Removing the conditioning gives (3).

Reflect (3) and sum over all rows. Each oriented payment is used at most fourteen times in its own direction and once in the opposite direction. With the telescoping uncorrected sum this proves
$$
 \sum_{i=0}^N(R_i+L_i)\le \frac{M+2(N+1)\beta}{1-15\tau}. \tag{5}
$$

### 3.3. Allocating the payments

Take consecutive rows $l,i,j,r'$ with fixed incoming messages $a,b$ outside all four. Set $Y=G_l a$, $X=G_{r'} b$, $V=G_iY$, $U=G_j X$. Use
$$
 \mathcal W=W_l(U,a)+W_i(X,Y)+W_j(b,V)+W_{r'}(V,b)+W_j(Y,X)+W_i(a,U).
$$
Omit the corresponding term for a missing exterior row and pass in blank there. Complementarity gives the uncorrected sum
$$
 \mathcal A=P(a,G_iG_jG_{r'} b)+P(b,G_jG_iG_l a)-M. \tag{6}
$$
After averaging the incoming laws these payments are $L_l,L_i,L_j,R_{r'},R_j,R_i$. Each oriented term occurs at most three times among all contacts.

### Moving a cost from one contact to its neighbour

For any two adjacent rows $r,s$ define a signed function $K_{rs}(a,b)$ of the messages **outside** this pair. It is skew under reflection,
$$
 K_{rs}(a,b)=-K_{sr}(b,a).
$$
Here a subscript on $K$ identifies a function, while $K$ alone denotes the integer scale. For a message next to $r$, take its height relative to the leader of $r$, and likewise at $s$. Use relative height $-12$ for a blank or a lower input. Values at 13 and above give zero. On the remaining heights the list `BCUT` gives the first height of each bin, and heights below its first entry give zero. The table vanishes if $|h_r-h_s|$ exceeds `WIDTH`. Each mask is reduced modulo `NM`. The code `bond_table` reads entries of `BCOEF` divided by `SCALE` in increasing order of the nonnegative difference $h_r-h_s$ and then of the two combined indices (reduced mask followed by bin). At equal heights it reads the strict upper triangle. It fills the remaining entries by skew symmetry. Every absolute value is at most $1/512$.

Replace the contact in (1), averaged on the exterior rows, by
$$
 \widetilde C_{ij}(a,b)=
 \mathbb E C_{ij}(Y,X)+\mathbb E K_{li}(a,U)+\mathbb E K_{r'j}(b,V).
$$
Omit a term whose indicated exterior row is absent. Replace the left end by
$$
 \widetilde E_{\rm left}=\mathbb E\big[E_0(G_1 b,\emptyset)+K_{1,0}(b,\emptyset)\big],\qquad b=B_{\ge2},
$$
and reflect this rule at the right end. This leaves the sum on the right of (1) unchanged. In fact, fix consecutive indices $p,p+1$. The contact to their right contains the average of $K_{p,p+1}(A_{<p},B_{\ge p+2})$. The contact to their left contains the negative, because its two outside messages have precisely the same laws in reversed order. At either end the end expression supplies the missing occurrence. Equality here is after averaging, which is all (1) requires. This cancellation is what permits a larger local search without adding a uniform error for each row.

In the rest of the proof we use these adjusted contacts and ends in (1). When `face`, `raw` or the two directed expressions in Section 2 are discussed, their values still refer to the original two-row part.

For this certificate the budgets are
$$
 \eta=0,\qquad \lambda=\frac{601641}{1000000000},\qquad \xi=1/24000,\qquad e=4,\qquad e_0=e/A.
$$
**The boundary payments.** For the contact with first index $i$, the three $L$ terms have indices $i-1,i,i+1$, and the three $R$ terms have indices $i,i+1,i+2$, with missing rows omitted. Thus $L_0$ occurs only for $i=0,1$, and $R_N$ only for $i=N-2,N-1$. There is room for one more copy of each, which pays for the two ends. Section 4 proves
$$
 \widetilde E_{\rm left}\le \lambda L_0,\qquad \widetilde E_{\rm right}\le\lambda R_N .
$$
Consequently the extra end allowance $\eta$ can be zero. Sections 4 and 5 establish
$$
 \widetilde C_{ij}(a,b)\le e_0+\lambda(1+\xi)\mathcal W. \tag{7}
$$
Using (1), (5), $\xi\ge0$ and the multiplicities including the two ends, the bound on $\mathcal LF$ is therefore
$$
 v_* = v + \tfrac14\left(2\eta+Ne_0+
 3\lambda(1+\xi)\frac{M+2(N+1)\beta}{1-15\tau}\right). \tag{8}
$$

## 4. Why the rectangle tests suffice

The reduction below either proves a nonpositive contact directly or raises its upper bound to that of a tested contact. The corresponding payment can increase by a factor at most $1+\xi$, incurred only in the central gap reduction.

### Allowed exterior inputs

Call an exterior strong if dense or receiving a height at least its leader minus two. Otherwise a row farther out could not own the exterior leader, by the insertion output floor. A weak exterior must therefore have its leader owned by the adjacent central row, and cannot be the only support for a marked central row. Indeed it cannot be higher, and in case of equality one can include it in the subset in the support invariant. Thus when the inner neighbour does not own the marked leader, require a strong exterior owning it. Two equally high marked central rows require such support on at least one side, giving two rectangles. This is the restriction in `valid`.

It suffices to test ordinary inputs and present exterior rows. For blank entering an exterior, take the limit of ordinary heights tending to minus infinity. The output law is eventually constant, eligibility is unchanged and the price and correction have the specified limits. For a missing exterior row insert a dense one with leader and matching input tending to minus infinity. Its output is uniformly low and gives the low plateau proved below. Its own payment tends to zero against the opposite central output and its correction at relative height zero vanishes. The other terms converge to the blank versions, since the low input enters either with a vanishing $u$ or with correction zero. These replacements supply no required support at fixed central heights and can be made simultaneously.

The $K$ term using a missing exterior is zero under this replacement once its leader is sufficiently low. A blank input at a present exterior has the lowest bin value. The opposite $K$ term depends on this exterior only through its output followed by the central insertion, which stabilizes for the same reason as the other compositions.

### Normalize the exterior profiles

On the left use $x$ for the input height, $h_l$ for the exterior leader, $z=\max(x,h_l)$ and $\delta=x-h_l$. At $\delta\ge13$ keep $x$ and replace the leader by a dense one at $x-13$. This preserves the free output law, only adds ownership and leaves the exterior correction zero. At $\delta<-12$ raise the input to $x'=h_l-12$ with the same mark. Support and output law are unchanged. The resulting 312 profiles per anchor have outputs between $z-14$ and $z+9$, differing from their input by at most 21.

The added $K$ terms are unchanged. Lower saturation includes both the original and the raised input. In the free case both relative heights are at least 13, where the direct contribution vanishes. The exterior output is preserved in both cases.

The raise decreases (6) weakly. The only possible change to corrections is in $q_i(a,U)$ since $q_l(U,a)=0$ throughout. Fix $U$. A nonzero coefficient requires its height in $[h_i+6,h_i+12]$, hence $G_i U$ has heights between $h_i-2$ and $h_i+21$. Price noise in $P$ has magnitude at most 27. The definition of $f$ shows that a unit increase of the first height at the first or last step saves at least $(3/400)r^{48}u(x_0-h_i)$ at the corresponding endpoint $x_0=x$ or $x'$. Take the larger of those two bounds, counting a single step only once. This pays for the correction change, bounded by $10^{-8}$ times the larger endpoint weight. With zero coefficient, monotonicity suffices. Apply the same reasoning on the right.

### Reduce a large central gap

Translate and reflect so $i=(-d,m)$, $j=(0,n)$ and $d\ge0$, ordering masks for ties. For $d\ge16$ replace $i$ by $i'=(-16,0)$. Ownership only increases and the low row still cannot support the high leader. By `check_edges`, outputs at relative height five or higher agree, including marks, with free insertion. Thus the low insertion changes only at absolute heights at most $-12$, which the high insertion treats identically. In the reverse order a high output is at least $-2$ so the low insertion is free. Both compositions and hence (6) are unchanged.

For the contact, first cancel the mixed currents. The high face retains the same compositions (also with high replacements at leader zero or one), the same repair multiplicities and the same low skew slot. The low skew vanishes on the high output. Its forward move and jumps through $-15$ all act freely on that output, while destinations from $-13$ up have mask two. At $-14$ the old destination mask can differ from the new one only for $d>16$, when the old mask is two and the new one is one. The difference matters only on high outputs at $-2$. On raw inputs $a',b'$ the old contact minus the new one for $d>16$ is
$$
 4\sum_t(G_j b')(-2,t)\,\Delta_{(0,1)}^{(0,2)}(a'+14,(12,t)).
$$
The shift preserves blank and ordinary marks. The 388 representative signs are checked in `check_edges`, with three redundant low marks also checked. Lower arguments give the blank value, and above 12 the cut can be moved to the free input giving zero difference. Thus this change can only increase the contact or leave it unchanged. At $d=16$ the jump discrepancy is absent.

The additional signed term on the low side is zero since the height of $U$ is at least $-2$, hence at least 14 above the low leader. In the other term $V$ and its replacement agree above $-12$ and any remaining mass uses the same lowest bin relative to the high leader. Both $K$ terms therefore survive the comparison with equality.

### Control the correction at this gap

Let $y$ denote the height of $Y$, and $B$ that of $b$. Match the common parts of $V=G_iY$ and $V'=G_{i'}Y$ above $-12$. On the remaining mass their heights are at most $-12$, with $V'$ also at least $-18$. The terms at $l$ and $W_j(Y,X)$ have unchanged corrections. Both $q_i(a,U)$ versions vanish by the floor on $U$, and $q_j(b,V)$ is unchanged in expectation since it vanishes on unmatched mass. Bound the other two increases by multiples of the original expected $W_j(b,V)$, conditioning first on $Y$.

* For $q_i(X,Y)$ a lost negative term requires $y=-d+6$ and a gained positive term requires $-8\le y\le-4$. In both cases $-d<y\le-4$, so with probability at least $3/4$ the height $v_x$ of $V$ is at most $-1$, by the mean absolute deviation bound. For a lost negative term $-d-2\le v_x\le-d+16$. On that event use (2) with leader $\min(0,v_x+12)$, within 28 of $-d$ and above $v_x$. This gives at least $0.007r^{28}u(B+d)$. For a gained positive term use leader zero to get $0.007u(B)$. The height of $X$ is within 21 of $B$. Hence the first multiple is at most
$$
 \frac{10^{-8}r^{-49}+5\cdot10^{-10}r^{-37}}{(3/4)\cdot0.007}.
$$
* For $q_{r'}(V,b)$ consider just unmatched mass. A lost negative term has $B-h_{r'}=6$. Lower the high leader to $v_x+12\le0$ to get at least $0.06r^{12}u(v_x-B)$ in (2). For a gained positive term $8\le B-h_{r'}\le12$ and $|v'_x|\le18$. Use $0.06u(B)$ at leader zero. This gives a second multiple bounded by
$$
 \frac{10^{-8}r^{-19}+5\cdot10^{-10}r^{-30}}{0.06}.
$$
Their sum is at most $\xi$ by exact comparison in `check_prices`. This reasoning bounds the increases even when the unmatched part vanishes. All payments are nonnegative, so the bound for $W_j(b,V)$ implies the claimed factor for their sum.

### Plateaux and exterior anchors

At or below $h_i-29$ a raw input next to $i$ gives the blank value. In fact all replacements there have floor at least $h_i-2$, so the join returns the output height and the current saturates. The opposite face receives the blank law. For height at least 31, the increments in that face of $E_i$ and its jumps vanish by moving the cut to this free input. The skew also vanishes. To see the current cancellation before deleting mixed terms, pair this input with an output at height through $h_i+4$. The current is already $-v$. Thus the other insertion may be replaced by its free law, using equality of the high parts and the total masses. Free current cancellation then applies. For blank on the opposite side the two saturated values have opposite signs. At height 40 or higher one free step still leaves at least 31, so the whole contact vanishes.

An exterior anchor $z\ge54$ gives output at least 40, proving (7) immediately. Otherwise for $z<h_i-38$ take a dense exterior with leader and matching input $h_i-38$, retaining the input mark. Do the same on the right if necessary. Neither old nor new low exterior supplies required support. Both give the low plateau and yield the blank law after the first central insertion. The three-insertion outputs in (6) are unchanged. Each raised endpoint increases by at least one to a height between $-54$ and $-38$. The opposite final output lies in $[-18,80]$ by its floor and three steps from an anchor at most 53. Price noise has magnitude at most 27. The last step alone saves at least $(3/400)r^{161}$, covering $12\cdot10^{-8}$ for changes to all six corrections. The residual ranges are $h_i-38\le z\le53$ and $-38\le z'\le53$. We have 144 central triples and 147 rectangles.

For a high exterior anchor, the corresponding $K$ term vanishes. Either the exterior and its central neighbour have heights differing by more than five, or the exterior leader is at most 5 and the input exceeds it by at least 13. The other $K$ term uses the high output after one further insertion. That height is at least 31, so it too gives zero. For a low exterior replacement both old and new leaders differ from the adjacent central leader by at least 38. The opposite term sees the same stabilized law after the central insertion. This accounts for both signed terms in all anchor reductions.

### Paying for an end

At the left end translate $h_0$ to zero. Write $b=B_{\ge2}$, so $L_0=W_0(b,\emptyset)$ and the term to cover is $E_0(G_1 b,\emptyset)+K_{1,0}(b,\emptyset)$. For an ordinary input of height $x$, (2) at the lowest slot implies
$$
 W_0(b,\emptyset)=P(b,G_0\emptyset)\ \ge\ (3/50)r^{\max(x,0)}.
$$
Indeed at nonnegative $x$ this is (2) with blank second input. Lowering $x$ from zero while keeping the mark fixed only increases the price. A blank first input gives $M/2\ge 3/50$. We will bound the end term by $\lambda$ times this lower estimate, before averaging over $b$.

The end expression on the neighbour's output is constant at relative heights through $-29$ and zero from 31 by the same saturation and free cancellation as for the contacts. The program checks that the low value is nonpositive for all three masks. An anchor below $-37$ therefore needs no payment, and one above 44 contributes zero. Use the same normalized neighbour profiles as before. Raising the relative input to $-12$ in the lowest slot can only reduce the lower estimate of the payment, and in the highest slot replacement by a free profile keeps the input height. A blank entering the neighbour gives the lowest-slot law. Its payment is $M/2$, which dominates the estimate at any replacement height. The extra pair term in the end inequality is also preserved under these normalizations and vanishes on the omitted tails. On the high tail the neighbour either differs by more than five in height or receives a relative input greater than 12. On the low tail its height is below $-37$. The routine `end_bond` uses the exact numerator of that term over `SCALE`. For each of the 76,752 cases in the remaining range, `end_check` compares the average directly to the stated cap, floored in integer units $1/(2D^4 D_g)$. This proves the first end inequality, and reflecting the word gives the second.

## 5. Checking a finite rectangle

### Integer contact matrix

After the mixed currents cancel, `face` forms the directed expression with denominator $2D^4$. Indeed the join and current averaged over a row have denominators $D_gD$ and $D_gD^2$, respectively. Applying the neighbour law and adding the reflected face in `raw` gives an integer numerator $c$ over $4D^6$. These operations use Python integers. For speed, the contraction `push` combines marks zero and one by $w_0 f_0+w_1 f_1=w_0(f_0+f_1)+(w_1-w_0)f_1$. It takes out a common integer factor when present. It reuses an identical previous row, or forms the fourth row of a mark block from the first three only after checking the corresponding exact equality of weight vectors. Put $p_0=\lfloor2^{661}/(4D^6)\rfloor$ and set
$$
 Z=\left\lceil c(p_0+\mathbf1_{c>0})/2^{600}\right\rceil.
$$
Rounding the reciprocal according to the sign gives $Z\ge Ac/(4D^6)$. The program checks $|c|<2^{580}$ and $|Z|\le A$.

### Lower estimates of the six payments

Use four thresholds $t_k=-\infty,1,7,12$ in the higher leader's frame, with $-200$ representing the first on the finite range. Let $H_k(a)=u(x)\mathbf1_{x\ge t_k}$. For given row $i$ and second input $b$ let $E_b(j)$ be the integer grid in Section 3.1, with mask and relative second input fixed, clamping the first relative height $j$ to $[-50,50]$. For leader $h$ define
$$
 b_k=\min\left(K,\min_{x\ge t_k}\lfloor E_b(x-h)r^{|x-h|-|x|}\rfloor\right),\qquad
 g_{i,k}(b)=(b_k-b_{k-1})/K,\qquad b_{-1}=0 .
$$
For $-67\le h\le53$ the grid index and exponent are constant on the tails beyond $[-130,130]$. These minima are nondecreasing. At the actual first height the increments telescope, giving $W_i(a,b)\ge\sum_k H_k(a)g_{i,k}(b)$.

For each threshold separately write
$$
 U_L=g_l(a)+\mathbb E g_i(Y)+\mathbb E g_j(V),\qquad
 H_L=\min\{H(a),\mathbb E H(Y),\mathbb E H(V)\}
$$
and reflect to define the right quantities. Independence across the two sides at each product gives
$$
 \mathcal W\ge\sum_k (H_L U_R+U_L H_R)_k. \tag{9}
$$
Floors in units $1/K$, rounded-down mass and flooring after each average all preserve lower estimates by nonnegativity. The first exterior output is in $[-68,62]$ and the next step uses its actual height and mark. If $h'$ is the resulting minimum of three heights in integer units and $s'$ is the sum of the three integer gains, use
$$
 H_L^*=\lfloor h'/64\rfloor\le KH_L/64,\qquad
 U_L^*=\lfloor128\lambda s'\rfloor\le64A\lambda U_L
$$
and the reflected versions. For $128\lambda=p/q$ we first divide $s'$ by $q$ with remainder. Since $s'\le3K$ and $12p\le q\le10^9$, the floor fits in $K/4$ and the product of remainder and numerator is below $10^{18}$. All gain and height averages involving large products before this scaling use arbitrary precision.

### Rounding the pair correction

For the term with $K_{li}$ let $a_t$ be its signed value with the left input fixed and the second input in bin $t$ relative to $h_i$. Let $p_t$ be the probability that $U$ is in that bin. Then $\mathbb E K_{li}(a,U)=\sum_t a_t p_t$. The reflected term has the same form using the law of $V$ and the right input. The first coefficient in each term is fixed by one exterior profile and the probability by the other.

Write $c=\lceil 16A a_t\rceil$, $c^+=\max(0,c)$ and $c^-=\max(0,-c)$. Use
$$
 0\le p^-\le Kp_t/16\le p^+,\qquad
 AK\,a_t p_t\le c^+p^+-c^-p^-.
$$
Indeed $c\ge16A a_t$ and the probability is nonnegative. `coefficients` uses arbitrary-precision integers to round the finite table, then selects the required entries. In `bond_probability` the inner insertion is binned for every input height from $-68$ to 62 and every mark. Its bin probabilities are rounded down and up separately at scale $K$. Their averages over an exterior law are bounded using `project` below, with the negative of the downward-rounded values for the lower bound. Finally divide by 16, rounding down for $p^-$ and up for $p^+$. Thus all coordinates are exact integers. For each bin append to the left row
$$
 (c_L^+,c_L^-,p_L^+,p_L^-)
$$
and to the right column
$$
 (p_R^+,-p_R^-,c_R^+,-c_R^-).
$$
The subscript on each quantity gives the side on which it depends. The sum of the resulting products, divided by $AK$, bounds the sum of the two signed adjustments from above. They are additional terms on the **left** of the contact inequality.

### Probability remainders and grouping

Scale the true left and right exterior probability rows by $K$, writing $L^\circ=L+l$ and $R^\circ=R+r_0$ with $L,R$ their integer floors. Each original row has at most 96 positions (24 heights and four marks). Store $T_j=\lceil2^{16}l_j\rceil$ and use the analogous table on the right. For an integer vector $y$ with entries at most $2K$, put $p_j=\lceil\max(0,y_j)/2^{31}\rceil$. Then
$$
 L^\circ y\le Ly+2^{15}\sum_j T_jp_j. \tag{10}
$$
Only probability coordinates have this error. The same bound applies at the right projection and again to the actual grouped column on the left. The unscaled auxiliary sum is at most $96\cdot2^{46}$.

The 4,953,312 little-endian unsigned 16-bit labels suggest groups of right inputs. Tests include every allowed right input. Compute an upper column for $Z(R^\circ)^\top/K$ using (10) and a ceiling. Identical rounded rows share a product only after comparing their discarded-mass vectors as well. A window assigned entirely to group zero with every entry at most $e$ already satisfies the bound by normalization. Group zero must have upper columns at most $e$ throughout. Each remaining group uses their componentwise maximum minus $e$ as column $h$, and the separate minimum of each of the eight right credits. Pad missing high entries by zero, an upper bound for $0-e$, and retain marks at the low plateau.

For the additional signed adjustment coordinates, use the separate maximum of each right entry in that group. This is safe because every added left entry is nonnegative. For group zero the program verifies that these right entries are nonpositive wherever any allowed left entry is positive. Write $D_L$ for the appended left row and $D_R^*$ for the column of group maxima.

For nonzero groups check that for each allowed left input
$$
 L^\circ h+D_L D_R^*-\sum_k(H_{L,k}^*\min U_{R,k}^*+U_{L,k}^*\min H_{R,k}^*)\le0 .
$$
The eight credit entries are exact integer coordinates. With $C$ denoting the averaged original contact and $\widetilde C$ its adjusted version, this gives for each member
$$
 AK^2 \widetilde C\le L^\circ Z(R^\circ)^\top+K D_L D_R^*
 \le K^2e+K\sum_k(H_{L,k}^* U_{R,k}^*+U_{L,k}^* H_{R,k}^*).
$$
After division, (9) gives $\widetilde C\le e_0+\lambda\mathcal W$ on reduced contacts. Section 4 now gives (7). The program checks 66,960 nonzero groups, covering 1,668,451,520 left inequalities, 704,694,160 right coordinates and 64,439,088 right credit and adjustment entries.

### Exact integer products and the fast sign test

The small products in `exactdot` use the exact integer range of IEEE binary64 matrix multiplication. In each call the sum of absolute products is less than $2^{53}$. Each input, each product, every partial sum in any order and the conversion back to a signed 64-bit integer are therefore exact. The same argument applies to fused multiply-add. The interval computation does not depend on rounding a real-valued solver estimate.

In `left_sign`, omit positions zero in every row including remainders, and accept a column immediately if all its active entries are nonpositive. Otherwise let $x^\circ$ be a left row including the fractional parts and appended credit and pair coordinates. With $a_j=x_j\mathbin{\mathrm{div}}2^{36}$ one has
$$
 0\le a_j\le x_j^\circ/2^{36}\le a_j+1.
$$
Choose a column shift $t\ge0$ so $b_j=\lceil y_j/2^t\rceil$ has $|b_j|\le2^{21}$. A rigorous sign test is
$$
 2^{-36-t}x^\circ y \le \sum_j a_j b_j + \sum_j \max(0,b_j).
$$
The dot uses at most $136\cdot 2^{24}\cdot 2^{21}<2^{53}$ in absolute products. The second sum is added in signed 64-bit arithmetic. Any positive upper estimate goes on to the full product. A whole row or column drops out only if all its comparisons have succeeded.

For the full routine `project`, the length $n$ is at most 136. Check $0\le x_j\le K$, $\sum x_j\le3K$ and $-2K-1024\le y_j\le2K$. Before summing $x_j$, test the high digits, which imply the preliminary bound $3K+136\cdot2^{40}<2^{63}$. With $b=2^{20}$ write each number as three base-$b$ digits, the top digit signed. The digit polynomials for each argument are quadratic. Their dot product has coefficients $v_0,\ldots,v_4$. Compute it at $0,1,-1,2$ and compute $v_4$ directly. Each evaluation uses at most
$$(3n+12)b(11b+4)<2^{53}$$
in absolute products. For the largest evaluation, the sum on the first side is at most $3nb+12b$ by the high-digit test. Every evaluated digit on the second side has magnitude at most $11b+4$. The auxiliary sum in (10) is also below $2^{53}$. Each coefficient has magnitude at most $3\cdot136b(2b+1)<2^{50}$. Half the difference at $1,-1$ is $v_1+v_3$, their half-sum minus $v_0+v_4$ is $v_2$, and the evaluation at 2 then isolates $6v_3$. Thus interpolation divides exactly and its intermediates are bounded by $2^{57}$.

For the upper numerator $z$ including the correction in (10), take $\lceil z/K\rceil=1+\lfloor(z-1)/b^3\rfloor$. Propagate three signed floor carries. If the auxiliary dot is $m$, incorporate its factor $2^{15}$ in the first carry by adding $(m\bmod32)2^{15}$ before the shift and $\lfloor m/32\rfloor$ afterwards. This adds less than $2^{48}$ after shifting. The leading term satisfies $|bv_4|\le3b^2(2b+1)$ by the high-digit test. Even adding $2^{57}$ for remaining terms leaves the result below $2^{63}$ in magnitude. The check of the sign is therefore exact.

## 6. The cost of the initial segment

Start at each outer blank. On the recessed rows the first output is at most $-10N+4$ and each subsequent output at most nine above the larger of that bound and the preceding height. Thus after at most $N$ steps these messages are below $-12$. The central block treats the first as blank, and at the far cut its output, at least $-2$, joins with the second to give exactly its own height. Following the short-source argument, the required initial potential is two plus the mean height after $2w+1$ insertions at dense zero leaders.

Call those successive heights $H_j$, and put $X_j=(H_j-9)_+$, so $X_1=0$. For $j\ge1$, $X_{j+1}$ has the law of $(H_j+Z-9)_+$ where $Z$ is independent of law $p$. This is an averaged statement about the intermediate mark. Indeed `check_flat` compares two successive insertions to one followed by $p$ at each final height above nine. Inputs through $-12$ are equivalent to blank. From 22 up both steps are free and the tested full identity translates.

For any even convex $g$, both $g$ and $x\mapsto\mathbb E g(x+Z)$ are even convex and nondecreasing on $[0,\infty)$. Since $(H_j+Z-9)_+\le|X_j+Z|$, iterating from $g(x)=|x|$ gives $\mathbb E X_{k+1}\le\mathbb E|S_k|$ with $k=2w$ and $S_k$ a sum of $k$ independent $p$ steps. Let $\sigma^2=\mathbb E Z^2$ and $\phi(t)=\mathbb E\cos(tZ)$. Integration by parts and the Dirichlet integral give $\int_0^\infty(1-\cos(tx))t^{-2}dt=\pi|x|/2$. Apply Tonelli, use even $k$ and $\phi(t)\ge1-\sigma^2t^2/2$, and substitute $u=\sigma t/\sqrt2$ to obtain
$$
\begin{aligned}
\mathbb E|S_k|
 &=\frac2\pi\int_0^\infty\frac{1-\phi(t)^k}{t^2}\,dt\\
 &\le\frac{\sqrt2\sigma}{\pi}\int_0^\infty\frac{1-(1-u^2)_+^k}{u^2}\,du\\
 &=\sqrt{2/\pi}\,\sigma\frac{\Gamma(k+1)}{\Gamma(k+1/2)}
 \le \sqrt{(2\sigma^2/\pi)(k+1/2)}.
\end{aligned}
$$
In the second line integration by parts gives $2k\int_0^1(1-u^2)^{k-1}du$, evaluated by the beta integral. The final inequality is Cauchy–Schwarz on the gamma integral. Thus an integer upper bound for the initial potential is
$$
 B(w)=11+\left\lceil\sqrt{(4w+1)\sigma^2/3.1415926}\right\rceil .
$$
The program checks the lower approximation to $\pi$ by the alternating arctangent series in Machin's formula $\pi=16\arctan(1/5)-4\arctan(1/239)$. It calculates the variance exactly and verifies each square-root ceiling on both sides.

## 7. From rectangles to the full lattice

Take
$$
 R=641488800000,\quad a=23197718,\quad T=5R,\quad
 p_*=R+a,\quad X=T-p_*,\quad Y=T-R,\quad N=2T.
$$
Here $p_*$ denotes the horizontal half-width for this section. The two initial bounds are $B_X=B(R)=1196853$ and $B_Y=B(p_*)=1196875$. The horizontal and vertical means $D(T,R,X)$ and $D(T,p_*,Y)$ are at least $(X-B_X)/v_*$ and $(Y-B_Y)/v_*$, respectively.

### A lower-tail estimate with no independence assumption on boxes

For a fixed nonempty countable family of finite edge sets, let $B$ be the infimum of their costs in the independent exponential field. Then for $s>0$
$$
 \mathbb E e^{-sB}\le \exp[-\log(1+s)\mathbb E B]. \tag{11}
$$
Here is a proof. First use a finite family and an extra constant cap, calling the result $Z$. In one edge cost $x$ with the others fixed, it has the form $c_0+\min(x,a')$ with $a'\ge0$, since each set uses the edge at most once. For $v<0$ let $r'=1-v$, $y=e^{-r'a'}$, $m=1-y+yr'$, $C=v+r'\log r'$ and $g=e^{v\min(x,a')}$. Write $\operatorname{Ent}(g)=\mathbb E[g\log g]-\mathbb Eg\log\mathbb Eg$. Direct integration gives
$$
 \mathbb E g=m/r',\qquad I=\int_0^{a'}x e^{-r'x}\,dx=(1-y-r'a'y)/(r')^2.
$$
Consequently
$$
 r'(CI-\operatorname{Ent}(g))=m\log m-yr'\log r'+(1-r'+\log r')y\log y.
$$
At fixed $y$ the right side vanishes at $r'=1$ and has derivative $y[\log(m/r')+(1/r'-1)\log y]\ge0$ by concavity of log at $m/r'=y(1-1/r')+1/r'$.

Multiply by $e^{vc_0}$ and sum the conditional bounds by entropy tensorization. This follows by iterating the two-variable conditional entropy identity and using convexity of the entropy functional from the log-sum inequality. Edges with $x<a'$ belong to every minimizer, so the sum of their costs is at most $Z$. For $g_0(v)=\log\mathbb E e^{vZ}$ we get $vg_0'-g_0\le Cg_0'$. Set $h(u)=g_0(1-e^{-u})$ for $u<0$. Then $uh'(u)\le h(u)$, so $h(u)/u\ge h'(0)=\mathbb E Z$ and $h(u)\le u\mathbb E Z$. Take $u=-\log(1+s)$. Remove the cap and enlarge the family by dominated convergence, using the first set's integrable cost to bound the minima. This proves (11).

### Encoding a path by its exits

By loop erasure we may consider simple paths from the origin to $(kX,0)$. Start the centre at $(-p_*,0)$. The current point relative to the centre is in $[-p_*,p_*]\times[-R,R]$. Stop recording if the target is at most $T$ to the right of the centre or if we have recorded $2k$ marks. Otherwise follow the path to its first hit of the boundary of the square of radius $T$ about the centre. Record its side and the closest tangential coordinate $b'$ in $\{-4R,-2R,0,2R,4R\}$, using deterministic ties. For east or west move the centre by $(\pm X,b')$. For north or south use $(\operatorname{clip}(b',-X,X),\pm Y)$. Tangential error is at most $R$ before clipping and clipping adds at most $a$, so the start condition persists.

Rotate or reflect each recorded exit to the east. Put the old centre at $(-p_*,0)$ on a horizontal crossing, $(-R,0)$ on a vertical one. Thus the start lies in $[-2p_*,0]\times[-R,R]$ or $[-2R,0]\times[-p_*,p_*]$, inside the relevant source. Each recorded piece lies in the prescribed rectangle and reaches column $X$ or $Y$. The centres and transformations are deterministic given a list. A simple path's pieces are disjoint along the path and its cost dominates the sum of the corresponding crossing minima in the original field. This holds pointwise even when the rectangles overlap. Hence the infimum for a nonempty list family has mean at least the sum of the individual crossing means.

Write $T_n$ for unrestricted passage to $(n,0)$, $D_j$ for the mean corresponding to mark $j$ and $d_j$ for its horizontal centre displacement. Put $\ell=\log(1+s)$ and $A(t)=\sum_{j=1}^{20}\exp(td_j-\ell D_j)$. On a short list the displacement is at least $(k-1)X$. Apply Jensen to $e^{-s\mathbb E T_{kX}}$, dominate the exponential of the infimum by the sum over lists and use (11) on each nonempty family. Tilting only the short lists gives
$$
 e^{-s\mathbb E T_{kX}}\le e^{-\theta(k-1)X}\sum_{i=0}^{2k-1}A(\theta)^i+A(0)^{2k}.
$$

### Rational readout

In `price` take $c=1.609438$, $b_0=16$, $n_s=\lceil\sqrt{2R/(v_* c)}\rceil=565798$, $s=1/n_s$, and $a=41 n_s$. At $z=s/(2+s)$ the first three terms $q=2(z+z^3/3+z^5/5)$ bound $\ell$ from below by the series for twice the inverse hyperbolic tangent. Compute
$$
 L=10^{-12}\left\lfloor 10^{12}\frac{q(X-B_X)/v_*-c}{sX}\right\rfloor=0.401584062372,\qquad \theta=sL.
$$
The program checks
$$
 q(X-B_X)/v_*\ge\theta X+c,\qquad q(Y-B_Y)/v_*\ge\theta X+c+b_0,
 \qquad \theta(X-2R)\ge40.
$$
Five east marks have shift $X$, two vertical marks also attain $X$, and the other thirteen shifts are at most $2R$. Lower Taylor estimates through degree 50 at the three positive arguments give $e^c>5+2e^{-b_0}+13e^{-40}$. Thus $A(\theta)\le1$ and $A(0)\le20e^{-\theta X-c}\le e^{-\theta X/2}$. The list bound is at most $2k e^{-\theta(k-1)X}+e^{-k\theta X}$. Taking logarithms and dividing by $skX$ gives $\liminf_k\mathbb E T_{kX}/(kX)\ge L$. The subadditive ergodic theorem identifies the limit of the means with the almost sure axial constant, using translation ergodicity and integrability of the straight path.

For this part the main points to review are the scales in Section 2, the conditional averaging and boundary payments in Section 3, the large-gap estimates in Section 4, and the two upward roundings in Section 5.

## Upper bound with retained sites

Use a second comparison with its own notation. The bound proved in this part is
$$
 \mu(e_1)\le\frac{10^{17}}{244509235427147944}
 \le 0.408982506634.
$$
This part is independent of the lower-bound calculation. All edge weights again have mean one. The verifier is `upper_verified`.

### U1. Sources and a drift criterion

A record consists of consecutive nonempty rows spanning row zero. In a row $r=(h,u)$ retain the leader $h$ and the sites $h-j$ for $1\le j\le4$ whose vacancy bit $j-1$ is clear. Use the zero-based mask list
$$
 (8,9,10,11,12,13,14,15,0,4,6).
$$
Write $J_r$ for the retained lags including zero. The seed retains only the origin. Use all four oriented arrows from every retained site with unit rates. To form a successor insert the destination, discard sites more than four places behind the new leader in that row, then discard lag four if needed to get a listed mask. A destination in a new row starts a singleton. This is `transform` relative to the old leader. In particular every new source set is a subset of the old one enlarged by the destination. Write $\mathcal L$ for the sum over arrows of the successor value minus the old value.

Here is a direct link to the static lattice model. For any deterministic finite nonempty source set $A$ and fixed target $z$, let $H(A)$ denote the mean first-passage time. These means are finite by a fixed path. If $z\in A$ then $\mathcal LH\ge0$. Otherwise let $b$ count edges out of $A$ with destination outside $A$. The minimum time on these edges has mean $1/b$. Conditional on the winning edge and its time, the excesses at the other edges are independent fresh exponentials, independent also of edges beyond this boundary. At the first arrival all sites of $A$ and the destination are available. An edge internal to the enlarged set is immaterial. This gives
$$
 b H(A)=1+\sum_{e\ \text{leaving }A} H(A\cup\{\text{destination of }e\}).
$$
For example this identity follows first on boxes containing $A,z$ and all the neighbours of $A$. Taking larger boxes gives the lattice identity by convergence of the infima over finite paths and domination by one fixed route. Monotonicity in the source set yields $\mathcal LH\ge-1$ on records, including after any fixed placement by translation or reflection. No history dependence of the passage times has to be assumed.

Let $X$ be the largest leader and $w$ the width in rows. Both can only increase by zero or one, there are at most $20w$ arrows and $\mathcal Lw\le10$ since only births at the two ends affect $w$. Suppose for some $v>0$ the record potential $F$ satisfies
$$
 \mathcal LF\ge v,\qquad
 F\le X+C_b+bw/2\quad\text{for each }b>0,
 \tag{U1}
$$
where $C_b$ is finite and independent of the record. We prove that $\mu(e_1)v\le1$.

Fix $0<b<v/11$, $q=v-11b$, and a positive integer $n$. Choose an integer $N\ge1$ with $qn\le bN/2$. Suppose on $0\le X\le n,\ w\le N$ a function $H$ has $\mathcal LH\ge-1$ and $H\le z+n-X$ for a constant $z$. The quantity $\Phi=F-bw+qH$ has finite supremum there. Any record with $\Phi>n+C_b+qz$ satisfies
$$
 bw/2<(q-1)(n-X)\le qn .
$$
Thus $X<n,w<N$ and all successors remain in the region. There $\mathcal L\Phi\ge v-10b-q=b$. A supremum above that threshold would give a record above it within strictly less than $b/(20N)$ of the supremum, contradicting the drift. Evaluating at the seed gives
$$
 H(\mathrm{seed})\le z+A_n,\qquad A_n=(n+C_b+b-F(\mathrm{seed}))/q.
$$

To apply this with a point target, place the record by $(x,j)\mapsto(a+x,d\pm j)$ and average the two mean times to the same target. Choose a retained $(X,j)$ with $|j|\le N$. Going from this site horizontally to column $a+n$ costs at most $n-X$ in mean. Continuation from there costs the mean time from $(a+n,d\pm j)$, by the triangle inequality and linearity of expectation on the same field of weights.

For $\rho>0$ define $Q_k(d)=(d^2+kN^2+\rho^2)/(2\rho)$. The average of $Q_k(d\pm j)$ is at most $Q_{k+1}(d)$. Induction simultaneously for all integers $a,d$ gives
$$
 \mathbb E T((a,d),(a+kn,0))\le k A_n+Q_k(d).
$$
Start with the vertical route and $Q_0(d)\ge |d|$. For the step choose target $(a+(k+1)n,0)$ and apply the seed bound with $z=k A_n+Q_{k+1}(d)$ by the preceding continuation argument. At $d=0$ take $\rho=N\sqrt k$. Divide by $kn$ and let $k\to\infty$ at fixed $n,b,N$, using the subadditive limit for the means. This gives $\mu(e_1)\le A_n/n$. Let $n\to\infty$ and then $b\downarrow0$.

### U2. Messages and the potential

Use $A=10^{12}$, $D=10^{16}$, $B=10^{17}$ for the remainder of this part. Vectors indexed by level $x\in\mathbb Z$ have three channels $0,1,2$ with combined index $3x+c$. Let $e=(1,0,0)$ be the constant blank, $\Pi$ the scalar projection and $s_x(t)=e\,1_{t\ge x}$. For label $i=0,1,2$ put $\ell=(1,-1,0)$, $m=(1,1,-2)$ and $\beta_j=\texttt{bias}[j]/A$ for $j=1,2$. The atom at $x,i$ is the scalar step $s_x$ with auxiliary entries $\ell_i-\beta_1,m_i-\beta_2$ at $x$. An ordinary message is a finite probability mixture of atoms. If a candidate signal is zero far to the left and equal to $e$ far to the right, the label masses at each level are given by
$$
 p_i=d/3+\ell_i(y+\beta_1 d)/2+m_i(z+\beta_2 d)/6,
 \tag{U2}
$$
where $d$ is the jump of its scalar channel and $y,z$ are its auxiliary channels. Indeed $\ell,m$ and the all-ones vector are orthogonal with squared norms $2,6,3$. Nonnegative masses suffice since they sum to $d$ level by level and the jumps have total one.

Use the symmetric convolution
$$
 (Pf)_c(t)=D^{-1}\sum_{a=-7}^7\sum_{j=0}^2
 \texttt{steps}[a+7,c,j]\,f_j(t-a)
$$
and row maps $G_r=K_r P$. Relative to the leader, $K_r$ has the symmetric block `sites` indexed by mask, divided by $B$, on scalar levels $-3,\ldots,6$ and auxiliary levels $2,3$ in increasing combined index order. Above level 6 it acts by $\Pi$. The remaining entries are zero.

The program checks the symmetry and both extreme taps of $P$ (only scalar-to-scalar at either extreme). Its scalar-to-scalar weights are a centred probability law. In particular $\Pi Pe=e$ even though $Pe$ can have auxiliary entries. The scalar output of $P$ on each atom has nonnegative jumps by inspection of its 15 possible jumps in `validate`. Each $G_r$ maps a blank or ordinary message to an ordinary message by the following finite check at leader zero.

* Input thresholds at most $-10$ can be replaced by $-10$ because $Pa$ is then $Pe$ on every level from $-3$ upwards. This covers the blank as well.
* At thresholds at least 15 the output is $\Pi Pa$, where $a$ is the input. Only the scalar continuation remains, with nonnegative jumps. The tests of $2A+3\ell_i\,\mathrm{bias}[1]+m_i\,\mathrm{bias}[2]$ check (U2) for such jumps.
* For thresholds $-10,\ldots,14$ use every mask and label. Also include threshold 15 for mask index zero and all three labels. In `laws` the resulting $828$ distributions have exact nonnegative entries after multiplication by $M=6BA^2D=6\cdot10^{57}$. They have total $M$. The levels $-3,\ldots,22$ cover every jump and auxiliary coordinate in these tests.

For the whole record, ordered left to right in its list of rows, put $f=G_1\cdots G_w e$. Define
$$
 F=\langle Pe,s_0-f\rangle,
$$
where the pairing sums over all levels and channels. The difference has finite support. The price of an atom at $x,i$ is $x$ plus its label's price at zero, because $Pe$ is constant with scalar coordinate one. Let $C_0$ bound the absolute values of those three offsets.

Write $H=X+14$. Above $H$ the scalar jumps in each new message are the convolution of the preceding scalar jumps with the centred scalar law. Indeed the reads for two consecutive output levels there are above $X+6$, where all auxiliary inputs from the preceding row are zero. The first insertion from the blank has no threshold above $X+7$. With a centred scalar increment $\xi$ in $[-7,7]$, the expectation of $(x+\xi-H)_+^2$ is bounded by that of $((x-H)_++\xi)^2$, hence by $(x-H)_+^2+49$. The positive-part second moment is at most $49w$. Averaging atom prices and using Cauchy–Schwarz gives
$$
 F\le X+14+C_0+7\sqrt w\le X+14+C_0+49/(2b)+bw/2 .
$$
This proves the growth requirement of (U1).

### U3. Local contacts and the new correction

For a row $r$ the messages $a,b$ from the two exterior lists are obtained by starting at the respective outer ends with the blank and inserting up to, but excluding, $r$. On insertion at site $x$ of the row write $\Delta_r(x)=K_r-K_{r'}$ where $r'$ is the updated row. The price increment is
$$
 \langle Pa,\Delta_r(x)Pb\rangle.
$$
This follows by transposing the common prefix in the formula for $F$, successively using symmetry of $K,P$. The altered part is finitely supported, which justifies every transpose. Let $H_r$ be the sum of $\Delta_r(h_r-j\pm1)$ for $j\in J_r$ and both directions, and $D_{rt}$ the sum of $\Delta_r(h_t-j)$ for $j\in J_t$. The latter acts on the receiving row $r$.

Use the finite skew matrices $Y_r,Z_r$ of the retained-site method in the coordinates relative to the row leader. The arrays `flux` and `rawFlux` divided by $B$ give their strict upper triangles in lexicographic order on the index pairs `FY` and `FZ`. Unlisted pairs have value zero. Let $U_k f(x)=f(x+k)-f(x-k)$ in each channel. Use the entries of `shifts` and `rim_pp` divided by $B$ as $c_k,w_k$, respectively, indexed from one. The skew operator $V$ adds a multiple of channel $j$ at $x+d$ to channel $i$ at $x$ and subtracts the transposed operation. Each triple $(d,i,j)$ in `RAW_SPECS` has coefficient `rim_raw` divided by $B$, and both channels are auxiliary.

The cut current and its row difference are
$$
\begin{aligned}
 J(a,b)&=\sum_{k=1}^8 c_k\langle Pa,U_k b\rangle+
   \sum_{k=1}^4 w_k\langle Pa,\Pi U_k P b\rangle+\langle a,Vb\rangle,\\
 \nabla_r J(a,b)&=J(a,G_r b)-J(G_r a,b).
\end{aligned}
$$
Differences in the second arguments and the auxiliary supports are finite. Since $U_k$ commutes with $P$, transposing on a finite argument gives
$$
\begin{aligned}
 N_r&=\sum c_k(U_kK_r-K_rU_k),\\
 B_r&=\sum w_k(\Pi U_kP K_r-K_r P\Pi U_k),\\
 \nabla_r J(a,b)
 &=\langle Pa,(N_r+B_r)Pb\rangle+
   \langle a,V G_r b\rangle+\langle b,V G_r a\rangle.
\end{aligned}
\tag{U3}
$$
Both $N_r,B_r$ are symmetric. Relative to the leader their output windows are contained in $[-11,14]$ and $[-14,17]$ respectively. Below these ranges the products vanish. Above them $K_r$ acts as $\Pi$ in the relevant reads and the two products cancel by translation invariance. Applying the symmetry to individual coordinate vectors gives the same input windows. Thus (U3) is symmetric on the full messages, including the blank.

**New signed correction.** For $r=(h,u)$ form a column $p_r(a)$ of bin masses from the scalar channel of $a$. The cut list `start` is $(-11,-3,-2,-1,0,1,2,3,4,5,6,7,8,9)$. All thresholds are relative to $h$, the first bin extends to $-\infty$, and each later entry starts a new bin. The last bin ends at 9, with higher levels omitted. Equivalently take the scalar values at the right endpoints and difference them starting from zero. The blank contributes one to the first bin only. Define
$$
 S_r(a,b)=p_r(a)^\top L_u\,p_r(b),\qquad
 L_u=\texttt{skew}[u]/B.
$$
There is one such matrix per mask. This extends bilinearly to the signals, and `validate` checks $L_u^\top=-L_u$. These terms move cost between the two contacts incident to each row. This permits a larger speed in the current. No separate payments attached to triples of rows are used.

With $a,b$ outside one row in the first line and outside the pair $r,t$ in the other two lines, put
$$
\begin{aligned}
 E_r(a,b)={}&2\langle Pa,H_rPb\rangle
 +4\langle Pa,Y_r Pb\rangle+4\langle a,Z_r b\rangle
 +S_r(a,b)-\nabla_r J(a,b),\\
 L_{rt}(a,b)={}&E_r(a,G_t b)+4\langle Pa,D_{rt}P G_t b\rangle,\\
 C_{rt}(a,b)={}&L_{rt}(a,b)+L_{tr}(b,a).
\end{aligned}
\tag{U4}
$$
The context distinguishes the matrix $L_u$ from the oriented expression $L_{rt}$. In $C$ the two mixed terms with $V$ and arguments $G_r a,G_t b$ cancel. `forward` keeps the other two contributions from $V$, one in each orientation.

### U4. End contacts and the speed

At an exposed end let $t$ be the last row, $b$ the interior message (possibly blank), and $r$ a virtual singleton 40 below $t$ in leader coordinate. Then
$$
 C_{rt}(e,b)=E_t(b,e)+4\sum_{j\in J_t}
 \langle Pe,(\Pi-K_{\mathrm{single}(h_t-j)})P G_t b\rangle.
 \tag{U5}
$$
Indeed $G_t b$ vanishes below $h_t-3$ and $P G_t b$ below $h_t-10$. All local terms at $r$ vanish except arrows from $t$. For $S_r$ the second input has every threshold above the last bin. A high arrival replaces $r$ by a singleton, and $K_rP G_t b=\Pi P G_t b$. At $t$ no arrival from $r$ changes the record, and $G_r e$ already equals $e$ above $h_r+6$, which suffices for every local read after the possible convolution. The two $V$ terms of (U3) obey the same separation because $V$ shifts only auxiliary channels by at most eight. At the high row this keeps the term $-\langle b,V G_t e\rangle$.

The entries of the sum in (U5) are precisely the increments in $F$ for births. At the front of the word use $F(\Pi P f)=F(f)$ for a nonempty message, interpreting $F$ as the scalar price functional of U2. For $s_0$ this follows from centering of the scalar convolution. On $s_0-f$ it follows by transposition and $\Pi Pe=e$. At the back of the word insert the virtual $r$ first at no cost since $G_t G_r e=G_t e$. Now replace it by the new singleton using the increment formula and $K_r P G_t b=\Pi P G_t b$. This covers both ends even for a single row.

Sum (U4) over the internal cuts and (U5) over both ends. Each horizontal term appears twice with factor two and each vertical term once with factor four. The $Y,Z,S$ terms at each row cancel in opposite orientations. The two copies of (U3) telescope from $J(e,f)$ to $J(f,e)$, where $f$ is the full message at the corresponding end. We have $J(f,e)=0$ and $J(e,f)=2v$. In fact the scalar step contributes $2k$ to the sum of its shifted difference, and shifting a finite perturbation contributes zero. The scalar component of $Pf$ is also a step plus a finite perturbation. Thus
$$
 v=\sum k c_k+\sum k w_k=\frac{244509235427147944}{10^{17}},\qquad
 \sum_{\text{all cuts}} C=4(\mathcal LF-v).
 \tag{U6}
$$
Consequently nonnegative contacts, which are the remaining finite certificate, give the drift in (U1).

### U5. Finite reductions

**Large leader differences.** Order the two rows with $h_r\le h_t$ and keep both exterior messages fixed in absolute coordinates. If $h_t-h_r\ge19$, then
$$
 K_t P K_r=K_t P\Pi,\qquad K_r P G_t b=\Pi P G_t b.
$$
The first identity uses the lower limit $h_t-10$ of the input reads, above the low block. For the second, $P G_t b$ vanishes below $h_t-10$. We show $C$ is independent of the lower row in this regime.

* At the low row, horizontal differences and $Y_r$ read $P G_t b$ only through $h_r+8$, where it vanishes. $Z_r$ reads $G_t b$ only through $h_r+6$. For $S_r$ the first possible threshold of $G_t b$ is $h_t-3\ge h_r+16$, strictly above its highest included level. At the high row the corresponding expressions see $G_r a$ only where it acts as $\Pi Pa$, including all cumulative reads in $S_t$, at or above $h_t-11$.
* Every arrow from $t$ to $r$ replaces the lower row by a singleton at the arrival site. The old part uses the second identity above. No arrow from $r$ changes $t$.
* For the current combine the two orientations before replacing anything. For $U=U_k$ the combined commutator is
$$
 K_t P[U,K_r]+[U,K_t]P K_r=[U,K_t P K_r].
$$
Here $[A,B]=AB-BA$. For $W=\Pi U_k$ and $D_s'=W P K_s-K_s P W$ the combination is
$$
 K_t P D_r'+D_t' P K_r=W P(K_t P K_r)-(K_t P K_r)P W.
$$
These are the matrices between $Pb$ and $Pa$ obtained by transposing the symmetric local pieces of (U3). They depend on $K_t P K_r$ alone. The remaining terms from $V$ are
$$
 -\langle a,V G_r G_t b\rangle-\langle b,V G_t G_r a\rangle
 =-\langle b,V K_t P\Pi Pa\rangle
$$
since $V\Pi=0$. The program includes this last contribution.

Therefore a gap greater than 20 can be replaced by gap 20, using a singleton for the new low row. Translate the central leaders to $0,d$ and reflect the word if necessary. At equal leaders use mask indices $u\le v$. This leaves $66+20\cdot121=2486$ triples $(d,u,v)$. The exterior test below permits every placement, so no reachability constraint is needed after this operation.

**Raw atom indices.** Write $h$ for the central leader on a given side and $H$ for the higher leader. To evaluate (U4) it suffices to read the exterior input $a$ on $[h-14,H+17]$ and $Pa$ on $[h-14,H+24]$. Indeed the current has the windows of U3, and a changed site block from a vertical or horizontal insertion ends by $H+7$. The auxiliary reads through $V$ stay within eight of levels $h+2,h+3$. The direct $S$ reads are within $[h-11,h+15]$. In the opposite orientation there may be an extra convolution, extending the upper read by at most seven. Its lower reads can stop at the input of $K_r$ since that operator uses nothing below $h-3$.

Hence the raw input range $[h-21,H+31]$ suffices. Atoms at or below $h-21$ are equivalent to the blank. Equality at the threshold is valid because the only tap reaching $h-14$ is scalar-to-scalar, and the step already equals one there. An atom strictly above $H+31$ gives zero on every read. List atoms in increasing order of threshold and then label. The raw matrix has shape $(159+3d)\times159$.

**Actual exteriors.** A neighbour outside the central pair receives a blank or mixture. Bilinearity allows one incoming atom or blank on each side. Apply the neighbour to this input first. For its leader $h+z$, the relative input threshold can be restricted to $[-10,15]$ as in U2. If the threshold is above 15 keep the absolute input level and move the neighbour to relative threshold 15 with mask index zero, preserving the projected free law. All $828$ distributions in `laws` have output thresholds relative to the neighbour between $-3$ and 22. With $\delta=H-h$, values $z<-43$ give the blank on the required reads, while $z>34+\delta$ give zero throughout. The zero case is harmless by bilinearity. The blank, including a missing neighbour, is represented exactly by law zero at $z=-43$ on these reads.

Take slides $s=z+43=0,\ldots,77+\delta$. The $k$th of the 78 masses from `laws` goes to index
$$
 i=\max(0,3s+k-75).
$$
Omit $i\ge159+3\delta$ without rescaling. This is `windows`, with 75 low copies of entry zero and 75 zeros above. The two sides have $\delta=d,0$ respectively. Testing the contacts after the two averages now suffices, including through the virtual-end construction. The number of pairs of codes covered with multiplicity is
$$
 \sum_{(d,u,v)}828^2(78+d)78=11{,}728{,}151{,}113{,}536 .
$$
No additional codes repeating the blank or high laws are counted.

### U6. Building the integer-scaled matrices

Let the neighbouring row have displacement $d$ from the current row in a directed evaluation. Use combined coordinates with levels $-14,\ldots,26$ relative to the current row. These cover every local operator for $|d|\le20$. In `core` the larger working window $[-35,39]$ allows the products with $P$ and all shifts before restriction. Every inner displaced index needed from the retained coordinates changes by at most $11$ for the composite shifts, or reads the site block. The entries of the difference of the old and new site operators vanish above both blocks. The opposite evaluation uses displacement $-d$ and is transposed.

For clarity, the following are the real matrices before scaling. $P_a,T_a$ list $Pa,a$ on the current window as rows for each input atom $a$. Let $G_b,Q_b$ list $G_t b,P G_t b$ on the same window with the corresponding translation. Form
$$
\begin{aligned}
 E&=4Y_r-N_r-B_r+2H_r+4D_{rt},&
 R&=-VK_r,& F_0&=4Z_r .
\end{aligned}
$$
In `core` use the product of $\sum c_k U_k+\sum w_k\Pi U_k P$ with $K_r$ and add its transpose to get $N_r+B_r$. `jumps` records the nonidentity arrows for $2H_r+4D_{rt}$ with multiplicities. `forward` forms
$$
 (P_a E+T_a R)Q_b^\top+(T_a F_0)G_b^\top+
 \big(p_r(a)^\top L_u\big)_{a}\big(p_r(G_t b)^\top\big)_{b}^{\top}.
 \tag{U7}
$$
The last product reads the row of the signed table for the bin of each raw atom (zero above its support). The second factor uses differences of exact endpoint values of $G_t b$. Adding the reflected transpose gives precisely (U4), by the cancellation of the two mixed $V$ terms.

The program prepares integer arrays in the following scales before converting for multiplication.

| Array | Integer multiplier |
| --- | ---: |
| $P_a,T_a$ | $AD,\ A$ |
| $E,R,F_0$ | $B^2D,\ B^2D^2,\ B^2D^3$ |
| $G_b,Q_b$ | $ABD,\ ABD^2$ |
| $p_r(a)^\top L_u,\ p_r(G_t b)$ | $AB^2D^3,\ ABD$ |

All summands have common multiplier $A^2B^3D^4=10^{139}$. The shifted interior array `E` before adding arrows and each site difference in `sale` have the same multiplier $B^2D$. The signed table itself is stored at scale $B$, hence the additional factor $ABD^3$ for the first factor of the last product. Each exterior average then multiplies by $M$. No division by these scales is needed to test a sign.

### U7. Rounding and the joint sign check

All coefficient, law and operator constructions up to `nearest` use Python integers, including in NumPy object arrays. This includes the differences in the last factor of (U7). All entries reaching `nearest` are checked to be Python integers. Subsequent arithmetic assumes IEEE 754 binary64, round to nearest, and ordinary NumPy matrix multiplication with binary64 products and sums in any order. Fused multiply-add is allowed. No lower-precision products are assumed. Write $u=2^{-53}$. Conversion of a Python integer to binary64 has relative error at most $u$ in the indicated ranges.

**One-sided raw matrix.** For one entry let $Z$ be the exact scaled sum of (U7) and its reversed counterpart, and $T$ the sum of absolute monomials in this expression, expanding the sum of at most 15 weighted arrows with the initial operator. In particular $T\ge |Z|$. The program computes both expressions, using absolute input arrays and a separate sum of absolute arrow contributions for $T$. The bin masses in the second factor of the last product are checked nonnegative before conversion. This justifies using them without another absolute value.

Expanding the computation, each monomial in either result encounters fewer than 600 relative rounding factors. There are at most three initial conversions, a multiply by 2 or 4 and at most 15 additions for the arrow sum, at most two successive dots with inner length at most 123 (even charging $2\cdot123$ roundings per dot), and fewer than ten further additions. The bin dimension is at most 27. Thus with $\gamma=600u/(1-600u)$ the computed values $\widehat Z,\widehat T$ have absolute errors at most $\gamma T$ each. This follows by distributing each relative rounding factor over the terms preceding it, using $(1+u)^{600}-1\le\gamma$ and $1-(1-u)^{600}\le\gamma$. Cancellation requires no relative estimate on $Z$.

The returned entry is $\operatorname{fl}(\widehat Z-2^{-42}\widehat T)$. It is a lower bound on $Z$. Indeed the subtraction allowance is at least $2048u(1-\gamma)T$, exceeding $\gamma T+u(1+2048u)(1+\gamma)T$. Scaling by a power of two is exact.

**Averaging a lower vector.** For any computed vector $z$ of entrywise lower bounds, before an exterior dot replace every entry by
$$
 \operatorname{fl}(z_j-2^{-44}|z_j|).
$$
Take the dot with the converted nonnegative integer masses. On each term there is a weight conversion, the subtraction rounding and a dot of length 78. At most 160 factors give error bounded by $\gamma'=160u/(1-160u)$ times the sum of exact absolute products using the shifted values. Since $\gamma'(1+512u)<512u$, the computed dot is no greater than the exact dot on the unshifted $z$. This argument works with either sign of each entry. A shift may be done once before taking componentwise minima or extracting subsets, since each shifted value is used for the corresponding coordinate. Repeat the shift before the second average.

There is no underflow or overflow in these estimates. Integer inputs convert to integer-valued doubles. All unshifted raw operations preserve that property, then the rounding deductions have denominators dividing $2^{42+44+44}$ even after products by the weights. Rounding cannot introduce finer denominators when the exact result already lies on this grid. The program checks initial converted absolute values at most $10^{95}$. Even three such factors, two lengths of 123, the arrow multiplicity and sums give absolute sums below $10^{294}$. After the first deduction `sheet` checks the smaller bound $10^{149}$ before averaging. Two factors $78\cdot 6\cdot10^{57}$ with rounding leave values below $10^{270}$. The comparison logic only uses minima, selection and signs. Arithmetic choosing how to split a group has no bearing on the proof.

**Exhaustion.** The function `validate_sheet` uses the following implications.

1. If all raw lower bounds are nonnegative, every average is nonnegative. Otherwise apply the first rounding deduction for averaging. For a side, ignore opposite columns with no negative entry and take the coordinatewise minimum across all remaining columns. Any law and slide with nonnegative average of this vector has nonnegative value against every opposite column. This is `needed`. The code can transpose to work on the shorter retained list.
2. Form lower vectors by averaging each remaining law on the selected side. Discard vectors with no negative entries. Apply the second averaging deduction to the others. Partition them, starting with a single group, and take each group's coordinatewise minimum. An opposite law with nonnegative average of the minimum over all groups is safe for every group. For every other opposite law, check its average against each group minimum.
3. Accept a group only if all these lower estimates are nonnegative. Otherwise split it into disjoint nonempty parts by a coordinate range or by index, and repeat. An unresolved singleton rejects the certificate. No choice of split, sorting or search tolerance can certify an inequality. `certified` counts the accepted members, and the loops account for all $2486$ central configurations and all slides and laws. Equality is allowed only with a nonnegative lower estimate.

This proves (U6) with nonnegative left side and hence (U1). All numerical optimization used to choose the tables is outside the verifier.
