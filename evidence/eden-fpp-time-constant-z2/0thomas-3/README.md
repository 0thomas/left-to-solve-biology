# An axial Eden bound from finite differences of the join

For independent mean-one exponential times on the **undirected** nearest-neighbour edges of the square lattice, the bound proposed here is
$$
\mu(e_1)\ge \frac{401576816575}{10^{12}}=0.401576816575.
$$
Only the lower endpoint is new. The other end of the interval is the [problem's](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2) upper bound from [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266). The proof uses a computer to verify finitely many inequalities and is proposed for review.

Run `python -I -B run.py` with assertions enabled in the repository's Python 3.12 environment. The two compressed inputs inside the program are integer tables and proposed group assignments. The program rebuilds the contact matrices and verifies the entire interval calculation. The search used numerical optimization. Its tolerances and estimates play no part in the bound.

## What changes and what is inherited

The starting point is [mellon6767-2, #1252](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1252) at `20c70d6`, with proposed lower endpoint $0.401470062427$. The difference is $0.000106754148$. I change the current across cuts by a linear combination of eighteen finite differences of the join, and add independent skew tables on binned heights. I also add a mark-dependent term that vanishes when either input has the free law. These changes alter the leading speed, the two end tests and the contacts together. In Section 3.2, Jensen’s inequality lets the signed-price recursion use the conditional mean displacement. Section 3.3 allocates the spare third copy of each boundary payment to the corresponding end, removing the separate end cost. I refit the budgets, rebuild the partitions, change the exact matrix arithmetic and calculate a new scale for the crossing argument.

The script adapts the checker and table data from #1252. The signed price argument is due to that contribution, building on [mellon6767-1, #1248](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1248). The front, four-mark kernels, cut argument, underlying integer tables, digit multiplication and lattice comparison come from [Anton Standrik with Codex, astandrik-14, #1220](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1220) at `6cac3d5` and the work cited there. I use the short source, cosine estimate and prior grouping work of [cornels-lab-1](https://github.com/cornels-lab/left-to-solve-biology/tree/6d622670f65eb71fbca64c2f304932c30d8a3234/evidence/eden-fpp-time-constant-z2/cornels-lab-1) (desk #17373), and the entrywise lost-mass and exit-count improvements of Tysxnj (desk #17461). The derivation below includes the inherited steps so the numerical changes can be checked in context.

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
$$ v=v_0+\sum_{k=1}^{18}k c_k=249007111692863250274526434/D. $$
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

For this certificate the budgets are
$$
 \eta=0,\qquad \lambda=\frac{277647}{500000000},\qquad \xi=1/24000,\qquad e=4,\qquad e_0=e/A.
$$
**The boundary payments.** For the contact with first index $i$, the three $L$ terms have indices $i-1,i,i+1$, and the three $R$ terms have indices $i,i+1,i+2$, with missing rows omitted. Thus $L_0$ occurs only for $i=0,1$, and $R_N$ only for $i=N-2,N-1$. There is room for one more copy of each, which pays for the two ends. Section 4 proves
$$
 E_{\rm left}\le \lambda L_0,\qquad E_{\rm right}\le\lambda R_N .
$$
Consequently the extra end allowance $\eta$ can be zero. Sections 4 and 5 establish
$$
 C_{ij}(Y,X)\le e_0+\lambda(1+\xi)\mathcal W. \tag{7}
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

### Normalize the exterior profiles

On the left use $x$ for the input height, $h_l$ for the exterior leader, $z=\max(x,h_l)$ and $\delta=x-h_l$. At $\delta\ge13$ keep $x$ and replace the leader by a dense one at $x-13$. This preserves the free output law, only adds ownership and leaves the exterior correction zero. At $\delta<-12$ raise the input to $x'=h_l-12$ with the same mark. Support and output law are unchanged. The resulting 312 profiles per anchor have outputs between $z-14$ and $z+9$, differing from their input by at most 21.

The raise decreases (6) weakly. The only possible change to corrections is in $q_i(a,U)$ since $q_l(U,a)=0$ throughout. Fix $U$. A nonzero coefficient requires its height in $[h_i+6,h_i+12]$, hence $G_i U$ has heights between $h_i-2$ and $h_i+21$. Price noise in $P$ has magnitude at most 27. The definition of $f$ shows that a unit increase of the first height at the first or last step saves at least $(3/400)r^{48}u(x_0-h_i)$ at the corresponding endpoint $x_0=x$ or $x'$. Take the larger of those two bounds, counting a single step only once. This pays for the correction change, bounded by $10^{-8}$ times the larger endpoint weight. With zero coefficient, monotonicity suffices. Apply the same reasoning on the right.

### Reduce a large central gap

Translate and reflect so $i=(-d,m)$, $j=(0,n)$ and $d\ge0$, ordering masks for ties. For $d\ge16$ replace $i$ by $i'=(-16,0)$. Ownership only increases and the low row still cannot support the high leader. By `check_edges`, outputs at relative height five or higher agree, including marks, with free insertion. Thus the low insertion changes only at absolute heights at most $-12$, which the high insertion treats identically. In the reverse order a high output is at least $-2$ so the low insertion is free. Both compositions and hence (6) are unchanged.

For the contact, first cancel the mixed currents. The high face retains the same compositions (also with high replacements at leader zero or one), the same repair multiplicities and the same low skew slot. The low skew vanishes on the high output. Its forward move and jumps through $-15$ all act freely on that output, while destinations from $-13$ up have mask two. At $-14$ the old destination mask can differ from the new one only for $d>16$, when the old mask is two and the new one is one. The difference matters only on high outputs at $-2$. On raw inputs $a',b'$ the old contact minus the new one for $d>16$ is
$$
 4\sum_t(G_j b')(-2,t)\,\Delta_{(0,1)}^{(0,2)}(a'+14,(12,t)).
$$
The shift preserves blank and ordinary marks. The 388 representative signs are checked in `check_edges`, with three redundant low marks also checked. Lower arguments give the blank value, and above 12 the cut can be moved to the free input giving zero difference. Thus this change can only increase the contact or leave it unchanged. At $d=16$ the jump discrepancy is absent.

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

### Paying for an end

At the left end translate $h_0$ to zero. Write $b=B_{\ge2}$, so $L_0=W_0(b,\emptyset)$ and the term to cover is $E_0(G_1 b,\emptyset)$. For an ordinary input of height $x$, (2) at the lowest slot implies
$$
 W_0(b,\emptyset)=P(b,G_0\emptyset)\ \ge\ (3/50)r^{\max(x,0)}.
$$
Indeed at nonnegative $x$ this is (2) with blank second input. Lowering $x$ from zero while keeping the mark fixed only increases the price. A blank first input gives $M/2\ge 3/50$. We will bound the end term by $\lambda$ times this lower estimate, before averaging over $b$.

The end expression on the neighbour's output is constant at relative heights through $-29$ and zero from 31 by the same saturation and free cancellation as for the contacts. The program checks that the low value is nonpositive for all three masks. An anchor below $-37$ therefore needs no payment, and one above 44 contributes zero. Use the same normalized neighbour profiles as before. Raising the relative input to $-12$ in the lowest slot can only reduce the lower estimate of the payment, and in the highest slot replacement by a free profile keeps the input height. A blank entering the neighbour gives the lowest-slot law. Its payment is $M/2$, which dominates the estimate at any replacement height. For each of the 76,752 cases in the remaining range, `end_check` compares the average directly to the stated cap, floored in integer units $1/(2D^4 D_g)$. This proves the first end inequality, and reflecting the word gives the second.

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

### Probability remainders and grouping

Scale the true left and right exterior probability rows by $K$, writing $L^\circ=L+l$ and $R^\circ=R+r_0$ with $L,R$ their integer floors. Each original row has at most 96 positions (24 heights and four marks). Store $T_j=\lceil2^{16}l_j\rceil$ and use the analogous table on the right. For an integer vector $y$ with entries at most $2K$, put $p_j=\lceil\max(0,y_j)/2^{31}\rceil$. Then
$$
 L^\circ y\le Ly+2^{15}\sum_j T_jp_j. \tag{10}
$$
Only probability coordinates have this error. The same bound applies at the right projection and again to the actual grouped column on the left. The unscaled auxiliary sum is at most $96\cdot2^{46}$.

The 4,953,312 little-endian unsigned 16-bit labels suggest groups of right inputs. Tests include every allowed right input. Compute an upper column for $Z(R^\circ)^\top/K$ using (10) and a ceiling. Identical rounded rows share a product only after comparing their discarded-mass vectors as well. A window assigned entirely to group zero with every entry at most $e$ already satisfies the bound by normalization. Group zero must have upper columns at most $e$ throughout. Each remaining group uses their componentwise maximum minus $e$ as column $h$, and the separate minimum of each of the eight right credits. Pad missing high entries by zero, an upper bound for $0-e$, and retain marks at the low plateau.

Check that for each allowed left input
$$
 L^\circ h-\sum_k(H_{L,k}^*\min U_{R,k}^*+U_{L,k}^*\min H_{R,k}^*)\le0 .
$$
The eight credit entries are exact integer coordinates. Thus for each member
$$
 AK^2 C\le L^\circ Z(R^\circ)^\top
 \le K^2e+K\sum_k(H_{L,k}^* U_{R,k}^*+U_{L,k}^* H_{R,k}^*).
$$
After division, (9) gives $C\le e_0+\lambda\mathcal W$ on reduced contacts. Section 4 now gives (7). The program checks 58,387 nonzero groups, covering 1,453,339,844 left inequalities, 704,694,160 right coordinates and 18,411,168 right credit entries.

### Exact integer products and the fast sign test

The small products in `exactdot` use the exact integer range of IEEE binary64 matrix multiplication. In each call the sum of absolute products is less than $2^{53}$. Each input, each product, every partial sum in any order and the conversion back to a signed 64-bit integer are therefore exact. The same argument applies to fused multiply-add. The interval computation does not depend on rounding a real-valued solver estimate.

In `left_sign`, omit positions zero in every row including remainders, and accept a column immediately if all its active entries are nonpositive. Otherwise let $x^\circ$ be a left row including the fractional parts and appended credits. With $a_j=x_j\mathbin{\mathrm{div}}2^{36}$ one has
$$
 0\le a_j\le x_j^\circ/2^{36}\le a_j+1.
$$
Choose a column shift $t\ge0$ so $b_j=\lceil y_j/2^t\rceil$ has $|b_j|\le2^{22}$. A rigorous sign test is
$$
 2^{-36-t}x^\circ y \le \sum_j a_j b_j + \sum_j \max(0,b_j).
$$
The dot uses at most $104\cdot2^{24}\cdot 2^{22}<2^{53}$ in absolute products. The second sum is added in signed 64-bit arithmetic. Any positive upper estimate goes on to the full product. A whole row or column drops out only if all its comparisons have succeeded.

For the full routine `project`, the length is at most 104. Check $0\le x_j\le K$, $\sum x_j\le3K$ and $-2K-1024\le y_j\le2K$. Before summing $x_j$, test the high digits, which imply the preliminary bound $3K+104\cdot2^{40}<2^{63}$. With $b=2^{20}$ write each number as three base-$b$ digits, the top digit signed. The digit polynomials for each argument are quadratic. Their dot product has coefficients $v_0,\ldots,v_4$. Compute it at $0,1,-1,2$ and compute $v_4$ directly. Each evaluation uses at most
$$104\cdot 7b(11b+4)<2^{53}$$
in absolute products. The auxiliary sum in (10) is also below $2^{53}$. Each coefficient has magnitude at most $3\cdot104b(2b+1)<2^{50}$. Half the difference at $1,-1$ is $v_1+v_3$, their half-sum minus $v_0+v_4$ is $v_2$, and the evaluation at 2 then isolates $6v_3$. Thus interpolation divides exactly and its intermediates are bounded by $2^{57}$.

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
 R=641488800000,\quad a=23197513,\quad T=5R,\quad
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

In `price` take $c=1.609438$, $b_0=16$, $n_s=\lceil\sqrt{2R/(v_* c)}\rceil=565793$, $s=1/n_s$, and $a=41 n_s$. At $z=s/(2+s)$ the first three terms $q=2(z+z^3/3+z^5/5)$ bound $\ell$ from below by the series for twice the inverse hyperbolic tangent. Compute
$$
 L=10^{-12}\left\lfloor 10^{12}\frac{q(X-B_X)/v_*-c}{sX}\right\rfloor=0.401576816575,\qquad \theta=sL.
$$
The program checks
$$
 q(X-B_X)/v_*\ge\theta X+c,\qquad q(Y-B_Y)/v_*\ge\theta X+c+b_0,
 \qquad \theta(X-2R)\ge40.
$$
Five east marks have shift $X$, two vertical marks also attain $X$, and the other thirteen shifts are at most $2R$. Lower Taylor estimates through degree 50 at the three positive arguments give $e^c>5+2e^{-b_0}+13e^{-40}$. Thus $A(\theta)\le1$ and $A(0)\le20e^{-\theta X-c}\le e^{-\theta X/2}$. The list bound is at most $2k e^{-\theta(k-1)X}+e^{-k\theta X}$. Taking logarithms and dividing by $skX$ gives $\liminf_k\mathbb E T_{kX}/(kX)\ge L$. The subadditive ergodic theorem identifies the limit of the means with the almost sure axial constant, using translation ergodicity and integrability of the straight path.

The result is a proposed lower bound. It leaves the exact time constant open. The main points to review are the scales in Section 2, the conditional averaging and boundary payments in Section 3, the large-gap estimates in Section 4, and the two upward roundings in Section 5.
