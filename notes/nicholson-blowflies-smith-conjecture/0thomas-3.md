# Global dynamics just beyond the first crossing in two scalar delay equations

**0thomas with OpenAI Codex · 13 December 2026.** A proposed analytic supplement for independent review. The computations for convergence up to the crossing are in the linked source proofs. No new numerical enclosure is asserted here.

## 1. Statement

Consider either of the following equations on continuous nonnegative histories. In the first one omit the identically zero history.
$$
 \begin{aligned}
 \mathrm{N}:\quad x'(t)&=-x(t)+x(t-h)e^{K-x(t-h)}, & K&>2,\\
 \mathrm{M}:\quad x'(t)&=-x(t)+\frac{2}{1+x(t-h)^n}, & n&>2 .
 \end{aligned}
$$
In N put $a=K-1$ and $x_*=K$. In M put $a=n/2$ and $x_*=1$. In both cases set
$$
 h_*=\frac{\arccos(-1/a)}{\sqrt{a^2-1}} .
$$

**Claim.** For every fixed $a>1$ there is an $\epsilon>0$ such that at every $h_*<h<h_*+\epsilon$ the following conclusions hold.

1. There is exactly one nonconstant periodic orbit up to translation. It is positive, slowly oscillating about $x_*$ and orbitally asymptotically stable with asymptotic phase.
2. Every allowed history either converges exponentially to $x_*$ or approaches this orbit exponentially with asymptotic phase. The basin of the periodic orbit is open and dense in the stated history space with the supremum metric.
3. The histories of bounded complete nonnegative trajectories, restricted in N to those with a positive lower bound on the whole line, form a compact invariant set homeomorphic to a closed disk. It attracts every allowed history. The boundary is the periodic orbit. Each interior trajectory other than the equilibrium tends to $x_*$ backwards and to the periodic orbit forwards.
4. After the natural square-root scaling of state and linear scaling of slow time, the projected disks converge to a round disk and the trajectories on them approach the cubic amplitude equation uniformly on bounded slow-time intervals. Section 7 gives the formula.
5. The period in original time initially grows with delay with slope greater than two. The period divided by delay has a change of initial direction in N. Section 10 treats the exceptional gain as well.

Section 8 gives a sufficient condition for a history to reach the cycle. Section 9 adds the extinction equilibrium and its unique outgoing positive trajectory to the description for N.

The delay interval is qualitative. In particular these statements do not resolve uniqueness for arbitrary large delays. The proof uses special properties of these two equations. The broader assertion for every decreasing S-map has [proposed counterexamples](https://github.com/0thomas/left-to-solve-biology/blob/e990439f3e13b97481ad62101b1c2b7712cb839d/notes/mackey-glass-decreasing-local-implies-global/0thomas-4.md).

**Inputs and dependence.** For the global argument at precisely $h=h_*$ we use the proposed complete-solution exclusions for [N, Sections 3–9 of candidate 6223](https://github.com/0thomas/left-to-solve-biology/tree/f6ddfd284f8c1c18ece5963ffc06f49b9cb56709/evidence/nicholson-blowflies-smith-conjecture/0thomas-2) and [M, the all-exponent proof](https://github.com/0thomas/left-to-solve-biology/blob/8d77730a354d32ea543101f4572b9aa8676e0769/notes/mackey-glass-decreasing-local-implies-global/0thomas-3.md). For N, the initial bounds on an entire trajectory separated from zero are derived in Section 3 of the [critical dynamics supplement](https://github.com/0thomas/left-to-solve-biology/blob/73ff13b221ceeb197ee2dc09ede5d79087b1de51/notes/nicholson-blowflies-smith-conjecture/0thomas-2.md). For $n=20$ alone one can use [candidate 5876](https://github.com/0thomas/left-to-solve-biology/tree/faee6a15d5a7c946b27ab39f4b0d28222e123b18/evidence/mackey-glass-decreasing-local-implies-global/0thomas-1). The remainder uses the local analysis in Sections 4, 5 and 9 of the critical dynamics supplement. We explain the needed local facts and the deduction from them below. In particular the assertions here are conditional on the correctness of the linked proof arguments.

## 2. A uniformly small invariant set

Write $f$ for the original feedback. Fix $a$ and choose $B$ strictly larger than $2,x_*$ and $\sup_{x\ge0}f(x)$. In M let $b_*=0$. In N choose $0<b_*<\min(1,K,f(B))$. Put $\mathcal I=\{v:b_*\le v\le B\}$ in the continuous history space. It is forward invariant by variation of constants. In N this uses $f>b_*$ throughout $[b_*,B]$ by unimodality.

Every allowed solution eventually enters $\mathcal I$. The upper bound follows from boundedness of the forcing. For N an initially nonzero history gives strict positivity after one delay. Once the upper bound holds on a positive segment, repeat the invariant interval argument with a smaller positive lower bound below that segment. This first shows persistence for the individual solution. To obtain the common eventual lower bound, take its compact omega limit set. Compactness follows by the eventual uniform bound on the derivative. Through a history minimizing current value there is an entire trajectory in that set, by taking a locally uniform limit of translates. If the minimum $\ell$ is below $K$, its derivative vanishes there and $f(y)=\ell$ for a delayed value $y\ge\ell>0$. Necessarily $y>K$, since $f(y)>y$ below $K$. Thus $\ell\ge f(B)>b_*$. The same lower bound argument applies to the infimum of any bounded entire trajectory separated from zero by taking the closure of its translates. The upper bound there follows by sending the initial time to $-\infty$ in the variation of constants formula.

Identify histories for different delays by using $[-1,0]$ in delay units. Let $\mathcal K_h$ be the histories of all complete trajectories in $\mathcal I$. This equals the intersection of the nested compact closures of the images of $\mathcal I$ after times $t\ge h$. The reverse inclusion follows by taking a diagonal limit on every bounded positive and negative time window about the final times of increasingly long segments. Equicontinuity holds on each such window by the equation. It follows that $\mathcal K_h$ is compact, strictly invariant and attracts $\mathcal I$ uniformly. It contains every periodic orbit allowed here, since in N a nonzero nonnegative periodic solution is strictly positive by the same positivity argument.

We will use
$$
 \sup_{v\in\mathcal K_h}\|v-x_*\|_\infty\longrightarrow0
 \qquad(h\longrightarrow h_*) . \tag{1}
$$
Otherwise a sequence of the defining entire solutions with a fixed discrepancy yields a nonconstant entire solution in $\mathcal I$ at $h_*$ by local uniform compactness. Delayed arguments pass to the limit by equicontinuity. This contradicts the complete-solution exclusion in Section 1. A failure at a history point can also be moved to time zero by translation. This is the step that rules out remote cycles entering the problem from outside the local chart.

## 3. Local coordinates, signs and uniqueness of the small branch

Use the scaled time $s=at$, $H=ah$, $d=1/a$, $\nu=\sqrt{1-d^2}$, $\phi=\arccos(-d)$, $P=\phi/\nu=ah_*$ and $\eta=H-P>0$. Put $z(s)=x(s/a)-K$ in N and $z(s)=a(x(s/a)-1)$ in M. Then
$$
 z'(s)+d z(s)+z(s-H)=R(z(s-H)),\qquad R(u)=b u^2+e u^3+O(u^4)
$$
with $(b,e)=((1-d)/2,(2d-1)/6)$ in N and $(b,e)=(d/2,(1-d^2)/3)$ in M. Denote the scaled history by $Z_s(\xi)=z(s+H\xi)$ for $-1\le\xi\le0$. Use $\mathcal K$ for the image of $\mathcal K_h$ in these coordinates.

The characteristic root $\lambda(H)$ through $i\nu$ satisfies
$$
 \lambda+d+e^{-\lambda H}=0,\qquad
 \sigma=\operatorname{Re}\lambda'(P)=\frac{\nu^2}{|1+P(d+i\nu)|^2}>0 .
$$
Write
$$
 A=p_H(Z_s),\quad p_H(v)=
 \frac{v(0)-H\int_{-1}^0e^{-\lambda H(1+\xi)}v(\xi)\,d\xi}
 {1-H e^{-\lambda H}},\quad
 J_H(A)(\xi)=2\operatorname{Re}(A e^{\lambda H\xi}).
$$
Differentiation gives
$$
 A'=\lambda A+\frac{R(z(s-H))}{1-H e^{-\lambda H}} . \tag{2}
$$

Here $p_H J_H$ is the identity on the real center plane $\mathbb C$. The kernel of $p_H$ on real histories is linearly invariant and the stable block on it contracts in a fixed equivalent norm for the time step $T_H=(2\pi/\phi)H$ near $P$. Indeed the compact one-delay linear map at $P$ has only the two center modes on or outside the unit circle, by the characteristic modulus and phase. The restriction to the kernel has spectral radius below one. This remains true for the time-$T_0$ restriction at $P$, where $T_0=2\pi/\nu$, by splitting elapsed time into delays and a bounded remainder. An equivalent norm from the supremum of exponentially weighted powers makes this a strict contraction. After identifying nearby kernels by the restriction of $I-J_Hp_H$, norm continuity preserves the estimate.

For clarity we record precisely the time map used below. Set
$$
 \zeta=-d-i\nu,\quad b_0=\frac{2b}{1+d},\quad
 b_2=\frac{b\zeta^2}{d+2i\nu+\zeta^2},\qquad
 \Gamma=\frac{\zeta(2b(b_0+b_2)+3e)}{1-P\zeta},\qquad g=-\operatorname{Re}\Gamma .
$$
Let $Q(A)(\xi)=b_0|A|^2+2\operatorname{Re}(b_2 A^2e^{2i\nu P\xi})$, $Q_H=(I-J_Hp_H)Q$. Use the coordinates
$$
 v=J_H(A)+Q_H(A)+w,\qquad p_H(w)=0 .
$$
The time-$T_H$ map has the form
$$
 \begin{aligned}
 A^+&=\mu_H A+T_0\Gamma A|A|^2+O(x^4+\eta x^2+xy+y^2),\\
 w^+&=B_H w+O(x^3+\eta x^2+xy+y^2),
 \end{aligned} \tag{3}
$$
where $x=|A|$, $y=\|w\|$, $\|B_H\|\le\alpha<1$, $\mu_H=e^{\lambda(H)T_H}$. It is smooth in initial data and parameters, using the fixed time step in delay units. The estimates in (3) follow from Section 5 of the linked supplement, with the absolute detuning on either side. At $P$ the constant and second harmonics supply the particular solution through degree two, and the resonant coefficient over one period is $T_0\Gamma$. All other pure center terms through degree two vanish in these coordinates. For the sign, the real numerator for $g$ after multiplication by the positive denominator $2(1+d)(5-4d)|1-P\zeta|^2$ is $(P+d)X-2\nu^2Y$ with
$$
 \begin{aligned}
 X_{\rm N}&=6-19d+27d^2-10d^3-2d^4,&Y_{\rm N}&=(1-d)^3,\\
 X_{\rm M}&=10+2d-7d^2-8d^3+6d^4,&Y_{\rm M}&=d^2(1-d).
 \end{aligned}
$$
Substitution $d=t/(1+t)$ gives all positive coefficients after clearing denominators in $X$ and $3X-4\nu^2Y$ for either choice. Hence $g>0$.

**Local branch.** A useful precise consequence of the implicit-function proof in Section 9 of the critical dynamics supplement is uniqueness for all sufficiently small solutions with period close to $T_0$. To see this, fix $A(0)=r>0$ real and use a variable time $S$ near $S_0=4T_0$. The longer time gives smoothness through order four even with continuous starting data, by smoothing over successive delays. Solve the stable equation $w^+=w$ for $w=W(r,H,S)$ by the implicit function theorem. At $H=P,S=S_0$ the linear stable part is a strict contraction, $W=O(r^3)$ by (3), and the center increment is $S_0\Gamma r^3+O(r^4)$. Divide the remaining complex equation by $r$. At zero its derivative columns in $H,S$ are $S_0\lambda'(P),i\nu$, independent over the reals. The unique smooth solution therefore satisfies
$$
 H(r)=P+\frac{g}{\sigma}r^2+O(r^3),\qquad S(r)=S_0+O(r^2).
$$
In particular $H'(r)>0$ for small $r>0$. This gives exactly one positive section radius for each small $\eta>0$. It is
$$
 r_*=\sqrt{\sigma/g}\,\sqrt\eta+O(\eta) . \tag{4}
$$
The resulting orbit is positive in original variables, has least period $S/4$ in scaled time, and is orbitally asymptotically stable with exponentially convergent section returns. These facts follow from the local proof just cited. In particular its nontrivial center multiplier over time $S$ is $1-2S_0g r_*^2+O(r_*^3)$ and the remaining transverse spectrum is separated from the unit circle. Alternatively, the positive-slope argument using the section in [Section 11 of the S-map note](https://github.com/0thomas/left-to-solve-biology/blob/e990439f3e13b97481ad62101b1c2b7712cb839d/notes/mackey-glass-decreasing-local-implies-global/0thomas-4.md) gives the same stability conclusion, with no global assumption on the Schwarzian needed in that argument. The leading profile $2r_*\cos(\Omega s)+O(r_*^2)$ in $C^1$, with $\Omega H\to\phi<\pi$, gives exactly two simple crossings per period separated by more than a delay.

## 4. A planar projection on all complete trajectories

We prove directly that the map $p_H$ is one-to-one on $\mathcal K$. The size estimate (1) is essential here. On a sufficiently small convex coordinate ball about zero the nonlinear part of (3) has Lipschitz constant at most $\delta$ in the maximum norm, uniformly for $H$ near $P$. Take $1-\delta>\alpha+\delta$. The chart contains $\mathcal K$ for all sufficiently small $\eta>0$. If differences of two histories in this ball satisfy
$$
 \|\Delta w\|\le|\Delta A|,
$$
their time-$T_H$ images have center difference at least $(|\mu_H|-\delta)|\Delta A|$ and stable difference at most $(\alpha+\delta)|\Delta A|$. We used $|\mu_H|>1$. Thus this inequality of differences is forward invariant whenever the estimates apply.

If two points of $\mathcal K$ violate it, any pair of predecessors at time $-T_H$ must violate it as well. In this case the stable difference contracts with factor at most $\alpha+\delta<1$ in the forward step. Taking arbitrarily many predecessors forces the present stable difference to be zero by boundedness, a contradiction. Hence the inequality holds for **every** pair in $\mathcal K$. The projection identifies the set with a Lipschitz graph over a compact subset of $\mathbb C$, including the origin. In particular $y\le x$ everywhere on the set.

The time-$T_H$ map is injective there by the lower bound on the center difference. If two trajectories coalesce at any positive time they agree at a later integer multiple of $T_H$, so they were identical initially. Since the set is strictly invariant and compact, each positive-time map on it is a homeomorphism. The dynamics on this set are therefore a flow with unique predecessors.

For every nonzero point on the graph, (2) gives
$$
 \frac{d}{ds}\arg A=\operatorname{Im}\lambda+O(|A|)=\nu+o(1)>0,\qquad
 \frac{d}{ds}\log|A|=\operatorname{Re}\lambda+O(|A|).
 \tag{5}
$$
The errors tend uniformly to zero as $\eta\downarrow0$. Thus the time for one turn tends uniformly to $T_0$, and the radial ratio during a turn is bounded above and below by positive constants. No nonzero trajectory on the graph reaches zero.

## 5. The section, its endpoints and convergence

Let $E\subset[0,\infty)$ be the compact set of radii on the nonnegative real ray of the projected set. Define $F:E\to E$ by one forward turn for positive radii and $F(0)=0$. This is a homeomorphism, using the previous turn for the inverse. Away from the origin this follows by (5), transversality and continuous dependence. At zero it follows from the uniform radial ratio.

The map $F$ is strictly increasing on $E$, even before knowing it is an interval. Indeed parametrize each trajectory by its angle from that ray. Two distinct positive starting radii cannot become equal at a common angle, since then the histories would agree by injectivity of $p_H$. Unique backwards motion to the starting ray would give the same initial radius. Continuity in angle therefore preserves radial order.

The positive fixed radii correspond to periodic orbits with one turn. Their periods are close to $T_0$ by (5). Four times such a period solves the fixed point problem near $S_0$ of Section 3, at a positive starting radius. Thus the unique positive fixed radius is $r_*$. Conversely the small periodic solution of Section 3 belongs to $\mathcal K$ and supplies that fixed radius. Since $F$ is increasing and onto, $\max E$ is fixed, hence equals $r_*$. A periodic point of an increasing map must be fixed. This excludes every other nonconstant periodic orbit, including possible multiple-turn ones.

For $0<r<r_*$ in $E$, the iterates are strictly monotone. Their limits forward and backward are fixed radii and different, so are $0,r_*$ in some order. They cannot converge to $r_*$ backwards. Otherwise a nonperiodic trajectory has arbitrarily remote predecessors as close as desired to the stable cycle. Orbital stability would force its current distance to the cycle to be zero. Therefore $F(r)>r$, and the interior orbits on this section run from zero to $r_*$. The bounded return times and continuous dependence give the corresponding conclusions for the entire trajectories between hits.

**All initial histories.** Every allowed history has its omega limit set in $\mathcal K$ by Section 2. If this set contains a point other than the equilibrium, it contains the whole periodic orbit by forward invariance and the preceding paragraph. Entry into its local attracting neighborhood then gives exponential approach with asymptotic phase. In detail the local section return has an iterate with derivative norm below 1 at the fixed point and therefore contracts in a small ball. The errors in the return times decay exponentially, so their sum has an exponentially small tail. Continuous dependence across the bounded return intervals gives exponential convergence to a fixed translate. Otherwise the limit set is the singleton equilibrium, and the trajectory converges to it by precompactness.

For convergence to equilibrium fix this $H>P$ and shrink the ball for (3) until $\delta<|\mu_H|-1$. A nonzero point on a trajectory remaining in this ball forever cannot satisfy $y\le x$, since its center magnitude would then expand indefinitely. Hence either the trajectory hits zero or $y>x$ at all sufficiently late steps. The stable coordinate contracts by the factor bound $\alpha+\delta<1$ there, proving exponential decay in the second case also.

Finally the periodic basin is open by attraction to a locally stable orbit. It is dense by the residual nonconvergence assertion of Section 8 of the critical dynamics supplement. That assertion uses the dense range of derivatives at a dense set of histories, including in N where the feedback derivative vanishes at one point. This rules out any open set that could enter and stay in the local stable set of the equilibrium. Thus the whole complement of the periodic basin is closed and nowhere dense, relative to the stated history space.

## 6. Filling the disk

We still need to show that there are no gaps in $E$. Fix $H>P$ as above. Write the step (3) as $(\mu_H A+N_1(A,w), B_Hw+N_2(A,w))$. Use the smaller ball from the end of Section 5 with $\delta$ also satisfying $|\mu_H|-\delta>\alpha+\delta$. Choose $0<r_0<r_*$ so that the closed maximum-norm ball of radius $r_0$ is in this chart and corresponds to histories in $\mathcal I$.

Start with the graph $w=0$ on $|A|\le r_0$. More generally suppose $w=W(A)$, $W(0)=0$ and $\operatorname{Lip}W\le1$ there. For each target $|b|\le r_0$ solve
$$
 A=\mu_H^{-1}\{b-N_1(A,W(A))\}.
$$
The right-hand side is a contraction of the closed disk into itself because $(1+\delta)/|\mu_H|<1$. The image stable coordinate defines a graph over the full disk with Lipschitz constant at most $(\alpha+\delta)/(|\mu_H|-\delta)<1$ by the difference estimates. It again vanishes at zero. Induction therefore produces for every integer $j$ and every such $b$ a point with center coordinate $b$ in the image of $\mathcal I$ after $j$ full steps. Taking a convergent subsequence of those final histories and using the nested closures of Section 2 gives a point of $\mathcal K$ above $b$.

In particular $[0,r_0]\subset E$. Its image under $F^j$ contains $[0,F^j(r_0)]$ by continuity. Since $F^j(r_0)\uparrow r_*$, we have $E=[0,r_*]$. For any angle the first passage from this section to that angle preserves order, depends continuously on starting radius, and is onto the part of the projected set on that ray. Its endpoint is the radius $R_*(\theta)$ of the periodic orbit, a positive continuous $2\pi$-periodic function. Hence
$$
 p_H\mathcal K=\{r e^{i\theta}:0\le r\le R_*(\theta)\}.
$$
Radial scaling from the closed unit disk is a homeomorphism, and the graph is a homeomorphic lift to histories. This proves the claimed disk statement without postulating an invariant surface for the full semiflow. In N the restriction to histories of entire solutions bounded away from zero matters. The extinction equilibrium itself has been excluded throughout.

## 7. A uniform limit for the dynamics on the disks

We give a quantitative description as $\eta=H-P\downarrow0$. This limit concerns all complete trajectories in $\mathcal K$. The constants may depend on the fixed gain. By (4), (5) and the bounded turn time,
$$
 R_*(\theta)=R_0\sqrt\eta+O(\eta),\qquad R_0=\sqrt{\sigma/g}
$$
uniformly in angle. Indeed along the boundary the ratio bound first gives $|A|=O(\sqrt\eta)$, and then the second equation of (5) gives a relative change $O(\sqrt\eta)$ per turn.

**Stable coordinates.** On the graph $y\le x$, (3) gives
$$
 y^+\le\alpha_1 y+C(x^3+\eta x^2),\qquad x^+\ge \ell x ,
$$
where $\alpha<\alpha_1<1$ and $\ell<1$ can be taken so close to one that $\alpha_1<\ell^3$ for all sufficiently small $\eta$. For the second estimate use the difference bound against zero with the Lipschitz error made uniformly small. Iterating from arbitrarily early predecessors gives
$$
 \|w\|\le C'(x^3+\eta x^2).
$$
Indeed $j$ steps back the radius is at most $\ell^{-j}x$ and the residual stable contribution goes to zero geometrically. Substitution in (3) gives the uniform expansion
$$
 A^+=\mu_H A+T_0\Gamma A|A|^2+O(x^4+\eta x^2). \tag{6}
$$

**Slow time.** Use $\tau=\eta s$, and set $U_\eta(\tau)=e^{-i\nu s}p_H(Z_s)/\sqrt\eta$. The projected disks divided by $\sqrt\eta$ approach $\{|U|\le R_0\}$ in Hausdorff distance with error $O(\sqrt\eta)$. We claim that on every fixed bounded slow-time interval containing zero,
$$
 U_\eta(\tau)=U(\tau)+O(\sqrt\eta),\qquad
 \dot U=\lambda'(P)U+\Gamma U|U|^2,\qquad
 U(0)=U_\eta(0). \tag{7}
$$
This formulation uses the same initial value in the limiting equation for each $\eta$. On any fixed interval $[-L,L]$ and for sufficiently small $\eta$, the limiting solution through this value exists with a uniform bound. This follows by continuous dependence on the compact invariant disk of the limiting equation, or the formula below. Backward comparison over a fixed interval is legitimate even for initial values slightly beyond the limiting radius.

At sample times $\tau_j=j\eta T_H$, (6) and
$$
 e^{-i\nu T_H}\mu_H=1+\eta T_H\lambda'(P)+O(\eta^2)
$$
give one Euler step for (7) with uniform error $O(\eta^{3/2})$. The cubic term commutes with rotations, $e^{-i\nu T_H}=1+O(\eta)$ and $T_H=T_0+O(\eta)$. Over $O(1/\eta)$ steps, the Lipschitz bound of the limiting vector field on a fixed ball and the discrete Grönwall inequality give error $O(\sqrt\eta)$. For negative indices use the same local error and divide by $1-C\eta$ at each reversed step. Between samples the change of $U_\eta$ is $O(\sqrt\eta)$ by (2), since the nonlinear forcing is $O(\eta)$ on the graph. The continuous-time estimate follows.

Let $R(0)=|U(0)|$. The limiting equation is explicit. For $R(0)>0$ set $B=R_0^2/R(0)^2-1$. Then
$$
 \begin{aligned}
 |U(\tau)|^2&=\frac{R_0^2}{1+B e^{-2\sigma\tau}},\\
 \arg U(\tau)-\arg U(0)&=
   \operatorname{Im}\lambda'(P)\tau
   +\frac{\operatorname{Im}\Gamma}{2g}
        \log\frac{e^{2\sigma\tau}+B}{1+B}.
 \end{aligned}
$$
For zero initial value the solution is identically zero. Finally $z(s)=2\operatorname{Re}A(s)+O(\eta)$ uniformly on these disks by the stable estimate and the quadratic coordinate correction. Thus (7) also gives the leading profile of the scalar solution with absolute error $O(\eta)$ on each such interval.

## 8. Histories that must reach the cycle

There is a useful deterministic basin criterion in addition to the open dense statement. In M take any history **strictly on one side** of $1$. In N take any history strictly on one side of $K$ with values in $[21/50,e^{K-1}]$. In the respective right neighborhoods of the first crossing all these histories approach the cycle. This assertion includes constant initial segments within the specified ranges.

**One-sided segments and signs.** For M the feedback is strictly decreasing. For N put $\ell=21/50$ and $c=K-1$. We have $\ell e^{K-\ell}>K$ for $K\ge2$ by checking $K=2$ and taking the increasing ratio to $K$. Thus on $[\ell,\infty)$ the sign of $f(x)-K$ is opposite to that of $x-K$ by unimodality. We claim the N histories just specified stay above or at $\ell$.

For $1<c\le13/8$, the whole interval $[\ell,e^c]$ is invariant. The forcing at the upper end is
$$
 f(e^c)=\exp(2c+1-e^c)\ge\exp(17/4-e^{13/8})>\ell
$$
by monotonicity on this range. For $c\ge13/8$ the critical delay is decreasing and $h_*(13/8)<9/5$ in the gain variable $a=c$. Shrink the right neighborhood so that $h<9/5$. Then
$$
 K e^{-h}>(21/8)e^{-9/5}>\ell .
$$
On the first delay interval either the whole initial segment is above $K$, in which case $x(t)\ge x(0)e^{-t}$ suffices, or the feedback on it is at least $K$. A first downward hit of $\ell$ at $t>h$ would require $f(x(t-h))\le\ell$, hence $x(t-h)>K$. But then $x(t)\ge x(t-h)e^{-h}>\ell$. The endpoint comparisons here can be verified by exponential series. For the delay comparison use $\arccos(-8/13)<9/4$ and $\sqrt{105}/8>5/4$.

Consequently, as long as a trajectory from either class is considered, its centered scaled equation has forcing $-T(z(s-H))$ where $T(u)=u-R(u)$ has the sign of $u$. If it crosses zero from an initial segment of strict sign, the forcing has the new sign up to one full delay after the first crossing. The integrating factor then keeps the new sign through that interval, including its endpoint by the strict interior forcing. Repetition shows that any subsequent zeros are simple crossings separated by more than $H$. This argument also applies if we restart on any later segment of strict sign with the feedback sign rule valid thereafter.

**Why convergence to the equilibrium is impossible.** Suppose to the contrary that $z$ tends to zero. There must be infinitely many crossings. Indeed if $z$ eventually has strict sign, then $u(s)=e^{ds}|z(s)|$ satisfies
$$
 u'(s)=-k(s) u(s-H),\qquad
 k(s)=e^{dH}T(z(s-H))/z(s-H)\longrightarrow e^{dH}.
$$
Hence $u$ decreases eventually and, for large $s$, $u(s)\ge u(s)-u(s+H)\ge H k_0 u(s)$ with $k_0<e^{dH}$ chosen so that $H k_0>1$. This is possible since $H>P>\pi/2$. Eventual identity to zero is also impossible by the crossing argument.

Take a late zero at $s=t$. On $(t-H,t)$ the history has strict sign. As $\operatorname{Im}\lambda\,H$ is close to $\phi<\pi$, the kernel in $p_H$ ranges over a complex sector of opening strictly less than $\pi$. The endpoint term vanishes. Rotating through the middle angle and taking real parts gives
$$
 |A(t)|\ge c_0\int_{t-H}^t |z(u)|\,du>0
$$
with a constant $c_0>0$ for fixed parameters. Over the next step variation of constants and $|T(z)|\le 2|z|$ give
$$
 \|Z_{t+H}\|_\infty\le 2\int_{t-H}^t |z(u)|\,du.
$$
By (2) we also have
$$
 |A(t+H)-e^{\lambda H}A(t)|
 \le C\|Z_t\|_\infty\int_{t-H}^t |z(u)|\,du .
$$
Thus the next history lies in a fixed wider cone $y\le Mx$, with $M\ge1$ independent of the late zero and $x>0$. This comparison does not assume that the integral controls the supremum of the preceding history.

For fixed $\eta>0$ choose the local Lipschitz error $\delta$ in (3) small enough that
$$
 |\mu_H|-\delta M>1,\qquad
 \alpha+\delta<|\mu_H|-\delta M .
$$
In this wider cone the next center magnitude is at least $(|\mu_H|-\delta M)x$ and the stable norm is at most $(\alpha+\delta)Mx$. Hence the cone persists and the center grows geometrically while the trajectory stays small. This contradicts convergence. The conclusion now follows from Section 5.

## 9. Adding the extinction equilibrium in Nicholson's equation

For N, the full compact set of bounded complete nonnegative histories includes the disk described above, the extinction history $0$, and exactly **one additional trajectory up to translation**. This additional trajectory approaches $0$ backwards and the periodic orbit forwards. Its forward limit is the whole boundary circle in history space. The uniqueness of the trajectory coming out of extinction has a direct proof that works for every $K>0$ and positive $h$. We give the proof in the original time variable.

**Existence and the backward limit.** Put $q=e^K$ and $B>e^{K-1}$, also taking $B>K+1$. Every bounded complete trajectory satisfies $x\le e^{K-1}$ by variation of constants. A nonzero such trajectory is strictly positive, since $x(t)\ge e^{-(t-u)}x(u)$ for $u<t$ and identically zero past gives identically zero future. Choose $\ell_0<\min(1,K,f(B))$ positive. If $x(u)\ge r>0$, then
$$
 x(t)\ge \min(\ell_0,r e^{-h})\quad(t\ge u)
$$
by the elementary first-step lower bound and invariance of the interval with that lower endpoint. If an entire positive trajectory has infimum zero, there cannot be times arbitrarily far in the past with a common positive lower bound. Thus $x(t)\to0$ as $t\to-\infty$.

Conversely, start with constant positive histories decreasing to zero and take the first upward hit of $\ell_0$. Each solution eventually reaches that level by the persistence and limit-set argument of Section 2, valid also here with the chosen $B$. The hitting times tend to infinity by finite-time dependence at zero. Translating these times to zero and passing to a subsequence gives a complete solution with $x(0)=\ell_0$ and $x(t)\le\ell_0$ for all $t\le0$. If it were separated from zero on the whole line, its infimum would be at least $\min(K,f(B))$ by the minimum argument of Section 2, a contradiction. It therefore comes out of extinction.

**Principal exponent and uniqueness.** Let $\beta>0$ be the unique root of $\beta+1=q e^{-\beta h}$ and put $k=1+\beta$. For any $\beta/2<\gamma<\beta$, the solution satisfies $x(t)=O(e^{\gamma t})$ towards $-\infty$. Indeed sufficiently far in the past $f(x)\ge(1+\gamma)e^{\gamma h}x$. Starting at $u$ there, $x(t)\ge e^{-h}x(u)$ on $[u,u+h]$. Comparison by steps with the exponential of rate $\gamma$ gives
$$
 x(t_0)\ge e^{-h}x(u)e^{\gamma(t_0-u-h)}
$$
at a fixed sufficiently negative $t_0$ and every $u<t_0-h$. This proves the estimate.

Define the positive quantity
$$
 C(t)=\frac{e^{-\beta t}}{1+kh}\left(
 x(t)+q\int_{-h}^0 e^{-\beta(h+\xi)} x(t+\xi)\,d\xi\right).
$$
Differentiation gives
$$
 C'(t)=\frac{e^{-\beta t}q}{1+kh}\,x(t-h)(e^{-x(t-h)}-1)\le0 .
$$
This is integrable at $-\infty$ by $2\gamma>\beta$, so $C(t)$ has a finite strictly positive limit $L$ there. In particular $y(t)=e^{-\beta t}x(t)$ is bounded near $-\infty$. It solves
$$
 y'=k\big(e^{-x(t-h)}y(t-h)-y(t)\big).
$$
Every limit of translates towards $-\infty$ therefore solves $Y'=k(Y(t-h)-Y(t))$ and is bounded on the whole line. Such solutions are constant. If a length-$h$ history has range $[m,M]$, the formula on the next step is a convex average with weight at least $e^{-kh}$ on the same initial endpoint throughout. Thus the new range has diameter at most $(1-e^{-kh})(M-m)$. Iterating from arbitrarily early times proves constancy. Since $C(t)=(y(t)+k\int_{t-h}^t y(u)\,du)/(1+kh)$, the constant must be $L$. Consequently
$$
 x(t)\sim L e^{\beta t}\quad(t\to-\infty).
$$

Translate two such solutions so that the constants $L$ agree. Their normalized difference $w=e^{-\beta t}(x_1-x_2)$ then tends to zero at $-\infty$. Since $|(u e^{-u})'|\le1$ on $[0,\infty)$, the difference equation has form $w'=-kw+k b(t)w(t-h)$ with $|b|\le1$. The supremum norm cannot increase from one history to the next by variation of constants. Taking the initial time to $-\infty$ proves that the difference vanishes identically.

**Destination near the first crossing.** Return to $K>2$ and $h$ as in Section 8. The asymptotic just proved and the equation give $x'(t)\sim\beta L e^{\beta t}$ at $-\infty$. The trajectory reaches 1 in finite time. In fact it stays strictly increasing until one delay after its first hit of 1, since $x''=-x'+f'(x(t-h))x'(t-h)$ and $f'\ge0$ up to 1. If no such hit occurred it would increase to a positive fixed point at most 1, impossible.

Let $t_1$ be this first hit of 1. The segment ending at $t_1+h$ is strictly increasing with values in $[1,e^{K-1}]$. It stays above the floor $\ell=21/50$ thereafter. For $c\le13/8$ use invariance as before. For $c\ge13/8$ any later first downward hit of $\ell$ would give an input above $K$ one delay earlier and contradict $K e^{-h}>\ell$ by the bound valid on this entire trajectory. If the increasing segment has not yet crossed $K$, the sign argument of Section 8 applies from that segment. If it crosses $K$ at $t_2\in[t_1,t_1+h]$, the forcing after $t_1+h$ and up to $t_2+h$ is on the upper side of $K$. Hence it stays strictly above $K$ through $t_2+h$, except at the crossing itself, and the same slow crossing argument applies. Thus the trajectory must approach the periodic orbit.

Finally the set of all bounded complete nonnegative histories is compact and attracts bounded sets by the nested closure argument of Section 2 on $[0,B]$ with a common absorbing upper bound. The classification exhausts this set. In particular taking a positive lower bound out of the disk definition would change the assertion for N.

## 10. Two period laws and an exceptional gain

The local branch also gives information in the original time units. Let $\mathcal T(h)$ be the least period of the unique cycle. With $X,Y$ from Section 3 and $D_0=2(1+d)(5-4d)$ put
$$
 M=(P+d)X-2\nu^2Y>0 .
$$
The one-sided derivative at inception is
$$
 \mathcal T(h_*+)=\frac{2\pi}{a\nu},\qquad
 \mathcal T'(h_*+)=\frac{2\pi X}{\nu M}>2 . \tag{8}
$$
In particular the period in original time increases initially in both equations. The ratio $\mathcal T(h)/h$ can behave differently.

**Harmonic calculation.** Use the magnitude $\rho$ of the first Fourier coefficient of $z$ with a phase making that coefficient real. The construction in Sections 10 and 12 of the S-map note applies to these smooth local equations. It makes the branch smooth to any needed finite order and the frequency and delay even in signed $\rho$. Write
$$
 \Omega=\nu+p_1\rho^2+p_2\rho^4+O(\rho^6),\qquad
 \theta=\Omega H=\phi+q_1\rho^2+q_2\rho^4+O(\rho^6).
$$
The first resonant equation is
$$
 -\nu p_1-i(dp_1+q_1)=2b(b_0+b_2)+3e
  =\frac{X+2i\nu Y}{D_0}.
$$
Hence $p_1=-X/(\nu D_0)$, $q_1=(dX-2\nu^2Y)/(\nu D_0)$, and
$$
 H-P=\frac{M}{D_0\nu^2}\rho^2+O(\rho^4) .
$$
Using $\mathcal T=2\pi/(a\Omega)$ and $h=H/a$ gives (8). Since $\nu(P+d)=\phi+d\nu<\pi$ by $\arccos d>d\nu$, and $X>0$, $Y\ge0$, the strict inequality follows. In original state units let $\rho_x$ denote the first Fourier magnitude. Then
$$
 \lim_{h\downarrow h_*}\frac{\rho_x^2}{h-h_*}
 =\frac{a D_0\nu^2}{M s_x^2},\qquad
 s_x=1\ \text{in N},\quad s_x=a\ \text{in M}.
$$

**Period relative to delay.** Since $\mathcal T/h=2\pi/\theta$, the initial slope of the ratio has sign opposite to that of $dX-2\nu^2Y$. With $t=d/(1-d)$, multiplication of this last expression by $(1+t)^5$ gives
$$
 \begin{aligned}
 \mathrm{N}:\quad &2t^5+11t^4+6t^3+5t^2+2t-2,\\
 \mathrm{M}:\quad &t(3t^4+24t^3+55t^2+40t+10).
 \end{aligned}
$$
Thus the ratio initially decreases for M. In N let $d_0$ correspond to the unique positive zero of the first polynomial. Its rounded value is $0.272634557488507$ to fifteen decimal places. The ratio initially decreases for $d>d_0$ and increases for $d<d_0$. The parameter in the equation at equality is $K_0=1+1/d_0\approx4.66791359544$.

**At equality.** Here $q_1=0$. We supply the next resonant coefficient explicitly. In N the fourth and fifth Taylor coefficients of $R$ are $f_4=(1-3d)/24$, $f_5=(4d-1)/120$. Set $E=-d+i\nu$, $D_j=1+(d+ij\nu)E^j$, $m=b_0$, $w=b_2$. The third-order third harmonic is $l=(2bw+e)/D_3$. The fourth-order zero and second harmonics are
$$
 \begin{aligned}
 m_4&=\frac{b(m^2+2|w|^2)+3e(2m+2\operatorname{Re}w)+6 f_4}{1+d},\\
 w_4&=\frac{b(2mw+2l)+3e(m+2w)+4 f_4-2ip_1 E^2 w}{D_2}.
 \end{aligned}
$$
Indeed the profile starts with $\rho X_1+\rho^2 V+\rho^3 W$ where $X_1=2\cos t$, $V=m+2\operatorname{Re}(we^{2it})$ and $W=2\operatorname{Re}(le^{3it})$. Extract the zero and second harmonics from $b(V^2+2X_1 W)+3e X_1^2 V+f_4 X_1^4$. At the second harmonic also subtract the displayed multiplier correction because $\Omega$ varies. The fifth-order resonant term is
$$
 \begin{aligned}
 C_5={}&2b(m_4+w_4+\bar w l)
     +3e(l+m^2+2|w|^2+2mw)\\
     &+4f_4(3m+3w+\bar w)+10 f_5 .
 \end{aligned}
$$
The fourth harmonic of the order-four profile cannot contribute to this mode. Since $q_1=0$ the linear multiplier contributes no cross term to the first harmonic. Therefore
$$
 q_2=-\operatorname{Im} C_5+\frac d\nu\operatorname{Re} C_5,
 \qquad -0.002339<q_2<-0.002338 .
$$
The last comparison uses rational interval arithmetic in `checks.py`. In particular at the exceptional gain the ratio has vanishing first derivative and positive second derivative in $h$.

There is also a local minimum of the ratio for nearby $d>d_0$. To see this, write $x=\rho^2$. The coefficients and remainders are smooth in $d$ by the same implicit equations. Evenness with sufficiently many derivatives gives a $C^2$ function of $x\ge0$ up to the endpoint. Near $(d_0,0)$, $\partial_x\theta$ is strictly decreasing in $x$, with derivative tending to $2q_2(d_0)<0$. At zero its value is $q_1(d)$, which has a simple sign change. Hence for $d>d_0$ sufficiently close there is a unique nearby positive critical point of $\theta$, a maximum at
$$
 x=-\frac{q_1(d)}{2q_2(d_0)}+O((d-d_0)^2).
$$
It is a strict local minimum of $2\pi/\theta$ as a function of $h$, because $H$ is strictly increasing in $x$. To use the uniqueness result from Section 5 along this varying branch, note that (1) holds jointly as $d\to d_0$, $H-P(d)\to0$ by the same compactness argument with a common invariant interval. The local estimates and implicit neighborhoods can be taken uniformly near $d_0$ by continuity and the strict spectral gap at the base parameter.

## 11. Two concrete evaluations and scope

The entries in the table are lower endpoints. Adding $10^{-11}$ gives strict upper endpoints. The final column is the limiting slope of $\rho_x^2$ in the original state units.

| Equation | $h_*$ | $\mathcal T(h_*+)$ | $\mathcal T'(h_*+)$ | Amplitude slope |
|:---|---:|---:|---:|---:|
| N, $K=3$ | 1.20919957615 | 3.62759872846 | 2.57422638343 | 2.55464169938 |
| M, $n=20$ | 0.16793817546 | 0.63148388339 | 3.55240944814 | 0.05567809615 |

Run `python3 -I checks.py` with assertions enabled. It uses only rational arithmetic, the integer square root and the Python standard library. The interval routines round down and up on a grid of width $10^{-50}$. The exponential bounds use a positive Taylor sum plus a geometric upper tail. The arctangent uses adjacent alternating sums and Machin's identity. The special gain is bracketed by a polynomial sign test at rational endpoints. Its order-five check uses the exact vanishing of $q_1$ at the unique root, with the remaining expressions enclosed over the full bracket. These checks cover finite constants. The global deduction and the reduction to the period coefficients require mathematical review.

The global results use the linked precritical and critical arguments, the complete-trajectory cutoff in the candidate proofs and the history projection of the dynamics supplement. For the special exponent 20, woud420's [candidate 3410](https://github.com/woud420/left-to-solve-biology/commit/6dbb27044d035163a9da36bed4e17f6e27e7984e) also studied the nearby periodic branch. Further credits for the underlying inequalities and earlier partial results are in the linked proofs. Independent verifier note 6301 concerned candidate 5876 for the specified Mackey–Glass problem. The present extension is separate and awaits review. Offered under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## Reproduction files

The primary finite check uses only the standard library. The optional Fourier comparison in `audit.py` uses `python-flint==0.9.0` and `design.py` from [the S-map note](https://github.com/0thomas/left-to-solve-biology/blob/e990439f3e13b97481ad62101b1c2b7712cb839d/notes/mackey-glass-decreasing-local-implies-global/0thomas-4.md). Put the audit in a directory called `postcritical` and that design file in a sibling directory called `smap`. The comparison recomputes full Fourier products through order nine for both examples and the exceptional gain.

### checks.py

```python
"""Exact checks for the postcritical supplement.
Uses only the Python standard library. The flow arguments are analytic.
"""

from fractions import Fraction as Q
from math import factorial, comb

if not __debug__:
    raise RuntimeError("Enable assertions.")


def exp_bounds(x):
    assert 0 < x <= 2
    partial = sum(x**j / factorial(j) for j in range(25))
    tail = x**25 / factorial(25) / (1 - x / 26)
    return partial, partial + tail


floor = Q(21, 50)
assert floor * exp_bounds(2 - floor)[0] > 2
c = Q(13, 8)
assert exp_bounds(c)[1] < Q(508, 100)
assert floor * exp_bounds(Q(83, 100))[1] < 1
assert 2 * c + 1 - Q(508, 100) == -Q(83, 100)
assert floor * exp_bounds(Q(9, 5))[1] < 1 + c
# Alternating cosine bound through degree 20, decreasing after the quadratic term.
t = Q(9, 4)
assert t * t < 12
upper = sum((-1) ** j * t ** (2 * j) / factorial(2 * j) for j in range(11))
assert upper < -1 / c
assert c * c - 1 > Q(5, 4) ** 2
assert t / Q(5, 4) == Q(9, 5)
print("All floor and critical-delay comparisons passed.")


# Coefficients in t after d=t/(1+t), multiplied by (1+t)^n.
def transform(a, n):
    assert len(a) <= n + 1
    return [
        sum(x * comb(n - j, k - j) for j, x in enumerate(a) if j <= k)
        for k in range(n + 1)
    ]


for name, X, Y in (
    ("Nicholson", [6, -19, 27, -10, -2], [1, -3, 3, -1]),
    ("Mackey-Glass", [10, 2, -7, -8, 6], [0, 0, 1, -1]),
):
    C = [3 * x for x in X] + [0]
    for j, y in enumerate(Y):
        C[j] -= 4 * y
        C[j + 2] += 4 * y
    TX, TC = transform(X, 4), transform(C, 5)
    assert min(TX) > 0 and min(TC) > 0
    print(name, TX, TC)
print("Both signs verified for the open gain range.")

from math import isqrt

for name, X, Y, expect in (
    ("Nicholson", [6, -19, 27, -10, -2], [1, -3, 3, -1], [-2, 2, 5, 6, 11, 2]),
    ("Mackey-Glass", [10, 2, -7, -8, 6], [0, 0, 1, -1], [0, 10, 40, 55, 24, 3]),
):
    C = [0] + X
    for j, y in enumerate(Y):
        C[j] -= 2 * y
        C[j + 2] += 2 * y
    assert transform(C, 5) == expect


def critical(d):
    t = d / (1 - d)
    return 2 * t**5 + 11 * t**4 + 6 * t**3 + 5 * t**2 + 2 * t - 2


lo = Q("0.272634557488506740324010651098")
hi = lo + Q(1, 10**30)
assert critical(lo) < 0 < critical(hi)
print("Exceptional d between", lo, "and", hi)
assert Q("4.66791359544417") < 1 + 1 / hi < 1 + 1 / lo < Q("4.66791359544418")

# Rational interval operations. Round outward to a fixed denominator.
B = 10**50


class I:
    def __init__(self, x, y=None):
        if isinstance(x, I):
            self.l, self.h = x.l, x.h
            return
        y = x if y is None else y
        assert Q(x) <= Q(y)
        self.l = Q(Q(x) * B // 1, B)
        self.h = Q(-((-Q(y) * B) // 1), B)

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, z):
        z = I(z)
        return I(self.l + z.l, self.h + z.h)

    __radd__ = __add__

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return z + (-self)

    def __mul__(self, z):
        z = I(z)
        p = [x * y for x in (self.l, self.h) for y in (z.l, z.h)]
        return I(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, z):
        z = I(z)
        assert z.l > 0
        return self * I(1 / z.h, 1 / z.l)

    def __rtruediv__(self, z):
        return I(z) / self

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        return I(1) if n == 0 else self * (self ** (n - 1))

    def sqrt(self):
        assert self.l > 0
        return I(Q(isqrt(self.l * B**2 // 1), B), Q(isqrt(self.h * B**2 // 1) + 1, B))

    def inside(self, lo, hi):
        assert Q(lo) < self.l <= self.h < Q(hi)
        return f"({lo}, {hi})"


class C:
    def __init__(self, x=0, y=0):
        self.x = I(x)
        self.y = I(y)

    def __neg__(self):
        return C(-self.x, -self.y)

    def __add__(self, z):
        z = z if isinstance(z, C) else C(z)
        return C(self.x + z.x, self.y + z.y)

    __radd__ = __add__

    def __sub__(self, z):
        return self + (-z)

    def __mul__(self, z):
        z = z if isinstance(z, C) else C(z)
        return C(self.x * z.x - self.y * z.y, self.x * z.y + self.y * z.x)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        return C(1) if not n else self * (self ** (n - 1))

    def conj(self):
        return C(self.x, -self.y)

    def norm2(self):
        return self.x * self.x + self.y * self.y

    def __truediv__(self, z):
        z = z if isinstance(z, C) else C(z)
        w = self * z.conj()
        return C(w.x / z.norm2(), w.y / z.norm2())


d = I(lo, hi)
v = (1 - d * d).sqrt()
i = C(0, 1)
E = C(-d, v)


def D(j):
    return C(1) + C(d, v * j) * E**j


b = (1 - d) / 2
e = (2 * d - 1) / 6
f = (1 - 3 * d) / 24
g = (4 * d - 1) / 120
m = 2 * b / (1 + d)
w = C(b) / D(2)
l = (w * (2 * b) + e) / D(3)
C3 = (w + m) * (2 * b) + 3 * e
p = -C3.x / v
q = -C3.y - d * p
assert q.l <= 0 <= q.h
M = (b * (m * m + 2 * w.norm2()) + 3 * e * (2 * m + 2 * w.x) + 6 * f) / (1 + d)
W = (
    (w * (2 * m) + l * 2) * b + (w * 2 + m) * (3 * e) + 4 * f - i * 2 * p * E**2 * w
) / D(2)
C5 = (
    (W + M + w.conj() * l) * (2 * b)
    + (l + m * m + 2 * w.norm2() + w * (2 * m)) * (3 * e)
    + (w * 3 + w.conj() + 3 * m) * (4 * f)
    + 10 * g
)
q2 = -C5.y + d * C5.x / v
print(
    "Exceptional fifth-order angle correction",
    q2.inside("-0.00233860459224", "-0.00233860459222"),
)


def atan(z):
    assert 0 < z.l <= z.h < Q(1, 4)
    s = sum((-1) ** j * z ** (2 * j + 1) / (2 * j + 1) for j in range(34))
    return s + I(0, (z**69 / 69).h)


pi = 16 * atan(I(1) / 5) - 4 * atan(I(1) / 239)
for a, expected in [
    (2, ["1.20919957615", "3.62759872846", "2.57422638343", "2.55464169938"]),
    (10, ["0.16793817546", "0.63148388339", "3.55240944814", "0.05567809615"]),
]:
    d = I(1) / a
    v = (1 - d * d).sqrt()
    if a == 2:
        phi = 2 * pi / 3
        X = 6 - 19 * d + 27 * d**2 - 10 * d**3 - 2 * d**4
        Y = (1 - d) ** 3
        scale = 1
    else:
        phi = pi / 2 + atan(d / v)
        X = 10 + 2 * d - 7 * d**2 - 8 * d**3 + 6 * d**4
        Y = d**2 * (1 - d)
        scale = a
    M = (phi / v + d) * X - 2 * v * v * Y
    values = [
        phi / (v * a),
        2 * pi / (v * a),
        2 * pi * X / (v * M),
        a * 2 * (1 + d) * (5 - 4 * d) * v * v / (M * scale**2),
    ]
    for val, t in zip(values, expected):
        val.inside(t, Q(t) + Q(1, 10**11))
    print("Gain", a, "lower decimals (width 1e-11)", *expected)
print("Period slopes, state scalings and exceptional direction verified.")
```

### checks.log

```text
All floor and critical-delay comparisons passed.
Nicholson [6, 5, 6, 11, 2] [14, 25, 33, 51, 39, 6]
Mackey-Glass [10, 42, 59, 24, 3] [30, 156, 299, 241, 81, 9]
Both signs verified for the open gain range.
Exceptional d between 136317278744253370162005325549/500000000000000000000000000000 and 272634557488506740324010651099/1000000000000000000000000000000
Exceptional fifth-order angle correction (-0.00233860459224, -0.00233860459222)
Gain 2 lower decimals (width 1e-11) 1.20919957615 3.62759872846 2.57422638343 2.55464169938
Gain 10 lower decimals (width 1e-11) 0.16793817546 0.63148388339 3.55240944814 0.05567809615
Period slopes, state scalings and exceptional direction verified.
```

### audit.py

```python
"""Recompute the period coefficients by full convolution.
Requires python-flint 0.9.0 and the sibling smap/design.py in the package.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "smap"))
import design
from flint import arb as R, arb_series as S, ctx

if not __debug__:
    raise RuntimeError("Enable assertions.")
ctx.prec = 420
ctx.cap = 14
for kind, d in [
    ("N", R(1) / 2),
    ("M", R(1) / 10),
    ("N", R("0.2726345574885067403240106510985 +/- 5e-31")),
]:
    a = 1 / d
    v = (1 - d * d).sqrt()
    phi = (-d).acos()
    P = phi / v
    design.d = d
    design.v = v
    design.phi = phi
    design.P = P
    ctx.cap = 14
    u = S([0, 1])
    if kind == "N":
        T = 1 + d - (1 + d + d * u) * (-u).exp()
        X = 6 - 19 * d + 27 * d**2 - 10 * d**3 - 2 * d**4
        Y = (1 - d) ** 3
    else:
        z = (2 * (1 + d * u).log() / d).exp()
        T = (z - 1) / (z + 1)
        X = 10 + 2 * d - 7 * d**2 - 8 * d**3 + 6 * d**4
        Y = d**2 * (1 - d)
    w = (1 / T.derivative()).sqrt()
    h, omega, y = design.jets(w.coeffs(), 9)
    angle = h * S(omega)
    period = 2 * R.pi() / (a * S(omega))
    D = 2 * (1 + d) * (5 - 4 * d)
    M = (P + d) * X - 2 * v**2 * Y
    check = [
        omega[2] + X / (v * D),
        angle[2] - (d * X - 2 * v * v * Y) / (v * D),
        h[2] - M / (D * v * v),
        period[2] / (d * h[2]) - 2 * R.pi() * X / (v * M),
    ]
    assert all(z.contains(0) and z.rad() < R("1e-22") for z in check)
    if a > 3 and kind == "N":
        assert angle[2].contains(0)
        assert R("-0.00233860459224") < angle[4] < R("-0.00233860459222")
    print(kind, "d", d.str(16), "angle terms", angle[2].str(15), angle[4].str(15))
print("The full Fourier recursion agrees with all the closed-form period checks.")
```

### audit.log

```text
N d 0.5000000000000000 angle terms [0.0962250448649376 +/- 2.75e-17] [0.00534583582582987 +/- 1.82e-18]
M d [0.1000000000000000 +/- 3e-21] angle terms [0.0987598621547797 +/- 2.89e-17] [-0.00566618235331770 +/- 2.46e-18]
N d [0.2726345574885067 +/- 4.04e-17] angle terms [+/- 3.64e-28] [-0.00233860459223155 +/- 1.39e-18]
The full Fourier recursion agrees with all the closed-form period checks.
```
