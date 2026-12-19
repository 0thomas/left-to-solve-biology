# Exactly five limit cycles for one Leslie–Holling III system

Take the following parameters in the notation of the problem.

$$
(r,K,m_{\rm model},a,b,s,h_{\rm model})=
\left(1,5,\frac{277676}{60475},\frac{1250000}{152397},
-\frac{2638588}{761985},\frac{803770667}{10^9},1\right).
$$

The computer-assisted claim is **exactly five periodic orbits in the open quadrant**. All five are hyperbolic. Two attract and three repel. This answers the five-cycle target for this example. The maximum over parameters and the three-attractor question remain open here.

Run `python3 -I run.py` with Python 3.12 and assertions enabled. It uses only the standard library. The last line encloses the count by `["5","5"]`. The logs also give outward bounds on the natural logarithm of each nontrivial characteristic multiplier.

## Where the five cycles are

Put $k=1/5$, $A=0.59$, $B=1.0332$. Decimals here are rational. The first cycle surrounds $(A,A)$ alone. Its section is $x=y$ with $A<x<1$ and the table gives $u=x-1$. The other four surround all three equilibria. Their section is $x=1$, $y>1$ and the table gives $q=y-1$.

| Cycle | Section center | $10^9\log(\text{multiplier})$ | Stability |
| --- | ---: | ---: | --- |
| Left | −0.017182108186906345 | [1410360554, 1410360555] | repelling |
| Outer 1 | 0.00005074357332501 | [1468690, 1468691] | repelling |
| Outer 2 | 0.00010549891170508 | [−779287, −779286] | attracting |
| Outer 3 | 0.00061113886222026 | [778677, 778679] | repelling |
| Outer 4 | 0.00081123726039419 | [−1200819, −1200818] | attracting |

For the exact brackets, truncate each center toward zero to a multiple of $1/S$, $S=2^{132}$, then add and subtract $\lfloor S/10^{17}\rfloor/S$. The endpoint tests and the enclosures over **whole brackets** in `isolate` suffice for the lower bound and stability. The comparison arguments and the full coverage in `outer_count` give the upper bound.

## Field and possible locations

Write $m=m_{\rm model}/a=(1-k)(1-kA)(1-kB)$ and

$$
D=x^2+(bx+1)/a,\quad M=mx^2,\quad R_0=1-kx,\quad
P=R_0D-M=-k(x-A)(x-1)(x-B),\quad R=M-sD.
$$

Here $a=1/(kAB)$, $b=k-1-1/A-1/B$ and $b^2<4a$, so $D>0$. Use $u=x-1$, $z=1-y/x=Cv$, $C=1/16$. Multiply the original field by $D$, equivalently by $x(ax^2+bx+1)$ and then $1/(ax)$. Both factors are positive on the verified domain $x>0$, $v<16$. The resulting field and its divergence are

$$
F=(f,g)=\big(x(P+CMv),(1-Cv)(16P+Rv)\big),\qquad
\theta=xP'+R+C(3M-2R)v.
$$

`check_shape` verifies the polynomial identities used to store $P,R,M$ in powers of $u$. On $v=0$ the determinant of the linearization at a root of $P$ is $-xsDP'$. Thus $A$ and $B$ have index $+1$ and $1$ is a saddle of index $-1$. The trace at $A$ is strictly negative.

On a cycle the maximum of $x$ is less than $K$ by the original prey equation. The maximum of $y$ occurs at $y=x$ and is also less than $K$. At $x=1$, the sign of $f$ equals the sign of $v$. A periodic orbit meeting that line crosses it once on each side of the saddle. Indeed, the intersections are transverse and the crossing directions of a simple closed curve alternate along a line. Such a cycle contains the saddle and by the index sum must contain both remaining equilibria. Otherwise a cycle lies entirely on one side and surrounds that side's equilibrium.

### No cycle on the right alone

Use $p(x)=M/D$ in the original time. Put $Z=x/y$ and $\Phi=W(x)+Z-\log Z$ with

$$
W'=\frac{(p-R_0)\big(p(s-R_0)+sR_0\big)}{xpR_0^2}.
$$

Differentiating gives

$$
\dot\Phi=-\frac{s(p-R_0)^2}{pR_0}
-\frac{(s-R_0)(py-xR_0)^2}{xyR_0^2}.
$$

On $1<x<K$, $s>1-k>R_0$, so this is strictly negative off the equilibria. This is the Lyapunov function in [#1150, Theorem 1.2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1150).

### At most one cycle on the left alone

Here is a version of the comparison in [#1150, Lemma M](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1150). We use a return map on the closed annulus between two putative cycles to include possible nonhyperbolic cycles.

Let $F_0=xR_0/p$, $U=xpF_0'/F_0$, $G=x/F_0-1$. The quotient

$$
\rho=\frac{U-s}{sG}=
\frac{MD-xMR_0D'+sR_0D^2}{sPD}
$$

is strictly increasing on $(0,A)$ and $(A,1)$. For numerator $n$ and $d_0=PD$, `check_shape` removes a factor $x$ from $n'd_0-nd_0'$ and proves positivity of the remaining polynomial $w$ on each half $[l,h]$ of $[0,1]$. It checks the coefficients of $(1+t)^{\deg w}w((l+ht)/(1+t))$ are strictly positive. Also $G$ is negative to the left of $A$ and positive to its right within this strip. Since $U(A)-s<0$ by the trace test, $\rho$ tends to $+\infty$ at $A^-$ and $-\infty$ at $A^+$.

Set $\xi=\log x$, $b_0=\log(F_0/y)$ and divide the original vector field by $R_0$. Then $\xi'=1-e^{-b_0}$ and $b_0'=d\,\xi'-j$, with $d=(U-s)/p$, $j=sG/p$. Let $L'=d$ in $\xi$, $w=b_0-L$, $a_0=e^L$. Multiplying the field by $a_0$ gives

$$
V=(a_0-e^{-w},-a_0j),\quad \operatorname{div} V=a_0d,\qquad
\operatorname{div}(e^{\kappa w}V)=e^{\kappa w}a_0(d-\kappa j).
$$

The nullcline $b_0=0$ gives only minima of $\xi$ on the left of $A$ and maxima on the right. A cycle crosses $x=A$ once each way by alternation, so there is one minimum and one maximum. Denote the two extreme prey densities of a putative inner cycle by $a_*<A<b_*$. We have $\rho(a_*)<\rho(b_*)$. Otherwise choose $\rho(b_*)\le\kappa\le\rho(a_*)$. The weighted divergence above is nonpositive on the enclosed disc and strictly negative in its interior, contradicting zero boundary flux.

Now fix $\rho(a_*)<\kappa<\rho(b_*)$. There are cuts $a_*<x_1<A<x_2<b_*$ where $\rho=\kappa$. Thus $d-\kappa j$ is negative in the middle and positive on both tails. Suppose a second cycle encloses the first. In the compact annulus the section $x=x_1$, $b_0>0$ has a smooth one-turn return $T$ on the entire segment between the two cycles. Indeed, a monotone leg cannot continue forever, since its limit set would have constant $\xi$, requiring an equilibrium. The extrema occur beyond the inner cycle's extrema because its disc is invariant and contains the nullcline between them.

Use the increasing section coordinate $d\sigma=e^{\kappa w}(a_0-e^{-w})\,dw$. By planar area variation applied to $e^{\kappa w}V$,

$$
\log T'(\sigma)=\int a_0(d-\kappa j)\,dt_V .
$$

This integral strictly increases with $\sigma$.

* On the middle strip its two contributions together are the integral in $\xi$ of
  $(d-\kappa j)\big[(1-e^{-b_+})^{-1}+(e^{-b_-}-1)^{-1}\big]$,
  where $b_+>0>b_-$ are the two values of $b_0$. The outward arc has larger $b_+$ and smaller $b_-$ by uniqueness on the monotone legs. The bracket decreases.
* On the left tail $w$ increases, and the integral is $\int(\kappa-\rho)\,dw$. The outward arc covers a larger $w$ interval and lies farther left on the common range, so the integral increases. On the right tail $w$ decreases and the same argument applies to $(\rho-\kappa)(-dw)$. The ordering used here also holds for open arcs. Starting on the upper leg, compare the graphs over $\xi$ to the right cut, then the graphs over $w$ on the right tail, then the lower leg and finally the left tail. Each tail enters the common range strictly farther out and cannot cross the other graph by uniqueness.

Thus $T$ is strictly convex. It fixes both endpoints, so its derivative is less than one at the inner endpoint and greater than one at the outer. This makes the inner cycle attracting. In backward time an orbit just inside it stays in its closed disc and can accumulate neither on that cycle nor on the sink $A$ (both repel in backward time). Poincaré–Bendixson gives a cycle farther inside. Applying the same two-cycle argument to that pair makes the original inner cycle repelling, a contradiction.

## Counting every crossing cycle

For $0<q<K-1=4$, start at $x=1$, $z=-q$. Write $L(q)$ for the first positive $z$ on return to $x=1$ after going forward on the left, and $R(q)$ for the analogous value after going backward on the right. We reuse letters locally. Where both returns exist, equality is exactly the condition for a periodic orbit. The two open arcs are disjoint, and the section crossings are transverse.

Each half-return is strictly increasing on its domain, even if the domain has gaps. Indeed first-return arcs on the same side cannot meet by uniqueness. Interlacing endpoints on a line would force them to meet. This orders the positive endpoints in the same order as the initial distances from the saddle. The checker uses three ranges, with all cutoffs rounded down to the $1/S$ grid.

1. For $0<q\le 0.000002$, the left half-return of a putative orbit is bounded above by the left test at the upper endpoint. The segment $1<x<B$ on $v=0$ lies inside every crossing cycle. Both ends are inside and all crossings there would have $g=16P>0$, impossible by alternation. A backward test starting on that segment at $x=1+ \lfloor S/10^6\rfloor/S$ remains inside the orbit. Its positive return on $x=1$ must therefore be below the orbit's. The program finds even this test strictly above the left upper bound.
2. On $[0.000002,0.002]$ it covers the entire interval with 57 panels. On each, it proves both returns exist and either the sign of their squared difference is fixed or its derivative with respect to $q^2$ is strictly signed. Endpoint signs then count the zeros exactly. The successive signs with repetitions suppressed are $-,+,-,+,-$. The four narrow outer brackets each lie in a different sign-changing panel.
3. From $0.002$ through $4$ it proves $L(q_{\rm hi})<R(q_{\rm lo})$ on 37 consecutive intervals by endpoint tests and the ordering above. This argument only needs existence at the tested endpoints and on the hypothetical orbit.

For the left-only bracket the program follows the first downward return to $v=0$, with exactly one intervening upward crossing. It encloses the map continuously over the bracket and checks opposite signs of return minus start at the endpoints. A fixed orbit passes through $A<x<1$ on $v=0$. No crossing cycle can do so, since $A$ and $1$ are both inside and $g<0$ throughout that segment. This proves existence of the single left cycle.

## Verification of an excursion

### Polynomial defects

All inequalities use integers and rational arithmetic. `Box` stores intervals in units of $1/S$ and uses floor and ceiling division. Step lengths $H$ have denominator $2^{102}$. Step selection, choice of transverse vectors, proposed section hits and sample locations can be heuristic. The tests below enclose the entire accepted arc.

With local $0\le t\le1$, `jet` constructs a degree $N=26$ polynomial $\phi=(U,V)$ and a polynomial primitive $I$ with $I(0)=0$. It proves componentwise bounds

$$
|\phi'-HF(\phi)|\le(\epsilon_f,\epsilon_g),\qquad
|I'-H\theta(\phi)|\le\epsilon_I.
$$

The arrays for $U,V,I$ have scale $S$. In the recurrence $Y=U^2$ has scale $S^2$ and the arrays for $P+CMv$ and $16P+Rv$ have scale $L S^3$, with $L$ the common coefficient denominator. The primitive array omits its zero constant. Through degree $N-1$ on the right-hand side, exact convolutions followed by flooring the integrated coefficient of degree $i$ cost at most $i/S$ after differentiation. This accounts for $N(N+1)/2$ units in each bound.

For all higher degrees `tail` sums $|a_i b_j|$ over $i+j\ge N$ in products. The bounds add the omitted part of each truncated factor times the full coefficient norm of the other factor. For example $U^3$ uses the tail of the stored $Y$ times $U$ (terms with total degree at least $N$) plus the norm of the omitted part of $Y$ times $\|U\|_1$. For the trace the contribution from $-Rv/8$ is bounded even without the factor $1/8$. One additional unit covers flooring the final bound. The coefficient norm dominates the uniform norm on the whole step.

At the end of an arc, if the desired component of $\phi(1)$ is $\delta$, the program subtracts $\delta t$ from that component so the center hits the section exactly. `disk_bounds` sums absolute partial derivative bounds on a bidisc containing the entire adjustment. It uses $1/16,1/8\le1$. With these bounds $a,b$ for the field and trace the program adds $|\delta|(1+|H|a)$ to both component defects and $|\delta H|b$ to the trace defect. `cover` encloses polynomial ranges by adding negative coefficients to the lower endpoint and positive ones to the upper endpoint, leaving the constant unchanged.

### A transverse coordinate with controlled error

Use a real vector $n(t)$ interpolated linearly between consecutive section directions, with each component bounded by one. The center and $n$ agree at joins. Suppress $t$ in

$$
X=\phi+\eta n,\quad D(\eta)=\det(F(X),n),\quad
A(\eta)=\det(\phi'+\eta n',n)=A_0+a_1\eta,\quad
w(t,\eta)=\int_0^\eta D(z)\,dz .
$$

Here $D,A$ are local determinants, $a_1=-\det(n(0),n(1))$. Solve

$$
\eta'=\frac{\det(\phi'+\eta n',F(X))}{D(\eta)}.
$$

Then $X'=F(X) A/D$. For real data the sign of $A/D$ is checked to be that of $H$, so this is a trajectory with a change of time. For complex data the same equation is analytic in $\eta$ on the checked tube. Differentiating $w$ along it gives the useful cancellation

$$
w'=\det(\phi',F(\phi))+\int_0^\eta\theta(\phi+zn)A(z)\,dz .
$$

Indeed $D_t+\partial_\eta\det(\phi'+\eta n',F(X))=\theta(X) A(\eta)$ by the two-dimensional trace identity. The constant term is bounded by $B_0=\epsilon_f|g(\phi)|+\epsilon_g|f(\phi)|$. The program encloses $F(\phi)$ from $\phi'/H$ and the defects.

Let $0<D_{\min}\le D(0)\le D_{\max}$ be bounds over the step, $E=\epsilon_f+\epsilon_g$, $\theta_0=\theta(\phi)$. In particular $|A_0-HD(0)|\le E$. On $|\eta|\le r$ the program checks $\Re D>0$ and $E+r|a_1|<|H|D_{\min}$. It also obtains constants $d>0$ and $K_1\ge0$ such that

$$
|w|\ge d|\eta|,\qquad
|w'-H\theta_0 w|\le B_0+K_1|w|.
$$

* For a real arc, let $a,b$ be upper bounds from `disk_bounds` on the sums of absolute partials of $F,\theta$ on the enlarged bidisc. Put $e=E+r|a_1|$, $d=D_{\min}-ar$. Then $|D-D(0)|\le ar$ and $|\theta-\theta_0|\le br$. The bound used is
  $$
  K_1=\frac{|\theta_0|(e+|H|ar)+br(|H|D_{\max}+e)}{d}.
  $$
  Here $|H\theta_0|\le\|I'\|_1+\epsilon_I$. This $K_1$ also bounds $|\theta(X)A/D-H\theta_0|$ directly. Thus the divergence integral of the true arc lies within $\epsilon_I+K_1$ of $I(1)$ per step, with the sign of time retained. For a closed orbit its total is the log multiplier by Liouville's formula. For a matched pair the backward integral is subtracted from the forward one.
* For a complex disk, `linear_polys` encloses the coefficients $D_i,\theta_i$ in $\eta$ by real intervals as $t$ varies. Here $\theta_4=0$. Require $\sum_{i=1}^4 |D_i|r^i<D_{\min}$. Integrating the coefficients gives
  $$
  d=D_{\min}-\sum_{i=1}^4\frac{|D_i|r^i}{i+1},\qquad
  K_1=\frac{|\theta_0|E+\sum_{i=1}^4 |A_0\theta_i+a_1\theta_{i-1}-H\theta_0D_i|r^i/(i+1)}{d}.
  $$
  The second formula bounds the integral of $\theta A-H\theta_0D$ divided by $|w|$. It keeps cancellations in the coefficients before taking absolute values.

If $W$ bounds the initial $|w|$, let $J_+$ be the sum of the positive coefficients of $I$ plus $\epsilon_I$. This bounds the integral of $H\theta_0$ on **any** forward subinterval of $[0,1]$. Variation of constants and Grönwall give the strict tube test and endpoint update

$$
(W+B_0)\exp(J_++K_1)<rd,\qquad
W_{\rm new}=W\exp(I(1)+\epsilon_I+K_1)+B_0\exp(J_++K_1).
$$

`exp_up` uses $\exp(x)\le(1-x/4096)^{-4096}$ for the checked arguments, rounding up at every squaring. First exit is impossible. A complex radius may change at a join. There $w(\eta)$ is unchanged and injective on the larger of the two disks since $\Re D>0$ (integrate along a chord). A value of modulus below $rd$ has a preimage in the new disk by the boundary bound and the argument principle. Thus the previous endpoint is in that disk as well. Analytic dependence on complex initial values holds over the full finite chain by the strict inequalities and the analytic ODE.

### Initial and final sections

On $x=1$ the initial vector $n=(0,-1)$ and the final vector $n=(0,1)$ give exactly

$$
w=\gamma(z^2-z_{\rm center}^2),\qquad \gamma=m/(2C).
$$

For an incoming real bracket of radius $\Delta$ at $q$, use $W=\gamma(2q+\Delta)\Delta$. For a complex disk in $q^2$ use $\gamma$ times its radius. The inverse branch starts at the center, and the same boundary bound puts it in the first tube. On the diagonal $n=(1,0)$ and the incoming bound is $\Delta\sup |16P|$ over the bracket. Point tests start at $W=0$. At an endpoint $W/d$ bounds the error in the reported section coordinate.

Every real tube has $u>-1$ and $v<16$. For half-returns every possible contact with $u=0$ is checked to have $f<0$ on departure and $f>0$ on return, with only the latter allowed after the switch. This excludes earlier returns for either time orientation. The right interior test permits only $f>0$ contacts. For diagonal returns the sign of $v$ at the joins and the strict sign of $g$ on steps which can touch $v=0$ prove the downward, upward, downward sequence. These checks cover whole starting intervals and ensure the first returns and their continuity used above.

## Excluding additional zeros between the samples

For a panel with integer endpoints $l,h$ in units of $1/S$, `enclosure` chooses an integer $c$ near the midpoint in squared coordinates. Set

$$
p=q^2,\quad R_*=\max(c^2-l^2,h^2-c^2),\quad
\zeta=(S^2p-c^2)/R_*,\quad \rho_*=5/2,\qquad
Y(\zeta)=\frac{S^2}{R_*}\left(L(\sqrt p)^2-R(\sqrt p)^2\right).
$$

The panel lies in $[-1,1]$ in $\zeta$, and $c^2>\rho_*R_*$ keeps $p=0$ outside the complex disk. The two complex arc computations above prove analyticity on $|\zeta|\le\rho_*$ with a bound

$$
|Y-\text{constant}|\le M_*=\frac{(W_L+W_R)S^2}{\gamma R_*}.
$$

The subtracted constant comes from the two final centers. Its value is immaterial because interpolation is exact on constants.

Use 14 distinct rational nodes $\zeta_i$ from dyadic $q$ values, including both endpoints of the panel. The approximate cosines in the program only choose the nodes. All subsequent operations enclose the actual rational nodes and the point tests enclose the values. The division by 256 in `enclosure` converts $v^2$ to $z^2$. Let $\omega(\zeta)=\prod_i(\zeta-\zeta_i)$. A lower bound $b_*$ on its modulus on the circle is obtained by pairing opposite nodes $u,v$ and multiplying the bounds $\rho_*^2-\rho_*|u+v|-|uv|$.

For the degree-13 interpolant $Q$, the contour formula for $Y-Q$ integrates
$(Y(z)-\text{constant})\omega(\zeta)/((z-\zeta)\omega(z))$ around that circle with the factor $1/(2\pi i)$. With $J=M_*\rho_*/((\rho_*-1)b_*)$, this gives on $[-1,1]$

$$
|Y-Q|\le J\|\omega\|,\qquad
|Y'-Q'|\le J\left(\|\omega'\|+\|\omega\|/(\rho_*-1)\right).
$$

The norm here is the sum of absolute Chebyshev coefficients. `interpolate` encloses the Lagrange formula in that basis. `cheb_product` uses $xT_j=(T_{j-1}+T_{j+1})/2$ for $j>0$, and `cheb_der` uses $T_j'=jU_{j-1}$. Each $T_j$ is bounded by one on the real interval. Outward bounds for the polynomial and its derivative, widened by the two errors, give the sign or monotonicity check above. If a complex estimate or a sign test is inconclusive, the program retries with a shorter panel and advances only on success. No assumption about a maximum number of roots is used.

## Context and credits

[Dai, Zhao and Sang](https://arxiv.org/abs/1806.04401) obtained four cycles and posed the stability question. [0thomas, #403](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/403) gave five certificates for $K=100$ and [TheBeems, #404](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/404) studied perturbations. That configuration guided the search for these rational parameters at $K=5$. The additional claim here is an exhaustive count for the displayed system.

The approach draws on the exact counts in [#991](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/991), the three-equilibrium reductions in [#1146](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1146), and the Lyapunov and comparison arguments in [#1150](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1150) by Sam252525, including the comparison idea credited there to brownjasonlee (desk note 7301). The checker and argument here are self-contained. They were developed with Codex (GPT-6) and require mathematical review.
