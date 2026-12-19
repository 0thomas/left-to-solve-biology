# Which periodic orbits can coexist in the Leslie model?

These are two research notes for independent review, motivated by the secondary question about three attracting cycles. They accompany [the exact count for one rational system](../../evidence/leslie-holling-iii-limit-cycles/0thomas-2/README.md). That count and its Python checker stand on their own. The arguments here concern other parameter regions and do not enter the claimed interval.

1. For a saddle at unit prey density and $1/A+1/B\le2$, no periodic orbit surrounds all three equilibria at speeds $s\ge N$. This includes the previously unresolved comparison of the two branches at a neutral saddle in $R^*$.
2. If $H>N$ and $\mathcal W_N''(1)\le0$, at most one cycle surrounds the smallest equilibrium alone, and it must attract. Under the strict sign this proves the uniform multiplier conjecture from #1167. The hypotheses imply $1/A+1/B<2$, so the first result applies as well.

**Combined consequence.** In the second region, for $N<s<H$ there is at most one periodic orbit in the entire positive quadrant and for $s=N$ or $s\ge H$ there are none. For $0<s<N$ the second argument excludes only orbits around the smallest equilibrium alone. These statements leave the maximum count over all parameters and the question of three attracting cycles open.

Each part defines its own notation. The final appendix contains the complete symbolic checks and interval verifier. The C++ and SymPy listings are optional checks for the research notes. The submitted `run.py` uses Python's standard library alone.

## I   ·   A comparison excluding periodic orbits around all three equilibria

This is a shorter and stronger argument for the neutral-saddle question in [#1150, Section 8](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1150), [#1155, Section 3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1155) and [#1167, Section 6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1167). It replaces the two cases in desk notes 15526 and 15540 by a single comparison. It also covers predator speeds above the neutral value. No numerical enclosure is needed.

### 1. Statement

In units with intrinsic prey growth and the predator isocline slope both one, assume the three simple positive equilibria have prey densities $A,1,B$, in increasing order. Write
$$
\dot x=p(x)(F(x)-y),\qquad \dot y=sy(1-y/x),\qquad
p(x)=\frac{mx^2}{ax^2+bx+1},\qquad F(x)=\frac{x(1-ex)}{p(x)} .
$$
Here $0<e=1/K<1$, $m,a,s>0$, $b>-2\sqrt a$ and $0<A<1<B<K$. Let $N=p(1)F'(1)$, so the trace at the saddle is $N-s$.

**Theorem.** Suppose
$$
1/A+1/B\le2,\qquad s\ge N .
$$
Every periodic orbit surrounds $A$ alone. No homoclinic loop of the saddle encloses both $A$ and $B$.

In fact start at $(1,y_0)$ with $y_0>1$. Follow the flow forward on $x<1$ and backward on $x>1$ until the first returns to $x=1$. At $y_0=1$ use instead the unstable branch leaving to the left and the stable branch followed backward to the right. Whenever both returns exist below the saddle, their heights satisfy
$$
0<y_R<y_L<1.
$$
In particular the split ratio of #1155 satisfies $(1-y_L)/(1-y_R)<1$. This needs no sign condition on the trace at $A$ or on the first saddle quantity.

For the special case $s=N$ this proves the separation in the whole remaining region $R^*$ of #1150. Together with the exclusions and signs outside $R^*$ in that note, it excludes the proposed big loop with simultaneously zero trace, divergence integral and first saddle quantity. The shape assumption matters. For example, [#1167, Theorem E](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1167) reports an attracting outer cycle above $N$ for $A=13/20$ and $B=10/9$, which give $1/A+1/B>2$.

### 2. Geometry and an energy on each leg

Put
$$
c=1-e,\quad r=1/A-1,\quad q=1-1/B,\quad d=q-r,\quad z=qr,\quad
C=c-d,\quad P=(c+r)(c-q)/e .
$$
Thus $0<r\le q<c$. Matching the equilibrium cubic gives
$$
a=(1+r)(1-q)/e,\quad b=e-3+d,\quad m=cP,\quad N=c+z/P>c .
$$

At $x=1$ the horizontal velocity has the sign of $1-y$. All compact orbits and loops under consideration have $x<K$ since a maximum of $x$ requires that inequality. The Lyapunov function of #1150, Theorem 1.2, with $R=1-ex$, is
$$
\mathcal L=\Omega(x)+x/y-\log(x/y),\qquad
\Omega'(x)=\frac{(p-R)[p(s-R)+sR]}{xpR^2}.
$$
Direct differentiation gives
$$
\dot{\mathcal L}=-\frac{s(p-R)^2}{pR}-\frac{(s-R)(py-xR)^2}{xyR^2}.
$$
It is strictly decreasing off equilibria on the right, since $s>c$. This excludes a cycle on the right alone. On $x=1$ its variable part equals $\mathcal K(1/y)$ up to a constant, where
$$
\mathcal K(v)=v-\log v-1.
$$
Thus on the backward right excursion this energy increases from start to finish. If $s\ge1$ it strictly decreases on the forward left excursion as well, proving the comparison. We may assume $N\le s<1$.

A periodic orbit meeting $x=1$ has exactly one crossing in each direction by alternation on a simple closed curve. It contains the saddle and by the index sum must contain both other equilibria. A loop enclosing both must use the branches in the statement. Here are details for the loop. Its unstable and stable slopes are $(N-\lambda_\pm)/c$, where $\lambda_+>0>\lambda_-$ solve $\lambda^2-(N-s)\lambda-s(N-c)=0$. The unstable slope is in $(0,1)$, the stable one exceeds one. A branch leaving to the right cannot return to $x=1$ by strict decrease of $\mathcal L$ from its minimum on that line. If both ends were on the left, the regular crossings would have to be one below and one above the saddle by alternation. A line just left of $x=1$ would then have crossing directions from bottom to top $+,+,-,-$, since the stable branch is the lower of the two branches near the saddle and moves right. This violates alternation. Transversality and compactness away from the contacts justify taking that nearby line. Thus the loop leaves to the left and returns from the right, with a single regular crossing below the saddle.

Use $t=1/x-1$ on the left, $h=1-1/x$ on the right. On either excursion the horizontal distance increases and then decreases just once. Indeed at $\dot x=0$ the sign of $\ddot x$ is that of $F-x$, whose zeros are precisely the equilibria. The distance has maxima beyond $r$ or $q$ respectively and minima before them. The excursion closed by its segment on $x=1$ is a Jordan curve. The line through the corresponding equilibrium parallel to the closing segment has at most two intersections by alternation and the sign of $F-y$ there. Multiple maxima would require more.

Set $v=F(x)/y$. On each side the outgoing leg has $0<v^-<1$ and the returning leg has $v^+>1$. They meet at $v=1$ at the turn. On the common starting and ending line $v=1/y$.

### 3. Matching the two sides

For a signed argument $t=1/x-1$ write
$$
P_t=P-Ct+t^2,\qquad
D(t)=D_0-D_1t-D_2t^2,\quad
D_0=NC-2(z+d),\quad D_1=3+N(e+d),\quad D_2=1+N .
$$
We have $p=m/P_t$, $F=(c+t)P_t/(m(1+t)^2)$, and
$$
(c+t)P_t=m(1+t)+t(t-r)(t+q),\qquad (1+N-2c)/c=C/P .
$$
Define the strictly increasing distance coordinates on the two sides by
$$
j_L(t)=\int_0^t\frac{u\,du}{(1+u)(c+u)},\qquad
j_R(h)=\int_0^h\frac{u\,du}{(1-u)(c-u)}.
$$
Both go from zero to infinity. At equal $j>0$, $0<h<t$ and $h<c$ since the right integrand is larger at equal distance.

On either leg let $D_i^\pm(j)=\mathcal K(v_i^\pm(j))$, $i=L,R$. The key energy equation is
$$
\frac{dD_i^\pm}{dj}=-g_i+H_i(1-v_i^\pm),
$$
where
$$
\begin{aligned}
g_L&=\frac{s}{m}(t^2+dt-z),&
H_L&=\frac{D(t)}{P_t}-(s-N)\frac{1+t}{t},\\
g_R&=\frac{s}{m}(h^2-dh-z),&
H_R&=\frac{D(-h)}{P_{-h}}+(s-N)\frac{1-h}{h}.
\end{aligned}
$$
To derive it, use $y=F/v$ and differentiate $\mathcal K(v)$ with respect to the signed $t$. This gives
$$
\frac{d\mathcal K(v)}{dt}
=-\frac{s\,t(t-r)(t+q)}{m(1+t)(c+t)}
+(v-1)\left(\frac{d\log F}{dt}+\frac{s}{c+t}\right).
$$
The parentheses equal $-tD(t)/((1+t)(c+t)P_t)+(s-N)/(c+t)$. Divide by $dj_L/dt$ on the left and substitute $t=-h$ on the right, with $dt/dh=-1$.

Write $\Delta_i=D_i^+-D_i^-$. It vanishes at the turn and satisfies
$$
\Delta_i'=-H_i(v_i^+-v_i^-).
$$
If $D_0\le0$ then $H_L<0$ throughout, so $\Delta_L(0)<0$. Yet $\Delta_R(0)>0$ by $\mathcal L$ on the right. This proves the claimed return order since $\mathcal K$ increases above one.

Assume $D_0>0$. At every common $j>0$ we have
$$
g_L>g_R,\qquad H_L<D_0/P<H_R .
$$
The first difference equals $(s/m)(t+h)(t-h+d)$. For the second, note $D_0\le Nc$ and
$$
D_0(C+c)/P\le 2Nc(1+N-2c)\le4c(1-c)\le1<D_1-D_2c .
$$
Then $PD(t)-D_0P_t=t[D_0C-PD_1-t(PD_2+D_0)]<0$, whereas
$$
PD(-h)-D_0P_{-h}=h[P(D_1-hD_2)-D_0(C+h)]>0 .
$$
The $s-N$ terms only strengthen both inequalities.

### 4. Comparing the outgoing legs and the gaps

On the common interior of the two excursions we first claim $D_R^->D_L^-$. They start equal. Write $U_i=1-v_i^-$. This is an increasing function of $D_i^-$ on the lower branch of $\mathcal K$. The difference $J=D_R^--D_L^-$ satisfies
$$
J'=g_L-g_R+(H_R-H_L)U_L+H_R(U_R-U_L).
$$
In particular $J'>0$ whenever $J\ge0$. If $s>N$, then $H_L<0<H_R$ near the start, so $J'>0$ there directly. At $s=N$ the two $H_i$ remain bounded at zero. Write $U_R-U_L=b(j)J$ by a divided difference. For $y_0>1$ this coefficient is bounded near zero. For $y_0=1$, each $U_i$ is comparable to $\sqrt j$ there. Indeed the branches are smooth with nonzero eigenvalues and nonvertical tangent lines, $\dot x=pF(v-1)/v$, and $j$ is comparable to the squared distance. Thus $b=O(j^{-1/2})$ by $dU/dD=v/(1-v)$, also integrable. An integrating factor starting at zero now gives strict positivity. This handles the singular initial point without assuming uniqueness of a scalar square-root equation there.

It follows that the left turn comes strictly before the right turn in $j$, because $J$ is strictly increasing up to the first turn and the energy is zero at a turn. In particular $\Delta_R>0$ at the left turn, by $H_R>0$ and the zero gap at its own later turn.

Suppose $\Delta_L(0)\ge\Delta_R(0)$. Wherever $\Delta_L\le\Delta_R$ in the common interior, the outgoing order implies $D_L^+<D_R^+$ as well. Hence $v_L^- >v_R^-$ and $v_L^+<v_R^+$. Therefore
$$
(\Delta_L-\Delta_R)'=H_R(v_R^+-v_R^-)-H_L(v_L^+-v_L^-)>0 .
$$
The difference cannot become negative starting from a nonnegative value. But at the left turn it is strictly negative. This contradiction proves $\Delta_L(0)<\Delta_R(0)$ and hence $y_L>y_R$. The result follows.

### Scope and reproducibility

The matched coordinate also gives a necessary shape condition for any periodic orbit surrounding all three equilibria at $s\ge N$, namely $1/A+1/B>2$. It gives no bound on their number in that complementary region. Missing returns already preclude a cycle or big loop with those initial data.

The accompanying `matched.py` verifies the algebraic identities with SymPy. The sign comparisons and topology are mathematical arguments subject to independent review. This draft was prepared with Codex (GPT-6) for the [Left to Solve biology problem](https://lefttosolve.com/biology/p/leslie-holling-iii-limit-cycles), building on the saddle normalization, energy identities and open questions of Sam252525 in [#1146](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1146), [#1150](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1150), [#1155](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1155) and [#1167](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1167).

## II   ·   A uniform uniqueness test for cycles around the smallest equilibrium

**Research note for review.** This gives a computer-assisted proof of Conjecture C from [#1167, Window (ii)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1167), together with a boundary case and an exclusion at higher speeds. It concerns a family of parameters separate from the five-cycle example. The main idea is to interpolate between two quotients after cancelling a different pole at each endpoint. The same multiplier then works at all intermediate speeds.

### 1. Statement

Use the saddle normalization of [#1150](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1150). In this note the physical prey density is $X_0$. Write

$$
\dot X_0=p(X_0)(F(X_0)-y),\qquad \dot y=s y(1-y/X_0),\qquad
p(X_0)=\frac{mX_0^2}{a_0X_0^2+b_0X_0+1},\qquad F=\frac{X_0(1-eX_0)}p .
$$

Assume admissible model parameters and three distinct equilibria at $X_0=y=A,1,B$ with $0<A<1<B<1/e$. Define

$$
U=X_0 p F'/F,\qquad G=X_0/F-1,\qquad H=U(A),\qquad N=U(1),\qquad
\mathcal W_s=U'G-(U-s)G' .
$$

Here primes mean derivatives in $X_0$. The traces at $A$ and at the saddle are $H-s$ and $N-s$.

**Theorem.** Assume $H>N$ and $\mathcal W_N''(1)\le0$.

* For $0<s\le N$ or $s\ge H$ there are no periodic orbits surrounding $A$ alone.
* For $N<s<H$ there is at most one such orbit. If it exists it is hyperbolic and attracting.
* Under the strict sign $\mathcal W_N''(1)<0$, one explicit $\lambda$ independent of $s$ gives
  $$
  M_\lambda=G(U-s-sG)(U-s-\lambda sG)+X_0p\mathcal W_s<0
  $$
  throughout $0<X_0<1$, $X_0\ne A$, for all $N\le s\le H$. Also $\mathcal W_H''(A)<0$ follows automatically.

Thus the additional sign at $A$ in Conjecture C need not be imposed. The result gives no existence claim at intermediate speeds and places no direct bound on cycles enclosing all three equilibria. The estimates use the two exact checks described in Section 6. The topological argument is included to specify how nonhyperbolic cycles are treated.

### 2. Variables and signs

Let $t=1/X_0-1$, $X=1+t$, and set

$$
c=1-e,\quad r=1/A-1,\quad q=1-1/B,\quad z_0=qr,\quad d=q-r,\quad C=c-d,\quad
P=(c+r)(c-q)/e,\quad P_t=P-Ct+t^2 .
$$

Here $r>0$ and $0<q<c<1$. The equilibrium identities give

$$
a_0=(1+r)(1-q)/e,\quad b_0=e-3+d,\quad m=cP,\quad p=m/P_t,\quad
N=c+z_0/P,\quad H=\frac{c+r}{1+r}\left(1-\frac{r(q+r)}m\right).
$$

Use $W=(c/(c+t))^s/y$ and multiply the original field by $f_s/(c+t)>0$ to get

$$
t'=1/W-f_s(t),\qquad W'=g_s(t),\qquad
f_s=\frac{(1+t/c)^{1+s}P_t}{PX^2},\qquad
g_s=\frac{s\mathcal C}{mX(c+t)},\qquad
\mathcal C=t(t-r)(t+q).
$$

Every orbit surrounding $A$ alone lies in $t>0$. Indeed a cycle meeting $X_0=1$ crosses once in each direction on opposite sides of the saddle by alternation along that line. It contains the saddle and by the index sum must enclose both other equilibria. Henceforth primes on functions of $t$ denote $t$ derivatives. Put

$$
D_0=NC-2(z_0+d),\qquad D_1=3+N(e+d),\qquad D_2=1+N,\qquad D(t)=D_0-D_1t-D_2t^2,
$$
$$
Q_s=-tD(t)+(s-N)XP_t,\qquad E=D_0(Pd+Cz_0)-D_1Pz_0 .
$$

Direct differentiation gives

$$
f_s'/f_s=\frac{Q_s}{X(c+t)P_t},\qquad
\frac{f_s'}{g_s}=f_s(\rho_s-1),\qquad
\rho_s=\frac{U-s}{sG}.
$$

For a constant $L=1-\lambda$ consider $Z_s=f_s'/g_s+L f_s=f_s(\rho_s-\lambda)$. As in Lemma M* of #1167,

$$
\frac{dZ_s}{dX_0}=\frac{f_s M_\lambda}{s X_0 p G^2}.
$$

The sign of this derivative is reversed in $t$. At $s=N$, $\rho_N$ extends regularly to $X_0=1$ and $f_N'(0)=0$. Up to a positive constant, $f_N'/g_N$ is
$$
\frac{(1+t/c)^{1+N}}{X^2}\frac{D(t)}{z_0-dt-t^2}.
$$
Its displayed factorization has derivative $E/(Pz_0^2)$ at zero because $(1+N)/c-2=C/P$. Since $d\rho_s/dX_0=\mathcal W_s/(sG^2)$ and $G$ has a simple zero there, $\mathcal W_N''(1)\le0$ is exactly $E\ge0$, with strict signs corresponding.

#### Bounds forced by the hypotheses

First $H>N$ implies $N<H<\min(1,2c)$, where the bound by $2c$ follows from $r<c$ below. Indeed
$$
0<\frac{(1+r)P(H-N)}r=(c+r)(c-q)-\frac{(c+r)(q+r)}c-q(1+r)\le(c+r)(c-3q-r).
$$

In particular $3q+r<c$, $D_1>3-c$, and $D(r)=(H-N)(1+r)P_r/r>0$, so $D_0>0$. If $d\le0$, then $C\le2(c-q)$, $C/P<e/(c-q)$, $D_0\le2(c-q)(1+N)$. Consequently $CD_0/P<2e(1+2c)<3-c<D_1$, contradicting $E\ge0$. This proves $r<q$.

We now have $z_0<c^2/16$, $P>2c^2/(3e)$ and $3<D_1<4$. Also $r<D_0/3$, so $z_0<cD_0/9<Nc^2/9$ and $N=c+z_0/P<6c/5$. These inequalities will be used throughout.

### 3. From inequalities to cycles

Let $\Phi=\log W-\int^t g_s(v)\,dv$. Along the separated field $\mathcal V$ one has $\Phi'=g_s f_s$, where here the derivative is along the flow. For arbitrary constants $L,\kappa$ define the positive weight $\mathcal B=\exp(-L\Phi+\kappa W)$. Its weighted divergence divided by the weight is

$$
I=\operatorname{div}(\mathcal B\mathcal V)/\mathcal B
=g_s(\kappa-Z_s)=\kappa g_s+\frac{f_s P_t}{mX}(U-s-\lambda sG).
$$

All expressions with removable singularities are interpreted by continuity.

#### Speeds up to $N$

Take $\kappa=0$ and $\lambda=N\rho_N(1)/s$, with the argument $1$ in the physical coordinate. Since $G=-\mathcal C/((c+t)P_t)$,

$$
U-N-N\rho_N(1)G=\frac{mt}{(c+t)P_t^2}
\left[D(t)+\frac{D_0(t-r)(t+q)P_t}{z_0P}\right].
$$

Multiply the bracket by $z_0P/D_0$ and expand to get
$$
t\left[E/D_0+t\big(U_2-(C-d)t+t^2\big)\right],\qquad
U_2=P-Cd-z_0-D_2Pz_0/D_0 .
$$
Here $U_2/P>1-19e/32-2c/9\ge13/32$, using $d<c/3$, $z_0<c^2/16$ and $z_0<cD_0/9$. Hence $U_2>c^2/4$ and $0<C-d<c$. The expression is strictly positive on all of $t>0$. Adding $N-s\ge0$ proves $I>0$, so Green's formula excludes any periodic orbit in this strip.

#### Intermediate speeds

In Sections 4–6 we prove that for **one** choice of $L$, $Z_s$ is strictly increasing on $(0,r)$ and $(r,\infty)$ whenever $N\le s\le H$. Its derivative is positive there if $E>0$. At $s=H$ it also extends through $r$, with positive derivative at $r$ if $E>0$.

For $N<s<H$, $g_s'(r)>0$ and $f_s'(r)<0$ since $Q_s(r)=(s-H)(1+r)P_r$. Thus $Z_s$ tends to $+\infty$ at $r^-$ and $-\infty$ at $r^+$. The equilibrium at $t=r$ is a source.

Consider a periodic orbit with extreme abscissae $\alpha<r<\omega$. On $t'=0$ the acceleration of $t$ is $-g_s/W^2$, so minima are on the left of $r$ and maxima on the right. The line $t=r$ is crossed only once in each direction by alternation, so there is just one of each extremum. We must have $Z_s(\alpha)<Z_s(\omega)$. Otherwise taking $Z_s(\omega)\le\kappa\le Z_s(\alpha)$ would make $I$ positive inside the orbit by monotonicity, contradicting zero boundary flux.

Fix $Z_s(\alpha)<\kappa<Z_s(\omega)$. There are cuts $\alpha<t_1<r<t_2<\omega$ with $Z_s(t_1)=Z_s(t_2)=\kappa$. Then $I$ is positive in the middle and negative on the two tails. Use the section $t=t_1$, $t'>0$, with coordinate increasing outward,
$$
d\sigma=-\mathcal B(1/W-f_s(t_1))\,dW.
$$
The one-turn return $T$ is smooth locally near the orbit. If a larger orbit surrounds it, $T$ exists on the whole intervening section segment. Indeed, the annulus is compact, invariant and free of equilibria. An indefinitely monotone leg would have a limit set on a vertical line, requiring an equilibrium. The nullcline between the inner extrema lies in the inner disc, so the legs reach past both cuts.

Planar area variation for the field $\mathcal B\mathcal V$ gives $\log T'(\sigma)=\int I\,d\tau$ in the time of $\mathcal V$. This integral strictly decreases outward, including for nearby open one-turn arcs.

* In the middle strip integrate $I$ in $t$, multiplied by the sum of the two reciprocal absolute horizontal velocities. The lower leg has smaller $W$ on the outward arc and the upper leg larger $W$, so both reciprocal velocities decrease.
* On the right tail $W$ increases and the integral is $\int(\kappa-Z_s)\,dW$. The outward arc lies farther right on the common $W$ range and covers a larger interval. On the left tail $W$ decreases and one uses $\int(Z_s-\kappa)(-dW)$. The outward arc lies farther left. Both contributions decrease.

For the ordering, compare graphs over $t$ on the first leg up to $t_2$, over $W$ on the right tail, over $t$ on the upper leg and over $W$ on the left tail. Each outward graph enters the common range strictly farther out and cannot cross by uniqueness. On a tail, an earlier exit by the outer graph would itself violate that ordering at the cut.

Thus $T$ is strictly concave. If two cycles existed, their section points would be fixed, with derivative greater than one at the inner and less than one at the outer. A forward trajectory just inside the inner one stays in its closed disc and can accumulate neither on that repelling cycle nor on the source. Poincaré–Bendixson gives a cycle farther inside. Applying the same argument to that pair makes the original inner cycle attracting, a contradiction. For a single cycle the derivative cannot exceed one, by the same interior argument. If it equals one then local strict concavity gives $T(\sigma)<\sigma$ just inside, again forcing a smaller cycle. Hence any such orbit is hyperbolic and attracting.

At $s=H$ choose $\kappa=Z_H(r)$. Then $I<0$ off $r$ and there is no cycle. Also $f_H'(r)=0$, so $Z_H'(r)>0$ for $E>0$ implies $\mathcal W_H''(A)<0$ by the same removable-quotient calculation as at the saddle. The extension to $s>H$ is in Section 7.

### 4. A single multiplier for all intermediate speeds

Let $R_s=Q_s/\mathcal C$. We have
$$
Z_s=\frac{(c+t)(1+t/c)^s}{s X^2}\left[R_s+\frac{LsP_t}{cP}\right].
$$
The sign of $Z_s'$ is that of
$$
\Psi_s=X(c+t)R_s'+[(1+s)X-2(c+t)]R_s+\frac{Ls}{cP}Q_s .
$$

Introduce the following dimensionless variables. The new $x$ is a scaled version of $t$, and $h$ is a parameter of this change of scale.
$$
\tau=D_0/D_1,\quad Q=q+\tau,\quad h=\tau/Q,\quad v=q/Q=1-h,\quad u=r/\tau,\quad x=t/\tau ,
$$
$$
a=Q/c,\quad k=QC/P,\quad b=QD_2/D_1,\quad \ell=Q^2/(cP),\quad \beta=(1-N)Q^2/c .
$$

Our choice of the constant is
$$
L=\frac{2cP[1-v(k+b)]}{(\tau Q)^2},\qquad \lambda=1-L .
$$

The sign condition factors as $E=D_1P\tau Q\sigma$ where $\sigma=v-u+khuv$. Since $\tau<Nc/3$, we have $kh<Ne/2\le3ce/5\le3/20$. Thus for some $0\le n<1$,
$$
u=\frac{(1-n)v}{1-khv}\le1-n,\qquad \sigma=nv .
$$

In fact $r/q=hu/v\le h/(1-3v/20)$, hence $d\ge17qv/20$. From $D_1\tau+2d< Nc$ we get
$$
(3h+17v^2/10)Q<Nc,\qquad Q<3Nc/5,
$$
because the quadratic factor is at least $57/34>5/3$. The following loose bounds are convenient. All terminating decimals here are exact.
$$
0<Q,a<0.6,\quad 0<k<0.27,\quad 0<b<0.4,\quad 0<\ell<0.2,\quad 0<\beta<0.1 .
$$
Indeed $k<0.9Ne\le0.27$, $\ell<0.54N^2e/c<0.1944$ and $\beta<0.36ce\le0.09$.

For $s=N+i(H-N)$ with $0\le i\le1$, put
$$
\chi(x)=(1+\tau x)(1-khx+c\ell h^2x^2),\qquad
M=1-kuv-bu^2,\qquad
z=\frac{1-u-bhu^2}{\chi(u)}=\frac{nv+hM}{\chi(u)} .
$$
Here $0<z\le1$ because $M\ge0.33$ and $\chi(u)\ge1-khu\ge1-u$. Then
$$
\delta=(H-N)/c=D_1uz\ell h^2,\qquad w=s/c=1+uvh\ell+i\delta .
$$

#### Removing the poles separately

Write
$$
m_x=v+hx,\qquad W_x=(1+\tau x)(1+ahx),\qquad \mu=2[1-v(k+b)]w ,
$$
$$
A_*=1+bhu+uzh^2(c\ell-Qk+\tau c\ell u),\qquad B_*=b+uzQc\ell h^2.
$$
The symbols $W_x$ and $m_x$ here are scalar factors, unrelated to derivatives. Define two sets of polynomials
$$
\begin{aligned}
\nu_N&=x-1+bhx^2,& D_N&=(x-u)m_x,& q_N&=x\nu_N,\\
\nu_H&=hB_* x^2+A_*x-z,& D_H&=xm_x,& q_H&=(x-u)\nu_H.
\end{aligned}
$$
The relation $q_H=q_N+uz\chi(x)$ follows by polynomial division and the definition of $z$. Consequently
$$
Q_s(\tau x)=D_1\tau^2[(1-i)q_N+iq_H],\qquad
R_s(\tau x)=\frac{D_1 h}{\tau}\left[(1-i)\frac{\nu_N}{D_N}+i\frac{\nu_H}{D_H}\right].
$$
The term with $N$ has no pole at zero. The term with $H$ has no pole at $u$.

For $j=N,H$, with primes now denoting $x$ derivatives, put
$$
P_j=W_x(\nu_j'D_j-\nu_jD_j')+
h[k-h\beta x+i\delta Q(1+\tau x)]\nu_j D_j+h\mu q_j D_j^2 .
$$
Substitution gives
$$
\frac{\tau^2\Psi_s(\tau x)}{D_1ch}=(1-i)\frac{P_N}{D_N^2}+i\frac{P_H}{D_H^2}.
$$
Each numerator still depends on $i$ through the coefficients, which will be bounded on the entire speed interval. At $s=H$ simply omit the first term, including at the removable point $x=u$.

### 5. Polynomial signs

The two differentiated numerators are
$$
\begin{aligned}
\nu_N'D_N-\nu_ND_N'&=v-u+2h(1-buv)x-h[1-b(v-uh)]x^2,\\
\nu_H'D_H-\nu_HD_H'&=z(v+2hx)-h(A_*-B_*v)x^2.
\end{aligned}
$$

#### The unbounded part

For $x\ge4$, $m_x\ge1$ and $W_x\le m_x^2$. Both $D_j\ge0.75xm_x\ge3$ and both $\nu_j\ge0.58x$, since $0.838\le A_*\le1.72$ and $z\le1$. Both differentiated numerators are bounded below by $-1.8hx^2$ using $v-u\ge-0.27h$. Also $\mu\ge0.66$ and $q_j\ge0.75x\nu_j$. This gives
$$
P_j\ge h[-1.8x^2m_x^2-0.1x\nu_jD_j+0.66\cdot0.75x\nu_jD_j^2]>0.
$$
Indeed $0.66\cdot0.75-0.1/3>0.46$ and $0.46\cdot0.58\cdot0.75^2\cdot16>1.8$.

#### The bounded part

On $0\le x\le4$ use the exact decompositions
$$
P_N=\sigma W_x+i\delta hQuv+hx\mathcal R_N,\qquad
P_H=\sigma vW_x/\chi(u)+h\mathcal R_H .
$$
For clarity the residuals verified by the code are given here in full. Let
$$
R_0=(1+bhx)D_N-v+uh-hx,\qquad J=k-h\beta x+i\delta Q(1+\tau x).
$$
Then
$$
\begin{aligned}
\mathcal R_N={}&W_x[2(1-buv)-(1-b(v-uh))x]\\
&+k[R_0-uvh(Q+a+hQax)]-h\beta\nu_ND_N\\
&+i\delta Q[R_0+hQ\nu_ND_N]+\mu\nu_ND_N^2,\\
\mathcal R_H={}&W_x Mv/\chi(u)\\
&+x[W_x(2z-(A_*-B_*v)x)+J\nu_H m_x+\mu(x-u)\nu_H x m_x^2].
\end{aligned}
$$

Section 6 proves both residuals nonnegative by rational interval arithmetic. Thus $P_j\ge0$, strictly positive when $E>0$. In the boundary case $E=0$ the derivative is nonnegative, with a nonzero rational factor by the strict bound for $x\ge4$. Its zeros away from poles are isolated, so the required strict increase still follows on each interval. This finishes the monotonicity argument, subject to the finite check.

### 6. Reproducing the finite check

The file `verify.cpp` is a standalone C++20 verifier for the residuals. Use a compiler with signed 128-bit integer support and keep assertions enabled.

```sh
g++ -std=c++20 -O2 -Wall -Wextra -Werror -fsanitize=undefined \
    -fno-sanitize-recover=all verify.cpp -o check
./check
python3 algebra.py
```

The first test reports 444 terminal boxes for $N$ and 116524 for $H$. The separate SymPy script `algebra.py` checks the substitutions, factorizations and derivative identities symbolically over rational function fields.

**Domains.** The initial box for $(h,n,x,k,b,Q,a,\ell,\beta)$ is the product of intervals with lower endpoints zero and upper endpoints $(1,1,4,0.27,0.4,0.6,0.6,0.2,0.1)$ rounded up. The full intervals $0\le c,i\le1$ and $3\le D_1\le4$ are retained throughout. Apart from the displayed formulas, no dependencies are required. The intersections used in `test` are justified by $u\le1-n$, $z\le1$ and $\min(1,x)\le m_x\le\max(1,x)$.

**Enclosures.** Endpoints are integers in units of $2^{-34}$. Products take the extreme four products and round out. All divisors have strictly positive lower endpoint, checked by assertions. Intermediate products use signed 128-bit integers with operand magnitudes less than $2^{60}$. Sums and negations use signed 64-bit integers. All comparisons deciding acceptance are integer comparisons. Each recursive step either proves a lower bound of zero or better, bisects into two covering closed boxes, or returns failure. The floating-point diagnostic is used only on failure.

**Near $h=0$.** An alternative calculation avoids loss of accuracy near zeros. Each expression $F$ is propagated as $F(0),F(h),[F(h)-F(0)]/h$, with the other input parameters held fixed. The product and quotient rules for this divided difference use no division by $h$. In particular
$$
[AB]=[A]B(h)+A(0)[B],\qquad [A/B]=\big([A]-[B]A(0)/B(0)\big)/B(h)
$$
where square brackets here denote the divided difference. Put $m_*=1-k-b$ and $y_*=x-1$. The baseline values factor as
$$
\begin{aligned}
\mathcal R_N(0)={}&m_*\left[x\left(2(x-3/2)^2+1/2\right)+2ny_*(2y_*+n)\right]+n(2b+k),\\
\mathcal R_H(0)={}&m_*y_*^2(2x^2+2x+1)\\
&+n[2b-bn+k+(2-k)x+2m_*(1-n)x^2].
\end{aligned}
$$
For $x\le1/2$, $\mathcal R_N(0)\ge m_* x$ since $2y_*+n\le0$. For $x\ge1/2$, $\mathcal R_N(0)\ge m_*/4$. Indeed on $[1/2,1]$ the first term inside the brackets is at least $1/2$ and the second is at least $-n^3/4$. On $[1,\infty)$ the second is nonnegative. These are the two additional lower bounds in `edge`. Adding $h$ times the enclosed divided difference completes this alternative test.

### 7. Speeds above $H$

For $H<s<1$ use $L_s=LH/s$. Then
$$
\frac{f_s'}{g_s}+L_s f_s
=\frac Hs(1+t/c)^{s-H}\left[Z_H(t)+(s-H)\frac{f_H}{(c+t)g_H}\right].
$$
We show that $(1+t/c)^{s-H}Z_H(t)$ increases on the whole half-line. This is immediate wherever $Z_H\ge0$. For its negative part write
$$
Y=\frac{\nu_H}{xm_x}+M_*F_*,\quad F_*=1-khx+c\ell h^2x^2,\quad
M_*=\frac{LHQ}{cD_1}=\frac{2[1-v(k+b)]HP}{D_1h^2 Q^3}.
$$
The product being studied is a positive constant times $(1+t/c)^{1+s}Y/(1+t)^2$. We have $F_*\ge1-C^2/(4P)>5/8$ and $M_*>1$ by $Q<0.6Nc$, $P>2c^2/(3e)$, $H>N$ and $eN\le0.3$. For $x\ge1$ the first term of $Y$ is at least $-0.162$, so $Y<0$ requires $x<1$.

Where $Y<0$ write $V=-\nu_H/(xm_x)>0$. Its logarithmic derivative in $x$ is at most $-1/x-A_*/z\le-1.838$. Also $F_*'/F_*\ge-0.27/0.73$ for $0<x<1$. Since $M_*F_*<V$,
$$
Y'\ge(1.838-0.27/0.73)V>1.2|Y|.
$$
The logarithmic derivative of the positive factor multiplying $Y$ is at most $2\tau/c<1.2$. This proves strict increase also on the negative part.

Choose $\kappa=(H/s)(1+r/c)^{s-H}Z_H(r)$. The extra term involving $1/g_H$ has the sign of $t-r$. Thus $g_s(\kappa-f_s'/g_s-L_s f_s)<0$ off $r$, excluding periodic orbits by Green's formula.

Finally, for $s\ge1$ use the Lyapunov function of [#1150, Theorem 1.2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1150). With $R=1-eX_0$ it is
$$
\Omega(X_0)+X_0/y-\log(X_0/y),\qquad
\Omega'=\frac{(p-R)[p(s-R)+sR]}{X_0pR^2}.
$$
Its original-time derivative is
$$
-\frac{s(p-R)^2}{pR}-\frac{(s-R)(py-X_0R)^2}{X_0yR^2},
$$
strictly negative off equilibria for $0<X_0<1/e$. This completes the proof.

### Credits and scope

The question, the ratio $M_\lambda$, and the comparison strategy are due to Sam252525 in [#1167](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1167), building on [#1146](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1146), [#1150](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1150) and [#1155](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1155). The explicit uniform multiplier, scaled two-endpoint test and interval proof here were prepared with Codex (GPT-6) for the [Left to Solve biology problem](https://lefttosolve.com/biology/p/leslie-holling-iii-limit-cycles). This is a draft for independent mathematical review.

## Appendix   ·   Code for the two research notes

Save the three listings with the indicated filenames. Run `python3 matched.py` for Part I. The commands in Part II, Section 6, run the two other checks. The symbolic checks use SymPy 1.14.0. Assertions must remain enabled.

### `matched.py`

```python
"""Exact algebra checks for the matched excursion argument."""

from sympy import QQ
from sympy.polys.fields import field


def eq(left, right):
    assert left - right == 0


def energy():
    _, c, q, r, t, s, v = field("c,q,r,t,s,v", QQ)
    e = 1 - c
    d, z = q - r, q * r
    C = c - d
    P = (c + r) * (c - q) / e
    m = c * P
    N = c + z / P
    P_t = P - C * t + t**2
    D0, D1, D2 = N * C - 2 * (z + d), 3 + N * (e + d), 1 + N
    D = D0 - D1 * t - D2 * t**2
    a, b = (1 + r) * (1 - q) / e, e - 3 + d
    x = 1 / (1 + t)
    p = m * x**2 / (a * x**2 + b * x + 1)
    F = x * (1 - e * x) / p
    eq(P_t, m / p)
    eq((c + t) * P_t, m * (1 + t) + t * (t - r) * (t + q))
    eq((1 + N - 2 * c) / c, C / P)
    eq(-F.diff(t) * p / (x * x) - N, t * D / ((1 + t) * P_t))
    y = F / v
    dx = p * (F - y)
    dy = s * y * (1 - y / x)
    dt = -dx / x**2
    dk_dt = (v - 1) * (F.diff(t) / F - dy / (dt * y))
    dj_dt = t / ((1 + t) * (c + t))
    g = s / m * (t**2 + d * t - z)
    H = D / P_t - (s - N) * (1 + t) / t
    eq(dk_dt / dj_dt, -g + H * (1 - v))
    eq(
        F.diff(t) / F + s / (c + t),
        -t * D / ((1 + t) * (c + t) * P_t) + (s - N) / (c + t),
    )
    eq(P * D - D0 * P_t, t * (D0 * C - P * D1 - t * (P * D2 + D0)))
    eq(
        P * (D0 + D1 * t - D2 * t**2) - D0 * (P + C * t + t**2),
        t * (P * (D1 - t * D2) - D0 * (C + t)),
    )
    print("Physical field, trace, energy equation and comparison factors passed.")


def signs():
    _, h, t, d, c, N, s = field("h,t,d,c,N,s", QQ)
    eq((t**2 + d * t) - (h**2 - d * h), (t + h) * (t - h + d))
    eq(1 - 4 * c * (1 - c), (1 - 2 * c) ** 2)
    eq(4 * c * (1 - c) - 2 * N * c * (1 + N - 2 * c), 2 * c * (1 - N) * (2 + N - 2 * c))
    f = lambda u: u * u - (N - s) * u - s * (N - c)
    eq(f(N - c), -c * (N - c))
    eq(f(N), s * c)
    print("Strict comparison bounds and saddle slopes passed.")


def lyapunov():
    _, x, y, R, p, s = field("x,y,R,p,s", QQ)
    dOmega = (p - R) * (p * (s - R) + s * R) / (x * p * R**2)
    dx = x * R - p * y
    dy = s * y * (1 - y / x)
    dL = dOmega * dx + (1 - y / x) * (dx / y - x * dy / y**2)
    eq(dL, -s * (p - R) ** 2 / (p * R) - (s - R) * dx**2 / (x * y * R**2))
    print("Lyapunov derivative passed.")


if __name__ == "__main__":
    energy()
    signs()
    lyapunov()
```

### `algebra.py`

```python
"""Symbolic cross-checks for the uniform left-cycle criterion."""

from sympy import QQ
from sympy import Rational as R
from sympy.polys.fields import field


def eq(left, right):
    assert left == right or left - right == 0


def section():
    # Physical variables. N,H are defined by the original functional response.
    _, c, r, q, t, s = field("c,r,q,t,s", QQ)
    e = 1 - c
    X = 1 + t
    d, z = q - r, q * r
    C = c - d
    P = (c + r) * (c - q) / e
    Px = P - C * t + t**2
    m = c * P
    T = m / Px
    F = (c + t) * Px / (m * X**2)
    U = -X * T * F.diff(t) / F
    G = 1 / (X * F) - 1
    N = c + z / P
    H = (c + r) / (1 + r) * (1 - r * (q + r) / m)
    poly = t * (t - r) * (t + q)
    D0 = N * C - 2 * (z + d)
    D1 = 3 + N * (e + d)
    D2 = 1 + N
    g = s * poly / (m * X * (c + t))
    eq((F.diff(t) / F + s / (c + t)) / g, (U - s) / (s * G) - 1)
    Q = -t * (D0 - D1 * t - D2 * t * t) + (s - N) * X * Px
    eq(F.diff(t) / F + s / (c + t), Q / (X * Px * (c + t)))
    eq(C / P, (1 + N - 2 * c) / c)
    eq(H - N, r * (D0 - D1 * r - D2 * r * r) / ((1 + r) * (P - C * r + r * r)))
    E = D0 * (P * d + C * z) - D1 * P * z
    tau = D0 / D1
    eq(E, D1 * P * (tau * q - (q + tau - C / P * tau * q) * r))
    # Sign at the neutral saddle comes from the regular expansion at t=0.
    # (f_N'/g_N)(t) is proportional to (1+t/c)^(1+N) / X^2 times
    # (D0-D1 t-D2 t^2)/(z-dt-t²).
    eq((D0 * d - z * D1) + C / P * D0 * z, E / P)
    print("Physical variables and endpoint identities passed.")


def normalized():
    # Use formal ratios after applying the stated scale changes.
    _, h, u, x, k, b, Q, l, c, z = field("h,u,x,k,b,Q,l,c,z", QQ)
    v = 1 - h
    tau = h * Q
    m = v + h * x
    F = 1 - k * h * x + c * l * h**2 * x**2
    Y = (1 + tau * x) * F
    B = b + u * z * Q * c * l * h**2
    A = 1 + b * h * u + u * z * h**2 * (c * l - Q * k + tau * c * l * u)
    P0 = x - 1 + b * h * x * x
    P1 = h * B * x * x + A * x - z
    rem = x * P0 + u * z * Y - (x - u) * P1
    eq(
        rem,
        x
        * (
            z * (1 + tau * u) * (1 - k * h * u + c * l * h * h * u * u)
            - (1 - u - b * h * u * u)
        ),
    )
    for pole, num, slope in [
        (
            u,
            P0,
            v - u + 2 * h * (1 - b * u * v) * x - h * (1 - b * (v - u * h)) * x * x,
        ),
        (0, P1, z * (v + 2 * h * x) - h * (A - B * v) * x * x),
    ]:
        den = (x - pole) * m
        eq(num.diff(x) * den - den.diff(x) * num, slope)
    eq(1 - u - b * h * u * u, (v - u + k * h * u * v) + h * (1 - k * u * v - b * u * u))
    print("Scaling, pole removal and differentiation passed.")


def clearance():
    _, x, u, a, b, k, h, Q, B, i, d, M = field("x,u,a,b,k,h,Q,B,i,d,M", QQ)
    v = 1 - h
    D = (x - u) * (v + h * x)
    nu = x - 1 + b * h * x * x
    W = (1 + h * Q * x) * (1 + a * h * x)
    S = v - u + k * h * u * v
    slope = v - u + 2 * h * (1 - b * u * v) * x - h * (1 - b * (v - u * h)) * x * x
    V = (
        W * slope
        + (k * h - B * h * h * x + i * d * h * Q * (1 + h * Q * x)) * nu * D
        + h * M * x * nu * D**2
    )
    R0 = (1 + b * h * x) * D - v + u * h - h * x
    RN = (
        W * (2 * (1 - b * u * v) - (1 - b * (v - u * h)) * x)
        + k * (R0 - u * v * h * (Q + a + h * Q * a * x))
        - h * B * nu * D
        + i * d * Q * (R0 + h * Q * nu * D)
        + M * nu * D**2
    )
    eq(V, S * W + i * d * h * Q * u * v + h * x * RN)
    print("Nonnegative constant removal passed.")


def edges():
    _, n, x, k, b = field("n,x,k,b", QQ)
    m = 1 - k - b
    y = x - 1
    u = 1 - n
    rn = 2 * (1 - b * u) - (1 - b) * x + k * (x - u - 1) + 2 * m * y * (x - u) ** 2
    rh = (
        1
        - k * u
        - b * u * u
        + 2 * n * x
        - (1 - b) * x * x
        + k * (x - n) * x
        + 2 * m * (x - u) * (x - n) * x * x
    )
    eq(
        rn,
        m * (x * (2 * (x - R(3, 2)) ** 2 + R(1, 2)) + 2 * n * y * (2 * y + n))
        + n * (2 * b + k),
    )
    eq(
        rh,
        m * y**2 * (2 * x * x + 2 * x + 1)
        + n * (2 * b - b * n + k + (2 - k) * x + 2 * m * (1 - n) * x * x),
    )
    print("Both factorizations at the singular edge passed.")


def high_clearance():
    _, x, A, B, h, z, C, S, M, J, mu, u, W = field("x,A,B,h,z,C,S,M,J,mu,u,W", QQ)
    v = 1 - h
    m = v + h * x
    nu = h * B * x * x + A * x - z
    den = x * m
    V = (
        W * (nu.diff(x) * den - nu * den.diff(x))
        + h * J * nu * den
        + h * mu * (x - u) * nu * den**2
    )
    RH = W * M * v / C + x * (
        W * (2 * z - (A - B * v) * x) + J * nu * m + mu * (x - u) * nu * x * m**2
    )
    eq(V - S * v * W / C - h * RH, W * v * (z - (S + h * M) / C))
    print("Second nonnegative constant removal passed.")


def factor_check():
    # Keep D0,D1,D2,N independent after using the physical relations.
    _, c, q, r, t, P, C, s, D0, D1, D2 = field("c,q,r,t,P,C,s,D0,D1,D2", QQ)
    z = q * r
    d = q - r
    E = D0 * (P * d + C * z) - D1 * P * z
    U2 = P - C * d - z - D2 * P * z / D0
    D = D0 - D1 * t - D2 * t**2
    P_t = P - C * t + t**2
    eq(
        z * P * D / D0 + (t - r) * (t + q) * P_t,
        t * (E / D0 + t * (U2 - (C - d) * t + t * t)),
    )
    # Derivative of Z_s after removal of its power factor.
    R_t = (D0 + D1 * t + D2 * t**2) / ((t - r) * (t + q))
    X = 1 + t
    L = s / (c * P)
    V = R_t + L * P_t
    lhs = X * (c + t) * (V.diff(t) + ((1 + s) / (c + t) - 2 / X) * V)
    Q_s = X * (c + t) * P_t.diff(t) + ((1 + s) * X - 2 * (c + t)) * P_t
    eq(lhs, X * (c + t) * R_t.diff(t) + ((1 + s) * X - 2 * (c + t)) * R_t + L * Q_s)
    print("Low-speed factor and derivative prefactor passed.")


def scaling():
    _, x, c, Q, h, D1, i, N, d, k, b, P, u, A, V, B = field(
        "x,c,Q,h,D1,i,N,d,k,b,P,u,A,V,B", QQ
    )
    tau = h * Q
    t = tau * x
    v = 1 - h
    a = Q / c
    s = N + i * c * d
    L = 2 * c * P * (1 - v * (k + b)) / (tau * Q) ** 2
    mu = 2 * (1 - v * (k + b)) * s / c
    beta = (1 - N) * Q**2 / c
    # Treat q_j, nu_j/D_j and its x derivative as separate coefficients.
    Q_j = D1 * tau**2 * A
    R_j = D1 * h / tau * V
    R_prime = D1 * h / tau**2 * B
    # Use 1+N-2c = c C/P = c k/Q.
    coeff = c * k / Q - (1 - N) * t + i * c * d * (1 + t)
    psi = (1 + t) * (c + t) * R_prime + coeff * R_j + L * s / (c * P) * Q_j
    eq(
        tau**2 * psi / (D1 * c * h),
        (1 + t) * (1 + a * h * x) * B
        + h * (k - h * beta * x + i * d * Q * (1 + t)) * V
        + h * mu * A,
    )
    eq(
        Q_j / (t * (t - tau * u) * (t + v * Q)),
        D1 * h / tau * A / (x * (x - u) * (v + h * x)),
    )
    print("All scaled derivative coefficients passed.")


if __name__ == "__main__":
    section()
    normalized()
    clearance()
    edges()
    high_clearance()
    factor_check()
    scaling()
```

### `verify.cpp`

```cpp
// Bounds for a family of rational inequalities. All operations are outward.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <type_traits>
#ifdef NDEBUG
#error "Verification requires assertions"
#endif

#include <iostream>
using std::max;
using std::min;
using Z = int64_t;
using Wide = __int128_t;
constexpr Z S = Z(1) << 34;
Z down(Wide a, Z b) {
    assert(b > 0);
    Wide q = a >= 0 ? a / b : -((-a + b - 1) / b);
    assert(q > -(Wide(1) << 60) && q < (Wide(1) << 60));
    return Z(q);
}
Z up(Wide a, Z b) { return -down(-a, b); }
struct I {
    Z l, r;
    I() : l(0), r(0) {}
    I(int v) : l(S * v), r(S * v) {}
    I(Z a, Z b) : l(a), r(b) {
        assert(a <= b);
        assert(a > -(Z(1) << 60) && b < (Z(1) << 60));
    }
    I operator-() const { return I(-r, -l); }
    Z size() const { return r - l; }
    double low() const { return double(l) / S; }
    double high() const { return double(r) / S; }
};
I pos(I a) { return I(max(Z(0), a.l), a.r); }
I operator+(I a, I b) { return I(a.l + b.l, a.r + b.r); }
I operator-(I a, I b) { return a + -b; }
I operator*(I a, I b) {
    Wide l = min({Wide(a.l) * b.l, Wide(a.l) * b.r, Wide(a.r) * b.l, Wide(a.r) * b.r});
    Wide r = max({Wide(a.l) * b.l, Wide(a.l) * b.r, Wide(a.r) * b.l, Wide(a.r) * b.r});
    return I(down(l, S), up(r, S));
}
I operator/(I a, I b) {
    assert(b.l > 0);
    return I(down(Wide(a.l) * S, a.l < 0 ? b.l : b.r),
             up(Wide(a.r) * S, a.r > 0 ? b.l : b.r));
}
I sq(I a) {
    auto b = a * a;
    return pos(b);
}
struct D {
    // At a given h and at zero, together with the divided difference.
    I base, here, dd;
    D() : D(0) {}
    D(int v) : D(I(v)) {}
    D(I v) : base(v), here(v), dd(0) {}
    D(I a, I b, I c) : base(a), here(b), dd(c) {}
};
D operator+(D a, D b) { return D(a.base + b.base, a.here + b.here, a.dd + b.dd); }
D operator-(D a, D b) { return D(a.base - b.base, a.here - b.here, a.dd - b.dd); }
D operator*(D a, D b) {
    return D(a.base * b.base, a.here * b.here, a.dd * b.here + a.base * b.dd);
}
D operator/(D a, D b) {
    return D(a.base / b.base, a.here / b.here, (a.dd - b.dd * (a.base / b.base)) / b.here);
}
D sq(D a) { return D(sq(a.base), sq(a.here), a.dd * (a.here + a.base)); }

// Coordinates in the order h,n,x,k,b,Q,a,l,beta. The additional
// coefficients c,i,d1 are always enclosed by their complete intervals.
using Box = std::array<I, 9>;
I bound(int num, int den) { return I(0, up(Wide(S) * num, den)); }
const Box initial = {I(0, S),     I(0, S),     I(0, 4 * S), bound(27, 100), bound(2, 5),
                     bound(3, 5), bound(3, 5), bound(1, 5), bound(1, 10)};
template <class V> V test(const Box &box, V h, bool high) {
    V n(box[1]), x(box[2]), k(box[3]), b(box[4]), Q(box[5]), a(box[6]), l(box[7]),
        beta(box[8]);
    V c(I(0, S)), i(I(0, S)), d1(I(3 * S, 4 * S));
    V v = V(1) - h;
    V u = (V(1) - n) * v / (V(1) - k * h * v);
    // u <= 1-n and u <= v/(1-kvh)
    if constexpr (std::is_same_v<V, I>)
        u.r = min(u.r, S - box[1].l);
    else
        u.here.r = min(u.here.r, S - box[1].l);
    // Check bounds after every explicit intersection.
    if constexpr (std::is_same_v<V, I>)
        assert(u.l <= u.r);
    else
        assert(u.here.l <= u.here.r);
    V T = h * Q;
    V Ch = (V(1) + T * u) * (V(1) - k * h * u + c * l * sq(h * u));
    V M = V(1) - k * u * v - b * sq(u);
    V z = (n * v + h * M) / Ch;
    if constexpr (std::is_same_v<V, I>)
        z.r = min(z.r, S);
    else
        z.here.r = min(z.here.r, S);
    if constexpr (std::is_same_v<V, I>)
        assert(z.l <= z.r);
    else
        assert(z.here.l <= z.here.r);
    V W = (V(1) + T * x) * (V(1) + a * h * x);
    V delta = d1 * u * z * l * sq(h);
    V mu = V(2) * (V(1) - v * (k + b)) * (V(1) + u * v * h * l + i * delta);
    V den = v + h * x;
    // min(1,x) <= v+h*x <= max(1,x)
    if constexpr (std::is_same_v<V, I>) {
        den.l = max(den.l, min(S, box[2].l));
        den.r = min(den.r, max(S, box[2].r));
    } else {
        den.here.l = max(den.here.l, min(S, box[2].l));
        den.here.r = min(den.here.r, max(S, box[2].r));
    }
    if constexpr (std::is_same_v<V, I>)
        assert(den.l <= den.r);
    else
        assert(den.here.l <= den.here.r);
    // Residual after removing nonnegative terms in the N and H tests.
    if (!high) {
        V Dn = (x - u) * den;
        V nu = x - V(1) + b * h * sq(x);
        V r0 = (V(1) + b * h * x) * Dn - v + u * h - h * x;
        return W * (V(2) * (V(1) - b * u * v) - (V(1) - b * (v - u * h)) * x) +
               k * (r0 - u * v * h * (Q + a + h * Q * a * x)) - h * beta * nu * Dn +
               i * delta * Q * (r0 + h * Q * nu * Dn) + mu * nu * sq(Dn);
    }
    V A = V(1) + b * h * u + u * z * sq(h) * (c * l - Q * k + T * c * l * u);
    V b2 = b + u * z * Q * c * l * sq(h);
    V nu = h * b2 * sq(x) + A * x - z;
    V dr = V(2) * z - (A - b2 * v) * x;
    return W * M * v / Ch +
           x * (W * dr + (k - h * beta * x + i * delta * Q * (V(1) + T * x)) * nu * den +
                mu * (x - u) * nu * x * sq(den));
}
// Exact expansion at h=0 plus h times an interval enclosure of the
// divided difference. This preserves the zeros on the boundary.
I edge(const Box &p, bool high) {
    I h = p[0], n = p[1], x = p[2], k = p[3], b = p[4], m = I(1) - k - b;
    I y = x - I(1);
    I val =
        high ? m * sq(y) * (I(2) * sq(x) + I(2) * x + I(1)) +
                   n * (I(2) * b - b * n + k + (I(2) - k) * x + I(2) * m * (I(1) - n) * sq(x))
             : m * (x * (I(2) * sq(x - I(1) / I(2) - I(1)) + I(1) / I(2)) +
                    I(2) * n * y * (I(2) * y + n)) +
                   n * (I(2) * b + k);
    if (!high && x.l >= S / 2)
        val.l = max(val.l, down(m.l, 4));
    if (!high && x.r <= S / 2)
        val.l = max(val.l, (m * x).l);
    auto derivative = test<D>(p, D(I(0), h, I(1)), high).dd;
    return val + h * derivative;
}
long long visits = 0, passed = 0;
long long splits[9] = {};
void info(const Box &p, bool high) {
    std::cerr << (high ? "H" : "N") << "  ";
    for (auto u : p)
        std::cerr << "[" << u.low() << "," << u.high() << "] ";
    std::cerr << "\n";
}
bool prove(const Box &p, bool high, int depth) {
    visits++;
    auto v = test<I>(p, p[0], high);
    if (v.l >= 0) {
        passed++;
        return true;
    }
    if (p[0].l < S / 8) {
        if (edge(p, high).l >= 0) {
            passed++;
            return true;
        }
    }
    if (v.r < 0 || depth >= 90 || visits > 20000000) {
        info(p, high);
        std::cerr << "failed: " << v.low() << " " << v.high() << "\n";
        return false;
    }
    constexpr int weight[9] = {28, 20, 32, 12, 14, 5, 5, 2, 1};
    Z mx = -1;
    int j = -1;
    for (int k = 0; k < 9; k++) {
        Z score = weight[k] * p[k].size();
        if (score > mx) {
            mx = score;
            j = k;
        }
    }
    splits[j]++;
    Box l = p, r = p;
    Z m = (p[j].l + p[j].r) / 2;
    assert(p[j].l < m && m < p[j].r);
    l[j].r = m;
    r[j].l = m;
    return prove(l, high, depth + 1) && prove(r, high, depth + 1);
}
int main() {
    for (bool high : {false, true}) {
        passed = visits = 0;
        std::fill_n(splits, 9, 0);
        if (!prove(initial, high, 0))
            return 1;
        std::cout << (high ? "H" : "N") << " passed on " << passed << " terminal boxes.\n";
    }
    return 0;
}
```
