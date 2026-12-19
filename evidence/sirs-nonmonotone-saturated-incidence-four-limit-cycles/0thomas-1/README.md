# Three is sharp, and every order-three point unfolds at fixed rates

For the generalized nonmonotone SIRS field in [Lu, Huang, Ruan & Yu, JDDE 33
(2021), 1625–1661](https://doi.org/10.1007/s10884-020-09862-3), the maximum
weak-focus order at a positive endemic Hopf point is **three**. This answers
the upper-bound alternative of the [problem](https://lefttosolve.com/biology/p/sirs-nonmonotone-saturated-incidence-four-limit-cycles)
and the question raised by Remark 4.10. The interval is `["3","3"]`.

The main additional result is a **classification of all maximizers**.
At fixed positive original $b,d,\mu,\delta$ there is at most one triple
$(k,\beta,\alpha)$ giving an order-three focus. Below is a necessary and
sufficient test for its existence. Every such focus is stable, is the only
positive endemic equilibrium for its parameters, and unfolds to three small
limit cycles by varying just that triple. We also obtain sharp universal
thresholds for two dimensionless rate ratios.

Section 7 also traps three distinct hyperbolic cycles for an explicit
one-parameter family arbitrarily close to a rational example.

This is local Hopf cyclicity. It does not bound large cycles, cycles from
other types of singularities or the behavior of any real epidemic.

**Prior work.** [PR #75](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/75)
(thijsmissiaen-1) proposed the same maximum using a polynomial recursion,
interval charts and an isolated example. I reproduced that run at commit
`f30e123`. The Liénard idea and odd-coefficient obstruction are credited to
@ryouiki's desk note #3264 as summarized in reviews #3265 and #6523
(@n-shevko). Note #10245 reported numerical evidence on the sign. Here the
full locus, fixed-rate uniqueness and rank, sharp thresholds and explicit
three-cycle certificate are derived below. The program uses no source code or numerical
inputs from either open PR.

## 1. Reduction and units

Write $m_0=d_{\rm orig}+\mu_{\rm orig}$ and let $i$ be the original endemic
value of $I$. Use time $m_0 t_{\rm orig}$ and divide populations by $i$.
The rates $d,\mu,\delta$ are divided by $m_0$, the recruitment $b$ by
$i m_0$, and $k,\beta,\alpha$ are multiplied by $i/m_0,i,i^2$ respectively.
In the new units $d+\mu=I_{\star}=1$. Define

$$
p=d+\delta,\qquad \lambda=\mu/p,\qquad
D_0=1+\beta+\alpha,\qquad K=k/D_0,\quad
r=-(\beta+2\alpha)/D_0,\quad A=\alpha/D_0.
$$

The sum $N=S+I+R$ satisfies $N'=b-dN$, so every periodic orbit is on
$N=b/d$. On this invariant plane the equilibrium has
$(S_{\star},I_{\star},R_{\star})=(1/K,1,\lambda)$. With $x=I-1$, $y=R-\lambda$ put

$$
V(x)=1-rx+Ax^2,\qquad q(x)=V(x)/(1+x).
$$

The original incidence denominator in these units is $D_0V(x)$.
Multiplying the field by the positive function $q$ near zero gives

$$
x'=(r-K)x-Ax^2-Ky=:w,\qquad y'=q(x)(\mu x-py).
$$

Trace and determinant are $\tau=r-K-p$ and $T=K\mu-p(r-K)$.
On Hopf, $r=p+K>0$ and $T=K\mu-p^2>0$. In particular $\beta<0$.
The inverse formulas are

$$
D_0=(1+r+A)^{-1},\quad k=KD_0,\quad
\alpha=AD_0,\quad \beta=-(r+2A)D_0,\quad b=d(1+1/K+\lambda).
$$

Thus $\beta>-2\sqrt{\alpha}$ is exactly $4A>r^2$ on Hopf. The three
quantities $(r,K,A)$ can be varied independently near a Hopf point
while keeping all four original rates fixed. Set
$i=(b_{\rm orig}/d_{\rm orig})/(1+1/K+\lambda)$ and undo the scaling above.
This is a smooth local inverse, since $T>0$ gives a locally unique smooth
equilibrium by the implicit function theorem.

## 2. A finite test for the focus order

On Hopf the equation is $x'=w$, $w'=-g(x)-f(x)w$, with

$$
\begin{aligned}
c&=2A-p(1+r),\quad h=A(2+p),\quad u=pA/T,\\
L&=u-r,\quad B=A-ur,\quad C=uA,\\
Q(x)&=V(x)(1+ux)=1+Lx+Bx^2+Cx^3,\\
g(x)&=T x Q(x)/(1+x),\quad f(x)=x(c+hx)/(1+x).
\end{aligned}
$$

Define $G(x)=2\int_0^x tQ(t)/(1+t)\,dt$ and take $z=x\sqrt{G(x)/x^2}$.
This analytic coordinate has $z_x(0)=1$. Set $v=w/\sqrt T$ and divide
the field by $\sqrt T z_x$. Since $zz_x=xQ(x)/(1+x)$, the result is

$$
\dot z=v,\qquad \dot v=-z-D(z)v,\qquad
D(z)=\frac{z}{\sqrt T}R(x(z)),\qquad R(x)=\frac{c+hx}{Q(x)}.
$$

Here is why odd coefficients of $R(x(z))$ suffice. Use signed polar
coordinates $z=\rho\cos\theta$, $v=-\rho\sin\theta$. Then

$$
\frac{d\rho}{d\theta}=
-\frac{\rho\,D(\rho\cos\theta)\sin^2\theta}
{1-D(\rho\cos\theta)\sin\theta\cos\theta}.
$$

With only the odd part of $D$, the system is reversible under
$(z,v)\mapsto(-z,v)$ and time reversal. A small orbit crosses the fixed
axis twice per turn, so reflection closes it. If the first even term of
$D$ is $a z^{2j}$, the full return displacement from $\rho(0)=s$ is

$$
-a s^{2j+1}\int_0^{2\pi}\cos^{2j}\theta\sin^2\theta\,d\theta
+O(s^{2j+2}).
$$

Indeed both radii equal $s+O(s^2)$ uniformly for one turn. At the same
radius the change in the radial right side is the displayed integrand
times $-a s^{2j+1}$ up to $O(s^{2j+2})$. Its radial derivative for the
odd-only system is $O(s)$, so propagation of the radius difference alters
only the remainder (variation of constants). The integral is positive.
Thus an odd leading term of degree $2j-1$ in the odd part of $R(x(z))$
means order $j$, stable if that coefficient is positive.

The program divides series exactly through degree five. It cancels even
terms using $z^2=G(x)$, without inverting the series. After subtraction
of the constant and multiples of $G,G^2$, the first surviving odd
coefficient is unchanged because $z=x+O(x^2)$. Successively it obtains

$$
\begin{array}{c|c|c}
\text{degree in }z & \text{condition} & \text{coefficient of }R(x(z)) \\
1 & \text{always} & F=h-cL \\
3 & F=0 & cH/3,\quad H=B(5L-2)-3C \\
5 & F=H=0 & -2cB(L-1)(35L(L-1)+6)/45 .
\end{array}
$$

If $F=0$, then $h=cL>0$. Since $h-c=p(A+1+r)>0$, either $L<0$
or $L>1$. If also $H=0$, then $B(5L-2)=3C>0$. No factor in the
last row vanishes. This proves the upper bound without a search over boxes.

## 3. All order-three points, with their stability

Introduce $X=(ru/A-1)/3$, $Y=2K/p$, and abbreviate

$$
J=1+3X,\qquad W=3+Y+5X,\qquad E=1-(7+5Y)X-10X^2.
$$

Initially $X>-1/3$, $J>0$, $Y>0$. Substitute $A=ru/J$ and $p=2r/(2+Y)$.
The identity that makes the classification possible is

$$
\begin{aligned}
P&=X(2+5r-5u)-u, \qquad M=rJ-uW,\\
JH&=3ruP,\qquad
\frac{J(2+Y)}{2r} F=-(1-L)M-uP.
\end{aligned}
$$

So $F=H=0$ implies $M=P=0$, since $L\ne 1$. Now $W-J=2+Y+2X>0$.
Hence $r>u$ and $P=0$ forces $X>0$. Also $Eu=2XJ$ forces $E>0$.
Solving this linear system in $r,u$ gives the full parametrization below.

$$
\begin{aligned}
r&=\frac{2XW}{E},\qquad u=\frac{2XJ}{E},\qquad A=\frac{ru}{J},\\
p&=\frac{2r}{2+Y},\qquad K=r-p,\qquad
\lambda=\frac{4+Y+6X}{YJ},\\
\mu&=p\lambda,\qquad d=1-\mu,\qquad \delta=p-d.
\end{aligned}
$$

The parameters satisfy all five inequalities below.

$$
X>0,\quad Y>0,\quad E>0,\quad 5X+Y<1,\quad 0<1-p\lambda<p.
$$

Indeed $4A/r^2=4/W$, so the fourth inequality is exactly incidence
admissibility. Conversely these formulas give $T=pA/u>0$, all the rate
conditions, trace zero and $P=M=0$. Thus $F=H=0$ and the point has order
three. The parametrization is one-to-one because the definitions recover $X,Y$.

At each such point $L<0$, $c=h/L<0$ and $B=3C/(5L-2)<0$.
The degree-five coefficient above is **positive**, so the focus is stable.
Moreover $\lambda>5$ since
$4+Y+6X-5YJ=4(1-Y-5X)+X(26-15Y)>0$. Thus $p<1/5$ and
$u<r=p(2+Y)/2<3/10$. The other root of the endemic equilibrium
equation has $I=1-1/u<0$, by substituting $y=\lambda x$ in $x'=0$.
There is just one positive endemic equilibrium.

## 4. A fixed-rate test and sharp thresholds

Take the original rates as given, so that
$p=(d_{\rm orig}+\delta_{\rm orig})/(d_{\rm orig}+\mu_{\rm orig})$ and
$\lambda=\mu_{\rm orig}/(d_{\rm orig}+\delta_{\rm orig})$.
Necessarily $1/(\lambda+1)<p<1/\lambda$.

**Test.** Require $\lambda>5$. Let $a$ be the unique root in $(0,1/5)$ of
$\lambda(1-5a)(1+3a)=5+a$. An order-three focus exists exactly when

$$
p(3-5a)(1-12a+15a^2)<16a.
$$

To see this, fix $\lambda>5$ and vary $X$ starting at zero. Then

$$
Y(X)=\frac{4+6X}{\lambda(1+3X)-1},\qquad
\mathcal P(X)=\frac{4X}{E}\left(1+\frac{1+5X}{2+Y(X)}\right).
$$

Writing $d_1=\lambda(1+3X)-1$, one has $Y'=-6(\lambda+1)/d_1^2<0$,
$(XY)'>0$ and $5+Y'>0$. For instance the last two numerators after
multiplication by $d_1^2$ have nonnegative coefficients and positive
constant terms in $X,\lambda-5$.
So $5X+Y$ increases from below one to one at $a$ and $E$ strictly
decreases from one. The allowable $X$ run up to the earlier of $a$ and
the first zero of $E$. Throughout that interval $\mathcal P'(X)>0$,
as is clear from the positive increasing factors. Its range starts at zero
and ends at infinity if $E$ vanishes first or at $a$. Otherwise it ends at
$16a/((3-5a)(1-12a+15a^2))$. This gives the strict test, and
$\mathcal P(X)=p$ has exactly one solution when the test passes.

Two sharp consequences, with decimal **enclosures** for the endpoints, are

| Ratio | Necessary range | Enclosure of the sharp endpoint |
|---|---|---|
| $\lambda$ | $\lambda>\lambda_{\min}$ | $(5.28587504683198,5.28587504683200)$ |
| $p$ | $p<p_{\max}$ | $(0.18763272601736,0.18763272601738)$ |

Indeed let $\Lambda(a)=(5+a)/((1-5a)(1+3a))$ and
$U(a)=16a/((3-5a)(1-12a+15a^2))$ up to the first positive pole of $U$,
and take $U=+\infty$ thereafter. On $(0,1/5)$, $\Lambda$ is strictly
increasing, and $U$ increases strictly while finite. The allowable $p$
form exactly the interval
$(1/(\Lambda+1),\min\{1/\Lambda,U\})$ when nonempty.
The infimum of $\lambda$ occurs in the limit at $U(\Lambda+1)=1$.
The supremum of $p$ is the crossing at $U\Lambda=1$. Both crossings
are in $(0,1/20)$, and each can be approached from the open domain.
The program brackets both roots and propagates rational endpoints by
monotonicity. Use the joint test above to check a particular pair of rates.

## 5. Transversality and small cycles

At fixed $p,\lambda$ on Hopf, $(X,u)$ are valid local coordinates at each
order-three point. Indeed $Y=2K/p$ has nonzero derivative in $K$,
$Y'(X)\ne0$, and $u=pA/T$ has positive derivative in $A$ at fixed $K$.
Here $X=(rp/T-1)/3$ is independent of $A$ and the formula for $Y(X)$
holds everywhere nearby on Hopf by this definition.

The derivative $P_u=-(1+5X)$ is nonzero. Along $P=0$ one has

$$
M=\frac{Er-2XW}{1+5X}
  =\frac{E(2+Y)}{2(1+5X)}\big(p-\mathcal P(X)\big).
$$

Its derivative there at the zero is nonzero. Hence $P,M$ and therefore
$F,H$ have rank two on Hopf. The trace has derivative one in $r$ at fixed
$K,A$. By Section 1 the full rank three uses only the original incidence
parameters.

For completeness, write the signed one-turn displacement as
$\Delta(s)=\sum_{j\ge1}a_js^j$. The polar equation is analytic in $s$ and
parameters near Hopf over a full turn. The same energy coordinates extend
nearby using $T=K\mu-p(r-K)>0$ and $f=pq-(r-K)+2Ax$. The linear multiplier
is $\exp(\pi\tau/\sqrt{T-\tau^2/4})$, so $a_1$ vanishes simply in trace.
By Section 2, $a_3$ on $a_1=0$ is a nonzero multiple of $F$, and $a_5$ on
$a_1=a_3=0$ a nonzero multiple of $H$ near each order-three point.
Thus $(a_1,a_3,a_5)$ are local parameters and $C_7=a_7(0)<0$ at their origin.

Choose them as the coefficients of $s,s^3,s^5$ in

$$
C_7 s(s^2-\varepsilon^2)(s^2-4\varepsilon^2)(s^2-9\varepsilon^2).
$$

The even coefficients $a_2,a_4,a_6$ vanish when all preceding odd ones
vanish, by the same return calculation. Smoothness in these local
parameters therefore makes them respectively $O(\varepsilon^6)$,
$O(\varepsilon^4)$ and $O(\varepsilon^2)$. At $s=\varepsilon v$ the
displacement divided by $\varepsilon^7$ converges uniformly on bounded
$v$ to $C_7v(v^2-1)(v^2-4)(v^2-9)$. The sign changes near $1,2,3$ give
three distinct small cycles for sufficiently small positive $\varepsilon$.

Conversely, at an order-$j$ focus the $(2j+1)$st derivative of the signed
displacement stays nonzero on a small interval for all nearby parameters.
Rolle's theorem bounds its distinct zeros by $2j+1$. Zero is always a root
and each nearby cycle gives two roots, one on either ray of the section
(the angular speed stays positive and the one-turn map is increasing).
So at most $j$ such cycles bifurcate.

## 6. A rational witness

For $X=1/51$, $Y=2/3$, the formulas give

$$
(b,d,k,\delta,\mu,\alpha,\beta)=
(3689/2322,7/129,43/1105,11/129,122/129,1/130,-189/1105).
$$

The equilibrium is $(43/2,1,61/9)$. Direct substitution gives
$\tau=0$, $T=136/5547$, and the three successive odd coefficients are
$0,0,24639953/543637222214$.

## 7. A second, constructive check by trapping three periodic orbits

This section locates and counts the cycles for an explicit family. All decimals below denote exact rationals.
For **every** $0<\varepsilon\le 10^{-4}$ put $Z=\varepsilon^2$.
Keep $p=6/43$, $\mu=122/129$, and use the inverse formulas of Section 1 with

$$
\begin{aligned}
K&=2/43-(11997/30000)Z,\qquad A=17/1849-(1711/30000)Z,\\
\tau&=9Z^3,\qquad r=p+K+\tau,\qquad h_0=p+\tau/2.
\end{aligned}
$$

Keep $x,y$ as in Section 1. In this section set $v=Ky-h_0x$, $T_0=K\mu-h_0^2$,
$M_0=K\mu-ph_0$ and $E_0=T_0x^2+v^2$. Multiplying the original planar
field by $V$ gives the polynomial equations

$$
x'=(1+x)(\tau x/2-v-Ax^2),\qquad
v'=V(x)(M_0x-pv)-h_0x'.
$$

**Claim.** There are exactly three cycles contained in $E_0\le16Z$,
two attracting and one repelling, all hyperbolic. These ellipses shrink
to the witness. The program checks $1/25<K<1$, $0<h_0<1$, $A>0$,
$4A>r^2$, $T_0>1/49$. Here $|x|\le28\varepsilon$ and
$|y|\le25(4+28)\varepsilon$, so the whole region is inside $S,I,R>0$.

### Polynomial certificate

The program constructs a polynomial $H_{\star}=E_0+\sum_{n=3}^{14}H_n$
with $H_n$ homogeneous of degree $n$ in $x,v$. Below $s=E_0/Z$,
$q_{\star}=H_{\star}/Z$ and $\theta$ is the polar angle of $(\sqrt{T_0}x,v)$.
Put $\mathcal D=s\partial_s$ holding $\theta,\varepsilon$ fixed. Define

$$
U=H_{\star}/E_0,\qquad B_{\star}=(xv'-vx')/E_0,\qquad
F_{\star}=\frac{H_{\star}'}{\varepsilon^6 E_0}.
$$

The comparison cubic is

$$
P_{\star}(s)=9-\frac{337841859963}{28900000000}s
+\frac{993386043}{295936000}s^2-\frac{195670215}{814415872}s^3.
$$

On $0<s\le16$ the code checks the following uniform bounds.

| Function $G$ | Bound for $\lvert G\rvert$ | Bound for $\lvert\mathcal D G\rvert$ |
|---|---|---|
| $U-1$ | $1/200$ | $1/400$ |
| $B_{\star}-1$ | $1/200$ | $1/400$ |
| $F_{\star}-P_{\star}$ | $3/10$ | $1$ |

To construct the polynomial, use successive homogeneous corrections
based on the rotation $(-v,T_0x)$. At degree $n$ let $R_n$ be the
contribution from the nonlinear field and already chosen terms.
For $n=2m$ subtract its angular mean $\ell_{m-1} E_0^m$ on an ellipse.
The program computes the mean from the integrals of
$\cos^{2m-2i}\theta\sin^{2i}\theta$. The rotation operator sends the
coefficient list of $H_n$ in $x^{n-j}v^j$ to
$T_0(j+1)h_{j+1}-(n-j+1)h_{j-1}$. Invert it against the negative of
the remaining polynomial by separate recurrences on even and odd indices,
putting $h_n=0$ for even $n$. Keep powers through $Z^3$ in constructing
the corrections. At $Z=0$ this gives
$\ell_1=\ell_2=0$, $\ell_3=-195670215/814415872$, an independent
check of the witness directly from the planar field.

**The check uses the entire polynomial.** The program recomputes the full derivative $\nabla H_{\star}\cdot(x',v')$ up to its
actual degree 16 with all powers of $Z$ retained, and subtracts
$\varepsilon^6 E_0 P_{\star}(E_0/Z)$. The angular and level errors are computed
in the same way. To bound any resulting term
$c Z^i x^{n-j}v^j\varepsilon^a/E_0$ use

$$
|c|\frac{7^{n-j}}{2^{\min(j,n-j)}}\,4^{n-2}
(10^{-4})^{2i+n-2+a}.
$$

Indeed $|x|\le7\sqrt{E_0}$, $|v|\le\sqrt{E_0}$,
$2|xv|\le7E_0$ and $\sqrt{E_0}\le4\varepsilon$.
Here $a=-6$ for the radial speed and zero otherwise. The program rejects
any negative exponent after terms are collected. Applying $\mathcal D$
multiplies each term by $(n-2)/2$. Summing these bounds proves the table,
including all truncation errors.

### Why these checks count cycles

Since $U+\mathcal D U>0$, $q_{\star}=sU$ increases strictly on each ray.
All levels through $q_{\star}=9.5$ exist on every ray, and the disk has
$q_{\star}<17$. Angular speed is $\sqrt{T_0}B_{\star}>0$. For a $q_{\star}$ interval $[a,b]$
use the containing $s$ interval $[200a/201,\min(200b/199,16)]$.
On each such interval the program checks cubic bounds by the four
Bernstein coefficients. Their convex hull contains all values, since
the Bernstein basis is nonnegative and sums to one.

| $q_{\star}$ range | Polynomial check | Consequence |
|---|---|---|
| $(0,0.9]$ | $P_{\star}>1/2$ | outward |
| $[0.9,1.2]$ | $\mathcal D P_{\star}<-5$ | one attracting cycle |
| $[1.2,3.6]$ | $P_{\star}<-1/2$ | inward |
| $[3.6,4.1]$ | $\mathcal D P_{\star}>5$ | one repelling cycle |
| $[4.1,8.7]$ | $P_{\star}>1/2$ | outward |
| $[8.7,9.5]$ | $\mathcal D P_{\star}<-5$ | one attracting cycle |
| $[9.5,17]$ inside the disk | $P_{\star}<-1/2$ | inward |

On each of the three annuli the code also checks $|P_{\star}|<6$. The scalar equation

$$
\frac{d\log q_{\star}}{d\theta}=
\frac{\varepsilon^6}{\sqrt{T_0}}\frac{F_{\star}}{U B_{\star}}
$$

has a right side strictly monotone in $\log q_{\star}$ with the sign of
$\mathcal D P_{\star}$. In fact $|\mathcal D\log(UB_{\star})|<1/199$ and $|F_{\star}|<7$,
so the derivative with respect to $\log q_{\star}$ has the sign of
$\mathcal D F_{\star}-F_{\star}\mathcal D\log(UB_{\star})$. This last expression differs
from $\mathcal D P_{\star}$ by less than $1+7/199$.

The inner and outer annuli are invariant forward, and the middle one
backward. In that time direction the one-turn map in $\log q_{\star}$ maps a
closed interval into itself. Its derivative is the exponential of the
integrated scalar derivative, strictly between zero and one. This proves
existence, uniqueness and hyperbolicity in each annulus. A cycle cannot
cross a level with strict one-way flow or lie in a gap with strictly
monotone $q_{\star}$. This excludes all other cycles contained in the disk.

## 8. Reproduction and scope of the check

Run `python3 -I run.py`. The only output is the JSON interval. The
calculation uses sparse polynomials over exact rationals, rational
bisection and absolute coefficient bounds. No floating point, numerical
integration, external packages or sampled boxes enter the proof. In
Section 2 the fifth odd coefficient suffices because the first three
cannot vanish together. In Section 7 all remaining polynomial terms
are explicitly bounded. The reduction, analytic return-map arguments and
interpretation of the sign checks above are for human review.
