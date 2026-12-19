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

This is local Hopf cyclicity. It does not bound large cycles, cycles from
other types of singularities or the behavior of any real epidemic.

**Prior work.** [PR #75](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/75)
(thijsmissiaen-1) proposed the same maximum using a polynomial recursion,
interval charts and an isolated example. I reproduced that run at commit
`f30e123`. The Liénard idea and odd-coefficient obstruction are credited to
@ryouiki's desk note #3264 as summarized in reviews #3265 and #6523
(@n-shevko). Note #10245 reported numerical evidence on the sign. Here the
full locus, fixed-rate uniqueness and rank, sharp thresholds and rational
calculation are derived below. The program uses no source code or numerical
inputs from either open PR.

## 1. Reduction and units

Write $m_0=d_{\rm orig}+\mu_{\rm orig}$ and let $i$ be the original endemic
value of $I$. Use time $m_0 t_{\rm orig}$ and divide populations by $i$.
The rates $d,\mu,\delta$ are divided by $m_0$, the recruitment $b$ by
$i m_0$, and $k,\beta,\alpha$ are multiplied by $i/m_0,i,i^2$ respectively.
In the new units $d+\mu=I_*=1$. Define

$$
p=d+\delta,\qquad \lambda=\mu/p,\qquad
D_0=1+\beta+\alpha,\qquad K=k/D_0,\quad
r=-(\beta+2\alpha)/D_0,\quad A=\alpha/D_0.
$$

The sum $N=S+I+R$ satisfies $N'=b-dN$, so every periodic orbit is on
$N=b/d$. On this invariant plane the equilibrium has
$(S_*,I_*,R_*)=(1/K,1,\lambda)$. With $x=I-1$, $y=R-\lambda$ put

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

Use precisely the domain below.

$$
X>0,\quad Y>0,\quad E>0,\quad 5X+Y<1,\quad 0<1-p\lambda<p.
$$

Indeed $4A/r^2=4/W$, so the fourth inequality is exactly incidence
admissibility. Conversely these formulas give $T=pA/u>0$, all the rate
conditions, trace zero and $P=M=0$. Thus $F=H=0$ and the point has order
three. There are no forgotten divisions by zero. The parametrization is
one-to-one because the definitions recover $X,Y$.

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
multiplication by $d_1^2$ have nonnegative coefficients and positive constants in $X,\lambda-5$.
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
monotonicity. The two necessary bounds alone do not replace the test.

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

## 6. Rational witness and verification

For $X=1/51$, $Y=2/3$, the formulas give

$$
(b,d,k,\delta,\mu,\alpha,\beta)=
(3689/2322,7/129,43/1105,11/129,122/129,1/130,-189/1105).
$$

The equilibrium is $(43/2,1,61/9)$. Direct substitution gives
$\tau=0$, $T=136/5547$, and the three successive odd coefficients are
$0,0,24639953/543637222214$.

A second calculation at this point works directly with the original
planar field multiplied by $V$, in coordinates $x,\xi=Ky-px$. It uses

$$
\begin{aligned}
x'&=-(1+x)(\xi+Ax^2),\\
\xi'&=V(x)(Tx-p\xi)-p x'.
\end{aligned}
$$

Starting with $H_2=T x^2+\xi^2$, the program chooses homogeneous
$H_3,\ldots,H_8$ to give

$$
\frac{d}{dt}\sum_{n=2}^8 H_n
=\ell_1 H_2^2+\ell_2 H_2^3+\ell_3 H_2^4+O(\|(x,\xi)\|^9).
$$

For the degree-$n$ coefficients $h_j$ of $x^{n-j}\xi^j$, the linear
part acts by $T(j+1)h_{j+1}-(n-j+1)h_{j-1}$, with out-of-range entries
zero. At even degrees set $h_0=0$ and solve for $\ell_{n/2-1}$, at odd
degrees solve for $h_0$. Each final row is checked exactly. This gives
$\ell_1=\ell_2=0$, $\ell_3=-195670215/814415872$, independently
confirming order and sign at the example.

Run **python3 -I run.py**. The only output is the JSON interval. The
calculation uses sparse polynomials over exact rational numbers and
rational bisection. Every equality is checked on coefficients or rational
numbers. No rounding, sampled boxes, numerical root estimates or
external packages enter the proof. Truncation at degree five suffices
because $G(x)=x^2+O(x^3)$ and the fifth odd coefficient cannot vanish
on the common zero set. The analytic return-map arguments and the
interpretation of the sign identities above are for human review.
