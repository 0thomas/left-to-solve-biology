# The critical delay for decreasing Mackey–Glass feedback with real exponent at least five

**Supplement to [desk candidate 5876](https://github.com/0thomas/left-to-solve-biology/tree/faee6a15d5a7c946b27ab39f4b0d28222e123b18/evidence/mackey-glass-decreasing-local-implies-global/0thomas-1).** 0thomas with OpenAI Codex, 13 December 2026. A proposed computer-assisted proof for independent review. The calculation uses integer and rational arithmetic throughout.

## 1. Statement and normalization

Fix **any real** $n\ge5$. For continuous nonnegative histories consider

$$
 x'(t)=-x(t)+\frac{2}{1+x(t-h)^n},\qquad h\ge0.
$$

Put $a=n/2$. Then every solution converges to $1$ if and only if

$$
 0\le h\le h_*=\frac{\arccos(-1/a)}{\sqrt{a^2-1}} .
$$

Attraction on the closed interval of delays is uniform over delays and over histories bounded by any fixed constant, for each fixed exponent. The equilibrium is Lyapunov stable there, including at the first imaginary-root crossing. For each larger delay, a dense countable intersection of open sets in the nonnegative history space consists of histories that do not converge to $1$.

The $n=20$ certificate uses a single excursion bound and a simple estimate of a cubic integral. To cover this whole family we improve the excursion bounds and estimate two shifted values together. The division at zero frequency and the argument above the critical delay carry over.

Set

$$
 d=1/a,\quad q=\sqrt{1-d^2},\quad
 P=\frac{\arccos(-d)}q,\quad H=ah,\quad z(s)=a(x(s/a)-1).
$$

Thus $0<d\le2/5$, $H\le P$ corresponds to $h\le h_*$, and

$$
 z'(s)+d z(s)=g(z(s-H)),\qquad
 g(u)=\frac{1-(1+du)^{2/d}}{1+(1+du)^{2/d}}
     =-\tanh\left(\frac{\log(1+du)}d\right),\quad R(u)=u+g(u).
$$

The rational expression in the power gives the continuous extension $g(-1/d)=1$. We have $g(0)=0$, $g'(0)=-1$, $ug(u)\le0$ and $|g|\le1$. The endpoint $d=0$ will only be used by continuity in the finite inequalities.

Variation of constants and steps of length $h$ give global solutions with $0\le x(t)\le 2+x(0)e^{-t}$, with strict positivity for strictly positive histories. Zero delay follows by the ODE comparison. For $0\le H\le P$ it suffices to show that **every bounded complete trajectory** with $x\ge0$ has $z\equiv0$. Indeed a failure of uniform attraction gives bounded histories, a convergent subsequence of delays and times tending to infinity with $|z|$ bounded below by a positive constant at those times. The translates by these times are uniformly bounded and equicontinuous on any fixed compact interval, by the equation. Diagonal extraction gives local uniform convergence. The integral equation passes to the limit even with varying delays, giving a bounded complete trajectory with $z(0)\ne0$. Uniform attraction of individual values gives uniform attraction of segments since $H\le P$. On any finite time interval the running supremum is bounded by the initial norm times $\exp((d+\operatorname{Lip}(g))s)$ by Grönwall on the relevant compact range. Together with uniform attraction on a bounded neighborhood this also gives uniform Lyapunov stability.

## 2. A bound on both excursions

Let $z$ be such a complete trajectory for $0\le H\le P$. If $z(t)\ne0$, there is a last zero $s<t$. Otherwise its strict sign on the entire past would contradict

$$
 z(t)=\int_{-\infty}^t e^{-d(t-u)}g(z(u-H))\,du .
$$

During the first delay after $s$ the absolute value cannot exceed $H$ by the bound on $g$. Until the next zero, it cannot increase past $s+H$ because the forcing then opposes its sign. This already settles $H=0$.

For the other delays we prove the common bound

$$
 |z(t)|\le \rho=18/25 . \tag{1}
$$

The calculation covers $[0,2/5]$ by the 64 closed intervals $[l,r]=[(i-1)/160,i/160]$. On each, let $\bar P$ be an upper bound on $P$ as described below. Start with upper bounds $p=m=\bar P$ for $z$ and $-z$. Here and in subsequent steps $r\max(p,m)<1$, checked in the calculation. To update the positive or negative excursion, respectively, use

$$
 \begin{aligned}
 y=z,\quad b=m,\quad &F(v)=\tanh\!\left(-\log(1-rv)/r\right),\\
 y=-z,\quad b=p,\quad &F(v)=\tanh\!\left(\log(1+lv)/l\right)
 \end{aligned}
$$

with the limit $F(v)=\tanh v$ when $l=0$ in the second line. These increasing functions bound the positive part of the corresponding forcing when the delayed value of $y$ is at least $-v$. Indeed the two log quotients equal the integrals of $1/(1-ru)$ and $1/(1+lu)$ from $0$ to $v$, respectively. This proves the claimed monotonicities in the parameter.

We have $y'+dy\le F(b)$ globally. Integrating backwards from $y(s)=0$ gives

$$
 y(s-u)\ge -F(b)\frac{e^{du}-1}{d},\quad u\ge0.
$$

While $y(s+t)>0$ on this excursion and $0\le t\le H$, the two bounds therefore give

$$
 y'(s+t)+l y(s+t)\le
 F\!\left(\min\left\{b,\ F(b)\frac{e^{r(\bar P-t)}-1}{r}\right\}\right). \tag{2}
$$

Here $(e^{du}-1)/d=\int_0^u e^{dv}\,dv$ increases in $d,u$. The right side in (2) decreases in $t$. Divide $[0,\bar P]$ into 192 equal cells of length $\Delta$. With $a_j$ an upper bound on the right side at the left endpoint $j\Delta$, set

$$
 Y_0=0,\qquad
 Y_{j+1}=(1-l\Delta+(l\Delta)^2/2)Y_j+\Delta a_j .
$$

Indeed comparison to the solution of $w'+lw=a_j$ starting at $Y_j$ bounds the endpoint by $Y_{j+1}$. The comparison solution is monotone on that cell, so $\max(Y_j,Y_{j+1})$ bounds the whole cell even if the excursion or delay ends inside it. Use $\max_j Y_j$ as the updated bound on this side and update the two sides simultaneously. After 24 rounds the largest upper bounds over the parameter cells are $0.703162666$ for $z$ and $0.612690445$ for $-z$, proving (1).

**Rounding and elementary functions.** All bounds are rational. We have

$$
 P=(\pi/2+\arctan(d/q))/q,\qquad P'=(1+dP)/(1-d^2)>0 .
$$

At each endpoint we bracket $q$ by an integer square root at scale $10^{12}$. The first eight and nine terms of the alternating arctangent series enclose $\arctan(d/q)$ after substituting the appropriate endpoints. The same sums at $1/5,1/239$ give $3.14159<\pi<3.14160$ by Machin's identity. Round the upper bound for $P(r)$ up to a multiple of $10^{-9}$ to obtain $\bar P$.

For $y=rv$ in the first log and $y=lv$ in the second, the log quotients are bounded above respectively by

$$
 v\left(1+\frac y2+\frac{y^2}3+\frac{y^3}4+\frac{y^4}{5(1-y)}\right),\qquad
 v\left(1-\frac y2+\frac{y^2}3-\frac{y^3}4+\frac{y^4}5\right)
$$

by the geometric and alternating bounds. At a nonnegative argument $t$, use $\tanh t\le\min(1,N/D)$ with

$$
 N=t(t^4+105t^2+945),\qquad D=15t^4+420t^2+945.
$$

The identity $N'D-ND'-D^2+N^2=t^{10}$ shows that $(N/D)'\ge1-(N/D)^2$ with initial value zero. Scalar comparison proves this bound. For $t=ru<1$, use

$$
 \frac{e^{ru}-1}{r}\le u\left(1+\frac t2+\frac{t^2}6+\frac{t^3}{24}+
 \frac{t^4}{120(1-t/6)}\right)
$$

by the ratio bound for the tail. The checker rounds each indicated log bound, gain, exponential quotient, damping coefficient, time step used for the input term, argument in (2) and new $Y_j$ **up** to multiples of $10^{-9}$. The backward time $u=\bar P-j\Delta$ is exact. All rounded quantities enter monotonically in the upper estimates. In particular we use monotonicity of the true gain and evaluate its upper bound at the rounded argument.

## 3. Two frequency estimates

For real $v\in H^1(\mathbb R)$ set

$$
 \mathcal B_H v(t)=v(t)+d v(t+H)+v'(t+H),\qquad
 B=1+E,\quad E=(d+iw)e^{iwH},\quad j=\frac{1+d}{P+d}.
$$

With Fourier modes $e^{iwt}$ the symbol is $B$. We claim that for $0\le H\le P$ and real $w$,

$$
 \begin{aligned}
 Q(w,H)&=|B|^2-(1+d)\operatorname{Re} B+jw\operatorname{Im} B\\
       &=w^2-d(1-d)+(1-d)\operatorname{Re} E+jw\operatorname{Im} E\ge0 .
 \end{aligned} \tag{3}
$$

Use evenness to take $w\ge0$. On a parameter cell let $P_-,P_+$ be the rational lower and upper bounds at $l,r$. The checker proves $1<P_-\le P\le P_+<2+l$. Since $P'\ge1$, the numerator in $j'$ is $P-1-(1+d)P'<0$. Thus $j_-\le j\le j_+$ with $j_-=(1+r)/(P_++r)$ and $j_+=(1+l)/(P_-+l)$.

**High frequencies.** Put $W=13/10-3l/10$. For $w\ge W$ the constant term $w^2-d(1-d)$ is positive and dominates the oscillating part by Cauchy–Schwarz. Indeed

$$
 (w^2-d(1-d))^2-(w^2+d^2)((1-d)^2+j^2w^2)
 =w^2\big((1-j^2)(w^2+d^2)-1\big)>0
$$

using $(1-j_+^2)(W^2+l^2)>1$.

**Low frequencies.** For $0\le w\le W$ the oscillating part is a positive amplitude times the cosine of

$$
 \arctan(w/d)+wH-\arctan(jw/(1-d)).
$$

This angle is nonnegative since $jd\le1-d$. It is increasing in $H$ for $w>0$ and at $H=P$ increases in $w$ since $P_->j_+/(1-r)$. Its value at $W,P$ is below $\pi$. The checker tests

$$
 WP_+-(x-x^3/3)-(\pi_-/4+L(z))<\pi_-/2
$$

with $x=l/W,\ y=Wj_-/(1-l),\ z=(y-1)/(1+y),\ \pi_-=3.14159$, and $L(z)=z$ for $z<0$, $z-z^3/3$ otherwise. This suffices by $\arctan(W/d)=\pi/2-\arctan(d/W)$, $\arctan y=\pi/4+\arctan z$ and the elementary lower bounds for the arctangent. Consequently the minimum over $H$ is attained at $P$.

**Convexity after division.** At $w=0$, $Q(0,P)=0$. For $w>0$ put $u=P^2 w^2$. Expanding the sine and cosine at $H=P$ gives

$$
 \begin{aligned}
 F(u)&=\frac{Q(w,P)}{w^2}
   =1+\sum_{m\ge0}\frac{(-1)^m u^m}{(2m)!}A_m,\\
 A_m&=j-\frac{(1-d-jd)P}{2m+1}
       -\frac{d(1-d)P^2}{(2m+1)(2m+2)} .
 \end{aligned}
$$

The coefficients increase to $j$ and $A_2>0$. The series for $F''$ alternates from a positive term, with successive absolute ratios for $m\ge2$ and $u>0$ given by

$$
 \frac{m+1}{m-1}\frac{u}{(2m+1)(2m+2)}\frac{A_{m+1}}{A_m}.
$$

With $U=(WP_+)^2$ these ratios are bounded by $U A_3/(10 A_2)$ for $m=2$, and $Uj/(28 A_2)$ for $m\ge3$. Both are strictly below 1. The checker uses the endpoint bounds on $P,j,d$ in each coefficient, observing that $d(1-d)$ increases on this range. Therefore $F''>0$ on $[0,U]$. At $w=q$ we have $E=-1$ and $\partial_w E=-q-i(d+P)$. The choice of $j$ gives $Q=\partial_w Q=0$ there. Since $0<q<W$, a stationary zero of this strictly convex function proves (3).

**Half-period shift.** For $Sv(t)=v(t-\pi/q)$ we also have

$$
 \|v+Sv\|_2\le c\|\mathcal B_H v\|_2,\qquad c=\pi/q^2 . \tag{4}
$$

By evenness take $w\ge0$. For $w\ge q$, convexity gives $|B|\ge\sqrt{d^2+w^2}-1\ge q(w-q)$. If $0\le w\le q$, the argument of $E$ is in $[0,\pi]$ and largest at $H=P$, so $|B|$ is smallest there. At $P$ it equals

$$
 |(d+iw)e^{-i(q-w)P}-(d+iq)|\ \ge\ |w-q|.
$$

Indeed the clockwise rotation increases the angle between the two vectors from $\arctan(q/d)-\arctan(w/d)$ by $(q-w)P$ to at most $\arctan(q/d)+qP=\pi$, increasing their distance. Finally $|1+e^{-iw\pi/q}|\le(\pi/q)|w-q|$. Plancherel proves (4).

## 4. A paired inequality for the nonlinear remainder

Use the following two choices of $K$ and $G$.

$$
 \begin{array}{c|c|l}
 \text{range of } d & K & G(t)\\ \hline
 [0,1/4] & 13/4 & 120-130t-160t^2\\
 [1/4,2/5] & 18/5 &123-590t-180t^2+500t^3
 \end{array}
$$

On either range $K\ge1/(1+d)+c^2/5$ by bounding each term at its larger endpoint value. Set $L(t)=tR(t)-KR(t)^2$. We prove

$$
 L(u)+L(v)+\frac25(u+v)^2\ \ge\ \frac{u^4+v^4}{200}
 \qquad(|u|,|v|\le\rho). \tag{5}
$$

**Single variable.** First,

$$
 L(t)\ge\frac d2 t^3+\frac{G(t)}{1000}t^4,\qquad |t|\le\rho. \tag{6}
$$

In fact the generalized binomial theorem gives

$$
 A=(1+dt)^{2/d}
 =\sum_{k=0}^{12}\frac{t^k}{k!}\prod_{j=0}^{k-1}(2-jd)+t^3 e,\qquad |e|\le1/50000 .
$$

For the first five factors $|2-jd|\le2$, and $|2-jd|/(j+1)\le2/5$ for $j\ge5$. Thus after removing $|t|^3$ the omitted series is bounded by

$$
 \frac{2^5}{5!}\left(\frac25\right)^8\frac{\rho^{10}}{1-2\rho/5}<\frac1{50000}.
$$

Treat $e$ as an independent variable on this interval. Write $N=12!$ and

$$
 D=N(1+A),\qquad M=\frac{(t-1)D+2N}{t^2},\qquad V=\frac{2M-dD}{t}.
$$

Both divisions cancel exactly as polynomials in $t,d,e$. For the true remainder, $D>0$ and $R(t)=t^2 M/D$. Hence (6) follows by checking

$$
 500 D V-1000K M^2-D^2 G(t)>0
$$

on the two $d$ ranges with the respective parameters, splitting the $t$ interval at zero.

**Pairing.** Put $p(t)=500d t^3+(G(t)-5)t^4$. It remains to prove $p(u)+p(v)+400(u+v)^2\ge0$. It suffices to do so at the two endpoints in $d$ for each choice, by affinity. For $uv\ge0$ the checker proves $400+p(t)/t^2>0$ on both halves of the interval, after cancellation. For $uv<0$ take the larger absolute value first, and write $u=\sigma m$, $v=-\sigma m(1-b)$ with $m=\rho a$, $\sigma=\pm1$ and $a,b\in[0,1]$. After dividing by $m^2$ the test is nonnegativity of

$$
 \begin{aligned}
 &400b^2+500d\sigma m\big(1-(1-b)^3\big)\\
 &\quad +m^2\big(G(\sigma m)-5+(1-b)^4(G(-\sigma m(1-b))-5)\big).
 \end{aligned}
$$

Cover the square by $(a,b)=(s,st)$ and $(st,s)$ for $s,t\in[0,1]$. In each substitution cancel the exact factor $s^2$, then split each of the two new intervals at $1/2$. This gives the claimed sign including the limiting cases by continuity.

**How signs are certified.** For a polynomial of degree $k$ in one coordinate on $[l/B,r/B]$ substitute $(l+ry)/(B(1+y))$ and multiply by $[B(1+y)]^k$. Repeat in each coordinate. The checker verifies strict positivity of all coefficients using integer arithmetic after clearing constant denominators. This suffices on the entire closed box, since the finite nonnegative $y$ cover the half-open interval and the leading coefficient in each transformed coordinate covers the other endpoint. No sampling of the real exponents is used.

## 5. Elimination of bounded complete oscillations

For $L>10$ take $v=z$ on $[-L,L]$, extend it by linear ramps to zero at $-L-1,L+1$, and use zero beyond. This is a compactly supported $H^1$ function with $|v|\le\rho$. Put

$$
 D_L=\sup_{\left||t|-L\right|\le8}|z(t)|,\qquad e_L=\mathcal B_H v-R(v).
$$

Shifting the equation forward by $H$ shows that $e_L$ vanishes except on $[-L-1-H,-L]\cup[L-H,L+1]$ up to endpoints. On these strips $|e_L|,|v|,|v'|=O(D_L)$ almost everywhere, by the ramps, $H\le P<2.4$, the equation and local Lipschitz continuity of $g$ with $g(0)=0$. The constants are independent of $L$. In particular replacing $\mathcal B_H v$ by $R(v)$ in its squared norm and in its inner products against $v,v'$ costs $O(D_L^2)$.

Integrate (3) against the squared modulus of the unitary Fourier transform of $v$. The last term has the indicated sign since $\operatorname{Re}(B\overline{iw})=w\operatorname{Im}B$. Using a primitive gives $\int v'R(v)=0$. Consequently

$$
 \begin{aligned}
 0&\le\|\mathcal B_H v\|_2^2-(1+d)\int v\,\mathcal B_H v
                      +j\int v'\mathcal B_H v,\\
 \int\left(vR(v)-\frac{R(v)^2}{1+d}\right)&\le C D_L^2 .
 \end{aligned}
$$

Apply (5) at $v(t),Sv(t)$, integrate, divide by two, and use (4). Since $K\ge1/(1+d)+c^2/5$, we get

$$
 \begin{aligned}
 \frac1{200}\int v^4
 &\le \int(vR(v)-KR(v)^2)+\frac15\|v+Sv\|_2^2\\
 &\le \int\left(vR(v)-\frac{R(v)^2}{1+d}\right)+O(D_L^2)
 \le C' D_L^2 .
 \end{aligned}
$$

First $D_L$ is bounded, so $z\in L^4(\mathbb R)$. Because its derivative is bounded, $z$ tends to zero at both ends of the line. Otherwise there would be disjoint intervals of a fixed positive length on which $|z|$ is bounded below. Thus $D_L\to0$, and applying the estimate again forces $z\equiv0$. Section 1 finishes the assertion for the closed delay interval.

## 6. Every larger delay

We include the expanding cone argument of candidate 5876 for arbitrary fixed exponent in our range. Fix $d$ and $H>P$, and set $X=C([-H,0],\mathbb R)$, $U=\{v:\min v>-1/d\}$. The one-step map

$$
 (Tv)(s)=e^{-d(s+H)}v(0)+\int_{-H}^s e^{d(r-s)}g(v(r))\,dr
$$

maps $U$ into itself, is continuously Fréchet differentiable, and has compact derivative at zero $A=DT(0)$ by the uniform $C^1$ bound on the image of the unit ball.

There is an expanding eigenvalue. Write $b(c)=\sqrt{e^{-2Hc}-(c+d)^2}$ for $c\ge0$ up to the unique zero of its radicand. The continuous function $Hb(c)+\arctan(b(c)/(c+d))$ starts above $\pi$ and ends at zero. At an interior point it equals $\pi$, so $\lambda=c+i b(c)$ satisfies $\lambda+d=-e^{-H\lambda}$. Substitution gives the eigenvalue $e^{H\lambda}$ of $A$ on the complex mode $e^{\lambda s}$, of modulus greater than one.

Split $X=E\oplus Y$ by the compact-operator spectral projections onto eigenvalues of modulus greater than one and the remainder. Take conjugate pairs together, with any unit-modulus modes in $Y$. Choose $1<\beta<\alpha$ below the smallest expanding modulus. On $E,Y$ respectively take equivalent norms

$$
 \|u\|_E=\sup_{k\ge0}\alpha^k\|(A|_E)^{-k}u\|_\infty,\qquad
 \|v\|_Y=\sup_{k\ge0}\beta^{-k}\|A^kv\|_\infty .
$$

The spectral radius formula proves equivalence. In the maximum of these norms take a small closed ball $B_0\subset U$ about zero with $\operatorname{Lip}(T-A)<\varepsilon<(\alpha-\beta)/2$. For a nonzero difference $u+v$ of points of this ball with $\|u\|_E\ge\|v\|_Y$, the image difference has $E$ part of size at least $(\alpha-\varepsilon)\|u\|_E$ and $Y$ part at most $(\beta+\varepsilon)\|u\|_E$. The cone is preserved with uniform expansion. Hence $K_0=\bigcap_{k\ge0}T^{-k}B_0$ has no two distinct points whose difference lies in this cone.

For every $v\in U$, $DT(v)$ has dense range. The continuous function $g'(v)$ is nowhere zero. Every $w\in C^1$ satisfying $w'(0)+d w(0)=g'(v(0))w(-H)$ is an output from the input $(w'+d w)/g'(v)$. Such $w$ are dense by polynomial approximation followed by adjusting the derivative at zero with a multiple of $s(1+s/H)^N$. Its derivative at zero is one, its endpoint values are zero, and its supremum tends to zero. Finite products of these derivatives still have dense range.

Each relatively closed $T^{-k}K_0$ has empty interior in $U$. Otherwise some direction at an interior point would map by $D(T^k)$ into the strict open cone, giving actual secants of $K_0$ inside the forbidden cone by differentiability. Every history converging to the equilibrium eventually stays in $B_0$, so it belongs to $\bigcup_k T^{-k}K_0$. Baire's theorem gives the dense countable intersection claimed in Section 1, since $U$ itself is open and dense in the nonnegative history space in these coordinates.

## 7. Reproduction and credits

Save the source below as `all_powers.py` and run `python3 -I all_powers.py` with assertions enabled. It requires only the Python standard library. The source checks the finite inequalities in Sections 2–4. The analytical implications require mathematical review. For a separate local audit, alternative cosine brackets confirmed all 65 endpoints, direct rational polynomial substitution checked all 76 boxes, and integer powers with a Taylor remainder at $d=0$ confirmed the 339,637 distinct gain bounds used in (2).

The question is motivated by [Liz and Röst, Example 2 and Conjecture 1(a)](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf). This extends the $n=20$ argument of [candidate 5876](https://github.com/0thomas/left-to-solve-biology/commit/faee6a15d5a7c946b27ab39f4b0d28222e123b18), building on the frequency multiplier in [jaykobdetar, PR 93](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/93) and the shift and cutoff in [woud420, candidate 3410](https://github.com/woud420/left-to-solve-biology/commit/6dbb27044d035163a9da36bed4e17f6e27e7984e). The numerical check by jswiergo in desk note 5970 concerns the original $n=20$ problem. All claims here concern the specified scalar equation with numerator 2. This supplement neither replaces the original submission files nor resolves the general conjecture for all decreasing feedback functions.

## Exact checker

```python
"""Supplement to Left to Solve biology candidate 5876 by 0thomas, created with OpenAI Codex.
Exact bounds for x'=-x+2/(1+x(t-h)^n), all real exponents n>=5."""

from fractions import Fraction as Q
from math import comb, factorial, isqrt, lcm
from collections import defaultdict

if not __debug__:
    raise RuntimeError("Proof uses assertions")


def ceil(a, b):
    return -((-a) // b)


def arctan(x):
    assert 0 <= x < 1
    low = sum((-1) ** k * x ** (2 * k + 1) / (2 * k + 1) for k in range(8))
    return low, low + x**17 / 17


pi1, pi2 = Q(314159, 100000), Q(314160, 100000)
p = arctan(Q(1, 5))
q = arctan(Q(1, 239))
assert pi1 < 16 * p[0] - 4 * q[1] < 16 * p[1] - 4 * q[0] < pi2
den = 160
units = 10**9
grid = 192
rounds = 24


def bounds(i):
    d = Q(i, den)
    L = 10**12
    u = isqrt((1 - d * d) * L * L // 1)
    a, b = Q(u, L), Q(u + 1, L)
    assert a * a <= 1 - d * d < b * b
    lo = (pi1 / 2 + arctan(d / b)[0]) / b
    hi = (pi2 / 2 + arctan(d / a)[1]) / a
    return lo, hi


def multiplier(i):
    l, r = Q(i - 1, den), Q(i, den)
    lo, hi = bounds(i - 1)[0], bounds(i)[1]
    # P increases. j decreases because (1-d^2)P'=1+dP and P<2+d.
    assert 1 < lo < hi < 2 + l
    j1, j2 = (1 + r) / (hi + r), (1 + l) / (lo + l)
    assert 0 < j1 < j2 < 1 and lo > j2 / (1 - r)
    W = Q(13, 10) - Q(3, 10) * l
    assert (1 - j2 * j2) * (W * W + l * l) > 1
    # Low-frequency phase at W, after removing pi/2.
    x = l / W
    y = W * j1 / (1 - l)
    z = (y - 1) / (y + 1)
    assert -1 < z < 1
    phi = W * hi - (x - x**3 / 3) - (pi1 / 4 + (z if z < 0 else z - z**3 / 3))
    assert phi < pi1 / 2
    # A_m increases for m>=2. Bound the first and later ratios of |F'' terms|.
    g1 = (1 - r - j2 * r) * lo
    g2 = (1 - l - j1 * l) * hi
    f1 = l * (1 - l) * lo**2
    f2 = r * (1 - r) * hi**2
    assert 0 < g1 <= g2 and 0 <= f1 <= f2
    a2 = j1 - g2 / 5 - f2 / 30
    a3 = j2 - g1 / 7 - f1 / 56
    U = (W * hi) ** 2
    assert a2 > 0 and U * a3 < 10 * a2 and U * j2 < 28 * a2
    return hi


def gain(b, i, positive):
    # b/units is the current bound for the opposite sign, d=i/den.
    # Two log bounds, followed by a rational upper bound on tanh.
    q = units * den
    r = b * i
    assert 0 <= r < q
    if positive:
        num = 60 * q**4 - 30 * r * q**3 - 10 * r**2 * q**2 - 5 * r**3 * q - 3 * r**4
        bot = 60 * (q - r) * q**3
    else:
        num = 60 * q**4 - 30 * r * q**3 + 20 * r**2 * q**2 - 15 * r**3 * q + 12 * r**4
        bot = 60 * q**4
    t = ceil(b * num, bot)
    y = t * t
    m = units * units
    value = ceil(
        t * (y * y + 105 * y * m + 945 * m * m), 15 * y * y + 420 * y * m + 945 * m * m
    )
    return min(units, value)


def up(x):
    return ceil(x.numerator * units, x.denominator)


def trap(i, P):
    d0, d1 = Q(i - 1, den), Q(i, den)
    step = Q(up(P), units * grid)
    decay = up(1 - d0 * step + (d0 * step) ** 2 / 2)
    dt = up(step)
    # Backward envelope at the left endpoint of each time cell.
    ramps = []
    for j in range(grid, 0, -1):
        t = step * j
        u = d1 * t
        assert 0 < u < 1
        ramps.append(
            up(t * (1 + u / 2 + u**2 / 6 + u**3 / 24 + u**4 / (120 * (1 - u / 6))))
        )

    def one_side(b, positive):
        k = i if positive else i - 1
        f = gain(b, k, positive)
        peak = h = 0
        for c in ramps:
            arg = min(b, ceil(c * f, units))
            h = ceil(decay * h + dt * gain(arg, k, positive), units)
            peak = max(peak, h)
        return peak

    plus = minus = up(P)
    for _ in range(rounds):
        assert i * max(plus, minus) < den * units
        plus, minus = one_side(minus, True), one_side(plus, False)
    return plus, minus


class Poly(dict):
    # integer coefficients in z,d,e
    def __init__(self, a=0):
        if type(a) in (int, Q):
            a = {(0, 0, 0): a}
        super().__init__((k, c) for k, c in a.items() if c)

    def __add__(self, other):
        out = self.copy()
        for k, c in Poly(other).items():
            out[k] = out.get(k, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = defaultdict(int)
        other = Poly(other)
        for (i, j, k), c in self.items():
            for (p, q, r), b in other.items():
                out[i + p, j + q, k + r] += c * b
        return Poly(out)

    __rmul__ = __mul__

    def cancel(self, r):
        assert min(i for i, j, k in self) >= r
        return Poly({(i - r, j, k): c for (i, j, k), c in self.items()})


def transform(poly, axis, l, r, denom):
    # Clear [denom*(1+t)]^n after mapping y to (l+rt)/(denom*(1+t)).
    n = max(m[axis] for m in poly)
    table = []
    for i in range(n + 1):
        a = [0] * (n + 1)
        for j in range(i + 1):
            c = comb(i, j) * l ** (i - j) * r**j * denom ** (n - i)
            for k in range(n - i + 1):
                a[j + k] += c * comb(n - i, k)
        table.append(a)
    out = defaultdict(int)
    for m, c in poly.items():
        for k, t in enumerate(table[m[axis]]):
            out[m[:axis] + (k,) + m[axis + 1 :]] += c * t
    return out


z, d, e = [Poly({m: 1}) for m in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]


def clear(p):
    scale = lcm(*(c.denominator for c in p.values()))
    return Poly({m: int(c * scale) for m, c in p.items()})


def positive(p, boxes):
    for box in boxes:
        a = clear(p)
        for k, r in enumerate(box):
            a = transform(a, k, *r)
        assert min(a.values()) > 0


def evaluate(g, x):
    val = Poly()
    for c in reversed(g):
        val = val * x + c
    return val


def nonlinear():
    radius = Q(18, 25)
    assert Q(2**5, factorial(5)) * Q(2, 5) ** 8 * radius**10 / (
        1 - 2 * radius / 5
    ) < Q(1, 50000)
    N = factorial(12)
    D = 2 * N + N * z * z * z * e
    term = Poly(1)
    for i in range(1, 13):
        term = term * z * (2 - (i - 1) * d)
        D += term * (N // factorial(i))
    M = ((z - 1) * D + 2 * N).cancel(2)
    V = (2 * M - d * D).cancel(1)
    for low, high, K, g in (
        (0, 5, Q(13, 4), [120, -130, -160]),
        (5, 8, Q(18, 5), [123, -590, -180, 500]),
    ):
        l, r = Q(low, 20), Q(high, 20)
        assert 1 / (1 + l) + Q(1, 5) * (pi2 / (1 - r * r)) ** 2 < K
        test = 500 * D * V - 1000 * K * M * M - D * D * evaluate(g, z)
        positive(
            test, [((j, j + 18, 25), (low, high, 20), (-1, 1, 50000)) for j in [-18, 0]]
        )

        # Constant deficit 5/1000 leaves a strict fourth-power margin.
        def H(x):
            return evaluate(g, x) - 5

        for delta in [l, r]:
            positive(
                400 + 500 * delta * z + z * z * H(z), [((-18, 0, 25),), ((0, 18, 25),)]
            )
            for sign in [-1, 1]:
                for a, b in [(z, z * d), (z * d, z)]:
                    m = radius * a
                    u = 1 - b
                    p = (
                        400 * b * b
                        + 500 * delta * sign * m * (1 - u * u * u)
                        + m * m * (H(sign * m) + u * u * u * u * H(-sign * m * u))
                    )
                    p = p.cancel(2)
                    positive(
                        p,
                        [
                            ((i, i + 1, 2), (j, j + 1, 2))
                            for i in [0, 1]
                            for j in [0, 1]
                        ],
                    )
        print("Paired inequality verified on", l, "<= d <=", r)


def main():
    vals = [trap(i, multiplier(i)) for i in range(1, 2 * den // 5 + 1)]
    print("Spectral inequalities verified on", len(vals), "parameter intervals")
    bounds = tuple(map(max, zip(*vals)))
    print("Upper excursion bounds in billionths (positive, negative)", bounds)
    assert bounds == (703162666, 612690445)
    assert max(bounds) * 25 < 18 * units
    nonlinear()
    print("All checks passed for the real exponent range n >= 5")


if __name__ == "__main__":
    main()
```
