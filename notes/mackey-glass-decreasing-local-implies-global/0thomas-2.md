# The critical delay for decreasing Mackey–Glass feedback with numerator two

**0thomas with OpenAI Codex · 13 December 2026.** A proposed computer-assisted proof extending [candidate 5876](https://github.com/0thomas/left-to-solve-biology/tree/faee6a15d5a7c946b27ab39f4b0d28222e123b18/evidence/mackey-glass-decreasing-local-implies-global/0thomas-1). This supplemental result is offered for mathematical review.

## 1. Statement

Consider continuous nonnegative histories for the scalar equation

$$
 x'(t)=-x(t)+\frac{2}{1+x(t-h)^n},\qquad h\ge0.
$$

For **each real $n\ge3$** let $a=n/2$. Every solution tends to $1$ if and only if

$$
 0\le h\le h_*=\frac{\arccos(-1/a)}{\sqrt{a^2-1}} .
$$

Attraction is uniform over this closed delay interval and any bounded family of histories for the fixed exponent. The equilibrium is also Lyapunov stable, including at the first imaginary-root crossing. For each fixed larger delay, a dense countable intersection of open subsets of the nonnegative history space consists of histories that do not converge to the equilibrium.

For **$0<n\le2$** the equilibrium attracts every solution at every finite delay. This covers all positive integer exponents. The argument here leaves $2<n<3$ untreated.

**Idea.** Use a shift depending on the actual delay. Shift the nonlinear feedback value itself. In the frequency estimate its squared modulus then has a coefficient independent of the delay phase. In the nonlinear estimate its inverse function satisfies an elementary first-order equation. These two facts remove the need for iterative excursion bounds. The calculation uses one frequency inequality over 120 parameter intervals and a few rational endpoint tests.

## 2. Bounded complete solutions

Write $f_n(x)=2/(1+x^n)$. Variation of constants and the method of steps give global solutions with $0\le x(t)\le 2+x(0)e^{-t}$, strictly positive for strictly positive histories. Zero delay follows directly by scalar ODE comparison. For $n<1$ the vector field at zero points strictly right and is strictly decreasing, so uniqueness is unaffected by the unbounded derivative there.

For any compact delay interval it suffices to show that **every bounded complete nonnegative solution is constant**. A failure of uniform attraction gives bounded histories, a converging subsequence of delays and times tending to infinity with $|x(t)-1|$ bounded below by a positive constant. Translating by those times, we obtain uniformly bounded and equicontinuous functions on each compact interval for sufficiently late times. Diagonal extraction gives local uniform convergence. The integral equation passes to the limit even with varying shifts, giving a bounded complete solution with $x(0)\ne1$. Uniform attraction of individual values gives uniform attraction in the segment supremum norm since the delays are bounded. Lyapunov stability follows by combining this result on a fixed bounded neighborhood with finite-time continuous dependence. For the latter, until the solution exits $[1/2,3/2]$, Grönwall bounds the running distance to $1$ by the initial distance times $\exp((1+\operatorname{Lip}(f_n))t)$ using the Lipschitz constant there.

For a bounded complete solution let $m=\inf x$ and $M=\sup x$. Integrating from $-\infty$ gives $m\ge f_n(M)$ and $M\le f_n(m)$, whence $m\le1\le M$. If $0<n\le2$, it follows that $m\ge f_2(M)$ and $M\le f_2(m)$, so $m\ge f_2(f_2(m))$. But

$$
 f_2(f_2(m))-m=\frac{(1-m)^3(m^2+m+2)}{(1+m^2)^2+4}.
$$

Thus $m=1=M$, proving the small-exponent assertion.

For the rest assume $n\ge3$ and put

$$
 d=1/a,\quad q=\sqrt{1-d^2},\quad
 \phi=\arccos(-d),\quad\psi=\pi-\phi,\quad P=\phi/q,\quad H=ah .
$$

Here $0<d\le2/3$ and $h\le h_*$ is equivalent to $H\le P$. Scale time and state by $z(s)=a(x(s/a)-1)$, and define

$$
 T(u)=\frac{(1+du)^{2/d}-1}{(1+du)^{2/d}+1}
     =\tanh\!\left(\frac{\log(1+du)}d\right),\qquad R(u)=u-T(u).
$$

Use the continuous extension $T(-1/d)=-1$. We have

$$
 z'(s)+d z(s)=-T(z(s-H)),\quad uT(u)\ge0,\quad |T|\le1,\quad T'(0)=1.
$$

For $H\le P$ and a bounded complete trajectory, any $z(t)\ne0$ has a last zero $s<t$. A constant strict sign throughout its past would contradict
$z(t)=-\int_{-\infty}^t e^{-d(t-r)}T(z(r-H))\,dr$.
Over the first delay after $s$, use $|T|\le1$. From $s+H$ until the next zero the forcing opposes the sign. Thus

$$
 |z(t)|\le \frac{1-e^{-dP}}d\le\frac{P}{1+dP/2}<\frac85 . \tag{1}
$$

The middle inequality follows from $(1+u/2)e^{-u}\ge1-u/2$ for $u\ge0$, by differentiation. The last bound and $P<4$ are verified over the parameter intervals below. Keeping $H$ in the first estimate also settles $H=0$.

## 3. An inequality in the feedback value

For $-1/d\le u$, $|u|\le8/5$, set $t=T(u)$. We claim

$$
 uR(u)-\frac32 R(u)^2\ \ge\ \frac d2 t^3+\frac3{10}t^4 . \tag{2}
$$

Twice the left side minus twice the right side is exactly $t^2(1-dt-3t^2/5)-(u-2t)^2$. It suffices to show

$$
 2-r\ \le\ \frac{u}{t}\ \le\ 2+r,\qquad
 r=\sqrt{1-dt-3t^2/5} .
$$

At $t=0$ use the limiting ratio one. The endpoint $u=-1/d$ follows by continuity.

**Bounds on the range.** For $u\ge0$, $T(u)$ is increasing and concave in $u$ and decreases in $d$, since $\log(1+du)/d=\int_0^u (1+dv)^{-1}\,dv$. The following strict upper bounds for $t$ use $u=8/5$ and the left endpoint in $d$, including the continuous parameter limit at 0.

$$
 \begin{array}{c|c|c|c|c}
 d &[0,1/3]&[1/3,1/2]&[1/2,3/5]&[3/5,2/3]\\ \hline
 t\text{ upper bound}&0.93&0.86&0.83&0.81
 \end{array}
$$

Each comparison with $b$ amounts to bounding $(1+8d/5)^{2/d}$ by $(1+b)/(1-b)$, using integer powers at rational positive $d$. At $d=0$ bound $e^{16/5}$ by its series through degree 16 plus the degree-17 term divided by $1-(16/5)/18$. Substituting these bounds and the right endpoints for $d$ gives $r>1/4$ and $d+3t/5<7/6$. For $-1\le t\le0$, clearly $r>1/4$ and $|d+3t/5|\le2/3$.

The ratio $u/T(u)$ on $u>0$ increases with $u$ by concavity and with $d$ by monotonicity. At $u=8/5,d=2/3$ it is below $9/4$ by direct cubing. For $u<0$ we have $|T(u)|\ge\tanh |u|$, giving the same upper bound by the limiting positive-side case $d=0$. This proves $u/t\le2+r$.

**Comparison for the lower bound.** The inverse $U(t)=((1+t)/(1-t))^{d/2}/d-1/d$ solves

$$
 (1-t^2)U'=1+dU,\qquad U(0)=0.
$$

Put $F(t)=t(2-r)$ and $w=(1-r)/t=(d+3t/5)/(1+r)$, extended at zero. The bounds just proved give $|w|<14/15$ and $w^2<9/10$.

Differentiating $F$ before substituting $r=1-wt$ and $d=2w-t(w^2+3/5)$ gives

$$
 \begin{aligned}
 \frac{2r}{t^2}\left(1+dF-(1-t^2)F'\right)
 &= (2w^4-9w^2/5+3/5)t^2\\
 &\quad + (2w-4w^3)t+w^2+1/5 .
 \end{aligned}
$$

This quadratic in $t$ is positive for every such $w$. Indeed its constant coefficient is positive, and 25 times the product of its outer coefficients minus 25 times the square of half the middle coefficient equals, with $y=w^2$,

$$
 \frac{21}{10}+\left(\frac9{10}-y\right)
 \left(50\left(y-\frac15\right)^2-1\right)\ \ge\ \frac65 .
$$

Consequently $(1-t^2)(U-F)'-d(U-F)\ge0$. Multiplying by the positive integrating factor after division by $1-t^2$ shows that $U-F$ is nonnegative to the right of zero and nonpositive to its left. This proves $u/t\ge2-r$ and (2).

## 4. The frequency inequality

Define the forward-shift operator, its symbol on modes $e^{i\omega t}$ and a second shift length by

$$
 \mathcal B_H v(t)=v(t)+d\,v(t+H)+v'(t+H),\qquad
 B=1+(d+i\omega)e^{i\omega H},\qquad \theta=H+\psi/q .
$$

For all $0\le H\le P$ and real $\omega$ we claim

$$
 Q=\frac32|B|^2-\operatorname{Re}B+
 \frac{\omega}{P+d}\operatorname{Im}B
 -d^2\big(1+\cos(\omega\theta)\big)|1-B|^2\ \ge0 . \tag{3}
$$

The shift is a half-period at the critical delay. The factor $|1-B|^2=d^2+\omega^2$ is independent of the delay phase. The choice of derivative coefficient makes the critical zero stationary.

By evenness write $\omega=qs$ with $s\ge0$. Set

$$
 \begin{aligned}
 p&=q/(P+d),\quad b=2q-dp,\quad M=d^2+q^2s^2,\quad \alpha=d^2,\\
 C&=\tfrac12+(\tfrac32-\alpha)M,\qquad
 U=2d+pqs^2,\quad V=bs,\\
 Z&=U+iV-\alpha M e^{i\psi s}.
 \end{aligned}
$$

Expansion gives $Q=C+\operatorname{Re}(Ze^{i\omega H})$. We split the parameter range into the 120 closed intervals $[l,r]=[i/180,(i+1)/180]$, $i=0,\ldots,119$. On each, set $W=1+4/(25(1+5l))$.

**Low frequencies, $0\le s\le W$.** The checker verifies $\phi W<\pi$ and $b>\alpha M(W)\psi$. Hence $\operatorname{Im} Z\ge bs-\alpha M\psi s>0$ for $s>0$. It also verifies

$$
 Y=U\sin(\phi s)+V\cos(\phi s)-\alpha M\sin(\pi s)>0
 \qquad(0<s\le W).
$$

Since $Y=\operatorname{Im}(Ze^{i\phi s})$, the sum of the initial argument of $Z$ in $(0,\pi)$ and $\phi s$ lies in $(0,\pi)$. It cannot have passed $2\pi$. Thus $Q$ decreases as $H$ rises to $P$. The minimum, with the same conclusion at $s=0$, is

$$
 J(s)=C+U\cos(\phi s)-V\sin(\phi s)-\alpha M\cos(\pi s).
$$

On $0\le s\le1/4$ use the bounds checked on each parameter cell,

$$
 \frac{Y}{s}\ge b(1-\phi^2/32)-\alpha M(1/4)\pi>0\quad(s>0),
 \qquad J(s)\ge \tfrac12-b\phi/16>0 .
$$

Indeed $U\ge0$, $\phi/4<\pi/2$, and $3/2-2\alpha>0$. On $[1/4,3/4]$ directly verify $Y,J>0$ by interval subdivision. On $[3/4,W]$ verify $Y>0$ and

$$
 \begin{aligned}
 J''(s)&=(3-2\alpha)q^2
  +(2pq-\phi^2 U-2\phi b)\cos(\phi s)\\
 &\quad +(\phi^2 V-4\phi pqs)\sin(\phi s)\\
 &\quad -\alpha\big((2q^2-\pi^2 M)\cos(\pi s)-4\pi q^2s\sin(\pi s)\big)>0 .
 \end{aligned}
$$

At $H=P,\ \omega=q$, we have $B=0$, $\partial_\omega B=-q-i(d+P)$, and $\omega\theta=\pi$. Thus $J(1)=J'(1)=0$ by (3), proving nonnegativity on the rest of the low range by convexity.

**Higher frequencies, $s\ge W$.** It suffices that $C>|Z|$. For $s\ge8$, write $r_0=\sqrt{M}\ge8q$. Since $U+iV=(2-ips)(d+iqs)$,

$$
 |Z|\le 2r_0+(p/q+\alpha)r_0^2<C
$$

using $(3/2-2\alpha-p/q)8q>2$. On $[W,8]$ the checker verifies

$$
 \frac{C^2-|Z|^2}{M}
 =(M-1)\left(\frac94-3\alpha-\frac1{4M}\right)-p^2s^2+2\alpha E>0,
$$

where $E=\operatorname{Re}((U+iV)e^{-i\psi s})-2$. To reduce cancellation write $x=s-1$ and use $(d+iqs)e^{-i\psi}=1+q^2x+idqx$. This gives exactly

$$
 E=(2q^2+psdq)x\cos(\psi x)+2(\cos(\psi x)-1)
   +(2dqx-ps(1+q^2x))\sin(\psi x).
$$

These inequalities prove (3) for all frequencies and delays claimed.

## 5. Integrating the two inequalities

Let $z$ be a bounded complete solution, $H\le P$. For $L>12$ use $v=z$ on $[-L,L]$, join linearly to zero at $-L-1,L+1$ and use zero beyond. This gives a compactly supported $H^1$ function satisfying (1). Put

$$
 D_L=\sup_{\left||t|-L\right|\le10}|z(t)|,\quad e=\mathcal B_H v-R(v),
 \quad f=T(v),\quad (Sg)(t)=g(t-\theta).
$$

By the equation, $e$ is supported on $[-L-1-H,-L]\cup[L-H,L+1]$ up to endpoints. On these strips $|e|,|v|,|v'|=O(D_L)$ almost everywhere, using the ramps, the differential equation, $H\le P<4$ and Lipschitz continuity of $T$ on the relevant compact state interval. We have $\mathcal B_H v=R(v)+e$ and $v-\mathcal B_H v=f-e$.

Use Plancherel with unitary normalization on (3) times $|\widehat v|^2$. The mixed derivative term has the indicated sign since $\operatorname{Re}(B\overline{i\omega})=\omega\operatorname{Im}B$. Using $2(1+\cos(\omega\theta))=|1+e^{-i\omega\theta}|^2$ gives

$$
 \begin{aligned}
 0\le{}&\tfrac32\|\mathcal B_H v\|_2^2-\int v\mathcal B_H v
       +\frac1{P+d}\int v'\mathcal B_H v\\
       &-\tfrac{d^2}{2}\|(I+S)(v-\mathcal B_H v)\|_2^2 .
 \end{aligned}
$$

The integral of $v'R(v)$ is zero by a primitive. All terms with $e$ cost $O(D_L^2)$ even in the shifted norm. In fact $f(t\pm\theta)$ is $O(D_L)$ on the error strips by $\theta\le\pi/q<5$, $H<4$ and $T(0)=0$. Write $A=\int f^4$ and $N=\|f+Sf\|_2$. Applying (2) we obtain

$$
 \frac d2\int f^3+\frac3{10}A+\frac{d^2}{2}N^2\le C D_L^2 .
$$

By translating one copy of the cubic integral and using Cauchy–Schwarz,

$$
 2\left|\int f^3\right|
 =\left|\int(f+Sf)(f^2-f\,Sf+(Sf)^2)\right|\le 3N\sqrt A.
$$

Completing a square yields

$$
 \frac3{160} A+\frac12\left(dN-\frac34\sqrt A\right)^2
 \le C D_L^2 . \tag{4}
$$

First $D_L$ is bounded, so $T(z)\in L^4(\mathbb R)$ and hence $z\in L^4$ by $|z|\le(9/4)|T(z)|$. Its bounded derivative forces $z$ to tend to zero at both ends of the line. Otherwise there would be disjoint intervals of a fixed positive length on which $|z|$ is bounded below. Thus $D_L\to0$, and applying (4) again forces $z\equiv0$. Section 2 proves the assertions through equality.


## 6. Every larger delay

We include the expanding cone argument of candidate 5876 for arbitrary fixed exponent in our range. Fix $d$ and $H>P$, and set $X=C([-H,0],\mathbb R)$, $U=\{v:\min v>-1/d\}$. Here $g=-T$. The one-step map

$$
 (\mathcal{P}v)(s)=e^{-d(s+H)}v(0)+\int_{-H}^s e^{d(r-s)}g(v(r))\,dr
$$

maps $U$ into itself, is continuously Fréchet differentiable, and has compact derivative at zero $A=D\mathcal{P}(0)$ by the uniform $C^1$ bound on the image of the unit ball.

There is an expanding eigenvalue. Write $b(c)=\sqrt{e^{-2Hc}-(c+d)^2}$ for $c\ge0$ up to the unique zero of its radicand. The continuous function $Hb(c)+\arctan(b(c)/(c+d))$ starts above $\pi$ and ends at zero. At an interior point it equals $\pi$, so $\lambda=c+i b(c)$ satisfies $\lambda+d=-e^{-H\lambda}$. Substitution gives the eigenvalue $e^{H\lambda}$ of $A$ on the complex mode $e^{\lambda s}$, of modulus greater than one.

Split $X=E\oplus Y$ by the compact-operator spectral projections onto eigenvalues of modulus greater than one and the remainder. Take conjugate pairs together, with any unit-modulus modes in $Y$. Choose $1<\beta<\alpha$ below the smallest expanding modulus. On $E,Y$ respectively take equivalent norms

$$
 \|u\|_E=\sup_{k\ge0}\alpha^k\|(A|_E)^{-k}u\|_\infty,\qquad
 \|v\|_Y=\sup_{k\ge0}\beta^{-k}\|A^kv\|_\infty .
$$

The spectral radius formula proves equivalence. In the maximum of these norms take a small closed ball $B_0\subset U$ about zero with $\operatorname{Lip}(\mathcal{P}-A)<\varepsilon<(\alpha-\beta)/2$. For a nonzero difference $u+v$ of points of this ball with $\|u\|_E\ge\|v\|_Y$, the image difference has $E$ part of size at least $(\alpha-\varepsilon)\|u\|_E$ and $Y$ part at most $(\beta+\varepsilon)\|u\|_E$. The cone is preserved with uniform expansion. Hence $K_0=\bigcap_{k\ge0}\mathcal{P}^{-k}B_0$ has no two distinct points whose difference lies in this cone.

For every $v\in U$, $D\mathcal{P}(v)$ has dense range. The continuous function $g'(v)$ is nowhere zero. Every $w\in C^1$ satisfying $w'(0)+d w(0)=g'(v(0))w(-H)$ is an output from the input $(w'+d w)/g'(v)$. Such $w$ are dense by polynomial approximation followed by adjusting the derivative at zero with a multiple of $s(1+s/H)^N$. Its derivative at zero is one, its endpoint values are zero, and its supremum tends to zero. Finite products of these derivatives still have dense range.

Each relatively closed $\mathcal{P}^{-k}K_0$ has empty interior in $U$. Otherwise some direction at an interior point would map by $D(\mathcal{P}^k)$ into the strict open cone, giving actual secants of $K_0$ inside the forbidden cone by differentiability. Every history converging to the equilibrium eventually stays in $B_0$, so it belongs to $\bigcup_k \mathcal{P}^{-k}K_0$. Baire's theorem gives the dense countable intersection claimed in Section 1, since $U$ itself is open and dense in the nonnegative history space in these coordinates.

## 7. Exact checks and reproduction

Save the first code block below as `n3.py`. Run `python3 -I n3.py` with assertions enabled. The proof checker uses only the Python standard library. The analytical arguments above require independent mathematical review.

* **Intervals.** Endpoints are integers in units of $10^{-12}$. Products and quotients round outwards using integer floor and ceiling. All divisors of intervals are positive. Square roots use integer square roots and a one-unit enlargement on the upper side. Rational cut points use exact fractions.
* **Angles.** Use Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ and $\phi=\pi/2+2\arctan(d/(1+q))$. The arctangent is increasing. At a nonnegative argument below $1/2$, its alternating sums with 16 and 17 terms are lower and upper bounds.
* **Sine and cosine.** Take the downward-rounded midpoint of an interval, subtract an integer multiple of $\pi/2$ and check the reduced argument lies in $[-1,1]$. Evaluate the sine through degree 17 and the cosine through degree 16 by interval Horner arithmetic. The first omitted terms have absolute value at most $1/18!<10^{-12}$. Add one unit and the larger half-width on both sides by the Lipschitz bound, and rotate the resulting pair by the exact quadrant.
* **Coverage.** For each of the 120 parameter intervals, verify the scalar inequalities of Sections 2 and 4. Bisect each of the three bounded frequency ranges only where a sign is undecided. Both closed halves must pass and exceeding the depth limit aborts. The numbers of final frequency intervals were 619 on $[1/4,3/4]$, 439 on $[3/4,W]$, and 1,391 on $[W,8]$. The complementary frequency ranges are covered analytically.
* **Cross-check.** A separate implementation used Arb balls on 96 parameter slabs and 9,406 frequency boxes. It evaluated the original harmonic amplitude directly, differentiated a truncated series of balls at the critical frequencies and used the sinc function near zero. Symbolic expansion independently checked the derivative and discriminant in Section 3. This audit is supplementary.

The question comes from [Liz and Röst, Example 2 and Conjecture 1(a)](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf). The method builds on the frequency multiplier of [jaykobdetar, PR 93](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/93), the shift and cutoff of [woud420, candidate 3410](https://github.com/woud420/left-to-solve-biology/commit/6dbb27044d035163a9da36bed4e17f6e27e7984e), our [candidate 5876](https://github.com/0thomas/left-to-solve-biology/commit/faee6a15d5a7c946b27ab39f4b0d28222e123b18) and the [earlier extension for real exponents at least five](https://github.com/0thomas/left-to-solve-biology/blob/e54645c3f930d12634a7206b5f8cf5062cca261d/notes/mackey-glass-decreasing-local-implies-global/0thomas-1.md). Desk note 5970 by jswiergo provided a numerical check of the original instance. Section 6 reuses the earlier argument. The new delay-dependent shift and the inverse comparison in Section 3 yield a shorter calculation for a wider range. All statements concern this scalar mathematical model with numerator two.

## Standard-library checker

```python
"""Computer-assisted frequency inequality for all real n >= 3, numerator 2.
Supplement to biology candidate 5876 by 0thomas, with OpenAI Codex.
Python 3 standard library only. Integer interval endpoints in units of 10^-12.
"""

from fractions import Fraction as F
from math import isqrt, factorial
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions for the certificate.")
B = 10**12


def up(a, b):
    return -((-a) // b)


class Box:
    __slots__ = ("lo", "hi")

    def __init__(self, a, b):
        assert a <= b
        self.lo, self.hi = a, b

    def __repr__(self):
        return f"[{self.lo},{self.hi}]/{B}"

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, v):
        if type(v) is int:
            return Box(self.lo + v * B, self.hi + v * B)
        return Box(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        if type(v) is int:
            if v < 0:
                return (-self) * (-v)
            return Box(self.lo * v, self.hi * v)
        x, y, a, b = self.lo, self.hi, v.lo, v.hi
        p, q, r, s = x * a, x * b, y * a, y * b
        return Box(min(p, q, r, s) // B, up(max(p, q, r, s), B))

    __rmul__ = __mul__

    def __truediv__(self, v):
        if type(v) is int:
            assert v > 0
            return Box(self.lo // v, up(self.hi, v))
        assert v.lo > 0
        return self * Box(B * B // v.hi, up(B * B, v.lo))

    def __rtruediv__(self, u):
        return I(u) / self

    def sq(self):
        x, y = self.lo, self.hi
        return Box(
            0 if x <= 0 <= y else min(x * x, y * y) // B, up(max(x * x, y * y), B)
        )

    def sqrt(self):
        assert self.lo >= 0
        return Box(isqrt(B * self.lo), isqrt(B * self.hi) + 1)

    def pad(self, e):
        assert e >= 0
        return Box(self.lo - e, self.hi + e)


def I(a, b=None):
    if b is None:
        b = a
    return Box((a * B) // 1, -((-b * B) // 1))


def atan(x):
    assert 0 <= x.lo <= x.hi < B // 2

    def lower(v):
        return sum((-1) ** k * v ** (2 * k + 1) / (2 * k + 1) for k in range(16))

    l, h = F(x.lo, B), F(x.hi, B)
    return I(lower(l), lower(h) + h**33 / 33)


pi = 16 * atan(I(F(1, 5))) - 4 * atan(I(F(1, 239)))
assert 314159 * B // 100000 < pi.lo < pi.hi < 314160 * B // 100000


def sincos(x):
    # Evaluate at the midpoint, reduced by k*pi/2. Enlarge by the radius
    # because both functions are 1-Lipschitz.
    mid = (x.lo + x.hi) // 2
    k = (4 * mid + pi.lo) // (2 * pi.lo)
    r = Box(mid, mid) - k * pi / 2
    assert -B <= r.lo <= r.hi <= B and factorial(18) > B
    z = -r.sq()
    s = c = I(1)
    for i in range(8, 0, -1):
        s = 1 + z * s / ((2 * i) * (2 * i + 1))
        c = 1 + z * c / ((2 * i - 1) * (2 * i))
    err = 1 + x.hi - mid
    s, c = (r * s).pad(err), c.pad(err)
    return ((s, c), (c, -s), (-s, -c), (-c, s))[k % 4]


class Cell:
    def __init__(self, l, r):
        self.d = d = I(l, r)
        self.q2 = 1 - d.sq()
        self.q = q = self.q2.sqrt()
        self.phi = phi = pi / 2 + 2 * atan(d / (1 + q))
        self.psi = pi - phi
        P = phi / q
        assert P.hi < 4 * B
        assert (P / (1 + d * P / 2)).hi * 5 < 8 * B
        self.p = p = self.q2 / (phi + d * q)
        self.a = a = d.sq()
        self.h = 2 * q - d * p
        # The switching point is constant over the whole parameter cell.
        self.W = F(1) + F(4, 25) / (1 + 5 * l)
        W = I(self.W)
        assert (phi * W).hi < pi.lo
        M = d.sq() + self.q2 * W.sq()
        assert (self.h - a * M * self.psi).lo > 0
        # Large s: r >= 8q implies (3/2-2a-p/q) r > 2.
        assert ((I(3) / 2 - 2 * a - p / q) * 8 * q).lo > 2 * B
        # Small s <= 1/4: cos(phi*s)>0, sin(phi*s)>=0.
        assert (phi / 4).hi < pi.lo // 2
        assert (self.h * (1 - phi.sq() / 32) - a * (d.sq() + self.q2 / 16) * pi).lo > 0
        assert (I(1) / 2 - self.h * phi / 16).lo > 0
        assert (I(3) / 2 - 2 * a).lo > 0

    def low(self, s, convex):
        q, p, phi, a, q2 = self.q, self.p, self.phi, self.a, self.q2
        S, C = sincos(phi * s)
        T, D = sincos(pi * s)
        R = self.d.sq() + q2 * s.sq()
        U = 2 * self.d + p * q * s.sq()
        V = self.h * s
        Y = U * S + V * C - a * R * T
        if not convex:
            f = I(1) / 2 + (I(3) / 2 - a) * R + U * C - V * S - a * R * D
        else:
            f = (3 - 2 * a) * q2 + (2 * p * q - phi.sq() * U - 2 * phi * self.h) * C
            f += (phi.sq() * V - 4 * phi * p * q * s) * S
            f -= a * ((2 * q2 - pi.sq() * R) * D - 4 * pi * q2 * s * T)
        return Y.lo > 0 and f.lo > 0

    def high(self, s):
        x = s - 1
        a, p, d, q, q2 = self.a, self.p, self.d, self.q, self.q2
        S, C = sincos(self.psi * x)
        # Express E-2 in terms of x to reduce interval dependency at s=1.
        E = (
            (2 * q2 + p * s * d * q) * x * C
            + 2 * (C - 1)
            + (2 * d * q * x - p * s * (1 + q2 * x)) * S
        )
        dr = q2 * (s.sq() - 1)
        value = dr * (I(9) / 4 - 3 * a - 1 / (4 * (1 + dr))) - (p * s).sq() + 2 * a * E
        return value.lo > 0


def spectral(N=120):
    stats = Counter()

    def cover(c, left, right, part, depth=0):
        s = I(left, right)
        valid = c.high(s) if part == 2 else c.low(s, part == 1)
        if valid:
            stats[part] += 1
            return
        if depth >= 18:
            raise ValueError((c.d, part, s))
        mid = (left + right) / 2
        cover(c, left, mid, part, depth + 1)
        cover(c, mid, right, part, depth + 1)

    for i in range(N):
        c = Cell(F(2 * i, 3 * N), F(2 * i + 2, 3 * N))
        cover(c, F(1, 4), F(3, 4), 0)
        cover(c, F(3, 4), c.W, 1)
        cover(c, c.W, F(8), 2)
    print("Parameter cells", N, "frequency cells", *[stats[i] for i in range(3)])


def scalar():
    # Bound t=tanh(log(1+d*u)/d), u in [0,8/5], from above. In each
    # row the needed bound at its left endpoint uses only integer powers
    # after raising to the numerator of d. The first uses exp(16/5).
    span = F(8, 5)
    for left, right, cut in [
        (F(0), F(1, 3), 93),
        (F(1, 3), F(1, 2), 86),
        (F(1, 2), F(3, 5), 83),
        (F(3, 5), F(2, 3), 81),
    ]:
        k = F(cut, 100)
        ratio = (1 + k) / (1 - k)
        if left:
            assert (1 + left * span) ** (2 * left.denominator) < ratio**left.numerator
        else:
            x = 2 * span
            assert (
                sum(x**j / factorial(j) for j in range(17))
                + x**17 / factorial(17) / (1 - x / 18)
                < ratio
            )
        assert 1 - right * k - F(3, 5) * k * k > F(1, 16)
        assert right + F(3, 5) * k < F(7, 6)
    A = (1 + F(2, 3) * span) ** 3
    assert span * (A + 1) / (A - 1) < F(9, 4)
    print("Nonlinear endpoint bounds passed.")


if __name__ == "__main__":
    scalar()
    spectral()
    print("All checks passed for n >= 3.")
```

## Optional independent cross-check

Save this as `audit_n3.py`. It uses SymPy and python-flint 0.9.0.

```python
"""Independent symbolic and ball-arithmetic audit of the n >= 3 argument.
Requires sympy and python-flint. Does not import n3.py.
"""

from flint import arb as A, arb_series as Poly, ctx
from collections import Counter
import sympy as sp

ctx.prec = 100
ctx.cap = 3
pi = A.pi()


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def symbolic():
    w, t, d, r = sp.symbols("w t d r")
    c = sp.Rational(3, 5)
    F = t * (2 - r)
    derivative = sp.diff(F, t) + sp.diff(F, r) * (-d - 2 * c * t) / (2 * r)
    test = sp.cancel(2 * r * (1 + d * F - (1 - t * t) * derivative))
    test = sp.expand(test.subs({r: 1 - w * t, d: 2 * w - t * (w * w + c)}))
    poly = sp.Poly(sp.cancel(test / t**2), t)
    a, b, u = poly.all_coeffs()
    require(sp.expand(a - (2 * w**4 - 3 * c * w**2 + c)) == 0, "a")
    require(
        sp.expand(b - 2 * w + 4 * w**3) == 0 and u == w * w + sp.Rational(1, 5), "b,c"
    )
    y = w**2
    exact = sp.Rational(21, 10) + (sp.Rational(9, 10) - y) * (
        50 * (y - sp.Rational(1, 5)) ** 2 - 1
    )
    require(sp.expand(25 * (a * u - b * b / 4) - exact) == 0, "discriminant")
    v, R = sp.symbols("v R")
    expr = v * R - sp.Rational(3, 2) * R**2 - d * t**3 / 2 - sp.Rational(3, 10) * t**4
    require(
        sp.expand(
            2 * expr.subs(R, v - t)
            - (t**2 * (1 - d * t - c * t * t) - (v - 2 * t) ** 2)
        )
        == 0,
        "factorization",
    )
    print("Nonlinear derivative, discriminant and factorization identities confirmed.")


def cover():
    # A separate partition, including the origin with sinc and taking
    # derivatives by truncated formal series of balls. In the high range
    # compare the original harmonic amplitude directly.
    stats = Counter()

    def box(lo, hi):
        return lo.union(hi)

    def cell(l, r, x, y, mode, depth=0):
        d = box(l, r)
        q = (1 - d * d).sqrt()
        phi = (-d).acos()
        psi = d.acos()
        P = phi / q
        p = q / (P + d)
        alpha = d * d
        s = box(x, y)
        R = alpha + (q * s) ** 2
        u = 2 * d + p * q * s * s
        v = 2 * q - d * p
        C = (3 * R + 1) / 2 - alpha * R
        if mode == 2:
            zr = u - alpha * R * (psi * s).cos()
            zi = v * s - alpha * R * (psi * s).sin()
            ok = C > 0 and C * C > zr * zr + zi * zi
        else:
            Y = (
                u * phi * (phi * s).sinc()
                + v * (phi * s).cos()
                - alpha * R * pi * (pi * s).sinc()
            )
            ok = Y > 0 and v - alpha * R * psi * (psi * s).sinc() > 0
            if ok and mode == 0:
                E = d * (phi * s).cos() - q * s * (phi * s).sin()
                J = d * (phi * s).sin() + q * s * (phi * s).cos()
                ok = (
                    3 * ((1 + E) ** 2 + J**2) / 2
                    - (1 + E)
                    + p * s * J
                    - alpha * R * (1 + (pi * s).cos())
                    > 0
                )
            if ok and mode == 1:
                a = Poly([s, 1])
                E = (a * phi).cos() * d - (a * phi).sin() * q * a
                J = (a * phi).sin() * d + (a * phi).cos() * q * a
                m = (
                    3 * ((1 + E) ** 2 + J**2) / 2
                    - (1 + E)
                    + a * p * J
                    - (alpha + (a * q) ** 2) * alpha * (1 + (a * pi).cos())
                )
                ok = m[2] > 0
        if ok:
            stats[mode] += 1
            return
        require(depth < 30, (mode, d, s))
        if (r - l) * 2 > y - x:
            mid = (l + r) / 2
            cell(l, mid, x, y, mode, depth + 1)
            cell(mid, r, x, y, mode, depth + 1)
        else:
            mid = (x + y) / 2
            cell(l, r, x, mid, mode, depth + 1)
            cell(l, r, mid, y, mode, depth + 1)

    for i in range(96):
        l, r = A(i) / 144, A(i + 1) / 144
        d = box(l, r)
        q = (1 - d * d).sqrt()
        P = (-d).acos() / q
        W = 1 + A(21) / 125 / (1 + 5 * l)
        require(W * P * q < pi, "phase")
        require(P / (1 + d * P / 2) < A(8) / 5, "band")
        require((A(3) / 2 - 2 * d * d - 1 / (P + d)) * (9 * q) > 2, "tail")
        cell(l, r, A(0), A(4) / 5, 0)
        cell(l, r, A(4) / 5, W, 1)
        cell(l, r, W, A(9), 2)
    print(
        "Separate Arb audit of 96 parameter slabs and",
        sum(stats.values()),
        "frequency boxes",
        dict(stats),
    )


if __name__ == "__main__":
    symbolic()
    cover()
```
