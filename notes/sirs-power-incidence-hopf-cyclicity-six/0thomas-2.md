# The sign of the fourth focus value in Case B

**Verifier's note for desk candidate 4903.** The claim in [sturdy4days' proof](https://github.com/sturdy4days/left-to-solve-biology/blob/2ac39e8f0af464ea8341a841e37d14c89b55987d/notes/sirs-power-incidence-hopf-cyclicity-six/sturdy4days-1.md) checks out. The following independent argument also determines the sign for every fourth-order focus in the enlarged region. This is supplementary mathematics for [Yu, Tang and Zeng, arXiv:2609.38874v1](https://arxiv.org/abs/2609.38874v1), equations (13), (29), (30) and (48). It makes no claim under the automated Case A counterexample contract.

**Result.** Let $a,\xi,\eta,g,D$ be positive in the paper's Hopf parametrization. Assume only $\xi(g+1)\ge aD$. At a point where the first three nonlinear focus values vanish, the next nonlinear term in the radial return displacement is **strictly positive**. Consequently the focus has order four and is repelling. The conclusion includes equality in this margin and does not require either inequality on $r-s$. In strict Case B the largest local cyclicity is four, attained at $a=30$, $g=78$. This is a local statement about the differential equation.

## 1. Return displacement

The parameters are
$$
p=1+a+\xi,\quad q=\xi+\eta,\quad B=\xi/\eta,\quad K=g(1+B),\quad
r=(1+g)/a,\quad s=(1+D)/g.
$$
Write
$$
H(X)=\frac{1+BX^q}{KX^p},\qquad L(X)=1+s+r/g-X-rXH(X).
$$
Multiplying (13) by $H>0$ and setting $V=L-sY$ gives $\dot X=V$, $\dot V=-U_0'-F_0'V$, with
$$
U_0'=H(sX-L),\qquad F_0'=H-L'.
$$
The primitives are zero at 1. Here $U_0''(1)=D/g^2>0$, $F_0'(1)=0$. In the signed coordinate $y=\operatorname{sgn}(X-1)\sqrt{2U_0}$, division by $dy/dX>0$ gives $\dot y=V$, $\dot V=-y-\phi'(y)V$ for $\phi=F_0(X(y))$.

With $y=\rho\sin\theta$, $V=\rho\cos\theta$, the radial equation is
$$
\frac{d\rho}{d\theta}=\frac{-\rho\cos^2\theta\,\phi'(y)}{1+\sin\theta\cos\theta\,\phi'(y)}.
$$
Keeping only the even part of $\phi$ gives a center by reflection in $y=0$ and time reversal. A small orbit makes a half turn between crossings of that line, then retraces its reflected path. If $c_j y^j$ is the first nonzero odd term, the displacement over a turn has leading term
$$
-j c_j\rho^j\int_0^{2\pi}\sin^{j-1}\theta\cos^2\theta\,d\theta.
$$
Indeed, the radius changes by $O(\rho^2)$ and the radial derivative of the right side is $O(\rho)$, so comparison with the even system changes the error by only $O(\rho^{j+1})$. The integral is positive. We will prove $c_9<0$ whenever $c_3=c_5=c_7=0$. Positive rescalings of the coordinate and primitive preserve the sign.

## 2. A compact domain on the cubic locus

Use the compactification of candidate 4903. For completeness, set
$$
u=1+a,\quad h=g/(1+g),\quad z=(1+g)/D,\quad t=\xi\eta/a,\quad A=\eta-\xi-2a.
$$
In $b=\log X$ put $U=g^2U_0/D$, $F=F_0/(u+t/h)$ and $M=gXH$. Then
$$
M=\frac{\eta e^{(-a-\xi)b}+\xi e^{(-a+\eta)b}}{\eta+\xi},\quad
U'=M[(1+z)(e^b-1)+(z/a)(M-1)],\quad
F'=\frac{he^b+(1-h)M+M'/a}{hu+t}.
$$
Both second derivatives at zero are one. Using $M'(0)=-a$, $M''(0)=a^2+at$ and $M'''(0)=-a^3-3a^2t+at(\eta-\xi)$, the difference $(F-U)'''(0)$ is $t/(hu+t)$ times
$$
A-1+2a-z(u+t)-h\left[a+(z(u+t)-a)u/t\right].
$$
Set this expression to zero to impose the first vanishing.

Write $x=a/u$, $d=1-x$, $T=dt$. The margin is $d\xi\ge x/z$, equivalently $d(\eta-\xi)\le zT-x/z$ since $d^2\eta\xi=xT$. The cubic identity gives
$$
d(\eta-\xi)=d+z(1+T)+h[x+z+(z-x)/T].
$$
Thus $h(x-z)/T\ge x/z+d+z+h(x+z)>0$. Set $w=z/x$, $v=T/[z(1-w)h]$. The parameters $x,w,v,h$ now lie in the open unit cube, with
$$
R=1-v[1+(1-x)w+xw^2+hxw(1+w)]\ge0.
$$
In particular $v<1$ follows from the margin itself. Conversely these data recover the positive pair $\xi,\eta$ from its difference and product.

## 3. Exact determinant test

Set $J=wv$, $\ell=dJ$, $b=\ell c$. Use $\bar U(c)=U(\ell c)/\ell^2$, $\bar F(c)=F(\ell c)/\ell^2$. The verifier constructs integer derivative lists without using the candidate's recurrence for $F'$. For $W(c)=e^{xJc}M(\ell c)$, the two rates are $-\ell\xi$ and $\ell\eta$. Their sum is
$$
J[d+z(1+T)+hx(1+w)]-1
$$
and their product is $-xTJ^2$. These determine the derivatives of $W$ from $W(0)=1$, $W'(0)=0$. Substitution in the preceding expressions for $U',F'$ gives the scaled derivatives by exact multivariate division, checked for zero remainder.

For $i=1,2,3,4$ take the matrix of derivatives at zero of
$$
\bar U,\bar U^2,\ldots,\bar U^i,\bar F
$$
in orders $2,4,\ldots,2i,2i+1$. The triangular block in the upper left has determinant $D_i=\prod_{j=1}^i (2j)!/2^j$. Dividing the full determinant by $D_i$ therefore gives precisely the derivative of order $2i+1$ after canceling the preceding even orders. When all earlier odd residuals vanish, this derivative has the sign of the corresponding coefficient in the signed square-root coordinate.

Multiply by $1,3,3,45$ respectively and divide by $xJ>0$. The first result vanishes identically. The others are $Q_5,Q_7,Q_9$. I compared the complete sparse coefficient lists against a sandbox extraction from the fixed source in candidate 4903. All 51, 300 and 977 terms agree exactly.

## 4. A one-sided certificate

I tested the stronger system
$$
Q_5=Q_7=0,\qquad Q_9\ge0,\qquad R\ge0.
$$
It is impossible on the open cube. The source includes a binary partition with 407 leaves and depth at most 21. A branch specifies a coordinate to bisect and its lower and upper children, retaining the shared face in both. Each leaf lists four integers $A,B,C,E$ with $C,E\le0$. The checker proves, on that leaf in the open cube,
$$
A Q_5+B Q_7+C Q_9+E R>0.
$$
The proposed simultaneous conditions would instead give a value at most zero.

For a dyadic axis $[l/2^k,(l+1)/2^k]$ substitute
$$
\frac{l+(l+1)y}{2^k(1+y)}
$$
and clear the denominator. The common degrees for the four axes $(x,w,v,h)$ are $(12,25,12,6)$. The program checks those degrees and expands each transformed polynomial using unbounded integers in NumPy object arrays. All coefficients are nonnegative. At any coordinate strictly inside the cell all homogeneous monomials have positive weight. At the lower or upper cell endpoint, the term of degree zero or maximal degree has positive weight, respectively. For each axis select the endpoints strictly inside the global unit interval, or the lower one if the axis has never been split. Every globally interior point gives positive weight to some selected product corner. The checker requires strict positivity of all selected corner coefficients. This covers internal cut faces and requires no extrapolation to the boundary of the global cube.

Linear optimization in floating point suggested separating directions. Integer weights and exact coefficient checks establish the proof. In particular no condition from the optimizer is assumed.

## 5. Independent check of four cycles

I used the center given in candidate 4903 and radius $10^{-28}$ in $(w,v)$, with $a=30$, $g=78$. This check works at $u_0=X-1$ directly. To expand $H(1+u_0)$, average the binomial series with exponent $-1-a+\delta$, where $\delta=-\xi,\eta$ with respective weights $\eta/(\xi+\eta),\xi/(\xi+\eta)$. Reduce each coefficient to $C+B\delta$ using $\delta^2=(\eta-\xi)\delta+\xi\eta$. The mean of $\delta$ vanishes, so the coefficient of $H$ is $C/g$.

For the coordinate $\operatorname{sgn}(u_0)\sqrt{2U}$, Lagrange inversion gives the odd coefficients of the unscaled primitive $F_0$ as
$$
b_k=\frac1k[u_0^{k-1}] F_0'(1+u_0)
\left(\frac{2U(1+u_0)}{u_0^2}\right)^{-k/2}.
$$
The expression in parentheses has constant term one. To expand a power $Z^p$, the code compares coefficients in $Z(Z^p)'=p Z' Z^p$. It propagates values and both derivatives through these operations using intervals rounded outwards at denominator $2^{320}$.

Let $f=(b_5,b_7)$, $c$ the rational center, $Y$ the rational inverse of the midpoint of the derivative enclosure at $c$, and $I$ the box. In the sup norm the tests give
$$
\|Yf(c)\|/10^{-28}<10^{-11},\quad
\sup_I\|\mathrm{Id}-YDf\|<10^{-22},\quad
770\cdot10^9<\det Df<771\cdot10^9.
$$
The map $y\mapsto y-Yf(y)$ is a contraction into the interior. On the whole box $R>0$, $0.40<r-s<0.41$ and
$$
-203610243<b_9<-203610242.
$$
Thus this point is strictly admissible. Varying $p$ transversely has trace derivative $r>0$. Within the Hopf locus the cubic equation has nonzero derivative in $A$ at fixed $a,g,t,z$. Within the cubic surface at fixed $a,g$, the change $(w,v)\mapsto(z,t)$ is nonsingular. The two remaining ranks follow from the determinant above. The comparison of each first nonzero odd coefficient with the displacement supplies the same ranks for the return map, successively along the preceding zero loci.

For clarity, the signed half return has derivative $-1$ at Hopf. Its square is the full return. Commutation forces a first nonlinear displacement term to have odd order when the linear displacement vanishes. Hence even coefficients vanish when all preceding odd coefficients vanish. Taking the four lower odd displacement coefficients as local parameters, choose them to match the lower terms of $c_9^*\rho\prod_{j=1}^4(\rho^2-j^2\epsilon^2)$, where $c_9^*>0$ is the ninth displacement coefficient at the point. At $\rho=\epsilon s_0$ the lower even terms are $O(\epsilon^{10})$ by smooth dependence on the preceding odd parameters. After division by $\epsilon^9$ the limit has four simple positive zeros, giving four small cycles. Conversely the first nonzero derivative of odd order $2k+1$ remains nonzero in a neighborhood. Rolle's theorem bounds the signed zeros there by $2k+1$, including zero and two intersections per cycle. The upper bound follows.

## Reproduction and credits

The original source for #4903 has SHA-256 `484fe1f460d8a6236d194974d3d239a9d11cb2684079f64884073ff3bd0c1934`. Its offline replay covered 13,078 terminal boxes. The program below is separate. Its deterministic replay needs Python 3.12 and NumPy 2.2.6. Save it as `case_b_sign.py` and run `python3 -I case_b_sign.py`. Only printed diagnostics use floating point. The replay took 29 seconds on one core in an offline Docker container.

The compactification and the center of the witness are due to sturdy4days (#4903, #5750). The return-map method also appears in [PR 405](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/405) and desk notes #1817, #1828, #2551, #2579 and #4818. Other work includes the separating-combination approach in #5104 and the [independent strict Case B proof](https://github.com/keiichisince1986-bot/left-to-solve-biology/blob/7c2950e02dd12d40b8503fc7bc03ff1374a61aca/notes/sirs-power-incidence-hopf-cyclicity-six/keiichisince1986-bot-1.md) in #5491, checked in #5749. This note contributes the sign test, determinant reconstruction and independent Lagrange inversion check. Prepared for 0thomas with OpenAI Codex.


## Independent replay source

```python
"""Exact sign at all fourth-order foci in the enlarged Case B region.
Independent audit of the result in Left to Solve biology desk note #4903.
Created for 0thomas with OpenAI Codex. Python 3.12 and NumPy 2.2.6.
"""

import hashlib
import json
from fractions import Fraction as Rat
from functools import lru_cache
from itertools import product
from math import comb, factorial
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions for the proof")

origin = (0, 0, 0, 0)


class Z(dict):
    """Integer polynomials ordered as x,w,v,h."""

    def __init__(self, val=0):
        if type(val) == int:
            super().__init__({origin: val} if val else {})
        else:
            super().__init__((k, c) for k, c in val.items() if c)

    def __add__(self, rhs):
        if type(rhs) == int:
            rhs = Z(rhs)
        a = self.copy()
        for k, c in rhs.items():
            a[k] = a.get(k, 0) + c
        return Z(a)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, rhs):
        if type(rhs) == int:
            return Z({k: c * rhs for k, c in self.items()})
        a = {}
        for (i, j, k, l), c in self.items():
            for (p, q, r, s), b in rhs.items():
                m = (i + p, j + q, k + r, l + s)
                a[m] = a.get(m, 0) + c * b
        return Z(a)

    __rmul__ = __mul__

    def __pow__(self, p):
        assert type(p) == int and p >= 0
        a = Z(1)
        for _ in range(p):
            a = a * self
        return a

    def __truediv__(self, rhs):
        # Polynomial long division by one factor, with zero remainder required.
        if type(rhs) == int:
            rhs = Z(rhs)
        top = max(rhs)
        a = Z(self)
        out = {}
        while a:
            m = max(a)
            k = tuple(p - q for p, q in zip(m, top))
            c, r = divmod(a[m], rhs[top])
            if min(k) < 0 or r:
                raise ArithmeticError("non-exact quotient")
            out[k] = c
            a = a - Z({k: c}) * rhs
        return Z(out)


x, w, v, h = [Z({tuple(int(i == j) for j in range(4)): 1}) for i in range(4)]
d = 1 - x
z = x * w
J = w * v
T = x * w * (1 - w) * h * v
ell = d * J


def convolution(a, b, n):
    return [
        sum((comb(k, i) * a[i] * b[k - i] for i in range(k + 1)), Z())
        for k in range(n + 1)
    ]


def potentials(n):
    # c=b/ell. W(c)=exp(xJ*c) M(ell*c), the weighted two-exponential mixture.
    difference = J * (d + z * (1 + T) + h * x * (1 + w)) - 1
    prod = x * T * J**2
    W = [Z(1), Z()]
    for i in range(2, n + 1):
        W.append(difference * W[-1] + prod * W[-2])
    E = [ell**i for i in range(n + 1)]
    M = convolution([(-x * J) ** i for i in range(n + 1)], W, n)
    g = [Z()] + [((1 + z) * E[i] + w * d * M[i]) / ell for i in range(1, n)]
    U = [Z()] + convolution(M, g, n - 1)
    F = [Z()] + [
        (h * E[i] + (1 - h) * M[i] + M[i + 1] / (x * J)) / (J * (h + T))
        for i in range(n)
    ]
    assert U[:4] == F[:4] and not U[1] and U[2] == Z(1)
    return U, F


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    value = Z()
    for j, c in enumerate(rows[0]):
        if c:
            value += (-1) ** j * c * determinant([r[:j] + r[j + 1 :] for r in rows[1:]])
    return value


def polynomials():
    U, F = potentials(9)
    columns = [U]
    for _ in range(3):
        columns.append(convolution(columns[-1], U, 9))
    result = []
    lead = 1
    for j, scale in enumerate([1, 3, 3, 45], 1):
        lead *= factorial(2 * j) // 2**j
        orders = list(range(2, 2 * j + 1, 2)) + [2 * j + 1]
        rows = [[col[i] for col in columns[:j] + [F]] for i in orders]
        q = (scale * determinant(rows)) / (lead * x * J)
        if j == 1:
            assert not q
        else:
            result.append(q)
    result.append(1 - v * (1 + (1 - x) * w + x * w**2 + h * x * w * (1 + w)))
    return result


def digest(ps):
    rows = [[[*k, p[k]] for k in sorted(p)] for p in ps[:3]]
    return hashlib.sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()


@lru_cache(None)
def transform(n, lo, power):
    # Row i is the transformed monomial t^i after division by
    # (2^power*(1+u))^n is cleared. Interval endpoints lo/2^power,(lo+1)/2^power.
    table = []
    for i in range(n + 1):
        a = [comb(i, j) * lo ** (i - j) * (lo + 1) ** j for j in range(i + 1)]
        b = [comb(n - i, j) << (power * (n - i)) for j in range(n - i + 1)]
        val = [0] * (n + 1)
        for j, c in enumerate(a):
            for k, d in enumerate(b):
                val[j + k] += c * d
        table.append(val)
    return np.array(table, dtype=object)


def leaf(data, weights, box):
    if not (
        len(weights) == 4
        and all(type(a) == int for a in weights)
        and weights[2] <= 0
        and weights[3] <= 0
    ):
        raise ValueError("weights")
    p = {}
    for c, q in zip(weights, data):
        if c:
            for m, t in q.items():
                p[m] = p.get(m, 0) + c * t
    p = {m: c for m, c in p.items() if c}
    degrees = (12, 25, 12, 6)
    assert all(all(0 <= i <= n for i, n in zip(m, degrees)) for m in p)
    a = np.zeros(tuple(n + 1 for n in degrees), dtype=object)
    for m, c in p.items():
        a[m] = c
    for i in sorted(range(4), key=lambda j: -degrees[j]):
        mat = transform(degrees[i], *box[i])
        a = np.moveaxis(np.moveaxis(a, i, -1) @ mat, -1, i)
    if a.min() < 0:
        raise ArithmeticError(("negative control", box, weights, a.min()))
    choices = []
    for l, power in box:
        ends = ([0] if l > 0 else []) + ([-1] if l + 1 < 1 << power else [])
        choices.append(ends or [0])
    if not all(a[i] > 0 for i in product(*choices)):
        raise ArithmeticError(("insufficient corner", box, weights))


def verify(data, tree):
    cnt = 0
    depth = 0

    def visit(t, b, d):
        nonlocal cnt, depth
        if not isinstance(t, list):
            raise ValueError("tree node")
        if len(t) == 4:
            leaf(data, t, b)
            cnt += 1
            depth = max(depth, d)

            return
        i, L, R = t
        assert type(i) == int and 0 <= i < 4
        m, k = b[i]
        for j, child in enumerate((L, R)):
            visit(child, b[:i] + [(2 * m + j, k + 1)] + b[i + 1 :], d + 1)

    visit(tree, [(0, 0)] * 4, 0)
    return cnt, depth


class Bound:
    scale = 1 << 320

    def __init__(self, l, r=None):
        if r is None:
            r = l
        self.lo = int(Rat(l) * self.scale // 1)
        self.hi = int(-((-Rat(r) * self.scale) // 1))
        assert self.lo <= self.hi

    @classmethod
    def raw(cls, lo, hi):
        assert lo <= hi
        z = cls.__new__(cls)
        z.lo, z.hi = lo, hi
        return z

    @staticmethod
    def lift(x):
        return x if isinstance(x, Bound) else Bound(x)

    def __neg__(self):
        return self.raw(-self.hi, -self.lo)

    def __add__(self, x):
        x = self.lift(x)
        return self.raw(self.lo + x.lo, self.hi + x.hi)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return (-self) + x

    def __mul__(self, x):
        x = self.lift(x)
        vals = [a * b for a in (self.lo, self.hi) for b in (x.lo, x.hi)]
        return self.raw(min(vals) // self.scale, -((-max(vals)) // self.scale))

    __rmul__ = __mul__

    def inverse(self):
        if self.lo <= 0 <= self.hi:
            raise ArithmeticError("singular interval inverse")
        n = self.scale**2
        return self.raw(n // self.hi, -((-n) // self.lo))

    def __truediv__(self, x):
        return self * self.lift(x).inverse()

    def maximum(self):
        return Rat(max(abs(self.lo), abs(self.hi)), self.scale)

    def middle(self):
        return Rat(self.lo + self.hi, 2 * self.scale)

    def inside(self, a, b):
        return a * self.scale < self.lo and self.hi < b * self.scale

    def contains_zero(self):
        return self.lo <= 0 <= self.hi

    def diagnostic(self):
        return float(Rat(self.lo, self.scale)), float(Rat(self.hi, self.scale))


class Jet:
    def __init__(self, f, fw=0, fv=0):
        self.f, self.fw, self.fv = map(Bound.lift, (f, fw, fv))

    @staticmethod
    def lift(v):
        return v if isinstance(v, Jet) else Jet(v)

    def __neg__(self):
        return Jet(-self.f, -self.fw, -self.fv)

    def __add__(self, v):
        v = self.lift(v)
        return Jet(self.f + v.f, self.fw + v.fw, self.fv + v.fv)

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        v = self.lift(v)
        return Jet(
            self.f * v.f, self.fw * v.f + self.f * v.fw, self.fv * v.f + self.f * v.fv
        )

    __rmul__ = __mul__

    def inverse(self):
        r = self.f.inverse()
        return Jet(r, -r * r * self.fw, -r * r * self.fv)

    def __truediv__(self, v):
        return self * self.lift(v).inverse()

    def __rtruediv__(self, v):
        return self.inverse() * v


def witness_series(w0, v0, radius):
    a, g = 30, 78
    x, h = Rat(a, a + 1), Rat(g, g + 1)
    w = Jet(Bound(w0 - radius, w0 + radius), 1, 0)
    v = Jet(Bound(v0 - radius, v0 + radius), 0, 1)
    z = x * w
    t = (1 + a) * z * (1 - w) * h * v
    # Adopt the cubic surface in unscaled variables.
    A = 1 - 2 * a + z * (1 + a + t) + h * (a + (z * (1 + a + t) - a) * (1 + a) / t)
    shift = A + 2 * a
    moment = a * t
    D = (1 + g) / z
    r, s = Rat(1 + g, a), (1 + D) / g
    # We average binomial coefficients of the powers -1-a+delta,
    # delta=-xi or eta, using E delta=0, delta^2=shift*delta+moment.
    C, B = Jet(1), Jet(0)
    H = [C / g]
    for j in range(9):
        c = -1 - a - j
        C, B = (c * C + moment * B) / (j + 1), (C + (c + shift) * B) / (j + 1)
        H.append(C / g)
    # L=1+s+r/g-X-rXH. U=(g^2/D) U0, F=F0.
    L = [s] + [-int(k == 1) - r * (H[k] + H[k - 1]) for k in range(1, 10)]
    Ldiff = [Jet(0)] + [s * int(k == 1) - L[k] for k in range(1, 10)]
    U = [Jet(0)] + [
        sum(H[j] * Ldiff[k - j] for j in range(k + 1)) * g * g / (D * (k + 1))
        for k in range(9)
    ]
    R = [H[k] - (k + 1) * L[k + 1] for k in range(9)]
    assert R[0].f.contains_zero() and (U[2].f * 2 - 1).contains_zero()

    # Lagrange inversion at y = (X-1)*sqrt(2 U/(X-1)^2).
    # If G(0)=1 and B=G^p then G B'=p G' B.
    def odd(k):
        power = -Rat(k, 2)
        b = [Jet(1)]
        for n in range(1, k - 1):
            b.append(
                sum(
                    ((power + 1) * i - n) * 2 * U[i + 2] * b[n - i]
                    for i in range(1, n + 1)
                )
                / n
            )
        return sum(R[i] * b[k - 1 - i] for i in range(1, k)) / k

    margin = 1 - v * (1 + (1 - x) * w + x * w * w + h * x * w * (1 + w))
    assert margin.f.inside(0, 1) and (r - s).f.inside(Rat(40, 100), Rat(41, 100))
    return [odd(k) for k in (3, 5, 7, 9)]


def check_point():
    w = Rat("0.4714862019686277549158607700054706899439")
    v = Rat("0.5202725095154866869734810862560000235571") * Rat(79, 78)
    r = Rat(1, 10**28)
    assert 0 < w - r < w + r < 1 and 0 < v - r < v + r < 1
    zero, f, g, last = witness_series(w, v, 0)
    assert zero.f.contains_zero()
    for k, j in zip([3, 5, 7, 9], [zero, f, g, last]):
        print(k, j.f.diagnostic())
    a, b, c, d = f.fw.middle(), f.fv.middle(), g.fw.middle(), g.fv.middle()
    det = a * d - b * c
    assert det
    Y = [[d / det, -b / det], [-c / det, a / det]]
    z, p, q, t = witness_series(w, v, r)
    assert z.f.contains_zero()
    J = [[p.fw, p.fv], [q.fw, q.fv]]
    enc = J[0][0] * J[1][1] - J[0][1] * J[1][0]
    assert enc.inside(770 * 10**9, 771 * 10**9)
    movement = max((f.f * u + g.f * v1).maximum() for u, v1 in Y)
    norm = max(
        sum(
            (int(i == j) - sum(J[k][j] * Y[i][k] for k in range(2))).maximum()
            for j in range(2)
        )
        for i in range(2)
    )
    print("determinant", enc.diagnostic(), "ninth coefficient", t.f.diagnostic())
    print("displacement / radius, contraction norm", float(movement / r), float(norm))
    assert movement < r / 10**11 and norm < Rat(1, 10**22)
    assert t.f.inside(-203610243, -203610242)
    return True


# Each branch is [axis, left, right]. Leaves are four integer weights.
TREE = """
[1,[0,[-1,0,0,0],[2,[-256,-245,-2,0],[1,[-1,0,0,-1],[0,[-1,0,0,-1],[2,[1,[3,[2,[-1,0,0,
0],[0,[-1,0,0,0],[1,[-1,0,0,0],[3,[0,1,0,0],[2,[0,1,0,0],[1,4,0,-16]]]]]],[2,[-2,1,0,
-4],[0,[-1,0,0,-2],[1,[-1,1,0,-4],[2,[-70,231,-1,-1024],[1,4,0,-16]]]]]],[0,[3,[2,[-1,0,
0,0],[-1,1,0,-4]],[-1,0,0,-1]],[2,[3,[3,[1,[-1,0,0,0],[2,[-1,0,0,0],[256,127,-1,0]]],[1,
[0,1,0,0],[2,[0,0,-1,0],[0,[8,5,0,0],[1,[2,1,0,0],[256,91,0,0]]]]]],[2,[1,[3,[-1,0,0,0],
[0,[-1,0,0,0],[1,[0,1,0,0],[2,[0,1,0,0],[3,[64,30,-1,0],[0,[38,103,-2,-256],[2,1,0,
0]]]]]]],[3,[0,[0,0,-1,0],[2,[128,77,0,0],[1,[2,1,0,0],[3,[2,1,0,0],[0,[2,[512,68,-3,0],
[4096,762,-11,0]],[8,3,0,0]]]]]],[0,[-40,17,0,-64],[2,[1,[3,[64,16,-1,0],[0,[-64,-39,-1,
-42],[1,[256,37,-2,0],[2,[256,33,-2,0],[1024,26,-5,0]]]]],[3,[0,[-221,-256,-2,0],[2,
[-106,-8192,-103,0],[1,[1024,58,-5,0],[4096,-148,-19,0]]]],[0,[-1024,-891,-6,0],[2,
[-3203,-4096,-33,0],[1,[0,[-173,-2048,-23,0],[256,-11,-1,0]],[-796,-1024,-7,0]]]]]],[1,
[0,[3,[4096,2033,-1,0],[1,[667,424,-6,-1024],[65536,41355,-147,-49848]]],[3,[16,7,0,0],
[2,[256,101,0,0],[8,3,0,0]]]],[0,[3,[2,[-225,-256,-2,0],[1,[16384,566,-74,-1203],[-91,
-128,-1,0]]],[-3399,-4096,-30,0]],[3,[4096,1283,-1,0],[16384,3383,-15,0]]]]]]]],[1,[3,
[0,[0,1,0,0],[1,[128,63,-1,0],[2,[2,1,0,0],[16,7,0,0]]]],[0,[-2,1,0,-4],[1,[2,[795,444,
-6,-1024],[11,10,0,-16]],[2,[0,[129,85,-1,-256],[256,97,0,0]],[2,1,0,-1]]]]],[0,[3,[1,
[24,356,-1,-1024],[2,[3,[128,15,-1,0],[791,561,-18,-4096]],[53,41,0,-64]]],[1,2,0,-4]],
[3,[2,[1,[32,13,0,0],[0,[65536,22435,-18,-3692],[4,1,0,0]]],[1,[64,21,0,0],[4,1,0,0]]],
[2,[1,[0,[16,11,0,-13],[16,5,0,0]],[0,[256,107,0,-57],[1,0,0,0]]],[2,1,0,-2]]]]]]],[3,
[1,[3,[2,[0,0,-1,0],[0,[2,1,0,0],[32,11,0,0]]],[2,[0,[10,61,-1,-256],[1,[2,1,0,0],[8,3,
0,0]]],[0,[96,167,-1,-1024],[1,[16,5,0,0],[4,1,0,0]]]]],[0,[2,[3,[2,1,0,0],[1,[49,39,0,
-64],[2,[8,3,0,0],[2,1,0,-2]]]],[3,[16,5,0,0],[64,23,0,-30]]],[2,[3,[16,5,0,0],[1,[64,
19,0,0],[4,1,0,0]]],[16,3,0,0]]]],[1,[0,[1,5,0,-16],[2,[3,[1,[31,20,0,-32],[128,51,0,
-44]],[9,6,0,-16]],[25,11,0,-32]]],[3,[0,[23,22,0,-64],[2,[64,15,0,0],[0,0,0,-1]]],[0,0,
0,-1]]]]]]],[1,[0,[-1,0,0,-2],[1,[-5,1,0,-16],[2,[3,[0,[0,1,0,-4],[3,[2,[2,1,0,0],[24,
13,0,-64]],[197,174,0,-1024]]],[-1,0,0,-4]],[11,6,0,-64]]]],[3,[0,[2,[3,38,0,-256],[0,0,
0,-1]],[2,[0,[1,[2,[11,6,0,-16],[3746,952,-3,-4096]],[32,7,0,-6]],[1,[2,[256,65,0,-50],
[16,3,0,-8]],[1,0,0,0]]],[17,2,0,-64]]],[0,0,0,-1]]]]]]]],[0,[-1,0,0,0],[2,[2,[-1,0,0,
0],[1,[0,[-1,0,0,0],[-4096,-3361,-22,0]],[-1,0,0,0]]],[1,[0,[-1,0,0,-1],[2,[2,[3,[0,[-1,
0,0,0],[1,[2,[3,[0,[-1,0,0,0],[1,[256,77,-1,0],[2,[1024,367,-1,0],[3,[16,5,0,0],[0,
[4096,1181,-2,0],[4,1,0,0]]]]]],[0,[-256,-158,-1,0],[1,[2,[3,[0,1,0,0],[1,[0,1,0,0],[0,
[0,1,0,0],[8,3,0,0]]]],[3,[16,7,0,0],[0,[1,[256,46,-1,0],[2,[256,15,-1,0],[4096,-633,
-19,0]]],[16,5,0,0]]]],[2,[3,[0,[-128,-123,-1,0],[1,[256,18,-1,0],[2,[512,-407,-5,0],
[4096,-2307,-27,0]]]],[0,[-115,-128,-1,0],[1,[2,[-938,-1024,-7,0],[131072,-52036,-759,
0]],[2,[-3810,-4096,-27,0],[-410,-1024,-7,0]]]]],[0,[3,[1,[65536,-6251,-261,0],[2,[-868,
-1024,-7,0],[0,[-782,-1024,-7,0],[256,-98,-1,0]]]],[1,[2,[-3263,-4096,-29,0],[0,[-879,
-1024,-7,0],[256,-75,-1,0]]],[-490,-512,-3,0]]],[3,[1,[4,1,0,0],[4096,-700,-11,0]],[1,
[1024,-23,-2,0],[4096,-647,-7,0]]]]]]]],[0,[3,[1,[2,1,0,0],[2,[3,[0,0,-1,0],[0,[-1,0,0,
0],[1,[256,38,-1,0],[2,[55,-64,-1,0],[256,-175,-2,0]]]]],[0,[3,[256,45,-1,0],[-14477,
-16384,-119,0]],[3,[4,1,0,0],[1,[4,1,0,0],[2048,-796,-9,0]]]]]],[1,[2,[3,[2,1,0,0],[0,
[-192,-20,-1,-256],[1,[256,21,-1,0],[2,[-235,-256,-2,0],[0,[-512,-412,-3,0],[1024,-273,
-5,0]]]]]],[0,[3,[-15996,-16384,-119,0],[-3801,-4096,-30,0]],[1,[4096,1218,-1,0],[3,
[4096,1116,-1,0],[2,[16384,-5396,-83,0],[512,-37,-1,0]]]]]],[2,[0,[-256,-108,-1,-85],[3,
[1,[2,[-229,-256,-2,0],[65536,-40374,-511,0]],[-2426,-4096,-29,0]],[-3641,-4096,-26,
0]]],[0,[-907,-1024,-7,0],[1,[3,[2,[1024,-376,-5,0],[512,-33,-1,0]],[-741,-1024,-6,0]],
[-687,-4096,-27,0]]]]]],[1,[3,[16,5,0,0],[2,[0,[1,[16,5,0,0],[4096,484,-5,0]],[4,1,0,
0]],[64,15,0,0]]],[3,[32,7,0,0],[2,[0,[1,[3,[1024,3,-2,0],[4096,-1035,-14,0]],[3,[256,
-97,-1,0],[0,-1,0,0]]],[1,0,0,0]],[1,0,0,0]]]]]],[3,[2,[0,[-1,0,0,0],[1,[2,[3,[16384,
-2518,-77,0],[0,[-1,0,0,0],[2,[-135,-256,-2,0],[1,[2048,-1679,-17,0],[-2493,-4096,-26,
0]]]]],[0,[3,[1,[512,53,-1,0],[12890,-16384,-153,0]],[1,[2,[-69,-128,-1,0],[4096,-3966,
-37,0]],[-453,-1024,-7,0]]],[3,[4096,-1209,-13,0],[2,[1,[1024,-93,-2,0],[931,-1024,-7,
0]],[4096,-1002,-7,0]]]]],[2,[0,[-1,0,0,0],[3,[-1017,-4096,-30,0],[-2385,-4096,-26,0]]],
[0,[-2123,-4096,-27,0],[1,[3,[2,[625,-1024,-7,0],[855,-1024,-6,0]],[-555,-1024,-5,0]],
[-4146,-16384,-91,0]]]]]],[0,[1,[0,[-967,-1024,-7,0],[2,[3,[1,[512,63,-1,0],[-657,-1024,
-7,0]],[-3016,-4096,-27,0]],[3,[1,[1024,-549,-5,0],[0,[-1761,-4096,-27,0],[256,-166,-1,
0]]],[1,[0,[-320,-1024,-7,0],[1,0,0,0]],[-256,-252,-1,0]]]]],[0,[-256,-168,-1,0],[2,
[-568,-1024,-7,0],[-351,-1024,-6,0]]]],[1,[2,[0,[3,[2,[4096,-3078,-27,0],[256,-121,-1,
0]],[1,[1024,-592,-5,0],[-47,-512,-3,0]]],[1,0,0,0]],[1024,-226,-1,0]],[0,[2,[1,[3,[2,
[-211,-2048,-13,0],[763,-1024,-6,0]],[-4,-1,0,0]],[-860,-1024,-5,0]],[0,-1,0,0]],[1,-2,
0,0]]]]],[1,[0,[-4096,-1881,-5,0],[2,[2,[0,[-185,-256,-2,0],[3,[1,[2,[-721,-1024,-7,0],
[-7179,-16384,-110,0]],[-841,-1024,-6,0]],[-733,-1024,-6,0]]],[0,[-1353,-2048,-13,0],
[824,-4096,-25,0]]],[-145,-256,-1,0]]],[-2,-1,0,0]]]]],[1,[0,[-1,0,0,-1],[1,[3,[2,[0,
[-1024,-711,-5,0],[2,[1,[3,[0,[-1,0,0,0],[1024,400,-1,0]],[0,[-116,-128,-1,0],[2,[-7195,
-8192,-61,0],[1,[256,9,-1,0],[16384,-3687,-90,0]]]]],[0,[-235,-256,-2,0],[3,[2,[-3666,
-4096,-29,0],[0,[-235,-4096,-39,0],[1024,-43,-3,0]]],[2,[-3107,-4096,-30,0],[-3270,
-4096,-27,0]]]]],[0,[1,[3,[2,[256,17,-1,0],[256,-3,-1,0]],[2,[-107,-128,-1,0],[0,[-107,
-128,-1,0],[8192,-118,-23,0]]]],[3,[2,[-12394,-16384,-127,0],[0,[-957,-1024,-7,0],
[16384,-567,-38,0]]],[-1953,-2048,-13,0]]],[1,[3,[16,5,0,0],[16384,3094,-15,0]],[3,
[4096,355,-6,0],[512,-28,-1,0]]]]]],[0,[2,[0,[-4,1,0,-4],[1,[3,[2,[-120,-128,-1,0],
[-12137,-16384,-125,0]],[-723,-1024,-10,-518]],[-759,-1024,-7,0]]],[0,[-1024,-694,-7,
-683],[1,[64,26,0,-21],[1024,-146,-5,-943]]]],[2,[0,[1,[3,[1024,188,-1,0],[2,[4096,-564,
-15,0],[1,0,0,0]]],[3,[1024,-147,-3,0],[1,0,0,0]]],[8,1,0,0]],[1,0,0,0]]]],[2,[0,[-4,0,
0,-3],[2,[1,[0,[-1024,-896,-7,0],[3,[2,[-1713,-2048,-15,0],[-3201,-4096,-29,0]],[-512,
-511,-3,0]]],[-256,-245,-1,0]],[1,[-119698,-131072,-789,0],[-1,-1,0,0]]]],[-4,-2,0,
-3]]],[3,[2,[0,[-256,-180,-1,0],[2,[0,[-219,-256,-2,0],[1,[3,[2,[-751,-1024,-7,0],
[-3215,-4096,-26,0]],[-2,-1,0,0]],[-843,-1024,-6,0]]],[-3933,-4096,-22,0]]],[-2,-1,0,
0]],[-4,-2,0,-1]]]],[-4,-1,0,0]]],[3,[1,[0,[0,[-1,0,0,-1],[2,[3,[1,[29,274,-1,-1024],[0,
[-1,0,0,0],[3,[2,[256,35,-1,0],[4096,1769,-2,-3823]],[2,[-256,-187,-2,-146],[4096,1694,
-2,-3821]]]]],[-5,1,0,-8]],[3,[1,[11,7,0,-16],[1024,423,0,-885]],[-4,3,0,-16]]]],[0,[3,
[2,[1,[0,[16,5,0,0],[4,1,0,0]],[0,[2,[3,[512,21,-1,0],[1,[2048,-556,-9,0],[0,[-1986,
-4096,-29,0],[256,-101,-1,0]]]],[4096,1123,-1,-2210]],[8,1,0,0]]],[1,[16,3,0,0],[1,0,0,
0]]],[1,[2,[0,[2,[64,35,0,-54],[1024,280,-1,-498]],[64,18,0,-13]],[4,1,0,-3]],[2,[0,[2,
[1,[3,[0,[4096,552,-11,-2663],[1024,75,-2,-439]],[0,0,0,-1]],[-250,-1024,-7,-448]],[0,0,
0,-1]],[1024,-239,-1,-226]],[0,0,0,-1]]]],[3,[2,[64,11,0,0],[1,0,0,0]],[64,11,0,-15]]]],
[0,[3,[0,[-1,0,0,-1],[1,[2,[0,[-1,0,0,0],[2,[-1024,-661,-6,-352],[3,[1,[-109424,-262144,
-1827,0],[-369,-1024,-7,0]],[0,0,0,-1]]]],[0,[-281,-550,-5,-1024],[698,103,-1,-1024]]],
[-4,-1,0,0]]],[0,0,0,-1]],[3,[0,[1,[2,[0,[2,[3,[1,[0,[-840,-4096,-31,0],[256,-92,-1,0]],
[-3174,-8192,-51,0]],[-553,-1024,-6,0]],[1024,-987,-6,-7]],[4096,-2699,-15,0]],[0,-1,0,
0]],[-1024,-699,-2,0]],[0,-1,0,0]],[0,0,0,-1]]]],[-1000,-631,-2,-4096]]],[3,[1,[0,[811,
499,0,-4096],[16,1,0,-15]],[0,0,0,-1]],[0,0,0,-1]]]],[-16384,-5456,-7,0]]]]]
"""

if __name__ == "__main__":
    data = polynomials()
    assert [len(p) for p in data] == [51, 300, 977, 7]
    sha = digest(data)
    print("Q5, Q7, Q9", sha, flush=True)
    assert sha == "32ecb5694b357dde96d3fa272e840a3f4de54c6485489a749e7d6c1772e9d77d"
    check_point()
    leaves, depth = verify(data, json.loads(TREE))
    assert leaves == 407 and depth == 21
    print("Exact exclusion on", leaves, "leaves with maximum depth", depth)
    print("If Q5 = Q7 = 0 and the enlarged margin is nonnegative, Q9 < 0.")
```
