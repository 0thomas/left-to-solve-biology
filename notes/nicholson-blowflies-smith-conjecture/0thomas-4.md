# Covering the Smith gap uniformly in gain

**0thomas with OpenAI Codex · 13 December 2026.** A supplement to [candidate 6223](https://github.com/0thomas/left-to-solve-biology/tree/f6ddfd284f8c1c18ece5963ffc06f49b9cb56709/evidence/nicholson-blowflies-smith-conjecture/0thomas-2) for [Nicholson's equation](https://lefttosolve.com/biology/p/nicholson-blowflies-smith-conjecture). This is a separate calculation for review. It leaves the candidate files and their exact claim unchanged.

## 1. A uniform result and a finite comparison

Let $c=K-1>1$. The gap in delay runs between
$$
 B(c)=-\log\left[c\log\frac{c^2+c}{c^2+1}\right],\qquad
 T(c)=\frac{\arccos(-1/c)}{\sqrt{c^2-1}} .
$$

There is an explicitly indexed collection of closed rational rectangles with disjoint interiors strictly inside this gap. At **each** $c>1$ it covers more than **99.99999%** of the vertical interval. The geometrical verification is finite despite both singular ends of the domain. The claim of attraction on the rectangles uses the published reduction and inequalities in Sections 2–9 of candidate 6223. Run its checker separately and read that argument. This note verifies the geometry and makes no independent claim about the dynamics.

For a finite comparison use the same upper cutoff $500\cdot2^{1000}$ as [mrcoven94's PR 461](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/461), which already observed the infinite area of the scaled strip. At the lower end stop at $1+49/4^{48}$. In this window the construction gives **3,551,132,647,424** rectangles, with total area
$$
 51.176710682182800065 < A < 51.176710682182800066 .
$$
The exact fraction is the last line of the geometry checker. Its reduced numerator, slash and denominator as ASCII without a newline have SHA-256 `3cf6d0454d3f1457bf07c81d834c6b06411920f3c8867ae0a9910dc02b938f33`. The earlier finite union has area $14.1155776696476866042147$. Even subtracting that entire amount leaves more than 37.06. On $c\ge50$ alone, subtracting the **entire** strip $1.50\le c\tau\le1.54$ through the common cutoff leaves more than 21. Indeed the strip area is $(\log 10+1000\log 2)/25$. The code bounds both logs by positive exponential sums. These are lower bounds on differences of sets and avoid counting overlaps twice.

The primary script `run_geometry.py` needs only Python 3.12 with assertions enabled. It sums polynomial sequences exactly. The rectangles are represented by formulas with explicit finite index ranges. No claim is made to have stored or visited trillions of records individually.

## 2. Moving from accurate curves to boxes

Both boundaries decrease, as shown in Section 10 of the candidate. On each slab let $u$ be the increasing affine horizontal coordinate below, and scale both delays by the same positive rational constant. Suppose the scaled boundaries have derivatives of magnitude at most $L$ and the approximating functions have absolute errors strictly less than $\delta$. Split into cells of width $1/M$ in $u$. Put the bottom at the approximate lower boundary at the **left**, plus $\delta$, and the top at the approximate upper boundary at the **right**, minus $\delta$. Undo both affine changes.

For any vertical line in the cell the sum of the two discarded lengths in scaled units is at most
$$
 L/M+4\delta .
$$
Indeed the two horizontal distances to the endpoints add to $1/M$. The estimates below make this less than $10^{-7}$ times the scaled gap. This proves positive height, strict interior containment and the claimed coverage, including common endpoints of cells. Each cell has a distinct horizontal interior.

## 3. From 1 to 50

Take $k=1,2,\ldots$, $a=49/4^k$, $c=1+au$, $1\le u\le4$ and scale both delays by $s=\max(a,\sqrt a)$. Write $r=c-1$, $D_c=c^2-1$. We have $s\le c$, $sT<4$. The derivatives in $u$ of each scaled function have magnitude at most 5 at first order and 160 at third order.

For the upper boundary differentiate
$$
 T'=-1/(cD_c)-cT/D_c,\qquad
 T''=1/(c^2D_c)+3/D_c^2+(2c^2+1)T/D_c^2 .
$$
Use $D_c\ge rc$, $a\le r\le c$. This gives $sa|T'|\le 1+4$ and $sa^3|T'''|\le 2+2+12+48+15$. In the last estimate the derivative of the coefficient of $T$ in $T''$ is $-4c(c^2+2)/D_c^3$.

For the lower boundary write $y=r/(1+c^2)$ and $G(y)=\int_0^1(1+ty)^{-1}dt$. Then
$$
 B=\log(1+c^2)-\log c-\log r-\log G(y).
$$
The first three terms together have derivative $-1/(cr)-2/[c(c^2+1)]$, bounded in magnitude by $3/(cr)$. Its second derivative in magnitude is at most $6/(cr^3)+24/c^5$ by the product rule. Differentiating $(1+c^2)y=r$ gives bounds $1/c^2,6/c^3,42/c^4$ for the first three derivatives of $y$. For the first bound use $0\le 2cr/(1+c^2)\le2$. Since $|G^{(j)}|\le j!G$, the corresponding bounds on derivatives of $\log G$ are $1,3,14$. The first derivative of $sB$ in $u$ is bounded by 4 and its third by $30+14+3\cdot3\cdot6+42=140$.

Use quadratic interpolation on panels of width $1/J$, $J=4096$, at the endpoints and midpoint. The geometry routines and their error proof are those of candidate 6223, Section 11. Round the lower enclosure of each scaled ordinate down to a multiple of $10^{-15}$. The checker requires enclosure width less than one such unit. The absolute Lagrange weights sum to at most 3. The interpolation error including this rounding is at most
$$
 160/(48J^3)+6\cdot10^{-15}
$$
by the third derivative remainder and $|t(t-1/2)(t-1)|\le1/8$ on the unit interval.

For $k>48$ keep the same scaled table as at $48$. Indeed $\sqrt a B\le\sqrt a\log(3/a)<3\cdot10^{-12}$ since $\log(1+y)\ge y/(1+y)$ gives $c\log(1+y)\ge r/(c+1)$ there. The bound increases with $a$ in this range. Also
$$
 \sqrt a T=\frac{\pi-2\arctan\sqrt{au/(2+au)}}{\sqrt{u(2+au)}}
$$
lies between $\pi/\sqrt{2u}$ and that value minus $\sqrt a+2a$. Thus the reuse costs at most $3\cdot10^{-12}$ at any point. The total error is below $\delta=10^{-10}$. Every tabulated gap exceeds 0.012. The derivative bounds and nearest knot give a lower bound 0.01 everywhere. Use $M=2^{34}$ per unit and $L=5$ in Section 2.

There are $3M$ cells in a slab. For $S=M/J$ microcells in a panel, the interpolant in local coordinates is $x+bt+gt^2$ where $b=4y-3x-z$, $g=2(x+z-2y)$ for the three sampled ordinates $x,y,z$. Six times $S$ times the sum over left or right endpoints is
$$
 6S^2x+3S(S\pm1)b+(S\pm1)(2S\pm1)g
$$
with plus at the right. Include both safety margins and multiply by the physical area factor $a/(sM)$. The first 48 slabs give the stated finite window below 50. The area of the infinitely many omitted slabs equals the area of slab 48 by the geometric series for $a/s$.

## 4. Every doubling above 50

Choose rational $C\ge50$, write $c=Cu$ with $1\le u\le2$, $z=1/c$, and scale delays by $C$. The two ordinates have the form $F(z)/u$, where
$$
 \ell(z)=-\frac{\log L(z)}z,\quad
 L(z)=\frac{\log(1+z)-\log(1+z^2)}z,\quad
 P(z)=\frac{\pi/2+\arcsin z}{\sqrt{1-z^2}} .
$$
Use $\ell$ and $P$ respectively. For coefficients of $-\log L$ equate coefficients in $L(-\log L)'=-L'$. For $P$ use $(1-z^2)P'=1+zP$. The checker rounds $\pi/2$ down to 65 decimals using Machin's identity with adjacent alternating sums. Each resulting $P_j$ is low by less than $10^{-65}$.

Both series have $\sum_j|F_j|4^{-j}\le4$. Indeed $|L_j|\le3/2$ for $j\ge1$ so $L-1$ has weighted sum at most $1/2$. Apply the logarithm series absolutely, then multiply by 4 for division by $z$. For $P$, all coefficients are at most 2. Consequently a tail starting at $n$ on $0\le z\le1/50$ is bounded by $4(4/50)^n$. For the first and second $u$ derivatives multiply each summand by $j+1$ and $(j+1)(j+2)$ respectively and drop the additional inverse powers of $u$. For $n=40$ each weighted geometric factor decreases thereafter. The code checks $P-\ell>0.07$ using the favorable linear term and the absolute remainder. It also checks derivative bounds $1.7$ and $4$. Thus the scaled gap exceeds 0.035.

Use $J=2^{16}$ equal panels, with **linear** interpolation. At each knot round each coefficient of degree 0 through 10 in $q=50/C$ down to a multiple of $10^{-15}$. Before rounding the coefficients are $F_j/(50^j u^{j+1})$. The total error at knots is below $4\cdot10^{-12}$. The secant error adds at most $4/(8J^2)$. Take $\delta=1.25\cdot10^{-10}$, $M=2^{30}$ and $L=1.7$ in Section 2.

The physical area factor per microcell is $1/M$. A panel with endpoint ordinates $x,y$ has right sum $((S-1)x+(S+1)y)/2$ for $S=M/J$. Interchange the weights for a left sum. The exact slab area is therefore a polynomial in $q$ of degree at most ten. Each term sums geometrically when $C$ doubles, with the constant term counted once per slab. For the common cutoff take $C=50,100,200$, then the first quarter of the slab at 400, then $500\cdot2^j$ for $0\le j<1000$. This aligns the union without gaps in gain or overlaps of positive area. Continuing those doublings gives the uniform result.

## 5. Area growth and separate checks

With $g_j=P_j-\ell_j$ using the exact coefficients, the actual area up to $X\ge50$ is
$$
 \frac{\pi-3}{2}\log X+b-\sum_{j=1}^{39}\frac{g_j}{j X^j}+E(X),
 \qquad |E(X)|\le 8(4/X)^{40}/40 .
$$
This follows by integrating the absolutely convergent series for $c(T-B)(c)$ in $\log c$. Set $X=50$ to recover $b=1.66446591412093349141569448809514$ within $5\cdot10^{-33}$ using the [two previous quadratures](https://github.com/0thomas/left-to-solve-biology/blob/73ff13b221ceeb197ee2dc09ede5d79087b1de51/notes/nicholson-blowflies-smith-conjecture/0thomas-2.md). Thus total area alone depends strongly on the cutoff.

The additional calculations use python-flint 0.9.0. They directly enclose all 1,179,696 pairs of knot values in Section 3, check each area by Simpson's formula with a trapezoid correction, reconstruct the two power series independently, and integrate the exact gap in log gain from 50 to 51200. On $1<c\le50$ the **finite** 48-slab union covers about 99.99999987357% of the entire area. Using ten ordinary doublings from 50, coverage on $1<c\le51200$ is about 99.99999950194%. This last calculation is a separate truncation using slabs based at 50. All calculations here are by the author and await outside review.

The geometry builds on the rational-box constructions of TheBeems, woud420, rahmanyoonus, mrcoven94 and the proofs credited in candidate 6223. Offered under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## 6. Reproduction

The first script is self-contained. Run the following in a fresh directory, with ordinary Python 3.12 and no optimization flag.

```bash
python3 -I run_geometry.py > matched.log
python3 -I run_geometry.py small 1 0
python3 -I run_geometry.py 1003 1073741823
```

The first command reports the exact total and its digest. The other commands print endpoints in the order left, right, bottom, top. For the finite lower family use `small k n` with $1\le k\le48$ and $0\le n<3\cdot2^{34}$. Higher indices $k$ use the rescaled template for the infinite extension. Above 50 use `k n` with $k=0,1,2,3$ for the four initial pieces followed by $4\le k\le1003$ for the doublings based at 500. The range is $0\le n<2^{30}$ except at $k=3$ where it stops at $2^{28}$ exclusively.

For separate calculations save the four additional files together. The final two require python-flint 0.9.0. The output of `tail.py` concerns the ten ordinary doublings starting at 50. Its total is different from the comparison with PR 461.

```bash
python3 -I middle.py > middle.log
python3 -I tail.py > tail.log
python3 audit.py
python3 audit_middle.py
```

Both primary geometry calculations and the combined single-file checker were run offline on one core. The two individual programs reproduce the separate log files. The combined run took about 48 seconds including container overhead. To check the attraction inequalities in the same project environment run the published candidate 6223 program separately. Its computational and analytical assumptions remain necessary.

### run_geometry.py

```python
"""Rational rectangles at the gain cutoff of PR 461.
Python 3.12. This computes geometry. Invoke the separate candidate 6223
to check the inequalities used in the dynamical argument.
With k n, print a tail rectangle. With small k n, print a middle rectangle.
"""

from types import SimpleNamespace


def make_middle():
    """Compressed rational Smith boxes, 1<c<=50. Python 3.12 standard library.
    Invoke without arguments for verification and area or give k,n for one box.
    The dynamical proof is in candidate 6223. Its geometry primitives are included.
    """

    from fractions import Fraction as Q
    import sys, json
    from math import isqrt

    if not __debug__:
        raise RuntimeError("Enable assertions")

    def up(x, y):
        return -(-x // y)

    GEOM = 10**54

    def log_ratio(v, w, n):
        """Integer enclosure of 2*atanh(v/w) on [0,1/3]."""
        Z = GEOM
        assert 0 <= 3 * v <= w and w > 0
        z = v * Z // w
        t = z * z // Z
        p = z
        a = 0
        for j in range(1, 2 * n, 2):
            a += p // j
            p = p * t // Z
        # In grid units the errors in t,p are <=2,<=3, respectively.
        # Bound the tail before the factor two by 2*(p+3).
        return 2 * a, 2 * (a + 4 * n + 2 * (p + 3))

    LN_TWO = log_ratio(1, 3, 44)

    def tauL(a, b):
        # c=a/b. Compute L(c)=c log(1+(c-1)/(c^2+1)).
        Z = GEOM
        v = (a - b) * b
        l, h = log_ratio(v, 2 * (a * a + b * b) + v, 26)
        l = a * l // b
        h = up(a * h, b)
        assert 0 < l <= h < Z
        k = 0
        while 2 * l <= Z:
            k += 1
            l *= 2
            h *= 2
        # -log(L) = k log(2) - log(l/Z) + log(l/h_actual)
        low, high = log_ratio(Z - l, Z + l, 22)
        low += k * LN_TWO[0]
        high += k * LN_TWO[1]
        return low - up(Z * (h - l), l), high

    def geom_atan(z):
        Z = GEOM
        assert 0 <= z <= Z // 2
        t = z * z // Z
        p = z
        a = 0
        for j in range(1, 50, 4):
            a += p // j
            p = p * t // Z
            a -= p // (j + 2)
            p = p * t // Z
        return a - 156, a + 156 + p // 53 + 1

    def gpi():
        Z = GEOM

        # Machin with longer sums
        def at(k):
            a = sum(
                Z // ((4 * j + 1) * k ** (4 * j + 1))
                - Z // ((4 * j + 3) * k ** (4 * j + 3))
                for j in range(14)
            )
            return a - 28, a + 28 + up(Z, 57 * k**57)

        u, v = at(5)
        x, y = at(239)
        return 16 * u - 4 * y, 16 * v - 4 * x

    GPI = gpi()

    def hopf(a, b):
        Z = GEOM
        x = isqrt((a - b) * Z * Z // (a + b))
        lo, hi = GPI
        if 2 * x <= Z:
            u, v = geom_atan(x)
            l, h = lo - 2 * (v + 1), hi - 2 * u
        else:
            z = (Z - x) * Z // (Z + x)
            u, v = geom_atan(z)
            l, h = lo // 2 + 2 * (u - 2), up(hi, 2) + 2 * (v + 1)
        w = isqrt((a - b) * (a + b) * Z * Z // (b * b))
        assert w > 0 and l > 0
        return l * Z // (w + 1), up(h * Z, w)

    J, S, D, PAD = 4096, 2**22, 10**15, 10**5
    M = J * S
    LAST = 48

    def scale(k):
        A = Q(49, 4**k)
        return A, max(A, Q(7, 2**k))

    def grid(k):
        A, s = scale(k)
        W = s.numerator * D
        V = s.denominator * GEOM

        def ordinate(t):
            lo, hi = t
            assert W * (hi - lo) < V
            return W * lo // V

        def point(i):
            # c=1+(49/4**k)(1+i/(2J)).
            b = 4**k * (2 * J)
            a = b + 49 * (2 * J + i)
            low = ordinate(tauL(a, b))
            high = ordinate(hopf(a, b))
            assert high - low > 12 * D // 1000
            return low, high

        return point

    def panel_sum(x, y, z, sign):
        # 6*S times the unscaled sum. sign=1 for right endpoints.
        b = 4 * y - 3 * x - z
        g = 2 * (x + z - 2 * y)
        return 6 * S * S * x + 3 * S * (S + sign) * b + (S + sign) * (2 * S + sign) * g

    def slab(k):
        pt = grid(k)
        x, X = pt(0)
        tot = 0
        for i in range(3 * J):
            y, Y = pt(2 * i + 1)
            z, Z = pt(2 * i + 2)
            tot += panel_sum(X, Y, Z, 1) - panel_sum(x, y, z, -1) - 12 * S * S * PAD
            x, X = z, Z
        return Q(tot, 6 * S * M * D)

    def box(k, n):
        assert k >= 1 and 0 <= n < 3 * M
        A, s = scale(k)
        pt = grid(min(k, LAST))
        i, r = divmod(n, S)

        def eye(x, y, z, j, delta):
            t = Q(j, S)
            return (x + t * ((4 * y - 3 * x - z) + t * 2 * (x + z - 2 * y)) + delta) / (
                D * s
            )

        x, X = pt(2 * i)
        y, Y = pt(2 * i + 1)
        z, Z = pt(2 * i + 2)
        a = 1 + A * (1 + Q(n, M))
        b = a + A / M
        l = eye(x, y, z, r, PAD)
        h = eye(X, Y, Z, r + 1, -PAD)
        assert a < b and 0 < l < h
        return a, b, l, h

    def main():
        if len(sys.argv) > 1:
            print(*box(*map(int, sys.argv[1:])))
            return
        assert 4 + 2 + 12 + 48 + 15 <= 160 and 30 + 14 + 3 * 3 * 6 + 42 <= 160
        # sqrt(A)*log(3/A) <= 7*96/2**48, since 3/A<2**96 at k=48.
        assert Q(7 * 96, 2**48) < Q(3, 10**12)
        assert Q(12, 1000) - Q(10, 2 * J) - Q(1, 10**10) > Q(1, 100)
        assert Q(160, 48 * J**3) + Q(6, D) + Q(3, 10**12) < Q(PAD, D)
        loss = Q(5, M) + Q(4 * PAD, D)
        assert loss * 10**7 < Q(1, 100)
        print("Maximum relative loss strictly below", loss * 100)
        total = 0
        for k in range(1, LAST + 1):
            A, s = scale(k)
            part = slab(k) * A / s
            total += part
            print("Slab", k, "area", part, flush=True)
        print("Finite rectangles", 3 * M * LAST, "on 1+49/4**48 to 50")
        print("Area, including all smaller slabs", total + part)
        print(json.dumps({"interval": [str(total)] * 2}))
        return total

    return SimpleNamespace(**locals())


middle = make_middle()


def make_tail():
    """Exact large-gain Smith gap calculation. Standard library only.
    Use 'python3 -I tail.py', optionally followed by slab index and cell index.
    The dynamical step is the separate argument in candidate 6223.
    """

    import json
    import sys
    from fractions import Fraction as Q

    if not __debug__:
        raise RuntimeError("Enable assertions")

    J, S, D = 2**16, 2**14, 10**15
    M = J * S
    DELTA = 125_000  # units 1/D
    N, T = 40, 10
    a = Q(1, 50)
    rho = 4 * a

    def angle(x):
        # Alternating terms for arctan(1/x). 64 terms end with a subtraction.
        v = sum(Q((-1) ** j, (2 * j + 1) * x ** (2 * j + 1)) for j in range(64))
        return v, v + Q(1, 129 * x**129)

    def series():
        # u is pi/2 rounded down with an explicit error.
        l, h = angle(5)
        L, H = angle(239)
        u = (8 * l - 2 * H) * 10**65 // 1
        u = Q(u, 10**65)
        err = Q(1, 10**65)
        assert u < 8 * l - 2 * H < 8 * h - 2 * L < u + err
        p = [u, Q(1)]
        for j in range(2, N):
            p.append((j - 1) * p[j - 2] / j)
        L = [
            Q((-1) ** j - (2 * (-1) ** ((j - 1) // 2) if j % 2 else 0), j + 1)
            for j in range(N + 1)
        ]
        A = [Q(0)]
        for j in range(1, N + 1):
            A.append(-L[j] - sum((k * A[k] * L[j - k] for k in range(1, j)), Q(0)) / j)
        ell = A[1:]
        assert p[1] == 1 and ell[:2] == [Q(3, 2), Q(19, 24)]
        return ell, p, err

    ell, p, err = series()

    def check():
        # Sum |coefficient| / 4**j at most 4 for each boundary.
        assert 4 * rho ** (T + 1) + 2 * err + Q(T + 1, D) < Q(4, 10**12)
        z = (
            p[0]
            - ell[0]
            - sum(abs(p[j] - ell[j]) * a**j for j in range(2, N))
            - 8 * rho**N
        )
        assert z > Q(7, 100) and p[1] > ell[1]
        for coeff in (ell, p):
            for r, cap in enumerate((Q(17, 10), Q(17, 10), Q(4))):

                def factor(j):
                    return (1, j + 1, (j + 1) * (j + 2))[r]

                assert rho * (N + 3) < N + 1
                rest = sum(
                    factor(j) * (abs(coeff[j]) + err) * a**j for j in range(1, N)
                )
                rest += 4 * factor(N) * rho**N
                assert factor(0) * coeff[0] > rest
                assert factor(0) * (coeff[0] + err) + rest < cap
        pad = Q(DELTA, D)
        assert Q(4, 10**12) + Q(1, 2 * J**2) < pad
        # Positive margins on both sides, loss per vertical line.
        missed = Q(17, 10 * M) + 4 * pad
        assert missed < Q(7, 200 * 10**7)
        print("Maximum relative loss strictly below", missed * Q(200, 7))
        print("Each slab has", M, "rectangles.")

    def knot(i):
        # Columns are q=50/C coefficients scaled by D and rounded down.
        assert 0 <= i <= J
        den = J + i
        x, y = D * J, den
        row = []
        for j in range(T + 1):
            row.append(
                tuple(c[j].numerator * x // (c[j].denominator * y) for c in (ell, p))
            )
            x *= J
            y *= 50 * den
        return row

    def area_vector():
        # Twice the sum over the M microcells, in units of 1/D.
        totals = [0] * (T + 1)
        left = knot(0)
        for i in range(J):
            right = knot(i + 1)
            for j, ((l, p0), (r, p1)) in enumerate(zip(left, right)):
                totals[j] += (S - 1) * p0 + (S + 1) * p1 - (S + 1) * l - (S - 1) * r
            left = right
        totals[0] -= 4 * DELTA * M
        return totals

    def sum_slabs(totals, k):
        assert k >= 1
        area = totals[0] * k
        for j in range(1, T + 1):
            r = Q(1, 2**j)
            area += totals[j] * (1 - r**k) / (1 - r)
        return area / (2 * M * D)

    def box(k, n):
        assert k >= 0 and 0 <= n < M
        C = 50 * 2**k
        i, r = divmod(n, S)
        l, h = knot(i), knot(i + 1)

        def value(column, u, sign):
            result = Q(0)
            for j in reversed(range(T + 1)):
                result = result / 2**k + (S - u) * l[j][column] + u * h[j][column]
            return (result + sign * S * DELTA) / (S * C * D)

        ans = (
            Q(C * (M + n), M),
            Q(C * (M + n + 1), M),
            value(0, r, 1),
            value(1, r + 1, -1),
        )
        assert ans[0] < ans[1] and 0 < ans[2] < ans[3]
        return ans

    def main():
        check()
        if len(sys.argv) > 1:
            k, n = map(int, sys.argv[1:])
            print("c-left c-right tau-bottom tau-top")
            print(*box(k, n))
            return
        totals = area_vector()
        print("Area coefficient numerators", totals)
        print("Common denominator", 2 * M * D)
        assert totals[0] * 1000 > 49 * 2 * M * D
        for k in (1, 10, 100):
            v = sum_slabs(totals, k)
            print(
                k,
                "slabs,",
                M * k,
                "boxes, area times 10^16 rounded down",
                v * 10**16 // 1,
            )
        result = sum_slabs(totals, 10)
        print(json.dumps({"interval": [str(result)] * 2}))

    return SimpleNamespace(**locals())


tail = make_tail()

from fractions import Fraction as Q
import hashlib, sys, json


if not __debug__:
    raise RuntimeError("Enable assertions")


def weights(length):
    # Composite trapezoid for the secants and signed endpoint corrections.
    vals = [0] * (tail.T + 1)
    first = tail.knot(0)
    for i in range(length + 1):
        last = tail.knot(i)
        for j, (l, p) in enumerate(last):
            vals[j] += (p - l) * (1 if i in (0, length) else 2) * tail.S
    for j in range(len(vals)):
        vals[j] += sum(last[j]) - sum(first[j])
    vals[0] -= 4 * tail.DELTA * tail.S * length
    return vals


def getbox(k, n):
    assert 0 <= k <= 1003
    if k == 3:
        assert n < tail.M // 4
    if k < 4:
        return tail.box(k, n)
    assert 0 <= n < tail.M
    C = 500 * 2 ** (k - 4)
    i, r = divmod(n, tail.S)

    def value(j, m, sign):
        def at(t):
            return sum(Q(v[j], (C // 50) ** a) for a, v in enumerate(tail.knot(t)))

        return ((tail.S - m) * at(i) + m * at(i + 1) + sign * tail.S * tail.DELTA) / (
            tail.S * C * tail.D
        )

    return (
        Q(C * (tail.M + n), tail.M),
        Q(C * (tail.M + n + 1), tail.M),
        value(0, r, 1),
        value(1, r + 1, -1),
    )


def fixed(areas):
    t = tail.area_vector()
    assert t == weights(tail.J)
    v = weights(tail.J // 4)
    bot = sum(areas, Q(0))
    head = tail.sum_slabs(t, 3) + sum(Q(x, 8**j) for j, x in enumerate(v)) / (
        2 * tail.M * tail.D
    )
    large = tail.sum_slabs([Q(x, 10**j) for j, x in enumerate(t)], 1000)
    # Bound the excess over the whole scaled band 1.5 <= c*tau <= 1.54.
    # log 2 < 0.694 and log 10 < 2.303 by the positive exponential series.
    from math import factorial

    for a, b in [(Q(694, 1000), 2), (Q(2303, 1000), 10)]:
        assert sum(a**j / factorial(j) for j in range(21)) > b
    assert head + large - Q(1, 25) * (694 + Q(2303, 1000)) > 21
    return bot, head, large


def main():
    if len(sys.argv) == 4 and sys.argv[1] == "small":
        print(*middle.box(*map(int, sys.argv[2:])))
        return
    if len(sys.argv) > 1:
        print(*getbox(*map(int, sys.argv[1:])))
        return
    tail.check()
    vals = fixed([middle.main()])
    result = sum(vals)
    count = 48 * 3 * middle.M + 1003 * tail.M + tail.M // 4
    print("Combined count", count)
    for v in [*vals, result, result - Q("14.1155776696476866042147")]:
        print("Floor of area times 10^18", v * 10**18 // 1)
    print(
        "SHA256 of fraction without newline",
        hashlib.sha256(str(result).encode()).hexdigest(),
    )
    print(json.dumps({"interval": [str(result)] * 2}))


if __name__ == "__main__":
    main()
```

### middle.py

```python
"""Compressed rational Smith boxes, 1<c<=50. Python 3.12 standard library.
Invoke without arguments for verification and area or give k,n for one box.
The dynamical proof is in candidate 6223. Its geometry primitives are included.
"""

from fractions import Fraction as Q
import sys, json
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")


def up(x, y):
    return -(-x // y)


GEOM = 10**54


def log_ratio(v, w, n):
    """Integer enclosure of 2*atanh(v/w) on [0,1/3]."""
    Z = GEOM
    assert 0 <= 3 * v <= w and w > 0
    z = v * Z // w
    t = z * z // Z
    p = z
    a = 0
    for j in range(1, 2 * n, 2):
        a += p // j
        p = p * t // Z
    # In grid units the errors in t,p are <=2,<=3, respectively.
    # Bound the tail before the factor two by 2*(p+3).
    return 2 * a, 2 * (a + 4 * n + 2 * (p + 3))


LN_TWO = log_ratio(1, 3, 44)


def tauL(a, b):
    # c=a/b. Compute L(c)=c log(1+(c-1)/(c^2+1)).
    Z = GEOM
    v = (a - b) * b
    l, h = log_ratio(v, 2 * (a * a + b * b) + v, 26)
    l = a * l // b
    h = up(a * h, b)
    assert 0 < l <= h < Z
    k = 0
    while 2 * l <= Z:
        k += 1
        l *= 2
        h *= 2
    # -log(L) = k log(2) - log(l/Z) + log(l/h_actual)
    low, high = log_ratio(Z - l, Z + l, 22)
    low += k * LN_TWO[0]
    high += k * LN_TWO[1]
    return low - up(Z * (h - l), l), high


def geom_atan(z):
    Z = GEOM
    assert 0 <= z <= Z // 2
    t = z * z // Z
    p = z
    a = 0
    for j in range(1, 50, 4):
        a += p // j
        p = p * t // Z
        a -= p // (j + 2)
        p = p * t // Z
    return a - 156, a + 156 + p // 53 + 1


def gpi():
    Z = GEOM

    # Machin with longer sums
    def at(k):
        a = sum(
            Z // ((4 * j + 1) * k ** (4 * j + 1))
            - Z // ((4 * j + 3) * k ** (4 * j + 3))
            for j in range(14)
        )
        return a - 28, a + 28 + up(Z, 57 * k**57)

    u, v = at(5)
    x, y = at(239)
    return 16 * u - 4 * y, 16 * v - 4 * x


GPI = gpi()


def hopf(a, b):
    Z = GEOM
    x = isqrt((a - b) * Z * Z // (a + b))
    lo, hi = GPI
    if 2 * x <= Z:
        u, v = geom_atan(x)
        l, h = lo - 2 * (v + 1), hi - 2 * u
    else:
        z = (Z - x) * Z // (Z + x)
        u, v = geom_atan(z)
        l, h = lo // 2 + 2 * (u - 2), up(hi, 2) + 2 * (v + 1)
    w = isqrt((a - b) * (a + b) * Z * Z // (b * b))
    assert w > 0 and l > 0
    return l * Z // (w + 1), up(h * Z, w)


J, S, D, PAD = 4096, 2**22, 10**15, 10**5
M = J * S
LAST = 48


def scale(k):
    A = Q(49, 4**k)
    return A, max(A, Q(7, 2**k))


def grid(k):
    A, s = scale(k)
    W = s.numerator * D
    V = s.denominator * GEOM

    def ordinate(t):
        lo, hi = t
        assert W * (hi - lo) < V
        return W * lo // V

    def point(i):
        # c=1+(49/4**k)(1+i/(2J)).
        b = 4**k * (2 * J)
        a = b + 49 * (2 * J + i)
        low = ordinate(tauL(a, b))
        high = ordinate(hopf(a, b))
        assert high - low > 12 * D // 1000
        return low, high

    return point


def panel_sum(x, y, z, sign):
    # 6*S times the unscaled sum. sign=1 for right endpoints.
    b = 4 * y - 3 * x - z
    g = 2 * (x + z - 2 * y)
    return 6 * S * S * x + 3 * S * (S + sign) * b + (S + sign) * (2 * S + sign) * g


def slab(k):
    pt = grid(k)
    x, X = pt(0)
    tot = 0
    for i in range(3 * J):
        y, Y = pt(2 * i + 1)
        z, Z = pt(2 * i + 2)
        tot += panel_sum(X, Y, Z, 1) - panel_sum(x, y, z, -1) - 12 * S * S * PAD
        x, X = z, Z
    return Q(tot, 6 * S * M * D)


def box(k, n):
    assert k >= 1 and 0 <= n < 3 * M
    A, s = scale(k)
    pt = grid(min(k, LAST))
    i, r = divmod(n, S)

    def eye(x, y, z, j, delta):
        t = Q(j, S)
        return (x + t * ((4 * y - 3 * x - z) + t * 2 * (x + z - 2 * y)) + delta) / (
            D * s
        )

    x, X = pt(2 * i)
    y, Y = pt(2 * i + 1)
    z, Z = pt(2 * i + 2)
    a = 1 + A * (1 + Q(n, M))
    b = a + A / M
    l = eye(x, y, z, r, PAD)
    h = eye(X, Y, Z, r + 1, -PAD)
    assert a < b and 0 < l < h
    return a, b, l, h


def main():
    if len(sys.argv) > 1:
        print(*box(*map(int, sys.argv[1:])))
        return
    assert 4 + 2 + 12 + 48 + 15 <= 160 and 30 + 14 + 3 * 3 * 6 + 42 <= 160
    # sqrt(A)*log(3/A) <= 7*96/2**48, since 3/A<2**96 at k=48.
    assert Q(7 * 96, 2**48) < Q(3, 10**12)
    assert Q(12, 1000) - Q(10, 2 * J) - Q(1, 10**10) > Q(1, 100)
    assert Q(160, 48 * J**3) + Q(6, D) + Q(3, 10**12) < Q(PAD, D)
    loss = Q(5, M) + Q(4 * PAD, D)
    assert loss * 10**7 < Q(1, 100)
    print("Maximum relative loss strictly below", loss * 100)
    total = 0
    for k in range(1, LAST + 1):
        A, s = scale(k)
        part = slab(k) * A / s
        total += part
        print("Slab", k, "area", part, flush=True)
    print("Finite rectangles", 3 * M * LAST, "on 1+49/4**48 to 50")
    print("Area, including all smaller slabs", total + part)
    print(json.dumps({"interval": [str(total)] * 2}))


if __name__ == "__main__":
    main()
```

### tail.py

```python
"""Exact large-gain Smith gap calculation. Standard library only.
Use 'python3 -I tail.py', optionally followed by slab index and cell index.
The dynamical step is the separate argument in candidate 6223.
"""

import json
import sys
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")

J, S, D = 2**16, 2**14, 10**15
M = J * S
DELTA = 125_000  # units 1/D
N, T = 40, 10
a = Q(1, 50)
rho = 4 * a


def angle(x):
    # Alternating terms for arctan(1/x). 64 terms end with a subtraction.
    v = sum(Q((-1) ** j, (2 * j + 1) * x ** (2 * j + 1)) for j in range(64))
    return v, v + Q(1, 129 * x**129)


def series():
    # u is pi/2 rounded down with an explicit error.
    l, h = angle(5)
    L, H = angle(239)
    u = (8 * l - 2 * H) * 10**65 // 1
    u = Q(u, 10**65)
    err = Q(1, 10**65)
    assert u < 8 * l - 2 * H < 8 * h - 2 * L < u + err
    p = [u, Q(1)]
    for j in range(2, N):
        p.append((j - 1) * p[j - 2] / j)
    L = [
        Q((-1) ** j - (2 * (-1) ** ((j - 1) // 2) if j % 2 else 0), j + 1)
        for j in range(N + 1)
    ]
    A = [Q(0)]
    for j in range(1, N + 1):
        A.append(-L[j] - sum((k * A[k] * L[j - k] for k in range(1, j)), Q(0)) / j)
    ell = A[1:]
    assert p[1] == 1 and ell[:2] == [Q(3, 2), Q(19, 24)]
    return ell, p, err


ell, p, err = series()


def check():
    # Sum |coefficient| / 4**j at most 4 for each boundary.
    assert 4 * rho ** (T + 1) + 2 * err + Q(T + 1, D) < Q(4, 10**12)
    z = p[0] - ell[0] - sum(abs(p[j] - ell[j]) * a**j for j in range(2, N)) - 8 * rho**N
    assert z > Q(7, 100) and p[1] > ell[1]
    for coeff in (ell, p):
        for r, cap in enumerate((Q(17, 10), Q(17, 10), Q(4))):

            def factor(j):
                return (1, j + 1, (j + 1) * (j + 2))[r]

            assert rho * (N + 3) < N + 1
            rest = sum(factor(j) * (abs(coeff[j]) + err) * a**j for j in range(1, N))
            rest += 4 * factor(N) * rho**N
            assert factor(0) * coeff[0] > rest
            assert factor(0) * (coeff[0] + err) + rest < cap
    pad = Q(DELTA, D)
    assert Q(4, 10**12) + Q(1, 2 * J**2) < pad
    # Positive margins on both sides, loss per vertical line.
    missed = Q(17, 10 * M) + 4 * pad
    assert missed < Q(7, 200 * 10**7)
    print("Maximum relative loss strictly below", missed * Q(200, 7))
    print("Each slab has", M, "rectangles.")


def knot(i):
    # Columns are q=50/C coefficients scaled by D and rounded down.
    assert 0 <= i <= J
    den = J + i
    x, y = D * J, den
    row = []
    for j in range(T + 1):
        row.append(
            tuple(c[j].numerator * x // (c[j].denominator * y) for c in (ell, p))
        )
        x *= J
        y *= 50 * den
    return row


def area_vector():
    # Twice the sum over the M microcells, in units of 1/D.
    totals = [0] * (T + 1)
    left = knot(0)
    for i in range(J):
        right = knot(i + 1)
        for j, ((l, p0), (r, p1)) in enumerate(zip(left, right)):
            totals[j] += (S - 1) * p0 + (S + 1) * p1 - (S + 1) * l - (S - 1) * r
        left = right
    totals[0] -= 4 * DELTA * M
    return totals


def sum_slabs(totals, k):
    assert k >= 1
    area = totals[0] * k
    for j in range(1, T + 1):
        r = Q(1, 2**j)
        area += totals[j] * (1 - r**k) / (1 - r)
    return area / (2 * M * D)


def box(k, n):
    assert k >= 0 and 0 <= n < M
    C = 50 * 2**k
    i, r = divmod(n, S)
    l, h = knot(i), knot(i + 1)

    def value(column, u, sign):
        result = Q(0)
        for j in reversed(range(T + 1)):
            result = result / 2**k + (S - u) * l[j][column] + u * h[j][column]
        return (result + sign * S * DELTA) / (S * C * D)

    ans = (
        Q(C * (M + n), M),
        Q(C * (M + n + 1), M),
        value(0, r, 1),
        value(1, r + 1, -1),
    )
    assert ans[0] < ans[1] and 0 < ans[2] < ans[3]
    return ans


def main():
    check()
    if len(sys.argv) > 1:
        k, n = map(int, sys.argv[1:])
        print("c-left c-right tau-bottom tau-top")
        print(*box(k, n))
        return
    totals = area_vector()
    print("Area coefficient numerators", totals)
    print("Common denominator", 2 * M * D)
    assert totals[0] * 1000 > 49 * 2 * M * D
    for k in (1, 10, 100):
        v = sum_slabs(totals, k)
        print(
            k, "slabs,", M * k, "boxes, area times 10^16 rounded down", v * 10**16 // 1
        )
    result = sum_slabs(totals, 10)
    print(json.dumps({"interval": [str(result)] * 2}))


if __name__ == "__main__":
    main()
```

### audit.py

```python
"""Independent FLINT power series and trapezoid check.
python-flint 0.9.0. No imports from tail.py. Uses the adjacent log(s).
"""

from pathlib import Path
import ast, json
from fractions import Fraction
from flint import fmpq_series as S, arb as A, fmpq as Q, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 420
ctx.cap = 48
x = S([0, 1])
half = Q(((A.pi() / 2) * 10**65).floor().unique_fmpz(), 10**65)
w = -(((1 + x).log() - (1 + x * x).log()) / x).log() / x
p = (half + x.asin()) / (1 - x * x).sqrt()
N, U, D = 65536, 16384, 10**15
expected = Path(__file__).with_name("tail.log").read_text().splitlines()
numerators = ast.literal_eval(
    next(t.split("numerators ")[1] for t in expected if "numerators " in t)
)
den = 2 * N * U * D
assert len(numerators) == 11


def point(col, i, j):
    v = col[j] * D * Q(N, N + i) ** (j + 1) / 50**j
    return int(v.numerator // v.denominator)


def area(col, j, upper):
    a = point(col, 0, j)
    b = point(col, N, j)
    twice = a + b + 2 * sum(point(col, i, j) for i in range(1, N))
    # Composite trapezoid plus endpoint correction for right/left Riemann sums.
    return twice * U + ((b - a) if upper else (a - b))


for j in range(11):
    n = area(p, j, True) - area(w, j, False)
    if j == 0:
        n -= den // 4000000000
    assert n == numerators[j]
areas = [
    sum(Fraction(n, den * 2 ** (j * k)) for j, n in enumerate(numerators))
    for k in range(10)
]
assert all(Fraction(49, 1000) < r < Fraction(52, 1000) for r in areas)
val = str(sum(areas))
assert json.loads(expected[-1]) == dict(interval=[val, val])
print("All 11 exact coefficients and the ten-slab area verified independently.")
# Compare cell heights with the two transcendental functions at all knots
# for two extreme slabs. The main calculation covers all slabs.
for k in (0, 9):
    C = 50 * 2**k
    largest = A(0)
    for i in range(N + 1):
        inv = A(N) / (N + i)
        z = inv / C
        truth = (
            (-(((1 + z).log() - (1 + z * z).log()) / z).log() / z) * inv,
            (-z).acos() / (1 - z * z).sqrt() * inv,
        )
        for actual, col in zip(truth, (w, p)):
            approx = sum(A(point(col, i, j)) / 2 ** (k * j) for j in range(11)) / D
            assert abs(approx - actual) < A(4) / 10**12
            largest = largest.max(abs(approx - actual))
    print("Slab", k, "all knots, max ordinate error", largest.str(12))


def integral(C):
    val = sum(A(p[j] - w[j]) / (j * C**j) for j in range(1, 40))
    tol = 8 * (A(4) / C) ** 40 / 40 + A(10) ** -64
    return val + tol.union(-tol)


# Independent area by integrating in log gain.
from flint import acb as B

i = B(0, 1)


def f(t, analytic):
    z = (-t).exp() / 50
    v = (1 - z * z).sqrt(analytic=analytic)
    phi = A.pi() / 2 + (
        (v + i * z).log(analytic=analytic) - (v - i * z).log(analytic=analytic)
    ) / (2 * i)
    l = ((1 + z).log(analytic=analytic) - (1 + z * z).log(analytic=analytic)) / z
    return phi / v + l.log(analytic=analytic) / z


g0 = (A.pi() - 3) / 2
tot = A(0)
for k in range(10):
    a = k * A(2).log()
    b = (k + 1) * A(2).log()
    q = B.integral(f, a, b, abs_tol=A(2) ** -146, rel_tol=A(2) ** -146)
    C = 50 * 2**k
    est = g0 * A(2).log() + integral(C) - integral(2 * C)
    assert q.is_finite() and q.imag.contains(0) and q.real.overlaps(est)
    assert q.rad() < A(10) ** -38
    tot += q.real.intersection(est)
print("50 to 51200, actual gap area", tot.str(39))
percent = A(Q(sum(areas).numerator, sum(areas).denominator)) / tot * 100
assert 100 > percent > A(9999999) / 100000
print("Percent covered by the ten slabs", percent.str(33))
# Use the earlier two-substitution enclosure for 1<c<=50.
base = A("1.937172226473526840271752117488267 +/- 7e-34")
constant = base - g0 * A(50).log() + integral(50)
print("Renormalized constant using the earlier area", constant.str(34))
print(
    "Asymptotic percentage in a doubling interval",
    (A(numerators[0]) / den / (g0 * A(2).log()) * 100).str(33),
)
```

### audit_middle.py

```python
"""Verify every integer in the middle interpolation by direct Arb evaluation.
Also recompute the areas by Simpson's formula and the trapezoid correction.
Requires python-flint 0.9.0 and middle.py plus the logs in this directory.
"""

from pathlib import Path
import json
from fractions import Fraction as Q
from flint import arb as A, ctx
import middle

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 330
J, S, D = 4096, 2**22, 10**15
expected = Path("middle.log").read_text().splitlines()
total = Q(0)
smallest = 10 * D


def area(data, right):
    x = data[0] + data[-1] + 2 * sum(data[2:-1:2])
    y = sum(data[1::2])
    simpson = Q(x + 4 * y, 6)
    trapezoid = simpson + Q(x - 2 * y, 3 * S * S)
    return (trapezoid + Q((1 if right else -1) * (data[-1] - data[0]), 2 * S)) / (J * D)


for k in range(1, 49):
    pt = middle.grid(k)
    a = Q(49, 4**k)
    s = max(a, Q(7, 2**k))
    r = A(a.numerator) / a.denominator
    mult = A(D * s.numerator) / s.denominator
    low = []
    high = []
    for i in range(6 * J + 1):
        m = r * (1 + A(i) / (2 * J))
        c = 1 + m
        l, h = pt(i)
        l0 = -mult * (c * (1 + m / (1 + c * c)).log()).log()
        h0 = mult * (-1 / c).acos() / (c * c - 1).sqrt()
        assert l0 >= l and l0 < l + 2 and h0 >= h and h0 < h + 2
        low.append(l)
        high.append(h)
        smallest = min(smallest, h - l)
    piece = (area(high, True) - area(low, False) - Q(6, 10**10)) * a / s
    assert piece == Q(expected[k].split()[-1])
    total += piece
    if k % 8 == 0:
        print("Completed", k, "slabs")
assert total + piece == Q(expected[-2].split()[-1])
assert json.loads(expected[-1]) == dict(interval=[str(total)] * 2)
print(
    "Direct evaluation checked",
    48 * (6 * J + 1),
    "knots. Minimum scaled gap at knots",
    smallest,
    "/ 10^15",
)
print("All 48 area sums match.")
# Test against the separately enclosed gap areas.
base = A("1.937172226473526840271752117488267 +/- 7e-34")
ten = A("0.494969220798986752265858089108182103080 +/- 4e-40")
y = Q(json.loads(Path("tail.log").read_text().splitlines()[-1])["interval"][0])
for name, val, actual in [
    ("1 to 50", total, base),
    ("1 to 51200", total + y, base + ten),
]:
    result = A(val.numerator) / val.denominator
    percent = 100 * result / actual
    assert 100 > percent > A(9999999) / 100000
    print(name, "area", result.str(33), "percent", percent.str(30))
print("Combined area", total + y)
```

### audit.log

```text
All 11 exact coefficients and the ten-slab area verified independently.
Slab 0 all knots, max ordinate error [7.63013079125e-15 +/- 4.87e-27]
Slab 9 all knots, max ordinate error [1.00179476883e-15 +/- 2.19e-27]
50 to 51200, actual gap area [0.494969220798986752265858089108182103080 +/- 3.97e-40]
Percent covered by the ten slabs [99.9999980474710201898879225056395 +/- 4.50e-32]
Renormalized constant using the earlier area [1.66446591412093349141569448809514 +/- 4.33e-33]
Asymptotic percentage in a doubling interval [99.9999980356621398410280040693617 +/- 9.2e-34]
```

### audit_middle.log

```text
Completed 8 slabs
Completed 16 slabs
Completed 24 slabs
Completed 32 slabs
Completed 40 slabs
Completed 48 slabs
Direct evaluation checked 1179696 knots. Minimum scaled gap at knots 18407478875864 / 10^15
All 48 area sums match.
1 to 50 area [1.93717222402438995480477721150005 +/- 2.80e-33] percent [99.9999998735715466081484979210 +/- 4.48e-29]
1 to 51200 area [2.43214143515895922983011818667410 +/- 3.53e-33] percent [99.9999995019387389540174476370 +/- 4.86e-29]
Combined area 9865937760381446230948317660758782479460852413/4056481920730334084789450257203200000000000000
```
