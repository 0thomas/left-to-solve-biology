# Knot Floer restrictions on the two surgery components

**Partial result for review, 15 December 2026.** A two-change solution for any of the five knots below would give a two-component half-integral surgery description of its double branched cover. After ordinary slides and relabeling, at least one of the two components would have to be **Floer thick**. For four targets both would. This holds without assuming that either one-component surgery is an L-space. It does not settle any of the five unknotting numbers.

Here a Floer-thin knot has $\widehat{HFK}$ supported on a single diagonal $\delta=M-A$ over the field of two elements. Alternating knots are thin. The components in this test are knots in the **cover of the unknot**. They are distinct in meaning from the intermediate knot downstairs. The slides used here need not respect a covering involution.

| Target | Order $D$ | Possible reduced triples $(p,q,L)$ | Which components must be thick |
|---|---:|---|---|
| $10_6$ | 37 | $(19,19,18)$ | both |
| $10_{47}$ | 41 | $(3,15,2)$ or $(7,11,6)$ | the 3 in the first case, both in the second |
| $10_{61}$ | 33 | $(7,7,4)$ | both |
| $10_{76}$ | 57 | $(11,11,8)$ | both |
| $10_{100}$ | 65 | $(3,23,2)$ | both |

More precisely, for each listed numerator $p$ in the second table, the corresponding component $C$ satisfies
$$\tau(C)\le \nu^+(C)\le j< k,\qquad g(C)\ge k+1,\qquad \delta_{\min}(C)\le-k.$$
The bound applies even before any slides if the indicated $p/2$ occurs as the first filling in an oriented presentation as below. The untested numerator 15 carries no conclusion from this table.

| Target | $p$ | $j$ | $k$ | $m_0$ | $m_1$ |
|---|---:|---:|---:|---:|---:|
| $10_6$ | 19 | 1 | 2 | 8 | −32 |
| $10_{47}$ | 3 | 0 | 1 | 1 | 12 |
| $10_{47}$ | 7 | 0 | 1 | 4 | −26 |
| $10_{47}$ | 11 | 0 | 1 | 8 | 2 |
| $10_{61}$ | 7 | 0 | 1 | 2 | 8 |
| $10_{76}$ | 11 | 0 | 1 | 4 | −32 |
| $10_{100}$ | 3 | 0 | 1 | 1 | 18 |
| $10_{100}$ | 23 | 2 | 3 | 16 | −10 |

## 1. Orientation and reduction

The two crossing arcs may be marked simultaneously. In the intermediate knot, move the second arc off the dual first arc and shrink their neighborhoods before reversing the first change. The Montesinos trick on the unknot side gives surgeries $p/2,q/2$ on two knots of linking number $L/2$ in $S^3$. Here $p,q$ are odd and $L$ is even. By mirroring if necessary assume $p>0$. Denote the result by $Y$. It is an L-space since the target is alternating. Write

$$S=\begin{pmatrix}p&L\\L&q\end{pmatrix},\qquad \det S=eD,\qquad e\in\{1,-1\}.$$

Continued fractions give a trace of four 2-handles with matrix $Q=\left(\begin{smallmatrix}(S+I)/2&I\\I&2I\end{smallmatrix}\right)$ of signature $3+e$. In a characteristic covector $(a,c,2b,2h)$ put $x=a-b$ and $y=c-h$. Its square is

$$2(x,y)S^{-1}(x,y)^t+2b^2+2h^2.$$

The boundary label relative to spin is $(x,y)$ modulo the columns of $S$. Indeed the extra meridians equal minus half the original ones in the odd-order boundary group. Thus $c_1$ restricts to $(x,y)$ in original meridians, or twice that in half-meridians. The latter are generators with relations given by $S$. Parity requires $b\equiv x+(p+1)/2$ and $h\equiv y+(q+1)/2$ modulo two.

For the spin label the checkerboard calculation below gives $d(Y,0)=\pm1$. Use the [absolute grading congruence and the definite inequality of Ozsváth and Szabó](https://arxiv.org/abs/math/0110170). At $x=y=0$ we have

$$d(Y,0)\equiv (2b^2+2h^2-3-e)/4\pmod{2}.$$

Since $D\equiv1\bmod4$, if $e=-1$ then $p,q$ have opposite residues modulo four and the right side is even. If $e=1$ and both are 1 modulo four, it is again even. Therefore $e=1$ and both are 3 modulo four. Now $Q$ is positive definite and $b=h=0$ at the zero covector gives $d(Y,0)\le-1$, fixing the orientation.

We can reduce the positive form geometrically. Fill the second knot first. Band the first knot to a parallel of the slope $q\mu+2\lambda$ on the second boundary, in either orientation, with a band avoiding the link. After filling this is an isotopy over a meridian disk. Transport the remaining framing through the isotopy. The linking number changes by $\pm q$. The rational framing $p/2-2(L/2)^2/q$ in the filled manifold is unchanged, so the new coefficients have $L'=L\pm 2q$ and $p'=p\pm4L+4q$. This gives the even elementary basis changes. Swap and reverse components as needed to make $0\le L$ and $p\le q$. If $L>p$, subtract twice the first vector from the second. This strictly decreases the absolute off-diagonal entry, and equality $L=p$ is excluded by parity. We reach $0\le L<p\le q$, giving $D\ge p+q-1$.

Let $t=4D\,d_Y$ in cyclic spin-based coordinates. Enumerate all surjections $(x,y)\mapsto ux+vy$ modulo $D$ vanishing on the two columns. For every integer pair the positive-trace inequality and the congruence, with least possible $b^2,h^2$, require

$$2(qx^2-2Lxy+py^2)+2D((x\bmod2)+(y\bmod2)-2)-t(ux+vy)\in8D\,\mathbb Z_{\ge0}.$$

A finite box suffices for exclusions. The program gives the first table as the survivors of that test. Survival does not assert realizability.

## 2. Comparing two fillings without assuming the intermediate cover is an L-space

Take $p$ from the second table and denote the corresponding knot in $S^3$ by $C$. Write $Z=S^3_{p/2}(C)$. For a label $x\bmod p$ use its centered representative and set

$$i=(x+(p+1)/2)\bmod p,\qquad I(x)=\min(\lfloor i/2\rfloor,\lceil(p-i)/2\rceil).$$

By the [lens-space recursion](https://arxiv.org/abs/math/0110170) and [Ni and Wu, Proposition 1.6](https://arxiv.org/abs/1009.4720), using $p\equiv3\bmod4$,

$$\ell(x)=d(L(p,2),i)=\frac{x^2}{2p}+\frac{(x\bmod2)-1}{2},\qquad d(-Z,x)=-\ell(x)+2V_{I(x)}(C).$$

From $Z$ to $Y$ the remaining filling has distance two and positive rational framing $D/(2p)$ by the Schur complement. Reversing the surgery and orientation gives a distance-two surgery from $-Y$ to $-Z$ of positive rational framing $p/(2D)$. To see the sign, orient the old meridian and filling slope to have positive images in the free homology of the exterior. Swapping them reverses their oriented intersection, and the change of ambient orientation reverses it again. The ratio of their homology orders inverts.

Convert this last half-integral surgery to an integral surgery by adding a meridional unknot of framing 2 and increasing the original coefficient by $1/2$ in an integral longitude convention. Doing the 2 first gives a knot in the L-space $W=-Y\# L(2,1)$. The rational framing for the integral surgery in $W$ is positive, as eliminating the 2 restores the original rational framing. The exterior has first homology $\mathbb Z$ since its torsion order divides both $2D$ and $p$, which are coprime. In particular the knot has order $2D$ in $W$ (the integral surgery slope intersects the meridian once and maps to a generator modulo $2D$).

Use [Hedden and Levine, Theorem 1.1 and (1.1)–(1.11)](https://arxiv.org/abs/1901.02488) for this integral surgery, with their $d=2D$ and their $k=p$. For a relative Spin-c structure of Alexander grading $s$, set $m=(2ds-p)/2$. The relative structures form an affine copy of $\mathbb Z$ with $m$ increasing in steps of one, by evaluation on a primitive rational Seifert surface. At fixed output structure the step is $p$. The labels on the two summands of $W$ and on $-Z$ are affine in this coordinate. The absolute origins will be checked below.

In their finite, sufficiently long positive-surgery cone, the plus homology of $B_m$ is one tower with bottom degree $b(m)-1$. By (1.10), writing $r$ for the label on $Y$ and $e'$ for the label giving correction term $e'/2-1/4$ on $L(2,1)$, we get

$$b(m)=-d_Y(r)+\frac{m^2}{2pD}+\frac{e'-1}{2}.$$

For every $m$ projecting to $x$ on $-Z$ we have

$$b(m)-d(-Z,x)\in 2\mathbb Z_{\ge0}.$$

Here is the cone argument. Each $A_m$ maps to $B_m$ and $B_{m+p}$ in degree $-1$ where those vertices are included. Both maps induce isomorphisms at infinity. On the images of infinity in plus homology they are surjective to the respective towers by naturality. Thus the $A_m$ tower starts in the same parity as $b(m)$ and no higher than either adjacent $b$ value. At infinity the cone homology projects isomorphically to each $A_m$ homology, since the maps are isomorphisms along a finite path with one more $A$ than $B$. A class at infinity mapping nontrivially to any plus $A_m$ also maps nontrivially to the plus cone. This proves both the inequality and the congruence, taking the truncation as long as needed.

By (1.1), $2m$ is integral. A strictly half-integral $m$ is impossible in this congruence. Multiplication by $8pD$ makes every term even except the odd square $(2m)^2$. Thus use the labels

$$r=cm+r_0\bmod D,\qquad x=am+s_0\bmod p,\qquad e'=(m+e_0)\bmod2.$$

Here $c,a$ are units by the quotient descriptions of the two extension maps from relative Spin-c structures. In particular the function

$$f(m)=\frac{b(m)+\ell(x)}{2}$$

is an integer satisfying $f(m)\ge V_{I(x)}(C)\ge0$. At $m=0$ only $r_0=s_0=e_0=0$ survives integrality in the indicated cases. Negating either unit independently has no effect on these tests. The program tries every remaining pair, retaining those passing the necessary checks at $m=1,\ldots,5$. For **every** retained pair, the entries in the second table have

$$I(am_0)=j,\quad f(m_0)=0,\qquad I(am_1)=k,\quad (f(m_1),f(m_1+p),f(m_1+2p))=(0,1,0).$$

Thus $\nu^+(C)\le j$ and $V_k(C)=0$. The separated zeros give the extra information needed below.

## 3. What the separated zeros force

Fix $x=am_1\bmod p$ and $g=-\ell(x)=d(-Z,x)$. Consider the $B$ vertices at degree $g-1$. A vertex contributes precisely when $b(m)\le g$, as the parities agree. The two zeros separated by a one give at least two disjoint runs of contributing vertices, since the middle vertex starts too high. Take the truncation well beyond these runs, possible since $b$ grows quadratically.

A run of $r$ vertices touches $r+1$ adjacent $A$ towers contributing at degree $g$ by the tower argument above. Distinct runs touch disjoint sets of $A$ towers. In degree $g-1$ their images are supported only in the corresponding run, so each run supplies at least one independent kernel element. The cone exact sequence gives dimension at least two for $HF^+(-Z,x)$ in degree $g$. Only one dimension can come from infinity. In particular there is reduced homology in that degree.

Graded duality gives a nonzero class of $HF^+_{\rm red}(Z,x)$ in degree $-g-1=\ell(x)-1$. Indeed the plus-to-minus duality sends degree $g$ to $-g-2$ and the connecting map from plus to minus lowers degree by one. See the [proof of Proposition 4.2 of Ozsváth and Szabó](https://arxiv.org/abs/math/0110170). Conjugating the label has no effect.

By the table $p/2\ge 2j-1\ge 2\nu^+(C)-1$. Apply [McCoy, Propositions 3.3 and 3.9, equations (3.4)–(3.7) and the grading shift in footnote 1](https://arxiv.org/abs/2309.01789). Put

$$s_r=\lfloor(i+pr)/2\rfloor,\qquad D_0=0,\qquad D_{r+1}-D_r=2s_r.$$

The reduced groups of $Z$ are the sum of copies of $A_{{\rm red},s_r}(C)$ shifted by $\ell(x)+D_r$. Replacing $s_r$ by $h=|s_r|$ changes the shift to $\ell(x)+E_r$ where $E_r=D_r+2\min(s_r,0)$. This is $\ell(x)$ plus a nonnegative even number, since $s_r$ is negative precisely for $r<0$ and then $E_r=D_{r+1}$. Also $h\ge I(x)=k$. Some $A_{{\rm red},h}$ therefore has a class of odd degree $-1-E_r$, forcing $g(C)\ge h+1$.

Finally take a reduced model of $CFK^\infty(C)$ with filtrations $(u,v)$, cancelling the differential preserving both filtrations. A generator at $(u,v)$ has Maslov grading $u+v+\delta$ for a diagonal $\delta$ in $\widehat{HFK}(C)$. The exact sequence of quotient complexes

$$0\longrightarrow C\{u\ge0\text{ or }v\ge h\}\longrightarrow C\{u\ge0\}\oplus C\{v\ge h\}\longrightarrow C\{u\ge0\text{ and }v\ge h\}\longrightarrow0$$

has middle homology concentrated in even degrees. The odd class in the first term forces a generator of the last term of degree $-E_r$. Consequently $\delta_{\min}\le-h-E_r\le-k$. On the other hand, the surviving degree-zero class in $\widehat{HF}(S^3)$ has filtration $\tau$, so $\delta_{\max}\ge-\tau\ge-j$ by [Hom and Wu, Proposition 2.3](https://arxiv.org/abs/1401.1565). As $j<k$, the knot is thick.

## 4. Checking the finite data

Save the following block as `witness.py` and run `python3 -I witness.py` with assertions enabled. It uses only exact arithmetic and the standard library. The [KnotInfo](https://knotinfo.org/) planar diagrams give reduced Tait incidence matrices $E$ and positive Goeritz forms $G=EE^t$. Up to orientation the correction terms are the minima of $(z^tG^{-1}z-\operatorname{rank}G)/4$ for characteristic covectors modulo $2G$, by [Ozsváth and Szabó, Proposition 3.2](https://arxiv.org/abs/math/0401426). Both checkerboards are compared, and an adjugate row of order $D$ divided by two in the cyclic group puts spin at zero.

It is enough to use $z=E\epsilon$ over all edge signs. Comparing each minimum with $z\pm2Gs$ gives $|s^tz|\le s^tGs$. Restore the deleted vertex with value minus the sum of the others. Applying the inequality to indicators gives total demand on each set bounded by its cut size. The prescribed outdegrees, half the sum of degree and demand at each vertex, are integral by characteristic parity. There are enough slots in each set for all induced edges by the cut bound. Hall's theorem assigns each edge to one endpoint, realizing the orientation.

This extends the trace computation in desk #9892 and [the earlier L-space restriction, #10250 and #10268](https://github.com/0thomas/left-to-solve-biology/blob/1db468c1930d743925b03df83632b9d26c6fda48/notes/unknotting-number-10-crossing-knots/0thomas-1.md). Related restricted searches include desk #9940 and [PR 314](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/314) and [PR 467](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/467). Codex with GPT-6 prepared this note and program. They have not received independent review. The calculation checks the finite exclusions and grading witnesses. The topological implications require the argument above.

```python
"""Finite part of the intermediate-cover test. Python 3, no dependencies."""
from fractions import Fraction as F
from itertools import product
from math import gcd

# (determinant, reduced trace triples, tested p -> (zero m, start of triple))
data = {
    6: (37, {(19, 19, 18)}, {19: (8, -32)}),
    47: (41, {(3, 15, 2), (7, 11, 6)}, {3: (1, 12), 7: (4, -26), 11: (8, 2)}),
    61: (33, {(7, 7, 4)}, {7: (2, 8)}),
    76: (57, {(11, 11, 8)}, {11: (4, -32)}),
    100: (65, {(3, 23, 2)}, {3: (1, 18), 23: (16, -10)}),
}

# KnotInfo pd_notation, Rolfsen 10_n.
PD = {
    6: [[2, 11, 3, 12], [4, 16, 5, 15], [6, 18, 7, 17], [8, 20, 9, 19], [10, 14, 11, 13], [12, 1, 13, 2], [14, 10, 15, 9], [16, 6, 17, 5], [18, 8, 19, 7], [20, 4, 1, 3]],
    47: [[2, 9, 3, 10], [4, 11, 5, 12], [6, 17, 7, 18], [8, 1, 9, 2], [10, 3, 11, 4], [12, 5, 13, 6], [14, 20, 15, 19], [16, 14, 17, 13], [18, 7, 19, 8], [20, 16, 1, 15]],
    61: [[1, 9, 2, 8], [3, 16, 4, 17], [5, 14, 6, 15], [7, 1, 8, 20], [9, 3, 10, 2], [11, 19, 12, 18], [13, 6, 14, 7], [15, 4, 16, 5], [17, 11, 18, 10], [19, 13, 20, 12]],
    76: [[2, 11, 3, 12], [4, 18, 5, 17], [6, 20, 7, 19], [8, 14, 9, 13], [10, 16, 11, 15], [12, 1, 13, 2], [14, 10, 15, 9], [16, 8, 17, 7], [18, 6, 19, 5], [20, 4, 1, 3]],
    100: [[2, 9, 3, 10], [4, 17, 5, 18], [6, 12, 7, 11], [8, 1, 9, 2], [10, 16, 11, 15], [12, 19, 13, 20], [14, 8, 15, 7], [16, 3, 17, 4], [18, 5, 19, 6], [20, 13, 1, 14]],
}


def incidence(pd, colour):
    """Facial permutation, then reduced incidence matrix of the Tait graph."""
    ends = {}
    for c, cross in enumerate(pd):
        for j, arc in enumerate(cross):
            ends.setdefault(arc, []).append((c, j))
    mate = {a: b for a, b in ends.values()}
    mate.update({b: a for a, b in ends.values()})
    assert len(mate) == 4 * len(pd)
    faces = {}
    count = 0
    for start in mate:
        if start[1] % 2 != colour or start in faces:
            continue
        u = start
        while u not in faces:
            assert u[1] % 2 == colour
            faces[u] = count
            c, j = mate[u]
            u = (c, (j+1) % 4)
        assert u == start
        count += 1
    edges = [(faces[i, colour], faces[i, colour+2]) for i in range(len(pd))]
    assert all(a != b for a, b in edges)
    return [[(a == vertex) - (b == vertex) for a, b in edges]
            for vertex in range(1, count)]


def minor(G, i, j):
    return [r[:j] + r[j+1:] for r in G[:i] + G[i+1:]]


def det(G):
    if not G:
        return 1
    return sum((-1)**j * v * det(minor(G, 0, j))
               for j, v in enumerate(G[0]) if v)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def correction(pd, colour):
    E = incidence(pd, colour)
    n = len(E)
    G = [[dot(a, b) for b in E] for a in E]
    D = det(G)
    A = [[(-1)**(i+j)*det(minor(G, j, i)) for j in range(n)] for i in range(n)]
    assert all(dot(G[i], A[j]) == D*(i == j) for i, j in product(range(n), repeat=2))
    w = next(row for row in A if gcd(*row, D) == 1)
    t = [None] * D
    for eps in product((-1, 1), repeat=len(pd)):
        k = [dot(row, eps) for row in E]
        i = dot(k, w)*pow(2, -1, D) % D
        norm = dot(k, [dot(k, row) for row in A]) - D*n
        if t[i] is None or t[i] > norm:
            t[i] = norm
    assert None not in t and all(t[i] == t[-i] for i in range(D))
    return t


def units(n):
    # The correction terms and lens-space indices are invariant under negation.
    return [i for i in range(1, n//2 + 1) if gcd(n, i) == 1]


def possible_traces(t):
    D = len(t)
    for p in range(3, D+1, 4):
        for L in range(0, p, 2):
            q, r = divmod(D + L*L, p)
            if r or q < p:
                continue
            assert q % 4 == 3
            def passes(u, v):
                if (p*u+L*v) % D or (L*u+q*v) % D or gcd(u, v, D) != 1:
                    return False
                for x in range(-(p+3)//2, (p+3)//2 + 1):
                    for y in range(-(q+3)//2, (q+3)//2 + 1):
                        z = 2*(q*x*x - 2*L*x*y + p*y*y)
                        z += 2*D*(x % 2 + y % 2 - 2) - t[(u*x+v*y) % D]
                        if z < 0 or z % (8*D):
                            return False
                return True
            if any(passes(u, v) for u, v in product(range(D), repeat=2)):
                yield p, q, L


def lens(p, x):
    x = (x + p//2) % p - p//2
    return F(x*x, 2*p) + F(x % 2 - 1, 2)


def index(p, x):
    i = (x + (p+1)//2) % p
    return min(i//2, (p+1-i)//2)


def labels(t, p, zero, start):
    D = len(t)
    assert p % 4 == 3 and gcd(D, p) == 1

    def f(m, r, s, e):
        return (-F(t[r % D], 4*D) + F(m*m, 2*p*D)
                + F(e % 2 - 1, 2) + lens(p, s)) / 2

    # An affine offset on either boundary or either labeling of the order-two
    # factor is allowed. At m=0 only this choice survives integrality.
    offsets = [(r, s, e) for r, s, e in product(range(D), range(p), range(2))
               if f(0, r, s, e).denominator == 1]
    assert offsets == [(0, 0, 0)]
    for c, a in product(units(D), units(p)):
        def gap(m):
            return f(m, c*m, a*m, m)
        if any(gap(m).denominator != 1 or gap(m) < 0 for m in range(1, 6)):
            continue
        j = index(p, a*zero)
        k = index(p, a*start)
        assert j < k and p >= 2*(2*j - 1)
        assert gap(zero) == 0
        assert [gap(start+b*p) for b in range(3)] == [0, 1, 0]
        yield c, a, j, k


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so checks are enabled.")
    for n, (D, expected, witnesses) in data.items():
        t, other = (correction(PD[n], colour) for colour in (0, 1))
        assert len(t) == len(other) == D and D % 4 == 1
        assert any(all(t[i] == -other[(a*i) % D] for i in range(D)) for a in units(D))
        if t[0] > 0:
            t = [-a for a in t]
        assert t[0] == -4*D
        traces = set(possible_traces(t))
        assert traces == expected
        print(f"10_{n}, D={D}, reduced forms {sorted(traces)}")
        for p, q, L in traces:
            assert p in witnesses or q in witnesses
        for p, (zero, start) in witnesses.items():
            rows = list(labels(t, p, zero, start))
            assert rows
            print(f"  p={p}, m0={zero}, m1={start}, (c,a,j,k)={rows}")


if __name__ == "__main__":
    main()
```
