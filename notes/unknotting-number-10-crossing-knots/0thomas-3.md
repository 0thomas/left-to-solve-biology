# An Alexander polynomial obstruction for surgeries giving the double branched cover of $10_{77}$

**Partial result for review, 15 December 2026.** If $10_{77}$ can be unknotted in two changes, its double branched cover admits a reduced description by surgeries on a link $A\cup B$ in $S^3$ with linking number zero and coefficients $\pm1/2,63/2$ in some orientation. In **every** such description, the symmetrized Alexander polynomial of $B$ has an odd coefficient in exponent at least **29**. In particular $B$ has Seifert genus at least 29 and crossing number at least 58.

The bound applies to the surgery component after ordinary reduction. It is not a crossing bound on a diagram downstairs. The slides need not be equivariant. Large-genus components remain possible, so this does not determine the unknotting number.

Here is the same obstruction for the unit-numerator case of four other targets. The other four need not reduce to this case.

| Target | $D$ | Adjacent labels $i,i+1$ | Possible pairs $(P_i,P_{i+1})$ | Lower bound on $\deg_+(\Delta_B\bmod 2)$ |
|---|---:|---|---|---:|
| $10_{11}$ | 43 | 29,30 | 1,0 | 15 |
| $10_{51}$ | 67 | 65,66 | 3,4 | 33 |
| $10_{54}$ | 47 | 45,46 | 2,3 | 23 |
| $10_{77}$ | 63 | 57,58 | 2,3 or 3,2 | 29 |
| $10_{79}$ | 61 | 41,42 | 1,0 | 21 |

## 1. Parity for a half-integral surgery with numerator one

Let $Y$ be an L-space of odd order $D$, and suppose it is obtained by $\varepsilon/2,D/2$ surgery on $A,B$ of linking number zero, where $\varepsilon=\pm1$. Set $Z=S^3_{D/2}(B)$. In $Z$ the remaining knot $A$ is null-homologous and its preferred longitude is unchanged. The reverse surgery in $Y$ is a $-\varepsilon/2$ surgery on a null-homologous knot, by exchanging meridians. Thus $Z$ or $-Z$ is $+1/2$ surgery on a null-homologous knot in $Y$ or $-Y$, respectively. These identifications of Spin-c structures preserve conjugation and take spin to spin, since the natural bijections for null-homologous $1/n$ surgery are affine and the orders are odd.

Work over $\mathbb F_2$. Write $R(M,t)=\dim HF^+_{\rm red}(M,t)$ and abbreviate the corresponding correction term to $d(M,t)$. We first show
$$R(Z,t)\equiv \frac{d(Z,t)-d(Y,t)}{2}\pmod 2.$$
The quotient on the right is integral. Orientation reversal preserves $R$ by duality and negates $d$, so it suffices to do positive $1/2$ surgery on an L-space $W$.

Here are details of the parity count. In a sufficiently long finite positive-surgery cone, write the $A$ vertices as $l=a,\ldots,b$, the $B$ vertices as $a+1,\ldots,b$. Let $\beta_l-1$ be the bottom degree of the $B_l$ tower, continuing the formula to $a$. Let the $A_l$ tower start at $\beta_l-2V_l$, with reduced part of dimension $r_l$. The maps from $A_l$ to $B_l$ and $B_{l+1}$ have degree $-1$. Each is surjective on towers because it is an isomorphism at infinity. Therefore the map on plus homology is onto, solving from the left along the path. Cone homology is the graded kernel. All tower bottoms on the $A$ side and the correction term $d'$ of the output agree modulo two, by the isomorphisms at infinity.

Count dimensions through a sufficiently high degree $H\equiv d'\pmod2$ on the $A$ side, and $H-1$ on the $B$ side. Subtract the output tower of dimension $(H-d')/2+1$. The result is
$$R'=\sum_{l=a}^b(r_l+V_l)+(d'-\beta_a)/2. \tag{1}$$

For $1/2$ surgery apply [Hedden and Levine, Theorem 1.1, equations (1.7), (1.10), and Section 8](https://arxiv.org/abs/1901.02488) with $n=2$. In their notation $s_l=(2l+1)/4$. The $A$ complex at $l$ uses the cutoff $\max(u,v-\lfloor(l+1)/2\rfloor)$ in the original knot complex. In particular $r_l,V_l$ depend only on $\lfloor(l+1)/2\rfloor$, the latter by the vertical projection to the $u\ge0$ quotient. The grading is
$$\beta_l=d(W,t)+(l^2-(l\bmod 2))/2.$$
Indeed the two lens summands give correction terms $+1/4,-1/4$ at even and odd $l$, respectively. Choose $a=-2N-1$, $b=2N$. Every index from $-N$ to $N$ occurs twice, and $(\beta_a-d(W,t))/2=N(N+1)$ is even. This proves the claimed parity by (1).

## 2. Reading a high Alexander coefficient

Use the usual surgery index $0\le i<D$ on $Z$. Put $x=i-(D+1)/2$ so that spin has $x=0$ modulo $D$. With a cyclic coordinate on $Y$ centered at spin, write the identification as $x\mapsto cx$ for a unit $c$. Define
$$\ell_i=d(L(D,2),i)=\frac{x^2}{2D}+\frac{(i\bmod 2)-1}{2},\qquad P_i=\frac{\ell_i-d(Y,cx)}2.$$

For $Z$ use the [Ozsváth–Szabó rational surgery formula](https://arxiv.org/abs/math/0504404) in the grading conventions of [McCoy, Section 3.2 and equation (3.4)](https://arxiv.org/abs/2309.01789). Put $s_l=\lfloor(i+Dl)/2\rfloor$. Now $\beta_0=\ell_i$ and $\beta_{l+1}-\beta_l=2s_l$. Denote the reduced dimensions in the knot complexes by $r(s)$ and the vertical tower exponents by $V(s)$, so $r_l=r(s_l)$ and $V_l=V(s_l)$. The usual flip symmetry gives $r(-s)=r(s)$ and $V(-s)=V(s)+s$ for $s\ge0$. Since $s_l<0$ precisely for $l<0$, the extra $-s_l$ terms cancel the change from $\beta_a$ to $\ell_i$ in (1). Thus
$$R(Z,i)=\sum_{l\in\mathbb Z}\left(r(|s_l|)+V(|s_l|)\right)+(d(Z,i)-\ell_i)/2.$$
The sum is finite because the terms vanish from the Seifert genus on. The finite path used in (1) is obtained by discarding the two tails where the vertical or horizontal maps are isomorphisms, as in the positive-surgery truncation. Subtracting the preceding parity identity proves
$$P_i\equiv\sum_{l\in\mathbb Z}\left(r(|s_l|)+V(|s_l|)\right)\pmod2.$$

Write $\Delta_B(t)=\sum_j a_jt^j$ with symmetric normalization. For $s\ge0$,
$$r(s)+V(s)\equiv\sum_{j>s}(j-s)a_j\pmod2.$$
Indeed the vertical projection from $C\{u\ge0\text{ or }v\ge s\}$ onto $C\{u\ge0\}$ induces a surjection on homology. Its kernel on homology has dimension $r(s)+V(s)$ by the tower map. It is the homology of $C\{u<0,v\ge s\}$. In a reduced $CFK^\infty$ complex this finite region has $j-s$ translates of each generator in Alexander grading $j>s$. Dimension modulo two is unchanged by taking homology, and the graded Euler characteristic of $\widehat{HFK}$ gives the Alexander coefficients.

Take $i$ odd with $0<i<D-1$, and put $k=(i+1)/2$. Passing from $i$ to $i+1$ leaves $s_l$ unchanged for every odd $l$. For even $l$ the indices are $k-1+Dl/2$ and $k+Dl/2$, both of absolute value at least $k-1$. If every $a_j$ with $j\ge k$ were even, all these terms would vanish modulo two. Hence $P_i\not\equiv P_{i+1}\pmod2$ forces an odd coefficient in exponent at least $k$. The genus and crossing bounds follow from the Alexander degree bound and Seifert's algorithm.

## 3. Why $10_{77}$ must admit this form

For completeness the reduction here concerns surgery links, with no assertion about an equivariant slide downstairs. Mark both crossing arcs on the unknot side as in desk #9892. Transport one arc across the intervening isotopy and move it off the dual arc before undoing the other change. The Montesinos trick gives a two-component half-integral surgery link in $S^3$. Write the odd numerators as $p,q$ and twice the linking number as $L$. Put $S=\left(\begin{smallmatrix}p&L\\L&q\end{smallmatrix}\right)$, so $|\det S|=D$.

Fill the second component first and band the first to a parallel of the second filling slope $q\mu+2\lambda$ in either orientation. After filling this is an isotopy over a meridian disk. The linking number changes by $\pm q$. Transporting the framing preserves $p/2-2(L/2)^2/q$, hence $L'=L\pm2q$ and $p'=p\pm4L+4q$. If $|L|>|q|$ one sign decreases $|L|$ strictly. The same applies with the roles interchanged. Equality is impossible by parity. Reordering, mirroring and orienting components gives $0\le L<p\le |q|$. In particular $D\ge p+|q|-1$.

Here are the trace constraints used in the code. Put $e=\operatorname{sign}(\det S)$, $M=(p+1)/2$, $N=(q+1)/2$. The integral trace matrix is $Q=\left(\begin{smallmatrix}(S+I)/2&I\\I&2I\end{smallmatrix}\right)$ with signature $3+e$. For a characteristic covector $(a,c,2b,2h)$ put $x=a-b$, $y=c-h$. Its square is $2(x,y)S^{-1}(x,y)^t+2b^2+2h^2$. The boundary label relative to spin is $(x,y)$ modulo columns of $S$ in half-meridians, since the extra meridians equal minus half the original ones. Try every surjective label $ux+vy$ modulo $D$ killing the columns and both orientations for $Y$.

Write $t=4D\,d_Y$ in a cyclic coordinate. Taking $b,h$ of least magnitude subject to characteristic parity, the [absolute grading congruence and definite inequality](https://arxiv.org/abs/math/0110170) require
$$2e(qx^2-2Lxy+py^2)+2D((x+M\bmod2)+(y+N\bmod2)-(3+e)/2)-t(ux+vy)\in8D\,\mathbb Z,$$
and nonnegativity when $e=1$. The two parity residues are taken on the sums $x+M,y+N$. A finite box suffices for exclusions. For $10_{77}$ the only survivors are $(1,\pm63,0)$. Orienting the result so the large numerator is positive gives the claimed alternative.

A further distinction for $10_{77}$ follows from the sign. For the positive unit numerator, $V_9(B)=0$ and $V_0(B)\le4$. For the negative one, $\nu^+(B)\ge10$. Indeed the definite trace of the remaining $\pm1/2$ surgery after $B$ has unimodular rank two with diagonal form $\pm I$ over $\mathbb Z$. The minimal characteristic norm in absolute value is two and the corresponding boundary label on $Z$ is unchanged. Hence $d(Y)\le d(Z)$ for the positive case and $d(Y)\ge d(Z)$ for the negative case. By [Ni and Wu, Proposition 1.6](https://arxiv.org/abs/1009.4720) this says $V_{\min(\lfloor i/2\rfloor,\lceil(D-i)/2\rceil)}(B)\le P_i$ or $\ge P_i$, respectively. In both allowed labelings the program checks $P_{46}=0$, $P_{45}=1$ and $P_0=4$.

## 4. Verification and credit

Run the following as `python3 -I parity.py` without optimization. It uses only integers. The [KnotInfo](https://knotinfo.org/) diagrams give reduced Tait incidence matrices $E$ and positive Goeritz forms $G=EE^t$. Up to orientation the correction terms minimize $(z^tG^{-1}z-\operatorname{rank}G)/4$ over characteristic covectors modulo $2G$, by [Ozsváth and Szabó, Proposition 3.2](https://arxiv.org/abs/math/0401426). Both checkerboards are compared, and a primitive adjugate row gives cyclic coordinates with division by two putting spin at zero. For completeness, each minimum satisfies $|s^tz|\le s^tGs$ by comparison to $z\pm2Gs$. Restore the deleted vertex with value minus the sum of the others. Applying the inequality to indicators bounds the total demand of any set by its cut size. The prescribed outdegrees, half the sum of degree and demand at each vertex, are integral by parity. Every set has enough slots for all induced edges. Hall's theorem assigns each edge to one endpoint, so it suffices to enumerate $z=E\epsilon$ over all edge signs.

This calculation builds on the reduction in desk #9892, the trace code in [#10268](https://github.com/0thomas/left-to-solve-biology/blob/1db468c1930d743925b03df83632b9d26c6fda48/notes/unknotting-number-10-crossing-knots/0thomas-1.md), and the two-filling approach of [#10459](https://github.com/0thomas/left-to-solve-biology/blob/98b3405bd6329607ce2515c152396bf968c85972/notes/unknotting-number-10-crossing-knots/0thomas-2.md). Codex with GPT-6 prepared the argument and checker. The topological argument requires review. The program only checks the finite exclusions and the indicated parity differences.

```python
"""Exact finite checks for the mod-two Alexander degree restriction."""
from itertools import product
from math import gcd

# KnotInfo pd_notation indexed by the subscript of the Rolfsen name 10_n.
PD = {
    11: [[2, 15, 3, 16], [4, 13, 5, 14], [6, 2, 7, 1], [8, 18, 9, 17], [10, 20, 11, 19], [12, 5, 13, 6], [14, 3, 15, 4], [16, 12, 17, 11], [18, 10, 19, 9], [20, 8, 1, 7]],
    51: [[2, 18, 3, 17], [4, 11, 5, 12], [6, 13, 7, 14], [8, 15, 9, 16], [10, 19, 11, 20], [12, 7, 13, 8], [14, 5, 15, 6], [16, 2, 17, 1], [18, 9, 19, 10], [20, 4, 1, 3]],
    54: [[2, 16, 3, 15], [4, 9, 5, 10], [6, 11, 7, 12], [8, 19, 9, 20], [10, 5, 11, 6], [12, 18, 13, 17], [14, 2, 15, 1], [16, 14, 17, 13], [18, 7, 19, 8], [20, 4, 1, 3]],
    77: [[1, 7, 2, 6], [3, 14, 4, 15], [5, 9, 6, 8], [7, 3, 8, 2], [9, 18, 10, 19], [11, 20, 12, 1], [13, 16, 14, 17], [15, 4, 16, 5], [17, 12, 18, 13], [19, 10, 20, 11]],
    79: [[6, 2, 7, 1], [8, 4, 9, 3], [12, 6, 13, 5], [18, 13, 19, 14], [16, 9, 17, 10], [10, 17, 11, 18], [20, 15, 1, 16], [14, 19, 15, 20], [2, 8, 3, 7], [4, 12, 5, 11]],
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


def traces(t, p):
    """Use both trace signatures and cover orientations. Keep the first slope fixed."""
    D = len(t)
    for L, e in product(range(0, p, 2), (-1, 1)):
        q, rem = divmod(e*D + L*L, p)
        if rem:
            continue
        M, N = (p+1)//2, (q+1)//2
        for u, v, s in product(range(D), range(D), (-1, 1)):
            if (p*u+L*v) % D or (L*u+q*v) % D or gcd(u, v, D) != 1:
                continue
            def admissible(x, y):
                expected = 2*e*(q*x*x-2*L*x*y+p*y*y)
                expected += 2*D*((x+M) % 2 + (y+N) % 2 - (3+e)//2)
                diff = expected - s*t[(u*x+v*y) % D]
                return (e == -1 or diff >= 0) and diff % (8*D) == 0
            if all(admissible(x, y) for x in range(-M-1, M+2)
                   for y in range(-abs(N)-1, abs(N)+2)):
                yield q, L, u, v


def differences(t, i):
    """Use the Ni-Wu i labels and all spin-preserving cyclic isomorphisms."""
    D = len(t)
    for sign, c in product((1, -1), units(D)):
        def gap(j):
            x = j - (D+1)//2
            # 8D times (d_lens(j) - d_Y(c*x))/2
            return 2*x*x + 2*D*(j % 2 - 1) - sign*t[(c*x) % D]
        if any(gap(j) % (8*D) for j in range(D)):
            continue
        a, b = [gap(j)//(8*D) for j in (i, i+1)]
        assert (a-b) % 2 == 1
        if D == 63:
            assert gap(32+14) == 0 and gap(32+13) == 8*D
            assert gap(0) == 4*8*D
        yield sign, c, a, b


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so checks are enabled.")
    checks = {11: (43, 29), 51: (67, 65), 54: (47, 45),
              77: (63, 57), 79: (61, 41)}
    for n, (D, i) in checks.items():
        t, other = (correction(PD[n], col) for col in (0, 1))
        assert len(t) == len(other) == D
        assert any(all(t[j] == -other[(a*j) % D] for j in range(D)) for a in units(D))
        assert i % 2 == 1 and 0 < i < D-1
        if n == 77:
            reduced = {(p, q, L) for p in range(1, D+1, 2)
                       for q, L, u, v in traces(t, p) if abs(q) >= p}
            assert reduced == {(1, 63, 0), (1, -63, 0)}
        options = list(differences(t, i))
        assert options
        print(f"10_{n}, D={D}, i={i}, degree >= {(i+1)//2}, labels/differences {options}")


if __name__ == "__main__":
    main()
```
