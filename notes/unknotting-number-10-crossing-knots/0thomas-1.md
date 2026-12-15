# A determinant restriction on crossing changes through L-spaces

**Partial result for review, 15 December 2026.** Consider any sequence of two crossing changes from the unknot through a knot J to K. Isotopies between changes are allowed. If the double branched cover of J is an L-space, then the determinant of J has the following lower bounds. This includes every alternating or quasi-alternating J, with no restriction on diagram size.

| K | det K | Lower bound on det J | Triples to exclude by torsion | Minimum autocorrelation in the same order |
|---|---:|---:|---|---|
| 10₆ | 37 | 23 | (19,19,18) | 11 |
| 10₁₁ | 43 | 7 | (1,±43,0), (3,−13,2) | 6, 0 |
| 10₄₇ | 41 | 15 | (3,15,2), (7,11,6), (11,7,6) | −14, −18, 4 |
| 10₅₁ | 67 | 17 | (1,±67,0), (3,−21,2), (7,−9,2), (9,−7,2), (11,3,10) | −13, −9, −5, −14, 0 |
| 10₅₄ | 47 | 11 | (1,±47,0), (3,17,2), (7,9,4), (9,7,4) | −15, −13, −17, −6 |
| 10₆₁ | 33 | 19 | (7,7,4) | −9 |
| 10₇₆ | 57 | 23 | (11,11,8) | −5 |
| 10₇₇ | 63 | 27 | (1,±63,0) | −14 or −10 |
| 10₇₉ | 61 | 15 | (1,±61,0), (3,−19,2), (5,−9,4), (9,−5,4), (13,3,10) | 8, −10, 3, −15, 5 |
| 10₁₀₀ | 65 | 27 | (3,23,2), (23,3,2) | −8, −13 |

The restriction leaves both large determinants and intermediate knots with non-L-space covers open. It does **not** determine the unknotting number of any target. The argument builds on the surgery labels from Left to Solve desk note #9892. It needs no assertion about realizing a basis change by a geometric slide.

## 1. A necessary condition for one crossing change

Suppose that Y and Z are the double branched covers of knots related by a crossing change. Write D and p for their relatively prime, odd homology orders. Assume both covers are L-spaces. Set P = (D+p)/2.

The Montesinos trick presents the two as Dehn fillings of a common rational homology solid torus X at slopes α and β of distance two. The torsion subgroup of H₁(X) has order dividing both D and p, so H₁(X) is infinite cyclic. Orient α and β to have images D and p. The primitive slopes agree modulo two, and γ = (α+β)/2 has distance one from both. In particular γ represents a filling core up to sign, and its image g in H₁(Y) generates this cyclic group since gcd(D,P) = 1.

By [Rasmussen and Rasmussen, Propositions 1.3 and 1.4 and Theorem 1.6](https://arxiv.org/abs/1508.05900), X is Floer simple. Its normalized Turaev torsion f has coefficients zero or one and an eventual tail of ones. The positive span of α and β avoids the homological longitude. Since the L-space interval contains both slopes and excludes that longitude, it contains γ in its interior. In the notation of their Definition 1.5, the image of γ cannot belong to the positive gap set. Thus whenever a coefficient of f is one, the coefficient P places later is also one. It follows that

$$F(t)=(1-t^P)f(t)$$

is a polynomial with nonnegative integer coefficients summing to P. In fact there is one term per residue modulo P.

Project F into the group ring of H₁(Y). At each nontrivial character χ the torsion gluing formula gives its value, up to multiplication by a signed group element, as

$$ (1-\chi(g))^2 \tau_Y(\chi). $$

Indeed, one factor comes from F and one from gluing in the solid torus. The core is detected by every such character. See [Kadokami and Yamada, Lemma 2.3](https://arxiv.org/abs/1204.4577). By [Rustamov, Theorem 3.4](https://arxiv.org/abs/math/0409294), for an L-space the nontrivial Fourier coefficients of the torsion are those of the correction term function d/2 up to units. The constant term from the Casson–Walker invariant disappears. The spin structure provides the origin for the Spin-c labels. The signed translation can be taken simultaneously for all characters by choosing cell lifts in the gluing formula and an Euler structure, or the two tests below suffice separately.

Define a rational vector indexed by H₁(Y),

$$ B(k)=\frac{P}{D}+\frac{2d(k)-d(k+g)-d(k-g)}{2}. $$

* Its cyclic autocorrelation $C(i)=\sum_k B(k)B(k-i)$ must be nonnegative for each i. Indeed the trivial Fourier value of B is P and all its nontrivial Fourier values have the same absolute values as the projection of F. Autocorrelation takes squared absolute values in Fourier coordinates. This test needs no compatibility between the units at different characters.
* With a common unit, one choice of the sign in front of the second difference must give nonnegative integers for every k. Multiplying by the class of $-g$ absorbs the centering translation up to sign, and the sum P fixes the constant. When D is prime, one can just evaluate at a primitive D-th root of unity. Equality there up to one signed power forces two rational vectors to differ after the signed shift by a multiple of the all-ones vector, by the cyclotomic polynomial. This prime-order version suffices whenever the autocorrelation test above leaves a triple in the table.

## 2. Restrictions from the other crossing

The crossings can be marked simultaneously. Transport the second crossing arc back along the intervening isotopy and isotope it off the dual first arc and its small neighborhood before undoing the first replacement.

Lift both arcs on the unknot side. Write the two surgery slopes as p/2 and q/2, choosing the mirror so p is positive, and let L be twice the linking number. The first change produces J, of determinant p. Doing only the other change would give determinant $|q|$ on the unknot side. Put

$$ S=\begin{pmatrix}p&L\\L&q\end{pmatrix},\qquad |\det S|=D. $$

The integral trace has block matrix $Q=\left(\begin{smallmatrix}(S+I)/2&I\\I&2I\end{smallmatrix}\right)$, by the continued fraction expansion with final coefficient two. Put $e=\operatorname{sign}(\det S)$. The Schur complement of $2I$ is $S/2$, so Q has signature $3+e$. This uses the determinant sign even if both diagonal entries are positive. A characteristic vector with first two entries a,c and last two entries 2b,2h gives labels $x=a-b$, $y=c-h$ modulo columns of S. Indeed the meridian of each extra handle is minus half the original meridian in homology, and the first Chern class is twice the label relative to spin. Consequently the distance-one core of the second filling has label $(0,1)$ up to sign. This also follows from the slope $q\mu+2\lambda$ since the meridian is twice its core up to sign.

The grading congruence applies for either signature. When $e=1$, the trace is positive definite, so we also have the correction term inequality. We use [Ozsváth and Szabó, absolute gradings and the definite inequality](https://arxiv.org/abs/math/0110170), with orientation reversal for a positive trace.

Replace the second basis vector by itself plus 2r times the first, then reverse its sign if needed. This makes $0\le L<p$ since L is even and p odd. We only change the numerical tests. The replacement sends $(x,y)$ to $(x,y+2rx)$ before sign reversal, preserves the parity terms below, preserves the quadratic expression by congruence, and fixes the second core class up to sign.

After the basis change q is a coefficient of the transformed form and need not equal the original second coefficient. For every positive odd p below the claimed bound, test both signs e and all even $0\le L<p$ with integral $q=(eD+L^2)/p$. Use every surjection $(x,y)\mapsto ux+vy$ modulo D vanishing on the columns of S. Write $M=(p+1)/2$, $N=(q+1)/2$ and $T(k)=4D d_Y(k)$. Try both orientations for Y. Taking b,h of least magnitude subject to the parity constraints on a,c gives the necessary condition

$$ 2e(qx^2-2Lxy+py^2)+2D((x+M\bmod 2)+(y+N\bmod 2)-(3+e)/2)-T(ux+vy) \in 8D\mathbb Z. $$

Here the two parity terms are the residues of $x+M$ and $y+N$ in $\{0,1\}$. If $e=1$, the displayed expression must also be nonnegative. To see the formula directly, the square of the characteristic vector is twice the norm of $(x,y)$ for the inverse of S, plus $2b^2+2h^2$. Subtract the signature of Q, multiply by D and use the grading congruence modulo two for d.

A single failure excludes a labeling, so testing a finite box suffices for the exclusions. The script uses $|x|\le(p+3)/2$ and $|y|\le |N|+1$. The surviving triples are exactly the ones in the table. Every surviving p is coprime to D. Setting $g=v$ in Section 1 gives one integral sign with minimum −1 and a nonintegral opposite sign. For the composite orders the negative autocorrelation already suffices.

## 3. Reproduction

Save the code at the end as `verify.py` and run `python3 -I verify.py` with assertions enabled. Only standard-library integer arithmetic is used. The PD codes are from [KnotInfo](https://knotinfo.org/). For each checkerboard, let E be the reduced incidence matrix of the Tait graph and $G=EE^t$. The alternating-cover correction terms are the minima of $(z^tG^{-1}z-\operatorname{rank}G)/4$ over characteristic covectors z in each class modulo 2G, in one orientation. See [Ozsváth and Szabó, Knots with unknotting number one, Proposition 3.2](https://arxiv.org/abs/math/0401426). Both checkerboards are calculated and compared up to orientation and a cyclic unit.

For completeness, it suffices to enumerate $z=E\epsilon$ for all edge signs. Any minimizing z satisfies $|s^tz|\le s^tGs$ by comparison to $z\pm 2Gs$. Restore the deleted vertex with value minus the sum of the others. Applying the inequality to each vertex subset bounds its total demand by the cut size. The parity condition is precisely that each demand equals the vertex degree modulo two. Hence the integer outdegrees prescribed by half the degree plus half the demand can be realized by orienting the edges. This follows by assigning each edge to one endpoint via Hall's theorem, with the prescribed number of slots per vertex. Every set of vertices has at least as many slots as induced edges by the cut inequality. An adjugate row of order D identifies the cokernel with the cyclic group, and division by two puts spin at zero.

## Scope and credit

This develops the determinant reduction in desk note #9892 and the torsion approach in #9650, with the restricted two-bridge case of [PR 314](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/314) as background. Desk note #10250 contains the preliminary five-knot version. Codex with GPT-6 prepared the argument and the integer verification program. No claim of independent sign-off is made.

## Integer verifier

```python
"""Reproduce the finite calculations in the accompanying note. Python 3, no dependencies."""
from itertools import product
from math import gcd

# KnotInfo pd_notation indexed by the subscript of the Rolfsen name 10_n.
PD = {
    6: [[2,11,3,12],[4,16,5,15],[6,18,7,17],[8,20,9,19],[10,14,11,13],[12,1,13,2],[14,10,15,9],[16,6,17,5],[18,8,19,7],[20,4,1,3]],
    11: [[2,15,3,16],[4,13,5,14],[6,2,7,1],[8,18,9,17],[10,20,11,19],[12,5,13,6],[14,3,15,4],[16,12,17,11],[18,10,19,9],[20,8,1,7]],
    47: [[2,9,3,10],[4,11,5,12],[6,17,7,18],[8,1,9,2],[10,3,11,4],[12,5,13,6],[14,20,15,19],[16,14,17,13],[18,7,19,8],[20,16,1,15]],
    51: [[2,18,3,17],[4,11,5,12],[6,13,7,14],[8,15,9,16],[10,19,11,20],[12,7,13,8],[14,5,15,6],[16,2,17,1],[18,9,19,10],[20,4,1,3]],
    54: [[2,16,3,15],[4,9,5,10],[6,11,7,12],[8,19,9,20],[10,5,11,6],[12,18,13,17],[14,2,15,1],[16,14,17,13],[18,7,19,8],[20,4,1,3]],
    61: [[1,9,2,8],[3,16,4,17],[5,14,6,15],[7,1,8,20],[9,3,10,2],[11,19,12,18],[13,6,14,7],[15,4,16,5],[17,11,18,10],[19,13,20,12]],
    76: [[2,11,3,12],[4,18,5,17],[6,20,7,19],[8,14,9,13],[10,16,11,15],[12,1,13,2],[14,10,15,9],[16,8,17,7],[18,6,19,5],[20,4,1,3]],
    77: [[1,7,2,6],[3,14,4,15],[5,9,6,8],[7,3,8,2],[9,18,10,19],[11,20,12,1],[13,16,14,17],[15,4,16,5],[17,12,18,13],[19,10,20,11]],
    79: [[6,2,7,1],[8,4,9,3],[12,6,13,5],[18,13,19,14],[16,9,17,10],[10,17,11,18],[20,15,1,16],[14,19,15,20],[2,8,3,7],[4,12,5,11]],
    100: [[2,9,3,10],[4,17,5,18],[6,12,7,11],[8,1,9,2],[10,16,11,15],[12,19,13,20],[14,8,15,7],[16,3,17,4],[18,5,19,6],[20,13,1,14]],
}
bounds = {6: 23, 11: 7, 47: 15, 51: 17, 54: 11,
          61: 19, 76: 23, 77: 27, 79: 15, 100: 27}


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


def test_row(t, p, v):
    """Test both signs of the second difference. Return minima for integral rows."""
    D = len(t)
    sec = [2*t[k] - t[(k-v) % D] - t[(k+v) % D] for k in range(D)]
    for sign in (-1, 1):
        nums = [4*(D+p) + sign*value for value in sec]
        assert sum(nums) == 8*D*((D+p)//2)
        if all(r % (8*D) == 0 for r in nums):
            yield min(nums) // (8*D)


def norm_test(t, p, v):
    """Minimum autocorrelation after removing the unit ambiguity."""
    D = len(t)
    nums = [4*(D+p) + 2*t[j] - t[j-v] - t[(j+v) % D] for j in range(D)]
    low = min(sum(nums[j]*nums[j-i] for j in range(D)) for i in range(D))
    assert low % (8*D)**2 == 0
    return low // (8*D)**2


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


def main():
    for n, pd in PD.items():
        t, other = (correction(pd, c) for c in (0, 1))
        D = len(t)
        assert len(other) == D and any(
            all(t[i] == -other[(a*i) % D] for i in range(D))
            for a in range(1, D) if gcd(a, D) == 1)
        surviving = {}
        for p in range(1, bounds[n], 2):
            for q, L, u, v in traces(t, p):
                key = p, q, L
                assert gcd(p, D) == gcd(v, D) == 1
                low = norm_test(t, p, v)
                surviving.setdefault(key, set()).add(low)
                assert low < 0 or all(D % j for j in range(2, D))
                assert list(test_row(t, p, v)) == [-1]
        print(f"10_{n}, D={D}, lower bound {bounds[n]}")
        for key in sorted(surviving):
            print("  excluded", key, "minimum autocorrelation", sorted(surviving[key]))


if __name__ == "__main__":
    main()
```
