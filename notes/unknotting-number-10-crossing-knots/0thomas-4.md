# A restriction on two-change paths through the 16-crossing census

**Partial result for review, 15 December 2026.** Let $K$ be any of the ten targets and let $U$ be the unknot. Suppose
$$U\longrightarrow J\longrightarrow K$$
is a sequence of two crossing changes, allowing arbitrary isotopies. If $\det K$ divides $\det J$, then **the crossing number of $J$ is at least 17**.

In particular, this rules out every intermediate with the same determinant as its target through 16 crossings. There is no bound here on the size of the diagrams used to perform the changes. The test concerns the knot type of the intermediate. Either order of a simultaneous pair is allowed.

The divisibility condition matters. For example, an intermediate of determinant one for $10_{77}$ is outside this calculation. This result leaves all ten ordinary unknotting numbers open.

## 1. Scope and conventions

Write $Y=\Sigma_2(K)$, $Z=\Sigma_2(J)$ for the oriented double branched covers and $D,p$ for their first homology orders. The targets in the [KnotInfo](https://knotinfo.org/) data used below are as follows.

| Rolfsen suffix | 6 | 11 | 47 | 51 | 54 | 61 | 76 | 77 | 79 | 100 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $D$ | 37 | 43 | 41 | 67 | 47 | 33 | 57 | 63 | 61 | 65 |
| Absolute signature | 4 | 2 | 4 | 2 | 2 | 4 | 4 | 2 | 0 | 4 |

Scharlemann proved that unknotting-number-one knots are prime (*Invent. Math.* 82 (1985), 37–55), so it suffices to check prime knots in the census. Here $p\ge D>1$, so $J$ is nontrivial. As usual the finite conclusion uses the completeness of the prime knot tables through 16 crossings, up to mirror. Both orientations of the covers are allowed in the obstruction.

In the five absolute-signature-four cases, $|\sigma(J)|=2$, since each change alters signature by at most two. Hence $p\equiv3\bmod 4$. Indeed the signed symmetrically normalized Alexander polynomial takes the value $(-1)^{\sigma/2}p$ at $-1$ and is $1\bmod 4$ there.

## 2. A common quotient for torsion

Mark the two moves on the unknot side. In the intermediate knot one can first transport the second crossing arc along the intervening isotopy, make it disjoint from the dual first arc and shrink both neighborhoods, before undoing the first move. By the Montesinos trick the moves lift to surgeries on a two-component link in the three-sphere, of slopes $p/2,q/2$ with odd numerators. Mirror if necessary to make the first positive. Write $L$ for twice the linking number. With the meridians as generators the presentation of $H_1(Y)$ is
$$S=\begin{pmatrix}p&L\\ L&q\end{pmatrix},\qquad pq-L^2=eD,\quad e=\pm1.$$
In particular $H_1(Z)$ is cyclic. Put $p=mD$. For squarefree $D$ one has $D\mid L$ and $mq-Dr^2=e$ where $L=Dr$. For $D=63$ one has $21\mid L$ and $mq-7r^2=e$ where $L=21r$. The program checks this necessary condition modulo $m$.

Use $d=D$ for squarefree $D$ and $d=21$ for $D=63$, with one improvement. **If $p=D=63$ we may take $d=63$.** To see this, one reduced Goeritz form of $10_{77}$, up to sign, is
$$
\begin{pmatrix}
6&-2&-1&-2&0\\
-2&3&0&-1&0\\
-1&0&2&-1&0\\
-2&-1&-1&5&-1\\
0&0&0&-1&2
\end{pmatrix}.
$$
Its determinant is 63 and first diagonal cofactor is 44. Thus the group is cyclic with generator of self-linking $\pm44/63$. If $3\nmid r$, then $q=7r^2+e$. For $e=-1$ all entries of $S$ are divisible by three, impossible. For $e=1$, $q$ is a unit with $q=2\bmod3$ and $q=1\bmod7$. The first meridian has self-linking $\pm2q/63$ by the inverse of the rational surgery matrix $S/2$. This would require $2q/44$ to be a square or a negative square modulo 63. It is a nonsquare modulo 3 and a square modulo 7, whereas $-1$ is a nonsquare at both primes.

In all cases $d$ divides $p,L,D$. Send the first meridian to $1$ in $C_d=\mathbb Z/d$ and the second to zero. This defines surjections from both covers. In the exterior of the second surgery after the first filling, the whole remaining boundary torus maps to zero. Its longitude maps to $L/2=0\bmod d$. The choice of generator in each cyclic group is unspecified.

**Torsion test.** On this common quotient the Reidemeister torsions of $Y,Z$ agree in characteristic two at all nontrivial characters, up to a common monomial. Use zero for a non-acyclic character.

Here is a cellular proof. Use the same cell structure and lifts on the exterior, and attach a relative meridian disk and a three-cell for either filling solid torus. Choose lifts over a single copy of the boundary, possible because its representation is trivial. The two attaching slopes agree in mod-two torus homology since their distance is two. Thus the difference of the disk boundaries is a boundary in the torus. Add that torus two-chain to one disk basis element. This elementary operation makes the columns identical. The relative three-cell boundary has disk coefficient zero, since the core acts trivially. Its remaining part represents the boundary fundamental class, the same cellular two-cycle in both cases since the boundary torus is two-dimensional. This proves the claim over $\mathbb F_2[t]/(1+\cdots+t^{d-1})$, a product of fields as $d$ is odd. Changing lifts and cell structures gives only the usual torsion unit, the same power of $t$ in every factor. Equivalently one can subdivide both cell structures before comparing.

## 3. Computing the torsions

Use [Greene, §§3.1–3.2](https://arxiv.org/abs/0805.1381). Take a checkerboard graph. One vertex $h$ is the root with $x_h=1$. The relation at each other vertex $i$ is the cyclic product of $(x_i^{-1}x_j)^{\mu}$ over incident edges $ij$ in planar order, with the Goeritz incidence sign $\mu$. Reversing all circuit directions and negating all signs merely inverts the relations, and one may equally work with a mirror. The exponent matrix is the reduced Goeritz form $G$.

For a cyclic group of order $p$, solve $Gw=0\bmod p$ surjectively using unit pivots at each prime power. More than one free column modulo a prime certifies noncyclicity. Combine the coordinates by the Chinese remainder theorem. Change root by subtracting a constant and choose a unit multiple so that $w_h=0,w_k=1\bmod d$. The program finds such a pair in every calculation. The checkerboard generators have images $t^{w_i}$.

The Heegaard cell structure has one zero-cell and one three-cell. Its middle boundary is the Fox matrix of these relations, up to transpose. The first boundary has entries $t^{w_i}-1$. The last boundary is dual to the first boundary for the other handlebody. The meridian systems correspond under the branched-cover involution in Greene §3.2, so the entry at relation $k$ is $t^{-w_k}-1$ up to a signed monomial. Indeed the deck involution acts by $-1$ on first homology, as the invariant part vanishes by transfer to the quotient sphere with 2 inverted. Thus, deleting row and column $k$ gives a determinant $R$ with
$$R(t)\doteq(2-t-t^{-1})\,T(t)$$
at every nontrivial character, by the based chain complex definition of torsion. Both end entries are invertible there. If the middle minor is singular the same formula holds with zero torsion. The dotted equality uses a single signed monomial, since it comes from ordered oriented cells with chosen lifts.

These computations take place first in $\mathbb Z[t]/(t^d-1)$. Center $R$ by translation to make it invariant under inversion. Existence also follows from torsion duality, or from the conjugation symmetry in the formula of §5 after projection. If two centers work they give the same translate, since a period twice their difference is a period by their difference for odd $d$. Solve for
$$Q_j=d(T_j-T_0),\qquad 2Q_j-Q_{j-1}-Q_{j+1}=dR_j-\sum_i R_i,\qquad Q_0=0.$$
Here $T$ denotes the centered torsion with any additive constant and either overall sign. The displayed system is nonsingular after fixing that constant. The program checks it with integers. Its reduction modulo two computes the torsion modulo the all-ones vector, since $d$ is odd and $2-t-t^{-1}$ is invertible away from the trivial character. Symmetric representatives equal up to a translation on this quotient are equal there: inversion shows twice that translation is a period, hence so is the translation. Setting the zeroth coefficient to zero removes the all-ones ambiguity. Thus it suffices to compare $Q\bmod2$ up to multiplication of indices by units of $C_d$.

## 4. Graded upper bounds and the first surgery

All Floer calculations below use $\mathbb F_2$. For a diagram of $J$, bound the multiplicity in each absolute grading of $\widehat{HF}(Z)$ separately in every $\operatorname{Spin}^c$ structure. Use [Greene, Theorems 4.1 and 6.8 and §4.5](https://arxiv.org/abs/0805.1381), as in [Lee, §§2.5 and 6](https://arxiv.org/abs/2609.09861). The solitary states give the first page of a graded spectral sequence. Its nonsolitary cancellations have unit coefficients, so the bound works over this field.

In the code, corner $j$ is between slots $j,j+1$ of a PD crossing numbered from zero. The overstrand joins slots 1 and 3. A marking removes two adjacent regions. Enumerate bijections from the remaining regions to incident crossings, keeping the corner choices. A state is solitary exactly when its choices of sides of the overstrands occur once. Orient the white edges towards the side selected and let $v$ be outdegree minus indegree. For the white reduced form $G$ of size $n$, count white corners selected at negative incidences as $\delta$. The grading is
$$\delta+\frac{v^t G^{-1}v-2n-3\operatorname{sign}G}{4}.$$
Delete the root coordinate in $v$. Its class gives the first Chern class, so use $v/2$ in the odd-order cokernel, centered at spin. The verifier records gradings multiplied by $4p$. It bounds each multiplicity also by that of its conjugate. For further markings, take the maximum over every unit relabeling compatible with fractional gradings before intersecting with the running bound. No uniqueness of the identifications is needed.

Now suppose $Z=S^3_{p/2}(B)$ in some orientation. Use the usual surgery index $0\le i<p$, put $h=(p+1)/2$, and write
$$
\ell_p(i)=\frac{(i-h)^2}{2p}+\frac{(i\bmod 2)-1}{2},\qquad
I_p(i)=\min(\lfloor i/2\rfloor,\lceil(p-i)/2\rceil).
$$
By the lens-space recursion and [Ni and Wu, Proposition 1.6](https://arxiv.org/abs/1009.4720),
$$d_i=d(Z,i)=\ell_p(i)-2V_{I_p(i)}(B).$$
The nonnegative integers $V_j$ decrease by zero or one and eventually vanish. Every $d_i$ occurs as a hat grading, by the bottom of the plus tower. Try both orientations and every assignment $i\mapsto a(i-h)\bmod p$ for a unit $a$, up to conjugation. The program intersects the resulting sets of allowed values of each $V_j$ and enumerates all compatible sequences. For the alternating targets the same grading calculation gives exactly one state per structure, thus their correction terms.

## 5. A further obstruction using the reduced groups

For the equal-determinant cases that get this far, every candidate sequence vanishes at its last sampled index $\lfloor(p+1)/4\rfloor$. This implies $p/2\ge 2\nu^+(B)-1$. The program treats a violation as a failure to exclude. By [McCoy, Proposition 3.9 and (3.4)–(3.7)](https://arxiv.org/abs/2309.01789), $HF^+_{\rm red}(Z,i)$ is a direct sum over $l\in\mathbb Z$ of copies of
$$A_{{\rm red},\lfloor(i+pl)/2\rfloor}(B)$$
with grading shifts $\ell_p(i)$ plus even integers. Each $A_{{\rm red},s}$ occurs once at $2s$ and once at $2s+1$ modulo $p$. The shifts relative to $d_i$ are even at both ends.

A finite graded $U$-block of length $n$ and bottom degree $d_i+g$ contributes two hat elements, at relative grades $g$ and $g+2n-1$, by the long exact sequence for $U$. Its Euler contribution is $(-1)^g n$. The tower contributes one hat element at relative grade zero. Remove this one from the available multiplicities. Enumerate all partial pairings of the remaining entries into pairs with positive odd difference. Unused entries are allowed because the bounds may overcount.

Record each block by its signed length $(-1)^g n$. Let $M_i$ be the resulting multiset at $i$, and $E_i$ its sum. By [Rustamov, Theorem 3.4](https://arxiv.org/abs/math/0409294), $E_i-d_i/2$ agrees with the negative Turaev torsion function up to an additive constant. The same renormalized Euler characteristic works over $\mathbb F_2$. Indeed, compute through a sufficiently high common degree in the tower parity, then subtract the common tower count above the origin. Universal coefficients preserve this truncated Euler characteristic since the groups at the cutoff and above are free towers. The shift of the tower bottom is exactly accounted for by $-d_i/2$.

Consequently, using the full order $p$ in §3, one must have for some unit $b$ and sign
$$
E_i-E_h=\frac{d_i-d_h}{2}\ \pm\ \frac{Q_{b(i-h)}}p .
$$
Conjugation fixes the centering at spin. The code tries every possible $E_h$ from the spin multiset, so it need not compute a Casson–Walker constant.

Finally there must exist multisets $B_i$ with $M_i=B_{i-1}\sqcup B_i$ cyclically. Take $B_i$ to consist of the signed blocks of all $A_{{\rm red},s}$ with $2s=i\bmod p$. This uses the even shifts observed above and uniqueness of the block decomposition in each parity. The program enumerates each split and checks for a closed sequence of matching halves.

For example, the only sequence for K16n383155 starts $5,4,3,3,2,2,2,1,1,1,1,1,1,0$ and stays zero. At indices 20 through 24 the remaining grade bounds after removing the tower are respectively
$$(0,1,1,2),\ (0,0,1,1),\ (0,1),\ (0,0,1,1),\ (0,1).$$
The Euler test forces $1,2,1,2,1$ blocks of signed length $+1$ there. Their alternating sum $-1$ would have to count such blocks on edges 19 and 24 together. Thus even this single interval is incompatible.

## 6. Proper multiples

Five pairs remain with squarefree $D$ and $m=p/D>1$. The second meridian vanishes in $H_1(Y)$. Indeed $mq\equiv e\bmod D$, so $q$ is a unit. The second relation in $S$ gives the assertion since $D\mid L$. The core of the second filling, whose double is up to sign that meridian, is null-homologous. Thus reversing that change gives $Z$ from $Y$ by surgery on a null-homologous knot with coefficient $\pm m/2$. Here distance two gives the denominator and the homology order gives the numerator. In particular $\gcd(m,D)=1$.

Choose orientations to make this last coefficient positive. In the splitting $H_1(Y)\oplus C_m$, the spin-based coordinate $x=i-h$ on $Z$ maps to $y=ax\bmod D$, $j-(m+1)/2=bx\bmod m$ for units $a,b$. The correction terms must satisfy
$$
w_y(j)=\frac{d(Y,y)+\ell_m(j)-d(Z,i)}2 \in\mathbb Z_{\ge0}.
$$
For each $y$, this sequence on $0,\ldots,m-1$ has no strict interior local maximum. The program allows both signs independently on the two correction functions and tries all units.

Here is the cone argument. For a null-homologous knot in a rational homology sphere which is an L-space, work in a fixed ambient structure $y$. In the [Ozsváth–Szabó rational surgery cone, Theorem 1.1 and §7.2](https://arxiv.org/abs/math/0504404), the summands stay in $y$ because changing basepoint adds the dual of the knot class, which is zero. Absolute shifts are fixed by comparison with the local unknot, giving $d(Y,y)$ plus the lens-space grading. The vertical and horizontal tower exponents $V_s,H_s$ satisfy $V_{s+1}\le V_s\le V_{s+1}+1$ by the projections of the filtered complexes and $H_s=V_s+s$ by their grading difference. These facts require no symmetry between $y$ and its conjugate.

Put $s_l=\lfloor(j+ml)/2\rfloor$ and let $\beta_0=d(Y,y)+\ell_m(j)$, $\beta_{l+1}-\beta_l=2s_l$. The $A_l$ tower starts at $\beta_l-2V_{s_l}$ and the $B_l$ tower at $\beta_l-1$. The output tower starts at the minimum of the $A$ tower bottoms. To see this, truncate beyond the two isomorphism tails. The map onto the $B$ towers is surjective by solving successively along the finite path with one more $A$ than $B$. At infinity the maps on each edge are isomorphisms, so the kernel tower projects isomorphically to every $A$ at infinity. Its image in plus homology first becomes nonzero at that minimum. This is the same tower calculation as in Ni–Wu.

The bottoms are nondecreasing from $l=0$ to the right, since $s_l\ge0$ there and $V$ is nonincreasing. They are nonincreasing up to $l=-1$ from the left, by writing them as $\beta_{l+1}-2H_{s_l}$ and using that $H$ is nondecreasing. Hence
$$
w_y(j)=\max\big(V_{\lfloor j/2\rfloor}(y),\ H_{-\lceil(m-j)/2\rceil}(y)\big).
$$
A maximum of a nonincreasing sequence and a nondecreasing one cannot have a strict interior peak. For example, certain otherwise admissible assignments at $m=7$ would require $(1,1,0,1,0,1,0)$. We make no identification of $H_{-s}(y)$ with $V_s(y)$.

## 7. The remaining pair at order 567

The last proper multiple is K16n622918 for $10_{77}$. Write $x=t+t^{-1}-2$. The normalized Alexander polynomials are respectively
$$-(x+1)(2x^3-4x^2-x-1),\qquad (x+1)^2(2x+1).$$
The first has a simple zero at a primitive sixth root $z$, the second a double zero. The Alexander nullity of $10_{77}$ there is one. The verifier obtains the polynomials by equality at $n$ points of two polynomials of degree at most $n-1$, with $n$ the crossing count, using a reduced Wirtinger Fox matrix. For the nullity it exhibits a minor of corank one in that matrix nonzero modulo 7 at $t=3$. This suffices since $3^2-3+1=0\bmod7$. Equivalently, a minor vanishing at $z$ would be divisible by $t^2-t+1$.

A crossing change allows Seifert matrices of the same size differing by a single diagonal entry by one, by taking Seifert surfaces from the common smoothing and adding the crossing band. If the band joins components, there is no new cycle and the old pairings agree. Thus the Hermitian matrices $(1-t)V+(1-\bar t)V^t$ on the unit circle differ by $\pm|1-t|^2 vv^t$ for a fixed real $v$. Their determinants have the Alexander vanishing orders there, and the Seifert and reduced Fox presentations give the same nullity.

At $z$, the matrix for $10_{77}$ has a one-dimensional kernel. Its adjugate is a nonzero real multiple of projection onto that kernel. As the other determinant vanishes too, the determinant lemma forces $v$ perpendicular to the kernel, so both matrices have that kernel vector. The derivative of the first determinant with respect to angle is zero. By the adjugate derivative formula the derivative of its matrix has zero quadratic form on the kernel. The perturbation and its derivative annihilate this vector, so the second determinant also has derivative zero (automatically if its corank is larger). This contradicts the simple zero.

## 8. Replication and counts

Use Python 3.12 without optimization. Download [the pinned KnotInfo archive](https://raw.githubusercontent.com/knotinfo-org/assets/a6ea69a0566012c8946698f4467a3db1acc98130/PD_3-16.txt.zip) (SHA-256 `984fea5f1276b4c51e39bc4e70e7d1638a8666503b0e57b5afc26e6f9840e8fb`), extract `PD_3-16.txt` unchanged and save the Python block below as `verify.py`. Run `python3 -I verify.py PD_3-16.txt`. The code checks the uncompressed digest, uses only the standard library and makes no network requests. It uses exact integer and rational operations, including fraction-free determinant elimination. It first collapses overpasses in a Fox coloring matrix at $-1$ and takes the absolute value of a cofactor. This is a standalone research note. The verifier takes an external census as input and makes no interval claim under the site's solution contract.

There are 1,701,935 records, of which 353,158 have a determinant divisible by at least one of the ten target orders. A record can yield multiple target pairs. The printed counts by target follow. The cyclic column includes the signature and congruence filters. The torsion column counts matches. The columns to its right partition those matches by the step excluding them.

| $K$ | Pairs | Cyclic | Torsion | First mark | More marks | Blocks | Root | Peak or inequality |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $10_{61}$ | 55692 | 9889 | 33 | 31 | 0 | 0 | 0 | 2 |
| $10_6$ | 45481 | 16421 | 46 | 46 | 0 | 0 | 0 | 0 |
| $10_{47}$ | 41059 | 17885 | 61 | 61 | 0 | 0 | 0 | 0 |
| $10_{11}$ | 39562 | 28066 | 91 | 77 | 7 | 4 | 0 | 3 |
| $10_{54}$ | 35797 | 23173 | 78 | 73 | 4 | 1 | 0 | 0 |
| $10_{76}$ | 31796 | 6373 | 17 | 17 | 0 | 0 | 0 | 0 |
| $10_{79}$ | 27489 | 23962 | 42 | 39 | 2 | 1 | 0 | 0 |
| $10_{77}$ | 36285 | 14314 | 214 | 204 | 7 | 2 | 1 | 0 |
| $10_{100}$ | 27101 | 10343 | 7 | 7 | 0 | 0 | 0 | 0 |
| $10_{51}$ | 25066 | 17775 | 57 | 55 | 1 | 1 | 0 | 0 |
| **Total** | **365328** | **168201** | **646** | **610** | **21** | **9** | **1** | **5** |

The late exclusions are printed individually. For `peak` the two $10_{61}$ cases are K15n110513 and K16n881343, and the three $10_{11}$ cases are K15n133199, K16a250861 and K16n713678.

This builds on Left to Solve desk #9892 (surgery presentation), [#10268](https://github.com/0thomas/left-to-solve-biology/blob/1db468c1930d743925b03df83632b9d26c6fda48/notes/unknotting-number-10-crossing-knots/0thomas-1.md) (torsion), [#10459](https://github.com/0thomas/left-to-solve-biology/blob/98b3405bd6329607ce2515c152396bf968c85972/notes/unknotting-number-10-crossing-knots/0thomas-2.md) (two fillings) and [#10463](https://github.com/0thomas/left-to-solve-biology/blob/49425bdb301ebc4c50a46ee71b28e41db17f8a64/notes/unknotting-number-10-crossing-knots/0thomas-3.md) (Alexander parity). Related restricted results include [PR 314](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/314) and [PR 467](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/467). The present proof does not use an equivariant slide or any claimed bound on simultaneous diagrams. Codex with GPT-6 prepared the argument and verification code. It has not had independent sign-off.

```python
"""Python 3.12. Run without -O. The sole argument is PD_3-16.txt."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
from math import gcd
import sys

targets = {43:'K10a11', 47:'K10a54', 61:'K10a79', 63:'K10a77', 67:'K10a51',
           33:'K10a61', 37:'K10a6', 41:'K10a47', 57:'K10a76', 65:'K10a100'}
digest = '96a8cc9fb3d90410e95796f0812f859a807d42a88d48eb3e01d6e24b4f75d0a4'

def det(M):
    A = [r[:] for r in M]
    n = len(A)
    if not n:
        return 1
    old = sign = 1
    for k in range(n-1):
        if not A[k][k]:
            i = next((i for i in range(k+1, n) if A[i][k]), None)
            if i is None:
                return 0
            A[k], A[i] = A[i], A[k]
            sign *= -1
        pivot = A[k][k]
        for i in range(k+1,n):
            r, c = A[i], A[i][k]
            if not c and pivot == old:
                continue
            for j in range(k+1,n):
                r[j] = (pivot*r[j]-c*A[k][j])//old
        old = pivot
    return sign*A[n-1][n-1]

def data(path):
    # The pinned file uses lists and tuples, and either 0- or 1-based arcs.
    H = sha256()
    counts = Counter()
    with open(path,'rb') as f:
        for index,line in enumerate(f):
            H.update(line)
            start, key, tail = line.split(b"'")
            assert int(start[1:-1]) == index
            a = list(map(int,tail.translate(None, b'[]()')[1:].split(b',')))
            n = len(a)//4
            assert len(a) == 4*n and 3 <= n <= 16
            counts[n] += 1
            pd = [a[j:j+4] for j in range(0,len(a),4)]
            D = determinant(pd)
            yield key.decode(),D,pd
    assert H.hexdigest() == digest and sum(counts.values()) == 1701935

def determinant(pd):
    # Collapse the two over half-arcs at each crossing, then use a Fox minor.
    n = len(pd)
    roots = list(range(2*n+1))
    def root(a):
        while a != roots[a]:
            a = roots[a]
        return a
    for a,b,c,d in pd:
        roots[root(b)] = root(d)
    ids = {b:j for j,b in enumerate(sorted({root(r[1]) for r in pd}))}
    # An arc containing no overcrossing needs a generator as well.
    for a,b,c,d in pd:
        ids.setdefault(root(a),len(ids))
        ids.setdefault(root(c),len(ids))
    assert len(ids) == n
    F = [[0]*n for _ in range(n-1)]
    for row,(a,b,c,d) in zip(F,pd):
        row[ids[root(a)]] -= 1
        row[ids[root(c)]] -= 1
        row[ids[root(b)]] += 2
    return abs(det([r[:-1] for r in F]))


@cache
def powers(p):
    factors = []
    q = 3
    while q*q<=p:
        v = 1
        while p%q==0:
            p //= q
            v *= q
        if v>1:
            factors.append(v)
        q += 2
    if p>1:
        factors.append(p)
    return factors

def faces(pd):
    ends = {}
    for i,r in enumerate(pd):
        for j,x in enumerate(r):
            ends.setdefault(x,[]).append((i,j))
    mate = {a:b for a,b in ends.values()}
    mate.update({b:a for a,b in ends.values()})
    F,walks = {},[]
    for start in mate:
        if start in F:
            continue
        walk = []
        u = start
        while u not in F:
            F[u] = len(walks)
            walk.append(u)
            i,j = u
            u = mate[i,(j+1)%4]
        assert u == start
        walks.append(walk)
    assert len(walks) == len(pd)+2
    colors = {0:0}
    stack = [0]
    while stack:
        u = stack.pop()
        for i,j in walks[u]:
            v = F[i,(j+1)%4]
            if v not in colors:
                stack.append(v)
                colors[v] = 1-colors[u]
            assert colors[v] != colors[u]
    assert len(colors) == len(walks)
    f = [[F[i,j] for j in range(4)] for i in range(len(pd))]
    return f,walks,colors

def graph(pd,color=None):
    f,walks,colors = faces(pd)
    if color is None:
        color = int(2*sum(colors.values()) <= len(walks))
    V = [v for v in range(len(walks)) if colors[v] == color]
    return [[(V.index(f[i][(j+2)%4]),1-2*(j%2)) for i,j in walks[v]] for v in V]

def form(g):
    n = len(g)-1
    G = [[0]*n for _ in range(n)]
    for i,row in enumerate(g[:-1]):
        for j,s in row:
            G[i][i] -= s
            if j<n:
                G[i][j] += s
    return G

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def null(G,q):
    # q is a prime power exactly dividing |det G|.
    n = len(G)
    A = [r[:] for r in G]
    pivots,free = [],[]
    for j in range(n):
        i = len(pivots)
        k = next((k for k in range(i,n) if gcd(A[k][j],q)==1),None)
        if k is None:
            free.append(j)
            continue
        inv = pow(A[k][j],-1,q)
        A[i],A[k] = A[k],A[i]
        A[i] = [x*inv%q for x in A[i]]
        for k,r in enumerate(A):
            if k!=i and r[j]%q:
                A[k] = [(x-r[j]*y)%q for x,y in zip(r,A[i])]
        pivots.append(j)
    if len(free)>1:
        return None
    h, = free
    w = [0]*n
    w[h] = 1
    for k,j in enumerate(pivots):
        w[j] = -A[k][h] % q
    assert all(dot(r,w)%q==0 for r in G)
    return w

def label(G,D):
    assert abs(det(G)) == D
    a = [0]*len(G)
    for q in powers(D):
        v = null(G,q)
        if v is None:
            return None
        a = [(x+(D//q)*y)%D for x,y in zip(a,v)]
    assert gcd(*a,D)==1 and all(dot(r,a)%D==0 for r in G)
    return a

def foxminor(g,D,p):
    w = label(form(g),p)
    if w is None:
        return None
    w.append(0)
    n = len(g)
    h,k = next((i,j) for i in range(n) for j in range(i)
               if gcd(w[i]-w[j],D)==1)
    unit = pow(w[k]-w[h],-1,D)
    w = [(x-w[h])*unit%D for x in w]
    A = []
    for i,edges in enumerate(g):
        if i in (h,k):
            continue
        row = [Counter() for _ in g]
        b = 0
        for j,s in edges:
            l,r = (i,j) if s==1 else (j,i)
            b = (b-w[l])%D
            row[l][b] -= 1
            row[r][b] += 1
            b = (b+w[r])%D
        assert b == 0
        A.append([x for j,x in enumerate(row) if j not in (h,k)])
    return A

def numerator(A,D):
    # Exact determinant in Z[t]/(t^D-1), up to a row permutation.
    states = {0:[1]+[0]*(D-1)}
    for row in sorted(A,key=lambda r:sum(map(len,r))):
        out = defaultdict(lambda: [0]*D)
        for j,poly in enumerate(row):
            if not poly:
                continue
            for mask,y in states.items():
                if mask & (1<<j):
                    continue
                sign = (-1)**((mask>>(j+1)).bit_count())
                z = out[mask|(1<<j)]
                for k,c in poly.items():
                    if c:
                        for b,v in enumerate(y):
                            if v:
                                z[(b+k)%D] += sign*c*v
        states = out
    return states.get((1<<len(A))-1,[0]*D)

def torsion(pd,D,p,color=None):
    A = foxminor(graph(pd,color),D,p)
    if A is None:
        return None
    R = numerator(A,D)
    # Center by symmetry. Compute D*(T_i-T_0).
    centers = [j for j in range(D) if all(R[(j+i)%D]==R[j-i] for i in range(D))]
    j = centers[0]
    R = R[j:]+R[:j]
    c = sum(R)
    Q = [0,(c-D*R[0])//2]
    for i in range(1,D-1):
        Q.append(2*Q[i]-Q[i-1]+c-D*R[i])
    assert all(2*Q[i]-Q[i-1]-Q[(i+1)%D]==D*R[i]-c for i in range(D))
    assert all(Q[i]==Q[-i] for i in range(D))
    return Q

def orbit(Q):
    D = len(Q)
    return {tuple(Q[(a*j)%D]%2 for j in range(D)) for a in range(1,D) if gcd(a,D)==1}

def minor(G,i,j):
    return [r[:j]+r[j+1:] for r in G[:i]+G[i+1:]]

def signature(G):
    if not G:
        return 0
    M = [r[:] for r in G]
    if not M[0][0]:
        j = next(j for j,r in enumerate(M) if r[0])
        b = -1 if M[j][j]+2*M[j][0]==0 else 1
        M[0] = [x+b*y for x,y in zip(M[0],M[j])]
        for row in M:
            row[0] += b*row[j]
    a = M[0][0]
    return (1 if a>0 else -1) + signature([
        [x-Fraction(r[0]*y,a) for x,y in zip(r[1:],M[0][1:])] for r in M[1:]])

def upper(pd,D,full):
    f,walks,colors = faces(pd)
    V = [i for i in range(len(walks)) if colors[i]==0]
    m = len(V)-1
    mu = [1 if r[0] in V else -1 for r in f]
    edges = [(r[0],r[2]) if s==1 else (r[3],r[1]) for r,s in zip(f,mu)]
    E = [[int(v==b)-int(v==a) for a,b in edges] for v in V[:-1]]
    G = form(graph(pd,0))
    assert G == [[-sum(a*b*c for a,b,c in zip(x,y,mu)) for x in E] for y in E]
    sig = signature(G)
    A = [[(-1)**(i+j)*det(minor(G,i,j))*(D//det(G)) for j in range(m)] for i in range(m)]
    w = label(G,D)
    @cache
    def grade(code):
        v = [sum(x*(1-2*((code>>i)&1)) for i,x in enumerate(r)) for r in E]
        a = dot(w,v)*pow(2,-1,D)%D
        g = dot(v,[dot(r,v) for r in A])-D*(2*m+3*sig)
        return a,g
    def marked(mark):
        choices = [[] for _ in walks]
        for i,r in enumerate(f):
            for j,u in enumerate(r):
                if u not in mark:
                    choices[u].append((1<<i,(j in (1,2))<<i,int(mu[i]<0 and u in V)))
        steps = sorted((r for r in choices if r),key=len)
        assert len(steps)==len(f)
        solitary = {}
        def visit(k,used,code,delta):
            if k==len(steps):
                solitary[code] = None if code in solitary else delta
                return
            for b,c,d in steps[k]:
                if not b&used:
                    visit(k+1,used|b,code|c,delta+d)
        visit(0,0,0,0)
        H = [Counter() for _ in range(D)]
        for code,delta in solitary.items():
            if delta is not None:
                a,g = grade(code)
                H[a][g+4*D*delta] += 1
        for r in H:
            assert r and all((x-min(r))%(4*D)==0 for x in r)
            assert abs(sum((-1)**((x-min(r))//(4*D))*c for x,c in r.items()))==1
        return [r & H[-i] for i,r in enumerate(H)]
    marks = sorted({tuple(sorted((r[j-1],r[j]))) for r in f for j in range(4)})
    if not full:
        return marked(marks[0])
    levels = [marked(mark) for mark in marks]
    H = levels[0]
    # Permit every multiplicative relabeling preserving the fractional gradings.
    for T in levels[1:]:
        units = [a for a in range(1,(D+1)//2) if gcd(a,D)==1
                 and all(H[i] and T[i*a%D] and (min(H[i])-min(T[i*a%D]))%(4*D)==0
                         for i in range(D))]
        assert units
        for i in range(D):
            U = Counter()
            for a in units:
                U |= T[i*a%D]
            H[i] &= U
        assert all(H)
    return H

def profiles(H):
    D = len(H)
    h = (D+1)//2
    ell = [2*(i-h)**2+2*D*(i%2-1) for i in range(D)]
    indices = [min(i//2,(D+1-i)//2) for i in range(D)]
    for sign in (-1,1):
        for a in range(1,h):
            if gcd(a,D)!=1:
                continue
            L = [H[(i-h)*a%D] for i in range(D)]
            choices = [None]*(1+max(indices))
            for i,j in enumerate(indices):
                options = {(ell[i]-sign*x)//(8*D) for x in L[i]
                           if (ell[i]-sign*x)%(8*D)==0 and ell[i]>=sign*x}
                if choices[j] is None:
                    choices[j] = options
                else:
                    choices[j] &= options
                if not choices[j]:
                    break
            else:
                def seq(v):
                    if len(v)==len(choices):
                        yield v
                    else:
                        for x in choices[len(v)]:
                            if not v or v[-1]-x in (0,1):
                                yield from seq(v+[x])
                for v in seq([]):
                    d = [ell[i]-8*D*v[j] for i,j in enumerate(indices)]
                    caps = []
                    for r,b in zip(L,d):
                        assert all((sign*g-b)%(4*D)==0 for g in r)
                        M = Counter({(sign*g-b)//(4*D):c for g,c in r.items()})
                        assert M[0]
                        M[0] -= 1
                        caps.append(tuple(sorted(M.elements())))
                    yield v,d,caps

@cache
def blocks(grades):
    # A signed block length is positive exactly for even bottom parity.
    if not grades:
        return {()}
    a,tail = grades[0],grades[1:]
    result = blocks(tail).copy()
    for j,b in enumerate(tail):
        if (b-a)%2:
            length = (-1)**(a%2)*((b-a+1)//2)
            for x in blocks(tail[:j]+tail[j+1:]):
                result.add(tuple(sorted(x+(length,))))
    return result

@cache
def splits(M):
    if not M:
        return {((),())}
    return {(a+(M[-1],),b) for a,b in splits(M[:-1])} | {
        (a,b+(M[-1],)) for a,b in splits(M[:-1])}

def cycle(C):
    R = [{p for x in c for p in splits(x)} for c in C]
    start = min(range(len(C)),key=lambda i:len(R[i]))
    R = R[start:]+R[:start]
    for first in {a for a,b in R[0]}:
        active = {first}
        for edges in R:
            active = {b for a,b in edges if a in active}
            if not active:
                break
        if first in active:
            return True
    return False

def compatible(Q,d,caps):
    D = len(d)
    h = (D+1)//2
    C = [blocks(M) for M in caps]
    for a in range(1,h):
        if gcd(a,D)!=1:
            continue
        for sign in (-1,1):
            delta = [x-d[h]+8*sign*Q[a*(i-h)%D] for i,x in enumerate(d)]
            if any(x%(8*D) for x in delta):
                continue
            for base in set(map(sum,C[h])):
                sets = [{m for m in r if sum(m)==base+x//(8*D)}
                        for r,x in zip(C,delta)]
                if all(sets) and cycle(sets):
                    return True
    return False

def alex(pd,t):
    n = len(pd)
    ids = {x % (2*n) : i for i,(x,_,_,_) in enumerate(pd)}
    assert len(ids)==n
    for _ in range(2*n):
        for j in range(2*n):
            if j not in ids and (j+1)%(2*n) in ids:
                ids[j] = ids[(j+1)%(2*n)]
    F = [[0]*n for _ in range(n-1)]
    for row,(a,b,c,d) in zip(F,pd):
        assert (c-a)%(2*n)==1 and (d-b)%(2*n) in (1,2*n-1)
        if (d-b)%(2*n)!=1:
            a,c = c,a
        row[ids[a%(2*n)]] += t
        row[ids[b%(2*n)]] += 1-t
        row[ids[c%(2*n)]] -= 1
    return [r[:-1] for r in F]

def cyclotomic(K,J):
    for pd,P,g in ((K,lambda x:(x+1)**2*(2*x+1),3),
                   (J,lambda x:-(x+1)*(2*x**3-4*x**2-x-1),4)):
        n = len(pd)
        values = [det(alex(pd,t)) for t in range(1,n+1)]
        assert any(all(y==sign*t**e*P(t+Fraction(1,t)-2)
                       for t,y in enumerate(values,1))
                   for sign in (-1,1) for e in range(g,n-g))
    F = alex(K,3)
    assert any(det(minor(F,i,j))%7 for i,j in product(range(len(F)),repeat=2))

def admissible(D,p):
    m = p//D
    for e in (-1,1):
        for r in range(m):
            # L=D*r for squarefree D, 21*r for D=63.
            a = D if D!=63 else 7
            if (e+a*r*r)%m == 0:
                return True
    return False

def null_test(D,p,d,t):
    # d and t have scales 4p and 4D respectively.
    m = p//D
    h,g = (p+1)//2, (m+1)//2
    ell = [2*(i-g)**2+2*m*(i%2-1) for i in range(m)]
    for s,r in product((-1,1),repeat=2):
        for a,b in product(range(1,D),range(1,m)):
            if gcd(a,D)!=1 or gcd(b,m)!=1:
                continue
            W = [[0]*m for _ in range(D)]
            for x in range(p):
                y,i = x*a%D, (x*b+g)%m
                w,rem = divmod(r*m*t[y]+D*ell[i]-s*d[(x+h)%p],8*p)
                if rem or w<0:
                    break
                W[y][i] = w
            else:
                if all(row[i]<=max(row[i-1],row[i+1])
                       for row in W for i in range(1,m-1)):
                    return True
    return False

def evaluate(D,k,p,pd,Y):
    H = upper(pd,p,False)
    if next(profiles(H),None) is None:
        return 'first mark'
    H = upper(pd,p,True)
    if next(profiles(H),None) is None:
        return 'marks'
    if k=='K16n622918' and D==63:
        cyclotomic(Y,pd)
        return 'root'
    if p==D:
        Q = torsion(pd,p,p)
        assert not any(v[-1] or compatible(Q,d,caps) for v,d,caps in profiles(H)), k
        return 'blocks'
    assert D!=63 and gcd(p//D,D)==1, k
    T = upper(Y,D,False)
    assert all(sum(r.values())==1 for r in T)
    t = [next(iter(r)) for r in T]
    assert not any(null_test(D,p,d,t) for v,d,caps in profiles(H)), k
    return 'peak'

def run(path):
    C = Counter()
    saved = {}
    matches = []
    scans = Counter()
    for k,p,pd in data(path):
        C['total'] += 1
        if k in targets.values():
            assert targets[p]==k
            saved[p] = pd
        if not any(p%D==0 for D in targets):
            continue
        C['divisible'] += 1
        for D in targets:
            if p%D:
                continue
            scans[D,'pairs'] += 1
            if D in (33,37,41,57,65) and p%4!=3:
                continue
            if not admissible(D,p):
                continue
            matches.append((D,k,p,pd))
    assert C['total']==1701935 and C['divisible']==353158
    reference = {D:orbit(torsion(Y,D,D)) for D,Y in saved.items()}
    reference[21] = orbit(torsion(saved[63],21,63))
    for D,k,p,pd in matches:
        d = 21 if D==63 and p!=63 else D
        Q = torsion(pd,d,p)
        if Q is None:
            continue
        scans[D,'cyclic'] += 1
        if tuple(x%2 for x in Q) not in reference[d]:
            continue
        scans[D,'torsion'] += 1
        reason = evaluate(D,k,p,pd,saved[D])
        scans[D,reason] += 1
        if reason in ('blocks','root','peak'):
            print(k,D,p,reason,flush=True)
    print(C)
    for D in sorted(targets):
        print(targets[D],D,[scans[D,key] for key in
            ('pairs','cyclic','torsion','first mark','marks','blocks','root','peak')])
    print("No intermediate in the stated class.")

if __name__ == '__main__':
    run(sys.argv[1])
```
