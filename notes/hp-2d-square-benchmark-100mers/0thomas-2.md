# A 49-contact S100a fold must have a connected marked set

**Partial result for [hp-2d-square-benchmark-100mers](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers).** In any S100a fold with at least 49 nonbonded HH contacts, the 55 H sites together with the nine P sites flanked by H form a side-connected set. The conclusion concerns these 64 sites only. Connectivity of the full 100-site walk would give no such conclusion by itself. This leaves the connected search for 49 contacts open.

This extends the disconnected-case argument in the S100a [48,49] candidate to one more unit of half-perimeter. The row argument builds on work by mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564), and by bigdog69-lab on S100b in [#921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921). The computation and explanation here were developed with OpenAI Codex (GPT-6).

## Reduction

Write Q for a P flanked by H in the chain, K for the set of H and Q, and p for half the exposed edge count. This is the sum of the horizontal and vertical run counts. Since S100a has 39 consecutive HH bonds, p(H) = 2·55 − 39 − C ≤ 22. Adding any Q with its two H neighbors already present cannot increase p. This also applies inside any component of K.

A component of K of half-perimeter d has width plus height at most d, hence area at most floor(d²/4). The same area bound for a union follows by summing and bounding the sum of squares. Each extreme line contains H. An H-free row inside the box must contain Q, which needs H above and below. Hence successive H-free rows are impossible.

Suppose K is disconnected. Take a component of least half-perimeter d. The uninterrupted blocks of H and Q in order along the chain have lengths 4, 12, 2, 30, 7, 5 and 4. Each belongs to a single component. Thus 3 ≤ d ≤ 11. Try every nonempty proper block subset and d with sufficient area on both sides. The complementary H budget is t = 22−d. For a first, uncolored test put the complementary component boxes into consecutive disjoint column intervals and consecutive disjoint row intervals in the same order. No side adjacencies between boxes arise. The width and height sums together are at most t, so the shorter total is at most nine. These moves preserve H degrees and the availability of the required Q sites. The coloring of the packed boxes is immaterial for this test.

Call a non-H site with at least two H neighbors an X, and a four-H-neighbor H an interior site. All Q are X, and an interior H cannot have a P neighbor along the chain. For the complementary set require at least as many X as Q and at most as many interiors as H positions without a bonded P.

The uncolored dynamic program leaves exactly two possibilities. Block indices in the program start at zero.

| Separated block | d | Remaining H | Remaining Q | t | Minimum and maximum interiors |
| --- | ---: | ---: | ---: | ---: | ---: |
| Positions 7–10 | 4 | 52 | 8 | 18 | 27 |
| Positions 32–33 | 3 | 53 | 9 | 19 | 27 |

In both cases the complement itself has to be connected. In the first row another split would give area at most floor(3²/4)+floor(15²/4) = 58, short of 60. In the second row, all remaining blocks have length at least four, so the smallest additional component needs half-perimeter at least four. The area would be at most floor(4²/4)+floor(15²/4) = 60, short of 62. These estimates follow by assigning the smallest allowed perimeter to one part and the rest to the other, maximizing the sum of the two squared budgets.

## Colored enumeration

Now the complement is a single component, so use its actual colors with both possible checkerboard orientations. Both removed blocks consist entirely of H having a P neighbor, together with any Q in the block. The 27 available interior positions split as 13 odd and 14 even. The first complement needs 26 odd and 26 even H and at least four X of each color. The second needs 27 odd and 26 even H and at least four odd and five even X.

For a nine-bit row y following x, charge its number of runs plus the number of bits in y absent from x. This sums to p. A current row of population k and remaining budget b allow at most j·min(9,k+b−j) H in j future nonempty rows. Each such row costs at least one, and every new column needs a vertical start. Maximize over j. The program allows one internal empty row at a time.

The pending mask records H with all three known neighbors H and non-H with exactly one known neighbor H. New H directly below complete these as interiors and X respectively. Non-H already touching two H are credited immediately. The recurrence minimizes future interiors for each remaining X demand, identifying simultaneous reflection of the current row and pending mask. A single empty row can leave the population unchanged, but two consecutive empty rows are forbidden. This makes the recurrence finite. The second traversal keeps integer color counts and uses the first bound to prune. Both traversals may admit extra layouts.

The 52-H case has no colored survivor. The 53-H case gives 48 layouts for each orientation before the last test. If a candidate with exactly two H neighbors is a Q, it must bond to both. No H can be chain-bonded to two Q here. At an H with k incident two-neighbor candidates, at least max(0,k−1) of them must be omitted. An omission resolves at most two such conflicts. On each of the 96 colored layouts the summed demand is strictly greater than twice the number of surplus X sites. This rules out the last disconnected case.

## Standalone check

Save the following block as `connected.py` and run `python3 -I connected.py` with assertions enabled. It uses only the standard library. The local run took about six CPU seconds. A separate C++ enumeration with a NumPy color check gave the same survivor counts. All pruning and conflict comparisons below are exact.


```python
from functools import cache
from itertools import product
from collections import Counter
import re


def small_dp(w, P):
    M = 1 << w
    pop = int.bit_count
    rv = [int(bin(M + x)[3:][::-1], 2) for x in range(M)]
    area = [
        [max(j * min(w, k + d - j) for j in range(d + 1)) for d in range(P + 1)]
        for k in range(w + 1)
    ]

    @cache
    def steps(x):
        a = []
        for y in range(0 if x else 1, M):
            l = (y << 1) & (M - 1)
            r = y >> 1
            base = ~y & ((l & r) | (x & (l | r)))
            t = (x & y & l & r) | (~(y | base) & (l | r | x))
            cost = pop(y & ~l) + pop(y & ~x)
            a.append((cost, y, t, pop(base), pop(y)))
        return sorted(a)

    @cache
    def feasible(x, n, d):
        ans = []
        for c, y, t, q, h in steps(x):
            if c > d or n > w + area[w][d - c]:
                break
            if h <= n <= h + area[h][d - c]:
                ans.append((y, t, n - h, d - c, q))
        return ans

    @cache
    def min_i(x, t, n, d):
        if n == 0:
            return (0,) + (63,) * 9
        best = [63] * 10
        for y, b, m, j, q in feasible(x, n, d):
            cost = bound(y, b, m, j)
            inc = pop(t & x & y)
            get = q + pop(t & ~x & y)
            for k in range(10):
                val = inc + cost[max(k - get, 0)]
                if val < best[k]:
                    best[k] = val
        return tuple(best)

    def bound(x, t, n, d):
        if rv[x] < x:
            return min_i(rv[x], rv[t], n, d)
        return min_i(x, t, n, d)

    return bound, feasible


def conflict(rows, w, q):
    h = {x + y * 1j for y, r in enumerate(rows) for x in range(w) if r >> x & 1}
    d = (1, -1, 1j, -1j)
    x = Counter(a + u for a in h for u in d if a + u not in h)
    forced = Counter(a + u for a, n in x.items() if n == 2 for u in d if a + u in h)
    extra = sum(k >= 2 for k in x.values()) - q
    return sum(k - 1 for k in forced.values()) - 2 * extra


def disconnected(s):
    z = "".join("Q" if s[i - 1 : i + 2] == "HPH" else t for i, t in enumerate(s))
    assert "QHQ" not in z
    pieces = []
    for p in re.finditer("[HQ]+", z):
        b = sum(s[i] == "H" and "P" in s[i - 1 : i + 2] for i in range(*p.span()))
        pieces.append((p[0].count("H"), p[0].count("Q"), b))
    assert min(a + b for a, b, c in pieces) >= 2
    assert tuple(map(sum, zip(*pieces))) == (55, 9, 28)

    bound, feasible = small_dp(9, 19)
    remaining = set()
    for chosen in product((False, True), repeat=len(pieces)):
        if not any(chosen) or all(chosen):
            continue
        h, q, b = map(sum, zip(*(p for p, v in zip(pieces, chosen) if v)))
        for d in range(3, 12):
            t = 22 - d
            if h + q > d * d // 4 or 64 - h - q > t * t // 4:
                continue
            if bound(0, 0, 55 - h, t)[9 - q] <= 27 - h + b:
                selected = tuple(i for i, v in enumerate(chosen) if v)
                remaining.add((55 - h, t, 9 - q, 27 - h + b, selected))
    print("After uncolored DP", sorted(remaining), flush=True)
    assert remaining == {(53, 19, 9, 27, (2,)), (52, 18, 8, 27, (0,))}
    # Further splitting would limit the remaining area to less than n+q.
    # This makes checkerboard color tests legitimate without packing.
    for n, d, q, imax, subset in sorted(remaining):
        d0 = 4 if n == 53 else 3
        assert d0 * d0 // 4 + (d - d0) ** 2 // 4 < n + q
        assert bound(0, 0, n, d)[q] == imax
        loss = (31, 33) if n == 53 else (6, 10)
        keep = [i for i in range(len(s)) if not loss[0] <= i < loss[1]]
        odd = sum(i % 2 == 0 and z[i] == "H" for i in keep)
        qodd = sum(i % 2 == 0 and z[i] == "Q" for i in keep)
        assert len([i for i in keep if z[i] == "H" and "P" not in s[i - 1 : i + 2]]) == 27

        @cache
        def extend(x, t, n, d, xneed, icap):
            children = []
            for y, b, m, j, immediate in feasible(x, n, d):
                inside = t & x & y
                extra = t & ~x & y
                k = max(0, xneed - immediate - extra.bit_count())
                a = icap - inside.bit_count()
                if bound(y, b, m, j)[k] > a:
                    continue
                l, r = (y << 1) & 511, y >> 1
                ready = ~y & ((l & r) | (x & (l | r)))
                assert ready.bit_count() == immediate
                children.append((y, b, m, j, a, inside, extra, ready))
            return children

        def layouts(x, t, n, d, ho, qo, qe, io, ie, color, path):
            if not (0 <= ho <= n and io >= 0 and ie >= 0):
                return
            if n == 0:
                if not (qo or qe or io or ie):
                    yield path
                return
            # color is the mask of odd indices on the new row.
            for y, b, m, j, a, inside, extra, ready in extend(x, t, n, d, qo + qe, io + ie):
                so = (inside & ~color).bit_count()
                xo = (ready & color).bit_count() + (extra & ~color).bit_count()
                xe = (ready & ~color).bit_count() + (extra & color).bit_count()
                yield from layouts(
                    y,
                    b,
                    m,
                    j,
                    ho - (y & color).bit_count(),
                    max(0, qo - xo),
                    max(0, qe - xe),
                    io - so,
                    a - io + so,
                    511 ^ color,
                    path + (y,),
                )

        for c in (341, 170):
            count = 0
            for rows in layouts(0, 0, n, d, odd, qodd, q - qodd, 13, 14, c, ()):
                count += 1
                # One omitted X with two H neighbors resolves at most two conflicts.
                if conflict(rows, 9, q) <= 0:
                    raise RuntimeError(("unresolved", rows))
            print(n, c, count, "layouts before conflicts, zero after", flush=True)
        extend.cache_clear()
    print("Every S100a fold with at least 49 contacts has connected H union Q.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    disconnected(
        "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
    )
```
