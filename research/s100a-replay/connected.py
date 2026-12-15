import re
from collections import Counter
from functools import cache
from itertools import product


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
        assert (
            len([i for i in keep if z[i] == "H" and "P" not in s[i - 1 : i + 2]]) == 27
        )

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
            for y, b, m, j, a, inside, extra, ready in extend(
                x, t, n, d, qo + qe, io + ie
            ):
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
