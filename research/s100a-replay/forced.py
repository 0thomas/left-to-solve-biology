"""A second checker for the last H sets, using direct site domains.

It never guesses the Q subset or pairs of flanks in advance. The final
contradictions are singleton conflicts between two ordinary positions.
"""

import sys
from collections import Counter
from itertools import combinations, pairwise

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
word = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
s = (
    "."
    + "".join("Q" if word[i - 1 : i + 2] == "HPH" else c for i, c in enumerate(word))
    + "."
)
marks = [i for i in range(1, 101) if s[i] != "P"]
assert len(word) == 100 and len(marks) == 64
gap = [0] + [j - i - 1 for i, j in pairwise(marks)]
assert max(gap) == 11
width = 64
pad = 13


def near(a):
    return (a << 1) | (a >> 1) | (a << width) | (a >> width)


def two(a):
    u, v, l, r = a << width, a >> width, a << 1, a >> 1
    return (u & v) | (l & r) | ((u | v) & (l | r))


def reach(a, k, blocked):
    for _ in range(k):
        a = near(a) & ~blocked
    return a


def bits(m):
    while m:
        yield m & -m
        m &= m - 1


def xy(bit):
    assert bit.bit_count() == 1
    y, x = divmod(bit.bit_length() - 1, width)
    return x - pad, y - pad


def enumerate_marks(rows, minimum_edges=88):
    assert 0 < len(rows) <= 20 and all(0 <= v < 1 << 21 for v in rows)
    h = sum(v << (width * (y + pad) + pad) for y, v in enumerate(rows))
    assert h.bit_count() == 55
    assert (h & (h << 1)).bit_count() + (h & (h << width)).bit_count() >= minimum_edges
    x = two(h) & ~h
    odd = sum(t for t in bits(h | x) if sum(xy(t)) % 2 == 0)
    assert (h & odd).bit_count() == 28
    # All H must be used. All possible Q sites on a color must also
    # be used if their number exactly meets the requirement.
    required = h
    for parity, color in ((1, odd), (0, ~odd)):
        demand = sum(1 for i in marks if s[i] == "Q" and i % 2 == parity)
        if (x & color).bit_count() == demand:
            required |= x & color
    initial = []
    kind = []
    for i in marks:
        c = odd if i % 2 else ~odd
        v = x if s[i] == "Q" else h
        flanks = (s[i - 1], s[i + 1])
        if s[i] == "H":
            vs = 0
            for t in bits(v & c):
                around = near(t)
                if (
                    (around & h).bit_count() >= flanks.count("H")
                    and (around & x).bit_count() >= flanks.count("Q")
                    and (around & ~h).bit_count()
                    >= flanks.count("Q") + flanks.count("P")
                    and (around & ~required).bit_count() >= flanks.count("P")
                ):
                    vs |= t
            v = vs
        initial.append(v & c)
        kind.append((s[i], i % 2, "Q" in flanks, "P" in flanks))
    groups = [tuple(j for j, v in enumerate(kind) if v == t) for t in sorted(set(kind))]
    triples = [0 < i < 63 and not gap[i] and not gap[i + 1] for i in range(64)]
    edges = [(j - 1, j, gap[j]) for j in range(1, 64)]
    edges += [(b, a, g) for a, b, g in edges[::-1]]

    def visit(d):
        while True:
            before = sum(t.bit_count() for t in d)
            fixed = seen = multi = 0
            for v in d:
                if not v:
                    return
                if not v & (v - 1):
                    if v & fixed:
                        return
                    fixed |= v
                multi |= seen & v
                seen |= v
            if required & ~seen:
                return
            only = required & ~multi
            for i, v in enumerate(d):
                if v & (v - 1):
                    v &= ~fixed
                if v & only:
                    v &= only
                    if v.bit_count() > 1:
                        return
                if not v:
                    return
                d[i] = v
            for g in groups:
                union = 0
                for j in g:
                    union |= d[j]
                if union.bit_count() < len(g):
                    return
            blocked = required | fixed
            for j, i, cost in edges:
                d[i] &= near(reach(d[j], cost, blocked))
                if triples[i]:
                    d[i] &= two(d[i - 1] | d[i + 1])
                if not d[i]:
                    return
            if before == sum(t.bit_count() for t in d):
                break
        if before == 64:
            p = dict(zip(marks, d))
            if near(p[7]) & ~blocked:
                yield p
            return
        i = min((v.bit_count(), j) for j, v in enumerate(d) if v.bit_count() > 1)[1]
        for z in bits(d[i]):
            child = d.copy()
            child[i] = z
            yield from visit(child)

    yield from visit(initial)


def domains(p):
    blocked = sum(p.values())
    assert blocked.bit_count() == len(p) == 64
    d = {i: reach(p[7], 7 - i, blocked) for i in range(1, 7)}
    for a, b in pairwise(marks):
        for i in range(a + 1, b):
            d[i] = reach(p[a], i - a, blocked) & reach(p[b], b - i, blocked)
    assert len(d) == 36
    return d


def clash(p):
    d = domains(p)
    # Prefer the common witnesses to keep the summary small.
    for i, j in [(6, 14), (12, 96), (14, 96), (29, 35)]:
        if d[i] == d[j] and d[i].bit_count() == 1:
            return i, j, xy(d[i])
    for i, j in combinations(sorted(d), 2):
        if d[i] == d[j] and d[i].bit_count() == 1:
            return i, j, xy(d[i])
    raise AssertionError(
        ("No singleton conflict", {i: xy(u) for i, u in p.items()})
    )


def main(lines):
    counts = Counter()
    n = 0
    for l in lines:
        assert l.startswith("CHECK ")
        n += 1
        for j, p in enumerate(enumerate_marks(tuple(map(int, l.split()[1:]))), 1):
            a, b, site = clash(p)
            coords = [v for i in marks for v in xy(p[i])]
            print(n, j, a, b, *site, *coords)
            counts[a, b] += 1
    assert n and counts
    print(
        "Layouts",
        n,
        "assignments",
        sum(counts.values()),
        "forced pairs",
        sorted(counts.items()),
    )


if __name__ == "__main__":
    main(sys.stdin)
