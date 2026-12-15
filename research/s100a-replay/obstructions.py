"""Find short, explicit reasons that the last marked assignments fail."""

import sys
from collections import Counter
from itertools import combinations

from endcheck import assignments, between, gaps, q_choices, rows_to_h


def routes(p, i, j):
    direction = 1 if j else -1
    return [
        dict((z, i + direction * t) for t, z in enumerate(w, 1))
        for w in between(p[i], p.get(j), abs(i - j) - 1, set(p.values()))
    ]


def explain(p):
    # Search all pairwise gap conflicts. First try the P11 to P15 gap.
    tables = {i: routes(p, i, j) for i, j in gaps}
    pairs = sorted(combinations(tables, 2), key=lambda ij: (10 not in ij, ij))
    for i, k in pairs:
        a, b = tables[i], tables[k]
        if not a or not b:
            continue
        if any(u.keys().isdisjoint(v) for u in a for v in b):
            continue
        # Stronger evidence if the same conflicting pair of residues is
        # unavoidable even when each run can be routed independently.
        common = set.intersection(*(set(w) for w in a + b))
        for z in sorted(common, key=lambda z: (z.real, z.imag)):
            left = {u[z] for u in a}
            right = {v[z] for v in b}
            if len(left) == len(right) == 1:
                r, s = sorted([left.pop(), right.pop()])
                return f"P{r}=P{s}", f"site {int(z.real)} {int(z.imag)}"
        if common:
            z = min(common, key=lambda z: (z.real, z.imag))
            return f"runs {i} {k}", f"site {int(z.real)} {int(z.imag)}"
        return f"runs {i} {k}", f"all {len(a)} x {len(b)} route pairs intersect"
    for i, v in tables.items():
        if not v:
            return f"run {i}", "no route"
    return "unresolved", "run the complete checker"


def main(stream):
    c = Counter()
    for n, line in enumerate(stream, 1):
        assert line.startswith("CHECK ")
        h = rows_to_h(tuple(map(int, line.split()[1:])))
        count = 0
        for q, m, v in q_choices(h):
            for p in assignments(h, q, m, v):
                count += 1
                key, note = explain(p)
                print(n, count, key, note)
                c[key] += 1
    print("Count", sum(c.values()))
    for k, n in sorted(c.items()):
        print(k, n)


if __name__ == "__main__":
    main(sys.stdin)
