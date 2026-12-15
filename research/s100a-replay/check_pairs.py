"""Check forced coincidences from explicit coordinates using finite sets."""

import sys
from collections import Counter
from itertools import combinations, pairwise
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

WORD = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
H = {i for i, c in enumerate(WORD, 1) if c == "H"}
Q = {i for i in range(2, 100) if WORD[i - 2 : i + 1] == "HPH"}
MARKS = sorted(H | Q)
assert len(WORD) == 100 and len(H) == 55 and len(Q) == 9


def adjacent(points):
    return {
        (x + dx, y + dy)
        for x, y in points
        for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]
    }


def smallest_witness(choices):
    """Fewest P indices sufficient to exhibit one conflict per assignment."""
    best = set(range(1, 101)) - set(MARKS)

    def visit(current):
        nonlocal best
        if len(current) >= len(best):
            return
        for group in choices:
            if not any(pair <= current for pair in group):
                # The result must contain at least one pair from this group.
                for pair in group:
                    visit(current | pair)
                return
        best = current

    visit(set())
    return sorted(best)


def check(folder):
    cores = []
    for line in (folder / "cores.txt").read_text().splitlines():
        label, *raw = line.split()
        assert label == "CHECK"
        rows = list(map(int, raw))
        assert all(0 <= r < 2**21 for r in rows)
        h = {(x, y) for y, r in enumerate(rows) for x in range(21) if r >> x & 1}
        assert len(h) == 55 and sum(len(adjacent([t]) & h) for t in h) >= 176
        cores.append(h)

    rows = (folder / "forced.txt").read_text().splitlines()
    counts = Counter()
    pairs = Counter()
    seen = set()
    choices = {}
    for line in rows[:-1]:
        a, b, i, j, x, y, *raw = map(int, line.split())
        assert 1 <= a <= len(cores) and len(raw) == 128
        counts[a] += 1
        assert b == counts[a] and (a, *raw) not in seen
        seen.add((a, *raw))
        p = dict(zip(MARKS, zip(raw[::2], raw[1::2])))
        k = set(p.values())
        assert len(k) == 64 and {p[t] for t in H} == cores[a - 1]
        assert all((sum(p[t]) + t) % 2 == 1 for t in MARKS)
        for u, v in pairwise(MARKS):
            if v == u + 1:
                assert p[v] in adjacent([p[u]])

        def domain(t):
            assert 1 <= t <= 100 and t not in p
            ends = [min(u for u in MARKS if u > t)]
            if t > MARKS[0]:
                ends.append(max(u for u in MARKS if u < t))
            bounds = []
            for u in ends:
                r = {p[u]}
                for _ in range(abs(u - t)):
                    r = adjacent(r) - k
                bounds.append(r)
            return set.intersection(*bounds)

        assert i < j and domain(i) == domain(j) == {(x, y)}, (a, b, i, j)
        d = {u: domain(u) for u in range(1, 101) if u not in p}
        available = tuple(
            (a, b) for a, b in combinations(d, 2) if len(d[a]) == 1 and d[a] == d[b]
        )
        assert (i, j) in available
        choices.setdefault(available, (a, b))
        pairs[i, j] += 1

    assert rows[-1] == (
        f"Layouts {len(cores)} assignments {len(seen)} forced pairs {sorted(pairs.items())}"
    )
    for example in (
        ((6, 14),),
        ((14, 96),),
        ((29, 35), (30, 34)),
        ((12, 96), (13, 95), (14, 94)),
    ):
        if example in choices:
            print("Layout and assignment", choices[example], "all forced pairs", example)
    groups = [
        [set(pair) for pair in group] for group in sorted(choices, key=lambda g: (len(g), g))
    ]
    witness = smallest_witness(groups)
    assert all(any(pair <= set(witness) for pair in group) for group in groups)
    print("Minimum number of indices for the singleton test", len(witness), witness)
    print("Checked singleton conflicts on", len(seen), "explicit marked assignments.")


if __name__ == "__main__":
    check(Path(sys.argv[1] if len(sys.argv) == 2 else "records"))
