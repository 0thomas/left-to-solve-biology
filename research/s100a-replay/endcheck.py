"""S100a. Independently check all marked placements on fixed H sets."""

from collections import defaultdict
from itertools import combinations, pairwise, product

if not __debug__:
    raise RuntimeError("Enable assertions")

word = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
step = {"U": 1j, "R": 1, "D": -1j, "L": -1}
H = [i for i in range(1, 101) if word[i - 1] == "H"]
Q = [i for i in range(2, 100) if word[i - 2 : i + 1] == "HPH"]
marks = sorted(H + Q)


def nb(z):
    return {z + d for d in step.values()}


def parity(z):
    return (1 + int(z.real + z.imag)) % 2


def q_choices(h):
    # Choose actual Q coordinates, then the two chain-bonded H flanks of each.
    x = {w for z in h for w in nb(z) if w not in h and len(nb(w) & h) >= 2}
    for q in combinations(sorted(x, key=lambda z: (z.real, z.imag)), 9):
        if sum(parity(z) for z in q) != sum(i % 2 for i in Q):
            continue
        opts = [list(combinations(h & nb(z), 2)) for z in q]
        for edges in product(*opts):
            if len({a for e in edges for a in e}) != 18:
                continue
            mate, via = {}, {}
            for z, (a, b) in zip(q, edges):
                mate[a], mate[b] = b, a
                via[a] = via[b] = z
            yield set(q), mate, via


def assignments(h, q, mate, via):
    # For each consecutive pair of H indices, compute a superset of
    # possible ordered pairs of H sites. An ordinary P may be revisited.
    occupied = h | q
    steps = {b - a for a, b in pairwise(H)}
    onward = {d: {} for d in steps}
    for z in h:
        onward[1][z] = nb(z) & h
        onward[2][z] = {mate[z]} if z in mate else set()
        points = {z}
        for d in range(1, max(steps) + 1):
            points = set().union(*(nb(t) for t in points))
            if d in steps and d > 2:
                onward[d][z] = points & h
            points -= occupied

    domains = {}
    for i in H:
        need_q = i - 1 in Q or i + 1 in Q
        need_p = i - 1 not in marks or (i < 100 and i + 1 not in marks)
        domains[i] = {
            z
            for z in h
            if parity(z) == i % 2
            and (z in mate) == need_q
            and (not need_p or nb(z) - occupied)
        }

    def search(t):
        while True:
            before = sum(map(len, t.values()))
            for i, j in pairwise(H):
                r = onward[j - i]
                t[i] = {z for z in t[i] if r[z] & t[j]}
                t[j] = {z for z in t[j] if r[z] & t[i]}
                if not t[i] or not t[j]:
                    return
            fixed = [next(iter(w)) for w in t.values() if len(w) == 1]
            if len(set(fixed)) != len(fixed):
                return
            owners = defaultdict(list)
            for i, w in t.items():
                if len(w) > 1:
                    t[i] = w - set(fixed)
                if not t[i]:
                    return
                for z in t[i]:
                    owners[z].append(i)
            if len(owners) != 55:
                return
            for z, indices in owners.items():
                if len(indices) == 1:
                    i = indices[0]
                    if z not in t[i]:
                        return
                    t[i] = {z}
            if before == sum(map(len, t.values())):
                break
        ambiguous = [i for i in H if len(t[i]) > 1]
        if ambiguous:
            i = min(ambiguous, key=lambda j: len(t[j]))
            for z in t[i]:
                yield from search({**t, i: {z}})
        else:
            p = {i: next(iter(t[i])) for i in H}
            for i in Q:
                p[i] = via[p[i - 1]]
            assert len(set(p.values())) == 64
            yield p

    yield from search(domains)


def between(a, b, n, forbidden):
    # n ordinary steps still to place, then a bond to b if it exists.
    if n == 0:
        if b is None or b in nb(a):
            yield ()
        return
    for z in nb(a) - forbidden:
        if b is not None and abs(z.real - b.real) + abs(z.imag - b.imag) > n:
            continue
        for rest in between(z, b, n - 1, forbidden | {z}):
            yield (z,) + rest


gaps = [(7, 0)] + [(i, j) for i, j in pairwise(H) if j > i + 2]


def complete(p):
    tables = []
    used = set(p.values())
    for i, j in gaps:
        v = list(between(p[i], p.get(j), abs(i - j) - 1, used))
        tables.append((i, j, v))
    tables.sort(key=lambda x: len(x[2]))

    def place(remaining, occupied):
        if not remaining:
            return {}
        (i, j, ways), *tail = remaining
        for way in ways:
            if occupied.isdisjoint(way):
                ans = place(tail, occupied | set(way))
                if ans is not None:
                    ans.update(
                        {
                            i + direction * k: z
                            for k, z in enumerate(way, 1)
                            for direction in [1 if j else -1]
                        }
                    )
                    return ans
        return None

    answer = place(tables, set())
    if answer is not None:
        full = {**p, **answer}
        assert len(full) == len(set(full.values())) == 100
        dirs = {v: k for k, v in step.items()}
        path = "".join(dirs[full[i + 1] - full[i]] for i in range(1, 100))
        score = sum(j > i + 1 and full[j] in nb(full[i]) for i in H for j in H)
        print("WALK", path, "score", score, flush=True)
        return path
    # Extra statistic: identify pairs of gaps incompatible by themselves.
    blocked = []
    for (i, _, ways), (u, _, other) in combinations(tables, 2):
        if (
            ways
            and other
            and not any(set(x).isdisjoint(y) for x in ways for y in other)
        ):
            blocked.append(tuple(sorted((i, u))))
    print(
        "Options",
        sorted((i, len(w)) for i, j, w in tables),
        "conflicts",
        sorted(blocked),
    )
    return None


def rows_to_h(rows):
    h = {
        x + 1j * y
        for y, r in enumerate(rows)
        for x in range(r.bit_length())
        if r >> x & 1
    }
    assert len(h) == 55 and sum(parity(z) for z in h) == 28
    assert sum(z + d in h for z in h for d in (1, 1j)) >= 88
    return h


def check(rows):
    h = rows_to_h(rows)
    flank_cases = threadings = 0
    for q, mate, via in q_choices(h):
        flank_cases += 1
        for p in assignments(h, q, mate, via):
            threadings += 1
            yield_path = complete(p)
            if yield_path is not None:
                raise RuntimeError("Found a valid walk")
    print(
        "Checked",
        *rows,
        "flank cases",
        flank_cases,
        "threadings",
        threadings,
        flush=True,
    )
    return threadings


if __name__ == "__main__":
    import sys

    total = count = 0
    for line in sys.stdin:
        if line.startswith("CHECK "):
            total += check(tuple(map(int, line.split()[1:])))
            count += 1
    print("Done", count, "H layouts", total, "marked threadings, no walks")
