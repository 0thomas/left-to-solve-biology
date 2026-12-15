"""Generate actual folds to test the necessary conditions in scan.cpp."""

import random
import sys
from collections import Counter

from strips import WALK, S, verify_walk

MARK = "".join("Q" if S[i - 1 : i + 2] == "HPH" else t for i, t in enumerate(S))

rng = random.Random(90021)
dirs = [1, -1, 1j, -1j]


def propose(p):
    u = rng.random()
    if u < 0.27:
        i = rng.randrange(1, 99)
        a = p[i - 1] + p[i + 1] - p[i]
        if a in p:
            return
        return p[:i] + [a] + p[i + 1 :]
    if u < 0.54:
        i = rng.randrange(0, 98)
        if abs(p[i + 2] - p[i + 1]) != 1:
            return
        a, b = p[i + 1], p[i + 2]
        if i + 3 == 100 or abs(p[i] - p[i + 3]) != 1:
            return
        z = (p[i] - a) * 2
        if a + z in p or b + z in p:
            return
        return p[: i + 1] + [a + z, b + z] + p[i + 3 :]
    if u < 0.72:
        i = rng.randrange(1, 99)
        q = p[i]
        m = rng.choice(dirs)

        def transform(z):
            return q + ((z - q).conjugate() if u < 0.65 else z - q) * m

        r = [transform(z) for z in p[:i]] + p[i:]
        if len(set(r)) == 100:
            return r
        return
    i = rng.randrange(0, 99)
    j = min(99, i + rng.randrange(3, 14))
    known = set(p[: i + 1] + p[j:])
    start, goal = p[i], p[j]
    path = [start]

    def extend(n):
        if n == 1:
            return abs(path[-1] - goal) == 1 and path[1:] != p[i + 1 : j]
        steps = rng.sample(dirs, 4)
        for v in steps:
            t = path[-1] + v
            if (
                t not in known
                and t not in path
                and abs((goal - t).real) + abs((goal - t).imag) < n
            ):
                path.append(t)
                if extend(n - 1):
                    return True
                path.pop()

    if extend(j - i):
        return p[:i] + path + p[j:]


def generate(num=2000):
    p = verify_walk(WALK)[1]
    result = {}
    score = 48
    for _ in range(500000):
        if not _ % 500:
            p = verify_walk(WALK)[1]
            score = 48
        if not _ or _ % 500 == 0:
            r = p
        else:
            r = propose(p)
        if r is None:
            continue
        h = {z for z, c in zip(r, S) if c == "H"}
        sc = sum(z + d in h for z in h for d in (1, 1j)) - 39
        if sc < 40 or (sc < score and rng.random() > 0.4 ** (score - sc)):
            continue
        p = r
        score = sc
        assert len(set(p)) == 100 and all(abs(x - y) == 1 for x, y in zip(p, p[1:]))
        w = max(z.real for z in h) - min(z.real for z in h) + 1
        length = max(z.imag for z in h) - min(z.imag for z in h) + 1
        if min(w, length) > 10 or max(w, length) > 18:
            continue
        fac = (1 if w <= length else 1j) * rng.choice([-1, 1])
        q = [z * fac for z in r]
        hh = [q[i] for i, c in enumerate(S) if c == "H"]
        x = min(z.real for z in hh)
        y = min(z.imag for z in hh)
        shift = (int(q[6].real - x + q[6].imag - y)) % 2
        line = [0] * 20
        pairs = []
        for i, z in enumerate(q):
            a, b = int(z.real - x) + shift, int(z.imag - y)
            if S[i] == "H":
                line[b] |= 1 << a
            if MARK[i] != "P":
                pairs.append((a, b))
        result[tuple(line)] = (line, sc, pairs)
        if len(result) >= num:
            break
    print(
        len(result),
        Counter(sc for l, sc, r in result.values()),
        flush=True,
        file=sys.stderr,
    )
    return list(result.values())


if __name__ == "__main__":
    assert verify_walk(WALK)[0] == 48
    controls = generate()
    assert len(controls) == 2000
    for lines, score, positions in controls:
        assert len(positions) == 64
        print(*lines, *(u for p in positions for u in p))
