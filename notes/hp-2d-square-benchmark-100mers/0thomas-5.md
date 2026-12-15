# S100a with 49 contacts, 99 distinct sites, and an unavoidable collision

**Partial result for [the 2D HP benchmark](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers).** Two walks of length 99 have 49 nonbonded HH contacts and share exactly one lattice site between positions 6 and 14, both P. Both fail the self-avoidance requirement. The obstruction persists even when every chain position can be reassigned subject only to keeping the set of 55 H sites fixed.

The H sites form this 8 by 9 pattern. A # denotes H. In the coordinates of the code, the first row is y = 3, the last is y = −5, and the columns are x = 6 through 13.

    ######..
    #######.
    .....##.
    #######.
    ########
    ########
    ########
    .#######
    .....##.

The set contains 88 grid edges, of which 39 are chain bonds. Deleting the initial six P gives two self-avoiding 94-site walks with 49 contacts. This indicates how a search which omits the prefix or permits different P runs to cross can fail at the target score.

## Why relabeling cannot repair this set

Call a P position flanked along the chain by two H a Q. The nine Q positions and 55 H positions are the marks. All chain indices here are one-based.

The checker first replays both examples and verifies the stated sole collision directly. Then it discards all labels and retains only the H set. The H color containing 28 sites must carry the 28 odd H indices. Each Q must sit on an unoccupied site having at least two H neighbors. Enumerate nine such sites with the required colors and choose two H flanks for each. Because no H in the word is bonded to two Q, the 18 flanks are distinct. There are exactly 16 choices of this data.

For each choice, the possible locations of each H index must have the correct color and must agree with whether it has a Q partner. Requiring an available neighbor for an H bonded to an ordinary P also preserves every valid placement. Two successive H indices in the H subsequence must either be adjacent, be partnered via one of the chosen Q, or be joined across the prescribed number of ordinary P positions. In the last case the code propagates sets one lattice step at a time, excluding marks from all intermediate sites. These ordinary paths may repeat sites or collide with other runs. All transitions are reversible. Every H site must be used once. The code alternates these checks, fixes any uniquely forced site and branches over all remaining choices for a smallest unfixed domain. The search does not rely on heuristics about the shape or connectivity of the H sites.

The relaxation leaves just **two** assignments of the marks. They are the two examples in the code. Both have H7 at (6, 0), H10 at (6, 3) and H16 at (6, −1). The sole neighbor of H7 outside the marks forces P6 to (5, 0). The sole neighbor of H16 outside the marks forces P15 to (5, −1). From P14, H10 must be reachable in four steps. Of the unmarked neighbors of P15, only (5, 0) is close enough. This forces P14 onto P6. Hence no self-avoiding walk uses this H set, including translations or square-lattice symmetries of it.

## Consequence for a relaxation

Conditional on the computation in the [48–49 candidate](https://github.com/0thomas/left-to-solve-biology/tree/2a18e14ce9554deb94fb552d2a36b47652b2d878/evidence/hp-2d-square-benchmark-100mers/0thomas-1), allowing just the pair P6 and P14 to coincide makes the optimum exactly 49. The upper-bound argument there still applies. All marks and all thirteen ordinary P endpoints next to H are pairwise distinct, since P14 is internal to its P run. An ordinary site can still be chain-bonded to at most one H. Every ordinary P has an ordinary neighbor, and the final marked-position search already permits ordinary P to repeat sites. These are the uses of self-avoidance involving ordinary P in that exclusion of scores at least 50. The examples supply the reverse inequality for the relaxation.

For the actual benchmark this leaves open the possibility of a self-avoiding 49-contact walk using **a different H set**. The relaxed optimum does not establish a new valid fold.

## Reproduction

Save the code below as `one_check.py` and run `python3 -I one_check.py` with Python 3.12 and assertions enabled. All coordinates and differences are small integer-valued complex numbers, exactly represented. No nonstandard dependencies or input files are needed.

The HP word comes from the problem statement. This work builds on the contact and perimeter methods of mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564) and bigdog69-lab in [#921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921). It follows the [earlier examples with six excess visits](https://github.com/0thomas/left-to-solve-biology/blob/1a2aacdb2b721698fe8477e4d8bb567e0abd9df0/notes/hp-2d-square-benchmark-100mers/0thomas-3.md). Both new examples and the fixed-set checker were developed with OpenAI Codex (GPT-6).


```python
"""An S100a H set with 49 contacts and one unavoidable collision.

Run with python3 -I. The moves below are explicitly INVALID for self-avoidance.
"""

from collections import defaultdict
from itertools import combinations, pairwise, product

if not __debug__:
    raise RuntimeError("Enable assertions")

word = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
paths = (
    "RRRRRRUUULDDDDRDDDRUUUUUUUUURDDRURDDDDRURDRDLDLULDLUUUULDDDDDRDLDRDLLDRRRUUUURRDLDDRURUUURUUULULULD",
    "RRRRRRUUULDDDDRDDDRUUUUUUUUURDDRURDRRDDLULDDDRRDLLLUUUULDDDDDRDLDRDLLDRRRUUUURRDLDDRURUUURRRULLLULL",
)
step = {"U": 1j, "R": 1, "D": -1j, "L": -1}
H = [i for i in range(1, 101) if word[i - 1] == "H"]
Q = [i for i in range(2, 100) if word[i - 2 : i + 1] == "HPH"]
marks = sorted(H + Q)


def nb(z):
    return {z + d for d in step.values()}


def parity(z):
    return (1 + int(z.real + z.imag)) % 2


def example(walk):
    assert len(walk) == 99 and len(word) == 100
    p = {1: 0j}
    for i, d in enumerate(walk, 1):
        p[i + 1] = p[i] + step[d]
    visits = defaultdict(list)
    for i, t in p.items():
        visits[t].append(i)
    assert [v for v in visits.values() if len(v) > 1] == [[6, 14]]
    assert len(visits) == 99
    assert len({p[i] for i in range(7, 101)}) == 94
    score = sum(j > i + 1 and p[j] in nb(p[i]) for i in H for j in H)
    assert score == 49
    print("Relaxed contacts", score, "distinct sites", len(visits))
    return p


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


known = [example(w) for w in paths]
h = {known[0][i] for i in H}
assert h == {known[1][i] for i in H}
assert len(h) == 55 and sum(parity(z) for z in h) == 28
assert len(Q) == 9 and len(marks) == 64
assert sum(z + d in h for z in h for d in (1, 1j)) == 88
count = 0
found = []
for q, mate, via in q_choices(h):
    count += 1
    for p in assignments(h, q, mate, via):
        found.append(p)
        print("Start", [p[i] for i in (7, 8, 9, 10, 16, 17)])
print("Flank choices", count, "marked threadings", len(found))


assert count == 16
assert len(found) == 2


def signature(p):
    return tuple(p[i] for i in marks)


assert set(map(signature, found)) == set(map(signature, known))


def manhattan(z, w):
    return abs(z.real - w.real) + abs(z.imag - w.imag)


for p in found:
    used = set(p.values())
    assert p[7] == 6 and p[10] == 6 + 3j and p[16] == 6 - 1j
    assert nb(p[7]) - used == {5}
    assert nb(p[16]) - used == {5 - 1j}
    assert {z for z in nb(5 - 1j) - used if manhattan(z, p[10]) <= 4} == {5}
print("Every threading forces P6 and P14 onto the same site.")
```
