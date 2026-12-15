# Two 49-contact marked arrangements for S100a force six excess visits

**Neither arrangement is a self-avoiding fold.** These examples show why a proof of 48 for [S100a](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers) must use an additional constraint on ordinary P segments if it starts with the relaxation below. They also provide small test cases for the last stage of an exact solver.

## What changes in the relaxation

Use Q for a P flanked by H along the chain, and ordinary P otherwise. Retain all of these conditions.

1. The 100 sequence positions follow unit lattice steps.
2. The 55 H and nine Q occupy 64 different sites. Ordinary P avoid all 64 of these sites.
3. Each maximal segment of ordinary P is individually self-avoiding.
4. The 13 ordinary P immediately next to an H along the sequence occupy 13 different sites.

Allow sites of different ordinary P segments to coincide subject to rule 4. Every original fold satisfies these conditions. The checker below exhibits 49 nonbonded HH contacts in each of two relaxed walks.

The [S100a upper-bound candidate at 2a18e14](https://github.com/0thomas/left-to-solve-biology/tree/2a18e14ce9554deb94fb552d2a36b47652b2d878/evidence/hp-2d-square-benchmark-100mers/0thomas-1) also bounds this relaxation by 49. The perimeter, color, component, occupancy and cut arguments in that calculation depend only on H and Q. In the rigid-site argument, an ordinary P site receiving a chain bond from H cannot receive another, by rule 4. The tests for ordinary P paths ask for free steps, avoiding H and required Q, and never require distinct sites between unrelated segments. The final placement search assigns only H and Q injectively. Consequently the two examples attain the upper bound for this relaxation if that candidate's argument is accepted. The original maximum remains either 48 or 49.

## Obstruction for these two arrangements

In the orientation used below the H rectangles measure 9 by 10 and 8 by 11, so the two arrangements are inequivalent under square symmetries. They share 51 H sites, with 42 of the 64 marks in exactly the same labeled positions. Both walks repeat these six pairs of sequence indices.

    (12,96)  (13,95)  (14,94)  (68,84)  (69,85)  (75,91)

Fix the marked positions. Enumerate the individually self-avoiding options for each gap while avoiding all marks. The leading six P are enumerated backwards from H7. Even dropping rule 4 when trying alternate routes cannot eliminate the collisions.

| Segment | First arrangement | Second arrangement |
| --- | ---: | ---: |
| Prefix before H7 | 99 | 99 |
| H10 to H16 | 1 | 1 |
| H27 to H32 | 2 | 2 |
| H33 to H36 | 1 | 1 |
| H65 to H77 | 2 | 1 |
| H83 to H86 | 1 | 1 |
| H90 to H97 | 3 | 3 |
| Joint choices | 1,188 | 594 |

For each tuple of choices, subtract the number of different sites used by its ordinary P positions from 36. This counts excess visits, including multiplicity. The minimum over all choices is six for each arrangement. In particular a solver that merely tests each gap in isolation can leave a false positive at 49. This calculation rules out exactly the two labeled arrangements, without making a claim about a different assignment to the same H sites.

## Reproduction

The examples were found with a native search for marked-site assignments during work on candidate #10489. The short Python 3 checker below is independent of that search. It counts contacts directly over unordered nonconsecutive H pairs. It branches on all four directions for each ordinary P step. It discards occupied sites and steps that leave the fixed terminal H farther away than the number of remaining moves. Coordinates are integers of magnitude less than 100, represented exactly by the complex numbers used here.

The perimeter search draws on [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472), [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564) and [#921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921). The examples and checks were developed with OpenAI Codex (GPT-6).


```python
"""S100a, two relaxed walks with unavoidable clashes.

Both walks repeat sites. Neither qualifies as an HP witness.
"""

from collections import Counter
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertions")
S = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
step = {"U": 1j, "D": -1j, "L": -1, "R": 1}


# From a fixed H endpoint, enumerate individually self-avoiding ordinary
# segments avoiding the 64 marks. For the prefix, walk backwards from H7.
def paths(start, finish, n, used):
    if n == 0:
        if finish is None or abs(start - finish) == 1:
            yield ()
        return
    for v in step.values():
        u = start + v
        if u in used:
            continue
        if finish is not None:
            delta = u - finish
            if abs(delta.real) + abs(delta.imag) > n:
                continue
        for tail in paths(u, finish, n - 1, used | {u}):
            yield (u,) + tail


def verify(moves, expected):
    assert len(moves) == 99 and len(S) == 100
    pos = {1: 0j}
    for i, d in enumerate(moves, 1):
        pos[i + 1] = pos[i] + step[d]

    h = {j for j in pos if S[j - 1] == "H"}
    q = {j for j in pos if j not in h and j - 1 in h and j + 1 in h}
    ordinary = set(pos) - h - q
    endpoints = {j for j in ordinary if j - 1 in h or j + 1 in h}
    marked = {pos[i] for i in h | q}
    assert len(h) == 55 and len(q) == 9 and len(marked) == 64
    assert len(endpoints) == 13 and len({pos[i] for i in endpoints}) == 13
    assert marked.isdisjoint(pos[i] for i in ordinary)
    contacts = sum(j > i + 1 and abs(pos[i] - pos[j]) == 1 for i in h for j in h)
    assert contacts == 49
    print("Relaxed score", contacts)
    overlaps = {tuple(i for i in pos if pos[i] == z) for z in set(pos.values())}
    print("Repeated positions in the example", sorted(t for t in overlaps if len(t) > 1))
    assert len(set(pos.values())) == 94

    gaps = [(7, 0), (10, 16), (27, 32), (33, 36), (65, 77), (83, 86), (90, 97)]
    choices = []
    for i, j in gaps:
        routes = list(paths(pos[i], pos.get(j), abs(i - j) - 1, marked))
        actual = (
            tuple(pos[t] for t in range(i + 1, j))
            if j
            else tuple(pos[t] for t in range(i - 1, 0, -1))
        )
        assert actual in routes
        choices.append(routes)
    assert set().union(*(set(range(min(i, j) + 1, max(i, j))) for i, j in gaps)) == ordinary
    print("Options per gap", [len(x) for x in choices])
    clashes = Counter()
    for selection in product(*choices):
        used = set().union(*selection)
        clashes[len(ordinary) - len(used)] += 1
    print("Excess visits and multiplicities", sorted(clashes.items()))
    assert sum(clashes.values()) == expected and min(clashes) == 6
    print("No self-avoiding completion at these marked coordinates.")
    return {pos[i] for i in h}, {i: pos[i] for i in h | q}


first, p = verify(
    "LLLLLDRDRRDDDLLLUUULLURULLLLDRRDLDRDLDRRUURDDDLDLULLULDDDRURDRDLDRRRRRRUUUULLDLDLDDRURURURRUUUULDLU",
    1188,
)
second, q = verify(
    "LLLLLDRDRRDDDLLLUUULLURULLLLDRRDLDRDLDRRUURDDDDDLUULLLDDDRUURDDRDDRRRRUUUUULLDDDLDDRURUUURRUUUULDLU",
    594,
)
assert len(first & second) == 51
assert sum(p[i] == q[i] for i in p) == 42


def dims(pts):
    return sorted(int(max(a) - min(a) + 1) for a in [[v.real for v in pts], [v.imag for v in pts]])


assert dims(first) == [9, 10] and dims(second) == [8, 11]
print("Both examples score 49 in the relaxation. Neither is a valid fold.")
```
