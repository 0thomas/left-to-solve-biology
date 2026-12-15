"""Check two 49-contact examples that violate self-avoidance."""

from itertools import combinations
from pathlib import Path
import sys

from endcheck import H, marks, step, word
from gather import canonical

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

EXAMPLES = [
    (
        "RRRRRRUUULDDDDRDDDRUUUUUUUUURDDRURDDDDRURDRDLDLULDLUUUULDDDDDRDLDRDLLDRRRUUUURRDLDDRURUUURUUULULULD",
        [(6, 14)],
    ),
    (
        "LLLLLDRDRRDDDLLLUUULLURULLLLDRRDLDRDLDRRUURDDDLDLULLULDDDRURDRDLDRRRRRRUUUULLDLDLDDRURURURRUUUULDLU",
        [(12, 96), (13, 95), (14, 94), (68, 84), (69, 85), (75, 91)],
    ),
]


def orientations(path):
    for r in [1, -1, 1j, -1j]:
        for flip in (True, False):
            p = [(z.conjugate() if flip else z) * r for z in path]
            x0 = min(p[i - 1].real for i in H)
            y0 = min(p[i - 1].imag for i in H)
            x0 -= int(x0 + y0) % 2
            yield [z - x0 - 1j * y0 for z in p]


def check(folder):
    layouts = [
        tuple(map(int, s.split()[1:]))
        for s in (folder / "cores.txt").read_text().splitlines()
    ]
    records = [
        tuple(map(int, s.split()))
        for s in (folder / "forced.txt").read_text().splitlines()[:-1]
    ]
    for walk, expected in EXAMPLES:
        v = [0j]
        for move in walk:
            v.append(v[-1] + step[move])
        assert len(v) == 100
        score = sum(
            v[i - 1] - v[j - 1] in step.values() and j > i + 1
            for i, j in combinations(H, 2)
        )
        conflicts = [
            (i + 1, j + 1) for i, j in combinations(range(100), 2) if v[i] == v[j]
        ]
        assert score == 49 and conflicts == expected
        assert len(set(v)) == 100 - len(conflicts)
        assert all(i not in marks and j not in marks for i, j in conflicts)
        assert all(word[i - 1] == word[j - 1] == "P" for i, j in conflicts)
        h = canonical({v[i - 1] for i in H})
        number = layouts.index(h) + 1
        found = False
        for p in orientations(v):
            coords = tuple(
                n for t in marks for n in (int(p[t - 1].real), int(p[t - 1].imag))
            )
            for a, b, i, j, x, y, *z in records:
                if a == number and tuple(z) == coords:
                    assert (i, j) in conflicts and p[i - 1] == complex(x, y)
                    found = True
                    print(
                        "Invalid example with 49 contacts and", len(set(v)),
                        "distinct sites matches layout", a, "assignment", b,
                        "with forced collision", i, j, "at", x, y,
                    )
        assert found


if __name__ == "__main__":
    check(Path(sys.argv[1] if len(sys.argv) > 1 else "records"))
