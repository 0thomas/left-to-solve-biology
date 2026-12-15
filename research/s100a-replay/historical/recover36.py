"""Check the original A=36 counters and recover its H masks."""

import sys
from itertools import pairwise
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

word = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
marks = [
    i for i, c in enumerate(word) if c == "H" or word[max(0, i - 1) : i + 2] == "HPH"
]


def read(filename):
    pending = set()
    records = {}
    tasks = 0
    key = None
    calls = 0
    for line in Path(filename).read_text().splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "PLACED":
            coords = list(map(int, w[1:]))
            assert len(coords) == len(set(coords)) == len(marks) == 64
            rows = [0] * 20
            for (i, z), (j, u) in pairwise(zip(marks, coords)):
                if j == i + 1:
                    assert abs(z % 32 - u % 32) + abs(z // 32 - u // 32) == 1
            for i, z in zip(marks, coords):
                if word[i] == "H":
                    x, y = z % 32 - 6, z // 32 - 6
                    assert 0 <= x < 12 and 0 <= y < 20
                    assert (x + y - i) % 2 == 0
                    rows[y] |= 1 << x
            assert sum(r.bit_count() for r in rows) == 55
            pending.add(tuple(rows))
            calls += 1
        elif w[0] == "task":
            assert key is None
            key = tuple(map(int, w[1:4]))
            assert key[0] == 36 and key not in records
            tasks += 1
        elif w[0] == "thread":
            assert key is not None
            counters = list(map(int, w[1:]))
            assert len(counters) == 15 and counters[14] == 0
            assert counters[0] == counters[13] == len(pending)
            records[key] = sorted(pending)
            key = None
            pending.clear()
        elif w[0] == "WALK":
            raise AssertionError("A complete walk was recorded")
    assert not pending and key is None
    assert tasks == 10 and calls == 25 and sum(map(len, records.values())) == 20
    return records


if __name__ == "__main__":
    path = (
        Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("a36.txt")
    )
    for group in read(path).values():
        for row in group:
            print("CHECK", *row)
