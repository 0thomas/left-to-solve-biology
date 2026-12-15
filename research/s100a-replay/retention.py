"""Recreate strip records for known surviving H sets without the strip DP."""

import struct
import subprocess
import sys
from pathlib import Path

from endcheck import nb, parity, rows_to_h
from gather import canonical


def boards(h):
    xs = {v for u in h for v in nb(u) if v not in h and len(nb(v) & h) >= 2}
    inside = {z for z in h if nb(z) <= h}
    pop = lambda s, c: sum(parity(z) == c for z in s)
    allowances = [
        pop(xs, 1) - 4,
        pop(xs, 0) - 5,
        13 - pop(inside, 1),
        14 - pop(inside, 0),
    ]
    assert min(allowances) >= 0
    allowance = sum(u << (8 * i) for i, u in enumerate(allowances))
    bc = int.bit_count
    for r in (1, 1j, -1, -1j):
        for flip in (True, False):
            a = {r * (z.conjugate() if flip else z) for z in h}
            x0 = int(min(z.real for z in a))
            y0 = int(min(z.imag for z in a))
            w = int(max(z.real for z in a)) - x0 + 1
            t = int(max(z.imag for z in a)) - y0 + 1
            if w > 10 or w > t:
                continue
            rows = [0] * t
            for z in a:
                rows[int(z.imag) - y0] |= 1 << (int(z.real) - x0)
            if rows[-1] > int(f"{rows[-1]:0{w}b}"[::-1], 2):
                continue
            c = last = 0
            cuts = []
            for x in rows:
                runs = bc(x & ~(x << 1))
                c += runs + bc(x & ~last)
                cuts.append(2 * c - runs - bc(x))
                last = x
            i = max(i for i, d in enumerate(cuts) if d <= c)
            top = rows[: i + 1][::-1]
            bot = rows[i + 1 :]
            k = (i + x0 + y0) % 2
            n = sum(map(bc, top))
            if n < 28 or (cuts[i] == c and 2 * n < 55 + bc(rows[i])):
                continue
            e = sum(bc(x & (682 if j % 2 else 341)) for j, x in enumerate(top))

            def pack(seq):
                assert 0 < len(seq) <= 10 and seq[-1]
                return struct.pack(
                    "<10HBBH",
                    *(seq + [0] * (10 - len(seq))),
                    max(seq).bit_length(),
                    len(seq),
                    0,
                )

            header = struct.pack("<5i", n, e, k, 1, 1)
            body = pack(top) + pack(bot)
            groups = struct.pack("<12I", 1, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, allowance)
            yield header + body + groups + bytes(12)


def main(path, binary):
    cores = [
        tuple(map(int, l.split()[1:])) for l in Path(path).read_text().splitlines()
    ]
    data = b"".join(s for row in cores for s in boards(rows_to_h(row)))
    p = subprocess.run(
        [binary], input=data, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True
    )
    passed = {
        canonical(rows_to_h(tuple(map(int, s.split()[1:]))))
        for s in p.stdout.decode().splitlines()
        if s.startswith("CHECK ")
    }
    assert passed == set(cores), (path, binary, "Missing", set(cores) - passed)
    print("Retained", len(passed), "of", len(cores), "known marked H layouts")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(
        sys.argv[1] if len(sys.argv) > 1 else "records/cores.txt",
        sys.argv[2] if len(sys.argv) > 2 else "./scan",
    )
