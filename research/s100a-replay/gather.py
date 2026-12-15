import sys
from pathlib import Path

from endcheck import H, marks, rows_to_h


def normalize(h):
    l = min(z.real for z in h)
    t = min(z.imag for z in h)
    vs = [z - l - t * 1j for z in h]
    height = int(1 + max(z.imag for z in vs))
    s = int(l + t) % 2
    rows = [0] * height
    for z in vs:
        rows[int(z.imag)] |= 1 << (int(z.real) + s)
    return tuple(rows)


def canonical(h):
    return min(
        normalize({(z.conjugate() if m else z) * r for z in h})
        for r in [1, -1, 1j, -1j]
        for m in (0, 1)
    )


def collect(files):
    cores = set()
    for fn in files:
        for line in Path(fn).read_text().splitlines():
            if line.startswith("CHECK "):
                h = rows_to_h(tuple(map(int, line.split()[1:])))
            elif line.startswith("PLACED "):
                v = list(map(int, line.split()[1:]))
                if len(v) != 64:
                    continue
                h = {z % 32 + 1j * (z // 32) for i, z in zip(marks, v) if i in H}
            else:
                continue
            rows = canonical(h)
            assert rows_to_h(rows)
            cores.add(rows)
    return sorted(cores)


if __name__ == "__main__":
    for r in collect(sys.argv[1:]):
        print("CHECK", *r)
