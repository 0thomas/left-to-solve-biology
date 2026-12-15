"""Compare complete marked assignments from the two Python end searches."""

import sys

import forced

import endcheck

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def direct(rows, minimum_edges=88):
    for p in forced.enumerate_marks(rows, minimum_edges):
        yield tuple(forced.xy(p[i]) for i in forced.marks)


def by_flanks(rows):
    h = endcheck.rows_to_h(rows)
    for q, mate, via in endcheck.q_choices(h):
        for p in endcheck.assignments(h, q, mate, via):
            yield tuple((int(p[i].real), int(p[i].imag)) for i in endcheck.marks)


def positive():
    walk = "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLDDLDRRDDRRURRUURDDDRURULURRURULLDLU"
    path = [(0, 0)]
    for c in walk:
        x, y = path[-1]
        path.append((x + (c == "R") - (c == "L"), y + (c == "U") - (c == "D")))
    assert set(walk) <= set("LRUD") and len(set(path)) == len(path) == 100
    sites = [path[i - 1] for i in endcheck.H]
    edges = sum(
        abs(x - u) + abs(y - v) == 1
        for j, (x, y) in enumerate(sites)
        for u, v in sites[:j]
    )
    bonds = sum(i + 1 in endcheck.H for i in endcheck.H)
    assert edges == 87 and bonds == 39 and edges - bonds == 48
    print("Published S100a fold has 100 distinct sites and 48 nonbonded HH contacts.")
    h = {path[i - 1] for i in endcheck.H}
    x0 = min(x for x, y in h)
    y0 = min(y for x, y in h)
    x0 -= (x0 + y0) % 2
    rows = [0] * (1 + max(y for x, y in h) - y0)
    for x, y in h:
        rows[y - y0] |= 1 << (x - x0)
    true = tuple((path[i - 1][0] - x0, path[i - 1][1] - y0) for i in forced.marks)
    witness = None
    for p in forced.enumerate_marks(rows, 87):
        if tuple(forced.xy(p[i]) for i in forced.marks) == true:
            witness = p
            break
    assert witness is not None
    for i, d in forced.domains(witness).items():
        x, y = path[i - 1]
        assert (x - x0, y - y0) in {forced.xy(z) for z in forced.bits(d)}
    print("All 36 ordinary positions of the control lie in the computed domains.")
    print(
        "Direct placement retained all 64 marked coordinates of the 48-contact control."
    )


def main(lines):
    assert endcheck.word == forced.word and endcheck.marks == forced.marks
    positive()
    n = total = 0
    for line in lines:
        assert line.startswith("CHECK ")
        rows = tuple(map(int, line.split()[1:]))
        a = list(by_flanks(rows))
        b = list(direct(rows))
        assert len(a) == len(set(a)) == len(b) == len(set(b))
        assert set(a) == set(b), rows
        n += 1
        total += len(a)
    assert n and total
    print(
        "Same assignments on", n, "layouts with", total, "distinct marked assignments."
    )


if __name__ == "__main__":
    main(sys.stdin)
