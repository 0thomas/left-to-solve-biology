"""Replay S100a jobs, match independent coverage, and solve surviving H sets."""

import argparse
import re
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import redirect_stdout
from pathlib import Path

from check_pairs import check as check_pairs
from endcheck import check
from gather import collect
from near_misses import check as near_misses

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT = Path(__file__).resolve().parent
EXPECTED = 145036294074
P = {20: 727616, 21: 11811750408, 22: 434193753394}
record_header = "A e k strip_pairs after_geometry"
id3 = r"(\d+) (\d+) (\d+)"


def run(args, log, **kwargs):
    print("Running", *args, flush=True)
    with log.open("w") as output:
        subprocess.run(
            args, check=True, stdout=output, stderr=subprocess.STDOUT, **kwargs
        )


def pairs(log, label):
    out = {}
    for a, e, k, n in re.findall(
        "^" + label + " " + id3 + r" (\d+)\b", log.read_text(), re.MULTILINE
    ):
        key = int(a), int(e), int(k)
        assert key not in out, (log, "repeated job", key)
        out[key] = int(n)
    return out


def audit(log):
    official = pairs(log, "audit")
    assert official == pairs(log, "sent")
    assert sum(official.values()) == EXPECTED
    paths = {
        int(i): int(c)
        for i, c in re.findall(r"^p (\d+) paths (\d+)$", log.read_text(), re.MULTILINE)
    }
    assert paths == P
    print("Geometric path counts", paths, "total", sum(paths.values()))
    return official


def check_mask(key, rows):
    """Check one raw 20-row CHECK line against its cut, key and quotas."""
    a, e, k = key
    assert k in (0, 1) and len(rows) == 20 and a >= 28
    assert all(0 <= x < 1 << (11 - k) for x in rows)
    h = {(x, y) for y, row in enumerate(rows) for x in range(11) if row >> x & 1}
    assert len(h) == 55 and sum((x + y) % 2 == 0 for x, y in h) == 28
    left, right = min(x for x, y in h), max(x for x, y in h)
    top, bottom = min(y for x, y in h), max(y for x, y in h)
    w, t = right - left + 1, bottom - top + 1
    assert left == 1 - k and w <= 10 and w <= t and w + t <= 22
    assert top <= 9 < bottom
    assert all(rows[i] or rows[i + 1] for i in range(top, bottom))
    assert sum(y <= 9 for x, y in h) == a
    assert sum(y <= 9 and (x + y) % 2 == k for x, y in h) == e
    assert sum(y > 9 and (x + y) % 2 != k for x, y in h) == 27 - a + e + k

    last = cost = 0
    d = []
    for row in rows:
        runs = (row & ~(row << 1)).bit_count()
        cost += runs + (row & ~last).bit_count()
        d.append(2 * cost - row.bit_count() - runs)
        last = row
    assert d[9] <= cost < d[10] and cost <= 22
    if d[9] == cost:
        assert 2 * a >= 55 + rows[9].bit_count()

    def nb(z):
        x, y = z
        return {(x, y - 1), (x, y + 1), (x - 1, y), (x + 1, y)}

    assert 110 - sum(len(nb(z) & h) for z in h) // 2 == cost
    xs = {q for z in h for q in nb(z) if q not in h and len(nb(q) & h) >= 2}
    inside = {z for z in h if nb(z) <= h}
    for color in (0, 1):
        assert sum(sum(z) % 2 == color for z in xs) >= 4 + color
        assert sum(sum(z) % 2 == color for z in inside) <= 13 + color


def raw_masks(paths):
    result = {}
    for file in paths:
        pending = []
        for line in file.read_text().splitlines():
            if line.startswith("CHECK "):
                pending.append(tuple(map(int, line.split()[1:])))
            if line.startswith("task "):
                key = tuple(map(int, line.split()[1:4]))
                assert key not in result
                for rows in pending:
                    check_mask(key, rows)
                result[key] = sorted(pending)
                pending.clear()
        assert not pending
    print("Checked cut, phase and quotas on", sum(map(len, result.values())), "raw masks.")
    return result


def check_logs(paths, targets, table):
    report = {}
    for p in paths:
        text = p.read_text()
        assert "Traceback" not in text and "WALK " not in text, p
        n = pairs(p, "task")
        assert n == pairs(p, "sent"), (p, "partial output")
        assert n.keys().isdisjoint(report), p
        for a, e, k, size, reduced in re.findall(
            "^task " + id3 + r" (\d+) (\d+) ", text, re.MULTILINE
        ):
            key = int(a), int(e), int(k)
            assert int(size) == targets[key] and 0 <= int(reduced) <= int(size)
            report[key] = int(size), int(reduced)
    assert targets == {k: v[0] for k, v in report.items()}, {
        "missing": set(targets) - set(report)
    }
    table.write_text(
        record_header
        + "\n"
        + "".join(
            " ".join(map(str, (*key, *report[key]))) + "\n" for key in sorted(report)
        )
    )
    print(
        "Checked",
        len(report),
        "jobs with",
        sum(targets.values()),
        "strip pairs and",
        sum(r for _, r in report.values()),
        "after geometry",
    )


def finish(cores, log):
    n = 0
    hsets = 0
    with log.open("w") as dest, redirect_stdout(dest):
        for s in cores.read_text().splitlines():
            assert s.startswith("CHECK ")
            n += check(tuple(map(int, s.split()[1:])))
            hsets += 1
        print("Done", hsets, "H layouts", n, "marked threadings, no walks")
    assert hsets
    print(
        "Independent end search", hsets, "H layouts,", n, "marked threadings, no walks"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["test", "audit", "full", "finish"])
    parser.add_argument("-j", type=int, default=1, help="native worker limit")
    args = parser.parse_args()
    assert args.j > 0 and Path.cwd() == ROOT
    folder = Path("output")
    folder.mkdir(exist_ok=True)
    if args.mode == "finish":
        finish(Path("records/cores.txt"), folder / "finish.txt")
        return
    py = [sys.executable, "-u"]
    run(py + ["positive.py"], folder / "positive.txt")
    run(py + ["connected.py"], folder / "connected.txt")
    with (folder / "controls.dat").open("w") as f:
        subprocess.run(py + ["controls.py"], stdout=f, check=True)
    with (folder / "controls.dat").open() as f:
        run(["./scan", "controls"], folder / "controls.txt", stdin=f)
    print((folder / "controls.txt").read_text().strip())
    if args.mode == "test":
        return
    cache = Path("cache22")
    if not cache.exists():
        run(py + ["strips.py", "build"], folder / "build.txt")
    assert (cache / "complete").is_file(), "Incomplete cache"
    log = folder / "audit.txt"
    run(py + ["strips.py", "recount"], log)
    targets = audit(log)
    if args.mode == "audit":
        return
    groups = defaultdict(int)
    for (a, e, k), n in targets.items():
        groups[a, e] += n
    groups = sorted(groups, key=groups.get, reverse=True)

    def job(g):
        a, e = g
        path = folder / f"job-{a}-{e}.txt"
        run(py + ["strips.py", str(a), str(a + 1), str(e)], path)
        return path

    # The square case is independent. Limit the combined CPU count.
    paths = []
    with ThreadPoolExecutor(max_workers=args.j) as pool:
        square = pool.submit(run, ["./sqcert"], folder / "square.txt")
        jobs = [pool.submit(job, g) for g in groups]
        for task in as_completed(jobs):
            paths.append(task.result())
        square.result()
    assert "No marked placement for all modes" in (folder / "square.txt").read_text()
    check_logs(paths, targets, folder / "coverage.txt")
    cores = folder / "cores.txt"
    cores.write_text(
        "".join("CHECK " + " ".join(map(str, rows)) + "\n" for rows in collect(paths))
    )
    finish(cores, folder / "finish.txt")
    for program in ["forced", "compare"]:
        with cores.open() as inputs:
            run(py + [program + ".py"], folder / (program + ".txt"), stdin=inputs)

    check_pairs(folder)
    near_misses(folder)
    original = raw_masks([Path("records/scan.txt")])
    replay = raw_masks(paths)
    assert set(replay) == set(targets)
    for key in original:
        assert replay[key] == original[key], ("raw mask discrepancy", key)
    print("The replay reproduces the recorded masks for", len(original), "keys.")
    if set(original) == set(targets):
        for filename in ["coverage.txt", "cores.txt", "forced.txt"]:
            assert (folder / filename).read_bytes() == (
                Path("records") / filename
            ).read_bytes(), ("record discrepancy", filename)
        print("Coverage, canonical H sets and coordinates match the recorded run.")
    print(
        "All native research checks finished. This exceeds the project runner's time and language limits."
    )


if __name__ == "__main__":
    main()
