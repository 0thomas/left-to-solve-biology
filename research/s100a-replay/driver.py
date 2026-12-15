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
    print(
        "All native research checks finished. This exceeds the project runner's time and language limits."
    )


if __name__ == "__main__":
    main()
