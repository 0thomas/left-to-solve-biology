"""Check internal consistency of the attached tables. A complete replay needs driver.py full."""

import re
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from check_pairs import check as check_pairs
from driver import audit, check_logs, pairs
from historical.recover36 import read

from gather import collect


def main(allow_partial=False):
    root = Path("records")
    wanted = audit(root / "audit.txt")
    scan = root / "scan.txt"
    done = pairs(scan, "task")
    assert done and set(done) <= set(wanted)
    received = {k: wanted[k] for k in done}
    with TemporaryDirectory() as d:
        output = Path(d) / "coverage.txt"
        check_logs([scan], received, output)
        assert output.read_bytes() == (root / "coverage.txt").read_bytes()
    cores = collect([scan])
    assert (root / "cores.txt").read_text() == "".join(
        "CHECK " + " ".join(map(str, r)) + "\n" for r in cores
    )
    saved = read("historical/a36.txt")
    pending = []
    for line in scan.read_text().splitlines():
        if line.startswith("CHECK "):
            pending.append(tuple(map(int, line.split()[1:])))
        if line.startswith("task "):
            key = tuple(map(int, line.split()[1:4]))
            if key[0] == 36:
                assert sorted(pending) == saved.pop(key)
            pending.clear()
    assert not pending and not saved
    log = (root / "finish.txt").read_text()
    n = sum(map(int, re.findall(r"threadings (\d+)$", log, re.MULTILINE)))
    assert "WALK " not in log
    assert log.endswith(
        f"Done {len(cores)} H layouts {n} marked threadings, no walks\n"
    )
    assert f"Count {n}\n" in (root / "collisions.txt").read_text()
    check_pairs(root)
    short = (root / "forced.txt").read_text().splitlines()
    assert len(short) == n + 1
    assert short[-1].startswith(f"Layouts {len(cores)} assignments {n} forced pairs")
    assert (
        (root / "compare.txt")
        .read_text()
        .endswith(
            f"Same assignments on {len(cores)} layouts with {n} distinct marked assignments.\n"
        )
    )
    sq = (root / "square.txt").read_text()
    assert "No marked placement for all modes" in sq
    assert (
        sum(map(int, re.findall(r"^mode \d+ \d+ (\d+) ", sq, re.MULTILINE)))
        == 838309081
    )
    print("Distinct H layouts", len(cores), "marked threadings", n)
    missing = set(wanted) - set(done)
    if missing:
        print(
            "PARTIAL. Outstanding keys",
            len(missing),
            "strip pairs",
            sum(wanted[k] for k in missing),
        )
        if not allow_partial:
            raise SystemExit(1)
    else:
        print(
            "All geometric keys accounted for. These checks do not rerun the native search."
        )


if __name__ == "__main__":
    main(sys.argv[1:] == ["--allow-partial"])
