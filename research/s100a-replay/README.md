# S100a on the square lattice

**Proposed computational result, review pending.** My search rules out a fold with 49 or more nonbonded HH contacts. Combined with the published 48-contact walk, this gives a maximum of **48 contacts** and minimum energy **−48** for S100a. This supports the earlier result reported by bigdog69-lab in [#775](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775#issuecomment-7731185533).

The [benchmark](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers) uses 100 sites, a self-avoiding square-lattice walk and one unit of energy gained per **nonconsecutive** HH lattice edge. The walk from [mrcoven94, #472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) attains 48 contacts. [The witness check](records/positive.txt) gives the 99 moves, the sequence and the count.

This is a native **research computation**. It exceeds the project's ten-minute, single-CPU Python checker and requires external review. A [separate Python candidate](https://github.com/0thomas/left-to-solve-biology/tree/2a18e14ce9554deb94fb552d2a36b47652b2d878/evidence/hp-2d-square-benchmark-100mers/0thomas-1) encloses the maximum in [48,49] within the project runner. That candidate still needs independent verification.

## What was checked

A fold with 49 or more contacts must have H half-perimeter at most 22. Mark the 55 H and the nine P residues each flanked by H in the chain. The calculation splits into three cases.

| Case | Calculation | Result |
| --- | --- | --- |
| [Disconnected marked set](disconnected.md) | Component area bounds, row recurrence and color constraints | All 96 remaining colored layouts fail the flank test |
| [11 by 11 H box](square.md) | Interval profiles and exhaustive placement of the marks | 838,309,081 layouts after symmetry and quotas, zero placements |
| [Shorter H side at most ten](method.md) | Two strips joined at a unique cut, then placement and exact ordinary-P routing | 145,036,294,074 of 145,036,294,074 strip pairs in the recorded placement search |

[The coverage audit](counts.md) restores translations and reflections and obtains 446,006,231,418 row paths, including 434,193,753,394 at half-perimeter 22. These numbers agree exactly with [bigdog69-lab's earlier computation](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775#issuecomment-7731185533). This is an independent count by a different enumeration. Agreement on the number of paths does not verify the later placement tests.

The supplied placement logs cover **245 of 245 keys**. After the geometric tests there are 86,321,703,138 layouts counted with multiplicities. The search records the H masks it admits, then an independent Python program rebuilds all possible placements of the flanking P and the H chain on each distinct H set. The last step enumerates ordinary P routes as self-avoiding walks in the full lattice. See [the execution notes](execution.md) for file formats, the A = 36 trace and the optional symmetry tests.

On **55 distinct H sets**, the independent checker examines **83 assignments** and finds **zero self-avoiding completions**. A second solver reconstructs the same set of 64-position assignments. In every assignment, **two ordinary P positions must coincide**. This holds even if ordinary steps may revisit sites. Just 6 of the 36 ordinary positions suffice for the conflicts below. See [the argument](forced.md) and [the full coordinates](records/forced.txt). The table counts one forced pair per assignment.

| Forced pair | Assignments rejected |
| --- | ---: |
| P6 and P14 | 5 |
| P12 and P96 | 34 |
| P14 and P96 | 42 |
| P29 and P35 | 2 |

## Reproduce

For a short review on Linux, run `make review`. It needs Python 3.12 with the standard library, Make, `cmp` and `sha256sum`. It verifies the positive fold, the disconnected case, the internal consistency of the logs and both final placement searches. It relies on the reported H sets from the two large native searches. **Checking the complete upper bound requires the full replay.**

For that replay, use a little-endian x86-64 Linux machine with AVX-512F, BW, VL and VPOPCNTDQ, a C++20 compiler with the GNU intrinsic headers, Python 3.12 and NumPy 2.x. The run used GCC 14.2.0 and NumPy 2.3.5. Keep assertions enabled in both languages. Start from this directory. No network or external data files are required.

| Command | What it checks |
| --- | --- |
| `make verify` | File checksums |
| `python3 check_records.py` | Internal consistency of the supplied coverage and marked layout tables, including the A = 36 recovery |
| `make finish` | All assignments and exact ordinary-P completions on just the supplied final H sets. Standard-library Python suffices |
| `python3 -I check_pairs.py` | Verify every listed collision directly from its 64 given coordinates using finite sets |
| `make local-proof` | Reconstruct every assignment with the second solver, check the forced coincidences, then compare the two sets of 64-tuples |
| `make test` | Witness, disconnected case and positive controls. Generates 2,000 distinct H layouts from valid folds and checks all 64 marked sites in each. The 1,624 short layouts also exercise the smaller vector |
| `python3 retention.py` | After building `scan`, recreate candidate strip records directly from the final H sets and test their retention |
| `make audit` | Build the row tables, recompute the complete path counts, and check that Python and C++ agree on every product size |
| `make full JOBS=4` | Repeat all cases including the full placement search. Choose fewer jobs on a smaller machine |

The first two checks only audit records. Checking the final H sets alone leaves completeness of the search to the full replay. Allow several CPU hours for the full search. The worker count limits concurrent native searches. Intermediate files go to `output/` and `cache22/`. Use a fresh directory for an independent rerun. The output of a complete run includes `output/coverage.txt`, `output/cores.txt` and `output/finish.txt`. A crash, aborted run or incomplete set of keys cannot establish an upper bound.

For a small standalone portion after the strip build, `python3 strips.py 45 46 22` searches A = 45 and e = 22 for both phases. Each mask line begins with `CHECK`. `python3 gather.py output/job-*.txt` deduplicates the masks. `python3 -I endcheck.py < records/cores.txt` checks final completions directly.

## Sources and scope

The model and benchmark are described by [Lesh, Mitzenmacher and Whitesides](https://www.cs.mcgill.ca/~sue/papers/hp-model.pdf). Credit for the starting walk and earlier perimeter work goes to mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564). The strip enumeration adapts ideas and code for row masks, the perimeter cut and grouped joins from bigdog69-lab's [S100b work in #921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921). The S100a placement code uses the actual unequal color quotas and the word's streaks of H and P.

Bigdog69-lab reported the proposed S100a optimum first in [issue #775](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775). I found that report after writing and starting my main scans. This replay shares antecedents with that work and uses separate implementations for the cut-based search, the placement checks and the ordinary-P completions. One useful [example at 49 contacts](https://github.com/0thomas/left-to-solve-biology/blob/1c281da01e6be12f40f95b3b5982e4136c943cc9/notes/hp-2d-square-benchmark-100mers/0thomas-5.md) forces P6 and P14 onto one site. It is invalid as a benchmark fold. Work on this replay and its exposition used OpenAI Codex (GPT-6).
