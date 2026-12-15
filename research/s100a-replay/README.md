# S100a on the square lattice

**Partial native replay.** This snapshot records 180 of the 245 width-ten jobs. The geometric enumeration is complete. The supplied placement logs still leave 64,121,878,502 strip pairs outside this snapshot. The recorded jobs alone do not establish optimality.

The [benchmark](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers) uses 100 sites, a self-avoiding square-lattice walk and one unit of energy gained per **nonconsecutive** HH lattice edge. The walk from [mrcoven94, #472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) attains 48 contacts. [The witness check](records/positive.txt) gives the 99 moves, the sequence and the count.

This is a native **research computation**. It exceeds the project's ten-minute, single-CPU Python checker and requires external review. A [separate Python candidate](https://github.com/0thomas/left-to-solve-biology/tree/2a18e14ce9554deb94fb552d2a36b47652b2d878/evidence/hp-2d-square-benchmark-100mers/0thomas-1) encloses the maximum in [48,49] within the project runner. That candidate still needs independent verification.

## What was checked

A fold with 49 or more contacts must have H half-perimeter at most 22. Mark the 55 H and the nine P residues each flanked by H in the chain. The calculation splits into three cases.

| Case | Calculation | Result |
| --- | --- | --- |
| [Disconnected marked set](disconnected.md) | Component area bounds, row recurrence and color constraints | All 96 remaining colored layouts fail the flank test |
| [11 by 11 H box](square.md) | Interval profiles and exhaustive placement of the marks | 838,309,081 layouts after symmetry and quotas, zero placements |
| [Shorter H side at most ten](method.md) | Two strips joined at a unique cut, then placement and exact ordinary-P routing | 80,914,415,572 of 145,036,294,074 strip pairs in the recorded placement search |

[The coverage audit](counts.md) restores translations and reflections and obtains 446,006,231,418 row paths, including 434,193,753,394 at half-perimeter 22. These numbers agree exactly with [bigdog69-lab's earlier computation](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775#issuecomment-7731185533). This is an independent count by a different enumeration. Agreement on the number of paths does not verify the later placement tests.

The supplied placement logs cover **180 of 245 keys**. After the geometric tests there are 48,905,626,907 layouts counted with multiplicities. The search records the H masks it admits, then an independent Python program rebuilds all possible placements of the flanking P and the H chain on each distinct H set. The last step enumerates ordinary P routes as self-avoiding walks in the full lattice. See [the execution notes](execution.md) for file formats, the A = 36 trace and the optional symmetry tests.

On **36 distinct H sets**, the independent checker examines **49 assignments** and finds **zero self-avoiding completions**. A second solver reconstructs the same set of 64-position assignments. Every one has an obstruction involving only **P6, P12, P14 and P96**, even when ordinary steps may revisit sites. See [the four-position argument](four.md) and [the coordinates](records/four.txt). The table counts one forced pair per assignment.

| Forced pair | Assignments rejected |
| --- | ---: |
| P6 and P14 | 3 |
| P12 and P96 | 25 |
| P14 and P96 | 21 |

## Reproduce

Use a little-endian x86-64 Linux machine with AVX-512F, BW, VL and VPOPCNTDQ, a C++20 compiler with the GNU intrinsic headers, Python 3.12 and NumPy 2.x. The run used GCC 14.2.0 and NumPy 2.3.5. Keep assertions enabled in both languages. Start from this directory. No network or external data files are required.

| Command | What it checks |
| --- | --- |
| `make verify` | File checksums |
| `python3 check_records.py --allow-partial` | Internal consistency of the supplied coverage and marked layout tables, including the A = 36 recovery |
| `make finish` | All assignments and exact ordinary-P completions on just the supplied final H sets. Standard-library Python suffices |
| `make local-proof` | Reconstruct every assignment with the second solver, check the four positions, then compare the two sets of 64-tuples |
| `make test` | Witness, disconnected case and positive controls. Generates 2,000 distinct H layouts from valid folds and checks all 64 marked sites in each. The 1,624 short layouts also exercise the smaller vector |
| `python3 retention.py` | After building `scan`, recreate candidate strip records directly from the final H sets and test their retention |
| `make audit` | Build the row tables, recompute the complete path counts, and check that Python and C++ agree on every product size |
| `make full JOBS=4` | Repeat all cases including the full placement search. Choose fewer jobs on a smaller machine |

The first two checks only audit records. Checking the final H sets alone leaves completeness of the search to the full replay. Allow several CPU hours for the full search. The worker count limits concurrent native searches. Intermediate files go to `output/` and `cache22/`. Use a fresh directory for an independent rerun. The output of a complete run includes `output/coverage.txt`, `output/cores.txt` and `output/finish.txt`. A crash, aborted run or incomplete set of keys cannot establish an upper bound.

For a small standalone portion after the strip build, `python3 strips.py 45 46 22` searches A = 45 and e = 22 for both phases. Each mask line begins with `CHECK`. `python3 gather.py output/job-*.txt` deduplicates the masks. `python3 -I endcheck.py < records/cores.txt` checks final completions directly.

## Sources and scope

The model and benchmark are described by [Lesh, Mitzenmacher and Whitesides](https://www.cs.mcgill.ca/~sue/papers/hp-model.pdf). Credit for the starting walk and earlier perimeter work goes to mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564). The strip enumeration adapts ideas and code for row masks, the perimeter cut and grouped joins from bigdog69-lab's [S100b work in #921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921). The S100a placement code uses the actual unequal color quotas and the word's streaks of H and P.

Bigdog69-lab reported the proposed S100a optimum first in [issue #775](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775). I found that report after writing and starting my main scans. This replay shares antecedents with that work and uses separate implementations for the cut-based search, the placement checks and the ordinary-P completions. One useful [example at 49 contacts](https://github.com/0thomas/left-to-solve-biology/blob/1c281da01e6be12f40f95b3b5982e4136c943cc9/notes/hp-2d-square-benchmark-100mers/0thomas-5.md) forces P6 and P14 onto one site. It is invalid as a benchmark fold. Work on this replay and its exposition used OpenAI Codex (GPT-6).
