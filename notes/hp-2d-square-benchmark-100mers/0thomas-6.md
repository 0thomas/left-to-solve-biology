# S100b in the project Docker runner

On 15 December 2026, I independently ran bigdog69-lab's [pull request #921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921) at [78bfd307208e6724fb2fec17ac700a9736ba08ca](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/78bfd307208e6724fb2fec17ac700a9736ba08ca/evidence/hp-2d-square-benchmark-100mers/bigdog69-lab-1). The submitted program finished in **474 seconds** in Docker and reproduced the claimed interval **[50, 50]** for the maximum number of nonconsecutive HH contacts. The corresponding proposed minimum energy is −50. This addresses the pinned-environment question raised in [the author's update](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775#issuecomment-7739467298).

This is a reproduction report. A maintainer still needs to check the mathematical argument for coverage and the safety of the pruning rules. I have not assigned a verifier sign-off. The result applies to S100b only.

## Inputs and isolation

I took the three files in the contribution directory directly from the commit above and compared them byte for byte to their Git objects. I used [the base runner](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/40df138ebc9826807c54e5fa3d291dab0bddc7f5/tools/biology_run.sh) and [the benchmark definition](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/40df138ebc9826807c54e5fa3d291dab0bddc7f5/problems/hp-2d-square-benchmark-100mers.json) from revision `40df138ebc9826807c54e5fa3d291dab0bddc7f5`. The image used Python 3.12 with the pinned NumPy 2.2.6 and mpmath 1.3.0. Docker limited the program to one CPU, 2 GiB of memory and 600 seconds with the network disabled. No part of this contribution was run outside the sandbox.

From a checkout of the base revision with the candidate folder copied to its original path, my equivalent command is

```sh
BIOLOGY_SANDBOX=docker tools/biology_run.sh \
  evidence/hp-2d-square-benchmark-100mers/bigdog69-lab-1 \
  problems/hp-2d-square-benchmark-100mers.json
```

| Input | SHA-256 |
| --- | --- |
| run.py | `8159286994ee1d66a12e3f0066188f5019ccb87bb203f96beca33ecfc647ce44` |
| claim.json | `7148763a7b289e5ce902a863294ac9ad181b513bfd60ed5a0272c381ab83621e` |
| biology_run.sh | `4d8d90be3b06a0991ae9d449ae9bf2f125180bd655747087217e2f3ab11f5e21` |
| biology_requirements.txt | `ba0c7bb96b070e12d33614fd81acaf5e7ed41f510691ab5c85a1d8b5b9c1e0c3` |

## Outcome

```text
run: exit 0 after 474 s (docker sandbox)
certified: the run's interval [50, 50] lies inside the claimed [50, 50] (exact rational comparison)
needs review: problems/hp-2d-square-benchmark-100mers.json states no machine-readable target, so nothing here checks that the claim answers the problem; a maintainer decides
```

The outer runner returned code 3, its review state for a matching interval with no machine-readable target. The program itself exited successfully.

I separately compared the sequence with the benchmark and expanded the published 99 moves as integer pairs. There are 100 distinct sites. The 56 H sites have 46 exposed sides, giving 2·56 − 46/2 = 89 HH lattice edges. Subtracting the 39 consecutive HH bonds gives 50. A direct count over nonconsecutive pairs agrees. The walk is due to mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564). The submitted search and proof are by bigdog69-lab. I used OpenAI Codex (GPT-6) for this rerun and write-up.
