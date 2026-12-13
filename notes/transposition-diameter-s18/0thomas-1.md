# A second full replay of the S₁₈ transposition bound

**Result.** For exchanges of contiguous adjacent blocks, the maximum sorting distance on 18 letters is 10. The argument below proves the upper bound by induction from six and eight letters. The supplied checker replays a complete sorting path for every representative left by the reductions. It uses no table of published diameters. A separate lower-bound program checks a specific permutation.

This is a peer audit of [PR 410](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/410) at commit `097f8fa7adfe7ac6ef68f7f3c8ff667655e64d88`. That PR, integrated by theopavlove, reproduces MoistGavin's [candidate 3702](https://github.com/MoistGavin/left-to-solve-biology/commit/a2db4097a66fccd7a398404ab4a834a9d146450a) byte for byte. It builds on Darby Bailey's [earlier certificate](https://github.com/darbybailey/left-to-solve-biology/tree/d409219022647bff005e1be144aead0231a7c8db/notes/transposition-diameter-s18/darbybailey-diameter) and the stride-seven example also noted by mprocto8. I used the two circle orders and the two-cut reductions from that work, and the maximum-step rooting suggested by MoistGavin. Desk references include #458, #1748, #2222, #2273, #3660, #3678, #3702 and #4853. The audit code was written independently for 0thomas with OpenAI Codex. No priority claim is made.

## What was checked

The original Python submission produced the exact interval [10, 10] in 517 seconds in the project's offline 600-second sandbox. I separately recorded all 5,890,575 calls to its upper-bound replay routine, then applied the 28,650,437 swaps to the input words in C++. The contracted sizes met their budgets. After canonicalization and deduplication, the resulting **input** list matched the independently generated list byte for byte. I also extended these prefixes to full paths, transported them to the lexicographically least representatives, and checked 53,555,033 literal swaps ending at identity.

The standalone proof below goes further. It generates paths directly on the canonical representatives. It requires no files from PR 410 and makes no use of its path finder, case partition, split search or stored exceptions. The two sets of full paths generally differ. The direct computation gave the following counts. Here a rooted word uses the maximum-step rule given below and has passed the one-move tests.

| Letters | Bound | Rooted words | After two-move tests | Classes | Swaps replayed |
|---:|---:|---:|---:|---:|---:|
| 10 | 6 | 259 | 45 | 18 | 107 |
| 12 | 7 | 3,770 | 775 | 245 | 1,692 |
| 14 | 8 | 107,648 | 14,264 | 4,102 | 32,339 |
| 16 | 9 | 3,376,035 | 423,554 | 129,650 | 1,148,171 |
| 18 | 10 | 150,796,378 | 17,134,265 | 5,451,411 | 53,648,376 |

Across the five sizes, the checker verified 5,585,426 complete paths comprising 54,830,685 exchanges. At size 18 the direct paths have lengths 8, 9 and 10 with multiplicities 71, 865,592 and 4,585,748. These are witness lengths. They need not be shortest.

## The circle and the lower bound

Let $m$ be the number of letters and $N=m+1$. Prepend 0 and place the word on a directed circle. Label the positions $0,\ldots,N-1$. Write $p$ for the position-to-label permutation, $S(x)=x+1$ modulo $N$, $F=p^{-1}Sp$ for the desired successor, and $G=S^{-1}F$. A fixed point of $G$ is a correct adjacency, called a bond.

Cut immediately after three positions $x,y,z$ in clockwise order. Each receives the old successor of the next cut. With $T=(x\ y\ z)$ the current successor becomes $ST$, and the discrepancy becomes $T^{-1}G$ on the same vertices. Starting with the smallest cut position gives exactly a legal exchange of two adjacent blocks in the zero-anchored word. This description persists under further moves, using the current circular order.

Each cut changes the number of odd cycles of the discrepancy, counting singleton cycles, by at most two. Indeed it either joins three cycles into one, reconnects two into two, or replaces one by one or three. The parity of the number of odd cycles is constant, and only the affected cycles can contribute a change.

At $m=18$ take $p(i)=7i$ modulo 19. There is one odd cycle. The program `lower.py` tries all 969 possible first moves using successor edges and verifies that the odd count remains one in every case. Its label-based discrepancy is conjugate to the inverse of $G$, so cycle lengths agree. After only eight further moves the count is at most 17. Identity needs 19. The same program replays ten legal moves to identity, giving the witness exact distance ten.

## Upper induction

For even $m$ set $B_m=m/2+1$. Breadth-first search in `base.py` reaches all $6!$ and $8!$ permutations in at most four and five exchanges, respectively. Reversing an exchange is legal. For $m=10,12,14,16,18$ assume the previous two even bounds.

One may contract any selected correct adjacencies, carry those blocks through a shorter sorting sequence, and lift its cuts. This also works for a block crossing 0 by changing the anchor on the circle. An extra letter can always be handled at cost at most one by deleting it, carrying it with its predecessor, then moving it to the desired place. The diameter is nondecreasing by projecting a path onto a subset of letters and dropping empty moves.

A word already having a bond consequently needs at most $B_{m-2}+1=B_m$ moves. A move making two bonds, or two moves making four, likewise suffices since $1+B_{m-2}=2+B_{m-4}=B_m$. We now derive necessary properties of a word that could require more.

### One-move tests

A clockwise triple of distinct positions $x,Gx,G^2x$ would allow a cut fixing the first two. Thus no such triple is clockwise. Inversion preserves distance since it reverses and inverts a factorization into exchanges. The same argument applies to $p^{-1}$.

Use residues in $[0,N-1]$ and write $r(x)=x-Gx$ and $s(x)=p(Gx)-p(x)$ modulo $N$. The discrepancy of the inverse word is $pG^{-1}p^{-1}$, so inversion interchanges the lists of $r$ and $s$, reversing each cycle. Neither list contains zero by the bond test. A unit $r$ would give $F(x)=x$, which is impossible, and the inverse argument excludes unit $s$. The triple condition reads

$$
r(x)+r(Gx)\le N,\qquad s(x)+s(Gx)\le N.
$$

Equality corresponds to a two-cycle. Thus every entry is between 2 and $N-2$.

### Two-move tests

Apply each test to the word and its inverse. If $G$ has transpositions $(a\ c),(b\ d)$ with $a,b,c,d$ clockwise, the first cut $(a\ b\ c)$ fixes $c$ and leaves the cycle $(a\ b\ d)$. The new clockwise order from $a$ encounters $c,b,d$, making the second cut $(a\ b\ d)$ legal.

For a three-cycle with vertices $a,b,c$ clockwise, the cycle must be $(a\ c\ b)$ by the one-move test. The three open gaps between its vertices are nonempty because a unit backward step is impossible. Suppose an edge $x\mapsto y$ of $G$ goes from one gap to the next clockwise gap. Take $z$ in the third gap. Cutting $(x\ y\ z)$ fixes $x$ and reverses the relative circular order of $a,b,c$ while leaving their discrepancy cycle untouched. The second cut $(a\ c\ b)$ now fixes all three. Both tests give four bonds in two moves.

### Why the independent enumeration covers the rest

Changing the anchor while subtracting its label and reversing both cyclic orders preserve the move set. Together with inversion these produce at most $4N$ representatives. The code compares all of them lexicographically, including ties. These images form the entire orbit under those operations, since inversion exchanges the two orders and carries reanchoring to reanchoring at the corresponding label.

Let $q=p^{-1}$. Choose a potentially hard class and take $q$ to be its least representative, with $p$ its inverse. Every representative of this class must survive all the preceding tests. Reanchoring $p$ at each position realizes every $r$ value at zero. Inverting first does the same for $s$. As $q(1)=N+1-r(0)$ when $r(0)\ge2$, lexicographic minimality forces $r(0)=M$, the maximum over both lists for $p$. This justifies accepting only words for which $q$ is canonical. No uniqueness of a maximizing root is assumed.

For each $2\le M\le N-2$, `coverage.cpp` sets $q(0)=0$ and assigns positions in order of increasing label $t$. At $x=q(t)$ choose $y=Gx$, which forces $q(t+1)=y+1$ modulo $N$. This must be an unvisited position except on closing the cycle, where it must be zero. The first target is $N-M$. The only other pruning rules are as follows.

* Each unused row initially permits exactly the targets of backward step 2 through $M$. A chosen target is removed everywhere. A neighboring incoming or outgoing step must satisfy the adjacent $r$ sum. The implementation uses masks to remove precisely the conflicting entries. An empty unused row precludes completion.
* For a target assigned in the future, its label must occur within $M$ steps of the source. When that deadline is reached the branch dies if it is still unseen.
* For a target of earlier label $u<t$, the step is $s(x)=N+u-t$, so $u\le t+M-N$. The predecessor $a=G^{-1}x$ must already be ranked, since a future predecessor would violate its adjacent $s$ sum. The remaining condition on it is $u\le p(a)$. The outgoing adjacent sum requires $u<p(Gy)\le t$. The mask `ready` records precisely those earlier vertices whose successor was ranked after them and by the current step. The predecessor of the current position is added before testing candidates.

All step conditions are asserted again on complete words. Only then are the two-move exclusions and symmetry comparison applied. For independent small-scale tests, `smallcheck.cpp` compares the rooted counts and entire surviving canonical sets against literal permutation enumeration on five through ten letters.

## The path files and their checker

The generator searches for cuts creating two or three bonds, with a limited allowance for a single bond or an initial setup move. Once at most ten circular blocks remain, it lifts a breadth-first path on at most nine letters. Failure to find a path aborts. Correctness requires no completeness property of this search.

For $S_m$, `expected.bin` contains sorted representatives as consecutive $(m+1)$-byte records including zero. The corresponding `direct.td` holds one 13-byte record per word. Read the record as a little-endian integer. Its bottom 100 bits are ten successive 10-bit digits in order from low to high. Each digit is the zero-based lexicographic index of a triple $1\le i<j<k\le m+1$. Padding is 1023, and the high four bits must vanish.

The separate `verify.cpp` reads only these two streams. It checks strict ordering, legal permutations and cut codes, the bound $B_m$, and both end-of-file conditions. It applies the four-slice concatenation in the problem statement for every digit and checks every final letter against identity. The SHA-256 values are regression checks. Coverage and correctness come from the reductions, enumeration and literal replay.

This is an independently reproducible computational argument. The surrounding mathematical reasoning remains subject to review. The C++ replay is supplementary to the project's Python contract.


## Reproduction from this note

The blocks at the end of this note are the complete source. Save the raw Markdown as `0thomas-1.md` in a fresh directory, review the code, then copy each file block to its indicated name. The following optional extractor makes these copies locally.

```python
from pathlib import Path
import re
s = Path("0thomas-1.md").read_text()
parts = re.findall(r"^### File ([a-z_]+\.(?:cpp|hpp|py|sh))\n\n```\w+\n(.*?)^```$", s, re.M | re.S)
assert len(parts) == 13
for name, data in parts:
    with open(name, "x") as f:
        f.write(data)
```

The two proof archives are generated locally to keep this source note small. Generating the direct files is sufficient to check the mathematical result. To regenerate the PR-derived file, follow the last section before the sources.

## Standalone proof

Use a 64-bit Linux shell with Bash, Python 3, GNU coreutils and g++ with C++17. Allow about 1 GB of spare disk space. Run commands from this directory. The destination directory must be new.

```bash
bash independent.sh audit-direct
```

This enumerates the base cases, checks the lower bound and runs a brute-force regression test. It independently generates the representatives and paths for each even size from 10 to 18. It then verifies those paths and checks ten file digests. The proof files are named `audit-direct/S*/direct.td`. The inputs `expected.bin` are ordered canonical words, with the initial zero.

To skip the direct path search and verify existing files, first put the five path files in one directory named `S10.td`, `S12.td`, `S14.td`, `S16.td` and `S18.td`. Use the absolute directory name in `CERT_DIR`.

```bash
CERT_DIR="$PWD/certificates" bash independent.sh audit-existing
```

## Audit of the submitted paths

The optional file `complete.td18` generated from the pull request uses the independently completed prefixes from PR 410. It is a different file from `S18/direct.td`. Check it offline without regenerating the prefixes using

```bash
bash replay.sh audit-completed complete.td18
```

If you already computed `audit-direct`, the shortest equivalent check of the stored moves is

```bash
audit-direct/S18/verify audit-direct/S18/expected.bin complete.td18
```

## Reconstructing the submitted prefixes

For a separate optional comparison with the [exact PR source](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/097f8fa7adfe7ac6ef68f7f3c8ff667655e64d88/evidence/transposition-diameter-s18/theopavlove-1/run.py), save that file as `run.py`. The script requires this specific SHA-256 digest and checks it before execution.

```text
536242e3aa6b078a2bdeb9e8d2892a808dd9520e93800d7564c94381b2145fcc
```

Set `BIOLOGY_IMAGE` to an existing local image built by the project from Python 3.12 with NumPy 2.2.6 and mpmath 1.3.0. On this run its tag was `lts-biology-run:ba0c7bb96b07`.

```bash
BIOLOGY_IMAGE=lts-biology-run:ba0c7bb96b07 bash replay.sh audit-from-pr run.py
```

The optional comparison requires Docker and about 1 GB of free disk. The original source runs in an isolated offline container with assertions enabled. Its lower-bound routine runs first. `record_paths.py` then wraps the original replay function, retaining every check and writing each upper-bound word, length and list of cuts. The wrapper is solely for this additional analysis. The official replay used the original unmodified entry point with its 600-second limit.

`check_paths.cpp` uses independent modular rotations and counts the final circular runs to replay the short paths. It compares the contracted sizes against [Eriksson et al., Table 1](https://www.math.kth.se/math/GRU/2007.2008/SF2708/mtrl/sabh.pdf) and [Silva et al., Theorem 7.5](https://arxiv.org/pdf/2609.17493v3#page=23). The sorted deduplicated class file must equal the independent enumeration byte for byte.

`finish.cpp` extends the first submitted prefix for each class. It carries existing bonds, finds setup exchanges when needed, and lifts exact small paths. To sort the inverse it reverses and inverts the list of exchanges. Reanchoring tracks the new position of the chosen anchor after each move. Reflection maps the boundary after an old position to the boundary before its image. Every transported path is replayed on the canonical word and then independently replayed by `verify.cpp`.

The SHA-256 of the completed PR-derived file is `89e2a9d6822f6d1aad214ece53850ee2c9fafd57ed844d9a60111f2fd9de34e2`. The directly generated S₁₈ file has digest `62899708cbf92cac74c91cb14467332cdcf3e5c5b1ec646e879d6a65a453fa40`.


## Sources

### File base.py

```python
"""Exhaustive starting cases for the even-size upper induction."""
from itertools import combinations
from math import factorial


def upper(n, limit):
    # Reversing a block exchange is another block exchange. Reaching all
    # permutations from identity is equivalent to sorting them all.
    start = bytes(range(1, n + 1))
    cuts = list(combinations(range(n + 1), 3))
    layer, reached = {start}, {start}
    counts = [1]
    for _ in range(limit):
        fresh = set()
        for word in layer:
            for i, j, k in cuts:
                target = word[:i] + word[j:k] + word[i:j] + word[k:]
                if target not in reached:
                    fresh.add(target)
        reached.update(fresh)
        layer = fresh
        counts.append(len(fresh))
    if len(reached) != factorial(n):
        raise AssertionError((n, counts))
    print("S%d layers %s; reached %d" % (n, counts, len(reached)))


upper(6, 4)
upper(8, 5)
```

### File lower.py

```python
"""Direct independent test of PR 410's distance-ten witness, by successor maps."""

from itertools import combinations
from collections import Counter

n = 19
p = tuple((7 * i) % n for i in range(n))
if not __debug__:
    raise RuntimeError("Enable assertions for the audit")


def discrepancy(word):
    # Edge starting at a label, followed backwards from its actual successor
    # by one target edge. This map is conjugate to the inverse discrepancy.
    return tuple((word[(word.index(k) + 1) % n] - 1) % n for k in range(n))


def lengths(word):
    f = discrepancy(word)
    remaining = set(range(n))
    out = []
    while remaining:
        z = min(remaining)
        j = 0
        while z in remaining:
            remaining.remove(z)
            z = f[z]
            j += 1
        out.append(j)
    return tuple(sorted(out))


def swap(word, abc):
    i, j, k = abc
    if not 1 <= i < j < k <= n:
        raise ValueError(abc)
    # Construct the new directed edges, then traverse from zero.
    s = dict(zip(word, word[1:] + word[:1]))
    a, b, c = (word[h - 1] for h in abc)
    s[a], s[b], s[c] = s[b], s[c], s[a]
    result = [0]
    for _ in range(n - 1):
        result.append(s[result[-1]])
    assert len(set(result)) == n and s[result[-1]] == 0
    return tuple(result)


first = Counter(lengths(swap(p, c)) for c in combinations(range(1, n + 1), 3))
print("first-step cycle type counts", dict(first))
assert lengths(p) == (19,) and sum(first.values()) == 969
assert all(sum(k % 2 for k in t) == 1 for t in first)
path = [
    (1, 2, 6),
    (2, 6, 12),
    (2, 13, 15),
    (5, 13, 16),
    (3, 7, 14),
    (5, 12, 17),
    (1, 8, 13),
    (4, 10, 18),
    (1, 7, 16),
    (7, 13, 19),
]
for m, c in enumerate(path, 1):
    p = swap(p, c)
    print(m, c, p, lengths(p))
assert p == tuple(range(n))
print("No nine-move sort. Ten-move witness reproduced.")
```

### File coverage.cpp

```cpp
#include <array>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <ctime>
#include <cstring>
#include <cassert>
#include <vector>
#include <numeric>
using namespace std;

#ifndef SIZE
#define SIZE 19
#endif
constexpr int n = SIZE;
static_assert(4 <= n && n < 32);
#ifdef NDEBUG
#error "Run the audit with assertions enabled"
#endif
using Mask = uint32_t;
using Word = array<uint8_t, n>;
constexpr Mask bit(int x) { return Mask(1) << x; }
constexpr int dist(int x, int y) { return (x - y + n) % n; }
constexpr Mask all = bit(n) - 1;
constexpr int nextpos(int x) { return (x + 1) % n; }
struct alignas(64) Domains {
  Mask d[32];
};
Domains keep[n][n];
int limit;
Word q, p, g, pred;
Mask rankThrough[n + 1];
unsigned long long nodes[n + 1], leaves;
void preprocess() {
  for (int x = 0; x < n; x++)
    for (int y = 0; y < n; y++) {
      int r = dist(x, y);
      for (int z = 0; z < 32; z++) {
        Mask mask = ~bit(y);
        if (z < n) {
          if (dist(z, x) + r > n)
            mask &= ~bit(x);
          if (z == y)
            for (int w = 0; w < n; w++)
              if (dist(y, w) + r > n)
                mask &= ~bit(w);
        }
        keep[x][y].d[z] = mask;
      }
    }
}

#include "compare.hpp"
vector<Word> words;
unsigned long long restricted = 0;
void completed() {
  int mx = 0;
  for (int i = 0; i < n; i++) {
    int j = g[i], k = g[j];
    assert(q[p[i]] == i && (g[i] + 1) % n == q[(p[i] + 1) % n]);
    int r = dist(i, j), s = dist(p[j], p[i]);
    assert(r >= 2 && s >= 2 && r + dist(j, k) <= n && s + dist(p[k], p[j]) <= n);
    mx = max(mx, max(r, s));
  }
  assert(mx == limit && dist(0, g[0]) == limit);
  leaves++;
  if (retained(g) && retained(cover(p))) {
    ++restricted;
    // q[1]=n+1-r(0). Among all roots and both orders the smallest
    // possible first nonzero label is n+1-limit. Thus the globally least
    // representation occurs as q for at least one of the maximum roots.
    if (canonical(q, p) == q)
      words.push_back(q);
  }
}

// p[q[t]]=t, G(q[t])=q[t+1]-1 (cyclic indices).
// free consists of the positions not yet ranked. An earlier target y is ready
// once its G successor, of higher rank than y itself, has been visited.
void walk(int t, Mask free, Mask ready, const Domains &D) {
  ++nodes[t];
  int x = q[t], a = pred[x];
  if (t >= limit && (free & bit(g[q[t - limit]])))
    return;
  Mask cand = D.d[x] & (t == n - 1 ? bit(n - 1) : free >> 1);
  if (a < n) {
    ready |= bit(a);
    // p(y) <= p(a), and the reverse gap p(y)+n-t <= limit.
    int end = min(int(p[a]), t + limit - n);
    cand &= free | (end >= 0 ? ready & rankThrough[end] : 0);
  } else
    cand &= free;
  if (t == 0)
    cand &= bit(n - limit);
  while (cand) {
    int y = __builtin_ctz(cand);
    cand &= cand - 1;
    g[x] = y;
    if (t == n - 1) {
      completed();
      break;
    }
    int v = y + 1;
    Domains E;
    for (int u = 0; u < 32; u++)
      E.d[u] = D.d[u] & keep[x][y].d[u];
    E.d[x] = bit(n); // assigned rows only keep a non-target sentinel
    unsigned empty = 0;
    for (int u = 0; u < 32; u++)
      empty |= (E.d[u] == 0);
    if (empty)
      continue;
    pred[y] = x;
    p[v] = t + 1;
    q[t + 1] = v;
    rankThrough[t + 1] = rankThrough[t] | bit(v);
    walk(t + 1, free ^ bit(v), ready, E);
    pred[y] = n;
  }
}

int main() {
  preprocess();
  unsigned long long total = 0;
  for (limit = 2; limit <= n - 2; limit++) {
    Domains D = {};
    leaves = 0;
    memset(nodes, 0, sizeof(nodes));
    for (int x = 0; x < n; x++)
      for (int y = 0; y < n; y++)
        if (2 <= dist(x, y) && dist(x, y) <= limit)
          D.d[x] |= bit(y);
    for (int x = n; x < 32; x++)
      D.d[x] = bit(n);
    p[0] = q[0] = 0;
    rankThrough[0] = 1;
    pred.fill(n);
    walk(0, all - 1, 0, D);
    total += leaves;
    printf("%d %llu leaves, %llu nodes, %.3f cpu s\n", limit, leaves,
           accumulate(nodes, nodes + n, 0ull), double(clock()) / CLOCKS_PER_SEC);
    fflush(stdout);
  }
  printf("TOTAL %llu, restricted %llu, canonical %zu\n", total, restricted, words.size());
  save(words, "expected.bin");
  return 0;
}
```

### File compare.hpp

```cpp
#pragma once
#include <fstream>
#include <string>
#include <iostream>

Word invert(const Word &w) {
  Word a{};
  for (int i = 0; i < n; ++i)
    a[w[i]] = i;
  return a;
}
Word cover(const Word &w) {
  Word a{};
  for (int i = 0; i < n; ++i)
    a[w[i]] = dist(w[nextpos(i)], 1);
  return a;
}
// Simultaneous reversal, change of root, inverse. Evaluate the complete
// words lexicographically, without a specialized tie or minimum-step test.
Word canonical(const Word &a, const Word &b) {
  Word best = a;
  for (const Word *w : {&a, &b})
    for (int i = 0; i < n; ++i)
      for (int s : {1, -1}) {
        for (int k = 1; k < n; ++k) {
          int t = dist(n + s * ((*w)[(i + n + s * k) % n] - (*w)[i]), 0);
          if (t > best[k])
            break;
          if (t < best[k]) {
            for (; k < n; ++k)
              best[k] = dist(n + s * ((*w)[(i + n + s * k) % n] - (*w)[i]), 0);
            break;
          }
        }
      }
  return best;
}
// Independently test complete permutations only. A 2-cycle cannot cross
// another 2-cycle. A 3-cycle cannot have a disjoint G edge to the next gap.
bool retained(const Word &d) {
  for (int x = 0; x < n; x++) {
    int y = d[x];
    if (y < x)
      continue;
    int z = d[y];
    if (z == x) {
      for (int k = x + 1; k < y; k++)
        if (d[d[k]] == k && (d[k] < x || d[k] > y))
          return false;
    } else if (z > x && d[z] == x) {
      if (z < y)
        swap(z, y);
      auto gap = [&](int w) { return w < x || w > z ? 0 : (w < y ? 1 : 2); };
      for (int k = 0; k < n; k++) {
        if (k != x && k != y && k != z && gap(d[k]) == (gap(k) + 1) % 3)
          return false;
      }
    }
  }
  return true;
}
void save(vector<Word> &words, const string &path) {
  sort(words.begin(), words.end());
  words.erase(unique(words.begin(), words.end()), words.end());
  ofstream out(path, ios::binary);
  if (!out)
    abort();
  static_assert(sizeof(Word) == n);
  out.write(reinterpret_cast<const char *>(words.data()), words.size() * n);
  out.close();
  if (!out)
    abort();
  cout << "unique " << words.size() << " at " << path << endl;
}
```

### File smallcheck.cpp

```cpp
#define main saved_main
#include "coverage.cpp"
#undef main
#include <set>
int main() {
  preprocess();
  unsigned long long mine = 0, brute = 0;
  for (limit = 2; limit <= n - 2; limit++) {
    Domains D = {};
    leaves = 0;
    for (int x = 0; x < n; x++)
      for (int y = 0; y < n; y++)
        if (2 <= dist(x, y) && dist(x, y) <= limit)
          D.d[x] |= bit(y);
    for (int x = n; x < 32; x++)
      D.d[x] = bit(n);
    p[0] = q[0] = 0;
    rankThrough[0] = 1;
    pred.fill(n);
    walk(0, all - 1, 0, D);
    mine += leaves;
  }
  array<int, n> labels;
  iota(labels.begin(), labels.end(), 0);
  set<Word> check;
  do {
    Word a;
    copy(labels.begin(), labels.end(), a.begin());
    auto b = invert(a);
    auto e = cover(a), f = cover(b);
    bool ok = true;
    int mx = 0;
    for (auto *d : {&e, &f}) {
      for (int i = 0; i < n; ++i) {
        int j = (*d)[i], k = (*d)[j];
        if (i == j || (i != k && dist(j, i) < dist(k, i))) {
          ok = false;
          break;
        }
        mx = max(mx, dist(i, j));
      }
      if (!ok)
        break;
    }
    if (!ok)
      continue;
    if (dist(0, e[0]) == mx)
      brute++;
    if (retained(e) && retained(f))
      check.insert(canonical(a, b));
  } while (next_permutation(labels.begin() + 1, labels.end()));
  assert(mine == brute);
  sort(words.begin(), words.end());
  assert(words.size() == check.size() && equal(words.begin(), words.end(), check.begin()));
  printf("S%d: %llu maximum-rooted, %zu surviving classes match brute force\n", n - 1, mine,
         words.size());
}
```

### File solve.cpp

```cpp
// Standalone path generation. No data or code from a candidate is needed.
#include "solver.hpp"

unsigned long long calls = 0;
bool search(const Word &a, Path &path, int slack, int budget) {
  if (++calls > static_cast<unsigned long long>(budget))
    return false;
  int ends[n];
  int m = boundaries(a, ends);
  if (m == 0)
    return true;
  if (m <= 10)
    return finishSmall(a, m, ends, path);
  if (path.size() >= 7)
    return false;
  Word q = invert(a), g;
  for (int i = 0; i < n; ++i)
    g[i] = dist(q[nextpos(a[i])], 1);
  // A directed G path x,y,z clockwise creates two bonds. With a single
  // correct reconnection, x -> y, use any third boundary after y before x.
  auto step = [&](int x, int y, int z, int remaining) {
    Cut cut = {x + 1, y + 1, z + 1};
    sort(cut.begin(), cut.end());
    Word b = a;
    applyCut(b, cut);
    path.push_back(cut);
    if (search(b, path, remaining, budget))
      return true;
    path.pop_back();
    return false;
  };
  for (int i = 0; i < m; i++) {
    int x = ends[i], y = g[x], z = g[y];
    if (dist(z, x) > dist(y, x) && step(x, y, z, slack))
      return true;
  }
  if (slack > 0) {
    for (int i = 0; i < m; i++) {
      int x = ends[i], y = g[x];
      for (int z = nextpos(y); z != x; z = nextpos(z)) {
        if (g[z] != z && g[y] != z && g[z] != x && step(x, y, z, slack - 1))
          return true;
      }
    }
  }
  if (slack >= 2 && path.empty()) {
    for (int i = 0; i < m; i++)
      for (int j = i + 1; j < m; j++)
        for (int k = j + 1; k < m; k++) {
          int x = ends[i], y = ends[j], z = ends[k];
          if (g[x] != y && g[y] != z && g[z] != x && step(x, y, z, slack - 2))
            return true;
        }
  }
  return false;
}
int main(int argc, char **argv) {
  require(argc == 3, "usage: solve expected.bin direct.td18");
  static_assert(sizeof(Word) == n && sizeof(Entry) == 13);
  prepare();
  ifstream f(argv[1], ios::binary);
  ofstream out(argv[2], ios::binary);
  require(bool(f) && bool(out), "files");
  unsigned long long histogram[11] = {}, tier[8] = {}, total = 0, nodes = 0;
  size_t records = 0;
  Word a;
  Path path;
  path.reserve(10);
  while (f.read((char *)a.data(), n)) {
    unsigned mask = 0;
    for (int l : a) {
      require(l < n, "out of range");
      mask |= 1u << l;
    }
    require(mask == (1u << n) - 1 && a[0] == 0, "word");
    bool solved = false;
    for (int s = 1; s <= 2; s++) {
      calls = 0;
      path.clear();
      solved = search(a, path, s, 1000000);
      nodes += calls;
      if (solved) {
        tier[s]++;
        break;
      }
    }
    if (!solved) {
      cerr << "Unsolved index " << records << ": ";
      for (int x : a)
        cerr << x << " ";
      cerr << endl;
      return 2;
    }
    require(path.size() <= cap, "long solution");
    Word test = a;
    for (auto cut : path)
      applyCut(test, cut);
    require(test == identity, "bad path");
    Entry entry = encode(path);
    out.write((char *)entry.data(), sizeof(Entry));
    total += path.size();
    histogram[path.size()]++;
    records++;
    if (records % 500000 == 0)
      cout << "Generated " << records << " with " << nodes << " nodes" << endl;
  }
  out.close();
  require(bool(out) && f.eof() && f.gcount() == 0 && records == classes, "coverage");
  cout << records << " classes, " << total << " swaps, " << nodes << " nodes" << endl;
  for (int i = 0; i < 8; i++)
    if (tier[i])
      cout << "slack " << i << ": " << tier[i] << endl;
  for (int i = 0; i <= 10; i++)
    if (histogram[i])
      cout << i << " moves: " << histogram[i] << endl;
}
```

### File solver.hpp

```cpp
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;

#ifndef SIZE
#define SIZE 19
#endif
constexpr int n = SIZE;
static_assert(n >= 11 && n <= 19 && n % 2 == 1);
constexpr int cap = (n + 1) / 2;
constexpr int letters = n * (n - 1) * (n - 2) / 6;
using Word = array<uint8_t, n>;
constexpr int nextpos(int x) { return (x + 1) % n; }
constexpr int dist(int x, int y) { return (x - y + n) % n; }
#include "compare.hpp"
using Cut = array<int, 3>;
using Path = vector<Cut>;
using Entry = array<uint8_t, 13>;
constexpr size_t classes = array<size_t, 5>{18, 245, 4102, 129650, 5451411}[(n - 11) / 2];
Word identity;
int code[n + 1][n + 1][n + 1];
int factorial[10];
struct Parent {
  Cut back;
  int distance = -1;
};
vector<Parent> table[10];

void require(bool valid, const char *message) {
  if (!valid) {
    cerr << message << endl;
    exit(1);
  }
}
bool valid(Cut cut) {
  auto [i, j, k] = cut;
  return 1 <= i && i < j && j < k && k <= n;
}
Cut inverseCut(Cut cut) {
  auto [i, j, k] = cut;
  return {i, i + k - j, k};
}
void applyCut(Word &a, Cut cut) {
  require(valid(cut), "bad cut");
  rotate(a.begin() + cut[0], a.begin() + cut[1], a.begin() + cut[2]);
}
int indexOf(const Word &a, int m) {
  int rank = 0;
  unsigned used = 1;
  for (int i = 1; i <= m; i++) {
    unsigned bit = 1u << a[i];
    rank = rank * (m - i + 1) + a[i] - __builtin_popcount(used & (bit - 1));
    used |= bit;
  }
  return rank;
}
// Full breadth-first tables only through S9. Parent edges point toward identity.
void prepare() {
  iota(identity.begin(), identity.end(), 0);
  int id = 0;
  for (int i = 1; i < n; i++)
    for (int j = i + 1; j < n; j++)
      for (int k = j + 1; k <= n; k++)
        code[i][j][k] = id++;
  require(id == letters, "cut alphabet");
  factorial[0] = 1;
  for (int m = 1; m <= 9; m++) {
    factorial[m] = factorial[m - 1] * m;
    auto &data = table[m];
    data.resize(factorial[m]);
    vector<Word> bfs = {identity};
    data[0].distance = 0;
    for (size_t t = 0; t < bfs.size(); t++) {
      Word x = bfs[t];
      int d = data[indexOf(x, m)].distance;
      for (int i = 1; i <= m; i++)
        for (int j = i + 1; j <= m; j++)
          for (int k = j + 1; k <= m + 1; k++) {
            Word a = x;
            Cut cut = {i, j, k};
            applyCut(a, cut);
            auto &v = data[indexOf(a, m)];
            if (v.distance < 0) {
              v = {inverseCut(cut), d + 1};
              bfs.push_back(a);
            }
          }
    }
    require(bfs.size() == data.size(), "small table incomplete");
    cout << "S" << m << " table " << bfs.size() << " diameter "
         << data[indexOf(bfs.back(), m)].distance << endl;
  }
}
int boundaries(const Word &a, int *ends) {
  int count = 0;
  for (int i = 0; i < n; i++)
    if (nextpos(a[i]) != a[nextpos(i)])
      ends[count++] = i;
  return count;
}
// A run that crosses zero has fixed beginning and end fragments in the linear
// representation. Number all runs by their last label relative to the first
// end seen. An exchange of later runs cannot split this distinguished run.
bool finishSmall(Word a, int count, const int *ends, Path &path) {
  const int m = count - 1;
  unsigned endLabels = 0;
  for (int i = 0; i < count; i++)
    endLabels |= 1u << a[ends[i]];
  Word smaller = identity;
  int root = a[ends[0]];
  for (int i = 0; i < count; i++) {
    int label = a[ends[i]];
    smaller[i] = (__builtin_popcount(endLabels & ((1u << label) - 1)) -
                  __builtin_popcount(endLabels & ((1u << root) - 1)) + count) %
                 count;
  }
  int left = table[m][indexOf(smaller, m)].distance;
  if (path.size() + left > cap)
    return false;
  while (left--) {
    auto cut = table[m][indexOf(smaller, m)].back;
    applyCut(smaller, cut);
    int index = 0, which = 0;
    Cut lifted{};
    for (int t = 0; t < n && which < 3; t++) {
      if (endLabels & (1u << a[t])) {
        index++;
        if (index == cut[which])
          lifted[which++] = t + 1;
      }
    }
    require(which == 3, "lift failed");
    applyCut(a, lifted);
    path.push_back(lifted);
  }
  require(a == identity, "bad lift");
  return true;
}
Entry encode(const Path &path) {
  // Ten little-endian 10-bit digits, high nibble zero. 1023 is end padding.
  Entry out{};
  for (int m = 0; m < 10; m++) {
    unsigned digit = 1023;
    if (m < int(path.size())) {
      auto [i, j, k] = path[m];
      digit = code[i][j][k];
    }
    int offset = 10 * m;
    int slot = offset / 8;
    unsigned bits = digit << (offset % 8);
    out[slot] |= bits & 255;
    out[slot + 1] |= bits >> 8;
  }
  return out;
}
```

### File verify.cpp

```cpp
// Standalone literal-move checker. Reads only the independently enumerated
// sorted words and the packed certificate. No path search or diameter tables.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <cstdlib>

#ifndef SIZE
#define SIZE 19
#endif
constexpr int n = SIZE;
static_assert(n >= 11 && n <= 19 && n % 2 == 1);
constexpr int count = std::array<int, 5>{18, 245, 4102, 129650, 5451411}[(n - 11) / 2];
constexpr int letters = n * (n - 1) * (n - 2) / 6;
static int row;
void check(bool good, const char *why) {
  if (!good) {
    std::cerr << "Rejected at index " << row << " (" << why << ")\n";
    std::exit(1);
  }
}
int main(int argc, char **argv) {
  check(argc == 3, "usage: verify expected.bin complete.td18");
  std::ifstream input(argv[1], std::ios::binary), proof(argv[2], std::ios::binary);
  check(bool(input) && bool(proof), "cannot open file");
  struct Triple {
    int i, j, k;
  };
  std::vector<Triple> cuts;
  for (int i = 1; i <= n - 2; i++)
    for (int j = i + 1; j <= n - 1; j++)
      for (int k = j + 1; k <= n; k++)
        cuts.push_back({i, j, k});
  check(cuts.size() == letters, "cut alphabet");
  using Permutation = std::array<uint8_t, n>;
  Permutation last{};
  uint64_t swaps = 0;
  unsigned histogram[11] = {};
  for (row = 0; row < count; row++) {
    Permutation word;
    uint8_t bytes[13];
    check(bool(input.read((char *)word.data(), n)), "word truncated");
    check(bool(proof.read((char *)bytes, 13)), "proof truncated");
    check(word[0] == 0 && word > last, "order or root");
    last = word;
    unsigned present = 0;
    for (int label : word) {
      check(label < n, "label");
      present |= 1u << label;
    }
    check(present == (1u << n) - 1, "repeated label");
    check(bytes[12] < 16, "record high bits");
    int steps = 0;
    bool end = false;
    for (int m = 0; m < 10; ++m) {
      int digit = 0;
      for (int r = 9; r >= 0; --r) {
        int bit = 10 * m + r;
        digit = 2 * digit + ((bytes[bit / 8] >> (bit % 8)) & 1);
      }
      if (digit == 1023) {
        end = true;
        continue;
      }
      check(!end && digit < letters, "move code or padding");
      Triple t = cuts[digit];
      // Concatenate four slices, exchanging the two middle blocks.
      Permutation sorted;
      int out = 0;
      for (int i = 0; i < t.i; i++)
        sorted[out++] = word[i];
      for (int i = t.j; i < t.k; i++)
        sorted[out++] = word[i];
      for (int i = t.i; i < t.j; i++)
        sorted[out++] = word[i];
      for (int i = t.k; i < n; i++)
        sorted[out++] = word[i];
      word = sorted;
      steps++;
    }
    for (int i = 0; i < n; i++)
      check(word[i] == i, "not the identity");
    check(steps <= (n + 1) / 2, "too many swaps");
    histogram[steps]++;
    swaps += steps;
  }
  check(input.peek() == EOF && input.eof() && !input.bad(), "unused words or read error");
  check(proof.peek() == EOF && proof.eof() && !proof.bad(),
        "unused proof data or read error");
  std::cout << "Verified " << row << " complete solutions using " << swaps
            << " literal block exchanges\n";
  for (int i = 0; i <= 10; i++)
    if (histogram[i])
      std::cout << i << " moves: " << histogram[i] << "\n";
}
```

### File independent.sh

```bash
#!/usr/bin/env bash
# Standalone S18 proof for the residual classes. No PR files or network required.
set -euo pipefail
export LC_ALL=C
source_dir=$(cd "$(dirname "$0")" && pwd)
if [[ $# != 1 ]]; then echo "usage: bash independent.sh NEW-DIRECTORY" >&2; exit 2; fi
mkdir "$1"
cd "$1"
python3 -I "$source_dir/base.py" | tee base.log
python3 -I "$source_dir/lower.py" | tee lower.log
for size in 6 7 8 9 10 11; do
  g++ -std=c++17 -O2 -DSIZE="$size" "$source_dir/smallcheck.cpp" -o smallcheck
  ./smallcheck
done | tee smallcheck.log
# Either make all five certificate files, or verify a previously saved set.
for size in 11 13 15 17 19; do
  group="S$((size-1))"
  echo "Checking $group"
  mkdir "$group"
  (
    cd "$group"
    build() { g++ -std=c++17 -O3 -march=native -Wall -Wextra -DSIZE="$size" "$source_dir/$1.cpp" -o "$1"; }
    build coverage
    build verify
    ./coverage | tee coverage.log
    if [[ -n "${CERT_DIR:-}" ]]; then
      cp "$CERT_DIR/$group.td" direct.td
    else
      build solve
      ./solve expected.bin direct.td | tee direct.log
    fi
    ./verify expected.bin direct.td | tee direct-check.log
  )
done
sha256sum --check <<'HASHES'
c600cd1ca6d4898ae73d4907ffc3b34031fd3f034efe0b010a8e0e95b4a4915e  S10/expected.bin
e57e851afac0b22fb7218084fc7242668bb4bf407450c5d4bec584bf4d134c95  S10/direct.td
ed85fe59757d00952613a9bc99d67b5d32edb7f47e611634f4060f74c5c524ed  S12/expected.bin
086bb6245063b4b5f7a1b1cec496df493b4f219cfc2a781ac9f3d076a38f47df  S12/direct.td
c7b512aa1ebcc795438bc851b7937d154ca7ed8729b6fd9ac3a885a8cca72ff2  S14/expected.bin
787190ce2e8b79997fde21b8a7e2a2c79575a1f271e84ca47f3a4d1ffa3aa323  S14/direct.td
dc6005754ec7b7439a1861928ac5cab395d2b22441d43dc7c41e166965d4e0a2  S16/expected.bin
308ddb0cf200490fdc54f5a522ed98ab62b19f1666fe17cce4337cbdb21b9d2c  S16/direct.td
5b5f80506f77f4c27c4ddf6ab4c7242f7e3b174b209d5e80d8fa6119cb1277c7  S18/expected.bin
62899708cbf92cac74c91cb14467332cdcf3e5c5b1ec646e879d6a65a453fa40  S18/direct.td
HASHES
```

### File record_paths.py

```python
"""Instrument just the replay boundary. Keep the candidate's tests enabled."""

import contextlib
import hashlib
import pathlib
import runpy
import sys
import itertools

source = pathlib.Path("/work/run.py")
if (
    hashlib.sha256(source.read_bytes()).hexdigest()
    != "536242e3aa6b078a2bdeb9e8d2892a808dd9520e93800d7564c94381b2145fcc"
):
    raise ValueError("wrong source")
raw = sys.stdout.buffer
with contextlib.redirect_stdout(sys.stderr):
    ns = runpy.run_path(str(source))
    old_replay = ns["replay"]
    env = ns["prove"].__globals__
    old_lower = ns["lower"]

    def capture(p, moves):
        out = old_replay(p, moves)
        if len(p) != 19 or not (1 <= len(moves) <= 9):
            raise ValueError("record")
        raw.write(p)
        raw.write(bytes((len(moves),)))
        raw.write(bytes(itertools.chain.from_iterable(moves)))
        return out

    def start_capture():
        old_lower()
        env["replay"] = capture

    env["lower"] = start_capture
    ns["prove"]()
```

### File check_paths.cpp

```cpp
#include <array>
#include <algorithm>
#include <iostream>
#include <cassert>
#include <cstring>
#include <cstdlib>
#include <vector>
#include <cstdint>
#include <numeric>
using namespace std;
constexpr int n = 19;
using Word = array<uint8_t, n>;
constexpr int nextpos(int x) { return (x + 1) % n; }
constexpr int dist(int x, int y) { return (x - y + n) % n; }
#include "compare.hpp"
constexpr int diam[] = {0, 0, 1, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 8, 8, 9, 9, 10};
void ensure(bool ok) {
  if (!ok)
    abort();
}
int main(int argc, char **argv) {
  ensure(argc == 3);
  ifstream f(argv[1], ios::binary);
  ensure(f.good());
  Word a;
  vector<Word> words;
  unsigned long long histogram[11] = {}, terms[19] = {}, steps = 0, unexpected = 0;
  while (f.peek() != EOF) {
    ensure(bool(f.read((char *)a.data(), n)));
    int m = f.get();
    ensure(1 <= m && m <= 9 && a[0] == 0);
    ++histogram[m];
    unsigned mask = 0;
    for (int i : a) {
      ensure(i < n);
      mask |= 1U << i;
    }
    ensure(mask == (1U << n) - 1);
    Word b = invert(a);
    if (!retained(cover(a)) || !retained(cover(b)))
      ++unexpected;
    words.push_back(canonical(a, b));
    for (int i = 0; i < m; i++) {
      int j = f.get(), k = f.get(), l = f.get();
      ensure(1 <= j && j < k && k < l && l <= n);
      Word old = a;
      for (int r = j; r < l; r++)
        a[r] = old[j + (r - j + k - j) % (l - j)];
      ++steps;
    }
    int blocks = 0;
    for (int i = 0; i < n; ++i)
      blocks += (a[nextpos(i)] != nextpos(a[i]));
    int reduced = max(0, blocks - 1);
    ensure(reduced < 18 && m + diam[reduced] <= 10);
    ++terms[reduced];
  }
  cout << "records " << words.size() << ", rotations " << steps << ", extras " << unexpected
       << endl;
  cout << "prefix counts";
  for (auto h : histogram)
    cout << " " << h;
  cout << endl;
  cout << "residual counts";
  for (auto h : terms)
    cout << " " << h;
  cout << endl;
  save(words, argv[2]);
}
```

### File finish.cpp

```cpp
// Extend PR 410's short prefixes to literal solutions of canonical S18 words.
// The independent verifier of the resulting archive is verify.cpp.
#include "solver.hpp"

bool complete(Word a, Path &path) {
  if (a == identity)
    return true;
  if (path.size() >= 10)
    return false;
  int ends[n];
  int count = boundaries(a, ends);
  require(count >= 3, "unexpected number of runs");
  if (count <= 10)
    return finishSmall(a, count, ends, path);
  // For S10 and S12 seek a step giving two bonds first, then one or a setup move.
  // This is a witness search. An unsolved word is a fatal error.
  for (int minimum = 2; minimum >= (path.size() <= 4 ? 0 : 1); --minimum) {
    for (int i = 0; i < count; i++)
      for (int j = i + 1; j < count; j++)
        for (int k = j + 1; k < count; k++) {
          int x = ends[i], y = ends[j], z = ends[k];
          int gain = (nextpos(a[x]) == a[nextpos(y)]) + (nextpos(a[y]) == a[nextpos(z)]) +
                     (nextpos(a[z]) == a[nextpos(x)]);
          if (gain < minimum || (minimum < 2 && gain > minimum))
            continue;
          Cut cut = {x + 1, y + 1, z + 1};
          Word b = a;
          applyCut(b, cut);
          path.push_back(cut);
          if (complete(b, path))
            return true;
          path.pop_back();
        }
  }
  return false;
}

// Convert the completed path into a path from the exact lexicographic
// representative. Inversion reverses and inverts the factors. For a changing
// anchor track its position under each cut. Reflection reverses edges.
Path transport(const Word &a, const Word &b, const Word &target, Path path) {
  for (const Word *w : {&a, &b}) {
    for (int root = 0; root < n; root++)
      for (int s : {1, -1}) {
        int t = 1;
        while (t < n &&
               (n + s * ((*w)[(root + n + s * t) % n] - (*w)[root])) % n == target[t])
          t++;
        if (t < n)
          continue;
        if (w == &b) {
          reverse(path.begin(), path.end());
          for (Cut &c : path)
            c = inverseCut(c);
        }
        int anchor = root;
        Word test = target;
        for (Cut &c : path) {
          auto [i, j, k] = c;
          for (int &h : c)
            h = 1 + (s == 1 ? dist(h - 1, anchor) : dist(anchor, h));
          sort(c.begin(), c.end());
          applyCut(test, c);
          if (i <= anchor && anchor < j)
            anchor += k - j;
          else if (j <= anchor && anchor < k)
            anchor -= j - i;
        }
        require(test == identity, "bad transported solution");
        return path;
      }
  }
  require(false, "no symmetry");
  return {};
}
int main(int argc, char **argv) {
  require(argc == 4, "usage: finish expected.bin paths.bin complete.td18");
  static_assert(sizeof(Word) == 19 && sizeof(Entry) == 13);
  prepare();
  vector<Word> words(classes);
  ifstream f(argv[1], ios::binary);
  require(bool(f.read((char *)words.data(), words.size() * sizeof(Word))) && f.peek() == EOF,
          "wrong class file");
  require(is_sorted(words.begin(), words.end()) &&
              adjacent_find(words.begin(), words.end()) == words.end(),
          "class ordering");
  vector<Entry> result(classes);
  vector<bool> seen(classes, false);
  ifstream stream(argv[2], ios::binary);
  require(stream.good(), "cannot read the prefixes");
  uint64_t records = 0, solved = 0, steps = 0, hist[11] = {};
  Word a;
  Path path;
  path.reserve(10);
  while (stream.peek() != EOF) {
    require(bool(stream.read((char *)a.data(), n)), "truncated word");
    unsigned labels = 0;
    for (int v : a) {
      require(v < n, "label");
      labels |= 1u << v;
    }
    require(a[0] == 0 && labels == (1u << n) - 1, "not a permutation");
    int m = stream.get();
    require(1 <= m && m <= 9, "bad prefix length");
    path.clear();
    Word post = a;
    for (int r = 0; r < m; r++) {
      Cut cut = {stream.get(), stream.get(), stream.get()};
      applyCut(post, cut);
      path.push_back(cut);
    }
    records++;
    Word b = invert(a), key = canonical(a, b);
    auto pos = lower_bound(words.begin(), words.end(), key);
    require(pos != words.end() && *pos == key, "missing class");
    size_t index = pos - words.begin();
    if (seen[index])
      continue;
    if (!complete(post, path)) {
      for (int c : post)
        cerr << c << " ";
      cerr << " after " << m << " swaps" << endl;
      require(false, "no sorting completion");
    }
    require(path.size() <= 10, "long solution");
    result[index] = encode(transport(a, b, key, path));
    seen[index] = true;
    hist[path.size()]++;
    steps += path.size();
    solved++;
    if (solved % 500000 == 0)
      cout << "completed " << solved << " classes" << endl;
  }
  require(stream.eof() && records == 5890575 && solved == classes, "coverage failed");
  ofstream out(argv[3], ios::binary);
  out.write((char *)result.data(), result.size() * sizeof(Entry));
  out.close();
  require(bool(out), "write failed");
  cout << records << " records, " << solved << " classes, " << steps << " swaps" << endl;
  for (int i = 1; i <= 10; i++)
    if (hist[i])
      cout << i << " moves: " << hist[i] << endl;
}
```

### File replay.sh

```bash
#!/usr/bin/env bash
# Full local verification. Use a fresh output directory for each run.
set -euo pipefail
export LC_ALL=C
source_dir=$(cd "$(dirname "$0")" && pwd)
if [[ $# != 2 ]]; then
  echo 'usage: bash replay.sh NEW-DIRECTORY PATH-TO-complete.td18' >&2
  echo '   or: bash replay.sh NEW-DIRECTORY PATH-TO-PR410-run.py' >&2
  exit 2
fi
input=$(realpath "$2")
test -f "$input"
mkdir "$1"
cd "$1"
checkfile() { printf '%s  %s\n' "$1" "$2" | sha256sum --check; }
wordhash=5b5f80506f77f4c27c4ddf6ab4c7242f7e3b174b209d5e80d8fa6119cb1277c7
proofhash=89e2a9d6822f6d1aad214ece53850ee2c9fafd57ed844d9a60111f2fd9de34e2
build() { g++ -std=c++17 -O3 -march=native -Wall -Wextra "$source_dir/$1.cpp" -o "$1"; }
python3 -I "$source_dir/lower.py" | tee lower.log
for size in 6 7 8 9 10 11; do
  g++ -std=c++17 -O2 -DSIZE="$size" "$source_dir/smallcheck.cpp" -o smallcheck
  ./smallcheck
done | tee smallcheck.log
build coverage
./coverage | tee coverage.log
checkfile "$wordhash" expected.bin
build verify
if [[ $input == *.py ]]; then
  checkfile 536242e3aa6b078a2bdeb9e8d2892a808dd9520e93800d7564c94381b2145fcc "$input"
  : "${BIOLOGY_IMAGE:?Set BIOLOGY_IMAGE to the local project Docker image}"
  # A separate, instrumented research pass. Re-run the original PR separately
  # in the project's sandbox to assess its 600-second contract.
  docker run --rm --network none --cpus=1 --memory=2g --memory-swap=2g \
    --pids-limit=128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL \
    --security-opt no-new-privileges -v "$input:/work/run.py:ro" \
    -v "$source_dir/record_paths.py:/work/record.py:ro" \
    -w /work "$BIOLOGY_IMAGE" timeout -k 5 1800 python -I record.py \
    >paths.bin 2>instrument.log
  checkfile dcd62ae7d106297dea128806f09bef8373c729f2c34e7585a019e0500d07ee36 paths.bin
  build check_paths
  ./check_paths paths.bin actual.bin | tee checked.log
  cmp expected.bin actual.bin
  build finish
  ./finish expected.bin paths.bin complete.td18 | tee finish.log
  input=complete.td18
fi
checkfile "$proofhash" "$input"
./verify expected.bin "$input" | tee verify.log
```
