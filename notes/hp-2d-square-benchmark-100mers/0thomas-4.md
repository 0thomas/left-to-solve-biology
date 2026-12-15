# S100a at 49 contacts in an 11 by 11 box

**Research computation, external review pending.** I find no square-lattice fold of S100a with 49 or more nonbonded HH contacts whose H sites have bounding box 11 × 11. This is one part of [the benchmark question](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers). The conclusion concerns the H box, which can be smaller than the box for the whole chain.

A separate [proposed computational proof by bigdog69-lab](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775#issuecomment-7731185533) also covers this case. I found that report after implementing and running my first square search. The calculation here adapts the equality argument and row profiles in the same author's [S100b work in #921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921). The S100a word has different quotas, and a diagonal or straight exceptional step need not isolate an H. The walk for the control and the earlier bounds are due to mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564). This implementation and write-up used OpenAI Codex (GPT-6).

## Reduction

Let H be the 55 H sites. A Q is one of the nine P sites flanked by H in chain order. Write K for H together with Q and p for the number of exposed edges divided by two. Half-perimeter equals twice the number of sites less the number of internal grid edges. It also equals the number of runs summed over all horizontal and vertical lines. The 39 HH chain bonds give p(H) = 71 − C, so a score C ≥ 49 requires p(H) ≤ 22.

The [disconnected-case computation](https://github.com/0thomas/left-to-solve-biology/blob/4f968159b8ba77c233a7c31f565df49ea42d3e8b/notes/hp-2d-square-benchmark-100mers/0thomas-2.md) leaves only connected K. Each Q lies inside the H box, since outside it at most one H neighbor is possible. Adding Q cannot increase half-perimeter. An 11 by 11 box for connected K requires at least one run in each of 22 lines, so p(K) = p(H) = 22. All K rows and columns are intervals. Consecutive K rows overlap and so do consecutive K columns. Every Q has exactly two H neighbors and no Q neighbor. Otherwise the inequality between the two half-perimeters would be strict. Both H neighbors are its bonded flanks. Thus no H is adjacent to two Q, as the word never has a QHQ triple.

Call a non-H site touching at least two H an X. Each X touches exactly two H. An X outside K cannot have opposite H neighbors by the interval property, and inside K it must be Q. Let S count Q with opposite H neighbors, and D count 2 by 2 windows containing only two diagonal H. Every D window has exactly one Q. Without a Q, the two K intervals could not overlap, and two Q would share their H flanks. Both non-H corners of such a window are X, unique to that window because their two H neighbors determine it.

Write X also for its population, c₁ and c₃ for the counts of windows with one and three H, and f for windows with four H. It follows that

    X ≥ 9 + D
    c₃ = X − S − 2D.

The 64 K sites form 53 vertical edges, one fewer in each of the 11 columns. Each overlap of consecutive K rows contributes its size less one to the full K windows. There are 43 such windows. A full K window contains at most one Q. A Q with perpendicular neighbors occurs in exactly one such window unless it belongs to a D window. A straight Q cannot occur in one. Hence f = 43 − (9 − S − D) = 34 + S + D.

In each 2 by 2 window sum the H population less twice the internal HH edges plus four if all four corners are H. A single-H window contributes one, a diagonal pair contributes two, a three-H window contributes minus one and all other windows contribute zero. Each H occurs four times, and each HH edge twice. There are 88 HH edges, so

    c₁ + 2D − c₃ = 4(55 − 88 + f) = 4(1 + S + D).

Let I count H with four H neighbors. At most 27 H have no P bond, so I ≤ 27. Let T count H with exactly two opposite H neighbors, and J count H with none. The 44 exposed sides exceed the count of boundary H by E = 44 − (55 − I) ≤ 16. At a boundary H with d exposed sides, the number of pairs of consecutive exposed sides is d − 1, except for one less at each T and one more at each J. Counting these pairs by windows gives

    E = c₁ + 2D + T − J = 4 + X + 3S + 2D + T − J.

Each isolated H needs a Q neighbor by connectivity. This Q is straight or in a D window, since a full K window at Q gives each flank an H neighbor. Two isolated H on the same Q would form a whole component of three sites. Thus J ≤ S + D. Combining the inequalities gives 16 ≥ E ≥ 13 + 2(S + D), hence **S + D ≤ 1**.

## Three row cases

A Q in the strict interior of a K interval must be straight along that interval. A straight Q is alone in its perpendicular line. In all cases choose an orientation in which every nonempty H row is one interval. For the third case put the straight Q vertically between its two H flanks.

* Mode 0 has S = D = 0. Consecutive H intervals overlap. If their H portions failed to overlap, a K overlap could only come from a Q at an end of an interval, giving a diagonal H pair in a D window.
* Mode 1 has D = 1. Exactly one pair of consecutive H intervals is disjoint but touches diagonally. They contribute both X corners there. No isolation of an H is assumed.
* Mode 2 has S = 1. Its unique H-free row contains the straight Q. The intervals just before and after this row overlap in precisely one column, because any other overlap would force another K site into the intervening row. Count one X at the straight Q. Other consecutive H intervals overlap normally.

Reading the nonempty rows, every H column occurs on a consecutive interval of this list. The only possible gap in an H column is the single skipped row of mode 2. Together with the overlap or diagonal rule this means the left endpoint cannot move right before column 0 has been reached, or move left afterwards. A column left behind would have to be reintroduced. The right endpoint satisfies the reflected rule. Every ordinary change in left or right endpoint contributes one X at the missing corner of a three-H window. Along with the special transitions these account for every X. An H is interior precisely if both horizontal neighbors and the row above and below supply H. The profile keeps those still needing only the row below.

The table in `dp` minimizes additional interiors for each demand of zero through nine X, ignoring colors. Its state consists of the profile, unfilled population, remaining rows, and outstanding special transition. At zero rows all requirements must be met, including reaching both extreme columns. An impossible cost of 63 exceeds 27. The color-aware search keeps counts of X and I and a signed difference in numbers of H. Since an interval changes that difference by at most one, either final difference +1 or −1 must still be possible. The color containing 28 H needs four Q and allows at most 13 interiors. The color containing 27 H needs five Q and allows at most 14 interiors. Taking the smaller outstanding total X demand over possible choices of colors can only weaken the table bound.

For symmetry choose the top row as the smallest binary mask attainable by reflections and, in modes 0 and 1, by transposition. Its endpoints l and r satisfy l + r ≤ 10. Compare it with both directions of the bottom row and, where applicable, the two extreme columns. In those modes both extreme columns must appear by row 10 − r, else reversing a late column would give a smaller top mask. The prefix check uses a slightly looser cutoff. Ties are retained.

## Placing the chain

All masks used as domains are supersets of the possible sites of the corresponding chain positions. Every exclusion needs to preserve a true placement. The checker can allow additional assignments. Its success condition is zero survivors even with those permissions.

The geometry gives an upper bound on the number of unused X on each color by subtracting the Q quota. For each H adjacent to k two-neighbor X, at least k − 1 of them must be unused if k ≥ 2. The code charges one at k ≥ 2 and another at k ≥ 3, possibly undercounting. Each omission can relieve at most two charges. If one fewer omission would be insufficient, each X touching no conflict must be used. All X are compulsory on a color with zero omissions. A compulsory X with two neighbors requires both H flanks.

Call an H with three H neighbors rigid. If k rigid H share one vacant site, at least max(0,k−2) must have no bonded P. These classes are disjoint. Subtract these costs and the interiors from the plain H quota. Where no further plain H fits, a vacancy touching at least two rigid H must be Q using two such flanks. A vacancy touching even one rigid H cannot be the ordinary P partner of a different H in that case. Every ordinary P has an ordinary P neighbor. Each of H7, H86 and H97 requires both an ordinary P and Q, so cannot be rigid.

The remaining local tests in `narrow` use the neighboring positions of the word. Indices are one-based. H17 and H89 are odd plain centers between an H with an ordinary P bond and an H with a Q bond. H33–H36 and H83–H86 each bridge two ordinary P. The five H runs of lengths at least five have ten distinct plain sites immediately inside their endpoints. Fourteen internal sites in these runs must have two plain neighbors. The long-run endpoints comprise seven with a Q bond and H65, H77, H83 with an ordinary P bond. Q55 and Q58 each join a long endpoint to one of the adjacent pair H56 and H57. The mask `q55` can represent both, with parity imposed on use. A site between domains A and B must touch both and have two distinct neighbors in their union. Counting sites in unions must leave at least as many sites as the number of distinct positions requiring them.

`distinct::solve` propagates adjacency both ways, forces unique owners of required sites, removes fixed sites from other domains and tests the ten color and role quotas computed from the word. If necessary it branches over every site in a smallest nonsingleton domain. It requires all 64 marks to be distinct. It permits ordinary P to repeat, ignores the six-site prefix after checking ordinary access at H7, and excludes all marks from ordinary routes at a complete assignment.

The vector represents 32 rows of 16 bits, cyclic vertically. Outside the H rectangle one free layer suffices for the ordinary-route relaxation. Clamp each coordinate of an excursion to that enlarged rectangle. Remove steps collapsed to a single site. Their number is even by parity between the marked ends. If any were removed, insert back-and-forth steps along a free exterior edge to restore the length. The same argument preserves the need for an ordinary neighbor. Extra cyclic connections can only enlarge domains. The H box and its immediately adjoining layer fit without identification. Only integer and Boolean operations affect the result. Times are diagnostic.

## Reproduction and counts

Copy the fenced source to `sqcert.cpp`. Compile with `g++ -O3 -std=c++20 -march=native sqcert.cpp -o sqcert` and run `./sqcert` on a compatible Linux machine with AVX-512F, BW and VPOPCNTDQ. Keep assertions enabled. A numerical argument 0, 1 or 2 selects one case. This is a native research replay outside the site's Python evidence runner. It begins by checking that the search retains the known 48-contact control.

| Mode | Layouts after symmetry and quotas | Sent to marked search | Search nodes | Surviving assignments |
| --- | ---: | ---: | ---: | ---: |
| 0 | 705,491,169 | 40,891,930 | 69,683,179 | 0 |
| 1 | 12,407,129 | 6,246 | 6,562 | 0 |
| 2 | 120,410,783 | 19,394 | 19,450 | 0 |

I also ran the same row traversal with a different final search that chooses Q sites and H partners, assigns the plain H class, then solves the remaining chain. Both implementations enumerate 838,309,081 layouts after the initial tests and find no valid placements. They share the row construction and some early filters. The supplied replay contains the direct marked search only. This exclusion leaves boxes of shorter side at most ten for a separate calculation.

```cpp
// S100a 11 by 11 H box. Build with g++ -O3 -march=native -std=c++20.
// Needs AVX512F, AVX512BW and AVX512VPOPCNTDQ. Keep assertions enabled.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <bits/stdc++.h>
using namespace std;
using R = uint16_t;
int pc(int x) { return __builtin_popcount(x); }
#include <array>
#include <immintrin.h>
namespace distinct {
extern int gap[64], index1[64];
}
namespace vf {
using V = __m512i;
constexpr std::array<short, 32> offsets(int j) {
  std::array<short, 32> s{};
  for (int i = 0; i < 32; i++)
    s[i] = (i + j) & 31;
  return s;
}
alignas(64) static constexpr auto neg = offsets(-1);
alignas(64) static constexpr auto pos = offsets(1);
static inline V north(V a) { return _mm512_permutexvar_epi16(_mm512_load_si512(neg.data()), a); }
static inline V south(V a) { return _mm512_permutexvar_epi16(_mm512_load_si512(pos.data()), a); }
static inline V east(V a) { return _mm512_slli_epi16(a, 1); }
static inline V west(V a) { return _mm512_srli_epi16(a, 1); }
static inline V adj(V a) { return east(a) | west(a) | north(a) | south(a); }
static inline V two(V a) {
  V e = east(a), w = west(a), n = north(a), s = south(a);
  return (e & w) | (n & s) | ((e | w) & (n | s));
}
static inline V meet(V a, V b) { return adj(a) & adj(b) & two(a | b); }
static inline bool any(V a) { return _mm512_test_epi64_mask(a, a); }
static inline int cnt(V a) { return _mm512_reduce_add_epi64(_mm512_popcnt_epi64(a)); }
static inline V triple(V a) {
  V e = east(a), w = west(a), n = north(a), s = south(a);
  return (e & w & (n | s)) | (n & s & (e | w));
}
static inline V all4(V a) { return east(a) & west(a) & north(a) & south(a); }
static inline V mask(bool a) { return _mm512_set1_epi32(-int(a)); }

static V saved[64], required;

static inline V chess(bool phase) { return _mm512_set1_epi32(phase ? 0x5555aaaa : 0xaaaa5555); }
static inline V prop(V a, V f, int gap) {
  for (int i = 0; i < gap; i++)
    a = f & adj(a);
  return adj(a);
}
static inline bool narrow(V h, V odd, int xo, int xe, int so, int se) {
  V x = two(h) & ~h;
  V y = triple(h), inside = all4(h) & h;
  V boundary = h & ~inside;
  V fixed = (odd & mask(!xo)) | (~odd & mask(!xe));
  V rigid = y & boundary;
  V x2 = x & ~y;
  V conflict = two(x2) & h;
  V ct = triple(x2) & h;
  int co = cnt(conflict & ~odd) + cnt(ct & ~odd);
  int ce = cnt(conflict & odd) + cnt(ct & odd);
  if (co > 2 * xo || ce > 2 * xe)
    return false;
  V tri = triple(rigid) & ~h;
  V quad = all4(rigid) & ~h;
  int ro = so - cnt(tri & ~odd) - cnt(quad & ~odd);
  int re = se - cnt(tri & odd) - cnt(quad & odd);
  if (ro < 0 || re < 0)
    return false;
  V sat = (odd & mask(!re)) | (~odd & mask(!ro));
  V doub = two(rigid) & ~h & sat;
  V tight = (odd & mask(co + 2 > 2 * xo)) | (~odd & mask(ce + 2 > 2 * xe));
  V q = (x & (fixed | (~adj(conflict) & tight))) | doub;
  V occupied = q & ~y;
  if (any(h & two(occupied)))
    return false;
  V force = h & adj(occupied);
  V plain =
      (inside | (h & ~((odd & mask(!ro)) | (~odd & mask(!re)))) | (rigid & adj(tri))) & ~force;
  V free = ~(h | q);
  V step = free & adj(free);
  V safe = step & ~(sat & adj(rigid));
  V f = adj(safe);
  V hp = boundary & ~force & adj(step) & (y | f) & adj(h);
  V hq = boundary & ((y & adj(x)) | adj(x & ~doub));
  V single = hq & ~y & f;
  hq &= adj(h);
  if (any(h & ~(plain | hp | hq | single)))
    return false;
  V mid = plain & odd & meet(hp, hq);
  if (cnt(mid) < 2 || cnt(single & odd) < 2 || !any(single & ~odd))
    return false;
  V deep = plain & two(plain);
  V npl = plain & adj(deep);
  V lng = adj(npl);
  V ph = hp & odd & lng, lh = hq & lng;
  V h86 = single & prop(ph, step, 2);
  V h88 = hq & adj(mid);
  V q87 = x & odd & ~doub & meet(h86, h88);
  if (!any(q87))
    return false;
  V h36 = hp & ~odd & prop(hp & adj(hp), step, 2);
  V q38 = x & ~odd & meet(hq & adj(h36), lh);
  if (!any(q38))
    return false;
  V h37 = hq & adj(q38);
  h36 &= adj(h37);
  V h33 = hp & adj(hp) & prop(h36, step, 2) & odd;
  V h32 = hp & adj(h33);
  if (!any(h33) || cnt(h32 | h36) < 2 || cnt(deep) < 14 || cnt(ph) < 3)
    return false;
  h86 &= adj(q87);
  V h83 = ph & prop(h86, step, 2);
  h88 &= adj(q87);
  V h89 = mid & meet(h88, hp);
  V q19 = x & odd & meet(hq & adj(mid), lh);
  V h18 = hq & adj(q19) & adj(mid);
  V h17 = mid & meet(h18, hp);
  if (!any(h83) || !any(h17) || !any(h89) || cnt(h17 | h89) < 2 || cnt(h18 | h88) < 2)
    return false;
  V q8 = x & ~odd & ~doub & meet(single, hq & adj(hp));
  V h7 = single & adj(q8);
  V h9 = hq & adj(q8);
  V h10 = hp & adj(h9);
  V h16 = hp & adj(h17);
  V h90 = hp & adj(h89);
  if (cnt(h10 | h16 | h32 | h36 | h90) < 5 || !(any(h10) && any(h16) && any(h90)))
    return false;
  V q25 = x & odd & meet(lh, hq & adj(hp));
  V h26 = hq & adj(q25);
  V h27 = hp & adj(h26);
  if (!any(h27) || cnt(h33 | h27 | ph) < 5)
    return false;
  V q44 = x & ~odd & two(lh);
  V q55 = x & meet(lh, hq & adj(hq));
  V duel = hq & adj(q55);
  q55 &= meet(lh, duel & adj(duel));
  V q98 = x & ~odd & ~doub & meet(single, hq & adj(plain));
  if (!any(q44) || !any(q98) || !any(q55 & odd) || !any(q55 & ~odd))
    return false;
  if (cnt(q87 | q19 | q25 | (q55 & odd)) < 4 || cnt(q8 | q38 | q44 | q98 | (q55 & ~odd)) < 5)
    return false;
  if (any(q & ~(q8 | q19 | q25 | q38 | q44 | q55 | q87 | q98)))
    return false;
  V h97 = single & adj(q98), h99 = hq & adj(q98), h100 = plain & adj(h99);
  V nr = npl & meet(lh | ph, deep);
  if (cnt(nr) < 10)
    return false;
  lh &= adj(nr);
  ph &= adj(nr);
  h83 &= ph;
  if (any(h & ~(h7 | h86 | h97 | h9 | h18 | h26 | h37 | h88 | h99 | lh | duel | h10 | h16 | h27 |
                h32 | h33 | h36 | ph | h90 | deep | nr | h17 | h89 | h100)))
    return false;
  // Sequence order from H7, with ordinary P omitted.
  V values[] = {h7,   q8,  h9,  h10,  h16,  h17,  h18,  q19,  lh,   nr,  deep, nr,   lh,
                q25,  h26, h27, h32,  h33,  h36,  h37,  q38,  lh,   nr,  deep, nr,   lh,
                q44,  lh,  nr,  deep, deep, deep, deep, deep, deep, nr,  lh,   q55,  duel,
                duel, q55, lh,  nr,   deep, deep, deep, nr,   ph,   ph,  nr,   deep, deep,
                deep, nr,  h83, h86,  q87,  h88,  h89,  h90,  h97,  q98, h99,  h100};
  static_assert(sizeof(values) / sizeof(V) == 64);
  static constexpr int spaces[] = {0,  0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                   4,  0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                   0,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                   11, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 6, 0, 0, 0};
  static_assert(sizeof(spaces) / 4 == 64);
  for (int i = 0; i < 64; i++) {
    assert(spaces[i] == distinct::gap[i]);
    values[i] &= distinct::index1[i] % 2 ? odd : ~odd;
  }
  for (int i = 1; i < 64; i++) {
    V a = prop(values[i - 1], step, spaces[i]);
    if (i < 63 && !spaces[i] && !spaces[i + 1])
      a &= two(values[i - 1] | values[i + 1]);
    values[i] &= a;
    if (!any(values[i]))
      return false;
  }
  V cover = values[63];
  for (int i = 62; i >= 0; i--) {
    V a = prop(values[i + 1], step, spaces[i + 1]);
    if (i > 0 && !spaces[i] && !spaces[i + 1])
      a &= two(values[i - 1] | values[i + 1]);
    values[i] &= a;
    if (!any(values[i]))
      return false;
    cover |= values[i];
  }
  if (any((h | q) & ~cover))
    return false;
  required = q;
  memcpy(saved, values, sizeof saved);
  return true;
}
} // namespace vf
// Domains of the 64 H or Q positions. Consecutive entries are separated
// by gap[i] ordinary P, computed from the actual word.
namespace distinct {
using namespace vf;
const string word = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHH"
                    "HHHHHPPHPHHHPPPPPPHPHH";
int gap[64], role[64], need[10], index1[64];
long long branches = 0;
void setup() {
  string t = word;
  assert(t.size() == 100);
  for (int j = 1; j < 99; j++)
    if (word.substr(j - 1, 3) == "HPH")
      t[j] = 'Q';
  int k = 0, previous = -1;
  for (int j = 0; j < 100; j++)
    if (t[j] != 'P') {
      assert(k < 64);
      index1[k] = j + 1;
      gap[k] = k ? j - previous - 1 : 0;
      previous = j;
      int a = 4;
      if (t[j] == 'H')
        a = 2 * (t[j - 1] == 'Q' || t[j + 1] == 'Q') + (t[j - 1] == 'P' || t[j + 1] == 'P');
      role[k] = a + 5 * (j % 2);
      ++need[role[k]];
      ++k;
    }
  assert(k == 64);
}
struct Domains {
  V d[64];
};
V first(V a) {
  alignas(64) uint64_t word[8];
  _mm512_store_si512(word, a);
  int j = __builtin_ctz(_mm512_test_epi64_mask(a, a));
  return _mm512_maskz_set1_epi64(1u << j, word[j] & -word[j]);
}
bool solve(Domains &w, V must) {
  ++branches;
  V *d = w.d;
  int pick = -1;
  for (;;) {
    V unit = {}, seen = {}, twice = {}, pool[10] = {};
    uint64_t fixed = 0;
    int least = 513;
    pick = -1;
    // Keep distinct assignments, and ensure the required sites and
    // the ten color-and-role counts can still be covered.
    for (int i = 0; i < 64; i++) {
      int n = cnt(d[i]);
      if (!n)
        return false;
      if (n == 1) {
        if (vf::any(unit & d[i]))
          return false;
        unit |= d[i];
        fixed |= 1ull << i;
      } else if (n < least) {
        least = n;
        pick = i;
      }
      twice |= seen & d[i];
      seen |= d[i];
      pool[role[i]] |= d[i];
    }
    if (vf::any(must & ~seen))
      return false;
    for (int i = 0; i < 10; i++)
      if (cnt(pool[i]) < need[i])
        return false;
    V only = must & ~twice;
    V space = ~(must | unit);
    space &= adj(space);
    bool changed = false;
    for (int i = 0; i < 64; i++)
      if (!((fixed >> i) & 1)) {
        V u = d[i] & ~unit;
        if (vf::any(only & u)) {
          u &= only;
          if (cnt(u) > 1)
            return false;
        }
        changed |= vf::any(u ^ d[i]);
        d[i] = u;
      }
    // Propagate lengths in both directions. For three consecutive
    // marks the middle one must have two distinct possible neighbors.
    for (int pass = 0; pass < 2; pass++) {
      for (int q = 1; q < 64; q++) {
        int i = pass ? 63 - q : q, j = i + (pass ? 1 : -1);
        V u = d[i] & prop(d[j], space, gap[max(i, j)]);
        if (i > 0 && i < 63 && !gap[i] && !gap[i + 1])
          u &= two(d[i - 1] | d[i + 1]);
        if (!vf::any(u))
          return false;
        changed |= vf::any(u ^ d[i]);
        d[i] = u;
      }
    }
    if (!changed)
      break;
  }
  if (pick < 0)
    return true;
  V a = d[pick];
  while (vf::any(a)) {
    Domains branch = w;
    V z = first(a);
    branch.d[pick] = z;
    if (solve(branch, must))
      return true;
    a ^= z;
  }
  return false;
}
} // namespace distinct

using namespace vf;
namespace sq {
constexpr int W = 11, H = 11, BITS = 2047, E = 1365;
int rev[2048];
struct BVec {
  unsigned char a[10];
  BVec() { memset(a, 63, sizeof a); }
};
struct Transition {
  int dest, rows, num, diff, ci0, ci1, cx0, cx1, flag;
};
struct Node {
  int l, r, x, p, f;
  vector<Transition> next;
};
vector<Node> nodes;
map<tuple<int, int, int>, int> indexBy;
vector<int> starts;
int mk(int l, int r, int prev, int mask) {
  int x = (1 << (r + 1)) - (1 << l);
  int pend = x & prev & (x << 1) & (x >> 1);
  mask |= (l == 0) + (r == W - 1) * 2;
  auto [p, ok] = indexBy.emplace(tuple(x, pend, mask), int(nodes.size()));
  if (ok)
    nodes.push_back({l, r, x, pend, mask, {}});
  return p->second;
}
void init() {
  for (int i = 1; i <= BITS; i++)
    rev[i] = (rev[i >> 1] >> 1) | ((i & 1) << 10);
  for (int i = 0; i < W; i++)
    for (int j = i; j < W; j++)
      if (i + j <= W - 1)
        starts.push_back(mk(i, j, 0, 0));
  for (int a = 0; a < (int)nodes.size(); a++) {
    auto [l, r, x, p, f0, tmp] = nodes[a];
    for (int L = 0; L < W; L++)
      for (int R = L; R < W; R++) {
        if ((f0 & 1) ? L < l : L > l)
          continue;
        if ((f0 & 2) ? R > r : R < r)
          continue;
        int overlap = min(r, R) - max(l, L) + 1;
        if (overlap < 0)
          continue;
        for (int flag = 0; flag < 3; flag++) {
          if (flag == 0 && overlap == 0)
            continue;
          if (flag == 1 && overlap != 0)
            continue;
          if (flag == 2 && overlap != 1)
            continue;
          int add = 1 + (flag == 2);
          int dst = mk(L, R, flag == 2 ? 0 : x, f0);
          int y = nodes[dst].x;
          int ins = flag == 2 ? 0 : (p & y);
          int ie = pc(ins & E), io = pc(ins) - ie;
          int nx = 0, even = 0;
          auto put = [&](int u, int v) {
            nx++;
            even += ((u + v) % 2 == 0);
          };
          if (flag == 0) {
            if (L < l)
              put(l - 1, 0);
            else if (L > l)
              put(L - 1, 1);
            if (R > r)
              put(r + 1, 0);
            else if (R < r)
              put(R + 1, 1);
          } else if (flag == 1) {
            put(L > r ? L : R, 0);
            put(L > r ? r : l, 1);
          } else
            put(max(l, L), 1);
          int dy = pc(y & E) - pc(y & ~E);
          if (add & 1)
            dy = -dy;
          nodes[a].next.push_back({dst, add, pc(y), dy, ie, io, even, nx - even, flag});
        }
      }
  }
}
vector<BVec> m;
vector<char> seen;
inline int ix(int state, int n, int left, int special) {
  return (((special * H + left) * 56 + n) * nodes.size() + state);
}
BVec &dp(int state, int n, int left, int special) {
  int index = ix(state, n, left, special);
  BVec &ans = m[index];
  if (seen[index])
    return ans;
  seen[index] = 1;
  if (left == 0) {
    if (n == 0 && !special && nodes[state].f == 3)
      ans.a[0] = 0;
    return ans;
  }
  for (auto t : nodes[state].next) {
    if (t.flag && special != t.flag)
      continue;
    int nn = n - t.num, ll = left - t.rows;
    if (ll < 0 || nn < 0 || nn > ll * 11)
      continue;
    auto &b = dp(t.dest, nn, ll, t.flag ? 0 : special);
    for (int q = 0; q < 10; q++)
      ans.a[q] = min<int>(ans.a[q], t.ci0 + t.ci1 + b.a[max(0, q - t.cx0 - t.cx1)]);
  }
  return ans;
}
struct Track {
  int state, n, left, special, d, x0, x1, i0, i1;
};
alignas(64) R board[32] = {};
long long presym[3], canon[3], hits[3], walks[3], visit[11];
int mode, ff;

inline bool valid(Track z) {
  if (abs(z.d) > z.left + 1 || max(z.i0, z.i1) > 14 || z.i0 + z.i1 > 27)
    return false;
  int need = 10;
  if (abs(z.d - 1) <= z.left && z.i0 <= 13)
    need = max(0, 4 - z.x0) + max(0, 5 - z.x1);
  if (abs(z.d + 1) <= z.left && z.i1 <= 13)
    need = min(need, max(0, 5 - z.x0) + max(0, 4 - z.x1));
  if (need > 9)
    return false;
  return m[ix(z.state, z.n, z.left, z.special)].a[need] + z.i0 + z.i1 <= 27;
}
void finish(Track z) {
  presym[mode]++;
  if (board[10] < ff || rev[board[10]] < ff)
    return;
  if (mode != 2) {
    int l = 0, r = 0;
    for (int i = 0; i < 11; i++) {
      l |= (board[i] & 1) << i;
      r |= (board[i] >> 10) << i;
    }
    if (min({l, r, rev[l], rev[r]}) < ff)
      return;
  }
  canon[mode]++;
  int k = z.d < 0;
  V h = _mm512_slli_epi16(_mm512_load_si512(board), k + 2);
  int xo = (k ? z.x1 : z.x0) - 4, xe = (k ? z.x0 : z.x1) - 5, so = 13 - (k ? z.i1 : z.i0),
      se = 14 - (k ? z.i0 : z.i1);
  if (canon[mode] < 1000 || (canon[mode] & 0xffff) == 0) {
    V x = two(h) & ~h, I = all4(h) & h;
    assert(cnt(h) == 55 && cnt(h & chess(0)) == 28);
    assert(cnt(x & chess(0)) == xo + 4 && cnt(x & ~chess(0)) == xe + 5);
    assert(cnt(I & chess(0)) == 13 - so && cnt(I & ~chess(0)) == 14 - se);
    assert(cnt(h & east(h)) + cnt(h & north(h)) == 88);
  }
  if (!narrow(h, chess(0), xo, xe, so, se))
    return;
  hits[mode]++;
  distinct::Domains state;
  memcpy(state.d, saved, sizeof saved);
  if (distinct::solve(state, h | required)) {
    throw runtime_error("A marked placement survived. No exclusion.");
  }
}
void search(Track z) {
  int y = 10 - z.left;
  visit[y]++;
  if (!z.left) {
    finish(z);
    return;
  }
  for (auto t : nodes[z.state].next) {
    if (t.flag && t.flag != z.special)
      continue;
    int n = z.n - t.num, left = z.left - t.rows;
    if (left < 0 || n < 0 || n > left * 11)
      continue;
    Track u = {t.dest,
               n,
               left,
               t.flag ? 0 : z.special,
               z.d + ((y & 1) ? -t.diff : t.diff),
               z.x0 + ((y & 1) ? t.cx1 : t.cx0),
               z.x1 + ((y & 1) ? t.cx0 : t.cx1),
               z.i0 + ((y & 1) ? t.ci1 : t.ci0),
               z.i1 + ((y & 1) ? t.ci0 : t.ci1)};
    if (!valid(u))
      continue;
    int mask = nodes[t.dest].x;
    if (mode != 2 && y + t.rows >= 11 - (31 - __builtin_clz(ff)) && nodes[t.dest].f != 3)
      continue;
    if (t.rows == 2)
      board[y + 1] = 0;
    board[y + t.rows] = mask;
    search(u);
  }
}
void run(int which) {
  init();
  int cap = nodes.size() * H * 56 * 3;
  m.resize(cap);
  seen.resize(cap);
  cerr << "nodes " << nodes.size() << endl;
  for (mode = 2; mode >= 0; --mode)
    if (which < 0 || mode == which) {
      distinct::branches = 0;
      memset(visit, 0, sizeof visit);
      for (int s : starts) {
        int x = nodes[s].x;
        int n = 55 - pc(x);
        dp(s, n, 10, mode);
        Track z = {s, n, 10, mode, pc(x & E) - pc(x & ~E), 0, 0, 0, 0};
        if (!valid(z))
          continue;
        board[0] = ff = x;
        search(z);
        cerr << "top " << mode << " " << x << " " << presym[mode] << " " << canon[mode] << " "
             << hits[mode] << " cpu " << 1. * clock() / CLOCKS_PER_SEC << endl;
      }
      cerr << "mode " << mode << " " << presym[mode] << " " << canon[mode] << " " << hits[mode]
           << " cpu " << 1. * clock() / CLOCKS_PER_SEC << endl;
      cerr << "visit";
      for (auto t : visit)
        cerr << " " << t;
      cerr << endl;
      cerr << "DFS nodes " << distinct::branches << endl;
      const long long expect[] = {705491169, 12407129, 120410783};
      assert(canon[mode] == expect[mode]);
    }
}
} // namespace sq
// A positive control on a known 48-contact example (mrcoven94, #472).
void check_control() {
  const string path = "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLDDLDRRDDRRUR"
                      "RUURDDDRURULURRURULLDLU";
  const auto &s = distinct::word;
  int x = 0, y = 0, l = 0, t = 0;
  vector<pair<int, int>> points;
  set<pair<int, int>> seen;
  for (int j = 0; j < 100; j++) {
    if (j) {
      char c = path.at(j - 1);
      x += (c == 'R') - (c == 'L');
      y += (c == 'U') - (c == 'D');
    }
    assert(seen.emplace(x, y).second);
    if (s[j] == 'H') {
      points.emplace_back(x, y);
      l = min(l, x);
      t = min(t, y);
    }
  }
  alignas(64) R r[32] = {};
  for (auto [u, v] : points) {
    int i = v - t + 2, j = u - l + 2 + ((l + t) & 1);
    assert(i >= 0 && i < 32 && j >= 0 && j < 16);
    r[i] |= 1 << j;
  }
  V h = _mm512_load_si512(r), odd = chess(0);
  V vacant = two(h) & ~h, I = all4(h) & h;
  assert(cnt(h) == 55 && cnt(h & odd) == 28);
  assert(cnt(h & east(h)) + cnt(h & north(h)) == 87);
  assert(narrow(h, odd, cnt(vacant & odd) - 4, cnt(vacant & ~odd) - 5, 13 - cnt(I & odd),
                14 - cnt(I & ~odd)));
  distinct::Domains state;
  memcpy(state.d, saved, sizeof saved);
  assert(distinct::solve(state, h | required));
  cerr << "Control passed" << endl;
}
int main(int argc, char **argv) {
  distinct::setup();
  check_control();
  int mode = argc == 1 ? -1 : stoi(argv[1]);
  assert(mode >= -1 && mode <= 2);
  sq::run(mode);
  cout << "No marked placement for " << (mode < 0 ? "all modes" : "mode " + to_string(mode))
       << endl;
}
```
