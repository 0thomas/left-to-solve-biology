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
