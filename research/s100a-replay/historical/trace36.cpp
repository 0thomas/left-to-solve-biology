// Historical A=36 trace. For the main replay use ../scan.cpp.
#define main unused_main
// Geometric pruning and marked-site assignments. Research version.
#include <bits/stdc++.h>
using namespace std;
using U = uint64_t;
using R = uint16_t;
using ll = long long;
constexpr int SZ = 1024, stride = 32;
constexpr int ways[4] = {1, -1, 32, -32};
constexpr U ALL = (1ull << 55) - 1;
inline int pc(U x) { return __builtin_popcountll(x); }
inline int f(U x) { return __builtin_ctzll(x); }
inline U low(U x) { return x & -x; }
inline U mask(int i) { return U(1) << i; }
struct Center {
  int pos, color, n;
  U nbr, pair[6];
};
ll nboard[30], nstage[30], nsingle[30];
bool built = false;
#include <array>
#include <immintrin.h>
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
static long long stage[32];
static V saved[64], required;
#define PROG(j) stage[j]++
static inline V chess(bool phase) { return _mm512_set1_epi32(phase ? 0x5555aaaa : 0xaaaa5555); }
static inline V prop(V a, V f, int gap) {
  for (int i = 0; i < gap; i++)
    a = f & adj(a);
  return adj(a);
}
static inline bool narrow(V h, V odd, int xo, int xe, int so, int se) {
  PROG(0);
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
  PROG(1);
  V tri = triple(rigid) & ~h;
  V quad = all4(rigid) & ~h;
  int ro = so - cnt(tri & ~odd) - cnt(quad & ~odd);
  int re = se - cnt(tri & odd) - cnt(quad & odd);
  if (ro < 0 || re < 0)
    return false;
  PROG(2);
  V sat = (odd & mask(!re)) | (~odd & mask(!ro));
  V doub = two(rigid) & ~h & sat;
  V tight = (odd & mask(co + 2 > 2 * xo)) | (~odd & mask(ce + 2 > 2 * xe));
  V comp = (odd & mask(co == 2 * xo)) | (~odd & mask(ce == 2 * xe));
  V q = (x & (fixed | (~adj(conflict) & tight) | (~two(conflict) & comp))) | doub;
  V occupied = q & ~y;
  if (any(h & two(occupied)))
    return false;
  PROG(3);
  V freq = (odd & mask(xe < 2)) | (~odd & mask(xo < 2));
  V locked = h & adj(occupied);
  V force = locked | (h & adj(doub) & rigid & ~adj(tri)) | (conflict & freq);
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
  PROG(4);
  auto qmeet = [&](V a, V b) {
    return (occupied & meet(a, b)) | (~occupied & meet(a & ~locked, b & ~locked));
  };
  V role = hq | single;
  V blocked = h & ~(hp | plain);
  V oddneed = mask(cnt(blocked & odd) >= 10) & odd;
  V evenneed = mask(cnt(blocked & ~odd) >= 8) & ~odd;
  V deny = (oddneed | evenneed) & ~blocked;
  hq &= ~deny;
  single &= ~deny;
  V xx = x & two(hq | single);
  if (cnt(xx & odd) < 4 || cnt(xx & ~odd) < 5 || any(q & ~xx))
    return false;
  x = xx;
  V mid = plain & odd & meet(hp, hq);
  if (cnt(mid) < 2 || cnt(single & odd) < 2 || !any(single & ~odd))
    return false;
  PROG(5);
  V deep = plain & two(plain);
  V npl = plain & adj(deep);
  V lng = adj(npl);
  V ph = hp & odd & lng, lh = hq & lng;
  V h86 = single & prop(ph, step, 2);
  V h88 = hq & adj(mid);
  V q87 = x & odd & ~doub & qmeet(h86, h88);
  if (!any(q87))
    return false;
  PROG(6);
  V h36 = hp & ~odd & prop(hp & adj(hp), step, 2);
  V q38 = x & ~odd & qmeet(hq & adj(h36), lh);
  if (!any(q38))
    return false;
  PROG(7);
  V h37 = hq & adj(q38);
  h36 &= adj(h37);
  V h33 = hp & adj(hp) & prop(h36, step, 2) & odd;
  V h32 = hp & adj(h33);
  if (!any(h33) || cnt(h32 | h36) < 2 || cnt(deep) < 14 || cnt(ph) < 3)
    return false;
  PROG(8);
  h86 &= adj(q87);
  V h83 = ph & prop(h86, step, 2);
  h88 &= adj(q87);
  V h89 = mid & meet(h88, hp);
  V q19 = x & odd & qmeet(hq & adj(mid), lh);
  V h18 = hq & adj(q19) & adj(mid);
  V h17 = mid & meet(h18, hp);
  if (!any(h83) || !any(h17) || !any(h89) || cnt(h17 | h89) < 2 || cnt(h18 | h88) < 2)
    return false;
  PROG(9);
  V q8 = x & ~odd & ~doub & qmeet(single, hq & adj(hp));
  V h7 = single & adj(q8);
  V h9 = hq & adj(q8);
  V h10 = hp & adj(h9);
  V h16 = hp & adj(h17);
  V h90 = hp & adj(h89);
  if (cnt(h10 | h16 | h32 | h36 | h90) < 5 || !(any(h10) && any(h16) && any(h90)))
    return false;
  PROG(10);
  V q25 = x & odd & qmeet(lh, hq & adj(hp));
  V h26 = hq & adj(q25);
  V h27 = hp & adj(h26);
  if (!any(h27) || cnt(h33 | h27 | ph) < 5)
    return false;
  V q44 = x & ~odd & qmeet(lh, lh);
  V q55 = x & qmeet(lh, hq & adj(hq));
  V duel = hq & adj(q55);
  q55 &= qmeet(lh, duel & adj(duel));
  V q98 = x & ~odd & ~doub & qmeet(single, hq & adj(plain));
  if (!any(q44) || !any(q98) || !any(q55 & odd) || !any(q55 & ~odd))
    return false;
  if (cnt(q87 | q19 | q25 | (q55 & odd)) < 4 || cnt(q8 | q38 | q44 | q98 | (q55 & ~odd)) < 5)
    return false;
  if (any(q & ~(q8 | q19 | q25 | q38 | q44 | q55 | q87 | q98)))
    return false;
  PROG(11);
  V h97 = single & adj(q98), h99 = hq & adj(q98), h100 = plain & adj(h99);
  V evenP = h10 | h16 | h32 | h36 | h90;
  V oddP = h33 | h27 | ph;
  V pqc = h7 | h86 | h97 | h9 | h18 | h26 | h37 | h88 | h99 | lh | duel;
  V region = q8 | q19 | q25 | q38 | q44 | q55 | q87 | q98;
  V near2 = region & ~y;
  V bad = two(near2) & h;
  if (cnt(pqc & odd) < 10 || cnt(pqc & ~odd) < 8 || cnt(lh & odd) < 4 || cnt(lh & ~odd) < 3)
    return false;
  V mustH = h & ~(evenP | oddP | pqc);
  if (cnt(mustH & odd) > 13 || cnt(mustH & ~odd) > 14)
    return false;
  if (cnt(bad & odd) > 2 * (cnt(region & ~odd) - 5) ||
      cnt(bad & ~odd) > 2 * (cnt(region & odd) - 4))
    return false;
  V nr = npl & meet(lh | ph, deep);
  if (cnt(nr) < 10)
    return false;
  lh &= adj(nr);
  ph &= adj(nr);
  h83 &= ph;
  if (any(h & ~(h7 | h86 | h97 | h9 | h18 | h26 | h37 | h88 | h99 | lh | duel | h10 | h16 | h27 |
                h32 | h33 | h36 | ph | h90 | deep | nr | h17 | h89 | h100)))
    return false;
  PROG(12);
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
  values[0] &= odd;
  values[1] &= prop(values[0], step, 0) & two(values[0] | values[2]);
  values[2] &= prop(values[1], step, 0) & two(values[1] | values[3]);
  values[3] &= prop(values[2], step, 0);
  values[4] &= prop(values[3], step, 5);
  values[5] &= prop(values[4], step, 0) & two(values[4] | values[6]);
  values[6] &= prop(values[5], step, 0) & two(values[5] | values[7]);
  values[7] &= prop(values[6], step, 0) & two(values[6] | values[8]);
  if (!any(values[7]))
    return false;
  values[8] &= prop(values[7], step, 0) & two(values[7] | values[9]);
  values[9] &= prop(values[8], step, 0) & two(values[8] | values[10]);
  values[10] &= prop(values[9], step, 0) & two(values[9] | values[11]);
  values[11] &= prop(values[10], step, 0) & two(values[10] | values[12]);
  values[12] &= prop(values[11], step, 0) & two(values[11] | values[13]);
  values[13] &= prop(values[12], step, 0) & two(values[12] | values[14]);
  values[14] &= prop(values[13], step, 0) & two(values[13] | values[15]);
  values[15] &= prop(values[14], step, 0);
  values[16] &= prop(values[15], step, 4);
  values[17] &= prop(values[16], step, 0);
  if (!any(values[17]))
    return false;
  values[18] &= prop(values[17], step, 2);
  values[19] &= prop(values[18], step, 0) & two(values[18] | values[20]);
  values[20] &= prop(values[19], step, 0) & two(values[19] | values[21]);
  if (!any(values[20]))
    return false;
  values[21] &= prop(values[20], step, 0) & two(values[20] | values[22]);
  values[22] &= prop(values[21], step, 0) & two(values[21] | values[23]);
  values[23] &= prop(values[22], step, 0) & two(values[22] | values[24]);
  values[24] &= prop(values[23], step, 0) & two(values[23] | values[25]);
  values[25] &= prop(values[24], step, 0) & two(values[24] | values[26]);
  values[26] &= prop(values[25], step, 0) & two(values[25] | values[27]);
  values[27] &= prop(values[26], step, 0) & two(values[26] | values[28]);
  values[28] &= prop(values[27], step, 0) & two(values[27] | values[29]);
  values[29] &= prop(values[28], step, 0) & two(values[28] | values[30]);
  values[30] &= prop(values[29], step, 0) & two(values[29] | values[31]);
  values[31] &= prop(values[30], step, 0) & two(values[30] | values[32]);
  values[32] &= prop(values[31], step, 0) & two(values[31] | values[33]);
  values[33] &= prop(values[32], step, 0) & two(values[32] | values[34]);
  values[34] &= prop(values[33], step, 0) & two(values[33] | values[35]);
  values[35] &= prop(values[34], step, 0) & two(values[34] | values[36]);
  values[36] &= prop(values[35], step, 0) & two(values[35] | values[37]);
  if (!any(values[36]))
    return false;
  values[37] &= prop(values[36], step, 0) & two(values[36] | values[38]);
  values[38] &= prop(values[37], step, 0) & two(values[37] | values[39]);
  values[39] &= prop(values[38], step, 0) & two(values[38] | values[40]);
  values[40] &= prop(values[39], step, 0) & two(values[39] | values[41]);
  values[41] &= prop(values[40], step, 0) & two(values[40] | values[42]);
  values[42] &= prop(values[41], step, 0) & two(values[41] | values[43]);
  values[43] &= prop(values[42], step, 0) & two(values[42] | values[44]);
  values[44] &= prop(values[43], step, 0) & two(values[43] | values[45]);
  values[45] &= prop(values[44], step, 0) & two(values[44] | values[46]);
  values[46] &= prop(values[45], step, 0) & two(values[45] | values[47]);
  values[47] &= prop(values[46], step, 0);
  if (!any(values[47]))
    return false;
  values[48] &= prop(values[47], step, 11);
  values[49] &= prop(values[48], step, 0) & two(values[48] | values[50]);
  values[50] &= prop(values[49], step, 0) & two(values[49] | values[51]);
  values[51] &= prop(values[50], step, 0) & two(values[50] | values[52]);
  values[52] &= prop(values[51], step, 0) & two(values[51] | values[53]);
  values[53] &= prop(values[52], step, 0) & two(values[52] | values[54]);
  values[54] &= prop(values[53], step, 0);
  values[55] &= prop(values[54], step, 2);
  if (!any(values[55]))
    return false;
  values[56] &= prop(values[55], step, 0) & two(values[55] | values[57]);
  values[57] &= prop(values[56], step, 0) & two(values[56] | values[58]);
  values[58] &= prop(values[57], step, 0) & two(values[57] | values[59]);
  values[59] &= prop(values[58], step, 0);
  if (!any(values[59]))
    return false;
  values[60] &= prop(values[59], step, 6);
  values[61] &= prop(values[60], step, 0) & two(values[60] | values[62]);
  values[62] &= prop(values[61], step, 0) & two(values[61] | values[63]);
  values[63] &= prop(values[62], step, 0);
  if (!any(values[63]))
    return false;
  PROG(13);
  V cover = values[63];
  values[62] &= prop(values[63], step, 0) & two(values[61] | values[63]);
  cover |= values[62];
  values[61] &= prop(values[62], step, 0) & two(values[60] | values[62]);
  cover |= values[61];
  values[60] &= prop(values[61], step, 0);
  cover |= values[60];
  values[59] &= prop(values[60], step, 6);
  cover |= values[59];
  values[58] &= prop(values[59], step, 0) & two(values[57] | values[59]);
  cover |= values[58];
  values[57] &= prop(values[58], step, 0) & two(values[56] | values[58]);
  cover |= values[57];
  values[56] &= prop(values[57], step, 0) & two(values[55] | values[57]);
  cover |= values[56];
  values[55] &= prop(values[56], step, 0);
  cover |= values[55];
  values[54] &= prop(values[55], step, 2);
  cover |= values[54];
  values[53] &= prop(values[54], step, 0) & two(values[52] | values[54]);
  cover |= values[53];
  values[52] &= prop(values[53], step, 0) & two(values[51] | values[53]);
  cover |= values[52];
  values[51] &= prop(values[52], step, 0) & two(values[50] | values[52]);
  cover |= values[51];
  values[50] &= prop(values[51], step, 0) & two(values[49] | values[51]);
  cover |= values[50];
  values[49] &= prop(values[50], step, 0) & two(values[48] | values[50]);
  cover |= values[49];
  values[48] &= prop(values[49], step, 0);
  cover |= values[48];
  values[47] &= prop(values[48], step, 11);
  cover |= values[47];
  if (!any(values[47]))
    return false;
  values[46] &= prop(values[47], step, 0) & two(values[45] | values[47]);
  cover |= values[46];
  values[45] &= prop(values[46], step, 0) & two(values[44] | values[46]);
  cover |= values[45];
  values[44] &= prop(values[45], step, 0) & two(values[43] | values[45]);
  cover |= values[44];
  values[43] &= prop(values[44], step, 0) & two(values[42] | values[44]);
  cover |= values[43];
  values[42] &= prop(values[43], step, 0) & two(values[41] | values[43]);
  cover |= values[42];
  values[41] &= prop(values[42], step, 0) & two(values[40] | values[42]);
  cover |= values[41];
  values[40] &= prop(values[41], step, 0) & two(values[39] | values[41]);
  cover |= values[40];
  values[39] &= prop(values[40], step, 0) & two(values[38] | values[40]);
  cover |= values[39];
  values[38] &= prop(values[39], step, 0) & two(values[37] | values[39]);
  cover |= values[38];
  values[37] &= prop(values[38], step, 0) & two(values[36] | values[38]);
  cover |= values[37];
  values[36] &= prop(values[37], step, 0) & two(values[35] | values[37]);
  cover |= values[36];
  values[35] &= prop(values[36], step, 0) & two(values[34] | values[36]);
  cover |= values[35];
  values[34] &= prop(values[35], step, 0) & two(values[33] | values[35]);
  cover |= values[34];
  values[33] &= prop(values[34], step, 0) & two(values[32] | values[34]);
  cover |= values[33];
  values[32] &= prop(values[33], step, 0) & two(values[31] | values[33]);
  cover |= values[32];
  values[31] &= prop(values[32], step, 0) & two(values[30] | values[32]);
  cover |= values[31];
  values[30] &= prop(values[31], step, 0) & two(values[29] | values[31]);
  cover |= values[30];
  values[29] &= prop(values[30], step, 0) & two(values[28] | values[30]);
  cover |= values[29];
  values[28] &= prop(values[29], step, 0) & two(values[27] | values[29]);
  cover |= values[28];
  values[27] &= prop(values[28], step, 0) & two(values[26] | values[28]);
  cover |= values[27];
  values[26] &= prop(values[27], step, 0) & two(values[25] | values[27]);
  cover |= values[26];
  values[25] &= prop(values[26], step, 0) & two(values[24] | values[26]);
  cover |= values[25];
  values[24] &= prop(values[25], step, 0) & two(values[23] | values[25]);
  cover |= values[24];
  values[23] &= prop(values[24], step, 0) & two(values[22] | values[24]);
  cover |= values[23];
  values[22] &= prop(values[23], step, 0) & two(values[21] | values[23]);
  cover |= values[22];
  values[21] &= prop(values[22], step, 0) & two(values[20] | values[22]);
  cover |= values[21];
  values[20] &= prop(values[21], step, 0) & two(values[19] | values[21]);
  cover |= values[20];
  if (!any(values[20]))
    return false;
  values[19] &= prop(values[20], step, 0) & two(values[18] | values[20]);
  cover |= values[19];
  values[18] &= prop(values[19], step, 0);
  cover |= values[18];
  values[17] &= prop(values[18], step, 2);
  cover |= values[17];
  values[16] &= prop(values[17], step, 0);
  cover |= values[16];
  values[15] &= prop(values[16], step, 4);
  cover |= values[15];
  values[14] &= prop(values[15], step, 0) & two(values[13] | values[15]);
  cover |= values[14];
  values[13] &= prop(values[14], step, 0) & two(values[12] | values[14]);
  cover |= values[13];
  values[12] &= prop(values[13], step, 0) & two(values[11] | values[13]);
  cover |= values[12];
  values[11] &= prop(values[12], step, 0) & two(values[10] | values[12]);
  cover |= values[11];
  values[10] &= prop(values[11], step, 0) & two(values[9] | values[11]);
  cover |= values[10];
  values[9] &= prop(values[10], step, 0) & two(values[8] | values[10]);
  cover |= values[9];
  values[8] &= prop(values[9], step, 0) & two(values[7] | values[9]);
  cover |= values[8];
  values[7] &= prop(values[8], step, 0) & two(values[6] | values[8]);
  cover |= values[7];
  values[6] &= prop(values[7], step, 0) & two(values[5] | values[7]);
  cover |= values[6];
  values[5] &= prop(values[6], step, 0) & two(values[4] | values[6]);
  cover |= values[5];
  values[4] &= prop(values[5], step, 0);
  cover |= values[4];
  values[3] &= prop(values[4], step, 5);
  cover |= values[3];
  values[2] &= prop(values[3], step, 0) & two(values[1] | values[3]);
  cover |= values[2];
  values[1] &= prop(values[2], step, 0) & two(values[0] | values[2]);
  cover |= values[1];
  values[0] &= prop(values[1], step, 0);
  cover |= values[0];
  if (!any(values[0]))
    return false;
  if (any((h | q) & ~cover))
    return false;
  PROG(14);
  constexpr unsigned char kind[] = {3, 9, 2, 6, 6, 0, 7, 4, 7, 0, 5, 0, 7, 4, 7, 1,
                                    6, 1, 6, 2, 9, 2, 5, 0, 5, 2, 9, 2, 5, 0, 5, 0,
                                    5, 0, 5, 0, 7, 4, 7, 2, 9, 2, 5, 0, 5, 0, 5, 1,
                                    1, 5, 0, 5, 0, 5, 1, 8, 4, 7, 0, 6, 3, 9, 2, 5};
  constexpr int needed[] = {13, 5, 8, 2, 4, 14, 5, 7, 1, 5};
  for (int rep = 0; rep < 4; rep++) {
    V multi = {}, all = {}, unit = {}, pool[10] = {};
    U singles = 0;
    for (int i = 0; i < 64; i++) {
      V a = values[i];
      pool[kind[i]] |= a;
      multi |= all & a;
      all |= a;
      if (cnt(a) == 1) {
        if (any(unit & a))
          return false;
        unit |= a;
        singles |= 1ull << i;
      }
    }
    for (int i = 0; i < 10; i++)
      if (cnt(pool[i]) < needed[i])
        return false;
    if (any((h | q) & ~all))
      return false;
    PROG(15 + rep * 2);
    V unique = (h | q) & ~multi;
    bool stats = false;
    for (int i = 0; i < 64; i++)
      if (!(singles >> i & 1)) {
        V a = values[i] & ~unit;
        if (any(a & unique)) {
          a &= unique;
          if (cnt(a) > 1)
            return false;
        }
        if (!any(a))
          return false;
        stats |= any(a ^ values[i]);
        values[i] = a;
      }
    PROG(16 + rep * 2);
    if (!stats && rep >= 1)
      break;
    for (int i = 1; i < 64; i++) {
      V a = prop(values[i - 1], step, spaces[i]);
      if (i < 63 && !spaces[i] && !spaces[i + 1])
        a &= two(values[i - 1] | values[i + 1]);
      values[i] &= a;
      if (!any(values[i]))
        return false;
    }
    for (int i = 62; i >= 0; i--) {
      V a = prop(values[i + 1], step, spaces[i + 1]);
      if (i > 0 && !spaces[i] && !spaces[i + 1])
        a &= two(values[i - 1] | values[i + 1]);
      values[i] &= a;
      if (!any(values[i]))
        return false;
    }
  }
  PROG(23);
  memcpy(saved, values, sizeof saved);
  required = q;
  return true;
}
#undef PROG
} // namespace vf

constexpr int VLABEL[] = {3, 4, 2, 1, 1, 0, 2, 4, 2, 0, 0, 0, 2, 4, 2, 1, 1, 1, 1, 2, 4, 2,
                          0, 0, 0, 2, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 2, 4, 2, 2, 4, 2, 0, 0,
                          0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 1, 3, 4, 2, 0, 1, 3, 4, 2, 0};
struct Board {
  int id[SZ];
  int site[55], xid[SZ];
  U adj[56];
  U ho, he, I, isol, deg1;
  int nx;
  Center C[25];
  U hx[56], ordinaryBase, needBase;
  int rem[24][2];
  U Xadj[24];   // mask of H touching each vacancy
  U Xspace[24]; // neighboring vacant site or sentinel
  U allow[55], pool[4], qmap[24][6], marked[9], demand[9];
  vf::V hv;
  bool connect(vf::V hmask) {
    hv = hmask;
    using V = vf::V;
    alignas(64) U masks[8];
    _mm512_store_si512(masks, hv);
    int offsets[8], last = 0;
    for (int i = 0; i < 8; i++) {
      offsets[i] = last;
      last += pc(masks[i]);
    }
    assert(last == 55);
    auto compress = [&](V v) {
      alignas(64) U parts[8];
      _mm512_store_si512(parts, v);
      U z = 0;
      for (int i = 1; i < 6; i++)
        z |= _pext_u64(parts[i], masks[i]) << offsets[i];
      return z;
    };
    memset(pool, 0, sizeof pool);
    int ti[9], ai[9];
    int h = 0, u = 0;
    for (int i = 0; i < 64; i++) {
      if (VLABEL[i] == 4) {
        ti[u] = i;
        ai[u++] = h;
        continue;
      }
      allow[h] = compress(vf::saved[i]);
      pool[VLABEL[i]] |= allow[h];
      h++;
    }
    assert(h == 55 && u == 9);
    U unionQ = 0;
    for (int i = 0; i < nx; i++) {
      auto &q = C[i];
      int k = q.pos / 32 - 2, l = q.pos % 32 - 4;
      int at = 0;
      U sites = 0;
      for (int j = 0; j < 9; j++) {
        alignas(64) R r[32];
        _mm512_store_si512(r, vf::saved[ti[j]]);
        if (r[k] >> l & 1)
          sites |= mask(j);
      }
      for (int t = 0; t < q.n; t++) {
        U x = q.pair[t], ok = 0;
        for (U v = sites; v; v &= v - 1) {
          int j = f(v);
          U a = allow[ai[j] - 1] & x, b = allow[ai[j]] & x;
          if (a && b && ((a | b) == x))
            ok |= low(v);
        }
        if (ok) {
          q.pair[at] = x;
          qmap[i][at++] = ok;
          unionQ |= ok;
        }
      }
      q.n = at;
    }
    if (unionQ != 511)
      return false;
    return true;
  }

  bool init(const R *b, int n, int phase) {
    memset(id, -1, sizeof id);
    memset(xid, -1, sizeof xid);
    int j = 0;
    ho = 0;
    for (int r = 0; r < n; r++) {
      for (U x = b[r]; x; x &= x - 1) {
        int p = f(x);
        int s = (r + 6) * 32 + p + 6;
        if ((p + r) % 2 == phase)
          ho |= mask(j);
        site[j] = s;
        id[s] = j++;
      }
    }
    he = ALL & ~ho;
    assert(j == 55 && pc(ho) == 28);
    I = isol = deg1 = 0;
    nx = 0;
    for (int i = 0; i < 55; i++) {
      int s = site[i];
      U a = 0;
      for (int d : ways) {
        int u = s + d;
        if (id[u] >= 0)
          a |= mask(id[u]);
        else if (xid[u] == -1) {
          int c = (ho >> i & 1) ? 1 : 0; // 0=odd X
          U nb = mask(i);
          for (int t : ways)
            if (id[u + t] >= 0)
              nb |= mask(id[u + t]);
          if (pc(nb) >= 2) {
            xid[u] = nx;
            Center &z = C[nx++];
            z.pos = u;
            z.color = c;
            z.nbr = nb;
            z.n = 0;
            for (U v = nb; v; v &= v - 1)
              for (U y = v & (v - 1); y; y &= y - 1)
                z.pair[z.n++] = low(v) | low(y);
          } else
            xid[u] = -2;
        }
      }
      adj[i] = a;
      if (pc(a) == 4)
        I |= mask(i);
      if (pc(a) == 1)
        deg1 |= mask(i);
      if (!a)
        isol |= mask(i);
    }
    if (pc(I & ho) > 13 || pc(I & he) > 14 || pc(isol & ho) > 2 || pc(isol & he) > 1)
      return false;
    sort(C, C + nx, [](auto x, auto y) { return x.n < y.n; });
    for (int k = 0; k < nx; k++)
      xid[C[k].pos] = k;
    ordinaryBase = needBase = 0;
    for (int i = 0; i < 55; i++) {
      int s = site[i];
      hx[i] = 0;
      for (int d : ways)
        if (id[s + d] < 0) {
          int u = s + d;
          if (xid[u] >= 0)
            hx[i] |= mask(xid[u]);
          else {
            for (int d2 : ways)
              if (id[u + d2] < 0) {
                if (xid[u + d2] < 0)
                  ordinaryBase |= mask(i);
                else
                  needBase |= mask(i);
              }
          }
        }
    }
    needBase &= ~ordinaryBase;
    rem[nx][0] = rem[nx][1] = 0;
    for (int k = nx - 1; k >= 0; k--) {
      rem[k][0] = rem[k + 1][0] + (C[k].color == 0);
      rem[k][1] = rem[k + 1][1] + (C[k].color == 1);
      U sp = 0;
      for (int d : ways) {
        int p = C[k].pos + d;
        if (id[p] < 0)
          sp |= mask(xid[p] >= 0 ? xid[p] : 31);
      }
      Xspace[k] = sp;
      Xadj[k] = C[k].nbr;
    }
    return rem[0][0] >= 4 && rem[0][1] >= 5;
  }
  inline U near(U a) const {
    U r = 0;
    for (; a; a &= a - 1)
      r |= adj[f(a)];
    return r;
  }
  inline U two(U a) const {
    U r = 0, v = 0;
    for (; a; a &= a - 1) {
      U u = adj[f(a)];
      v |= r & u;
      r |= u;
    }
    return v;
  }
  inline U path2(U a, U b) const { return near(a) & near(b) & two(a | b); }
  U ordinary(U chosen) const {
    U op = ordinaryBase;
    for (U v = needBase; v; v &= v - 1) {
      int i = f(v), s = site[i];
      for (int d : ways) {
        int u = s + d;
        if (id[u] < 0 && xid[u] < 0) {
          for (int d2 : ways) {
            int w = u + d2;
            if (id[w] < 0 && (xid[w] < 0 || !(chosen & mask(xid[w]))))
              op |= mask(i);
          }
        }
      }
    }
    for (U v = (mask(nx) - 1) & ~chosen; v; v &= v - 1) {
      int k = f(v);
      if (Xspace[k] & ~chosen)
        op |= Xadj[k];
    }
    return op;
  }
  bool possible(int i, U a, U b) const {
    U x = used[i];
    return (a & x) && (b & x) && ((a | b) & x) == x;
  }
  bool hall(int n, U *w) const {
    U seen = 0;
    for (int j = 0; j < n; j++) {
      if (!w[j])
        return false;
      seen |= w[j];
    }
    if (pc(seen) < n)
      return false;
    for (int j = 0; j < n; j++) {
      U t = w[j];
      if (pc(t) == 1)
        for (int k = 0; k < n; k++)
          if (j != k && !(w[k] &= ~t))
            return false;
    }
    return true;
  }
  int stages = 0;
  unsigned visited = 0;
  void count(int k) {
    visited |= 1u << k;
    nstage[k]++;
  }
  U used[9];
  int where[9];
  U chosen, HQ, op, dom[101], pp[55];
  bool ppbuilt;
  void buildPP() {
    ppbuilt = true;
    for (U w = op; w; w &= w - 1) {
      int i = f(w);
      U a = 0;
      for (int d : ways) {
        int u = site[i] + d;
        if (id[u] >= 0 || (xid[u] >= 0 && (chosen & mask(xid[u]))))
          continue;
        for (int e : ways)
          if (e != -d) {
            int v = u + e;
            if (id[v] >= 0 || (xid[v] >= 0 && (chosen & mask(xid[v]))))
              continue;
            for (int t : ways)
              if (id[v + t] >= 0)
                a |= mask(id[v + t]);
          }
      }
      pp[i] = a;
    }
  }
  inline U three(U a) {
    U total = 0;
    for (; a; a &= a - 1)
      total |= pp[f(a)];
    return total;
  }
  bool full = false;
  void finish(U plain, U hp);
  void test(U plain) {
    count(4);
    U hp = ALL ^ plain ^ HQ;
    U single = op & HQ;
    U hpNear = near(hp);
    if (!(hp & hpNear))
      return;
    U nq = near(HQ);
    if (pc(hp & he & nq) < 2 || !(hp & ho & nq) || !(HQ & nq))
      return;
    if (!ppbuilt)
      buildPP();
    if (!(three(hp & ho & hpNear) & hp & he & nq))
      return;
    if (!(three(single & he) & hp & ho & near(plain)))
      return;
    count(5);
    U shortMid = plain & ho & path2(hp, HQ);
    if (pc(shortMid) < 2)
      return;
    U shortNear = near(shortMid) & he;
    if (pc(hp & shortNear) < 2 || pc(HQ & shortNear) < 2)
      return;
    if (!(nq & plain & he))
      return;
    count(6);
    U longPossible = near(plain & near(plain));
    if (pc(hp & ho & longPossible) < 3 || pc(HQ & ho & longPossible) < 4 ||
        pc(HQ & he & longPossible) < 3)
      return;
    U edge2 = plain & two(plain); // each of 5 long runs needs length >=3
    if (pc(edge2) < 14)
      return;
    U lng = near(plain & near(edge2));
    if (pc(hp & ho & lng) < 3 || pc(HQ & ho & lng) < 4 || pc(HQ & he & lng) < 3)
      return;
    if ((hp & ho & ~(lng | hpNear | nq)) || (hp & he & ~(shortNear | hpNear | nq)))
      return;
    count(7);
    U vert = HQ & nq, end = HQ & near(plain), left = HQ & hpNear, L = HQ & lng, sh = HQ & shortNear;
    U odd[4] = {}, even[5] = {};
    for (int j = 0; j < 4; j++) {
      if (possible(j, sh, L))
        odd[0] |= mask(j);
      if (possible(j, L, left))
        odd[1] |= mask(j);
      if (possible(j, L, vert))
        odd[2] |= mask(j);
      if (possible(j, single, sh))
        odd[3] |= mask(j);
    }
    if (!hall(4, odd))
      return;
    count(8);
    for (int j = 4; j < 9; j++) {
      if (possible(j, single, left))
        even[0] |= mask(j);
      if (possible(j, left, L))
        even[1] |= mask(j);
      if (possible(j, L, L))
        even[2] |= mask(j);
      if (possible(j, vert, L))
        even[3] |= mask(j);
      if (possible(j, single, end))
        even[4] |= mask(j);
    }
    if (!hall(5, even))
      return;
    count(9);
    finish(plain, hp);
  }
  void chooseP(U plain, U cand, int left, int right) {
    if (left > 0) {
      U v = cand & ho;
      for (; pc(v) >= left; v &= v - 1)
        chooseP(plain | low(v), (v & (v - 1)) | (cand & he), left - 1, right);
    } else if (right > 0) {
      for (U v = cand & he; pc(v) >= right; v &= v - 1)
        chooseP(plain | low(v), v & (v - 1), 0, right - 1);
    } else
      test(plain);
  }
  void assignQ(U z, U h) {
    if (ALL & ~(h | pool[0] | pool[1]))
      return;
    U covered = 0;
    for (int j = 0; j < 9; j++) {
      covered |= marked[j];
      demand[j] = marked[j];
    }
    if (covered != 511 || !hall(9, demand))
      return;
    ppbuilt = false;
    built = false;
    count(1);
    chosen = z;
    HQ = h;
    op = ordinary(z);
    if (pc(h & op & ho) < 2 || !(h & op & he) || (isol & ~(h & op)))
      return;
    count(2);
    U fixed = ALL & ~(h | (op & pool[1]));
    if (fixed & ~pool[0])
      return;
    int left = 13 - pc(fixed & ho), right = 14 - pc(fixed & he);
    if (min(left, right) < 0 || fixed & deg1 & ho || pc(fixed & deg1) > 1)
      return;
    count(3);
    U v = op & pool[0] & ~(h | isol | (deg1 & ho) | fixed);
    chooseP(fixed, v, left, right);
  }
  void chooseQ(int k, int a, int b, U z, U h) {
    if (a < 0 || b < 0 || a > rem[k][0] || b > rem[k][1])
      return;
    if (!a && !b) {
      assignQ(z, h);
      return;
    }
    auto &q = C[k];
    int index = q.color ? 9 - b : 4 - a;
    if ((q.color ? b : a) > 0)
      for (int t = 0; t < q.n; t++) {
        U p = q.pair[t];
        if (!(p & h)) {
          used[index] = p;
          where[index] = k;
          marked[index] = qmap[k][t];
          chooseQ(k + 1, a - (q.color == 0), b - (q.color == 1), z | mask(k), h | p);
        }
      }
    chooseQ(k + 1, a, b, z, h);
  }
  void solve() {
    visited = 0;
    count(0);
    chooseQ(0, 4, 5, 0, 0);
    for (int i = 0; i < 30; i++)
      nboard[i] += (visited >> i) & 1;
  }
};
// Called once for each placement of interior/ordinary/Q-bound H classes.
const string SEQ = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHH"
                   "HHHHPPHPHHHPPPPPPHPHH";
struct Labels {
  int number[55], role[55],
      diff[56]; // H only, 0-based index of array, 1-based position in original
  Labels() {
    string z = SEQ;
    for (int j = 1; j < 99; j++)
      if (SEQ.substr(j - 1, 3) == "HPH")
        z[j] = 'Q';
    int k = 0;
    for (int j = 0; j < 100; j++)
      if (z[j] == 'H') {
        number[k] = j + 1;
        diff[k] = k ? j + 1 - number[k - 1] : 0;
        role[k] = (z[j - 1] == 'Q' || z[j + 1] == 'Q') * 2 + (z[j - 1] == 'P' || z[j + 1] == 'P');
        k++;
      }
    diff[k] = 0;
    assert(k == 55);
  }
} labels;
inline int mat[56], qpos[56];
inline U adjgap[13][56];
inline int forb[SZ] = {}, version = 0;
void build_gap(Board &b) {
  using V = vf::V;
  V h = b.hv;
  alignas(64) R row[32] = {};
  for (U q = b.chosen; q; q &= q - 1) {
    int s = b.C[f(q)].pos;
    row[s / 32 - 2] |= 1 << (s % 32 - 4);
  }
  V vacancy = ~(h | _mm512_load_si512(row));
  alignas(64) U masks[8];
  _mm512_store_si512(masks, h);
  int offsets[8], last = 0;
  for (int i = 0; i < 8; i++) {
    offsets[i] = last;
    last += pc(masks[i]);
  }
  auto compress = [&](V v) {
    alignas(64) U parts[8];
    _mm512_store_si512(parts, v);
    U z = 0;
    for (int i = 1; i < 6; i++)
      z |= _pext_u64(parts[i], masks[i]) << offsets[i];
    return z;
  };
  memset(row, 0, sizeof row);
  for (U v = b.op; v; v &= v - 1) {
    int i = f(v), s = b.site[i];
    row[s / 32 - 2] = 1 << (s % 32 - 4);
    V a = _mm512_load_si512(row);
    row[s / 32 - 2] = 0;
    for (int d = 1; d <= 12; d++) {
      a = vf::adj(a);
      if (d == 3 || d == 5 || d == 6 || d == 7 || d == 12)
        adjgap[d][i] = compress(a);
      a &= vacancy;
    }
  }
}
inline U follow(Board &b, int dist, U a) {
  if (dist == 1)
    return b.near(a);
  U r = 0;
  if (dist == 2) {
    for (; a; a &= a - 1)
      r |= mask(mat[f(a)]);
  } else {
    for (; a; a &= a - 1)
      r |= adjgap[dist][f(a)];
  }
  return r;
}
inline bool updated(Board &b, U *d, int init) {
  const auto &l = labels;
  if (!init)
    for (int j = 1; j < 55; j++) {
      if (l.diff[j] > 2)
        continue;
      if (!(d[j] &= follow(b, l.diff[j], d[j - 1])))
        return false;
    }
  for (int j = 53; j >= 0; j--) {
    if (!init && l.diff[j + 1] > 2)
      continue;
    U m = follow(b, l.diff[j + 1], d[j + 1]);
    if (!(d[j] &= m))
      return false;
    if (j > 0 && l.diff[j] == 1 && l.diff[j + 1] == 1) {
      if (!(d[j] &= b.path2(d[j - 1], d[j + 1])))
        return false;
    }
  }
  U total = d[0];
  for (int j = 1; j < 55; j++) {
    if (!init && l.diff[j] > 2) {
      total |= d[j];
      continue;
    }
    if (!(d[j] &= follow(b, l.diff[j], d[j - 1])))
      return false;
    total |= d[j];
  }
  return total == ALL;
}
inline bool tight(Board &b, U *d, bool loop) {
  const auto &l = labels;
  for (int passes = 0; passes < (loop ? 20 : 2); passes++) {
    U single = 0, all = 0, doubleton = 0;
    for (int j = 0; j < 55; j++) {
      if (!d[j])
        return false;
      if (pc(d[j]) == 1) {
        if (single & d[j])
          return false;
        single |= d[j];
      }
      doubleton |= d[j] & all;
      all |= d[j];
    }
    if (all != ALL)
      return false;
    U forced = ALL ^ doubleton;
    bool changed = false;
    for (int j = 0; j < 55; j++) {
      U r = d[j];
      if (pc(r) == 1)
        continue;
      if (r & forced) {
        r &= forced;
        if (pc(r) != 1)
          return false;
      }
      r &= ~single;
      if (!r)
        return false;
      if (r != d[j]) {
        changed = true;
        d[j] = r;
      }
    }
    if (!changed)
      return true;
    if (!updated(b, d, 1))
      return false;
  }
  return true;
}
void solve_final(Board &b, U *d);
void Board::finish(U pl, U hp) {
  for (int i = 0; i < 9; i++) {
    int u = f(used[i]), v = f(used[i] & (used[i] - 1));
    mat[u] = v;
    mat[v] = u;
    qpos[u] = qpos[v] = C[where[i]].pos;
  }
  U types[4] = {pl, hp, HQ, HQ & op};
  for (int i = 0; i < 55; i++) {
    int j = labels.number[i], t = labels.role[i];
    dom[i] = types[t] & (j % 2 ? ho : he) & allow[i];
  }
  if (!updated(*this, dom, 0))
    return;
  count(10);
  if (!built) {
    build_gap(*this);
    built = true;
  }
  if (!updated(*this, dom, 1))
    return;
  count(11);
  if (!tight(*this, dom, true))
    return;
  count(12);
  solve_final(*this, dom);
}

int at[101];
bool occ[SZ];
static const int gaplist[][2] = {{33, 36}, {83, 86}, {27, 32}, {10, 16},
                                 {90, 97}, {65, 77}, {7, 0}};
int dist1(int x, int y) { return abs(x / 32 - y / 32) + abs(x % 32 - y % 32); }
bool gaps(int k, int i) {
  if (k == 7)
    return true;
  int end = gaplist[k][1], step = end ? 1 : -1;
  if (i + step == end) {
    if (end && dist1(at[i], at[end]) != 1)
      return false;
    return k == 6 || gaps(k + 1, gaplist[k + 1][0]);
  }
  for (int d : ways) {
    int t = at[i] + d;
    if (t < 0 || t >= 1024 || occ[t] || dist1(at[i], t) != 1)
      continue;
    if (end && dist1(t, at[end]) > end - i - 1)
      continue;
    occ[t] = 1;
    at[i + step] = t;
    if (gaps(k, i + step))
      return true;
    occ[t] = 0;
  }
  return false;
}
void solve_final(Board &b, U *d) {
  int next = -1, n = 99;
  for (int k = 0; k < 55; k++) {
    int j = pc(d[k]);
    if (j > 1 && j < n)
      next = k, n = j;
  }
  if (next != -1) {
    for (U a = d[next]; a; a &= a - 1) {
      U v[55];
      memcpy(v, d, sizeof v);
      v[next] = low(a);
      if (updated(b, v, 1) && tight(b, v, true))
        solve_final(b, v);
    }
    return;
  }
  U all = 0;
  for (int j = 0; j < 55; j++) {
    if (!d[j] || (d[j] & all))
      return;
    all |= d[j];
    at[labels.number[j]] = b.site[f(d[j])];
    if (labels.diff[j] == 2)
      at[labels.number[j] - 1] = qpos[f(d[j])];
  }
  b.count(13);
  cout << "PLACED";
  for (int i = 1; i <= 100; i++)
    if (SEQ[i - 1] == 'H' || (i >= 2 && i < 100 && SEQ[i - 2] == 'H' && SEQ[i] == 'H'))
      cout << " " << at[i];
  cout << endl;
  memset(occ, 0, sizeof occ);
  for (int i = 1; i <= 100; i++)
    if (SEQ[i - 1] == 'H' || (i >= 2 && i < 100 && SEQ[i - 2] == 'H' && SEQ[i] == 'H'))
      occ[at[i]] = 1;
  if (!gaps(0, 33))
    return;
  b.count(14);
  string steps;
  for (int i = 2; i <= 100; i++) {
    int m = at[i] - at[i - 1];
    assert(abs(m) == 1 || abs(m) == 32);
    steps += m == 1 ? 'R' : m == -1 ? 'L' : m == 32 ? 'U' : 'D';
  }
  cout << "WALK " << steps << endl;
  if (getenv("STOPWHENFOUND"))
    exit(0);
}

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

#include <array>
#include <immintrin.h>
namespace small {
using V = __m256i;
constexpr std::array<short, 16> offsets(int j) {
  std::array<short, 16> s{};
  for (int i = 0; i < 16; i++)
    s[i] = (i + j) & 15;
  return s;
}
alignas(64) static constexpr auto neg = offsets(-1);
alignas(64) static constexpr auto pos = offsets(1);
static inline V north(V a) {
  return _mm256_permutexvar_epi16(_mm256_load_si256((const V *)neg.data()), a);
}
static inline V south(V a) {
  return _mm256_permutexvar_epi16(_mm256_load_si256((const V *)pos.data()), a);
}
static inline V east(V a) { return _mm256_slli_epi16(a, 1); }
static inline V west(V a) { return _mm256_srli_epi16(a, 1); }
static inline V adj(V a) { return east(a) | west(a) | north(a) | south(a); }
static inline V two(V a) {
  V e = east(a), w = west(a), n = north(a), s = south(a);
  return (e & w) | (n & s) | ((e | w) & (n | s));
}
static inline V meet(V a, V b) { return adj(a) & adj(b) & two(a | b); }
static inline bool any(V a) { return _mm256_test_epi64_mask(a, a); }
static inline int cnt(V a) {
  V s = _mm256_popcnt_epi64(a);
  __m128i m = _mm_add_epi64(_mm256_castsi256_si128(s), _mm256_extracti128_si256(s, 1));
  return _mm_cvtsi128_si64(m) + _mm_extract_epi64(m, 1);
}
static inline V triple(V a) {
  V e = east(a), w = west(a), n = north(a), s = south(a);
  return (e & w & (n | s)) | (n & s & (e | w));
}
static inline V all4(V a) { return east(a) & west(a) & north(a) & south(a); }
static inline V mask(bool a) { return _mm256_set1_epi32(-int(a)); }
static long long stage[32];
static V saved[64], required;
#define PROG(j) stage[j]++
static inline V chess(bool phase) { return _mm256_set1_epi32(phase ? 0x5555aaaa : 0xaaaa5555); }
static inline V prop(V a, V f, int gap) {
  for (int i = 0; i < gap; i++)
    a = f & adj(a);
  return adj(a);
}
static inline bool narrow(V h, V odd, int xo, int xe, int so, int se) {
  PROG(0);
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
  PROG(1);
  V tri = triple(rigid) & ~h;
  V quad = all4(rigid) & ~h;
  int ro = so - cnt(tri & ~odd) - cnt(quad & ~odd);
  int re = se - cnt(tri & odd) - cnt(quad & odd);
  if (ro < 0 || re < 0)
    return false;
  PROG(2);
  V sat = (odd & mask(!re)) | (~odd & mask(!ro));
  V doub = two(rigid) & ~h & sat;
  V tight = (odd & mask(co + 2 > 2 * xo)) | (~odd & mask(ce + 2 > 2 * xe));
  V comp = (odd & mask(co == 2 * xo)) | (~odd & mask(ce == 2 * xe));
  V q = (x & (fixed | (~adj(conflict) & tight) | (~two(conflict) & comp))) | doub;
  V occupied = q & ~y;
  if (any(h & two(occupied)))
    return false;
  PROG(3);
  V freq = (odd & mask(xe < 2)) | (~odd & mask(xo < 2));
  V locked = h & adj(occupied);
  V force = locked | (h & adj(doub) & rigid & ~adj(tri)) | (conflict & freq);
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
  PROG(4);
  auto qmeet = [&](V a, V b) {
    return (occupied & meet(a, b)) | (~occupied & meet(a & ~locked, b & ~locked));
  };
  V role = hq | single;
  V blocked = h & ~(hp | plain);
  V oddneed = mask(cnt(blocked & odd) >= 10) & odd;
  V evenneed = mask(cnt(blocked & ~odd) >= 8) & ~odd;
  V deny = (oddneed | evenneed) & ~blocked;
  hq &= ~deny;
  single &= ~deny;
  V xx = x & two(hq | single);
  if (cnt(xx & odd) < 4 || cnt(xx & ~odd) < 5 || any(q & ~xx))
    return false;
  x = xx;
  V mid = plain & odd & meet(hp, hq);
  if (cnt(mid) < 2 || cnt(single & odd) < 2 || !any(single & ~odd))
    return false;
  PROG(5);
  V deep = plain & two(plain);
  V npl = plain & adj(deep);
  V lng = adj(npl);
  V ph = hp & odd & lng, lh = hq & lng;
  V h86 = single & prop(ph, step, 2);
  V h88 = hq & adj(mid);
  V q87 = x & odd & ~doub & qmeet(h86, h88);
  if (!any(q87))
    return false;
  PROG(6);
  V h36 = hp & ~odd & prop(hp & adj(hp), step, 2);
  V q38 = x & ~odd & qmeet(hq & adj(h36), lh);
  if (!any(q38))
    return false;
  PROG(7);
  V h37 = hq & adj(q38);
  h36 &= adj(h37);
  V h33 = hp & adj(hp) & prop(h36, step, 2) & odd;
  V h32 = hp & adj(h33);
  if (!any(h33) || cnt(h32 | h36) < 2 || cnt(deep) < 14 || cnt(ph) < 3)
    return false;
  PROG(8);
  h86 &= adj(q87);
  V h83 = ph & prop(h86, step, 2);
  h88 &= adj(q87);
  V h89 = mid & meet(h88, hp);
  V q19 = x & odd & qmeet(hq & adj(mid), lh);
  V h18 = hq & adj(q19) & adj(mid);
  V h17 = mid & meet(h18, hp);
  if (!any(h83) || !any(h17) || !any(h89) || cnt(h17 | h89) < 2 || cnt(h18 | h88) < 2)
    return false;
  PROG(9);
  V q8 = x & ~odd & ~doub & qmeet(single, hq & adj(hp));
  V h7 = single & adj(q8);
  V h9 = hq & adj(q8);
  V h10 = hp & adj(h9);
  V h16 = hp & adj(h17);
  V h90 = hp & adj(h89);
  if (cnt(h10 | h16 | h32 | h36 | h90) < 5 || !(any(h10) && any(h16) && any(h90)))
    return false;
  PROG(10);
  V q25 = x & odd & qmeet(lh, hq & adj(hp));
  V h26 = hq & adj(q25);
  V h27 = hp & adj(h26);
  if (!any(h27) || cnt(h33 | h27 | ph) < 5)
    return false;
  V q44 = x & ~odd & qmeet(lh, lh);
  V q55 = x & qmeet(lh, hq & adj(hq));
  V duel = hq & adj(q55);
  q55 &= qmeet(lh, duel & adj(duel));
  V q98 = x & ~odd & ~doub & qmeet(single, hq & adj(plain));
  if (!any(q44) || !any(q98) || !any(q55 & odd) || !any(q55 & ~odd))
    return false;
  if (cnt(q87 | q19 | q25 | (q55 & odd)) < 4 || cnt(q8 | q38 | q44 | q98 | (q55 & ~odd)) < 5)
    return false;
  if (any(q & ~(q8 | q19 | q25 | q38 | q44 | q55 | q87 | q98)))
    return false;
  PROG(11);
  V h97 = single & adj(q98), h99 = hq & adj(q98), h100 = plain & adj(h99);
  V evenP = h10 | h16 | h32 | h36 | h90;
  V oddP = h33 | h27 | ph;
  V pqc = h7 | h86 | h97 | h9 | h18 | h26 | h37 | h88 | h99 | lh | duel;
  V region = q8 | q19 | q25 | q38 | q44 | q55 | q87 | q98;
  V near2 = region & ~y;
  V bad = two(near2) & h;
  if (cnt(pqc & odd) < 10 || cnt(pqc & ~odd) < 8 || cnt(lh & odd) < 4 || cnt(lh & ~odd) < 3)
    return false;
  V mustH = h & ~(evenP | oddP | pqc);
  if (cnt(mustH & odd) > 13 || cnt(mustH & ~odd) > 14)
    return false;
  if (cnt(bad & odd) > 2 * (cnt(region & ~odd) - 5) ||
      cnt(bad & ~odd) > 2 * (cnt(region & odd) - 4))
    return false;
  V nr = npl & meet(lh | ph, deep);
  if (cnt(nr) < 10)
    return false;
  lh &= adj(nr);
  ph &= adj(nr);
  h83 &= ph;
  if (any(h & ~(h7 | h86 | h97 | h9 | h18 | h26 | h37 | h88 | h99 | lh | duel | h10 | h16 | h27 |
                h32 | h33 | h36 | ph | h90 | deep | nr | h17 | h89 | h100)))
    return false;
  PROG(12);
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
  values[0] &= odd;
  values[1] &= prop(values[0], step, 0) & two(values[0] | values[2]);
  values[2] &= prop(values[1], step, 0) & two(values[1] | values[3]);
  values[3] &= prop(values[2], step, 0);
  values[4] &= prop(values[3], step, 5);
  values[5] &= prop(values[4], step, 0) & two(values[4] | values[6]);
  values[6] &= prop(values[5], step, 0) & two(values[5] | values[7]);
  values[7] &= prop(values[6], step, 0) & two(values[6] | values[8]);
  if (!any(values[7]))
    return false;
  values[8] &= prop(values[7], step, 0) & two(values[7] | values[9]);
  values[9] &= prop(values[8], step, 0) & two(values[8] | values[10]);
  values[10] &= prop(values[9], step, 0) & two(values[9] | values[11]);
  values[11] &= prop(values[10], step, 0) & two(values[10] | values[12]);
  values[12] &= prop(values[11], step, 0) & two(values[11] | values[13]);
  values[13] &= prop(values[12], step, 0) & two(values[12] | values[14]);
  values[14] &= prop(values[13], step, 0) & two(values[13] | values[15]);
  values[15] &= prop(values[14], step, 0);
  values[16] &= prop(values[15], step, 4);
  values[17] &= prop(values[16], step, 0);
  if (!any(values[17]))
    return false;
  values[18] &= prop(values[17], step, 2);
  values[19] &= prop(values[18], step, 0) & two(values[18] | values[20]);
  values[20] &= prop(values[19], step, 0) & two(values[19] | values[21]);
  if (!any(values[20]))
    return false;
  values[21] &= prop(values[20], step, 0) & two(values[20] | values[22]);
  values[22] &= prop(values[21], step, 0) & two(values[21] | values[23]);
  values[23] &= prop(values[22], step, 0) & two(values[22] | values[24]);
  values[24] &= prop(values[23], step, 0) & two(values[23] | values[25]);
  values[25] &= prop(values[24], step, 0) & two(values[24] | values[26]);
  values[26] &= prop(values[25], step, 0) & two(values[25] | values[27]);
  values[27] &= prop(values[26], step, 0) & two(values[26] | values[28]);
  values[28] &= prop(values[27], step, 0) & two(values[27] | values[29]);
  values[29] &= prop(values[28], step, 0) & two(values[28] | values[30]);
  values[30] &= prop(values[29], step, 0) & two(values[29] | values[31]);
  values[31] &= prop(values[30], step, 0) & two(values[30] | values[32]);
  values[32] &= prop(values[31], step, 0) & two(values[31] | values[33]);
  values[33] &= prop(values[32], step, 0) & two(values[32] | values[34]);
  values[34] &= prop(values[33], step, 0) & two(values[33] | values[35]);
  values[35] &= prop(values[34], step, 0) & two(values[34] | values[36]);
  values[36] &= prop(values[35], step, 0) & two(values[35] | values[37]);
  if (!any(values[36]))
    return false;
  values[37] &= prop(values[36], step, 0) & two(values[36] | values[38]);
  values[38] &= prop(values[37], step, 0) & two(values[37] | values[39]);
  values[39] &= prop(values[38], step, 0) & two(values[38] | values[40]);
  values[40] &= prop(values[39], step, 0) & two(values[39] | values[41]);
  values[41] &= prop(values[40], step, 0) & two(values[40] | values[42]);
  values[42] &= prop(values[41], step, 0) & two(values[41] | values[43]);
  values[43] &= prop(values[42], step, 0) & two(values[42] | values[44]);
  values[44] &= prop(values[43], step, 0) & two(values[43] | values[45]);
  values[45] &= prop(values[44], step, 0) & two(values[44] | values[46]);
  values[46] &= prop(values[45], step, 0) & two(values[45] | values[47]);
  values[47] &= prop(values[46], step, 0);
  if (!any(values[47]))
    return false;
  values[48] &= prop(values[47], step, 11);
  values[49] &= prop(values[48], step, 0) & two(values[48] | values[50]);
  values[50] &= prop(values[49], step, 0) & two(values[49] | values[51]);
  values[51] &= prop(values[50], step, 0) & two(values[50] | values[52]);
  values[52] &= prop(values[51], step, 0) & two(values[51] | values[53]);
  values[53] &= prop(values[52], step, 0) & two(values[52] | values[54]);
  values[54] &= prop(values[53], step, 0);
  values[55] &= prop(values[54], step, 2);
  if (!any(values[55]))
    return false;
  values[56] &= prop(values[55], step, 0) & two(values[55] | values[57]);
  values[57] &= prop(values[56], step, 0) & two(values[56] | values[58]);
  values[58] &= prop(values[57], step, 0) & two(values[57] | values[59]);
  values[59] &= prop(values[58], step, 0);
  if (!any(values[59]))
    return false;
  values[60] &= prop(values[59], step, 6);
  values[61] &= prop(values[60], step, 0) & two(values[60] | values[62]);
  values[62] &= prop(values[61], step, 0) & two(values[61] | values[63]);
  values[63] &= prop(values[62], step, 0);
  if (!any(values[63]))
    return false;
  PROG(13);
  V cover = values[63];
  values[62] &= prop(values[63], step, 0) & two(values[61] | values[63]);
  cover |= values[62];
  values[61] &= prop(values[62], step, 0) & two(values[60] | values[62]);
  cover |= values[61];
  values[60] &= prop(values[61], step, 0);
  cover |= values[60];
  values[59] &= prop(values[60], step, 6);
  cover |= values[59];
  values[58] &= prop(values[59], step, 0) & two(values[57] | values[59]);
  cover |= values[58];
  values[57] &= prop(values[58], step, 0) & two(values[56] | values[58]);
  cover |= values[57];
  values[56] &= prop(values[57], step, 0) & two(values[55] | values[57]);
  cover |= values[56];
  values[55] &= prop(values[56], step, 0);
  cover |= values[55];
  values[54] &= prop(values[55], step, 2);
  cover |= values[54];
  values[53] &= prop(values[54], step, 0) & two(values[52] | values[54]);
  cover |= values[53];
  values[52] &= prop(values[53], step, 0) & two(values[51] | values[53]);
  cover |= values[52];
  values[51] &= prop(values[52], step, 0) & two(values[50] | values[52]);
  cover |= values[51];
  values[50] &= prop(values[51], step, 0) & two(values[49] | values[51]);
  cover |= values[50];
  values[49] &= prop(values[50], step, 0) & two(values[48] | values[50]);
  cover |= values[49];
  values[48] &= prop(values[49], step, 0);
  cover |= values[48];
  values[47] &= prop(values[48], step, 11);
  cover |= values[47];
  if (!any(values[47]))
    return false;
  values[46] &= prop(values[47], step, 0) & two(values[45] | values[47]);
  cover |= values[46];
  values[45] &= prop(values[46], step, 0) & two(values[44] | values[46]);
  cover |= values[45];
  values[44] &= prop(values[45], step, 0) & two(values[43] | values[45]);
  cover |= values[44];
  values[43] &= prop(values[44], step, 0) & two(values[42] | values[44]);
  cover |= values[43];
  values[42] &= prop(values[43], step, 0) & two(values[41] | values[43]);
  cover |= values[42];
  values[41] &= prop(values[42], step, 0) & two(values[40] | values[42]);
  cover |= values[41];
  values[40] &= prop(values[41], step, 0) & two(values[39] | values[41]);
  cover |= values[40];
  values[39] &= prop(values[40], step, 0) & two(values[38] | values[40]);
  cover |= values[39];
  values[38] &= prop(values[39], step, 0) & two(values[37] | values[39]);
  cover |= values[38];
  values[37] &= prop(values[38], step, 0) & two(values[36] | values[38]);
  cover |= values[37];
  values[36] &= prop(values[37], step, 0) & two(values[35] | values[37]);
  cover |= values[36];
  values[35] &= prop(values[36], step, 0) & two(values[34] | values[36]);
  cover |= values[35];
  values[34] &= prop(values[35], step, 0) & two(values[33] | values[35]);
  cover |= values[34];
  values[33] &= prop(values[34], step, 0) & two(values[32] | values[34]);
  cover |= values[33];
  values[32] &= prop(values[33], step, 0) & two(values[31] | values[33]);
  cover |= values[32];
  values[31] &= prop(values[32], step, 0) & two(values[30] | values[32]);
  cover |= values[31];
  values[30] &= prop(values[31], step, 0) & two(values[29] | values[31]);
  cover |= values[30];
  values[29] &= prop(values[30], step, 0) & two(values[28] | values[30]);
  cover |= values[29];
  values[28] &= prop(values[29], step, 0) & two(values[27] | values[29]);
  cover |= values[28];
  values[27] &= prop(values[28], step, 0) & two(values[26] | values[28]);
  cover |= values[27];
  values[26] &= prop(values[27], step, 0) & two(values[25] | values[27]);
  cover |= values[26];
  values[25] &= prop(values[26], step, 0) & two(values[24] | values[26]);
  cover |= values[25];
  values[24] &= prop(values[25], step, 0) & two(values[23] | values[25]);
  cover |= values[24];
  values[23] &= prop(values[24], step, 0) & two(values[22] | values[24]);
  cover |= values[23];
  values[22] &= prop(values[23], step, 0) & two(values[21] | values[23]);
  cover |= values[22];
  values[21] &= prop(values[22], step, 0) & two(values[20] | values[22]);
  cover |= values[21];
  values[20] &= prop(values[21], step, 0) & two(values[19] | values[21]);
  cover |= values[20];
  if (!any(values[20]))
    return false;
  values[19] &= prop(values[20], step, 0) & two(values[18] | values[20]);
  cover |= values[19];
  values[18] &= prop(values[19], step, 0);
  cover |= values[18];
  values[17] &= prop(values[18], step, 2);
  cover |= values[17];
  values[16] &= prop(values[17], step, 0);
  cover |= values[16];
  values[15] &= prop(values[16], step, 4);
  cover |= values[15];
  values[14] &= prop(values[15], step, 0) & two(values[13] | values[15]);
  cover |= values[14];
  values[13] &= prop(values[14], step, 0) & two(values[12] | values[14]);
  cover |= values[13];
  values[12] &= prop(values[13], step, 0) & two(values[11] | values[13]);
  cover |= values[12];
  values[11] &= prop(values[12], step, 0) & two(values[10] | values[12]);
  cover |= values[11];
  values[10] &= prop(values[11], step, 0) & two(values[9] | values[11]);
  cover |= values[10];
  values[9] &= prop(values[10], step, 0) & two(values[8] | values[10]);
  cover |= values[9];
  values[8] &= prop(values[9], step, 0) & two(values[7] | values[9]);
  cover |= values[8];
  values[7] &= prop(values[8], step, 0) & two(values[6] | values[8]);
  cover |= values[7];
  values[6] &= prop(values[7], step, 0) & two(values[5] | values[7]);
  cover |= values[6];
  values[5] &= prop(values[6], step, 0) & two(values[4] | values[6]);
  cover |= values[5];
  values[4] &= prop(values[5], step, 0);
  cover |= values[4];
  values[3] &= prop(values[4], step, 5);
  cover |= values[3];
  values[2] &= prop(values[3], step, 0) & two(values[1] | values[3]);
  cover |= values[2];
  values[1] &= prop(values[2], step, 0) & two(values[0] | values[2]);
  cover |= values[1];
  values[0] &= prop(values[1], step, 0);
  cover |= values[0];
  if (!any(values[0]))
    return false;
  if (any((h | q) & ~cover))
    return false;
  PROG(14);
  constexpr unsigned char kind[] = {3, 9, 2, 6, 6, 0, 7, 4, 7, 0, 5, 0, 7, 4, 7, 1,
                                    6, 1, 6, 2, 9, 2, 5, 0, 5, 2, 9, 2, 5, 0, 5, 0,
                                    5, 0, 5, 0, 7, 4, 7, 2, 9, 2, 5, 0, 5, 0, 5, 1,
                                    1, 5, 0, 5, 0, 5, 1, 8, 4, 7, 0, 6, 3, 9, 2, 5};
  constexpr int needed[] = {13, 5, 8, 2, 4, 14, 5, 7, 1, 5};
  for (int rep = 0; rep < 4; rep++) {
    V multi = {}, all = {}, unit = {}, pool[10] = {};
    U singles = 0;
    for (int i = 0; i < 64; i++) {
      V a = values[i];
      pool[kind[i]] |= a;
      multi |= all & a;
      all |= a;
      if (cnt(a) == 1) {
        if (any(unit & a))
          return false;
        unit |= a;
        singles |= 1ull << i;
      }
    }
    for (int i = 0; i < 10; i++)
      if (cnt(pool[i]) < needed[i])
        return false;
    if (any((h | q) & ~all))
      return false;
    PROG(15 + rep * 2);
    V unique = (h | q) & ~multi;
    bool stats = false;
    for (int i = 0; i < 64; i++)
      if (!(singles >> i & 1)) {
        V a = values[i] & ~unit;
        if (any(a & unique)) {
          a &= unique;
          if (cnt(a) > 1)
            return false;
        }
        if (!any(a))
          return false;
        stats |= any(a ^ values[i]);
        values[i] = a;
      }
    PROG(16 + rep * 2);
    if (!stats && rep >= 1)
      break;
    for (int i = 1; i < 64; i++) {
      V a = prop(values[i - 1], step, spaces[i]);
      if (i < 63 && !spaces[i] && !spaces[i + 1])
        a &= two(values[i - 1] | values[i + 1]);
      values[i] &= a;
      if (!any(values[i]))
        return false;
    }
    for (int i = 62; i >= 0; i--) {
      V a = prop(values[i + 1], step, spaces[i + 1]);
      if (i > 0 && !spaces[i] && !spaces[i + 1])
        a &= two(values[i - 1] | values[i + 1]);
      values[i] &= a;
      if (!any(values[i]))
        return false;
    }
  }
  PROG(23);
  memcpy(saved, values, sizeof saved);
  required = q;
  return true;
}
#undef PROG
} // namespace small

// Domains of the 64 H or Q positions. Consecutive entries are separated
// by gap[i] ordinary P, computed from the actual word.
namespace sd {
using namespace small;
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
  _mm256_store_si256((V *)word, a);
  int j = __builtin_ctz(_mm256_test_epi64_mask(a, a));
  return _mm256_maskz_set1_epi64(1u << j, word[j] & -word[j]);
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
        if (small::any(unit & d[i]))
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
    if (small::any(must & ~seen))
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
        if (small::any(only & u)) {
          u &= only;
          if (cnt(u) > 1)
            return false;
        }
        changed |= small::any(u ^ d[i]);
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
        if (!small::any(u))
          return false;
        changed |= small::any(u ^ d[i]);
        d[i] = u;
      }
    }
    if (!changed)
      break;
  }
  if (pick < 0)
    return true;
  V a = d[pick];
  while (small::any(a)) {
    Domains branch = w;
    V z = first(a);
    branch.d[pick] = z;
    if (solve(branch, must))
      return true;
    a ^= z;
  }
  return false;
}
} // namespace sd

static inline bool filter16(vf::V h, int xo, int xe, int so, int se) {
  small::V t = _mm512_castsi512_si256(h) | _mm512_extracti64x4_epi64(h, 1);
  if (!small::narrow(t, small::chess(0), xo, xe, so, se))
    return false;
  sd::Domains d;
  memcpy(d.d, small::saved, sizeof small::saved);
  return sd::solve(d, t | small::required);
}

#undef main

using namespace vf;
struct Piece {
  R r[10];
  unsigned char width, height;
  R cap;
};
struct Span {
  int off, len;
};
struct Group {
  int a, l, b, r;
  unsigned sl;
};
struct Pair {
  int n, m;
  vector<Piece> a, b;
  vector<Span> x, y;
  vector<Group> g;
  Board work;
  ll total = 0, raw = 0, processed = 0;
  int A, E, K;
  void solve(unsigned sl, V h) {
    int xo = sl & 255, xe = (sl >> 8) & 255, so = (sl >> 16) & 255, se = sl >> 24;
    if (!narrow(h, chess(0), xo, xe, so, se))
      return;
    alignas(64) R r[32];
    _mm512_store_si512(r, _mm512_srli_epi16(h, 2));
    distinct::Domains d;
    memcpy(d.d, saved, sizeof saved);
    if (!distinct::solve(d, h | required))
      return;
    if (work.init(r + 4, 20, 0) && work.connect(h))
      work.solve();
  }
  inline V wt(const Piece &p, bool top) {
    V t = _mm512_maskz_loadu_epi16(1023, p.r);
    t = _mm512_slli_epi16(t, 3 - K);
    if (top) {
      alignas(64) static constexpr auto rev = []() {
        array<short, 32> s{};
        for (int i = 0; i < 32; i++)
          s[i] = (13 - i) & 31;
        return s;
      }();
      return _mm512_permutexvar_epi16(_mm512_load_si512(rev.data()), t);
    }
    return _mm512_alignr_epi32(t, t, 9);
  }
  void step(Group z) {
    for (int u = z.a; u < z.a + z.l; u++) {
      Span tx = x[u];
      for (int v = z.b; v < z.b + z.r; v++) {
        Span by = y[v];
        total += ll(tx.len) * by.len;
        for (int i = tx.off; i < tx.off + tx.len; i++) {
          auto &p = a[i];
          V up = wt(p, true);
          for (int j = by.off; j < by.off + by.len; j++) {
            auto &q = b[j];
            int width = max(p.width, q.width);
            if (width > p.height + q.height || width < q.cap || width + p.height + q.height > 22)
              continue;
            raw++;
            V h = up | wt(q, false);
            if (p.height + q.height > 14 ||
                filter16(h, z.sl & 255, (z.sl >> 8) & 255, (z.sl >> 16) & 255, z.sl >> 24))
              solve(z.sl, h);
          }
        }
      }
    }
  }
  template <class T> void recv(vector<T> &v, int k) {
    v.resize(k);
    if (fread(v.data(), sizeof(T), k, stdin) != (size_t)k)
      throw runtime_error("truncated stream");
  }
  bool run() {
    static_assert(sizeof(Piece) == 24);
    int params[5];
    if (fread(params, 4, 5, stdin) != 5)
      return false;
    A = params[0];
    E = params[1];
    K = params[2];
    n = params[3];
    m = params[4];
    recv(a, n);
    recv(b, m);
    total = raw = 0;
    double start = clock();
    while (true) {
      int info[3];
      if (fread(info, 4, 3, stdin) != 3)
        throw runtime_error("short group");
      if (!info[2])
        break;
      recv(x, info[0]);
      recv(y, info[1]);
      recv(g, info[2]);
      for (auto z : g)
        step(z);
    }
    double elapsed = (clock() - start) / CLOCKS_PER_SEC;
    cerr << "task " << A << " " << E << " " << K << " " << total << " " << raw << " cpu " << elapsed
         << " ns " << 1.e9 * elapsed / total << " total " << clock() * 1. / CLOCKS_PER_SEC << "\n";
    cerr << "filters";
    for (int i = 0; i <= 23; i++)
      cerr << " " << small::stage[i];
    cerr << "\n";
    cerr << "thread";
    for (int i = 0; i <= 14; i++)
      cerr << " " << nboard[i];
    cerr << endl;
    memset(small::stage, 0, sizeof small::stage);
    memset(nboard, 0, sizeof nboard);
    return true;
  }
};
int main() {
  distinct::setup();
  sd::setup();
  Pair p;
  while (p.run())
    ;
}
