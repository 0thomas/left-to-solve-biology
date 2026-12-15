// S100a. Check H sets on the shorter side using the two marked-domain tests.
// The optional controls mode takes positive examples from controls.py.
// See README.md for credits, commands, and the argument behind the exclusions.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <bits/stdc++.h>
using namespace std;
using U = uint64_t;
using R = uint16_t;
using ll = long long;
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
    V room = step;
    for (int i = 1; i < 64; i++) {
      V a = prop(values[i - 1], room, spaces[i]);
      if (i < 63 && !spaces[i] && !spaces[i + 1])
        a &= two(values[i - 1] | values[i + 1]);
      values[i] &= a;
      if (!any(values[i]))
        return false;
    }
    for (int i = 62; i >= 0; i--) {
      V a = prop(values[i + 1], room, spaces[i + 1]);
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

__attribute__((noinline)) bool sweep64(V *d, V space, V &delta) {
  static constexpr int spaces[] = {0,  0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                   4,  0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                   0,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                   11, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 6, 0, 0, 0};

#pragma GCC unroll 63
  for (int i = 1; i < 64; i++) {
    V t = prop(d[i - 1], space, spaces[i]);
    if (i < 63 && !spaces[i] && !spaces[i + 1])
      t &= two(d[i - 1] | d[i + 1]);
    V next = d[i] & t;
    delta |= d[i] ^ next;
    d[i] = next;
    if ((i % 12 == 0 || i == 63) && !any(next))
      return false;
  }
#pragma GCC unroll 63
  for (int i = 62; i >= 0; i--) {
    V t = prop(d[i + 1], space, spaces[i + 1]);
    if (i > 0 && !spaces[i] && !spaces[i + 1])
      t &= two(d[i - 1] | d[i + 1]);
    V next = d[i] & t;
    delta |= d[i] ^ next;
    d[i] = next;
    if ((i % 12 == 0) && !any(next))
      return false;
  }
  return true;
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
    V stats = {};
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
        stats |= a ^ values[i];
        values[i] = a;
      }
    PROG(16 + rep * 2);
    if (!any(stats) && rep >= 1)
      break;
    V room = step;
    V delta = {};
    if (!sweep64(values, room, delta))
      return false;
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
    V delta = {};
    if (!sweep64(d, space, delta))
      return false;
    changed |= small::any(delta);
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
alignas(64) constexpr auto reversed = []() {
  array<unsigned short, 1024> t{};
  for (int i = 1; i < 1024; i++)
    t[i] = (t[i >> 1] >> 1) | ((i & 1) << 9);
  return t;
}();
inline int flip(int x, int w) { return reversed[x] >> (10 - w); }
bool skip(const Piece &a, const Piece &b, int w, V h, int shift) {
  int last = b.r[b.height - 1], top = a.r[a.height - 1];
  int botR = flip(last, w), topR = flip(top, w);
  if (last == botR) {
    if (top != topR) {
      if (topR < top)
        return true;
    } else {
      bool done = false;
      for (int i = b.height - 2; i >= 0; i--) {
        int r = b.r[i], s = flip(r, w);
        if (r != s) {
          if (r > s)
            return true;
          done = true;
          break;
        }
      }
      if (!done)
        for (int i = a.height - 2; i >= 0; i--) {
          int r = a.r[i], s = flip(r, w);
          if (r != s) {
            if (r > s)
              return true;
            break;
          }
        }
    }
  }
  if (w == a.height + b.height) {
    int l = _mm512_test_epi16_mask(h, _mm512_set1_epi16(1 << shift)) >> (14 - a.height);
    int r = _mm512_test_epi16_mask(h, _mm512_set1_epi16(1 << (shift + w - 1))) >> (14 - a.height);
    int vertical = min(min(l, r), min(flip(l, w), flip(r, w)));
    if (vertical < min({last, top, topR}))
      return true;
  }
  return false;
}
struct Pair {
  int n, m;
  vector<Piece> a, b;
  vector<Span> x, y;
  vector<Group> g;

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
    cout << "CHECK";
    for (int i = 4; i < 24; i++)
      cout << " " << r[i];
    cout << endl;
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
    bool tie = false;
    if (A >= 29 && A <= 32 && 2 * E != A) {
      const Piece &up = a[x[z.a].off];
      const Piece &lo = b[y[z.b].off];
      int seam = up.r[0];
      if (2 * A == 55 + __builtin_popcount(seam)) {
        auto cost = [](const Piece &part) {
          int last = 0, result = 0;
          for (int i = 0; i < part.height; i++) {
            int m = part.r[i];
            result += __builtin_popcount(m & ~last) + __builtin_popcount(m & ~(m << 1));
            last = m;
          }
          return result;
        };
        int c = cost(up), p = c + cost(lo) - __builtin_popcount(seam & lo.r[0]);
        tie = 2 * c - __builtin_popcount(seam) - __builtin_popcount(seam & ~(seam << 1)) == p;
      }
    }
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
            if (tie) {
              int l = q.r[q.height - 1], r = p.r[p.height - 1];
              if (min(l, flip(l, width)) > min(r, flip(r, width)))
                continue;
            }
            V h = up | wt(q, false);
            if (A != 36 && skip(p, q, width, h, 3 - K))
              continue;
            raw++;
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
    static_assert(sizeof(Piece) == 24 && sizeof(Span) == 8 && sizeof(Group) == 20);
    int params[5];
    size_t got = fread(params, 4, 5, stdin);
    if (!got && feof(stdin))
      return false;
    if (got != 5)
      throw runtime_error("short header");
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
         << " ns " << (total ? 1.e9 * elapsed / total : 0) << " total "
         << clock() * 1. / CLOCKS_PER_SEC << "\n";
    cerr << "filters";
    for (int i = 0; i <= 23; i++)
      cerr << " " << small::stage[i];
    cerr << "\n";

    memset(small::stage, 0, sizeof small::stage);
    return true;
  }
};
// Input for positive controls is a list of 20 row masks, then the 64
// marked sites of a corresponding self-avoiding fold as (x,y) pairs.
void controls() {
  int n = 0, shorter = 0;
  alignas(64) R r[32] = {};
  while (cin >> r[4]) {
    for (int i = 5; i < 24; i++)
      assert(cin >> r[i]);
    int end = 23;
    while (end >= 4 && !r[end])
      end--;
    V h = _mm512_slli_epi16(_mm512_load_si512(r), 2);
    V odd = chess(0), x = two(h) & ~h, I = all4(h) & h;
    assert(cnt(h) == 55 && cnt(h & odd) == 28);
    int xo = cnt(x & odd) - 4, xe = cnt(x & ~odd) - 5, so = 13 - cnt(I & odd),
        se = 14 - cnt(I & ~odd);
    assert(xo >= 0 && xe >= 0 && so >= 0 && se >= 0);
    bool sh = end < 18;
    if (sh) {
      assert(filter16(h, xo, xe, so, se));
      ++shorter;
    }
    assert(narrow(h, odd, xo, xe, so, se));
    distinct::Domains d;
    memcpy(d.d, saved, sizeof saved);
    assert(distinct::solve(d, h | required));
    for (int i = 0; i < 64; i++) {
      int u, v;
      assert(cin >> u >> v);
      u += 2;
      v += 4;
      assert(u >= 0 && u < 16 && v >= 0 && v < 32);
      alignas(64) R candidate[32];
      _mm512_store_si512(candidate, saved[i]);
      assert((candidate[v] >> u) & 1);
      if (sh) {
        _mm256_store_si256((__m256i *)candidate, small::saved[i]);
        assert((candidate[v & 15] >> u) & 1);
      }
      assert(distinct::gap[i] == sd::gap[i] && distinct::role[i] == sd::role[i]);
    }
    ++n;
  }
  assert(n > 0 && cin.eof());
  cout << "Known-positive layouts " << n << ", tested in both vector sizes " << shorter << endl;
}
int main(int argc, char **argv) {
  distinct::setup();
  sd::setup();
  if (argc == 2 && string(argv[1]) == "controls") {
    controls();
    return 0;
  }
  assert(argc == 1);
  Pair p;
  while (p.run()) {
  }
}
