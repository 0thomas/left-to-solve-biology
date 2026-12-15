// Compare the strip joins with an unnormalized fixed-color width-10 graph.
#include <bits/stdc++.h>
using namespace std;
struct Piece {
  uint16_t r[10];
  uint8_t width, height;
  uint16_t cap;
};
struct Span {
  int off, len;
};
struct Group {
  int a, l, b, r;
  unsigned sl;
};
struct Weight {
  int cnt[11] = {}, exact[11] = {}, num = 0;
};
int rev[1024];
using ll = long long;
ll total[23], pairs, aligned, cases;
template <class T> void readvec(vector<T> &a, int n) {
  a.resize(n);
  if (fread(a.data(), sizeof(T), n, stdin) != size_t(n))
    throw runtime_error("short input");
}
int pop(int a) { return __builtin_popcount(a); }
int cost(const Piece &p) {
  int n = 0, prev = 0;
  for (int i = 0; i < p.height; i++) {
    int m = p.r[i];
    n += pop(m & ~prev) + pop(m & ~(m << 1));
    prev = m;
  }
  return n;
}
void weights(const vector<Piece> &p, const vector<Span> &s, vector<Weight> &d, bool bot) {
  d.assign(s.size(), Weight{});
  for (size_t k = 0; k < s.size(); k++) {
    auto &v = d[k];
    v.num = s[k].len;
    for (int i = s[k].off; i < s[k].off + s[k].len; i++) {
      auto &u = p[i];
      for (int w = u.width; w <= 10; w++) {
        int mult = 1;
        if (bot) {
          int last = u.r[u.height - 1], mirror = rev[last] >> (10 - w);
          mult = last < mirror ? 2 : last == mirror;
          assert(!mult || w >= u.cap);
        }
        v.cnt[w] += mult;
        if (w == u.width)
          v.exact[w] += mult;
      }
    }
  }
}
Weight add(const vector<Weight> &v, int i, int n) {
  Weight w = v[i];
  for (int j = i + 1; j < i + n; j++) {
    w.num += v[j].num;
    for (int l = 1; l <= 10; l++) {
      w.cnt[l] += v[j].cnt[l];
      w.exact[l] += v[j].exact[l];
    }
  }
  return w;
}
int main() {
  static_assert(sizeof(Piece) == 24);
  for (int i = 1; i < 1024; i++)
    rev[i] = (rev[i >> 1] >> 1) | ((i & 1) << 9);
  int m[5];
  while (fread(m, 4, 5, stdin) == 5) {
    vector<Piece> a, b;
    readvec(a, m[3]);
    readvec(b, m[4]);
    vector<Span> x, y;
    vector<Group> g;
    vector<Weight> f, h;
    int A = m[0];
    ll start = pairs;
    for (;;) {
      int z[3];
      if (fread(z, 4, 3, stdin) != 3)
        throw runtime_error("truncated input");
      if (!z[2])
        break;
      readvec(x, z[0]);
      readvec(y, z[1]);
      readvec(g, z[2]);
      weights(a, x, f, false);
      weights(b, y, h, true);
      for (auto t : g) {
        auto up = add(f, t.a, t.l), lo = add(h, t.b, t.r);
        pairs += ll(up.num) * lo.num;
        cases++;
        auto &u = a[x[t.a].off];
        auto &v = b[y[t.b].off];
        int c = cost(u), X = u.r[0], Y = v.r[0];
        int p = c + cost(v) - pop(X & Y);
        int cut = 2 * c - pop(X) - pop(X & ~(X << 1));
        assert(p <= 22 && cut <= p && (cut < p || 2 * A >= 55 + pop(X)));
        int vert = (cut == p && 2 * A == 55 + pop(X)) ? 1 : 2;
        ll sum = 0;
        for (int w = 1; w <= 10; w++) {
          ll physical = ll(up.exact[w]) * lo.cnt[w] + ll(up.cnt[w] - up.exact[w]) * lo.exact[w];
          aligned += physical * vert;
          sum += physical * (11 - w);
        }
        total[p] += sum * vert;
      }
    }
    cerr << "audit " << A << " " << m[1] << " " << m[2] << " " << pairs - start << " cpu "
         << 1. * clock() / CLOCKS_PER_SEC << endl;
  }
  ll sum = 0;
  for (int i = 0; i <= 22; i++)
    if (total[i]) {
      assert(total[i] % 2 == 0);
      sum += total[i] / 2;
      cout << "p " << i << " paths " << total[i] / 2 << endl;
    }
  cout << "total " << sum << " earlier " << sum - total[22] / 2 << " aligned " << aligned
       << " pairs " << pairs << " group pairs " << cases << endl;
}
