"""S100a, maximum nonbonded HH contacts in the two-dimensional square model.

The walk below comes from mrcoven94 (#472). The row-mask dynamic program and
perimeter cut build on #472, #564 and bigdog69-lab's S100b computation (#921).
See the accompanying README for the coverage and pruning arguments.
"""

import time
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from collections import defaultdict, Counter
from itertools import product
import re
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
S = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
WALK = "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLDDLDRRDDRRURRUURDDDRURULURRURULLDLU"
BITS = 1023
EVEN = 341
ODD = 682
bc = np.bitwise_count
i32 = np.int32
u8 = np.uint8
u16 = np.uint16
u32 = np.uint32
u64 = np.uint64


def log(*a):
    print(*a, "cpu", round(time.process_time(), 2), flush=True)


def expand(n):
    rows = np.repeat(np.arange(len(n), dtype=i32), n)
    offsets = np.cumsum(n, dtype=i32) - n
    return rows, np.arange(len(rows), dtype=i32) - offsets[rows]


def starts(q):
    i = np.empty(len(q), bool)
    i[0] = 1
    i[1:] = q[1:] != q[:-1]
    return np.flatnonzero(i).astype(i32)


def diff(k, end):
    return np.diff(k, append=i32(end)).astype(i32)


def verify_walk(moves):
    assert len(S) == 100 and len(moves) == 99
    p = [0j]
    for d in moves:
        p.append(p[-1] + dict(U=1j, D=-1j, L=-1, R=1)[d])
    assert len(set(p)) == 100
    h = {z for z, c in zip(p, S) if c == "H"}
    bonds = sum(x == y == "H" for x, y in zip(S, S[1:]))
    assert len(h) == 55 and bonds == 39
    return sum(z + d in h for z in h for d in (1, 1j)) - bonds, p


# The row DP keeps exact half-perimeter cost. For each state and each remaining
# number of candidate centers, the future bound minimizes H interiors.
class Strips:
    def __init__(self, P=21, N=55):
        self.P, self.N = P, N
        v = np.arange(1024, dtype=i32)
        self.v = v
        self.rev = rev = np.array([int(f"{a:010b}"[::-1], 2) for a in range(1024)], i32)
        self.pc = pc = bc(v)
        x = v[:, None]
        y = v[None, :]
        l, r = (y << 1) & 1023, y >> 1
        self.ready = ready = ~y & ((l & r) | (x & (l | r)))
        self.pending = t = (x & y & l & r) | (~(y | ready) & (x | l | r))
        self.charge = charge = bc(y & ~l) + pc[y & ~x]
        charge[0, 0] = 99
        code = (y << 10) | t
        canon = np.minimum(code, (rev[y] << 10) | rev[t])
        states, inv = np.unique(canon, return_inverse=True)
        self.id = inv.reshape(1024, 1024).astype(i32)
        self.x = states >> 10
        self.t = states & 1023
        self.first = int(np.argmax(self.x > 0))
        assert states[0] == 0
        self.area = area = np.array(
            [
                [max(j * min(10, h + d - j) for j in range(d + 1)) for d in range(P + 1)]
                for h in range(11)
            ],
            np.int16,
        )
        self.must = np.array([np.searchsorted(a, np.arange(N + 1)) for a in area], u8)
        self.graph()

    def order(self, n):
        pc = self.pc
        avail = self.must[pc, np.maximum(0, n - pc.astype(i32))]
        z = self.charge + np.where(pc <= n, avail, u8(69))
        ix = np.argsort(z, kind="stable", axis=1).astype(i32)
        k = np.bincount((self.v[:, None] * 256 + z).ravel(), minlength=1024 * 256).reshape(1024, 256)
        return ix, np.cumsum(k[:, : self.P + 1], axis=1, dtype=i32)

    def transitions(self, n, d, bucket, rev, ix, sizes):
        f = self.first
        for sl in ((0, f), (f, len(bucket))) if rev else ((f, len(bucket)), (0, f)):
            a, b = sl
            v = np.flatnonzero(bucket[a:b]).astype(i32) + a
            t = sizes[self.x[v], d]
            v = v[t > 0]
            t = t[t > 0]
            for i in range(0, len(v), 2048):
                here = v[i : i + 2048]
                count = t[i : i + 2048]
                r, o = expand(count)
                x = self.x[here][r]
                y = ix[x, o]
                dest = self.id[x, y]
                yield here, r, x, y, dest, count

    def graph(self):
        N, P = self.N, self.P
        V = np.zeros((N + 1, P + 1, len(self.x)), bool)
        V[N, P, 0] = True
        for m, t, q, i in disconnected():
            V[m, t, 0] = True
        for n in range(N, 0, -1):
            ds = np.flatnonzero(V[n].any(axis=1))
            if not len(ds):
                continue
            ix, sizes = self.order(n)
            for d0 in ds:
                d = int(d0)
                for here, r, x, y, z, _ in self.transitions(n, d, V[n, d], False, ix, sizes):
                    V[n - self.pc[y], d - self.charge[x, y], z] = True
        size = int(V.sum())
        log("uncolored states", size)
        idx = self.idx = np.zeros(V.shape, i32)
        idx[V] = np.arange(1, size + 1, dtype=i32)
        cost = self.cost = np.full((size + 1, 10), 63, u8)
        cost[idx[0][V[0]], 0] = 0
        span = np.arange(10, dtype=i32)[None, :]
        for n in range(1, N + 1):
            ds = np.flatnonzero(V[n].any(axis=1))
            if not len(ds):
                continue
            ix, sizes = self.order(n)
            for d0 in ds:
                d = int(d0)
                for here, r, x, y, z, count in self.transitions(n, d, V[n, d], True, ix, sizes):
                    child = idx[n - self.pc[y], d - self.charge[x, y], z]
                    completed = self.t[here][r] & y
                    take = bc(completed & ~x) + bc(self.ready[x, y])
                    interior = bc(completed & x)
                    scores = (
                        cost[child[:, None], np.maximum(0, span - take[:, None])] + interior[:, None]
                    )
                    cost[idx[n, d, here]] = np.minimum.reduceat(
                        scores, count.cumsum(dtype=i32) - count, axis=0
                    )
        log("min interior", cost[idx[N, P, 0]])
        for m, t, q, i in disconnected():
            assert cost[idx[m, t, 0], q] > i
        log("disconnected cases excluded", len(disconnected()))

    def prepare(self):
        M = 1024
        self.shape = shape = self.pc + bc(self.v & ~(self.v << 1))
        self.even = self.pc[self.v & EVEN]
        self.odd = self.pc[self.v & ODD]
        self.cut = np.empty((17, M, M), u16)
        self.num = np.empty((17, M, 56), u16)
        for u in range(17):
            pay = u + self.charge
            d = np.maximum(self.P - pay.astype(i32), 0)
            threshold = np.maximum(0, self.N - self.pc.astype(i32) - self.area[self.pc, d])
            threshold[2 * pay > self.P + shape] = 56
            self.cut[u] = np.argsort(threshold, kind="stable", axis=1)
            hist = np.bincount((self.v[:, None] * 64 + threshold).ravel(), minlength=M * 64).reshape(
                M, 64
            )
            self.num[u] = hist[:, :56].cumsum(axis=1)
        log("cut lookup")

    def children(self, b, start):
        a, e, u, q, r, i, j, t, x = b[:9]
        count = self.num[u, x, a]
        ends = count.cumsum(dtype=i32)
        h = 0
        while h < len(count):
            base = 0 if h == 0 else ends[h - 1]
            k = int(np.searchsorted(ends, base + 200000, side="right"))
            assert k > h
            if ends[k - 1] == base:
                h = k
                continue
            row, offset = expand(count[h:k])
            row += h
            h = k
            m = x[row]
            y = self.cut[u[row], m, offset]
            paid = u[row] + self.charge[m, y]
            new = a[row] + self.pc[y]
            f = a[row] - e[row] + self.even[y]
            inside = y & t[row]
            fresh = inside & ~m
            done = inside & m
            baseq = self.ready[m, y]
            q0 = r[row] + self.even[baseq] + self.odd[fresh]
            q1 = q[row] + self.odd[baseq] + self.even[fresh]
            i0 = j[row] + self.odd[done]
            i1 = i[row] + self.even[done]
            need = 9 - np.minimum(4, q0) - np.minimum(4, q1) - (np.maximum(q0, q1) >= 5)
            cost = self.cost[
                self.idx[self.N - np.minimum(new, self.N), self.P - paid, self.id[m, y]], need
            ]
            ok = (
                (new < self.N)
                & (f <= 28)
                & (new - f <= 28)
                & (i0 <= 14)
                & (i1 <= 14)
                & (cost + i0 + i1 <= 27)
            )
            if start:
                ok &= y <= self.rev[y]
            sel = np.flatnonzero(ok)
            if not len(sel):
                continue
            add = np.empty((9 if start else len(b) + 1, len(sel)), u16)
            for k1, v in enumerate((new, f, paid, q0, q1, i0, i1, self.pending[m, y], y)):
                add[k1] = v[sel]
            if not start:
                add[9:] = b[8:, row[sel]]
            yield add

    def generate(self, store):
        self.prepare()
        stats = Counter()

        def visit(b, start):
            for block in self.children(b, start):
                n = len(block) - 8
                stats[n] += block.shape[1]
                store.add(block, self.shape, self.P)
                visit(block, False)

        visit(np.zeros((9, 1), u16), True)
        log("generated", sum(stats.values()), stats)


# Retain partial strips compactly, with their most recent row first.
class Pieces:
    def __init__(self):
        self.slots = defaultdict(list)
        self.total = np.zeros((56, 29), np.int64)

    def add(self, b, shape, P):
        a, e, u = b[:3]
        rows = b[8:]
        assert len(rows) <= 10
        x = rows[0]
        take = np.flatnonzero((2 * u - shape[x] < P) | (2 * a >= 55 + bc(x)))
        if not len(take):
            return
        key = (a[take] << 5) | e[take]
        perm = np.argsort(key, kind="stable")
        key = key[perm]
        at = starts(key)
        positions = take[perm]
        r = rows[:, positions]
        n = min(len(rows), 6)
        code = r[n - 1].astype(u64)
        for t in range(n - 2, -1, -1):
            code <<= 10
            code |= r[t]
        tail = r[6:].copy()
        for k, end in zip(at, [*at[1:], len(key)]):
            a0, e0 = int(key[k]) >> 5, int(key[k]) & 31
            self.slots[a0, e0, len(r)].append((code[k:end], tail[:, k:end]))
            self.total[a0, e0] += end - k

    def compact(self, a, e, h, remove=False):
        items = self.slots.get((a, e, h))
        if not items:
            return None
        code = np.concatenate([q[0] for q in items])
        tail = np.concatenate([q[1] for q in items], axis=1)
        if remove:
            del self.slots[a, e, h]
        return code, tail

    def load(self, a, e, top):
        reflect = np.array([int(f"{x:010b}"[::-1], 2) for x in range(1024)], u16)
        parts = []
        for flip in range(1 + int(top)):
            for n in range(1, 11):
                data = self.compact(a, a - e if flip else e, n)
                if data is None:
                    continue
                v, tail = data
                x = np.zeros((10, len(v)), u16)
                for j in range(min(n, 6)):
                    x[j] = (v >> (10 * j)) & 1023
                if n > 6:
                    x[6:n] = tail
                if flip:
                    x = reflect[x[:, x[n - 1] != reflect[x[n - 1]]]]
                parts.append(x)
        if not parts:
            return None
        return np.ascontiguousarray(np.concatenate(parts, axis=1))


def half_counts(h):
    before = np.empty_like(h)
    before[0] = 0
    before[1:] = h[:-1]
    after = np.empty_like(h)
    after[-1] = 0
    after[:-1] = h[1:]
    l = h << 1
    r = h >> 1
    peri = (bc(h & ~l) + bc(h & ~before)).sum(axis=0, dtype=u16)
    ready = ~h & ((l & r) | (before & after) | ((l | r) & (before | after)))
    interior = h & l & r & before & after
    parity = np.where(np.arange(len(h)) % 2, ODD, EVEN).astype(u16)[:, None]

    def counts(mask):
        return [bc(mask & k).sum(axis=0, dtype=u16) for k in (parity, 1023 - parity)]

    return peri, *counts(ready), *counts(interior)


def pack(a, b, c, d):
    return a.astype(i32) + (b.astype(i32) << 8) + (c.astype(i32) << 16) + (d.astype(i32) << 24)


# Order one side by the row at the cut, pending bits and color counts.
class End:
    def __init__(self, h, top, P):
        self.top = top
        x = h[0]
        a = h[1]
        l, r = (x << 1) & 1023, x >> 1
        t = (x & a & l & r) | (~x & (a ^ l ^ r) & ~(a & l & r))
        p, q0, q1, i0, i1 = half_counts(h)
        side = 1 & np.bitwise_or.reduce(h, axis=0)
        code = ((p.astype(u64) * 2 + side) << 10) | x
        for bitfield, bits in ((t, 10), (q0, 5), (q1, 5), (i0, 5), (i1, 5)):
            code <<= bits
            code |= bitfield
        assert max(q0.max(), q1.max(), i0.max(), i1.max()) < 32
        order = np.argsort(code, kind="stable").astype(i32)
        flag = code[order]
        self.data = h
        self.order = order
        self.begin = z = starts(flag)
        self.count = diff(z, len(flag))
        keys = flag[z]
        self.t = ((keys >> 20) & 1023).astype(i32)
        q, r, i, j = [((keys >> k) & 31).astype(i32) for k in (15, 10, 5, 0)]
        if not top:
            q, r, i, j = r, q, j, i
        self.value = pack(q, r, 14 - i, 14 - j)
        outer = (keys >> 30).astype(i32)
        self.offset = off = starts(outer)
        self.mult = diff(off, len(outer))
        o = outer[off]
        self.x = o & 1023
        self.edge = (o >> 10) & 1
        self.perim = o >> 11
        self.cut = 2 * self.perim - bc(self.x) - bc(self.x & ~(self.x << 1))

    def facing(self, ids, opposite):
        # local variables counted in the upper half's checkerboard coordinates
        r, t = expand(self.mult[ids])
        b = ids[r]
        key = self.offset[b] + t
        x = self.x[b]
        add = self.t[key] & opposite[r]
        g = add & ~x
        h = add & x
        pa = EVEN if self.top else ODD
        v = self.value[key] + pack(
            bc(g & pa), bc(g & (1023 - pa)), -bc(h & pa).astype(i32), -bc(h & (1023 - pa)).astype(i32)
        )
        ok = (v.view(u32) & u32(0x80808080)) == 0
        if not ok.any():
            return None
        position = key[ok]
        k = (r[ok].astype(u64) << 32) | v[ok].astype(u32)
        order = np.argsort(k, kind="stable").astype(i32)
        k = k[order]
        z = starts(k)
        pos = position[order]
        entry = k[z]
        weight = np.add.reduceat(self.count[pos], z, dtype=np.int64)
        parent = (entry >> 32).astype(i32)
        totals = np.bincount(parent, minlength=len(ids)).astype(i32)
        return Facing(
            self, totals, entry.astype(i32), weight, pos, z, diff(z, len(pos)), parent, opposite
        )


class Facing:
    def __init__(self, side, totals, v, weight, pos, z, lenz, parent, opposite):
        self.side = side
        self.totals = totals
        self.base = totals.cumsum(dtype=i32) - totals
        self.v = v
        self.weight = weight
        self.pos = pos
        self.z = z
        self.lenz = lenz
        self.parent = parent
        self.opp = opposite


def cohorts(T, B, A, P=21):
    # Preselect row pairs left-aligned and according to the unique cut.
    y = B.x[None, :]
    for i in range(0, len(T.x), 384):
        sl = slice(i, i + 384)
        x = T.x[sl, None]
        c = T.perim[sl, None] + B.perim[None, :] - bc(x & y)
        d = T.cut[sl, None]
        ok = (c <= P) & (d <= c) & (B.cut[None, :] < c) & ((d < c) | (2 * A >= 55 + bc(x)))
        ok &= (T.edge[sl, None] | B.edge[None, :]) != 0
        a, b = np.nonzero(ok)
        if not len(a):
            continue
        a = a.astype(i32) + i
        b = b.astype(i32)
        n = (T.mult[a].astype(np.int64) * B.mult[b]).cumsum()
        stop = 0
        while stop < len(n):
            start = stop
            base = n[start - 1] if start else 0
            stop = max(start + 1, int(np.searchsorted(n, base + 1500000, "right")))
            yield a[start:stop], b[start:stop]


def join(T, B, A, k, P=21):
    # k=0 when the top's local color zero has 28 H (odd positions).
    target = u32(0x0E0F0504 if not k else 0x0F0E0405)
    for a, b in cohorts(T, B, A, P):
        f = T.facing(a, B.x[b])
        g = B.facing(b, T.x[a])
        if f is None or g is None:
            continue
        n = f.totals * g.totals
        assert n.sum(dtype=np.int64) < 2**31
        if not n.any():
            continue
        r, o = expand(n)
        u = f.base[r] + o // g.totals[r]
        v = g.base[r] + o % g.totals[r]
        tot = (f.v[u] + g.v[v]).view(u32)
        # Compare four byte fields together without any borrow or overflow.
        idx = np.flatnonzero(((tot + (u32(0x80808080) - target)) & u32(0x80808080)) == u32(0x80808080))
        yield f, g, u[idx], v[idx], tot[idx] - target, len(tot)


def unpack(x):
    return np.stack([((x >> b) & 255).astype(np.int8) for b in (0, 8, 16, 24)])


def neighbors(h, opposite=0):
    m = (h << 1) | (h >> 1)
    m[1:] |= h[:-1]
    m[:-1] |= h[1:]
    m[0] |= opposite
    return m


def around(h, opposite=0):
    # masks with at least two, three, or four marked neighbors
    a, b = h << 1, h >> 1
    c = np.empty_like(h)
    d = np.empty_like(h)
    c[0] = opposite
    c[1:] = h[:-1]
    d[-1] = 0
    d[:-1] = h[1:]
    h1, h2 = a | b, a & b
    v1, v2 = c | d, c & d
    return h2 | v2 | (h1 & v1), (h2 & v1) | (v2 & h1), h2 & v2


def two(h, opposite=0):
    l, r = h << 1, h >> 1
    a = np.empty_like(h)
    a[0] = opposite
    a[1:] = h[:-1]
    b = np.empty_like(h)
    b[-1] = 0
    b[:-1] = h[1:]
    return (l & r) | (a & b) | ((l | r) & (a | b))


def n(mask):
    return bc(mask).sum(axis=0, dtype=np.int8)


def both(mask, parity):
    return n(mask & parity), n(mask & ~parity)


SLOTS = 16


# Collect necessary constraints from the opposite seam, separately for
# each exact seam row and pattern of zero vs positive color allowances.
class Meet:
    def __init__(self, side, phase):
        self.side = side
        self.phase = phase
        self.top = phase == int(not side.top)
        self.n = 0
        self.starts = []
        self.flags = []
        self.rooms = []

    def edge(self, f):
        # Union of possible seam bits attached to a projected count group.
        p = f.pos
        y = f.opp[f.parent]
        r = np.repeat(y, f.lenz)
        side = f.side
        x = side.x[np.repeat(np.arange(len(side.x), dtype=i32), side.mult)[p]]
        t = side.t[p]
        new = t & r
        i = x & new
        q = ~x & (new | (~t & ((x << 1) | (x >> 1)))) & 1023
        code = (
            x.astype(u64)
            | ((x ^ i).astype(u64) << 10)
            | (q.astype(u64) << 20)
            | (i.astype(u64) << 30)
            | ((1023 - (x | q)).astype(u64) << 40)
            | (u64(1) << 50)
        )
        return np.bitwise_or.reduceat(code, f.z)

    def mark(self, f, other, p, q, slack, tag):
        # A projected key p already refers to a specific opposite seam row.
        keys = SLOTS * p + tag
        slots = SLOTS * len(f.v)
        profile = np.zeros(slots, u64)
        np.bitwise_or.at(profile, keys, other[q])
        hits = np.flatnonzero(profile).astype(i32)
        parents = hits // SLOTS
        rows, off = expand(f.lenz[parents])
        loc = f.pos[f.z[parents][rows] + off]
        exact = np.arange(self.n, self.n + len(loc), dtype=i32)
        self.n += len(loc)
        self.starts.append(loc)
        self.flags.append(profile[hits][rows])
        charge = np.zeros((4, len(loc)), np.int8)
        for j, s in enumerate(unpack(slack)):
            cap = np.zeros(slots, np.int8)
            np.maximum.at(cap, keys, s)
            charge[j if self.top else j ^ 1] = cap[hits][rows]
        self.rooms.append(charge)
        rename = np.empty(slots, i32)
        rename[hits] = np.arange(len(hits), dtype=i32)
        return exact, rows, len(hits), rename[keys]

    def evaluate(self, checker):
        self.opposite = np.concatenate(self.flags)
        self.room = np.concatenate(self.rooms, axis=1)
        keys = np.arange(self.n, dtype=i32)
        tied = np.concatenate(self.starts)
        r, d = expand(self.side.count[tied])
        ids = self.side.order[self.side.begin[tied][r] + d]
        keys = keys[r]
        del d, r
        height = np.zeros(self.side.data.shape[1], u8)
        for j, h in enumerate(self.side.data):
            height[h > 0] = j + 1
        height = height[ids]
        groups = np.argsort(height, kind="stable").astype(i32)
        good = np.zeros(len(ids), bool)
        charges = np.empty(len(ids), u64)
        for start in range(0, len(ids), 12288):
            at = groups[start : start + 12288]
            v = ids[at]
            bins = keys[at]
            flags = self.opposite[bins]
            up, b0, q0, i0, v0 = [((flags >> b) & 1023).astype(u16) for b in (0, 10, 20, 30, 40)]
            last = min(10, 2 + int(height[at[-1]]))
            h = np.ascontiguousarray(self.side.data[:last, v])
            J, code = checker(h, b0, up, q0, i0, v0, self.room[:, bins], self.phase)
            dest = at[J]
            good[dest] = True
            charges[dest] = code
        counts = np.bincount(keys[good], minlength=len(self.opposite)).astype(i32)
        self.first = counts.cumsum(dtype=i32) - counts
        self.num = counts
        self.rows = ids[good]
        self.code = charges[good]
        return len(ids), len(self.rows)

    def bounds(self, bins):
        keys, r, total, p = bins
        size = self.num[keys]
        c = np.zeros(total, i32)
        np.add.at(c, r, size)
        loc = c.cumsum(dtype=i32) - c
        return loc[p], c[p], keys, size

    def material(self, members, sel):
        off, num, keys, size = members
        r, shift = expand(size)
        which = self.first[keys][r] + shift
        return off[sel], num[sel], self.rows[which], self.code[which]


def screen(T, B, A, k, checker, stats, P=21):
    t = Meet(T, k)
    b = Meet(B, k ^ 1)
    groups = []
    for f, g, u, v, s, tot in join(T, B, A, k, P):
        stats[0] += tot
        if not len(s):
            continue
        stats[1] += f.weight[u] @ g.weight[v]
        tbits = t.edge(f)
        bbits = b.edge(g)
        tag = ((s & 255) > 0).astype(i32) + 2 * ((s & 65280) > 0).astype(i32)
        if SLOTS == 16:
            tag += 4 * ((s & 0xFF0000) > 0).astype(i32) + 8 * ((s & 0xFF000000) > 0).astype(i32)
        groups.append((t.mark(f, bbits, u, v, s, tag), b.mark(g, tbits, v, u, s, tag), s))
    if not groups:
        return
    stats[2:4] += t.evaluate(checker)
    if not len(t.rows):
        return
    stats[2:4] += b.evaluate(checker)
    if not len(b.rows):
        return
    for a0, b0, s in groups:
        a = t.bounds(a0)
        c = b.bounds(b0)
        keep = (a[1] > 0) & (c[1] > 0)
        if not keep.any():
            continue
        stats[4] += a[1][keep].astype(np.int64) @ c[1][keep]
        stats[5] += int(keep.sum())
        yield t.material(a, keep), b.material(c, keep), unpack(s[keep])[[k, k ^ 1, 2 + k, 3 - k]]


def pairs(d, a1, a2, select=None):
    for A in range(a1, a2):
        for E in range(A - 28, 29):
            if not (d.total[A, E] or d.total[A, A - E]):
                continue
            e = int(E)
            if select is not None and select != e:
                continue
            if not any(d.total[55 - A, h] for h in (27 - A + e, 28 - A + e) if 0 <= h <= 28):
                continue
            T = End(d.load(A, e, True), True, d.p)
            for k in (0, 1):
                f = 27 - A + e + k
                if not 0 <= f <= 28 or not d.total[55 - A, f]:
                    continue
                B = End(d.load(55 - A, f, False), False, d.p)
                yield A, e, k, T, B
                del B
            del T


# Each input column is a half-board. The first array row is at the cut.
# Across the cut up is the actual H mask. The remaining masks are unions
# of possibilities: b0 boundary H, x0 X, i0 interior H, v0 non-H outside X.
def tight_filter(h, b0, up, x0, i0, v0, room, phase):
    # All rows start at the join and move outwards, with two spare columns.
    h = h << 2
    b0, up, x0, i0, v0 = (a << 2 for a in (b0, up, x0, i0, v0))
    odd = np.array([0x5555 if (k & 1) == phase else 0xAAAA for k in range(len(h))], u16)[:, None]
    xo, xe, so, se = room
    x, y, hi = around(h, up)
    x &= ~h
    hi &= h
    rigid = h & y & ~hi
    pairs, triples, quads = around(rigid)
    triples &= ~h
    quads &= ~h
    a, b = both(triples, odd)
    c, e = both(quads, odd)
    bo, be = b + e, a + c
    ro, re = so - bo, se - be
    force = x & ~y
    multi, more, all4 = around(force)
    u, v = both(multi & h, odd)
    a, b = both(more & h, odd)
    co, ce = v + b, u + a
    ok = (ro >= 0) & (re >= 0) & (ce <= 2 * xe) & (co <= 2 * xo)
    ids = np.flatnonzero(ok)
    if not len(ids):
        return ids, np.empty((0, 0), np.int8)
    xo, xe, so, se, bo, be, ro, re, up, b0, x0, i0, v0, co, ce = (
        a[ids] for a in (xo, xe, so, se, bo, be, ro, re, up, b0, x0, i0, v0, co, ce)
    )
    h, x, y, hi, pairs, triples, rigid, multi = (
        np.take(a, ids, axis=1) for a in (h, x, y, hi, pairs, triples, rigid, multi)
    )

    def select(a, b):
        return (a * odd) | (b * ~odd)

    # Possible roles in the opposite row, projected over matching continuations.
    p0 = i0 | (up & select(so > 0, se > 0)[1])
    v0 = (v0 | u16(0xF003) | select(xo > 0, xe > 0)[1]) & ~up

    def nh(a):
        return neighbors(a, b0)

    def np0(a):
        return neighbors(a, p0)

    def nq(a):
        return neighbors(a, x0)

    def nf(a):
        z = neighbors(a, v0)
        z[-1] = 65535
        return z

    def pair(a, b):
        return nh(a) & nh(b) & two(a | b, b0)

    sat = select(re == 0, ro == 0)
    double = pairs & ~h & sat
    # If all omissions are needed to relieve local degree-two conflicts,
    # a candidate not touching a conflict cannot be omitted.
    touch = neighbors(multi & h, up)
    req = (
        x & (select(xo == 0, xe == 0) | (~touch & select(co + 2 > 2 * xo, ce + 2 > 2 * xe)))
    ) | double
    forced = req & ~y
    must = h & neighbors(forced)
    impossible = h & two(forced)
    plain = (hi | (h & select(ro > 0, re > 0)) | (rigid & neighbors(triples, ~up))) & ~must
    boundary = h & ~hi
    vacant = ~(h | req)
    step = vacant & nf(vacant)
    safe = step & ~(sat & neighbors(rigid))
    ordinary = nf(safe)
    nonrigid = nq(x & ~double)
    center = boundary & ((y & nq(x)) | nonrigid)
    single = center & ~y & ordinary
    hp = boundary & ~must & nf(step) & (y | ordinary) & neighbors(h, up)
    hq = center & neighbors(h, up)
    mid = plain & two(plain, p0)
    near_mid = plain & np0(mid)
    tlong = np0(near_mid)
    hp_odd = hp & odd
    hp_even = hp & ~odd
    q_even = x & ~odd
    q_odd = x & odd
    long = hq & tlong
    hp_long = hp_odd & tlong
    short_mid = odd & plain & pair(hp, hq)
    short = hq & np0(short_mid)
    hp_short = hp_even & np0(short_mid)
    dbl = hq & nh(hq)
    direct = hq & nh(hp)

    def bridge(a):
        # two intervening ordinary P; require one of them adjacent to each endpoint
        first = step & nh(a)
        first[-1] |= step[-1]
        return nf(step & nf(first))

    s86 = single & ~odd & bridge(hp_long)
    q87 = q_odd & ~double & pair(s86, short)
    h86 = s86 & nq(q87)
    h83 = hp_long & bridge(h86)
    h88 = short & nq(q87)
    h89 = short_mid & pair(hp, h88)
    h90 = hp_short & np0(h89)
    q19 = q_odd & pair(short, long)
    h18 = short & nq(q19)
    h17 = short_mid & pair(hp, h18)
    h16 = hp_short & np0(h17)
    h9 = direct & odd
    q8 = q_even & ~double & pair(single, h9)
    h9 &= nq(q8)
    h10 = hp_even & nh(h9)
    q25 = q_odd & pair(long, direct)
    h26 = direct & nq(q25)
    h27 = hp_odd & nh(h26)
    z33 = hp_odd & nh(hp_even)
    z36 = hp_even & nh(h9 | direct) & bridge(z33)
    q38 = q_even & pair(direct & nh(z36), long)
    h37 = direct & nq(q38) & nh(z36)
    h36 = z36 & nh(h37)
    h33 = z33 & bridge(h36)
    h32 = hp_even & nh(h33)
    q44 = q_even & two(long, b0)
    q55 = x & pair(dbl, long)
    d = dbl & nq(q55)
    d &= nh(d)
    q55 &= pair(d, long)
    end = hq & np0(plain)
    q98 = q_even & ~double & pair(single, end)
    h97 = single & nq(q98)
    h99 = end & nq(q98)
    h7 = single & nq(q8)
    q = q8 | q19 | q25 | q38 | q44 | q55 | q87 | q98
    h77 = hp_long
    h65 = hp_long
    # A run of at least five H has plain sites just inside its endpoints
    # and one or more middle sites, each with two plain neighbors.
    longsrc = (long & nq(q19 | q25 | q38 | q44 | q55)) | h77 | h83 | h65
    near_end = plain & nh(longsrc) & np0(mid) & two(longsrc | mid, up)
    long &= np0(near_end) & nq(q19 | q25 | q38 | q44 | q55)
    h77 &= np0(near_end)
    h65 &= np0(near_end)
    h83 &= np0(near_end)
    # Domains for the four H roles. The groups may overlap.
    plain &= mid | near_end | h17 | h89 | nh(h99)
    hp = h10 | h16 | h27 | h32 | h33 | h36 | h65 | h77 | h83 | h90
    hs = h7 | h86 | h97
    hq = h9 | h18 | h26 | h37 | h88 | h99 | d | long
    pq = hs | hq
    q &= two(pq, b0)
    denied = x & ~q
    ao, ae = both(denied, odd)
    multi, more, _ = around(x & q & ~y)
    c, e = both(h & multi, odd)
    i, j = both(h & more, odd)
    needo = ao + ((e + j + 1) >> 1)
    neede = ae + ((c + i + 1) >> 1)
    bad = (h & ~(plain | hp | pq)) | (req & ~q) | (must & ~pq) | impossible
    # Mandatory extra plain H, and mandatory H neighboring centers.
    mo, me = both(h & ~(hi | hp | pq), odd)
    bo = np.maximum(bo, mo)
    be = np.maximum(be, me)
    ok = (
        (np.bitwise_or.reduce(bad, axis=0) == 0)
        & (needo <= xo)
        & (neede <= xe)
        & (bo <= so)
        & (be <= se)
    )
    qty = [needo, neede, bo, be]
    domains = [
        q87,
        h83,
        h17 | h89,
        h16 | h90,
        h65 | h77 | h83,
        hp & odd,
        hp & ~odd,
        pq & odd,
        pq & ~odd,
        near_end,
        long & odd,
        long & ~odd,
    ]
    assert len(domains) == len(reqs)
    for amount, domain in zip(reqs, domains):
        qty.append(np.minimum(n(domain), amount))
    chosen = np.flatnonzero(ok)
    values = np.stack([m[chosen] for m in qty])
    return ids[chosen], values


# High bit in each lane is a guard bit for two subtractions.
reqs = [1, 1, 2, 2, 3, 5, 5, 10, 8, 10, 4, 3]
w = [6, 5, 5, 5] + [1 + r.bit_length() for r in reqs]
assert sum(w) <= 64
flags = sum(1 << (sum(w[: i + 1]) - 1) for i in range(len(w)))


def code(a):
    s = a[-1].astype(u64)
    for i in range(len(w) - 2, -1, -1):
        s <<= w[i]
        s |= a[i].astype(u64)
    return s


def check_half(h, b0, up, x0, i0, v0, room, phase):
    ids, m = tight_filter(h, b0, up, x0, i0, v0, room, phase)
    if not len(ids):
        return ids, np.empty(0, u64)
    assert m[:4].max() <= 7
    return ids, code([*m[:4], *(r - m[4 + i] for i, r in enumerate(reqs))])


def limits(sl):
    assert np.min(sl) >= 0 and np.max(sl) <= 7
    return code([*sl, *(np.full_like(sl[0], r) for r in reqs)]) | u64(flags)


HIGH = u64(flags)
budgets = limits


def describe(e):
    data = e.data
    full = np.bitwise_or.reduce(data, axis=0)
    # top/bottom heights and lower outer row
    width = np.array([i.bit_length() for i in range(1024)], u8)
    width = width[full]
    line = np.zeros(len(width), u16)
    height = np.zeros(len(width), u8)
    for i, h in enumerate(data):
        line = np.where(h, h, line)
        height = np.where(h, u8(i + 1), height)
    rev = np.asarray([int(f"{x:010b}"[::-1], 2) for x in range(1024)], u16)
    cap = np.zeros(len(line), u8)
    for k in range(10, 0, -1):
        cap = np.where((line.astype(i32) << (10 - k)) <= rev[line], u8(k), cap)
    # Need line <= rev_w(line), i.e. (line<<(10-w)) <= rev_10(line).
    return width, height, cap


def table(t, b, i, j):
    x, y, v = t
    u, w, c = b
    width = np.maximum(x[i], u[j])
    return (width <= y[i] + w[j]) & (width >= c[j])


def packed_pairs(left, right, sl, stat, limit=240000):
    a, l, li, A = left
    b, r, ri, B = right
    budget = budgets(sl)
    # Group similarly sized comparisons. The ordering is immaterial.
    sizes = np.searchsorted(1 << np.arange(32, dtype=np.int64), l, side="right").astype(i32)
    sub = (l << 2) >> np.maximum(0, sizes - 1)
    key = sizes.astype(i32) * 4 + sub
    order = np.argsort((key.astype(np.int64) << 32) - r)
    count = np.bincount(key)
    high = np.repeat(count.cumsum(dtype=i32), count)
    a, l, b, r, budget = (v[order] for v in (a, l, b, r, budget))
    extra = pack(*sl)[order]
    assert np.max(sl[:2]) < 16
    A = np.append(A, u64(16))
    B = np.append(B, u64(16))
    tab = np.arange(int(max(max(l), max(r))), dtype=i32)[None, :]
    lo = 0
    while lo < len(high):
        hi = int(high[lo])
        hi = min(hi, lo + max(1, limit // (int(l[lo:hi].max()) * int(r[lo]))))

        def rectangle(first, n, val):
            t = n[lo:hi]
            c = tab[:, : t.max()]
            return val[np.where(c < t[:, None], first[lo:hi, None] + c, len(val) - 1)]

        x = rectangle(a, l, A)
        y = rectangle(b, r, B)
        stride = max(1, limit // len(y.ravel()))
        for j in range(0, x.shape[1], stride):
            d = (budget[lo:hi, None] - x[:, j : j + stride])[:, :, None] - y[:, None, :]
            d &= HIGH
            h = np.flatnonzero(d == HIGH).astype(i32)
            stat[7] += len(h)
            if not len(h):
                continue
            q = h // d.shape[2]
            k = q // d.shape[1]
            ii = q - k * d.shape[1] + j
            jj = h - q * d.shape[2]
            k += lo
            assert np.all(ii < l[k]) and np.all(jj < r[k])
            yield li[a[k] + ii], ri[b[k] + jj], extra[k]
        lo = hi


MARK = "".join("Q" if S[i - 1 : i + 2] == "HPH" else t for i, t in enumerate(S))
POSITIONS = [i for i in range(100) if MARK[i] != "P"]
ROLE = [
    -1
    if c == "P"
    else 4
    if c == "Q"
    else (2 * ("Q" in MARK[i - 1 : i + 2]) + ("P" in MARK[i - 1 : i + 2]))
    for i, c in enumerate(MARK)
]
RSET = [[i for i in POSITIONS if ROLE[i] == j] for j in range(5)]
assert np.array_equal(
    [[sum((i & 1) == k for i in a) for k in (0, 1)] for a in RSET],
    [[13, 14], [5, 5], [8, 7], [2, 1], [4, 5]],
)


# Index domains by zero-based sequence index. Forward and backward passes
# delete positions with no support. Use singletons in both directions:
# the only site for a residue, and the only residue for a required site.
def sweep(h, k, mandatory, dom, passes=4):
    oe = np.array([0x5555 if (r & 1) == k else 0xAAAA for r in range(len(h))], u16)[:, None]
    active = np.arange(h.shape[1], dtype=i32)

    def step(i, d):
        a, b = i - d, i + d
        u = neighbors(dom[a])
        if 6 <= b < 100 and ROLE[b] >= 0 and ROLE[a] >= 0:
            u &= two(dom[a] | dom[b])
        dom[i] = dom[i] & u

    for p in range(passes):
        for i in range(7, 100):
            step(i, 1)
        for i in range(98, 5, -1):
            step(i, -1)
        cover = []
        ok = np.ones(len(active), bool)
        seen = np.zeros_like(h)
        many = np.zeros_like(h)
        for group in RSET:
            v = np.zeros_like(h)
            for i in group:
                a = dom[i]
                many |= seen & a
                seen |= a
                v |= a
                ok &= np.bitwise_or.reduce(a, axis=0) != 0
            cover.append(v)
        ok &= ~np.any((h & ~seen) | (mandatory & ~cover[4]), axis=0)
        for p0, t in ((0, oe), (1, ~oe)):
            for idx, group in enumerate(RSET):
                demand = sum(i % 2 == p0 for i in group)
                mask = cover[idx] & t
                ok &= n(mask) >= demand
        one = (h | mandatory) & ~many
        only = np.zeros_like(h)
        for i in POSITIONS:
            u = one & dom[i]
            forced = n(u)
            ok &= forced <= 1
            base = np.where(forced == 1, u, dom[i])
            single = n(base) == 1
            base2 = base * single
            ok &= ~np.any(only & base2, axis=0)
            only |= base2
            dom[i] = base
        keep = np.flatnonzero(ok)
        active = active[keep]
        if not len(active):
            break
        h = h.take(keep, axis=1)
        mandatory = mandatory.take(keep, axis=1)
        chosen = only.take(keep, axis=1)
        for i in range(6, 100):
            a = dom[i].take(keep, axis=1)
            if ROLE[i] >= 0:
                a &= ~(chosen * (n(a) > 1))
            else:
                a &= ~chosen
            dom[i] = a
    return active, dom


def disconnected():
    # Keep one smallest component apart. Pack the rest into disjoint
    # row and column intervals. Every original X needed as a Q stays valid.
    pieces = []
    for p in re.finditer("[HQ]+", MARK):
        b = sum(S[i] == "H" and "P" in S[i - 1 : i + 2] for i in range(*p.span()))
        pieces.append((p[0].count("H"), p[0].count("Q"), b))
    assert min(a + b for a, b, c in pieces) >= 2
    assert tuple(map(sum, zip(*pieces))) == (55, 9, 28)
    cases = set()
    for chosen in product((False, True), repeat=len(pieces)):
        if not any(chosen) or all(chosen):
            continue
        h, q, b = map(sum, zip(*(p for p, v in zip(pieces, chosen) if v)))
        for d in range(3, 11):
            rem = 21 - d
            if h + q > d * d // 4 or 64 - h - q > rem * rem // 4:
                continue
            cases.add((55 - h, rem, 9 - q, 27 - h + b))
    return sorted(cases)


def rapid(h, k, sl):
    # h has been padded by two columns for reaching ordinary P.
    xo, xe, so, se = sl
    oe = np.array([0x5555 if (r & 1) == k else 0xAAAA for r in range(len(h))], u16)[:, None]
    x, y, four = around(h)
    x &= ~h
    interior = four & h
    q = x & ((oe * (xo == 0)) | (~oe * (xe == 0)))
    occupied = q & ~y
    force = h & neighbors(occupied)
    plain = (interior | (h & ((oe * (so > 0)) | (~oe * (se > 0))))) & ~force
    # For even endpoints of three consecutive H, the intervening odd H
    # is either 17 or 89. In either case it has distinct HP and HQ neighbors.
    adj = neighbors(x)
    boundary = h & ~interior
    free = ~(h | q)
    f = neighbors(free)
    f[0] = f[-1] = 65535
    hp = boundary & ~force & f
    hq = boundary & adj
    ph = neighbors(hp)
    qh = neighbors(hq)
    mid = plain & oe & ph & qh & two(hp | hq)

    def pp(mask):
        z = neighbors(mask) & free
        y = neighbors(z) & free
        # The omitted lattice rows are open. Permit an endpoint to
        # reach an ordinary P in that exterior on the last extension.
        a = neighbors(y)
        a[0] |= z[0] | mask[0] | (mask[0] << 1) | (mask[0] >> 1)
        a[-1] |= z[-1] | mask[-1] | (mask[-1] << 1) | (mask[-1] >> 1)
        return a

    h86 = hq & ~y & pp(hp & neighbors(plain))
    h88 = hq & neighbors(mid)
    q87 = x & oe & neighbors(h86) & neighbors(h88) & two(h86 | h88)
    # H32,H33 and H36,H37 must encounter each other across two P.
    h36 = hp & qh & pp(hp & ph) & ~oe
    ok = (
        (n(mid) >= 2)
        & (np.bitwise_or.reduce(q87, axis=0) != 0)
        & (np.bitwise_or.reduce(h36, axis=0) != 0)
    )
    return np.flatnonzero(ok)


# Recompute role constraints now that both halves are known. Board masks
# are kept in uint16 rows. Values in the chain use one-based names.
def fastsecond(h, k, sl):
    xo, xe, so, se = sl
    oe = np.array([0x5555 if (r & 1) == k else 0xAAAA for r in range(len(h))], u16)[:, None]
    x, y, four = around(h)
    x &= ~h
    interior = four & h
    fixed = (oe * (xo == 0)) | (~oe * (xe == 0))
    rigid = h & y & ~interior
    pair, tr, quads = around(rigid)
    tr &= ~h
    quads &= ~h
    a, b = both(tr, oe)
    c, d = both(quads, oe)
    ro = so - b - d
    re = se - a - c
    sat = (oe * (re == 0)) | (~oe * (ro == 0))
    doubles = pair & ~h & sat
    conf, more, all4 = around(x & ~y)
    co, ce = both(h & conf, oe)
    a, b = both(h & more, oe)
    co, ce = ce + b, co + a
    tight = (oe * (co + 2 > 2 * xo)) | (~oe * (ce + 2 > 2 * xe))
    q = (x & (fixed | (~neighbors(h & conf) & tight))) | doubles
    occupied = q & ~y
    force = h & neighbors(occupied)
    plain = (interior | (h & ((oe * (ro > 0)) | (~oe * (re > 0)))) | (rigid & neighbors(tr))) & ~force
    boundary = h & ~interior
    free = ~(h | q)

    def pn(a):
        u = neighbors(a)
        u[0] = u[-1] = 65535
        return u

    step = free & pn(free)
    safe = step & ~(sat & neighbors(rigid))
    f = pn(safe)
    hp = boundary & ~force & pn(step) & (y | f) & neighbors(h)
    hq = boundary & ((y & neighbors(x)) | neighbors(x & ~doubles))
    single = hq & ~y & f
    hq &= neighbors(h)
    ok = (ro >= 0) & (re >= 0) & (co <= 2 * xo) & (ce <= 2 * xe)
    ok &= ~np.any(h & two(occupied), axis=0)
    ok &= ~np.any(h & ~(plain | hp | hq | single), axis=0)
    ok &= (n(single & oe) >= 2) & (n(single & ~oe) >= 1)
    ok &= (n(hp & oe) >= 5) & (n(hp & ~oe) >= 5)
    ok &= (n(plain & oe) >= 13) & (n(plain & ~oe) >= 14)

    # A true chain has two distinct neighbors at each internal position.
    def match(a, b):
        return neighbors(a) & neighbors(b) & two(a | b)

    mid = plain & oe & match(hp, hq)
    deep = plain & two(plain)
    npl = plain & neighbors(deep)
    lng = neighbors(npl)
    ph = hp & oe & lng
    lh = hq & lng
    ok &= (n(mid) >= 2) & (n(deep) >= 14) & (n(ph) >= 3)
    ok &= (n(lh & oe) >= 4) & (n(lh & ~oe) >= 3)

    def pp(dom):
        a = neighbors(dom) & step
        a[0] |= step[0]
        a[-1] |= step[-1]
        return pn(step & pn(a))

    h86 = single & pp(ph)
    h88 = hq & neighbors(mid)
    q87 = x & oe & ~doubles & match(h86, h88)
    h86 &= neighbors(q87)
    h83 = ph & pp(h86)
    h88 &= neighbors(q87)
    h89 = mid & match(h88, hp)
    q19 = x & oe & match(hq & neighbors(mid), lh)
    h18 = hq & neighbors(q19) & neighbors(mid)
    h17 = mid & match(h18, hp)
    ok &= np.any(h86, axis=0) & np.any(h83, axis=0) & np.any(h89, axis=0) & np.any(h17, axis=0)
    ok &= (n(h17 | h89) >= 2) & (n(h18 | h88) >= 2)
    h36 = hp & ~oe & pp(hp & neighbors(hp))
    q38 = x & ~oe & match(hq & neighbors(h36), lh)
    h37 = hq & neighbors(q38)
    h36 &= neighbors(h37)
    h33 = hp & neighbors(hp) & pp(h36) & oe
    h32 = hp & neighbors(h33)
    q8 = x & ~oe & ~doubles & match(single, hq & neighbors(hp))
    h10 = hp & neighbors(hq & neighbors(q8))
    h16 = hp & neighbors(h17)
    h90 = hp & neighbors(h89)
    ok &= np.any(h33, axis=0) & np.any(h10, axis=0) & np.any(h16, axis=0) & np.any(h90, axis=0)
    ok &= n(h10 | h16 | h32 | h36 | h90) >= 5
    ok &= (n(h16 | h90) >= 2) & (n(h32 | h36) >= 2)
    ok &= n(h10 | h32 | h36) >= 3
    q25 = x & oe & match(lh, hq & neighbors(hp))
    h27 = hp & neighbors(hq & neighbors(q25))
    ok &= np.any(h27, axis=0) & (n(h33 | h27) >= 2) & (n(h33 | h27 | ph) >= 5)
    q44 = x & ~oe & two(lh)
    q55 = x & match(lh, hq & neighbors(hq))
    duel = hq & neighbors(q55)
    q55 &= match(lh, duel & neighbors(duel))
    q98 = x & ~oe & ~doubles & match(single, hq & neighbors(plain))
    ok &= (
        np.any(q44, axis=0) & np.any(q98, axis=0) & np.any(q55 & oe, axis=0) & np.any(q55 & ~oe, axis=0)
    )
    ok &= (n(q87 | q19 | q25 | (q55 & oe)) >= 4) & (n(q8 | q38 | q44 | q98 | (q55 & ~oe)) >= 5)
    ok &= ~np.any(q & ~(q8 | q19 | q25 | q38 | q44 | q55 | q87 | q98), axis=0)
    idx = np.flatnonzero(ok)
    if not len(idx):
        return None
    # Carry the narrowed endpoint masks into a lightweight chain pass.
    h7 = single & neighbors(q8)
    h9 = hq & neighbors(q8)
    h26 = hq & neighbors(q25)
    h97 = single & neighbors(q98)
    h99 = hq & neighbors(q98)
    # Endpoints of the five runs of at least five H have 10 plain
    # neighbors, each distinct and adjacent to a middle site.
    near = npl & match(lh | ph, deep)
    ok &= n(near) >= 10
    lh &= neighbors(near)
    ph &= neighbors(near)
    h83 &= ph
    h3 = plain & neighbors(h99)
    ok &= ~np.any(
        h
        & ~(
            h7
            | h86
            | h97
            | h9
            | h18
            | h26
            | h37
            | h88
            | h99
            | lh
            | duel
            | h10
            | h16
            | h27
            | h32
            | h33
            | h36
            | ph
            | h90
            | deep
            | near
            | h17
            | h89
            | h3
        ),
        axis=0,
    )
    idx = np.flatnonzero(ok)
    if not len(idx):
        return None

    def t(v):
        return np.take(v, idx, axis=1)

    # Leave full rows outside the H rectangle for ordinary P.
    # Values in order from H7 to H100, with step for each ordinary P.
    raw = (
        [h7, q8, h9, h10]
        + [step] * 5
        + [h16, h17, h18, q19, lh, near, deep, near, lh, q25, h26, h27]
        + [step] * 4
        + [h32, h33, step, step, h36, h37, q38, lh, near, deep, near, lh, q44, lh, near]
        + [deep] * 6
        + [near, lh, q55, duel, duel, q55, lh, near, deep, deep, deep, near, ph]
        + [step] * 11
        + [ph, near, deep, deep, deep, near, h83, step, step, h86, q87, h88, h89, h90]
        + [step] * 6
        + [h97, q98, h99, h3]
    )
    assert len(raw) == 94
    assert all((v is step) == (MARK[i] == "P") for i, v in enumerate(raw, 6))
    masked = {}
    dom = [None] * 6
    for i, v in enumerate(raw, 6):
        key = (id(v), i % 2)
        if key not in masked:
            base = t(v)
            base &= ~oe if i % 2 else oe
            a = np.empty((len(h) + 2, len(idx)), u16)
            a[1:-1] = base
            if v is step:
                a[0] = 0xFFFF ^ (int(oe[0, 0]) if i % 2 == 0 else int(oe[0, 0]) ^ 0xFFFF)
                a[-1] = 0xFFFF ^ (int(oe[-1, 0]) if i % 2 == 0 else int(oe[-1, 0]) ^ 0xFFFF)
            else:
                a[0] = a[-1] = 0
            masked[key] = a
        dom.append(masked[key])
    for i in range(7, 100):
        dom[i] = dom[i] & neighbors(dom[i - 1])
    for i in range(98, 5, -1):
        dom[i] = dom[i] & neighbors(dom[i + 1])
    seen = np.zeros_like(dom[6])
    restore = np.ones(len(idx), bool)
    for group in RSET:
        v = np.zeros_like(dom[6])
        for i in group:
            v |= dom[i]
        restore &= n(v) >= len(group)
        seen |= v
    restore &= ~np.any((t(h) | t(q)) & ~seen[1:-1], axis=0)
    take = np.flatnonzero(restore)
    if not len(take):
        return None
    data = np.zeros((96, len(h) + 2, len(take)), u16)
    data[0, 1:-1] = h[:, idx[take]]
    data[1, 1:-1] = q[:, idx[take]]
    for i in range(6, 100):
        np.take(dom[i], take, axis=1, out=data[i - 4])
    if k:
        data >>= 1
    return data


def bit_sites(v):
    while v:
        t = v & -v
        yield t
        v -= t


def scalar(h, domains):
    # All sites fit in 16 columns with a free border; restrict to the 64
    # marked positions. Propagation across gaps permits repeated ordinary P.
    fields = (h.bit_length() + 15) // 16 + 1
    grid = (1 << (16 * fields)) - 1
    left = grid // 65535
    right = left << 15
    vacant = grid ^ h

    def nb(v):
        return ((v & ~right) << 1) | ((v & ~left) >> 1) | (v << 16) | (v >> 16)

    def advance(v, gap, unavailable):
        if gap == 1:
            return nb(v)
        empty = vacant & ~unavailable
        for d in range(gap - 1):
            v = nb(v) & empty
        return nb(v)

    must = 0
    for v in domains:
        if not v:
            return None
        if not v & (v - 1):
            if must & v:
                return None
            must |= v
    npos = len(POSITIONS)
    gaps = [j - i for i, j in zip(POSITIONS, POSITIONS[1:])]

    def solve(vals, used):
        while True:
            prev = used
            seen = seen2 = 0
            for i, v in enumerate(vals):
                if not v:
                    return None
                if v & (v - 1):
                    v &= ~used
                    if i:
                        v &= advance(vals[i - 1], gaps[i - 1], used)
                    if i + 1 < npos:
                        v &= advance(vals[i + 1], gaps[i], used)
                    vals[i] = v
                    if not v:
                        return None
                    if not v & (v - 1):
                        used |= v
                if i and not v & advance(vals[i - 1], gaps[i - 1], used):
                    return None
                seen2 |= seen & v
                seen |= v
            if h & ~seen:
                return None
            unique = h & ~seen2
            best, choice = 999, None
            for i, v in enumerate(vals):
                if not v & (v - 1):
                    continue
                if v & unique:
                    if (v & unique).bit_count() > 1:
                        return None
                    vals[i] = v & unique
                    used |= vals[i]
                elif v.bit_count() < best:
                    best, choice = v.bit_count(), i
            if used == prev:
                break
        if choice is None:
            return vals
        for z in bit_sites(vals[choice]):
            child = vals.copy()
            child[choice] = z
            answer = solve(child, used | z)
            if answer is not None:
                return answer
        return None

    return solve(domains, must)


def scalar_batch(H, ds, count, trace=False):
    a = np.stack([H] + [ds[i] for i in POSITIONS]).transpose(2, 0, 1).astype("<u2", copy=False)
    for r in a:
        count[0] += 1
        hh, *dd = [int.from_bytes(v.tobytes(), "little") for v in r]
        ans = scalar(hh, dd)
        if ans:
            count[1] += 1
            if trace:
                print("possible", hex(hh), [x.bit_length() - 1 for x in ans], flush=True)


def rapidgen(d, a1, a2, select, show=False, bmax=8192):
    allw = np.zeros(12, np.int64)
    for A, e, k, T, B in pairs(d, a1, a2, select):
        w = np.zeros(12, np.int64)
        x, y = describe(T), describe(B)
        pending = []
        size = 0

        # The cut row in the upper half has odd indices at columns of parity k.
        def emit(pending):
            i, j, room = map(np.concatenate, zip(*pending))
            for z in range(0, len(i), bmax):
                r = i[z : z + bmax]
                s = j[z : z + bmax]
                upper = int(x[1][r].max())
                lower = int(y[1][s].max())
                h = np.vstack(
                    (np.take(T.data[upper - 1 :: -1], r, axis=1), np.take(B.data[:lower], s, axis=1))
                )
                h <<= 2
                phase = k ^ ((upper - 1) % 2)
                sl = unpack(room[z : z + bmax])
                ids = rapid(h, phase, sl)
                w[9] += len(ids)
                if not len(ids):
                    continue
                h = np.take(h, ids, axis=1)
                sl = np.take(sl, ids, axis=1)
                bundle = fastsecond(h, phase, sl)
                if bundle is not None:
                    w[10] += bundle.shape[-1]
                    yield bundle

        for t, b, s in screen(T, B, A, k, check_half, w, 21):
            w[6] += len(t[-1]) + len(b[-1])
            for i, j, sl in packed_pairs(t, b, s, w):
                good = table(x, y, i, j)
                idx = np.flatnonzero(good)
                if len(idx):
                    pending.append((i[idx], j[idx], sl[idx]))
                    size += len(idx)
                    w[8] += len(idx)
                if size >= 163840:
                    yield from emit(pending)
                    pending = []
                    size = 0
        if size:
            yield from emit(pending)
            pending = []
        allw += w
        if show and w[8]:
            log("boards", A, e, k, *w[2:11])
    log("paired, screened and propagated", *allw)


def complete_search(store, a1=28, a2=56, select=None):
    count = [0, 0]
    waiting = []
    size = 0

    def verify():
        ceiling = max(a.shape[1] for a in waiting)
        # One exterior row is present at either end of each subarray.
        buf = np.zeros((96, ceiling, size), u16)
        offset = 0
        for a in waiting:
            j = offset + a.shape[-1]
            buf[:, : a.shape[1], offset:j] = a
            offset = j
        waiting.clear()
        h, mandatory = buf[:2]
        ids, ds = sweep(h, 1, mandatory, [None] * 6 + list(buf[2:]), 4)
        if len(ids):
            scalar_batch(h[:, ids], ds, count, True)

    for data in rapidgen(store, a1, a2, select, True):
        waiting.append(data)
        size += data.shape[-1]
        if size >= 3072:
            verify()
            size = 0
    if size:
        verify()
    log("DFS candidates and survivors", count)
    assert count[1] == 0, "A surviving assignment requires further analysis"


def main():
    assert verify_walk(WALK)[0] == 48
    print("S100a", S)
    print("48 contacts", WALK)
    assert "QHQ" not in MARK
    assert MARK.index("H") == 6
    assert [i + 1 for i, c in enumerate(MARK) if c == "Q"] == [8, 19, 25, 38, 44, 55, 58, 87, 98]
    assert [p.span() for p in re.finditer("H{5,}", MARK)] == [
        (19, 24),
        (38, 43),
        (44, 54),
        (58, 65),
        (76, 83),
    ]
    store = Pieces()
    store.p = 21
    Strips(21).generate(store)
    log("stored", int(store.total.sum()))
    complete_search(store)
    print(json.dumps({"interval": ["48", "49"]}))


if __name__ == "__main__":
    main()
