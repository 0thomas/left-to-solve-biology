"""S100a square lattice search. See README for derivations and credits."""

import os
import sys
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import pathlib
import struct
import subprocess
from collections import Counter, defaultdict

import numpy as np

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
    p = [0]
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
    def __init__(self, P=22, N=55):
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
                [
                    max(j * min(10, h + d - j) for j in range(d + 1))
                    for d in range(P + 1)
                ]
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
        k = np.bincount(
            (self.v[:, None] * 256 + z).ravel(), minlength=1024 * 256
        ).reshape(1024, 256)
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
        for n in range(N, 0, -1):
            ds = np.flatnonzero(V[n].any(axis=1))
            if not len(ds):
                continue
            ix, sizes = self.order(n)
            for d0 in ds:
                d = int(d0)
                for here, r, x, y, z, _ in self.transitions(
                    n, d, V[n, d], False, ix, sizes
                ):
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
                for here, r, x, y, z, count in self.transitions(
                    n, d, V[n, d], True, ix, sizes
                ):
                    child = idx[n - self.pc[y], d - self.charge[x, y], z]
                    completed = self.t[here][r] & y
                    take = bc(completed & ~x) + bc(self.ready[x, y])
                    interior = bc(completed & x)
                    scores = (
                        cost[child[:, None], np.maximum(0, span - take[:, None])]
                        + interior[:, None]
                    )
                    cost[idx[n, d, here]] = np.minimum.reduceat(
                        scores, count.cumsum(dtype=i32) - count, axis=0
                    )
        log("min interior", cost[idx[N, P, 0]])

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
            threshold = np.maximum(
                0, self.N - self.pc.astype(i32) - self.area[self.pc, d]
            )
            threshold[2 * pay > self.P + shape] = 56
            self.cut[u] = np.argsort(threshold, kind="stable", axis=1)
            hist = np.bincount(
                (self.v[:, None] * 64 + threshold).ravel(), minlength=M * 64
            ).reshape(M, 64)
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
                self.idx[
                    self.N - np.minimum(new, self.N), self.P - paid, self.id[m, y]
                ],
                need,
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
            for k1, v in enumerate(
                (new, f, paid, q0, q1, i0, i1, self.pending[m, y], y)
            ):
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
    return (
        a.astype(i32)
        + (b.astype(i32) << 8)
        + (c.astype(i32) << 16)
        + (d.astype(i32) << 24)
    )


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
        self.rec = np.zeros(len(z), bool)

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
            bc(g & pa),
            bc(g & (1023 - pa)),
            -bc(h & pa).astype(i32),
            -bc(h & (1023 - pa)).astype(i32),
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
            self,
            totals,
            entry.astype(i32),
            weight,
            pos,
            z,
            diff(z, len(pos)),
            parent,
            opposite,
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


def cohorts(T, B, A, P=22):
    # Preselect row pairs left-aligned and according to the unique cut.
    y = B.x[None, :]
    for i in range(0, len(T.x), 384):
        sl = slice(i, i + 384)
        x = T.x[sl, None]
        c = T.perim[sl, None] + B.perim[None, :] - bc(x & y)
        d = T.cut[sl, None]
        ok = (
            (c <= P)
            & (d <= c)
            & (B.cut[None, :] < c)
            & ((d < c) | (2 * A >= 55 + bc(x)))
        )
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


def join(T, B, A, k, P=22):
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
        idx = np.flatnonzero(
            ((tot + (u32(0x80808080) - target)) & u32(0x80808080)) == u32(0x80808080)
        )
        yield f, g, u[idx], v[idx], tot[idx] - target, len(tot)


class Disk(Pieces):
    def __init__(self, p=22):
        super().__init__()
        self.dir = pathlib.Path("cache" + str(p))
        self.p = p
        for path in self.dir.glob("*.bin"):
            a, e, n = map(int, path.stem.split("_"))
            self.total[a, e] += path.stat().st_size // (8 + max(0, n - 6) * 2)

    def compact(self, a, e, h, remove=False):
        path = self.dir / f"{a}_{e}_{h}.bin"
        if not path.exists():
            return None
        w = path.stat().st_size // (8 + max(0, h - 6) * 2)
        with path.open("rb") as f:
            code = np.fromfile(f, u64, count=w)
            tail = np.fromfile(f, u16).reshape((-1, w))
        return code, tail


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
    # Reproduce the initial search's loose cut. The shift
    # stays in uint16. Wrap is possible only at infeasibly small widths.
    # It can lower cap, retaining more boards. See the README.
    for k in range(10, 0, -1):
        cap = np.where((line << (10 - k)) <= rev[line], u8(k), cap)
    # Need line <= rev_w(line), i.e. (line<<(10-w)) <= rev_10(line).
    return width, height, cap


def fullpairs(d, a1, a2, select=None):
    for A in range(a1, a2):
        for e in range(A - 28, 29):
            if select is not None and select != e:
                continue
            if not (d.total[A, e] or d.total[A, A - e]):
                continue
            if not any(
                d.total[55 - A, h] for h in (27 - A + e, 28 - A + e) if 0 <= h <= 28
            ):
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


def send(p, T, B, A, e, k):
    def write(*a):
        p.write(struct.pack("<" + "i" * len(a), *a))

    def piece(d):
        w, h, c = describe(d)
        # 12 x uint16
        b = np.empty((len(w), 12), u16)
        m = d.order
        b[:, :10] = d.data[:, m].T
        b[:, 10] = w[m].astype(u16) + h[m].astype(u16) * 256
        b[:, 11] = c[m]
        p.write(b.tobytes())

    write(A, e, k, len(T.order), len(B.order))
    piece(T)
    piece(B)
    total = 0
    for f, g, u, v, s, tot in join(T, B, A, k, 22):
        if not len(s):
            continue
        total += int(f.weight[u] @ g.weight[v])
        write(len(f.pos), len(g.pos), len(s))
        for t in (f, g):
            p.write(
                np.stack((t.side.begin[t.pos], t.side.count[t.pos]), axis=1)
                .astype(i32)
                .tobytes()
            )
        if k:
            s = ((s & u32(0xFF00FF)) << 8) | ((s >> 8) & u32(0xFF00FF))
        p.write(
            np.stack((f.z[u], f.lenz[u], g.z[v], g.lenz[v], s), axis=1)
            .astype(i32)
            .tobytes()
        )
    write(0, 0, 0)
    return total


def run(a1, a2, e0=None, slot=0, mod=1, prog="./scan"):
    d = Disk(22)
    print("start", a1, a2, e0, flush=True)
    with subprocess.Popen([prog], stdin=subprocess.PIPE) as proc:
        for A, e, k, T, B in fullpairs(d, a1, a2, e0):
            if (e * 2 + k) % mod != slot:
                continue
            total = send(proc.stdin, T, B, A, e, k)
            print("sent", A, e, k, total, flush=True)
        proc.stdin.close()
        if proc.wait():
            raise ValueError(proc.returncode)


def generate():
    p = 22
    assert verify_walk(WALK)[0] == 48
    d = pathlib.Path("cache22")
    d.mkdir(exist_ok=False)
    pieces = Pieces()
    s = Strips(p)
    s.generate(pieces)
    log("stored", pieces.total.sum())
    assert pieces.total.sum() == 52406976
    assert not np.any(pieces.total[52:])
    for a, e, h in sorted(pieces.slots):
        code, tail = pieces.compact(a, e, h, True)
        with (d / f"{a}_{e}_{h}.bin").open("wb") as dst:
            code.tofile(dst)
            tail.tofile(dst)
    (d / "complete").write_text("52406976 strips\n")
    log("saved")


if __name__ == "__main__":
    if sys.argv[1:] == ["build"]:
        generate()
    elif sys.argv[1:] == ["recount"]:
        assert pathlib.Path("cache22/complete").is_file()
        run(28, 55, prog="./recount")
    else:
        assert pathlib.Path("cache22/complete").is_file()
        run(*[None if v == "-" else int(v) for v in sys.argv[1:]])
