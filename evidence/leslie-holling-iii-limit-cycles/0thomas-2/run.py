"""Rigorous orbit count for one rational Leslie system, Python 3.12."""

import json
from fractions import Fraction as Q
from itertools import pairwise
from math import ceil, floor, isqrt, lcm

if not __debug__:
    raise RuntimeError("The verifier needs assertions.")

A = Q("0.59")
B = Q("1.0332")
k = Q("0.2")
s = Q("0.803770667")
m = (1 - k) * (1 - k * A) * (1 - k * B)
p = k * (1 - A) * (B - 1)
t = k * (A + B - 2)
r0 = (1 - k - s) * (1 - k * A) * (1 - k * B)
r1 = 2 * r0 - s * k * (A + B - (1 + k) * A * B)
r2 = m - s
C = Q(1, 16)
S = 2**132
T = 2**102
coefficients = (p, t, -k, m * C, r0, r1, r2)
L = lcm(*(x.denominator for x in coefficients))
CO = tuple(int(x * L) for x in coefficients)
LD = T * L * S**3


def conv(a, b, i):
    v = 0
    for j in range(i + 1):
        v += a[j] * b[i - j]
    return v


def tail(a, b, N):
    # Sum |a[i] b[j]| over i+j >= N. Each length is N or N+1.
    cum = tot = 0
    if len(b) > N:
        cum = abs(b[N])
    for i in range(len(a)):
        tot += abs(a[i]) * cum
        if i < N:
            cum += abs(b[N - 1 - i])
    return tot


def norm(a):
    return sum(map(abs, a))


def jet(u0, v0, h, N):
    # Polynomial in t, 0 <= t <= 1. Its residual is checked in l1.
    a, b, c, d, e, f, g = CO
    U, V = [u0], [v0]
    Y, top, H = [], [], []
    div = []
    for i in range(N):
        Y.append(conv(U, U, i))
        v2 = conv(U, V, i) * S
        u3 = conv(Y, U, i)
        v3 = conv(Y, V, i)
        u = U[i] * S * S
        v = V[i] * S * S
        w = Y[i] * S
        P = a * u + b * w + c * u3
        M = d * (v + 2 * v2 + v3)
        R = e * v + f * v2 + g * v3
        top.append(P + M)
        H.append(16 * P + R)
        den = LD * (i + 1)
        U.append(h * (S * top[i] + conv(U, top, i)) // den)
        V.append(h * (16 * S * H[i] - conv(V, H, i)) // (16 * den))
        tr = (a + e) * S**3 if i == 0 else 0
        tr += (a + 2 * b + f) * u + (2 * b + 3 * c + g) * w + 3 * c * u3 + 3 * M
        div.append(h * S * (16 * tr - 2 * R) // (16 * den))
    # Recover all terms of degree >= N in the polynomial right hand side.
    # Y, O, H were stored only through degree N-1; U and V include degree N.
    nu, nv = norm(U), norm(V)
    y2 = tail(U, U, N)
    w2 = tail(U, V, N) * S
    y3 = tail(Y, U, N) + y2 * nu
    w3 = tail(Y, V, N) + y2 * nv
    du, dv = abs(U[N]) * S * S, abs(V[N]) * S * S
    pk = abs(a) * du + abs(b) * S * y2 + abs(c) * y3
    mk = abs(d) * (dv + 2 * w2 + w3)
    rk = abs(e) * dv + abs(f) * w2 + abs(g) * w3
    rx = tail(U, top, N) + (S + nu) * (pk + mk)
    ry = tail(V, H, N) + (16 * S + nv) * (16 * pk + rk)
    trk = (
        abs(a + 2 * b + f) * du
        + abs(2 * b + 3 * c + g) * S * y2
        + 3 * abs(c) * y3
        + 3 * mk
        + rk
    )
    # Differentiating a rounded coefficient at degree j costs j units.
    # One more unit covers truncation of the bound on the high degrees.
    eps = N * (N + 1) // 2 + 1
    return (
        U,
        V,
        div,
        eps + abs(h) * rx // LD,
        eps + abs(h) * ry // (16 * LD),
        eps + abs(h) * S * trk // LD,
    )


def val(a, t):
    v = 0
    for c in reversed(a):
        v = c + v * t // S
    return v


def steps(u0, v0, side=1, N=27, target=S // 10**24, diag=False):
    # The numerical choices need no trust. Each accepted arc is checked separately.
    H = 8 * T
    for i in range(500):
        for _ in range(15):
            h = side * H
            U, V, primitive, rx, ry, ri = jet(u0, v0, h, N)
            err = max(rx, ry, ri)
            lo, hi = 100, 2000
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if err * mid ** (N + 1) <= target * 1000 ** (N + 1):
                    lo = mid
                else:
                    hi = mid
            H = max(1, H * lo * 935 // 10**6)
            if err < 20 * target:
                break
        else:
            raise ArithmeticError("step size")
        end = side * sum(U) > 0 if not diag else i > 0 and v0 > 0 and sum(V) < 0
        if end:
            lo, hi = 0, S
            for _ in range(S.bit_length()):
                mid = (lo + hi) // 2
                if (-val(V, mid) if diag else side * val(U, mid)) > 0:
                    hi = mid
                else:
                    lo = mid
            h = h * hi // S
            U, V, primitive, rx, ry, ri = jet(u0, v0, h, N)
        yield h, U, V, primitive, rx, ry, ri, end
        if end:
            return
        u0, v0 = sum(U), sum(V)
    raise ArithmeticError("arc unfinished")


# Outer enclosures in fixed-point units. All bounds and step choices use integers.
def up(a, b):
    return -((-a) // b)


def mul(a, b):
    return up(a * b, S)


def ratio(a, b):
    assert b > 0
    return up(a * S, b)


class Box:
    """An interval [lo/S, hi/S]. Integer operands also represent multiples of 1/S.

    Use times(n) and divide(n) for multiplication and division by an unscaled n.
    """

    __slots__ = ("h", "lo")

    def __init__(self, lo, h):
        assert lo <= h
        self.lo = lo
        self.h = h

    def pad(self, e):
        return Box(self.lo - e, self.h + e)

    def __neg__(self):
        return Box(-self.h, -self.lo)

    def __add__(self, y):
        if isinstance(y, Box):
            return Box(self.lo + y.lo, self.h + y.h)
        return Box(self.lo + y, self.h + y)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if isinstance(y, Box):
            a, b, c, d = self.lo * y.lo, self.lo * y.h, self.h * y.lo, self.h * y.h
            return Box(min(a, b, c, d) // S, up(max(a, b, c, d), S))
        a, b = self.lo * y, self.h * y
        return Box(min(a, b) // S, up(max(a, b), S))

    __rmul__ = __mul__

    def __abs__(self):
        return max(-self.lo, self.h)

    def times(self, n):
        return Box(self.lo * n, self.h * n) if n >= 0 else Box(self.h * n, self.lo * n)

    def divide(self, n):
        assert n > 0
        return Box(self.lo // n, up(self.h, n))

    def __repr__(self):
        return f"[{self.lo}, {self.h}] / {S}"


def exact(q):
    return Box(floor(q * S), ceil(q * S))


def cover(a):
    lo = h = a[0]
    for v in a[1:]:
        if v > 0:
            h += v
        else:
            lo += v
    return Box(lo, h)


def der(a):
    return [(i + 1) * v for i, v in enumerate(a[1:])]


def exp_up(x):
    # exp(x) <= (1-x/4096)^(-4096)
    assert abs(x) < 20 * S
    h = up(4096 * S * S, 4096 * S - x)
    for _ in range(12):
        h = mul(h, h)
    return h


def orient(f, g, wt=1):
    f = f * wt
    # Normalization is heuristic. The determinant test below is definitive.
    a = max(abs(f), abs(g))
    return (-g * S // a, f * S // a)


def hull(a, b):
    return Box(min(a, b), max(a, b))


def d_range(X, Y, nx, ny):
    return X * ny - Y * nx


def disk_bounds(U, V):
    # Coordinatewise derivative bounds on a complex bidisc |u|<=U, |v|<=V.
    a, b, c, d, e, f, g = map(abs, CO)
    P0 = U * (a * S * S + U * (b * S + c * U))
    P1 = a * S * S + 2 * b * S * U + 3 * c * U * U
    P2 = 2 * b * S + 6 * c * U
    M0 = d * (S + U) ** 2
    M1 = 2 * d * (S + U)
    R0 = e * S * S + f * S * U + g * U * U
    R1 = f * S + 2 * g * U
    F1 = P0 + V * M0 + (S + U) * (P1 + M1 * V + M0)
    G1 = 16 * P0 + V * R0 + (S + V) * (16 * P1 + R1 * V + R0)
    Tr1 = P1 + (S + U) * P2 + R1 * S + (3 * M1 + R1) * V + 3 * M0 + R0
    return up(F1 + G1, L * S * S), up(Tr1, L * S)


def linear_polys(u, v, nx, ny):
    # Coefficients in a formal transverse variable y for f,g and div.
    # All operations below are interval operations, in fixed point.
    a, b, c, d, e, f, g = CBOX
    Y = [u * u, (u * nx).times(2), nx * nx]
    X = [Y[0] * u, (Y[0] * nx).times(3), (Y[2] * u).times(3), Y[2] * nx]
    V = [v, ny, Box(0, 0), Box(0, 0)]
    U = [u, nx, V[2], V[2]]
    Y.append(V[2])
    Z = [u * v, u * ny + nx * v, nx * ny, V[2]]
    W = [Y[i] * v + (Y[i - 1] * ny if i else 0) for i in range(4)]
    top, H, T = [], [], []
    for i in range(4):
        P = a * U[i] + b * Y[i] + c * X[i]
        M = d * (V[i] + Z[i].times(2) + W[i])
        R = e * V[i] + f * Z[i] + g * W[i]
        top.append(P + M)
        H.append(P.times(16) + R)
        T.append(
            ((a + e) if i == 0 else 0)
            + (a + b.times(2) + f) * U[i]
            + (b.times(2) + c.times(3) + g) * Y[i]
            + c.times(3) * X[i]
            + M.times(3)
            - R.divide(8)
        )
    # d0 is from the center velocity.
    top.append(V[2])
    H.append(V[2])
    T.append(V[2])
    F = [(S + u) * top[i] + nx * top[i - 1] for i in range(1, 5)]
    G = [(S - v.divide(16)) * H[i] - ny * H[i - 1].divide(16) for i in range(1, 5)]
    return F, G, T


CBOX = tuple(map(exact, coefficients))


def polyabs(values, x):
    val = 0
    for v in reversed(values):
        val = mul(abs(v) + val, x)
    return val


def complex_step(D, origin, turn, defect, nx, ny, H, u, v, W, B0, upper, total):
    # Complex enclosure. The i-th coefficient of theta*A - H*theta_0*D
    # is integrated in the transverse coordinate, giving a divisor i+1.
    fs, gs, th = linear_polys(u, v, nx, ny)
    ds = [f * ny - g * nx for f, g in zip(fs, gs)]
    co = [
        abs((origin * th[i] + turn * th[i - 1] - H * th[0] * ds[i - 1]).divide(i + 1))
        for i in range(1, 5)
    ]
    dvsum = [up(abs(y), i + 2) for i, y in enumerate(ds)]
    r = up(101 * mul(W + B0, exp_up(upper)) * S, 100 * D.lo)
    for it in range(16):
        d = D.lo - polyabs(dvsum, r)
        if d <= 0:
            raise ValueError(("w radius", r, d))
        K = ratio(mul(abs(th[0]), defect) + polyabs(co, r), d)
        if K > S * 5:
            raise ValueError(("K", r, K))
        inside = mul(W + B0, exp_up(upper + K))
        if inside * S < d * r:
            break
        r = up(101 * inside * S, 100 * d)
    else:
        raise ValueError(("diverge", r, K))
    hard = D.lo - polyabs(ds, r)
    if hard <= 0 or abs(H) * D.lo <= S * (defect + mul(r, abs(turn))):
        raise ValueError(("transverse", hard, r, D.lo))
    # Allow for variation in the normal within each step.
    ax = polyabs(fs, r)
    if u.lo - mul(abs(nx), r) <= -S or v.h + mul(abs(ny), r) >= 16 * S:
        raise ValueError(("range", r))
    out = mul(W, exp_up(total + K)) + mul(B0, exp_up(upper + K))
    return out, r, ax


def arc(
    q, side, diag=False, right_inner=False, N=26, target=S // 10**24, disk=0, bracket=0
):
    """Follow a half return or a diagonal return in the polynomial field.

    Default result is the section coordinate interval. With a bracket, enclose
    the integral of divergence for every starting point in it. For a complex
    disk, return an upper bound on the final transverse area.
    """
    # q in units S, i.e. q/S is the physical value -z on the incoming ray.
    # right_inner starts just inside the right lobe instead.
    if diag:
        u0, v0 = q, 0
        old = (S, 0)
    elif right_inner:
        u0, v0 = q, 0
        old = (0, S)
    else:
        u0, v0 = 0, -16 * q
        old = (0, -S)
    W = disk
    if bracket:
        assert not disk and not right_inner and bracket > 0
        if diag:
            # At v=0, |det(field,(1,0))| = |16 P(u)|.
            z = Q(abs(u0) + bracket, S)
            W = mul(bracket, exact(16 * z * (p + abs(t) * z + k * z * z)).h)
        else:
            assert q > bracket
            W = ceil(GAMMA * (2 * q + bracket) * bracket / S)
    r = S // (10**14 if bracket else 10**12)
    assert 0 <= bracket < r and disk >= 0
    assert side in (-1, 1)
    assert not (diag and disk) and not (diag and right_inner)
    assert not diag or side == 1
    assert diag or q > 0
    jlo = jhi = 0
    prev = -1
    upward = 0
    recross = False
    for n, (h, U, V, primitive, rx, ry, ri, end) in enumerate(
        steps(u0, v0, side, N, target, diag), start=1
    ):
        assert h * side > 0 and S % T == 0
        H = h * (S // T)
        if end:
            # Close exactly on the target section. Enlarge the defect.
            X = V if diag else U
            delta = sum(X)
            X[1] -= delta
            bound, bt = disk_bounds(norm(U) + abs(delta), norm(V) + abs(delta))
            bump = mul(abs(delta), S + mul(abs(H), bound))
            rx += bump
            ry += bump
            ri += mul(abs(delta), mul(abs(H), bt))
        u, v = cover(U), cover(V)
        du, dv = der(U), der(V)
        new = (
            ((S, 0) if diag else (0, S))
            if end
            else orient(
                side * sum(du), side * sum(dv), max(1, abs(sum(U)) * 20 // S) ** 2
            )
        )
        if right_inner and n == 1:
            old = orient(side * du[0], side * dv[0])
        nx, ny = hull(old[0], new[0]), hull(old[1], new[1])
        assert max(abs(nx), abs(ny)) <= S
        turn = up(abs(old[0] * new[1] - old[1] * new[0]), S)
        nx0 = old
        old = new
        F = cover(du).pad(rx).times(side * T).divide(abs(h))
        G = cover(dv).pad(ry).times(side * T).divide(abs(h))
        D = d_range(F, G, nx, ny)
        assert D.lo > 0, (n, side, q, D)
        B0 = mul(rx, abs(G)) + mul(ry, abs(F))
        upper = sum(max(0, t) for t in primitive) + ri
        if disk:
            raw = nx0[0] * new[1] - nx0[1] * new[0]
            turnsgn = Box((-raw) // S, up(-raw, S))
            origin = d_range(cover(du), cover(dv), nx, ny)
            try:
                W, r, ar = complex_step(
                    D,
                    origin,
                    turnsgn,
                    rx + ry,
                    nx,
                    ny,
                    H,
                    u,
                    v,
                    W,
                    B0,
                    upper,
                    sum(primitive) + ri,
                )
            except ValueError as ex:
                raise ValueError(n, ex) from ex
        else:
            a, b = disk_bounds(abs(u) + r, abs(v) + r)
            ar = mul(a, r)
            d = D.lo - ar
            assert d > 0
            geom = rx + ry + mul(r, turn)
            assert abs(H) * D.lo > S * geom
            # w'= h theta0 w + b0 + R, |R| <= K |w|.
            tmax = norm(der([0] + primitive)) + ri
            K = ratio(mul(tmax, geom + mul(abs(H), ar)), abs(H) * d // S)
            K += ratio(mul(mul(b, r), mul(abs(H), abs(D)) + geom), d)
            inside = mul(W + B0, exp_up(upper + K))
            assert inside * S < d * r, (n, inside, d)
            W = mul(W, exp_up(sum(primitive) + ri + K)) + mul(B0, exp_up(upper + K))
            assert u.lo - r > -S and v.h + r < 16 * S
            jlo -= K
            jhi += K
        if diag:
            sg = 1 if sum(V) > r else (-1 if sum(V) < -r else 0)
            if v.lo <= r and v.h >= -r:
                if n == 1:
                    assert G.h + ar < 0 and sg == -1
                elif end:
                    assert G.h + ar < 0 and prev == 1
                else:
                    assert G.lo > ar or G.h + ar < 0
                    if prev != sg:
                        assert prev == -1 and sg == 1 and G.lo > ar
                        upward += 1
            if not end:
                assert sg
            prev = sg
        elif (u.times(side)).h + mul(r, abs(nx)) >= 0:
            if not right_inner and not recross and F.h + ar < 0:
                pass
            else:
                if F.lo <= ar:
                    raise ValueError(("cross", n, u, F, ar))
                recross = True
        jlo += sum(primitive) - ri
        jhi += sum(primitive) + ri
    assert end
    assert sum(V if diag else U) == 0
    if diag:
        assert upward == 1
    else:
        assert recross
    if disk:
        return W
    if bracket:
        return Box(jlo, jhi)
    center = sum(U) if diag else sum(V)
    return Box(center, center).pad(ratio(W, d))


# Compare squared half returns in the flux variable.
GAMMA = m / (2 * C)


def sqdiff(lo, r):
    assert min(lo.lo, r.lo) > 0
    return lo.lo * lo.lo - r.h * r.h, lo.h * lo.h - r.lo * r.lo


def sign(x):
    return int(x.lo > 0) - int(x.h < 0)


def cheb_product(xs):
    # The Chebyshev expansion of the monic product of (x - node).
    c = [Box(S, S)]
    for x in xs:
        a = [-(x * v) for v in c] + [Box(0, 0)]
        a[1] += c[0]
        for j in range(1, len(c)):
            h = c[j].divide(2)
            a[j - 1] += h
            a[j + 1] += h
        c = a
    return c


def cheb_der(c):
    # T_i' = i U_{i-1}. The coefficient of T_0 in even U_n is 1.
    a = [Box(0, 0) for i in c[:-1]]
    for i in range(1, len(c)):
        for j in range(i - 1, -1, -2):
            a[j] += c[i].times(i * (2 if j else 1))
    return a


def cheb_range(c):
    return c[0].pad(sum(map(abs, c[1:])))


def scaled(lo, hi, den):
    return Box(lo * S // den, up(hi * S, den))


def interpolate(nodes, values):
    poly = [Box(0, 0) for x in nodes]
    for i, x in enumerate(nodes):
        other = nodes[:i] + nodes[i + 1 :]
        den = Box(S, S)
        for y in other:
            den = den * (x - y)
        assert sign(den)
        if den.h < 0:
            den = -den
            v = -values[i]
        else:
            v = values[i]
        value = v * Box(S * S // den.h, up(S * S, den.lo))
        for j, a in enumerate(cheb_product(other)):
            poly[j] += a * value
    return poly


# Cosines at multiples of pi/13, rounded. The actual nodes are enclosed.
COS = [1000000000, 970941817, 885456026, 748510748, 568064747, 354604887, 120536680]
NODES = [-a for a in COS] + COS[::-1]


def enclosure(lo, hi, cache):
    # p = q^2. The normalized variable is (p*S^2 - mid^2)/R.
    mid = isqrt((lo * lo + hi * hi) // 2)
    R = max(mid * mid - lo * lo, hi * hi - mid * mid)
    rho = 5 * S // 2
    assert (mid * mid) * S > rho * R
    # In w units this covers the circle |x|=rho.
    den = GAMMA.denominator
    num = GAMMA.numerator
    disk = up(num * R * rho, den * S * S)
    W1 = arc(mid, 1, disk=disk)
    W2 = arc(mid, -1, disk=disk)
    M = up((W1 + W2) * S * S * den, num * R)
    xs = []
    ys = []
    for a in NODES:
        q = isqrt((lo * lo + hi * hi + ((hi * hi - lo * lo) * a) // 10**9) // 2)
        assert lo <= q <= hi
        if q not in cache:
            cache[q] = sqdiff(arc(q, 1), arc(q, -1))
        xs.append(scaled(q * q - mid * mid, q * q - mid * mid, R))
        ys.append(scaled(*cache[q], 256 * R))  # v = z/C
    assert NODES[0] == -(10**9) and NODES[-1] == 10**9
    assert xs[0].lo == (lo * lo - mid * mid) * S // R
    assert xs[-1].h == up((hi * hi - mid * mid) * S, R)
    assert all(abs(w) <= S for w in xs)
    assert all(a.h < b.lo for a, b in pairwise(xs))
    # Product lower bound on |z|=rho from paired factors
    n = len(xs)
    assert n % 2 == 0
    lower = S
    for i in range(n // 2):
        a, b = xs[i], xs[-1 - i]
        v = rho * rho // S - mul(rho, abs(a + b)) - abs(a * b)
        assert v > 0
        lower = lower * v // S
    omega = cheb_product(xs)
    valmax = sum(map(abs, omega))
    dermax = sum(map(abs, cheb_der(omega)))
    const = ratio(mul(M, rho), (rho - S) * lower // S)
    err = mul(const, valmax)
    err1 = mul(const, dermax + ratio(valmax, rho - S))
    poly = interpolate(xs, ys)
    dpoly = cheb_der(poly)
    Y = cheb_range(poly).pad(err)
    DY = cheb_range(dpoly).pad(err1)
    sl, sr = sign(ys[0]), sign(ys[-1])
    assert sl and sr and xs[0].h < xs[-1].lo
    if sign(Y):
        assert sign(Y) == sl == sr
    elif sign(DY):
        assert sl == sr or sign(DY) == sr
    else:
        raise ValueError(("indeterminate", Y, DY))
    return sl, sr, DY


# Exact univariate polynomial operations in ascending degree.
def add(*args):
    ans = [Q(0)] * max(map(len, args))
    for a in args:
        for i, v in enumerate(a):
            ans[i] += v
    return ans


def prod(*args):
    ans = [Q(1)]
    for a in args:
        b = [Q(0)] * (len(a) + len(ans) - 1)
        for i, v in enumerate(a):
            for j, w in enumerate(ans):
                b[i + j] += v * w
        ans = b
    return ans


def check_shape():
    assert 0 < A < 1 < B < 1 / k and 0 < 1 - k < s and m > 0 and C == Q(1, 16)
    a = 1 / (k * A * B)
    b = k - 1 - 1 / A - 1 / B
    assert b * b < 4 * a
    assert (a, b, m * a) == (Q(1250000, 152397), Q(-2638588, 761985), Q(277676, 60475))
    D = [1 / a, b / a, Q(1)]
    R = [1, -k]
    M = [0, 0, m]
    P = add(prod(R, D), prod([-1], M))
    assert P == prod([-k], [-A, 1], [-1, 1], [-B, 1])

    def shift(poly):
        return add(*(prod([c], *([[1, 1]] * i)) for i, c in enumerate(poly)))

    assert shift(P) == [0, p, t, -k]
    assert shift(add(M, prod([-s], D))) == [r0, r1, r2]
    assert shift(M) == [m, 2 * m, m]
    assert all(c * L == z for c, z in zip(coefficients, CO, strict=True))
    # Trace at A is strictly negative. P'(A)<0 gives positive determinant.
    traceA = A * (-k) * (A - 1) * (A - B) + m * A * A * (1 - s / (1 - k * A))
    assert traceA < 0
    # rho = num/(s den). Check d rho / dx > 0 either side of A on (0,1).
    num = add(prod(M, D), prod([0, -1], M, R, der(D)), prod([s], R, D, D))
    den = prod(P, D)
    w = add(prod(der(num), den), prod([-1], num, der(den)))
    assert w[0] == 0
    w = w[1:]
    while w[-1] == 0:
        w.pop()
    for lo, hi in [(0, Q(1, 2)), (Q(1, 2), 1)]:
        # Positive coefficients of (1+t)^n w((lo+hi*t)/(1+t)).
        z = add(
            *(
                prod([v], *([[lo, hi]] * i), *([[1, 1]] * (len(w) - 1 - i)))
                for i, v in enumerate(w)
            )
        )
        assert min(z) > 0
    print("Three simple equilibria. Left comparison and right exclusion verified.")


def outer_count():
    # Small-q exclusion by a backward trajectory starting inside every outer orbit.
    left = 2 * S // 10**6
    inner = S // 10**6
    assert 0 < inner < (B - 1) * S
    upper = arc(left, 1)
    lower = arc(inner, -1, right_inner=True)
    assert 0 < upper.lo and upper.h < lower.lo
    # Cover the intermediate range without assuming any prior bound on oscillations.
    cache = {}
    signs = [-1]
    brackets = []
    count = 0
    for goal in [45, 56, 94, 115, 573, 650, 775, 852, 1000, 1400, 2000]:
        dest = (S * goal) // 10**6
        step = (
            17 if goal <= 775 else (11 if goal <= 1000 else (8 if goal <= 1400 else 6))
        )
        while left < dest:
            right = min(dest, left * (100 + step) // 100)
            if dest - right < left * step // 500 and right != dest:
                right = (left + dest) // 2
            # A failed estimate only requests a shorter panel. No panel is skipped.
            while True:
                assert left < right
                try:
                    sl, sr, dy = enclosure(left, right, cache)
                    break
                except ValueError:
                    right = (left + right) // 2
                    assert right > left * 1001 // 1000
            assert sl == signs[-1]
            if sr != sl:
                assert sign(dy) == sr
                signs.append(sr)
                brackets.append((left, right, sr))
            count += 1
            left = right
    assert signs == [-1, 1, -1, 1, -1]
    print(
        count, "analytic panels,", len(cache), "sample pairs. Signs", signs, flush=True
    )
    # Large q. Between tests, order the excursion endpoints by nonintersection.
    tail_grid = [
        20276,
        20568,
        20877,
        21204,
        21552,
        21923,
        22319,
        22743,
        23198,
        23688,
        24218,
        24792,
        25417,
        26101,
        26852,
        27681,
        28602,
        29631,
        30790,
        32105,
        33612,
        35357,
        37402,
        39833,
        42772,
        46398,
        50981,
        56952,
        65035,
        76533,
        94020,
        123249,
        179583,
        317398,
        868643,
        1000000,
        40000000,
    ]
    for b in tail_grid:
        right = S * b // 10**7
        assert left < right
        R = arc(left, -1)
        L = arc(right, 1)
        assert 0 < L.lo and L.h < R.lo
        left = right
    assert left == (1 / k - 1) * S
    print("Small-q test and", len(tail_grid), "outer exclusions passed.")
    return brackets


def isolate(brackets):
    # First sign check on each endpoint. Then bound the integrated divergence
    # on the WHOLE bracket containing the periodic orbit.
    rad = S // 10**17
    centers = [
        ".00005074357332501",
        ".00010549891170508",
        ".00061113886222026",
        ".00081123726039419",
    ]
    logs = []
    cen = int(S * Q("-.017182108186906345"))
    assert (A - 1) * S < cen - rad < cen + rad < 0
    for direction in [-1, 1]:
        q = cen + direction * rad
        assert sign(arc(q, 1, diag=True) - q) == direction
    logs.append(arc(cen, 1, diag=True, bracket=rad))
    assert sign(logs[0]) == 1
    for (lo, hi, sg), value in zip(brackets, centers, strict=True):
        cen = int(S * Q(value))
        assert lo < cen - rad < cen + rad < hi
        for direction in [-1, 1]:
            q = cen + direction * rad
            assert sign(arc(q, 1) - arc(q, -1)) == direction * sg
        log_mult = arc(cen, 1, bracket=rad) - arc(cen, -1, bracket=rad)
        assert sign(log_mult) == sg
        logs.append(log_mult)
    for i, b in enumerate(logs):
        print(
            "Cycle",
            i + 1,
            "log multiplier times 10^9 in",
            b.lo * 10**9 // S,
            up(b.h * 10**9, S),
        )
    assert [sign(b) for b in logs] == [1, 1, -1, 1, -1]
    return len(logs), sum(b.h < 0 for b in logs)


def main():
    check_shape()
    count, attracting = isolate(outer_count())
    print("Exactly", count, "positive periodic orbits,", attracting, "attracting.")
    print(json.dumps({"interval": [str(count)] * 2}))


if __name__ == "__main__":
    main()
