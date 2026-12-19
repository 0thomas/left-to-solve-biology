"""Sharp weak-focus and explicit three-cycle certificate for the Lu et al. SIRS field.

See README.md for the analytic steps and the dictionary of variables.  Every
polynomial check uses rational coefficients. No third-party packages,
sampling, tolerance or floating-point arithmetic are needed.
"""

import json
from fractions import Fraction as Q
from math import comb


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


class Poly:
    """Sparse rational polynomial. A monomial is a sorted string of variable names."""

    def __init__(self, terms):
        self.terms = {key: Q(val) for key, val in terms.items() if val}

    @staticmethod
    def lift(value):
        if isinstance(value, Poly):
            return value
        return Poly({"": value})

    def __add__(self, other):
        out = self.terms.copy()
        for key, value in self.lift(other).terms.items():
            out[key] = out.get(key, 0) + value
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -value for key, value in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        right = self.lift(other)
        for a, va in self.terms.items():
            for b, vb in right.terms.items():
                key = "".join(sorted(a + b))
                out[key] = out.get(key, 0) + va * vb
        return Poly(out)

    __rmul__ = __mul__

    def __truediv__(self, constant):
        return self * Q(1, constant)

    def __pow__(self, exponent):
        check(isinstance(exponent, int) and exponent >= 0, "power")
        result = self.lift(1)
        for _ in range(exponent):
            result *= self
        return result

    def diff(self, variable):
        return Poly({word.replace(variable, "", 1): coeff * word.count(variable)
                     for word, coeff in self.terms.items() if variable in word})


def variables(names):
    return tuple(Poly({name: 1}) for name in names)


def equal(lhs, rhs, label):
    diff = Poly.lift(lhs) - rhs
    check(not diff.terms, f"{label}: residual {diff.terms}")


def quotient(num, den, degree):
    """Truncated power series with coefficients in Q or Q[variables], den[0] = 1."""
    equal(den[0], 1, "unit constant")
    coefficients = []
    for n in range(degree + 1):
        previous = sum(den[j] * coefficients[n-j] for j in range(1, min(n+1, len(den))))
        coefficients.append((num[n] if n < len(num) else 0) - previous)
    return coefficients


def check_reduction():
    """Polynomial identities before and after the shift and time change."""
    x, y, w, p, m, K, A = variables("xywpmKA")
    r = p + K
    V = 1 - r*x + A*x**2
    # S=1/K-x-y, I=1+x, R=m/p+y. The time multiplier is V/(1+x).
    gain = 1 - K*(x+y) - V
    equal(gain, p*x - A*x**2 - K*y, "planar velocity")
    # Replace K*y by p*x-A*x^2-w in the equation for (1+x) w'.
    wdot = (1+x)*(p-2*A*x)*w - V*(K*m*x - p*(p*x - A*x**2 - w))
    t = K*m - p**2
    c, h = 2*A - p*(1+r), A*(2+p)
    equal(wdot, -x*(c+h*x)*w - x*V*(t+p*A*x), "Lienard coefficients")
    u, = variables("u")
    equal(V*(1+u*x), 1 + (u-r)*x + (A-r*u)*x**2 + A*u*x**3, "cubic")
    equal(4*A*(1+r+A)-(r+2*A)**2, 4*A-r**2, "admissibility")


def residuals(L, B, C, c, h):
    """Eliminate even powers of the energy coordinate z, using z^2=G(x)."""
    cubic = [1, L, B, C]
    values = quotient([c, h], cubic, 5)
    # G' = 2*x*cubic/(1+x). Only G through x^5 is needed.
    integ = quotient(cubic, [1, 1], 3)
    G = [0, 0] + [Q(2, n+2)*v for n, v in enumerate(integ)]
    equal(G[2], 1, "energy normalization")
    # After removing the constant, remove the coefficients of z^2 and z^4.
    rem = [values[n] - values[2]*G[n] for n in range(6)]
    fifth = rem[5] - rem[4]*2*G[3]  # [x^5]G^2 = 2*[x^3]G
    return rem[1], rem[3], fifth


def check_focus():
    L, B, C, c, h = variables("LBCch")
    equal(residuals(L, B, C, c, h)[0], h-c*L, "first odd coefficient")
    r1, r3, _ = residuals(L, B, C, c, c*L)
    equal(r1, 0, "linear cancellation")
    equal(3*r3, c*(B*(5*L-2)-3*C), "third odd coefficient")
    r1, r3, r5 = residuals(L, B, B*(5*L-2)/3, c, c*L)
    equal(r1, 0, "linear term on common zero set")
    equal(r3, 0, "cubic term on common zero set")
    equal(45*r5, -2*c*B*(L-1)*(35*L*(L-1)+6), "fifth odd coefficient")
    # c=h/L and B=3*C/(5*L-2), with h,C positive. L=1 and L=0
    # cannot occur. For the two possible ranges the last factor is positive.
    s, = variables("s")
    for ell in (-s, 1+s):
        positive(35*ell*(ell-1)+6, "nonvanishing factor")
    last_jet = (r1, r3, r5)
    return next(j for j, term in enumerate(last_jet, 1) if term.terms)


def positive(poly, label):
    """All coefficients nonnegative and at least one positive, in positive variables."""
    check(poly.terms and all(c > 0 for c in poly.terms.values()), label)


def check_locus():
    """Solve the first two focus equations together by a linear system."""
    r, u, X, Y = variables("ruXY")
    J, V, W = 1+3*X, 2+Y, 3+Y+5*X
    E = 1-(7+5*Y)*X-10*X**2
    L = u-r
    P, M = X*(2-5*L)-u, r*J-u*W
    # A=ru/J, p=2r/V. F=h-cL and H=B(5L-2)-3C.
    JVF = r*u*(2*r+2*V) - (2*r*u*V-2*r*J*(1+r))*L
    JH = (r*u-r*u*J)*(5*L-2) - 3*r*u**2
    equal(JVF, -2*r*((1-L)*M+u*P), "linear reduction of F")
    equal(JH, 3*r*u*P, "linear reduction of H")
    equal(J*P-5*X*M, 2*X*J-E*u, "solve for u")
    equal(W*P-(1+5*X)*M, 2*X*W-E*r, "solve for r")
    equal((1+5*X)*J-5*X*W, E, "linear determinant")
    equal(W-J, 2+Y+2*X, "r greater than u")
    equal(4-W, 1-Y-5*X, "denominator domain")
    # mu/p=(p+A/u)/K, K=pY/2, r=pV/2.
    equal(2*J+V, 4+Y+6*X, "rate ratio")
    # On P=0 substitute u=X(2+5r)/(1+5X) in M.
    equal((1+5*X)*r*J-X*(2+5*r)*W, E*r-2*X*W, "restricted M")
    # The sign of the final coefficient when c,B,L are all negative.
    a, b, s = variables("abs")
    positive(-2*(-a)*(-b)*(-s-1)*(35*s*(s+1)+6), "stable sign")


def check_projection():
    """Strict monotonicity at fixed rate ratio lambda, including both boundaries."""
    X, Y, s = variables("XYs")
    J = 1+3*X
    equal(4+Y+6*X-5*Y*J, 4*(1-Y-5*X)+X*(26-15*Y), "lambda > 5")
    # ell = mu/p.  On the physical region ell > 5. Substitute ell=5+s.
    ell = 5+s
    n, d = 4+6*X, ell*J-1
    dy = n.diff("X")*d - n*d.diff("X")
    equal(dy, -6*(ell+1), "Y decreases at fixed lambda")
    positive(d, "denominator of Y")
    positive(n*d + X*dy, "X*Y increases")
    positive(5*d**2 + dy, "5X+Y increases")
    # E=1-7X-5XY-10X^2 decreases. The other factor of p is
    # (3+Y+5X)/(2+Y) = 1+(1+5X)/(2+Y), also strictly monotone.
    equal(3+Y+5*X, (2+Y)+(1+5*X), "p numerator")
    den = (1-5*X)*J
    equal((1-5*X)*d-n, ell*den-(5+X), "admissibility boundary")
    equal(1-(7+5*(1-5*X))*X-10*X**2, 1-12*X+15*X**2, "boundary E")
    equal(4*X*(3+(1-5*X)+5*X), 16*X, "boundary p numerator")
    positive(den-(5+X)*den.diff("X"), "boundary lambda derivative")


def sharp_thresholds():
    """Isolate both intersections by rational bisection. All outputs are bounds."""
    def boundary(x):
        lam = (5+x)/((1-5*x)*(1+3*x))
        rate = 16*x/((3-5*x)*(1-12*x+15*x*x))
        return lam, rate

    def isolate(offset):
        lo, hi = Q(0), Q(1, 20)

        def below(x):
            lam, rate = boundary(x)
            return rate*(lam+offset) < 1

        check(below(lo) and not below(hi), "initial bracket")
        for _ in range(70):
            mid = (lo+hi)/2
            if below(mid):
                lo = mid
            else:
                hi = mid
        check(below(lo) and not below(hi), "root bracket")
        return boundary(lo), boundary(hi)

    (lam_lo, _), (lam_hi, _) = isolate(1)
    (_, rate_lo), (_, rate_hi) = isolate(0)
    check(Q("5.28587504683198") < lam_lo < lam_hi < Q("5.28587504683200"),
          "sharp lower threshold for mu/p")
    check(Q("0.18763272601736") < rate_lo < rate_hi < Q("0.18763272601738"),
          "sharp upper threshold for p")


# The additional constructive certificate. Its coefficient polynomials use just
# the single letter Z, standing for epsilon^2. The short Taylor divisions are
# ONLY for constructing H. The final estimate uses full polynomial products.

def coeff(p, i):
    return Poly.lift(p).terms.get("Z"*i, Q(0))


def short(numerator, denominator=1):
    """Polynomial through Z^3 of a power series quotient."""
    c = coeff(denominator, 0)
    check(c != 0, "regular formal division")
    a = [coeff(numerator, i)/c for i in range(4)]
    b = [coeff(denominator, i)/c for i in range(4)]
    return Poly({"Z"*i: v for i, v in enumerate(quotient(a, b, 3))})


def derivative(n, field, energy):
    """Homogeneous degree n of grad(H) dot field, in variables x and v.

    Entry j of each list for degree m is the coefficient of x^(m-j) v^j.
    The input may include the linear part (check) or omit it (construction).
    """
    result = [Poly.lift(0)]*(n+1)
    for k, (dx, dv) in field.items():
        m = n+1-k
        for j, a in enumerate(energy.get(m, [])):
            if m > j:
                for i, b in enumerate(dx):
                    result[i+j] += (m-j)*a*b
            if j:
                for i, b in enumerate(dv):
                    result[i+j-1] += j*a*b
    return result


def build_energy(T, nonlinear):
    """Construct H through degree 14 using rotation with quadratic E=T*x^2+v^2."""
    energy = {2: [T, 0, 1]}
    focus = {}
    for n in range(3, 15):
        rem = derivative(n, nonlinear, energy)
        rhs = [-v for v in rem]
        if n % 2 == 0:
            # Remove the average over the ellipse. The weight is the mean
            # of cos(theta)^(n-2i) sin(theta)^(2i) over a whole turn.
            m = n//2
            weight = Q(comb(2*m, m), 4**m)
            avg = 0
            for i in range(m+1):
                avg += weight * rem[2*i] * T**i
                if i < m:
                    weight *= Q(2*i+1, 2*m-2*i-1)
            focus[m-1] = short(avg, T**m)
            for i in range(m+1):
                rhs[2*i] += focus[m-1]*comb(m, i)*T**(m-i)
        # Rotation sends h to T*(j+1)*h[j+1]-(n-j+1)*h[j-1].
        # Solve the two parities separately, setting h[n]=0 when n is even.
        # Index n+1 also gives the zero boundary value h[-1].
        h = [Poly.lift(0)]*(n+2)
        for j in range(0, n, 2):
            h[j+1] = short(rhs[j]+(n-j+1)*h[j-1], (j+1)*T)
        for j in range(n if n % 2 else n-1, 0, -2):
            h[j-1] = short((j+1)*T*h[j+1]-rhs[j], n-j+1)
        energy[n] = h[:-1]
    return energy, focus


EPS = Q(1, 10000)


def magnitude(poly, power=0):
    """Absolute coefficient sum after Z=epsilon^2, times epsilon^power."""
    total = Q(0)
    for word, c in Poly.lift(poly).terms.items():
        check(set(word) <= {"Z"}, "univariate bound")
        exponent = 2*len(word)+power
        check(exponent >= 0, "unresolved singular term")
        total += abs(c)*EPS**exponent
    return total


def relative_bound(row, power=0):
    """Bound a homogeneous row divided by E, times epsilon^power, on E<=16Z."""
    n = len(row)-1
    total = Q(0)
    for j, c in enumerate(row):
        # Pair min(n-j,j) factors using 2*abs(x*v) <= 7 E.
        weight = Q(7**(n-j), 2**min(n-j, j))
        total += weight*magnitude(c, power+n-2)
    return 4**(n-2)*total


def positive_on_segment(poly, label):
    check(coeff(poly, 0) > magnitude(poly-coeff(poly, 0)), label)


def family(p, mu, K0, A0):
    Z, = variables("Z")
    K = K0-Q(11997, 30000)*Z
    A = A0-Q(1711, 30000)*Z
    tau = 9*Z**3
    r = p+K+tau
    h = p+tau/2
    T = K*mu-h**2
    M = K*mu-p*h
    positive_on_segment(K-Q(1, 25), "K lower")
    positive_on_segment(1-K, "K upper")
    positive_on_segment(A, "A")
    positive_on_segment(4*A-r**2, "admissible incidence")
    positive_on_segment(T-Q(1, 49), "energy lower")
    positive_on_segment(1-h, "coordinate shear")
    # x=I-1, y=R-mu/p, v=Ky-hx. Multiply the original field by V.
    nonlinear = {2: ([tau/2-A, -1], [h*(A-tau/2)-r*M, r*p+h]),
                 3: ([-A], [A*(M+h), -p*A])}
    field = {1: ([tau/2, -1], [T, tau/2]), **nonlinear}
    x, v = variables("xv")
    dx = (1+x)*(tau*x/2-v-A*x**2)
    dv = (1-r*x+A*x**2)*(M*x-p*v)-h*dx
    for component, expression in enumerate((dx, dv)):
        rebuilt = sum(c*x**(k-j)*v**j for k, pair in field.items()
                      for j, c in enumerate(pair[component]))
        equal(rebuilt, expression, "unfolded planar field")
    energy, focus = build_energy(T, nonlinear)
    leading = [coeff(focus[j], 0) for j in range(1, 4)]
    check(leading == [0, 0, Q(-195670215, 814415872)], "raw field at zero")
    cubic = [Q(9), coeff(focus[1], 2), coeff(focus[2], 1), leading[2]]
    check(cubic == [9, Q(-337841859963, 28900000000),
                    Q(993386043, 295936000), Q(-195670215, 814415872)],
          "cubic in the certificate")
    # Every check below is on exact, untruncated polynomials.
    u0 = u1 = b0 = b1 = f0 = f1 = Q(0)
    for n, row in energy.items():
        if n > 2:
            bound = relative_bound(row)
            u0 += bound
            u1 += bound*Q(n-2, 2)
    for k, (dx, dv) in nonlinear.items():
        # x v' - v x' = E plus these degree k+1 terms.
        rotation = [Poly.lift(0)]*(k+2)
        for j, c in enumerate(dv):
            rotation[j] += c
        for j, c in enumerate(dx):
            rotation[j+1] -= c
        bound = relative_bound(rotation)
        b0 += bound
        b1 += bound*Q(k-1, 2)
    for n in range(2, 17):
        row = derivative(n, field, energy)
        # Subtract epsilon^6 E times the cubic evaluated at E/epsilon^2.
        if n % 2 == 0 and n <= 8:
            m = n//2
            for i in range(m+1):
                row[2*i] -= cubic[m-1]*Z**(4-m)*comb(m, i)*T**(m-i)
        bound = relative_bound(row, -6)
        f0 += bound
        f1 += bound*Q(n-2, 2)
    check(u0 < Q(1, 200) and u1 < Q(1, 400), "star-shaped levels")
    check(b0 < Q(1, 200) and b1 < Q(1, 400), "rotation")
    check(f0 < Q(3, 10) and f1 < 1, "radial error")
    return count_annuli(cubic)


def bernstein(cubic, a, b):
    """Cubic Bernstein coefficients on [a,b], computed from endpoint derivatives."""
    a0, a1, a2, a3 = cubic

    def value(x):
        return a0+x*(a1+x*(a2+x*a3))

    def slope(x):
        return a1+x*(2*a2+x*3*a3)

    return (value(a), value(a)+(b-a)*slope(a)/3,
            value(b)-(b-a)*slope(b)/3, value(b))


def count_annuli(cubic):
    # q=H/Z and s=E/Z. The domain s<=16 has q<17.
    levels = list(map(Q, ("0", "0.9", "1.2", "3.6", "4.1", "8.7", "9.5", "17")))
    log_deriv = [i*c for i, c in enumerate(cubic)]
    count, direction = 0, 1
    for i, (lo, hi) in enumerate(zip(levels, levels[1:])):
        a, b = lo*200/201, min(hi*200/199, Q(16))
        check(0 <= a < b, "nonempty band")
        values = bernstein(cubic, a, b)
        if i % 2 == 0:
            check(min(direction*v for v in values) > Q(1, 2), "gap sign")
        else:
            slopes = bernstein(log_deriv, a, b)
            check(max(map(abs, values)) < 6, "band magnitude")
            check(min(-direction*v for v in slopes) > 5, "band monotonicity")
            count += 1
            direction *= -1
    return count


def witness():
    """Start with original model parameters. Recover all scaled quantities."""
    b, d, k, delta, m, alpha, beta = map(Q, (
        "3689/2322", "7/129", "43/1105", "11/129", "122/129", "1/130", "-189/1105"))
    check(min(b, d, k, delta, m, alpha) > 0 and beta**2 < 4*alpha, "physical rates")
    check(d+m == 1, "time units")
    S, I, R = Q(43, 2), Q(1), Q(61, 9)
    p = d+delta
    D0 = 1+beta+alpha
    flow = k*I*S/D0
    check((b-d*S-flow+delta*R, flow-(d+m)*I, m*I-p*R) == (0, 0, 0),
          "endemic equilibrium")
    K, r, A = k/D0, -(beta+2*alpha)/D0, alpha/D0
    t = K*m-p**2
    check(r == K+p and t == Q(136, 5547), "Hopf condition")
    u = p*A/t
    X, Y = (r*u/A-1)/3, 2*K/p
    check((X, Y) == (Q(1, 51), Q(2, 3)), "locus point")
    L, B, C = u-r, A-r*u, A*u
    c, h = 2*A-p*(1+r), A*(2+p)
    odd = residuals(L, B, C, c, h)
    check(odd == (0, 0, Q(24639953, 543637222214)), "order-three witness")
    order = next(j for j, value in enumerate(odd, 1) if value)
    cycles = family(p, m, K, A)
    check(cycles == order, "two methods agree")
    return cycles


def enclosure():
    check_reduction()
    upper = check_focus()
    check_locus()
    check_projection()
    sharp_thresholds()
    lower = witness()
    check(lower == upper, "attainment")
    return [str(lower), str(upper)]


if __name__ == "__main__":
    print(json.dumps({"interval": enclosure()}))
