# Global attraction to a periodic orbit below the AAS threshold

**A computer-assisted proof candidate with integer arithmetic and a Lean reduction**  
@0thomas with Codex (GPT-6) · 21 December 2026

**Claim.** For the exact coefficients in the [Abernathy–Abernathy–Stevens question](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture), for each $0<N<N_0$ there is a strictly positive nonconstant periodic solution. Its orbit is unique up to translation of time among nonconstant periodic solutions with $U(0)>0$. It is orbitally asymptotically stable. Every nonnegative solution with $U(0)>0$ outside the stable set of the interior equilibrium tends in distance to that orbit. The statement concerns the differential equations in the question.

**Scope of verification.** The previous [note, desk #17792](https://github.com/0thomas/left-to-solve-biology/blob/8a5832d4665ca2b2df658d508df5a3720c5e86fd/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-3.md) gives a Lean proof throughout $0.0008164\le N<N_0$. Here Lean proves the implication from `AGlob.Basin.Peak.LocalEvents` to the result throughout $0<N\le N(0.87899)$ and proves
$$0.00081641545<N(0.87899)<0.00081641546.$$
The intervals overlap. Below I give a separate mathematical proof of `LocalEvents` using a new C++20 and Python integer checker. That step is external to Lean. The only required numerical input files are the band table in the Lean source and the midpoint split instructions below. No previously computed approximation to any solution is trusted. Independent review of the analytic estimates, the correspondence with the Lean hypotheses and the code is requested.

**Prior work.** This builds directly on [@rdrd111, PR #590](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/590), version `75d0039dd901fbbda1aafd123d0c252f9f083d1f`. That earlier candidate gives the two entry families, peak coordinates, bands, proof strategy, choices of prediction and the idea of transporting a correlated error set with a time polynomial. Its wider binary64 run supplied the initial subdivisions. I reimplemented the validation using fixed-point integers and exact fractions, with a different matrix integral estimate and two extra splits. In particular, the arithmetic argument does not require an IEEE 754 error budget. The appended standalone Lean file supplies the deductions from the local tests, including the global dynamical conclusion. It uses [PR #10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/10) by @brightburrow, [PR #219](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/219) by @Sy-Zhang and [PR #1127](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1127), [PR #1126](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1126) and the strict crossing lemma from [PR #1125](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1125) by @rdrd111. The near-threshold proof credits [@rdrd111, desk #7774](https://github.com/rdrd111/left-to-solve-biology/blob/daa09f1b5532da2d0e1fa3f45fd511a248f623a3/notes/oncolytic-virotherapy-abernathy-conjecture/rdrd111-5.md) for the interpolated energy and data. The original conjecture is in [AAS, `5](https://www.aimspress.com/fileOther/PDF/Math/math-05-05-265.pdf#page=14).

## 1. What must be checked

Use the constants $d=\delta_I$, $e=\delta_E$, $f=\delta_V$, $k=e/c$, $g=\alpha d/f$ and $m=kg$. Write $Y=I/k$, $Z=E$, $W=V/m$, $h=N/(fm)$ and $\ell(x)=x_0+kx_1+x_2+mx_3$. In these coordinates
$$
 U'=U(1-\ell(U,Y,Z,W)),\qquad Y'=gUW-(d+Z)Y,\qquad
 Z'=e(Y-Z),\qquad W'=f(Y+h-W).
$$
The equilibrium is $(p,q,q,v)$, where
$$
 v=\frac{g-db}{gm+g(1+k)b+b^2},\qquad
 q=bv,\qquad p=b(d+q)/g,\qquad h=(1-b)v,\qquad N(b)=fmh.
$$
The present parameter range is $0.87899\le b<1$, with $N(b)$ strictly decreasing. At the endpoint $b=1$ the computation only needs to extend the formulas continuously. The theorem does not include zero infusion.

A peak has $Y'=0$ and $a=Y-q>0$. Write $\Phi$ for the two functions `offS`, `offT`, evaluated by `offset`. Given $(a,u,w)$ set $(S,T)=\Phi(b,a)+(u,w)$. The section chart `put` uses
$$
 Y=q+a,\quad Z=q+a(1-S),\quad W=(v+a)(1-aT),\quad U=(d+Z)Y/(gW).
$$
The inverse reads $a$ and subtracts $\Phi(b,a)$ from $((Y-Z)/a,(Y+h-W)/(a(Y+h)))$. The profile is part of the coordinate definition. It needs no fitting estimate.

For each of 41 successive bands let $l,H,d_s,d_t$ be its four section bounds as read from `rows`. Let $B$ be the closed box $[l,H]\times[-d_s,d_s]\times[-d_t,d_t]$ and $D$ the same with $0<a\le7.25$. Let $E$ be the five-row union `entry` in the Lean file. The jobs establish these assertions.

| Group | Requirement | Jobs | Integrated leaves | Excluded leaves |
|---|---|---:|---:|---:|
| 0 | A contracting return from $B$ to its interior | 41 | 585 | 0 |
| 1 | Progress from each side of $B$ inside $D$ | 41 | 9,916 | 0 |
| 2 | From $E$ to $D$ wherever inclusion is not immediate | 14 | 3,145 | 0 |
| 3 | From the admissible minimum family into $E$ | 10 | 4,969 | 1,073 |
| 4 | From the admissible upward crossing family into $E$ | 9 | 11,791 | 5,879 |

Only group 0 requires different local choices of time to agree. No first-return assumption occurs anywhere. The proof uses a later stationary $Y$ with positive amplitude. The computation also proves that the stationary point is a strict local maximum.

Here is why these tests suffice. The Lean file obtains a nonempty compact limiting set for every trajectory of interest. For a solution outside the stable set, a minimum of $Y$ on that set lies below the equilibrium level. A minimum above $0.09$ yields `TroughPoint`. With a lower minimum, including equality, the first subsequent crossing of $Y=1/8$ yields `UpPoint`. The bounds in these two predicates are proved in the file. The tests in groups 3 and 4 therefore put a point of the limiting set on $E$. Group 2 reaches $D$. Group 1 takes a point below $l$ to a higher amplitude by a factor exceeding $1+5\cdot10^{-8}$ without going above $H$. Above $H$ it takes the amplitude down by a factor below $1-5\cdot10^{-8}$ without going below $l$. Thus some finite sequence enters $B$.

Group 0 supplies strict contraction. Compactness gives a fixed point and convergence of iterates. Closedness puts the fixed point in the original limiting set. The transverse crossing, continuous dependence on each compact segment of time, and bounded returns then give attraction and orbital stability. The formal proof does not require a separate hyperbolic-cycle theorem. A second nonconstant periodic solution would have to be attracted and hence have the same orbit. The use of the stable set means precisely those initial states whose trajectories tend to the positive equilibrium. `AGlob.equilibrium_off_axis` verifies hyperbolicity of that equilibrium below $N_0$, so this is its global stable manifold restricted to the domain. The conclusions appear in `UniqueRegime` and `Peak.wide_of_events`.

## 2. Domain and arithmetic

`check.py` reads the same integer rows as Lean. It constructs each full input box in units of $10^{-12}$. For group 2 it intersects each entry row with the parameter bands, merging consecutive intervals of equal target widths. If the entry widths already fit, the inclusion is immediate. The right parameter endpoints are included in each computational box, covering the half-open choice used by `Row.covers`. The split file stores one preorder tree per root, in increasing group and job order, with the lower side before the upper side in group 1. A digit 0 through 3 splits that axis at the floor of the midpoint. Both children contain the cut. The code checks the split is proper, exhausts the two children and exhausts the whole file. An `e` requires a proven exclusion, an `f` requires a checked integration.

In group 3 the inputs are $b,r,s,t$ with $A=(q-0.09)r$, $Y=q-A$, $Z=q+A(s-1)$ and $W=(Y+h)(1+At)$. A box is excluded only when exact rational intervals give `testMin` a strictly positive lower bound. In group 4 the inputs are $b,U,Z,t$ with $Y=1/8$ and $W=(Y+h)t$. `excluded` contradicts one of the conditions of `UpPoint`, including the disjunction in `passes` or one of its two polynomial inequalities. The polynomials have positive coefficients and $U\ge0$, so the left endpoints suffice for lower bounds. No exclusion uses a numerical trajectory.

The real input box is contained in the product of four complex discs. The affine radii equal the half-widths, except that group 0 increases the last three by a factor $3/2$. Normalize each disc to radius one. A model consists of a degree-at-most-four polynomial in the four normalized variables and one absolute error valid on the entire closed unit polydisc. All 70 coefficients, radii, matrices and transported generators are integers multiplied by $2^{-80}$. The C++ program uses signed 128-bit integers with overflow checks. Neither the predictors nor the enclosures require floating point.

`down` splits both integers into a signed high limb and an unsigned low limb at bit 40. With $B_0=2^{40}$ the floor of the rescaled product of $aB_0+u$ and $bB_0+v$ equals
$$
 ab+\left\lfloor\frac{av+ub+\lfloor uv/B_0\rfloor}{B_0}\right\rfloor .
$$
The signed right shift in C++20 implements floor division by a power of two. The operand restriction makes the high limbs at most 61 bits in magnitude. Negation gives the upper operation. `quotient` takes the integer part and four further base-$2^{20}$ digits by long division, with a final correction for a negative nonintegral answer. All denominators representing lower bounds must be positive.

For scalar complex discs, multiplication about the product of the centers costs $r(|b|+s)+|a|s$ for centers $a,b$ and radii $r,s$, plus one grid unit for rounding. A reciprocal about $1/a$ costs $r/(|a|(|a|-r))$ plus rounding. Addition of coefficients is exact. Scalar multiplication and division by positive integers charge one grid unit for each coefficient in addition to the incoming errors.

For polynomial multiplication let $P_i,Q_i$ be the sums of coefficient moduli of degree $i$, and $P,Q$ their totals. The outgoing radius includes
$$
 r(Q+s)+Ps+\sum_{i+j>4}P_iQ_j .
$$
For the retained products, `Packed` truncates each polynomial toward zero using a common shift until its **integer** coefficient sum in absolute value is below $2^{62}$. The exact lost mass is recorded. If the two losses in real units are $l_P,l_Q$, the additional cost is at most $l_P Q+P l_Q$. Each partial sum of packed products is below $2^{124}$ in absolute value. The shifts add to at most 78. Thus products can be accumulated without intermediate rounding, followed by one right shift per output coefficient, charged at 70 grid units in total. The 495 ordered pairs are generated from the exponents. A proposed reciprocal polynomial $R$ for a model $X$ is certified by computing the entire residual $1-RX$ and dividing its norm bound by the lower bound on $|X|$. This lower bound is the modulus of its constant coefficient less the sum of all other coefficient moduli and the radius. In particular every division in the input and output charts is justified on the complex discs.

## 3. Enclosing a flow step

For a small peak amplitude use the representation
$$
 (U,Y,Z,W)=(p,q,q,v)+\lambda x
$$
with $\lambda=a$. For group 3 use $\lambda=A$. The equation is polynomial even at zero scale,
$$
\begin{aligned}
 F_0(x)&=-(p+\lambda x_0)\ell(x),\\
 F_1(x)&=g((v+\lambda x_3)x_0+p x_3)-(d+q+\lambda x_2)x_1-qx_2,\\
 F_2(x)&=e(x_1-x_2),\qquad F_3(x)=f(x_1-x_3).
\end{aligned}
$$
This is `Peak.scaled`. For a peak take $(x_1,x_2,x_3)=(1,1-S,1-T(v+a))$. For a minimum use $(-1,s-1,t(v-A)-1)$. In each case $F_1=0$ determines $x_0$. The latter formula in `Input` divides through by $v-A$ and uses $(q-A)/(v-A)=1-h/(v-A)$ and $gp=b(d+q)$. For the other inputs `Field` uses the physical equation of section 1 and we put $\lambda=1$ in the quadratic remainder. The return amplitude in scaled coordinates is $\lambda x_1$, and the two raw section values are $(x_1-x_2)/x_1$ and $(x_1-x_3)/(x_1(v+\lambda x_1))$. All the scale factors on actual scaled inputs are strictly positive. The extension to scale zero permits closed boxes even for arbitrarily small amplitudes.

On a single step let $\tau$ be the chosen polynomial time increment and $0\le s\le1$ the step variable. `Series` constructs a polynomial $X(s)$ of time degree 15. For $0\le j<15$ the model for $[s^j]\tau F(X)/(j+1)$ proposes its retained polynomial as $X_{j+1}$. Its radius times $j+1$ bounds the defect in that time coefficient. Each next recurrence uses precisely the retained polynomial, so summing the defects is valid. For the remaining powers `high` adds the linear term in degree 15 and the absolute products from every pair of time orders with sum at least 15. This proves an entrywise bound $|\tau F(X)-X'|\le d_*$ throughout the step and the input polydisc. $X(1)$ is evaluated by exact integer addition.

Write the true state as $X+z$. With $J(s)=\tau DF(X(s))$ one obtains
$$
 z'=J(s)z+\tau\lambda Q(z)+r(s),\qquad
 |r(s)|\le d_*,\qquad Q(z)=(-z_0\ell(z),gz_0z_3-z_1z_2,0,0).
$$
Use $Q_+(v)=(v_0\ell(v),gv_0v_3+v_1v_2,0,0)$ for nonnegative bounds. `Fundamental` encloses each time coefficient of $J$ by a disc matrix. Write $J_c$ for the polynomial of their centers, and $R$ for the sum of their radii. Then $|J-J_c|\le R$. A real Metzler matrix $W_*$ bounds the real parts on the diagonal and absolute values off it. On the diagonal, keep the signed constant, add the positive parts of nonconstant centers, and add every radius. Off it, sum absolute centers and radii.

Compute the degree-12 matrix polynomial $D$ starting at the identity by the recurrence for $D'=J_cD$. Let
$$
 |D(s)|\le P,\qquad |J_cD-D'|\le L.
$$
For coefficient $D_n$, each entry of the recurrence has $4n$ rounded products and a division by $n$. Charging $5n$ grid units covers the residual in order $n-1$. The sum of absolute matrix products of orders adding to at least 12 covers the rest. The bound $P$ uses convexity of the Bernstein basis. At index $i$ the coefficient of $D_j$ is $\binom ij/\binom{12}j$ for $j\le i$, and the conversion charges $i$ grid units. The endpoint $D(1)$ is again exact summation.

The initial error is a sum $\sum_l c_l\zeta_l$ with real columns $c_l$ and complex $|\zeta_l|\le1$. Initially use coordinate columns from the input radii. Let $b_0=\sum_l |c_l|$ and $p_0=P b_0$. For $w=z-Dz(0)$ the linear part is $Jw$. Apart from the quadratic, its forcing is bounded by $d_*+L b_0+R p_0$. For each component the derivative of its modulus is bounded above by the diagonal real part times its modulus, plus the off-diagonal absolute terms and the forcing magnitude. At a zero the same upper right derivative inequality follows from the triangle inequality. Comparison with $W_*$ is justified also by integrating the almost-everywhere inequality, since the moduli are absolutely continuous and $\exp(tW_*)$ is entrywise nonnegative for $t\ge0$.

For an upper matrix $H\ge\int_0^1\exp(s W_*)\,ds$, set $y=H(d_*+L b_0+R p_0)$. A provisional bound $|w|\le b'$ thus implies the bound
$$
 y+\|\tau\lambda\| H Q_+(p_0+b').
$$
Here the norm factor is the product of the two scalar upper bounds. `advance` requires this expression to be **strictly** below $b'$ componentwise. Since $w(0)=0$, a first contact is impossible. Boundedness gives extension to the end of the step. The new columns are $D(1)c_l$, plus coordinate columns bounding the last display and the rounding of the column products. Each output entry of each column costs four additional grid units. This representation preserves the dependence of the four errors without assuming independence between steps.

To bound $H$, let $C=\max(0,I+W_*)$ entrywise, with row sums at most 15 as checked in `integrated`. By monotonicity of the exponential of Metzler matrices, $\exp(sW_*)\le e^{-s}\exp(sC)$. For $j=0,\ldots,15$ the coefficient of $C^j$ in the integral is bounded by
$$
 \int_0^1 \frac{e^{-s}s^j}{j!}\,ds
 \ \le\ \sum_{i=0}^{18}\frac{(-1)^i}{i!\,j!\,(1+i+j)}.
$$
This uses the even Taylor truncation on $[0,1]$ and rounds each term upward, including negative terms. For $j\ge16$ use $1/(j+1)!$. After factoring out $C^{16}$, the remaining matrix has each entry bounded by $6/17!$ by a geometric series with ratio $15/18$. Horner evaluation with nonnegative matrices gives the stated upper matrix without cancellation.

## 4. Finding a true event and identifying the map

The center predictor, refocusing rule and formal time correction only select polynomial increments. For each box these are fixed polynomials, including all rounding in their construction. The final proposed increment is checked with exactly the same order-15 flow step. The partial times on real inputs stay positive after each step. Even if an increment is negative, the integrated segment agrees with the autonomous solution on the intervening real times by uniqueness. For a scaled calculation this follows after applying `Peak.unscale`. Real solutions from all the required nonnegative data exist globally by `AGlob.Entry.initial_value`.

At the resulting point let $G(\sigma)=F_1(x(\sigma))$, now using an additional complex time displacement $\sigma$. `locate` bounds $|G(0)|$ by $E_0$ and $\Re G'(0)$ by $-m_0<0$. For a trial radius $r$, `tube` checks a strict velocity bound $v_*$ on the time disc. Specifically, enlarge the starting state by $r v_*$, bound $|DF|v_*$ there, and add $r$ times this bound to the initial velocity modulus. This must be strictly smaller than $v_*$. Integration along any radial line, applied to $x'=v$ and $v'=DF(x)v$, proves the bounds by first contact. The polynomial field is holomorphic. For clarity, along each line use real $s\in[0,1]$ in $dx/ds=\sigma F(x)$, starting from the same analytic data. The uniform bounds guarantee existence by continuation, and analytic dependence on $\sigma$ gives a single holomorphic function on the time disc. The derivative in $\sigma$ is $F(x)$ by the local flow identity and continuation.

The code bounds $|G''|$ there by $M_2$ using
$$
 G''=2\lambda(gF_0F_3-F_1F_2)+(DF\,DF\,F)_1.
$$
Acceptance requires $d_0=m_0-rM_2>0$ and $E_0<r d_0$. Therefore $\sigma\mapsto\sigma-G(\sigma)/G'(0)$ has Lipschitz constant at most $r M_2/m_0<1$ and maps the closed disc to its interior. There is one root, real for real inputs by conjugation. Add $r$ to the time error and $r v_*$ to the state errors. The slope at the event is strictly negative. In group 0 a further call to `tube`, this time about the exact event enclosure, proves negativity throughout an interval of radius at least $0.002$. This implies the `Tube` condition of radius $0.00199$ in Lean. In the scaled coordinates the physical second derivative is the tested one multiplied by the positive scale.

For all these steps, analytic dependence can be seen directly by local Picard iteration. On sufficiently short subintervals the polynomial field and its first derivatives are bounded on a slightly larger ball. The integral operator is uniformly contractive there and preserves holomorphy in the complex parameters. Finitely many such subintervals continue the dependence across the step for each fixed input. Uniqueness identifies the local extensions. The same argument applies to the time disc, and the event fixed point is the uniform limit of holomorphic iterates. All denominators used for the readout are separated from zero. Thus both the exact return and its difference from its polynomial model are continuous on the closed polydisc and holomorphic on the needed lines in the section variables, including when $b$ is fixed at an endpoint. This justification uses the exact local flow. An arbitrary choice from an interval would not have the required regularity.

## 5. From these bounds to the formal premises

The Python stage takes the newly calculated integer coefficients and radii. It bounds a polynomial on a real subbox by summing absolute values of its nonconstant terms at the relevant radii and adding the model radius. In group 0 it uses the exact radii $(1,2/3,2/3,2/3)$ and also checks positivity of the chart directly by rational intervals. To show that the returned amplitude lies strictly inside the band it can use either an absolute bound or the sign of the increment, with the exact input affine polynomial subtracted first.

For a fixed band choose the weighted max norm with weights $(w_1,w_2,w_3)=(1,\mu,2\mu/5)$, where $\mu$ is $0.01$ for left endpoint below $0.885$, $0.04$ for left endpoint in $[0.885,0.95)$ and $0.085$ otherwise. Division by these three positive weights gives the linear homeomorphism in `Cover`. Let $h_i$ be the enlarged half-width of section variable $i$ and $p_{ji}$ the sum of absolute differentiated terms for output $j$ at the real subbox radii. For every unit-speed section chord the tested bound for weighted output $j$ is
$$
 \frac{1}{w_j}\left(\sum_{i=1}^3 p_{ji}\frac{w_i}{h_i}
        +3\epsilon_j\max_i\frac{w_i}{h_i}\right)<0.999999 .
$$
Indeed, a complex displacement of radius $1/(3\max_i(w_i/h_i))$ in this chord direction stays in the polydisc. Use the weighted polynomial restriction and the weighted analytic error on this line for `RowTest`. Cauchy's estimate for that radius is exactly the second term. Only interior points of the chord require a derivative. The formal lemmas `RowTest.slope` and `LineBounds.shrinks` give strict contraction on each box.

Each contracting leaf supplies a `Patch`, using its closed convex input box and the exact event time and readout on it. Extend the functions arbitrarily off that box. For every pair of intersecting closed boxes within the band, `agreements` evaluates both time polynomials at the coordinatewise lower corner of the intersection, adding both errors. The difference is at most $0.00191$. All these corners have $b<1$. The formal proof of `Patch.agree` uses Rolle's theorem to exclude two different times within $0.00199$, then continuity on the connected intersection. Equal times imply equal states and readouts by uniqueness. At each $b$ the slices of these finitely many patches cover $B$. This gives `Nonempty (Cover b (r.band h))` for the band row $r$ with validity proof $h$.

Groups 1 through 4 use the full radii for the output test. `verify_leaf` checks the progress ratios, the target widths and the amplitude inequalities exactly. Where scale can approach zero, positivity can be shown by the ratio of amplitude to scale. The positive scale is needed only for a genuine input. The first entry row whose upper amplitude bound strictly exceeds the computed upper endpoint suffices. All preceding entry rows have weaker parameter and offset restrictions. Thus no lower amplitude cutoff is silently imposed. The exact event provides the time, physical solution, stationary coordinate and readout for `Peak.Event`. This gives `Transfers`, with no gluing requirement in these four groups. Their conjunction with the contracting cover is precisely `LocalEvents`.

## 6. Reproduction

The complete checked run included **30,406 integrated leaves**, **1,911,518 validated steps**, **6,952 exclusions** and **1,273 overlapping pairs**. Two minimum boxes in jobs 4 and 5 of group 3 needed one additional bisection in $b$ each. All four children passed. The largest derivative bound was at most $0.999951618$, the largest corner separation at most $0.000769427$, and the smallest certified relative progress at least $0.000146656$.

These bounds are rounded outward for presentation. Each acceptance test uses integers or exact fractions. The rational checker verifies every split, every excluded leaf, every integrated output and every required overlap. Digest strings in its report are only for comparing replays. The format checker for the note does not execute this calculation.

Use a Linux C++20 environment with GCC (tested on GCC 14.2), Bash and Python 3.11 or later. Run with signed overflow checks and Python assertions enabled. Use Lean 4.33.1 with the biology repository's pinned Mathlib `0df444a360eaa60ab8c11dca51a86af692955474` and its build cache. After reviewing the source, save the note as `note.md` and run the following in a fresh directory. This extraction uses fixed file names. The split file supplies only the topology and split axes.

```sh
python3 - <<'PY'
from pathlib import Path
from hashlib import sha256
note = Path('note.md').read_bytes()
digests = {
    'cert/grid.hpp': '98a12a06b2061a2dc4d307da285470552bc4acdc990c55fa7e2bd9d5c40c4533',
    'cert/field.hpp': '6204a83dee7d803eded7cd01752d69fe8294eb1565a4e33ed096e915ffa70cce',
    'cert/comparison.hpp': 'f2273c64a545b59fdd65a202ba4f6f4a82ce3252e6f291c0c2d0c7c288064322',
    'cert/flow.hpp': 'e1a141f4b2f2049e9d033affe8de1f952b6b6f1a2af6954eb4bc41ba8a442fdb',
    'cert/event.hpp': '2990fab780dc89d08f59440d03525d9c0791d874f993876de8b9c74092fb12bd',
    'cert/check.cpp': 'f008a5ba0300f1f259c0505e121304f10848d74fb0bb8ec3a873dcf5ebc17bc8',
    'cert/test.cpp': '4f0f3439ee04e96dd0893131f9ccada681516ba53a0c41b011341db17cfcbe1a',
    'cert/test.py': 'fc49bc50d3b78eb9efed96e148099c92f77cde2de1b78e41747d4ab9a61cc4d1',
    'cert/check.py': '7d2d1e10e293f358cea89c99d16f2a65e9298d347a5122043396884911b8557a',
    'cert/replay.sh': 'e8120dc8f96f4fd83a08f0045dbe2442ba8665e5f8d05178f31dcbea585462ea',
    'cert/partitions.txt': '243f565ce92a1980bbf640fa5bcf86750e61d2dddbf69fe546eb7cc0c232acc2',
    'results/AASBoxes.lean': '74240cc97dfa6c4a81868c0f6603985a0ebb4186cbe0f5b553c0e52926c44def',
}
for path, digest in digests.items():
    label = ('### File `'+path+'`\n\n```').encode()
    block = note.split(label,1)[1].split(b'\n',1)[1].split(b'\n```\n',1)[0]+b'\n'
    if sha256(block).hexdigest()!=digest:
        raise ValueError(path)
    p = Path(path)
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('xb') as f:
        f.write(block)
PY
# Numerical replay. JOBS is the number of simultaneous worker processes.
JOBS=3 bash cert/replay.sh
# Run in the pinned biology checkout, with the path saved before changing directory.
proof="$PWD/results/AASBoxes.lean"
cd /path/to/left-to-solve-biology
lake env lean -j2 -DautoImplicit=false -DrelaxedAutoImplicit=false "$proof"
```

The standalone Lean file has SHA-256 `74240cc97dfa6c4a81868c0f6603985a0ebb4186cbe0f5b553c0e52926c44def`. All 15 axiom reports should list at most `propext`, `Classical.choice` and `Quot.sound`. A full numerical replay must finish with `PASS all 115 jobs`. A single group or an incomplete transcript is insufficient.


## 7. Replay sources

### File `cert/grid.hpp`

```cpp
// Outward-rounded arithmetic on a grid of mesh 2^-80.
// C++20. Use the checked build in replay.sh (in particular, trap signed overflow).
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
namespace aas {
using std::array;
using std::vector;
using std::max;
using std::min;
using Int = __int128_t;
using Small = int64_t;
struct Reject {int line; const char *why;};
#define insist(cond) do { if (!(cond)) throw Reject{__LINE__,#cond}; } while(false)

constexpr int frac=80, half=frac/2;
constexpr Int one=Int(1)<<frac, mask=(Int(1)<<half)-1, limit=one<<21;
inline Int ab(Int x){return x<0?-x:x;}
inline void moderate(Int x){insist(-limit<x && x<limit);}
// floor(x*y/2^80) without an overflowing intermediate. The two high
// limbs are at most 61 bits in magnitude. Low limbs are unsigned.
inline Int down(Int x,Int y){
    moderate(x); moderate(y);
    auto a=Small(x>>half), b=Small(y>>half);
    auto u=Small(x&mask), v=Small(y&mask);
    return Int(a)*b + ((Int(a)*v+Int(u)*b+((Int(u)*v)>>half))>>half);
}
inline Int up(Int x,Int y){return -down(-x,y);}
inline Int smaller(Int a,Int d){
    insist(d>0);
    return a>=0 ? a/d : -((-a+d-1)/d);
}
inline Int larger(Int a,Int d){return -smaller(-a,d);}
inline Int tiny_ratio(Int x,Int y){
    insist(y>0 && ab(x)<(Int(1)<<46));
    return smaller(x*one,y);
}
// floor(x*2^80/y). Used for inverses and for unconstrained predictions.
inline Int quotient(Int x, Int y){
    insist(y>0);
    moderate(x); moderate(y);
    Int q=ab(x)/y, r=ab(x)%y;
    insist(q < (Int(1)<<40));
    // Four base-2^20 digits. Throughout 0 <= r < y < 2^101.
    for(int j=0;j<4;++j){
        r<<=20;
        q=(q<<20)+r/y;
        r%=y;
    }
    return x<0 ? -q-(r!=0) : q;
}
inline Int ratio_up(Int x,Int y){return -quotient(-x,y);}
inline std::string decimal(Int x){
    // Lossless decimal representation of an integer.
    if(x<0)return "-"+decimal(-x);
    std::string r;
    do { r += char('0'+x%10);x/=10;} while(x);
    std::reverse(r.begin(),r.end()); return r;
}
// Complex discs centred at real dyadics, including their boundaries.
struct Disc {
    Int c=0,r=0;
    Disc()=default;
    Disc(Int center,Int radius=0):c(center),r(radius){insist(r>=0);}
    Int norm()const{return ab(c)+r;}
    Int hi()const{return c+r;}
    Int lo()const{return c-r;}
    Disc operator-()const{return Disc(-c,r);}
    friend Disc operator+(Disc a,Disc b){return Disc(a.c+b.c,a.r+b.r);}
    friend Disc operator-(Disc a,Disc b){return a+(-b);}
    friend Disc operator*(Disc x,Disc y){
        return Disc(down(x.c,y.c),1+up(x.r,y.norm())+up(ab(x.c),y.r));
    }
    friend Disc operator/(Disc x,Int n){
        return Disc(smaller(x.c,n),larger(x.r,n)+1);
    }
};
inline Disc rational(Int n,Int d=1){
    Int z=tiny_ratio(n,d);
    return Disc(z,Int(z*d!=n*one));
}
inline Disc reciprocal(Disc x){
    auto a=ab(x.c);
    insist(a>x.r);
    Int y=quotient(one,a);
    // |1/x-1/c| <= r / ( |c| (|c|-r) ).
    return Disc(x.c>0?y:-y,1+ratio_up(ratio_up(x.r,a),a-x.r));
}
inline Disc operator/(Disc x,Disc y){return x*reciprocal(y);}
template<class T> using Four=array<T,4>;
template<class T> using Square=Four<Four<T>>;
using Vector=Four<Int>;
using Matrix=Square<Int>;
using Discs=Four<Disc>;
using DiscMatrix=Square<Disc>;
constexpr int degree=4, count=70;
using Exponent=Four<int>;
constexpr auto indices(){
    array<Exponent,count> p{};
    int n=0;
    for(int k=0;k<=degree;++k)
     for(int i=k;i>=0;--i)for(int j=k-i;j>=0;--j)for(int l=k-i-j;l>=0;--l)
        p[n++]={i,j,l,k-i-j-l};
    if(n!=count) throw "degree";
    return p;
}
constexpr auto ex=indices();
constexpr int order(int i){return ex[i][0]+ex[i][1]+ex[i][2]+ex[i][3];}
constexpr int lookup(Exponent e){
    for(int i=0;i<count;++i)if(e==ex[i])return i;
    throw "monomial";
}
struct Pair {uint8_t i,j,k;};
constexpr auto make_pairs(){
    array<Pair,495> p{};
    int n=0;
    for(int i=0;i<count;++i)
      for(int j=0;j<count && order(i)+order(j)<=degree;++j){
        Exponent e=ex[i];
        for(int k=0;k<4;++k)e[k]+=ex[j][k];
        p[n++]={uint8_t(i),uint8_t(j),uint8_t(lookup(e))};
      }
    if(n!=495)throw "pairs";
    return p;
}
constexpr auto pairs=make_pairs();
using Terms=array<Int,count>;

// Taylor models on the unit polydisc. A zero radius designates a
// polynomial, never a promise that a computed remainder is negligible.
struct Model {
    Terms a{};
    Int r=0;
    Model()=default;
    Model(Disc x):r(x.r){a[0]=x.c;}
    Int c()const{return a[0];}
    Disc enclosure()const{
        Int s=r;
        for(int i=1;i<count;++i)s+=ab(a[i]);
        return Disc(c(),s);
    }
    Model polynomial()const{Model p=*this;p.r=0;return p;}
    Model operator-()const{Model p=*this;for(auto &u:p.a)u=-u;return p;}
    Model& operator+=(const Model& y){
        for(int i=0;i<count;++i)a[i]+=y.a[i];
        r+=y.r;return *this;
    }
    friend Model operator+(Model x,const Model& y){return x+=y;}
    friend Model operator-(Model x,const Model& y){
        for(int i=0;i<count;++i)x.a[i]-=y.a[i];
        x.r+=y.r;return x;
    }
    friend Model operator*(Disc x,Model y){
        Int norm=y.enclosure().norm();
        y.r=up(ab(x.c),y.r)+up(x.r,norm)+count;
        for(auto &v:y.a)v=down(x.c,v);
        return y;
    }
    friend Model operator/(Model x,Int n){
        for(auto &v:x.a)v=smaller(v,n);
        x.r=larger(x.r,n)+count;
        return x;
    }
};
using Models=Four<Model>;
// Packs a polynomial into signed 64-bit coefficients. Record the
// exact l1 loss. Products accumulate exactly before being rescaled.
struct Packed {
    array<Small,count> coeff{};
    array<Int,degree+1> mass{};
    Int norm=0, lost=0, err=0;
    int drop=0;
    Packed()=default;
    explicit Packed(const Model& p):err(p.r){
        insist(err>=0);
        for(int i=0;i<count;++i)mass[order(i)]+=ab(p.a[i]);
        for(Int x:mass)norm+=x;
        moderate(norm);
        // Truncate towards zero, so the new l1 norm cannot increase.
        while((norm>>drop)>=(Int(1)<<62))++drop;
        for(int i=0;i<count;++i){
            Int v=p.a[i], t=ab(v)>>drop;
            coeff[i]=Small(v<0?-t:t);
            lost+=ab(v)-(t<<drop);
        }
    }
};
inline void accumulate(Model& q,const Packed& x,const Packed& y){
    // All partial sums are bounded by the product of the l1 norms,
    // strictly below 2^124. The two shifts sum to at most 78.
    Terms z{};
    for(auto [i,j,k]:pairs)z[k]+=Int(x.coeff[i])*y.coeff[j];
    int s=frac-x.drop-y.drop;
    insist(s>0);
    for(int i=0;i<count;++i)q.a[i]+=z[i]>>s;
    q.r+=count+up(x.err,y.norm+y.err)+up(x.norm,y.err)
          +up(x.lost,y.norm)+up(x.norm,y.lost);
    Int tail=0;
    for(int d0=1;d0<=degree;++d0){
        tail+=y.mass[degree+1-d0];
        q.r+=up(x.mass[d0],tail);
    }
}
inline Model operator*(const Model& x,const Model& y){
    Model p;
    accumulate(p,Packed(x),Packed(y));return p;
}
// Any proposed polynomial suffices if the residual is bounded.
inline Model inverse(const Model& x){
    auto d=x.enclosure();
    Int m=ab(d.c)-d.r;
    insist(m>0);
    Disc a(reciprocal(Disc(d.c)).c);
    Model p(a), h=x.polynomial();
    h.a[0]=0;
    for(int j=0;j<degree;++j)p=(a*(Model(Disc(one))-h*p)).polynomial();
    p.r=ratio_up((Model(Disc(one))-p*x).enclosure().norm(),m);
    return p;
}
inline Model operator/(const Model& x,const Model& y){return x*inverse(y);}
inline Discs bounds(const Models& x){
    Discs t;
    for(int i=0;i<4;++i)t[i]=x[i].enclosure();
    return t;
}
inline Vector norms(const Discs& x){
    Vector t;
    for(int i=0;i<4;++i)t[i]=x[i].norm();
    return t;
}
inline Vector heights(const Models& x){
    Vector t;
    for(int i=0;i<4;++i)t[i]=x[i].c();
    return t;
}
} // namespace aas
```

### File `cert/field.hpp`

```cpp
// Input boxes, polynomial vector fields and the peak chart.
// Variables are U,Y=I/k,Z=E,W=V/m, or deviations from p,q,q,v
// divided by the positive peak or trough amplitude.
#pragma once
#include "grid.hpp"
namespace aas {
constexpr Small F=1000000000000LL;
using Box=array<Small,8>;
const Disc unit(one);
const Disc d=rational(322581,100000), e=rational(112903,100000),
           f=rational(741935,100000), k=e/rational(135796,10),
           g=rational(301451,10000)*d/f, m=k*g;
inline Model affine(const Box& box,int j,bool enlarge){
    Int l=box[2*j],h=box[2*j+1];
    insist(-8*F<l && l<h && h<8*F);
    Model a(rational(l+h,2*F));
    Disc u=enlarge?rational(3*(h-l),4*F):rational(h-l,2*F);
    a.a[1+j]=u.c;
    a.r+=u.r;
    return a;
}
inline Model offset(const Model& b,const Model& a,int j){
    // Coefficients in Bio's proposed chart, inner (b) index last.
    constexpr int table[2][4][3]={
        {{52501590,-6169842,130873},{9369718,5341731,707284},
         {585474,-1674239,-1518183},{1424701,-770773,1298672}},
        {{3001448,292770,-45058},{-338050,-290407,976},
         {-125335,79261,128666},{-75482,56548,-122642}}
    };
    Model x=(rational(100)*b-rational(88))/12, z=(rational(2)*a)/(a+rational(2)), r;
    for(int i=3;i>=0;--i){
        auto c=table[j][i];
        Model t=Model(rational(c[0],100000000))+x*(
              Model(rational(c[1],100000000))+rational(c[2],100000000)*x);
        r=t+z*r;
    }
    return r;
}
template<class T> inline T form(const Four<T>& x){return x[0]+k*x[1]+x[2]+m*x[3];}
inline Int form_upper(const Vector& z){return z[0]+up(k.norm(),z[1])+z[2]+up(m.norm(),z[3]);}
struct Field {
    // When scaled, physical vector = base + alpha*x and shift = 0.
    // Otherwise base = 0, alpha = 1 and shift is the source h.
    bool scaled=false;
    Models base;
    Model alpha{unit},shift;
    Discs center;
    Disc scale,source;
    void finish(){center=bounds(base);scale=alpha.enclosure();source=shift.enclosure();}
    template<class T> Four<T> equation(const Four<T>& x,const Four<T>& c,const T& a,const T& h)const{
        T physical_u=c[0]+a*x[0], physical_z=c[2]+a*x[2],physical_w=c[3]+a*x[3];
        return {(scaled?T{}:x[0])-physical_u*form(x),
            g*(physical_w*x[0]+c[0]*x[3])-(d+physical_z)*x[1]-c[1]*x[2],
            e*(x[1]-x[2]),f*(x[1]-x[3]+h)};
    }
    Models eval(const Models& x)const{return equation(x,base,alpha,shift);}
    Discs eval(const Discs& x)const{return equation(x,center,scale,source);}
    // The Jacobian at physical state c+a*x, or, for n>0, its
    // homogeneous linear part applied to a time coefficient.
    DiscMatrix jac(const Discs& x,bool n0=true)const{
        Discs p;
        for(int i=0;i<4;++i)p[i]=scale*x[i]+(n0?center[i]:Disc{});
        Disc l=n0?unit:Disc{}, dd=n0?d:Disc{},ee=n0?e:Disc{},ff=n0?f:Disc{};
        return {Discs{l-form(p)-p[0],-k*p[0],-p[0],-m*p[0]},
                Discs{g*p[3],-dd-p[2],-p[1],g*p[0]},
                Discs{Disc{},ee,-ee,Disc{}},Discs{Disc{},ff,Disc{},-ff}};
    }
    // Slope of x'_1 at a candidate event.
    Disc slope(const Models& x,const Models& v)const{
        Models y;
        for(int i=0;i<4;++i)y[i]=base[i]+alpha*x[i];
        return (g*(y[3]*v[0]+y[0]*v[3])-(d+y[2])*v[1]-y[1]*v[2]).enclosure();
    }
};
struct Input {
    int kind;
    Model beta,z,p,q,h,v;
    Field field;
    Models start;
    Input(int group,const Box& box):kind(group){
        beta=affine(box,0,false);
        z=affine(box,1,kind==0);
        Model s=affine(box,2,kind==0),t=affine(box,3,kind==0);
        auto &b=beta;
        v=(Model(g)-d*b)/(Model(g*m)+(g*(unit+k))*b+b*b);
        q=b*v;
        h=(unit-b)*v;
        p=reciprocal(g)*(b*(d+q));
        if(kind<3){
            s+=offset(b,z,0); t+=offset(b,z,1);
            Model Z=unit-s, W=unit-t*(v+z), Y=q+z;
            field.scaled=(box[2]<35*F/100 || box[2]+box[3]<112*F/100);
            if(field.scaled){
                field.alpha=z;
                start={(d+q+Y*Z-g*(p*W))/(g*(v+z*W)),unit,Z,W};
            }else{
                Model A=q+z*Z,B=v+z*W;
                start={((d+A)*Y)/(g*B),Y,A,B};
            }
        }else if(kind==3){
            field.scaled=true;
            field.alpha=(q-rational(9,100))*z;
            Model a=field.alpha, L=v-a, Z=s-unit, W=t*L-unit;
            // Achieve regular coordinates even when q-Y tends to zero.
            Model u=((unit-h/L)*Z-((unit-b)*(d+q))/L-g*(p*t))/(g*(unit+a*t));
            start={u,-unit,Z,W};
        }else{
            insist(kind==4);
            Disc level=rational(1,8);
            start={z,level,s,(level+h)*t};
        }
        if(field.scaled)field.base={p,q,q,v};
        else field.shift=h;
        field.finish();
    }
    Models readout(const Models& x)const{
        Model A,S,T,r;
        if(field.scaled){
            r=x[1]; A=field.alpha*r;
            Model u=inverse(r);
            S=(x[1]-x[2])*u;
            T=((x[1]-x[3])*u)/(v+A);
        }else{
            A=x[1]-q;
            Model u=inverse(A);
            S=(x[1]-x[2])*u;
            T=((x[1]+h-x[3])*u)/(x[1]+h);
            // Upward starts need no ratio. For them return A again.
            r=kind==4?A:A/z;
        }
        return {A,S-offset(beta,A,0),T-offset(beta,A,1),r};
    }
};
} // namespace aas
```

### File `cert/comparison.hpp`

```cpp
// Compare the local state error to a propagated sum of complex discs.
#pragma once
#include "field.hpp"
namespace aas {
constexpr int N=15, L=12;
using Path=array<Discs,N+1>;
inline Matrix eye(){
    Matrix t{};
    for(int i=0;i<4;++i)t[i][i]=one;
    return t;
}
inline Matrix absolute(Matrix t){
    for(auto& row:t)for(auto& x:row)x=ab(x);
    return t;
}
inline void add(Vector& u,const Vector& v){
    for(int i=0;i<4;++i)u[i]+=v[i];
}
inline void add(Matrix& u,const Matrix& v){
    for(int i=0;i<4;++i)add(u[i],v[i]);
}
inline Vector action(const Matrix& A,const Vector& v){
    Vector t{};
    for(int i=0;i<4;++i)
      for(int k0=0;k0<4;++k0)t[i]+=up(A[i][k0],v[k0]);
    return t;
}
inline void matrix_sum(Matrix& u,const Matrix& A,const Matrix& B){
    for(int i=0;i<4;++i)for(int j=0;j<4;++j)
      for(int k0=0;k0<4;++k0)u[i][j]+=up(A[i][k0],B[k0][j]);
}
constexpr Int factorial(int n){
    Int z=1;for(int i=2;i<=n;++i)z*=i;return z;
}
constexpr Int choose(int n,int k0){return factorial(n)/(factorial(k0)*factorial(n-k0));}
// Integral upper bounds for exp(-s) s^j/j! on [0,1] from
// the even partial sum of exp(-s) through order 18.
inline auto integrals(){
    array<Int,16> t{};
    for(int j=0;j<16;++j){
        for(int i=0;i<=18;++i)
            t[j]+=larger(i%2?-one:one, factorial(i)*factorial(j)*(i+j+1));
        insist(t[j]>0);
    }
    return t;
}
inline const auto weights=integrals();
// W is Metzler. C=max(0,I+W) has row sums <=15. For n>=16
// use 1/(n+1)!; the sum starting at n=16 is bounded by
// C^16 times the constant matrix of entries 6/17!.
inline Matrix integrated(Matrix C){
    for(int i=0;i<4;++i){
        C[i][i]=max(Int(0),C[i][i]+one);
        Int s=0;
        for(auto v:C[i]){insist(v>=0);s+=v;}
        insist(s<=15*one);
    }
    Matrix M;
    for(auto& row:M)row.fill(larger(6*one,factorial(17)));
    for(int n=15;n>=0;--n){
        Matrix next{};
        matrix_sum(next,C,M);
        for(int i=0;i<4;++i)next[i][i]+=weights[n];
        M=next;
    }
    return M;
}
inline Vector nonlinear(const Vector& z){
    return {up(z[0],form_upper(z)),up(g.norm(),up(z[0],z[3]))+up(z[1],z[2]),0,0};
}
struct Fundamental {
    Matrix at_one{},sup{},residual{},spread{},H{};
    Fundamental(const Field& f0, const Path& x,Disc dt){
        array<Matrix,N+1> A{};
        Matrix W{};
        for(int n=0;n<=N;++n){
            auto jac=f0.jac(x[n],n==0);
            for(int i=0;i<4;++i)for(int j=0;j<4;++j){
                Disc v=dt*jac[i][j];
                A[n][i][j]=v.c;
                spread[i][j]+=v.r;
                W[i][j]+=v.r+(i!=j?ab(v.c):(n?max(Int(0),v.c):v.c));
            }
        }
        H=integrated(W);
        array<Matrix,L+1> E;
        E[0]=eye();
        for(int n=1;n<=L;++n){
            Matrix r{};
            for(int j=0;j<n;++j)matrix_sum(r,A[j],E[n-j-1]);
            for(int a=0;a<4;++a)for(int b=0;b<4;++b){
                E[n][a][b]=smaller(r[a][b],n);
                // 4n accumulated products rounded up, one division
                // rounded down (with weight n) in the order n-1 defect.
                residual[a][b]+=5*n;
            }
        }
        // All pairs whose combined time order is at least L.
        Matrix tail{};
        for(int j=0;j<=N;++j){
            if(j<=L)add(tail,absolute(E[L-j]));
            matrix_sum(residual,absolute(A[j]),tail);
        }
        // The Bernstein form is a convex combination. Each conversion
        // has at most L single-rounding errors per coefficient.
        for(int n=0;n<=L;++n){
            add(at_one,E[n]);
            for(int a=0;a<4;++a)for(int b=0;b<4;++b){
                Int z=E[0][a][b];
                for(int j=1;j<=n;++j)
                    z+=smaller(E[j][a][b]*choose(n,j),choose(L,j));
                sup[a][b]=max(sup[a][b],ab(z)+n);
            }
        }
    }
};
// A complex error is in {sum r_j v_j : |r_j| <= 1}, v_j real.
struct ErrorSet {
    vector<Vector> columns;
    Vector bound{};
    void insert(const Vector& radii){
        for(int i=0;i<4;++i){
            insist(radii[i]>=0);
            if(!radii[i])continue;
            Vector w{};w[i]=radii[i];
            columns.push_back(w);
            bound[i]+=radii[i];
        }
    }
    explicit ErrorSet(Models& x){
        Vector v;
        for(int i=0;i<4;++i){v[i]=x[i].r;x[i].r=0;}
        columns.reserve(400);insert(v);
    }
    void advance(const Fundamental& M,Vector defect,Int nonlin){
        Vector head=action(M.sup,bound);
        add(defect,action(M.residual,bound));
        add(defect,action(M.spread,head));
        Vector linear=action(M.H,defect),radius=linear;
        bool inside=false;
        for(int step=0;step<16 && !inside;++step){
            Vector outer{};
            for(int i=0;i<4;++i)
                outer[i]=radius[i]+larger(radius[i],100)+1;
            Vector v=head;add(v,outer);
            Vector cost=action(M.H,nonlinear(v));
            inside=true;
            for(int i=0;i<4;++i){
                radius[i]=linear[i]+up(nonlin,cost[i]);
                if(radius[i]>=outer[i])inside=false;
            }
        }
        insist(inside);
        bound={};
        for(auto& u:columns){
            u=action(M.at_one,u);
            for(int i=0;i<4;++i){
                bound[i]+=ab(u[i]);
                // Roundoff per propagated disc, four directed products.
                radius[i]+=4;
            }
        }
        insert(radius);
    }
};
} // namespace aas
```

### File `cert/flow.hpp`

```cpp
// Scaled time polynomials of order 15. Every proposed coefficient is
// used exactly, and its defining defect is added to the forcing.
#pragma once
#include "comparison.hpp"
namespace aas {
struct Series {
    const Field& F0;
    array<Models,N+1> x;
    array<Packed,N> u,l,w,z,a,b;
    Series(const Field& f0,const Models& start):F0(f0){x[0]=start;}
    // [s^n] F(x(s)), with a complex uniform error.
    Models coefficient(int n){
        const auto& t=x[n];
        auto physical=[&](int i){
            Model r=F0.scaled?F0.alpha*t[i]:t[i];
            if(!n)r+=F0.base[i];
            return Packed(r);
        };
        u[n]=physical(0);
        l[n]=Packed(form(t));
        w[n]=physical(3);
        z[n]=physical(2);
        a[n]=Packed(t[0]);
        b[n]=Packed(t[1]);
        Model p,q,r;
        for(int j=0;j<=n;++j){
            accumulate(p,u[j],l[n-j]);
            accumulate(q,w[j],a[n-j]);
            accumulate(r,z[j],b[n-j]);
        }
        if(F0.scaled){
            q+=F0.base[0]*t[3];
            r+=F0.base[1]*t[2];
        }
        Model u0=F0.scaled?-p:t[0]-p;
        Model u1=g*q-r-d*t[1];
        Model u2=e*(t[1]-t[2]);
        Model u3=f*(t[1]-t[3]+(n?Model{}:F0.shift));
        return {u0,u1,u2,u3};
    }
    void compute(const Model& dt,Vector& defect,int length=N){
        insist(dt.r==0);
        Packed time(dt);
        for(int n=0;n<length;++n){
            auto v=coefficient(n);
            for(int i=0;i<4;++i){
                Model z0;
                accumulate(z0,time,Packed(v[i]));
                x[n+1][i]=z0/(n+1);
                defect[i]+=(n+1)*x[n+1][i].r;
                x[n+1][i].r=0;
            }
        }
    }
    Path path()const{
        Path p{};
        for(int i=0;i<=N;++i)p[i]=bounds(x[i]);
        return p;
    }
    void high(Vector& defect,const Path& p,Int time)const{
        // Linear part in order N, all quadratic terms of order >=N.
        Vector last=norms(p[N]);
        auto c=norms(F0.center);
        Vector tail={
            F0.scaled?up(c[0],form_upper(last)):last[0],
            up(g.norm(),up(c[3],last[0])+up(c[0],last[3]))+
              up(d.norm()+c[2],last[1])+up(c[1],last[2]),
            up(e.norm(),last[1]+last[2]),up(f.norm(),last[1]+last[3])};
        Vector accum{};
        Int q0=0,q1=0,q2=0;
        for(int i=0;i<=N;++i){
            auto v=norms(p[i]);
            add(accum,norms(p[N-i]));
            q0+=up(v[0],form_upper(accum));
            q1+=up(v[0],accum[3]);
            q2+=up(v[1],accum[2]);
        }
        tail[0]+=up(F0.scale.norm(),q0);
        tail[1]+=up(F0.scale.norm(),up(g.norm(),q1)+q2);
        for(int i=0;i<4;++i)defect[i]+=up(time,tail[i]);
    }
};
// Arbitrary choices of time polynomials are permitted. These functions
// never return a bound. Each chosen step is validated by advance().
inline Vector rough_step(const Field& F0,const Vector& p,Int dt){
    array<Vector,N+1> x;
    array<Int,N> n;
    x[0]=p;
    const auto &c=F0.center;
    Vector out=p;
    for(int j=0;j<N;++j){
        auto v=x[j];
        n[j]=v[0]+down(k.c,v[1])+v[2]+down(m.c,v[3]);
        Int a=0,b=0,h=0;
        for(int r=0;r<=j;++r){
            a+=down(x[r][0],n[j-r]);
            b+=down(x[r][0],x[j-r][3]);
            h+=down(x[r][1],x[j-r][2]);
        }
        Vector dx={
          (F0.scaled?0:v[0])-down(c[0].c,n[j])-down(F0.scale.c,a),
          down(g.c,down(c[3].c,v[0])+down(c[0].c,v[3])+down(F0.scale.c,b))
            -down(d.c+c[2].c,v[1])-down(c[1].c,v[2])-down(F0.scale.c,h),
          down(e.c,v[1]-v[2]),down(f.c,v[1]-v[3]+(j?0:F0.source.c))};
        for(int a0=0;a0<4;++a0){
            x[j+1][a0]=down(dt,dx[a0])/(j+1);
            out[a0]+=x[j+1][a0];
        }
    }
    return out;
}
inline Discs points(const Vector& v){return {Disc(v[0]),Disc(v[1]),Disc(v[2]),Disc(v[3])};}
inline Int predict(const Input& input){
    const auto& field=input.field;
    auto x=heights(input.start);
    Int dt=3*one/40;
    Int threshold=input.kind<3?16*one/5:one/4;
    Int level=field.scaled?0:input.q.c();
    Int m0=field.eval(points(x))[1].c;
    for(int i=0;i<240;++i){
        auto y=rough_step(field,x,dt);
        Int m1=field.eval(points(y))[1].c;
        if(i*dt>threshold && m0>0 && m1<=0 && (input.kind<3 || y[1]>level)){
            Int z0=down(dt,quotient(m0,m0-m1));
            for(int j=0;j<5;++j){
                auto tx=points(rough_step(field,x,z0));
                auto rhs=field.eval(tx), jac=field.jac(tx)[1];
                Int v=0;
                for(int r=0;r<4;++r)v+=down(rhs[r].c,jac[r].c);
                insist(v<0);
                z0+=quotient(rhs[1].c,-v);
            }
            return i*dt+z0;
        }
        m0=m1; x=y;
    }
    insist(false);
}
inline Model shift_time(const Field& field,const Models& x){
    // Solve the formal event equation up to degree four as a predictor.
    Series s(field,x);
    Vector dummy{};
    s.compute(Model(unit),dummy,degree+1);
    Int neg=-2*s.x[2][1].c();
    insist(neg>0);
    Disc a{quotient(one,neg)};
    Model step;
    for(int j=0;j<=degree;++j){
        Model test;
        for(int n=degree+1;n>0;--n)
            test=rational(n)*s.x[n][1]+step*test;
        step=(step+a*test).polynomial();
    }
    return step;
}
inline Model refocus(const Field& field,const Models& x,Int dt,Int gain){
    Model t{Disc(dt)};
    if(!gain)return t;
    auto v=heights(x);
    auto h=field.eval(points(v));
    Vector w;
    Int rate=0;
    for(int i=0;i<4;++i){
        Int mag=max(one/1000,field.center[i].c+down(field.scale.c,v[i]));
        w[i]=quotient(h[i].c,down(mag,mag));
        rate+=down(w[i],h[i].c);
    }
    insist(rate>0);
    for(int j=1;j<=7;++j){
        Int s=0;
        for(int i=0;i<4;++i)s+=down(w[i],x[i].a[j]);
        t.a[j]=-down(down(gain,dt),quotient(s,rate));
    }
    return t;
}
struct Flight {
    const Field& field;
    Models x;
    ErrorSet initial;
    Model time;
    int steps=0;
    Flight(const Input& input):field(input.field),x(input.start),initial(x){}
    void advance(const Model& dt){
        ++steps;
        Series s(field,x);
        Vector defect{};
        s.compute(dt,defect);
        Path path=s.path();
        Disc t=dt.enclosure();
        s.high(defect,path,t.norm());
        Fundamental M(field,path,t);
        initial.advance(M,defect,up(t.norm(),field.scale.norm()));
        for(int j=1;j<=N;++j)
            for(int i=0;i<4;++i)x[i]+=s.x[j][i];
        time+=dt;
        insist(time.enclosure().lo()>0);
    }
    void fly(const Input& input){
        Int T=predict(input);
        insist(T>0 && T<30*one);
        int pieces=int(larger(12*T,one));
        Int gain=0;
        if(input.kind<3 && input.beta.c()>=955*one/1000 && input.z.c()>=one &&
              (input.beta.c()>=985*one/1000 || input.z.c()>=2*one))
            gain=min(one,(32*one+14*input.z.c())/100);
        for(int j=0;j<pieces;++j)
            advance(refocus(field,x,T/pieces,gain));
        advance(shift_time(field,x));
        for(int i=0;i<4;++i)x[i].r=initial.bound[i];
    }
};
} // namespace aas
```

### File `cert/event.hpp`

```cpp
// An exact zero of the section equation, including analytic extension
// along every input line and a real uniqueness interval for gluing.
#pragma once
#include "flow.hpp"
namespace aas {
struct Tube {
    Vector bound;
    Int second;
};
// x(t) on the complex time disc |t| <= r. The strict test uses
// x'=v, v'=J(x)v. Bound the third derivative of coordinate 1.
inline Tube tube(const Field& field,const Discs& x,const Discs& y,Int r){
    insist(r>0);
    Vector w=norms(y);
    auto enlarge=[](Int a){return a+larger(a,50)+1;};
    for(auto& u:w)u=enlarge(u);
    for(int it=0;it<32;++it){
        Discs state=x,velocity=y;
        for(int i=0;i<4;++i)state[i].r+=up(r,w[i]);
        DiscMatrix J=field.jac(state);
        Vector cost{};
        for(int i=0;i<4;++i)for(int j=0;j<4;++j)
            cost[i]+=up(J[i][j].norm(),w[j]);
        bool strict=true;
        for(int i=0;i<4;++i){
            velocity[i].r+=up(r,cost[i]);
            if(velocity[i].norm()>=w[i]){
                strict=false;
                w[i]=enlarge(velocity[i].norm());
            }
        }
        if(!strict)continue;
        Disc z=rational(2)*field.scale*(g*velocity[0]*velocity[3]-velocity[1]*velocity[2]);
        for(int i=0;i<4;++i){
            Disc u;
            for(int j=0;j<4;++j)u=u+J[i][j]*velocity[j];
            z=z+J[1][i]*u;
        }
        return {w,z.norm()};
    }
    insist(false);
}
inline Int locate(Flight& sol,bool contraction){
    const auto& field=sol.field;
    auto& x=sol.x;
    Models v=field.eval(x);
    auto slope=field.slope(x,v);
    Int s=-slope.hi(), value=v[1].enclosure().norm();
    insist(s>0);
    Int radius=ratio_up(value,s);
    for(int it=0;it<10;++it){
        Int r=radius+larger(radius,25)+1;
        auto t=tube(field,bounds(x),bounds(v),r);
        Int denom=s-up(r,t.second);
        insist(denom>0);
        // For each initial value, z -> z-G(z)/G'(0) is strictly
        // contractive and maps |z| <= r to its interior.
        if(value<down(denom,r)){
            for(int i=0;i<4;++i)x[i].r+=up(r,t.bound[i]);
            sol.time.r+=r;
            auto time=sol.time.enclosure();
            insist(time.lo()>(contraction?one:0) && time.hi()<40*one);
            if(contraction){
                auto v1=field.eval(x);
                const Int length=larger(one,500); // at least 0.002
                auto interval=tube(field,bounds(x),bounds(v1),length);
                insist(field.slope(x,v1).hi()+up(length,interval.second)<0);
            }
            return r;
        }
        radius=max(radius,ratio_up(value,denom));
    }
    insist(false);
}
struct Return {
    Models value;
    Model time;
    int steps;
    Int correction;
    Return(int group,const Box& box){
        Input input(group,box);
        Flight traj(input);
        traj.fly(input);
        correction=locate(traj,group==0);
        value=input.readout(traj.x);
        time=traj.time;
        steps=traj.steps;
    }
};
} // namespace aas
```

### File `cert/check.cpp`

```cpp
// Read one group number and eight endpoints per line.
// Success prints dyadic numerators in the monomial order reported at startup.
#include "event.hpp"
using namespace aas;
static void print_model(const Model& p){
    insist(p.r>=0);
    std::cout<<"M "<<decimal(p.r);
    for(Int s:p.a)std::cout<<" "<<decimal(s);
    std::cout<<'\n';
}
int main(){
    std::ios::sync_with_stdio(false);
    for(auto a:ex)std::cout<<"E "<<a[0]<<" "<<a[1]<<" "<<a[2]<<" "<<a[3]<<"\n";
    std::cout<<"S "<<decimal(one)<<"\n"<<std::flush;
    int group;
    Box x;
    while(std::cin>>group){
        for(auto& u:x)if(!(std::cin>>u))return 2;
        try{
            insist(group>=0 && group<5);
            Return result(group,x);
            std::cout<<"OK "<<group;
            for(auto u:x)std::cout<<" "<<u;
            std::cout<<" "<<result.steps<<" "<<decimal(result.correction)<<"\n";
            for(const auto& model:result.value)print_model(model);
            print_model(result.time);
        }catch(Reject e0){
            std::cout<<"REJECT "<<e0.line<<" "<<e0.why<<"\n";
        }
        std::cout<<std::flush;
    }
    return std::cin.eof()?0:2;
}
```

### File `cert/test.cpp`

```cpp
// Feed exact integer reference calculations to test.py.
#include "field.hpp"
using namespace aas;
static uint64_t state=28767;
uint64_t sample(){
    state=state*6364136223846793005ULL+1442695040888963407ULL;
    return state;
}
Int value(int bits){
    auto r=(Int(sample()>>8)<<56)+(sample()>>8);
    r>>=(112-bits);
    return sample()&1?r:-r;
}
void dump(const Model& p){
    std::cout<<decimal(p.r);
    for(auto z:p.a)std::cout<<" "<<decimal(z);
    std::cout<<"\n";
}
int main(){
    for(int j=0;j<32000;++j){
        auto x=value(1+sample()%100),y=ab(value(64+sample()%37))+(Int(1)<<61);
        if(j==0){x=-limit+1;y=limit-1;}
        if(j==1){x=limit-1;y=one;}
        if(j==2){x=-1;y=1;}
        if(j==3){x=one;y=one;}
        std::cout<<decimal(x)<<" "<<decimal(y)<<" "<<decimal(down(x,y))<<" "
          <<decimal(up(x,-y))<<" "<<decimal(quotient(x,y))<<" "<<decimal(ratio_up(-x,y))<<"\n";
    }
    for(int j=0;j<256;++j){
        Model x,y;
        int n=(j%3==0)?94:1+sample()%94;
        for(auto& q:x.a)q=value(n);
        for(auto& q:y.a)q=value(1+sample()%94);
        x.r=ab(value(52)); y.r=ab(value(67));
        dump(x);dump(y);dump(x*y);
    }
    for(int j=0;j<128;++j){
        Model x;
        x.a[0]=j%2?one:-one;
        for(int i=1;i<count;++i)x.a[i]=value(66+sample()%8);
        x.r=ab(value(67));
        dump(x);dump(inverse(x));
    }
}
```

### File `cert/test.py`

```python
"""Independent exact arithmetic spot tests. These are not proof inputs."""
from collections import defaultdict
from pathlib import Path
import subprocess
from itertools import product
if not __debug__: raise RuntimeError("Run without -O.")
w=Path(__file__).parent.resolve()
S=1<<80
def lines():
    with subprocess.Popen([str(w/'test')],stdout=subprocess.PIPE,text=True) as p:
        for line in p.stdout:
            yield list(map(int,line.split()))
        assert p.wait()==0
src=lines()
for _ in range(32000):
    a,b,c,d,e,f=next(src)
    assert c==a*b//S and d==-(a*b//S)
    assert e==a*S//b and f==-(a*S//b)
# Multiply without truncation. Total l1 difference from the accepted
# polynomial must be less than the supplied remainder.
E=sorted([e for e in product(range(5),repeat=4) if sum(e)<=4],
         key=lambda t:(sum(t),tuple(-i for i in t)))
assert len(E)==70
def conv(x,y):
    p=defaultdict(int)
    for i,(a,b,c,d) in enumerate(E):
        for j,(r,s,t,u) in enumerate(E):
            p[a+r,b+s,c+t,d+u]+=x[i]*y[j]
    return p
def norm(p):
    return sum(map(abs,p))
for _ in range(256):
    r,*x=next(src)
    s,*y=next(src)
    t,*z=next(src)
    p=conv(x,y)
    for i,k in enumerate(E):p[k]-=z[i]*S
    assert norm(p.values())+r*norm(y)+s*norm(x)+r*s<=t*S
for _ in range(128):
    r,*x=next(src)
    t,*z=next(src)
    p=conv(x,z)
    p[0,0,0,0]-=S*S
    assert norm(p.values())+r*norm(z)<=t*(abs(x[0])-norm(x[1:])-r)
assert next(src,None) is None
print('PASS: 32000 directed products and quotients, 256 full convolutions, 128 reciprocal residuals')
```

### File `cert/check.py`

```python
"""Rational section checks. Read the 41 rows directly from the Lean file.
The midpoint trees provide subdivisions only. No output model is read from disk.
"""
import argparse,subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from fractions import Fraction as R
from itertools import product,combinations
import sys,re,json,hashlib
if not __debug__: raise RuntimeError("Run without -O so the checks are active.")
ROOT=Path(__file__).resolve().parents[1]
F=10**12
D=2**80
E=[(i,j,k,d-i-j-k) for d in range(5) for i in range(d,-1,-1) for j in range(d-i,-1,-1) for k in range(d-i-j,-1,-1)]
assert len(E)==70 and len(set(E))==70
def parsed_band_table():
    s=(ROOT/'results/AASBoxes.lean').read_text()
    s=s.split('def rows : List Row := [')[1].split(']')[0]
    table=[]
    for seq in re.findall('⟨([0-9,]+)⟩',s):
        a,b,l,h,u,v=map(int,seq.split(','))
        table.append((a*10000,b*10000,l*10**7,h*10**7,u*10**6,v*10**6))
    assert len(table)==41 and table[0][0]==878990000000 and table[-1][1]==F
    assert all(t[1]==u[0] for t,u in zip(table,table[1:]))
    return table
BANDS=parsed_band_table()
ENTRY=[(R(b)*F,R(a)*F,R(s)*F,R(t)*F) for b,a,s,t in [
    ('0.87899','2.2','.020','.007'),('.904','3.4','.018','.005'),
    ('.946','4.6','.012','.003'),('.980','5.75','.007','.0015'),('.995','7.25','.0025','.0008')]]
def tasks():
    beta=BANDS[0][0],F
    top=ENTRY[-1][1]
    result={}
    for i,(l,h,a,b,s,t) in enumerate(BANDS):
        box=lambda x,y:(l,h,x,y,-s,s,-t,t)
        result[0,i]=[(box(a,b),s,t)]
        result[1,i]=[(box(0,a),s,t),(box(b,top),s,t)]
    # Construct the exact union of the intermediate tasks, retaining the
    # widths from the underlying Lean rows. Every omitted part is in D.
    bounds=[0]+[r[1] for r in ENTRY]
    j=0
    for row,(base,mx,x,y) in enumerate(ENTRY):
        jobs=[]
        for l,h,a,b,s,t in BANDS:
            if h<=base or (x<=s and y<=t):continue
            l=max(l,base)
            if jobs and jobs[-1][1]==l and jobs[-1][2:]==(s,t):
                jobs[-1]=(jobs[-1][0],h,s,t)
            else:jobs.append((l,h,s,t))
        for l,h,s,t in jobs:
            result[2,j]=[((l,h,bounds[row],mx,-x,x,-y,y),s,t)]
            j+=1
    assert j==14
    for i in range(10):
        p=F*i//10,F*(i+1)//10
        result[3,i]=[((*beta,*p,0,2400000000000,0,300000000000),None,None)]
        if i:result[4,i]=[((*beta,*p,0,1400000000000,330000000000,F),None,None)]
    assert len(result)==115
    return result
TASKS=tasks()
# Exact interval arithmetic used only for exclusions and checking the
# positivity of the original peak coordinates on group zero.
class I:
    __slots__=('l','h')
    def __init__(self,l,h=None):
        self.l=l
        self.h=l if h is None else h
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,q):
        if isinstance(q,I):return I(self.l+q.l,self.h+q.h)
        return I(self.l+q,self.h+q)
    __radd__=__add__
    def __sub__(self,q):return self+(-q)
    def __rsub__(self,q):return q+(-self)
    def __mul__(self,q):
        if not isinstance(q,I):
            if q>=0:return I(self.l*q,self.h*q)
            return I(self.h*q,self.l*q)
        v=(self.l*q.l,self.l*q.h,self.h*q.l,self.h*q.h)
        return I(min(v),max(v))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return I(R(1)/self.h,R(1)/self.l)
    def __truediv__(self,q):
        return self*q.inv() if isinstance(q,I) else self*(R(1)/q)
    def __rtruediv__(self,q):return q*self.inv()
d,e,f=map(R,('3.22581','1.12903','7.41935'))
k=e/R('13579.6')
g=R('30.1451')*d/f
m=k*g
co=[g/(d+1)]
for j in range(1,13):co.append(co[-1]*(j+g*f/(f+j))/(d+j+1))
zero=R('0.09')
def init(box):
    b,r,s,t=[I(R(a,F),R(z,F)) for a,z in zip(box[::2],box[1::2])]
    v=(g-d*b)/(g*m+g*(1+k)*b+b*b)
    return b,r,s,t,v,b*v,(1-b)*v
def excluded(box,group):
    b,r,s,t,v,q,h=init(box)
    if group==3:
        A=(q-zero)*r
        Y=zero+(q-zero)*(1-r)
        Z=q+A*(s-1)
        L=Y+h
        P=1+k+m+(1+(d-h)*h/(L*v))/g
        U=(d+Z)*Y/(g*L)
        V=s*(1-e/(d+Z)+Y/(g*L))+t*m*L
        return ((V-P)*(1+A*t)+t*(f-U)).l>0
    assert group==4
    Y=R(1,8)
    W=(Y+h)*t
    if (W-h).h<0 or (R('1.65')*W-Y).h<0 or (g*r*W-(d+s)*Y).h<0:return True
    if (s-e/f*(W-h)).h<0 or (s-R('.31')*(W-h)+R('1.75')*h).h<0:return True
    cap=R('.355')*zero/(zero+h)
    if s.l>Y:
        if (r*(s-Y)*(1-cap)-cap*(R('1.4')-Y)*(1-r)).l>0:return True
        if r.l>cap.h and r.l+s.l>1:return True
    # The two positive-coefficient polynomials can be evaluated at the left endpoint.
    h13=sum(c*r.l**(j+1) for j,c in enumerate(co))
    j12=sum(c*r.l**(j+1)*f/(f+j+1) for j,c in enumerate(co[:12]))
    return h.l*h13>Y or h.l*(1+j12)>W.h

def positive(box):
    b,a,s,t,v,q,h=init(box)
    x=(100*b-88)/12
    y=2*a/(a+2)
    def profile(c):
        v=I(R(0))
        for r in reversed(c):
            v=v*y+r[0]+x*(r[1]+x*r[2])
        return v/10**8
    u=profile([[52501590,-6169842,130873],[9369718,5341731,707284],[585474,-1674239,-1518183],[1424701,-770773,1298672]])+s
    w=profile([[3001448,292770,-45058],[-338050,-290407,976],[-125335,79261,128666],[-75482,56548,-122642]])+t
    return (q+a).l>0 and (q+a*(1-u)).l>0 and ((v+a)*(1-a*w)).l>0

SCALE=[R(2,3)**sum(j[1:]) for j in E]
IDX=[[i for i in range(70) if sum(E[i][1:])==k] for k in range(5)]
def image(z,small=False,subtract=None):
    err,a=z
    if not small:
        r=err+sum(map(abs,a[1:]))
        return R(a[0]-r,D),R(a[0]+r,D)
    nums=[R(k,D) for k in a]
    if subtract:
        l,h=subtract
        nums[0]-=R(l+h,2*F)
        nums[2]-=R(3*(h-l),4*F)
    r=R(err,D)+sum(abs(c)*f0 for c,f0 in zip(nums[1:],SCALE[1:]))
    return nums[0]-r,nums[0]+r
def mag(v):return max(map(abs,v))
def rowbound(z,box,muw,i):
    # Formula (13) with exact subbox radius 2/3 and exact normalized widths.
    eps,c=z
    weights=[R(1),muw,R(2,5)*muw]
    steps=[w*4*F/(3*(h-l)) for w,l,h in zip(weights,box[2::2],box[3::2])]
    cost=sum(R(abs(k),D)*rad*R(3,2)*sum(n*w for n,w in zip(ex[1:],steps)) for k,rad,ex in zip(c,SCALE,E))
    return (cost+3*R(eps,D)*max(steps))/weights[i]
def corner(x,y):
    pt=tuple(max(a,b) for a,b in zip(x[::2],y[::2]))
    if all(t<=min(a,b) for t,a,b in zip(pt,x[1::2],y[1::2])):return pt
def time_at(x,z,pt):
    vals=[R(2*p-l-h,h-l)*w for p,l,h,w in zip(pt,x[::2],x[1::2],(1,R(2,3),R(2,3),R(2,3)))]
    powers=[[v**i for i in range(5)] for v in vals]
    cost=R(0)
    for n,ex in zip(z[1],E):
        term=R(n,D)
        for k,r in zip(ex,powers):
            if k:term*=r[k]
        cost+=term
    return cost,R(z[0],D)
def agreements(tiles):
    count=0
    mx=R(0)
    cache={}
    def at(i,pt):
        if (i,pt) not in cache:cache[i,pt]=time_at(*tiles[i],pt)
        return cache[i,pt]
    for i,j in combinations(range(len(tiles)),2):
        pt=corner(tiles[i][0],tiles[j][0])
        if pt is None:continue
        count+=1
        a,da=at(i,pt)
        b,db=at(j,pt)
        bound=abs(a-b)+da+db
        assert bound<R('.00191'),(i,j,bound)
        mx=max(mx,bound)
    return count,mx
CERT=Path(__file__).parent.resolve()
trees=iter((CERT/'partitions.txt').read_text().splitlines())
PLAN={(i,j):[(next(trees),x,ds,dt) for x,ds,dt in jobs] for (i,j),jobs in sorted(TASKS.items())}
assert next(trees,None) is None
def leaves(root,tree):
    pending=[root]
    for c in tree:
        x=pending.pop()
        if c in 'ef':yield c,x
        else:
            assert c in '0123'
            k=2*int(c)
            cut=(x[k]+x[k+1])//2
            assert x[k]<cut<x[k+1]
            l,h=list(x),list(x)
            h[k]=l[k+1]=cut
            pending.extend([tuple(h),tuple(l)])
    assert not pending

def read_model(p):
    flag,*values=p.stdout.readline().split()
    assert flag=='M' and len(values)==71
    err,*a=map(int,values)
    assert err>=0
    return err,a

def launch(path):
    p=subprocess.Popen([str(path)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
    for e0 in E:
        assert p.stdout.readline().split()==['E',*map(str,e0)]
    assert p.stdout.readline().split()==['S',str(D)]
    return p

def flight(p,i,x):
    print(i,*x,file=p.stdin,flush=True)
    tag,*line=p.stdout.readline().split()
    if tag=='REJECT': raise ArithmeticError(' '.join(line))
    assert tag=='OK' and tuple(map(int,line[:9]))==(i,*x) and len(line)==11
    n,r=map(int,line[9:])
    values=[read_model(p) for _ in range(5)]
    assert 0<r==values[-1][0] and n>0
    return values,n

def verify_leaf(i,j,x,side,ds,dt,models):
    A,s,t,rho=[image(md,i==0) for md in models[:4]]
    time=image(models[4],False)
    assert time[0]>(1 if i==0 else 0) and time[1]<40, 'time'
    bound=R(0)
    if i<3:
        assert mag(s)*F<ds and mag(t)*F<dt,'offset'
        if i==0:
            assert positive(x),'positivity'
            beta,_,l,h,_,_=BANDS[j]
            mu=R('.01' if beta<885000000000 else '.04' if beta<950000000000 else '.085')
            delta=image(models[0],True,x[2:4])
            assert A[0]*F>l or delta[0]>0,'low'
            assert A[1]*F<h or delta[1]<0,'high'
            bound=max(rowbound(models[a],x,mu,a) for a in range(3))
            assert bound<R('.999999'),'derivative'
        else:
            assert (rho[0]>0 or A[0]>0) and A[1]<R('7.25'),'positive amplitude'
            if i==1:
                l,h=BANDS[j][2:4]
                if side==0:
                    assert rho[0]>R('1.00000005') and A[1]*F<h,'increase'
                    bound=rho[0]-1
                else:
                    assert rho[1]<R('.99999995') and A[0]*F>l,'decrease'
                    bound=1-rho[1]
    else:
        assert (i==3 and rho[0]>0) or A[0]>0,'entry positive'
        row=next((r for r in ENTRY if A[1]*F<r[1]),None)
        assert row and x[0]>=row[0] and mag(s)*F<row[2] and mag(t)*F<row[3],'entry box'
    return bound,time

def upward(q):return -((-q*10**15)//1)
def downward(q):return q*10**15//1
def audit(task):
    i,j,binary=task
    p=launch(binary)
    tiles=[]
    min_time=R(40)
    max_time=max_radius=norm=R(0)
    min_progress=R(1)
    count=steps=skips=fail=0
    dg=hashlib.sha256()
    try:
        for side,(tree,root,ds,dt) in enumerate(PLAN[i,j]):
            for seq,(flag,x) in enumerate(leaves(root,tree)):
                if flag=='e':
                    assert i in (3,4) and excluded(x,i),('bad exclusion',i,x)
                    skips+=1
                else:
                    try:
                        md,n=flight(p,i,x)
                        y,(l,h)=verify_leaf(i,j,x,side,ds,dt,md)
                    except (ArithmeticError,AssertionError) as err:
                        print('FAIL',i,j,side,seq,x,str(err),file=sys.stderr,flush=True)
                        fail+=1
                        continue
                    dg.update(repr((x,md,n)).encode('ascii'))
                    steps+=n
                    count+=1
                    min_time=min(min_time,l)
                    max_time=max(max_time,h)
                    max_radius=max(max_radius,R(md[-1][0],D))
                    if i==0:
                        tiles.append((x,md[-1]))
                        norm=max(norm,y)
                    if i==1:min_progress=min(min_progress,y)
        p.stdin.close()
        assert p.stdout.read()=='' and p.wait()==0
    finally:
        if p.poll() is None:p.terminate();p.wait()
    summary=dict(group=i,index=j,flow=count,steps=steps,excluded=skips,failed=fail,
        min_time=downward(min_time),max_time=upward(max_time),max_radius=upward(max_radius),
        model_digest=dg.hexdigest())
    if i==0:
        q,r=agreements(tiles)
        summary.update(overlaps=q,corner=upward(r),derivative=upward(norm))
    if i==1:summary.update(progress=downward(min_progress))
    return summary

def run():
    opt=argparse.ArgumentParser()
    opt.add_argument('--jobs',type=int,default=1)
    opt.add_argument('--group',type=int,choices=range(5))
    opt.add_argument('--index',type=int)
    opt.add_argument('--binary',type=Path,default=CERT/'check')
    a=opt.parse_args()
    tasks=[(i,j,a.binary.resolve()) for i,j in PLAN if (a.group is None or i==a.group)
           and (a.index is None or j==a.index)]
    assert tasks
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        reports=[]
        for r in pool.map(audit,tasks):
            print(json.dumps(r),flush=True)
            reports.append(r)
    sums={k:sum(r.get(k,0) for r in reports) for k in ('flow','steps','excluded','failed','overlaps')}
    assert sums['failed']==0,sums
    if len(reports)==115:
        assert len(PLAN)==len(TASKS)==115
        sums['upper_derivative']=max(r['derivative'] for r in reports if r['group']==0)
        sums['upper_corner']=max(r['corner'] for r in reports if r['group']==0)
        sums['lower_progress']=min(r['progress'] for r in reports if r['group']==1)
        sums['lower_time']=min(r['min_time'] for r in reports)
        sums['upper_time']=max(r['max_time'] for r in reports)
        sums['upper_radius']=max(r['max_radius'] for r in reports)
        print('PASS all 115 jobs. Bounds in units of 10^-15.',json.dumps(sums))
    else:print('Partial replay of',len(reports),'jobs',json.dumps(sums))
if __name__=='__main__': run()
```

### File `cert/replay.sh`

```sh
#!/usr/bin/env bash
# Run in a fresh copy. The environment variable JOBS controls the number
# of independent processes. On failure the command exits nonzero.
set -euo pipefail
cd "$(dirname "$0")"
flags=(-std=c++20 -O3 -fsanitize=signed-integer-overflow,shift,bounds,integer-divide-by-zero -fno-sanitize-recover=all -D_GLIBCXX_ASSERTIONS -Wall -Wextra)
g++ "${flags[@]}" test.cpp -o test
python3 -I test.py
g++ "${flags[@]}" check.cpp -o check
python3 -I check.py --jobs "${JOBS:-3}"
```

### File `cert/partitions.txt`

```text
f
f
f
1ff
1ff
1ff
f
1ff
1ff
1ff
1ff
1ff
11ff1ff
11ff1ff
11ff1ff
111ff1ff1ff
111ff1ff11ff1ff
111ff1ff11ff1ff
1110ff0ff10ff0ff110ff0ff10ff0ff
1110ff0ff10ff0ff110ff0ff10ff0ff
1110f1ff0f1ff10f1fff11ff1ff
111ff1ff11ff1ff
111ff1ff11ff1ff
111ff1ff11ff1ff
1110ff0ff10ff0ff110ff0ff10ff0ff
1110ff0ff10ff0ff110ff0ff10ff0ff
111ff1ff11ff1f0ff
1110ff0ff10ff0ff110ff0ff10ff0ff
11110ff0ff10ff0ff110ff0ff10ff0ff110ff0ff10ff0ff
11110f0ff0f0ff0f10ff0ff10f10ff0ff0f10ff0ff110f10ff0ff0f10ff0ff10f10ff0ff0f0ff
11110f10ff0ff0f10ff0ff10f10ff0ff0f10ff0ff110f10ff0ff0f0ff0f10ff0ff110f10ff0ff0f10ff0ff01ff10ff0ff
11110f10ff0ff0f10ff0ff10f10ff0ff0f10ff0ff101ff10ff0ff01ff10ff0ff1011ff0ff10ff0ff010ff0ff01ff1f0ff
11110ff0ff10ff0ff01ff11ff0ff101ff10ff0ff01ff10ff0ff
1110ff0ff10f1ff0f1ff110f1ff0f1ff10f1ff01ff10ff0ff
1110f1ff0f1ff10f10ff0ff0f10ff0ff1101ff10ff0ff01ff10ff0ff101ff10ff0ff01ff10ff0ff
1111ff10ff0ff110ff0ff10ff0ff1110ff0ff10ff0ff110ff0ff10ff0ff
111ff11ff1ff111f1f0ff110ff0ff10ff0ff1110ff0ff10ff0ff110ff0ff10ff0ff
111f1ff11ff1ff111ff11ff1ff1112ff2ff12ff2ff11210ff0fff2f10ff0ff1210ff0ff10ff0ff210ff0ff10ff0ff
111ff1f1ff111ff1ff11ff1f1ff
111ff1f1ff111ff1ff11ff11fff
111ff1ff111ff1ff11ff1f1ff
f
1111111fff1ff11ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff11ff11ff1ff
f
1111111fff1ff11ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff11ff11ff1ff
f
1111111fff1ff11ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff11ff11ff1ff
f
1111111fff1ff11ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff11ff11ff1ff
f
111111ff1ff11ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff11ff11ff1ff
f
111111fff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff11ff11ff1ff
f
111111fff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff11ff11ff1ff
f
11111f1ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff11ff11ff1ff
1ff
11111f1ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff11f1ff11ff1ff
1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111fff1f1ff111ff1ff111ff1ff11f1ff11ff1f1ff
1ff
111111fff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff111ff1ff11f1ff1f1ff
1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1f1ff111ff1ff11ff11ff1ff
11fff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff111ff1ff11f1ff11ff1ff
11ff1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1f1ff111ff11ff1ff111f1ff11ff1ff111ff10ff0ff110ff01ff1ff101ff1ff01ff1ff
11ff1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1f1ff111f1ff11ff1ff1110fff10ff0f1ff1101ff1ff01ff1ff1010ff0ff10ff0ff0101ff1ff01fff1f0ff
11ff1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff11ff1ff111f1ff11ff1ff1110ff0ff10f1ff01ff1ff1101ff1ff010ff0ff1ff101f0ff1f0ff010ff0ff10ff01ff1ff
111ff1ff1f1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff11ff1ff1110ff0ff101fff01ff1ff1101ff1f0ff010ff01fff1f0ff1010f1ff01ff1ff101ff1ff01ff1ff0101ff1ff010ff0ff10ff0ff101ff1ff010ff01ff1ff10fff
111ff1ff11ff1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111f1ff11ff1f0ff1110ff0ff101ff1ff01ff1ff1101ff1f0ff010ff0ff10ff01fff10101ff1ff01ff1ff101fff01ff1ff0101ff1ff01ff1f0ff101ff1ff01f0ff1f0ff
111ff1ff11ff1ff
11111ff1ff11ff1ff111ff1ff11ff11ff1ff11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff10ff0ff1110ff0ff101ff1ff01ff1ff1101f0ff1ff010ff0ff10ff0ff10101ff1ff01ff1ff101ff0f1ff01ff01fff0101ff1ff010ff0ff10fff101ff01ff1ff01ff01ff1ff
1111ff1ff11ff1ff111ff1ff11ff1ff
11111ff1ff11ff1ff111ff1f1ff111ff1ff11ff1ff11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1f0ff1110ff0ff10f0ff01ff01ff1ff1101ff01ff1ff010ff0ff01ff1ff1010ff01ff1ff01f1ff1f01ff12ff2ff0101ff1ff01ff1ff011ff1f0ff101ff12ff2f0ff01ff12ff2ff
1111ff1ff11ff1ff111ff1ff11ff1ff
1111ff1ff11ff1ff111ff11ff1ff1110ff0ff101ff1ff01ff1ff11010ff0f1ff10ff01fff0101ff1ff01ff1ff101ff1ff01ff1ff10101f0ff1f0ff0101ff1ff01ff1ff101ff1ff01ff1ff1010ff0f1ff10fff0101fff01ff1ff10ff01ff1ff010101f2ff1f0ff012ff2ff12fff101ff1ff01ff1ff0101f2ff1f2ff012ff2ff12ff2ff1010ff02ff2ff10ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff2ff10101ff1ff01ff1f0ff101ff1ff01f0ff10ff0f2ff01010ff02ff2ff102ff2ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff2ff10102ff2ff02ff2ff102ff2ff02ff2ff0102ff2ff02ff21fff102ff2ff021ff1ff2f1ff
1111ff1ff11ff1ff111ff1ff11f0ff10ff0ff
1111ff1ff11ff1ff111ff11ff1ff1110ff0ff101ff1ff01ff1ff1101f0ff10ff01fff0101ff1ff01ff1ff101ff1ff01ff1ff10101ff1f0ff010ff01ff1ff101ff1ff01ff1ff101f0ff10ff0ff0101ff1ff01fff10ff01ff1ff010101ff1ff012ff2ff12ff2ff101ff1ff010fff1ff01012ff2ff12fff012ff2ff12ff2ff101f2ff1f0ff012ff2ff102ff2ff02ff2ff10101ff1ff01ff1ff101ff1ff01ff1f0ff0101f0ff10ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff2ff1010ff02ff2ff10f2ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff2ff
1111ff1ff11ff1ff111ff1f1ff111ff1fff
1111ff1ff1ff111ff11ff1ff1110ff01fff101ff1ff01ff1ff11010ff01ff1ff10ff01fff0101ff1ff010ff01fff1ff101ff1ff01ff1f0ff101010ff01ff1ff10ff01ff1ff0101ff1ff01ff1f2ff101ff1ff01f2ff12ff2ff1010f1ff01ff1ff101ff1ff01ff1ff0101ff1ff012ff2ff12ff2ff101f2ff1ff012fff1ff0101012ff2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff20ff0ff12ff2f0ff010120ff0ff201ff1ff01ff1ff120f1ff0ff201ff1ff01ff1ff01201ff1ff01ff1ff201f2ff1f2ff01ff1ff1201fff01ff1ff20ff01f2fff101201ff1ff01ff1ff2f01ff1ff12ff2ff012ff20ff0ff12ff20ff0ff101012ff2ff1f2ff012ff2ff12ff2ff101f2ff1f2ff012ff2ff12ff2ff01012ff2ff12ff2ff0120fff201ff1ff0f1ff120ff0ff201ff1ff01ff1ff1012ff20fff12ff20ff0ff0120f1ff0ff201ff1ff01ff1ff1201ff1ff01ff1ff201ff1ff01ff1ff
11111fff1ff11ff1f1ff1111ff1ff11ff1ff111fff1ff
1111ff1ff1f1ff111ff11ff1ff1110ff01fff101ff1ff01ff1ff11010ff01ff1ff10f1ff01fff0101ff1ff01f0ff10fff101ff1ff01ff1f0ff1010101fff0ff10ff01ff1ff0101ff1ff01ff1ff101ff1ff01ff1f2ff1010ff01ff1ff101ff1ff01ff1ff0101ff1ff01f2ff12ff2ff101ff1f2ff012ff2ff1ff0101012ff2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff01012ff20ff0ff12ff20ff0ff01201ff1ff01ff1ff201ff1ff01ff1ff1201ff1ff01ff1ff201ff1ff01ff1ff10120ff0ff201ff1ff0f1ff120ff0ff201ff1ff01ff1ff01201ff1ff01ff1ff201fff01ff1ff12f01ff1ff2ff101012ff2ff12ff2ff012ff20fff12ff2ff1012fff1f2ff012ff2ff12ff2ff01012f0ff2ff12ff2ff012ff20fff12ff20ff0ff1012ff2ff12ff2ff0120fff20f1ff0ff120ff0ff201ff1ff01ff1ff
11111ff1ff11ff1ff111ff1ff1ff111ff1ff11ff1ff
11111ff10ff0ff110ff0ff10ff0ff1110ff0ff10ff0ff10ff0ff1110ff0ff10ff01ff1ff1101f1ff1f0ff011ff10ff0ff101ff1ff01ff1ff10110ff01ff01ff1ff101ff01ff1ff010ff0f1ff01ff1ff1010ff01fff1f0f1ff0101ff1ff01ff1ff101ff1ff01ff1f0ff0110101fff0f1ff01f1ff1f0f1ff0101ff1ff01ff1ff011ff1f0ff101ff1ff01ff1ff101010ff0ff10ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff2ff0110f2ff02ff2ff102ff2ff02ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff010102ff2ff02ff2ff102ff2ff02ff2ff0102ff2ff021ff1ff21ff1ff1021fff21ff1ff021ff1ff21ff1ff01102ff2ff02ff2ff1021ff1ff201ff1ff0f1ff021ff1ff201ff1ff01ff1ff1012ff20fff12ff2f0ff01201fff01ff1ff2f01ff1ff12ff2ff101010ff01ff1ff10ff01ff1ff0101ff1ff01f2ff1f2ff101ff1ff01f2ff12ff2ff10101ff1ff01ff1ff101fff0ff0101fff01ff1ff101ff1ff01ff1ff0101012ff2ff12ff2ff012ff2ff12ff2ff1012fff1ff01f2ff1f2ff01012ff2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff10101ff1ff012ff2ff12ff2ff101f2ff1f2ff012ff2ff12ff2ff01012ff2ff12ff2ff012ff2ff12ff20ff0ff1012ff2ff12ff2ff012ff20f1ff0ff120fff201ff1ff0f1ff
11111ff1ff11ff1ff111fff1ff111ff1ff11ff1ff
1111ff1ff11ff1ff111f1ff11ff10ff0ff1110ff01ff0ff101ff01ff1ff01f0ff01ff1ff11010f1ff01ff1ff01f0ff1f0f1ff0101ff1ff01ff1f0ff0101ff1ff01ff1ff101ff1ff01f0ff1f0ff101010ff0f1ff10ff01ff1ff0101ff1ff01ff1f2ff101ff1ff01f2ff12ff2ff01010ff01ff1ff10f1ff01ff1ff0101ff1ff01f2ff12ff2ff101fff01ff1ff10101ff1fff1f0ff010f1ff01ff1ff101ff1ff01ff1ff0101012ff2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff01012ff2ff12ff20ff0ff0120ff0ff201ff1ff01ff1ff1201ff1ff0f1ff201fff01ff1ff10120fff2f0ff12ff2ff012ff2ff12ff2ff0101012fff1ff01f2ff1f2ff101ff1ff01f2ff12ff2ff01012ff2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff10101ff1ff012ff2ff12ff2ff101f2ff1f2ff012ff2ff12ff2ff01012ff2ff12ff2ff012ff2ff12ff20fff1012ff2ff12ff2ff012ff20ff0ff12ff201ff1ff0ff
11111ff1ff11ff1ff111ff1ff1ff111ff1ff11ff1ff
1111fff1f1ff111f1ff11ff1f0ff1110ff01ff0ff101ff01ff1ff01f0ff01ff1ff11010f1ff01ff1ff01f0ff1f01ff1ff0101ff1ff01ff1f0ff0101ff1ff01ff1ff101ff1ff01f0ff1ff101010ff02ff2ff10f2ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff21ff1ff01012ff2ff102ff2ff02ff2ff012ff2f1ff12ff2ff10102ffff1f0ff0102ff2ff02ff2ff102ff2ff02ff2ff0101021ff1ff21ff1ff021ff1ff21ff1ff1021ff1ff21ff1ff021ff1ff2ff01021ff1ff21f0ff1f0ff0210ff02ff2ff10ff02ff2ff2102ffff10ff02fff1021ff1ff21ff1ff021ff1ff21ff1ff01012ff21fff12ff20ff0ff0121ff1ff21ff1ff1201ff1ff01ff1ff201ff1ff01ff1ff10102ff2ff021fff21ff1ff102ff2ff021ff1ff21ff1ff01021ff1ff21ff1ff021ff1ff21ff1ff1021ff1ff21ff1ff021f0ff1ff21f0ff1f0ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff0ff10ff0ff
11110ff0ff10ff0ff110ff0ff10ff0ff1110ff0ff101ff1ff01ff1ff11010ff01fff10ff01fff0101ff1ff01ff1f0ff101ff1ff01ff1f0ff101010f1ff01fff10ff01ff1ff0101ff1ff01ff1ff101ff1ff01ff1f0ff1010ff01ff1ff101fff01ff0ff0101ff1ff010ff02ff2ff1ff101ff01ff1ff01ff01ff1ff010101f0f2ff10ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff2ff1010f2ff02ff2ff102ff2ff02ff2ff0102ff2ff02ff2ff102fff02ff2ff010102ff2ff021ff1ff21ff1ff1021fff21ff1ff021ff1ff21ff1ff01021ff1ff21ff1ff021f0ff1f0ff21f0ff1f0ff1021ff1ff2f1ff021ff1f0ff21ff1ff101021ff1ff2f1ff02f1ff2ff102ff2ff02ff2ff0102ff21fff021ff1ff21ff1ff1021ff1ff21ff1ff021ff1ff21ff1ff10101f0ff10ff0f2ff0102ff2ff02ff2ff102ff2ff02ff2ff1010ff02ff2ff012ff2ff12ff2ff0102ff2ff02ff2ff012ff2ff12ff20ff0ff010102ff2ff02ff21ff1ff102ff2ff021ff1ff21ff1ff01021ff1ff21ff1ff021ff1ff21ff1ff1021ff1ff21ff1ff021f0ff1ff21f0ff1f0ff101021fff21ff1ff021ff1ff21ff1ff0121ff1ff21ff1ff12f01ff1ff2ff01021ff1ff21f0ff1ff0210ff02ff2ff1f0ff21ff10ff02fff0121fff21ff1ff120ff0ff201ff1ff01ff1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff1ff11f1ff11ff1ff
1111f1ff10ff0ff110ff0ff10ff0ff1110ff0ff101ff1ff01ff1ff1101f0f1ff10ff0f1ff0101ff1ff01ff1ff101ff1ff01f0ff1ff10101f01ff1ff10ff01ff1ff0101ff1ff01f2ff1f2ff101ff1ff010fff1ff10101ff1ff01fff10ff01ff1ff0101ff1ff01ff1ff101ff1ff01f0ff1f0ff0101012ff2ff12fff012ff2ff12ff2ff101f0ff1f0ff012ff2ff102ff2ff02ff2ff01012ff2ff12ff20fff0120ff0ff201ff1ff01ff1ff1201ff1ff0f1ff201ff1ff01ff1ff1012ff20ff0ff102ff2ff021fff21ff1ff01201ff1ff01ff1ff201ff1ff01ff1ff1021ff1ff21ff1ff021ff1ff21ff1ff101010ff02ff2ff10ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff2ff10102ff2ff02ff2ff102ff2ff02ff2ff0102ff2ff02ff2ff102fff02ff2ff010102ff2ff021ff1ff21ff1ff102ff21ff1ff021ff1ff21ff1ff01021ff1ff21ff1ff021ff1ff21f0ff1f0ff1021ff1ff2f1ff02f1f0ff21ff1ff101021ff1ff2f1ff02f1ff2ff102ff2ff02ff2ff0102ff2ff021ff1ff21ff1ff1021fff21ff1ff021ff1ff21ff1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1f1ff1111ff10ff0ff110ff0ff10ff0ff1110ff0ff10ff0ff110ff0ff10ff0ff
11110ff0ff0f1ff10f10ff0ff01ff10ff0ff1101f0ff10ff0ff0101ff1ff01ff1ff101ff1ff01ff1f0ff10101f01fff1f0f1ff0101ff1ff01ff1ff101ff1ff01f0ff1ff1010ff01fff10ff01ff1ff0101ff1ff01ff1ff101ff1ff01f0ff1ff0101011ff1ff10f1ff01fff011f0ff10fff101ff1ff01ff1ff101f0ff1f0f1ff0101ff1ff01ff1ff101ff1ff01ff1f2ff01011f0ff102ff2ff02ff2ff101f2ff1f2ff012ff2ff12ff2ff01102ff2ff02ff2ff1021fff21ff1ff021ff1ff21ff1ff1012ff2ff12ff20fff01201ff1ff0f1ff201ff1ff01ff1ff1201ff1ff01ff1ff201ff1ff01ff1ff10101f2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff01012ff20f1ff0ff120fff201ff1ff0f1ff01201ff1ff01ff1ff201ff1ff01ff1ff1201fff01ff1ff2f01fff10120ff0ff2f01ff1ff12ff2ff012ff20fff12ff20ff0ff101010ff01ff1ff10f1ff01ff1ff0101ff1ff01f2ff12ff2ff101ff1ff01ff1ff101f0f1ff10ff01ff1ff0101ff1ff01ff1ff101ff1ff01f0ff10ff0f2ff0101012ff2ff1ff012ff2ff12ff2ff101f2ff1f2ff012ff2ff12ff2ff01012ff2ff12ff2ff012ff201ff1ff0f1ff120ff0ff201ff1ff01ff1ff1012ff2ff12ff20ff0ff0120f1ff0ff201ff1ff01ff1ff1201ff1ff01ff1ff201ff1ff01ff1ff101010ff02ff2ff10f2ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff2ff10102ff2ff02ff2ff102ff2ff02fff0102ff2ff02ff2ff102fff02ff2ff010102ff2ff02ff21fff102ff2ff021ff1ff21ff1ff01021ff1ff21ff1ff021ff1ff21ff1ff1021ff1ff2f1ff02f1ff2ff101021fff2ff02f1ff2ff102ff2ff02ff2ff0102ff2ff02ff2ff102ff2ff021ff1ff21ff1ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff1111ff1ff111ff10ff0ff110ff0ff10ff0ff11110ff0ff10ff0ff110ff0ff10ff0ff1110ff0ff10ff0ff10ff0ff
1110f1ff0f1ff101ff1f0ff01ff10ff0ff1101f0ff10ff0ff0101ff1ff01ff1ff101ff1ff01ff1ff101010ff0ff10ff01ff1ff0101ff1ff01ff1f0ff101ff1ff01ff1ff1010f1ff01ff1ff10ff01ff1ff0101ff1ff01ff1f0ff101ff1ff010ff01fff1f0ff0101010f1ff01ff1ff101ff1ff01fff0101ff1ff012fff1ff101ff1ff01ff1ff101f0ff10ff01ff1ff0101ff1ff01ff1ff101ff1ff01f2ff1f2ff010101ff1ff012ff2ff12ff2ff101f2ff1f2ff012ff2ff12ff2ff01012ff2ff12ff2ff012ff20ff0ff12ff201ff1ff0ff1012ff2ff12ff2ff0120fff201ff1ff01ff1ff120f1ff0ff201ff1ff01ff1ff101012ff2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff01012ff20fff12ff20ff0ff01201ff1ff0f1ff201ff1ff01ff1ff1201ff1ff01ff1ff2f01ff1ff10120fff201fff0f1ff12f0ff2ff012f01fff2ff12ff2ff101010f1ff01ff1ff101ff1ff01ff1ff0101ff1ff012ff2ff12ff2ff101ff1ff01ff1ff1010ff01ff1ff10f1ff01ff1ff0101ff1ff01ff1f0ff101ff1ff010ff0f2ff10ff02ff2ff0101012ff2ff1ff012ff2ff12ff2ff101f2ff12ff2ff012ff2ff12ff2ff01012ff2ff12ff2ff012ff20fff12ff20f1ff0ff1012ff2ff12ff20fff0120ff0ff201ff1ff01ff1ff120f1ff0ff201ff1ff01ff1ff101012ff2ff102ff2ff02ff2ff012ff2ff102ff2ff02ff2ff10102ff2ff02ff2ff102ff2ff02fff0102ff2ff02ff2ff102ff2ff02ff2ff01012ff20ff0ff102ff2ff021fff21ff1ff01201ff1ff01ff1ff201ff1ff01ff1ff1021ff1ff21ff1ff2f01ff1ff10102ff2ff02f1ff2ff102ff2ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff21fff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1f1ff1111ff11f1ff11f0ff10ff0ff11110ff0ff10ff0ff110ff0ff10ff0ff110ff0ff10ff0ff11110ff0ff10ff0ff110ff0ff10ff0ff1110ff0ff10ff0ff110ff0f1ff10f1f0ff0f0ff
1110f0ff01ff0ff101ff01ff1ff01f0ff01ff1ff11010ff0f1ff011ff1ff10ff01ff1ff0101ff1ff01ff1f0ff011ff10ff0ff101ff1ff01f0ff1ff101010ff01ff1ff101ff1ff01ff1ff0101ff1ff01f0ff10ff01ff1ff101f0ff1ff01ff1f0ff0110f0ff01ff01ff1ff101ff01ff1ff010ff01ff1ff010ff01fff1ff10101ff1ff01ff1ff10ff01ff1ff0101ff1ff01ff1f0ff101ff1ff010ff01ff1ff10f1ff01fff01010101ff1ff01ff1ff1f0f1ff0101f2ff1ff01ff1ff101ff1ff01ff1ff1010ff01ff1ff101ff1ff01ff1ff0101ff1ff01f2ff12ff2ff101ff1f2ff012ff2ff12ff2ff010101ff1f2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff01012ff2ff12ff2ff012ff2ff12ff20ff0ff1012ff2ff12ff2ff0120fff202ff2ff0f2ff120f1ff0ff202ff2ff02ff2ff101012ff2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff01012ff20ff0ff120fff201ff1ff0f1ff01201ff1ff01ff1ff202ff2ff02ff2ff12f01ff1ff2f02fff1012f0ff2ff12ff2ff012ff2ff12ff20fff0110101ff1ff01ff1ff01f0f1ff10ff01ff1ff01012ff2ff1ff01ff1ff0101ff1ff01ff1ff101ff1ff01f2ff1f2ff101012ff2ff12ff2ff012ff2ff12ff2ff01012ff2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff01012ff2ff12ff2ff0120fff20f2ff0ff120ff0ff202ff2ff02ff2ff01012ff2ff12ff2ff0121ff1ff22ff2ff120f1ff0ff202ff2ff02ff2ff1012ff20fff12ff20f1ff0ff01201ff1ff01ff1ff202ff2ff02ff2ff1201ff1ff01ff1ff2f02ff2ff101010f1ff01ff1ff101ff1ff01ff1ff0101ff1ff012ff2ff12ff2ff101f2ff1f2ff012ff2ff12fff10101ff1ff01ff1ff10ff01ff1ff01012fff1ff01ff1ff101ff1ff01f2ff1f2ff0101012ff2ff12ff2ff012ff2ff12ff2ff1012ff2ff1f2ff012ff2ff12ff2ff010120fff2f01ff1ff12f0ff2ff012f01fff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff20ff0ff10101f2ff12ff2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff01012ff2ff12ff2ff012ff20f2ff0ff120ff0ff202ff2ff02ff2ff1012ff20fff12ff20f1ff0ff01201ff1ff0f1ff202ff2ff02ff2ff1201ff1ff01ff1ff202ff2ff02ff2ff
11111ff1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff11ff1ff111f1ff111ff10ff0ff110ff0ff10ff0ff11110ff0ff10ff0ff110ff0ff10ff0ff1110ff0ff0ff10ff0ff
1110f1ff0f1ff101ff1ff01ff10ff0ff11010ff01fff10ff01ff1ff0101ff1ff01ff1ff101ff1ff01ff1ff101010fff1f0ff010f1ff01ff1ff101ff1ff01ff1ff1010ff01ff1ff10ff0f1ff0101ff1ff01ff1ff101ff1ff01ff1f0ff010101ff1ff012ff2ff10f2ff02ff2ff101f0ff10fff0102ff2fff1f0ff01012ff2ff102ff2ff02ff2ff0120f1ff0f1ff201fff01ff1ff102f1ff2ff2ff1010f2ff02ff2ff102ff2ff02ff2ff0102ff2ff02ff2ff102ff2ff021fff21ff1ff10101ff1f0ff010ff02ff2ff102ff2ff02ff2ff1010ff0f2ff10fff0102ff2ff02fff10ff02ff2ff010102ff2ff02ff2ff102ff2ff02ff2ff0102ff21ff1ff021ff1ff21ff1ff1021ff1ff2f1ff021ff1ff2ff10102ff2ff02ff2ff102ff2ff02ff2ff0102ff2ff02ff21ff1ff102ff21ff1ff021ff1ff21ff1ff
111111fff1f1ff11ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1ff111ff11ff1ff1110ff0ff10ff0ff10ff0ff
11110ff0ff10ff0ff110ff0ff10ff0f0ff11101ff0f1ff01ff01ff1ff101ff01ff1ff010ff0ff01ff10ff0ff110101fff01ff1ff010ff01ff1ff10ff01ff1ff0101ff1ff01ff1f0ff0101ff1ff01ff1ff101ff1ff01ff1f2ff101010ff0f2ff10f2ff02ff2ff0102ff2ff02ff2ff102fff02ff2ff0101ff1f2ff012ff2ff12ff2ff1012ff2ff12ff2ff012ff2ff12ff2ff010102ff2ff02ff21fff102ff2ff02ff2ff01021ff1ff21ff1ff021ff1ff2f1ff102ff2ff02ff21ff1ff01012ff2ff12ff20ff0ff0121ff1ff21ff1ff1201ff1ff0f1ff201ff1ff01ff1ff10120ff0ff201fff0ff12ff2ff012ff20ff0ff120ff0ff201ff1ff01ff1ff
111111fff1f1ff111ff1ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff111ff1f1ff111ff11f0ff10ff0ff110ff0ff0ff
11110f1ff0f10ff0ff10f10ff0ff0f10ff0ff110f10ff0ff0f10ff0ff10f10ff0ff01ff10ff0ff11101ff10ff0ff01ff10ff0ff1010ff0ff10f1ff0f1ff010f1ff01fff101ff1ff01ff1ff110101ff1ff01ff1ff101ff1f0ff010ff0ff10ff0ff0101ff1f0ff01f0ff10ff0f2ff101f02fff10f2ff0f2ff010ff0f2ff102fff02ff2ff101010ff0f2ff102ff2ff02ff2ff0102ff2ff02ff2ff102ff2ff02ff2ff1010f2ff02ff2ff102ff2ff02ff2ff0102ff2ff02ff2ff1021ff1ff2ff02f1ff21fff010102ff2ff02ff21fff1021fff2ff02f1ff2ff01021ff1ff21ff1ff021ff1ff21ff1ff102ff21fff02ff21ff1ff10102ff21ff1ff021ff1ff21ff1ff102ff21ff1ff021fff21ff1ff01021ff1ff21ff1ff021ff1ff210ff0ff10ff0ff1021ff1ff21f0ff1ff021ff1ff210ff0ff10ff0ff
111111fff1f1ff111ff1ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff11ff1ff
111110ff0ff10ff0ff110ff0ff10ff0ff1110ff0ff10ff0ff110ff0ff10ff0ff11110ff0f1ff10ff0f1ff1101ff1ff01ff1f0ff101ff10ff0ff01ff10ff0ff11101ff10ff0ff012ff2ff102fff02ff2ff1012ff2ff10f2ff0f2ff012ff20ff0ff102ff2ff02ff2ff110120ff0ff20ff0ff102ff21ff1ff02ff21ff1ff0120ff0ff201fff01fff102ff21ff1ff021ff1ff210fff1f0ff101201fff01fff201ff1ff01ff1ff1021ff1ff21ff10ff0ff021ff1ff21ff1ff01201ff1ff01f2ff1ff201ff1ff012fff1ff12012ff2ff1f0ff012ff2ff1ff2012ff2ff10ff0ff012ff2ff10ff0ff
111111ff1ff1f1ff111ff1ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff11ff1ff
1111f1ff11ff1f1ff1111f0ff10ff0ff110ff0ff10ff0ff1110ff0ff10ff0ff110ff0ff10ff0ff111110ff0ff10ff0ff110ff0ff10ff0ff1110ff0ff10f2ff0ff110ff0ff10f2ff02ff2ff111102ff2ff02ff2ff102ff2ff02ff21ff1ff1102ff21ff1ff02ff21f0ff1ff102ff210ff0ff10ff0ff02ff210ff0ff10ff0ff111021ff1ff21ff10ff0ff021ff1ff210ff0ff1f0ff1021ff1ff210ff0ff10ff0ff0210ff0ff1f0ff210ff0ff10ff0ff110210ff0ff10ff0ff210ff0f2ff10ff0ff0210ff0f2ff10ff0ff210f2ff0f2ff10f2ff0f2ff10210f2ff0f2ff10f2ff0f2ff210f2ff0f2ff10f2ff0f2ff02102ff2ff02ff2ff10f2ff02ff2ff2102ff2ff02ff2ff10f2ff02ff2ff
111111ff1ff1f1ff111ff1ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff11ff1ff
1111ff11ff1ff1111ff1ff11ff12ff2ff1112ff20fff120ff0ff20ff0ff1120ff0ff20ff0ff120ff0ff20ff0ff1111120ff0ff20ff0ff120ff0ff20ff0ff1120ff0ff20ff0ff120ff0ff20ff0ff11120ff0ff20ff0ff120ff0ff20ff0ff1120ff0ff20ff0ff120ff0ff20f1ff0ff111120f1ff0f1ff20f1ff0f1ff120f1f2ff0f1ff20f1ff0f12ff2ff1120f1ff0f1ff201ff1f2ff01ff1ff1201ff12ff2ff01ff12ff2ff201ff12ff2ff01ff12ff2ff1112012ff2ff12ff20ff0ff01f2ff12ff2ff2012ff2ff120ff0ff20ff0ff012ff2ff120ff0ff20ff0ff12012ff2ff120ff0ff20ff0ff012ff2ff120ff0ff20ff0ff20120fff2f0ff120ff0ff20ff0ff012ff20fff120ff0ff20ff0ff112012ff2ff120ff0ff20ff0ff0120ff0ff2f0ff120ff0ff20ff0ff2012ff2ff120ff0ff20ff0ff012f0ff2ff120f1ff0f1ff20ff0f1ff12012ff2ff120ff0ff20ff0ff012ff2ff120ff0f1ff20ff0ff20120ff0ff20ff0ff1201fff0ff201fff01fff0120fff20ff0ff120ff0ff201fff01fff
111111ff1ff1f1ff111ff1ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff11ff1ff
1111ff1ff11ff11ff1ff1111ff11ff1ff1112ff2ff12fff112ff2ff12ff2ff11112ff21ff1ff121ff1ff21f2ff1ff11212ff2ff12ff2ff212ff2ff12ff2ff121f2ff12ff2ff212ff2ff12f1ff2ff111212ff2ff12ff2ff212ff21fff12ff2ff12121ff1ff21ff1ff121fff21ff1ff21212ff2ff1f2ff212ff2ff12ff2ff121ff1ff212ff2ff1ff1121212ff2ff12ff2ff212ff20ff0ff12ff2ff1212ff2ff12ff2ff212ff2ff12ff2ff212120ff0ff20ff0ff120ff0ff20ff0ff2120ff0ff20ff0ff120ff0ff20ff0ff1212ff20ff0ff12ff2ff2120ff0ff20ff0ff120ff0ff20ff0ff1212120ff0ff20ff0ff120ff0ff20ff0ff2120ff0ff20ff0ff120ff0ff20ff0ff12120ff0ff20ff0ff120ff0ff20ff0ff2120ff0ff20ff0ff120ff0ff20ff0ff212120ff0ff20ff0ff120ff0ff20ff0ff2120ff0ff20ff0ff120ff0ff20ff0ff12120ff0ff20ff0ff120ff0ff20ff0ff2120ff0ff20ff0ff120ff0ff20ff0ff
111111ff1ff1f1ff111ff1ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff11ff1ff
1111ff1ff11ff11ff1ff1111ff11ff1ff111ff1ff112ff2ff12ff2ff11112ff2ff12ff2ff1121fff21ff1ff121ff1ff212ff2ff1f2ff111212ff2ff12ff2ff212ff2ff12ff2ff1212ff2f1ff12ff21fff212ff2ff121ff1ff2f1ff11212ff2ff12ff2ff2121fff21ff1ff12ff21fff12121ff1ff21f2ff1ff121ff1ff21ff1ff21212ff2ff12ff2ff212ff2ff12ff2ff121f2ff1ff212ff2ff12ff2ff
111111ff1ff1f1ff111ff1ff1ff111ff1ff11ff1ff1111ff1ff11ff1ff111ff1ff11ff1ff
1111ff1ff11f1ff11ff1ff11111fff11ff1ff111f2ff12ff2ff112ff2ff12ff2ff11112ff21fff121ff1ff21ff1ff11212ff2ff1f2ff212fff12ff2ff121ff12fff212ff2ff1f2ff111212ff2ff12ff2ff212ff21fff12ff2ff12121ff1ff21ff1ff121fff21ff1ff2121f2ff1ff212ff2ff12ff2ff121ff1ff21f2ff1ff1121212ff2ff12ff2ff212ff23ff3ff12ff2ff1212ff2ff12ff2ff212ff2ff12ff2ff212123ff3ff23ff3ff123ff3ff23ff3ff2123ff3ff23ff3ff123ff3ff23ff3ff1212ff23fff12ff2ff2123ff3ff23ff3ff123fff23ff3ff1212123ff3ff23ff3ff123ff3ff23ff3ff2123ff3ff23ff3ff123ff3ff23ff3ff12123ff3ff23ff3ff123ff3ff23ff3ff2123ff3ff23ff3ff123ff3ff23ff3ff21212f3ff2ff123ff3ff23ff3ff2123fff23ff3ff123ff3ff23ff3ff12123ff3ff23ff3ff123ff3ff23ff3ff2123ff3ff23ff3ff123ff3ff23ff3ff
11111fff1ff111fff1ff111ff1ff11ff1ff
1111ff1ff11ff1ff111ff1ff11ff1ff
1111ff1ff11ff1ff111ff1ff11ff1ff
1101010ff0ff10ff0ff01ff10ff0ff10101ff1ff0ff011ff1ff10f1ff0ff010ff0ff01ff10ff0ff01010ff0ff10ff0ff010ff0ff10ff0ff1010f1ff0f1ff010ff0ff10f1ff0ff010f1ff0f1ff010ff0ff10ff0ff101010ff0ff10ff0ff010ff0ff10ff0ff1010f1ff0f1ff010ff0ff10ff0f1ff010f1ff0f1ff010ff0ff10f1ff0f1ff01010ff0ff10ff0ff010ff0ff10ff0ff0110f1ff01ff1ff101ff1ff01ff1ff1010ff0ff101ff1ff01ff1ff010fff101ff1fff
1101101ff1ff0ff10ff0ff10101ff1ff0ff101ff1ff0ff010ff0ff10ff0ff01101ff0f1ff01ff0ff101ff0ff01ff0ff10101ff1ff01ff1ff101ff1ff01ff1ff0101ff1fff101ff1ff0ff101101ff0ff01ff01fff101ff01fff01ff01fff101f0ff10ff0f1ff010ff0ff10f1ff0f0ff010110ff0ff10ff0ff101fff01fff0110ffff101ffff1010ff0ff101ff0ff01ff0f1ff010ff0ff011ff1f0ff10f1ff01ff1f0ff
11111fff1ff111ff1ff11fff111ff1ff11ff1ff
101010ff0ff10ff0ff010ff0ff10ff0ff10101ff1ff01ff1ff10ff0ff0101ff1ff01ff1ff10ff0ff01010ff0ff10f1ff0f1ff010ff0ff10f1ff0f1ff10101ff1ff01ff1ff10ff0ff0101ff1ff01ff1f0ff0f1ff
10110f0ff0f0ff01ff10ff0ff1010ff0ff1010ff0ff01ff10ff0ff010ff0ff01ff10ff0ff010ff0f1ff0110ff0ff10ff0ff101ff10ff0f1ff010ff0ff10f1ff0f12ff2ff0101ff10ff0ff01ff10ff0ff1010f1ff0f1ff010ff0ff1010ff0ff10f12ff20ff0ff0f210ff0ff10ff0ff010ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff010f1ff0f1ff010f1ff0f1ff1010ff0ff102ff210ff0ff10ff0ff02ff210ff0ff10ff0ff010ff0ff1021fff210ff0f2ff10ff0ff021ff1ff210f2ff0f21fff10ff0f2ff
111ff1f1ff111ff1ff11f2ff12ff2ff
11010ff0ff10ff0ff010ff0ff10ff0ff1010ff01fff10ff0ff0101fff01fff10ff0ff
1010f10ff0ff0f10ff0ff0110f1ff0f1ff10f1ff0f0ff1010ff0ff1010ff0ff101f0ff10f21fff0f210ff0ff1ff010ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff010ff0ff1010ff0ff10f20ff0ff0f20ff0ff010ff0ff0f120ff0ff20ff0ff010ff0ff1010ff0ff0110ff0ff10ff0ff10f120ff0ff20ff0ff0f120ff0ff20ff0ff010ff0ff010ff0ff10f120ff0ff20ff0ff01ff120ff0ff20ff0ff010f10ff0ff0f10ff0ff0110f0ff0f0ff0f10ff0ff1010ff0f1ff0110ff0ff10ff0ff1010ff0ff101f2ff120ff0ff20f1ff0ff012ff2ff120f1f2ff0f1ff20f12ff20fff0f1f2ff010ff0ff10120fff20ff0ff120f120ff0ff20ff0ff0f12ff20fff20f120ff0ff20ff0ff0f120ff0ff20ff0ff0120ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff010f1ff0f1ff010ff0ff1010ff0ff10120ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff0120ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff010ff0ff10120ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f0ff0f0ff0210ff0ff10ff0ff0f210ff0ff10ff0ff
11111ff1f2ff112ff21fff121f2ff1ff2120fff20ff0ff12ff2ff1112120ff0ff20ff0ff120fff20ff0ff2120ff0ff20ff0ff120ff0ff20ff0ff12120ff0ff20ff0ff120ff0ff20ff0ff2120ff0ff20ff0ff120ff0ff20ff0ff112120ff0ff20ff0ff120ff0ff20ff0ff2120ff0ff20ff0ff120ff0ff20ff0ff12120ff0ff20ff0ff120ff0ff20ff0ff2120ff0ff20ff0ff120ff0ff20ff0ff11112120ff0ff20ff0ff120ff0ff20ff0ff2120f1ff0ff20f1ff0f1ff120ff0ff20ff0ff12120f12ff2ff0f1ff20f120fff20ff0ff0f12ff2ff120f1ff0ff20f1ff0f1ff2120f120ff0ff20ff0ff0f120fff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff120f12ff2ff0f1ff20f120fff20ff0ff0f12ff2ff112120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff120f120ff0ff20ff0ff0f120fff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff2120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff12120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff2120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff1112120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff2120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff12120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff0ff0f120ff0ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff0ff0f120ff0ff0ff2120f10ff0ff0f10ff0ff0f20ff0ff120f10ff0ff0f10ff0ff0f20ff0ff112012ff2ff120f1ff0ff20f12ff2ff0f1ff01ff120ff0ff20ff0ff2021f0ff1ff210f120fff20fff0f210ff0ff10ff0ff10f1f2ff0f21f0ff1ff021fff210f1ff0f2ff10ff0ff210210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff0210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff1021f0ff1ff210f21f0ff1ff0f210ff0ff10ff0ff10f2ff0f21f0ff1ff0210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff1f0ff0f210ff0ff10ff0ff
1010f10ff0ff0f10ff0ff010f10ff0ff0f10ff0ff0110ff0ff10ff0ff1010ff0ff1010ff0ff101f0ff10f210ff0ff1f0ff0f210ff0ff10ff0ff010ff0ff0f120ff0ff20ff0ff010ff0ff0110ff0ff0ff10f120ff0ff20ff0ff0f120ff0ff0ff010ff0ff010ff0ff1010ff0ff10f10ff0ff0f10ff0ff010ff0ff0f10ff0ff010f10ff0ff01ff10ff0ff010f10ff0ff01ff10ff0ff010f1ff01ff10ff0ff010f1ff01ff1f0ff0110ff0ff10ff0ff1010ff0ff01ff10ff0ff010ff0ff01f0ff10ff0ff
111110210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff0210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff10210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff0210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff110210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff0210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff10210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff0210ff0ff10ff0ff210f210ff0ff10ff0ff0f20ff0ff10f210ff0ff10ff0ff0f20ff0ff1101210ff0ff10ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff0120ff0ff20ff0ff1201ff120f1ff0ff20f1f0ff0f1ff0f120ff0ff20ff0ff0212ff0ff1ff210f210ff0ff1f0ff0f210ff0ff10ff0ff10f21fff0f21f0ff1ff1010ff0ff10210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff0210ff0ff10ff0ff210f210ff0ff10ff0ff0f210ff0ff10ff0ff10f210ff0ff10ff0ff0f210ff0ff10ff0ff010ff0ff01210ff0ff10ff0ff20ff0ff120f120ff0ff20ff0ff0f120ff0ff20ff0ff20f120ff0ff20ff0ff0f120ff0ff20ff0ff10110ff0ff0ff011120ff0ff0ff0ff0ff1110f210ff0ff10ff0ff0f20ff0ff01ff10f2ff0f2ff010ff0ff10f10ff0ff0f10ff0ff010ff0f1ff010ff0f1ff1010ff0ff10f10ff0ff01ff10ff0ff010ff0ff101ff10ff0f2ff01f0ff10f2ff0f2ff
2202302ff2ff02fe2fe302f3ff2f3ffe2302ff23ff3ff02fe23fee3023ff3ff23ff3ffe023023ff3ff23ff3ffe3023fe3fe23fe3fee23023ff3ff23ff3fee3023fe3fe23fe3fee2023023fe3fe23fe3fee30eee23023fe3fe23fe3fee3eee
2202302ff2ff02fe2fe3023ff3ff23ff3ffe2302f3ff23ff3ff023fee23fee3023ff3ff23ff3ffe023023ff3ff23ff3ffe3023fe3fe23fe3fee23023ff3ff23ff3ffe3023fe3fe23fe3fee2023023fe3fe23fe3fee30eee23023fe3fe23fe3fee30eeee
2202302f3ff23ff3ff02f3fe23fe3ee3023ff3ff23ff3ffe23023ff3ff23ff3ff023fe3ee23fee3023ff3ff23ff3ffe023023ff3ff23ff3ffe3023fe3fe23fe3fee23023ff3ff23ff3ffe3023fe3fe23fe3fee2023023fe3fe23fe3fee302eeee23023fe3fe23fe30ffee30eee0ee
22023023ff3ff23ff3ff023fe3fe23fe3fe3023ff3ff23ff3ffe23023ff3ff23ff3ff023fe3fe23fe3ee3023ff3ff23ff3ffe023023ff3ff23ff3ffe3023fe3fe23fe3fee23023ff3ff23ff3ffe3023fe3fe230ffe30ffee2023023fe3fe23fe3fee3023eeeee230230ffe30ffe230ffe30ffee30eee0ee
22023023ff3ff23ff3ff023fe3fe23fe3fe3023ff3ff23ff3ff0ee23023ff3ff23ff3ff023fe3fe23fe3fe3023ff3ff23ff3ffe023023ff3ff23ff30fffe3023fe30ffe230ffe30ffee230230fff30ff0ff230ff0ff30ff0ffe30230ffe30ffe230ffe30ffee20230230ffe30ffe230ffe30ffee30230eeee2eee230230ffe30ffe230ffe30f2feee30eee0ee
22023023ff30fff23ff30ff0ff023fe3fe23fe3fe30230ff0ff30ff0ff230ff0ff30ff0ff02eee23023ff30ff0ff230ff0ff30ff0ff023fe30ffe230ffe30ffe30230ff0ff30ff0ff230ff0ff30ff0ff0ee0230230ff0ff30ff0ff230ff0ff30ff0ffe30230ffe30ffe230f1ffe301ff1ffee230230ff0ff30f1ff0ff230f1ff0ff301ff1ff0f1ffe302301ff1ffe301ff1ffe2301ff1ffe301ff1ffee20230230ffe30ffe2301ff1ffe301ff1ffee30230feee230eeeee2302301ff1ffe301ff1ffe2301ff1ffe301ff1ffee302eeee0ee
2202302301ff1ff01ff1ff301ff1ff01ff1ff2301ff1ff01ff1ff301ff1ff01ff1ff02301ff1ffe301ff1ffe2301ff1ffe301ff1ffe302301ff1ff01ff1ff301ff1ff01ff1ff2301ff1ff01ff1ff301ff1ff01ff1ff023eee23eee2302301ff1ff01ff1ff301ff1ff01ff1ff2301ff1ff01ff1ff301ff1ff01ff1ff02301ff1ffe301ff1ffe2301ff1ffe301ff1ffe302301ff1ff01ff1ff301ff1ff01ff1ff2301ff1ff01ff1ff301ff1ff01ff1ff02eee02302301ff1ff01ff1ff301ff1ff01ff1ff2301ff1ff01ff1ff301ff1ff01ff1ffe302301ff1ff0ee301ff1ffe2301ff1ffe301ff1ffee2302301ff1ff01ff1ff301ff1ff01ff1ff2301ff1ff01ff1ff301ff1ff01ff1ffe302301ff1ffe301ff1ffe2301ff1ffe301ff1ffee202302301ff1ffe301ff1ffe2301ff1ffe301ff1ffee302301ef1eeee2301eeeeee2302301ff1ffe301ff1ffe2301ff1ffe301ff1ffee3023eeeee0ee
2020230231ff1ff31ff1ff231ff1ff31ff1ff0231ffe31ffe231ffe31ffe30231ff1ff31ff1ff231ff1ff31ff1ff0231eeee231eeee230231ff1ff31ff1ff231ff1ff31ff1ff0231ffe31ffe231ffe31ffe30231ff1ff31ff1ff231ff1ff31ff1ff023eee23eee0230231ff1ff31ff1ff231ff1ff31ff1ffe30231ff1ef31ffe231f0ff1ee31f0ffee230231ff1ff31f0ff1ff231f0ff1ff31f0ff1ffe30231f0ff1ee31f0ffe231f0ffe31f0ffee20230231ff1ff31ff1ff231ff1ff31ff1ff0231ffe31ffe231ffe31ffe30231ff1ff31ff1ff231ff1ff31f0ff1ff023eee23eee230231ff1ff31ff1ff231ff1ff31ff1ff0231ffe31ffe231ffe31ffe30231ff1ff31f0ff1ff231ff1ff31f0ff1f0ff0ee0230231f0ff1ff31f0ff1ff231f0ff1f0ff31f0ff1f0ffe30231f0ffe31f0ffe231f0ffe31f0ffee230231f0ff1f0ff31f0ff1f0ff231f0ff1f0ff31f0ff1f0ffe30231f0ffe310ff0ffe2310ff0ffe310ff0f2ffee020230231ffe31ffe231f0ffe31ffee30231ffee231ffeee230231f0ffe31f0ffe231f0ffe31f0ffee30231efee231eeeee0ee20230231f0ffe31f0ffe231f0ffe31f0ffee30231eeee2eee2302310ff0ffe310ff0ffe2310ff02ff2ffe310ff02fe2feee30eee0ee
20202302310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff2310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff02310ff02ff2ffe310ff02ff2ffe2310ff02ff2ffe310ff02ff2ffe302310ff02ff2ff10ff02ff2ff3102ff2ff02ff2ff10ff02ff2ff2310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff02310ff02fe2feee2310fe02fe2feee2302310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff2310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff02310ff02ff2ffe310ff02ff2ffe2310ff02ff2ffe310ff02ff2ffe302310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff2310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff02310ee02fe2feee231e02feeee023023102ff2ff02ff2ff10ff02ff2ff3102ff2ff02ff2ff10ff02ff2ff23102ff2ff02ff2ff10ff02ff2ff3102ff2ff02ff2ff10ff02ff2ffe3023102ff2ff02ff2ff10ff02fe2fe3102ff2ff02ff2ffe23102ff2ff02ff2ff10fe02fe2fe3102ff2ff02ff2ffee23023102ff2ff02ff2ff10ff02ff2ff3102ff2ff02ff2ff10ff02ff2ff23102ff2ff02ff2ff10ff02ff2ff3102ff2ff02ff2ff10ff02ff2ffe3023102ff2ff02ff2ff10ee02fe2fe3102ff2ff02ff2ffe23102ff2ff02ff2ff1e02eee3102ff2ff02ff2ffee202302310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff2310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff02310ff02ff2ffe310ff02ff2ffe2310ff02ff2ffe310ff02ff2ffe302310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff2310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff0231e0eeee231eeee2302310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff2310ff02ff2ff10ff02ff2ff310ff02ff2ff10ff02ff2ff02310ff02ff2ffe310ff02ff2ffe2310ff02ff2ffe310ff02fe2fee302310ff02ff2ff10ff02ff2ff3102ff2ff02ff2ff10ff02ff2ff2310ff02ff2ff10ff02ff2ff3102ff2ff02ff2ff10f2ff02ff2ff023eee23eee023023102ff2ff02ff2ff10ff02ff2ff3102ff2ff02ff2ff102ff2ff02ff2ff23102ff2ff02ff2ff10ff02ff2ff3102ff2ff02ff2ff102ff2ff02ff2ffe3023102ff2ff02ff2ff1ee3102ff2ff02ff2ffe23102ff2ff02ff2ff1ee3102ff2ff02ff2ffee23023102ff2ff02ff2ff102ff2ff02ff2ff3102ff2ff02ff2ff102fe2fe02ff2ff23102ff2ff02ff2ff102ff2ff02ff2ff3102ff2ff02ff2ff102fe2fe02fe2fee3023102ff2ff02ff2ffe3102ff2ff02ff2ffe23102ff2ff02ff2ffe3102ff2ff02ff2ffee02023023102ff2ff02ff2ffe3102ff2ff02ff2ffe23102ff2ff02ff2ffe3102ff2ff02ff2ffee302310ff02fe2feee2310ff02fe2feeee23023102ff2ff02ff2ffe3102ff2ff02ff2ffe23102ff2ff02ff2ffe3102ff2ff02ff2ffee3023102fe2fe02fe2feee2310ee02fe2feeee0ee2023023102ff2ff02ff2ffe3102ff2ff02ff2ffe23102ff2ff02ff2ffe3102ff2ff02ff2ffee30231e0eeee231eeeee23023102ff2ff02ff2ffe3102ff2fe02ff2ffe23102ff2ff02ff2ffe3102fe2fe02fe2feee30231eeee2eee0ee
20202302310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ff1ff31ff1ff231fff31ff1ff012ff2f3ff12ff2ff310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff2310231fff31ff1ff23ff31fff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff310231ff1ff31ff1ff231fff31ff1ff012ff23ff3ff12ff23ff3ff10231fff31ff1ff23ff3ff012ff2f3ff12ff2ff02310231fff31ffe23ff3fe012ff2ff12ff2ffe310231ffe31ffe231ffe31ffe012ff2ff12ff2ffe231023ff3fe23ff3fe012ff2ff12ff2ffe31023fe3fe23fe3fe012ff2ff12ff2ffe302310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff2310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ff1ff31ff1ff231fff31fff012ff23ff3ff12ff23ff3ff310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff02310231ffee231ffee012ff2ff12ff2ffe31eee231023fee23fee012fe2ff12fe2ffe31eee230231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff31023ff31fff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff231023ff3ff23ff3ff012ff23ff3ff12ff2f3ff1023ff3ff23ff3ff012ff2ff12ff2ff31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff0231023ff3fe23ff3fe012ff2ff12ff2ffe31023fe3fe23fe3fe012ff2ff12ff2ffe231023ff3fe23fe3fe012ff2ff12ff2ffe31023fe3fe23fe3fe012ff2ff12ff2ffe302310231fff31ff1ff23ff31fff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2f3ff12ff2ff310231ff1ff31ff1ff231fff31ff1ff012ff23ff3ff12ff23ff3ff1023ff31fff23ff3ff012ff23ff3ff12ff2ff231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff31023ff31fff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff0231023fee23fee012fe2ff12fe2fee3ee231023fee23eee012fe2fe12fe2fee3ee02302310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ff1ff31ffe231ff1ff31ffe012ff23ff3ff12ff23ff3fe310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ffe31ffe231ffe31ffe012ff23fef12ff23fef2310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ff1ff31ffe231ff1ff31ffe012ff23ff3fe12ff23ff3fe310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ffe31ffe231ffe31ffe012ff2ff12ff2ffe302310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ffee231ffee012ff2ff12fe2ff310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff1ee2310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ffee231ffee012fe2ff12fe2ff310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ffee2302310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231fff31ffe23ff3fe012ff23fff12ff2ff310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ffe31ffe23fe3fe012ff2ff12ff2ff2310231fff31fff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3fe23ff3fe012ff2ff12ff2ff310231fff31fff23ff3ff012ff23ff3ff12ff23ff3ff1023fe3fe23fe3fe012ff2ff12ff2ffe302310231ff1ff31ff1ff231ff1ff31ff1ff012ff23ff3ff12ff23ff3ff10231ffee23fee012fe2fe12fe2fe310231ff1ff31ff1ff231ff1ff31fff012ff23ff3ff12ff23ff3ffe2310231fff31fff23ff3ff012ff23ff3ff12ff23ff3ff1023fee23fee012fe2fe12fe2fe310231fff31fff23ff3ff012ff23ff3ff12ff23ff3ffee20230231023ff3ff23ff3ff012ff2ff12ff2ff1023ff3ff23ff3ff012ff2ff12ff2ff31023ff3ff23ff3ff012ff23ff3ff12ff2f3ff1023ff3ff23ff3ff012ff2ff12ff2ff231023ff3ff23ff3ff012ff2ff12ff2ff1023ff3ff23ff3ff012ff2ff12ff2ff31023ff3ff23ff3ff012ff2ff12ff2ff1023ff3ff23ff3ff012ff2ff12ff2ff0231023fe3fe23fe3fe012ff2ff12ff2ffe31023fe3fe23fe3fe012ff2ff12ff2ffe231023fe3fe23fe3fe012ff2ff12ff2ffe31023fe3fe23fe3fe012ff2ff12ff2ffe30231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff0231023eee23eee012fe2fe12fe2fee3ee2310ee012fe2fe1e2fee3ee230231023ff3ff23ff3ff012ff2ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2f3ff31023ff3ff23ff3ff012ff2ff12ff2ff1023ff3ff23ff3ff012ff2ff12ff2ff231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2f3ff12ff2f3ff31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff0231023fe3fe23fe3fe012ff2ff12ff2ffe31023fe3fe23fe3fe012ff2ff12ff2ffe231023fe3fe23fe3fe012ff2ff12ff2ffe31023fe3ee23fee012ff2f3ee12fe2f3eee30231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff2ff12ff2ff231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3ff23ff3ff012ff23fff12ff23ff3ff31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023ff3fe23ff3fe012ff23ff3fe12ff23ff3fe0231e01eeeee231eeee0230231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023fe3fe23fe3fe012ff2ff12ff2ff31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023fe3fe23fe3fe012ff2ff12ff2ff231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023fe3fe23fe3fe012ff2ff12ff2ff31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023fe3fe23fe3fe012ff2ff12ff2ffe30231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023eee2ee012fe2fe12fe2fe31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ffe231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff10ee01e2fe1ee31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ffee230231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023fe3fe23fe3fe012ff2ff12ff23fe3fe31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023fe3fe23fe3fe012ff2ff12ff23fe3fe231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023fe3fe23fe3fe012ff23fe3fe12ff23fe3fe31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1023fe3ee23fee012fe23fe3ee12fe23feee30231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1e0ee31023ff3ff23ff3ff012ff23ff3ff12ff23ff3ffe231023ff3ff23ff3ff012ff23ff3ff12ff23ff3ff1ee31023ff3fe23ff3fe012ff23ff3fe12ff23ff3feee0202302310231ff1ff31ffe231ff1ff31ffe012ff23fff12ff23fffe310231ffe31ffe231ffe31ffe012ff2ff12ff2ffe2310231ff1ff31ffe231ff1ff31ffe012ff23fff12ff23fffe310231ffe31ffe231ffe31ffe012ff2ff12ff2ffee302310231ffe31eee231ffe3ee012ff2ff12ff2ffe31eee2310231ffee231ffee012ff2ff12fe2ffe31eeee2302310231ff1ff31ffe231fff31ffe012ff23fff12ff23fffe310231ffe3fe23fe3fe012ff2ff12ff2ffe231023ff3fe23ff3fe012ff23fff12ff23fffe31023fe3fe23fe3fe012ff2ff12ff2ffee30231023fee23fee012fe2ff12fe2fee31eee231023fee23fee012fe2fe12fe2fee3eee023eee23eee20230231023ff3fe23fe3fe012ff23fff12ff23ff3fee31023fe3fe23fe3fe012ff2ff12ff2ffe231023fe3fe23fe3fe012ff23fe3fe12ff23fe3fee31023fe3fe23fe3fe012ff2ff12ff23fefee30231023fee23fee012fe2fe12fe2fee3ee23102eee01e2fe1eeeee230231023fe3fe23fe3fe012ff23fe3fe12ff23fe3fee31023fe3fe23fe3fe012ff23fe3fe12ff23fe3fee231023fe3fe23fe3fe012ff23fe3fe12ff23fe3fee31023fe3fe23fee012fe23fe3fe12fe23feeee30231e01eeeee231eeeee023eee23eee
2121e03e2103e21e03efeee03e210fe0f3e2ff103efe0f3e2fee1e03e2103efe0fe1e03efeeee2103e2103e210f3ef0f3ff10f3e2ff0f3ef3e2103e2fee03e2ffe1e03e2ffe03210fe0ff10fe0fe210ff0ff10f3ff0ff3e2103e2ff3e2fe032ff2ff3e2ff103e2ffe032fe2ff3e2ff103e210f3e2ff0f3e2ff10fe0f3e2ffe0321e0fee210f3f2ff0f3ff10f3e2ff0f32ff2ff3e2103e2ffe03e2ffe103e2fee03e2ffee03e2103210ff0ff10ff0ff210ff0ff10ff0ff321e03efee21032ff2ff3e2ff03ff32ff2ff1032ff2ff3e2ff032ff2ff32fe2ff03210ff0ff10ff0ff210ff0ff10ff0ff32103efe0fe103efe03efe2103ff32ff2ff0f32ff2ff103ff32ff2ff03ff32ff2ff103210fe0ff10fe0fe210f3ff0ff10f3ff0f3ff3e21032fe2ff3e2ff032ff2ff3e2ff103e2ff3e2fe032ff2ff3e2ff03210ff0ff10f3ef0ff210ff0ff10f3ff0f3ff321e03e2ffee21032ff2ff32fe2ff032ff2ff32ff2ff1032ff2ff3e2ff032ff2ff32ff2ff3e2103e2103e2fee03e2ffe1e03e2ffee03e2103e2ff3e2fe032ff2ff3e2ff103e2ffe03e2ff3e2fee1e03e2103e2ffe03e2ffe1e03e2ffee103e2103e2103efe03ef3e2fe103efe03efee03e210f3e2ff0f3e2ff103ff3e2ff0f3e2ff3e21e03e2ffee103e21e0fe1e0fee03e210fe0f3e2ff10fe0f3e2feee03e210321e0fe1e0fe210f32ff2ff0f32ff2ff10f32fe2ff0f32ff2ff3e2103e2ffe03e2ff3e2fe103e2ffe03e2ffe03210fe0f3ef10fe0f3e2fe210f3ff0f3ff10f32ff2ff0f32ff2ff3e21032ff2ff3e2ff032ff2ff3e2ff1032fe2ff3e2ff032ff2ff3e2ff103e210f3e2ff03ff32ff2ff10f3e2ff0f3e2ff3e2103e2fee03e2ffe1e03e2fee03210fe0fe1e0fe2103ff32ff2ff0f32ff2ff103ff32ff2ff03ff32ff2ff3e2103e2ffe032fe2ff3e2ff103e2ffe03e2ff3e2fe3e21e03e21e03e2feeeee1e2103e21e03e210fe0fe1e0fee1e03e21e0feeee03e2103e210f3ef0f3e2ff10f3ef0f3efe0321e0fee210f32fe2ff0f32ff2ff10f3ef0f3ff3e2103e2ffe03e2ffe1e03e2ffe103e210fe0ff10fe0fee03e210ef0e3ef10ef0ef3e21e03e2feeee1e03e2103e210fe0fe1e0fee03e210ef0ef10ee0efe1e03e210ee0ee10ee0eeee
2121032103e210ee0ee1e0eee03e210ee0ee10ee0eee1e03e210ee0ee1e0eee2103210ff0ff10ff0ff210ff0ff10ff0ff3210f3e2ff0f3e2ff103efe0f3e2ff210f32ff2ff0f32ff2ff103ff32ff2ff0f32ff2ff03210ff0ff10ff0ff210ff0ff10ff0ff3210f3ef0f3ff10f3e2ff0f3ef210f3ff0f3ff10f32ff2ff0f3ff103210ff0ff10ff0ff210ff0ff10ff0ff32103efe03ef3e2fe103e2ffe03e2ffe2103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff03210ff0ff10ff0ff210ff0ff10ff0ff32103ef3e2ff0f3e2ff103e2ff3e2fe03ef3e2ff2103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff03ff32ff2ff3e2103e21032ff2ff3e2ff032ff2ff32fe2ff1032ff2ff3e2ff032ff2ff3e2ff3e21e03e2f1efee032103e2fee03e2ffe1e03e2ffe21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32fe2ff032ff2ff32ff2ff3e2103e2ffe03e2ffe103e21ff1efe03e2f1ffe103e2103e2ff3e2fe032ff2ff3e2ff103e2ffe032fe2ff3e2ffe03e21032ff2ff3e2ff032ff2ff32fe2ff1032ff2ff3e2ff032ff2ff3e2ff3e21e03e21ff1efee032103e210eee10eee3e21e0fee0e3e210fe0ee10fe0ee103e210eee10eeee0e3e21e0eee2103210ff0ff10ff0ff210ff0ff10ff0ff3210f3ff0ff10f3ff0f3ff210ff0ff10f3ff0f3ff03210ef0ef10ef0ef210ef0ef10ef0ef3210ff0ff10ff0ff210ff0ff10ff0ff103210ff0ff10ff0ff210ff0ff10ff0ff3210f3e2ff0f32fe2ff103ff3e2ff03ff3e2ff210f32ff2ff0f32ff2ff103ff32ff2ff03ff32ff2ff03210ef0ef10ef0ef210ef0ef10ef0ef3210f3ff0f3ff103ff32fe2ff0f32ff2ff210f3ff0f3ff103ff32ff2ff0f32ff2ff3e21032103e2ffe03e2ff3e2ff103e2ffe03e2ffe21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff3e21032fe2ff3e21ff1e0fe032ff2ff3e21ff1ff103e2ffe032fe2ff3e210fe0fe1e0fe0321032ff2ff3e2ff03ff3e2ff103e2ff3e2ff032ff2ff3e2ff21032ff2ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff3e21032ff2ff3e21ff1ff032ff2ff321efe21ff1ff1032ff2ff3e210fef10fef032ff2ff3e21ff1ff1032103e2ffe03e2ffe1e03e2ffe21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32fe2ff032ff2ff32ff2ff3e2103e21ff1ffe03e2f1ffe103e21ff1efe03e21ff1ffe032103e2ffe03e2ff3e2ff103e2ffe03e2ffe21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff3e21032fe2ff3e210fe0fe1e0fe032ff2ff3e210fef10fe0fe103e2f1ffe032f1ef2f1ff3e210fe0fe1e0fe103e2103210f3ef0f3ef10f3ef0f3ef210f3ff0f3ff10f3f2ff0f3ff321e03e2ffee21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff3e2ff032ff2ff32ff2ff03210f3ff0ff10f3ef0f3ff210f3ff0f3ff10f3ff0f3ff32103e2ffe03e2ff3e2fe103e2ffe03e2ffe21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff103210f3e2ff0f3e2ff103efe03ef3e2ff210f32ff2ff0f32ff2ff103ff32ff2ff03ff32ff2ff3e21032ff2ff3e2ff032ff2ff32fe2ff1032ff2ff3e2ff032ff2ff3e2ff03210f3e2ff0f3e2ff103ef3e2ff03ef3e2ff210f32ff2ff0f32ff2ff103ff32ff2ff03ff32ff2ff32103e2fee03e2ffe1e03e2fee21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32fe2ff032ff2ff32ff2ff3e2103e2103e2ffe03e2ffe103e2fee03e2ffee03e21032fe2ff3e2ff032ff2ff3e2ff103e2ffe032fe2ff3e2ffe103e21e03e2ffeee03e2103e2ffe03e2ffe103e2ffe03e2ffee032103e210eee1eee0ee1e0ee2103210ff0ff10f3ff0f3ff210ff0ff10f3ff0f3ff321032fe2ff3e2ff032ff2ff3e2ff103e2ff3e2ff032fe2ff3e2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff03210ef0ef10e3ff0e3ef210ef0ef10e3ff0e3ff32103ff3e2ff03ff32fe2ff1032ff2ff3e2ff032ff2ff3e2ff21032ff2ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff103210f3f2ff0f3f2ff10f3e2ff03ef32ff2ff210f32ff2ff03ff32ff2ff103ff32ff2ff03ff32ff2ff32103e2ffe03e2ff3e2ff103e2ffe03e2ffe21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff03210e3f2ff0e3ef10e32ff2ff0e3e2ff210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ff321032fe2ff3e2ff032ff2ff3e2ff103e2ff3e2ff032fe2ff3e2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff3e2103e21032ff2ff3e2ff032ff2ff32ff2ff1032ff2ff3e2ff032ff2ff3e2ff3e21e03e21ff1efee032103e2ffe03e2ffe1e03e2ffe21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff3e2103e21ff1ffe03e21ff1ffe103e21ff1ffe03e21ff1ffe103e21032ff2ff3e2ff032ff2ff3e2ff103e2ff3e2fe032ff2ff3e2ffe03e21032ff2ff3e2ff032ff2ff32ff2ff1032ff2ff3e2ff032ff2ff3e2ff3e2103e21efee03e21ff10fe0fee1e03e21e0feee201320e13e210ef0ef10ee0ef3e20e1ff0e1ff0e13e210ee0ee10ee0ee3e20e1ff0e1e3ef2013210ef0ef10ef0ef210ef0ef10ef0efe13210ff0ff10ff0ff210ff0ff10ff0ff3201ff1ff01ff1ff201ff1ff01ff1ff013210ef0ef10ef0ef210ef0ef10ef0efe13210f3ff0f3ff10f32ff2ff0f3ff210f3ff0ff10f32ff2ff0f3ff3201ff1ff01ff13ff3ff201ff1ff01ff13ff3ff320e13e20e1ff0e1ff3e20ee0ee0e13e20e1ff0e13ef3ef3e20ee0ee20e13201ff1ff01ff1ff201ff1ff01ff1ff3201ee1ff01ee1ff20f1ff01ee1ff0e13201ff1ff01ff13ff3ff201ff1ff01ff13fff3201ee1ff01ee1ff201ee1ff01ee1ff13201e3e201e3efeeee20132103ff3e2ff03ff32ff2ff1032ff2ff3e2ff03ff3e2ff2103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff03ff32ff2ff3201ff132ff2ff32ff2ff013ff3ff132fe2ff32ff2ff201ff132ff2ff32ff2ff013ff3ff132ff2ff32ff2ff132103e2ffe03e2ffe1e03e2ffe21032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff2f1ff1032ff2ff321efe21ff1ff032ff2ff321ff1ff21ff1ff32013e2ff3e2ff1e3e2fe013e2ff3e2ffe20132ff2ff32ff2ff132f0ff2ff32ff2ff0132ff2ff32ff2ff1320ff0ff20ff0ff320ff0ff2ff01321032fe2ff3e2ff032ff2ff3e2ff103e2ff3e2ff032fe2ff3e2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff320132ff2ff32ff2ff13e2ff32fe2ff0132ff2ff32ff2ff13e2ff3e2ff20132ff2ff3ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff13e21032ff2ff3e21ff10fff032ff2ff321efe21ff1ff1032ff2ff3e210fe0ff10fe0fe032ff2ff3e210fff10ff0ff32013e2ff3e2ffe01e3e2fee20132ff2ff32ff2ff1320fe0fe20ff0ff320ff0fe20ff0ff0132ff2ff32ff2ff1320fee20ff0ff320fe0fe20ff0ff32013e2013effe013effe3e201ff13ef3ef01ff1e3e2fee013e201e3efee3e2013ef3efe013e2fe3e2ffee2013201ff132ff2ff32ff2ff01ff132ff2ff32ff2ff201ff132ff2ff3ff01ff132ff2ff32ff2ff3201ff13ff3ff01ff132ff2ff3ff201ff13ff3ff01ff13ff3ff1320132fe2ff32ff2ff13e2ff3e2ff013e2ff32fe2ff13e2fe3e2f0fe20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff320132ff2ff32ff2ff13e2ff3e2ff0132ff2ff32ff2ff13e2ff3e2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff0132013ff3ff132ff2ff32ff2ff0132ff2ff32ff2ff132fe2ff32ff2ff2013ff3ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff32013ff3ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff2013fff132ff2ff32ff2ff0132ff2ff3ff132ff2ff32ff2ff132013e2ff3e2ff1e3e20fee013e2ff3e2ffe20132ff2ff32ff2ff1320ff0ff2f0ff32f0ff2f0ff0132ff2ff32ff2ff1320ff0fe20ff0ff320ff0ff20ff0ff32013e2ff32ff2ff13e2f0fe3e2ff013e2ff3e2ff1e3e20fe0fe20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff1320ff0ff20ff0ff320ff0ff2f0ff01320e13e21e0eee3e20ee0ee0e1e3e20eee2013210ef0ef10e3ef0e3ef210ef0ef10e3ff0e3ffe132103ff32ff2ff03ff32ff2ff1032ff2ff32fe2ff032ff2ff32ff2ff2103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff32013ff3ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff2013ff3ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff013210e3ef0e3ef10e3e2ff0e3e2ff210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ffe1321032ff2ff3e2ff032ff2ff32fe2ff1032ff2ff3e2ff032ff2ff3e2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff320132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132fe2ff32ff2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff320e13e20e13e2fe3e2ff0e1e3e2fe3e20ee0ee0e13e20ee0ee3e20ee0ee20e132013eff132ff2ff32ff2ff013ef3ef132ff2ff32ff2ff2013fff132ff2ff32fff013f2ff3ff132ff2ff32ff2ff3201ee13ff3ff01ee132ff2ff32ff2ff201ee13ff3ff01ee132ff2ff32ff2ff0e132013e2ff3e2ff132ff2ff32ff2ff013e2ff3e2ff132ff2ff32ff2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff3201ee132ff2ff32ff2ff01ee132ff2ff32ff2ff201ee132ff2ff32ff2ff01ee132ff2ff32ff2ff13e20132103e2ffe03e2ff3e2ff103e2ffe03e2ffe21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff320132fe2ff32ff2ff13e2ff3e2ff013e2ff32fe2ff13e2ff3e2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff13e210321ff1ef21ff1ff3e210fe0fe1e0fe032f1ff2f1ff3e210fe0ff10fe0fe103e21ff1ffe0321ff1ef21ff1ff3e210fe0fe1e0fe3e20132f0ff2ff32ff2ff13e20ff0ff320fee20ff0ff01320fe0fe20ff0ff320ff0ff20ff0ff13e20ff0fe3e20ff0ff0132103e2ffe03e2ffe1e03e2ffe21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff32013e2ff3e2ff1e3e2ff013e2ff3e2ffe20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff13e2103e21ff1ffe03e21ff1ffe103e210fe0fe10fe0fee03e21ff10fe0ffe3e201320fe0fe20ff0ff320fe0fe20ff0ff13e20fe0fe3e20ff0fe013e20ff0ff320fe0fe20ff0ff1e3e20fe0fe3201e3e201e3e2feeeee201320132ff2ff32ff2ff13e2ff32fe2ff0132ff2ff32ff2ff13e2ff3e2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff320132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132fe2ff32ff2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff132013e2fe3e2ffe01e3e2fee20132ff2ff32ff2ff1320fe0fe20ff0ff320ff0fe20ff0ff0132f0ff2f0ff32f0ff2ff1320fee20ff0ff320fe0fe20ff0ff32013e2ff3e2ffe013e2f0fe3e2ffe20132ff2ff32ff2ff1320ff0ff20ff0ff320ff0ff20ff0ff0132ff2ff32ff2ff1320ff0fe20ff0ff320ff0ff20ff0ff01320132fe2ff32ff2ff13e2ff3e2ff013e2ff32fe2ff13e2ff3e2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff320132ff2ff32ff2ff13e2ff3e2ff0132ff2ff32ff2ff13e2ff3e2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff13e201320ff0ff20ff0ff320ff0ff20ff0ff13e20ff0ff320fee20ff0ff01320fe0fe20ff0ff320ff0ff20ff0ff13e20ff0fe3e20ff0ff32013e20fee3e20fe0fee01e3e20feee201320ff0ff20ff0ff320ff0ff2f0ff1320fe0fe20ff0ff320ff0fe20ff0ff01320ff0ff20ff0ff320ff0ff20ff0ff13e20ff0ff320fe0fe20ff0ff12103e2103210fe03efe10fe0fe2103ff32ff2ff03ff32ff2ff10f3f2fe03ff32fe2fe3e2103e2ff3e2ff032ff2ff3e2ff103e2ffe032fe2ff3e2ff032103ef3e2ff03ef3e2ff103ef3e2fee2103ff32ff2ff03ff32ff2ff103ff32fe2fee3e21032ff2ff3e2ff032ff2ff32ff2ff1032ff2ff3e2ff0e3e2ff10e3e2103e2ffe03e2ffe103e2ffe03e2ffe0e3e21032ff2ff3e2ff0e3e2ff103e2ff3e2fe0e3e2ff3e21e03e21e03e2ffe1e03e2feeee0321e0eee21032103ef3e2ff03ef32fe2ffe2103ff32ff2ff03f2ff32ff2ffe32103e2ffe03e2ffe1e0ee21032ff2ff32ff2ff032ff2ff32ff2ff10e32ff2ff0e32ff2ff03210e32ff2ff0e3e2ffe210e32ff2ff0e32ff2ffe32103e2ffe03e2ff3e2ffe21032ff2ff32ff2ff032ff2ff32ff2ffe10e3e210e3e2ff0e32ff2ff10e3e2ff0e32fe2ff0ee3e2103e2103e2ffe03e2ff3e21efe103e2ffe03e2ffee03e21032ff2ff3e2f1ff032ff2ff3e2ff103e2ff3e21ef1ef032ff2ff3e21ff1ffe103e2103e2ffe03e2ffe1e03e2ffee03e2103e2ffe032fe2ff3e21ff1ef103e2ffe03e2ffee103e210e3e21e03e2ffe1e03efe0e3e2103e2ffe0e3e2ff103efe0ee10ee0e3e210fe0ee1e0eee03e210e3e210e3e2ff0e3e2ff10e3e2ff0e3e2ff0ee10e3e210e3e2fe0e3e2ff10ee0e3e2fe0ee3e21e03e2103e2ffe03e2ffe103e2fee03e2ffee1e03e21e03e2feeee201320eee2013210e3e2ff0e3e2ffe210e32ff2ff0e32ff2ffee1321032ff2ff3e2ff032ff2ff3e2ffe21032ff2ff32ff2ff032ff2ff32ff2ffe320132fe2fe32fe2fe13e2fe32fe2fee20132fe2fe32fe2fe132fe2fe32fe2feee320e13e20eee3e20eeee20e132013e2fe3e2fe132fe2fe32fe2fee20132fe2fe32fe2fe132fe2fe32fe2fee3201ee132fe2fe32fe2fee201ee132fe2fe32fe2feee13e2013e21032ff2ff3e2ff032ff2ff32ff2ff1032ff2ff3e2f1ff032ff2ff3e2ff32013e2fe3e2fee0ee20132fe2fe32fe2fe132ff2ff32ff2ff0e132ff2ff32ff2ff13e2103e21e0feee03e210fe0fe10fe0fee1e03e21e0feee3e2013e20ff0ff3e20ff0ffe013e20fe0fe3e20ff0ffe013e21032ff2ff3e21ff1ff032ff2ff3e21ff1ff1032fe2ff3e21ff1ef032ff2ff3e21ff1ff320eee20e132fe2f0ff32f0fe2ff0e13e20ff0ff320fee20ff0ff1e3e2013e20fe0fe3e20fe0fee01e3e20fe0fee3e20132013e2fe3e2fe1e3e2ff0ee20132fe2fe32fe2fe132ff2ff32ff2ff0e132ff2ff32ff2ff320132fe2fe32fe2fe13e2fe3e2fee20132fe2fe32fe2fe132fe2fe32fe2fee13e201320fe0fe20ff0ff320fe0fe20ff0ff13e20fe0fe3e20ff0fe013e20ff0ff320fe0fe20ff0ff1e3e20fe0fe3e201320ff0ff20ff0ff320ff0ff20ff0ff13e20ff0ff3e20ff0ff01320fe0fe20ff0ff320ff0ff20ff0ff13e20ff0fe3e20ff0ff01320ee0ee20e132ff2ff32ff2ff0e1320ee0ee2f0ef32f0ee2ffe13e2013e20ff0ff3e20ff0ffe013e20fe0fe3e20ff0ffe3e201320fe0fe20ff0ff320fe0fe20ff0ff13e20fe0fe3e20fe0fe013e20ff0ff320fe0fe20ff0ff1e3e20fe0fe0e13e2013e2103e2ffe032fe2ff3e21ff1ff103e2ffe03e2ff3e21efe3e20e13e20ff0fe3e20ff0ff0e13e20fe0fe3e20ff0ffe013e2103e2ffe03e2ffe103e2ffe03e2ffe3e20e13e20fee3e20fe0fe0e1e3e20feee3e201320eee20e1320eee20ef0ef320ee0ee20ef0ef0e13e20ef0ef320eee20ef0efe13e2013e20fe0fe3e20fe0fee01e3e20fe0fee3e2013e20ff0ff3e20ff0ffe013e20fe0fe3e20ff0ffe013e20e13e20ef0ef3e20ef0ef0e13e20ee0ee3e20ef0efe1e3e2013e20fe0fe3e20fe0fee01e3e20fe0fee
22103210e13e20ee0eee0ee10e13e20ee0eee0ee210e1320e1ff0e1ff20e1ff0e1ff320e3ff0e3ff20ef0e3ff0e3210eee10eee210eee10eee10e1320e1ff0e1ff20e1ff0e1ff320e31ee1ff0e31ee1ff20e31ff1ff0e31ff1ff0e3210eee10eee210eee10eee321013e201ff13ef3ef01ff13e2ff3ef3e203e1ff3e1ff03e1ff3e1ff1e3e203e12fe2ffe03e1e2fee03e2103ef32fe2ff03ef32ff2ff103e2ff3e2ff03e2ff32ff2ff3e2103e2ffe03e2ff3e2ff103e2ffe03e2ff3e21efe1013e2013eff1e3e2ff013ef3efe3e203e1ff3e12fff03e1ff3e12fe2ffe03e2103e2ff3e2ff03e2ff3e2ff103e2ff3e2ff03e2ff3e2ff3e2103e2ffe03e2ffe1e03e2ffe21013201ff13ff3ff01ff132fff3ff201ff13fff01ff13ff3ff32031ff1ff31ff1ff031ff1ff31ff1ff2031ff1ff31ff1ff031ff1ff31ff1ff1320132ff2ff32ff2ff132fe2ff32ff2ff0132ff2ff32ff2ff13e2ff32fe2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff320312ff2ff12ff2ff312ff2ff12ff2ff0312ff2ff12ff2ff312ff2ff12ff2ff20312fff12fff312ff2ff12ff2ff0312ff2ff12ff2ff312ff2ff12ff2ff032103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff03ff32ff2ff2103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff03ff32ff2ff321032ff2ff32f1ff2ff032ff2ff32ff2ff1032ff2ff321ff1ff21ff1ff032ff2ff32f1ff2f1ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff321ff1ff2f1ff032ff2ff32ff2ff1013201ff132ff2ff32ff2ff013ff3ff132ff2ff32ff2ff201ff132ff2ff3ff013ff3ff132ff2ff32ff2ff32031ff1ff31ff1ff031ff1ff312ff2ff12ff2ff2031ff1ff31ff1ff031ff1ff312ff2ff12ff2ff1320132ff2ff32ff2ff13e2ff3e2ff0132ff2ff32ff2ff13e20fe0fe3e2f0ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132f0ff2f0ff32ff2ff320312ff2ff12ff2ff31e2ff12ff2ff0312ff2ff12ff2ff3e12ff2ff20312ff2ff12ff2ff312ff2ff12ff2ff0312ff2ff12ff2ff312ff2ff12ff2ff0321032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff321032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff1032f1ff2f1ff321ff1ef21ff1ff032ff2ff321ff1ff21ff1ff21032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff1032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff0321ee1ee21ee1ee32103210ee0ee1e0ee210e32ff2ff0e3ff10e32ff2ff0e32ff2ff3e21032fe2ff3e2ff032ff2ff3e2ff103e2ff3e2ff032ff2ff3e2ff03210eee10eee210e3ff0e3ef10e32fff0e3ef3e21032ff2ff3e2ff032ff2ff32ff2ff1032ff2ff3e2ff032ff2ff3e2ff103e210e32ff2ff0e32ff2ff10e32fe2ff0e32ff2ff3e2103e2ff3e21efe03e2ff3e2f1ff103e2ffe03e2ff3e21ff1ef03210eee1ee210e32ff2ff0e3e2ff10e32ff2ff0e3e2ff3e21032ff2ff3e2ff032ff2ff3e2ff103e2ff3e21ff1ff032ff2ff3e2f1ff2103210f3ff0f3ff103ff32ff2ff03ff32ff2ff210f3ff0f3ff103ff32ff2ff0f3ff321032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff03210e3ff0ef10e3ff0e3ff210ef0ef10e3ff0e3ff321032ff2ff32ff2ff032fff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff21032ff2ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff10321032fff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff2103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff321032ff2ff321ff1ff2f1ff032ff2ff32f1ff2ff1032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff21032ff2ff32f1ff2ff032ff2ff32ff2ff1032ff2ff321ff1ff21ff1ff032ff2ff32f1ff2f1ff03210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ff210e32ff2ff0e3ff10e32ff2ff0e32ff2ff321032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff321ff1ff2f1ff032ff2ff32ff2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff103210e13e20ee0eee0ee10e13e20ee0eee0ee210e1320e13ff3ff0e132ff2ff32ff2ff20e13ff3ff0e132ff2ff32ff2ff320e31ee1ff0e31ee12ff2ff20e31ff1ff0e312ff2ff12ff2ff0e3210eee10eee210eee10eee10e1320e132ff2ff32ff2ff0e132ff2ff32ff2ff20e132ff2ff32ff2ff0e132ff2ff32ff2ff320e31ee12ff2ff0e31ee12ff2ff20e312ff2ff12ff2ff0e312ff2ff12ff2ff0e3210eee10eee210eee10eee321013e2013e2ff3e2ffe01e3e2ffe3e203e12ff2ff3e1e2fe03e12ff2ffee03e2103e2ff3e2ff03e2ff3e2ff103e2ff3e2f1ef03e2ff3e2ff3e21e03e21efeee101e3e203e12ff2ffe03e1e2feee03e2103e2ffe03e2ff3e21ff1ff103e21ff1ffe03e2f1fe3e21efee2101320132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff320312ff2ff12ff2ff312ff2ff12ff2ff0312ff2ff12ff2ff312ff2ff12ff2ff20312ff2ff12ff2ff312ff2ff12ff2ff0312ff2ff12ff2ff312ff2ff12ff2ff132013e2ff32fe2ff13e20fe0fe3e20fe0fe013e2ff3e2ff1e3e20fee20132ff2ff32ff2ff1320ff0ff20ff0ff320ff0ff20ff0ff0132ff2ff32ff2ff1320ff0ff20ff0ff320ff0ff20ff0ff320312ff2ff12ff2ff3e120ff0ff20ff0ff0312fe2ff12ff2ff3e120fe0fe20ff0fe20312ff2ff12ff2ff3120ff0ff2f0ff12f0ff2f0ff0312ff2ff12ff2ff3120ff0ff20ff0ff120ff0ff20ff0ff0321032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32f1ff2f1ff032ff2ff32ff2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32f1ff2f1ff032ff2ff32ff2ff3210321ff1ff21ff1ff321efe21ff10ff0ff0321ff1ff21ff1ff321ff10fef21ff1ff10321ff1ff21ff1ff3e210ff0ff10ff0ff0321ff1ff21ff1ff3210fe0fe1e0fe210ff0ff10ff0ff210321ff1ff21ff1ff321ff10fff21ff1ff032f1ff2f1ff321ff1ff21ff1ff10321ff1ff21ff1ff3210ff0ff10ff0ff210ff0ff10ff0ff0321ff1ff21ff1ff3210fff10ff0ff21ff10ff0ff101320132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff13e2ff32ff2ff20132ff2ff32ff2ff132ff2ff32ff2ff0132ff2ff32ff2ff132ff2ff32ff2ff320312ff2ff12ff2ff312ff2ff12ff2ff0312ff2ff12ff2ff312ff2ff12ff2ff20312ff2ff12ff2ff312ff2ff12ff2ff0312ff2ff12ff2ff312ff2ff12ff2ff132013e2f0fe3e2f0ffe013e20fe0fe3e20ff0fee20132f0ff2f0ff32f0ff2ff1320ff0ff20ff0ff320ff0ff20ff0ff01320ff0ff20ff0ff320ff0ff20ff0ff1320fe0fe20ff0ff320ff0ff20ff0ff32031e2fe12ff2ff3e120fee20fe0fe03e120ff0ff20ff0ff3e1e20fee20312ff2ff12ff2ff3120ff0ff20ff0ff120ff0ff20ff0ff03120ff0ff20ff0ff120ff0ff2f0ff3120ff0ff20ff0ff120ff0ff20ff0ff0321032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff10321ff1ff21ff1ff321ff1ff21ff1ff032f1ff2f1ff321ff1ff21ff1ff21032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff10321ff1ff21ff1ff321ff1ff21ff1ff032f1ff2f1ff321ff1ff21ff1ff3210321ff1ff21ff1ff3e210ff0ff10fe0ff0321ff1ff21ff1ff3e210ff0ff10ff0ff10321e0fe1e0fe210fff10ff0ff3e210fe0ff10fe0fe0321ff10fe0ff21ff10ff0ff3e210ff0ff10ff0ff210321ff1ff21ff1ff3210ff0ff10ff0ff210ff0ff10ff0ff0321ff1ff21ff1ff3210ff0ff10ff0ff210ff0ff10ff0ff10321ff10ff0ff21ff10ff0ff3210ff0ff10ff0ff210ff0ff10ff0ff0321ff10fff21ff1ff3210ff0ff10ff0ff210ff0ff10ff0ff0321ee1ee21ee1ee32103e210e3e2ff0e32ff2ff10e3e2ff0e3e2ff3e2103e2f1ffe03e2ffe103e21ef1efe03e21ff1ffe03e210e32ff2ff0e3e2ff10e32ff2ff0e3e2ff3e2103e2ff3e21ff1ef032fe2ff3e21ff1ff103e2f1ff3e21efe03e2f1ff3e21ff1ff103e210e3e21ff1ff0e3e2f1ff10e3e21ffe0e3e21ffe3e21e03e21ff1efe1e03e21efee03e210e32fe2ff0e3e2ff10e3e21ffe0e3e21fee3e2103e21ff1ffe03e21ff1ff3e21efe103e21ffee03e21feee210321032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff321032f1ff2f1ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff10321ff1ff21ff1ff3210fef10fe0ff21ff10ff0ff0321ff1ff21ff1ff321ff10fff21ff1ff21032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff10321ff1ff21ff1ff321ff10fff21ff10fff032f1ff2f1ff321ff1ff21ff1ff03210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ff210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ff321032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff1032f1ff2f1ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff21032ff2ff321ff1ff21ff1ff032ff2ff32f1ff2f1ff1032f1ff2f1ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff10321032ff2ff32f1ff2f1ff032ff2ff32f1ff2f1ff1032fe2fe321ffe21ffe032fe2fe321ffe21ffe21032ff2ff32f1ff2f1ff032ff2ff32f1ff2f1ff1032fe2fe321ffe21ffe032fe2fe321ffe21ffe3210321ff1ff21ff1ff3210fe0fe10fe0fe210ff0ff10ff0ff0321ff1ff21ff1ff3210ff0ff10fe0ff210ff0ff10ff0ff10321ffe21ffe321e0fee210ff0ff10efe0321ffe21ffe3210fe0fee210ff0ffe210321ff1ff21ff1ff3210ff0ff10ff0ff210ff0ff10ff0ff0321ff1ff21ff1ff3210ff0ff10ff0ff210fff10ff0ff10321ffe21ffe3210ff0ff10efe210ff0ff10efe0321ffe21ffe3210ff0ffe210ff0ffe03210e32ff2ff0e32ff2ff10e321ffe21ffe0e321fee21fee210e32ff2ff0e32ff2ff10e321ffe21ffe0e321fee21fee3210321ff1ff21ff1ff3210ff0ff10ff0ff210fff10ff0ff0321ff1ff21ff1ff321ff10ff0ff21ff10ff0ff10321ffe21ffe3210ff0ffe210ff0ffe0321fee21fee3210ffee210ffee210321ff1ff21ff1ff321ff10ff0ff21ff10ff0ff0321ff1ff21ff1ff321ff10fff21ff1ff10321ffe21ffe3210ff0ffe210ff0ffe0321fee21fee3210ffee210ffee2103210e13e20eeeeee210e1320e132fe2feee20e132fe2feeeeee321e0ee1e0ee2101320132fe2fee13e2feee20132fe2fee132fe2feeee132013e20fee3e20ee0eeee201320ff0ff20ff0ff320ef0ef20ef0ef1320fe0fe20ff0ff320fe0fe20ff0ff01320ff0ff20ff0ff320ef0ef20ef0ef13e20ff0ff320fe0fe20ff0ff3203e120ef0eeee03e120ee0eeee203120ef0efe120ef0efe3120ff0ff20ff0ff120ff0ff20ff0ff03120ef0efe120ef0efe3120fe0fe20ff0ff120ff0ff20ff0ff0e3210e3e210fe0fe1e0fe0e3e210ee0ef10ee0ef10ee0e3e210ee0ee10ee0ee210e3210ff0ff10ff0ff210ff0ff10ff0ff0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210ff0ff10ff0ff210ff0ff10ff0ff0e3210ef0ef10ef0ef210ef0ef10ef0ef10e13e201320ff0ff20ff0ff320ef0ef20ef0ef13e20ff0ff3e20ff0ff01320fe0fe20ff0ff320ef0ef20ef0ef13e20fe0fe3e20ff0ff3203e1eeee203120ef0efe120ef0efe3120fe0fe20fe0fe120ff0ff20ff0ff03120ef0efe120ef0efe31e20fe0fe120ff0ff20ff0ff0e3210ee0e3e21e0ee1e0ee10ee0ee210e3210ff0ff10ff0ff210ff0ff10ff0ff0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210fe0ff10fe0fe210ff0ff10ff0ff0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210eee10eee210e3210e3e210efe10efee10e3e210efe10eeee210e3210efe10efe210efe10efee10e3210efe10efe210efe10efeee10e3210e3e210eee10eeee10e3e210eee1eee210e3210efe10efe210efe10efee10e3210efe10efe210efe10efeee10e3e210e13e201320fe0fe20ff0ff320ee0ee20ef0ef13e20fe0fe3e20fe0fe013e20ff0ff320ee0ee20ef0ef1e3e20fe0fe3e203120ef0efe120ef0efe3e120ff0ff20ff0ff03120ee0eee120ef0efe3e120fe0fe20ff0f3ef0e3210ee0ee1e0ee210e3210fe0fe10fe0fe210ff0ff10ff0ff0e3210ef0ef10ee0ef210ef0ef10ef0ef10e321e0fee210ff0ff10ff0ff0e3210ee0ef10ee0ee210ef0ef10ef0ef10e13e2013e20ff0ff3e20ef0efe013e20ff0fe3e20ef0efe3e203120ee0eee120ef0efe3e120fe0fe20fe0fe031ee120ef0efe3e120fee20fe0fe0e321e0eee210e3e210f3ef0f3ef10f3e2ff0f3ef0e3210ee0ee1e0ee210ef0ef10e3ff0ef10e3e210fe0f3e2ff10fe0f3e2ff0e321e0eee210e3e2ff0e3ff10e3e2ff0e32fe2ff0e3210eee10eee210e3210e3e21eeee10eee210e3210efe10efe210efe10efee10e3210efe10efe210efe10efeee10e3210eee10eee210e3210efe10eee210efe10efee10e3210eee10eee210efe10e3ffeee
2210e32103e210ef0ef10e3ef0e3ef3e2103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032fff32ff2ff03e210eee10eee3e2103ff32ff2ff03ff32ff2ff103ff32ff2ff03ff32ff2ff103e210e3ef0e3ef10e3e2ff0e3e2ff3e21032ff2ff32fe2ff032ff2ff32ff2ff1032ff2ff3e2ff032ff2ff32fe2ff03e210eee10eee3e21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff2103210ef0ef10e3ff0ef210ef0ef10ef0ef32103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff03ff32ff2ff2103ff32ff2ff03ff32ff2ff103ff32ff2ff03ff32ff2ff03210efe10efe210efe10efe32103ff32ff2ff0f3ff103ff32ff2ff03ff32ff2ff210f3ff0f3ff103ff32ff2ff0f32fff103210e3ff0e3ff10e32ff2ff0e32ff2ff210e3ff0e3ff10e32ff2ff0e32ff2ff321032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff03210e3ffe10e32fffe210efe10e3ffe321032ff2ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff2103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff0e3210e3e210f3ff03ff32ff2ff103ff32ff2ff03ff32fff0e3e2103ff3ff0f3ff103ff3ff0f3ff10e3e2103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff0e3e2103ff32ff2ff03ff32ff2ff1032fff32ff2ff03ff32ff2ff210e3210f3ff0f3ff103ff32fff0f3ff210f3ff0f3ff10f3ff0f3ff0e3210f3ff0f3ff10f3ff0f3ff210f3ff0f3ff10f3ff0ff10e32103ff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032fff32ff2ff2103ff32ff2ff03ff32fff1032fff32ff2ff03ff32ff2ff0e32103ff32fff0f3ff103ff32ff2ff03ff32ff2ff210f3ff0f3ff103ff32ff2ff03ff32ff2ff10e32103e210e3e2ff0e3e2ff10e3e2ff0e3e2ff3e21032ff2ff3e21ff1ff032ff2ff3e2f1ff1032fe2ff3e21ff1ff032ff2ff3e21ff1ff03e210eee10eee3e21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff3e21ff1ff032ff2ff321ff1ef2f1ff103e210e3e2ff0e3e2ffe3e2103e21ff1ff3e21ff10fe0fe0321ff1ef2f1ff3e21ff10fffe03e210eeee3e21032f1ff2f1ff3e21ff1ff032fe2fe3e21ffee2103210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ff210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ff321032ff2ff32f1ff2f1ff032ff2ff32ff2ff1032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff21ff1ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff321ff1ff21ff1ff032ff2ff321ff1ff2f1ff03210e32ff2ffe10e32ff2ffe210e32ff2ffe10e32ff2ffe321032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff321ff1ff2f1ff032ff2ff32f1ff2f1ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32f1ff2f1ff032ff2ff32ff2ff103210e32ff2ff0e32ff2ffe210e32ff2ff0e32ff2ffe3210321ff1ff21ff1ff321ff10fff21ff1ff032f1ff2f1ff321ff1ff21ff1ffe21032f1ff2f1ff321ff1ff21ff1ff032f1ff2f1ff321ff1ff21ff1ffe03210e32ff2ffee210e32ff2ffee321032f1ff2f1ff321ff1ff21ff1ff032fe2fe321ffe21ffee21032ff2ff321ff1ff21ff1ff032fe2fe321ffe21ffee0e3210e3e21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32f1ff2f1ff032ff2ff32ff2ff0e3e21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff10e3e21032fe2fe321ffe21ffe032fe2fe321ffe21ffee0e3e21032fe2fe321fee2feee210e321032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff0e321032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff21032ff2ff32ff2ff032ff2ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff10e321032fe2fe321ffe21ffe032fe2fe321ffe2fee21032fe2fe321ffe2fe032fe2fe32fe2fee0e321032fe2fe32fe2feee21032fe2fe32fe2feeee
2201ee1320e13e210f3ff0f3ff10f3ff03ef3ff3e201fe13ff3ff013efe13ff3ff0e13e2103ff32fff03ef3ff103ff32ff2ff03ef32ff2ff3e201fe13ff3ff013efe132ff2ff32fff20e13210f3ff0f3ff10f3ff0f3ff210ff0ff10ff0ff3201fe1ff01fe13ff3ff201fe1ff01fe13fff0e13210f3ff0f3ff103ff32ff2ff03ff32fff210f3ff0f3ff103ff3ff0f3ff3201fe13ff3ff013ffe13ff3ff201fe1ff01fe13ff3ff320e13e20e13fff0e13ff3ff3e20e1ff0e13ff3ff0e13e20e13ff32fff0e13ff3ff3e20e13ff3ff0e13ff3ff20e1320e1ff0e13fff20e1ff0e1ff320e1ff0e1ff20e1ff0e1ff0e1320e1f3ff0e13ff3ff20e1ff0e13ff3ff320e13ff3ff0e13ff3ff20e13ff3ff0e1ff01ee1320e13e21032ff2ff32ff2ff03e2ff32ff2ff1032ff2ff32ff2ff03e2ff32ff2ff3e2013e2ffe132ff2ff32ff2ff013e2fee132fe2fe32fe2fee20e1321032ff2ff32ff2ff032fff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff21032fff32ff2ff03ff32ff2ff1032ff2ff32ff2ff032ff2ff32ff2ff32013ffe132ff2ff32ff2ff0132fe2fee132fe2fe32fe2fe2013ffe132ff2ff32ff2ff0132fe2fee132fe2fe32fe2fee320e13e20e132ff2ff32ff2ff0e132fe2fe32fe2fe3e20e132ff2ff32fffee20e1320e132ff2ff32ff2ff0e132fe2fe32fe2fe20e132fff3ff0e132fe2fe32fe2fe320e13ff3ffe20e13ff3ffeee
220321ee1ee21ee1ee3210e13e20e1ff0e13fff3e20e31ff1ff0e31ff1ff0e3e210e32ff2ff0e32ff2ff10e32fff0e3ff10e13e20e13ff3ff0e13ff3ff3e20e31ff1ff0e312ff2ff12ff2ff0e3e210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ff210e1320e1ff0e1ff20e1ff0e1ff320e31fff0e3ff20e3ff0e3ff0e3210e32ff2ff0e3ff10e3ff0e3ff210e3ff0e3ff10e3ff0e3ff10e1320e13ff3ff0e1ff20e1ff0e1ff320e31ff1ff0e312ff2ff12fff20e31ff1ff0e31ff1ff0e3210e32ff2ff0e32fff10e32ff2ff0e32ff2ff210e32fff0e3ff10e32ff2ff0e32ff2ff0321eee21eee3210e13e20e132fff3ffe3e20e31ff1ffe0e3e210e32fe2feeee210e1320e13ff3ffe20e13ff3ffe320e31ff1ffe20e31ff1ffe0e3210e32fe2feee210e32fe2feeeee
220321ee1ee21ee1ee3210e3e210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ff0e3e210e32ff2ff0e32ff2ff10e32ff2ff0e32ff2ff10e3e210e32fff0e32fff10e32fe2fe0e32fe2fe0e3e210e32ff2ff0e32f1fe2f1fee210e3210e3ff0e32fff10e32ff2ff0e32ff2ff210e3ff0e3ff10e32ff2ff0e32ff2ff0e3210e32fff0e32fff10e32ff2ff0e32ff2ff210e3ff0e3f2ff10e32fff0e3ff10e3210e3ff0e3ff10e32fe2fe0e32fe2fe210e3ff0e3ff10e32fe2fe0e32fe2fe0e3210e32ff2ff0e32ff2ffe210e32ff2ff0e32ff2ffeee
220321ee1ee21ee1ee3210e3e210e3210ef0e3e210ee0eeff210ef0e3210ef0eff210ef0efff0e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee1f0e3e21f0eef210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef1f0e321f0eff21f0eff10e32ff2ff0e32ff2ff0e3e210e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee10e3e210ee0eef0e3e210ee0ee10ee0ee210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210ef0eff210ef0eff0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee10e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e32ff2ff0e3210e3e21f0eef0e3e210ee0ee1f0eee210e321f0eff21f0eff0e3210ef0ef1f0ef210ef0ef1f0efe10e3e210e32fe2fe0e32fe2feee210e3210e3210ef0e3210ef0eff210ee0eeff210ef0e3210ee0eef210ee0eeff0e3210e3210ef0ef10ef0ef210ee0ee10ef0ef0e3210ef0ef10ef0ef210ee0ee10ef0ef1f0e321f0eff21f0eff210e3210ee0ee10ef0ef210ee0ee10ef0ef0e3210ee0ee10ef0ef210ee0ee10ef0ef1f0e321f0eff21f0eff10e32fff0e32ff2ff210e3210ef0e3210ee0eef2eff210ef0e32ef2eff0e3210e3210ee0ee10ef0ef2e10ef0ef0e3210ee0ee10ef0ef2e10ef0ef1f0e321f0eff21f0eff210e32e10ef0ef2e10ef0ef0e32e10ef0ef2e10ef0ef1f0e321f0eff21f0eff10e3f2ff0e32ff2ff0e3210e3210e3210ef0ef10ef0ef210ee0ee10ef0ef0e3210ef0ef10ef0ef210ee0ee10ef0ef10e3210ef0eff210ef0eff0e3210ef0ef10ef0ef210ef0ef10ef0ef210e3210ee0ee10ef0ef210ee0ee10ef0ef0e3210ee0ee10ef0ef210ee0ee10ef0ef10e3210ef0eff210ef0eff0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210e3210ef0ef10ef0ef210ee0ee10ef0ef0e3210ef0ef10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e3210ee0ee10ef0ef210ee0ee10ef0ef0e3210ee0ee10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e32ff2ff0e3210e321f0eff210ef0eff0e3210ef0ef1f0ef210ef0ef1f0efe210e3210ef0eff210ef0eff0e3210ef0ef1f0ef210ef0ef1f0efe210e3210e3210ee0ee10ef0ef2e10ef0ef0e3210ee0ee10ef0ef2e10ef0ef10e3210ef0eff210ef0eff0e3210ef0ef10ef0ef210ef0ef10ef0ef210e32e10ef0ef2e10ef0ef0e32e10ef0ef2e10ef0ef10e3210ef0eff210ef0eff0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210e3210ee0ee10ef0ef2e10ef0ef0e3210ee0ee10ef0ef2e10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e32e10ef0ef2e10ef0ef0e32e10ef0ef2e10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e321f0eff21f0eff0e3210e3210ef0eff210ef0eff0e3210ef0ef1f0ef210ef0ef1f0efe210e3210ef0eff210ef0eff0e3210ef0ef1f0ef210ef0ef1f0efe10e3210e32fe2fe0e32fe2fee210e32fe2fe0e32fe2feeeee
220321eee21eee3210e3e210e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee10e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee10e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0e3f2ef10ef0ef210ef0e32ef2ef10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0eee210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe0e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0eee210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe0e3e210e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee10e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee210e3210e32ef2ef0e32ef2ef10ef0ef210e32ef2ef0e32ef2ef10ef0ef0e3210e32ef2ef0e32ef2ef10ef0ef210e32ef2ef0e32ef2ef10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee10e3e210ee0ee10ee0ee0e3e210ee0ee10ee0ee210e3210e32ef2ef0e32e1f0ef2e10ef0ef10ef0ef210e32ef2e1f0ee0e32e10ef0ef2e10ee0ee10ef0ef0e3210e32e10ef0ef2e10ef0ef0e32e10ef0e3e2ef2e10e3f2ef0e32ef2ef10ef0ef210e32e10ef0ef2e10ee0ee0e32e10e32ef2ef0e32ef2ef2e10ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0eee210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe0e3210e3e210ee0ee10ee0ee0e3e210ee0ee10ee0eee210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efee210e3210e3210e3210ef0ef10ef0ef210ee0ee10ef0ef0e3210ef0ef10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e3210ee0ee10ef0ef210ee0ee10ef0ef0e3210ee0ee10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210e3210ef0ef10ef0ef210ee0ee10ef0ef0e3210e32ef2ef0e32ef2ef10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e3210ee0ee10ef0ef210ee0ee10ef0ef0e3210ee0ee10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe0e3210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210e3210ee0ee10ef0ef2e10ef0ef0e3210ee0ee10ef0ef2e10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e32e10ef0ef2e10ef0ef0e32e10ef0ef2e10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210e3210ee0ee10ef0ef2e10ef0ef0e3210ee0ee10ef0ef2e10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e32e10ef0ef2e10ef0ef0e32e10ef0ef2e10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe0e3210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe0e3210e3210e3210e32ef2ef0e32ef2ef10ef0ef210ee0ee10ef0ef0e3210e32ef2ef0e32ef2ef10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e3210ee0ee10ef0ef210ee0ee10ef0ef0e3210ee0ee10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210e3210e32e1f0ee2e10ee0ee0e32e10ee0ee2e10ee0ee10ef0ef210ee0ee10ef0ef0e3210e32e10ee0ee2e10ee0ee0e32e10ee0ee2e10ee0ee10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e3210ee0ee10ef0ef210ee0ee10ef0ef0e3210ee0ee10ef0ef210ee0ee10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe0e3210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210e3210ee0ee10ef0ef2e10ef0ef0e3210ee0ee10ef0ef2e10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e32e10ef0ef2e10ef0ef0e32e10ef0ef2e10ef0ef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210e3210ee0ee10ef0ef2e10ef0ef0e3210ee0ee10ef0e3f21f0eff2e10ef0e321f0eff210ef0eff10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef210e32e10ef0ef2e10ef0ef0e32e10e3f21f0eef0e3210ef0eff210ee0eef2e10e321f0eef210ee0eef0e3210ee0eef210ee0eef10e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0ef10e3210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe0e3210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efe210e3210ef0ef10ef0ef210ef0ef10ef0ef0e3210ef0ef10ef0ef210ef0ef10ef0efeeee
```

### File `results/AASBoxes.lean`

```lean
/-
A finite-time and analytic enclosure criterion for the AAS cycle.
By @0thomas with Codex (GPT-6). This file is conditional on
AGlob.Basin.Peak.LocalEvents. It does NOT postulate that assertion.
The result covers 0 < N ≤ nw 0.87899, overlapping the independently proved
interval 0.0008164 ≤ N < N₀. See AGlob.Basin.Peak.wide_of_events.

Definitions and lemmas by @brightburrow (PR #10), @Sy-Zhang (PR #219), and
@rdrd111 (PR #1127, PR #1126, strict_crossing from PR #1125). Peak chart,
profiles, bands and local tests from @rdrd111 PR #590. The compact maximum
and minimum argument, analytic line bound, overlap gluing and passage to
orbital stability and uniqueness are provided here.
-/
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.Ring.Int
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.FunProp
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.LinearAlgebra.Matrix.Charpoly.Coeff
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Algebra.Order.ToIntervalMod
import Mathlib.Topology.MetricSpace.HausdorffDistance
import Mathlib.Topology.MetricSpace.Thickening
import Mathlib.Analysis.Complex.Liouville
import Mathlib.Analysis.Complex.RealDeriv
/-
Forward solutions, the positive equilibrium and the Routh–Hurwitz threshold
for the Abernathy–Abernathy–Stevens system
rdrd111 with Codex (GPT-6)

The main theorems are AGlob.Entry.initial_value, AGlob.equilibrium_off_axis
and AGlob.Entry.below_threshold. This file contains no periodic orbit claim.

Model and threshold definitions from @brightburrow in PR #10.
The sparse characteristic polynomial calculation is due to @Sy-Zhang, PR #219.
The normalization and threshold argument reuse rdrd111's formalization for
part (a) following desk #6341 and PR #502. The new forward existence argument
uses a compact invariant region for Euler steps and a common ultrafilter.
-/

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

/-- State vector `(U, I, E, V)` represented as `Fin 4 → ℝ`. -/
abbrev State := Fin 4 → ℝ

/-- Uninfected tumor cells `U`. -/
def U (x : State) : ℝ := x 0

/-- Infected tumor cells `I`. -/
def I (x : State) : ℝ := x 1

/-- Immune effector cells `E`. -/
def E (x : State) : ℝ := x 2

/-- Oncolytic virus population `V`. -/
def V (x : State) : ℝ := x 3

/-- Parameter `γ = 1`. -/
def γ : ℝ := 1

/-- Parameter `δ_I = 3.22581`. -/
noncomputable def δ_I : ℝ := 322581 / 100000

/-- Parameter `c = 13579.6`. -/
noncomputable def c : ℝ := 135796 / 10

/-- Parameter `δ_E = 1.12903`. -/
noncomputable def δ_E : ℝ := 112903 / 100000

/-- Parameter `α = 30.1451`. -/
noncomputable def α : ℝ := 301451 / 10000

/-- Parameter `δ_V = 7.41935`. -/
noncomputable def δ_V : ℝ := 741935 / 100000

/-- The nondimensional Abernathy-Abernathy-Stevens (2020) vector field at infusion rate `N`. -/
noncomputable def rhs (N : ℝ) (x : State) : State
  | 0 => U x * (1 - I x - U x) - U x * V x - U x * E x
  | 1 => U x * V x - γ * I x * E x - δ_I * I x
  | 2 => c * I x - δ_E * E x
  | 3 => N + α * δ_I * I x - δ_V * V x

/-- Membership in the nonnegative orthant `ℝ⁴_{≥ 0}`. -/
def InNonnegOrthant (x : State) : Prop :=
  ∀ k : Fin 4, 0 ≤ x k

/-- Membership in the strictly positive orthant `ℝ⁴_{> 0}`. -/
def InPosOrthant (x : State) : Prop :=
  ∀ k : Fin 4, 0 < x k

/-- A strictly positive equilibrium `P*` of the ODE at infusion rate `N`. -/
def IsPosEquilibrium (N : ℝ) (P : State) : Prop :=
  InPosOrthant P ∧ rhs N P = 0

/-- A forward-global nonnegative solution of `x'(t) = rhs N (x(t))` for `t ≥ 0`. -/
def IsSolution (N : ℝ) (x : ℝ → State) : Prop :=
  (∀ t : ℝ, 0 ≤ t → InNonnegOrthant (x t)) ∧
  (∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x (rhs N (x t)) (Set.Ici 0) t)

end Bio.oncolytic_virotherapy_abernathy_conjecture

namespace AGlob
set_option maxHeartbeats 3200000
abbrev Pt := Fin 4 → ℝ

noncomputable def dd : ℝ := 322581 / 100000
noncomputable def ee : ℝ := 112903 / 100000
noncomputable def ff : ℝ := 741935 / 100000
noncomputable def kk : ℝ := ee / (135796 / 10)
noncomputable def gg : ℝ := 301451 / 10000 * dd / ff
noncomputable def mm : ℝ := kk * gg
noncomputable def cw (u : ℝ) := dd*mm + (dd*(1+kk)+1)*u
noncomputable def lw (u : ℝ) := gg*mm + gg*(1+kk)*u + u*u
noncomputable def pw (u : ℝ) := u*cw u / lw u
noncomputable def qw (u : ℝ) := u*(gg-dd*u) / lw u
noncomputable def nw (u : ℝ) := ff*mm*(gg-dd*u)*(1-u) / lw u
noncomputable def ell (u : ℝ) := pw u + qw u * (1+kk+mm)
noncomputable def kon (v : Pt) : ℝ := kk*v 1 + v 2 + mm*v 3

theorem dd_pos : 0 < dd := by norm_num [dd]
theorem ee_pos : 0 < ee := by norm_num [ee]
theorem ff_pos : 0 < ff := by norm_num [ff]
theorem gg_pos : 0 < gg := by norm_num [gg,dd,ff]
theorem kk_pos : 0 < kk := by norm_num [kk,ee]
theorem mm_pos : 0 < mm := by norm_num [mm,kk,ee,gg,dd,ff]

theorem dd_lt_gg : dd < gg := by norm_num [gg,dd,ff]
theorem one_lt_dd : 1 < dd := by norm_num [dd]
theorem cw_pos {b : ℝ} (hb : 0 ≤ b) : 0 < cw b :=
  add_pos_of_pos_of_nonneg (mul_pos dd_pos mm_pos)
    (mul_nonneg (add_pos (mul_pos dd_pos (add_pos zero_lt_one kk_pos)) zero_lt_one).le hb)
theorem lw_pos {b : ℝ} (hb : 0 ≤ b) : 0 < lw b :=
  add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg (mul_pos gg_pos mm_pos)
    (mul_nonneg (mul_pos gg_pos (add_pos zero_lt_one kk_pos)).le hb)) (mul_self_nonneg _)
theorem gd_pos {b : ℝ} (hb : b ≤ 1) : 0 < gg-dd*b :=
  sub_pos.mpr (lt_of_le_of_lt (mul_le_of_le_one_right dd_pos.le hb) dd_lt_gg)
theorem pw_pos {b : ℝ} (hb : 0 < b) : 0 < pw b :=
  div_pos (mul_pos hb (cw_pos hb.le)) (lw_pos hb.le)
theorem qw_pos {b : ℝ} (hb : 0 < b) (hb' : b ≤ 1) : 0 < qw b :=
  div_pos (mul_pos hb (gd_pos hb')) (lw_pos hb.le)
theorem pq_rel {b : ℝ} (hb : 0 ≤ b) : gg*pw b = b*(dd+qw b) := by
  have hw := (lw_pos hb).ne'
  unfold pw qw
  field_simp
  unfold lw cw
  ring
theorem ell_n {b : ℝ} (hb : 0 ≤ b) : ell b = 1 - nw b / ff := by
  have hw := (lw_pos hb).ne'
  have hf := ff_pos.ne'
  unfold ell pw qw nw
  field_simp
  unfold lw cw
  ring
theorem pqi_sum {b : ℝ} (hb : 0 < b) :
    pw b + (1+kk)*qw b + mm*(qw b/b) = 1 := by
  have hw := (lw_pos hb.le).ne'
  unfold pw qw
  field_simp
  unfold lw cw
  ring
theorem qw_lt_one {b : ℝ} (hb : 0 < b) (hb' : b ≤ 1) : qw b < 1 := by
  have hq := qw_pos hb hb'
  nlinarith only [pqi_sum hb,pw_pos hb,mul_pos mm_pos (div_pos hq hb),mul_pos kk_pos hq]
theorem ell_pos {b : ℝ} (hb : 0 < b) (hb' : b ≤ 1) : 0 < ell b :=
  add_pos (pw_pos hb) (mul_pos (qw_pos hb hb') (add_pos (add_pos zero_lt_one kk_pos) mm_pos))
theorem nw_pos {b : ℝ} (hb : 0 ≤ b) (h : b < 1) : 0 < nw b :=
  div_pos (mul_pos (mul_pos (mul_pos ff_pos mm_pos) (gd_pos h.le)) (sub_pos.mpr h)) (lw_pos hb)

theorem ell_le {b : ℝ} (hb : 0 ≤ b) (hu : b ≤ 1) : ell b ≤ 1 := by
  rw [ell_n hb]
  exact sub_le_self _ (div_nonneg (div_nonneg
    (mul_nonneg (mul_pos (mul_pos ff_pos mm_pos) (gd_pos hu)).le
    (sub_nonneg.mpr hu)) (lw_pos hb).le) ff_pos.le)

noncomputable def gain (b : ℝ) (x : Pt) := ell b-pw b*x 0-qw b*kon x
noncomputable def fy (b : ℝ) (x : Pt) :=
  (dd+qw b)*x 0*(1-b+b*x 3) - (dd+qw b*x 2)*x 1
noncomputable def flow (b : ℝ) (x : Pt) : Pt :=
  ![x 0*gain b x,fy b x,ee*(x 1-x 2),ff*(x 1-x 3)]
inductive Obs (b : ℝ) : (Pt → ℝ) → (Pt → ℝ) → Prop
  | coord (i : Fin 4) : Obs b (fun x => x i) (fun x => flow b x i)
  | scale {f g : Pt → ℝ} (h : Obs b f g) (c : ℝ) :
      Obs b (fun x => c*f x) (fun x => c*g x)
  | add {f g u v : Pt → ℝ} (h : Obs b f g) (j : Obs b u v) :
      Obs b (fun x => f x+u x) (fun x => g x+v x)
  | sub {f g u v : Pt → ℝ} (h : Obs b f g) (j : Obs b u v) :
      Obs b (fun x => f x-u x) (fun x => g x-v x)
  | mul {f g u v : Pt → ℝ} (h : Obs b f g) (j : Obs b u v) :
      Obs b (fun x => f x*u x) (fun x => g x*u x+f x*v x)
  | pow {f g : Pt → ℝ} (h : Obs b f g) (n : ℕ) :
      Obs b (fun x => f x^n) (fun x => (n:ℝ)*f x^(n-1)*g x)
noncomputable def mass4 (x : Pt) : ℝ := x 1 + (1/10)*x 2 + (1/10)*x 3
noncomputable def dmass (b : ℝ) (x : Pt) :=
  fy b x + (1/10)*(ee*(x 1-x 2)) + (1/10)*(ff*(x 1-x 3))
theorem mass_obs (b : ℝ) : Obs b mass4 (dmass b) :=
  ((Obs.coord 1).add ((Obs.coord 2).scale (1/10))).add ((Obs.coord 3).scale (1/10))

end AGlob

namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
set_option maxHeartbeats 3000000

noncomputable def scaleX (b : ℝ) : Pt :=
  ![pw b,kk*qw b,qw b,mm*qw b]
noncomputable def offsetX (b : ℝ) : Pt := ![0,0,0,nw b/ff]
noncomputable def physical (b : ℝ) (x : Pt) : Pt :=
  fun i => scaleX b i*x i+offsetX b i
noncomputable def normX (b : ℝ) (x : Pt) : Pt :=
  fun i => (x i-offsetX b i)/scaleX b i
noncomputable def unit4 : Pt := fun _ => 1
noncomputable def eq4 (b : ℝ) := physical b unit4

theorem scale_pos {b : ℝ} (hb : 0 < b) (hu : b ≤ 1) (i : Fin 4) : 0 < scaleX b i := by
  have q := qw_pos hb hu
  fin_cases i
  · exact pw_pos hb
  · exact mul_pos kk_pos q
  · exact q
  · exact mul_pos mm_pos q
theorem physical_norm {b : ℝ} (hb : 0 < b) (hu : b ≤ 1) (x : Pt) :
    physical b (normX b x) = x := by
  funext i
  unfold physical normX
  rw [mul_div_cancel₀ _ (scale_pos hb hu i).ne',sub_add_cancel]

theorem n_shift {b : ℝ} (hb : 0 < b) :
    nw b/ff = mm*(qw b/b-qw b) := by
  have hw := (lw_pos hb.le).ne'
  have hf := ff_pos.ne'
  unfold nw qw
  field_simp
theorem pmq {b : ℝ} (hb : 0 < b) :
    pw b*(mm*qw b) = kk*qw b*(dd+qw b)*b := by
  unfold mm
  linear_combination kk*qw b*(pq_rel hb.le)
theorem pshift {b : ℝ} (hb : 0 < b) :
    pw b*(nw b/ff) = kk*qw b*(dd+qw b)*(1-b) := by
  rw [n_shift hb]
  field_simp
  linear_combination (1-b)*pmq hb

theorem ak : α*δ_I = ff*gg := by norm_num [α,δ_I,gg,dd,ff]
theorem ck : c*kk = ee := by norm_num [c,kk,ee]
theorem scale_field {b : ℝ} (hb : 0 < b) (x : Pt) (i : Fin 4) :
    rhs (nw b) (physical b x) i = scaleX b i*flow b x i := by
  have hf : 0 < ff := ff_pos
  fin_cases i <;> simp [rhs,physical,U,I,E,V,scaleX,offsetX,γ,flow]
  · unfold gain kon
    rw [ell_n hb.le]
    ring
  · unfold fy
    change _ - dd * _ = _
    linear_combination (x 0*x 3)*pmq hb + x 0*pshift hb
  · change c*_ - ee*_ = _
    linear_combination (qw b*x 1)*ck
  · rw [ak]
    change _ - ff*_ = _
    unfold mm
    field_simp
    ring

theorem eq_pos {b : ℝ} (hb : 0 < b) (hu : b < 1) :
    IsPosEquilibrium (nw b) (eq4 b) := by
  constructor
  · intro i
    have e : 0 ≤ offsetX b i := by
      fin_cases i
      · exact le_rfl
      · exact le_rfl
      · exact le_rfl
      · exact (div_pos (nw_pos hb.le hu) ff_pos).le
    exact add_pos_of_pos_of_nonneg (mul_pos (scale_pos hb hu.le i) zero_lt_one) e
  · funext i
    rw [eq4,scale_field hb]
    have h : flow b unit4 i = 0 := by
      fin_cases i <;> simp [flow,gain,ell,kon,unit4,fy]; ring
    rw [h,mul_zero]
    rfl
end AGlob

namespace AGlob
noncomputable section
def shiftQ (b : ℝ) := (1-b)*(qw b/b)
def physW (b : ℝ) (x : Pt) := shiftQ b + qw b*x 3
def Uc (b : ℝ) (x : Pt) := pw b*x 0

end
end AGlob

namespace AGlob.Entry
open Bio.oncolytic_virotherapy_abernathy_conjecture Set Filter Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 3000000

def state (b : ℝ) (x : Pt) : Pt :=
  ![Uc b x, qw b*x 1, qw b*x 2, physW b x]

def rhs (b : ℝ) (x : Pt) : Pt :=
  ![x 0*(1-x 0-kon x),gg*x 3*x 0-(dd+x 2)*x 1,
    ee*(x 1-x 2),ff*(x 1-x 3+shiftQ b)]

theorem rhs_state {b : ℝ} (bp : 0 < b) (x : Pt) (i : Fin 4) :
    rhs b (state b x) i = (if i = 0 then pw b else qw b)*flow b x i := by
  have hv : b*(qw b/b) = qw b := mul_div_cancel₀ _ bp.ne'
  have he := pqi_sum bp
  have hg := pq_rel bp.le
  fin_cases i <;> simp [rhs,state,Uc,physW,flow,gain,ell,kon,fy,shiftQ]
  · linear_combination -(pw b*x 0)*he + (pw b*x 0*mm)*hv
  · rw [show gg*((1-b)*(qw b/b)+qw b*x 3)*(pw b*x 0) =
        gg*pw b*x 0*((1-b)*(qw b/b)+qw b*x 3) by ring,hg]
    linear_combination (dd+qw b)*x 0*(1-b)*hv
  · ring
  · ring


theorem rhs_continuous (b : ℝ) : Continuous (rhs b) := by
  apply continuous_pi
  intro i
  fin_cases i <;> simp [rhs,kon] <;> fun_prop
end
end AGlob.Entry

namespace AGlob.Entry
open Filter Set Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 2000000

theorem coord_le (x : Pt) (i : Fin 4) : |x i| ≤ ‖x‖ := by
  simpa only [Real.norm_eq_abs] using norm_le_pi_norm x i

private theorem mul_mag {x y a b : ℝ} (hx : |x| ≤ a) (hy : |y| ≤ b) :
    |x*y| ≤ a*b := by
  rw [abs_mul]
  exact mul_le_mul hx hy (abs_nonneg _) ((abs_nonneg _).trans hx)

private theorem kon_mag (x : Pt) : |kon x| ≤ 3*‖x‖ := by
  have hk : |kk| ≤ 1 := by norm_num [kk,ee]
  have hm : |mm| ≤ 1 := by norm_num [mm,kk,gg,ee,dd,ff]
  unfold kon
  apply (abs_add_le _ _).trans
  apply (add_le_add ((abs_add_le _ _).trans (add_le_add
    (mul_mag hk (coord_le x 1)) (coord_le x 2))) (mul_mag hm (coord_le x 3))).trans
  linarith

/-- Uniform in the additive shift. The maximum row sum for the nonlinear
    second component is bounded by 2*(14+1)*K + 4. -/
theorem rhs_lip (b : ℝ) {x y : Pt} {K : ℝ} (hk : 1 ≤ K)
    (hx : ‖x‖ ≤ K) (hy : ‖y‖ ≤ K) :
    ‖rhs b x - rhs b y‖ ≤ (30*K+4)*‖x-y‖ := by
  have kn : 0 ≤ K := by linarith
  have dn := norm_nonneg (x-y)
  have kd := mul_nonneg kn dn
  have d1 := mul_le_mul_of_nonneg_right hk dn
  have dx (i : Fin 4) : |x i - y i| ≤ ‖x-y‖ := coord_le (x-y) i
  have ax (i : Fin 4) := (coord_le x i).trans hx
  have ay (i : Fin 4) := (coord_le y i).trans hy
  have cross (i j : Fin 4) : |x i*x j-y i*y j| ≤ 2*K*‖x-y‖ := by
    rw [show x i*x j-y i*y j = x i*(x j-y j)+(x i-y i)*y j by ring]
    apply ((abs_add_le _ _).trans (add_le_add (mul_mag (ax i) (dx j))
      (mul_mag (dx i) (ay j)))).trans
    linarith
  apply (pi_norm_le_iff_of_nonneg (by positivity)).mpr
  intro i
  fin_cases i <;> simp only [Pi.sub_apply,Real.norm_eq_abs] <;> simp [rhs]
  · have kl : |kon (x-y)| ≤ 3*‖x-y‖ := kon_mag _
    have ky := (kon_mag y).trans (mul_le_mul_of_nonneg_left hy (by norm_num : (0:ℝ) ≤ 3))
    rw [show x 0 * (1 - x 0 - kon x) - y 0 * (1 - y 0 - kon y) =
      (x 0-y 0) - (x 0*x 0-y 0*y 0) -
        (x 0*kon (x-y)+(x 0-y 0)*kon y) by simp [kon]; ring]
    apply ((abs_sub _ _).trans (add_le_add
      ((abs_sub _ _).trans (add_le_add (dx 0) (cross 0 0)))
      ((abs_add_le _ _).trans (add_le_add (mul_mag (ax 0) kl) (mul_mag (dx 0) ky))))).trans
    linarith
  · have g : |gg| ≤ 14 := by norm_num [gg,dd,ff]
    have d : |dd| ≤ 4 := by norm_num [dd]
    rw [show gg*x 3*x 0-(dd+x 2)*x 1-(gg*y 3*y 0-(dd+y 2)*y 1) =
      gg*(x 3*x 0-y 3*y 0)-(dd*(x 1-y 1)+(x 2*x 1-y 2*y 1)) by ring]
    apply ((abs_sub _ _).trans (add_le_add (mul_mag g (cross 3 0))
      ((abs_add_le _ _).trans (add_le_add (mul_mag d (dx 1)) (cross 2 1))))).trans
    linarith
  · rw [show ee*(x 1-x 2)-ee*(y 1-y 2) = ee*((x 1-y 1)-(x 2-y 2)) by ring]
    apply (mul_mag (show |ee| ≤ 2 by norm_num [ee])
      ((abs_sub _ _).trans (add_le_add (dx 1) (dx 2)))).trans
    linarith
  · rw [show ff*(x 1-x 3+shiftQ b)-ff*(y 1-y 3+shiftQ b) =
      ff*((x 1-y 1)-(x 3-y 3)) by ring]
    apply (mul_mag (show |ff| ≤ 8 by norm_num [ff])
      ((abs_sub _ _).trans (add_le_add (dx 1) (dx 3)))).trans
    linarith

def loss (x : Pt) : Pt := ![x 0 + kon x-1,dd+x 2,ee,ff]

end
end AGlob.Entry

namespace AGlob.Entry
open Filter Set Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 2400000

/-- Motion in the coordinates (U,Y,Z,W) on a closed interval. -/
def Walk (b : ℝ) (x : ℝ → Pt) (T : ℝ) :=
  ∀ t ∈ Icc 0 T, HasDerivWithinAt x (rhs b (x t)) (Icc 0 T) t

def Ahead (b : ℝ) (x : ℝ → Pt) :=
  ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x (rhs b (x t)) (Ici 0) t

variable {b T H : ℝ} {x y : ℝ → Pt}

theorem Ahead.walk (a : Ahead b x) (t : ℝ) : Walk b x t :=
  fun s hs => (a s hs.1).mono Icc_subset_Ici_self

theorem Ahead.shift (a : Ahead b x) {u : ℝ} (hu : 0 ≤ u) :
    Ahead b (fun t => x (u+t)) := by
  intro t ht
  have move : MapsTo (fun s => u+s) (Ici 0) (Ici 0) := fun _ h => add_nonneg hu h
  have d := (a _ (add_nonneg hu ht)).scomp t
    (((hasDerivAt_id' t).const_add u).hasDerivWithinAt) move
  rw [one_smul] at d
  exact d

theorem Walk.cont (a : Walk b x T) : ContinuousOn x (Icc 0 T) :=
  fun t ht => (a t ht).continuousWithinAt

theorem Walk.right (a : Walk b x T) {t : ℝ} (ht : t ∈ Ico 0 T) :
    HasDerivWithinAt x (rhs b (x t)) (Ici t) t := by
  apply (a t ⟨ht.1,ht.2.le⟩).mono_of_mem_nhdsWithin
  exact mem_nhdsWithin_iff_exists_mem_nhds_inter.mpr
    ⟨Iio T,Iio_mem_nhds ht.2,fun _ h => ⟨ht.1.trans h.2,le_of_lt h.1⟩⟩

/-- Gronwall comparison until the prescribed time, given bounds on
    [0,T). No a priori estimate at the right endpoint is used. -/
theorem Walk.estimate (a : Walk b x H) (d : Walk b y H)
    {K : ℝ} (hk : 1 ≤ K) (hp : 0 ≤ T) (th : T ≤ H)
    (bound : ∀ t ∈ Ico 0 T, ‖x t‖ ≤ K ∧ ‖y t‖ ≤ K) :
    dist (x T) (y T) ≤ dist (x 0) (y 0) * Real.exp ((30*K+4)*T) := by
  have sub : Icc (0:ℝ) T ⊆ Icc 0 H := Icc_subset_Icc_right th
  have sub' : Ico (0:ℝ) T ⊆ Ico 0 H :=
    fun _ ht => ⟨ht.1,lt_of_lt_of_le ht.2 th⟩
  have e := norm_le_gronwallBound_of_norm_deriv_right_le
    (f:=fun t => x t-y t) (f':=fun t => rhs b (x t)-rhs b (y t))
    (K:=30*K+4) (ε:=0) (δ:=‖x 0-y 0‖)
    ((a.cont.mono sub).sub (d.cont.mono sub))
    (fun t ht => (a.right (sub' ht)).sub (d.right (sub' ht))) le_rfl
    (fun t ht => by rw [add_zero]; exact rhs_lip b hk (bound t ht).1 (bound t ht).2)
    T (right_mem_Icc.mpr hp)
  simpa only [dist_eq_norm,gronwallBound_ε0,sub_zero] using e

theorem Walk.unique (a : Walk b x T) (d : Walk b y T)
    (init : x 0 = y 0) : EqOn x y (Icc 0 T) := by
  obtain ⟨A,hA⟩ := isCompact_Icc.bddAbove_image a.cont.norm
  obtain ⟨B,hB⟩ := isCompact_Icc.bddAbove_image d.cont.norm
  intro v hv
  have est := a.estimate d (le_max_left 1 (max A B)) hv.1 hv.2 (by
    intro t ht
    have mem : t ∈ Icc 0 T := ⟨ht.1,ht.2.le.trans hv.2⟩
    exact ⟨(hA ⟨t,mem,rfl⟩).trans ((le_max_left _ _).trans (le_max_right _ _)),
      (hB ⟨t,mem,rfl⟩).trans ((le_max_right _ _).trans (le_max_right _ _))⟩)
  simpa [init] using est

end
end AGlob.Entry

namespace AGlob.Entry
open Filter Set Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 2400000

open Bio.oncolytic_virotherapy_abernathy_conjecture

/-- Linear change of units from (U,Y,Z,W) to the original coordinates. -/
def factor : Pt := ![1,kk,1,mm]
def restore (x : Pt) : State := fun i => factor i*x i
def encode (x : State) : Pt := fun i => x i/factor i

theorem factor_pos (i : Fin 4) : 0 < factor i := by
  fin_cases i
  · exact zero_lt_one
  · exact kk_pos
  · exact zero_lt_one
  · exact mm_pos

theorem factor_le (i : Fin 4) : factor i ≤ 1 := by
  fin_cases i <;> norm_num [factor,kk,mm,ee,gg,dd,ff]

theorem restore_encode (x : Pt) : restore (encode x) = x :=
  funext (fun i => mul_div_cancel₀ _ (factor_pos i).ne')

theorem encode_restore (x : Pt) : encode (restore x) = x :=
  funext (fun i => mul_div_cancel_left₀ _ (factor_pos i).ne')

theorem encode_cont : Continuous encode := by
  apply continuous_pi
  intro i
  exact (continuous_apply i).div_const _

theorem restore_dist (x y : Pt) : dist (restore x) (restore y) ≤ dist x y := by
  rw [dist_eq_norm,dist_eq_norm]
  apply (pi_norm_le_iff_of_nonneg (norm_nonneg _)).mpr
  intro i
  change ‖factor i*x i-factor i*y i‖ ≤ _
  rw [← mul_sub,Real.norm_eq_abs,abs_mul,abs_of_pos (factor_pos _)]
  exact (mul_le_of_le_one_left (abs_nonneg _) (factor_le i)).trans (coord_le (x-y) i)

variable {b : ℝ}

theorem restore_state (bp : 0 < b) (x : Pt) : restore (state b x) = physical b x := by
  have shift : nw b/ff = mm*shiftQ b := by
    rw [n_shift bp,shiftQ]
    field_simp
  funext i
  fin_cases i <;> simp [restore,state,physical,factor,scaleX,offsetX,Uc,physW,shift] <;> ring

theorem encode_eq (bp : 0 < b) (hu : b < 1) (x : State) :
    encode x = state b (normX b x) := by
  have e := restore_state bp (normX b x)
  rw [physical_norm bp hu.le] at e
  exact (congrArg encode e.symm).trans (encode_restore _)

theorem restore_field (bp : 0 < b) (hu : b < 1) (x : Pt) :
    Bio.oncolytic_virotherapy_abernathy_conjecture.rhs (nw b) (restore x) =
      restore (rhs b x) := by
  have e : state b (normX b (restore x)) = x :=
    (encode_eq bp hu _).symm.trans (encode_restore _)
  generalize normX b (restore x) = u at e
  rw [← e,restore_state bp]
  funext i
  rw [scale_field bp]
  change _ = factor i * rhs b (state b u) i
  rw [rhs_state bp]
  fin_cases i <;> simp [scaleX,factor] <;> ring

theorem encode_forward (bp : 0 < b) (hu : b < 1) {x : ℝ → State}
    (a : IsSolution (nw b) x) : Ahead b (fun t => encode (x t)) := by
  intro t ht
  apply hasDerivWithinAt_pi.mpr
  intro i
  apply ((hasDerivWithinAt_pi.mp (a.2 t ht) i).div_const (factor i)).congr_deriv
  have e := restore_field bp hu (encode (x t))
  rw [restore_encode] at e
  rw [e]
  exact mul_div_cancel_left₀ _ (factor_pos i).ne'


end
end AGlob.Entry

/- Jacobian and threshold definitions from @brightburrow, PR #10. -/
namespace Bio.oncolytic_virotherapy_abernathy_conjecture
/-- The exact Jacobian matrix `D(rhs N)(P)` (independent of `N`). -/
noncomputable def jacobian (P : State) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![1 - I P - 2 * U P - V P - E P, -U P,               -U P,       -U P;
     V P,                           -γ * E P - δ_I,     -γ * I P,    U P;
     0,                              c,                 -δ_E,        0;
     0,                              α * δ_I,            0,         -δ_V]

/-- Routh-Hurwitz Hopf expression `a_3 * a_2 * a_1 - (a_1^2 + a_3^2 * a_0)` for the monic
characteristic polynomial `det(λ I - J(P)) = λ^4 + a_3 λ^3 + a_2 λ^2 + a_1 λ + a_0`. -/
noncomputable def routhHurwitz (P : State) : ℝ :=
  let p := (jacobian P).charpoly
  let a₀ := p.coeff 0
  let a₁ := p.coeff 1
  let a₂ := p.coeff 2
  let a₃ := p.coeff 3
  a₃ * a₂ * a₁ - (a₁ ^ 2 + a₃ ^ 2 * a₀)

/-- `N₀ ∈ (0, δ_V)` is the smallest positive root of `a_3 a_2 a_1 = a_1^2 + a_3^2 a_0`
evaluated at the positive equilibrium `P*(N₀)`. -/
def IsHopfThreshold (N₀ : ℝ) : Prop :=
  0 < N₀ ∧ N₀ < δ_V ∧
  (∃ P : State, IsPosEquilibrium N₀ P ∧ routhHurwitz P = 0) ∧
  (∀ N' : ℝ, 0 < N' → N' < N₀ → ∀ P : State, IsPosEquilibrium N' P → routhHurwitz P ≠ 0)
end Bio.oncolytic_virotherapy_abernathy_conjecture
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
set_option maxHeartbeats 6000000
/- The sparse characteristic-polynomial reduction is due to @Sy-Zhang, PR #219. -/
theorem det4 {R : Type*} [CommRing R]
    (a00 a01 a02 a03 a10 a11 a12 a13 a20 a21 a22 a23 a30 a31 a32 a33 : R) :
    Matrix.det !![a00, a01, a02, a03; a10, a11, a12, a13; a20, a21, a22, a23; a30, a31, a32, a33]
      = a00 * (a11 * (a22 * a33 - a23 * a32) - a12 * (a21 * a33 - a23 * a31)
            + a13 * (a21 * a32 - a22 * a31))
        - a01 * (a10 * (a22 * a33 - a23 * a32) - a12 * (a20 * a33 - a23 * a30)
            + a13 * (a20 * a32 - a22 * a30))
        + a02 * (a10 * (a21 * a33 - a23 * a31) - a11 * (a20 * a33 - a23 * a30)
            + a13 * (a20 * a31 - a21 * a30))
        - a03 * (a10 * (a21 * a32 - a22 * a31) - a11 * (a20 * a32 - a22 * a30)
            + a12 * (a20 * a31 - a21 * a30)) := by
  rw [Matrix.det_succ_row_zero]
  simp [Fin.sum_univ_succ, Matrix.det_fin_three, Fin.succAbove, Matrix.submatrix]
  ring

open Polynomial in
theorem charmatrix_sparse (m00 m01 m02 m03 m10 m11 m12 m13 m21 m22 m31 m33 : ℝ) :
    (!![m00, m01, m02, m03; m10, m11, m12, m13; 0, m21, m22, 0; 0, m31, 0, m33] :
        Matrix (Fin 4) (Fin 4) ℝ).charmatrix
      = !![X - C m00, -C m01, -C m02, -C m03; -C m10, X - C m11, -C m12, -C m13;
           0, -C m21, X - C m22, 0; 0, -C m31, 0, X - C m33] := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp

open Polynomial in
/-- The characteristic polynomial of a matrix with the sparsity pattern of the Jacobian. -/
theorem charpoly_sparse (m00 m01 m02 m03 m10 m11 m12 m13 m21 m22 m31 m33 : ℝ) :
    (!![m00, m01, m02, m03; m10, m11, m12, m13; 0, m21, m22, 0; 0, m31, 0, m33] :
        Matrix (Fin 4) (Fin 4) ℝ).charpoly
      = X ^ 4 + C (-m00 - m11 - m22 - m33) * X ^ 3
        + C (m00*m11 + m00*m22 + m00*m33 - m01*m10 + m11*m22 + m11*m33 - m12*m21 - m13*m31 + m22*m33) * X ^ 2
        + C (-m00*m11*m22 - m00*m11*m33 + m00*m12*m21 + m00*m13*m31 - m00*m22*m33 + m01*m10*m22
      + m01*m10*m33 - m02*m10*m21 - m03*m10*m31 - m11*m22*m33 + m12*m21*m33 + m13*m22*m31) * X
        + C (m00*m11*m22*m33 - m00*m12*m21*m33 - m00*m13*m22*m31 - m01*m10*m22*m33
      + m02*m10*m21*m33 + m03*m10*m22*m31) := by
  rw [Matrix.charpoly, charmatrix_sparse, det4]
  simp only [map_add, map_sub, map_mul, map_neg]
  ring

open Polynomial in
theorem quartic_coeff_zero (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 0 = a0 := by
  simp [Polynomial.coeff_X, Polynomial.coeff_C, Polynomial.coeff_X_pow]

open Polynomial in
theorem quartic_coeff_one (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 1 = a1 := by
  simp [Polynomial.coeff_C, Polynomial.coeff_X_pow, Polynomial.coeff_C_mul]

open Polynomial in
theorem quartic_coeff_two (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 2 = a2 := by
  simp [Polynomial.coeff_X_pow, Polynomial.coeff_C_mul]

open Polynomial in
theorem quartic_coeff_three (a3 a2 a1 a0 : ℝ) :
    (X ^ 4 + C a3 * X ^ 3 + C a2 * X ^ 2 + C a1 * X + C a0 : ℝ[X]).coeff 3 = a3 := by
  simp [Polynomial.coeff_X_pow, Polynomial.coeff_C_mul]

/-- The Routh–Hurwitz expression `a₃ a₂ a₁ - (a₁² + a₃² a₀)` in terms of the matrix entries. -/
noncomputable def RH4 (m00 m01 m02 m03 m10 m11 m12 m13 m21 m22 m31 m33 : ℝ) : ℝ :=
  (-m00 - m11 - m22 - m33) * (m00*m11 + m00*m22 + m00*m33 - m01*m10 + m11*m22 + m11*m33 - m12*m21 - m13*m31 + m22*m33)
      * (-m00*m11*m22 - m00*m11*m33 + m00*m12*m21 + m00*m13*m31 - m00*m22*m33 + m01*m10*m22
      + m01*m10*m33 - m02*m10*m21 - m03*m10*m31 - m11*m22*m33 + m12*m21*m33 + m13*m22*m31)
    - ((-m00*m11*m22 - m00*m11*m33 + m00*m12*m21 + m00*m13*m31 - m00*m22*m33 + m01*m10*m22
      + m01*m10*m33 - m02*m10*m21 - m03*m10*m31 - m11*m22*m33 + m12*m21*m33 + m13*m22*m31) ^ 2
      + (-m00 - m11 - m22 - m33) ^ 2 * (m00*m11*m22*m33 - m00*m12*m21*m33 - m00*m13*m22*m31 - m01*m10*m22*m33
      + m02*m10*m21*m33 + m03*m10*m22*m31))

/-- `routhHurwitz` as an explicit polynomial in the coordinates of `P`. -/
theorem routhHurwitz_eq (P : State) :
    routhHurwitz P = RH4 (1 - I P - 2 * U P - V P - E P) (-U P) (-U P) (-U P) (V P)
      (-γ * E P - δ_I) (-γ * I P) (U P) c (-δ_E) (α * δ_I) (-δ_V) := by
  unfold routhHurwitz jacobian
  rw [charpoly_sparse]
  simp only [quartic_coeff_zero, quartic_coeff_one, quartic_coeff_two, quartic_coeff_three]
  rfl


end AGlob
/- Routh–Hurwitz polynomial and normalization from the part (a) formalization by rdrd111. -/
namespace AGlob
set_option maxHeartbeats 6000000

noncomputable def e3 (q : ℝ) := dd+q+ee+ff
noncomputable def e2 (p q : ℝ) := (dd+q)*(ee+ff)+ee*ff+q*ee-gg*p*ff
noncomputable def e1 (p q : ℝ) := ee*ff*(dd+q+q-gg*p)
noncomputable def ca (p q : ℝ) := p+e3 q
noncomputable def cb (p q : ℝ) := e2 p q+p*e3 q+q*(dd+q)*kk
noncomputable def cc (p q : ℝ) :=
  e1 p q+p*e2 p q+q*(dd+q)*(kk*(ee+ff)+ee+mm*ff)
noncomputable def cd (p q : ℝ) := p*e1 p q+q*(dd+q)*ee*ff*(kk+1+mm)
noncomputable def rh (p q : ℝ) :=
  ca p q * cb p q * cc p q - (cc p q ^ 2 + ca p q ^ 2 * cd p q)
end AGlob
namespace AGlob
set_option maxHeartbeats 6000000

noncomputable def ba (u v l : ℝ) := u+dd*l+v+ee*l+ff*l
noncomputable def bb (u v l : ℝ) :=
  (dd*l+v)*(ee*l+ff*l)+(ee*l)*(ff*l)+v*(ee*l)-gg*u*(ff*l)+
  u*(dd*l+v+ee*l+ff*l)+v*(dd*l+v)*kk
noncomputable def bc (u v l : ℝ) :=
  (ee*l)*(ff*l)*(dd*l+v+v-gg*u)+
  u*((dd*l+v)*(ee*l+ff*l)+(ee*l)*(ff*l)+v*(ee*l)-gg*u*(ff*l))+
  v*(dd*l+v)*(kk*(ee*l+ff*l)+ee*l+mm*(ff*l))
noncomputable def bd (u v l : ℝ) :=
  u*(ee*l)*(ff*l)*(dd*l+v+v-gg*u)+v*(dd*l+v)*(ee*l)*(ff*l)*(kk+1+mm)
noncomputable def bRH (u v l : ℝ) :=
  ba u v l * bb u v l * bc u v l - (bc u v l ^ 2 + ba u v l ^ 2 * bd u v l)

theorem bRH_scale {u v l p q : ℝ} (hu : l*p = u) (hv : l*q = v) :
    bRH u v l = l^6 * rh p q := by
  subst u v
  have ha : ba (l*p) (l*q) l = l*ca p q := by unfold ba ca e3; ring
  have hb : bb (l*p) (l*q) l = l^2*cb p q := by unfold bb cb e2 e3; ring
  have hc : bc (l*p) (l*q) l = l^3*cc p q := by unfold bc cc e1 e2; ring
  have hd : bd (l*p) (l*q) l = l^4*cd p q := by unfold bd cd e1; ring
  unfold bRH rh
  rw [ha,hb,hc,hd]
  ring

noncomputable def yp (y : ℝ) := dd*mm*(1+y)+dd*(1+kk)+1
noncomputable def yq (y : ℝ) := gg*(1+y)-dd
noncomputable def yl (y : ℝ) := gg*mm*(1+y)^2+gg*(1+kk)*(1+y)+1
noncomputable def yb (b : ℝ) := b⁻¹-1
noncomputable def yRH (y : ℝ) := bRH (yp y) (yq y) (yl y)
theorem yRH_id {b : ℝ} (hb : 0 < b) :
    yRH (yb b) = (lw b/b^2)^6 * rh (pw b) (qw b) := by
  have hl : yl (yb b) = lw b/b^2 := by
    unfold yl yb lw
    field_simp
    ring
  have hw := (lw_pos hb.le).ne'
  unfold yRH
  rw [hl]
  apply bRH_scale
  · unfold pw yp yb cw
    field_simp
    ring
  · unfold qw yq yb
    field_simp
    ring
end AGlob
namespace AGlob
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
noncomputable def yaPoly (y : ℝ) :=
  (1348401259440613159687578893347910077/7475129063557810000000000000000000) +
  (627083785599121142660192206347910077/3737564531778905000000000000000000)*y +
  (1257035512797054170744186847910077/7475129063557810000000000000000000)*y^2
theorem ba_id (y : ℝ) : ba (yp y) (yq y) (yl y) = yaPoly y := by
  unfold ba yaPoly yp yq yl mm kk gg dd ee ff
  ring
noncomputable def ybPoly (y : ℝ) :=
  (48293284863909932733216614334937698813201394630477293883882981651067843/13969388629211665363643802999025000000000000000000000000000000000000) +
  (653144273169796791184088880707484455722704458513349356654362106005727403/55877554516846661454575211996100000000000000000000000000000000000000)*y +
  (440145622773606605750359774149699410217533257340485376617413661646053977/55877554516846661454575211996100000000000000000000000000000000000000)*y^2 +
  (854795326854174691842904190110919955141530389104593735053799192011233/55877554516846661454575211996100000000000000000000000000000000000000)*y^3 +
  (409786361845098080512233296387536826234981520973236470316947413287/55877554516846661454575211996100000000000000000000000000000000000000)*y^4
theorem bb_id (y : ℝ) : bb (yp y) (yq y) (yl y) = ybPoly y := by
  unfold bb ybPoly yp yq yl mm kk gg dd ee ff
  ring
noncomputable def ycPoly (y : ℝ) :=
  (2070531217505202729268716747337497779692532620399355785171710814596853749708176335984725554876851/56297644910863682241525100950542830794860000000000000000000000000000000000000000000000000000) +
  (124038717488346766071322238384191808716572206779369102806080486101821793578609297955314566349700908741/562976449108636822415251009505428307948600000000000000000000000000000000000000000000000000000000)*y +
  (32823639639596471498030563016196973048104144528578650122228035901573394538989595459023113489486888741/112595289821727364483050201901085661589720000000000000000000000000000000000000000000000000000000)*y^2 +
  (365871733158478637072609183454459766305347677232450087320852021537060274904868489084248758665287573/3311626171227275425972064761796637105580000000000000000000000000000000000000000000000000000000)*y^3 +
  (17066322031041524984992880202948063079652215391838219136147569288928022310377025275066750017143741/56297644910863682241525100950542830794860000000000000000000000000000000000000000000000000000000)*y^4 +
  (30599994569073877690519041942924405182256892432113975989378038218491679990485851487882978100741/112595289821727364483050201901085661589720000000000000000000000000000000000000000000000000000000)*y^5 +
  (44319391426998061407874234270829037945584497363710616042128659643203382621180804241315908741/562976449108636822415251009505428307948600000000000000000000000000000000000000000000000000000000)*y^6
theorem bc_id (y : ℝ) : bc (yp y) (yq y) (yl y) = ycPoly y := by
  unfold bc ycPoly yp yq yl mm kk gg dd ee ff
  ring
noncomputable def ydPoly (y : ℝ) :=
  (16596441105152168295894371865361709429871498855904819802743928171329114234123412247890828937827900300609432646647014259090794881759/16833286467322181794502005526022270266486866938474434264000000000000000000000000000000000000000000000000000000000000000000000) +
  (374596359050655973919243549794994910052338708591238006207468406070839697167656306035322776828671148713473190160181438905761131766787/84166432336610908972510027630111351332434334692372171320000000000000000000000000000000000000000000000000000000000000000000000)*y +
  (584149804211526958788675087016804525654411130537087892588970751934902794657972495387053184846125451993898938355284680017550361566027/84166432336610908972510027630111351332434334692372171320000000000000000000000000000000000000000000000000000000000000000000000)*y^2 +
  (76380987091756709167380521231590850658270985808593714193566860853777872394385372128093786018317500639448058317205615226730287127231/16833286467322181794502005526022270266486866938474434264000000000000000000000000000000000000000000000000000000000000000000000)*y^3 +
  (17892235611768449319032216279180560286089793857995165197853410449698487395407405523339806823334648041524371862213399551687131582453/16833286467322181794502005526022270266486866938474434264000000000000000000000000000000000000000000000000000000000000000000000)*y^4 +
  (10672159731197170893501056643790260307768362657995719030237248543196451645935689101224154893679938038826542866520010680738466521/3366657293464436358900401105204454053297373387694886852800000000000000000000000000000000000000000000000000000000000000000000)*y^5 +
  (264808122304140246071051881792238447226131705897439202620033592791734574570980988243694747309284526222106257046071972854042897/84166432336610908972510027630111351332434334692372171320000000000000000000000000000000000000000000000000000000000000000000000)*y^6 +
  (86967606969291434202948739953803536693575887422114988939509667192726893029664298702359852627410037687971279836981818864017/84166432336610908972510027630111351332434334692372171320000000000000000000000000000000000000000000000000000000000000000000000)*y^7
theorem bd_id (y : ℝ) : bd (yp y) (yq y) (yl y) = ydPoly y := by
  unfold bd ydPoly yp yq yl mm kk gg dd ee ff
  ring
noncomputable def yPoly (y : ℝ) :=
  (-246871474248618154144057956147482949083533738078738886782818470581290695364960397713301572845617491348275778364172817608261757677842153489442823158316611651810496744942746139916731432444524057127799720731/23515072056887309014101318827150489256552659598423111431649780473647515876945341859260000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) +
  (915476822039433807094166551618252606419997524202902408447112830536931141262980312766211333998378882028640085563385894602818258311722126734312499815760016182447238270361385960987769730213043524345857497396051/58787680142218272535253297067876223141381648996057778579124451184118789692363354648150000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y +
  (8980463507431337185792506008675296750344923607645097095417696029471435268436802448044792937911373055858222224598781036571228595683857719407093814218170644870144283828230569833498151313658195226200267824081083/29393840071109136267626648533938111570690824498028889289562225592059394846181677324075000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^2 +
  (9603177190990485316918737188204748615377230298869768077534688164839679146845319732204895257609717196109292756731973075484552900350584832466488324459260904808042870659795555288168456196818671995193672126220271/11757536028443654507050659413575244628276329799211555715824890236823757938472670929630000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^3 +
  (1376671717826242144627564528743053515085105647998319934940946372816296444001177623065569007101712978899103921973560113024614852242436590398108921999964707875640424731045060191906146288595841141495476840314391/1469692003555456813381332426696905578534541224901444464478111279602969742309083866203750000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^4 +
  (2966702314971099220062898208149610886647875922420481634375467061076266658339305888427185657097636729561624863847799606624862109174988588907329825766195306151684629293144430151822823146850359508786071277233943/5878768014221827253525329706787622314138164899605777857912445118411878969236335464815000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^5 +
  (1556078915861936922030479071730029258070092498313616427382430222673206589442812883669291288680181439993701204682848224130073437190120439083901552542886817081408195204942071699533539777506178363831063459575653/14696920035554568133813324266969055785345412249014444644781112796029697423090838662037500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^6 +
  (18144274420035822675697144965067936321935776547739270296517960041865224443719135131163945791971151803283316352550767595123136405939329860149443212892816846501779646651960694924512814656055754415305044331511/29393840071109136267626648533938111570690824498028889289562225592059394846181677324075000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^7 +
  (261343891154223172746805854917497045214155982224973608334159466064248516002120860687198191286804955790367117530645149116664186547071329506225549420073108542382031097011294420403268925686175779761677607/172904941594759625103686167846694773945240144106052289938601327012114087330480454847500000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^8 +
  (23196211380895826745297854234315626933365127369972456414543722853911760831397000917446894470932083328433787280750930906393778786258524573711057266097693137792471684372374373238930923892269655665574203/11757536028443654507050659413575244628276329799211555715824890236823757938472670929630000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^9 +
  (8494461469005626987347376549431096285134963439880764667085032189446317177338399979937449298977729108150023860828696820373253570170343470771483058698374314635023046546138188252654225598331637014503/5878768014221827253525329706787622314138164899605777857912445118411878969236335464815000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^10 +
  (33069714079826935443630082988650161921752908334583628097549263624046391376688959567564294281505062020821293585886587029909302594449650051850595997659385870174261663019622204346436954032427375111/58787680142218272535253297067876223141381648996057778579124451184118789692363354648150000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^11 +
  (667884782942646505720253170697252727847698006193039597823302208923602281408643638320129646012781355952436143250849371071806069658830192763884317906214724792036673741869545126854381575875207/7348460017777284066906662133484527892672706124507222322390556398014848711545419331018750000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)*y^12
theorem y_id (y : ℝ) : yRH y = yPoly y := by
  unfold yRH bRH
  rw [ba_id,bb_id,bc_id,bd_id]
  unfold yPoly yaPoly ybPoly ycPoly ydPoly
  ring
theorem y_lt {x y : ℝ} (hx : 0 ≤ x) (h : x < y) : yRH x < yRH y := by
  rw [y_id,y_id]
  unfold yPoly
  linarith only [h,pow_le_pow_left₀ hx h.le 2,
    pow_le_pow_left₀ hx h.le 3,
    pow_le_pow_left₀ hx h.le 4,
    pow_le_pow_left₀ hx h.le 5,
    pow_le_pow_left₀ hx h.le 6,
    pow_le_pow_left₀ hx h.le 7,
    pow_le_pow_left₀ hx h.le 8,
    pow_le_pow_left₀ hx h.le 9,
    pow_le_pow_left₀ hx h.le 10,
    pow_le_pow_left₀ hx h.le 11,
    pow_le_pow_left₀ hx h.le 12]

noncomputable def blo : ℝ := 878642310083113715888022/1000000000000000000000000
noncomputable def bhi : ℝ := 878642310083113715888023/1000000000000000000000000
theorem ylo_sign : 0 < yRH (yb blo) := by
  rw [y_id]
  norm_num [yb,blo,yPoly]
theorem yhi_sign : yRH (yb bhi) < 0 := by
  rw [y_id]
  norm_num [yb,bhi,yPoly]
end AGlob
/- Equilibrium and threshold calculations adapted from the part (a) formalization by rdrd111. -/
namespace AGlob
set_option maxHeartbeats 1500000

theorem lw_mono {a b : ℝ} (ha : 0 ≤ a) (h : a ≤ b) : lw a ≤ lw b :=
  add_le_add (add_le_add le_rfl (mul_le_mul_of_nonneg_left h
    (mul_pos gg_pos (add_pos zero_lt_one kk_pos)).le)) (mul_le_mul h h ha (ha.trans h))
theorem nw_anti {a b : ℝ} (ha : 0 ≤ a) (hab : a < b) (hb : b ≤ 1) :
    nw b < nw a := by
  have hp := mul_pos ff_pos mm_pos
  have ha1 := hab.trans_le hb
  have h1 := mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (sub_le_sub_left (mul_le_mul_of_nonneg_left hab.le dd_pos.le) gg)
      hp.le) (sub_nonneg.mpr hb)
  have he := mul_pos hp (gd_pos ha1.le)
  have h2 := mul_lt_mul_of_pos_left (sub_lt_sub_left hab 1) he
  exact lt_of_lt_of_le (div_lt_div_of_pos_right (lt_of_le_of_lt h1 h2) (lw_pos (ha.trans hab.le)))
    (div_le_div_of_nonneg_left (mul_pos he (sub_pos.mpr ha1)).le (lw_pos ha) (lw_mono ha hab.le))
theorem nw_zero : nw 0 = ff := by
  have hm := mm_pos.ne'
  have hg := gg_pos.ne'
  simp [nw,lw]
  field_simp
theorem nw_one : nw 1 = 0 := by simp [nw]
theorem nw_lt {b : ℝ} (hb : 0 < b) (h : b ≤ 1) : nw b < ff :=
  (nw_anti le_rfl hb h).trans_eq nw_zero
theorem yb_nn {b : ℝ} (hb : 0 < b) (hb' : b ≤ 1) : 0 ≤ yb b := by
  unfold yb
  apply sub_nonneg.mpr
  simpa using (inv_le_inv₀ zero_lt_one hb).mpr hb'
theorem yb_anti {a b : ℝ} (ha : 0 < a) (hab : a < b) : yb b < yb a :=
  sub_lt_sub_right ((inv_lt_inv₀ (ha.trans hab) ha).mpr hab) _
theorem y_zero {b : ℝ} (hb : 0 < b) :
    yRH (yb b) = 0 ↔ rh (pw b) (qw b) = 0 := by
  rw [yRH_id hb, mul_eq_zero]
  have h : (lw b/b^2)^6 ≠ 0 := pow_ne_zero 6 (div_ne_zero (lw_pos hb.le).ne' (pow_ne_zero 2 hb.ne'))
  exact or_iff_right h
theorem rh_order {a b : ℝ} (ha : 0 < a) (hab : a < b) (hb : b ≤ 1)
    (he : rh (pw a) (qw a) = 0) : rh (pw b) (qw b) ≠ 0 := by
  have h := y_lt (yb_nn (ha.trans hab) hb) (yb_anti ha hab)
  rw [(y_zero ha).mpr he] at h
  exact fun e => h.ne ((y_zero (ha.trans hab)).mpr e)
theorem n0_box {B : ℝ} (h : blo ≤ B) (k : B ≤ bhi) :
    819194611143281390411/1000000000000000000000000 < nw B ∧
    nw B < 819194611143281390412/1000000000000000000000000 := by
  have a : 0 < blo := by norm_num [blo]
  have b : bhi ≤ 1 := by norm_num [bhi]
  have f {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) (hy : y ≤ 1) : nw y ≤ nw x := by
    rcases hxy.eq_or_lt with rfl|hs
    · exact le_rfl
    · exact (nw_anti hx hs hy).le
  constructor
  · apply lt_of_lt_of_le _ (f (a.le.trans h) k b)
    norm_num [nw,bhi,lw,mm,kk,gg,ff,dd,ee]
  · apply lt_of_le_of_lt (f a.le h (k.trans b))
    norm_num [nw,blo,lw,mm,kk,gg,ff,dd,ee]
end AGlob
namespace AGlob
set_option maxHeartbeats 3000000
open Set

theorem y_cont : Continuous yRH := by
  have E : yRH = yPoly := funext y_id
  rw [E]
  unfold yPoly
  fun_prop

theorem nw_cover {N : ℝ} (hN : 0 < N) (hn : N < ff) :
    ∃ b, 0 < b ∧ b < 1 ∧ nw b = N := by
  have hc : ContinuousOn nw (Icc 0 1) := by
    change ContinuousOn ((fun b => ff*mm*(gg-dd*b)*(1-b)) / lw) (Icc 0 1)
    apply ContinuousOn.div
    · fun_prop
    · unfold lw
      fun_prop
    · exact fun b h => (lw_pos h.1).ne'
  obtain ⟨b,hb,h⟩ := intermediate_value_Icc' zero_le_one hc
    (show N ∈ Icc (nw 1) (nw 0) by rw [nw_one,nw_zero]; exact ⟨hN.le,hn.le⟩)
  refine ⟨b,lt_of_le_of_ne hb.1 ?_,lt_of_le_of_ne hb.2 ?_,h⟩
  · intro e
    rw [← e,nw_zero] at h
    exact hn.ne h.symm
  · intro e
    rw [e,nw_one] at h
    exact hN.ne h

theorem nw_comparison {a b : ℝ} (ha : 0 ≤ a) (hb : b ≤ 1) (h : nw b ≥ nw a) : b ≤ a :=
  le_of_not_gt (fun e => (nw_anti ha e hb).not_ge h)
end AGlob
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
set_option maxHeartbeats 1500000

theorem flow_unique {b : ℝ} (hb : 0 < b) (hu : b < 1)
    {x : Pt} (hx : 0 < x 0) (hy : 0 < x 1) (he : flow b x = 0) : x = unit4 := by
  have g : x 0 * gain b x = 0 := congrFun he 0
  have i : fy b x = 0 := congrFun he 1
  have j : ee*(x 1-x 2) = 0 := congrFun he 2
  have k : ff*(x 1-x 3) = 0 := congrFun he 3
  have e := (mul_eq_zero.mp g).resolve_left hx.ne'
  have r := (sub_eq_zero.mp ((mul_eq_zero.mp j).resolve_left ee_pos.ne')).symm
  have s := (sub_eq_zero.mp ((mul_eq_zero.mp k).resolve_left ff_pos.ne')).symm
  unfold gain ell kon at e
  unfold fy at i
  rw [r,s] at e i
  have hd := add_pos dd_pos (qw_pos hb hu.le)
  have f := sub_pos.mpr hu
  have hq := qw_pos hb hu.le
  have a : 0 < (dd+qw b)*(1-b+b*x 1)*qw b*(1+kk+mm)+
      pw b*((dd+qw b)*(1-b)+qw b*x 1) :=
    add_pos (mul_pos (mul_pos (mul_pos hd (add_pos f (mul_pos hb hy))) hq)
      (add_pos (add_pos zero_lt_one kk_pos) mm_pos))
      (mul_pos (pw_pos hb) (add_pos (mul_pos hd f) (mul_pos hq hy)))
  have y : x 1 = 1 := by
    apply sub_eq_zero.mp
    apply (mul_eq_zero.mp (show ((dd+qw b)*(1-b+b*x 1)*qw b*(1+kk+mm)+
        pw b*((dd+qw b)*(1-b)+qw b*x 1))*(x 1-1) = 0 by
      linear_combination -((dd+qw b)*(1-b+b*x 1))*e - pw b*i)).resolve_left a.ne'
  have z : x 0 = 1 := by
    rw [y] at e
    apply sub_eq_zero.mp
    exact (mul_eq_zero.mp (show pw b*(x 0-1) = 0 by linear_combination -e)).resolve_left
      (pw_pos hb).ne'
  funext l
  fin_cases l
  · exact z
  · exact y
  · exact r.trans y
  · exact s.trans y

theorem eq_unique {b : ℝ} (hb : 0 < b) (hu : b < 1)
    {P : Pt} (he : IsPosEquilibrium (nw b) P) : P = eq4 b := by
  have hp := physical_norm hb hu.le P
  have k : flow b (normX b P) = 0 := by
    funext j
    have e := scale_field hb (normX b P) j
    rw [hp,he.2] at e
    exact (mul_eq_zero.mp e.symm).resolve_left (scale_pos hb hu.le j).ne'
  have a : 0 < normX b P 0 :=
    div_pos (sub_pos.mpr (he.1 0)) (scale_pos hb hu.le 0)
  have d : 0 < normX b P 1 :=
    div_pos (sub_pos.mpr (he.1 1)) (scale_pos hb hu.le 1)
  rw [flow_unique hb hu a d k] at hp
  exact hp.symm
end AGlob
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
set_option maxHeartbeats 3000000

theorem same_hur {a b f d u v z r : ℝ} (h : a = u) (k : b = v) (l : f = z) (m : d = r) :
    a*b*f-(f^2+a^2*d) = u*v*z-(z^2+u^2*r) := by rw [h,k,l,m]
theorem rh_transfer {p q v : ℝ} (h : p*v = kk*q*(dd+q)) :
    RH4 (-p) (-p) (-p) (-p) v (-(dd+q)) (-(kk*q)) p c (-ee) (ff*gg) (-ff) =
      rh p q := by
  unfold RH4 rh
  apply same_hur
  · unfold ca e3; ring
  · unfold cb e3 e2
    linear_combination h + q*ck
  · unfold cc e2 e1 mm
    linear_combination (ee+ff+c+ff*gg)*h + (p*q+q*ff+q*(dd+q))*ck
  · unfold cd e1 mm
    linear_combination (ee*ff+c*ff+ee*ff*gg)*h + (p*q*ff+q*(dd+q)*ff)*ck

theorem eq_rh {b : ℝ} (hb : 0 < b) : routhHurwitz (eq4 b) = rh (pw b) (qw b) := by
  have a : U (eq4 b) = pw b := by simp [U,eq4,physical,scaleX,unit4,offsetX]
  have i : I (eq4 b) = kk*qw b := by simp [I,eq4,physical,scaleX,unit4,offsetX]
  have e : E (eq4 b) = qw b := by simp [E,eq4,physical,scaleX,unit4,offsetX]
  have v : V (eq4 b) = mm*qw b + nw b/ff := by simp [V,eq4,physical,scaleX,unit4,offsetX]
  have hv : pw b * V (eq4 b) = kk*qw b*(dd+qw b) := by
    rw [v,mul_add,pmq hb,pshift hb]
    ring
  have j : 1-I (eq4 b)-2*U (eq4 b)-V (eq4 b)-E (eq4 b) = -pw b := by
    rw [a,i,v,e]
    have k := ell_n hb.le
    unfold ell at k
    linarith only [k]
  rw [routhHurwitz_eq,j,a,i,e,ak]
  have d0 : -γ*qw b-δ_I = -(dd+qw b) := by change -1*qw b-dd = _; ring
  have d1 : -γ*(kk*qw b) = -(kk*qw b) := by rw [γ,neg_one_mul]
  rw [d0,d1]
  exact rh_transfer hv

theorem threshold_of_root {B : ℝ} (bp : 0 < B) (bu : B < 1)
    (he : rh (pw B) (qw B) = 0) : IsHopfThreshold (nw B) := by
  refine ⟨nw_pos bp.le bu,nw_lt bp bu.le,⟨_,eq_pos bp bu,(eq_rh bp).trans he⟩,?_⟩
  intro N hn hN P hp
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn (hN.trans (nw_lt bp bu.le))
  have hl : B < b := not_le.mp (fun hle => by
    rcases hle.eq_or_lt with h'|h'
    · exact hN.ne (congrArg nw h')
    · exact (nw_anti hb.le h' bu.le).not_ge hN.le)
  rw [eq_unique hb hu hp,eq_rh hb]
  exact rh_order bp hl hu.le he

theorem cutoff : ∃ N₀ : ℝ, IsHopfThreshold N₀ ∧
    0.000819194611143281390411 < N₀ ∧ N₀ < 0.000819194611143281390412 := by
  have ha : 0 < blo := by norm_num [blo]
  have e : blo ≤ bhi := by norm_num [blo,bhi]
  have hy : ContinuousOn yb (Set.Icc blo bhi) :=
    (continuousOn_id.inv₀ (fun _ hx => (lt_of_lt_of_le ha hx.1).ne')).sub continuousOn_const
  have ht : ContinuousOn (fun b => yRH (yb b)) (Set.Icc blo bhi) := y_cont.comp_continuousOn hy
  obtain ⟨B,hB,hz⟩ := intermediate_value_Icc' e ht
    (show (0:ℝ) ∈ Set.Icc (yRH (yb bhi)) (yRH (yb blo)) from ⟨yhi_sign.le,ylo_sign.le⟩)
  have bp := ha.trans_le hB.1
  have bu := hB.2.trans_lt (show bhi < 1 by norm_num [bhi])
  have he := (y_zero bp).mp hz
  obtain ⟨l,u⟩ := n0_box hB.1 hB.2
  exact ⟨nw B,threshold_of_root bp bu he,by linarith only [l],by linarith only [u]⟩

theorem threshold_unique {M N : ℝ} (h : IsHopfThreshold M) (k : IsHopfThreshold N) : M = N := by
  obtain ⟨P,hP,hp⟩ := h.2.2.1
  obtain ⟨Q,hQ,hq⟩ := k.2.2.1
  exact le_antisymm (le_of_not_gt (fun e => h.2.2.2 N k.1 e Q hQ hq))
    (le_of_not_gt (fun e => k.2.2.2 M h.1 e P hP hp))

theorem overlap : 0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 := by
  norm_num [nw,lw,mm,kk,gg,ff,dd,ee]

theorem wide_parameters {N : ℝ} (hn : 0 < N) (hi : N ≤ nw 0.87899) :
    ∃ b ∈ Set.Ico (0.87899:ℝ) 1, nw b = N := by
  obtain ⟨b,p,u,rfl⟩ := nw_cover hn (hi.trans_lt (nw_lt (by norm_num) (by norm_num)))
  exact ⟨b,⟨nw_comparison p.le (by norm_num) hi,u⟩,rfl⟩
end AGlob
namespace AGlob.Entry
open Filter Set Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 2400000

/-- A linear bound that is preserved by sufficiently small forward
    Euler steps. The constants are independent of the number of steps. -/
def load4 (x : Pt) : ℝ := x 0 + kk*x 1 + kk*x 2 + kk/10*x 3

def boundedRegion (M : ℝ) : Set Pt := {x | (∀ i, 0 ≤ x i) ∧ load4 x ≤ M}

theorem load_cont : Continuous load4 := by unfold load4; fun_prop

theorem bounded_compact (M : ℝ) : IsCompact (boundedRegion M) := by
  have closed : IsClosed (boundedRegion M) :=
    (isClosed_Ici (a:=(0:Pt))).inter (isClosed_le load_cont continuous_const)
  apply (isCompact_Icc (a:=(0:Pt)) (b:=fun _ => M/(kk/10))).of_isClosed_subset closed
  rintro x ⟨pos,bd⟩
  refine ⟨pos,?_⟩
  intro i
  have hp := kk_pos
  have sm : kk < 1 := by norm_num [kk,ee]
  apply (le_div_iff₀ (by positivity : 0 < kk/10)).mpr
  unfold load4 at bd
  have h0 := mul_le_of_le_one_left (pos 0) sm.le
  have h1 := mul_nonneg hp.le (pos 1)
  have h2 := mul_nonneg hp.le (pos 2)
  have h3 := mul_nonneg hp.le (pos 3)
  fin_cases i
  · change x 0 * (kk/10) ≤ M; linarith only [pos 0,h0,h1,h2,h3,bd]
  · change x 1 * (kk/10) ≤ M; linarith only [pos 0,h1,h2,h3,bd]
  · change x 2 * (kk/10) ≤ M; linarith only [pos 0,h1,h2,h3,bd]
  · change x 3 * (kk/10) ≤ M; linarith only [pos 0,h1,h2,h3,bd]

theorem load_control {b : ℝ} (hb : 0 < b) (hu : b < 1)
    {x : Pt} (pos : ∀ i, 0 ≤ x i) : load4 (rhs b x) ≤ 2 - load4 x := by
  have k := kk_pos
  have q : 0 ≤ shiftQ b := mul_nonneg (sub_nonneg.mpr hu.le)
    (div_nonneg (qw_pos hb hu.le).le hb.le)
  have s : mm * shiftQ b ≤ 1 := by
    have e : nw b/ff = mm * shiftQ b := by rw [n_shift hb,shiftQ]; field_simp
    rw [← e,div_le_iff₀ ff_pos,one_mul]
    exact (nw_lt hb hu.le).le
  have gain : x 0 * (1-x 0-kon x) ≤ x 0 * (1-x 0-mm*x 3) := by
    apply mul_le_mul_of_nonneg_left _ (pos 0)
    unfold kon
    linarith only [mul_nonneg k.le (pos 1),pos 2]
  have drop : -(dd+x 2)*x 1 ≤ -dd*x 1 := by
    linarith only [mul_nonneg (pos 2) (pos 1)]
  have c1 : kk*(-dd+ee+ff/10+1) ≤ 0 := by norm_num [kk,dd,ee,ff]
  have c2 : kk*(1-ee) ≤ 0 := by norm_num [kk,ee]
  have c3 : kk/10*(1-ff) ≤ 0 := by norm_num [kk,ee,ff]
  have c4 : kk/10*ff*shiftQ b ≤ 1 := by
    apply le_trans _ s
    apply mul_le_mul_of_nonneg_right _ q
    norm_num [mm,gg,kk,dd,ee,ff]
  simp only [load4,rhs,Matrix.cons_val_zero,Matrix.cons_val_one,Matrix.cons_val]
  unfold mm at gain
  linarith only [gain,mul_le_mul_of_nonneg_left drop k.le,
    mul_nonpos_of_nonpos_of_nonneg c1 (pos 1),
    mul_nonpos_of_nonpos_of_nonneg c2 (pos 2),
    mul_nonpos_of_nonpos_of_nonneg c3 (pos 3),c4,sq_nonneg (x 0-1)]

theorem loss_nonneg {b : ℝ} (hb : 0 < b) (hu : b < 1)
    {x : Pt} (pos : ∀ i, 0 ≤ x i) (i : Fin 4) : 0 ≤ rhs b x i + loss x i * x i := by
  have shift := mul_nonneg (sub_nonneg.mpr hu.le) (div_nonneg (qw_pos hb hu.le).le hb.le)
  change 0 ≤ shiftQ b at shift
  fin_cases i <;> simp [rhs,loss]
  · linarith
  · exact mul_nonneg (mul_nonneg gg_pos.le (pos 3)) (pos 0)
  · linarith only [mul_nonneg ee_pos.le (pos 1)]
  · linarith only [mul_nonneg ff_pos.le (pos 1),mul_nonneg ff_pos.le shift]

theorem step_invariant {b M : ℝ} (hb : 0 < b) (hu : b < 1) (hm : 2 ≤ M) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ h ∈ Icc (0:ℝ) δ, ∀ x ∈ boundedRegion M,
      x + h • rhs b x ∈ boundedRegion M := by
  have cl : Continuous loss := by
    apply continuous_pi
    intro i
    fin_cases i <;> simp [loss,kon] <;> fun_prop
  obtain ⟨C,hC⟩ := (bounded_compact M).bddAbove_image cl.norm.continuousOn
  let L := max 1 C
  have L1 : 1 ≤ L := le_max_left _ _
  have lp : 0 < L := zero_lt_one.trans_le L1
  refine ⟨1/L,by positivity,?_⟩
  intro h hh x hx
  have small := (le_div_iff₀ lp).mp hh.2
  have one : h ≤ 1 := (le_mul_of_one_le_right hh.1 L1).trans small
  refine ⟨?_,?_⟩
  · intro i
    have li : loss x i ≤ L := (le_abs_self _).trans ((coord_le (loss x) i).trans
      ((hC ⟨x,hx,rfl⟩).trans (le_max_right _ _)))
    have m := (mul_le_mul_of_nonneg_left li hh.1).trans small
    change 0 ≤ x i + h * rhs b x i
    linarith only [mul_nonneg hh.1 (loss_nonneg hb hu hx.1 i),
      mul_nonneg (sub_nonneg.mpr m) (hx.1 i)]
  · have eq : load4 (x + h • rhs b x) = load4 x + h * load4 (rhs b x) := by
      simp only [load4,Pi.add_apply,Pi.smul_apply,smul_eq_mul]; ring
    rw [eq]
    linarith only [mul_le_mul_of_nonneg_left (load_control hb hu hx.1) hh.1,
      mul_nonneg (sub_nonneg.mpr one) (sub_nonneg.mpr hx.2),
      mul_nonneg hh.1 (sub_nonneg.mpr hm)]
end
end AGlob.Entry
namespace AGlob.Entry
open Filter Set Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 2400000

namespace Euler

def path (F : Pt → Pt) (x : Pt) (h : ℝ) : ℕ → Pt
  | 0 => x
  | k+1 => path F x h k + h • F (path F x h k)

variable {F : Pt → Pt} {x w : Pt} {h C : ℝ} {i j : ℕ}

theorem forward (hp : 0 ≤ h) (ij : i ≤ j)
    (bound : ∀ k ∈ Icc i j, ‖F (path F x h k) - w‖ ≤ C) :
    ‖path F x h j - path F x h i - ((j:ℝ)*h-i*h) • w‖ ≤ C * ((j:ℝ)*h-i*h) := by
  induction j,ij using Nat.le_induction with
  | base => simp
  | succ j ij ih =>
    have prev := ih (fun k m => bound k ⟨m.1,m.2.trans (Nat.le_succ j)⟩)
    have extra : ‖h • (F (path F x h j)-w)‖ ≤ h*C := by
      rw [norm_smul,Real.norm_of_nonneg hp]
      exact mul_le_mul_of_nonneg_left (bound j ⟨ij,Nat.le_succ j⟩) hp
    have e : path F x h (j+1) - path F x h i - (((j+1:ℕ):ℝ)*h-i*h) • w =
        (path F x h j - path F x h i - ((j:ℝ)*h-i*h) • w) + h • (F (path F x h j)-w) := by
      rw [path,Nat.cast_succ,add_mul,one_mul,add_sub_right_comm ((j:ℝ)*h),add_smul,smul_sub]
      abel
    rw [e,Nat.cast_succ]
    exact (norm_add_le _ _).trans ((add_le_add prev extra).trans (by ring_nf; exact le_rfl))

theorem increment (hp : 0 ≤ h)
    (bound : ∀ k ∈ uIcc i j, ‖F (path F x h k) - w‖ ≤ C) :
    ‖path F x h j - path F x h i - ((j:ℝ)*h-i*h) • w‖ ≤ C * |(j:ℝ)*h-i*h| := by
  rcases le_total i j with ij|ji
  · rw [uIcc_of_le ij] at bound
    rw [abs_of_nonneg (sub_nonneg.mpr (mul_le_mul_of_nonneg_right (by exact_mod_cast ij) hp))]
    exact forward hp ij bound
  rw [uIcc_of_ge ji] at bound
  rw [abs_sub_comm,abs_of_nonneg (sub_nonneg.mpr
    (mul_le_mul_of_nonneg_right (by exact_mod_cast ji) hp)),← norm_neg,
    neg_sub,← neg_sub ((i:ℝ)*h) ((j:ℝ)*h),neg_smul,sub_eq_neg_add]
  have swap : - (path F x h j - path F x h i) + - (((i:ℝ)*h - j*h) • w) =
      path F x h i - path F x h j - (((i:ℝ)*h - j*h) • w) := by abel
  rw [swap]
  exact forward hp ji bound

theorem speed (hp : 0 ≤ h) (bound : ∀ k, ‖F (path F x h k)‖ ≤ C) (i j : ℕ) :
    dist (path F x h j) (path F x h i) ≤ C * |(j:ℝ)*h-i*h| := by
  rw [dist_eq_norm]
  simpa only [smul_zero,sub_zero] using increment (x:=x) (F:=F) (w:=0) (i:=i) (j:=j) hp
    (C:=C) (fun k _ => by simpa using bound k)

def size (δ : ℝ) (n : ℕ) := δ / (n+1:ℝ)
def index (δ t : ℝ) (n : ℕ) := ⌊t / size δ n⌋₊
def atGrid (δ t : ℝ) (n : ℕ) := (index δ t n : ℝ) * size δ n
def sample (F : Pt → Pt) (x : Pt) (δ t : ℝ) (n : ℕ) :=
  path F x (size δ n) (index δ t n)

variable {δ t : ℝ}

theorem size_mem (d : 0 < δ) (n : ℕ) : size δ n ∈ Ioc (0:ℝ) δ := by
  unfold size
  exact ⟨by positivity,div_le_self d.le (le_add_of_nonneg_left (Nat.cast_nonneg n))⟩

theorem time_close (d : 0 < δ) (ht : 0 ≤ t) : Tendsto (atGrid δ t) atTop (𝓝 t) := by
  have sm : Tendsto (size δ) atTop (𝓝 0) := by
    unfold size
    simpa [div_eq_mul_inv] using
      (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜:=ℝ)).const_mul δ
  have sl : Tendsto (fun n => t - size δ n) atTop (𝓝 t) := by
    simpa only [sub_zero] using sm.const_sub t
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le sl tendsto_const_nhds
  · intro n
    have hp := (size_mem d n).1
    have h := (div_lt_iff₀ hp).mp (Nat.lt_floor_add_one (t/size δ n))
    unfold atGrid index
    linarith
  intro n
  have hp := (size_mem d n).1
  exact (le_div_iff₀ hp).mp (Nat.floor_le (div_nonneg ht hp.le))

end Euler
end
end AGlob.Entry
namespace AGlob.Entry
open Filter Set Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 2400000

namespace Euler
variable {F : Pt → Pt} {δ : ℝ} {x : Pt} {K : Set Pt}

/-- A common ultrafilter gives a limit for every time, including zero.
    Compactness is needed only in state space. -/
theorem simult (compact : IsCompact K) (mem : ∀ n k, path F x (size δ n) k ∈ K) :
    ∃ (l : Filter ℕ) (y : ℝ → Pt), l.NeBot ∧ l ≤ atTop ∧ y 0 = x ∧
      ∀ t, y t ∈ K ∧ Tendsto (sample F x δ t) l (𝓝 (y t)) := by
  let f := Ultrafilter.of (atTop : Filter ℕ)
  have limits (t : ℝ) : ∃ z, z ∈ K ∧ Tendsto (sample F x δ t) f (𝓝 z) := by
    have late : ∀ᶠ n in (f : Filter ℕ), sample F x δ t n ∈ K :=
      Eventually.of_forall (fun n => mem n (index δ t n))
    obtain ⟨z,hz,h⟩ := compact.ultrafilter_le_nhds (f.map (sample F x δ t))
      (by rw [Ultrafilter.coe_map,le_principal_iff]; exact late)
    exact ⟨z,hz,h⟩
  choose y hy using limits
  have zero : Tendsto (sample F x δ 0) f (𝓝 x) := by
    have e : sample F x δ 0 = fun _ => x := by funext n; simp [sample,index,path]
    rw [e]; exact tendsto_const_nhds
  exact ⟨f,y,inferInstance,Ultrafilter.of_le _,tendsto_nhds_unique (hy 0).2 zero,hy⟩

theorem grid_dist {i j k : ℕ} {h : ℝ} (hp : 0 ≤ h) (m : k ∈ uIcc i j) :
    |(k:ℝ)*h-i*h| ≤ |(j:ℝ)*h-i*h| := by
  rw [← Real.dist_eq,← Real.dist_eq]
  have ord : Monotone (fun u : ℕ => (u:ℝ)*h) := fun _ _ e =>
    mul_le_mul_of_nonneg_right (Nat.cast_le.mpr e) hp
  have mid : (k:ℝ)*h ∈ uIcc ((i:ℝ)*h) ((j:ℝ)*h) := by
    rcases mem_uIcc.mp m with u|u
    · exact mem_uIcc.mpr (Or.inl ⟨ord u.1,ord u.2⟩)
    · exact mem_uIcc.mpr (Or.inr ⟨ord u.1,ord u.2⟩)
  simpa only [dist_comm ((i:ℝ)*h)] using
    Real.dist_le_of_mem_uIcc mid (left_mem_uIcc (a:=(i:ℝ)*h) (b:=(j:ℝ)*h))

theorem differentiate (d : 0 < δ) (cont : Continuous F)
    {C : ℝ} (cp : 0 < C) (bd : ∀ n k, ‖F (path F x (size δ n) k)‖ ≤ C)
    {l : Filter ℕ} [l.NeBot] (top : l ≤ atTop) {y : ℝ → Pt}
    (lim : ∀ t, Tendsto (sample F x δ t) l (𝓝 (y t))) {t : ℝ} (ht : 0 ≤ t) :
    HasDerivWithinAt y (F (y t)) (Ici 0) t := by
  rw [hasDerivWithinAt_iff_isLittleO,Asymptotics.isLittleO_iff]
  intro ε hp
  obtain ⟨r,rp,close⟩ := Metric.continuousAt_iff.mp
    (cont.continuousAt (x:=y t)) ε hp
  have ball : ∀ᶠ s in 𝓝 t, s ∈ Metric.ball t (r/2/C) :=
    Metric.ball_mem_nhds t (div_pos (half_pos rp) cp)
  filter_upwards [eventually_mem_nhdsWithin,ball.filter_mono nhdsWithin_le_nhds] with s hs near
  have sm : C*|s-t| < r/2 := by
    rw [mul_comm,← Real.dist_eq]
    exact (lt_div_iff₀ cp).mp near
  have dt := ((time_close d (show 0 ≤ s from hs)).sub (time_close d ht)).mono_left top
  have lim1 := (((lim s).sub (lim t)).sub (dt.smul_const (F (y t)))).norm
  have lim2 := dt.abs.const_mul ε
  rw [Real.norm_eq_abs]
  apply le_of_tendsto_of_tendsto lim1 lim2
  filter_upwards [(dt.abs.const_mul C).eventually (gt_mem_nhds sm),
    Metric.tendsto_nhds.mp (lim t) (r/2) (half_pos rp)] with n small ne
  have h := (size_mem d n).1.le
  apply increment (F:=F) (x:=x) (i:=index δ t n) (j:=index δ s n) h
  intro k hk
  rw [← dist_eq_norm]
  apply (close _).le
  apply (dist_triangle _ (sample F x δ t n) _).trans_lt
  have base := (speed h (bd n) (index δ t n) k).trans
    (mul_le_mul_of_nonneg_left (grid_dist h hk) cp.le)
  exact (add_lt_add (base.trans_lt small) ne).trans_eq (add_halves r)

/-- An invariant compact set for every sufficiently short Euler step
    supplies a global forward solution, by a compactness argument. -/
theorem exists_path (cont : Continuous F) (cap : IsCompact K) (init : x ∈ K)
    (d : 0 < δ) (step : ∀ h ∈ Icc (0:ℝ) δ, ∀ z ∈ K, z + h • F z ∈ K) :
    ∃ y : ℝ → Pt, y 0 = x ∧ ∀ t : ℝ, 0 ≤ t →
      y t ∈ K ∧ HasDerivWithinAt y (F (y t)) (Ici 0) t := by
  have mem (n k : ℕ) : path F x (size δ n) k ∈ K := by
    induction k with
    | zero => exact init
    | succ k ih => exact step _ ⟨(size_mem d n).1.le,(size_mem d n).2⟩ _ ih
  obtain ⟨l,y,ne,top,first,hy⟩ := simult cap mem
  obtain ⟨A,hA⟩ := cap.bddAbove_image cont.norm.continuousOn
  have bp : 0 < max 1 A := zero_lt_one.trans_le (le_max_left _ _)
  have speed (n k : ℕ) : ‖F (path F x (size δ n) k)‖ ≤ max 1 A :=
    (hA ⟨_,mem n k,rfl⟩).trans (le_max_right _ _)
  exact ⟨y,first,fun t ht => ⟨(hy t).1,differentiate d cont bp speed top (fun u => (hy u).2) ht⟩⟩
end Euler

theorem forward_exists {b : ℝ} (hb : 0 < b) (hu : b < 1)
    {x : Pt} (pos : ∀ i, 0 ≤ x i) :
    ∃ y : ℝ → Pt, y 0 = x ∧ Ahead b y ∧
      ∀ t : ℝ, 0 ≤ t → y t ∈ boundedRegion (max 2 (load4 x)) := by
  let M := max 2 (load4 x)
  obtain ⟨δ,d,step⟩ := step_invariant hb hu (show 2 ≤ M from le_max_left _ _)
  have init : x ∈ boundedRegion M := ⟨pos,le_max_right _ _⟩
  have c : Continuous (rhs b) := rhs_continuous b
  obtain ⟨y,h,g⟩ := Euler.exists_path c (bounded_compact M) init d step
  exact ⟨y,h,fun t ht => (g t ht).2,fun t ht => (g t ht).1⟩
end
end AGlob.Entry
namespace AGlob.Entry
open Filter Set Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 2400000

open Bio.oncolytic_virotherapy_abernathy_conjecture

theorem Ahead.unique {b : ℝ} {x y : ℝ → Pt} (dx : Ahead b x) (dy : Ahead b y)
    (init : x 0 = y 0) : EqOn x y (Ici 0) :=
  fun t ht => (dx.walk t).unique (dy.walk t) init (right_mem_Icc.mpr ht)

theorem restore_forward {b : ℝ} (bp : 0 < b) (hu : b < 1)
    {x : ℝ → Pt} (dx : Ahead b x) (pos : ∀ t : ℝ, 0 ≤ t → ∀ i, 0 ≤ x t i) :
    IsSolution (nw b) (fun t => restore (x t)) := by
  refine ⟨fun t ht i => mul_nonneg (factor_pos i).le (pos t ht i),?_⟩
  intro t ht
  rw [restore_field bp hu]
  apply hasDerivWithinAt_pi.mpr
  intro i
  exact (hasDerivWithinAt_pi.mp (dx t ht) i).const_mul (factor i)

/-- Existence and uniqueness are on the forward half-line. The definition
    of IsSolution places no conditions on the negative-time extension. -/
theorem initial_value {N : ℝ} (hn : 0 < N) (hi : N < δ_V)
    {u : State} (pos : InNonnegOrthant u) :
    ∃ x : ℝ → State, x 0 = u ∧ IsSolution N x ∧
      (∀ t : ℝ, 0 ≤ t → load4 (encode (x t)) ≤ max 2 (load4 (encode u))) ∧
      ∀ y, y 0 = u → IsSolution N y → EqOn y x (Ici 0) := by
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn hi
  have p : ∀ i, 0 ≤ encode u i := fun i => div_nonneg (pos i) (factor_pos i).le
  obtain ⟨z,e,d,bound⟩ := forward_exists hb hu p
  refine ⟨fun t => restore (z t),by simp only [e,restore_encode],
    restore_forward hb hu d (fun t ht => (bound t ht).1),?_,?_⟩
  · intro t ht
    rw [encode_restore]
    exact (bound t ht).2
  intro y start sol t ht
  have eq := (encode_forward hb hu sol).unique d ((congrArg encode start).trans e.symm) ht
  exact (restore_encode (y t)).symm.trans (congrArg restore eq)


end
end AGlob.Entry

namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture Polynomial
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 3200000

theorem eq_constant_term {b : ℝ} (hb : 0 < b) :
    (jacobian (eq4 b)).charpoly.coeff 0 = cd (pw b) (qw b) := by
  have a : U (eq4 b) = pw b := by simp [U,eq4,physical,scaleX,unit4,offsetX]
  have i : I (eq4 b) = kk*qw b := by simp [I,eq4,physical,scaleX,unit4,offsetX]
  have e : E (eq4 b) = qw b := by simp [E,eq4,physical,scaleX,unit4,offsetX]
  have v : V (eq4 b) = mm*qw b + nw b/ff := by simp [V,eq4,physical,scaleX,unit4,offsetX]
  have hv : pw b * V (eq4 b) = kk*qw b*(dd+qw b) := by
    rw [v,mul_add,pmq hb,pshift hb]
    ring
  have j : 1-I (eq4 b)-2*U (eq4 b)-V (eq4 b)-E (eq4 b) = -pw b := by
    rw [a,i,v,e]
    have k := ell_n hb.le
    unfold ell at k
    linarith only [k]
  rw [jacobian,charpoly_sparse,quartic_coeff_zero,j,a,i,e,ak]
  have d0 : -γ*qw b-δ_I = -(dd+qw b) := by change -1*qw b-dd = _; ring
  have d1 : -γ*(kk*qw b) = -(kk*qw b) := by rw [γ,neg_one_mul]
  rw [d0,d1]
  change _ = cd (pw b) (qw b)
  rw [show δ_E = ee from rfl,show δ_V = ff from rfl]
  unfold cd e1 mm
  linear_combination (ee*ff+c*ff+ee*ff*gg)*hv +
    (pw b*qw b*ff+qw b*(dd+qw b)*ff)*ck

theorem constant_term_pos {b : ℝ} (hb : 0 < b) (hu : b < 1) :
    0 < (jacobian (eq4 b)).charpoly.coeff 0 := by
  rw [eq_constant_term hb,cd,e1,pq_rel hb.le]
  have q := qw_pos hb hu.le
  have d := dd_pos
  have e := ee_pos
  have f := ff_pos
  have p := pw_pos hb
  have k := kk_pos
  have m := mm_pos
  have h : 0 < dd + qw b + qw b - b*(dd+qw b) := by
    linarith only [q,mul_pos (sub_pos.mpr hu) (add_pos d q)]
  positivity

theorem quartic_avoids_axis {a b d e : ℝ} (ep : 0 < e)
    (test : a*b*d - (d^2 + a^2*e) ≠ 0) (z : ℂ) (hz : z.re = 0) :
    (X^4 + C a * X^3 + C b * X^2 + C d * X + C e : ℝ[X]).eval₂
      Complex.ofRealHom z ≠ 0 := by
  intro root
  simp only [eval₂_add,eval₂_mul,eval₂_pow,eval₂_X,eval₂_C] at root
  change z^4 + (a:ℂ)*z^3 + (b:ℂ)*z^2 + (d:ℂ)*z + (e:ℂ) = 0 at root
  have re := congrArg Complex.re root
  have im := congrArg Complex.im root
  simp only [pow_succ,pow_zero,Complex.add_re,Complex.add_im,Complex.mul_re,Complex.mul_im,
    Complex.ofReal_re,Complex.ofReal_im,Complex.zero_re,
    Complex.zero_im,hz,zero_mul,mul_zero,add_zero,one_mul] at re im
  have val : e = b*z.im^2 - z.im^4 := by linarith only [re]
  have nz : z.im ≠ 0 := by
    intro no
    rw [no] at val
    norm_num at val
    exact ep.ne val.symm
  have k : d = a*z.im^2 := sub_eq_zero.mp
    ((mul_eq_zero.mp (show z.im * (d - a*z.im^2) = 0 by linarith only [im])).resolve_left nz)
  apply test
  rw [k,val]
  ring

/-- Hyperbolicity of the equilibrium. This excludes every purely
    imaginary root of the actual Jacobian polynomial, including zero. -/
def OffAxis (P : State) : Prop :=
  ∀ z : ℂ, z.re = 0 → (jacobian P).charpoly.eval₂ Complex.ofRealHom z ≠ 0

theorem equilibrium_off_axis {N N₀ : ℝ} (thr : IsHopfThreshold N₀)
    (hn : 0 < N) (hi : N < N₀) {P : State} (hp : IsPosEquilibrium N P) : OffAxis P := by
  have nonzero := thr.2.2.2 N hn hi P hp
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn (hi.trans thr.2.1)
  have ep : 0 < (jacobian P).charpoly.coeff 0 := by
    rw [eq_unique hb hu hp]; exact constant_term_pos hb hu
  obtain ⟨a,u,d,e,q⟩ : ∃ a u d e : ℝ, (jacobian P).charpoly =
      X^4 + C a * X^3 + C u * X^2 + C d * X + C e := by
    rw [jacobian,charpoly_sparse]
    exact ⟨_,_,_,_,rfl⟩
  rw [q,quartic_coeff_zero] at ep
  unfold routhHurwitz at nonzero
  simp only [q,quartic_coeff_zero,quartic_coeff_one,quartic_coeff_two,quartic_coeff_three] at nonzero
  unfold OffAxis
  rw [q]
  exact quartic_avoids_axis ep nonzero
end
end AGlob
namespace AGlob.Entry
open Filter Set Topology
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 2400000

open Bio.oncolytic_virotherapy_abernathy_conjecture

/-- All conclusions here are independent of any entry or return test. -/
theorem below_threshold :
    ∃ N₀ : ℝ, IsHopfThreshold N₀ ∧
      0.000819194611143281390411 < N₀ ∧ N₀ < 0.000819194611143281390412 ∧
      (∀ M, IsHopfThreshold M → M = N₀) ∧
      (∀ N : ℝ, 0 < N → N < N₀ →
        ∃ P, IsPosEquilibrium N P ∧ OffAxis P ∧
          (∀ Q, IsPosEquilibrium N Q → Q = P) ∧
          ∀ u, InNonnegOrthant u → ∃ x : ℝ → State, x 0 = u ∧ IsSolution N x ∧
            (∀ t : ℝ, 0 ≤ t → load4 (encode (x t)) ≤ max 2 (load4 (encode u))) ∧
            ∀ y, y 0 = u → IsSolution N y → EqOn y x (Ici 0)) := by
  obtain ⟨N₀,k,lo,hi⟩ := cutoff
  refine ⟨N₀,k,lo,hi,fun _ e => threshold_unique e k,?_⟩
  intro N hn hN
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn (hN.trans k.2.1)
  exact ⟨eq4 b,eq_pos hb hu,equilibrium_off_axis k hn hN (eq_pos hb hu),
    fun _ e => eq_unique hb hu e,fun _ pos => initial_value hn (hN.trans k.2.1) pos⟩

end
end AGlob.Entry


/- Real-variable entry proof from @rdrd111 PR #1126. -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 1500000

theorem scalar_cap {f : ℝ → ℝ} {a M : ℝ} (hc : ContinuousOn f (Ici a))
    (h0 : f a ≤ M) (h : ∀ t, a < t → M < f t → ∃ d : ℝ, HasDerivAt f d t ∧ d < 0)
    (t : ℝ) (ht : a ≤ t) : f t ≤ M := by
  obtain ⟨s,hs,hm⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr ht)
    (hc.mono Icc_subset_Ici_self)
  apply (hm (right_mem_Icc.mpr ht)).trans
  by_contra! hM
  have ha : a < s := lt_of_le_of_ne hs.1 (by
    rintro rfl
    exact hM.not_ge h0)
  obtain ⟨d,hd,hneg⟩ := h s ha hM
  apply hneg.not_ge
  apply ge_of_tendsto (hasDerivAt_iff_tendsto_slope_left_right.mp hd).1
  have l : ∀ᶠ u in 𝓝[<] s, u < s := self_mem_nhdsWithin
  have r : ∀ᶠ u in 𝓝[<] s, a < u :=
    eventually_nhdsWithin_of_eventually_nhds (Ioi_mem_nhds ha)
  filter_upwards [l,r] with u hu hv
  rw [slope_comm,slope_def_field]
  exact div_nonneg (sub_nonneg.mpr (hm (show u ∈ Icc a t from ⟨hv.le,hu.le.trans hs.2⟩)))
    (sub_nonneg.mpr hu.le)

theorem scalar_floor {f : ℝ → ℝ} {a M : ℝ} (hc : ContinuousOn f (Ici a))
    (h0 : M ≤ f a) (h : ∀ t, a < t → f t < M → ∃ d : ℝ, HasDerivAt f d t ∧ 0 < d)
    (t : ℝ) (ht : a ≤ t) : M ≤ f t := by
  apply neg_le_neg_iff.mp
  apply scalar_cap hc.neg (neg_le_neg h0) _ t ht
  intro s hs hi
  obtain ⟨d,hd,hp⟩ := h s hs (neg_lt_neg_iff.mp hi)
  exact ⟨-d,hd.neg,neg_neg_of_pos hp⟩

theorem pos_growth {f a : ℝ → ℝ} {k : ℝ} (hf : ContinuousOn f (Ici 0))
    (hd : ∀ t, 0 < t → HasDerivAt f (f t*a t) t)
    (h0 : 0 < f 0) (hn : ∀ t, 0 ≤ t → 0 ≤ f t) (ha : ∀ t, 0 < t → -k ≤ a t)
    (t : ℝ) (ht : 0 ≤ t) : 0 < f t := by
  let v : ℝ → ℝ := fun u => f u * Real.exp (k*u)
  have he (u : ℝ) (hu : 0 < u) : HasDerivAt v (v u*(a u+k)) u := by
    have e := (hd u hu).fun_mul (((hasDerivAt_id' u).const_mul k).exp)
    exact e.congr_deriv (by unfold v; ring)
  have hm : MonotoneOn v (Ici 0) := by
    refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      (hf.mul (by fun_prop : ContinuousOn (fun u => Real.exp (k*u)) (Ici 0)))
      (f':=fun u => v u*(a u+k)) ?_ ?_
    · intro u hu
      rw [interior_Ici] at hu
      exact (he u hu).hasDerivWithinAt
    · intro u hu
      rw [interior_Ici,mem_Ioi] at hu
      exact mul_nonneg (mul_nonneg (hn u hu.le) (Real.exp_pos _).le) (by linarith only [ha u hu])
  have hk : 0 < v t := (mul_pos h0 (Real.exp_pos _)).trans_le
    (hm (show (0:ℝ) ∈ Ici 0 by simp) ht ht)
  exact (mul_pos_iff_of_pos_right (Real.exp_pos _)).mp hk

end AGlob

/- SolBounds -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology
set_option maxHeartbeats 2000000

theorem sol_cd {x : ℝ → Pt} {N : ℝ} (h : IsSolution N x) (i : Fin 4) :
    ContinuousOn (fun t => x t i) (Ici 0) :=
  fun t ht => (hasDerivWithinAt_pi.mp (h.2 t ht) i).continuousWithinAt
theorem sol_d {x : ℝ → Pt} {N : ℝ} (h : IsSolution N x) {t : ℝ} (ht : 0 < t)
    (i : Fin 4) : HasDerivAt (fun u => x u i) (rhs N (x t) i) t :=
  hasDerivAt_pi.mp ((h.2 t ht.le).hasDerivAt (Ici_mem_nhds ht)) i

theorem first_est {x : ℝ → Pt} {N : ℝ} (h : IsSolution N x)
    {M : ℝ} (hm : 1 ≤ M) (h0 : x 0 0 + x 0 1 ≤ M) (t : ℝ) (ht : 0 ≤ t) :
    x t 0 + x t 1 ≤ M := by
  apply scalar_cap ((sol_cd h 0).add (sol_cd h 1)) h0 _ t ht
  intro u hu hi
  refine ⟨_,(sol_d h hu 0).add (sol_d h hu 1),?_⟩
  change M < x u 0+x u 1 at hi
  simp [rhs,γ,U,I,E,V,δ_I]
  have z := h.1 u hu.le
  linarith only [hm,hi,z 1,sq_nonneg (x u 0 - 1),mul_nonneg (z 0) (z 1),
    mul_nonneg (z 0) (z 2),mul_nonneg (z 1) (z 2)]

theorem sol_box {x : ℝ → Pt} {N : ℝ} (h : IsSolution N x) :
    ∃ B : Set Pt, IsCompact B ∧ ∀ t, 0 ≤ t → x t ∈ B := by
  let M := max 1 (x 0 0+x 0 1)
  have f (t : ℝ) (ht : 0 ≤ t) : x t 0 + x t 1 ≤ M :=
    first_est h (le_max_left _ _) (le_max_right _ _) t ht
  have g (t : ℝ) (ht : 0 ≤ t) : x t 1 ≤ M :=
    (le_add_of_nonneg_left (h.1 t ht 0)).trans (f t ht)
  let A := max (x 0 2) (c*M/ee)
  let D := max (x 0 3) ((N+α*δ_I*M)/ff)
  have a (t : ℝ) (ht : 0 ≤ t) : x t 2 ≤ A := by
    refine scalar_cap (sol_cd h 2) (le_max_left _ _) ?_ t ht
    intro u hu hi
    refine ⟨_,sol_d h hu 2,?_⟩
    change c*x u 1 - ee*x u 2 < 0
    have e : c*M/ee < x u 2 := (le_max_right _ _).trans_lt hi
    have p : 0 < c := by norm_num [c]
    linarith only [(div_lt_iff₀ ee_pos).mp e,mul_le_mul_of_nonneg_left (g u hu.le) p.le]
  have d (t : ℝ) (ht : 0 ≤ t) : x t 3 ≤ D := by
    refine scalar_cap (sol_cd h 3) (le_max_left _ _) ?_ t ht
    intro u hu hi
    refine ⟨_,sol_d h hu 3,?_⟩
    change N+α*δ_I*x u 1-ff*x u 3 < 0
    have e : (N+α*δ_I*M)/ff < x u 3 := (le_max_right _ _).trans_lt hi
    have p : 0 < α*δ_I := by norm_num [α,δ_I]
    linarith only [(div_lt_iff₀ ff_pos).mp e,mul_le_mul_of_nonneg_left (g u hu.le) p.le]
  refine ⟨Icc (0:Pt) ![M,M,A,D],isCompact_Icc,?_⟩
  intro t ht
  refine ⟨h.1 t ht,?_⟩
  intro i
  fin_cases i
  · exact (le_add_of_nonneg_right (h.1 t ht 1)).trans (f t ht)
  · exact g t ht
  · exact a t ht
  · exact d t ht
end AGlob

/- Arc -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology
set_option maxHeartbeats 2500000

theorem normX_cont (b : ℝ) : Continuous (normX b) := by
  apply continuous_pi
  intro i
  unfold normX
  fun_prop
theorem physical_cont (b : ℝ) : Continuous (physical b) := by
  apply continuous_pi
  intro i
  unfold physical
  fun_prop
theorem gain_cont (b : ℝ) : Continuous (gain b) := by
  unfold gain kon
  fun_prop
theorem flow_cont (b : ℝ) : Continuous (flow b) := by
  apply continuous_pi
  intro i
  fin_cases i <;> simp [flow,gain,fy,kon] <;> fun_prop

def omega4 (y : ℝ → Pt) : Set Pt := {x | MapClusterPt x atTop y}

theorem mem_of_late {x : Pt} {y : ℝ → Pt} (h : x ∈ omega4 y) {S : Set Pt}
    (hc : IsClosed S) (he : ∀ᶠ t in atTop, y t ∈ S) : x ∈ S := by
  change MapClusterPt x atTop y at h
  by_contra hn
  have v : ∀ᶠ z in 𝓝 x, z ∈ Sᶜ := hc.isOpen_compl.mem_nhds hn
  obtain ⟨t,ht,hu⟩ := ((h.frequently v).and_eventually he).exists
  exact ht hu

theorem Obs.cont {b : ℝ} {f g : Pt → ℝ} (h : Obs b f g) : Continuous f ∧ Continuous g := by
  induction h with
  | coord i => exact ⟨continuous_apply i,(continuous_apply i).comp (flow_cont b)⟩
  | scale _ _ ih => exact ⟨continuous_const.mul ih.1,continuous_const.mul ih.2⟩
  | add _ _ h j => exact ⟨h.1.add j.1,h.2.add j.2⟩
  | sub _ _ h j => exact ⟨h.1.sub j.1,h.2.sub j.2⟩
  | mul _ _ h j => exact ⟨h.1.mul j.1,(h.2.mul j.1).add (h.1.mul j.2)⟩
  | pow _ n ih => exact ⟨ih.1.pow n,(continuous_const.mul (ih.1.pow _)).mul ih.2⟩
theorem Obs.der {b : ℝ} {y : ℝ → Pt} {t : ℝ}
    (a : HasDerivAt y (flow b (y t)) t) {f g : Pt → ℝ} (h : Obs b f g) :
    HasDerivAt (fun u => f (y u)) (g (y t)) t := by
  induction h with
  | coord i => exact hasDerivAt_pi.mp a i
  | scale _ c ih => exact ih.const_mul c
  | add _ _ h j => exact h.add j
  | sub _ _ h j => exact h.sub j
  | mul _ _ h j => exact h.fun_mul j
  | pow _ n ih => exact ih.fun_pow n

end AGlob

/- Compactness and stationarity on the full open parameter interval. -/



/- Sections and entry, source @rdrd111 PR #1126 from Wide onwards. -/
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture Set Filter Topology
set_option maxHeartbeats 3200000
structure Wide (b : ℝ) (y : ℝ → Pt) : Prop where
  hp : 0 < b
  hu : b < 1
  compact : ∃ B : Set Pt, IsCompact B ∧ ∀ t, 0 ≤ t → y t ∈ B
  cont : ContinuousOn y (Ici 0)
  deriv : ∀ t, 0 < t → HasDerivAt y (flow b (y t)) t
  xp : ∀ t, 0 ≤ t → 0 < y t 0
  yn : ∀ t, 0 ≤ t → 0 ≤ y t 1
  zn : ∀ t, 0 ≤ t → 0 ≤ y t 2

theorem wide_arc {b : ℝ} (hb : 0 < b) (hu : b < 1)
    {x : ℝ → Pt} (h : IsSolution (nw b) x) (h0 : 0 < U (x 0)) :
    Wide b (fun t => normX b (x t)) := by
  let y (t : ℝ) := normX b (x t)
  have bu : b ≤ 1 := hu.le
  obtain ⟨B,hB,hxB⟩ := sol_box h
  have hc : ContinuousOn y (Ici 0) :=
    (normX_cont b).comp_continuousOn (fun t ht => (h.2 t ht).continuousWithinAt)
  have hd (t : ℝ) (ht : 0 < t) : HasDerivAt y (flow b (y t)) t := by
    apply hasDerivAt_pi.mpr
    intro i
    have d := ((sol_d h ht i).sub_const (offsetX b i)).div_const (scaleX b i)
    apply d.congr_deriv
    have e := scale_field hb (normX b (x t)) i
    rw [physical_norm hb bu] at e
    rw [e,mul_div_cancel_left₀ _ (scale_pos hb bu i).ne']
  have nn (t : ℝ) (ht : 0 ≤ t) (i : Fin 4) (hi : offsetX b i = 0) : 0 ≤ y t i := by
    unfold y normX
    rw [hi, sub_zero]
    exact div_nonneg (h.1 t ht i) (scale_pos hb bu i).le
  have Bc := hB.image (normX_cont b)
  have yt (t : ℝ) (ht : 0 ≤ t) : y t ∈ normX b '' B := ⟨x t,hxB t ht,rfl⟩
  refine ⟨hb,hu,⟨_,Bc,yt⟩,hc,hd,?_,fun t ht => nn t ht 1 rfl,fun t ht => nn t ht 2 rfl⟩
  obtain ⟨k,hk⟩ := Bc.bddAbove_image (gain_cont b).neg.continuousOn
  have ha (t : ℝ) (ht : 0 < t) : -k ≤ gain b (y t) := by
    have l : -gain b (y t) ≤ k := hk ⟨y t,yt t ht.le,rfl⟩
    exact neg_le.mp l
  have pp : 0 < y 0 0 := div_pos (sub_pos.mpr h0) (scale_pos hb bu 0)
  exact pos_growth ((continuous_apply 0).comp_continuousOn hc)
    (fun t ht => hasDerivAt_pi.mp (hd t ht) 0) pp
    (fun t ht => nn t ht 0 rfl) ha

theorem Wide.bound_speed {b : ℝ} {y : ℝ → Pt} (a : Wide b y) :
    ∃ C : ℝ, 0 < C ∧ ∀ t u, 0 < t → 0 < u → dist (y u) (y t) ≤ C * |u-t| := by
  obtain ⟨B,hB,hy⟩ := a.compact
  obtain ⟨L,hL⟩ := hB.bddAbove_image (flow_cont b).norm.continuousOn
  refine ⟨max L 1,lt_of_lt_of_le zero_lt_one (le_max_right _ _),?_⟩
  intro t u ht hu
  rw [dist_eq_norm,← Real.norm_eq_abs]
  exact Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
    (f':=fun t => flow b (y t)) (fun s hs => (a.deriv s hs).hasDerivWithinAt)
    (fun s hs => le_trans (hL ⟨y s,hy s (le_of_lt hs),rfl⟩) (le_max_left _ _))
    (convex_Ioi (0:ℝ)) ht hu
theorem Wide.omega_nonempty {b : ℝ} {y : ℝ → Pt} (a : Wide b y) : (omega4 y).Nonempty := by
  obtain ⟨B,hB,hy⟩ := a.compact
  have w : ∀ᶠ t in atTop, y t ∈ B := (eventually_ge_atTop 0).mono hy
  obtain ⟨x,_,hx⟩ := hB.exists_mapClusterPt_of_frequently w.frequently
  exact ⟨x,hx⟩
theorem Wide.omega_compact {b : ℝ} {y : ℝ → Pt} (a : Wide b y) : IsCompact (omega4 y) := by
  obtain ⟨B,hB,hy⟩ := a.compact
  have e : IsClosed (omega4 y) := isClosed_setOfPred_clusterPt (f:=map y atTop)
  exact hB.of_isClosed_subset e (fun x hx =>
    mem_of_late hx hB.isClosed ((eventually_ge_atTop 0).mono hy))
theorem Wide.late {b : ℝ} {y : ℝ → Pt} (a : Wide b y) {P : Pt → Prop}
    (h : ∀ x ∈ omega4 y, ∀ᶠ z in 𝓝 x, P z) :
    ∀ᶠ t in atTop, P (y t) := by
  obtain ⟨B,hB,hy⟩ := a.compact
  let Q := interior {z | P z}
  have hw : ∀ᶠ t in atTop, y t ∈ B := (eventually_ge_atTop 0).mono hy
  by_contra he
  have hf : ∃ᶠ t in atTop, y t ∈ B ∩ Qᶜ := by
    refine ((not_eventually.mp he).and_eventually hw).mono ?_
    exact fun t ht => ⟨ht.2,fun e => ht.1 (interior_subset e)⟩
  obtain ⟨x,hx,hu⟩ := (hB.inter_right (isOpen_interior.isClosed_compl)).exists_mapClusterPt_of_frequently hf
  exact hx.2 (mem_interior_iff_mem_nhds.mpr (h x hu))

theorem Wide.lim_of_only {b : ℝ} {y : ℝ → Pt} (a : Wide b y) {p : Pt}
    (h : ∀ x ∈ omega4 y, x = p) : Tendsto y atTop (𝓝 p) := by
  obtain ⟨B,hB,hy⟩ := a.compact
  exact hB.tendsto_nhds_of_unique_mapClusterPt ((eventually_ge_atTop 0).mono hy)
    (fun x _ hx => h x hx)

theorem Wide.nnlim {b : ℝ} {y : ℝ → Pt} (_a : Wide b y) (i : Fin 4)
    (h : ∀ t, 0 ≤ t → 0 ≤ y t i) (x : Pt) (hx : x ∈ omega4 y) : 0 ≤ x i :=
  mem_of_late hx (isClosed_le (continuous_const (y:=(0:ℝ))) (continuous_apply i))
    ((eventually_ge_atTop 0).mono h)
theorem Wide.stat_max {b : ℝ} {y : ℝ → Pt} (a : Wide b y)
    {F G : Pt → ℝ} (hf : ∀ x ∈ omega4 y, ContinuousAt F x) (hg : Continuous G)
    (hd : ∀ t, 0 < t → HasDerivAt (fun u => F (y u)) (G (y t)) t)
    {x : Pt} (hx : x ∈ omega4 y) (hm : ∀ z ∈ omega4 y, F z ≤ F x) : G x = 0 := by
  by_contra hn
  let η := |G x|/2
  have he : 0 < η := half_pos (abs_pos.mpr hn)
  obtain ⟨r,hr,hg'⟩ := Metric.continuousAt_iff.mp (hg.continuousAt (x:=x)) η he
  obtain ⟨C,hC,hspd⟩ := a.bound_speed
  let δ := (r/2)/C
  have hδ : 0 < δ := div_pos (half_pos hr) hC
  have hCδ : C*δ = r/2 := mul_div_cancel₀ _ hC.ne'
  let ε := η*δ/4
  have hp : 0 < ε := div_pos (mul_pos he hδ) (by norm_num)
  have hevt : ∀ᶠ t in atTop, F (y t) < F x+ε := by
    apply a.late (P:=fun z => F z < F x+ε)
    exact fun z hz => (hf z hz).eventually (eventually_lt_nhds
      (lt_of_le_of_lt (hm z hz) (lt_add_of_pos_right _ hp)))
  obtain ⟨T,hT⟩ := eventually_atTop.1 hevt
  have hnbr : ∀ᶠ z in 𝓝 x, dist z x < r/2 ∧ F x-ε < F z :=
    (Metric.eventually_nhds_iff.mpr ⟨_,half_pos hr,fun _ e => e⟩).and
      ((hf x hx).eventually (eventually_gt_nhds (sub_lt_self _ hp)))
  have hc : MapClusterPt x atTop y := hx
  obtain ⟨t,⟨ht,hv⟩,ht0,ht1⟩ := ((hc.frequently hnbr).and_eventually
    ((eventually_gt_atTop δ).and (eventually_ge_atTop (T+δ)))).exists
  have ht2 : 0 < t-δ := sub_pos.mpr ht0
  have ht3 : 0 < t := hδ.trans ht0
  have near (u : ℝ) (hu : t-δ ≤ u) (hu' : u ≤ t+δ) : |G (y u)-G x| < η := by
    have hu0 := lt_of_lt_of_le ht2 hu
    have small : |u-t| ≤ δ := abs_le.mpr ⟨by linarith, by linarith⟩
    have hb := (hspd t u ht3 hu0).trans (mul_le_mul_of_nonneg_left small hC.le)
    rw [hCδ] at hb
    have hn' : dist (y u) x < r := by linarith only [dist_triangle (y u) (y t) x,hb,ht]
    rw [← Real.dist_eq]
    exact hg' hn'
  have cont (u v : ℝ) (hu : 0 < u) : ContinuousOn (fun s => F (y s)) (Icc u v) :=
    fun s hs => (hd s (lt_of_lt_of_le hu hs.1)).continuousAt.continuousWithinAt
  have lo := hT (t-δ) (by linarith only [ht1])
  have hi := hT (t+δ) (by linarith only [ht1,hδ])
  rcases lt_or_gt_of_ne hn with hneg|hpos
  · obtain ⟨u,hu,hu'⟩ := exists_hasDerivAt_eq_slope (fun s => F (y s)) (fun s => G (y s))
      (sub_lt_self t hδ) (cont _ _ ht2) (fun s hs => hd s (ht2.trans hs.1))
    have hgu := (abs_lt.mp (near u hu.1.le (hu.2.le.trans (le_add_of_nonneg_right hδ.le)))).2
    have k : G (y u) < -η := by
      unfold η at *
      rw [abs_of_neg hneg] at hgu ⊢
      linarith only [hgu]
    rw [show t-(t-δ) = δ by ring] at hu'
    have g := (eq_div_iff hδ.ne').mp hu'
    unfold ε at hv lo
    linarith only [hv,lo,g,mul_lt_mul_of_pos_right k hδ,mul_pos he hδ]
  · obtain ⟨u,hu,hu'⟩ := exists_hasDerivAt_eq_slope (fun s => F (y s)) (fun s => G (y s))
      (lt_add_of_pos_right t hδ) (cont _ _ ht3) (fun s hs => hd s (ht3.trans hs.1))
    have hgu := (abs_lt.mp (near u ((sub_le_self t hδ.le).trans hu.1.le) hu.2.le)).1
    have k : η < G (y u) := by
      unfold η at *
      rw [abs_of_pos hpos] at hgu ⊢
      linarith only [hgu]
    rw [show t+δ-t = δ by ring] at hu'
    have g := (eq_div_iff hδ.ne').mp hu'
    unfold ε at hv hi
    linarith only [hv,hi,g,mul_lt_mul_of_pos_right k hδ,mul_pos he hδ]

theorem Wide.stat_min {b : ℝ} {y : ℝ → Pt} (a : Wide b y)
    {F G : Pt → ℝ} (hf : ∀ x ∈ omega4 y, ContinuousAt F x) (hg : Continuous G)
    (hd : ∀ t, 0 < t → HasDerivAt (fun u => F (y u)) (G (y t)) t)
    {x : Pt} (hx : x ∈ omega4 y) (hm : ∀ z ∈ omega4 y, F x ≤ F z) : G x = 0 := by
  have hn := a.stat_max (F:=fun x => -F x) (G:=fun x => -G x)
    (fun z hz => (hf z hz).neg) hg.neg (fun t ht => (hd t ht).neg)
    hx (fun z hz => neg_le_neg (hm z hz))
  exact neg_eq_zero.mp hn

variable {b : ℝ} {y : ℝ → Pt}
theorem Wide.hi (a : Wide b y) {f g} (h : Obs b f g) :
    ∃ x ∈ omega4 y, g x = 0 ∧ ∀ z ∈ omega4 y, f z ≤ f x := by
  obtain ⟨x,hx,hm⟩ := a.omega_compact.exists_isMaxOn a.omega_nonempty h.cont.1.continuousOn
  have hw : ∀ z ∈ omega4 y, f z ≤ f x := fun z hz => hm hz
  exact ⟨x,hx,a.stat_max (fun _ _ => h.cont.1.continuousAt) h.cont.2
    (fun t ht => h.der (a.deriv t ht)) hx hw,hw⟩

theorem Wide.lo (a : Wide b y) {f g} (h : Obs b f g) :
    ∃ x ∈ omega4 y, g x = 0 ∧ ∀ z ∈ omega4 y, f x ≤ f z := by
  obtain ⟨x,hx,hm⟩ := a.omega_compact.exists_isMinOn a.omega_nonempty h.cont.1.continuousOn
  have hw : ∀ z ∈ omega4 y, f x ≤ f z := fun z hz => hm hz
  exact ⟨x,hx,a.stat_min (fun _ _ => h.cont.1.continuousAt) h.cont.2
    (fun t ht => h.der (a.deriv t ht)) hx hw,hw⟩

theorem Wide.nx (a : Wide b y) : ∀ x ∈ omega4 y, 0 ≤ x 0 :=
  a.nnlim 0 (fun t ht => (a.xp t ht).le)
theorem Wide.ny (a : Wide b y) : ∀ x ∈ omega4 y, 0 ≤ x 1 := a.nnlim 1 a.yn
theorem Wide.nz (a : Wide b y) : ∀ x ∈ omega4 y, 0 ≤ x 2 := a.nnlim 2 a.zn
theorem Wide.nr (a : Wide b y) (x : Pt) (hx : x ∈ omega4 y) : 0 ≤ x 3 := by
  obtain ⟨z,hz,he,hm⟩ := a.lo (.coord 3)
  change ff * (z 1-z 3) = 0 at he
  have hh := sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_left ff_pos.ne')
  exact (a.ny z hz).trans (hh.le.trans (hm x hx))
theorem Wide.mass_nn (a : Wide b y) (x : Pt) (hx : x ∈ omega4 y) : 0 ≤ mass4 x := by
  unfold mass4
  linarith only [a.ny x hx,a.nz x hx,a.nr x hx]

/-- A trajectory-dependent power barrier on the entire parameter interval. -/
theorem Wide.face (a : Wide b y) {x : Pt} (hx : x ∈ omega4 y) (he : x 0 = 0) :
    gain b x = ell b := by
  obtain ⟨M,hM⟩ := a.omega_compact.bddAbove_image (mass_obs b).cont.1.continuousOn
  obtain ⟨H,hH⟩ := a.omega_compact.bddAbove_image (gain_cont b).neg.continuousOn
  obtain ⟨n,hn⟩ := exists_nat_gt H
  let L : Pt → ℝ := fun z => (dd+qw b)*(1-b+b*z 3)
  have hc : Continuous L := by unfold L; fun_prop
  obtain ⟨D,hD⟩ := a.omega_compact.bddAbove_image hc.continuousOn
  let C := ((n:ℝ)+1)*M^n*(max D 0)
  have hm0 : 0 ≤ M := (a.mass_nn x hx).trans (hM ⟨x,hx,rfl⟩)
  have hC : 0 ≤ C := mul_nonneg (by positivity) (le_max_right _ _)
  obtain ⟨z,hz,hs,hm⟩ := a.hi (((mass_obs b).pow (n+1)).sub ((Obs.coord 0).scale C))
  change (↑(n+1:ℕ):ℝ)*mass4 z^(n+1-1)*dmass b z-C*(z 0*gain b z) = 0 at hs
  rw [Nat.add_sub_cancel, Nat.cast_add, Nat.cast_one] at hs
  have mz := a.mass_nn z hz
  have lz : L z ≤ max D 0 := (show L z ≤ D from hD ⟨z,hz,rfl⟩).trans (le_max_left _ _)
  have rate : dmass b z ≤ max D 0*z 0-mass4 z := by
    have le := mul_le_mul_of_nonneg_right lz (a.nx z hz)
    unfold L dd at le
    unfold dmass mass4 fy dd ee ff
    linarith only [le,a.ny z hz,a.nz z hz,a.nr z hz,
      mul_nonneg (mul_nonneg (qw_pos a.hp a.hu.le).le (a.nz z hz)) (a.ny z hz)]
  have fac : 0 < (n:ℝ)+1 := by positivity
  have v := mul_le_mul_of_nonneg_left rate (mul_nonneg fac.le (pow_nonneg mz n))
  have u := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ mz
    (show mass4 z ≤ M from hM ⟨z,hz,rfl⟩) n)
    (mul_nonneg (mul_nonneg fac.le (le_max_right D 0)) (a.nx z hz))
  have gl : -(↑n:ℝ) ≤ gain b z := by
    have p : -gain b z ≤ H := hH ⟨z,hz,rfl⟩
    linarith
  have w := mul_le_mul_of_nonneg_left gl (mul_nonneg hC (a.nx z hz))
  have test : mass4 z^(n+1)-C*z 0 ≤ 0 := by
    apply nonpos_of_mul_nonpos_right _ fac
    rw [pow_succ]
    unfold C at hs w ⊢
    linarith only [hs,w,u,v]
  have mm : mass4 x^(n+1)-C*x 0 ≤ 0 := (hm x hx).trans test
  rw [he,mul_zero,sub_zero] at mm
  have zz : mass4 x = 0 := le_antisymm (le_of_not_gt fun h => (pow_pos h (n+1)).not_ge mm)
    (a.mass_nn x hx)
  unfold mass4 at zz
  have x1 : x 1 = 0 := by linarith only [zz,a.ny x hx,a.nz x hx,a.nr x hx]
  have x2 : x 2 = 0 := by linarith only [zz,a.ny x hx,a.nz x hx,a.nr x hx]
  have x3 : x 3 = 0 := by linarith only [zz,a.ny x hx,a.nz x hx,a.nr x hx]
  simp [gain,kon,he,x1,x2,x3]
theorem Wide.away {b : ℝ} {y : ℝ → Pt} (a : Wide b y) (x : Pt) (hx : x ∈ omega4 y) :
    0 < x 0 := by
  let W (z : Pt) := max (z 0) (gain b z)
  have hc : Continuous W := (continuous_apply 0).max (gain_cont b)
  obtain ⟨z,hz,hm⟩ := a.omega_compact.exists_isMinOn a.omega_nonempty hc.continuousOn
  have pos : 0 < W z := by
    rcases (a.nx z hz).eq_or_lt with he|hl
    · have hgain := a.face hz he.symm
      exact lt_of_lt_of_le ((ell_pos a.hp a.hu.le).trans_eq hgain.symm) (le_max_right _ _)
    · exact lt_of_lt_of_le hl (le_max_left _ _)
  have ev : ∀ᶠ t in atTop, W z/2 < W (y t) := by
    apply a.late (P:=fun u => W z/2 < W u)
    exact fun u hu => (hc.continuousAt (x:=u)).eventually
      (eventually_gt_nhds ((half_lt_self pos).trans_le (hm hu)))
  obtain ⟨T,ht⟩ := eventually_atTop.1 (ev.and (eventually_ge_atTop 0))
  have ht0 := (ht T le_rfl).2
  let L := min (y T 0) (W z/2)
  have hL : 0 < L := lt_min (a.xp T ht0) (half_pos pos)
  have low : ∀ᶠ t in atTop, L ≤ y t 0 := by
    filter_upwards [eventually_ge_atTop T] with t ht'
    apply scalar_floor (f:=fun u => y u 0)
      (((continuous_apply 0).comp_continuousOn a.cont).mono (Ici_subset_Ici.mpr ht0))
      (min_le_left _ _) _ t ht'
    intro u hu hi
    have hu0 := lt_of_le_of_lt ht0 hu
    have hh := (ht u hu.le).1
    have hgu : 0 < gain b (y u) := by
      rcases lt_max_iff.mp hh with t1|t2
      · exact False.elim (t1.not_ge ((show y u 0 < L from hi).le.trans (min_le_right _ _)))
      · exact (half_pos pos).trans t2
    exact ⟨_,hasDerivAt_pi.mp (a.deriv u hu0) 0,mul_pos (a.xp u hu0.le) hgu⟩
  exact hL.trans_le (mem_of_late hx
    (isClosed_le (continuous_const (y:=L)) (continuous_apply 0)) low)
end AGlob

namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture Set Filter Topology
set_option maxHeartbeats 1500000
variable {b : ℝ} {y : ℝ → Pt}

/-- Every bound on the second coordinate holds on the filtered coordinates. -/
theorem Wide.filters (a : Wide b y) {l h : ℝ} (bounds : ∀ x ∈ omega4 y, l ≤ x 1 ∧ x 1 ≤ h)
    (x : Pt) (hx : x ∈ omega4 y) :
    (l ≤ x 2 ∧ x 2 ≤ h) ∧ (l ≤ x 3 ∧ x 3 ≤ h) := by
  obtain ⟨z,hz,ez,mz⟩ := a.lo (.coord 2)
  obtain ⟨w,hw,ew,mw⟩ := a.hi (.coord 2)
  obtain ⟨r,hr,er,mr⟩ := a.lo (.coord 3)
  obtain ⟨s,hs,es,ms⟩ := a.hi (.coord 3)
  change ee*(z 1-z 2) = 0 at ez
  change ee*(w 1-w 2) = 0 at ew
  change ff*(r 1-r 3) = 0 at er
  change ff*(s 1-s 3) = 0 at es
  have p := sub_eq_zero.mp ((mul_eq_zero.mp ez).resolve_left ee_pos.ne')
  have q := sub_eq_zero.mp ((mul_eq_zero.mp ew).resolve_left ee_pos.ne')
  have u := sub_eq_zero.mp ((mul_eq_zero.mp er).resolve_left ff_pos.ne')
  have v := sub_eq_zero.mp ((mul_eq_zero.mp es).resolve_left ff_pos.ne')
  exact ⟨⟨(bounds z hz).1.trans (p.le.trans (mz x hx)),(mw x hx).trans (q.ge.trans (bounds w hw).2)⟩,
    ⟨(bounds r hr).1.trans (u.le.trans (mr x hx)),(ms x hx).trans (v.ge.trans (bounds s hs).2)⟩⟩

theorem Wide.reversed (a : Wide b y) {l h : ℝ}
    (bounds : ∀ x ∈ omega4 y, l ≤ x 1 ∧ x 1 ≤ h) (x : Pt) (hx : x ∈ omega4 y) :
    (h ≤ 1 → 1 ≤ x 0) ∧ (1 ≤ l → x 0 ≤ 1) := by
  have hp := pw_pos a.hp
  have hq := qw_pos a.hp a.hu.le
  constructor
  · intro hh
    obtain ⟨z,hz,ez,mz⟩ := a.lo (.coord 0)
    change z 0 * gain b z = 0 at ez
    have e := (mul_eq_zero.mp ez).resolve_left (a.away z hz).ne'
    obtain ⟨⟨_,u⟩,⟨_,v⟩⟩ := a.filters bounds z hz
    have g : kon z ≤ 1+kk+mm := by
      unfold kon
      linarith only [u,hh,mul_le_mul_of_nonneg_left ((bounds z hz).2.trans hh) kk_pos.le,
        mul_le_mul_of_nonneg_left (v.trans hh) mm_pos.le]
    apply le_trans _ (mz x hx)
    apply le_of_mul_le_mul_left _ hp
    unfold gain ell at e
    linarith only [e,mul_le_mul_of_nonneg_left g hq.le]
  · intro ll
    obtain ⟨z,hz,ez,mz⟩ := a.hi (.coord 0)
    change z 0 * gain b z = 0 at ez
    have e := (mul_eq_zero.mp ez).resolve_left (a.away z hz).ne'
    obtain ⟨⟨u,_⟩,⟨v,_⟩⟩ := a.filters bounds z hz
    have g : 1+kk+mm ≤ kon z := by
      unfold kon
      linarith only [u,ll,mul_le_mul_of_nonneg_left (ll.trans (bounds z hz).1) kk_pos.le,
        mul_le_mul_of_nonneg_left (ll.trans v) mm_pos.le]
    apply le_trans (mz x hx)
    apply le_of_mul_le_mul_left _ hp
    unfold gain ell at e
    linarith only [e,mul_le_mul_of_nonneg_left g hq.le]

/-- At stationary extrema of Y the input 1-b+bR pulls strictly toward
    the equilibrium level unless Y itself is one. -/
theorem Wide.crossing (a : Wide b y) (nt : ¬ Tendsto y atTop (𝓝 unit4)) :
    ∃ z ∈ omega4 y, ∃ w ∈ omega4 y, 0 < z 1 ∧ z 1 < 1 ∧ 1 < w 1 ∧
      fy b z = 0 ∧ fy b w = 0 ∧ ∀ x ∈ omega4 y, z 1 ≤ x 1 ∧ x 1 ≤ w 1 := by
  obtain ⟨z,hz,ez,mz⟩ := a.lo (.coord 1)
  obtain ⟨w,hw,ew,mw⟩ := a.hi (.coord 1)
  have bd : ∀ x ∈ omega4 y, z 1 ≤ x 1 ∧ x 1 ≤ w 1 := fun x hx => ⟨mz x hx,mw x hx⟩
  have neq (p : 1 ≤ z 1) (q : w 1 ≤ 1) : False := by
    apply nt
    apply a.lim_of_only
    intro x hx
    obtain ⟨⟨s,t⟩,⟨u,v⟩⟩ := a.filters bd x hx
    have r := a.reversed bd x hx
    funext i
    fin_cases i
    · exact le_antisymm (r.2 p) (r.1 q)
    · exact le_antisymm ((mw x hx).trans q) (p.trans (mz x hx))
    · exact le_antisymm (t.trans q) (p.trans s)
    · exact le_antisymm (v.trans q) (p.trans u)
  have qp := qw_pos a.hp a.hu.le
  have dp := add_pos dd_pos qp
  have drive (x : Pt) (hx : x ∈ omega4 y) : 0 < 1-b+b*x 3 :=
    add_pos_of_pos_of_nonneg (sub_pos.mpr a.hu) (mul_nonneg a.hp.le (a.nr x hx))
  change fy b z = 0 at ez
  change fy b w = 0 at ew
  refine ⟨z,hz,w,hw,?_,?_,?_,ez,ew,bd⟩
  · rcases (a.ny z hz).eq_or_lt with e|e
    · unfold fy at ez
      rw [← e,mul_zero,sub_zero] at ez
      exact False.elim ((mul_pos (mul_pos dp (a.away z hz)) (drive z hz)).ne' ez)
    · exact e
  · by_contra! p
    have gt : 1 < w 1 := lt_of_not_ge (neq p)
    obtain ⟨⟨u,_⟩,⟨_,v⟩⟩ := a.filters bd w hw
    have hr : 1-b+b*w 3 < w 1 := by
      linarith only [mul_le_mul_of_nonneg_left v a.hp.le,
        mul_pos (sub_pos.mpr a.hu) (sub_pos.mpr gt)]
    have hi := mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left ((a.reversed bd w hw).2 p) dp.le) (drive w hw).le
    have lo := mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (p.trans u) qp.le) (a.ny w hw)
    unfold fy at ew
    linarith only [ew,hi,lo,mul_lt_mul_of_pos_left hr dp]
  · by_contra! q
    have lt : z 1 < 1 := lt_of_not_ge (fun p => neq p q)
    obtain ⟨⟨_,u⟩,⟨v,_⟩⟩ := a.filters bd z hz
    have hr : z 1 < 1-b+b*z 3 := by
      linarith only [mul_le_mul_of_nonneg_left v a.hp.le,
        mul_pos (sub_pos.mpr a.hu) (sub_pos.mpr lt)]
    have hi := mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left ((a.reversed bd z hz).1 q) dp.le) (drive z hz).le
    have lo := mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (u.trans q) qp.le) (a.ny z hz)
    unfold fy at ez
    linarith only [ez,hi,lo,mul_lt_mul_of_pos_left hr dp]
end AGlob

namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 1500000
variable {b : ℝ} {y : ℝ → Pt}

/-- Minimize F - εG on the limiting set, where G and H are the first
    and second derivatives along solutions. This avoids an extension
    theorem for backward solutions in the formal minimum argument. -/
theorem Wide.second (a : Wide b y) {F G H : Pt → ℝ}
    (fg : Obs b F G) (hg : Continuous H)
    (der : ∀ t, 0 < t → HasDerivAt (fun s => G (y s)) (H (y t)) t) :
    ∃ z ∈ omega4 y, G z = 0 ∧ 0 ≤ H z ∧ ∀ x ∈ omega4 y, F z ≤ F x := by
  obtain ⟨x,hx,gx,mx⟩ := a.lo fg
  have shift (ε : ℝ) (hp : 0 < ε) : ∃ w ∈ omega4 y, 0 ≤ H w ∧ F w-ε*G w ≤ F x := by
    have hc : Continuous (fun z => F z-ε*G z) := fg.cont.1.sub (continuous_const.mul fg.cont.2)
    obtain ⟨w,hw,mw⟩ := a.omega_compact.exists_isMinOn a.omega_nonempty hc.continuousOn
    have he := a.stat_min (F:=fun z => F z-ε*G z) (G:=fun z => G z-ε*H z)
      (fun _ _ => hc.continuousAt) (fg.cont.2.sub (continuous_const.mul hg))
      (fun t ht => (fg.der (a.deriv t ht)).sub ((der t ht).const_mul ε))
      hw (fun _ h => mw h)
    have h : F w-ε*G w ≤ F x-ε*G x := mw hx
    rw [gx,mul_zero,sub_zero] at h
    refine ⟨w,hw,?_,h⟩
    have gw : 0 ≤ G w := nonneg_of_mul_nonneg_right (by linarith only [h,mx w hw]) hp
    exact nonneg_of_mul_nonneg_right (by linarith only [he,gw]) hp
  obtain ⟨w,hw,wh,_⟩ := shift 1 zero_lt_one
  have cp := a.omega_compact.inter_right (isClosed_le (continuous_const (y:=(0:ℝ))) hg)
  obtain ⟨z,hz,mz⟩ := cp.exists_isMinOn ⟨w,hw,wh⟩ fg.cont.1.continuousOn
  have l : F z ≤ F x := by
    by_contra! p
    obtain ⟨C,hC⟩ := a.omega_compact.bddAbove_image fg.cont.2.continuousOn
    let ε := (F z-F x)/(max C 0+1)
    have den : 0 < max C 0 + 1 := by positivity
    have ep : 0 < ε := div_pos (sub_pos.mpr p) den
    obtain ⟨r,hr,rh,fr⟩ := shift ε ep
    have eg : G r < max C 0 + 1 := lt_of_le_of_lt
      ((show G r ≤ C from hC ⟨r,hr,rfl⟩).trans (le_max_left _ _)) (lt_add_one _)
    have lz : F z ≤ F r := mz ⟨hr,rh⟩
    have eq : ε*(max C 0+1) = F z-F x := div_mul_cancel₀ _ den.ne'
    linarith only [fr,eq,lz,mul_lt_mul_of_pos_left eg ep]
  have low : ∀ u ∈ omega4 y, F z ≤ F u := fun u hu => l.trans (mx u hu)
  exact ⟨z,hz.1,a.stat_min (fun _ _ => fg.cont.1.continuousAt) fg.cont.2
    (fun t ht => fg.der (a.deriv t ht)) hz.1 low,hz.2,low⟩

noncomputable def accel (b : ℝ) (z : Pt) :=
  ((dd+qw b)*flow b z 0*(1-b+b*z 3)+(dd+qw b)*z 0*(b*flow b z 3)) -
  (qw b*flow b z 2*z 1+(dd+qw b*z 2)*flow b z 1)

theorem Wide.minimum (a : Wide b y) (nt : ¬ Tendsto y atTop (𝓝 unit4)) :
    ∃ z ∈ omega4 y, 0 < z 1 ∧ z 1 < 1 ∧ fy b z = 0 ∧ 0 ≤ accel b z ∧
      z 1 ≤ z 2 ∧ z 1 ≤ z 3 ∧ ∀ x ∈ omega4 y, z 1 ≤ x 1 := by
  have hc : Continuous (accel b) := by
    have hf := flow_cont b
    unfold accel
    fun_prop
  have hd (t : ℝ) (ht : 0 < t) :
      HasDerivAt (fun s => fy b (y s)) (accel b (y t)) t := by
    have d := hasDerivAt_pi.mp (a.deriv t ht)
    exact (((d 0).const_mul (dd+qw b)).fun_mul (((d 3).const_mul b).const_add (1-b))).sub
      ((((d 2).const_mul (qw b)).const_add dd).fun_mul (d 1))
  obtain ⟨z,hz,ez,az,mz⟩ := a.second (.coord 1) hc hd
  obtain ⟨u,hu,v,_,pu,lu,_,_,_,bd⟩ := a.crossing nt
  have eq := le_antisymm (mz u hu) (bd z hz).1
  have fr := a.filters bd z hz
  exact ⟨z,hz,pu.trans_eq eq.symm,eq.trans_lt lu,ez,az,
    eq.le.trans fr.1.1,eq.le.trans fr.2.1,mz⟩
end AGlob

namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 2600000

/-- Polynomial form of the minimum-section test.
    r = Y, Z = q times the normalized third coordinate, J = 1-b+bR.
    The input condition is the second derivative divided by r and
    multiplied by J. -/
theorem section_test {r Z J b G : ℝ} (hr : 0 < r) (hz : 0 ≤ Z)
    (hj : 0 < J) (hl : 1-b+b*r ≤ J) (hg : G ≤ 1-Z)
    (hy : 0 < qw b)
    (ha : 0 ≤ (dd+Z)*(J*G + ff*(1-b+b*r-J)) + ee*(Z-qw b*r)*J) :
    Z < 1.4 ∧ (ff-1)*J ≤ ff*(1-b+b*r) := by
  have dp := add_pos_of_pos_of_nonneg dd_pos hz
  have ep := mul_pos ee_pos (mul_pos hy hr)
  have reduced : 0 ≤ (dd+Z)*(J*(1-Z)+ff*(1-b+b*r-J))+ee*Z*J := by
    linarith only [ha,mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hg hj.le) dp.le,
      mul_pos ep hj]
  constructor
  · have u : 0 ≤ (dd+Z)*(1-Z)+ee*Z := by
      apply nonneg_of_mul_nonneg_right _ hj
      linarith only [reduced,mul_nonneg (mul_pos dp ff_pos).le (sub_nonneg.mpr hl)]
    unfold dd ee at u
    by_contra! h
    linarith only [u,h,sq_nonneg (Z-1.4)]
  · have v : ee*Z ≤ (dd+Z)*Z := by
      unfold ee dd
      linarith only [hz,sq_nonneg Z]
    apply le_of_mul_le_mul_left _ dp
    linarith only [reduced,mul_le_mul_of_nonneg_right v hj.le]

theorem minimum_bounds {b : ℝ} {y : ℝ → Pt} (a : Wide b y) (nt : ¬ Tendsto y atTop (𝓝 unit4)) :
    ∃ z ∈ omega4 y, 0 < z 1 ∧ z 1 < 1 ∧ fy b z = 0 ∧ 0 ≤ accel b z ∧
      z 1 ≤ z 2 ∧ z 1 ≤ z 3 ∧ qw b*z 2 < 1.4 ∧
      (ff-1)*(1-b+b*z 3) ≤ ff*(1-b+b*z 1) ∧ ∀ x ∈ omega4 y, z 1 ≤ x 1 := by
  obtain ⟨z,hz,hp,lt,hs,ha,h2,h3,hm⟩ := a.minimum nt
  have q := qw_pos a.hp a.hu.le
  have zj := mul_nonneg q.le (a.nz z hz)
  have hj : 0 < 1-b+b*z 3 :=
    add_pos_of_pos_of_nonneg (sub_pos.mpr a.hu) (mul_nonneg a.hp.le (a.nr z hz))
  have hg : gain b z ≤ 1-qw b*z 2 := by
    unfold gain kon
    linarith only [ell_le a.hp.le a.hu.le,mul_nonneg (pw_pos a.hp).le (a.nx z hz),
      mul_nonneg q.le (mul_nonneg kk_pos.le hp.le),
      mul_nonneg q.le (mul_nonneg mm_pos.le (a.nr z hz))]
  have hl : 1-b+b*z 1 ≤ 1-b+b*z 3 := by
    linarith only [mul_le_mul_of_nonneg_left h3 a.hp.le]
  have aa : 0 ≤ (dd+qw b*z 2)*((1-b+b*z 3)*gain b z + ff*(1-b+b*z 1-(1-b+b*z 3))) +
      ee*(qw b*z 2-qw b*z 1)*(1-b+b*z 3) := by
    apply nonneg_of_mul_nonneg_right _ hp
    have e := mul_nonneg ha hj.le
    change 0 ≤ (((dd+qw b)*(z 0*gain b z)*(1-b+b*z 3)+(dd+qw b)*z 0*(b*(ff*(z 1-z 3)))) -
      (qw b*(ee*(z 1-z 2))*z 1+(dd+qw b*z 2)*fy b z))*(1-b+b*z 3) at e
    rw [hs] at e
    unfold fy at hs
    linear_combination e + ((1-b+b*z 3)*gain b z + b*ff*(z 1-z 3))*hs
  obtain ⟨l,r⟩ := section_test hp zj hj hl hg q aa
  exact ⟨z,hz,hp,lt,hs,ha,h2,h3,l,r,hm⟩
end AGlob

namespace AGlob
open Filter Set Topology
set_option maxHeartbeats 1800000
variable {b : ℝ} {y : ℝ → Pt}

theorem left_sign {f : ℝ → ℝ} {s t d : ℝ} (st : s < t)
    (h : ∀ u ∈ Icc s t, f u ≤ f t) (hd : HasDerivAt f d t) : 0 ≤ d := by
  apply ge_of_tendsto (hasDerivAt_iff_tendsto_slope_left_right.mp hd).1
  have l : ∀ᶠ u in 𝓝[<] t, u < t := self_mem_nhdsWithin
  have r : ∀ᶠ u in 𝓝[<] t, s < u :=
    eventually_nhdsWithin_of_eventually_nhds (Ioi_mem_nhds st)
  filter_upwards [l,r] with u hu hv
  rw [slope_comm,slope_def_field]
  exact div_nonneg (sub_nonneg.mpr (h u ⟨hv.le,hu.le⟩)) (sub_nonneg.mpr hu.le)
end AGlob

namespace AGlob
open Filter Set Topology
variable {b : ℝ} {y : ℝ → Pt}

theorem Wide.filter_floor (a : Wide b y) {m : ℝ}
    (floorY : ∀ z ∈ omega4 y, m ≤ z 1) (x : Pt) (hx : x ∈ omega4 y) :
    m + (ee/ff)*(x 3-m) ≤ x 2 := by
  obtain ⟨z,hz,he,hm⟩ := a.lo ((Obs.coord 2).sub ((Obs.coord 3).scale (ee/ff)))
  change ee*(z 1-z 2)-ee/ff*(ff*(z 1-z 3)) = 0 at he
  have cmp : z 2-ee/ff*z 3 ≤ x 2-ee/ff*x 3 := hm x hx
  obtain ⟨w,hw,eqw,mw⟩ := a.lo (.coord 3)
  change ff*(w 1-w 3) = 0 at eqw
  have eq := sub_eq_zero.mp ((mul_eq_zero.mp eqw).resolve_left ff_pos.ne')
  have low := (floorY w hw).trans (eq.le.trans (mw z hz))
  unfold ee ff at he cmp ⊢
  linarith only [he,cmp,low]
end AGlob

namespace AGlob
open Filter Set Topology
noncomputable section
variable {b : ℝ} {y : ℝ → Pt}

theorem Wide.physical_flux (a : Wide b y) (x : Pt) :
    gg*(pw b*x 0)*physW b x - (dd+qw b*x 2)*(qw b*x 1) = qw b*fy b x := by
  unfold physW shiftQ fy
  rw [← mul_assoc gg, pq_rel a.hp.le]
  have bp := a.hp
  field_simp
end
end AGlob

namespace AGlob
noncomputable section
set_option maxHeartbeats 3200000
def testMin (Y Z h A s t : ℝ) :=
  let L := Y+h
  let v := L+A
  let P := 1+kk+mm+(1+(dd-h)*h/(L*v))/gg
  let U := (dd+Z)*Y/(gg*L)
  let V := s*(1-ee/(dd+Z)+Y/(gg*L))+t*mm*L
  (V-P)*(1+A*t)+t*(ff-U)

theorem exclusion_aux {Y Z h A s t p X G : ℝ}
    (l : 0 < Y+h) (ap : 0 < A) (dp : 0 < dd+Z)
    (ez : Z = Y+A*s)
    (ep : gg*p*(Y+h+A) = (Y+A)*(dd+Y+A))
    (ex : gg*X*((Y+h)*(1+A*t)) = (dd+Z)*Y)
    (eg : G = p+(Y+A)*(1+kk+mm)-X-(kk*Y+Z+mm*((Y+h)*(1+A*t)-h)))
    (ha : 0 ≤ (dd+Z)*(((Y+h)*(1+A*t))*G+ff*(Y+h-(Y+h)*(1+A*t))) +
      ee*(Z-Y)*((Y+h)*(1+A*t))) : testMin Y Z h A s t ≤ 0 := by
  have v := add_pos l ap
  have g := gg_pos
  have identity : A*(dd+Z)*(Y+h)*testMin Y Z h A s t =
      -((dd+Z)*(((Y+h)*(1+A*t))*G+ff*(Y+h-(Y+h)*(1+A*t))) +
      ee*(Z-Y)*((Y+h)*(1+A*t))) := by
    rw [eg]
    subst Z
    unfold testMin
    dsimp only
    field_simp
    linear_combination (dd+(Y+A*s))*(Y+h)*(1+A*t)*ep - (dd+(Y+A*s))*(Y+h+A)*ex
  apply le_of_mul_le_mul_left _ (mul_pos (mul_pos ap dp) l)
  rw [identity,mul_zero]
  exact neg_nonpos.mpr ha

theorem Wide.trough_safe {b : ℝ} {y : ℝ → Pt} (a : Wide b y)
    {z : Pt} (hz : z ∈ omega4 y) {A s t : ℝ}
    (ap : 0 < A) (hp : 0 < z 1)
    (ey : qw b*z 1 = qw b-A) (ez : qw b*z 2 = qw b+A*(s-1))
    (ew : physW b z = (qw b*z 1+shiftQ b)*(1+A*t))
    (flux : gg*(pw b*z 0)*physW b z = (dd+qw b*z 2)*(qw b*z 1))
    (ha : 0 ≤ accel b z) :
    testMin (qw b*z 1) (qw b*z 2) (shiftQ b) A s t ≤ 0 := by
  have q := qw_pos a.hp a.hu.le
  have bp := a.hp
  have h : 0 < shiftQ b := mul_pos (sub_pos.mpr a.hu) (div_pos q bp)
  have hs : fy b z = 0 := by
    have e := a.physical_flux z
    rw [flux,sub_self] at e
    exact (mul_eq_zero.mp e.symm).resolve_left q.ne'
  have hj : 0 < 1-b+b*z 3 :=
    add_pos_of_pos_of_nonneg (sub_pos.mpr a.hu) (mul_nonneg bp.le (a.nr z hz))
  have aa : 0 ≤ (dd+qw b*z 2)*((1-b+b*z 3)*gain b z + ff*(1-b+b*z 1-(1-b+b*z 3))) +
      ee*(qw b*z 2-qw b*z 1)*(1-b+b*z 3) := by
    apply nonneg_of_mul_nonneg_right _ hp
    have e := mul_nonneg ha hj.le
    change 0 ≤ (((dd+qw b)*(z 0*gain b z)*(1-b+b*z 3)+(dd+qw b)*z 0*(b*(ff*(z 1-z 3)))) -
      (qw b*(ee*(z 1-z 2))*z 1+(dd+qw b*z 2)*fy b z))*(1-b+b*z 3) at e
    rw [hs] at e
    unfold fy at hs
    linear_combination e + ((1-b+b*z 3)*gain b z + b*ff*(z 1-z 3))*hs
  apply exclusion_aux (p:=pw b) (X:=pw b*z 0) (G:=gain b z)
    (add_pos (mul_pos q hp) h) ap (add_pos_of_pos_of_nonneg dd_pos (mul_nonneg q.le (a.nz z hz)))
  · linarith only [ey,ez]
  · have eq : qw b*z 1+shiftQ b+A = qw b/b := by
      rw [ey]; unfold shiftQ; field_simp; ring
    rw [eq,pq_rel bp.le,ey]
    field_simp
    ring
  · rw [← ew]; exact flux
  · rw [← ew]
    unfold gain ell kon physW
    linear_combination -(1+kk+mm)*ey
  · have w : physW b z = qw b/b*(1-b+b*z 3) := by
      unfold physW shiftQ; field_simp
    have u : qw b*z 1+shiftQ b = qw b/b*(1-b+b*z 1) := by
      unfold shiftQ; field_simp; ring
    rw [← ew,w,u]
    linear_combination (qw b/b)*aa
end
end AGlob

namespace AGlob
open Filter Set Topology
variable {b : ℝ} {y : ℝ → Pt}
theorem Wide.unit_cap (a : Wide b y) (x : Pt) (hx : x ∈ omega4 y) :
    pw b*x 0 ≤ 1 := by
  obtain ⟨z,hz,he,hm⟩ := a.hi (.coord 0)
  apply le_trans (mul_le_mul_of_nonneg_left (hm x hx) (pw_pos a.hp).le)
  change z 0 * gain b z = 0 at he
  rcases mul_eq_zero.mp he with h|h
  · rw [h,mul_zero]; norm_num
  have n : 0 ≤ kon z := add_nonneg
    (add_nonneg (mul_nonneg kk_pos.le (a.ny z hz)) (a.nz z hz))
    (mul_nonneg mm_pos.le (a.nr z hz))
  unfold gain at h
  linarith only [h,ell_le a.hp.le a.hu.le,mul_nonneg (qw_pos a.hp a.hu.le).le n]

theorem Wide.W_lower (a : Wide b y) (x : Pt) (hx : x ∈ omega4 y) :
    qw b*x 1 ≤ 1.65*physW b x := by
  obtain ⟨z,hz,he,hm⟩ := a.hi ((Obs.coord 1).sub ((Obs.coord 3).scale 1.65))
  change fy b z - 1.65*(ff*(z 1-z 3)) = 0 at he
  have q := qw_pos a.hp a.hu.le
  have h : 0 ≤ shiftQ b := (mul_pos (sub_pos.mpr a.hu) (div_pos q a.hp)).le
  have w : 0 ≤ physW b z := add_nonneg h (mul_nonneg q.le (a.nr z hz))
  have g := mul_le_mul_of_nonneg_left (a.unit_cap z hz) (mul_nonneg gg_pos.le w)
  have f := a.physical_flux z
  have n := mul_nonneg (mul_nonneg q.le (a.nz z hz)) (mul_nonneg q.le (a.ny z hz))
  have d : dd*(qw b*z 1)+1.65*ff*(qw b*z 1-physW b z) ≤ gg*physW b z := by
    have e : physW b z = shiftQ b + qw b*z 3 := rfl
    linarith only [g,f,n,congrArg (fun u : ℝ => qw b*u) he,
      mul_nonneg ff_pos.le h,congrArg (fun u : ℝ => ff*u) e]
  have low : qw b*z 1 ≤ 1.65*physW b z := by
    unfold gg dd ff at d
    linarith only [d,w]
  have m : x 1-1.65*x 3 ≤ z 1-1.65*z 3 := hm x hx
  unfold physW at low ⊢
  linarith only [low,mul_le_mul_of_nonneg_left m q.le]

theorem Wide.Z_lower (a : Wide b y) (x : Pt) (hx : x ∈ omega4 y) :
    0.31*(physW b x-shiftQ b)-1.75*shiftQ b ≤ qw b*x 2 := by
  obtain ⟨z,hz,he,hm⟩ := a.lo ((Obs.coord 2).sub ((Obs.coord 3).scale 0.31))
  change ee*(z 1-z 2)-0.31*(ff*(z 1-z 3)) = 0 at he
  have m : z 2-0.31*z 3 ≤ x 2-0.31*x 3 := hm x hx
  have q := qw_pos a.hp a.hu.le
  have h : 0 ≤ shiftQ b := (mul_pos (sub_pos.mpr a.hu) (div_pos q a.hp)).le
  have d := a.W_lower z hz
  unfold physW at d ⊢
  unfold ee ff at he
  linarith only [mul_le_mul_of_nonneg_left m q.le,h,d,mul_nonneg q.le (a.nr z hz),
    congrArg (fun u : ℝ => qw b*u) he]
end AGlob

namespace AGlob
open Set
set_option maxHeartbeats 1600000

theorem max_start {f : ℝ → ℝ} {s t C : ℝ} (st : s ≤ t)
    (cf : ContinuousOn f (Icc s t)) (fs : f s ≤ C)
    (dec : ∀ u ∈ Icc s t, C < f u → ∃ d, HasDerivAt f d u ∧ d < 0) :
    ∀ u ∈ Icc s t, f u ≤ C := by
  obtain ⟨v,hv,m⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr st) cf
  intro u hu
  apply (m hu).trans
  by_contra! h
  obtain ⟨d,hd,neg⟩ := dec v hv h
  have sv := hv.1.lt_of_ne (by rintro rfl; exact h.not_ge fs)
  exact neg.not_ge (left_sign (f:=f) sv (fun w hw => m ⟨hw.1,hw.2.trans hv.2⟩) hd)

theorem transit {U Z : ℝ → ℝ} {s t u₀ : ℝ}
    (st : s ≤ t) (p : 0 ≤ u₀) (c : u₀ < 1)
    (us : U s ≤ u₀) (zs : Z s ≤ 1.4)
    (du : ∀ v ∈ Icc s t, 0 < U v ∧ ∃ d, HasDerivAt U d v ∧ d ≤ U v*(1-U v-Z v))
    (dz : ∀ v ∈ Icc s t, ∃ d, HasDerivAt Z d v ∧ d ≤ ee*(1/8-Z v))
    (high : 1/8 < Z t) :
    U t*(Z t-1/8)*(1-u₀) ≤ u₀*(1.4-1/8)*(1-U t) ∧
    (u₀ < U t → U t+Z t ≤ 1) := by
  have cu : ContinuousOn U (Icc s t) := by
    intro v hv
    obtain ⟨d,h,_⟩ := (du v hv).2
    exact h.continuousAt.continuousWithinAt
  have cz : ContinuousOn Z (Icc s t) := by
    intro v hv
    obtain ⟨d,h,_⟩ := dz v hv
    exact h.continuousAt.continuousWithinAt
  have back (v : ℝ) (hv : v ∈ Icc s t) : Z t ≤ Z v := by
    have B := max_start hv.2 (cz.mono (Icc_subset_Icc hv.1 le_rfl))
      (le_max_left (Z v) (1/8)) (by
        intro w hw h
        obtain ⟨d,hd,e⟩ := dz w ⟨hv.1.trans hw.1,hw.2⟩
        exact ⟨d,hd,e.trans_lt (mul_neg_of_pos_of_neg ee_pos
          (sub_neg.mpr ((le_max_right _ _).trans_lt h)))⟩)
    exact (le_max_iff.mp (B t (right_mem_Icc.mpr hv.2))).resolve_right high.not_ge
  have cap := max_start st cu (us.trans (le_max_left u₀ (1-Z t))) (by
    intro v hv h
    obtain ⟨pos,d,hd,e⟩ := du v hv
    exact ⟨d,hd,e.trans_lt (mul_neg_of_pos_of_neg pos (by
      linarith only [back v hv,(le_max_right _ _).trans_lt h]))⟩)
  have last := right_mem_Icc.mpr st
  refine ⟨?_,fun h => by
    have m := (le_max_iff.mp (cap t last)).resolve_left h.not_ge
    linarith only [m]⟩
  let k := u₀*(1.4-1/8)
  let F := fun v => U v*((Z v-1/8)*(1-u₀)+k)
  have cf : ContinuousOn F (Icc s t) :=
    cu.mul (((cz.sub continuousOn_const).mul continuousOn_const).add continuousOn_const)
  have fs : F s ≤ k := by
    unfold F k
    linarith only [mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right zs
      (sub_nonneg.mpr c.le)) (du s (left_mem_Icc.mpr st)).1.le,us]
  have bd := max_start st cf fs (by
    intro v hv h
    obtain ⟨pos,d,hd,e⟩ := du v hv
    obtain ⟨j,hj,f⟩ := dz v hv
    refine ⟨_,hd.mul (((hj.sub_const _).mul_const _).add_const _),?_⟩
    have z := high.trans_le (back v hv)
    have D := mul_pos (sub_pos.mpr z) (sub_pos.mpr c)
    have K : 0 ≤ k := mul_nonneg p (by norm_num)
    have d1 := mul_le_mul_of_nonneg_right (e.trans (mul_le_mul_of_nonneg_left
      (sub_le_self _ (by linarith only [z] : 0 ≤ Z v)) pos.le)) (add_nonneg D.le K)
    have d2 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right f
      (sub_nonneg.mpr c.le)) pos.le
    have d3 := mul_pos pos (sub_pos.mpr h)
    unfold F at d3
    unfold ee at d2
    linarith only [d1,d2,d3,mul_pos pos D])
  have e := bd t last
  unfold F k at e
  linarith only [e]
end AGlob
namespace AGlob
open Set
variable {b : ℝ} {y : ℝ → Pt}
noncomputable def initialCap (b : ℝ) := 0.355*0.09/(0.09+shiftQ b)

theorem Wide.initial_bound (a : Wide b y) {x : Pt} (hx : x ∈ omega4 y)
    (lo : qw b*x 1 ≤ 0.09) (hp : 0 < x 1) (hs : fy b x = 0)
    (hr : x 1 ≤ x 3) (hz : qw b*x 2 < 1.4) :
    pw b*x 0 < initialCap b := by
  have q := qw_pos a.hp a.hu.le
  have h : 0 < shiftQ b := mul_pos (sub_pos.mpr a.hu) (div_pos q a.hp)
  have f := a.physical_flux x
  rw [hs,mul_zero] at f
  have z : dd+qw b*x 2 < gg*0.355 := by
    unfold gg dd ff
    linarith only [hz]
  have w : shiftQ b+qw b*x 1 ≤ physW b x :=
    add_le_add_right (mul_le_mul_of_nonneg_left hr q.le) _
  have m : pw b*x 0*(shiftQ b+qw b*x 1) < 0.355*(qw b*x 1) := by
    apply (mul_lt_mul_iff_right₀ gg_pos).mp
    linarith only [f,mul_lt_mul_of_pos_right z (mul_pos q hp),
      mul_le_mul_of_nonneg_left w (mul_nonneg gg_pos.le (mul_nonneg (pw_pos a.hp).le (a.nx x hx)))]
  apply (lt_div_iff₀ (by linarith : 0 < 0.09+shiftQ b)).mpr
  apply (mul_lt_mul_iff_right₀ (add_pos h (mul_pos q hp))).mp
  linarith only [mul_lt_mul_of_pos_right m (show 0 < 0.09+shiftQ b by linarith),
    mul_le_mul_of_nonneg_left lo h.le]

theorem Wide.transit_bounds (a : Wide b y) {s t : ℝ} (ps : 0 < s) (st : s ≤ t)
    (nr : ∀ v ∈ Icc s t, 0 ≤ y v 3) (us : pw b*y s 0 ≤ initialCap b) (zs : qw b*y s 2 ≤ 1.4)
    (low : ∀ v ∈ Icc s t, qw b*y v 1 ≤ 1/8) (high : 1/8 < qw b*y t 2) :
    pw b*y t 0*(qw b*y t 2-1/8)*(1-initialCap b) ≤
      initialCap b*(1.4-1/8)*(1-pw b*y t 0) ∧
    (initialCap b < pw b*y t 0 → pw b*y t 0+qw b*y t 2 ≤ 1) := by
  have q := qw_pos a.hp a.hu.le
  have h : 0 < shiftQ b := mul_pos (sub_pos.mpr a.hu) (div_pos q a.hp)
  have p := pw_pos a.hp
  have L : 0 < 0.09+shiftQ b := by linarith
  apply transit (U:=fun v => pw b*y v 0) (Z:=fun v => qw b*y v 2)
    st (div_nonneg (by norm_num) L.le) ((div_lt_iff₀ L).mpr (by linarith)) us zs _ _ high
  · intro v hv
    have tv := ps.trans_le hv.1
    have xp := mul_pos p (a.xp v tv.le)
    refine ⟨xp,_,(hasDerivAt_pi.mp (a.deriv v tv) 0).const_mul (pw b),?_⟩
    change pw b*(y v 0*gain b (y v)) ≤ _
    rw [← mul_assoc]
    apply mul_le_mul_of_nonneg_left _ xp.le
    unfold gain kon
    have r : 0 ≤ y v 3 := by
      exact nr v hv
    linarith only [ell_le a.hp.le a.hu.le,mul_nonneg q.le (mul_nonneg kk_pos.le (a.yn v tv.le)),
      mul_nonneg q.le (mul_nonneg mm_pos.le r)]
  · intro v hv
    refine ⟨_,(hasDerivAt_pi.mp (a.deriv v (ps.trans_le hv.1)) 2).const_mul (qw b),?_⟩
    change qw b*(ee*(y v 1-y v 2)) ≤ _
    linarith only [mul_le_mul_of_nonneg_left (low v hv) ee_pos.le]
end AGlob

namespace AGlob
open Filter Set Topology
set_option maxHeartbeats 1800000
variable {b : ℝ} {y : ℝ → Pt}

theorem Wide.first_segment (a : Wide b y) {s t L : ℝ} (ps : 0 < s) (st : s ≤ t)
    (lo : y s 1 < L) (hi : L < y t 1) :
    ∃ r ∈ Icc s t, y r 1 = L ∧ 0 ≤ fy b (y r) ∧ (∀ v ∈ Icc s r, y v 1 ≤ L) ∧
      ∀ i : Fin 4, i = 2 ∨ i = 3 → y r i ≤ max (y s i) L := by
  let f := fun u => y (max u 0) 1
  have cf : Continuous f := ((continuous_apply 1).comp_continuousOn a.cont).comp_continuous
    (continuous_id.max continuous_const) (fun u => le_max_right u 0)
  have fe (u : ℝ) (su : s ≤ u) : f u = y u 1 := by
    simp [f,max_eq_left (ps.le.trans su)]
  have cp := (isCompact_Icc (a:=s) (b:=t)).inter_right
    (isClosed_le (continuous_const (y:=L)) cf)
  obtain ⟨r,⟨⟨sr,rt⟩,lr⟩,mr⟩ := cp.exists_isLeast
    ⟨t,⟨st,le_rfl⟩,show L ≤ f t by rw [fe t st]; exact hi.le⟩
  change L ≤ f r at lr
  have sl : f s < L := by rw [fe s le_rfl]; exact lo
  have lt : s < r := sr.lt_of_ne (by rintro rfl; exact sl.not_ge lr)
  obtain ⟨u,hu,eu⟩ := intermediate_value_Icc sr cf.continuousOn (show L ∈ Icc (f s) (f r) from ⟨sl.le,lr⟩)
  have ru : r ≤ u := mr ⟨⟨hu.1,hu.2.trans rt⟩,eu.ge⟩
  have er : f r = L := (ru.antisymm hu.2) ▸ eu
  have yr : y r 1 = L := (fe r sr).symm.trans er
  have bd (v : ℝ) (hv : v ∈ Icc s r) : y v 1 ≤ L := by
    rw [← fe v hv.1]
    by_contra! h
    have vr := hv.2.antisymm (mr ⟨⟨hv.1,hv.2.trans rt⟩,h.le⟩)
    exact h.ne (vr ▸ er.symm)
  refine ⟨r,⟨sr,rt⟩,yr,left_sign (f:=fun v => y v 1) lt
    (fun v hv => (bd v hv).trans yr.ge) (hasDerivAt_pi.mp (a.deriv r (ps.trans lt)) 1),bd,?_⟩
  intro i ii
  obtain ⟨v,hv,mv⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr sr)
    (((continuous_apply i).comp_continuousOn a.cont).mono
      (show Icc s r ⊆ Ici 0 from fun _ h => ps.le.trans h.1))
  apply (mv (right_mem_Icc.mpr sr)).trans
  rcases hv.1.eq_or_lt with e|e
  · rw [← e]; exact le_max_left _ _
  have g := left_sign (f:=fun u => y u i) e
    (fun w hw => mv (show w ∈ Icc s r from ⟨hw.1,hw.2.trans hv.2⟩))
    (hasDerivAt_pi.mp (a.deriv v (ps.trans e)) i)
  apply le_trans _ (le_max_right _ _)
  apply le_trans _ (bd v hv)
  rcases ii with rfl|rfl
  · change 0 ≤ ee*(y v 1-y v 2) at g
    exact sub_nonneg.mp (nonneg_of_mul_nonneg_right g ee_pos)
  · change 0 ≤ ff*(y v 1-y v 3) at g
    exact sub_nonneg.mp (nonneg_of_mul_nonneg_right g ff_pos)
end AGlob

namespace AGlob
open Filter Set Topology
set_option maxHeartbeats 2500000
variable {b : ℝ} {y : ℝ → Pt}

def passes (b : ℝ) (x : Pt) : Prop :=
  qw b*x 2 ≤ 1/8 ∨
    (pw b*x 0*(qw b*x 2-1/8)*(1-initialCap b) ≤
      initialCap b*(1.4-1/8)*(1-pw b*x 0) ∧
      (pw b*x 0 ≤ initialCap b ∨ pw b*x 0+qw b*x 2 ≤ 1))

theorem closed_passes (b : ℝ) : IsClosed {x | passes b x} := by
  unfold passes
  simp only [Set.ofPred_or, Set.ofPred_and]
  apply IsClosed.union
  · apply isClosed_le <;> fun_prop
  · apply IsClosed.inter
    · apply isClosed_le <;> fun_prop
    · apply IsClosed.union <;> apply isClosed_le <;> fun_prop

theorem Wide.pass_limit (a : Wide b y) {z w : Pt} (hz : z ∈ omega4 y)
    (hw : w ∈ omega4 y) {L A : ℝ} (lo : z 1 < L) (hi : L < w 1)
    (zl : z 2 < A) (rl : z 3 < L) (la : L ≤ A)
    (level : qw b*L = 1/8) (height : qw b*A = 1.4)
    (start : pw b*z 0 < initialCap b) (nt : ¬ Tendsto y atTop (𝓝 unit4)) :
    ∃ v ∈ omega4 y, v 1 = L ∧ 0 ≤ fy b v ∧ v 2 ≤ A ∧ v 3 ≤ L ∧ passes b v := by
  obtain ⟨B,hB,hy⟩ := a.compact
  have cf : Continuous (fy b) := by unfold fy; fun_prop
  have cp := (((hB.inter_right (isClosed_eq (continuous_apply 1) (continuous_const (y:=L)))).inter_right
    (isClosed_le (continuous_const (y:=(0:ℝ))) cf)).inter_right
    (isClosed_le (continuous_apply 2) (continuous_const (y:=A)))).inter_right
    (isClosed_le (continuous_apply 3) (continuous_const (y:=L)))
  have cz : MapClusterPt z atTop y := hz
  have cw : MapClusterPt w atTop y := hw
  have ev : ∀ᶠ x in 𝓝 z, x 1 < L ∧ x 2 < A ∧ x 3 < L :=
    ((continuous_apply 1).continuousAt.eventually (eventually_lt_nhds lo)).and
      (((continuous_apply 2).continuousAt.eventually (eventually_lt_nhds zl)).and
      ((continuous_apply 3).continuousAt.eventually (eventually_lt_nhds rl)))
  have ev' : ∀ᶠ x in 𝓝 w, L < x 1 :=
    (continuous_apply 1).continuousAt.eventually (eventually_gt_nhds hi)
  have evu : ∀ᶠ x in 𝓝 z, pw b*x 0 < initialCap b :=
    (show Continuous (fun x : Pt => pw b*x 0) by fun_prop).continuousAt.eventually (eventually_lt_nhds start)
  obtain ⟨m,_,pm,_,_,_,_,_,_,_,mn⟩ := minimum_bounds a nt
  obtain ⟨j,hj,ej,mj⟩ := a.lo (.coord 3)
  change ff*(j 1-j 3) = 0 at ej
  have pj := (pm.trans_le (mn j hj)).trans_eq (sub_eq_zero.mp ((mul_eq_zero.mp ej).resolve_left ff_pos.ne'))
  have nr : ∀ᶠ t in atTop, 0 < y t 3 := by
    apply a.late (P:=fun x => 0 < x 3)
    intro x hx
    exact (continuous_apply 3).continuousAt.eventually (eventually_gt_nhds (pj.trans_le (mj x hx)))
  obtain ⟨N,hN⟩ := eventually_atTop.1 nr
  suffices h : ∃ᶠ t in atTop, ((((y t ∈ B ∧ y t 1 = L) ∧ 0 ≤ fy b (y t)) ∧ y t 2 ≤ A) ∧ y t 3 ≤ L) ∧ passes b (y t) by
    obtain ⟨v,⟨⟨⟨⟨⟨_,e⟩,p⟩,q⟩,r⟩,pass⟩,m⟩ := (cp.inter_right (closed_passes b)).exists_mapClusterPt_of_frequently (f:=y) h
    exact ⟨v,m,e,p,q,r,pass⟩
  apply frequently_atTop.mpr
  intro u
  obtain ⟨s,hs0,us,p,q,r⟩ := (cz.frequently (evu.and ev)).forall_exists_of_atTop (max N (max u 1))
  have hs := (le_max_right _ _).trans hs0
  obtain ⟨t,ht,g⟩ := (cw.frequently ev').forall_exists_of_atTop s
  have ps := zero_lt_one.trans_le ((le_max_right u 1).trans hs)
  obtain ⟨v,hv,e,d,bd,c⟩ := a.first_segment ps ht p g
  refine ⟨v,((le_max_left u 1).trans hs).trans hv.1,
    ⟨⟨⟨⟨hy v (ps.le.trans hv.1),e⟩,d⟩,(c 2 (.inl rfl)).trans (max_le q.le la)⟩,
    (c 3 (.inr rfl)).trans (max_le r.le le_rfl)⟩,?_⟩
  have qp := qw_pos a.hp a.hu.le
  rcases le_or_gt (qw b*y v 2) (1/8) with l|l
  · exact Or.inl l
  obtain ⟨i,k⟩ := a.transit_bounds ps hv.1
    (fun w hw => (hN w (((le_max_left _ _).trans hs0).trans hw.1)).le)
    us.le ((mul_le_mul_of_nonneg_left q.le qp.le).trans height.le)
    (fun w hw => (mul_le_mul_of_nonneg_left (bd w hw) qp.le).trans level.le) l
  exact Or.inr ⟨i,or_iff_not_imp_left.mpr (fun n => k (lt_of_not_ge n))⟩

theorem Wide.small_pass (a : Wide b y) (nt : ¬ Tendsto y atTop (𝓝 unit4))
    (hb : 0.87899 ≤ b) (small : ∃ z ∈ omega4 y, qw b*z 1 ≤ 0.09) :
    ∃ v ∈ omega4 y, qw b*v 1 = 1/8 ∧ 0 ≤ fy b v ∧ qw b*v 2 ≤ 1.4 ∧ qw b*v 3 ≤ 1/8 ∧ passes b v := by
  obtain ⟨z,hz,hp,_,hs,_,_,hr,ez,rz,mz⟩ := minimum_bounds a nt
  obtain ⟨_,_,w,hw,_,_,wp,_⟩ := a.crossing nt
  obtain ⟨u,hu,low⟩ := small
  have q := qw_pos a.hp a.hu.le
  have q1 : qw b < 0.75 := by
    unfold qw
    apply (div_lt_iff₀ (lw_pos a.hp.le)).mpr
    unfold lw mm kk gg dd ee ff
    linarith only [hb,a.hu,mul_le_mul_of_nonneg_left hb a.hp.le]
  have ql : 0.69 < qw b := by
    unfold qw
    apply (lt_div_iff₀ (lw_pos a.hp.le)).mpr
    unfold lw mm kk gg dd ee ff
    linarith only [hb,a.hu,mul_le_of_le_one_right a.hp.le a.hu.le]
  have yl := (mul_le_mul_of_nonneg_left (mz u hu) q.le).trans low
  have rr : z 3 < (1/8)/qw b := by
    apply (lt_div_iff₀ q).mpr
    unfold ff at rz
    have r := mul_le_mul_of_nonneg_left rz q.le
    have v := mul_le_mul_of_nonneg_left yl a.hp.le
    have g : qw b*(1-b) ≤ 0.75*(1-b) := mul_le_mul_of_nonneg_right q1.le (sub_nonneg.mpr a.hu.le)
    apply lt_of_mul_lt_mul_left _ a.hp.le
    linarith only [hb,g,r,v]
  obtain ⟨v,hv,e,d,f,g,pass⟩ := a.pass_limit (L:=(1/8)/qw b) (A:=1.4/qw b) hz hw
    ((lt_div_iff₀ q).mpr (by linarith only [yl]))
    (lt_trans ((div_lt_iff₀ q).mpr (by linarith only [ql]) : (1/8)/qw b < 1) wp)
    ((lt_div_iff₀ q).mpr (by linarith only [ez])) rr
    (div_le_div_of_nonneg_right (by norm_num) q.le)
    (mul_div_cancel₀ _ q.ne') (mul_div_cancel₀ _ q.ne') (a.initial_bound hz yl hp hs hr ez) nt
  exact ⟨v,hv,by rw [e,mul_div_cancel₀ _ q.ne'],d,by linarith only [(le_div_iff₀ q).mp f],
    by linarith only [(le_div_iff₀ q).mp g],pass⟩
end AGlob

namespace AGlob
noncomputable section
set_option maxHeartbeats 3000000
def coeff : ℕ → ℝ
  | 0 => gg/(dd+1)
  | n+1 => coeff n*((n+1:ℝ)+gg*ff/(ff+(n+1)))/(dd+(n+1:ℝ)+1)
def jc (n : ℕ) := coeff n*ff/(ff+(n+1))
def poly (c : ℕ → ℝ) (u : ℝ) : ℕ → ℝ
  | 0 => 0
  | n+1 => poly c u n+c n*u^(n+1)
def wt (c : ℕ → ℝ) (n : ℕ) := c n*(n+1:ℝ)
theorem cp (n : ℕ) : 0 ≤ coeff n := by
  have := gg_pos
  have := dd_pos
  have := ff_pos
  induction n with
  | zero => rw [coeff]; positivity
  | succ n ih => rw [coeff]; positivity
theorem jp (n : ℕ) : 0 ≤ jc n := by
  have := cp n
  have := ff_pos
  unfold jc; positivity

theorem Jid (n : ℕ) (u : ℝ) :
    ff*poly jc u n + poly (wt jc) u n = ff*poly coeff u n := by
  induction n with
  | zero => simp [poly]
  | succ n ih =>
    simp only [poly,wt]
    have e : jc n*(ff+(n+1:ℝ)) = coeff n*ff :=
      div_mul_cancel₀ _ (by have := ff_pos; positivity)
    linear_combination ih + u^(n+1)*e

theorem Hid (n : ℕ) (u : ℝ) :
    dd*poly coeff u (n+1) + (1-u)*poly (wt coeff) u (n+1) +
      (n+1:ℝ)*coeff n*u^(n+2) = gg*u*(1+poly jc u n) := by
  induction n with
  | zero =>
    simp only [poly,wt,Nat.cast_zero]
    have e : coeff 0*(dd+1) = gg := div_mul_cancel₀ _ (by have := dd_pos; positivity)
    linear_combination u*e
  | succ n ih =>
    have e : coeff (n+1)*(dd+(n+1:ℝ)+1) = coeff n*(n+1:ℝ)+gg*jc n := by
      rw [coeff,div_mul_cancel₀ _ (by have := dd_pos; positivity)]
      unfold jc; ring
    have step (c : ℕ → ℝ) (i : ℕ) : poly c u (i+1) = poly c u i+c i*u^(i+1) := by rw [poly]
    rw [step coeff (n+1),step (wt coeff) (n+1),step jc n,wt,Nat.cast_succ]
    linear_combination ih + u^(n+2)*e

theorem poly_bounds {c : ℕ → ℝ} (hc : ∀ i, 0 ≤ c i) {u : ℝ} (hu : 0 ≤ u) (n : ℕ) :
    0 ≤ poly c u n ∧ poly c u n ≤ poly (wt c) u n := by
  induction n with
  | zero => simp [poly]
  | succ n ih =>
    simp only [poly,wt]
    exact ⟨add_nonneg ih.1 (mul_nonneg (hc n) (pow_nonneg hu _)),
      add_le_add ih.2 (mul_le_mul_of_nonneg_right
        (le_mul_of_one_le_right (hc n) (by simp)) (pow_nonneg hu _))⟩

theorem poly_cont (c : ℕ → ℝ) (n : ℕ) : Continuous (fun u => poly c u n) := by
  induction n with
  | zero => simp [poly,continuous_const]
  | succ n ih => simp only [poly]; exact ih.add (continuous_const.mul (continuous_id.pow _))

theorem poly_der {u : ℝ → ℝ} {t g : ℝ} (du : HasDerivAt u (u t*g) t)
    (c : ℕ → ℝ) (n : ℕ) :
    HasDerivAt (fun v => poly c (u v) n) (poly (wt c) (u t) n*g) t := by
  induction n with
  | zero => simpa [poly] using hasDerivAt_const t (0:ℝ)
  | succ n ih =>
    simp only [poly,wt]
    apply (ih.add ((du.pow (n+1)).const_mul (c n))).congr_deriv
    simp only [Nat.add_sub_cancel,Nat.cast_succ]; ring

variable {b : ℝ} {y : ℝ → Pt}
theorem Wide.poly_min (a : Wide b y) (i : Fin 4) (c : ℕ → ℝ) (n : ℕ) :
    ∃ z ∈ omega4 y, qw b*flow b z i = shiftQ b*poly (wt c) (Uc b z) n*gain b z ∧
    ∀ x ∈ omega4 y, qw b*z i-shiftQ b*poly c (Uc b z) n ≤ qw b*x i-shiftQ b*poly c (Uc b x) n := by
  let F := fun x : Pt => qw b*x i-shiftQ b*poly c (Uc b x) n
  let G := fun x : Pt => qw b*flow b x i-shiftQ b*poly (wt c) (Uc b x) n*gain b x
  have cu : Continuous (Uc b) := by unfold Uc; fun_prop
  have cf : Continuous F := (continuous_const.mul (continuous_apply i)).sub
    (continuous_const.mul ((poly_cont c n).comp cu))
  have cg : Continuous G := (continuous_const.mul ((continuous_apply i).comp (flow_cont b))).sub
    ((continuous_const.mul ((poly_cont (wt c) n).comp cu)).mul (gain_cont b))
  obtain ⟨z,hz,m⟩ := a.omega_compact.exists_isMinOn a.omega_nonempty cf.continuousOn
  refine ⟨z,hz,sub_eq_zero.mp (a.stat_min (F:=F) (G:=G) (fun _ _ => cf.continuousAt) cg ?_ hz
    (fun _ h => m h)),fun _ h => m h⟩
  intro t ht
  have d := hasDerivAt_pi.mp (a.deriv t ht)
  have du : HasDerivAt (fun v => Uc b (y v)) (Uc b (y t)*gain b (y t)) t := by
    unfold Uc; rw [mul_assoc]; exact (d 0).const_mul _
  unfold F G
  rw [mul_assoc (shiftQ b)]
  exact ((d i).const_mul _).sub ((poly_der du c n).const_mul _)

theorem Wide.poly_data (a : Wide b y) {z : Pt} (hz : z ∈ omega4 y) :
    0 ≤ Uc b z ∧ 0 ≤ shiftQ b ∧ 0 ≤ qw b*z 2 ∧ gain b z ≤ 1-Uc b z-qw b*z 2 := by
  have q := qw_pos a.hp a.hu.le
  refine ⟨mul_nonneg (pw_pos a.hp).le (a.nx z hz),
    (mul_pos (sub_pos.mpr a.hu) (div_pos q a.hp)).le,mul_nonneg q.le (a.nz z hz),?_⟩
  unfold gain kon Uc
  linarith only [ell_le a.hp.le a.hu.le,mul_nonneg q.le (mul_nonneg kk_pos.le (a.ny z hz)),
    mul_nonneg q.le (mul_nonneg mm_pos.le (a.nr z hz))]

theorem Wide.Hstep (a : Wide b y) (n : ℕ)
    (j : ∀ z ∈ omega4 y, shiftQ b*poly jc (Uc b z) n ≤ qw b*z 3)
    (x : Pt) (hx : x ∈ omega4 y) :
    shiftQ b*poly coeff (Uc b x) (n+1) ≤ qw b*x 1 := by
  obtain ⟨z,hz,e,m⟩ := a.poly_min 1 coeff (n+1)
  change qw b*fy b z = _ at e
  obtain ⟨u,h,k,g⟩ := a.poly_data hz
  obtain ⟨p,d⟩ := poly_bounds cp u (n+1)
  have flux := a.physical_flux z
  change gg*Uc b z*physW b z - _ = _ at flux
  unfold physW at flux
  have tail := mul_nonneg h (mul_nonneg (mul_nonneg
    (show (0:ℝ) ≤ n+1 by positivity) (cp n)) (pow_nonneg u (n+2)))
  have l : shiftQ b*poly coeff (Uc b z) (n+1) ≤ qw b*z 1 := by
    apply le_of_mul_le_mul_left _ (add_pos_of_pos_of_nonneg dd_pos k)
    linarith only [flux,e,tail,congrArg (fun r : ℝ => shiftQ b*r) (Hid n (Uc b z)),
      mul_le_mul_of_nonneg_left (j z hz) (mul_nonneg gg_pos.le u),
      mul_le_mul_of_nonneg_left g (mul_nonneg h (p.trans d)),
      mul_le_mul_of_nonneg_left d (mul_nonneg h k)]
  linarith only [l,m x hx]

theorem Wide.Jstep (a : Wide b y) (n : ℕ)
    (i : ∀ z ∈ omega4 y, shiftQ b*poly coeff (Uc b z) n ≤ qw b*z 1)
    (x : Pt) (hx : x ∈ omega4 y) :
    shiftQ b*poly jc (Uc b x) n ≤ qw b*x 3 := by
  obtain ⟨z,hz,e,m⟩ := a.poly_min 3 jc n
  change qw b*(ff*(z 1-z 3)) = _ at e
  obtain ⟨u,h,k,g⟩ := a.poly_data hz
  obtain ⟨p,d⟩ := poly_bounds jp u n
  have l : shiftQ b*poly jc (Uc b z) n ≤ qw b*z 3 := by
    apply le_of_mul_le_mul_left _ ff_pos
    linarith only [e,congrArg (fun r : ℝ => shiftQ b*r) (Jid n (Uc b z)),
      mul_le_mul_of_nonneg_left (i z hz) ff_pos.le,
      mul_le_mul_of_nonneg_left (show gain b z ≤ 1 by linarith only [u,k,g])
        (mul_nonneg h (p.trans d))]
  linarith only [l,m x hx]

theorem Wide.series_gate (a : Wide b y) (n : ℕ) (x : Pt) (hx : x ∈ omega4 y) :
    shiftQ b*poly coeff (Uc b x) (n+1) ≤ qw b*x 1 ∧
    shiftQ b*(1+poly jc (Uc b x) n) ≤ physW b x := by
  have J (m : ℕ) : ∀ z ∈ omega4 y, shiftQ b*poly jc (Uc b z) m ≤ qw b*z 3 := by
    induction m with
    | zero =>
      intro z hz
      simpa [poly] using mul_nonneg (qw_pos a.hp a.hu.le).le (a.nr z hz)
    | succ m ih => exact a.Jstep (m+1) (a.Hstep m ih)
  exact ⟨a.Hstep n (J n) x hx,by unfold physW; linarith only [J n x hx]⟩
end
end AGlob
namespace AGlob
open Filter Set Topology
set_option maxHeartbeats 2400000
theorem Wide.upward_box {b : ℝ} {y : ℝ → Pt} (a : Wide b y)
    (nt : ¬ Tendsto y atTop (𝓝 unit4)) (hb : 0.87899 ≤ b)
    (small : ∃ z ∈ omega4 y, qw b*z 1 ≤ 0.09) :
    ∃ x ∈ omega4 y, ∃ t ∈ Icc (0.33:ℝ) 1,
      qw b*x 1 = 1/8 ∧ Uc b x ∈ Icc (0.1:ℝ) 1 ∧ qw b*x 2 ∈ Icc (0:ℝ) 1.4 ∧
      physW b x = (1/8+shiftQ b)*t ∧ shiftQ b ≤ physW b x ∧
      1/8 ≤ 1.65*physW b x ∧ (dd+qw b*x 2)*(1/8) ≤ gg*Uc b x*physW b x ∧
      (ee/ff)*(physW b x-shiftQ b) ≤ qw b*x 2 ∧
      0.31*(physW b x-shiftQ b)-1.75*shiftQ b ≤ qw b*x 2 ∧ passes b x ∧
      shiftQ b*poly coeff (Uc b x) 13 ≤ 1/8 ∧
      shiftQ b*(1+poly jc (Uc b x) 12) ≤ physW b x := by
  obtain ⟨x,hx,e,d,f,g,k⟩ := a.small_pass nt hb small
  have q := qw_pos a.hp a.hu.le
  have q1 : qw b < 0.74 := by
    unfold qw
    apply (div_lt_iff₀ (lw_pos a.hp.le)).mpr
    unfold lw mm kk gg dd ee ff
    linarith only [hb,a.hu,mul_le_mul_of_nonneg_left hb a.hp.le]
  have h : shiftQ b ≤ 0.102 := by
    unfold shiftQ
    rw [← mul_div_assoc]
    apply (div_le_iff₀ a.hp).mpr
    linarith only [hb,mul_le_mul_of_nonneg_left q1.le (sub_nonneg.mpr a.hu.le)]
  obtain ⟨u,hp,z,_⟩ := a.poly_data hx
  have l : 0 < 1/8+shiftQ b := by linarith
  have w := e.ge.trans (a.W_lower x hx)
  have w1 : physW b x ≤ 1/8+shiftQ b := by unfold physW; linarith only [g]
  have flux := a.physical_flux x
  rw [e] at flux
  have r : (dd+qw b*x 2)*(1/8) ≤ gg*Uc b x*physW b x :=
    sub_nonneg.mp ((mul_nonneg q.le d).trans flux.ge)
  have ul : 0.1 ≤ Uc b x := by
    have m := mul_le_mul_of_nonneg_left (show physW b x ≤ 0.227 by linarith only [w1,h])
      (mul_nonneg gg_pos.le u)
    unfold gg dd ff at m r
    linarith only [r,m,z]
  obtain ⟨i,j⟩ := a.series_gate 12 x hx
  refine ⟨x,hx,physW b x/(1/8+shiftQ b),⟨(le_div_iff₀ l).mpr ?_,(div_le_iff₀ l).mpr ?_⟩,
    e,⟨ul,a.unit_cap x hx⟩,⟨z,f⟩,(mul_div_cancel₀ _ l.ne').symm,
    le_add_of_nonneg_right (mul_nonneg q.le (a.nr x hx)),w,r,?_,a.Z_lower x hx,k,i.trans e.le,j⟩
  · linarith only [h,w]
  · linarith only [w1]
  · have m := a.filter_floor a.ny x hx
    simp only [sub_zero,zero_add] at m
    unfold physW
    linarith only [mul_le_mul_of_nonneg_left m q.le]
end AGlob

namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture Filter Set Topology
set_option maxHeartbeats 3200000

/-- A necessary entry condition at the rising level. The parameter t is a
    coordinate of the section, not the physical time. -/
def UpPoint (b : ℝ) (x : Pt) : Prop :=
  ∃ t ∈ Icc (0.33:ℝ) 1,
    qw b*x 1 = 1/8 ∧ Uc b x ∈ Icc (0.1:ℝ) 1 ∧ qw b*x 2 ∈ Icc (0:ℝ) 1.4 ∧
    physW b x = (1/8+shiftQ b)*t ∧ shiftQ b ≤ physW b x ∧
    1/8 ≤ 1.65*physW b x ∧ (dd+qw b*x 2)*(1/8) ≤ gg*Uc b x*physW b x ∧
    (ee/ff)*(physW b x-shiftQ b) ≤ qw b*x 2 ∧
    0.31*(physW b x-shiftQ b)-1.75*shiftQ b ≤ qw b*x 2 ∧ passes b x ∧
    shiftQ b*poly coeff (Uc b x) 13 ≤ 1/8 ∧
    shiftQ b*(1+poly jc (Uc b x) 12) ≤ physW b x

/-- The nonpositive minimum test implies both upper bounds in box (7).
    All estimates use exact real inequalities. -/
theorem minimum_box {Y Z h A s t : ℝ} (yp : 0 < Y) (zp : 0 ≤ Z)
    (zb : Z < 1.4) (hp : 0 ≤ h) (ap : 0 < A) (ab : A < 1)
    (vlow : 0.69 ≤ Y+h+A) (sp : 0 ≤ s) (tp : 0 ≤ t)
    (test : testMin Y Z h A s t ≤ 0) : s < 2.4 ∧ t < 0.3 := by
  let L := Y+h
  let v := L+A
  let P := 1+kk+mm+(1+(dd-h)*h/(L*v))/gg
  let F := (dd+Z)*Y/(gg*L)
  let V := s*(1-ee/(dd+Z)+Y/(gg*L))+t*mm*L
  change (V-P)*(1+A*t)+t*(ff-F) ≤ 0 at test
  have lp : 0 < L := add_pos_of_pos_of_nonneg yp hp
  have vp : 0 < v := add_pos lp ap
  have gL := mul_pos gg_pos lp
  have ratio : (dd-h)*h/(L*v) ≤ dd/0.69 := by
    apply (div_le_div_iff₀ (mul_pos lp vp) (by norm_num : (0:ℝ) < 0.69)).mpr
    have le : h*0.69 ≤ L*v :=
      mul_le_mul (le_add_of_nonneg_left yp.le) vlow (by norm_num) lp.le
    linarith only [mul_le_mul_of_nonneg_left le dd_pos.le,sq_nonneg h]
  have pb : P ≤ 1.44 := by
    have a1 := div_le_div_of_nonneg_right (add_le_add_right ratio 1) gg_pos.le
    have a2 : 1+kk+mm+(1+dd/0.69)/gg < 1.44 := by norm_num [mm,kk,gg,dd,ee,ff]
    unfold P
    linarith only [a1,a2]
  have fb : F ≤ 0.355 := by
    apply (div_le_iff₀ gL).mpr
    have w : dd + Z ≤ 0.355*gg := by unfold gg dd ff; linarith only [zb]
    unfold L
    linarith only [mul_le_mul_of_nonneg_right w yp.le, mul_nonneg gg_pos.le hp]
  have co : ee/(dd+Z) ≤ 0.36 := by
    apply (div_le_iff₀ (add_pos_of_pos_of_nonneg dd_pos zp)).mpr
    unfold ee dd
    linarith only [zp]
  have vl : 0.64*s ≤ V := by
    unfold V
    linarith only [mul_le_mul_of_nonneg_left co sp,
      mul_nonneg sp (div_nonneg yp.le gL.le),mul_nonneg (mul_nonneg tp mm_pos.le) lp.le]
  have tf : 7*t ≤ t*(ff-F) := by
    unfold ff
    linarith only [mul_le_mul_of_nonneg_left fb tp,tp]
  have w := add_pos_of_pos_of_nonneg zero_lt_one (mul_nonneg ap.le tp)
  have vs : V ≤ P := by
    apply sub_nonpos.mp
    apply nonpos_of_mul_nonpos_left _ w
    linarith only [test,tf,tp]
  have vn : 0 ≤ V := (mul_nonneg (by norm_num) sp).trans vl
  have rw1 := mul_le_mul_of_nonneg_right (show P-V ≤ 1.44 by linarith only [pb,vn]) w.le
  constructor
  · linarith only [vl,vs,pb]
  · linarith only [test,rw1,tf,mul_le_of_le_one_left tp ab.le]

/-- The non-small minimum case, before any subdivision. -/
def TroughPoint (b : ℝ) (x : Pt) : Prop :=
  0.09 < qw b*x 1 ∧ x 1 < 1 ∧ qw b*x 2 < 1.4 ∧ fy b x = 0 ∧ 0 ≤ accel b x ∧
  ∃ r ∈ Ioo (0:ℝ) 1, ∃ s ∈ Ico (0:ℝ) 2.4, ∃ t ∈ Ico (0:ℝ) 0.3,
    let A := (qw b-0.09)*r
    let L := qw b*x 1+shiftQ b
    qw b*x 1 = qw b-A ∧ qw b*x 2 = qw b+A*(s-1) ∧
    physW b x = L*(1+A*t) ∧
    gg*Uc b x*physW b x = (dd+qw b*x 2)*(qw b*x 1) ∧
    testMin (qw b*x 1) (qw b*x 2) (shiftQ b) A s t ≤ 0

theorem Wide.trough_point {b : ℝ} {y : ℝ → Pt} (a : Wide b y)
    (nt : ¬ Tendsto y atTop (𝓝 unit4))
    (hb : 0.87899 ≤ b) (large : ¬ ∃ z ∈ omega4 y, qw b*z 1 ≤ 0.09) :
    ∃ x ∈ omega4 y, TroughPoint b x ∧ ∀ z ∈ omega4 y, x 1 ≤ z 1 := by
  obtain ⟨x,hx,hy,u,e,d,zx,j,f,_,m⟩ := minimum_bounds a nt
  have l : 0.09 < qw b*x 1 := lt_of_not_ge (fun h => large ⟨x,hx,h⟩)
  have q := qw_pos a.hp a.hu.le
  have h : 0 < shiftQ b := mul_pos (sub_pos.mpr a.hu) (div_pos q a.hp)
  let A := qw b-qw b*x 1
  let L := qw b*x 1+shiftQ b
  let s := (qw b*x 2-qw b*x 1)/A
  let t := (physW b x-L)/(L*A)
  have ap : 0 < A := sub_pos.mpr (mul_lt_of_lt_one_right q u)
  have lp : 0 < L := add_pos (mul_pos q hy) h
  have qp : 0 < qw b-0.09 := by unfold A at ap; linarith only [ap,l]
  have wl : L ≤ physW b x := by
    unfold L physW
    linarith only [mul_le_mul_of_nonneg_left j q.le]
  have ey : qw b*x 1 = qw b-A := by unfold A; ring
  have ez : qw b*x 2 = qw b+A*(s-1) := by
    unfold s
    rw [mul_sub,mul_div_cancel₀ _ ap.ne']
    unfold A; ring
  have ew : physW b x = L*(1+A*t) := by
    unfold t
    rw [mul_add,← mul_assoc L A,mul_div_cancel₀ _ (mul_pos lp ap).ne']
    ring
  have flux := a.physical_flux x
  rw [e,mul_zero] at flux
  have ef := sub_eq_zero.mp flux
  have sn : 0 ≤ s := div_nonneg
    (sub_nonneg.mpr (mul_le_mul_of_nonneg_left zx q.le)) ap.le
  have tn : 0 ≤ t := div_nonneg (sub_nonneg.mpr wl) (mul_pos lp ap).le
  have check := a.trough_safe (s:=s) (t:=t) hx ap hy ey ez ew ef d
  have ql : 0.69 < qw b := by
    unfold qw
    apply (lt_div_iff₀ (lw_pos a.hp.le)).mpr
    unfold lw mm kk gg dd ee ff
    linarith only [hb,a.hu,mul_le_of_le_one_right a.hp.le a.hu.le]
  have ab : A < 1 := by linarith only [ey,l,qw_lt_one a.hp a.hu.le]
  have vlow : 0.69 ≤ qw b*x 1+shiftQ b+A := by linarith only [ql,ey,h]
  obtain ⟨sb,tb⟩ := minimum_box (mul_pos q hy) (mul_nonneg q.le (a.nz x hx))
    f h.le ap ab vlow sn tn check
  refine ⟨x,hx,⟨l,u,f,e,d,A/(qw b-0.09),⟨div_pos ap qp,(div_lt_iff₀ qp).mpr ?_⟩,
    s,⟨sn,sb⟩,t,⟨tn,tb⟩,?_⟩,m⟩
  · unfold A; linarith only [l]
  · dsimp only
    rw [mul_div_cancel₀ _ qp.ne']
    exact ⟨ey,ez,ew,ef,check⟩

/-- Reduction from a forward solution at N = nw b. The limit set here is
    taken after normalization. Neither alternative asserts a return. -/
theorem entry_reduction {b : ℝ} (hb : 0.87899 ≤ b) (hu : b < 1)
    {x : ℝ → State} (hs : IsSolution (nw b) x) (h0 : 0 < U (x 0))
    (nt : ¬ Tendsto x atTop (𝓝 (eq4 b))) :
    IsPosEquilibrium (nw b) (eq4 b) ∧
    let K := omega4 (fun v => normX b (x v))
    (∃ z ∈ K, UpPoint b z) ∨ (∃ z ∈ K, TroughPoint b z ∧ ∀ w ∈ K, z 1 ≤ w 1) := by
  have bp : 0 < b := by linarith only [hb]
  let y := fun v => normX b (x v)
  have a : Wide b y := wide_arc bp hu hs h0
  have hn : ¬ Tendsto y atTop (𝓝 unit4) := by
    intro ht
    apply nt
    exact (((physical_cont b).tendsto unit4).comp ht).congr (fun t => physical_norm bp hu.le (x t))
  refine ⟨eq_pos bp hu,?_⟩
  by_cases sm : ∃ z ∈ omega4 y, qw b*z 1 ≤ 0.09
  · exact Or.inl (a.upward_box hn hb sm)
  · exact Or.inr (a.trough_point hn hb sm)
end AGlob



/-!
Continuous dependence in the parameter and initial point for the AAS system.
The proof treats the parameter as a state variable with derivative zero.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1600000

abbrev Path := ℝ → State

def size (z : State) : ℝ := Entry.load4 (Entry.encode z)
def box (L : ℝ) : Set State := {z | InNonnegOrthant z ∧ size z ≤ L}

theorem size_cont : Continuous size := Entry.load_cont.comp Entry.encode_cont

theorem box_compact (L : ℝ) : IsCompact (box L) := by
  have hc : Continuous Entry.restore := by
    apply continuous_pi
    intro i
    exact continuous_const.mul (continuous_apply i)
  have he : box L = Entry.restore '' Entry.boundedRegion L := by
    ext z
    constructor
    · rintro ⟨h,k⟩
      exact ⟨_,⟨fun i => div_nonneg (h i) (Entry.factor_pos i).le,k⟩,Entry.restore_encode z⟩
    · rintro ⟨x,⟨h,k⟩,rfl⟩
      refine ⟨fun i => mul_nonneg (Entry.factor_pos i).le (h i),?_⟩
      simpa only [size,Entry.encode_restore] using k
  rw [he]
  exact (Entry.bounded_compact L).image hc

variable {N M L : ℝ} {x y : Path}

theorem sol_cont (h : IsSolution N x) : ContinuousOn x (Ici 0) :=
  fun t ht => (h.2 t ht).continuousWithinAt

theorem shift_sol (h : IsSolution N x) {u : ℝ} (hu : 0 ≤ u) :
    IsSolution N (fun t => x (u+t)) := by
  refine ⟨fun t ht => h.1 _ (add_nonneg hu ht),?_⟩
  intro t ht
  have move : MapsTo (fun s => u+s) (Ici 0) (Ici 0) := fun _ h => add_nonneg hu h
  have d := (h.2 _ (add_nonneg hu ht)).scomp t
    (((hasDerivAt_id' t).const_add u).hasDerivWithinAt) move
  rw [one_smul] at d
  exact d

theorem stays (hn : N ∈ Ioo (0:ℝ) δ_V) (h : IsSolution N x)
    (hL : 2 ≤ L) (hx : size (x 0) ≤ L) {t : ℝ} (ht : 0 ≤ t) : x t ∈ box L := by
  obtain ⟨z,hz,_,bound,uniq⟩ := Entry.initial_value hn.1 hn.2 (h.1 0 le_rfl)
  refine ⟨h.1 t ht,?_⟩
  rw [show x t = z t from uniq x rfl h ht]
  exact (bound t ht).trans (max_le hL hx)

def liftField (p : ℝ × State) : ℝ × State := (0, rhs p.1 p.2)

theorem lift_smooth : ContDiff ℝ 1 liftField := by
  refine contDiff_const.prodMk (contDiff_pi.mpr ?_)
  intro i
  fin_cases i <;> simp [rhs, U, I, E, V] <;> fun_prop

theorem lift_deriv (h : IsSolution N x) {t : ℝ} (ht : 0 ≤ t) :
    HasDerivWithinAt (fun s => (N,x s)) (liftField (N,x t)) (Ici t) t :=
  (hasDerivWithinAt_const t (Ici t) N).prodMk ((h.2 t ht).mono (Ici_subset_Ici.mpr ht))

/-- The constants work simultaneously for all solutions with bounded initial size,
including pairs of solutions at different parameters. -/
theorem finite_time (hL : 2 ≤ L) (H : ℝ) :
    ∃ C : ℝ, 0 < C ∧ ∀ {N M : ℝ} {x y : Path}, N ∈ Ioo (0:ℝ) δ_V →
      M ∈ Ioo (0:ℝ) δ_V → IsSolution N x → IsSolution M y →
      size (x 0) ≤ L → size (y 0) ≤ L → ∀ t ∈ Icc (0:ℝ) H,
      dist (x t) (y t) ≤ max (dist N M) (dist (x 0) (y 0)) * C := by
  let S := (Icc (0:ℝ) δ_V) ×ˢ box L
  have hc : IsCompact S := isCompact_Icc.prod (box_compact L)
  obtain ⟨K,hK⟩ := LocallyLipschitzOn.exists_lipschitzOnWith_of_compact hc
    lift_smooth.locallyLipschitz.locallyLipschitzOn
  refine ⟨Real.exp (K * H), Real.exp_pos _, ?_⟩
  intro N M x y hn hm hx hy sx sy t ht
  have e := dist_le_of_trajectories_ODE_of_mem
    (f:=fun s => (N,x s)) (g:=fun s => (M,y s))
    (v:=fun _ => liftField) (s:=fun _ => S) (a:=0) (b:=H)
    (fun _ _ => hK)
    (continuousOn_const.prodMk ((sol_cont hx).mono Icc_subset_Ici_self))
    (fun _ hs => lift_deriv hx hs.1)
    (fun _ hs => ⟨Ioo_subset_Icc_self hn, stays hn hx hL sx hs.1⟩)
    (continuousOn_const.prodMk ((sol_cont hy).mono Icc_subset_Ici_self))
    (fun _ hs => lift_deriv hy hs.1)
    (fun _ hs => ⟨Ioo_subset_Icc_self hm, stays hm hy hL sy hs.1⟩)
    le_rfl t ht
  rw [Prod.dist_eq, Prod.dist_eq, sub_zero] at e
  exact (le_max_right _ _).trans (e.trans
    (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr
      (mul_le_mul_of_nonneg_left ht.2 K.coe_nonneg)) (le_max_of_le_left dist_nonneg)))

end
end AGlob.Basin


/-!
A uniform repulsion estimate for the face U = 0. No linearization at the
equilibrium or asymptotic properties of trajectories are assumed here.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

variable {N M L m : ℝ} {x : Path}

theorem finite_limit {ι : Type*} {l : Filter ι} {a : ι → ℝ} {w : ι → Path}
    (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x)
    (ha : Tendsto a l (𝓝 N)) (hw : Tendsto (fun i => w i 0) l (𝓝 (x 0)))
    (hs : ∀ᶠ i in l, IsSolution (a i) (w i)) {t : ℝ} (ht : 0 ≤ t) :
    Tendsto (fun i => w i t) l (𝓝 (x t)) := by
  let L' := max 2 (size (x 0) + 1)
  have he : size (x 0) < L' := (lt_add_one _).trans_le (le_max_right _ _)
  obtain ⟨C,_,bound⟩ := finite_time (show 2 ≤ L' from le_max_left _ _) t
  have sm := (size_cont.continuousAt.tendsto.comp hw).eventually (eventually_lt_nhds he)
  have aa : ∀ᶠ i in l, a i ∈ Ioo (0:ℝ) δ_V := ha.eventually (isOpen_Ioo.mem_nhds hn)
  have d := ((tendsto_iff_dist_tendsto_zero.mp ha).max
    (tendsto_iff_dist_tendsto_zero.mp hw)).mul_const C
  rw [max_self,zero_mul] at d
  apply tendsto_iff_dist_tendsto_zero.mpr
  refine squeeze_zero' (Eventually.of_forall (fun _ => dist_nonneg)) ?_ d
  filter_upwards [aa,hs,sm] with i hi hsi hmi
  exact bound hi hn hsi hx (le_of_lt hmi) he.le t ⟨ht,le_rfl⟩

/-- Uniform tracking on a finite interval, even with a change of parameter. -/
theorem follow (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x)
    (H : ℝ) {ε : ℝ} (he : 0 < ε) :
    ∃ δ > 0, ∀ {M : ℝ} {y : Path}, M ∈ Ioo (0:ℝ) δ_V → IsSolution M y →
      dist M N < δ → dist (y 0) (x 0) < δ →
      ∀ t ∈ Icc (0:ℝ) H, dist (y t) (x t) < ε := by
  let R := max 2 (size (x 0) + 1)
  have hr : size (x 0) < R := (lt_add_one _).trans_le (le_max_right _ _)
  obtain ⟨d,hd,hs⟩ := Metric.eventually_nhds_iff.mp
    (size_cont.continuousAt.eventually (eventually_lt_nhds hr))
  obtain ⟨C,hC,h⟩ := finite_time (show 2 ≤ R from le_max_left _ _) H
  refine ⟨min d (ε/C),lt_min hd (div_pos he hC),?_⟩
  intro M y hm hy hm' hy' t ht
  have ht' := h hm hn hy hx (le_of_lt (hs (lt_min_iff.mp hy').1)) hr.le t ht
  exact ht'.trans_lt ((lt_div_iff₀ hC).mp (max_lt (lt_min_iff.mp hm').2 (lt_min_iff.mp hy').2))

theorem U_pos (hx : IsSolution N x) (h0 : 0 < U (x 0)) {t : ℝ} (ht : 0 ≤ t) :
    0 < U (x t) := by
  let g (z : State) := 1 - I z - U z - V z - E z
  have cg : Continuous g := by unfold g I U V E; fun_prop
  obtain ⟨B,hB,h⟩ := sol_box hx
  obtain ⟨k,hk⟩ := hB.bddAbove_image cg.neg.continuousOn
  apply pos_growth (a:=fun s => g (x s)) (k:=k) (sol_cd hx 0) _ h0
    (fun s hs => hx.1 s hs 0) _ t ht
  · intro s hs
    apply (sol_d hx hs 0).congr_deriv
    simp [g,rhs,U]
    ring
  · intro s hs
    exact neg_le.mp (hk ⟨_,h s hs.le,rfl⟩)

def penalty (z : State) : ℝ := 5000 * I z + E z + V z / δ_V
def barrier (z : State) : ℝ := U z * Real.exp (-penalty z)
def rate (N : ℝ) (z : State) : ℝ :=
  1-I z-U z-V z-E z - (5000*rhs N z 1 + rhs N z 2 + rhs N z 3 / δ_V)

theorem barrier_cont : Continuous barrier := by
  unfold barrier U penalty I E V
  fun_prop

theorem barrier_deriv (h : IsSolution N x) {t : ℝ} (ht : 0 < t) :
    HasDerivAt (fun s => barrier (x s)) (barrier (x t) * rate N (x t)) t := by
  have dp := (((sol_d h ht 1).const_mul 5000).add (sol_d h ht 2)).add
    ((sol_d h ht 3).div_const δ_V)
  apply ((sol_d h ht 0).fun_mul dp.neg.exp).congr_deriv
  simp [barrier,penalty,rate,rhs,U,I,E,V]
  ring

/-- On the boundary face, the per-capita derivative of the barrier points
strictly into the domain. The estimate holds on the entire nonnegative cone. -/
theorem rate_lb {z : State} (hz : InNonnegOrthant z) (hu : N ≤ M) :
    1 - M/δ_V - U z * (1 + 5000 * V z) ≤ rate N z := by
  simp [rate,rhs,U,I,E,V,γ,c,δ_I,δ_E,δ_V,α]
  linarith only [hu,hz 1,hz 2,mul_nonneg (hz 1) (hz 2)]

/-- A strictly positive lower bound for U, uniform in time, initial states
of bounded size away from U = 0, and parameters bounded away from δ_V. -/
theorem persist (hL : 2 ≤ L) (hm : 0 < m) (hM : M < δ_V) :
    ∃ d > 0, ∀ {N : ℝ} {x : Path}, N ∈ Ioo (0:ℝ) δ_V → N ≤ M → IsSolution N x →
      size (x 0) ≤ L → m ≤ U (x 0) → ∀ t, 0 ≤ t → d ≤ U (x t) := by
  let f (z : State) := 1 - M/δ_V - U z * (1 + 5000 * V z)
  let g (z : State) := min (m * Real.exp (-penalty z)) (max (barrier z) (f z))
  have cg : Continuous g := by
    unfold g f U V penalty E I
    exact (by fun_prop : Continuous (fun z : State => m * Real.exp
      (-(5000 * z 1 + z 2 + z 3 / δ_V)))).min (barrier_cont.max (by fun_prop))
  have hzero : (0 : State) ∈ box L := by
    refine ⟨fun _ => le_rfl,?_⟩
    simp [size,Entry.encode,Entry.load4]
    linarith
  obtain ⟨z,hz,hmin⟩ := (box_compact L).exists_isMinOn ⟨_,hzero⟩ cg.continuousOn
  have hd : 0 < g z := by
    refine lt_min (mul_pos hm (Real.exp_pos _)) ?_
    rcases (show 0 ≤ U z from hz.1 0).eq_or_lt with he|hp
    · have hδ : 0 < δ_V := by norm_num [δ_V]
      apply lt_max_of_lt_right
      simpa [f,← he] using sub_pos.mpr ((div_lt_one hδ).mpr hM)
    · exact lt_max_of_lt_left (mul_pos hp (Real.exp_pos _))
  refine ⟨g z,hd,?_⟩
  intro N x hn hnu hx hb hu t ht
  have hb' (s : ℝ) (hs : 0 ≤ s) : g z ≤ g (x s) := hmin (stays hn hx hL hb hs)
  have hstart : g z ≤ barrier (x 0) := (hb' 0 le_rfl).trans
    ((min_le_left _ _).trans (mul_le_mul_of_nonneg_right hu (Real.exp_pos _).le))
  have hc : ContinuousOn (fun s => barrier (x s)) (Ici 0) :=
    barrier_cont.comp_continuousOn (sol_cont hx)
  have ht' : g z ≤ barrier (x t) := by
    apply scalar_floor hc hstart _ t ht
    intro s hs hsmall
    have hu' := U_pos hx (hm.trans_le hu) hs.le
    have hf : g z ≤ f (x s) := by
      have hh := (hb' s hs.le).trans (min_le_right _ _)
      exact (le_max_iff.mp hh).resolve_left (not_le.mpr hsmall)
    exact ⟨_,barrier_deriv hx hs,mul_pos (mul_pos hu' (Real.exp_pos _))
      (hd.trans_le (hf.trans (rate_lb (hx.1 s hs.le) hnu)))⟩
  have hn' := hx.1 t ht
  have hp : 0 ≤ penalty (x t) :=
    add_nonneg (add_nonneg (mul_nonneg (by norm_num) (hn' 1)) (hn' 2))
      (div_nonneg (hn' 3) (by norm_num [δ_V]))
  exact ht'.trans (mul_le_of_le_one_right (hn' 0) (Real.exp_le_one_iff.mpr (neg_nonpos.mpr hp)))

end
end AGlob.Basin


/-!
Physical-time transport for the AAS system. A hit is an endpoint of a genuine
solution at the specified time. Reachability uses an arbitrary nonnegative time.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1400000

variable {N T : ℝ} {x y : Path} {p q r : State}

theorem unique (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x) (hy : IsSolution N y)
    (e : x 0 = y 0) : EqOn x y (Ici 0) := by
  obtain ⟨_,_,_,_,u⟩ := Entry.initial_value hn.1 hn.2 (hy.1 0 le_rfl)
  exact (u x e hx).trans (u y rfl hy).symm

def Hit (N : ℝ) (p : State) (T : ℝ) (q : State) : Prop :=
  0 ≤ T ∧ ∃ x : Path, IsSolution N x ∧ x 0 = p ∧ x T = q

def Reaches (N : ℝ) (p q : State) : Prop := ∃ T, Hit N p T q

theorem Hit.along (h : Hit N p T q) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hy : IsSolution N y) {t : ℝ} (ht : 0 ≤ t) (he : y t = p) : y (t+T) = q := by
  obtain ⟨hT,x,hx,e,rfl⟩ := h
  exact unique hn (shift_sol hy ht) hx (by simpa only [add_zero] using he.trans e.symm) hT

theorem Reaches.trans (h : Reaches N p q) (k : Reaches N q r)
    (hn : N ∈ Ioo (0:ℝ) δ_V) : Reaches N p r := by
  obtain ⟨t,ht,x,hx,he,hq⟩ := h
  obtain ⟨s,hs⟩ := k
  exact ⟨t+s,add_nonneg ht hs.1,x,hx,he,hs.along hn hx ht hq⟩

theorem Reaches.omega (h : Reaches N p q) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hx : IsSolution N x) (hp : p ∈ omega4 x) : q ∈ omega4 x := by
  obtain ⟨s,hs,y,hy,rfl,rfl⟩ := h
  let L := comap x (𝓝 (y 0)) ⊓ atTop
  have : L.NeBot := neBot_inf_comap_iff_map'.mpr hp
  have l : Tendsto id L atTop := tendsto_id.mono_left inf_le_right
  have e : Tendsto (fun u => x (u+0)) L (𝓝 (y 0)) := by
    simp only [add_zero]
    exact tendsto_inf_left tendsto_comap
  have a : ∀ᶠ u in L, IsSolution N (fun t => x (u+t)) := by
    filter_upwards [l.eventually (eventually_ge_atTop (0:ℝ))] with u hu
    exact shift_sol hx hu
  have b := finite_limit (a:=fun _ => N) (w:=fun u t => x (u+t)) hn hy tendsto_const_nhds e a hs
  exact MapClusterPt.of_comp (tendsto_atTop_add_const_right L s l) b.mapClusterPt

theorem normalize_omega {b : ℝ} (hb : 0 < b) (hu : b < 1)
    (hp : p ∈ omega4 (fun v => normX b (x v))) : physical b p ∈ omega4 x := by
  have h := MapClusterPt.continuousAt_comp (physical_cont b).continuousAt hp
  simpa only [omega4,mem_ofPred_eq,Function.comp_def,physical_norm hb hu.le] using h

/-- A positive-time return to the initial point yields an all-real periodic
solution. The uniqueness assertion is only used on forward half-lines. -/
theorem Hit.loop (h : Hit N p T p) (hn : N ∈ Ioo (0:ℝ) δ_V) (ht : 0 < T) :
    ∃ z : Path, IsSolution N z ∧ z 0 = p ∧ Function.Periodic z T ∧
      ∀ t : ℝ, HasDerivAt z (rhs N (z t)) t := by
  obtain ⟨_,a,ha,e,close⟩ := h
  let z (t : ℝ) := a (toIcoMod ht 0 t)
  have per : Function.Periodic z T := fun t => congrArg a (toIcoMod_add_right ht 0 t)
  have close' : EqOn (fun s => a (T+s)) a (Ici 0) :=
    unique hn (shift_sol ha ht.le) ha (by simpa only [add_zero] using close.trans e.symm)
  have small (s : ℝ) (hs : 0 ≤ s) (hu : s < T) : z s = a s :=
    congrArg a ((toIcoMod_eq_self ht).mpr ⟨hs,by simpa only [zero_add] using hu⟩)
  have same (t : ℝ) (h0 : 0 ≤ t) : z t = a t := by
    obtain ⟨n,hg⟩ := exists_nat_gt (t/T)
    replace hg := (div_lt_iff₀ ht).mp hg
    induction n generalizing t with
    | zero => simp only [Nat.cast_zero,zero_mul] at hg; exact (hg.not_ge h0).elim
    | succ n ih =>
      rcases lt_or_ge t T with u|u
      · exact small t h0 u
      rw [Nat.cast_succ,add_mul,one_mul] at hg
      rw [← per.sub_eq t,ih (t-T) (sub_nonneg.mpr u) (by linarith only [hg])]
      exact (close' (show t-T ∈ Ici (0:ℝ) from sub_nonneg.mpr u)).symm.trans
        (congrArg a (add_sub_cancel T t))
  have der (t : ℝ) : HasDerivAt z (rhs N (z t)) t := by
    obtain ⟨n,hs⟩ := exists_nat_gt (-t/T)
    have hpos : 0 < t+n*T := by linarith only [(div_lt_iff₀ ht).mp hs]
    have d := ((ha.2 _ hpos.le).hasDerivAt (Ici_mem_nhds hpos)).comp_add_const t (n*T)
    rw [← same _ hpos.le,per.nat_mul n t] at d
    apply d.congr_of_eventuallyEq
    filter_upwards [eventually_gt_nhds (show -(n*T) < t by linarith only [hpos])] with u hu
    exact (per.nat_mul n u).symm.trans (same _ (by linarith only [hu]))
  exact ⟨z,⟨fun t hu => by rw [same _ hu]; exact ha.1 t hu,
    fun t _ => (der t).hasDerivWithinAt⟩,(same 0 le_rfl).trans e,per,der⟩

def Attracted (x y : Path) : Prop :=
  Tendsto (fun t => Metric.infDist (x t) (range y)) atTop (𝓝 0)

def StableSet (N : ℝ) (p : State) : Set State :=
  {z | ∃ x : Path, IsSolution N x ∧ x 0 = z ∧ Tendsto x atTop (𝓝 p)}

theorem mem_stable_iff (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x) :
    x 0 ∈ StableSet N p ↔ Tendsto x atTop (𝓝 p) := by
  constructor
  · rintro ⟨y,hy,he,ht⟩
    exact ht.congr' ((eventually_ge_atTop (0:ℝ)).mono (fun t hu => unique hn hy hx he (show t ∈ Ici (0:ℝ) from hu)))
  · exact fun h => ⟨x,hx,rfl,h⟩

theorem Attracted.of_shift {s : ℝ} (h : Attracted (fun t => x (s+t)) y) :
    Attracted x y := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  obtain ⟨T,ht⟩ := eventually_atTop.mp (Metric.tendsto_nhds.mp h ε he)
  filter_upwards [eventually_ge_atTop (s+T)] with t hgt
  simpa only [add_sub_cancel] using ht (t-s) (by linarith only [hgt])

theorem Attracted.of_cluster (hx : IsSolution N x) (hp : p ∈ omega4 x)
    (near : ∀ᶠ u in 𝓝 p, ∀ z : Path, IsSolution N z → z 0 = u → Attracted z y) :
    Attracted x y := by
  obtain ⟨s,hs,hs'⟩ := ((MapClusterPt.frequently hp near).and_eventually
    (eventually_ge_atTop (0:ℝ))).exists
  exact Attracted.of_shift (s:=s) (hs _ (shift_sol hx hs') (by rw [add_zero]))

end
end AGlob.Basin


/-!
A compact section with genuine returns. The dissimilarity D can be any
continuous function separating points, for example distance in weighted
peak coordinates. There is no differentiability requirement on the return map
and no common Lipschitz constant is necessary.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1400000

structure Section (N : ℝ) where
  S : Set State
  compact : IsCompact S
  nonempty : S.Nonempty
  F : State → State
  into : MapsTo F S S
  cont : ContinuousOn F S
  D : State → State → ℝ
  metric_cont : ContinuousOn (fun z : State × State => D z.1 z.2) (S ×ˢ S)
  diag : ∀ p ∈ S, D p p = 0
  sep : ∀ p ∈ S, ∀ q ∈ S, p ≠ q → 0 < D p q
  decrease : ∀ p ∈ S, ∀ q ∈ S, p ≠ q → D (F p) (F q) < D p q
  H : ℝ
  returns : ∀ p ∈ S, ∃ t ∈ Icc 1 H, Hit N p t (F p)

namespace Section
variable {N : ℝ} (a : Section N) {x y : Path} {p q : State}

theorem fixed : ∃! p, p ∈ a.S ∧ a.F p = p := by
  have d : ContinuousOn (fun u => a.D u (a.F u)) a.S :=
    a.metric_cont.comp (continuousOn_id.prodMk a.cont) (fun _ hu => ⟨hu,a.into hu⟩)
  obtain ⟨p,hp,hm⟩ := a.compact.exists_isMinOn a.nonempty d
  have e : a.F p = p := by
    by_contra h
    exact (a.decrease p hp _ (a.into hp) (Ne.symm h)).not_ge (hm (a.into hp))
  refine ⟨p,⟨hp,e⟩,?_⟩
  rintro q ⟨hq,f⟩
  by_contra h
  have lt := a.decrease q hq p hp h
  rw [e,f] at lt
  exact lt_irrefl _ lt

theorem gauge (hp : p ∈ a.S) : ContinuousOn (fun z => a.D z p) a.S :=
  a.metric_cont.comp (continuousOn_id.prodMk continuousOn_const) (fun _ hz => ⟨hz,hp⟩)

/-- A limit set which meets the section contains the fixed point. -/
theorem fixed_mem (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x) (hp : p ∈ a.S)
    (fp : a.F p = p) (meets : (a.S ∩ omega4 x).Nonempty) : p ∈ omega4 x := by
  have hc : IsClosed (omega4 x) := isClosed_setOfPred_clusterPt (f:=map x atTop)
  obtain ⟨z,hz,hm⟩ := (a.compact.inter_right hc).exists_isMinOn meets
    ((a.gauge hp).mono inter_subset_left)
  by_cases e : z = p
  · exact e ▸ hz.2
  obtain ⟨s,_,hs⟩ := a.returns z hz.1
  have hey : a.F z ∈ omega4 x := Reaches.omega ⟨s,hs⟩ hn hx hz.2
  have dl := a.decrease z hz.1 p hp e
  rw [fp] at dl
  exact (dl.not_ge (hm ⟨a.into hz.1,hey⟩)).elim

theorem neighborhood (hp : p ∈ a.S) {δ : ℝ} (hd : 0 < δ) :
    ∃ r > 0, ∀ z ∈ a.S, a.D z p < r → dist z p < δ := by
  let B := {z : State | δ ≤ dist z p}
  have closed : IsClosed B := isClosed_le continuous_const (continuous_id.dist continuous_const)
  by_cases ne : (a.S ∩ B).Nonempty
  · obtain ⟨q,hq,hm⟩ := (a.compact.inter_right closed).exists_isMinOn ne
      ((a.gauge hp).mono inter_subset_left)
    have h : q ≠ p := by
      intro e
      have hh : δ ≤ dist q p := hq.2
      rw [e,dist_self] at hh
      exact hd.not_ge hh
    refine ⟨_,a.sep q hq.1 p hp h,fun z hz h' => lt_of_not_ge ?_⟩
    exact fun u => h'.not_ge (hm ⟨hz,u⟩)
  · exact ⟨1,zero_lt_one,fun z hz _ => lt_of_not_ge (fun u => ne ⟨z,hz,u⟩)⟩

theorem often (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x) {u : ℝ} (hu : 0 ≤ u)
    (hit : x u ∈ a.S) : (a.S ∩ omega4 x).Nonempty := by
  have many (n : ℕ) : ∃ v : ℝ, (n:ℝ) ≤ v ∧ x v ∈ a.S := by
    induction n with
    | zero => exact ⟨u,by simpa using hu,hit⟩
    | succ n ih =>
      obtain ⟨v,hv,m⟩ := ih
      obtain ⟨t,ht,ret⟩ := a.returns _ m
      refine ⟨v+t,by rw [Nat.cast_succ]; exact add_le_add hv ht.1,?_⟩
      rw [ret.along hn hx ((Nat.cast_nonneg n).trans hv) rfl]
      exact a.into m
  have freq : ∃ᶠ v in atTop, x v ∈ a.S := by
    intro bad
    obtain ⟨t,ht⟩ := eventually_atTop.mp bad
    obtain ⟨n,hg⟩ := exists_nat_gt t
    obtain ⟨v,hv,hm⟩ := many n
    exact ht v (hg.le.trans hv) hm
  obtain ⟨z,hz,hc⟩ := a.compact.exists_mapClusterPt_of_frequently freq
  exact ⟨z,hz,hc⟩

/-- Tracking a bounded-time leg from every sufficiently close return is
enough for all future times. The integer induction bounds elapsed time. -/
theorem lock (hn : N ∈ Ioo (0:ℝ) δ_V) (hy : IsSolution N y) (e : y 0 = p)
    (hp : p ∈ a.S) (fp : a.F p = p) {ε : ℝ} (he : 0 < ε) :
    ∃ r > 0, ∀ {x : Path} {s : ℝ}, IsSolution N x → 0 ≤ s → x s ∈ a.S → a.D (x s) p < r →
      ∀ t, s ≤ t → Metric.infDist (x t) (range y) < ε := by
  obtain ⟨d,hd,follow'⟩ := follow hn hy a.H he
  obtain ⟨r,hr,near⟩ := a.neighborhood hp hd
  refine ⟨r,hr,?_⟩
  intro x s hx hs hit cl t st
  obtain ⟨n,ln⟩ := exists_nat_gt (t-s)
  induction n generalizing s with
  | zero => simp only [Nat.cast_zero] at ln; linarith only [ln,st]
  | succ n ih =>
    rw [Nat.cast_succ] at ln
    obtain ⟨u,hu,ret⟩ := a.returns _ hit
    rcases le_total t (s+u) with le|le
    · have h : dist (x (s+0)) (y 0) < d := by rw [add_zero,e]; exact near _ hit cl
      have t' : t-s ∈ Icc (0:ℝ) a.H := ⟨sub_nonneg.mpr st,by linarith only [le,hu.2]⟩
      have f := follow' hn (shift_sol hx hs) (by simpa using hd) h (t-s) t'
      rw [add_sub_cancel] at f
      exact (Metric.infDist_le_dist_of_mem (mem_range_self (t-s))).trans_lt f
    · have eq := ret.along hn hx hs rfl
      have inside : x (s+u) ∈ a.S := eq.symm ▸ a.into hit
      have down : a.D (x (s+u)) p < r := by
        rw [eq]
        by_cases ep : x s = p
        · rw [ep,fp,a.diag p hp]
          exact hr
        have k := a.decrease _ hit p hp ep
        rw [fp] at k
        exact k.trans cl
      exact ih (s:=s+u) (add_nonneg hs ret.1) inside down le (by linarith only [hu.1,ln])

end Section
end
end AGlob.Basin


/-!
Capture near a fixed point of a return map. The signed crossing of the
section is used just once, at the end of one traversal of the cycle.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

/- Sign change lemma from @rdrd111 PR #1125. -/
theorem strict_crossing {f : ℝ → ℝ} {D T ρ : ℝ}
    (ht : 0 < T) (hr : 0 < ρ) (zero : f T = 0) (der : HasDerivAt f D T)
    (neg : D < 0) :
    ∃ l u, 0 < l ∧ l < T ∧ T < u ∧ T-ρ < l ∧ u < T+ρ ∧ 0 < f l ∧ f u < 0 := by
  obtain ⟨le,ri⟩ := hasDerivAt_iff_tendsto_slope_left_right.mp der
  obtain ⟨l,⟨pl,lt⟩,sl⟩ := ((show ∀ᶠ v in 𝓝[<] T, v ∈ Ioo (max 0 (T-ρ)) T from
    Ioo_mem_nhdsLT (max_lt ht (by linarith))).and (le.eventually (gt_mem_nhds neg))).exists
  obtain ⟨u,⟨tu,small⟩,su⟩ := ((show ∀ᶠ v in 𝓝[>] T, v ∈ Ioo T (T+ρ) from
    Ioo_mem_nhdsGT (by linarith)).and (ri.eventually (gt_mem_nhds neg))).exists
  change slope f T l < 0 at sl
  change slope f T u < 0 at su
  rw [slope_comm,slope_def_field,zero,div_lt_iff₀ (sub_pos.mpr lt)] at sl
  rw [slope_def_field,zero,div_lt_iff₀ (sub_pos.mpr tu)] at su
  exact ⟨l,u,(max_lt_iff.mp pl).1,lt,tu,(max_lt_iff.mp pl).2,small,by linarith,by linarith⟩

def Transverse (N : ℝ) (S : Set State) (p : State) : Prop :=
  ∃ g : State → ℝ, Continuous g ∧ g p = 0 ∧ (∀ᶠ z in 𝓝 p, g z = 0 → z ∈ S) ∧
    ∀ {y : Path} {t : ℝ}, IsSolution N y → 0 < t → y t = p →
      ∃ D < 0, HasDerivAt (fun v => g (y v)) D t

variable {N T : ℝ} {a : Section N} {p : State} {x y : Path}

theorem Transverse.cross (h : Transverse N a.S p) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : p ∈ a.S) (hy : IsSolution N y) (e : y 0 = p) (ht : 0 < T) (close : y T = p)
    {r ε : ℝ} (hr : 0 < r) (he : 0 < ε) :
    ∀ᶠ z in 𝓝 p, ∀ x : Path, IsSolution N x → x 0 = z →
      ∃ s : ℝ, 0 ≤ s ∧ x s ∈ a.S ∧ a.D (x s) p < r ∧
        ∀ t ∈ Icc (0:ℝ) s, dist (x t) (y t) < ε := by
  obtain ⟨g,cg,zero,localS,neg⟩ := h
  have sm : ∀ᶠ z in 𝓝 p, z ∈ a.S → a.D z p < r := by
    apply eventually_nhdsWithin_iff.mp
    exact (a.gauge hp p hp).tendsto.eventually (eventually_lt_nhds (by rw [a.diag p hp]; exact hr))
  obtain ⟨R,hR,nb⟩ := Metric.eventually_nhds_iff.mp (localS.and sm)
  have cy : ContinuousAt y T := ((hy.2 _ ht.le).hasDerivAt (Ici_mem_nhds ht)).continuousAt
  obtain ⟨ρ,hρ,stay⟩ := Metric.eventually_nhds_iff.mp
    (cy.eventually (Metric.ball_mem_nhds _ (half_pos hR)))
  obtain ⟨D,dn,der⟩ := neg hy ht close
  obtain ⟨l,u,hl,lt,tu,lo,hi,gl,gu⟩ :=
    strict_crossing (f:=fun v => g (y v)) ht hρ (by rw [close,zero]) der dn
  obtain ⟨d₁,h₁,hleft⟩ := Metric.eventually_nhds_iff.mp
    (cg.continuousAt.eventually (eventually_gt_nhds gl))
  obtain ⟨d₂,h₂,hright⟩ := Metric.eventually_nhds_iff.mp
    (cg.continuousAt.eventually (eventually_lt_nhds gu))
  obtain ⟨d,hd,track⟩ := follow hn hy u
    (lt_min he (lt_min (half_pos hR) (lt_min h₁ h₂)))
  filter_upwards [Metric.ball_mem_nhds p hd] with z hz
  intro x hx ex
  have hxy := track hn hx (by simpa using hd) (by rw [ex,e]; exact hz)
  have lu := lt.trans tu
  have ll := hxy l ⟨hl.le,lu.le⟩
  have uu := hxy u ⟨(hl.trans lu).le,le_rfl⟩
  have gl' := hleft (lt_min_iff.mp (lt_min_iff.mp (lt_min_iff.mp ll).2).2).1
  have gu' := hright (lt_min_iff.mp (lt_min_iff.mp (lt_min_iff.mp uu).2).2).2
  have cont : ContinuousOn (fun t => g (x t)) (Icc l u) :=
    cg.comp_continuousOn ((sol_cont hx).mono (fun _ hv => hl.le.trans hv.1))
  obtain ⟨s,hs,eq⟩ := intermediate_value_Icc' lu.le cont (show (0:ℝ) ∈ Icc _ _ from ⟨gu'.le,gl'.le⟩)
  have sp := hl.le.trans hs.1
  have close' : dist (x s) p < R := by
    have d0 : dist s T < ρ := by
      rw [Real.dist_eq,abs_lt]
      constructor <;> linarith only [lo,hi,hs.1,hs.2]
    have right : dist (y s) (y T) < R/2 := stay d0
    rw [close] at right
    have left := (lt_min_iff.mp (lt_min_iff.mp (hxy s ⟨sp,hs.2⟩)).2).1
    exact (dist_triangle _ _ _).trans_lt ((add_lt_add left right).trans_eq (add_halves R))
  have mem := (nb close').1 eq
  exact ⟨s,sp,mem,(nb close').2 mem,fun t ht' =>
    (lt_min_iff.mp (hxy t ⟨ht'.1,ht'.2.trans hs.2⟩)).1⟩

theorem Transverse.varies {S : Set State} (h : Transverse N S p) (hy : IsSolution N y)
    (e : y 0 = p) (ht : 0 < T) (close : y T = p) :
    ∃ t : ℝ, 0 < t ∧ y t ≠ y 0 := by
  obtain ⟨g,_,hz,_,neg⟩ := h
  obtain ⟨D,dn,der⟩ := neg hy ht close
  obtain ⟨l,_,hl,_,_,_,_,gl,_⟩ := strict_crossing (f:=fun v => g (y v)) ht zero_lt_one
    (by rw [close,hz]) der dn
  refine ⟨l,hl,?_⟩
  intro eq
  rw [eq,e,hz] at gl
  exact lt_irrefl _ gl

end
end AGlob.Basin


/-!
The continuous-time consequences of the section hypotheses. Positivity on
the periodic orbit follows from the equations and U > 0 at the fixed point.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

variable {N T : ℝ} {a : Section N} {p : State} {x y : Path}

def StablePhase (N : ℝ) (y : Path) : Prop :=
  ∀ ε > 0, ∀ᶠ z in 𝓝 (y 0), ∀ x : Path, IsSolution N x → x 0 = z →
    ∀ t, 0 ≤ t → Metric.infDist (x t) (range y) < ε

theorem Transverse.stable (h : Transverse N a.S p) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : p ∈ a.S) (fp : a.F p = p) (hy : IsSolution N y) (e : y 0 = p)
    (ht : 0 < T) (close : y T = p) : StablePhase N y := by
  intro ε he
  rw [e]
  obtain ⟨r,hr,l⟩ := a.lock hn hy e hp fp he
  filter_upwards [h.cross hn hp hy e ht close hr he] with z hz
  intro x hx ex t ht'
  obtain ⟨s,hs,m,d,early⟩ := hz x hx ex
  rcases le_total t s with le|le
  · exact (Metric.infDist_le_dist_of_mem (mem_range_self t)).trans_lt (early t ⟨ht',le⟩)
  · exact l hx hs m d t le

theorem StablePhase.attract (h : StablePhase N y) (hx : IsSolution N x)
    (hp : y 0 ∈ omega4 x) : Attracted x y := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  obtain ⟨s,hs,hs'⟩ := ((MapClusterPt.frequently hp (h ε he)).and_eventually
    (eventually_ge_atTop (0:ℝ))).exists
  have locked := hs _ (shift_sol hx hs') (by rw [add_zero])
  filter_upwards [eventually_ge_atTop s] with t ht
  rw [Real.dist_eq,sub_zero,abs_of_nonneg Metric.infDist_nonneg]
  simpa only [add_sub_cancel] using locked (t-s) (sub_nonneg.mpr ht)

theorem cycle_positive (hn : 0 < N) (hy : IsSolution N y) (hu : 0 < U (y 0))
    (ht : 0 < T) (per : Function.Periodic y T)
    (der : ∀ t, HasDerivAt y (rhs N (y t)) t) : ∀ t, InPosOrthant (y t) := by
  have u (t : ℝ) : 0 < U (y t) ∧ InNonnegOrthant (y t) := by
    obtain ⟨n,hg⟩ := exists_nat_gt (-t/T)
    have hpos : 0 ≤ t+n*T := by linarith only [(div_lt_iff₀ ht).mp hg]
    rw [← per.nat_mul n t]
    exact ⟨U_pos hy hu hpos,hy.1 _ hpos⟩
  intro t
  have f (i : Fin 4) (e : y t i = 0) : rhs N (y t) i = 0 := by
    have low : IsLocalMin (fun v => y v i) t :=
      Eventually.of_forall (fun v => e.le.trans ((u v).2 i))
    exact low.hasDerivAt_eq_zero (hasDerivAt_pi.mp (der t) i)
  have v : 0 < V (y t) := by
    apply lt_of_le_of_ne ((u t).2 3)
    intro e
    have h := f 3 e.symm
    simp [rhs,V,← e,α,δ_I,I] at h
    linarith only [hn,h,(u t).2 1]
  have i : 0 < I (y t) := by
    apply lt_of_le_of_ne ((u t).2 1)
    intro e
    have h := f 1 e.symm
    simp [rhs,I,← e] at h
    exact (mul_pos (u t).1 v).ne' (mul_eq_zero.mpr h)
  have w : 0 < E (y t) := by
    apply lt_of_le_of_ne ((u t).2 2)
    intro e
    have h := f 2 e.symm
    simp [rhs,E,← e] at h
    exact (mul_pos (show (0:ℝ) < c by norm_num [c]) i).ne' (mul_eq_zero.mpr h)
  intro j
  fin_cases j
  · exact (u t).1
  · exact i
  · exact w
  · exact v

structure Cycle (N T : ℝ) (y : Path) : Prop where
  duration : 0 < T
  solves : IsSolution N y
  positive : ∀ t, InPosOrthant (y t)
  periodic : Function.Periodic y T
  varies : ∃ t, 0 < t ∧ y t ≠ y 0
  deriv : ∀ t, HasDerivAt y (rhs N (y t)) t
  stable : StablePhase N y
  near : ∀ᶠ z in 𝓝 (y 0), ∀ x : Path, IsSolution N x → x 0 = z → Attracted x y

theorem Section.cycle (A : Section N) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (trans : ∀ p ∈ A.S, A.F p = p → 0 < U p ∧ Transverse N A.S p) :
    ∃ T : ℝ, ∃ y : Path, Cycle N T y ∧
      ∀ x : Path, IsSolution N x → (A.S ∩ omega4 x).Nonempty → Attracted x y := by
  obtain ⟨p,⟨hp,fp⟩,_⟩ := A.fixed
  obtain ⟨hu,tr⟩ := trans p hp fp
  obtain ⟨T,ht,hit⟩ := A.returns p hp
  rw [fp] at hit
  have pos := zero_lt_one.trans_le ht.1
  obtain ⟨y,hy,e,per,der⟩ := hit.loop hn pos
  have close : y T = p := by simpa only [zero_add] using (per 0).trans e
  have st := tr.stable hn hp fp hy e pos close
  have attracts (x : Path) (hx : IsSolution N x) (meets : (A.S ∩ omega4 x).Nonempty) :
      Attracted x y :=
    st.attract hx (by rw [e]; exact A.fixed_mem hn hx hp fp meets)
  refine ⟨T,y,⟨pos,hy,cycle_positive hn.1 hy (by rw [e]; exact hu) pos per der,per,
    tr.varies hy e pos close,der,st,?_⟩,attracts⟩
  rw [e]
  filter_upwards [tr.cross hn hp hy e pos close zero_lt_one zero_lt_one] with z hz
  intro x hx ex
  obtain ⟨_,hs,m,_,_⟩ := hz x hx ex
  exact attracts x hx (A.often hn hx hs m)

end
end AGlob.Basin


/-!
A finite-return criterion for entry from either side. The selected returns
outside the contracting box may be multivalued or discontinuous.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

theorem advance {X : Type*} {K : Set X} {A : X → ℝ} {z : X} {c l h : ℝ}
    (hc : 0 < c) (hl : 0 < l) (lh : l < h) (hz : z ∈ K) (ha : 0 < A z)
    (up : ∀ p ∈ K, 0 < A p → A p < l →
      ∃ q ∈ K, (1+c)*A p ≤ A q ∧ A q < h)
    (down : ∀ p ∈ K, h < A p →
      ∃ q ∈ K, l < A q ∧ A q ≤ (1-c)*A p) :
    ∃ p ∈ K, A p ∈ Icc l h := by
  by_contra no
  rcases le_or_gt (A z) h with le|gt
  · have step (n : ℕ) : ∃ p ∈ K, A z + n*(c*A z) ≤ A p ∧ A p ≤ h := by
      induction n with
      | zero => exact ⟨z,hz,by simp,le⟩
      | succ n ih =>
        obtain ⟨p,hp,u,v⟩ := ih
        have big : A z ≤ A p := (le_add_of_nonneg_right (by positivity)).trans u
        have sm : A p < l := lt_of_not_ge (fun r => no ⟨p,hp,r,v⟩)
        obtain ⟨q,hq,a,b⟩ := up p hp (ha.trans_le big) sm
        refine ⟨q,hq,?_,b.le⟩
        rw [Nat.cast_succ]
        linarith only [u,a,mul_le_mul_of_nonneg_left big hc.le]
    obtain ⟨n,hn⟩ := exists_nat_gt ((h-A z)/(c*A z))
    obtain ⟨_,_,u,v⟩ := step n
    linarith only [u,v,(div_lt_iff₀ (mul_pos hc ha)).mp hn]
  · have step (n : ℕ) : ∃ p ∈ K, l ≤ A p ∧ A p ≤ A z - n*(c*h) := by
      induction n with
      | zero => exact ⟨z,hz,(lh.trans gt).le,by simp⟩
      | succ n ih =>
        obtain ⟨p,hp,u,v⟩ := ih
        have big : h < A p := lt_of_not_ge (fun r => no ⟨p,hp,u,r⟩)
        obtain ⟨q,hq,a,b⟩ := down p hp big
        refine ⟨q,hq,a.le,?_⟩
        rw [Nat.cast_succ]
        linarith only [b,v,mul_le_mul_of_nonneg_left big.le hc.le]
    obtain ⟨n,hn⟩ := exists_nat_gt ((A z-l)/(c*h))
    obtain ⟨_,_,u,v⟩ := step n
    linarith only [u,v,(div_lt_iff₀ (mul_pos hc (hl.trans lh))).mp hn]

/-- The non-equilibrium section reduction, with a threshold on amplitude
and no assumptions on any trajectory after its specified return. -/
structure Access (b : ℝ) (S : Set State) where
  D : Set State
  E : Set State
  A : State → ℝ
  l : ℝ
  h : ℝ
  c : ℝ
  gap : 0 < c
  low : 0 < l
  order : l < h
  pos : ∀ z ∈ D, 0 < A z
  inside : ∀ z ∈ D, A z ∈ Icc l h → z ∈ S
  up : ∀ z ∈ D, A z < l → ∃ w ∈ D,
    Reaches (nw b) z w ∧ (1+c)*A z ≤ A w ∧ A w < h
  down : ∀ z ∈ D, h < A z → ∃ w ∈ D,
    Reaches (nw b) z w ∧ l < A w ∧ A w ≤ (1-c)*A z
  intermediate : ∀ z ∈ E, z ∈ D ∨ ∃ w ∈ D, Reaches (nw b) z w
  entry : ∀ z, UpPoint b z ∨ TroughPoint b z → ∃ w ∈ E,
    Reaches (nw b) (physical b z) w

variable {b N : ℝ} {S : Set State} {x : Path}

theorem Access.meets (a : Access b S) (hb : 0.87899 ≤ b) (hu : b < 1)
    (hx : IsSolution (nw b) x) (h0 : 0 < U (x 0))
    (nt : ¬Tendsto x atTop (𝓝 (eq4 b))) : (S ∩ omega4 x).Nonempty := by
  have bp : 0 < b := (by norm_num : (0:ℝ) < 0.87899).trans_le hb
  have hn : nw b ∈ Ioo (0:ℝ) δ_V := ⟨nw_pos bp.le hu,nw_lt bp hu.le⟩
  have hit : ∃ z ∈ omega4 (fun v => normX b (x v)), UpPoint b z ∨ TroughPoint b z := by
    rcases (entry_reduction hb hu hx h0 nt).2 with ⟨z,hz,h⟩|⟨z,hz,h,_⟩
    · exact ⟨z,hz,Or.inl h⟩
    · exact ⟨z,hz,Or.inr h⟩
  obtain ⟨z,hz,h⟩ := hit
  obtain ⟨w,hw,k⟩ := a.entry z h
  have wlim := k.omega hn hx (normalize_omega bp hu hz)
  let K := a.D ∩ omega4 x
  have ne : K.Nonempty := by
    rcases a.intermediate w hw with m|⟨v,hv,t⟩
    · exact ⟨w,m,wlim⟩
    · exact ⟨v,hv,t.omega hn hx wlim⟩
  obtain ⟨v,hv⟩ := ne
  have hit' : ∃ p ∈ K, a.A p ∈ Icc a.l a.h := by
    apply advance a.gap a.low a.order hv (a.pos _ hv.1)
    · intro p hp _ hl
      obtain ⟨q,hq,t,e⟩ := a.up _ hp.1 hl
      exact ⟨q,⟨hq,t.omega hn hx hp.2⟩,e⟩
    · intro p hp hl
      obtain ⟨q,hq,t,e⟩ := a.down _ hp.1 hl
      exact ⟨q,⟨hq,t.omega hn hx hp.2⟩,e⟩
  obtain ⟨p,hp,pa⟩ := hit'
  exact ⟨p,a.inside p hp.1 pa,hp.2⟩

/-- A global form of part (b), including a positive periodic solution,
stability at its chosen phase, and attraction outside the stable set. -/
def PeriodicRegime (N : ℝ) : Prop :=
  ∀ p : State, IsPosEquilibrium N p → ∃ T : ℝ, ∃ y : Path, Cycle N T y ∧
    ∀ x : Path, IsSolution N x → 0 < U (x 0) → x 0 ∉ StableSet N p → Attracted x y

theorem global_of_section (hb : 0.87899 ≤ b) (hu : b < 1)
    (a : Section (nw b)) (entry : Access b a.S)
    (tr : ∀ p ∈ a.S, a.F p = p → 0 < U p ∧ Transverse (nw b) a.S p) :
    PeriodicRegime (nw b) := by
  have bp : 0 < b := (by norm_num : (0:ℝ) < 0.87899).trans_le hb
  have hn : nw b ∈ Ioo (0:ℝ) δ_V := ⟨nw_pos bp.le hu,nw_lt bp hu.le⟩
  obtain ⟨T,y,cy,attr⟩ := a.cycle hn tr
  intro p hp
  rw [eq_unique bp hu hp]
  exact ⟨T,y,cy,fun x hx h0 ht => attr x hx
    (entry.meets hb hu hx h0 (fun h => ht ((mem_stable_iff hn hx).mpr h)))⟩

end
end AGlob.Basin


/-!
Physical section and its chart. The two profiles below are exactly the
rational functions in profile in @rdrd111 PR #590. They center the section
coordinates. No quality of fit is used.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1900000

abbrev Coord := ℝ × ℝ × ℝ

def quad (x c d e : ℝ) : ℝ := c+x*(d+x*e)

def offS (b a : ℝ) : ℝ :=
  let x := (100*b-88)/12
  let y := 2*a/(a+2)
  (quad x 52501590 (-6169842) 130873 +
    y*(quad x 9369718 5341731 707284 +
    y*(quad x 585474 (-1674239) (-1518183) +
    y*quad x 1424701 (-770773) 1298672)))/100000000

def offT (b a : ℝ) : ℝ :=
  let x := (100*b-88)/12
  let y := 2*a/(a+2)
  (quad x 3001448 292770 (-45058) +
    y*(quad x (-338050) (-290407) 976 +
    y*(quad x (-125335) 79261 128666 +
    y*quad x (-75482) 56548 (-122642))))/100000000

def Y (b : ℝ) (u : Coord) := qw b + u.1
def Z (b : ℝ) (u : Coord) := qw b + u.1*(1-(offS b u.1+u.2.1))
def W (b : ℝ) (u : Coord) := (Y b u+shiftQ b)*(1-u.1*(offT b u.1+u.2.2))
def X (b : ℝ) (u : Coord) := (dd+Z b u)*Y b u/(gg*W b u)
def put (b : ℝ) (u : Coord) : State :=
  Entry.restore ![X b u,Y b u,Z b u,W b u]

def amp (b : ℝ) (z : State) := Entry.encode z 1-qw b
def read (b : ℝ) (z : State) : Coord :=
  let a := amp b z
  let y := Entry.encode z
  (a,(y 1-y 2)/a-offS b a,(y 1+shiftQ b-y 3)/(a*(y 1+shiftQ b))-offT b a)

def mark (b : ℝ) (z : State) : ℝ := Entry.rhs b (Entry.encode z) 1
def bend (b : ℝ) (z : State) : ℝ :=
  let y := Entry.encode z
  let w := Entry.rhs b y
  gg*(w 3*y 0+y 3*w 0)-(w 2*y 1+(dd+y 2)*w 1)

variable {b : ℝ} {u : Coord} {z : State}

theorem shift_pos (bp : 0 < b) (bu : b < 1) : 0 < shiftQ b :=
  mul_pos (sub_pos.mpr bu) (div_pos (qw_pos bp bu.le) bp)

theorem amp_put (b : ℝ) (u : Coord) : amp b (put b u) = u.1 := by
  simp [amp,put,Entry.encode_restore,Y]

theorem read_put (bp : 0 < b) (bu : b < 1) (ha : 0 < u.1) : read b (put b u) = u := by
  have hp := add_pos (add_pos (qw_pos bp bu.le) ha) (shift_pos bp bu)
  simp only [read,amp_put]
  simp only [put,Entry.encode_restore,Matrix.cons_val_one,Matrix.cons_val,
    Matrix.cons_val_zero,Y,Z,W]
  refine Prod.ext rfl (Prod.ext ?_ ?_) <;> dsimp only <;> field_simp <;> ring

theorem put_read (ha : 0 < amp b z) (hl : 0 < Entry.encode z 1+shiftQ b)
    (hw : 0 < Entry.encode z 3) (hm : mark b z = 0) : put b (read b z) = z := by
  let y := Entry.encode z
  have ey : Y b (read b z) = y 1 := by
    change qw b + (y 1-qw b) = y 1
    ring
  have ez : Z b (read b z) = y 2 := by
    change qw b + amp b z * (1-(offS b (amp b z)+((y 1-y 2)/amp b z-offS b (amp b z)))) = y 2
    rw [add_sub_cancel]
    have eq : amp b z = y 1-qw b := rfl
    rw [mul_sub,mul_one,mul_div_cancel₀ _ ha.ne',eq]
    ring
  have ew : W b (read b z) = y 3 := by
    unfold W
    rw [ey]
    change (y 1+shiftQ b)*(1-amp b z*(offT b (amp b z)+
      ((y 1+shiftQ b-y 3)/(amp b z*(y 1+shiftQ b))-offT b (amp b z)))) = y 3
    rw [add_sub_cancel,mul_sub,mul_one,← mul_assoc,mul_comm (y 1+shiftQ b),
      mul_div_cancel₀ _ (mul_pos ha hl).ne']
    ring
  have ex : X b (read b z) = y 0 := by
    unfold X
    rw [ey,ez,ew]
    apply (div_eq_iff (mul_pos gg_pos hw).ne').mpr
    change gg * y 3 * y 0 - (dd+y 2)*y 1 = 0 at hm
    rw [mul_comm (y 0)]
    exact (sub_eq_zero.mp hm).symm
  unfold put
  rw [ex,ey,ez,ew,show ![y 0,y 1,y 2,y 3] = y by funext i; fin_cases i <;> rfl]
  exact Entry.restore_encode z

theorem mark_put (hw : 0 < W b u) : mark b (put b u) = 0 := by
  unfold mark put
  rw [Entry.encode_restore]
  change gg*W b u*X b u-(dd+Z b u)*Y b u = 0
  rw [X,mul_div_cancel₀ _ (mul_pos gg_pos hw).ne',sub_self]

theorem put_cont (ha : 0 < u.1) (hw : 0 < W b u) : ContinuousAt (put b) u := by
  have nn : u.1+2 ≠ 0 := by positivity
  have cy : ContinuousAt (Y b) u := by unfold Y; fun_prop
  have cz : ContinuousAt (Z b) u := by unfold Z offS quad; fun_prop
  have cw : ContinuousAt (W b) u := by unfold W offT quad Y; fun_prop
  have cx : ContinuousAt (X b) u :=
    ((continuousAt_const.add cz).mul cy).div (continuousAt_const.mul cw) (mul_pos gg_pos hw).ne'
  apply continuousAt_pi.mpr
  intro i
  fin_cases i <;> simp [put,Entry.restore] <;> fun_prop

theorem read_cont (ha : 0 < amp b z) (hl : 0 < Entry.encode z 1+shiftQ b) :
    ContinuousAt (read b) z := by
  have ce (i : Fin 4) : ContinuousAt (fun z => Entry.encode z i) z :=
    ((continuous_apply i).comp Entry.encode_cont).continuousAt
  have ca : ContinuousAt (amp b) z := (ce 1).sub continuousAt_const
  have nn : amp b z + 2 ≠ 0 := by positivity
  have cs : ContinuousAt (fun z => offS b (amp b z)) z := by unfold offS quad; fun_prop
  have ct : ContinuousAt (fun z => offT b (amp b z)) z := by unfold offT quad; fun_prop
  have cl := (ce 1).add (continuousAt_const (y:=shiftQ b))
  exact ca.prodMk (((((ce 1).sub (ce 2)).div ca ha.ne').sub cs).prodMk
    ((((cl.sub (ce 3)).div (ca.mul cl) (mul_pos ha hl).ne')).sub ct))

theorem mark_cont (b : ℝ) : Continuous (mark b) :=
  (continuous_apply 1).comp ((Entry.rhs_continuous b).comp Entry.encode_cont)

theorem mark_deriv (bp : 0 < b) (bu : b < 1) {x : Path} (hx : IsSolution (nw b) x)
    {t : ℝ} (ht : 0 < t) : HasDerivAt (fun s => mark b (x s)) (bend b (x t)) t := by
  have e := hasDerivAt_pi.mp ((Entry.encode_forward bp bu hx _ ht.le).hasDerivAt (Ici_mem_nhds ht))
  have m : (fun s => mark b (x s)) = (fun s => gg * (Entry.encode (x s) 3 * Entry.encode (x s) 0) -
      (dd + Entry.encode (x s) 2)*Entry.encode (x s) 1) := by
    funext s
    simp [mark,Entry.rhs,mul_assoc]
  rw [m]
  exact (((e 3).fun_mul (e 0)).const_mul gg).sub (((e 2).const_add dd).fun_mul (e 1))
end
end AGlob.Basin.Peak


/-!
Glue strict distance inequalities on a finite closed cover. Along a segment
consider the output distance from the left endpoint minus the input distance
already travelled. Every positive argument has a nearby predecessor with a
strictly higher value. Hence only the left endpoint maximizes this function.
-/
namespace AGlob.Basin.Peak
open Set Filter Topology
noncomputable section
set_option maxHeartbeats 1600000

structure Tiled (S : Set Coord) (w : Coord →ₗ[ℝ] Coord) (f : Coord → Coord) : Prop where
  cover : ∃ K : Set (Set Coord), K.Finite ∧
    (∀ p ∈ S, ∃ A ∈ K, p ∈ A) ∧ (∀ A ∈ K, IsClosed A) ∧
    ∀ A ∈ K, ∀ p ∈ S ∩ A, ∀ q ∈ S ∩ A, p ≠ q → dist (f p) (f q) < dist (w p) (w q)

variable {S : Set Coord} {w : Coord →ₗ[ℝ] Coord} {f : Coord → Coord}

theorem Tiled.near (h : Tiled S w f) {p : Coord} (hp : p ∈ S) :
    ∀ᶠ q in 𝓝 p, q ∈ S → q ≠ p → dist (f q) (f p) < dist (w q) (w p) := by
  obtain ⟨K,hK,cv,cl,d⟩ := h.cover
  have nb : ∀ᶠ q in 𝓝 p, ∀ A ∈ K, q ∈ A → p ∈ A := by
    apply hK.eventually_all.mpr
    intro A hn
    by_cases m : p ∈ A
    · exact Eventually.of_forall (fun _ _ => m)
    · filter_upwards [(cl A hn).isOpen_compl.mem_nhds m] with q hq
      exact fun ha => (hq ha).elim
  filter_upwards [nb] with q hq
  intro m ne
  obtain ⟨A,ha,a⟩ := cv q m
  exact d _ ha q ⟨m,a⟩ p ⟨hp,hq A ha a⟩ ne

theorem Tiled.cont (h : Tiled S w f) (cw : Continuous w) : ContinuousOn f S := by
  intro p hp
  apply Metric.tendsto_nhds.mpr
  intro ε he
  apply eventually_nhdsWithin_iff.mpr
  filter_upwards [h.near hp,Metric.tendsto_nhds.mp (cw.tendsto p) ε he] with q hq hd
  intro m
  by_cases e : q = p
  · simpa [e] using he
  exact (hq m e).trans hd

theorem Tiled.global (h : Tiled S w f) (cw : Continuous w) (cv : Convex ℝ S)
    {p q : Coord} (hp : p ∈ S) (hq : q ∈ S) (ne : p ≠ q) :
    dist (f p) (f q) < dist (w p) (w q) := by
  let z (t : ℝ) := p+t • (q-p)
  have cz : Continuous z := by unfold z; fun_prop
  have mem : MapsTo z (Icc 0 1) S := fun _ h' => cv.add_smul_sub_mem hp hq h'
  have e0 : z 0 = p := by simp [z]
  have e1 : z 1 = q := by simp [z]
  have lin (s t : ℝ) (hst : s < t) : w (z s)-w (z t) = (s-t) • (w q-w p) := by
    simp only [z,map_add,map_smul,map_sub,sub_smul,add_sub_add_left_eq_sub]
  have de (s t : ℝ) (hst : s < t) :
      dist (w (z s)) (w (z t)) = (t-s)*dist (w p) (w q) := by
    rw [dist_eq_norm,lin s t hst,norm_smul,Real.norm_eq_abs,abs_of_neg (sub_neg.mpr hst),
      neg_sub,← dist_eq_norm,dist_comm (w q)]
  let F (t : ℝ) := dist (f p) (f (z t)) - t * dist (w p) (w q)
  have cf : ContinuousOn F (Icc 0 1) := by
    apply ContinuousOn.sub _ (continuous_id.mul continuous_const).continuousOn
    exact continuous_dist.comp_continuousOn
      (continuousOn_const.prodMk ((h.cont cw).comp cz.continuousOn mem))
  have no (t : ℝ) (hm : t ∈ Icc (0:ℝ) 1) (mx : IsMaxOn F (Icc 0 1) t) : t = 0 := by
    by_contra ht
    have pt := lt_of_le_of_ne hm.1 (Ne.symm ht)
    have l := (cz.continuousAt.eventually (h.near (mem hm))).filter_mono
      (nhdsWithin_le_nhds (s:=Iio t))
    obtain ⟨s,hs,ns⟩ := ((show ∀ᶠ s in 𝓝[<] t, s ∈ Ioo 0 t from Ioo_mem_nhdsLT pt).and l).exists
    have sm : s ∈ Icc (0:ℝ) 1 := ⟨hs.1.le,hs.2.le.trans hm.2⟩
    have eq : z s ≠ z t := by
      intro he
      have ez : (s-t) • (q-p) = 0 := by
        rw [sub_smul]
        exact sub_eq_zero.mpr (add_left_cancel (show p+s • (q-p) = p+t • (q-p) from he))
      exact (smul_ne_zero (sub_ne_zero.mpr hs.2.ne) (sub_ne_zero.mpr (Ne.symm ne))) ez
    have dl := ns (mem sm) eq
    rw [de s t hs.2] at dl
    have lt := (dist_triangle (f p) (f (z s)) (f (z t))).trans_lt (add_lt_add_right dl _)
    have ge : F s ≤ F t := mx sm
    unfold F at ge
    linarith only [ge,lt]
  obtain ⟨t,tm,mx⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr zero_le_one) cf
  obtain rfl := no t tm mx
  have one : (1:ℝ) ∈ Icc (0:ℝ) 1 := right_mem_Icc.mpr zero_le_one
  have lt : F 1 < F 0 := lt_of_not_ge (fun ge =>
    one_ne_zero (no 1 one (fun _ hm => (mx hm).trans ge)))
  simpa [F,e0,e1,sub_lt_zero] using lt

end
end AGlob.Basin.Peak


/-!
The contraction box in the peak coordinates. The weight change is any
fixed invertible continuous linear change of coordinates, including the
diagonal scaling of PR #590. The offsets are not time variables.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1600000

structure Band where
  l : ℝ
  h : ℝ
  ds : ℝ
  dt : ℝ
  lp : 0 < l
  lh : l < h
  cap : h < 7.25
  sp : 0 < ds
  tp : 0 < dt

namespace Band
variable (B : Band)

def rect : Set Coord := Icc B.l B.h ×ˢ Icc (-B.ds) B.ds ×ˢ Icc (-B.dt) B.dt
def middle : Set Coord := Ioo B.l B.h ×ˢ Ioo (-B.ds) B.ds ×ˢ Ioo (-B.dt) B.dt
def wide : Set Coord := Ioc 0 7.25 ×ˢ Icc (-B.ds) B.ds ×ˢ Icc (-B.dt) B.dt
def S (b : ℝ) : Set State := put b '' B.rect

theorem compact : IsCompact B.rect := isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc)
theorem convex : Convex ℝ B.rect :=
  (convex_Icc _ _).prod ((convex_Icc _ _).prod (convex_Icc _ _))
theorem middle_open : IsOpen B.middle := isOpen_Ioo.prod (isOpen_Ioo.prod isOpen_Ioo)

theorem sub : B.middle ⊆ B.rect :=
  fun _ h => ⟨Ioo_subset_Icc_self h.1,Ioo_subset_Icc_self h.2.1,Ioo_subset_Icc_self h.2.2⟩

theorem nonempty : B.rect.Nonempty :=
  ⟨(B.l,0,0),⟨le_rfl,B.lh.le⟩,⟨neg_nonpos.mpr B.sp.le,B.sp.le⟩,⟨neg_nonpos.mpr B.tp.le,B.tp.le⟩⟩

theorem amp_pos {u : Coord} (hu : u ∈ B.rect) : 0 < u.1 := B.lp.trans_le hu.1.1

end Band

/-- The finite assertions in group 0, at one parameter and with a
single-valued choice P on all overlapping tiles. H is any common upper
bound on the selected times. -/
structure ReturnData (b : ℝ) (B : Band) where
  P : Coord → Coord
  H : ℝ
  weight : Coord ≃L[ℝ] Coord
  positive : ∀ u ∈ B.rect, 0 < Z b u ∧ 0 < W b u
  into : MapsTo P B.rect B.middle
  turns : ∀ u ∈ B.rect, ∃ t ∈ Icc 1 H, Hit (nw b) (put b u) t (put b (P u))
  peak : ∀ u ∈ B.rect, bend b (put b (P u)) < 0
  tiled : Tiled B.rect weight.toLinearEquiv.toLinearMap (weight ∘ P)

variable {b : ℝ} {B : Band} (d : ReturnData b B)

namespace ReturnData

theorem maps : MapsTo d.P B.rect B.rect := fun _ h => B.sub (d.into h)

theorem cont : ContinuousOn d.P B.rect := by
  have c := d.tiled.cont d.weight.continuous
  simpa only [Function.comp_def,ContinuousLinearEquiv.symm_apply_apply] using
    d.weight.symm.continuous.comp_continuousOn c

/-- Continuity of the forward chart on the contracting box. -/
theorem chart (d : ReturnData b B) : ContinuousOn (put b) B.rect :=
  fun _ h => (put_cont (B.amp_pos h) (d.positive _ h).2).continuousWithinAt

theorem read_cont_on (bp : 0 < b) (bu : b < 1) :
    ContinuousOn (read b) (B.S b) := by
  rintro _ ⟨u,hu,rfl⟩
  apply ContinuousAt.continuousWithinAt
  apply read_cont
  · rw [amp_put]
    exact B.amp_pos hu
  · have h := add_pos (add_pos (qw_pos bp bu.le) (B.amp_pos hu)) (shift_pos bp bu)
    simpa [put,Entry.encode_restore,Y] using h

theorem read_maps (bp : 0 < b) (bu : b < 1) : MapsTo (read b) (B.S b) B.rect := by
  rintro _ ⟨u,hu,rfl⟩
  rw [read_put bp bu (B.amp_pos hu)]
  exact hu

theorem left_inv (bp : 0 < b) (bu : b < 1) : LeftInvOn (put b) (read b) (B.S b) := by
  rintro _ ⟨u,hu,rfl⟩
  rw [read_put bp bu (B.amp_pos hu)]

def value (x : State) := put b (d.P (read b x))

theorem value_put (bp : 0 < b) (bu : b < 1) {u : Coord} (hu : u ∈ B.rect) :
    d.value (put b u) = put b (d.P u) := by rw [value,read_put bp bu (B.amp_pos hu)]

theorem new_read (bp : 0 < b) (bu : b < 1) {z : State} (hz : z ∈ B.S b) :
    read b (d.value z) = d.P (read b z) :=
  read_put bp bu (B.amp_pos (d.maps (read_maps bp bu hz)))

def gauge (x : State) := d.weight (read b x)

theorem separate (bp : 0 < b) (bu : b < 1) : InjOn d.gauge (B.S b) := by
  intro u hu v hv e
  exact (left_inv bp bu).injOn hu hv (d.weight.injective e)

def sectionData (bp : 0 < b) (bu : b < 1) : Section (nw b) where
  S := B.S b
  compact := B.compact.image_of_continuousOn d.chart
  nonempty := B.nonempty.image _
  F := d.value
  into := fun _ h => ⟨_,d.maps (read_maps bp bu h),rfl⟩
  cont := d.chart.comp (d.cont.comp (read_cont_on bp bu) (read_maps bp bu))
    (d.maps.comp (read_maps bp bu))
  D := fun x y => dist (d.gauge x) (d.gauge y)
  metric_cont := by
    have hg : ContinuousOn d.gauge (B.S b) :=
      d.weight.continuous.comp_continuousOn (read_cont_on bp bu)
    exact continuous_dist.comp_continuousOn
      ((hg.comp continuous_fst.continuousOn (fun _ h => h.1)).prodMk
       (hg.comp continuous_snd.continuousOn (fun _ h => h.2)))
  diag := fun _ _ => dist_self _
  sep := fun _ hx _ hy h => dist_pos.mpr (fun e => h (d.separate bp bu hx hy e))
  decrease := by
    intro x hx y hy h
    have ne : read b x ≠ read b y := fun e => h ((left_inv bp bu).injOn hx hy e)
    have lt := d.tiled.global d.weight.continuous B.convex
      (read_maps bp bu hx) (read_maps bp bu hy) ne
    unfold gauge
    rw [d.new_read bp bu hx,d.new_read bp bu hy]
    exact lt
  H := d.H
  returns := by
    rintro _ ⟨u,hu,rfl⟩
    rw [d.value_put bp bu hu]
    exact d.turns u hu

theorem transverse (bp : 0 < b) (bu : b < 1) (p : State) (hp : p ∈ B.S b)
    (fp : d.value p = p) : 0 < U p ∧ Transverse (nw b) (B.S b) p := by
  obtain ⟨u,hu,rfl⟩ := hp
  have hu' := B.amp_pos hu
  obtain ⟨zp,wp⟩ := d.positive _ hu
  have yp : 0 < Y b u := add_pos (qw_pos bp bu.le) hu'
  have pu : 0 < X b u := div_pos (mul_pos (add_pos dd_pos zp) yp) (mul_pos gg_pos wp)
  have e : d.P u = u := by
    rw [d.value_put bp bu hu] at fp
    have h := congrArg (read b) fp
    rwa [read_put bp bu (B.amp_pos (d.maps hu)),read_put bp bu hu'] at h
  have interior : read b (put b u) ∈ B.middle := by
    rw [read_put bp bu hu']
    exact e ▸ d.into hu
  refine ⟨by simpa [U,put,Entry.restore,Entry.factor] using pu,
    mark b,mark_cont b,mark_put wp,?_,?_⟩
  · have ha : 0 < amp b (put b u) := by rwa [amp_put]
    have hl : 0 < Entry.encode (put b u) 1+shiftQ b := by
      simpa [put,Entry.encode_restore] using add_pos yp (shift_pos bp bu)
    have hw : 0 < Entry.encode (put b u) 3 := by simpa [put,Entry.encode_restore] using wp
    have ce (i : Fin 4) : Continuous (fun z => Entry.encode z i) :=
      (continuous_apply i).comp Entry.encode_cont
    have ca : Continuous (amp b) := (ce 1).sub continuous_const
    have cl := (ce 1).add (continuous_const (y:=shiftQ b))
    filter_upwards [ca.continuousAt.eventually (eventually_gt_nhds ha),
      cl.continuousAt.eventually (eventually_gt_nhds hl),
      (ce 3).continuousAt.eventually (eventually_gt_nhds hw),
      (read_cont ha hl).eventually (B.middle_open.mem_nhds interior)] with z h1 h2 h3 h4
    exact fun hz => ⟨_,B.sub h4,put_read h1 h2 h3 hz⟩
  · intro y t hy ht hyt
    refine ⟨_,?_,mark_deriv bp bu hy ht⟩
    rw [hyt]
    simpa only [e] using d.peak _ hu

end ReturnData
end
end AGlob.Basin.Peak


/-!
The four groups after the contracting-box test. All returns here concern
physical initial states. They may take any nonnegative time, with no bound
on how many turns they use and no agreement across overlapping boxes.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

def offset (s t : ℝ) : Set (ℝ × ℝ) := Icc (-s) s ×ˢ Icc (-t) t

/-- The five closed offset bounds in the entry table of PR #590, section 3.
Only positive amplitudes are used. Adjacent rows can overlap at endpoints. -/
def entry (b : ℝ) : Set Coord := {u |
  (0.87899 ≤ b ∧ u.1 ∈ Ioc 0 2.2 ∧ u.2 ∈ offset 0.020 0.007) ∨
  (0.904 ≤ b ∧ u.1 ∈ Icc 2.2 3.4 ∧ u.2 ∈ offset 0.018 0.005) ∨
  (0.946 ≤ b ∧ u.1 ∈ Icc 3.4 4.6 ∧ u.2 ∈ offset 0.012 0.003) ∨
  (0.980 ≤ b ∧ u.1 ∈ Icc 4.6 5.75 ∧ u.2 ∈ offset 0.007 0.0015) ∨
  (0.995 ≤ b ∧ u.1 ∈ Icc 5.75 7.25 ∧ u.2 ∈ offset 0.0025 0.0008)}

def stepSize : ℝ := 0.00000005

structure Approach (b : ℝ) (B : Band) : Prop where
  lower : ∀ u ∈ B.wide, InNonnegOrthant (put b u) → u.1 < B.l →
    ∃ v ∈ B.wide, Reaches (nw b) (put b u) (put b v) ∧
      (1+stepSize)*u.1 ≤ v.1 ∧ v.1 < B.h
  upper : ∀ u ∈ B.wide, InNonnegOrthant (put b u) → B.h < u.1 →
    ∃ v ∈ B.wide, Reaches (nw b) (put b u) (put b v) ∧
      B.l < v.1 ∧ v.1 ≤ (1-stepSize)*u.1
  intermediate : ∀ u ∈ entry b, InNonnegOrthant (put b u) →
    u ∈ B.wide ∨ ∃ v ∈ B.wide, Reaches (nw b) (put b u) (put b v)
  trough : ∀ z, TroughPoint b z → ∃ v ∈ entry b, Reaches (nw b) (physical b z) (put b v)
  upward : ∀ z, UpPoint b z → ∃ v ∈ entry b, Reaches (nw b) (physical b z) (put b v)

variable {b : ℝ} {B : Band}

theorem endpoint {N : ℝ} {x y : State} (h : Reaches N x y) : InNonnegOrthant y := by
  obtain ⟨s,hs,p,hp,_,rfl⟩ := h
  exact hp.1 s hs

def region (b : ℝ) (P : Set Coord) : Set State :=
  {z | InNonnegOrthant z ∧ z ∈ put b '' P}

def Approach.access (d : Approach b B) : Access b (B.S b) where
  D := region b B.wide
  E := region b (entry b)
  A := amp b
  l := B.l
  h := B.h
  c := stepSize
  gap := by norm_num [stepSize]
  low := B.lp
  order := B.lh
  pos := by
    rintro _ ⟨_,u,hu,rfl⟩
    rw [amp_put]
    exact hu.1.1
  inside := by
    rintro _ ⟨_,u,hu,rfl⟩ ha
    rw [amp_put] at ha
    exact ⟨u,⟨ha,hu.2⟩,rfl⟩
  up := by
    rintro _ ⟨m,u,hu,rfl⟩ hl
    rw [amp_put] at hl
    obtain ⟨v,hv,ret,e⟩ := d.lower u hu m hl
    exact ⟨_,⟨endpoint ret,v,hv,rfl⟩,ret,by simpa only [amp_put] using e⟩
  down := by
    rintro _ ⟨m,u,hu,rfl⟩ hl
    rw [amp_put] at hl
    obtain ⟨v,hv,ret,e⟩ := d.upper u hu m hl
    exact ⟨_,⟨endpoint ret,v,hv,rfl⟩,ret,by simpa only [amp_put] using e⟩
  intermediate := by
    rintro _ ⟨m,u,hu,rfl⟩
    rcases d.intermediate u hu m with h|⟨v,hv,ret⟩
    · exact Or.inl ⟨m,u,h,rfl⟩
    · exact Or.inr ⟨_,⟨endpoint ret,v,hv,rfl⟩,ret⟩
  entry := by
    intro z hz
    obtain ⟨v,hv,ret⟩ := hz.elim (d.upward z) (d.trough z)
    exact ⟨_,⟨endpoint ret,v,hv,rfl⟩,ret⟩

/-- The global conclusion at a parameter follows from the indicated
finite-time section assertions at that same parameter. -/
theorem of_groups (hb : 0.87899 ≤ b) (hu : b < 1)
    (d : ReturnData b B) (e : Approach b B) : PeriodicRegime (nw b) := by
  have bp : 0 < b := (by norm_num : (0:ℝ) < 0.87899).trans_le hb
  exact global_of_section hb hu (d.sectionData bp hu) e.access (d.transverse bp hu)

end
end AGlob.Basin.Peak


/-!
The exact 41-band table from readbands in PR #590. The kernel checks that
it covers [0.87899,1) without a gap and that every row defines a valid band.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 4096

structure Row where
  left : ℕ
  right : ℕ
  lo : ℕ
  hi : ℕ
  s : ℕ
  t : ℕ

def rows : List Row := [
  ⟨87899000,87905000,6047,9544,400,200⟩,
  ⟨87905000,87915000,6566,10693,400,200⟩,
  ⟨87915000,87929000,7356,12137,400,200⟩,
  ⟨87929000,87950000,8350,14058,400,200⟩,
  ⟨87950000,87980000,9671,16464,400,200⟩,
  ⟨87980000,88020000,11327,19276,900,400⟩,
  ⟨88020000,88070000,13262,22379,900,400⟩,
  ⟨88070000,88150000,15397,26742,900,400⟩,
  ⟨88150000,88250000,18398,31538,900,400⟩,
  ⟨88250000,88400000,21698,37891,1500,600⟩,
  ⟨88400000,88600000,26069,45397,1500,600⟩,
  ⟨88600000,88900000,31234,55427,1500,600⟩,
  ⟨88900000,89300000,38135,67454,1500,600⟩,
  ⟨89300000,89800000,46410,81246,2200,800⟩,
  ⟨89800000,90400000,55899,96770,2200,800⟩,
  ⟨90400000,91200000,66580,116599,2200,800⟩,
  ⟨91200000,92200000,80223,140981,2200,800⟩,
  ⟨92200000,93400000,96999,170880,2200,800⟩,
  ⟨93400000,94600000,118051,201379,2200,800⟩,
  ⟨94600000,95600000,145378,226616,2200,800⟩,
  ⟨95600000,96600000,170615,255588,2200,800⟩,
  ⟨96600000,97400000,199587,283167,2200,800⟩,
  ⟨97400000,98000000,227166,308088,2600,900⟩,
  ⟨98000000,98500000,252087,333443,2600,900⟩,
  ⟨98500000,99000000,277442,366161,2600,900⟩,
  ⟨99000000,99300000,310160,392381,2600,900⟩,
  ⟨99300000,99500000,336380,415153,2600,900⟩,
  ⟨99500000,99700000,359152,446452,2600,900⟩,
  ⟨99700000,99800000,390451,468760,2600,900⟩,
  ⟨99800000,99900000,412759,502301,2600,900⟩,
  ⟨99900000,99950000,446300,530747,2600,900⟩,
  ⟨99950000,99980000,474746,561653,2600,900⟩,
  ⟨99980000,99990000,505652,580604,2500,800⟩,
  ⟨99990000,99995000,524603,596127,2500,800⟩,
  ⟨99995000,99998000,540126,611765,2500,800⟩,
  ⟨99998000,99999000,555764,620152,2500,800⟩,
  ⟨99999000,99999500,564151,625905,2500,800⟩,
  ⟨99999500,99999800,569904,630339,2500,800⟩,
  ⟨99999800,99999900,574338,632081,2500,800⟩,
  ⟨99999900,99999950,576080,633019,2500,800⟩,
  ⟨99999950,100000000,577018,634010,2500,800⟩]

def Good (r : Row) : Prop :=
  r.left < r.right ∧ 0 < r.lo ∧ r.lo < r.hi ∧ r.hi < 725000 ∧ 0 < r.s ∧ 0 < r.t

instance (r : Row) : Decidable (Good r) := by unfold Good; infer_instance

def valid : ℕ → List Row → Bool
  | k, [] => decide (k = 100000000)
  | k, r::rs => decide (r.left = k ∧ Good r) && valid r.right rs

theorem full_table : rows.length = 41 ∧ valid 87899000 rows = true := by decide +kernel

def Row.band (r : Row) (h : Good r) : Band where
  l := (r.lo : ℝ)/100000
  h := (r.hi : ℝ)/100000
  ds := (r.s : ℝ)/1000000
  dt := (r.t : ℝ)/1000000
  lp := div_pos (by exact_mod_cast h.2.1) (by norm_num)
  lh := div_lt_div_of_pos_right (by exact_mod_cast h.2.2.1) (by norm_num)
  cap := by
    have hh : (r.hi:ℝ) < 725000 := by exact_mod_cast h.2.2.2.1
    linarith only [hh]
  sp := div_pos (by exact_mod_cast h.2.2.2.2.1) (by norm_num)
  tp := div_pos (by exact_mod_cast h.2.2.2.2.2) (by norm_num)

def Row.covers (r : Row) (b : ℝ) : Prop :=
  (r.left:ℝ) ≤ 100000000*b ∧ 100000000*b < (r.right:ℝ)

theorem row_selection {b : ℝ} (bu : b < 1) {k : ℕ} {rs : List Row}
    (hv : valid k rs = true) (hl : (k:ℝ) ≤ 100000000*b) :
    ∃ r ∈ rs, Good r ∧ r.covers b := by
  induction rs generalizing k with
  | nil =>
    simp only [valid,decide_eq_true_eq] at hv
    subst k
    norm_num at hl
    linarith
  | cons r rs ih =>
    simp only [valid,Bool.and_eq_true,decide_eq_true_eq] at hv
    by_cases h : 100000000*b < (r.right:ℝ)
    · exact ⟨r,List.mem_cons_self,hv.1.2,by rw [Row.covers,hv.1.1]; exact ⟨hl,h⟩⟩
    · obtain ⟨v,hv',g,c⟩ := ih hv.2 (le_of_not_gt h)
      exact ⟨v,List.mem_cons_of_mem _ hv',g,c⟩

/-- All of the numerical input still needed by this reduction, for the
part of the interval covered by the 41 bands. Each band is half open at
its right endpoint. The closed boxes of the computation suffice. -/
def Checks : Prop :=
  ∀ r ∈ rows, ∀ h : Good r, ∀ b : ℝ, 0.87899 ≤ b → b < 1 → r.covers b →
    Nonempty (ReturnData b (r.band h)) ∧ Approach b (r.band h)

theorem bridge {b : ℝ} (c : Checks) (hb : 0.87899 ≤ b) (hu : b < 1) :
    PeriodicRegime (nw b) := by
  obtain ⟨r,hr,hg,ci⟩ := row_selection hu full_table.2 (by norm_num; linarith only [hb])
  obtain ⟨⟨d⟩,e⟩ := c r hr hg b hb hu ci
  exact of_groups hb hu d e

theorem overlap : 0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 := by
  norm_num [nw,ff,mm,kk,ee,gg,dd,lw]

theorem wide_of_checks (c : Checks) {N : ℝ} (hn : 0 < N) (hi : N ≤ nw 0.87899) :
    PeriodicRegime N := by
  obtain ⟨b,hb,rfl⟩ := wide_parameters hn hi
  exact bridge c hb.1 hb.2

end
end AGlob.Basin.Peak


/-! Full orbital stability, openness of the basin, and uniqueness up to phase. -/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

variable {N T L : ℝ} {x y : Path} {p : State}

theorem recur (ht : 0 < T) (per : Function.Periodic y T) {P : State → Prop}
    (h : ∀ᶠ t in atTop, P (y t)) (s : ℝ) : P (y s) := by
  obtain ⟨u,hu⟩ := eventually_atTop.mp h
  obtain ⟨n,hs⟩ := exists_nat_gt ((u-s)/T)
  have f := hu (s+n*T) (by linarith only [(div_lt_iff₀ ht).mp hs])
  rwa [per.nat_mul n s] at f

theorem Cycle.compact (c : Cycle N T y) : IsCompact (range y) := by
  have eq : range y = y '' Icc 0 T := by
    refine Subset.antisymm ?_ (image_subset_range _ _)
    rintro _ ⟨s,rfl⟩
    let j := toIcoDiv c.duration 0 s
    have m := toIcoMod_mem_Ico' c.duration s
    refine ⟨_,⟨m.1,m.2.le⟩,?_⟩
    rw [← self_sub_toIcoDiv_zsmul]
    exact (c.periodic.zsmul j).sub_eq _
  rw [eq]
  exact isCompact_Icc.image_of_continuousOn
    ((sol_cont c.solves).mono Icc_subset_Ici_self)

theorem Cycle.shift (c : Cycle N T y) (s : ℝ) : IsSolution N (fun t => y (s+t)) :=
  ⟨fun _ _ i => (c.positive _ i).le,
    fun t _ => ((c.deriv _).comp_const_add s t).hasDerivWithinAt⟩

/-- Uniform stability and attraction for data close in distance to the
entire orbit. The estimate on distance is for all nonnegative times. -/
def Orbital (N : ℝ) (y : Path) : Prop :=
  ∀ ε > 0, ∃ δ > 0, ∀ x : Path, IsSolution N x → Metric.infDist (x 0) (range y) < δ →
    Attracted x y ∧ ∀ t, 0 ≤ t → Metric.infDist (x t) (range y) < ε

theorem Cycle.orbital (c : Cycle N T y) (hn : N ∈ Ioo (0:ℝ) δ_V) : Orbital N y := by
  intro ε he
  let G := {z : State | ∀ x : Path, IsSolution N x → x 0 = z →
    Attracted x y ∧ ∀ t, 0 ≤ t → Metric.infDist (x t) (range y) < ε}
  have sub : range y ⊆ interior G := by
    rintro _ ⟨s,rfl⟩
    obtain ⟨n,hg⟩ := exists_nat_gt (s/T)
    let u := n*T-s
    have hu : 0 < u := sub_pos.mpr ((div_lt_iff₀ c.duration).mp hg)
    have endp : y (s+u) = y 0 := by
      unfold u
      rw [add_sub_cancel]
      simpa only [zero_add] using c.periodic.nat_mul n 0
    obtain ⟨r,hr,l⟩ := Metric.eventually_nhds_iff.mp (c.near.and (c.stable ε he))
    obtain ⟨d,hd,f⟩ := follow hn (c.shift s) u (lt_min hr he)
    apply mem_interior_iff_mem_nhds.mpr
    apply Metric.mem_nhds_iff.mpr
    refine ⟨d,hd,?_⟩
    intro z hz x hx e
    have track := f hn hx (by simpa using hd) (by rw [e,add_zero]; exact hz)
    have close := (lt_min_iff.mp (track u ⟨hu.le,le_rfl⟩)).1
    rw [endp] at close
    have shift := shift_sol hx hu.le
    have start : (fun t => x (u+t)) 0 = x u := by simp only [add_zero]
    refine ⟨Attracted.of_shift ((l close).1 _ shift start),?_⟩
    intro t ht
    rcases le_total t u with h|h
    · exact (Metric.infDist_le_dist_of_mem (mem_range_self (s+t))).trans_lt
        (lt_min_iff.mp (track t ⟨ht,h⟩)).2
    · simpa only [add_sub_cancel] using (l close).2 _ shift start (t-u) (sub_nonneg.mpr h)
  obtain ⟨δ,hd,inc⟩ := c.compact.exists_thickening_subset_open isOpen_interior sub
  exact ⟨δ,hd,fun x hx d =>
    interior_subset (inc ((Metric.mem_thickening_iff_infDist_lt (range_nonempty y)).mpr d)) x hx rfl⟩

theorem outside (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x)
    (ht : 0 < T) (per : Function.Periodic x T) (varies : ∃ t, 0 < t ∧ x t ≠ x 0) :
    x 0 ∉ StableSet N p := by
  intro bad
  have k := (mem_stable_iff hn hx).mp bad
  have eq (s : ℝ) : x s = p := by
    by_contra h
    have e := Metric.tendsto_nhds.mp k _ (dist_pos.mpr h)
    exact lt_irrefl _ (recur ht per (P:=fun z => dist z p < dist (x s) p) e s)
  obtain ⟨s,_,ne⟩ := varies
  exact ne ((eq s).trans (eq 0).symm)

theorem Cycle.phase (c : Cycle N T y) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hx : IsSolution N x) (ht : 0 < L) (per : Function.Periodic x L)
    (attr : Attracted x y) : ∃ s, ∀ t : ℝ, x t = y (s+t) := by
  have mem : x 0 ∈ range y := by
    apply (c.compact.isClosed.mem_iff_infDist_zero (range_nonempty y)).mpr
    by_contra h
    have f := Metric.tendsto_nhds.mp attr _ (lt_of_le_of_ne Metric.infDist_nonneg (Ne.symm h))
    have g := recur ht per (P:=fun z => dist (Metric.infDist z (range y)) 0 <
      Metric.infDist (x 0) (range y)) f 0
    rw [Real.dist_eq,sub_zero,abs_of_nonneg Metric.infDist_nonneg] at g
    exact lt_irrefl _ g
  obtain ⟨s,e⟩ := mem
  have f : EqOn x (fun t => y (s+t)) (Ici 0) :=
    unique hn hx (c.shift s) (by simpa only [add_zero] using e.symm)
  have py : Function.Periodic (fun t => y (s+t)) L := by
    intro t
    obtain ⟨n,hg⟩ := exists_nat_gt (-t/T)
    have pos : 0 ≤ t+n*T := by linarith only [(div_lt_iff₀ c.duration).mp hg]
    have w := (f (show t+n*T+L ∈ Ici (0:ℝ) from add_nonneg pos ht.le)).symm.trans
      ((per _).trans (f (show t+n*T ∈ Ici (0:ℝ) from pos)))
    change y (s+(t+n*T+L)) = y (s+(t+n*T)) at w
    rw [show s+(t+n*T+L) = s+(t+L)+n*T by ring,←add_assoc s t (n*T),
      c.periodic.nat_mul n,c.periodic.nat_mul n] at w
    exact w
  refine ⟨s,fun t => ?_⟩
  obtain ⟨n,hg⟩ := exists_nat_gt (-t/L)
  have pos : 0 ≤ t+n*L := by linarith only [(div_lt_iff₀ ht).mp hg]
  exact (per.nat_mul n t).symm.trans ((f pos).trans (py.nat_mul n t))

end
end AGlob.Basin


namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

/-- The nonconstant positive cycle attracting every forward solution with
U(0)>0 outside the global stable set, together with stability and uniqueness
up to a phase shift among nonconstant periodic solutions with U(0)>0. -/
def UniqueRegime (N : ℝ) : Prop :=
  ∃ p : State, IsPosEquilibrium N p ∧ (∀ q : State, IsPosEquilibrium N q → q = p) ∧
  ∃ T : ℝ, ∃ y : Path, Cycle N T y ∧ Orbital N y ∧
    (∀ x : Path, IsSolution N x → 0 < U (x 0) → x 0 ∉ StableSet N p → Attracted x y) ∧
    ∀ x : Path, IsSolution N x → 0 < U (x 0) → (∃ t, 0 < t ∧ x t ≠ x 0) →
      ∀ L > 0, Function.Periodic x L → ∃ s, ∀ t : ℝ, x t = y (s+t)

theorem PeriodicRegime.unique {N : ℝ} (h : PeriodicRegime N) (hn : N ∈ Ioo (0:ℝ) δ_V) :
    UniqueRegime N := by
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn.1 hn.2
  obtain ⟨T,y,cy,attr⟩ := h _ (eq_pos hb hu)
  exact ⟨_,eq_pos hb hu,fun _ hp => eq_unique hb hu hp,T,y,cy,cy.orbital hn,attr,
    fun x hx h0 v _ ht per => cy.phase hn hx ht per
      (attr x hx h0 (outside hn hx ht per v))⟩

/-- The exact scope of the wide-interval reduction. This is an implication.
Peak.Checks is a hypothesis, with none of the numerical assertions imported. -/
theorem wide_result (checks : Peak.Checks) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N := by
  refine ⟨Peak.overlap.1,Peak.overlap.2,?_⟩
  intro N hn hi
  exact (Peak.wide_of_checks checks hn hi).unique
    ⟨hn,hi.trans_lt (nw_lt (by norm_num) (by norm_num))⟩

end
end AGlob.Basin


/-!
Agreement of two locally selected peak times. No common global return map is assumed.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

abbrev Input := ℝ × Coord
def live (D : Set Input) := D ∩ {v : Input | v.1 ∈ Ioo (0:ℝ) 1}
theorem live_convex {D : Set Input} (h : Convex ℝ D) : Convex ℝ (live D) := by
  refine h.inter ?_
  intro x hx y hy a b ha hb e
  exact convex_Ioo _ _ hx hy ha hb e

def Tube (b : ℝ) (u : Coord) (T : ℝ) : Prop :=
  ∀ x : Path, IsSolution (nw b) x → x 0 = put b u → ∀ t, |t-T| ≤ 0.00199 → bend b (x t) < 0

structure Patch (B : Band) where
  box : Set Input
  closed : IsClosed box
  convex : Convex ℝ box
  time : Input → ℝ
  out : Input → Coord
  cont : ContinuousOn time (live box)
  start : ∀ v ∈ live box, v.2 ∈ B.rect ∧ 0 < Z v.1 v.2 ∧ 0 < W v.1 v.2
  into : ∀ v ∈ live box, out v ∈ B.middle
  delay : ∀ v ∈ live box, 1 ≤ time v
  hit : ∀ v ∈ live box, Hit (nw v.1) (put v.1 v.2) (time v) (put v.1 (out v))
  peak : ∀ v ∈ live box, mark v.1 (put v.1 (out v)) = 0
  tube : ∀ v ∈ live box, Tube v.1 v.2 (time v)

variable {B : Band} {p q : Patch B} {v : Input}

theorem Patch.param (h : v ∈ live p.box) : nw v.1 ∈ Ioo (0:ℝ) δ_V :=
  ⟨nw_pos h.2.1.le h.2.2,nw_lt h.2.1 h.2.2.le⟩

theorem Patch.negative (p : Patch B) (h : v ∈ live p.box) : bend v.1 (put v.1 (p.out v)) < 0 := by
  obtain ⟨_,x,hx,e,f⟩ := p.hit v h
  rw [←f]
  exact p.tube v h x hx e _ (by norm_num)

theorem Patch.no_second (h : v ∈ live p.box) (g : v ∈ live q.box) (lt : p.time v < q.time v)
    (close : q.time v-p.time v ≤ 0.00199) : False := by
  obtain ⟨_,x,hx,e,f⟩ := p.hit v h
  have t := (q.hit v g).along (Patch.param h) hx le_rfl e
  rw [zero_add] at t
  have start := p.delay v h
  have pos : 0 < p.time v := zero_lt_one.trans_le start
  have ct : ContinuousOn (fun s => mark v.1 (x s)) (Icc (p.time v) (q.time v)) :=
    (mark_cont v.1).comp_continuousOn ((sol_cont hx).mono (fun _ hw => pos.le.trans hw.1))
  obtain ⟨u,hu,hb⟩ := exists_hasDerivAt_eq_slope (fun s => mark v.1 (x s))
    (fun s => bend v.1 (x s)) lt ct
    (fun _ hs => mark_deriv h.2.1 h.2.2 hx (pos.trans hs.1))
  rw [f,t,q.peak v g,p.peak v h,sub_zero,zero_div] at hb
  exact (p.tube v h x hx e u (by rw [abs_of_pos (sub_pos.mpr hu.1)]
                                 linarith only [hu.2,close])).ne hb

theorem Patch.close (h : v ∈ live p.box) (g : v ∈ live q.box)
    (d : |p.time v-q.time v| ≤ 0.00199) : p.time v = q.time v := by
  rcases lt_trichotomy (p.time v) (q.time v) with a|a|a
  · exact (no_second h g a (by linarith only [(abs_le.mp d).1])).elim
  · exact a
  · exact (no_second g h a (abs_le.mp d).2).elim

/-- Only one point of an overlap needs a numerical comparison. -/
theorem Patch.agree (h : v ∈ live p.box) (g : v ∈ live q.box)
    (corner : ∃ w ∈ live p.box ∩ live q.box, |p.time w-q.time w| ≤ 0.00191) :
    p.time v = q.time v := by
  obtain ⟨w,hw,d⟩ := corner
  have con := ((live_convex p.convex).inter (live_convex q.convex)).isPreconnected
  have ct : ContinuousOn (fun u => |p.time u-q.time u|) (live p.box ∩ live q.box) :=
    ((p.cont.mono inter_subset_left).sub (q.cont.mono inter_subset_right)).abs
  rcases le_or_gt |p.time v-q.time v| 0.00199 with a|a
  · exact close h g a
  obtain ⟨z,hz,eq⟩ := con.intermediate_value hw ⟨h,g⟩ ct
    (show (0.00199:ℝ) ∈ Icc |p.time w-q.time w| |p.time v-q.time v| from
      ⟨d.trans (by norm_num),a.le⟩)
  have f := close hz.1 hz.2 eq.le
  norm_num [f] at eq

theorem Patch.same (h : v ∈ live p.box) (g : v ∈ live q.box)
    (eq : p.time v = q.time v) : p.out v = q.out v := by
  obtain ⟨_,x,hx,e,f⟩ := p.hit v h
  have t := (q.hit v g).along (Patch.param h) hx le_rfl e
  rw [zero_add,←eq,f] at t
  have r := congrArg (read v.1) t
  rwa [read_put h.2.1 h.2.2 (B.amp_pos (B.sub (p.into v h))),
       read_put g.2.1 g.2.2 (B.amp_pos (B.sub (q.into v g)))] at r

end
end AGlob.Basin.Peak


/-!
The analytic error term in the derivative test. Restrict to a line of unit speed in the weighted section norm.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

open Metric
/-- Each component is measured *after* applying its output weight. The
first term bounds the slope of the polynomial and Cauchy controls the rest. -/
def RowTest (f : ℝ → ℝ) (t : ℝ) : Prop :=
  ∃ (r ε d : ℝ) (P : ℝ → ℝ) (e : ℂ → ℂ),
    0 < r ∧ HasDerivAt P d t ∧ DiffContOnCl ℂ e (ball (t:ℂ) r) ∧
    (∀ z ∈ sphere (t:ℂ) r, ‖e z‖ ≤ ε) ∧ |d| + ε/r < 1 ∧
    ∀ᶠ u in 𝓝 t, f u = P u + (e u).re

theorem RowTest.slope {f : ℝ → ℝ} {t : ℝ} (h : RowTest f t) :
    HasDerivAt f (deriv f t) t ∧ |deriv f t| < 1 := by
  obtain ⟨r,ε,d,P,e,hr,hp,he,hb,b,eq⟩ := h
  have der := (he.differentiableAt isOpen_ball (mem_ball_self hr)).hasDerivAt
  have g : HasDerivAt f (d+(deriv e (t:ℂ)).re) t :=
    (hp.add der.real_of_complex).congr_of_eventuallyEq eq
  have cost := Complex.norm_deriv_le_of_forall_mem_sphere_norm_le hr he hb
  rw [g.deriv]
  exact ⟨g,(abs_add_le ..).trans_lt ((add_le_add_right
    ((Complex.abs_re_le_norm _).trans cost) _).trans_lt b)⟩

/-- Endpoints of the segment need only continuity, so that face points
at which the extension changes do not require a separate derivative. -/
def Along (f : ℝ → ℝ) (l : ℝ) : Prop :=
  ContinuousOn f (Icc 0 l) ∧ ∀ t ∈ Ioo (0:ℝ) l, RowTest f t

theorem Along.shrinks {f : ℝ → ℝ} {l : ℝ} (h : Along f l) (hl : 0 < l) :
    dist (f 0) (f l) < l := by
  obtain ⟨t,ht,v⟩ := exists_hasDerivAt_eq_slope f (deriv f) hl h.1
    (fun s hs => (h.2 s hs).slope.1)
  have w := (h.2 t ht).slope.2
  rw [v,sub_zero,abs_div,abs_of_pos hl,div_lt_iff₀ hl,one_mul] at w
  rwa [dist_comm,Real.dist_eq]

def Rows (f : ℝ → Coord) (l : ℝ) : Prop :=
  Along (fun t => (f t).1) l ∧ Along (fun t => (f t).2.1) l ∧ Along (fun t => (f t).2.2) l

theorem Rows.shrinks {f : ℝ → Coord} {l : ℝ} (h : Rows f l) (hl : 0 < l) :
    dist (f 0) (f l) < l :=
  max_lt (h.1.shrinks hl) (max_lt (h.2.1.shrinks hl) (h.2.2.shrinks hl))

def chord (u v : Coord) (l t : ℝ) := u+(t/l) • (v-u)

def LineBounds (f : Coord → Coord) (w : Coord ≃L[ℝ] Coord) (u v : Coord) : Prop :=
  let l := dist (w u) (w v)
  Rows (fun t => w (f (chord u v l t))) l

theorem LineBounds.shrinks {f : Coord → Coord} {w : Coord ≃L[ℝ] Coord} {u v : Coord}
    (h : LineBounds f w u v) (ne : u ≠ v) : dist (w (f u)) (w (f v)) < dist (w u) (w v) := by
  have d := dist_pos.mpr (w.injective.ne ne)
  have r := Rows.shrinks h d
  simpa only [chord,zero_div,zero_smul,add_zero,div_self d.ne',one_smul,add_sub_cancel] using r

end
end AGlob.Basin.Peak


/-!
Construct a single physical return map from a finite family of independently validated local event boxes.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 320000
set_option maxRecDepth 8192

def Patch.slice {B : Band} (p : Patch B) (b : ℝ) : Set Coord := {u | (b,u) ∈ p.box}

structure Cover (b : ℝ) (B : Band) where
  tiles : Set (Patch B)
  finite : tiles.Finite
  weight : Coord ≃L[ℝ] Coord
  covers : ∀ u ∈ B.rect, ∃ p ∈ tiles, u ∈ p.slice b
  test : ∀ p ∈ tiles, ∀ u ∈ B.rect ∩ p.slice b, ∀ v ∈ B.rect ∩ p.slice b, u ≠ v →
    LineBounds (fun x => p.out (b,x)) weight u v
  corners : ∀ p ∈ tiles, ∀ q ∈ tiles, p ≠ q → (live p.box ∩ live q.box).Nonempty →
    ∃ a ∈ live p.box ∩ live q.box, |p.time a-q.time a| ≤ 0.00191

namespace Cover
variable {b : ℝ} {B : Band} (c : Cover b B)

/-- A finite upper bound follows at each fixed parameter without a uniform
return time assumption across the bands. -/
theorem bounded (hb : b ∈ Ioo (0:ℝ) 1) :
    ∃ H, ∀ p ∈ c.tiles, ∀ u ∈ B.rect ∩ p.slice b, p.time (b,u) ≤ H := by
  have one (p : Patch B) : ∃ H, ∀ u ∈ B.rect ∩ p.slice b, p.time (b,u) ≤ H := by
    have cl : IsClosed (p.slice b) := p.closed.preimage (continuous_const.prodMk continuous_id)
    have ct : ContinuousOn (fun u => p.time (b,u)) (B.rect ∩ p.slice b) :=
      p.cont.comp (continuous_const.prodMk continuous_id).continuousOn
        (fun _ hu => ⟨hu.2,hb⟩)
    obtain ⟨H,h⟩ := (B.compact.inter_right cl).bddAbove_image ct
    exact ⟨H,fun u hu => h (mem_image_of_mem _ hu)⟩
  choose H k using one
  obtain ⟨z,hz⟩ := (c.finite.image H).bddAbove
  exact ⟨z,fun p hp u hu => (k p u hu).trans (hz (mem_image_of_mem H hp))⟩

theorem single (hb : b ∈ Ioo (0:ℝ) 1) {u : Coord} {p q : Patch B} (hp : p ∈ c.tiles)
    (hq : q ∈ c.tiles) (x : u ∈ p.slice b) (y : u ∈ q.slice b) :
    p.out (b,u) = q.out (b,u) := by
  by_cases e : p = q
  · rw [e]
  have g : (b,u) ∈ live p.box := ⟨x,hb⟩
  have h : (b,u) ∈ live q.box := ⟨y,hb⟩
  exact Patch.same g h (Patch.agree g h (c.corners p hp q hq e ⟨_,g,h⟩))

theorem glued (hb : b ∈ Ioo (0:ℝ) 1) :
    ∃ P : Coord → Coord, ∀ p ∈ c.tiles, ∀ u ∈ B.rect ∩ p.slice b, P u = p.out (b,u) := by
  classical
  have w : ∀ u ∈ B.rect, ∃ y : Coord, ∀ p ∈ c.tiles, u ∈ p.slice b → y = p.out (b,u) := by
    intro u hu
    obtain ⟨q,hq,y⟩ := c.covers u hu
    exact ⟨q.out (b,u), fun _ hp x => c.single hb hq hp y x⟩
  choose! P hP using w
  exact ⟨P,fun p hp u hu => hP u hu.1 p hp hu.2⟩

include c in
theorem result (hb : b ∈ Ioo (0:ℝ) 1) : Nonempty (ReturnData b B) := by
  obtain ⟨P,hP⟩ := c.glued hb
  obtain ⟨H,hH⟩ := c.bounded hb
  have localize (u : Coord) (hu : u ∈ B.rect) :
      ∃ p ∈ c.tiles, (b,u) ∈ live p.box ∧ P u = p.out (b,u) := by
    obtain ⟨p,hp,x⟩ := c.covers u hu
    exact ⟨p,hp,⟨x,hb⟩,hP p hp u ⟨hu,x⟩⟩
  refine ⟨⟨P,H,c.weight,?_,?_,?_,?_,?_⟩⟩
  · intro u hu
    obtain ⟨p,_,x,_⟩ := localize u hu
    exact (p.start (b,u) x).2
  · intro u hu
    obtain ⟨p,_,x,e⟩ := localize u hu
    rw [e]
    exact p.into (b,u) x
  · intro u hu
    obtain ⟨p,hp,x,e⟩ := localize u hu
    rw [e]
    exact ⟨_,⟨p.delay _ x,hH _ hp u ⟨hu,x.1⟩⟩,p.hit (b,u) x⟩
  · intro u hu
    obtain ⟨p,_,x,e⟩ := localize u hu
    rw [e]
    exact p.negative (v:=(b,u)) x
  · refine ⟨⟨(fun p => Patch.slice p b) '' c.tiles,c.finite.image _,?_,?_,?_⟩⟩
    · intro u hu
      obtain ⟨p,hp,x⟩ := c.covers u hu
      exact ⟨_,mem_image_of_mem _ hp,x⟩
    · rintro _ ⟨p,hp,rfl⟩
      exact p.closed.preimage (continuous_const.prodMk continuous_id)
    · rintro _ ⟨p,hp,rfl⟩ u hu v hv ne
      change dist (c.weight (P u)) (c.weight (P v)) < dist (c.weight u) (c.weight v)
      rw [hP p hp u hu,hP p hp v hv]
      exact (c.test p hp u hu v hv ne).shrinks ne

end Cover

end
end AGlob.Basin.Peak


/-!
From finite-time integrations in either coordinate system to reaches in the original positive orthant.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {b a T : ℝ} {x : ℝ → Pt} {z : State} {u : Coord}

def shift (b a : ℝ) (x : Pt) : Pt :=
  ![pw b+a*x 0,qw b+a*x 1,qw b+a*x 2,qw b/b+a*x 3]

def scaled (b a : ℝ) (x : Pt) : Pt :=
  ![-(pw b+a*x 0)*(x 0+kon x),
    gg*((qw b/b+a*x 3)*x 0)+gg*(pw b*x 3)-(dd+qw b+a*x 2)*x 1-qw b*x 2,
    ee*(x 1-x 2),ff*(x 1-x 3)]

theorem unscale (bp : 0 < b) (a : ℝ) (x : Pt) :
    Entry.rhs b (shift b a x) = a • scaled b a x := by
  have v := mul_div_cancel₀ (qw b) bp.ne'
  have r : gg*pw b*(qw b/b) = (dd+qw b)*qw b := by
    rw [pq_rel bp.le,mul_comm b,mul_assoc,v]
  funext i
  fin_cases i <;> simp [Entry.rhs,shift,scaled,kon,shiftQ]
  · linear_combination -(pw b+a*x 0)*pqi_sum bp
  · linear_combination r
  · ring
  · linear_combination -ff*v

theorem scaled_walk (bp : 0 < b)
    (h : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (scaled b a (x t)) (Icc 0 T) t) :
    Entry.Walk b (fun t => shift b a (x t)) T := by
  intro t ht
  rw [unscale bp]
  have d := hasDerivWithinAt_pi.mp (h t ht)
  apply hasDerivWithinAt_pi.mpr
  intro i
  fin_cases i
  · exact ((d 0).const_mul a).const_add (pw b)
  · exact ((d 1).const_mul a).const_add (qw b)
  · exact ((d 2).const_mul a).const_add (qw b)
  · exact ((d 3).const_mul a).const_add (qw b/b)

theorem walk_hit (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z)
    (ht : 0 ≤ T) (h : Entry.Walk b x T) (start : x 0 = Entry.encode z) :
    Hit (nw b) z T (Entry.restore (x T)) := by
  obtain ⟨y,e,d,_⟩ := Entry.initial_value (nw_pos hb.1.le hb.2) (nw_lt hb.1 hb.2.le) hz
  have r := ((Entry.encode_forward hb.1 hb.2 d).walk T).unique h
    ((congrArg Entry.encode e).trans start.symm) (show T ∈ Icc (0:ℝ) T from ⟨ht,le_rfl⟩)
  exact ⟨ht,y,d,e,(Entry.restore_encode (y T)).symm.trans (congrArg Entry.restore r)⟩

/-- Scalar event information in the coordinates used by the numerical integration. -/
def Event (b : ℝ) (z : State) (T : ℝ) (u : Coord) : Prop :=
  0 ≤ T ∧ ∃ x : ℝ → Pt, Entry.Walk b x T ∧ x 0 = Entry.encode z ∧
    Entry.rhs b (x T) 1 = 0 ∧ read b (Entry.restore (x T)) = u

theorem Event.hit (hb : b ∈ Ioo (0:ℝ) 1) (hz : InNonnegOrthant z)
    (h : Event b z T u) (ha : 0 < u.1) : Hit (nw b) z T (put b u) := by
  obtain ⟨ht,x,d,e,f,rfl⟩ := h
  have hx := walk_hit hb hz ht d e
  have hm : mark b (Entry.restore (x T)) = 0 := by
    rwa [mark,Entry.encode_restore]
  have pos : 0 < Entry.encode (Entry.restore (x T)) 1 := by
    change 0 < amp b (Entry.restore (x T)) at ha
    unfold amp at ha
    exact (qw_pos hb.1 hb.2.le).trans (sub_pos.mp ha)
  have nn : 0 ≤ Entry.encode (Entry.restore (x T)) 2 :=
    div_nonneg (endpoint ⟨T,hx⟩ 2) (Entry.factor_pos 2).le
  have good : 0 < Entry.encode (Entry.restore (x T)) 3 := by
    change gg * Entry.encode (Entry.restore (x T)) 3 * Entry.encode (Entry.restore (x T)) 0 -
      (dd+Entry.encode (Entry.restore (x T)) 2)*Entry.encode (Entry.restore (x T)) 1 = 0 at hm
    have goal := (mul_pos (add_pos_of_pos_of_nonneg dd_pos nn) pos).trans_eq (sub_eq_zero.mp hm).symm
    have n : 0 ≤ Entry.encode (Entry.restore (x T)) 0 :=
      div_nonneg (endpoint ⟨T,hx⟩ 0) (Entry.factor_pos 0).le
    by_contra! no
    exact goal.not_ge (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos gg_pos.le no) n)
  rw [put_read ha (add_pos pos (shift_pos hb.1 hb.2)) good hm]
  exact hx

theorem put_nn (hb : b ∈ Ioo (0:ℝ) 1) (ha : 0 < u.1) (hz : 0 < Z b u)
    (hw : 0 < W b u) : InNonnegOrthant (put b u) := by
  have hy : 0 < Y b u := add_pos (qw_pos hb.1 hb.2.le) ha
  have hx : 0 < X b u := div_pos (mul_pos (add_pos dd_pos hz) hy) (mul_pos gg_pos hw)
  intro i
  apply mul_nonneg (Entry.factor_pos i).le
  fin_cases i
  · exact hx.le
  · exact hy.le
  · exact hz.le
  · exact hw.le

end
end AGlob.Basin.Peak


/-!
The two minimum-section input types really are physical states. Weakening any of the four transport tests to a selected finite-time event suffices.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {b : ℝ} {B : Band} {z : Pt} {u : Coord}

theorem phys_nn (bp : 0 < b) (h0 : 0 ≤ Uc b z) (h1 : 0 ≤ qw b*z 1)
    (h2 : 0 ≤ qw b*z 2) (h3 : 0 ≤ physW b z) : InNonnegOrthant (physical b z) := by
  rw [←Entry.restore_state bp]
  intro i
  apply mul_nonneg (Entry.factor_pos i).le
  fin_cases i
  · exact h0
  · exact h1
  · exact h2
  · exact h3

theorem up_nn (hb : b ∈ Ioo (0:ℝ) 1) (k : UpPoint b z) :
    InNonnegOrthant (physical b z) := by
  obtain ⟨_,_,a,d,r,_,w,_⟩ := k
  exact phys_nn hb.1 (le_trans (by norm_num) d.1) (by rw [a]; norm_num)
    r.1 ((shift_pos hb.1 hb.2).le.trans w)

theorem low_nn (hb : b ∈ Ioo (0:ℝ) 1) (k : TroughPoint b z) :
    InNonnegOrthant (physical b z) := by
  obtain ⟨a,d,_,_,_,r,_,s,hs,t,ht,j⟩ := k
  dsimp only at j
  obtain ⟨y,z₀,w,e,_⟩ := j
  have y0 := lt_trans (by norm_num : (0:ℝ) < 0.09) a
  have h := mul_lt_mul_of_pos_left d (qw_pos hb.1 hb.2.le)
  have ap : 0 < (qw b-0.09)*r := by linarith only [h,y]
  have z1 : 0 < qw b*z 2 := by linarith only [y0,y,z₀,mul_nonneg ap.le hs.1]
  have w1 : 0 < physW b z := by
    rw [w]
    exact mul_pos (add_pos y0 (shift_pos hb.1 hb.2))
      (add_pos_of_pos_of_nonneg zero_lt_one (mul_nonneg ap.le ht.1))
  have p := (mul_pos (add_pos dd_pos z1) y0).trans_eq e.symm
  refine phys_nn hb.1 ?_ y0.le z1.le w1.le
  by_contra! no
  exact p.not_ge (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos gg_pos.le no.le) w1.le)

theorem entry_pos (hu : u ∈ entry b) : 0 < u.1 := by
  rcases hu with ⟨_,a,_⟩|⟨_,a,_⟩|⟨_,a,_⟩|⟨_,a,_⟩|⟨_,a,_⟩
  · exact a.1
  all_goals exact lt_of_lt_of_le (by norm_num) a.1

def Moves (b : ℝ) (z : State) (S : Set Coord) : Prop :=
  ∃ v ∈ S, ∃ t, Event b z t v

/-- All four jobs after contraction. Ratio inequalities and individual
component bounds refer to the readout at an actual zero of the event function. -/
structure Transfers (b : ℝ) (B : Band) : Prop where
  lower : ∀ u ∈ B.wide, InNonnegOrthant (put b u) → u.1 < B.l →
    Moves b (put b u) {v ∈ B.wide | 1.00000005 < v.1/u.1 ∧ v.1 < B.h}
  upper : ∀ u ∈ B.wide, InNonnegOrthant (put b u) → B.h < u.1 →
    Moves b (put b u) {v ∈ B.wide | B.l < v.1 ∧ v.1/u.1 < 0.99999995}
  intermediate : ∀ u ∈ entry b, InNonnegOrthant (put b u) →
    u ∈ B.wide ∨ Moves b (put b u) B.wide
  trough : ∀ z, TroughPoint b z → Moves b (physical b z) (entry b)
  upward : ∀ z, UpPoint b z → Moves b (physical b z) (entry b)

theorem Transfers.approach (k : Transfers b B) (hb : b ∈ Ioo (0:ℝ) 1) : Approach b B where
  lower u hu n l := by
    obtain ⟨v,⟨h,a,c⟩,t,e⟩ := k.lower u hu n l
    exact ⟨v,h,⟨t,e.hit hb n h.1.1⟩,by unfold stepSize; linarith only [(lt_div_iff₀ hu.1.1).mp a],c⟩
  upper u hu n l := by
    obtain ⟨v,⟨h,c,a⟩,t,e⟩ := k.upper u hu n l
    exact ⟨v,h,⟨t,e.hit hb n h.1.1⟩,c,by unfold stepSize; linarith only [(div_lt_iff₀ hu.1.1).mp a]⟩
  intermediate u hu n := by
    rcases k.intermediate u hu n with d|⟨v,h,t,e⟩
    · exact .inl d
    · exact .inr ⟨v,h,t,e.hit hb n h.1.1⟩
  trough z hz := by
    obtain ⟨v,h,t,e⟩ := k.trough z hz
    exact ⟨v,h,t,e.hit hb (low_nn hb hz) (entry_pos h)⟩
  upward z hz := by
    obtain ⟨v,h,t,e⟩ := k.upward z hz
    exact ⟨v,h,t,e.hit hb (up_nn hb hz) (entry_pos h)⟩

end
end AGlob.Basin.Peak


/-!
The remaining local hypotheses. They concern finite-time integration and enclosures exclusively.
-/
namespace AGlob.Basin.Peak
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

/-- Each row needs only independent boxwise bounds. Cover.result constructs
a single continuous map over the entire contracting section. -/
def LocalEvents : Prop :=
  ∀ r ∈ rows, ∀ h : Good r, ∀ b : ℝ, 0.87899 ≤ b → b < 1 → r.covers b →
    Nonempty (Cover b (r.band h)) ∧ Transfers b (r.band h)

theorem LocalEvents.checks (v : LocalEvents) : Checks := by
  intro r hr h b lo hi cut
  have hb : b ∈ Ioo (0:ℝ) 1 := ⟨lt_of_lt_of_le (by norm_num) lo,hi⟩
  obtain ⟨⟨c⟩,s⟩ := v r hr h b lo hi cut
  exact ⟨c.result hb,s.approach hb⟩

/-- The boxwise criterion gives the entire remaining interval. -/
theorem wide_of_events (v : LocalEvents) :
    0.00081641545 < nw 0.87899 ∧ nw 0.87899 < 0.00081641546 ∧
      ∀ N : ℝ, 0 < N → N ≤ nw 0.87899 → UniqueRegime N :=
  wide_result v.checks

end
end AGlob.Basin.Peak

#print axioms AGlob.Basin.Section.cycle
#print axioms AGlob.Basin.Peak.Tiled.global
#print axioms AGlob.Basin.Peak.full_table
#print axioms AGlob.Basin.Peak.overlap
#print axioms AGlob.Basin.wide_result
#print axioms AGlob.Basin.Peak.Patch.agree
#print axioms AGlob.Basin.Peak.Patch.same
#print axioms AGlob.Basin.Peak.RowTest.slope
#print axioms AGlob.Basin.Peak.LineBounds.shrinks
#print axioms AGlob.Basin.Peak.Cover.result
#print axioms AGlob.Basin.Peak.scaled_walk
#print axioms AGlob.Basin.Peak.Event.hit
#print axioms AGlob.Basin.Peak.Transfers.approach
#print axioms AGlob.Basin.Peak.LocalEvents.checks
#print axioms AGlob.Basin.Peak.wide_of_events
```
