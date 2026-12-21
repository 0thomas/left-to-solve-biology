# A Lean proof of the global periodic regime for 0.0008164 ≤ N < N₀

For the [AAS problem](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture), the Lean proof below establishes part (b) **for every real parameter**

$$
\boxed{0.0008164 \le N < N_0}.
$$

Here $N_0$ is the exact first threshold. The proof includes
$0.000819194611143281390411<N_0<0.000819194611143281390412$.
There is a strictly positive nonconstant periodic solution. Its orbit is unique up to translation of time among nonconstant periodic solutions with $U(0)>0$. It is orbitally asymptotically stable. Every nonnegative solution with $U(0)>0$ outside the stable set of the positive equilibrium tends in distance to this orbit.

This is an extension of [my earlier note, desk #17681](https://github.com/0thomas/left-to-solve-biology/blob/9503d61c3025e866e58ddb72b919dc48ac51b216/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-2.md). The new interval has width about $2.795\cdot 10^{-6}$ and reaches the overlapping cutoff in [PR #590](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/590), since $0.00081641545<N(0.87899)<0.00081641546$. No conclusion for the rest of the subcritical interval is assumed or proved here. The proof does not claim hyperbolicity or convergence to an asymptotic phase.

**Main declarations.** `AGlob.Basin.Spin.global_cycle` and `AGlob.Basin.Spin.nonempty_interval`. The statement `UniqueRegime` unfolds to the equilibrium, cycle, orbital stability, attraction, and time translation assertions. This note contains the new Lean source and exact instructions for reconstructing one independently replayable file from two immutable notes.

**Provenance.** By @0thomas with Codex (GPT-6). [@rdrd111, desk #7774](https://github.com/rdrd111/left-to-solve-biology/blob/daa09f1b5532da2d0e1fa3f45fd511a248f623a3/notes/oncolytic-virotherapy-abernathy-conjecture/rdrd111-5.md) supplied the much wider computer-assisted argument, the energy and the integer Gram data. I formalized the four interpolated energy checks and used a different local construction. It works with a polynomial evaluated directly on the original real slice, keeping the raw squared radius in the resonance. The proof bounds the difference between the two squared radii along rays and never has to solve for the inverse of that polynomial. The entire result here is checked over the reals in Lean, including all coefficient bounds.

## Entry and the two scales

Use $d=\delta_I$, $e=\delta_E$, $f=\delta_V$, $k=e/c$, $g=\alpha d/f$, $m=kg$. Write

$$
L(b)=gm+g(1+k)b+b^2,\quad v=(g-db)/L(b),\quad
q=bv,\quad p=b(d+q)/g,\quad N(b)=fm(1-b)v .
$$

Write $B$ for the critical value of $b$. The parameter decreases with $b$. Normalizing to $(U/p,I/(kq),E/q,(V-N/f)/(mq))$, subtracting the vector of ones and applying the fixed inverse eigenbasis at $B$ gives real coordinates $x_1,\ldots,x_4$. This exposition uses one-based indices. Put $\delta=b-B$. Rational comparison gives $0<\delta\le0.00035$. For $0<\delta\le2\cdot 10^{-16}$ the prior proof `Edge.near_cycle` applies directly. The new argument covers $2\cdot10^{-16}\le\delta\le0.00035$.

The energy in `Window.V` consists of a logarithmic term and an interpolated polynomial correction. Write $t=\delta/0.00035$. Multiplication by $L(b)$ makes the dissipation a polynomial in $t$ of degree at most three. Four coefficient inequalities in the Bernstein basis suffice. The kernel checks the integer Gram factors, the barrier multipliers, and a margin covering coefficient errors in `Window.check0` through `Window.check3`. The real soundness proof is `Window.Pass.holds` and the interpolation is `Window.certificate`. On the limiting set the resulting estimate is

$$
-\dot V\ \ge\ 0.04\rho^4+0.03\sigma^2-0.00064751\rho^2,\qquad
\rho^2=x_1^2+x_2^2,\quad \sigma^2=x_3^2+x_4^2.
$$

On this compact set $U$ is bounded away from zero. At an energy maximum the derivative vanishes, giving a point with $\rho<0.1273$ and $\sigma<0.010$. This last assertion is `Window.close_point`. Only one such point is needed.

## Polynomial rotating coordinate

Let $\zeta=x_1-i x_2$, $S=(2x_3,2x_4)$, $X=(\zeta,\bar\zeta,S_1,S_2)$, $r=\|X\|_\infty$. The field in these variables is $F+\delta W_b$ with $F$ the endpoint field. Exact rational divided differences avoid dividing an interval by an interval containing zero.

The new variable is $Z=\zeta+H(X)+\delta K(X)$, where $H$ has degrees two through six and $K$ degrees one through three. The lists `hPC` and `kPC` encode Gaussian rational coefficients with denominator $10^{18}$. Define $\tau=\max(|Z|,\|S\|_\infty)$. Direct differentiation gives

$$
\dot Z=(a+i\Omega+G|\zeta|^2)Z+E,\qquad
a+i\Omega=i\omega+\delta\kappa,\qquad E=E_0+\delta E_1 .
$$

Here $0.89\delta\le a\le0.000314$, $1.18<\Omega<1.19$, $\Re G<-0.18$, $|G|<0.34$. The exact constants are `coeffG` and `coeffK`. `Spin.Plane.normal` is the polynomial identity, and `Spin.Plane.deriv` relates it to every forward solution, including the right derivative at the initial time.

For a polynomial with degree-wise absolute coefficient sums bounded by $c_n$, the value at norm at most $r$ is bounded by $\sum c_n r^n$, and a Lipschitz bound on this ball is $\sum n c_n r^{n-1}$. These two statements are proved by induction over monomials in `Spin.Below.val` and `Spin.Below.der`. The complex coefficient estimate $\max(u,v)+0.415\min(u,v)$ uses absolute values $u,v$ of the two parts. Tests `testP`, `testS`, `testSlow`, `testB` and `testE` apply these estimates to the offset, stable velocities after removing the diagonal terms, and both residuals. Every coefficient in these tests is computed by kernel reduction with outward-rounded intervals. The way the observable was discovered is irrelevant to validity.

## Why these bounds imply the result

1. **Entry and trapping.** Take the outer domain $r\le0.19$, $\tau\le0.14565$. The polynomial bounds give $0.767r\le\tau$ and $0.1273+\sup_{r\le0.1273}|Z-\zeta|<0.14565$. Thus the entry point is in its interior and the raw boundary cannot be active. On each active face for $0.05\le\tau\le0.14565$ the derivative of the squared face radius is negative. The two central estimates use $|E|\le0.003r^3$ for $0.04\le r\le0.08$ and $|E|\le0.023r^3$ for $0.08\le r\le0.19$. The slow and fast stable directions are bounded separately. All active faces are included at ties. Compactness and stationarity of the maximum on the limit set give eventual entry into $\tau\le0.05$.
2. **Differences.** Put $D=\max(|\Delta Z|,\|\Delta S\|_\infty)$. In the inner domain, $r\le1.062\tau$, $\|\Delta X\|_\infty\le1.14D$, $|Z-\zeta|\le0.07\tau$ and $|\Delta(Z-\zeta)|\le0.14D$. If $\tau_1,\tau_2\le u\le0.05$, `res_diff` gives $|\Delta E|\le0.006(a+u^2)D$. The nonlinear part of the central velocity changes by at most $0.007D$, and each stable one by at most $1.65D$. Both stable eigenvalues are below $-1.7$. Maximizing the squared stable difference minus the squared central difference on a compact set swept out by solutions now gives strict separation for distinct points.
3. **Common rays.** Write $R=|Z|^2$ and $\chi=|\zeta|^2-R$. At equal direction on a separated set, $D$ equals the difference of radii. Expanding the differences of squares before taking absolute values gives $|\Delta\chi|\le0.22|\Delta R|$ (`chi_diff`). At a stationary minimum on a nonzero limiting set, $R>a$ by outward radial growth below that level. In the comparison with the larger radius squared at least $a$, `q_diff` gives $|\Delta(E/Z)|\le0.025|\Delta R|$. Consequently the error $G\chi+E/Z$ in the logarithmic velocity changes by at most $(0.34\cdot0.22+0.025)|\Delta R|<0.1|\Delta R|$ for unequal radii. The angular speed is between 1 and 1.2 and the logarithmic radial growth per angle is strictly smaller at the larger radius.
4. **The orbit.** Apply the compact-set argument from [desk #17681](https://github.com/0thomas/left-to-solve-biology/blob/9503d61c3025e866e58ddb72b919dc48ac51b216/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-2.md) to a nonzero limiting set and then to unions of such sets. Positive rotation and the common-ray comparison force one periodic orbit. An interior seed in the strict cone gives existence. The comparison with a whole trapped neighborhood gives orbital stability. `Spin.Panel.regime` and `Spin.interval` connect this argument to the entry theorem and both parameter scales.

## Credits and exact replay

Other dependencies are [@brightburrow's definitions, PR #10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/10), [@Sy-Zhang's characteristic polynomial reduction, PR #219](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/219), and @rdrd111's [desk #6754](https://github.com/rdrd111/left-to-solve-biology/blob/a078f662ee6ebaa9f453a03beea53dcea8600e75/proofs/oncolytic-virotherapy-abernathy-conjecture.lean), [PR #502](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/502) and [PR #1127](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1127). The model is from [Abernathy, Abernathy and Stevens, section 5](https://www.aimspress.com/fileOther/PDF/Math/math-05-05-265.pdf#page=14).

Use the biology repository at Lean 4.33.1 with Mathlib `0df444a360eaa60ab8c11dca51a86af692955474` and its build cache. From the repository root, the following commands extract the two Lean blocks and replace the single local import by its source. Verify the pinned hashes before replay.

```sh
work=$(mktemp -d)
curl -fLsS 'https://raw.githubusercontent.com/0thomas/left-to-solve-biology/9503d61c3025e866e58ddb72b919dc48ac51b216/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-2.md' -o "$work/base.md"
cp notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-3.md "$work/next.md"
python3 - "$work" <<'PY'
from hashlib import sha256
from pathlib import Path
import sys
w = Path(sys.argv[1])
def extract(name, digest):
    data = (w / name).read_bytes().split(b"\n```lean\n",1)[1].split(b"\n```\n",1)[0] + b"\n"
    if sha256(data).hexdigest() != digest:
        raise ValueError(name)
    return data
a = extract('base.md','4532c74237ba42af67bd2fb7c5daa908059351628bc963547b7e659e062dadff')
b = extract('next.md','0d21d371d2c3c699b0983e598489ecea8fdd88768b9c27d84eba3f2007c64589')
body = a[a.index(b'namespace Bio.'):a.index(b'#print axioms')]
src = b.replace(b'import AASNearHopf\n',body)
if sha256(src).hexdigest() != '80fd0e66d075ba103ff09b0c44441308316bddb5a479d18b794d744ca81cc026':
    raise ValueError('assembled proof')
(w / 'AASGlobal.lean').write_bytes(src)
PY
lake env lean -j3 -DautoImplicit=false -DrelaxedAutoImplicit=false "$work/AASGlobal.lean"
```

All 41 axiom reports should use at most `propext`, `Classical.choice` and `Quot.sound`. The note format check alone does not run Lean. Independent review of the statement and replay are requested.

```lean
/-
Global periodic attraction on the full one-sided interval 0.0008164 ≤ N < N₀
for the Abernathy–Abernathy–Stevens system, with orbital stability and uniqueness
up to time translation. By @0thomas with Codex (GPT-6).
Main results AGlob.Basin.Spin.global_cycle and AGlob.Basin.Spin.nonempty_interval.
The proofs require no hypotheses on external numerical computations.

Model by @brightburrow (PR #10), polynomial reduction by @Sy-Zhang (PR #219).
The endpoint, energy certificate, barriers, and forward initial value theory
build on @rdrd111 (desk #6754 and PRs #502, #1127). The interpolated energy
and integer Gram data are due to @rdrd111, desk #7774. That argument also
inspired the rotation comparison. The formalized energy, rotating observable,
complex polynomial enclosures, residual estimates, and global compact-set
argument are provided here, including the previous two-scale edge proof.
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
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic.IntervalCases
import Mathlib.Analysis.Complex.RealDeriv
import AASNearHopf

/-!
Simple integer arithmetic for the broader interval. Data are from @rdrd111 desk #7774.
All polynomial products are checked by the kernel.
-/
namespace AGlob.Basin.Window
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def constI (n : Int) := IB.point (n*10000000000)
def dec (n : Int) := (n:ℝ)/100000000000000
theorem enclosed (n : Int) : (constI n).holds (dec n) := by
  unfold constI dec IB.point IB.holds baseS
  push_cast
  constructor <;> exact le_of_eq (by ring)
def listP (xs : List K) (ds : List Int) : MP := (xs.zip ds).map (fun v => (v.1,constI v.2))
theorem represented (ks : List K) (ds : List Int) : ∃ f, Cov (listP ks ds) f := by
  induction ks generalizing ds with
  | nil => exact ⟨_,Cov.nil⟩
  | cons k ks ih =>
    cases ds with
    | nil => exact ⟨_,Cov.nil⟩
    | cons a t =>
      obtain ⟨f,hf⟩ := ih t
      exact ⟨_,Cov.cons (t:=(k,constI a)) (enclosed a) hf⟩

def colGram (ks : List K) (xs : List (List Int)) : MP :=
  xs.foldr (fun col acc => madd (msq (listP ks col)) acc) []
def sumGram (ks : List K) : List MP → List (List (List Int)) → MP
  | g::gs,c::cs => madd (mmul g (colGram ks c)) (sumGram ks gs cs)
  | _,_ => []

theorem col_nn (ks : List K) (xs : List (List Int)) (x : Pt) :
    IsNN (colGram ks xs) x := by
  induction xs with
  | nil => exact IsNN.nil _
  | cons c cs ih =>
    obtain ⟨f,h⟩ := represented ks c
    have e : IsNN (msq (listP ks c)) x := ⟨_,h.sq,sq_nonneg _⟩
    exact e.add ih

theorem sum_nn (ks : List K) (xs : List (List (List Int))) (x : Pt)
    {gs : List MP} (hg : ∀ g ∈ gs, IsNN g x) :
    IsNN (sumGram ks gs xs) x := by
  induction gs generalizing xs with
  | nil => exact IsNN.nil _
  | cons g gs ih =>
    cases xs with
    | nil => exact IsNN.nil _
    | cons c cs =>
      exact ((hg g (by simp)).mul (col_nn _ _ _)).add (ih _ (fun h hh => hg h (by simp [hh])))

def othersK : List K :=
  [⟨1,0,1,0⟩,⟨0,1,1,0⟩,⟨0,0,2,0⟩,kr,⟨1,0,0,1⟩,⟨0,1,0,1⟩,⟨0,0,1,1⟩,⟨0,0,0,2⟩]
def centerK := kx::⟨2,0,0,0⟩::ky::⟨1,1,0,0⟩::⟨0,2,0,0⟩::kz::othersK
def stableK := ⟨2,0,0,0⟩::⟨1,1,0,0⟩::⟨0,2,0,0⟩::kz::othersK
def gates : List MP :=
  [madd oneG (ml boxT0),madd oneG (ml boxT1)] ++ gl1 ++ gl2

structure Factor where
  center : List (List Int)
  other : List (List (List Int))
def Factor.pol (w : Factor) := madd (colGram centerK w.center) (sumGram stableK gates w.other)

theorem Factor.nonneg (w : Factor) {A : Basis4} (h : Exact4 A)
    {x : Pt} (hx : Feasible (mv A.T x)) : IsNN w.pol x := by
  obtain ⟨a,b,c⟩ := gl_nn h.ht hx
  refine (col_nn ..).add (sum_nn _ _ _ ?_)
  intro p hp
  rcases List.mem_append.mp hp with g|g
  · rcases List.mem_append.mp g with k|k
    · exact a p (List.mem_cons_of_mem oneG k)
    · exact b p k
  · exact c p g

end
end AGlob.Basin.Window


/-!
The energy and Gram factors of @rdrd111, desk #7774, in increasing monomial-key
order. Columns of the lower triangular factors are stored separately.
-/
namespace AGlob.Basin.Window
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def logNum : Int := 14417818728943
def polyK : List K := [⟨2, 0, 0, 0⟩, ⟨3, 0, 0, 0⟩, ⟨4, 0, 0, 0⟩, ⟨1, 1, 0, 0⟩, ⟨2, 1, 0, 0⟩, ⟨3, 1, 0, 0⟩, ⟨0, 2, 0, 0⟩, ⟨1, 2, 0, 0⟩, ⟨2, 2, 0, 0⟩, ⟨0, 3, 0, 0⟩, ⟨1, 3, 0, 0⟩, ⟨0, 4, 0, 0⟩, ⟨1, 0, 1, 0⟩, ⟨2, 0, 1, 0⟩, ⟨3, 0, 1, 0⟩, ⟨0, 1, 1, 0⟩, ⟨1, 1, 1, 0⟩, ⟨2, 1, 1, 0⟩, ⟨0, 2, 1, 0⟩, ⟨1, 2, 1, 0⟩, ⟨0, 3, 1, 0⟩, ⟨0, 0, 2, 0⟩, ⟨1, 0, 2, 0⟩, ⟨2, 0, 2, 0⟩, ⟨0, 1, 2, 0⟩, ⟨1, 1, 2, 0⟩, ⟨0, 2, 2, 0⟩, ⟨0, 0, 3, 0⟩, ⟨1, 0, 3, 0⟩, ⟨0, 1, 3, 0⟩, ⟨0, 0, 4, 0⟩, ⟨1, 0, 0, 1⟩, ⟨2, 0, 0, 1⟩, ⟨3, 0, 0, 1⟩, ⟨0, 1, 0, 1⟩, ⟨1, 1, 0, 1⟩, ⟨2, 1, 0, 1⟩, ⟨0, 2, 0, 1⟩, ⟨1, 2, 0, 1⟩, ⟨0, 3, 0, 1⟩, ⟨0, 0, 1, 1⟩, ⟨1, 0, 1, 1⟩, ⟨2, 0, 1, 1⟩, ⟨0, 1, 1, 1⟩, ⟨1, 1, 1, 1⟩, ⟨0, 2, 1, 1⟩, ⟨0, 0, 2, 1⟩, ⟨1, 0, 2, 1⟩, ⟨0, 1, 2, 1⟩, ⟨0, 0, 3, 1⟩, ⟨0, 0, 0, 2⟩, ⟨1, 0, 0, 2⟩, ⟨2, 0, 0, 2⟩, ⟨0, 1, 0, 2⟩, ⟨1, 1, 0, 2⟩, ⟨0, 2, 0, 2⟩, ⟨0, 0, 1, 2⟩, ⟨1, 0, 1, 2⟩, ⟨0, 1, 1, 2⟩, ⟨0, 0, 2, 2⟩, ⟨0, 0, 0, 3⟩, ⟨1, 0, 0, 3⟩, ⟨0, 1, 0, 3⟩, ⟨0, 0, 1, 3⟩, ⟨0, 0, 0, 4⟩]
def coeff0 : List Int :=
  [92791090635529, -8902788695092, -2308618551400, 0, 75142882517128, 53209881752400, 100000000000000,
    -76541001545974, 773314207472000, 119577799338950, -402893772582100, 129579157645800, 5029736031000,
    225087755357400, 121602162733100, 0, 1275491605038600, 446587582458100, -277543560290400,
    -1128014517969500, 389680601436000, 529276915383556, 565181261301100, 208529934721300,
    -845397916702000, -295796513933400, 412842234771800, -58012537584100, -36028738170200,
    25529990944200, 3679161568400, 49860845656, -342170802415400, 113297616877700, 0, 421541775536600,
    363878562857200, 209822172105500, 101259731080200, -102349152826700, -152099067715157,
    116692223633800, -243691049388900, 329918852508900, -428210829830600, -164507886376900,
    -37505290719600, 35644998269800, 102503189155200, 9060544037000, 533664605745932, 21548469407600,
    424197331423100, -202699492932300, 99183245985300, 20418114545600, -11037883643600,
    -190566052768200, -8653526821200, 32142383546300, 1771139468900, -56878312821400, -2511657764800,
    7575673607800, 5996878171300]
def poly0 := listP polyK coeff0
def coeff1 : List Int :=
  [92823030065914, -8938798591008, -2308618551400, -42949551630, 75616481461970, 53209881752400,
    99968060569615, -76899757446986, 773314207472000, 119511658771701, -402893772582100,
    129579157645800, 5362119063110, 225087755357400, 121602162733100, -125031844506, 1275491605038600,
    446587582458100, -277543560290400, -1128014517969500, 389680601436000, 529328155327528,
    565181261301100, 208529934721300, -845397916702000, -295796513933400, 412842234771800,
    -58012537584100, -36028738170200, 25529990944200, 3679161568400, 161523242918, -342170802415400,
    113297616877700, -202842645616, 421541775536600, 363878562857200, 209822172105500, 101259731080200,
    -102349152826700, -152080035424251, 116692223633800, -243691049388900, 329918852508900,
    -428210829830600, -164507886376900, -37505290719600, 35644998269800, 102503189155200, 9060544037000,
    533625243958788, 21548469407600, 424197331423100, -202699492932300, 99183245985300, 20418114545600,
    -11037883643600, -190566052768200, -8653526821200, 32142383546300, 1771139468900, -56878312821400,
    -2511657764800, 7575673607800, 5996878171300]
def poly1 := listP polyK coeff1
def factor0 : Factor :=
  ⟨[[2544602130002, 3, 6, 3, -1, 14, 0, 0, 0, -39, 0, 0, 0, 0], [0, 2, 2544602130001, -3, 3, -28, 0, 0, 0,
    34, 0, 0, 0, 0], [0, 2379597822, 0, 11791030675, -2857323940, 229172733125, 4195785681, -6769077519,
    -3586341521, -5902307394, 3628449938, -5285258197, -3079064675, 5191574362], [0, -15938537733, 0,
    32143905198, 10297228191, 0, -6813197400, -967907655, 2954978319, 261199220094, 21374669097,
    -8578098178, -11138069917, 6199491898], [0, 225224331035, 0, -4951080152, -2187613499, 0,
    1648244501, -413632897, -1005332252, 0, -3600931074, 1189840291, 1888196187, -881240423], [0, 0, 0,
    239109497812, 1230027996, 0, 2064090321, -9029514824, -2854716138, 0, 14615286984, -10718426217,
    -9274444635, 9645504244], [0, 0, 0, 0, -1555610676, 0, 224594867379, -2231208217, -1151643756, 0,
    -527889184, -1013081021, -310358114, 1114272823], [0, 0, 0, 0, 1429933026, 0, 0, -3307626283,
    -546806328, 0, 228201022219, -4160669435, -4379394770, 3979426192], [0, 0, 0, 0, 224475960061, 0, 0,
    1568907795, 704245342, 0, 0, -403161141, -618286716, -166218131], [0, 0, 0, 0, 0, 0, 0,
    226229912786, 1113537341, 0, 0, 1243452472, 1928956794, -2070401647], [0, 0, 0, 0, 0, 0, 0, 0,
    1928417223, 0, 0, 227883126213, 4384361843, -6561528594], [0, 0, 0, 0, 0, 0, 0, 0, 224595429045, 0,
    0, 0, -848089969, -1015465471], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 228453802147, -6704067686], [0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 229796678544]],
   [[[-48281763283200, 433982450104576, -2408724685444, 192234343242068, -1065770182642, -193463723991577,
    -51274140035638, 341885418178655, 204611306717379, -83854647292297, -70637491118134,
    -7039629591282], [-121310342463640, 302289768689648, 46490995364361, 0, -88483866937232,
    -105964114277787, 73120983337961, 520569217331825, 336168151815382, -4139981992785,
    -130573177898734, -40233365464143], [2194127033955, -5301794692998, -7315482546146, 0,
    -771166570151, -25093974709156, -25742337375327, 0, -8839162962061, 68091120094812, 147583100832296,
    -14902632650315], [0, 980469931354, 902676203980, 0, 147418748664, 3086835331220, 3190651699783, 0,
    1111193020891, -8736653558206, -18771127439467, 1913479217578], [0, 0, 55195470544, 0, 331846521518,
    226621481531, 209886453980, 0, 28239498009, -643810876087, -1343457140500, 147656424517], [0, 0,
    546396303627, 0, 0, 1903939540462, 1915890630106, 0, 752832059182, -4779761741389, -10518989826855,
    1047020969889], [0, 0, 428338215433, 0, 0, 725012215839, 697790795599, 0, 0, -1798313416619,
    -3919844282516, 402312954343], [0, 0, 0, 0, 0, 864101258779, 709121649825, 0, 0, -1854048577046,
    -4025133241210, 417911795809], [0, 0, 0, 0, 0, 0, -239690171235, 0, 0, 889074160215, 1602438096590,
    -174790270125], [0, 0, 0, 0, 0, 0, 356655072963, 0, 0, 0, -237281833771, 12854372580], [0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 679956217485, -52051702368], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 326656177638]],
    [[12696900038807, 81571765084332, -9718779713253, 66431755660978, 20828258467681, -39662659124794,
    -35331273614110, 34551794427659, -27155452354557, 25309001652509, 39447613435917, -5991169542860],
    [-26914871337846, 63505546728100, 12253397468497, 0, -26400964031571, -15208129622498,
    17713476717159, 114403292642437, 81682617324252, -4957759843474, -36671714315751, 2119881105804],
    [339693235167, 48092689370, -26056920624, 0, 56194686369, -39449836064, -67502441371, 0,
    -122252791691, 40480028183, 92846396001, -10609572067], [0, 465597671352, -25294335963, 0,
    53984696049, -118347955096, -97863827494, 0, -58824615028, 71799666262, 105165724523, -16711764329],
    [0, 0, -24392950763, 0, 343886901476, -32514392108, -61861898155, 0, -118853069327, 36343019389,
    86752434230, -9681209392], [0, 0, 36965697655, 0, 0, 37110373238, 89751893064, 0, 426344503941,
    -50776421000, -130749895576, 13956359547], [0, 0, 319304085164, 0, 0, 9647448903, 15488828073, 0, 0,
    -9406660494, -21196611586, 2428055904], [0, 0, 0, 0, 0, 334117553016, 31426580056, 0, 0,
    -22570004421, -35704975411, 5456548512], [0, 0, 0, 0, 0, 0, -25192080737, 0, 0, 325081530782,
    32846312058, -4958806174], [0, 0, 0, 0, 0, 0, 335145787380, 0, 0, 0, -48300446978, 5918063632], [0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 346941224235, -7639456724], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    317246153705]], [[74302595557228, 110399651963027, -94199194102621, 196814690753657,
    102584581952737, -129439866776965, 2681948621279, -248190781020935, 25773687559233, 45211095395560,
    8586917765478, -12155485432297], [-1580665862031, 4290164146578, 813405360437, 0, 721773906395,
    -2662328167025, -5192861578129, 7782148553814, -1657030021535, 3854988502193, 19257265416619,
    -5485678580563], [324995266377, 12296282652, -19466917501, 0, 17934535023, -19145495548,
    10906697473, 0, 8467881068, 1009697500, -37424510630, 8556231613], [0, 537451549188, -70125268440,
    0, 158933576565, -290463678284, -263444647721, 0, -54745315893, 251422364573, 999418974409,
    -295939900009], [0, 0, -28552452466, 0, 341001415001, -77870447362, -52411952407, 0, -7845108527,
    57296615909, 202190402817, -61141681858], [0, 0, -4037029157, 0, 0, 19822752775, 36334244238, 0,
    323770932504, -26785949578, -137642058964, 37856063641], [0, 0, 327150849414, 0, 0, 34994337054,
    6783647067, 0, 0, -16509663943, -29923947453, 10867764353], [0, 0, 0, 0, 0, 372300176248,
    87055094196, 0, 0, -86185160001, -331844095397, 98948447520], [0, 0, 0, 0, 0, 0, -76549504908, 0, 0,
    351929056132, 287455351182, -84984575945], [0, 0, 0, 0, 0, 0, 357053959492, 0, 0, 0, -287074589718,
    82109438598], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 634254249973, -135662048160], [0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 326829349994]], [[79358285442594, 64650043813664, -63714688874765, 167934632764723,
    67622779054112, -61980727006902, -32489078882901, -209605943217681, -114223641095538,
    17548418407989, 64502195862851, 15635826719856], [-7666510258036, 19852909774990, 3675380554865, 0,
    -5992697144530, -7377212814182, 53317010008, 38896239826203, 21798398051065, 9187976414572,
    4666546320369, -10335133818363], [330204238057, 39555786338, -23579581323, 0, 23720553579,
    -30194814082, -13386620168, 0, -32476165093, 13441138417, 29603290550, -569480182], [0,
    478555054691, -43816399179, 0, 26485021697, -147189887350, -39581835693, 0, 66926346621,
    109196676724, 124171098003, -79155543265], [0, 0, -16088813364, 0, 325035467029, -15958055467,
    -8557174913, 0, -29308482592, 4844443761, 16816781581, 3705382285], [0, 0, 18154784800, 0, 0,
    -9896554678, 5512831800, 0, 355507890651, 20125617760, 913968108, -28144531050], [0, 0,
    323537454767, 0, 0, 21171666091, 8402257674, 0, 0, -10695297166, -20222357979, 2700325545], [0, 0,
    0, 0, 0, 342118915973, 14844172136, 0, 0, -34704182482, -44024635781, 22623737777], [0, 0, 0, 0, 0,
    0, -8239565690, 0, 0, 329174950115, 28374555208, -19421678650], [0, 0, 0, 0, 0, 0, 318822235362, 0,
    0, 0, -12523035230, 3637496625], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 335525301231, -16393938658], [0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 324296182961]], [[163610204763092, 175951658143714, -202714049858999,
    349651738892529, 201985515384139, -370784788793900, 20239192711909, -539089793301318,
    110439611646215, 110188761192260, -72330460390374, 19885946825042], [-291571933391734,
    563341465990323, 144114320126337, 0, 60636021364496, -47952030536113, 52476467997375,
    957080298158213, -67872211465017, -129526674981669, -72479553084664, 71613211665277],
    [16904448895330, -25694102203618, 14852012445631, 0, -24940727982165, 54368729029484,
    -57414168636759, 0, 53259850705124, -35407770132072, 15452597349977, 15477545669553], [0,
    728698863501, -243034088137, 0, 431182972442, -873958358732, 718314937451, 0, -601095085177,
    443659234318, -249547512030, -151408518883], [0, 0, -146912074149, 0, 438361903220, -479442612799,
    544777090810, 0, -515679869695, 353542830478, -129758249475, -164247941144], [0, 0, 114496799600, 0,
    0, 404298744033, -596045827029, 0, 741561838852, -374811427085, 111042828585, 199931751442], [0, 0,
    336235227154, 0, 0, 94980054008, -64360295102, 0, 0, -52614203450, 22745121248, 16643508852], [0, 0,
    0, 0, 0, 429312175504, -149299723474, 0, 0, -104753317944, 52183752667, 34795886743], [0, 0, 0, 0,
    0, 0, 101409936736, 0, 0, 355144335366, -16902157362, -39299843629], [0, 0, 0, 0, 0, 0,
    384530403478, 0, 0, 0, -21582301356, -41849953795], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 322682436719,
    -640886623], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 326837197761]], [[76288408862372, -28375845848336,
    -61728929042433, 101761936960507, 52565984765284, -59702673085055, -33949340214536,
    -296765319828303, -47498556648849, 752412921707, 6399513945621, 6419599176039], [-39142322566062,
    98306217436185, 27019635817790, 0, -11369944506482, 1865196639136, -1495100958434, 174891140796168,
    54752953397738, -46830229703222, -31084523878996, 31458532870983], [1373446154044, -1524950151586,
    1984395501518, 0, 1658972905313, 6126693022707, -5435963555916, 0, -7747985560625, -11680815706292,
    28514670824517, -84099483686990], [0, 675641859072, -295141515983, 0, -155481506201, -947921512103,
    655289451642, 0, 1157253603503, 1396318672432, -3956850691201, 11489935877686], [0, 0, 292915913779,
    0, 488842752791, 868537505870, -864940889329, 0, -1107791350251, -1874048271181, 4265468546918,
    -12684755922984], [0, 0, -263360340404, 0, 0, -772140077150, 706847454837, 0, 1050931430096,
    1540072468982, -3628758029315, 10750798942568], [0, 0, 334942342161, 0, 0, 80919556192,
    -58081995542, 0, 0, -142099711752, 325369472789, -971445889507], [0, 0, 0, 0, 0, 403417746878,
    -117578073547, 0, 0, -269549640433, 654435080155, -1934631201817], [0, 0, 0, 0, 0, 0, 183979194677,
    0, 0, 579032391508, -731071899729, 2242460349480], [0, 0, 0, 0, 0, 0, 340200236756, 0, 0, 0,
    -176449213588, 533748163971], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 644079590123, -1417466664948], [0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 873794040550]], [[7496516745599, 1745589267396, -3268159929849,
    11908326687112, 5259718142442, 147650519808, -2991220932324, -22853406355446, -456848325417,
    -7293374643874, -29706584745185, 9831808624463], [-618251157459, 2008955730507, 859544088928, 0,
    -774839359334, -166916178381, -369812573852, 5098543160680, 2627138490368, 2091573829894,
    -3355574688943, -2028024460738], [342759933440, 91771134956, 118042860, 0, 22660962378, -4278572048,
    -43503583673, 0, 93939161484, 6945009108, -420261475552, 20606127554], [0, 436637212289,
    25594609012, 0, 13042464190, -13336246904, -79435471338, 0, 227515948647, 72391485281,
    -760692838533, -27332396670], [0, 0, -6848045377, 0, 322472878093, -409305243, -8436096762, 0,
    3905742354, -14889957204, -82787387029, 21581181063], [0, 0, 19687110627, 0, 0, -7537118622,
    -48824494044, 0, 398984521266, 54408824480, -468082536338, -27355132812], [0, 0, 319532049125, 0, 0,
    -404281590, -1121695274, 0, 0, 15312955017, -9448630930, -15925399402], [0, 0, 0, 0, 0,
    317189397576, 1480718385, 0, 0, -2462930100, 12697283808, 1605816311], [0, 0, 0, 0, 0, 0,
    -4890916902, 0, 0, 335733013880, -40751758201, -37227371785], [0, 0, 0, 0, 0, 0, 324819751801, 0, 0,
    0, 160059123268, -5824310440], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 763075309947, -26090985760], [0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 335467318868]], [[-16510157320391, 144054947862143, -9950233136850,
    63761768301327, 24318284143814, -81626914907652, 3515508891058, 98236459919433, 71547335394042,
    5609754195689, -27587792184213, 15056061992328], [-18847907932127, 47383251636999, 9605122815760, 0,
    -6866469259757, -10341976069323, 4549372329972, 85087295603970, 32720130052286, -8715687863314,
    -20533056365978, 15717026824853], [376670474304, -229796374542, 288140760273, 0, -280722977561,
    997928940452, -1775938096740, 0, -147345921591, -1081319112019, 4329121231959, -501211850581], [0,
    690719255455, -350967765482, 0, 384615706249, -1206422787251, 1690568529965, 0, 265000463084,
    1089326512850, -4151015166511, 468484771238], [0, 0, -307599417246, 0, 493028528373, -985427157145,
    1831213076667, 0, 77716505100, 1129610712588, -4442912973734, 490830044584], [0, 0, -42706344880, 0,
    0, -174190025983, 270244232899, 0, 342923039251, 161475809266, -666870805243, 84671792720], [0, 0,
    407318577930, 0, 0, 517108173423, -1006625951650, 0, 0, -615301715867, 2439338794676,
    -270545466954], [0, 0, 0, 0, 0, 723874229040, -1160958567021, 0, 0, -698699471178, 2817585623001,
    -321705855533], [0, 0, 0, 0, 0, 0, 524131988019, 0, 0, 498889250995, -1264189932896, 148083546821],
    [0, 0, 0, 0, 0, 0, 546405762063, 0, 0, 0, -878792710825, 112909918220], [0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 700099223127, -73129180079], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 322432244845]]]⟩
def factor1 : Factor :=
  ⟨[[2094760173200, -6, 27, 239, -152, 220, 0, 0, 0, 114, 0, 0, 0, 0], [0, 119, 2094760173227, -305, 87,
    -397, 0, 0, 0, -111, 0, 0, 0, 0], [0, 1393649518, 0, 7076075416, -1663600898, 226905569916,
    2499922938, -3976240451, -2130087812, -3449742123, 2115194884, -3250704632, -1966142166,
    3187401284], [0, -9823763567, 0, 19756194681, 6289226549, 0, -4194307518, -726709954, 1914877461,
    246131692539, 13178491994, -5062876383, -6698604053, 3628943223], [0, 224663912186, 0, -3317071734,
    -1408735222, 0, 1060307771, -200920721, -653093575, 0, -2401348327, 761036223, 1205225429,
    -556640217], [0, 0, 0, 233389178201, 971031952, 0, 1153875242, -5584581726, -1657507946, 0,
    9351936070, -6806670933, -6007872523, 6102892013], [0, 0, 0, 0, -970153306, 0, 224222038914,
    -1335198095, -725868827, 0, -409261377, -657716646, -214058440, 716822033], [0, 0, 0, 0, 1032763383,
    0, 0, -2101896479, -294039902, 0, 226602673214, -2708706221, -2882227482, 2560855403], [0, 0, 0, 0,
    224154572450, 0, 0, 886518492, 454592311, 0, 0, -261478662, -426013076, -80073273], [0, 0, 0, 0, 0,
    0, 0, 225198486435, 702715158, 0, 0, 919019901, 1299331458, -1383717227], [0, 0, 0, 0, 0, 0, 0, 0,
    1172624845, 0, 0, 226296697459, 2860139099, -4192745345], [0, 0, 0, 0, 0, 0, 0, 0, 224202806407, 0,
    0, 0, -426297196, -677415203], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 226575257116, -4148675572], [0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 227493975517]],
   [[[-49040437368161, 435617127171574, -2082381694445, 191920510194162, -1144980332115, -193822471983040,
    -50821227345942, 345180442246912, 205019082064346, -83693790917735, -70709785114342,
    -8408591535472], [-120420011621870, 299604197135771, 45957832652200, 0, -88600862669594,
    -105700988633281, 73000731092407, 516063973380281, 335973204928181, -3830810818804,
    -130529602936075, -39790199802641], [2115710852875, -5238815433218, -7094041437896, 0,
    -827302739492, -24721577014498, -25840791469481, 0, -9261626102477, 66783640848963, 146640843578994,
    -15580954380425], [0, 998353053861, 915969530007, 0, 160161542784, 3185146704057, 3353754815703, 0,
    1214953724808, -8958358268499, -19503153693792, 2089527755033], [0, 0, 62667689497, 0, 332731729573,
    257775166634, 245710629181, 0, 42518477738, -719850641169, -1529351449922, 174375283831], [0, 0,
    548988739900, 0, 0, 1943378078309, 1990191141432, 0, 798782408962, -4853804166278, -10823150616040,
    1136071335978], [0, 0, 414588603071, 0, 0, 657628683606, 644054660321, 0, 0, -1622702173538,
    -3583735751621, 387124997615], [0, 0, 0, 0, 0, 847986930568, 703261630294, 0, 0, -1799819402296,
    -3957306421899, 432372806734], [0, 0, 0, 0, 0, 0, -243034866804, 0, 0, 882804583077, 1606798170827,
    -183561872574], [0, 0, 0, 0, 0, 0, 357120367708, 0, 0, 0, -241905377339, 15187945802], [0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 683476571859, -55487566847], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 322982283970]],
    [[11974979074789, 81989889189201, -9322404139754, 65440340575563, 20021969619235, -39815264015504,
    -34743037013370, 37256483295840, -24941881824788, 25757686109338, 39082896530172, -6751736392759],
    [-27134695564718, 64106811155347, 12424058388638, 0, -26724016072077, -15386702425085,
    17823311424896, 115787662566765, 82572566301596, -5156200858720, -37274600325289, 2320162067737],
    [339884173107, 49038407063, -26345058752, 0, 56750638386, -40394843821, -68349415471, 0,
    -122935572310, 42201273961, 95095617458, -12088536982], [0, 464992375712, -25496050662, 0,
    54636186788, -119052698456, -99068503891, 0, -60378887591, 74602332233, 108810546073, -19406421461],
    [0, 0, -24658476757, 0, 344058065673, -33174510584, -62319177586, 0, -119156002685, 37668035806,
    88387525358, -10901913218], [0, 0, 37364420340, 0, 0, 38044850162, 89931463636, 0, 425922878009,
    -52236568413, -132200303579, 15412148218], [0, 0, 319298285822, 0, 0, 9699956659, 15678820761, 0, 0,
    -9797704677, -21786639003, 2836771630], [0, 0, 0, 0, 0, 334313605205, 31987040346, 0, 0,
    -23545718679, -37084170604, 6384785416], [0, 0, 0, 0, 0, 0, -26146418325, 0, 0, 325497780583,
    34291015952, -5534948894], [0, 0, 0, 0, 0, 0, 335252122871, 0, 0, 0, -49084469812, 6701655556], [0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 347513377906, -8437889968], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    317231698100]], [[74533894955274, 110507642632046, -94290349899026, 197336507506488,
    102971744792916, -129639057149530, 2547244354339, -248749919704076, 25597031414447, 45284259384140,
    8497170742528, -12020706405732], [-1320256687936, 3559944604416, 700634846711, 0, 615902583233,
    -2162173775077, -4437162001732, 6423773163016, -1586801980556, 3109864536105, 16358602612216,
    -4545102047591], [325036816124, 10716505754, -19296294257, 0, 17289721561, -18028959272,
    12523543133, 0, 9237395095, 56066745, -43225931173, 10013026541], [0, 538670471471, -68230462358, 0,
    160617505159, -288633196876, -273563101739, 0, -68742198570, 247415638897, 1030107006063,
    -297444601846], [0, 0, -28178381618, 0, 341197363421, -77664169476, -54502818161, 0, -10386835417,
    56530297864, 208335688330, -61467094668], [0, 0, -3899261165, 0, 0, 24387760777, 43160572856, 0,
    324906264616, -30875699868, -161461111213, 44011695867], [0, 0, 327062713325, 0, 0, 34086867180,
    6123301257, 0, 0, -15533126001, -27002000512, 9801071393], [0, 0, 0, 0, 0, 371007792071,
    88083435459, 0, 0, -82947024756, -333079960727, 96912158422], [0, 0, 0, 0, 0, 0, -76910338632, 0, 0,
    350063500995, 286705288958, -82530584950], [0, 0, 0, 0, 0, 0, 359402225386, 0, 0, 0, -300981770092,
    84180994284], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 642044016975, -135504508026], [0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 326255736135]], [[79502967651047, 65197619602166, -63731225394463, 168307824397203,
    68134412711321, -62134104980899, -32993495509768, -209215075292333, -114878048021498,
    17360094813654, 64412550760064, 15962486679950], [-6622516670442, 17212829489134, 3199649173482, 0,
    -5282017188183, -6500671399221, -74947920478, 33935920008036, 19128920303777, 8415632655319,
    4486480977660, -9475370963192], [330307965157, 40771139824, -23755782979, 0, 23962331299,
    -30886400888, -13793776390, 0, -32291943700, 14071332837, 30273037184, -1093814431], [0,
    477217678874, -43725464539, 0, 26445272488, -147327305021, -41380252953, 0, 66800547471,
    112799638653, 128105200589, -83340922225], [0, 0, -16182671126, 0, 325087816699, -15982420350,
    -8602060859, 0, -29440466050, 4704353997, 16656151795, 3866609411], [0, 0, 18267041681, 0, 0,
    -10213685470, 4942413121, 0, 355374691640, 21692604470, 3111929590, -29785466110], [0, 0,
    323512842229, 0, 0, 21173243274, 8645730625, 0, 0, -10843128846, -20399138595, 2886505136], [0, 0,
    0, 0, 0, 342294177241, 15501158504, 0, 0, -35809659060, -45114627685, 23866583585], [0, 0, 0, 0, 0,
    0, -8702935791, 0, 0, 329651805912, 28808108718, -20435942404], [0, 0, 0, 0, 0, 0, 318852919820, 0,
    0, 0, -12825558384, 4020098727], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 335058397651, -16742879328], [0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 324696284532]], [[162943802320324, 177398160265791, -202819491590098,
    349832530419745, 202149319776285, -371141369694803, 20690135277769, -537586971566535,
    110191183212089, 109993783624269, -72542023152994, 19590550214644], [-291478462722613,
    562926918161489, 144124960179064, 0, 60748342720977, -47267023341509, 52202677210427,
    955806784834265, -69302427372792, -130070799618164, -72103717713542, 71543018594417],
    [16849548523734, -25481136502608, 14638747468022, 0, -24658311409969, 53737407975322,
    -56743863070242, 0, 53018921697984, -34724417281620, 14829573774336, 16662463125931], [0,
    727077837779, -240400676863, 0, 427758521717, -865816449466, 709541697214, 0, -597972425213,
    434654483863, -241871673266, -165529952784], [0, 0, -145325985136, 0, 437130706272, -475259137855,
    539518182135, 0, -513961737396, 347593343162, -124363850659, -175734092443], [0, 0, 113812645707, 0,
    0, 403550712020, -594706799184, 0, 743196753697, -371404002316, 106043485013, 214250494103], [0, 0,
    336067782954, 0, 0, 93990204106, -63154276591, 0, 0, -51410174984, 21890685518, 17807656665], [0, 0,
    0, 0, 0, 428191145862, -147277933326, 0, 0, -102402250443, 50387401795, 37617585962], [0, 0, 0, 0,
    0, 0, 99974707825, 0, 0, 353514530968, -15574325554, -40616364842], [0, 0, 0, 0, 0, 0, 383969475144,
    0, 0, 0, -20038089143, -45070500769], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 321612568243, 345116960], [0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 326605333739]], [[77115416589265, -29287771243914, -61918644513021,
    102508470742240, 52777900162734, -59051190894506, -34870114155738, -300035254924343,
    -48337757119835, 202518984788, 5559172043670, 9141519820193], [-40198440525610, 101021515025899,
    27535318501053, 0, -11548794284023, 1270470408458, -1019114555827, 179417590554635, 56322290075905,
    -47273877027398, -32395241311557, 33959476718596], [1331302471776, -1425122937048, 1757021402592, 0,
    1723520784024, 5697494547506, -4803954550042, 0, -7663625449130, -11232864165581, 27015792762121,
    -83698256505692], [0, 669056160499, -266071979192, 0, -165621282937, -897069750492, 574865312453, 0,
    1155568360854, 1346929059938, -3788371446866, 11538012198916], [0, 0, 280032862391, 0, 509827541529,
    871456204797, -825054417901, 0, -1184915777980, -1937978751904, 4355360208365, -13607183956058], [0,
    0, -234848333476, 0, 0, -720736458351, 624001340766, 0, 1044939717437, 1478181418021,
    -3442649211853, 10712138982543], [0, 0, 332510922441, 0, 0, 70719719879, -45097806195, 0, 0,
    -123504152009, 282052384901, -884462613443], [0, 0, 0, 0, 0, 395851798058, -98522010422, 0, 0,
    -248870298333, 604622312457, -1875556532616], [0, 0, 0, 0, 0, 0, 169453137810, 0, 0, 574940105374,
    -710851845635, 2295358128768], [0, 0, 0, 0, 0, 0, 337129084700, 0, 0, 0, -157439548553,
    504219256110], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 638636983540, -1469285970107], [0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 907872678114]], [[7583679710023, 2440014784050, -3222274716131, 12366659273897,
    5391430788598, -41807516062, -3277748296308, -22288696314459, 66644474065, -7084109119515,
    -30379709231758, 9823687113071], [-708664969051, 2341305819601, 990159150846, 0, -880362135718,
    -223456775218, -464047120420, 5945264475526, 3069341438062, 2483605932036, -3721431559012,
    -2392813363397], [342730547994, 92571990246, -950856518, 0, 24788021370, -6758029256, -45039209794,
    0, 92207526077, 7181000729, -400108398051, 21600488985], [0, 436558880042, 23633448605, 0,
    16869564661, -17314442198, -82732534378, 0, 224317060074, 74131885353, -724794105356, -26591787685],
    [0, 0, -6790778884, 0, 322828282156, -823230298, -9905772196, 0, 6498686063, -14274864712,
    -90454693026, 21955100677], [0, 0, 18464218761, 0, 0, -10367226276, -49913561185, 0, 396527687570,
    55226020207, -436305154183, -27334692287], [0, 0, 319443673473, 0, 0, -695524141, -750035095, 0, 0,
    15337653905, -4282225095, -16182462162], [0, 0, 0, 0, 0, 316983067965, 2719363376, 0, 0,
    -2964852772, 22896320732, 1396871771], [0, 0, 0, 0, 0, 0, -5319568920, 0, 0, 335570874302,
    -39484533419, -36937120451], [0, 0, 0, 0, 0, 0, 325355290474, 0, 0, 0, 157924298304, -6322992153],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 730681449000, -27313267768], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    335434790212]], [[-16725386498406, 143609387621752, -9628569810040, 63187207234020, 23856243528720,
    -81065359816077, 3320512280043, 98765740423993, 71407441020433, 5966410218032, -27018858241753,
    14383183022659], [-18961078580680, 47672331538334, 9469391259256, 0, -6844510925960,
    -10804151301911, 5044830039941, 85463268711246, 33173842759404, -8546117501000, -21167899798733,
    15960198191845], [393899300435, -292966481929, 378789075268, 0, -382123553688, 1312309738712,
    -2271213223082, 0, -126361525916, -1506316325164, 5452215981916, -452556064764], [0, 711415380029,
    -400670893027, 0, 443353306059, -1381800150528, 1961634623793, 0, 229089118122, 1362075451905,
    -4740109926271, 379355080184], [0, 0, -345683368838, 0, 526275621378, -1121073975824, 2048349788198,
    0, 31906206991, 1367895616343, -4895004939765, 383610167821], [0, 0, -10651075280, 0, 0,
    -68629685420, 51647950225, 0, 338756774385, 33419466978, -134973943818, 19967433909], [0, 0,
    410801163021, 0, 0, 544024026604, -1031307908781, 0, 0, -683011800924, 2462390400310,
    -194847146932], [0, 0, 0, 0, 0, 741117865609, -1169883688017, 0, 0, -763421519017, 2797006786901,
    -231146540954], [0, 0, 0, 0, 0, 0, 523982040313, 0, 0, 516887855227, -1244295400205, 107716735718],
    [0, 0, 0, 0, 0, 0, 526091873705, 0, 0, 0, -799363896060, 79407240294], [0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 680060773706, -54305196348], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 321752858650]]]⟩
def factor2 : Factor :=
  ⟨[[1513404662746, -1860672136, 9660931515, 2157058102, 605511676, -2895798489, 0, 0, 0, 2957211059, 0, 0,
    0, 0], [0, 1092558023, 1510424788768, 1199615639, 1824079, 5292246030, 0, 0, 0, -3047057253, 0, 0,
    0, 0], [0, 1053522989, 0, 5372077409, -1256207050, 226104311390, 1914512018, -3024250876,
    -1596203541, -2645101891, 1538204823, -2442560804, -1514778661, 2379231873], [0, -7658029815, 0,
    15384800937, 4866429182, 0, -3248549868, -675625559, 1569076492, 240986227031, 10230594959,
    -3752501341, -5167596391, 2640115464], [0, 224447679045, 0, -2682116935, -1109243464, 0, 831768799,
    -119064844, -523589759, 0, -1924808255, 590235067, 949132866, -421991820], [0, 0, 0, 231253829447,
    827319672, 0, 865206095, -4379523093, -1185564060, 0, 7280306218, -5198215135, -4716297162,
    4610243360], [0, 0, 0, 0, -752691587, 0, 224088062777, -1023075423, -565405835, 0, -359426004,
    -521793116, -169883278, 562980223], [0, 0, 0, 0, 850870753, 0, 0, -1657322186, -168342879, 0,
    225968841929, -2026485356, -2263110211, 1886816838], [0, 0, 0, 0, 224033328851, 0, 0, 652221961,
    358579177, 0, 0, -202014527, -347886497, -58623184], [0, 0, 0, 0, 0, 0, 0, 224838867896, 535679621,
    0, 0, 759760218, 1057308138, -1103818618], [0, 0, 0, 0, 0, 0, 0, 0, 858457975, 0, 0, 225645335123,
    2163040984, -3123845932], [0, 0, 0, 0, 0, 0, 0, 0, 224055112784, 0, 0, 0, -304076098, -500931650],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 225859597323, -3076344375], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 226489848341]],
   [[[-49709059278356, 437119541982430, -1827464038492, 191668184568796, -1157609770469, -194202088336143,
    -50389679925455, 348096061869016, 205287876156224, -83521808144901, -70796727173913,
    -9701078372409], [-119610262216364, 297138787071202, 45491631134075, 0, -88747335910758,
    -105446862724681, 72853405450037, 511977519689880, 335848459549224, -3554970963358,
    -130481763430124, -39367029493161], [2025363186244, -5149764918611, -6873545597261, 0,
    -896033219987, -24336238808378, -25940616589624, 0, -9600062395274, 65473121532965, 145756842055013,
    -16266613615315], [0, 1018474269238, 936130008041, 0, 176478325964, 3310445928442, 3553617687116, 0,
    1325099847942, -9253305267585, -20430561722169, 2296578927447], [0, 0, 73319734597, 0, 333959931098,
    301453305267, 296010164131, 0, 61608247561, -826788539660, -1790824745103, 211648973243], [0, 0,
    551898293233, 0, 0, 1984122060114, 2070128881496, 0, 844291451613, -4933510781151, -11155133264917,
    1231833943290], [0, 0, 403845008089, 0, 0, 603732535603, 602130637988, 0, 0, -1482740386991,
    -3320256918734, 376919194607], [0, 0, 0, 0, 0, 834085942263, 700058906803, 0, 0, -1753110463358,
    -3906646237661, 448518770136], [0, 0, 0, 0, 0, 0, -246931364423, 0, 0, 877294376618, 1614255935610,
    -192931430012], [0, 0, 0, 0, 0, 0, 357714157625, 0, 0, 0, -247449069497, 17713357611], [0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 687931146975, -59533031480], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 321849064725]],
    [[11305957068143, 82271229442826, -8961866172628, 64440268891687, 19272083760943, -39934884647910,
    -34170517232607, 39716014949520, -22853472516731, 26169228551033, 38701305187566, -7484165306993],
    [-27330882091543, 64662266502338, 12589793507076, 0, -26999443045415, -15535901563224,
    17883508795968, 117094835043244, 83325389012501, -5356674749669, -37832166462429, 2521775859678],
    [340086522832, 49947016527, -26651273759, 0, 57351178805, -41352285383, -69234410467, 0,
    -123725090035, 43977963461, 97383502392, -13601166674], [0, 464448048260, -25756633059, 0,
    55280371945, -119841845713, -100166651117, 0, -61609513634, 77326029668, 112222671910,
    -22099356201], [0, 0, -24916588822, 0, 344295112159, -33840043574, -62920208056, 0, -119738028228,
    39112969077, 90202841811, -12191244320], [0, 0, 37633888994, 0, 0, 38795207560, 90332637606, 0,
    425934493003, -53887064759, -133933104305, 16941662027], [0, 0, 319322657728, 0, 0, 9851967152,
    15836965531, 0, 0, -10205201583, -22362025351, 3240091802], [0, 0, 0, 0, 0, 334582283185,
    32520204479, 0, 0, -24557861338, -38483405411, 7324363061], [0, 0, 0, 0, 0, 0, -27078915111, 0, 0,
    325955942383, 35876545320, -6110711514], [0, 0, 0, 0, 0, 0, 335381274222, 0, 0, 0, -49973040366,
    7539151782], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 348396866468, -9450660727], [0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 317257585715]], [[74743928089734, 110677039463882, -94373857489459, 197878555897805,
    103393543565650, -129865699683462, 2393750534600, -249242493031123, 25344002337603, 45370732214079,
    8481295192204, -11908814248113], [-1060693537342, 2831786303311, 579523354514, 0, 504661775975,
    -1678020119386, -3636163339812, 5082444677775, -1449857242675, 2372790506992, 13339400925362,
    -3581577156726], [325101752685, 8548278578, -19065648275, 0, 16376022902, -16488744831, 14737663765,
    0, 10397426337, -1129352135, -51305288580, 11873479533], [0, 540238371674, -66225769964, 0,
    162629588475, -286758310355, -284513659295, 0, -84676465714, 241209445103, 1064515984490,
    -297057865180], [0, 0, -27780506461, 0, 341478382947, -77512239542, -56957035075, 0, -13607308515,
    55470655983, 216058330711, -61617857455], [0, 0, -3843672924, 0, 0, 29432313191, 51719961896, 0,
    327154362368, -35189289735, -192066993028, 51041756023], [0, 0, 326983449279, 0, 0, 33166482572,
    5327147677, 0, 0, -14527424606, -23729807203, 8638807466], [0, 0, 0, 0, 0, 369566276662,
    88821408683, 0, 0, -78878117769, -333725540761, 93933095035], [0, 0, 0, 0, 0, 0, -76582595647, 0, 0,
    347744274658, 283887027524, -78960490360], [0, 0, 0, 0, 0, 0, 362234969438, 0, 0, 0, -317895517861,
    86038710473], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 652039259772, -134570579684], [0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 325638183052]], [[79641594805166, 65751581019384, -63740892795282, 168668209903969,
    68600062254865, -62286291011338, -33470324417037, -208745959659053, -115473623356199,
    17186045403235, 64309249315865, 16266522740761], [-5585722449877, 14581933684665, 2727887352085, 0,
    -4537905645230, -5581667538526, -181163718840, 28941727198199, 16381147538971, 7503126548305,
    4107716262771, -8443017250806], [330426877872, 42065911952, -23947679931, 0, 24226211330,
    -31622203990, -14270993417, 0, -32150211598, 14792772796, 31033142511, -1679448234], [0,
    475797190024, -43560359090, 0, 26514578930, -147204861866, -43259177369, 0, 66399953244,
    116109777477, 130910061200, -87076289567], [0, 0, -16276624585, 0, 325179342050, -16047988556,
    -8716838100, 0, -29728903945, 4609981650, 16623619044, 4014947983], [0, 0, 18375310086, 0, 0,
    -10405201392, 4524261989, 0, 355576843201, 23050146797, 4394692823, -31263219022], [0, 0,
    323491931684, 0, 0, 21173923628, 8858824355, 0, 0, -11021116221, -20530955372, 3084146797], [0, 0,
    0, 0, 0, 342456205644, 16187415868, 0, 0, -37014839395, -46117556391, 25148485014], [0, 0, 0, 0, 0,
    0, -9308187443, 0, 0, 330410292894, 29936456931, -21903580999], [0, 0, 0, 0, 0, 0, 318965382791, 0,
    0, 0, -13325790978, 4505267542], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 335190650604, -17664556354], [0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 325279113461]], [[162329950440638, 178832275577165, -202967814814843,
    350078284168744, 202327663509276, -371515018049307, 21094688341957, -536332758602865,
    109915674491138, 109863222808543, -72713575650616, 19320730063948], [-291409755422232,
    562582591709128, 144166671080298, 0, 60838471438441, -46622932647690, 51943445786985,
    954669758044070, -70642548347383, -130598437953301, -71787169289343, 71482604742728],
    [16792377541105, -25250217735496, 14419133159381, 0, -24399901450887, 53093275167027,
    -56054243780208, 0, 52799659609699, -34073575520011, 14127945244061, 17771962905509], [0,
    725307177932, -237642702778, 0, 424523445005, -857378665956, 700323782448, 0, -594833348579,
    425940710873, -233250710830, -178607987795], [0, 0, -143887317985, 0, 436307959580, -471682923008,
    534953171977, 0, -513384417409, 342560405025, -118310103139, -186952102752], [0, 0, 112931796620, 0,
    0, 402279119309, -592660273598, 0, 744938551117, -367919854994, 99974932309, 227865339547], [0, 0,
    335940315251, 0, 0, 93202625402, -62145856193, 0, 0, -50497815481, 21051590530, 18965073843], [0, 0,
    0, 0, 0, 427330819426, -145621294667, 0, 0, -100686673948, 48576916307, 40498615949], [0, 0, 0, 0,
    0, 0, 98661479630, 0, 0, 352537248632, -14369524094, -42264777106], [0, 0, 0, 0, 0, 0, 383490733031,
    0, 0, 0, -18502782420, -48041019383], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 321047945225, 800280277], [0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 327082207066]], [[77781981109666, -30021607257687, -61983371129596,
    103112989531626, 52900471444970, -58353698488206, -35740527225235, -302661139518591,
    -49075520863775, -266988364045, 4711567701990, 11666213883395], [-41252940268314, 103727654003383,
    28043702405579, 0, -11714330441296, 650148309513, -535198491927, 183940171658911, 57869173669956,
    -47655954848081, -33692510963203, 36408683803034], [1293967096612, -1337635562979, 1546383810855, 0,
    1776065944773, 5310091184513, -4242264089125, 0, -7551284207948, -10833556148808, 25677112015109,
    -83162094136541], [0, 663139365016, -238369848771, 0, -173751240893, -849548829471, 501589389974, 0,
    1147427566750, 1300771482067, -3631054358246, 11541914848408], [0, 0, 263304549765, 0, 529750472084,
    867041795346, -778749973653, 0, -1249111639128, -1989867389657, 4416179043753, -14425732925371], [0,
    0, -208249020850, 0, 0, -673913998050, 550121395590, 0, 1034992434880, 1422527991419,
    -3275078618572, 10651329801453], [0, 0, 330513180962, 0, 0, 62333203750, -34709651001, 0, 0,
    -107866508487, 246089859849, -806158320571], [0, 0, 0, 0, 0, 389686941704, -82643801717, 0, 0,
    -231880235584, 563438967144, -1824309988184], [0, 0, 0, 0, 0, 0, 156170580504, 0, 0, 571825664830,
    -694216635834, 2347995219871], [0, 0, 0, 0, 0, 0, 334548525546, 0, 0, 0, -140185098001,
    472922973664], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 634582735781, -1520059245459], [0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 942132568381]], [[7678043793627, 3076668561256, -3204101195553, 12808427299428,
    5537511100022, -233222358013, -3528789484355, -21856396764432, 525471925025, -6931289487732,
    -30940540208648, 9861893391913], [-792593023552, 2661566145416, 1118338733988, 0, -986213441788,
    -282593212369, -563020177190, 6787229841098, 3515921969629, 2902923742290, -4071193128415,
    -2781439130510], [342786384675, 93373214058, -1828079295, 0, 26474645576, -8862928294, -46301754927,
    0, 91309553626, 8039076292, -384630203149, 21898774021], [0, 436271729615, 21776728809, 0,
    19978822012, -20909671006, -85156106135, 0, 221830231196, 76459502084, -694060195970, -26824638785],
    [0, 0, -6875074140, 0, 323202386613, -1373404975, -11038607499, 0, 8290148327, -13916241074,
    -94939301597, 22415128214], [0, 0, 17514356701, 0, 0, -12649128530, -50783840149, 0, 395091280121,
    57016292297, -412376258783, -28282672038], [0, 0, 319407504229, 0, 0, -761483312, -465330992, 0, 0,
    15507890871, -596561403, -16561889423], [0, 0, 0, 0, 0, 317018941220, 3733753358, 0, 0, -3415477571,
    29803883524, 1214030183], [0, 0, 0, 0, 0, 0, -5981698289, 0, 0, 336109819813, -40375608799,
    -37698804232], [0, 0, 0, 0, 0, 0, 325806542030, 0, 0, 0, 155192358222, -6463826079], [0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 705023856069, -27661358805], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 335822199119]],
    [[-16971915496260, 143160172796826, -9274816911142, 62560295254858, 23355007336062, -80467664911370,
    3144489003276, 99419897296450, 71320417708526, 6277085140312, -26509193448252, 13776040370779],
    [-18998541522994, 47767913701183, 9301773818967, 0, -6797983203353, -11204375249917, 5498835191009,
    85499746295190, 33484549011001, -8356049401557, -21687347897733, 16119014184376], [407035416894,
    -337736966056, 447786234814, 0, -466180968792, 1560231602577, -2636843771010, 0, -80867546891,
    -1892339913351, 6245607968662, -307647403198], [0, 723533754893, -433038022679, 0, 487320614988,
    -1503615529395, 2129136383866, 0, 182044469314, 1591160828906, -5075330405509, 233650900431], [0, 0,
    -373227021578, 0, 554714115754, -1225490307439, 2197001555014, 0, -19893677901, 1582558661232,
    -5180644757472, 232851312894], [0, 0, 19240234080, 0, 0, 32382060121, -146627769997, 0,
    339980254718, -102873693279, 333828838288, -7366746081], [0, 0, 409662913275, 0, 0, 546725004499,
    -1007611902973, 0, 0, -720571991705, 2374648734527, -109133942633], [0, 0, 0, 0, 0, 748330153688,
    -1153890405611, 0, 0, -813174324106, 2722715105474, -135727785519], [0, 0, 0, 0, 0, 0, 520035578324,
    0, 0, 533803146007, -1217991784539, 66715982406], [0, 0, 0, 0, 0, 0, 507733283295, 0, 0, 0,
    -728628390032, 50678000931], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 661315469154, -36678776705], [0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 321507003095]]]⟩
def factor3 : Factor :=
  ⟨[[426746496570, -19801028962, 102810371533, 22955127477, 6443781294, -30816713030, 0, 0, 0, 31470249341,
    0, 0, 0, 0], [0, 18222537561, 380504703902, 8251401276, -1673217552, 71145290080, 0, 0, 0,
    -44573284368, 0, 0, 0, 0], [0, 1545787365, 0, 7860443963, -1829211747, 227273710119, 2814752980,
    -4420520142, -2345078132, -3907666233, 2200536659, -3557210910, -2218818288, 3479406463], [0,
    -10896072529, 0, 21887800371, 6869693437, 0, -4587885397, -1085164710, 2340902990, 248686349647,
    14544371704, -5223387663, -7349223295, 3697456457], [0, 224769905019, 0, -3662744949, -1521714557,
    0, 1148956096, -153513209, -759800004, 0, -2635477435, 787571202, 1289347474, -566741834], [0, 0, 0,
    234436398832, 1022822054, 0, 1381177078, -6335296344, -1710015982, 0, 10077359515, -7294156538,
    -6612780492, 6523215719], [0, 0, 0, 0, -1050247642, 0, 224297349142, -1472827032, -817884893, 0,
    -487957260, -793014905, -282127330, 845678204], [0, 0, 0, 0, 1112202824, 0, 0, -2335452267,
    -216986531, 0, 226887108326, -2679499151, -3079588419, 2523723359], [0, 0, 0, 0, 224191866375, 0, 0,
    941533256, 511704205, 0, 0, -234968243, -438758493, -124130638], [0, 0, 0, 0, 0, 0, 0, 225370954663,
    753553866, 0, 0, 1039941922, 1498577560, -1559287222], [0, 0, 0, 0, 0, 0, 0, 0, 1217674779, 0, 0,
    226518963855, 2952820942, -4427159025], [0, 0, 0, 0, 0, 0, 0, 0, 224257538002, 0, 0, 0, -439831613,
    -715556183], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 226781894885, -4221234153], [0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 227671214715]],
   [[[-50292601675054, 438495922759830, -1638973196159, 191473435090446, -1105782562369, -194598390677719,
    -49978894541344, 350651109224186, 205420478424737, -83348103411998, -70902853681907,
    -10918281515959], [-118879958877129, 294889892113199, 45089932096918, 0, -88921734177045,
    -105205460485170, 72681798585196, 508303846987263, 335786112295240, -3304089165419,
    -130431155291108, -38963513131214], [1924470575347, -5038023565689, -6652042375572, 0,
    -980574214300, -23937603089812, -26042315995082, 0, -9852367014087, 64157222949440, 144919890638586,
    -16957957165060], [0, 1041536024957, 963661117355, 0, 197639196084, 3466861003937, 3797235798112, 0,
    1443313257119, -9631727839666, -21585425363205, 2541638596401], [0, 0, 88018532974, 0, 335734433097,
    361475194578, 365616467333, 0, 87109090842, -973730974283, -2152051427624, 263745977369], [0, 0,
    554904091651, 0, 0, 2026000234617, 2155956070919, 0, 888785143191, -5018128191346, -11514640286598,
    1334693316763], [0, 0, 395536953405, 0, 0, 561608433065, 570710072481, 0, 0, -1373254397499,
    -3119842775162, 371860596964], [0, 0, 0, 0, 0, 822983055442, 700218413163, 0, 0, -1715220537604,
    -3876223009510, 467195503009], [0, 0, 0, 0, 0, 0, -251559242497, 0, 0, 872646088155, 1625294228485,
    -202917995281], [0, 0, 0, 0, 0, 0, 358559809632, 0, 0, 0, -254797470122, 20263462529], [0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 694009701328, -63592934147], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 323096421632]],
    [[10681961680005, 82443920737021, -8634443564032, 63436270955346, 18571073761437, -40031395203093,
    -33609033761434, 41970936587515, -20859796471838, 26545843882649, 38291314719845, -8188894867812],
    [-27505894084550, 65178026666816, 12750878262178, 0, -27233707050770, -15657570905561,
    17901804786857, 118332723719372, 83968580964535, -5568155612847, -38364300563433, 2732386900070],
    [340304950641, 50813768562, -26984471452, 0, 58005816549, -42339254908, -70172919186, 0,
    -124647214195, 45875861552, 99781294868, -15199440064], [0, 463972259398, -26072795945, 0,
    55912421221, -120715744020, -101142209669, 0, -62475714565, 79917155555, 115328639336,
    -24741190496], [0, 0, -25175930348, 0, 344619859122, -34519008604, -63678201325, 0, -120736840849,
    40700902995, 92287982126, -13535265008], [0, 0, 37767262152, 0, 0, 39334579600, 90950956501, 0,
    426573342336, -55707517122, -136162652697, 18497310361], [0, 0, 319378788763, 0, 0, 10114886016,
    15986020428, 0, 0, -10661558828, -22946739661, 3682540586], [0, 0, 0, 0, 0, 334942116184,
    33066477687, 0, 0, -25706996099, -39986185081, 8388435210], [0, 0, 0, 0, 0, 0, -28122180784, 0, 0,
    326717422593, 38001472859, -7184359097], [0, 0, 0, 0, 0, 0, 335523781304, 0, 0, 0, -50962961490,
    8456119415], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 349759639722, -10964860488], [0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 317594683910]], [[74934616074389, 110898307386919, -94449402874773, 198437828903996,
    103850528113041, -130114243140863, 2221742474202, -249676579262134, 25009142462823, 45467354296313,
    8538534230897, -11815437066201], [-788667785321, 2066205010004, 442893498626, 0, 379390719496,
    -1189079593635, -2738566053938, 3700808071623, -1220582565506, 1629889073879, 10019385439816,
    -2565815708048], [325225394615, 5375725171, -18735966105, 0, 14977598711, -14230112444, 18007720490,
    0, 12404568361, -2580232966, -63642578909, 14335300138], [0, 541980654767, -64075636536, 0,
    165051409001, -284645730671, -296278094167, 0, -103794530185, 231729666860, 1104308859013,
    -293913667730], [0, 0, -27357604841, 0, 341897090344, -77456250799, -59956451552, 0, -18005446537,
    53926254295, 226517778205, -61504207915], [0, 0, -3908791224, 0, 0, 35149243351, 62911182595, 0,
    331442830286, -39199185166, -234019540755, 58843555490], [0, 0, 326916913060, 0, 0, 32246693326,
    4368588007, 0, 0, -13511097297, -20052418520, 7384011119], [0, 0, 0, 0, 0, 367917429950,
    89015642055, 0, 0, -73729238988, -333258695351, 89713419696], [0, 0, 0, 0, 0, 0, -75004824800, 0, 0,
    345079120682, 276556913747, -74178343410], [0, 0, 0, 0, 0, 0, 365649030809, 0, 0, 0, -338984654769,
    87362976164], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 665707621896, -132014040757], [0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 325301803775]], [[79777911322442, 66302997894836, -63745915021481, 169016020649403,
    69023615696743, -62435823006472, -33921811976767, -208218882981635, -116026683402399,
    17025519375957, 64198104450011, 16548766945193], [-4518597710048, 11858926441385, 2237580082592, 0,
    -3733361098752, -4591164790967, -256771377768, 23711412166946, 13449484405191, 6411799255810,
    3539419404879, -7197431643554], [330578379749, 43438250834, -24155438378, 0, 24546368748,
    -32401593529, -14862198369, 0, -32143576071, 15704002843, 31844251968, -2385567868], [0,
    474270163757, -43333959607, 0, 26684225019, -146856121273, -45201267857, 0, 65746015487,
    119193949564, 132703499655, -90430551818], [0, 0, -16362206932, 0, 325336373095, -16135662587,
    -8961270051, 0, -30308855491, 4642406115, 16705125366, 4106829720], [0, 0, 18448141625, 0, 0,
    -10529588526, 4360488828, 0, 356322695143, 24058198973, 4846731942, -32519928639], [0, 0,
    323479144570, 0, 0, 21188559246, 9033866239, 0, 0, -11229728599, -20696917793, 3306816637], [0, 0,
    0, 0, 0, 342624762308, 16919132660, 0, 0, -38388578500, -47231605461, 26552104921], [0, 0, 0, 0, 0,
    0, -10219059551, 0, 0, 331670872828, 31942118294, -24158145300], [0, 0, 0, 0, 0, 0, 319203099592, 0,
    0, 0, -14094881121, 5206048718], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 336512974876, -19383665518], [0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 326168393668]], [[161765904368575, 180254202050984, -203154124740349,
    350385761499270, 202516836801177, -371904139724279, 21452263593761, -535313113786373,
    109617390649773, 109797763240379, -72848506133817, 19074247506823], [-291365628394617,
    562307768750794, 144239020693518, 0, 60906034795828, -46019524094430, 51698689461243,
    953668337338715, -71891667959199, -131109768791024, -71531038698771, 71438023315580],
    [16732826844036, -25003254566279, 14195965359531, 0, -24165527232053, 52447463521990,
    -55353524791806, 0, 52604640699344, -33466971949692, 13359896811881, 18833539211773], [0,
    723411835922, -234801775569, 0, 421491444051, -848816700343, 690801435319, 0, -591746615129,
    417695322553, -223845799284, -190980965806], [0, 0, -142635104957, 0, 435896118518, -468823747461,
    531168724594, 0, -513995872459, 338661319954, -111752529458, -198256514866], [0, 0, 111877747261, 0,
    0, 400609697759, -589998806853, 0, 746819656688, -364467693012, 92976543081, 241023567382], [0, 0,
    335866121255, 0, 0, 92669894864, -61367957217, 0, 0, -50022624155, 20226878034, 20227013883], [0, 0,
    0, 0, 0, 426771347661, -144359878503, 0, 0, -99926746805, 46785451072, 43676286968], [0, 0, 0, 0, 0,
    0, 97547741689, 0, 0, 352585346852, -13604943306, -44433311885], [0, 0, 0, 0, 0, 0, 383078392384, 0,
    0, 0, -16895416420, -50908973967], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 321080897598, 945426867], [0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 328327044787]], [[78303656383505, -30609785967627, -61934074423729,
    103579307065005, 52937268133099, -57608365454256, -36560167647103, -304708203169783,
    -49712904831423, -648521173332, 3842753657639, 14043357840631], [-42297800846848, 106406903417465,
    28539838079012, 0, -11866307960153, 3613530986, -43096799787, 188429984742278, 59392785366145,
    -47963911829637, -34978789702574, 38809105020517], [1260336448123, -1259834198649, 1350869745993, 0,
    1817711452148, 4958735131903, -3744652747961, 0, -7412411319355, -10476431370466, 24495091186289,
    -82505506432187], [0, 657773516758, -212124355428, 0, -180079631865, -805329434960, 435493322959, 0,
    1133645254314, 1258089375849, -3487685242666, 11509547971914], [0, 0, 243724374567, 0, 548457048015,
    857273382658, -729196826090, 0, -1300970685763, -2032764901315, 4459392737720, -15151580677333], [0,
    0, -183552186775, 0, 0, -631575704684, 484833293244, 0, 1021994675212, 1373334550393,
    -3128337818660, 10578512002164], [0, 0, 328867721446, 0, 0, 55424860472, -26405328288, 0, 0,
    -94665984357, 216056098367, -735169854315], [0, 0, 0, 0, 0, 384772870664, -69553430483, 0, 0,
    -218483076072, 530172010995, -1781840852125], [0, 0, 0, 0, 0, 0, 144164036260, 0, 0, 569943584127,
    -681691940023, 2401963434123], [0, 0, 0, 0, 0, 0, 332452043718, 0, 0, 0, -124696827540,
    440613682522], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 632511670251, -1571669309319], [0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 976014980233]], [[7766146366619, 3681748013079, -3203910263113, 13227567832549,
    5686497379486, -430391100552, -3743412843675, -21489010627513, 950850607121, -6824992996074,
    -31402638698430, 9929786561815], [-867476172427, 2964081270762, 1240432189782, 0, -1090723247277,
    -344874044524, -664209448633, 7607386346995, 3964289808358, 3345565450209, -4400969395864,
    -3191657635087], [342893083285, 94125399483, -2590246812, 0, 27810409530, -10694967933,
    -47311238655, 0, 91138053898, 9297732725, -372358374492, 21657255637], [0, 436095347305,
    19870594854, 0, 22618442707, -24477574377, -86776576219, 0, 220211604062, 78833936259,
    -667049522029, -27576309542], [0, 0, -7077884950, 0, 323596667406, -2041155512, -11846931535, 0,
    9430969640, -13854282178, -97140439573, 23006681376], [0, 0, 16734991307, 0, 0, -14561555108,
    -51532600892, 0, 394723799359, 59672660047, -394397770484, -30135827965], [0, 0, 319418910728, 0, 0,
    -599909003, -260342579, 0, 0, 15809062613, 1968274827, -17055022551], [0, 0, 0, 0, 0, 317323652524,
    4503248698, 0, 0, -3811948712, 33885065356, 1074179003], [0, 0, 0, 0, 0, 0, -6871764991, 0, 0,
    337544123944, -42167426914, -39911674341], [0, 0, 0, 0, 0, 0, 326180920123, 0, 0, 0, 152016714671,
    -6238757507], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 684675478460, -27555253472], [0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 336787546729]], [[-17248433337594, 142711411869234, -8891989387086, 61885445812045,
    22815802359090, -79836257724183, 2985671812848, 100194256174744, 71290154148256, 6541569920196,
    -26056296959840, 13235612027005], [-18960879725191, 47672075355672, 9102110159455, 0,
    -6725329763296, -11546539724451, 5918314703951, 85199360998169, 33652845134054, -8139839136244,
    -22110520658486, 16197010811204], [415909395415, -366186090642, 497470448073, 0, -533419354317,
    1748658452342, -2890942327377, 0, -20802189297, -2238296347781, 6764698988273, -92951515976], [0,
    730003693197, -454677393080, 0, 521852324702, -1593183745145, 2234797203038, 0, 130567796003,
    1796347312912, -5262950532473, 53433325485], [0, 0, -395586756741, 0, 581171938278, -1316292002290,
    2312849772237, 0, -74422823414, 1794071728521, -5388076376995, 51680369464], [0, 0, 44999897224, 0,
    0, 122144307839, -313517809024, 0, 345205272342, -236950142981, 718082839904, -1084024740], [0, 0,
    405881878682, 0, 0, 535119103114, -957741402012, 0, 0, -738545348236, 2230593510104, -24010061334],
    [0, 0, 0, 0, 0, 749687768219, -1124507517598, 0, 0, -854328109208, 2621966448666, -39735491944], [0,
    0, 0, 0, 0, 0, 513937638324, 0, 0, 550585165929, -1188642287343, 25056200932], [0, 0, 0, 0, 0, 0,
    490955274857, 0, 0, 0, -664544971876, 25768141263], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 643414062003,
    -19986072331], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 321833567425]]]⟩
end AGlob.Basin.Window


/-!
Bernstein coefficients for the parameter-dependent derivative, and the target polynomial.
-/
namespace AGlob.Basin.Window
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure Box where
  c : IB
  d : IB
def deltaI := constI 35000000000
def topI := iB.add deltaI
def n0 : Box := ⟨iB,iB.mul iB⟩
def n1 : Box := ⟨(iB.add topI).divPos (IB.num 2),iB.mul topI⟩
def n2 : Box := ⟨topI,topI.mul topI⟩

namespace Box
def L (w : Box) := ((igg.mul imm).add ((igg.mul ((IB.num 1).add ikk)).mul w.c)).add w.d
def P (w : Box) :=
  (((idd.mul imm).mul w.c).add (((idd.mul ((IB.num 1).add ikk)).add (IB.num 1)).mul w.d)).divPos w.L
def Q (w : Box) := ((igg.mul w.c).sub (idd.mul w.d)).divPos w.L
def loss (w : Box) (p : MP) :=
  msub (mscale (constI logNum) (mmul (ml boxT0) (mneg (mj0 w.P w.Q))))
    (mdot (mpd p) (morigF w.P w.Q))
end Box

def mixP (a b : IB) (p q : MP) :=
  madd (mscale (a.divPos (a.add b)) p) (mscale (b.divPos (a.add b)) q)
def midWeight := (IB.num 2).mul n1.L
def row0 := n0.loss poly0
def row1 := mixP midWeight n0.L (n1.loss poly0) (n0.loss poly1)
def row2 := mixP n2.L midWeight (n2.loss poly0) (n1.loss poly1)
def row3 := n2.loss poly1
def core := madd (msq gx) (msq gy)
def stable := madd (msq gz) (msq gr)
def slack := mscale (constI 500000000) (madd stable
  (mscale (constI 50000000000000) (madd (msq mQuad) mForth)))
def target := madd
  (msub (madd (mscale (constI 4000000000000) (msq core)) (mscale (constI 3000000000000) stable))
    (mscale (constI 64750000000) core)) slack
def residual (p : MP) (c : Factor) := msub (msub p target) c.pol
def Pass (p : MP) (c : Factor) := measure4 false (residual p c) < 10000000000000000

end
end AGlob.Basin.Window


/-!
Real soundness of the sum-of-squares tests with a margin for coefficient rounding.
-/
namespace AGlob.Basin.Window
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def r2 (x : Pt) := x 0^2+x 1^2
def s2 (x : Pt) := x 2^2+x 3^2
def goal (x : Pt) := 0.04*r2 x^2 + 0.03*s2 x - 0.00064751*r2 x
def floor (x : Pt) := 0.04*r2 x^2 + 0.03*s2 x - 0.0006475*r2 x +
    0.000005*(s2 x+0.5*(quad x^2 + (x 0^4+x 1^4+(x 2^4+x 3^4))))

theorem target_cov : Cov target floor := by
  have a : Cov core r2 := gx_cov.sq.add gy_cov.sq
  have b : Cov stable s2 := gz_cov.sq.add gr_cov.sq
  have q : Cov mQuad quad := a.add b
  have f := (gx_cov.sq.sq.add gy_cov.sq.sq).add (gz_cov.sq.sq.add gr_cov.sq.sq)
  have e := (b.add ((q.sq.add f).scale (enclosed 50000000000000))).scale (enclosed 500000000)
  apply ((((a.sq.scale (enclosed 4000000000000)).add (b.scale (enclosed 3000000000000))).sub
    (a.scale (enclosed 64750000000))).add e).swap
  intro x
  norm_num [dec,floor]
  ring

theorem floor_le (x : Pt) : goal x ≤ floor x - gauge false x/100000000 := by
  have h := rad_sq_le x
  have k := pow_le_pow_left₀ (sq_nonneg _) h 2
  have e : quad x = r2 x+s2 x := rfl
  change _ ≤ _ - (rad x^2+rad x^4)/100000000
  unfold goal floor
  linarith only [h,k,e,sq_nonneg (quad x),show 0 ≤ s2 x by unfold s2; positivity,
    show 0 ≤ x 0^4+x 1^4+(x 2^4+x 3^4) by positivity]

theorem near {p : MP} {f : Pt → ℝ} (h : Cov p f) {x : Pt} (hr : rad x ≤ 100)
    (test : measure4 false p < 10000000000000000) :
    -(gauge false x/100000000) ≤ f x := by
  have e := h.cost false x hr (by omega)
  have g : (measure4 false p:ℝ) ≤ 10000000000000000 := by exact_mod_cast test.le
  have v := e.trans (mul_le_mul_of_nonneg_right g (gauge_nn _ _))
  norm_num [baseS] at v
  linarith only [v,neg_le_abs (f x)]

theorem Pass.holds {A : Basis4} {x : Pt} {p : MP} {f : Pt → ℝ} {w : Factor}
    (t : Pass p w) (h : Exact4 A) (hx : Feasible (mv A.T x)) (c : Cov p f) :
    goal x ≤ f x := by
  have u := rad_bound h.toBoxed hx
  rw [h.invST] at u
  obtain ⟨v,hv,nn⟩ := w.nonneg h hx
  have e := near ((c.sub target_cov).sub hv) u t
  linarith only [floor_le x,nn,e]

end
end AGlob.Basin.Window


/-!
Real Bernstein nodes. These use the fixed threshold frame throughout.
-/
namespace AGlob.Basin.Window
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def step : ℝ := 0.00035
def top (B : ℝ) := B+step
structure Node where
  c : ℝ
  d : ℝ
def pair (s t : ℝ) : Node := ⟨(s+t)/2,s*t⟩
def atB (B : ℝ) : Node := ⟨B,B*B⟩
def mid (B : ℝ) := pair B (top B)
def far (B : ℝ) := atB (top B)
namespace Node
def L (w : Node) := gg*mm+gg*(1+kk)*w.c+w.d
def pc (w : Node) := dd*mm*w.c+(dd*(1+kk)+1)*w.d
def qc (w : Node) := gg*w.c-dd*w.d
def P (w : Node) := w.pc/w.L
def Q (w : Node) := w.qc/w.L
def D (w : Node) (A : Basis4) (v : Field) (x : Pt) :=
  dec logNum * (mv A.T x 0 * -j0 w.P w.Q (mv A.T x)) -
    lin (v x) (origF A.T A.S w.P w.Q x)
end Node

structure Good (w : Box) (a : Node) : Prop where
  mean : w.c.holds a.c
  prod : w.d.holds a.d
  pos : 0 < w.L.l

variable {A : Basis4} {x : Pt} {w : Box} {a : Node} {p : MP} {v : Field} {B : ℝ}

theorem Good.den (h : Good w a) : w.L.holds a.L :=
  ((gg_ib.mul mm_ib).add ((gg_ib.mul (one_ib.add kk_ib)).mul h.mean)).add h.prod
theorem Good.positive (h : Good w a) : 0 < a.L := h.den.pos h.pos
theorem Good.parP (h : Good w a) : w.P.holds a.P :=
  (((dd_ib.mul mm_ib).mul h.mean).add
    (((dd_ib.mul (one_ib.add kk_ib)).add one_ib).mul h.prod)).divPos h.den h.pos
theorem Good.q (h : Good w a) : w.Q.holds a.Q :=
  ((gg_ib.mul h.mean).sub (dd_ib.mul h.prod)).divPos h.den h.pos
theorem Good.cover (h : Good w a) (e : Exact4 A) (hv : VC (mpd p) v) :
    Cov (w.loss p) (a.D A v) :=
  (((lin_cov (e.ht 0)).mul (j0_cov e.ht h.parP h.q).neg).scale (enclosed logNum)).sub
    (hv.dot (origF_cov e.toBoxed h.parP h.q))

theorem ok0 (h : iB.holds B) : Good n0 (atB B) := ⟨h,h.mul h,by decide +kernel⟩
theorem okTop (h : iB.holds B) : topI.holds (top B) :=
  h.add (by norm_num [deltaI,constI,IB.holds,IB.point,baseS,step])
theorem ok1 (h : iB.holds B) : Good n1 (mid B) :=
  ⟨(h.add (okTop h)).divPos two_ib (by decide),h.mul (okTop h),by decide +kernel⟩
theorem ok2 (h : iB.holds B) : Good n2 (far B) :=
  ⟨okTop h,(okTop h).mul (okTop h),by decide +kernel⟩

def blend (l r : ℝ) (f g : Pt → ℝ) (y : Pt) := l/(l+r)*f y+r/(l+r)*g y
theorem blend_cov {l r : ℝ} {a b : IB} {m : MP} {f g : Pt → ℝ}
    (hl : a.holds l) (hr : b.holds r) (ha : Cov p f) (hb : Cov m g)
    (n : 0 < (a.add b).l) : Cov (mixP a b p m) (blend l r f g) :=
  (ha.scale (hl.divPos (hl.add hr) n)).add (hb.scale (hr.divPos (hl.add hr) n))

theorem blend_le {l r u : ℝ} {f g : Pt → ℝ} (hl : 0 < l) (hr : 0 < r)
    (h : u ≤ blend l r f g x) : (l+r)*u ≤ l*f x + r*g x := by
  have n := add_pos hl hr
  unfold blend at h
  field_simp at h
  linarith only [h]

end
end AGlob.Basin.Window


/-!
Exact parameter dependence. Clear the rational denominator, then use the quadratic Bernstein basis.
-/
namespace AGlob.Basin.Window
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

theorem vx_triple {d i j k p q a b c e f g : ℝ}
    (hw : d = i+j+k) (hp : d*p = i*a+j*c+k*f) (hq : d*q = i*b+j*e+k*g) (v : Pt) :
    Mix3 d i j k (vx p q v) (vx a b v) (vx c e v) (vx f g v) := by
  intro r
  fin_cases r <;> simp [vx,jx,nx,j0]
  · linear_combination -(v 0*(1+v 0))*hp - (kon v*(1+v 0))*hq
  · linear_combination dd*(v 0-v 1)*hw + gg*(v 3+v 0*v 3)*hp +
      (v 0-v 1-v 2-v 1*v 2)*hq
  · linear_combination ee*(v 1-v 2)*hw
  · linear_combination ff*(v 1-v 3)*hw

def value (A : Basis4) (v : Field) (b : ℝ) (x : Pt) :=
  dec logNum * (mv A.T x 0 * -j0 (pw b) (qw b) (mv A.T x)) -
    lin (v x) (origF A.T A.S (pw b) (qw b) x)

theorem triple {A : Basis4} {v : Field} {d i j k b : ℝ} {a c f : Node} (hw : d = i+j+k)
    (hp : d*pw b = i*a.P+j*c.P+k*f.P) (hq : d*qw b = i*a.Q+j*c.Q+k*f.Q) (x : Pt) :
    d*value A v b x = i*a.D A v x+j*c.D A v x+k*f.D A v x := by
  have t := ((vx_triple hw hp hq (mv A.T x)).mv A.S).dot (v x)
  unfold value Node.D origF j0
  linear_combination dec logNum*(mv A.T x 0)^2*hp +
    dec logNum*(mv A.T x 0)*kon (mv A.T x)*hq - t

def pos (B t : ℝ) := (1-t)*B+t*top B
def l (B : ℝ) := (atB B).L
def m (B : ℝ) := 2*(mid B).L
def r (B : ℝ) := (far B).L
def u (B t : ℝ) := (1-t)^2*l B
def v (B t : ℝ) := t*(1-t)*m B
def w (B t : ℝ) := t^2*r B

theorem weight (B t : ℝ) : lw (pos B t) = u B t+v B t+w B t := by
  simp only [lw,pos,u,v,w,l,m,r,atB,far,mid,pair,Node.L]
  ring

theorem weight_param {B t : ℝ} (h : iB.holds B) (hb : 0 < pos B t) :
    lw (pos B t)*pw (pos B t) =
      u B t*(atB B).P+v B t*(mid B).P+w B t*(far B).P ∧
    lw (pos B t)*qw (pos B t) =
      u B t*(atB B).Q+v B t*(mid B).Q+w B t*(far B).Q := by
  have n₀ := (ok0 h).positive.ne'
  have n₁ := (ok1 h).positive.ne'
  have n₂ := (ok2 h).positive.ne'
  have n := (lw_pos hb.le).ne'
  simp only [u,v,w,l,m,r,Node.P,Node.Q,pw,qw]
  rw [mul_div_cancel₀ _ n,mul_div_cancel₀ _ n]
  constructor <;>
    rw [mul_assoc ((1-t)^2),mul_div_cancel₀ _ n₀,
      show t*(1-t)*(2*(mid B).L) = (t*(1-t)*2)*(mid B).L by ring,
      mul_assoc (t*(1-t)*2),mul_div_cancel₀ _ n₁,
      mul_assoc (t^2),mul_div_cancel₀ _ n₂] <;>
    simp only [Node.pc,Node.qc,cw,pos,atB,mid,far,pair] <;> ring

theorem value_mix {A : Basis4} (h : Exact4 A) {t : ℝ} (hb : 0 < pos A.B t)
    (g : Field) (x : Pt) :
    lw (pos A.B t)*value A g (pos A.B t) x =
      u A.B t*(atB A.B).D A g x+v A.B t*(mid A.B).D A g x+w A.B t*(far A.B).D A g x :=
  triple (weight A.B t) (weight_param h.hb hb).1 (weight_param h.hb hb).2 x

end
end AGlob.Basin.Window


/-!
Interpolate the four certified coefficients with nonnegative weights.
-/
namespace AGlob.Basin.Window
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

theorem sum_arith {B t g a b c d e f h j : ℝ} (ht : t ∈ Icc (0:ℝ) 1)
    (lp : 0 < l B) (rp : 0 < r B) (wp : 0 < lw (pos B t))
    (p : lw (pos B t)*h = u B t*a+v B t*b+w B t*c)
    (q : lw (pos B t)*j = u B t*d+v B t*e+w B t*f)
    (h₀ : g ≤ a) (h₁ : (m B+l B)*g ≤ m B*b+l B*d)
    (h₂ : (r B+m B)*g ≤ r B*c+m B*e) (h₃ : g ≤ f) :
    g ≤ (1-t)*h+t*j := by
  obtain ⟨ta,tb⟩ := ht
  have tc := sub_nonneg.mpr tb
  apply le_of_mul_le_mul_left _ wp
  have k := weight B t
  unfold u v w at k p q
  linear_combination
    (1-t)^3*l B*h₀ + t*(1-t)^2*h₁ + t^2*(1-t)*h₂ + t^3*r B*h₃ +
    g*k - (1-t)*p - t*q

variable {A : Basis4} {x : Pt} {t : ℝ} {a b : Field}
theorem sum (h : Exact4 A) (ht : t ∈ Icc (0:ℝ) 1) (hp : 0 < pos A.B t)
    (h₀ : goal x ≤ (atB A.B).D A a x)
    (h₁ : goal x ≤ blend (m A.B) (l A.B) ((mid A.B).D A a) ((atB A.B).D A b) x)
    (h₂ : goal x ≤ blend (r A.B) (m A.B) ((far A.B).D A a) ((mid A.B).D A b) x)
    (h₃ : goal x ≤ (far A.B).D A b x) :
    goal x ≤ (1-t)*value A a (pos A.B t) x+t*value A b (pos A.B t) x := by
  have lp : 0 < l A.B := (ok0 h.hb).positive
  have mp : 0 < m A.B := mul_pos (by norm_num) (ok1 h.hb).positive
  have rp : 0 < r A.B := (ok2 h.hb).positive
  exact sum_arith ht lp rp (lw_pos hp.le) (value_mix h hp a x) (value_mix h hp b x)
    h₀ (blend_le mp lp h₁) (blend_le rp mp h₂) h₃

theorem reach {B b : ℝ} (lo : B ≤ b) (hi : b ≤ top B) :
    ∃ t ∈ Icc (0:ℝ) 1, pos B t = b := by
  refine ⟨(b-B)/step,⟨div_nonneg (sub_nonneg.mpr lo) (by norm_num [step]),?_⟩,?_⟩
  · rw [div_le_iff₀ (by norm_num [step] : 0 < step)]
    unfold top at hi
    linarith only [hi]
  · unfold pos top step
    ring

end
end AGlob.Basin.Window


/-!
Four kernel checks. Each total uses absolute values and outward rounding.
-/
namespace AGlob.Basin.Window
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

set_option maxHeartbeats 420000000
set_option maxRecDepth 32768
theorem check0 : Pass row0 factor0 := by unfold Pass; decide +kernel
theorem check1 : Pass row1 factor1 := by unfold Pass; decide +kernel
theorem check2 : Pass row2 factor2 := by unfold Pass; decide +kernel
theorem check3 : Pass row3 factor3 := by unfold Pass; decide +kernel

end
end AGlob.Basin.Window


/-!
Interpolate the polynomial corrections, retaining the logarithmic term.
-/
namespace AGlob.Basin.Window
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure Poly (p : MP) where
  f : Pt → ℝ
  v : Field
  c : Cov p f
  j : Jet p f v
theorem make (ks : List K) (ds : List Int) : Nonempty (Poly (listP ks ds)) := by
  obtain ⟨f,c⟩ := represented ks ds
  obtain ⟨v,j⟩ := c.jet
  exact ⟨⟨f,v,c,j⟩⟩

def energy (A : Basis4) {p : MP} (g : Poly p) (x : Pt) :=
  dec logNum*(x 0-1-Real.log (x 0))+g.f (xi4 A x)

variable {A : Basis4} {b : ℝ} {y : ℝ → Pt} {p : MP}
theorem energy_cont (A : Basis4) (g : Poly p) {z : Pt} (hz : 0 < z 0) :
    ContinuousAt (energy A g) z := by
  have e : ContinuousAt (fun z : Pt => z 0) z := (continuous_apply 0).continuousAt
  exact (continuousAt_const.mul ((e.sub continuousAt_const).sub (e.log hz.ne'))).add
    (g.c.cont.comp (xi4_cont A)).continuousAt

theorem derivative (h : Exact4 A) (a : Arc b y) (g : Poly p)
    (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun s => energy A g (y s)) (-value A g.v b (xi4 A (y t))) t := by
  have d := xi4_der h a t ht
  have e : HasDerivAt (fun s => y s 0) (y t 0 * gain b (y t)) t :=
    hasDerivAt_pi.mp (a.deriv t ht) 0
  have ne := (a.xp t ht.le).ne'
  apply ((((e.sub_const 1).sub (e.log ne)).const_mul (dec logNum)).add (g.j.der d)).congr_deriv
  unfold value
  rw [mul_div_cancel_left₀ _ ne,show mv A.T (xi4 A (y t)) = center (y t) from
    h.invTS _, ← norm_gain]
  unfold center
  ring

theorem value_cont (A : Basis4) (b : ℝ) (g : Poly p) :
    Continuous (fun x => value A g.v b (xi4 A x)) := by
  have e : Continuous (fun x => dec logNum*(mv A.T x 0 * -j0 (pw b) (qw b) (mv A.T x))) := by
    unfold j0 mv lin kon
    fun_prop
  exact (e.sub (lin_comp g.j.grad_cov.cont (origF_cont _ _ _ _))).comp (xi4_cont A)

def V (A : Basis4) (t : ℝ) (a : Poly poly0) (d : Poly poly1) (x : Pt) :=
  (1-t)*energy A a x + t*energy A d x
def D (A : Basis4) (b t : ℝ) (a : Poly poly0) (d : Poly poly1) (x : Pt) :=
  (1-t)*value A a.v b x + t*value A d.v b x

theorem stationary (h : Exact4 A) (k : Arc b y) (t : ℝ) (a : Poly poly0) (d : Poly poly1) :
    ∃ z ∈ omega4 y, D A b t a d (xi4 A z) = 0 := by
  have c : ∀ z ∈ omega4 y, ContinuousAt (V A t a d) z :=
    fun z hz => (continuousAt_const.mul (energy_cont A a (k.away z hz))).add
      (continuousAt_const.mul (energy_cont A d (k.away z hz)))
  have ce : Continuous (fun x => -D A b t a d (xi4 A x)) :=
    ((continuous_const.mul (value_cont A b a)).add
      (continuous_const.mul (value_cont A b d))).neg
  have der : ∀ r, 0 < r → HasDerivAt (fun s => V A t a d (y s))
      (-D A b t a d (xi4 A (y r))) r := by
    intro r hr
    apply (((derivative h k a r hr).const_mul (1-t)).add
      ((derivative h k d r hr).const_mul t)).congr_deriv
    unfold D
    ring
  obtain ⟨z,hz,maximal⟩ := k.omega_compact.exists_isMaxOn k.omega_nonempty
    (show ContinuousOn (V A t a d) (omega4 y) from fun t ht => (c t ht).continuousWithinAt)
  exact ⟨z,hz,neg_eq_zero.mp (k.stat_max c ce der hz (fun _ hw => maximal hw))⟩

end
end AGlob.Basin.Window


/-!
A fully formal, unconditional entry theorem throughout the wide Hopf window.
-/
namespace AGlob.Basin.Window
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b t : ℝ} {a : Poly poly0} {d : Poly poly1} {x : Pt} {y : ℝ → Pt}

theorem certificate (h : Exact4 A) (ht : t ∈ Icc (0:ℝ) 1) (hp : 0 < pos A.B t)
    (hx : Feasible (mv A.T x)) : goal x ≤ D A (pos A.B t) t a d x := by
  have n := ok0 h.hb
  have j := ok1 h.hb
  have k := ok2 h.hb
  have mw := two_ib.mul j.den
  exact sum h ht hp
    (check0.holds h hx (n.cover h a.j.grad_cov))
    (check1.holds h hx (blend_cov mw n.den (j.cover h a.j.grad_cov)
      (n.cover h d.j.grad_cov) (by decide +kernel)))
    (check2.holds h hx (blend_cov k.den mw (k.cover h a.j.grad_cov)
      (j.cover h d.j.grad_cov) (by decide +kernel)))
    (check3.holds h hx (k.cover h d.j.grad_cov))

theorem extremes (ht : goal x ≤ 0) : r2 x < 0.1273^2 ∧ s2 x < 0.010^2 := by
  have sn : 0 ≤ s2 x := by unfold s2; positivity
  unfold goal at ht
  constructor
  · by_contra! h
    have e : 0.00064751 < 0.04*r2 x := by linarith only [h]
    have r₀ : 0 < r2 x := lt_of_lt_of_le (by norm_num) h
    linarith only [mul_lt_mul_of_pos_right e r₀,ht,sn]
  · linarith only [sq_nonneg (0.08*r2 x-0.00064751),ht]

theorem close_point (h : Exact4 A) (lo : A.B ≤ b) (hi : b ≤ top A.B) (k : Arc b y) :
    ∃ z ∈ omega4 y, r2 (xi4 A z) < 0.1273^2 ∧ s2 (xi4 A z) < 0.010^2 := by
  obtain ⟨t,ht,rfl⟩ := reach lo hi
  obtain ⟨a⟩ := make polyK coeff0
  obtain ⟨d⟩ := make polyK coeff1
  obtain ⟨z,hz,e⟩ := stationary h k t a d
  have back : mv A.T (xi4 A z) = center z := h.invTS _
  have f : Feasible (mv A.T (xi4 A z)) := back.symm ▸ k.zone.feasible _ hz
  exact ⟨z,hz,extremes ((certificate h ht k.hp f).trans e.le)⟩

theorem limits (h : Exact4 A) : top A.B ≤ 879/1000 ∧ nw (top A.B) < 0.0008164 := by
  have t := h.hb
  norm_num [iB,IB.holds,baseS] at t
  have u : top A.B ≤ 879/1000 := by unfold top step; linarith only [t.2]
  have low : (0.8789923100831:ℝ) < top A.B := by unfold top step; linarith only [t.1]
  refine ⟨u,(nw_anti (by norm_num) low (u.trans (by norm_num))).trans ?_⟩
  norm_num [nw,lw,mm,kk,gg,dd,ee,ff]

theorem cover {N : ℝ} (h : Exact4 A) (l : 0.0008164 ≤ N) (u : N < nw A.B) :
    ∃ b, 0 < b ∧ A.B < b ∧ b ≤ top A.B ∧ nw b = N := by
  obtain ⟨t,a,d,rfl⟩ := nw_cover (lt_of_lt_of_le (by norm_num) l)
    (u.trans (nw_lt h.bpos h.b1.le))
  have g : A.B < t := by
    by_contra! v
    rcases v.eq_or_lt with e|e
    · exact u.ne (congrArg nw e)
    · exact u.asymm (nw_anti a.le e h.b1.le)
  have ep : 0 ≤ top A.B := add_nonneg h.bpos.le (by norm_num [step])
  exact ⟨_,a,g,nw_comparison ep d.le ((limits h).2.le.trans l),rfl⟩

theorem window_entry {N₀ N : ℝ} (h₀ : IsHopfThreshold N₀) (l : 0.0008164 ≤ N) (u : N < N₀) :
    ∃ A : Basis4, Exact4 A ∧ nw A.B = N₀ ∧ ∃ b, nw b = N ∧ A.B < b ∧ b ≤ top A.B ∧
      ∀ p : Path, IsSolution N p → 0 < U (p 0) →
      ∃ z ∈ omega4 p, r2 (xi4 A (normX b z)) < 0.1273^2 ∧
        s2 (xi4 A (normX b z)) < 0.010^2 := by
  obtain ⟨A,h,e,_⟩ := threshold_exists
  have eh := threshold_unique (boundary_hopf h e) h₀
  rw [←eh] at u
  obtain ⟨b,hb,lo,hi,rfl⟩ := cover h l u
  have hu := hi.trans (limits h).1
  refine ⟨A,h,eh,b,rfl,lo,hi,?_⟩
  intro p hp h0
  obtain ⟨z,hz,k,g⟩ := close_point h lo.le hi (norm_arc hb hu hp h0)
  have phys := MapClusterPt.continuousAt_comp (physical_cont b).continuousAt hz
  have eq : physical b ∘ (fun t => normX b (p t)) = p := funext (fun t =>
    physical_norm hb (hu.trans (by norm_num)) _)
  rw [eq] at phys
  have same : normX b (physical b z) = z := by
    funext i
    simp [normX,physical,(scale_pos hb (hu.trans (by norm_num)) i).ne']
  exact ⟨_,phys,by rwa [same],by rwa [same]⟩

end
end AGlob.Basin.Window


/-!
A complex polynomial observer. The variables are a complex number, its conjugate, and two real coordinates.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192


abbrev V := Fin 4 → ℂ
abbrev Field := V → V
structure CI where
  re : IB
  im : IB
def CI.add (u v : CI) : CI := ⟨u.re.add v.re,u.im.add v.im⟩
def CI.neg (u : CI) : CI := ⟨u.re.neg,u.im.neg⟩
def CI.sub (u v : CI) := u.add v.neg
def CI.mul (u v : CI) : CI := ⟨(u.re.mul v.re).sub (u.im.mul v.im),
  (u.re.mul v.im).add (u.im.mul v.re)⟩
def CI.scale (n : ℕ) (u : CI) : CI := ⟨u.re.scale n,u.im.scale n⟩
def CI.real (p : IB) : CI := ⟨p,IB.num 0⟩
def CI.holds (u : CI) (z : ℂ) : Prop := u.re.holds z.re ∧ u.im.holds z.im
namespace CI.holds
variable {u v : CI} {x y : ℂ}
theorem add (h : u.holds x) (t : v.holds y) : (u.add v).holds (x+y) :=
  ⟨h.1.add t.1,h.2.add t.2⟩
theorem neg (h : u.holds x) : u.neg.holds (-x) := ⟨h.1.neg,h.2.neg⟩
theorem sub (h : u.holds x) (t : v.holds y) : (u.sub v).holds (x-y) :=
  h.add t.neg
theorem mul (h : u.holds x) (t : v.holds y) : (u.mul v).holds (x*y) :=
  ⟨(h.1.mul t.1).sub (h.2.mul t.2),(h.1.mul t.2).add (h.2.mul t.1)⟩
theorem scale (h : u.holds x) (n : ℕ) : (u.scale n).holds (n*x) := by
  simp only [CI.scale,CI.holds,Complex.mul_re,Complex.mul_im,Complex.natCast_re,Complex.natCast_im,
    zero_mul,sub_zero,add_zero]
  exact ⟨h.1.scale n,h.2.scale n⟩
theorem real {p : IB} {x : ℝ} (h : p.holds x) : (CI.real p).holds x := ⟨h,iz_ok⟩
end CI.holds
abbrev Term4 := K × CI
abbrev MP := List Term4
abbrev MV := Fin 4 → MP
def ev (k : K) (x : V) := x 0^k.a*x 1^k.b*x 2^k.c*x 3^k.d
theorem prod_ev (k j : K) (x : V) : ev (k.plus j) x = ev k x * ev j x := by
  simp only [ev,K.plus,pow_add]
  ring

def mstep (t : Term4) (f : MP → MP) : MP → MP
  | [] => t :: f []
  | v::vs =>
    if v.1.val < t.1.val then v :: mstep t f vs
    else if t.1.same v.1 then (t.1,t.2.add v.2) :: f vs
    else t :: f (v::vs)

def madd : MP → MP → MP
  | [] => id
  | t::ts => mstep t (madd ts)

def mscale (c : CI) (p : MP) : MP := p.map (fun v => (v.1,c.mul v.2))
def mneg (p : MP) : MP := p.map (fun v => (v.1,v.2.neg))
def msub (p q : MP) : MP := madd p (mneg q)
def timesTerm (t : Term4) (p : MP) : MP :=
  p.map (fun v => (t.1.plus v.1,t.2.mul v.2))
def mmul (p q : MP) : MP := p.foldr (fun t r => madd (timesTerm t q) r) []
inductive Cov : MP → (V → ℂ) → Prop
  | nil : Cov [] (fun _ => 0)
  | cons {t : Term4} {p : MP} {a : ℂ} {f : V → ℂ}
    (ht : t.2.holds a) (hp : Cov p f) :
    Cov (t::p) (fun x => a * ev t.1 x + f x)

theorem Cov.swap {p : MP} {f g : V → ℂ} (h : Cov p f) (hg : ∀ x, f x = g x) :
    Cov p g := (funext hg : f = g) ▸ h

theorem Cov.step {t : Term4} {a : ℂ} {p : MP → MP} {f : V → ℂ}
    (ht : t.2.holds a)
    (ih : ∀ {q : MP} {g : V → ℂ}, Cov q g → Cov (p q) (fun x => f x + g x))
    {q : MP} {g : V → ℂ} (hq : Cov q g) :
    Cov (mstep t p q) (fun x => a * ev t.1 x + f x + g x) := by
  induction hq with
  | nil =>
    rw [mstep]
    exact (Cov.cons (t:=t) ht (ih Cov.nil)).swap (fun x => by ring)
  | @cons v vs b g hb hg ih' =>
    rw [mstep]
    split
    · exact (Cov.cons (t:=v) hb ih').swap (fun x => by ring)
    split
    · rename_i h
      have hh := K.same_eq h
      apply (Cov.cons (t:=(t.1,t.2.add v.2)) (ht.add hb) (ih hg)).swap
      intro x
      simp only [hh]
      ring
    · exact (Cov.cons (t:=t) ht (ih (Cov.cons (t:=v) hb hg))).swap (fun x => by ring)

theorem Cov.add {p q : MP} {f g : V → ℂ} (h : Cov p f) (hq : Cov q g) :
    Cov (madd p q) (fun x => f x + g x) := by
  induction h generalizing q g with
  | nil => simpa [madd] using hq
  | cons ht _ ih =>
    rw [madd]
    exact Cov.step ht (fun h => ih h) hq

theorem Cov.neg {p : MP} {f : V → ℂ} (hp : Cov p f) :
    Cov (mneg p) (fun x => -f x) := by
  induction hp with
  | nil => simpa [mneg] using Cov.nil
  | @cons t p a f ht _ ih =>
    exact (Cov.cons (t:=(t.1,t.2.neg)) ht.neg ih).swap (fun x => by ring)

theorem Cov.sub {p q : MP} {f g : V → ℂ} (h : Cov p f) (hq : Cov q g) :
    Cov (msub p q) (fun x => f x - g x) := h.add hq.neg

theorem Cov.scale {p : MP} {f : V → ℂ} {c : CI} {b : ℂ}
    (hp : Cov p f) (hc : c.holds b) :
    Cov (mscale c p) (fun x => b * f x) := by
  induction hp with
  | nil => simpa [mscale] using Cov.nil
  | @cons t p a f ht _ ih =>
    exact (Cov.cons (t:=(t.1,c.mul t.2)) (hc.mul ht) ih).swap (fun x => by ring)

theorem Cov.term {p : MP} {f : V → ℂ} {s : Term4} {b : ℂ}
    (hp : Cov p f) (hs : s.2.holds b) :
    Cov (timesTerm s p) (fun x => b * ev s.1 x * f x) := by
  induction hp with
  | nil => simpa [timesTerm] using Cov.nil
  | @cons t p a f ht _ ih =>
    apply (Cov.cons (t:=(s.1.plus t.1,s.2.mul t.2)) (hs.mul ht) ih).swap
    intro x
    simp only [prod_ev]
    ring

theorem Cov.mul {p q : MP} {f g : V → ℂ} (hp : Cov p f) (hq : Cov q g) :
    Cov (mmul p q) (fun x => f x * g x) := by
  induction hp with
  | nil => simpa [mmul] using Cov.nil
  | @cons t p a f ht _ ih =>
    exact ((hq.term (s:=t) ht).add ih).swap (fun x => by ring)

theorem Cov.sq {p : MP} {f : V → ℂ} (hp : Cov p f) :
    Cov (mmul p p) (fun x => (f x)^2) := (hp.mul hp).swap (fun x => by ring)

theorem Cov.single {k : K} {v : CI} {a : ℂ} (h : v.holds a) :
    Cov [(k,v)] (fun x => a * ev k x) :=
  (Cov.cons (t:=(k,v)) h Cov.nil).swap (fun x => by ring)


def lin (a x : V) : ℂ := a 0*x 0+(a 1*x 1+(a 2*x 2+a 3*x 3))
def grad (k : K) (x : V) : V := fun i => (k.ex i : ℂ)*ev (k.down i) x
def pd (i : Fin 4) : MP → MP
  | [] => []
  | t::ts => if t.1.ex i = 0 then pd i ts
    else (t.1.down i,t.2.scale (t.1.ex i)) :: pd i ts
def mpd (p : MP) : MV := fun i => pd i p

inductive Jet : MP → (V → ℂ) → Field → Prop
  | nil : Jet [] (fun _ => 0) (fun _ _ => 0)
  | cons {t : Term4} {p : MP} {a : ℂ} {f : V → ℂ} {g : Field}
    (ht : t.2.holds a) (hp : Jet p f g) :
    Jet (t::p) (fun x => a * ev t.1 x + f x)
      (fun x i => a * grad t.1 x i + g x i)

theorem Cov.jet {p : MP} {f : V → ℂ} (h : Cov p f) : ∃ g, Jet p f g := by
  induction h with
  | nil => exact ⟨_,Jet.nil⟩
  | @cons t p a f ht _ ih =>
    obtain ⟨_,hg⟩ := ih
    exact ⟨_,Jet.cons (t:=t) ht hg⟩

def VC (v : MV) (f : Field) : Prop := ∀ i, Cov (v i) (fun x => f x i)
theorem Jet.grad_cov {p : MP} {f : V → ℂ} {g : Field} (h : Jet p f g) :
    VC (mpd p) g := by
  intro i
  unfold mpd
  induction h with
  | nil => exact Cov.nil
  | @cons t p a f g ht _ ih =>
    rw [pd]
    split
    · rename_i h
      exact ih.swap (fun x => by simp [grad,h])
    · exact (Cov.cons (t:=(t.1.down i,t.2.scale (t.1.ex i))) (ht.scale _) ih).swap
        (fun x => by unfold grad; ring)

def mdot (a b : MV) := madd (mmul (b 0) (a 0))
  (madd (mmul (b 1) (a 1)) (madd (mmul (b 2) (a 2)) (mmul (b 3) (a 3))))
theorem VC.dot {a b : MV} {f g : Field} (h : VC a f) (j : VC b g) :
    Cov (mdot a b) (fun x => lin (f x) (g x)) := by
  exact (((j 0).mul (h 0)).add (((j 1).mul (h 1)).add
    (((j 2).mul (h 2)).add ((j 3).mul (h 3))))).swap (fun x => by unfold lin; ring)
theorem der_ev (k : K) {x : ℝ → V} {t : ℝ} {w : V} (h : HasDerivWithinAt x w (Ici 0) t) :
    HasDerivWithinAt (fun u => ev k (x u)) (lin (grad k (x t)) w) (Ici 0) t := by
  have d := hasDerivWithinAt_pi.mp h
  apply ((((d 0).fun_pow k.a).fun_mul ((d 1).fun_pow k.b)).fun_mul
    ((d 2).fun_pow k.c) |>.fun_mul ((d 3).fun_pow k.d)).congr_deriv
  simp [lin,grad,K.ex,K.down,ev]
  ring

theorem Jet.der {p : MP} {f : V → ℂ} {g : Field} (h : Jet p f g)
    {x : ℝ → V} {t : ℝ} {w : V} (d : HasDerivWithinAt x w (Ici 0) t) :
    HasDerivWithinAt (fun u => f (x u)) (lin (g (x t)) w) (Ici 0) t := by
  induction h with
  | nil => simpa [lin] using hasDerivWithinAt_const (x:=t) (s:=Ici 0) (c:=(0:ℂ))
  | @cons r p a f g ht _ ih =>
    apply (((der_ev r.1 d).const_mul a).add ih).congr_deriv
    unfold lin
    ring


end
end AGlob.Basin.Spin


/-!
Observer coefficients and interval expressions for the rotating frame.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def enc (n : Int) := IB.point (n*1000000)
def approx (n : Int) := (n:ℝ)/1000000000000000000
def token (v : Int × Int) : CI := ⟨enc v.1,enc v.2⟩
def exactC (v : Int × Int) : ℂ := ⟨approx v.1,approx v.2⟩
def pack (xs : List K) (ds : List (Int × Int)) : MP := (xs.zip ds).map (fun v => (v.1,token v.2))
theorem enclosed (n : Int) : (enc n).holds (approx n) := by
  unfold enc approx IB.point IB.holds baseS
  push_cast
  constructor <;> exact le_of_eq (by ring)
theorem inside (p : Int × Int) : (token p).holds (exactC p) :=
  ⟨enclosed _,enclosed _⟩
theorem pack_has (ks : List K) (ds : List (Int × Int)) : ∃ f, Cov (pack ks ds) f := by
  induction ks generalizing ds with
  | nil => exact ⟨_,Cov.nil⟩
  | cons k ks ih =>
    cases ds with
    | nil => exact ⟨_,Cov.nil⟩
    | cons a t =>
      obtain ⟨f,hf⟩ := ih t
      exact ⟨_,Cov.cons (t:=(k,token a)) (inside a) hf⟩

def hPK : List K := [⟨2,0,0,0⟩,⟨3,0,0,0⟩,⟨4,0,0,0⟩,⟨5,0,0,0⟩,⟨6,0,0,0⟩,⟨1,1,0,0⟩,⟨3,1,0,0⟩,⟨4,1,0,0⟩,⟨5,1,0,0⟩,⟨0,2,0,0⟩,⟨1,2,0,0⟩,⟨2,2,0,0⟩,⟨4,2,0,0⟩,⟨0,3,0,0⟩,⟨1,3,0,0⟩,⟨2,3,0,0⟩,⟨3,3,0,0⟩,⟨0,4,0,0⟩,⟨1,4,0,0⟩,⟨2,4,0,0⟩,⟨0,5,0,0⟩,⟨1,5,0,0⟩,⟨0,6,0,0⟩,⟨1,0,1,0⟩,⟨2,0,1,0⟩,⟨3,0,1,0⟩,⟨4,0,1,0⟩,⟨5,0,1,0⟩,⟨0,1,1,0⟩,⟨1,1,1,0⟩,⟨2,1,1,0⟩,⟨3,1,1,0⟩,⟨4,1,1,0⟩,⟨0,2,1,0⟩,⟨1,2,1,0⟩,⟨2,2,1,0⟩,⟨3,2,1,0⟩,⟨0,3,1,0⟩,⟨1,3,1,0⟩,⟨2,3,1,0⟩,⟨0,4,1,0⟩,⟨1,4,1,0⟩,⟨0,5,1,0⟩,⟨0,0,2,0⟩,⟨1,0,2,0⟩,⟨2,0,2,0⟩,⟨3,0,2,0⟩,⟨4,0,2,0⟩,⟨0,1,2,0⟩,⟨1,1,2,0⟩,⟨2,1,2,0⟩,⟨3,1,2,0⟩,⟨0,2,2,0⟩,⟨1,2,2,0⟩,⟨2,2,2,0⟩,⟨0,3,2,0⟩,⟨1,3,2,0⟩,⟨0,4,2,0⟩,⟨0,0,3,0⟩,⟨1,0,3,0⟩,⟨2,0,3,0⟩,⟨3,0,3,0⟩,⟨0,1,3,0⟩,⟨1,1,3,0⟩,⟨2,1,3,0⟩,⟨0,2,3,0⟩,⟨1,2,3,0⟩,⟨0,3,3,0⟩,⟨0,0,4,0⟩,⟨1,0,4,0⟩,⟨2,0,4,0⟩,⟨0,1,4,0⟩,⟨1,1,4,0⟩,⟨0,2,4,0⟩,⟨0,0,5,0⟩,⟨1,0,5,0⟩,⟨0,1,5,0⟩,⟨0,0,6,0⟩,⟨1,0,0,1⟩,⟨2,0,0,1⟩,⟨3,0,0,1⟩,⟨4,0,0,1⟩,⟨5,0,0,1⟩,⟨0,1,0,1⟩,⟨1,1,0,1⟩,⟨2,1,0,1⟩,⟨3,1,0,1⟩,⟨4,1,0,1⟩,⟨0,2,0,1⟩,⟨1,2,0,1⟩,⟨2,2,0,1⟩,⟨3,2,0,1⟩,⟨0,3,0,1⟩,⟨1,3,0,1⟩,⟨2,3,0,1⟩,⟨0,4,0,1⟩,⟨1,4,0,1⟩,⟨0,5,0,1⟩,⟨0,0,1,1⟩,⟨1,0,1,1⟩,⟨2,0,1,1⟩,⟨3,0,1,1⟩,⟨4,0,1,1⟩,⟨0,1,1,1⟩,⟨1,1,1,1⟩,⟨2,1,1,1⟩,⟨3,1,1,1⟩,⟨0,2,1,1⟩,⟨1,2,1,1⟩,⟨2,2,1,1⟩,⟨0,3,1,1⟩,⟨1,3,1,1⟩,⟨0,4,1,1⟩,⟨0,0,2,1⟩,⟨1,0,2,1⟩,⟨2,0,2,1⟩,⟨3,0,2,1⟩,⟨0,1,2,1⟩,⟨1,1,2,1⟩,⟨2,1,2,1⟩,⟨0,2,2,1⟩,⟨1,2,2,1⟩,⟨0,3,2,1⟩,⟨0,0,3,1⟩,⟨1,0,3,1⟩,⟨2,0,3,1⟩,⟨0,1,3,1⟩,⟨1,1,3,1⟩,⟨0,2,3,1⟩,⟨0,0,4,1⟩,⟨1,0,4,1⟩,⟨0,1,4,1⟩,⟨0,0,5,1⟩,⟨0,0,0,2⟩,⟨1,0,0,2⟩,⟨2,0,0,2⟩,⟨3,0,0,2⟩,⟨4,0,0,2⟩,⟨0,1,0,2⟩,⟨1,1,0,2⟩,⟨2,1,0,2⟩,⟨3,1,0,2⟩,⟨0,2,0,2⟩,⟨1,2,0,2⟩,⟨2,2,0,2⟩,⟨0,3,0,2⟩,⟨1,3,0,2⟩,⟨0,4,0,2⟩,⟨0,0,1,2⟩,⟨1,0,1,2⟩,⟨2,0,1,2⟩,⟨3,0,1,2⟩,⟨0,1,1,2⟩,⟨1,1,1,2⟩,⟨2,1,1,2⟩,⟨0,2,1,2⟩,⟨1,2,1,2⟩,⟨0,3,1,2⟩,⟨0,0,2,2⟩,⟨1,0,2,2⟩,⟨2,0,2,2⟩,⟨0,1,2,2⟩,⟨1,1,2,2⟩,⟨0,2,2,2⟩,⟨0,0,3,2⟩,⟨1,0,3,2⟩,⟨0,1,3,2⟩,⟨0,0,4,2⟩,⟨0,0,0,3⟩,⟨1,0,0,3⟩,⟨2,0,0,3⟩,⟨3,0,0,3⟩,⟨0,1,0,3⟩,⟨1,1,0,3⟩,⟨2,1,0,3⟩,⟨0,2,0,3⟩,⟨1,2,0,3⟩,⟨0,3,0,3⟩,⟨0,0,1,3⟩,⟨1,0,1,3⟩,⟨2,0,1,3⟩,⟨0,1,1,3⟩,⟨1,1,1,3⟩,⟨0,2,1,3⟩,⟨0,0,2,3⟩,⟨1,0,2,3⟩,⟨0,1,2,3⟩,⟨0,0,3,3⟩,⟨0,0,0,4⟩,⟨1,0,0,4⟩,⟨2,0,0,4⟩,⟨0,1,0,4⟩,⟨1,1,0,4⟩,⟨0,2,0,4⟩,⟨0,0,1,4⟩,⟨1,0,1,4⟩,⟨0,1,1,4⟩,⟨0,0,2,4⟩,⟨0,0,0,5⟩,⟨1,0,0,5⟩,⟨0,1,0,5⟩,⟨0,0,1,5⟩,⟨0,0,0,6⟩]
def hPC : List (Int × Int) :=
  [(-263379987229321536,471332354054276544),
   (-139280673757846224,-278734204575990400),
   (170494318701330048,19654057370804580),
   (-43875908500320568,89372134199916768),
   (-59966422335018768,-46582863002934800),
   (116296004279080464,-71012996613196992),
   (-70646703118845992,254229774545375872),
   (-203172177017055296,-284550118323653376),
   (300635288275495808,-36111656447853992),
   (78540341593210512,55543646027276272),
   (-203671839693057728,16450786027338716),
   (238222974056320768,-126705939214422624),
   (53756930745372088,179954599703412096),
   (9055107089963320,-63338198969892584),
   (104190380570392272,130316207143073760),
   (-302729229316677120,-95238285822737008),
   (124322239218460800,-64080968445229104),
   (-38304667197387192,10782524237324008),
   (71195495694445904,-96873874232497696),
   (51713616711264336,237915316705231584),
   (16764495927059188,23061692303558912),
   (-102428066837508912,-46180491643500664),
   (11378585299665680,-17530457808037464),
   (11469539147670362,8014480049315259),
   (-16450607582483478,7873783211858968),
   (23244688681478172,-32933620552007700),
   (-10377239428687838,54567158453438232),
   (-25952089176339192,-52938860821637928),
   (63281575325261696,-64951773056937184),
   (28565411331311840,134151571828737184),
   (-132939400852157600,-69297939719665736),
   (112382657016221488,-23652855390534312),
   (18663571663855100,24857748923282832),
   (-30143350048446984,-3017388734259314),
   (32804055180779812,-63407821478794168),
   (81335504632746464,179627587625971776),
   (-283560120040741408,-132460472343192528),
   (-3714589896363638,24408347797226524),
   (-28319451308269060,-49673237613904368),
   (61021148310836552,-82089340052629600),
   (23358119630411220,-5321592172046835),
   (-62180103023682768,72678292324730192),
   (-10429109474662040,-15892173753683726),
   (-13038174686925872,2503726796132428),
   (11182266652740704,-18526756765812324),
   (6128450193152204,26360744295487220),
   (-19568773483516384,-15522702900175122),
   (16910338574423858,-704908912336593),
   (1617876618647904,2033676474477138),
   (-7194744746956730,3287910629754726),
   (7364900274270080,-32490177154959492),
   (24911310279019132,67150425562770144),
   (8180407873208697,4920350944883179),
   (-26463770499617456,7649684493088838),
   (15900094431045776,-15668908690426960),
   (-1930396211519814,-8859893565067004),
   (39810490869763392,20484810424112572),
   (-6416611503768089,2100057236347126),
   (-661716596479106,659661537588268),
   (126377617196979,-1704768357578699),
   (368867352477531,2329108067503394),
   (-324098711510738,-3832738586196869),
   (395365603738315,-2030506361518540),
   (3786583630602484,5120990255771411),
   (-10420137292367946,-4140952306038669),
   (-878404354442563,672186906982678),
   (-1635708094952963,-7518033830944782),
   (-593909563930487,1535519607338213),
   (-88483251601253,128319783755096),
   (-18593070987386,-518844392409050),
   (516663290209476,880206541841969),
   (-41198123090891,-145283044777956),
   (226439163418513,645666589446359),
   (376443212224578,200182410448782),
   (-1860261422690,22334921137770),
   (-30702374495956,-67173339383584),
   (-15659697568433,-51966715910962),
   (401941147283,3316995857897),
   (-9335196238312690,-11891310574862706),
   (17643384265233192,1721821976384862),
   (-8785795590466266,11967971554237042),
   (-7296576166559406,-12454383700322704),
   (14470748354307936,-1948389240752705),
   (-7899305810445220,-12563642866647812),
   (11603808507182274,9900046805717366),
   (-11663835175136536,-2969916915339438),
   (13911491534104298,-5909143280031479),
   (68763073737776,22517171452115124),
   (-5911348027974119,5899304697556486),
   (6286999373533552,-11201955973134896),
   (1496269042677446,12635251432783258),
   (-11049253930089328,618689846980733),
   (6637885566522004,3174289616174046),
   (-17729456356868460,-4311660398036538),
   (18889620285611008,-1637800175040109),
   (307799925107598,-6376338249647232),
   (4966113903760138,21229946079265580),
   (-5057427831932726,1529319003848832),
   (3255713150484608,4721423104372086),
   (-5692397612751378,-1104749601008599),
   (2218321452939995,-2619920507515540),
   (1444866462319461,1610008956842202),
   (-1296612145710390,1825746144374990),
   (3095528755386462,-2253976594471618),
   (133939845357861,4814897060701671),
   (-5639260972430470,-1548423354308479),
   (708346195016511,-7163496897584614),
   (-1213135897653898,-2895288804342838),
   (6116572055005914,3542541547330574),
   (-4831262498687494,-292883434142910),
   (-2414394143408675,1779140098419000),
   (3042364057598234,-10425075658913506),
   (1571394663775192,1964250319003990),
   (-361643031115633,-7601417656937),
   (346563463505184,-691542180673853),
   (820787281399496,918830515961379),
   (-1495287588082138,349009818797470),
   (-698219533292464,606251059352076),
   (-380618174053274,-1788700925527304),
   (2256470740432006,521657262820416),
   (817424908633308,589606931563145),
   (-3083100248863328,1607842177643709),
   (752919796625052,-780558657334468),
   (80535909082316,35896106866504),
   (-190971718517899,121207550230474),
   (-14665053856593,-326142103122253),
   (38314829466334,-146488319285810),
   (467273661353954,309286224639306),
   (-225198313373302,-140271056257082),
   (-1266197719852,-603449406484),
   (-1308600863264,-15916915482599),
   (-15944625141366,25268307090973),
   (1387968600659,145169510533),
   (37502980489329,56462550564725),
   (-88445370505329,-25383583727445),
   (-52698244423831,-218107030502042),
   (392862703144703,92299236729040),
   (-362083860050078,470540920624950),
   (15782704938005,-38286897690811),
   (-174819543846954,-285445642043378),
   (471417353773449,306647972632762),
   (-712837003392191,56936187736841),
   (-112577404524108,-190905240001258),
   (77678485336031,494403295552492),
   (-194562150510729,-841358112679206),
   (-189885994384518,224307014272256),
   (566708532351253,-536727546050434),
   (316759992765078,150264502866609),
   (-528877150562,4257268657937),
   (80339003551421,125614345807346),
   (-248781789207624,-13858975101885),
   (150713147599403,-298089479127607),
   (62183837408084,144611487657457),
   (-101204066845080,-225203726516635),
   (249567962688749,268266601802932),
   (177299028540521,-141580837721022),
   (-261838993034706,400919078883093),
   (-190222032845633,-186881654274409),
   (-13013227099312,-25678313609142),
   (30705129600827,3247986958822),
   (4171794704299,16141198800210),
   (-45555366981730,20584145499107),
   (24472310053531,-94268029097283),
   (9102514529174,64236677810195),
   (3840522951658,1553106213239),
   (-7864926262712,9736373986824),
   (8441389298145,-6432455335677),
   (-662860988255,-527650207369),
   (40393749049,50212756960),
   (831301313209,1566073665114),
   (-3500429098963,-843106693042),
   (1580063213620,-6852491794640),
   (760002607506,1607533449449),
   (-2076575007299,-3364359092068),
   (-250728195456,-5699158128467),
   (1482653377299,-2159487986141),
   (-6939820707089,-3123546924454),
   (-4167721621237,-4200671589690),
   (-313295133442,-615806002380),
   (1178185012473,420320223904),
   (1181915142998,4380940423497),
   (-698756306089,885022977321),
   (3724705914676,4426269127674),
   (2485306417982,4442916704601),
   (59248130986,-14481236704),
   (-921395553169,-1135560753018),
   (-546321831255,-1533496573333),
   (78529265408,164571630881),
   (-1752133052,-3633499070),
   (9170194379,4650201755),
   (11400346830,47841538762),
   (-1979316947,7273688797),
   (37240881851,63979009784),
   (25552947174,42426531149),
   (-159169148,-969682894),
   (-16873589628,-30179569138),
   (-14853027128,-32639818691),
   (3029780540,6122312055),
   (-3806136,-6858315),
   (-83964203,-181887152),
   (-85279123,-182841017),
   (34308525,72325012),
   (125142,281596)]
def hP := pack hPK hPC
def kPK : List K := [⟨2,0,0,0⟩,⟨3,0,0,0⟩,⟨0,1,0,0⟩,⟨1,1,0,0⟩,⟨0,2,0,0⟩,⟨1,2,0,0⟩,⟨0,3,0,0⟩,⟨0,0,1,0⟩,⟨1,0,1,0⟩,⟨2,0,1,0⟩,⟨0,1,1,0⟩,⟨1,1,1,0⟩,⟨0,2,1,0⟩,⟨0,0,2,0⟩,⟨1,0,2,0⟩,⟨0,1,2,0⟩,⟨0,0,3,0⟩,⟨0,0,0,1⟩,⟨1,0,0,1⟩,⟨2,0,0,1⟩,⟨0,1,0,1⟩,⟨1,1,0,1⟩,⟨0,2,0,1⟩,⟨0,0,1,1⟩,⟨1,0,1,1⟩,⟨0,1,1,1⟩,⟨0,0,2,1⟩,⟨0,0,0,2⟩,⟨1,0,0,2⟩,⟨0,1,0,2⟩,⟨0,0,1,2⟩,⟨0,0,0,3⟩]
def kPC : List (Int × Int) :=
  [(6114983723524576,83273395888933920),
   (-279324615148489952,-87368550044299552),
   (456277576942362624,306782511634753472),
   (-1186183471236171776,345225879477507008),
   (233687350691034368,-95863600263828176),
   (18091834945738504,844017558907001856),
   (-237629844672038144,-143265261852988784),
   (78641983860190800,53493605746568432),
   (-193497989281717696,101163436247419808),
   (-56892838694900240,-272872571372823008),
   (-15460964966687814,-89156622763279552),
   (255620469170352768,149964126130297824),
   (-143929024026188208,121649249504650752),
   (-16146054609722426,-9610742291982102),
   (37004272393773696,-22519387982551936),
   (1416182586202210,27544593551376140),
   (3140523676322949,-391366582058294),
   (-20235886884723568,-25617114851625840),
   (20520530432098468,-3652890622928748),
   (12849772136828108,3695200374730196),
   (-30468705266568608,5099312874060951),
   (46928162209806848,-23290821700543768),
   (27081234876026200,35620584767783496),
   (7975665746113857,2334823995025633),
   (-9207719256731476,14035252276477814),
   (2338841789205010,-11857151511857612),
   (-2389917728251690,-1190272392162872),
   (42300483312316,-11992515942160),
   (-557152906898222,-642684368660465),
   (-480523197075702,-886348996706334),
   (146217663423772,280841504335676),
   (1881298275379,3446775091333)]
def kP := pack kPK kPC


def coeffG : Int × Int := (-183114614133103871,-269187687012268823)
def coeffK : Int × Int := (894545997347072912,-287911907732716287)
def gap : IB := ⟨0,350000000000000000000⟩
def big := iB.add gap
def den := ((igg.mul imm).add ((igg.mul ((IB.num 1).add ikk)).mul big)).add (big.mul big)
def dl := ((igg.mul ((IB.num 1).add ikk)).add big).add iB
def dp := (((mcw big).add (iB.mul Edge.iSlope)).sub (ip.mul dl)).divPos den
def dq := ((igg.sub (idd.mul (big.add iB))).sub (iq.mul dl)).divPos den
def half := (IB.num 1).divPos (IB.num 2)
def linearI (i : Fin 4) : MP :=
  [(kx,⟨half.mul (boxT i 0),half.mul (boxT i 1)⟩),
   (ky,⟨half.mul (boxT i 0),half.mul (boxT i 1).neg⟩),
   (kz,CI.real (half.mul (boxT i 2))),(kr,CI.real (half.mul (boxT i 3)))]
def out (j : Fin 4) : Fin 4 → CI :=
  ![⟨boxS 0 j,(boxS 1 j).neg⟩,⟨boxS 0 j,boxS 1 j⟩,
    CI.real ((IB.num 2).mul (boxS 2 j)),CI.real ((IB.num 2).mul (boxS 3 j))]
def liftP (x y : MP) : MV := fun i =>
  madd (mscale (out 0 i) x) (mscale (out 1 i) y)
def sc (p : IB) (a : MP) := mscale (CI.real p) a
def mKon := madd (madd (sc ikk (linearI 1)) (linearI 2)) (sc imm (linearI 3))
def mJ (p q : IB) := mneg (madd (sc p (linearI 0)) (sc q mKon))
def mN (p q : IB) := msub (sc (igg.mul p) (mmul (linearI 0) (linearI 3)))
  (sc q (mmul (linearI 1) (linearI 2)))
def mQ := liftP (mmul (linearI 0) (mJ ip iq)) (mN ip iq)
def mW := liftP (madd (mJ dp dq) (mmul (linearI 0) (mJ dp dq)))
  (madd (madd (sc dq (msub (msub (linearI 0) (linearI 1)) (linearI 2)))
     (sc (igg.mul dp) (linearI 3))) (mN dp dq))
def ix : CI := ⟨iz,iw⟩
def mRot : MV := ![[(kx,ix)],[(ky,ix.neg)],[(kz,CI.real islow)],[(kr,CI.real ifast)]]
def mF : MV := fun i => madd (mRot i) (mQ i)
def mJmp : MV := fun i => madd (mQ i) (sc gap (mW i))
def mFull : MV := fun i => madd (mF i) (sc gap (mW i))
def first : MP := [(kx,CI.real (IB.num 1))]
def rr : MP := [(⟨1,1,0,0⟩,CI.real (IB.num 1))]
def mOff := madd hP (sc gap kP)
def mZ := madd first hP
def mBase := msub (msub (madd (mQ 0) (mdot (mpd hP) mF)) (mscale ix hP))
  (mscale (token coeffG) (mmul rr mZ))
def mExtra := msub (msub (msub
  (madd (madd (mW 0) (mdot (mpd hP) mW)) (mdot (mpd kP) mFull)) (mscale ix kP))
  (mscale (token coeffK) (madd first mOff)))
  (mscale (token coeffG) (mmul rr kP))

def fee (p : CI) := 1000*max p.re.mag p.im.mag+415*min p.re.mag p.im.mag
def bill (a : MP) (i : ℕ) := a.foldr (fun t v => if t.1.n = i then fee t.2 + v else v) 0
def totals (a : MP) := (List.range 10).map (bill a)

end
end AGlob.Basin.Spin


/-!
Degree-weighted majorants. Invalid degrees incur an unpayable unit charge.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure Grade where
  a : ℕ
  b : ℕ
  c : ℕ
  d : ℕ
  e : ℕ
  f : ℕ
  g : ℕ
  h : ℕ
def unit : ℕ := 10^27
def cost (t : Term4) : Grade :=
  let n := t.1.n
  let v := fee t.2
  ⟨if n = 1 then v else if 2 ≤ n ∧ n ≤ 8 then 0 else unit,
    if n = 2 then v else 0,
    if n = 3 then v else 0,
    if n = 4 then v else 0,
    if n = 5 then v else 0,
    if n = 6 then v else 0,
    if n = 7 then v else 0,
    if n = 8 then v else 0⟩
def Grade.add (p q : Grade) : Grade :=
  ⟨p.a+q.a,
    p.b+q.b,
    p.c+q.c,
    p.d+q.d,
    p.e+q.e,
    p.f+q.f,
    p.g+q.g,
    p.h+q.h⟩
def account : MP → Grade
  | [] => ⟨0,0,0,0,0,0,0,0⟩
  | t::ts => (cost t).add (account ts)
def Below (p q : Grade) : Prop :=
  p.a ≤ q.a ∧
  p.b ≤ q.b ∧
  p.c ≤ q.c ∧
  p.d ≤ q.d ∧
  p.e ≤ q.e ∧
  p.f ≤ q.f ∧
  p.g ≤ q.g ∧
  p.h ≤ q.h ∧ q.a < unit
def line (a b : ℕ) : Grade := ⟨a,b,0,0,0,0,0,0⟩
def perturb : Grade := ⟨252*10^21,987*10^24,892*10^24,14*10^26,167*10^25,216*10^25,0,0⟩
def stable : Grade := line (71*10^23) (1353*10^25)
def main : Grade := ⟨0,10^12,10^12,2*10^12,68*10^24,4*10^12,125*10^26,69*10^25⟩
def slopeC : Grade := ⟨28*10^23,121*10^23,361*10^24,165*10^26,192*10^26,286*10^26,15*10^27,0⟩

end
end AGlob.Basin.Spin


/-!
A complex coefficient bound and a telescoping two-point estimate.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

private theorem poly_cap {x y a b : ℝ} (hx : |x| ≤ a) (hy : |y| ≤ b) (ab : b ≤ a) :
    (x^2+y^2)*1000^2 ≤ (1000*a+415*b)^2 := by
  have t := (abs_nonneg _).trans hy
  have p := pow_le_pow_left₀ (abs_nonneg _) hx 2
  have q := pow_le_pow_left₀ (abs_nonneg _) hy 2
  rw [sq_abs] at p q
  linarith only [p,q,sq_nonneg b,mul_le_mul_of_nonneg_right ab t]

theorem CI.holds.size {p : CI} {z : ℂ} (h : p.holds z) : ‖z‖*(unit:ℝ) ≤ (fee p:ℝ) := by
  have u := h.1.bound
  have v := h.2.bound
  rw [←abs_of_pos ib_zero,←abs_mul] at u v
  apply (sq_le_sq₀ (by positivity) (by positivity)).mp
  rw [mul_pow,Complex.sq_norm,Complex.normSq_apply]
  unfold fee
  rcases le_total p.re.mag p.im.mag with e|e
  · rw [max_eq_right e,min_eq_left e]
    have w := poly_cap v u (Nat.cast_le.mpr e)
    norm_num [unit,baseS] at w ⊢
    linarith only [w]
  · rw [max_eq_left e,min_eq_right e]
    have w := poly_cap u v (Nat.cast_le.mpr e)
    norm_num [unit,baseS] at w ⊢
    linarith only [w]

theorem coord (x : V) (i : Fin 4) : ‖x i‖ ≤ ‖x‖ := by
  exact norm_le_pi_norm x i

private def Pair (r d : ℝ) (n : ℕ) (x y : ℂ) : Prop :=
  ‖x‖ ≤ r^n ∧ ‖y‖ ≤ r^n ∧ r*‖x-y‖ ≤ n*r^n*d

private theorem Pair.mul {r d : ℝ} {x y u v : ℂ} {a b : ℕ}
    (h : Pair r d a x y) (k : Pair r d b u v) (p : 0 ≤ r) (q : 0 ≤ d) :
    Pair r d (a+b) (x*u) (y*v) := by
  unfold Pair
  rw [pow_add,norm_mul,norm_mul]
  refine ⟨mul_le_mul h.1 k.1 (norm_nonneg _) (pow_nonneg p _),
    mul_le_mul h.2.1 k.2.1 (norm_nonneg _) (pow_nonneg p _),?_⟩
  rw [show x*u-y*v = (x-y)*u+y*(u-v) by ring]
  refine (mul_le_mul_of_nonneg_left (norm_add_le _ _) p).trans ?_
  rw [mul_add,norm_mul,norm_mul,Nat.cast_add]
  have i := mul_le_mul h.2.2 k.1 (norm_nonneg _) (by positivity)
  have j := mul_le_mul k.2.2 h.2.1 (norm_nonneg _) (by positivity)
  linarith only [i,j]

private theorem Pair.power {r d : ℝ} {x y : ℂ} (h : Pair r d 1 x y)
    (p : 0 ≤ r) (q : 0 ≤ d) (n : ℕ) : Pair r d n (x^n) (y^n) := by
  induction n with
  | zero => simp [Pair]
  | succ n ih =>
    rw [pow_succ,pow_succ]
    exact ih.mul h p q

theorem ev_delta (k : K) {x y : V} {r : ℝ} (hx : ‖x‖ ≤ r) (hy : ‖y‖ ≤ r) :
    r*‖ev k x-ev k y‖ ≤ k.n*r^k.n*‖x-y‖ := by
  have p := (norm_nonneg _).trans hx
  have q := norm_nonneg (x-y)
  have h (i : Fin 4) (m : ℕ) : Pair r ‖x-y‖ m ((x i)^m) ((y i)^m) := by
    refine Pair.power ?_ p q m
    simp only [Pair,pow_one,Nat.cast_one,one_mul]
    exact ⟨(coord x i).trans hx,(coord y i).trans hy,
      mul_le_mul_of_nonneg_left (coord (x-y) i) p⟩
  exact ((((h 0 k.a).mul (h 1 k.b) p q).mul (h 2 k.c) p q).mul (h 3 k.d) p q).2.2


theorem ev_bound (k : K) {x : V} {r : ℝ} (hx : ‖x‖ ≤ r) :
    ‖ev k x‖ ≤ r^k.n := by
  have n := (norm_nonneg _).trans hx
  have h (i : Fin 4) := (coord x i).trans hx
  simp only [ev,K.n,norm_mul,norm_pow,pow_add]
  exact mul_le_mul (mul_le_mul (mul_le_mul (pow_le_pow_left₀ (norm_nonneg _) (h 0) _)
    (pow_le_pow_left₀ (norm_nonneg _) (h 1) _) (by positivity) (by positivity))
    (pow_le_pow_left₀ (norm_nonneg _) (h 2) _) (by positivity) (by positivity))
    (pow_le_pow_left₀ (norm_nonneg _) (h 3) _) (by positivity) (by positivity)

end
end AGlob.Basin.Spin


/-!
Soundness of the graded residual budget.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def Grade.total (g : Grade) (w : ℕ → ℝ) :=
  g.a*w 1+g.b*w 2+g.c*w 3+g.d*w 4+g.e*w 5+g.f*w 6+g.g*w 7+g.h*w 8
def Grade.val (g : Grade) (r : ℝ) := g.total (fun i => r^i) / (unit:ℝ)
def Grade.der (g : Grade) (r : ℝ) := g.total (fun i => i*r^(i-1)) / (unit:ℝ)

theorem Grade.total_add (g h : Grade) (w : ℕ → ℝ) :
    (g.add h).total w = g.total w + h.total w := by
  simp only [Grade.total,Grade.add,Nat.cast_add]
  ring

theorem Below.mono {p q : Grade} (h : Below p q) {w : ℕ → ℝ} (n : ∀ i, 0 ≤ w i) :
    p.total w ≤ q.total w := by
  rcases h with ⟨a,b,c,d,e,f,g,i,_⟩
  unfold Grade.total
  have h0 := mul_le_mul_of_nonneg_right (Nat.cast_le (α:=ℝ) |>.mpr a) (n 1)
  have h1 := mul_le_mul_of_nonneg_right (Nat.cast_le (α:=ℝ) |>.mpr b) (n 2)
  have h2 := mul_le_mul_of_nonneg_right (Nat.cast_le (α:=ℝ) |>.mpr c) (n 3)
  have h3 := mul_le_mul_of_nonneg_right (Nat.cast_le (α:=ℝ) |>.mpr d) (n 4)
  have h4 := mul_le_mul_of_nonneg_right (Nat.cast_le (α:=ℝ) |>.mpr e) (n 5)
  have h5 := mul_le_mul_of_nonneg_right (Nat.cast_le (α:=ℝ) |>.mpr f) (n 6)
  have h6 := mul_le_mul_of_nonneg_right (Nat.cast_le (α:=ℝ) |>.mpr g) (n 7)
  have h7 := mul_le_mul_of_nonneg_right (Nat.cast_le (α:=ℝ) |>.mpr i) (n 8)
  linarith only [h0,h1,h2,h3,h4,h5,h6,h7]

theorem ok {t : Term4} (h : (cost t).a < unit) : 1 ≤ t.1.n ∧ t.1.n ≤ 8 := by
  by_contra v
  have a : t.1.n ≠ 1 := by omega
  have b : ¬ (2 ≤ t.1.n ∧ t.1.n ≤ 8) := by omega
  simp [cost,a,b] at h

theorem cost_total {t : Term4} (h : (cost t).a < unit) (w : ℕ → ℝ) :
    (cost t).total w = fee t.2*w t.1.n := by
  obtain ⟨lo,hi⟩ := ok h
  generalize he : t.1.n = m at lo hi
  unfold Grade.total cost
  simp only [he]
  interval_cases m <;> norm_num

variable {p : MP} {f : V → ℂ} {g : Grade} {x y : V} {r : ℝ}
theorem Below.low (h : Below (account p) g) : (account p).a < unit :=
  h.1.trans_lt h.2.2.2.2.2.2.2.2

theorem val_total (c : Cov p f) (h : (account p).a < unit) (hx : ‖x‖ ≤ r) :
    ‖f x‖ * (unit:ℝ) ≤ (account p).total (fun i => r^i) := by
  induction c with
  | nil => simp [account,Grade.total]
  | @cons t p a f ht _ ih =>
    change (cost t).a + (account p).a < _ at h
    have q : (cost t).a < unit := by omega
    rw [account,Grade.total_add,cost_total q]
    refine (mul_le_mul_of_nonneg_right (norm_add_le ..) (Nat.cast_nonneg _)).trans ?_
    rw [add_mul,norm_mul,mul_right_comm]
    exact add_le_add (mul_le_mul ht.size (ev_bound t.1 hx) (norm_nonneg _) (Nat.cast_nonneg _))
      (ih (by omega))

theorem der_total (c : Cov p f) (h : (account p).a < unit) (hx : ‖x‖ ≤ r) (hy : ‖y‖ ≤ r) :
    ‖f x-f y‖ * (unit:ℝ) ≤ (account p).total (fun i => i*r^(i-1))*‖x-y‖ := by
  induction c with
  | nil => simp [account,Grade.total]
  | @cons t p a f ht _ ih =>
    change (cost t).a + (account p).a < _ at h
    have q : (cost t).a < unit := by omega
    rw [account,Grade.total_add,cost_total q,add_mul]
    dsimp only
    rw [show a*ev t.1 x+f x-(a*ev t.1 y+f y) =
      a*(ev t.1 x-ev t.1 y)+(f x-f y) by ring]
    refine (mul_le_mul_of_nonneg_right (norm_add_le ..) (Nat.cast_nonneg _)).trans ?_
    rw [add_mul,norm_mul,mul_right_comm]
    refine add_le_add ?_ (ih (by omega))
    have v := ev_delta t.1 hx hy
    rcases ((norm_nonneg _).trans hx).eq_or_lt with e|hr
    · have a := norm_le_zero_iff.mp (hx.trans e.ge)
      have b := norm_le_zero_iff.mp (hy.trans e.ge)
      simp [a,b]
    have w : ‖ev t.1 x-ev t.1 y‖ ≤ (t.1.n:ℝ)*r^(t.1.n-1)*‖x-y‖ := by
      apply le_of_mul_le_mul_left _ hr
      have n := (ok q).1
      rw [show r^t.1.n = r^(t.1.n-1)*r by rw [←pow_succ,Nat.sub_add_cancel n]] at v
      linarith only [v]
    rw [mul_assoc (fee t.2:ℝ)]
    exact mul_le_mul ht.size w (norm_nonneg _) (Nat.cast_nonneg _)

theorem un : (0:ℝ) < unit := by norm_num [unit]
theorem Below.val (h : Below (account p) g) (c : Cov p f) (hx : ‖x‖ ≤ r) :
    ‖f x‖ ≤ g.val r := by
  have n := (norm_nonneg _).trans hx
  exact (le_div_iff₀ un).mpr ((val_total c h.low hx).trans (h.mono (by intro i; positivity)))

theorem Below.der (h : Below (account p) g) (c : Cov p f) (hx : ‖x‖ ≤ r) (hy : ‖y‖ ≤ r) :
    ‖f x-f y‖ ≤ g.der r*‖x-y‖ := by
  have n := (norm_nonneg _).trans hx
  rw [Grade.der,div_mul_eq_mul_div]
  exact (le_div_iff₀ un).mpr ((der_total c h.low hx hy).trans
    (mul_le_mul_of_nonneg_right (h.mono (by intro i; positivity)) (norm_nonneg _)))

end
end AGlob.Basin.Spin


/-!
The residual tests for the polynomial observable.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

set_option maxHeartbeats 800000000
set_option maxRecDepth 49152
theorem testP : Below (account mOff) perturb := by unfold Below; decide +kernel
theorem testS (j : Fin 2) : Below (account (mJmp (High.idx j))) stable := by
  fin_cases j <;> unfold Below <;> decide +kernel
theorem testB : Below (account mBase) main := by unfold Below; decide +kernel
theorem testE : Below (account mExtra) slopeC := by unfold Below; decide +kernel

end
end AGlob.Basin.Spin


/-!
Parameter window and physical coordinates.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ}
structure Band (A : Basis4) (b : ℝ) : Prop where
  h : Exact4 A
  lo : 2/10^16 ≤ b-A.B
  hi : b ≤ Window.top A.B

theorem Band.side (q : Band A b) : A.B < b := by linarith only [q.lo]
theorem Band.pos (q : Band A b) : 0 < b := q.h.bpos.trans q.side
theorem Band.bound (q : Band A b) : b-A.B ≤ 0.00035 := by
  have v := q.hi
  unfold Window.top Window.step at v
  linarith only [v]
theorem Band.diff (q : Band A b) : gap.holds (b-A.B) := by
  norm_num [IB.holds,gap,baseS]
  constructor <;> linarith only [q.side,q.bound]
theorem Band.ib (q : Band A b) : big.holds b := by
  simpa only [big,add_sub_cancel] using q.h.hb.add q.diff
theorem Band.top (q : Band A b) : b ≤ 879/1000 := q.hi.trans (Window.limits q.h).1
theorem Band.lt (q : Band A b) : b < 1 := q.top.trans_lt (by norm_num)
theorem Band.param (q : Band A b) : nw b ∈ Ioo (0:ℝ) δ_V :=
  ⟨nw_pos q.pos.le q.lt,nw_lt q.pos q.lt.le⟩

theorem divided (h : Exact4 A) (hb : big.holds b) :
    dp.holds (Edge.pdif b A.B) ∧ dq.holds (Edge.qdif b A.B) := by
  have v := ((gg_ib.mul mm_ib).add ((gg_ib.mul (one_ib.add kk_ib)).mul hb)).add (hb.mul hb)
  have w := params_ib h.hb
  have il := (((gg_ib.mul (one_ib.add kk_ib)).add hb).add h.hb)
  have r := (dd_ib.mul (one_ib.add kk_ib)).add one_ib
  have c := (dd_ib.mul mm_ib).add (r.mul hb)
  exact ⟨((c.add (h.hb.mul r)).sub (w.hp.mul il)).divPos v (by decide +kernel),
    ((gg_ib.sub (dd_ib.mul (hb.add h.hb))).sub (w.hq.mul il)).divPos v (by decide +kernel)⟩


open Edge in
theorem Band.split (q : Band A b) (x : Pt) :
    origF A.T A.S (pw b) (qw b) x = endF A x+(b-A.B) • W A b x := by
  have mix := vx_mix (d:=1) (i:=-(b-A.B)) (j:=b-A.B) (k:=1)
    (p:=pw b) (q:=qw b) (pm':=pdif b A.B) (qm':=qdif b A.B)
    (p':=pw A.B) (q':=qw A.B) (by ring)
    (by simpa only [one_mul] using jumpP q.pos q.h.bpos)
    (by simpa only [one_mul] using jumpQ q.pos q.h.bpos) (mv A.T x)
  rw [←endF_eq q.h]
  funext i
  simp only [W,origF,Pi.add_apply,Pi.smul_apply,Pi.sub_apply,smul_eq_mul]
  linear_combination mix.mv A.S i


theorem Band.encode (hb : Band A b) (x : Pt) : High.input b (High.output b x) = x := by
  funext i
  have nz := (scale_pos hb.pos hb.lt.le i).ne'
  simp [High.input,center,normX,High.output,physical,nz]
theorem Band.decode (hb : Band A b) (z : State) : High.output b (High.input b z) = z := by
  simp only [High.output,High.input,center,sub_add_cancel,physical_norm hb.pos hb.lt.le]
theorem Band.centered (hb : Band A b) : High.input b (eq4 b) = 0 := by
  rw [show eq4 b = High.output b 0 by simp [High.output,eq4]; rfl,hb.encode]

theorem Band.path {x : Path} {t : ℝ} (hb : Band A b) (hx : IsSolution (nw b) x) (ht : 0 ≤ t) :
    HasDerivWithinAt (fun v => High.input b (x v))
      (vx (AGlob.pw b) (AGlob.qw b) (High.input b (x t))) (Ici 0) t := by
  unfold High.input
  rw [←field_center hb.pos]
  apply hasDerivWithinAt_pi.mpr
  intro i
  have d := (((hasDerivWithinAt_pi.mp (hx.2 t ht) i).sub_const (offsetX b i)).div_const
    (scaleX b i)).sub_const 1
  apply d.congr_deriv
  have e := scale_field hb.pos (normX b (x t)) i
  rw [physical_norm hb.pos hb.lt.le] at e
  rw [e,mul_div_cancel_left₀ _ (scale_pos hb.pos hb.lt.le i).ne']


theorem Band.inverse (q : Band A b) (x : Pt) : Edge.xi A b (Edge.back A b x) = x := by
  rw [Edge.xi,Edge.back,q.encode,q.h.invST]
theorem Band.restore (q : Band A b) (z : State) : Edge.back A b (Edge.xi A b z) = z := by
  rw [Edge.xi,Edge.back,q.h.invTS,q.decode]
theorem Band.center (q : Band A b) : Edge.xi A b (eq4 b) = 0 := by
  funext i
  simp [Edge.xi,q.centered,mv,AGlob.lin]
theorem Band.deriv (q : Band A b) {x : Path} {t : ℝ} (hx : IsSolution (nw b) x) (ht : 0 ≤ t) :
    HasDerivWithinAt (fun u => Edge.xi A b (x u))
      (endF A (Edge.xi A b (x t))+(b-A.B) • Edge.W A b (Edge.xi A b (x t))) (Ici 0) t := by
  rw [←q.split,origF,Edge.xi,q.h.invTS]
  exact hasDerivWithinAt_pi.mpr (fun i => Edge.linear_path (A.S i) (q.path hx ht))


def rates (q : Band A b) : Rates where
  α := (b-A.B)*(exactC coeffK).re
  ω := A.w+(b-A.B)*(exactC coeffK).im
  g := exactC coeffG
  lam := ![A.slow,A.fast]
  cubic _ := 0
  growth := by
    norm_num [mem_Ioo,approx,exactC,coeffK]
    constructor <;> linarith only [q.side,q.bound]
  freq := by
    have e := q.h.hw
    norm_num [mem_Ioo,approx,exactC,coeffK,iw,IB.holds,baseS] at e ⊢
    constructor <;> linarith only [q.side,q.bound,e.1,e.2]
  damping := by norm_num [exactC,coeffG,approx]
  magnitude := by
    apply (sq_lt_sq₀ (norm_nonneg _) (by norm_num : (0:ℝ) ≤ 0.34)).mp
    rw [Complex.sq_norm,Complex.normSq_apply]
    norm_num [exactC,coeffG,approx]
  stable j := by
    have e := q.h.hs
    have f := q.h.hf
    norm_num [islow,ifast,IB.holds,baseS] at e f
    fin_cases j
    · change A.slow < _
      linarith only [e.2]
    · change A.fast < _
      linarith only [f.2]
  higher j := by norm_num


theorem alpha (q : Band A b) :
    0.89*(b-A.B) ≤ (rates q).α ∧ (rates q).α ≤ 0.000314 := by
  norm_num [rates,approx,exactC,coeffK]
  constructor <;> linarith only [q.side,q.bound]

end
end AGlob.Basin.Spin


/-!
The real invariant slice and the exact reconstruction from a complex pair.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ}

def raw (x : Pt) : V := ![⟨x 0,-x 1⟩,⟨x 0,x 1⟩,↑(2*x 2),↑(2*x 3)]
def M (A : Basis4) (i : Fin 4) (x : V) :=
  lin ![⟨1/2*A.T i 0,1/2*A.T i 1⟩,⟨1/2*A.T i 0,-(1/2*A.T i 1)⟩,
    ↑(1/2*A.T i 2),↑(1/2*A.T i 3)] x
def output (A : Basis4) (j : Fin 4) : V := raw (fun i => A.S i j)
def lift (A : Basis4) (u v : ℂ) : V := fun i => output A 0 i*u+output A 1 i*v

theorem M_cov (h : Exact4 A) (i : Fin 4) : Cov (linearI i) (M A i) := by
  have t : half.holds (1/2) := one_ib.divPos two_ib (by decide)
  have f : ∀ j, (half.mul (boxT i j)).holds (1/2*A.T i j) := fun j => t.mul (h.ht i j)
  have a : (⟨half.mul (boxT i 0),half.mul (boxT i 1)⟩:CI).holds
      ⟨1/2*A.T i 0,1/2*A.T i 1⟩ := ⟨f 0,f 1⟩
  have d : (⟨half.mul (boxT i 0),half.mul (boxT i 1).neg⟩:CI).holds
      ⟨1/2*A.T i 0,-(1/2*A.T i 1)⟩ := ⟨f 0,by rw [←mul_neg]; exact t.mul (h.ht i 1).neg⟩
  unfold linearI
  refine (Cov.cons (t:=(kx,_)) a (Cov.cons (t:=(ky,_)) d
    (Cov.cons (t:=(kz,CI.real (half.mul (boxT i 2)))) (CI.holds.real (f 2)) (Cov.single (k:=kr) (CI.holds.real (f 3)))))).swap ?_
  intro x
  simp [M,ev,kx,ky,kz,kr,lin]

theorem output_cov (h : Exact4 A) (j i : Fin 4) : (out j i).holds (output A j i) := by
  fin_cases i
  · exact ⟨h.hi 0 j,(h.hi 1 j).neg⟩
  · exact ⟨h.hi 0 j,h.hi 1 j⟩
  · exact (CI.holds.real (two_ib.mul (h.hi 2 j)))
  · exact (CI.holds.real (two_ib.mul (h.hi 3 j)))

theorem lift_cov (h : Exact4 A) {p r : MP} {f g : V → ℂ}
    (c : Cov p f) (d : Cov r g) : VC (liftP p r) (fun x => lift A (f x) (g x)) :=
  fun i => (c.scale (output_cov h 0 i)).add (d.scale (output_cov h 1 i))

theorem M_raw (A : Basis4) (x : Pt) (i : Fin 4) : M A i (raw x) = ↑(mv A.T x i) := by
  apply Complex.ext <;> simp [M,raw,lin,mv,AGlob.lin,Complex.mul_re,Complex.mul_im] <;> ring

theorem lift_real (A : Basis4) (x y : ℝ) :
    lift A ↑x ↑y = raw (mv A.S ![x,y,0,0]) := by
  funext i
  fin_cases i <;> apply Complex.ext <;>
    simp [lift,output,raw,mv,AGlob.lin,Complex.mul_re,Complex.mul_im] <;> ring

theorem raw_linear (x y : Pt) (d : ℝ) : raw (x+d • y) = raw x+(d:ℂ) • raw y := by
  funext i
  fin_cases i <;> apply Complex.ext <;>
    simp [raw,Complex.mul_re,Complex.mul_im] <;> ring

theorem raw_der {x : ℝ → Pt} {t : ℝ} {w : Pt} (h : HasDerivWithinAt x w (Ici 0) t) :
    HasDerivWithinAt (fun u => raw (x u)) (raw w) (Ici 0) t := by
  have d := hasDerivWithinAt_pi.mp h
  have a (x : Pt) : raw x 0 = (x 0:ℂ)-Complex.I*x 1 := by
    apply Complex.ext <;> simp [raw]
  have c (x : Pt) : raw x 1 = (x 0:ℂ)+Complex.I*x 1 := by
    apply Complex.ext <;> simp [raw]
  apply hasDerivWithinAt_pi.mpr
  intro i
  fin_cases i
  · simp only [Fin.reduceFinMk,a]
    exact (d 0).ofReal_comp.sub ((d 1).ofReal_comp.const_mul Complex.I)
  · simp only [Fin.reduceFinMk,c]
    exact (d 0).ofReal_comp.add ((d 1).ofReal_comp.const_mul Complex.I)
  · exact ((d 2).const_mul 2).ofReal_comp
  · exact ((d 3).const_mul 2).ofReal_comp

end
end AGlob.Basin.Spin


/-!
The complex polynomial field and interval enclosures.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ}
def con (A : Basis4) (x : V) := (kk:ℂ)*M A 1 x + M A 2 x+(mm:ℂ)*M A 3 x
def j (A : Basis4) (p q : ℝ) (x : V) := -((p:ℂ)*M A 0 x+(q:ℂ)*con A x)
def n (A : Basis4) (p q : ℝ) (x : V) :=
  ((gg*p:ℝ):ℂ)*(M A 0 x*M A 3 x)-(q:ℂ)*(M A 1 x*M A 2 x)
def Q (A : Basis4) (x : V) :=
  lift A (M A 0 x*j A (pw A.B) (qw A.B) x) (n A (pw A.B) (qw A.B) x)
def w0 (A : Basis4) (p q : ℝ) (x : V) :=
  lift A (j A p q x+M A 0 x*j A p q x)
    ((q:ℂ)*(M A 0 x-M A 1 x-M A 2 x)+((gg*p:ℝ):ℂ)*M A 3 x+n A p q x)
def W (A : Basis4) (b : ℝ) := w0 A (Edge.pdif b A.B) (Edge.qdif b A.B)
def iw0 (A : Basis4) : ℂ := ⟨0,A.w⟩
def Rot (A : Basis4) (x : V) : V :=
  ![iw0 A*x 0,-iw0 A*x 1,(A.slow:ℂ)*x 2,(A.fast:ℂ)*x 3]
def F (A : Basis4) (x : V) := Rot A x + Q A x
def Jmp (A : Basis4) (b : ℝ) (x : V) := Q A x + ((b-A.B:ℝ):ℂ) • W A b x
def Full (A : Basis4) (b : ℝ) (x : V) := F A x + ((b-A.B:ℝ):ℂ) • W A b x

theorem Cov.sc {p : MP} {i : IB} {f : V → ℂ} {r : ℝ} (h : Cov p f) (t : i.holds r) :
    Cov (sc i p) (fun x => (r:ℂ)*f x) := h.scale (CI.holds.real t)
theorem con_cov (h : Exact4 A) : Cov mKon (con A) :=
  (((M_cov h 1).sc kk_ib).add (M_cov h 2)).add ((M_cov h 3).sc mm_ib)
theorem j_cov (h : Exact4 A) {u v : IB} {p q : ℝ} (a : u.holds p) (d : v.holds q) :
    Cov (mJ u v) (j A p q) :=
  (((M_cov h 0).sc a).add ((con_cov h).sc d)).neg
theorem n_cov (h : Exact4 A) {u v : IB} {p q : ℝ} (a : u.holds p) (d : v.holds q) :
    Cov (mN u v) (n A p q) :=
  (((M_cov h 0).mul (M_cov h 3)).sc (gg_ib.mul a)).sub
    (((M_cov h 1).mul (M_cov h 2)).sc d)
theorem Q_cov (h : Exact4 A) : VC mQ (Q A) :=
  let v := params_ib h.hb
  lift_cov h ((M_cov h 0).mul (j_cov h v.hp v.hq)) (n_cov h v.hp v.hq)
theorem W_cov (q : Band A b) : VC mW (W A b) := by
  obtain ⟨a,d⟩ := divided q.h q.ib
  have t := j_cov q.h a d
  have m := M_cov q.h
  exact lift_cov q.h (t.add ((m 0).mul t))
    ((((((m 0).sub (m 1)).sub (m 2)).sc d).add ((m 3).sc (gg_ib.mul a))).add (n_cov q.h a d))
theorem ix_ok (h : Exact4 A) : ix.holds (iw0 A) := ⟨iz_ok,h.hw⟩
theorem Rot_cov (h : Exact4 A) : VC mRot (Rot A) := by
  intro i
  fin_cases i
  · exact (Cov.single (k:=kx) (ix_ok h)).swap (fun x => by simp [ev,kx,Rot])
  · exact (Cov.single (k:=ky) (ix_ok h).neg).swap (fun x => by simp [ev,ky,Rot])
  · exact (Cov.single (k:=kz) (CI.holds.real h.hs)).swap (fun x => by simp [ev,kz,Rot])
  · exact (Cov.single (k:=kr) (CI.holds.real h.hf)).swap (fun x => by simp [ev,kr,Rot])
theorem F_cov (h : Exact4 A) : VC mF (F A) :=
  fun i => (Rot_cov h i).add (Q_cov h i)
theorem Jmp_cov (q : Band A b) : VC mJmp (Jmp A b) :=
  fun i => (Q_cov q.h i).add ((W_cov q i).sc q.diff)
theorem Full_cov (q : Band A b) : VC mFull (Full A b) :=
  fun i => (F_cov q.h i).add ((W_cov q i).sc q.diff)

end
end AGlob.Basin.Spin


/-!
Exact restriction of the polynomial vector field to the real slice.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ}
theorem Q_raw (A : Basis4) (x : Pt) : Q A (raw x) = raw (nf A x) := by
  unfold Q nf nx
  rw [←lift_real]
  simp only [n,j,con,M_raw,j0,kon]
  push_cast
  rfl

theorem W_raw (A : Basis4) (b : ℝ) (x : Pt) : W A b (raw x) = raw (Edge.W A b x) := by
  have v (p q : ℝ) (y : Pt) :
      mv A.S (vx p q y) - mv A.S (vx 0 0 y) =
      mv A.S ![j0 p q y+y 0*j0 p q y,
        q*(y 0-y 1-y 2)+gg*p*y 3+(gg*p*(y 0*y 3)-q*(y 1*y 2)),0,0] := by
    funext i
    simp [mv,AGlob.lin,vx,jx,nx,j0]
    ring
  unfold W w0 Edge.W origF
  rw [v,←lift_real]
  simp only [n,j,con,M_raw,j0,kon]
  push_cast
  rfl

theorem rot_raw (A : Basis4) (x : Pt) : Rot A (raw x) = raw (rot A x) := by
  funext i
  fin_cases i <;> apply Complex.ext <;>
    simp [raw,Rot,iw0,rot,Complex.mul_re,Complex.mul_im] <;> ring

theorem F_raw (A : Basis4) (x : Pt) : F A (raw x) = raw (endF A x) := by
  rw [F,rot_raw,Q_raw]
  simpa only [one_smul,Complex.ofReal_one] using! (raw_linear (rot A x) (nf A x) 1).symm

theorem Full_raw (A : Basis4) (b : ℝ) (x : Pt) :
    Full A b (raw x) = raw (endF A x+(b-A.B) • Edge.W A b x) := by
  rw [Full,F_raw,W_raw,raw_linear]

def X (A : Basis4) (b : ℝ) (z : State) : V := raw (Edge.xi A b z)
theorem Band.xd (q : Band A b) {x : Path} {t : ℝ} (hx : IsSolution (nw b) x) (ht : 0 ≤ t) :
    HasDerivWithinAt (fun u => X A b (x u)) (Full A b (X A b (x t))) (Ici 0) t := by
  unfold X
  rw [Full_raw]
  exact raw_der (q.deriv hx ht)

theorem raw_sq (x : Pt) : raw x 0 * raw x 1 = ((‖raw x 0‖^2:ℝ):ℂ) := by
  rw [Complex.sq_norm,Complex.normSq_apply]
  apply Complex.ext <;> simp [raw,Complex.mul_re,Complex.mul_im]
  ring
theorem raw_stable (x : Pt) (j : Fin 2) : raw x (High.idx j) = ↑(2*x (High.idx j)) := by
  fin_cases j <;> rfl
theorem raw_size (x : Pt) : ‖raw x‖ = max ‖raw x 0‖ (max |2*x 2| |2*x 3|) := by
  have e : ‖raw x 1‖ = ‖raw x 0‖ := by
    apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    simp [Complex.sq_norm,Complex.normSq_apply,raw]
  apply le_antisymm
  · apply (pi_norm_le_iff_of_nonneg ((norm_nonneg _).trans (le_max_left ..))).mpr
    intro i
    fin_cases i
    · exact le_max_left ..
    · exact e.trans_le (le_max_left ..)
    · rw [show (⟨2,by decide⟩:Fin 4) = High.idx 0 by rfl,raw_stable,Complex.norm_real,Real.norm_eq_abs]
      exact (le_max_left ..).trans (le_max_right ..)
    · rw [show (⟨3,by decide⟩:Fin 4) = High.idx 1 by rfl,raw_stable,Complex.norm_real,Real.norm_eq_abs]
      exact (le_max_right ..).trans (le_max_right ..)
  · have s (j : Fin 2) := norm_le_pi_norm (raw x) (High.idx j)
    simp only [raw_stable,Complex.norm_real,Real.norm_eq_abs] at s
    exact max_le (norm_le_pi_norm _ _) (max_le (s 0) (s 1))
theorem raw_sub (x y : Pt) : raw (x-y) = raw x-raw y := by
  simpa [sub_eq_add_neg] using raw_linear x y (-1)
theorem raw_zero : raw 0 = 0 := by
  funext i
  fin_cases i <;> apply Complex.ext <;> simp [raw]

end
end AGlob.Basin.Spin


/-!
A degree-six polynomial observable. We enclose the base residual and its exact divided difference separately.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ}

structure Plane where
  h : V → ℂ
  k : V → ℂ
  dh : Field
  dk : Field
  hc : Cov hP h
  kc : Cov kP k
  hj : Jet hP h dh
  kj : Jet kP k dk

theorem plane : Nonempty Plane := by
  obtain ⟨h,hc⟩ := pack_has hPK hPC
  obtain ⟨k,kc⟩ := pack_has kPK kPC
  obtain ⟨dh,hj⟩ := hc.jet
  obtain ⟨dk,kj⟩ := kc.jet
  exact ⟨⟨h,k,dh,dk,hc,kc,hj,kj⟩⟩

theorem first_cov : Cov first (fun x => x 0) :=
  (Cov.single (k:=kx) (CI.holds.real one_ib)).swap (fun x => by simp [ev,kx])
theorem rr_cov : Cov rr (fun x => x 0*x 1) :=
  (Cov.single (k:=⟨1,1,0,0⟩) (CI.holds.real one_ib)).swap (fun x => by simp [ev])

namespace Plane
variable (p : Plane)
def off (A : Basis4) (b : ℝ) (x : V) := p.h x+((b-A.B:ℝ):ℂ)*p.k x
def P (A : Basis4) (b : ℝ) (x : V) := x 0+p.off A b x
def R0 (A : Basis4) (x : V) :=
  Q A x 0+lin (p.dh x) (F A x)-iw0 A*p.h x-exactC coeffG*((x 0*x 1)*(x 0+p.h x))
def R1 (A : Basis4) (b : ℝ) (x : V) :=
  W A b x 0 + lin (p.dh x) (W A b x)+lin (p.dk x) (Full A b x) - iw0 A*p.k x -
    exactC coeffK*p.P A b x - exactC coeffG*((x 0*x 1)*p.k x)
def E (A : Basis4) (b : ℝ) (x : V) := p.R0 A x+((b-A.B:ℝ):ℂ)*p.R1 A b x

theorem off_cov (q : Band A b) : Cov mOff (p.off A b) := p.hc.add (p.kc.sc q.diff)
theorem P_cov (q : Band A b) : Cov (madd first mOff) (p.P A b) := first_cov.add (p.off_cov q)
theorem base_cov (h : Exact4 A) : Cov mBase (p.R0 A) :=
  (((Q_cov h 0).add (p.hj.grad_cov.dot (F_cov h))).sub (p.hc.scale (ix_ok h))).sub
    ((rr_cov.mul (first_cov.add p.hc)).scale (inside coeffG))
theorem extra_cov (q : Band A b) : Cov mExtra (p.R1 A b) :=
  (((((W_cov q 0).add (p.hj.grad_cov.dot (W_cov q))).add
    (p.kj.grad_cov.dot (Full_cov q))).sub (p.kc.scale (ix_ok q.h))).sub
    ((p.P_cov q).scale (inside coeffK))).sub ((rr_cov.mul p.kc).scale (inside coeffG))

theorem lin_add (w x y : V) (r : ℂ) : lin w (x+r • y) = lin w x + r*lin w y := by
  simp only [lin,Pi.add_apply,Pi.smul_apply,smul_eq_mul]
  ring

def dP (A : Basis4) (b : ℝ) (x : V) :=
  Full A b x 0 + (lin (p.dh x) (Full A b x) + ((b-A.B:ℝ):ℂ)*lin (p.dk x) (Full A b x))

theorem normal (A : Basis4) (b : ℝ) (x : V) :
    p.dP A b x = (iw0 A + ((b-A.B:ℝ):ℂ)*exactC coeffK + exactC coeffG*(x 0*x 1))*
      p.P A b x + p.E A b x := by
  have dl : lin (p.dh x) (Full A b x) = lin (p.dh x) (F A x) +
      ((b-A.B:ℝ):ℂ)*lin (p.dh x) (W A b x) := lin_add ..
  have f : Full A b x 0 = iw0 A*x 0 + Q A x 0+((b-A.B:ℝ):ℂ)*W A b x 0 := rfl
  rw [dP,f,dl,E,R0,R1,P,off]
  ring

theorem path (q : Band A b) {x : Path} {t : ℝ} (hx : IsSolution (nw b) x) (ht : 0 ≤ t) :
    HasDerivWithinAt (fun u => p.P A b (X A b (x u))) (p.dP A b (X A b (x t))) (Ici 0) t :=
  let d := q.xd hx ht
  (hasDerivWithinAt_pi.mp d 0).add ((p.hj.der d).add ((p.kj.der d).const_mul ((b-A.B:ℝ):ℂ)))
end Plane

end
end AGlob.Basin.Spin


/-!
Frame and velocities in the rotating plane.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {z : State}
namespace Plane
variable (p : Plane)
def frame (A : Basis4) (b : ℝ) : Frame where
  a z := (p.P A b (X A b z)).re
  b z := (p.P A b (X A b z)).im
  s j z := 2*Edge.xi A b z (High.idx j)

def resid (A : Basis4) (b : ℝ) (z : State) := p.E A b (X A b z)
def offset (A : Basis4) (b : ℝ) (z : State) := p.off A b (X A b z)
def chi (A : Basis4) (b : ℝ) (z : State) := ‖X A b z 0‖^2-(p.frame A b).R z

def model (q : Band A b) : Model where
  f := p.frame A b
  r := rates q
  err z := (rates q).g * (p.chi A b z : ℂ) * (p.frame A b).Z z + p.resid A b z
  remS j z := (Jmp A b (X A b z) (High.idx j)).re

theorem ZZ (A : Basis4) (b : ℝ) (z : State) : (p.frame A b).Z z = p.P A b (X A b z) := rfl
theorem Zform (q : Band A b) (z : State) :
    (p.model q).f.Z z = X A b z 0 + p.offset A b z := rfl
theorem nl (q : Band A b) (z : State) :
    (p.model q).nonlinear z = (rates q).g * ((‖X A b z 0‖^2:ℝ):ℂ) * (p.frame A b).Z z +
      p.resid A b z := by
  simp only [Model.nonlinear,model,chi,Complex.ofReal_sub]
  ring

theorem linear (q : Band A b) :
    (p.model q).lin = iw0 A + ((b-A.B:ℝ):ℂ)*exactC coeffK := by
  apply Complex.ext <;> simp [Model.lin,model,rates,iw0,Complex.mul_re,Complex.mul_im]

theorem vel (q : Band A b) (z : State) :
    (p.model q).vel z = p.dP A b (X A b z) := by
  rw [Model.vel,p.linear q,p.nl q,p.normal,show X A b z 0 * X A b z 1 =
    ((‖X A b z 0‖^2:ℝ):ℂ) from raw_sq _,p.ZZ]
  change _ * p.P A b (X A b z)+(exactC coeffG*_ * p.P A b (X A b z)+p.E A b (X A b z)) = _
  ring

theorem velS (q : Band A b) (i : Fin 2) (z : State) :
    (p.model q).velS i z = (Full A b (X A b z) (High.idx i)).re := by
  have v : Full A b (X A b z) = Rot A (X A b z) + Jmp A b (X A b z) := by
    rw [Full,F,Jmp,add_assoc]
  have r : (Rot A (X A b z) (High.idx i)).re = (rates q).lam i * (p.frame A b).s i z := by
    fin_cases i <;> simp [Rot,rates,High.idx,frame,X,raw,Complex.mul_re]
  rw [v,Pi.add_apply,Complex.add_re,r]
  simp only [Model.velS,Model.nonlinearS,model,rates,zero_mul,zero_add]

theorem deriv (q : Band A b) {x : Path} {t : ℝ} (hx : IsSolution (nw b) x) (ht : 0 ≤ t) :
    HasDerivWithinAt (fun v => (p.model q).f.a (x v)) ((p.model q).vel (x t)).re (Ici 0) t ∧
    HasDerivWithinAt (fun v => (p.model q).f.b (x v)) ((p.model q).vel (x t)).im (Ici 0) t ∧
    ∀ j, HasDerivWithinAt (fun v => (p.model q).f.s j (x v))
      ((p.model q).velS j (x t)) (Ici 0) t := by
  rw [p.vel q]
  have d := p.path q hx ht
  refine ⟨Complex.reCLM.hasFDerivAt.comp_hasDerivWithinAt t d,
    Complex.imCLM.hasFDerivAt.comp_hasDerivWithinAt t d,fun i => ?_⟩
  rw [p.velS q]
  have e := Complex.reCLM.hasFDerivAt.comp_hasDerivWithinAt t
    (hasDerivWithinAt_pi.mp (q.xd hx ht) (High.idx i))
  simpa only [X,Function.comp_apply,Complex.reCLM_apply,raw_stable,Complex.ofReal_re] using! e
end Plane

end
end AGlob.Basin.Spin


/-!
Scalar consequences of the four polynomial budgets.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def slow : Grade := line (3*10^24) (69*10^26)
theorem testSlow : Below (account (mJmp (High.idx 0))) slow := by
  unfold Below
  decide +kernel

theorem off_outer {r : ℝ} (n : 0 ≤ r) (h : r ≤ 0.19) :
    perturb.val r ≤ 0.233*r := by
  norm_num [Grade.val,Grade.total,perturb,unit]
  linarith only [n,mul_le_mul_of_nonneg_right h (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 3),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 4),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 5)]

theorem off_mid {r : ℝ} (n : 0 ≤ r) (h : r ≤ 0.08) :
    perturb.val r ≤ 0.09*r := by
  norm_num [Grade.val,Grade.total,perturb,unit]
  linarith only [n,mul_le_mul_of_nonneg_right h (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 3),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 4),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 5)]

theorem off_near {r : ℝ} (n : 0 ≤ r) (h : r ≤ 0.066) :
    perturb.val r ≤ 0.07*r := by
  norm_num [Grade.val,Grade.total,perturb,unit]
  linarith only [n,mul_le_mul_of_nonneg_right h (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 3),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 4),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 5)]

theorem off_small {r : ℝ} (n : 0 ≤ r) (h : r ≤ 0.054) :
    perturb.val r ≤ 0.057*r := by
  norm_num [Grade.val,Grade.total,perturb,unit]
  linarith only [n,mul_le_mul_of_nonneg_right h (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 3),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 4),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 5)]

theorem close_cost : 0.1273 + perturb.val 0.1273 < 0.14565 := by
  norm_num [Grade.val,Grade.total,perturb,unit]

theorem lip_off : perturb.der 0.054 ≤ 0.12 ∧ perturb.der 0.19 ≤ 0.53 := by
  norm_num [Grade.der,Grade.total,perturb,unit]
theorem lip_stable : stable.der 0.0531*1.14 ≤ 1.65 := by
  norm_num [Grade.der,Grade.total,stable,line,unit]

theorem lip_main {t d : ℝ} (n : 0 ≤ t) (h : t ≤ 0.05) (lo : 2/10^16 ≤ d) :
    main.der (1.062*t) ≤ 0.0019*t^2+0.00001*d := by
  norm_num [Grade.der,Grade.total,main,unit]
  linarith only [sq_nonneg (t-0.00000001),sq_nonneg t,lo,n,
    mul_le_mul_of_nonneg_right h (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 3),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 4),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 5),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 6)]

theorem lip_extra {t : ℝ} (n : 0 ≤ t) (h : t ≤ 0.05) :
    slopeC.der (1.062*t) ≤ 0.0041+5.6*t^2 := by
  norm_num [Grade.der,Grade.total,slopeC,unit]
  linarith only [n,h,sq_nonneg t,mul_le_mul_of_nonneg_right h (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 3),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 4),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 5)]

theorem lip_E {A : Basis4} {b t : ℝ} (q : Band A b) (n : 0 ≤ t) (h : t ≤ 0.05) :
    (main.der (1.062*t)+(b-A.B)*slopeC.der (1.062*t))*1.14 ≤
      0.006*((rates q).α+t^2) := by
  linarith only [lip_main n h q.lo,(alpha q).1,sq_nonneg t,q.side,
    mul_le_mul_of_nonneg_left (lip_extra n h) (sub_nonneg.mpr q.side.le),
    mul_le_mul_of_nonneg_right q.bound (sq_nonneg t)]

theorem error_middle {r : ℝ} (lo : 0.04 ≤ r) (h : r ≤ 0.08) :
    main.val r + 0.00035*slopeC.val r ≤ 0.003*r^3 := by
  have n : 0 ≤ r := by linarith only [lo]
  norm_num [Grade.val,Grade.total,main,slopeC,unit]
  linarith only [n,pow_nonneg n 3,mul_le_mul_of_nonneg_right lo (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right lo (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 3),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 4),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 5),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 6),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 7)]

theorem error_large {r : ℝ} (lo : 0.08 ≤ r) (h : r ≤ 0.19) :
    main.val r + 0.00035*slopeC.val r ≤ 0.023*r^3 := by
  have n : 0 ≤ r := by linarith only [lo]
  norm_num [Grade.val,Grade.total,main,slopeC,unit]
  linarith only [n,pow_nonneg n 3,mul_le_mul_of_nonneg_right lo (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right lo (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 1),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 2),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 3),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 4),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 5),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 6),
    mul_le_mul_of_nonneg_right h (pow_nonneg n 7)]

end
end AGlob.Basin.Spin


/-!
Size and separation estimates for the polynomial coordinates.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {z w : State}
def cap : ℝ := 0.14565
theorem X_zero (q : Band A b) : X A b (eq4 b) = 0 := by rw [X,q.center,raw_zero]
theorem raw_bound (x : Pt) : ‖x‖ ≤ ‖raw x‖ := by
  apply (pi_norm_le_iff_of_nonneg (norm_nonneg _)).mpr
  intro i
  rw [Real.norm_eq_abs]
  have c := norm_le_pi_norm (raw x) 0
  have v (j : Fin 2) := norm_le_pi_norm (raw x) (High.idx j)
  simp only [raw_stable,Complex.norm_real,Real.norm_eq_abs,abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 2)] at v
  fin_cases i
  · exact (Complex.abs_re_le_norm _).trans c
  · have u := (Complex.abs_im_le_norm _).trans c
    change |-x 1| ≤ _ at u
    rwa [abs_neg] at u
  · change |x (High.idx 0)| ≤ _
    linarith only [v 0,norm_nonneg (raw x)]
  · change |x (High.idx 1)| ≤ _
    linarith only [v 1,norm_nonneg (raw x)]

namespace Plane
variable (p : Plane)

def D (A : Basis4) (b : ℝ) : Set State :=
  {z | ‖X A b z‖ ≤ 0.19 ∧ (p.frame A b).size z ≤ cap}
def small (A : Basis4) (b : ℝ) : Set State :=
  {z ∈ p.D A b | (p.frame A b).size z ≤ 0.05}

theorem obs_zero (q : Band A b) : (p.frame A b).centered (eq4 b) := by
  have h := testP.val (p.off_cov q) (le_refl ‖X A b (eq4 b)‖)
  rw [X_zero q,norm_zero] at h
  norm_num [Grade.val,Grade.total,perturb,unit] at h
  have e : (p.frame A b).Z (eq4 b) = 0 := by rw [p.ZZ,P,X_zero q,h,Pi.zero_apply,zero_add]
  exact ⟨congrArg Complex.re e,congrArg Complex.im e,fun j => by simp [frame,q.center]⟩

theorem size_nn (A : Basis4) (b : ℝ) (z : State) : 0 ≤ (p.frame A b).size z :=
  (norm_nonneg _).trans ((p.frame A b).szZ z)
theorem sep_nn (A : Basis4) (b : ℝ) (z w : State) : 0 ≤ (p.frame A b).sep z w :=
  (norm_nonneg _).trans ((p.frame A b).sepZ z w)

theorem sizes (A : Basis4) (b : ℝ) (z : State) :
    ‖X A b z‖ = max ‖X A b z 0‖ (max |(p.frame A b).s 0 z| |(p.frame A b).s 1 z|) :=
  raw_size _

theorem low (A : Basis4) (b : ℝ) (z : State) :
    ‖X A b z‖ ≤ (p.frame A b).size z+‖p.offset A b z‖ := by
  rw [p.sizes]
  have a : X A b z 0 = (p.frame A b).Z z-p.offset A b z := by
    rw [p.ZZ,P,offset,add_sub_cancel_right]
  refine max_le ?_ ((max_le ((p.frame A b).szS 0 z) ((p.frame A b).szS 1 z)).trans
    (le_add_of_nonneg_right (norm_nonneg _)))
  rw [a]
  exact (norm_sub_le ..).trans (add_le_add_left ((p.frame A b).szZ z) _)

theorem upper (A : Basis4) (b : ℝ) (z : State) :
    (p.frame A b).size z ≤ ‖X A b z‖+‖p.offset A b z‖ := by
  refine max_le ?_ (le_trans ?_ (le_add_of_nonneg_right (norm_nonneg _)))
  · rw [p.ZZ,P]
    exact (norm_add_le ..).trans (add_le_add_left (norm_le_pi_norm _ _) _)
  · rw [p.sizes]
    exact le_max_right ..

theorem offset_le (q : Band A b) (z : State) :
    ‖p.offset A b z‖ ≤ perturb.val ‖X A b z‖ := testP.val (p.off_cov q) le_rfl

theorem compare (q : Band A b) (hz : ‖X A b z‖ ≤ 0.19) :
    0.767*‖X A b z‖ ≤ (p.frame A b).size z := by
  linarith only [p.low A b z,p.offset_le q z,off_outer (norm_nonneg _) hz]

theorem tight (q : Band A b) (hz : z ∈ p.small A b) :
    ‖X A b z‖ ≤ 1.062*(p.frame A b).size z ∧ ‖p.offset A b z‖ ≤ 0.07*(p.frame A b).size z := by
  have n := norm_nonneg (X A b z)
  have a : ‖X A b z‖ ≤ 0.066 := by linarith only [p.compare q hz.1.1,hz.2]
  have u := p.low A b z
  have v := p.offset_le q z
  have g : ‖X A b z‖ ≤ 0.054 := by linarith only [u,v,off_near n a,hz.2]
  constructor <;> linarith only [u,v,off_small n g,n]

theorem inner_max (q : Band A b) (hz : z ∈ p.small A b) : ‖X A b z‖ ≤ 0.0531 := by
  linarith only [(p.tight q hz).1,hz.2]

theorem del (A : Basis4) (b : ℝ) (z w : State) :
    ‖X A b z-X A b w‖ ≤ (p.frame A b).sep z w+‖p.offset A b z-p.offset A b w‖ := by
  have h : ‖X A b z-X A b w‖ = max ‖X A b z 0-X A b w 0‖
      (max |(p.frame A b).s 0 z-(p.frame A b).s 0 w|
        |(p.frame A b).s 1 z-(p.frame A b).s 1 w|) := by
    unfold X
    rw [←raw_sub,raw_size,raw_sub]
    simp only [frame,Pi.sub_apply,mul_sub]
    rfl
  rw [h]
  refine max_le ?_ ((max_le ((p.frame A b).sepS 0 z w) ((p.frame A b).sepS 1 z w)).trans
    (le_add_of_nonneg_right (norm_nonneg _)))
  rw [show X A b z 0-X A b w 0 = ((p.frame A b).Z z-(p.frame A b).Z w)-
    (p.offset A b z-p.offset A b w) by rw [p.ZZ,p.ZZ,P,P,offset,offset]; ring]
  exact (norm_sub_le ..).trans (add_le_add_left ((p.frame A b).sepZ z w) _)

theorem lip (q : Band A b) (hz : z ∈ p.small A b) (hw : w ∈ p.small A b) :
    ‖X A b z-X A b w‖ ≤ 1.14*(p.frame A b).sep z w ∧
    ‖p.offset A b z-p.offset A b w‖ ≤ 0.14*(p.frame A b).sep z w := by
  have v : ‖p.offset A b z-p.offset A b w‖ ≤ 0.12*‖X A b z-X A b w‖ :=
    (testP.der (p.off_cov q) ((p.inner_max q hz).trans (by norm_num : (0.0531:ℝ) ≤ 0.054))
      ((p.inner_max q hw).trans (by norm_num))).trans
      (mul_le_mul_of_nonneg_right lip_off.1 (norm_nonneg _))
  constructor <;> linarith only [p.del A b z w,v,norm_nonneg (X A b z-X A b w)]

theorem injective (q : Band A b) (hz : z ∈ p.D A b) (hw : w ∈ p.D A b) (ne : z ≠ w) :
    0 < (p.frame A b).sep z w := by
  have v : ‖p.offset A b z-p.offset A b w‖ ≤ 0.53*‖X A b z-X A b w‖ :=
    (testP.der (p.off_cov q) hz.1 hw.1).trans (mul_le_mul_of_nonneg_right lip_off.2 (norm_nonneg _))
  by_contra! h
  have a := raw_bound (Edge.xi A b z-Edge.xi A b w)
  rw [raw_sub] at a
  change _ ≤ ‖X A b z-X A b w‖ at a
  have e := sub_eq_zero.mp (norm_le_zero_iff.mp
    (show ‖Edge.xi A b z-Edge.xi A b w‖ ≤ 0 by linarith only [p.del A b z w,h,v,a]))
  exact ne ((q.restore z).symm.trans ((congrArg (Edge.back A b) e).trans (q.restore w)))
end Plane

end
end AGlob.Basin.Spin


/-!
Sufficient estimates for the nested domains. Strict contraction of differences outside the central cone.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure Panel (N : ℝ) (p : State) where
  m : Model
  outer : Set State
  compact : IsCompact outer
  center : p ∈ outer
  zero : m.f.centered p
  ca : ContinuousOn m.f.a outer
  cb : ContinuousOn m.f.b outer
  cs : ∀ j, ContinuousOn (m.f.s j) outer
  injective : ∀ z ∈ outer, ∀ w ∈ outer, z ≠ w → 0 < m.f.sep z w
  bound : ∀ z ∈ outer, m.f.size z ≤ cap
  local_ball : ∀ z ∈ outer, ∀ᶠ w in 𝓝 z, m.f.size w ≤ cap → w ∈ outer
  regular : ∀ z ∈ outer, ContinuousAt m.f.size z

  seed : ∃ z ∈ {z ∈ outer | m.f.size z ≤ 0.05}, InNonnegOrthant z ∧ 0 < U z ∧ 0 < m.f.R z ∧ m.f.tight z p
  cre : ContinuousOn (fun z => (m.err z).re) outer
  cim : ContinuousOn (fun z => (m.err z).im) outer
  deriv : ∀ {x : Path} {t : ℝ}, IsSolution N x → 0 ≤ t → x t ∈ outer →
    HasDerivWithinAt (fun v => m.f.a (x v)) (m.vel (x t)).re (Ici 0) t ∧
    HasDerivWithinAt (fun v => m.f.b (x v)) (m.vel (x t)).im (Ici 0) t ∧
    ∀ j, HasDerivWithinAt (fun v => m.f.s j (x v)) (m.velS j (x t)) (Ici 0) t

  central_diff : ∀ {z w : State}, z ∈ {z ∈ outer | m.f.size z ≤ 0.05} →
    w ∈ {z ∈ outer | m.f.size z ≤ 0.05} →
    ‖m.nonlinear z-m.nonlinear w‖ ≤ 0.007*m.f.sep z w
  stable_diff : ∀ j, ∀ {z w : State}, z ∈ {z ∈ outer | m.f.size z ≤ 0.05} →
    w ∈ {z ∈ outer | m.f.size z ≤ 0.05} →
    |m.nonlinearS j z-m.nonlinearS j w| ≤ 1.65*m.f.sep z w
  Q_bound : ∀ {z : State}, z ∈ {z ∈ outer | m.f.size z ≤ 0.05} →
    0 < m.f.R z → m.f.size z = ‖m.f.Z z‖ → ‖m.Q z‖ ≤ 0.06*(m.r.α+m.f.R z)
  quotient : ∀ {z w : State}, z ∈ {z ∈ outer | m.f.size z ≤ 0.05} →
    w ∈ {z ∈ outer | m.f.size z ≤ 0.05} →
    m.f.tight z p → m.f.tight w p → m.f.tight z w → m.f.same z w →
    m.f.R z < m.f.R w → m.r.α ≤ m.f.R w →
    ‖m.Q w-m.Q z‖ ≤ 0.1*(m.f.R w-m.f.R z)
  central_shell : ∀ {z : State}, z ∈ outer → 0.05 ≤ m.f.size z →
    m.f.size z = ‖m.f.Z z‖ → m.dr z < 0
  stable_shell : ∀ j, ∀ {z : State}, z ∈ outer → 0.05 ≤ m.f.size z →
    m.f.size z = |m.f.s j z| → 2*m.f.s j z*m.velS j z < 0

namespace Panel
variable {N : ℝ} {p : State} (c : Panel N p) {z w : State}

def inner := {z ∈ c.outer | c.m.f.size z ≤ 0.05}

theorem small (h : z ∈ c.inner) : ‖c.m.f.Z z‖ ≤ 0.05 :=
  (c.m.f.szZ _).trans h.2
theorem size_nn (z : State) : 0 ≤ c.m.f.size z :=
  (norm_nonneg _).trans (c.m.f.szZ z)
theorem sep_nn (z w : State) : 0 ≤ c.m.f.sep z w :=
  (norm_nonneg _).trans (c.m.f.sepZ z w)
theorem sq_bound (hz : z ∈ c.inner) : |c.m.f.R z| ≤ 0.05^2 := by
  rw [c.m.f.radius,abs_of_nonneg (sq_nonneg _)]
  exact pow_le_pow_left₀ (norm_nonneg _) (c.small hz) 2

private theorem cone_arith {s a b h k l mu α₀ ω₀ : ℝ}
    (hs : 0 < |s|) (ha : |a| ≤ |s|) (hb : |b| ≤ |s|)
    (hh : |h| ≤ 1.65*|s|) (hk : |k| ≤ 0.007*|s|) (hl : |l| ≤ 0.007*|s|)
    (hs₀ : mu < -1.7) (hα : 0 < α₀) :
    2*s*(mu*s+h)-(2*a*(α₀*a-ω₀*b+k)+2*b*(α₀*b+ω₀*a+l)) < 0 := by
  have prod {u v r : ℝ} (hu : |u| ≤ |s|) (hv : |v| ≤ r*|s|) :
      |u*v| ≤ r*s^2 := by
    rw [abs_mul]
    refine (mul_le_mul hu hv (abs_nonneg _) hs.le).trans ?_
    rw [←mul_assoc,mul_comm |s|,mul_assoc,←pow_two,sq_abs]
  have sp := sq_pos_of_ne_zero (abs_pos.mp hs)
  linarith only [mul_lt_mul_of_pos_right hs₀ sp,sp,le_of_abs_le (prod le_rfl hh),
    (abs_le.mp (prod ha hk)).1,(abs_le.mp (prod hb hl)).1,
    mul_nonneg hα.le (sq_nonneg a), mul_nonneg hα.le (sq_nonneg b)]

theorem gap_slope (hz : z ∈ c.inner) (hw : w ∈ c.inner) (ne : z ≠ w)
    (j : Fin 2) (nn : 0 ≤ c.m.f.gap j z w)
    (h : ∀ i, c.m.f.gap i z w ≤ c.m.f.gap j z w) :
    2*(c.m.f.s j z-c.m.f.s j w)*(c.m.velS j z-c.m.velS j w) -
      (2*(c.m.f.a z-c.m.f.a w)*((c.m.vel z).re-(c.m.vel w).re)+
       2*(c.m.f.b z-c.m.f.b w)*((c.m.vel z).im-(c.m.vel w).im)) < 0 := by
  have e := c.m.f.active j nn h
  have s := c.injective _ hz.1 _ hw.1 ne
  have a := (Complex.abs_re_le_norm _).trans (c.m.f.sepZ z w)
  have b := (Complex.abs_im_le_norm _).trans (c.m.f.sepZ z w)
  have t := c.stable_diff j hz hw
  have u := (Complex.abs_re_le_norm _).trans (c.central_diff hz hw)
  have v := (Complex.abs_im_le_norm _).trans (c.central_diff hz hw)
  rw [e] at s a b t u v
  have g := cone_arith (ω₀ := c.m.r.ω) s a b t u v (c.m.r.stable j) c.m.r.growth.1
  simp only [Model.velS,Model.vel,Model.lin,Frame.Z,Complex.add_re,Complex.add_im,
    Complex.mul_re,Complex.mul_im,Complex.sub_re,Complex.sub_im] at g ⊢
  linarith only [g]

theorem cone {x y : Path} {t : ℝ} (hx : IsSolution N x) (hy : IsSolution N y)
    (ht : 0 < t) (hz : x t ∈ c.inner) (hw : y t ∈ c.inner) (ne : x t ≠ y t)
    (j : Fin 2) (nn : 0 ≤ c.m.f.gap j (x t) (y t))
    (h : ∀ i, c.m.f.gap i (x t) (y t) ≤ c.m.f.gap j (x t) (y t)) :
    ∃ d < 0, HasDerivAt (fun v => c.m.f.gap j (x v) (y v)) d t := by
  obtain ⟨a,b,s⟩ := c.deriv hx ht.le hz.1
  obtain ⟨u,v,r⟩ := c.deriv hy ht.le hw.1
  refine ⟨_,c.gap_slope hz hw ne j nn h,?_⟩
  have at₀ := Ici_mem_nhds ht
  have d₁ := (((s j).hasDerivAt at₀).sub ((r j).hasDerivAt at₀)).fun_pow 2
  have d₂ := ((a.hasDerivAt at₀).sub (u.hasDerivAt at₀)).fun_pow 2
  have d₃ := ((b.hasDerivAt at₀).sub (v.hasDerivAt at₀)).fun_pow 2
  apply (d₁.sub (d₂.add d₃)).congr_deriv
  norm_num

end Panel

end
end AGlob.Basin.Spin


/-!
From slope bounds to a strict angular comparison at nonzero limiting radii.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

namespace Panel
variable {N : ℝ} {p : State} (c : Panel N p) {z : State} {x : Path} {t : ℝ}

theorem cdr : ContinuousOn c.m.dr c.outer := by
  have a := c.ca
  have b := c.cb
  have g : ContinuousOn (fun z => (c.m.err z).re) c.outer :=
    c.cre
  have h : ContinuousOn (fun z => (c.m.err z).im) c.outer :=
    c.cim
  unfold Model.dr Model.vel Model.nonlinear
  simp only [Complex.mul_re,Complex.mul_im,Complex.add_re,Complex.add_im,
    Complex.ofReal_re,Complex.ofReal_im,Frame.Z,Frame.R]
  fun_prop

theorem radial (hx : IsSolution N x) (ht : 0 ≤ t) (hz : x t ∈ c.outer) :
    HasDerivWithinAt (fun v => c.m.f.R (x v)) (c.m.dr (x t)) (Ici 0) t := by
  obtain ⟨a,b,_⟩ := c.deriv hx ht hz
  apply ((a.fun_pow 2).add (b.fun_pow 2)).congr_deriv
  unfold Model.dr
  norm_num
  ring

theorem tight_pos (h : c.m.f.tight z p) : 0 < c.m.f.R z :=
  c.m.f.positive h ⟨c.zero.1,c.zero.2.1⟩

theorem norm_radial (hx : IsSolution N x) (ht : 0 < t) (hz : x t ∈ c.outer)
    (h : 0 < c.m.f.R (x t)) :
    HasDerivAt (fun v => √(c.m.f.R (x v)))
      (√(c.m.f.R (x t))*(c.m.L (x t)).re) t := by
  apply (((c.radial hx ht.le hz).hasDerivAt (Ici_mem_nhds ht)).sqrt h.ne').congr_deriv
  rw [c.m.log_dr h,div_eq_iff (mul_pos (by norm_num : (0:ℝ)<2) (Real.sqrt_pos.mpr h)).ne']
  linear_combination -2*(c.m.L (x t)).re * Real.sq_sqrt h.le

theorem directions (hx : IsSolution N x) (ht : 0 < t) (hz : x t ∈ c.inner)
    (h : c.m.f.tight (x t) p) :
    HasDerivAt (fun v => c.m.f.X (x v)) (-c.m.f.Y (x t)*(c.m.L (x t)).im) t ∧
    HasDerivAt (fun v => c.m.f.Y (x v)) (c.m.f.X (x t)*(c.m.L (x t)).im) t := by
  obtain ⟨a,b,_⟩ := c.deriv hx ht.le hz.1
  have r := c.tight_pos h
  have d := c.norm_radial hx ht hz.1 r
  have n := (Real.sqrt_pos.mpr r).ne'
  constructor
  · apply ((a.hasDerivAt (Ici_mem_nhds ht)).fun_div d n).congr_deriv
    rw [c.m.log_vel r,Complex.mul_re,Frame.Y]
    simp only [Frame.Z]
    field_simp
    ring
  · apply ((b.hasDerivAt (Ici_mem_nhds ht)).fun_div d n).congr_deriv
    rw [c.m.log_vel r,Complex.mul_im,Frame.X]
    simp only [Frame.Z]
    field_simp
    ring

theorem centered_size (h : c.m.f.tight z p) : c.m.f.size z = ‖c.m.f.Z z‖ :=
  c.m.f.center_size c.zero (fun j => (h j).le)

theorem corrections (hz : z ∈ c.inner) (h : 0 < c.m.f.R z) (e : c.m.f.size z = ‖c.m.f.Z z‖) :
    |(c.m.L z).re-c.m.r.α| ≤ 0.34*c.m.f.R z + 0.06*(c.m.r.α+c.m.f.R z) ∧
    |(c.m.L z).im-c.m.r.ω| ≤ 0.34*c.m.f.R z + 0.06*(c.m.r.α+c.m.f.R z) := by
  have b : ‖c.m.L z-c.m.lin‖ ≤ 0.34*c.m.f.R z + 0.06*(c.m.r.α+c.m.f.R z) := by
    rw [Model.L,add_assoc,add_sub_cancel_left]
    refine (norm_add_le _ _).trans (add_le_add ?_ (c.Q_bound hz h e))
    rw [norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos h]
    exact mul_le_mul_of_nonneg_right c.m.r.magnitude.le h.le
  exact ⟨(Complex.abs_re_le_norm _).trans b,(Complex.abs_im_le_norm _).trans b⟩

theorem rates (hz : z ∈ c.inner) (h : c.m.f.tight z p) :
    |(c.m.L z).re| < 0.002 ∧ 1 < (c.m.L z).im ∧ (c.m.L z).im < 1.2 := by
  obtain ⟨a,b⟩ := c.corrections hz (c.tight_pos h) (c.centered_size h)
  have r := le_of_abs_le (c.sq_bound hz)
  obtain ⟨i,j⟩ := abs_le.mp a
  obtain ⟨k,l⟩ := abs_le.mp b
  rw [abs_lt]
  exact ⟨⟨by linarith only [i,r,c.m.r.growth.1,c.m.r.growth.2],by linarith only [j,r,c.m.r.growth.2]⟩,
    by linarith only [k,r,c.m.r.growth.2,c.m.r.freq.1],by linarith only [l,r,c.m.r.growth.2,c.m.r.freq.2]⟩

theorem expands (hz : z ∈ c.inner) (h : 0 < c.m.f.R z) (low : c.m.f.R z ≤ c.m.r.α)
    (cone : ∀ j, c.m.f.gap j z p ≤ 0) : 0 < c.m.dr z := by
  have e := c.m.f.center_size c.zero cone
  have l := (abs_le.mp (c.corrections hz h e).1).1
  have r := le_of_abs_le (c.sq_bound hz)
  rw [c.m.log_dr h]
  exact mul_pos (mul_pos (by norm_num) h)
    (by linarith only [l,low,h,mul_le_mul_of_nonneg_right r h.le])



end Panel

namespace Panel
variable {N : ℝ} {p : State} (c : Panel N p) {z w : State}

theorem rate_change (hz : z ∈ c.inner) (hw : w ∈ c.inner) (tz : c.m.f.tight z p)
    (tw : c.m.f.tight w p) (pair : c.m.f.tight z w) (ang : c.m.f.same z w)
    (lt : c.m.f.R z < c.m.f.R w) (big : c.m.r.α ≤ c.m.f.R w) :
    (c.m.L w).re-(c.m.L z).re ≤ -0.08*(c.m.f.R w-c.m.f.R z) ∧
    |(c.m.L w).im-(c.m.L z).im| ≤ 0.44*(c.m.f.R w-c.m.f.R z) := by
  have q := c.quotient hz hw tz tw pair ang lt big
  have u := le_of_abs_le ((Complex.abs_re_le_norm _).trans q)
  have v := abs_le.mp ((Complex.abs_im_le_norm _).trans q)
  have g := abs_le.mp ((Complex.abs_im_le_norm _).trans c.m.r.magnitude.le)
  have p₀ := sub_pos.mpr lt
  simp only [Complex.sub_re,Complex.sub_im] at u v
  simp only [Model.L,Complex.add_re,Complex.re_mul_ofReal,Complex.add_im,Complex.im_mul_ofReal]
  exact ⟨by linarith only [u,mul_lt_mul_of_pos_right c.m.r.damping p₀],
    abs_le.mpr ⟨by linarith only [v.1,mul_le_mul_of_nonneg_right g.1 p₀.le],
      by linarith only [v.2,mul_le_mul_of_nonneg_right g.2 p₀.le]⟩⟩

private theorem angular_arith {a b u v d : ℝ} (ha : |a| < 0.002)
    (hu : 1 < u) (hv : 1 < v) (v₁ : v < 1.2) (hd : 0 < d)
    (hb : b-a ≤ -0.08*d) (h : |v-u| ≤ 0.44*d) :
    b/v-a/u ≤ -0.06*d := by
  have pu : 0 < u := zero_lt_one.trans hu
  have pv : 0 < v := zero_lt_one.trans hv
  have k : |a*(v-u)| ≤ 0.002*(0.44*d) := by
    rw [abs_mul]
    exact mul_le_mul ha.le h (abs_nonneg _) (by norm_num)
  rw [div_sub_div _ _ pv.ne' pu.ne',div_le_iff₀ (mul_pos pv pu)]
  linarith only [(abs_le.mp k).1,mul_le_mul_of_nonneg_right hb pu.le,
    mul_lt_mul_of_pos_left v₁ (mul_pos hd pu),mul_lt_mul_of_pos_left hu hd,hd]

theorem slowdown (hz : z ∈ c.inner) (hw : w ∈ c.inner) (tz : c.m.f.tight z p)
    (tw : c.m.f.tight w p) (pair : c.m.f.tight z w) (ang : c.m.f.same z w)
    (lt : c.m.f.R z < c.m.f.R w) (big : c.m.r.α ≤ c.m.f.R w) :
    (c.m.L w).re/(c.m.L w).im - (c.m.L z).re/(c.m.L z).im ≤ -0.06*(c.m.f.R w-c.m.f.R z) := by
  obtain ⟨a,u,_⟩ := c.rates hz tz
  obtain ⟨_,v,high⟩ := c.rates hw tw
  obtain ⟨b,h⟩ := c.rate_change hz hw tz tw pair ang lt big
  exact angular_arith a u v high (sub_pos.mpr lt) b h

theorem slower (hz : z ∈ c.inner) (hw : w ∈ c.inner) (tz : c.m.f.tight z p)
    (tw : c.m.f.tight w p) (pair : c.m.f.tight z w) (ang : c.m.f.same z w)
    (lt : c.m.f.R z < c.m.f.R w)
    (stationary : ∃ v ∈ c.inner, c.m.f.tight v p ∧ c.m.f.R v ≤ c.m.f.R w ∧ c.m.dr v = 0) :
    (c.m.dr w/c.m.f.R w)/(c.m.L w).im < (c.m.dr z/c.m.f.R z)/(c.m.L z).im := by
  obtain ⟨v,hv,tv,le,zero⟩ := stationary
  have big : c.m.r.α ≤ c.m.f.R w := by
    by_contra! no
    exact (c.expands hv (c.tight_pos tv) (le.trans no.le) (fun j => (tv j).le)).ne' zero
  rw [c.m.log_ratio (c.tight_pos tw),c.m.log_ratio (c.tight_pos tz),mul_div_assoc,mul_div_assoc]
  linarith only [c.slowdown hz hw tz tw pair ang lt big,lt]

end Panel

end
end AGlob.Basin.Spin


/-!
Inward pointing faces and an absorbing inner region. Application of the angular comparison theorem.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

namespace Panel
variable {N : ℝ} {p : State} (c : Panel N p) {z : State} {x : Path} {t : ℝ}
def face : Option (Fin 2) → State → ℝ
  | none => c.m.f.R
  | some i => fun v => c.m.f.s i v ^ 2

def level (z : State) := c.m.f.size z ^ 2

theorem face_le (i : Option (Fin 2)) (z : State) : c.face i z ≤ c.level z := by
  cases i with
  | none =>
    rw [face,level,c.m.f.radius]
    exact pow_le_pow_left₀ (norm_nonneg _) (c.m.f.szZ z) 2
  | some i =>
    simp only [face,level]
    rw [←sq_abs (c.m.f.s i z)]
    exact pow_le_pow_left₀ (abs_nonneg _) (c.m.f.szS i z) 2

theorem active (z : State) : ∃ i, c.face i z = c.level z := by
  unfold level Frame.size
  rcases le_total ‖c.m.f.Z z‖ (max |c.m.f.s 0 z| |c.m.f.s 1 z|) with h|h
  · rw [max_eq_right h]
    rcases le_total |c.m.f.s 0 z| |c.m.f.s 1 z| with e|e
    · exact ⟨some 1,by rw [max_eq_right e,sq_abs,face]⟩
    · exact ⟨some 0,by rw [max_eq_left e,sq_abs,face]⟩
  · exact ⟨none,by rw [max_eq_left h,face,c.m.f.radius]⟩

theorem stable_deriv (j : Fin 2) (hx : IsSolution N x) (ht : 0 ≤ t) (hz : x t ∈ c.outer) :
    HasDerivWithinAt (fun v => c.face (some j) (x v))
      (2*c.m.f.s j (x t)*c.m.velS j (x t)) (Ici 0) t := by
  apply (((c.deriv hx ht hz).2.2 j).fun_pow 2).congr_deriv
  norm_num

theorem face_cont (i : Option (Fin 2)) (hx : IsSolution N x) (ht : 0 ≤ t) (hz : x t ∈ c.outer) :
    ContinuousWithinAt (fun v => c.face i (x v)) (Ici 0) t := by
  cases i with
  | none => exact (c.radial hx ht hz).continuousWithinAt
  | some j => exact (c.stable_deriv j hx ht hz).continuousWithinAt

theorem face_deriv (i : Option (Fin 2)) (hx : IsSolution N x) (ht : 0 ≤ t) (hz : x t ∈ c.outer)
    (lo : 0.05 ≤ c.m.f.size (x t)) (e : c.face i (x t) = c.level (x t)) :
    ∃ d < 0, HasDerivWithinAt (fun v => c.face i (x v)) d (Ici 0) t := by
  cases i with
  | none =>
    rw [face,level,c.m.f.radius] at e
    have r := (sq_eq_sq₀ (c.size_nn _) (norm_nonneg _)).mp e.symm
    exact ⟨_,c.central_shell hz lo r,c.radial hx ht hz⟩
  | some j =>
    simp only [face,level] at e
    rw [←sq_abs (c.m.f.s j (x t))] at e
    have r := (sq_eq_sq₀ (c.size_nn _) (abs_nonneg _)).mp e.symm
    exact ⟨_,c.stable_shell j hz lo r,c.stable_deriv j hx ht hz⟩

theorem shell (hx : IsSolution N x) (ht : 0 < t) (hz : x t ∈ c.outer)
    (lo : 0.05^2 ≤ c.level (x t)) :
    ∃ g : State → ℝ, (∀ z ∈ c.outer, g z ≤ c.level z) ∧ g (x t) = c.level (x t) ∧
        ∃ d < 0, HasDerivAt (fun s => g (x s)) d t := by
  obtain ⟨i,e⟩ := c.active (x t)
  have l := (sq_le_sq₀ (by norm_num : (0:ℝ) ≤ 0.05) (c.size_nn _)).mp lo
  obtain ⟨d,h,q⟩ := c.face_deriv i hx ht.le hz l e
  exact ⟨_,fun z _ => c.face_le i z,e,d,h,q.hasDerivAt (Ici_mem_nhds ht)⟩

private theorem right_neg {g : ℝ → ℝ} {d : ℝ} (h : HasDerivWithinAt g d (Ici 0) 0)
    (hd : d < 0) : ∀ᶠ t in 𝓝[>] (0:ℝ), g t < g 0 := by
  have sub : Ioi (0:ℝ) ⊆ Ici 0 \ {(0:ℝ)} := fun t ht =>
    ⟨(show 0 < t from ht).le,(show 0 < t from ht).ne'⟩
  have l := (hasDerivWithinAt_iff_tendsto_slope.mp h).mono_left (nhdsWithin_mono _ sub)
  filter_upwards [l.eventually (eventually_lt_nhds hd),self_mem_nhdsWithin] with t ht he
  change _root_.slope g 0 t < 0 at ht
  rw [slope_def_field,sub_zero,div_lt_iff₀ (show 0 < t from he),zero_mul] at ht
  exact sub_neg.mp ht

theorem pushes (hx : IsSolution N x) (hz : x 0 ∈ c.outer)
    {r : ℝ} (lo : 0.05 ≤ r) (le : c.m.f.size (x 0) ≤ r) :
    ∀ᶠ t in 𝓝[>] (0:ℝ), c.m.f.size (x t) < r := by
  have rp : 0 ≤ r := (c.size_nn _).trans le
  have ub : c.level (x 0) ≤ r^2 := pow_le_pow_left₀ (c.size_nn _) le 2
  have each : ∀ᶠ t in 𝓝[>] (0:ℝ), ∀ i, c.face i (x t) < r^2 := by
    apply eventually_all.mpr
    intro i
    rcases ((c.face_le i (x 0)).trans ub).eq_or_lt with e|lt
    · have eq := le_antisymm (c.face_le i (x 0)) (ub.trans e.ge)
      have e₀ : c.m.f.size (x 0) = r :=
        (sq_eq_sq₀ (c.size_nn _) rp).mp (eq.symm.trans e)
      obtain ⟨d,h,q⟩ := c.face_deriv i hx le_rfl hz (lo.trans_eq e₀.symm) eq
      exact (right_neg q h).mono (fun _ hv => hv.trans_eq e)
    · exact ((c.face_cont i hx le_rfl hz).mono Ioi_subset_Ici_self).tendsto.eventually
        (eventually_lt_nhds lt)
  filter_upwards [each] with t ht
  obtain ⟨i,e⟩ := c.active (x t)
  exact (sq_lt_sq₀ (c.size_nn _) rp).mp (e.symm.trans_lt (ht i))

theorem outer_inward : Inward N c.outer := by
  intro x hx hz
  have cont := ((sol_cont hx) 0 (mem_Ici.mpr (le_refl (0:ℝ)))).mono Ioi_subset_Ici_self
  filter_upwards [cont.tendsto.eventually (c.local_ball _ hz),
    c.pushes hx hz (by norm_num [cap]) (c.bound _ hz)] with t h₁ h₂
  exact h₁ h₂.le

theorem inner_inward : Inward N c.inner := by
  intro x hx hz
  filter_upwards [c.outer_inward x hx hz.1,c.pushes hx hz.1 le_rfl hz.2] with t h₁ h₂
  exact ⟨h₁,h₂.le⟩

theorem csizes : ContinuousOn c.m.f.size c.outer :=
  fun _ hz => (c.regular _ hz).continuousWithinAt

theorem compact_inner : IsCompact c.inner :=
  c.compact.of_isClosed_subset (c.csizes.preimage_isClosed_of_isClosed c.compact.isClosed
    (isClosed_Iic (a:=(0.05:ℝ)))) (fun _ h => h.1)

theorem center_inner : p ∈ c.inner := by
  refine ⟨c.center,?_⟩
  simp only [Frame.size,c.m.f.centerZ c.zero,c.zero.2.2,norm_zero,abs_zero,max_self]
  norm_num

theorem interior_inner (hz : z ∈ c.outer) (lo : c.level z < 0.05^2) :
    z ∈ interior c.inner := by
  have r := (sq_lt_sq₀ (c.size_nn z) (by norm_num : (0:ℝ) ≤ 0.05)).mp lo
  apply mem_interior_iff_mem_nhds.mpr
  filter_upwards [c.local_ball z hz,(c.regular _ hz).eventually (eventually_lt_nhds r)]
    with w hw sm
  exact ⟨hw (sm.le.trans (by norm_num [cap])),sm.le⟩

theorem contained {K : Set State} (h : Sweep N K) (sub : K ⊆ c.outer) :
    K ⊆ interior c.inner := by
  have cont : ContinuousOn c.level K := (c.csizes.pow 2).mono sub
  obtain ⟨z,hz,mx⟩ := h.compact.exists_isMaxOn h.ne cont
  obtain ⟨y,hy,rfl,m⟩ := h.pass _ hz
  have sm : c.level (y 1) < 0.05^2 := by
    by_contra! big
    obtain ⟨g,lb,e,d,neg,der⟩ := c.shell hy zero_lt_one (sub hz) big
    have mg : IsLocalMax (fun t => g (y t)) 1 := by
      filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
      rw [e]
      exact (lb _ (sub (m _ ht.le))).trans (mx (m _ ht.le))
    exact neg.ne (mg.hasDerivAt_eq_zero der)
  exact fun _ hw => c.interior_inner (sub hw) ((mx hw).trans_lt sm)

def polar (hn : N ∈ Ioo (0:ℝ) δ_V) (hp : IsPosEquilibrium N p) : Polar N p where
  param := hn
  eq := hp
  D := c.inner
  compact := c.compact_inner
  center := c.center_inner
  inward := c.inner_inward
  f := c.m.f
  zero := ⟨c.zero.1,c.zero.2.1⟩
  ca := c.ca.mono (fun _ hz => hz.1)
  cb := c.cb.mono (fun _ hz => hz.1)
  cs j := (c.cs j).mono (fun _ hz => hz.1)
  cone hx hy ht hz hw ne j := c.cone hx hy ht hz hw ne j
  seed := c.seed
  dr := c.m.dr
  cr := c.cdr.mono (fun _ hz => hz.1)
  radial hx ht hz := (c.radial hx ht.le hz.1).hasDerivAt (Ici_mem_nhds ht)
  expand := ⟨c.m.r.α,c.m.r.growth.1,fun _ hz => c.expands hz⟩
  speed z := (c.m.L z).im
  spin _ hz h := zero_lt_one.trans (c.rates hz h).2.1
  direction hx ht hz h := c.directions hx ht hz h
  slower _ hz _ hw tz tw pair ang lt := c.slower hz hw tz tw pair ang lt


theorem regime (hn : N ∈ Ioo (0:ℝ) δ_V) (hp : IsPosEquilibrium N p)
    (ent : ∀ x : Path, IsSolution N x → 0 < U (x 0) →
      ∃ z ∈ omega4 x, z ∈ interior c.outer) : UniqueRegime N := by
  let a := c.polar hn hp
  apply PeriodicRegime.unique _ hn
  apply a.conclude
  · intro x hx h0
    obtain ⟨z,hz,mid⟩ := ent x hx h0
    have near : ∀ᶠ y in 𝓝 z, y ∈ c.outer := mem_interior_iff_mem_nhds.mp mid
    obtain ⟨s,m,hs⟩ := ((MapClusterPt.frequently hz near).and_eventually
      (eventually_ge_atTop (0:ℝ))).exists
    have ev : ∀ᶠ t in atTop, x t ∈ c.outer :=
      (eventually_ge_atTop s).mono (fun _ ht => c.outer_inward.stay c.compact.isClosed hx hs m ht)
    have sub : omega4 x ⊆ c.outer := fun _ h => c.compact.isClosed.mem_of_mapClusterPt h ev
    have k := c.contained (sweep_omega hn hx) sub
    exact (late_open c.compact ev isOpen_interior k).mono (fun _ h => interior_subset h)
  · intro K k
    exact c.contained k.toSweep (fun _ h => (show _ ∈ c.inner from k.sub h).1)

end Panel

end
end AGlob.Basin.Spin


/-!
Lipschitz estimates in the inner domain, including the parameter-dependent terms.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {z w : State}
namespace Plane
variable (p : Plane)

theorem res_diff (q : Band A b) (hz : z ∈ p.small A b) (hw : w ∈ p.small A b)
    {r : ℝ} (az : (p.frame A b).size z ≤ r) (aw : (p.frame A b).size w ≤ r) (ub : r ≤ 0.05) :
    ‖p.resid A b z-p.resid A b w‖ ≤ 0.006*((rates q).α+r^2)*(p.frame A b).sep z w := by
  have n := (p.size_nn A b z).trans az
  have x := (p.tight q hz).1.trans (mul_le_mul_of_nonneg_left az (by norm_num))
  have y := (p.tight q hw).1.trans (mul_le_mul_of_nonneg_left aw (by norm_num))
  have u := testB.der (p.base_cov q.h) x y
  have v := testE.der (p.extra_cov q) x y
  unfold resid E
  rw [add_sub_add_comm,←mul_sub]
  refine (norm_add_le ..).trans ?_
  rw [norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (sub_pos.mpr q.side)]
  refine (add_le_add u (mul_le_mul_of_nonneg_left v (sub_nonneg.mpr q.side.le))).trans ?_
  rw [←mul_assoc,←add_mul]
  have l := lip_E q n ub
  have hp := (rates q).growth.1
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < 1.14 by norm_num)
  linarith only [mul_le_mul_of_nonneg_right l (norm_nonneg (X A b z-X A b w)),
    mul_le_mul_of_nonneg_left (p.lip q hz hw).1 (show 0 ≤ 0.006*((rates q).α+r^2) by positivity)]

theorem stable_diff (q : Band A b) (j : Fin 2) (hz : z ∈ p.small A b) (hw : w ∈ p.small A b) :
    |(p.model q).nonlinearS j z-(p.model q).nonlinearS j w| ≤ 1.65*(p.frame A b).sep z w := by
  simp only [Model.nonlinearS,model,rates,zero_mul,zero_add]
  rw [←Complex.sub_re]
  refine (Complex.abs_re_le_norm _).trans (((testS j).der (Jmp_cov q (High.idx j))
    (p.inner_max q hz) (p.inner_max q hw)).trans ?_)
  have n : 0 ≤ stable.der 0.0531 := by norm_num [stable,line,Grade.der,Grade.total,unit]
  refine (mul_le_mul_of_nonneg_left (p.lip q hz hw).1 n).trans ?_
  rw [←mul_assoc]
  exact mul_le_mul_of_nonneg_right lip_stable (p.sep_nn A b z w)

theorem sq_diff (q : Band A b) (hz : z ∈ p.small A b) (hw : w ∈ p.small A b) :
    |‖X A b z 0‖^2-‖X A b w 0‖^2| ≤ 0.122 * (p.frame A b).sep z w := by
  have x := (norm_le_pi_norm _ 0).trans (p.inner_max q hz)
  have y := (norm_le_pi_norm _ 0).trans (p.inner_max q hw)
  have d : ‖X A b z 0-X A b w 0‖ ≤ 1.14*(p.frame A b).sep z w :=
    (norm_le_pi_norm _ 0).trans (p.lip q hz hw).1
  rw [sq_sub_sq,abs_mul,abs_of_nonneg (add_nonneg (norm_nonneg _) (norm_nonneg _))]
  exact (mul_le_mul (show ‖X A b z 0‖+‖X A b w 0‖ ≤ 0.1062 by linarith only [x,y])
    ((abs_norm_sub_norm_le _ _).trans d) (abs_nonneg _) (by norm_num)).trans
    (by linarith only [p.sep_nn A b z w])

theorem central_diff (q : Band A b) (hz : z ∈ p.small A b) (hw : w ∈ p.small A b) :
    ‖(p.model q).nonlinear z-(p.model q).nonlinear w‖ ≤ 0.007*(p.frame A b).sep z w := by
  rw [p.nl q,p.nl q]
  have e := p.res_diff q hz hw hz.2 hw.2 le_rfl
  have x := (norm_le_pi_norm _ 0).trans (p.inner_max q hz)
  have f := (p.frame A b).sepZ z w
  have h := (p.frame A b).szZ w |>.trans hw.2
  have g : ‖((‖X A b z 0‖^2:ℝ):ℂ)‖ ≤ 0.0531^2 := by
    rw [Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg (sq_nonneg _)]
    exact pow_le_pow_left₀ (norm_nonneg _) x 2
  have d : ‖((‖X A b z 0‖^2:ℝ):ℂ)-((‖X A b w 0‖^2:ℝ):ℂ)‖ ≤ 0.122*(p.frame A b).sep z w := by
    rw [←Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs]
    exact p.sq_diff q hz hw
  have aux (a b r s u v k : ℂ) : k*r*a+u-(k*s*b+v) =
      k*(r*(a-b)+(r-s)*b)+(u-v) := by ring
  rw [aux]
  refine (norm_add_le ..).trans (add_le_add_right e _ |>.trans ?_)
  rw [norm_mul]
  have i := p.sep_nn A b z w
  refine (add_le_add_left (mul_le_mul (rates q).magnitude.le
    ((norm_add_le ..).trans (show _ ≤ 0.0531^2*(p.frame A b).sep z w+
      0.122*(p.frame A b).sep z w*0.05 from ?_)) (norm_nonneg _) (by norm_num)) _).trans ?_
  · rw [norm_mul,norm_mul]
    exact add_le_add (mul_le_mul g f (norm_nonneg _) (by norm_num))
      (mul_le_mul d h (norm_nonneg _) (by positivity))
  · linarith only [i,mul_le_mul_of_nonneg_right (alpha q).2 i]

theorem res_val (q : Band A b) (z : State) :
    ‖p.resid A b z‖ ≤ main.val ‖X A b z‖+0.00035*slopeC.val ‖X A b z‖ := by
  unfold resid E
  refine (norm_add_le ..).trans (add_le_add (testB.val (p.base_cov q.h) le_rfl) ?_)
  rw [norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (sub_pos.mpr q.side)]
  exact mul_le_mul q.bound (testE.val (p.extra_cov q) le_rfl) (norm_nonneg _) (by norm_num)

theorem res_zero (q : Band A b) : p.resid A b (eq4 b) = 0 := by
  have d := p.res_val q (eq4 b)
  rw [X_zero q,norm_zero] at d
  norm_num [main,slopeC,Grade.val,Grade.total,unit] at d
  exact d
end Plane

end
end AGlob.Basin.Spin


/-!
Distortion of squared radii along rays. The difference is estimated before division by the central coordinate.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

open scoped ComplexConjugate
theorem delta_sq (x y a b : ℂ) :
    |(‖x‖^2-‖x+a‖^2)-(‖y‖^2-‖y+b‖^2)| ≤
      ‖a-b‖*‖x+y‖ + ‖x+a-(y+b)‖*‖a+b‖ := by
  have e : (‖x‖^2-‖x+a‖^2)-(‖y‖^2-‖y+b‖^2) =
      (-((a-b)*conj (x+y)+(x+a-(y+b))*conj (a+b))).re := by
    simp only [Complex.sq_norm,Complex.normSq_apply,Complex.neg_re,Complex.add_re,Complex.add_im,
      Complex.sub_re,Complex.sub_im,Complex.mul_re,Complex.conj_re,Complex.conj_im]
    ring
  rw [e]
  refine (Complex.abs_re_le_norm _).trans ?_
  rw [norm_neg]
  refine (norm_add_le ..).trans ?_
  rw [norm_mul,norm_mul,Complex.norm_conj,Complex.norm_conj]

variable {A : Basis4} {b : ℝ} {z w : State}
namespace Plane
variable (p : Plane)

theorem chi_diff (q : Band A b) (hz : z ∈ p.small A b) (hw : w ∈ p.small A b) :
    |p.chi A b z-p.chi A b w| ≤
      0.22*((p.frame A b).size z+(p.frame A b).size w)*(p.frame A b).sep z w := by
  have sz := p.tight q hz
  have sw := p.tight q hw
  have f : ‖X A b z 0+X A b w 0‖ ≤ 1.062*((p.frame A b).size z+(p.frame A b).size w) := by
    rw [mul_add]
    exact (norm_add_le ..).trans
      (add_le_add ((norm_le_pi_norm _ _).trans sz.1) ((norm_le_pi_norm _ _).trans sw.1))
  have g : ‖p.offset A b z+p.offset A b w‖ ≤ 0.07*((p.frame A b).size z+(p.frame A b).size w) := by
    rw [mul_add]
    exact (norm_add_le ..).trans (add_le_add sz.2 sw.2)
  have dn := p.sep_nn A b z w
  have sn := add_nonneg (p.size_nn A b z) (p.size_nn A b w)
  unfold chi
  rw [Frame.radius,Frame.radius]
  have e : ∀ z, (p.frame A b).Z z = X A b z 0+p.offset A b z := fun _ => rfl
  have ds := (p.frame A b).sepZ z w
  rw [e,e] at ds ⊢
  refine (delta_sq ..).trans ((add_le_add
    (mul_le_mul (p.lip q hz hw).2 f (norm_nonneg _) (by positivity))
    (mul_le_mul ds g (norm_nonneg _) dn)).trans ?_)
  linarith only [mul_nonneg sn dn]

theorem center (q : Band A b) : eq4 b ∈ p.small A b := by
  have u := p.obs_zero q
  have e : (p.frame A b).size (eq4 b) = 0 := by
    simp only [Frame.size,(p.frame A b).centerZ u,u.2.2,norm_zero,abs_zero,max_self]
  exact ⟨⟨by rw [X_zero q,norm_zero]; norm_num,by rw [e]; norm_num [cap]⟩,by rw [e]; norm_num⟩

theorem chi_val (q : Band A b) (hz : z ∈ p.small A b)
    (e : (p.frame A b).size z = ‖(p.frame A b).Z z‖) :
    |p.chi A b z| ≤ 0.145*(p.frame A b).R z := by
  have u := (p.tight q hz).2
  have d : |‖X A b z 0‖-‖(p.frame A b).Z z‖| ≤ 0.07*(p.frame A b).size z := by
    refine (abs_norm_sub_norm_le ..).trans ?_
    rw [show (p.frame A b).Z z = X A b z 0+p.offset A b z by rfl,sub_add_cancel_left,norm_neg]
    exact u
  have w := (norm_le_pi_norm _ 0).trans (p.tight q hz).1
  rw [chi,Frame.radius,sq_sub_sq,abs_mul,abs_of_nonneg (add_nonneg (norm_nonneg _) (norm_nonneg _))]
  have t := p.size_nn A b z
  refine (mul_le_mul (add_le_add w ((p.frame A b).szZ z)) d (abs_nonneg _) (by positivity)).trans ?_
  rw [e]
  linarith only [sq_nonneg ‖(p.frame A b).Z z‖]

def remQ (A : Basis4) (b : ℝ) (z : State) := p.resid A b z/(p.frame A b).Z z

theorem Q_eq (q : Band A b) (h : 0 < (p.frame A b).R z) :
    (p.model q).Q z = (rates q).g*(p.chi A b z:ℂ)+p.remQ A b z := by
  change (_ * (p.frame A b).Z z + p.resid A b z)/(p.frame A b).Z z = _
  rw [add_div,mul_div_cancel_right₀ _ (norm_pos_iff.mp ((p.frame A b).positiveZ h))]
  rfl

theorem rem_bound (q : Band A b) (hz : z ∈ p.small A b) (h : 0 < (p.frame A b).R z)
    (e : (p.frame A b).size z = ‖(p.frame A b).Z z‖) :
    ‖p.remQ A b z‖ ≤ 0.006*((rates q).α+(p.frame A b).R z) := by
  have u := p.obs_zero q
  have le : (p.frame A b).size (eq4 b) ≤ (p.frame A b).size z := by
    simp only [Frame.size,(p.frame A b).centerZ u,u.2.2,norm_zero,abs_zero,max_self]
    exact p.size_nn A b z
  have d := p.res_diff q hz (p.center q) le_rfl le hz.2
  rw [p.res_zero q,sub_zero,(p.frame A b).base u,e] at d
  rwa [remQ,norm_div,div_le_iff₀ ((p.frame A b).positiveZ h),Frame.radius]

theorem Q_bound (q : Band A b) (hz : z ∈ p.small A b) (h : 0 < (p.frame A b).R z)
    (e : (p.frame A b).size z = ‖(p.frame A b).Z z‖) :
    ‖(p.model q).Q z‖ ≤ 0.06*((rates q).α+(p.frame A b).R z) := by
  rw [p.Q_eq q h]
  refine (norm_add_le ..).trans ?_
  rw [norm_mul,Complex.norm_real,Real.norm_eq_abs]
  exact (add_le_add (mul_le_mul (rates q).magnitude.le (p.chi_val q hz e)
    (abs_nonneg _) (by norm_num)) (p.rem_bound q hz h e)).trans
    (by linarith only [h,(rates q).growth.1])
end Plane

end
end AGlob.Basin.Spin


/-!
The error quotient on a common ray. The change in the raw radius is kept separate from the polynomial residual.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {z w : State}
namespace Plane
variable (p : Plane)
theorem centered_size (q : Band A b) (h : (p.frame A b).tight z (eq4 b)) :
    (p.frame A b).size z = ‖(p.frame A b).Z z‖ :=
  (p.frame A b).center_size (p.obs_zero q) (fun j => (h j).le)
theorem tight_pos (q : Band A b) (h : (p.frame A b).tight z (eq4 b)) : 0 < (p.frame A b).R z :=
  (p.frame A b).positive h ⟨(p.obs_zero q).1,(p.obs_zero q).2.1⟩

private theorem quotient_arith {u v : ℝ} (a : 0 ≤ u) (b : u < v) :
    0.012*v^2*(v-u)+0.012*v^2*(v-u) ≤ 0.025*(v^2-u^2)*v := by
  have p := a.trans b.le
  linarith only [mul_nonneg (mul_nonneg a p) (sub_nonneg.mpr b.le),
    mul_nonneg (sq_nonneg v) (sub_nonneg.mpr b.le)]

theorem q_diff (q : Band A b) (hz : z ∈ p.small A b) (hw : w ∈ p.small A b) (tz : (p.frame A b).tight z (eq4 b))
    (tw : (p.frame A b).tight w (eq4 b)) (pair : (p.frame A b).tight z w) (ang : (p.frame A b).same z w)
    (lt : (p.frame A b).R z < (p.frame A b).R w) (big : (rates q).α ≤ (p.frame A b).R w) :
    ‖p.remQ A b w-p.remQ A b z‖ ≤ 0.025*((p.frame A b).R w-(p.frame A b).R z) := by
  have a := p.tight_pos q tz
  have b₂ := p.tight_pos q tw
  have nz := norm_pos_iff.mp ((p.frame A b).positiveZ a)
  have nw := (p.frame A b).positiveZ b₂
  have k := (p.frame A b).along a b₂ pair ang lt
  have ll : ‖(p.frame A b).Z z‖ < ‖(p.frame A b).Z w‖ :=
    (sq_lt_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (by rwa [←(p.frame A b).radius,←(p.frame A b).radius])

  have qs : ‖p.remQ A b z‖ ≤ 0.012*‖(p.frame A b).Z w‖^2 := by
    rw [←(p.frame A b).radius]
    exact (p.rem_bound q hz a (p.centered_size q tz)).trans (by linarith only [lt,big])
  have d := p.res_diff q hz hw ((p.centered_size q tz).trans_le ll.le) (p.centered_size q tw).le
    ((p.centered_size q tw).symm.trans_le hw.2)
  rw [k,norm_sub_rev] at d
  have dd : ‖p.resid A b w-p.resid A b z‖ ≤
      0.012*‖(p.frame A b).Z w‖^2*(‖(p.frame A b).Z w‖-‖(p.frame A b).Z z‖) := by
    refine d.trans (mul_le_mul_of_nonneg_right ?_ (sub_nonneg.mpr ll.le))
    rw [←(p.frame A b).radius]
    linarith only [big]
  have ds : ‖(p.frame A b).Z w-(p.frame A b).Z z‖ ≤ ‖(p.frame A b).Z w‖-‖(p.frame A b).Z z‖ := by
    rw [norm_sub_rev,←k]
    exact (p.frame A b).sepZ z w
  apply le_of_mul_le_mul_right _ nw
  have e : (p.remQ A b w-p.remQ A b z)*(p.frame A b).Z w =
      (p.resid A b w-p.resid A b z) - p.remQ A b z*((p.frame A b).Z w-(p.frame A b).Z z) := by
    have e₁ : p.remQ A b z*(p.frame A b).Z z = p.resid A b z := div_mul_cancel₀ _ nz
    have e₂ : p.remQ A b w*(p.frame A b).Z w = p.resid A b w := div_mul_cancel₀ _ (norm_pos_iff.mp nw)
    rw [sub_mul,mul_sub,e₁,e₂]
    ring
  rw [←norm_mul,e,(p.frame A b).radius,(p.frame A b).radius]
  refine (norm_sub_le _ _).trans ?_
  rw [norm_mul]
  exact (add_le_add dd (mul_le_mul qs ds (norm_nonneg _) (by positivity))).trans
    (quotient_arith (norm_nonneg _) ll)

theorem quotient (q : Band A b) (hz : z ∈ p.small A b) (hw : w ∈ p.small A b) (tz : (p.frame A b).tight z (eq4 b))
    (tw : (p.frame A b).tight w (eq4 b)) (pair : (p.frame A b).tight z w) (ang : (p.frame A b).same z w)
    (lt : (p.frame A b).R z < (p.frame A b).R w) (big : (rates q).α ≤ (p.frame A b).R w) :
    ‖(p.model q).Q w-(p.model q).Q z‖ ≤ 0.1*((p.frame A b).R w-(p.frame A b).R z) := by
  have a := p.tight_pos q tz
  have b₁ := p.tight_pos q tw
  have c := p.chi_diff q hz hw
  rw [p.centered_size q tz,p.centered_size q tw,(p.frame A b).along a b₁ pair ang lt] at c
  have d : |p.chi A b w-p.chi A b z| ≤ 0.22*((p.frame A b).R w-(p.frame A b).R z) := by
    rw [abs_sub_comm,Frame.radius,Frame.radius]
    exact c.trans (le_of_eq (by ring))
  rw [p.Q_eq q b₁,p.Q_eq q a,add_sub_add_comm,←mul_sub,←Complex.ofReal_sub]
  refine (norm_add_le ..).trans ?_
  rw [norm_mul,Complex.norm_real,Real.norm_eq_abs]
  exact (add_le_add (mul_le_mul (rates q).magnitude.le d (abs_nonneg _) (by norm_num))
    (p.q_diff q hz hw tz tw pair ang lt big)).trans (by linarith only [lt])
end Plane

end
end AGlob.Basin.Spin


/-!
Inward pointing central face. We compare to the uncorrected radius and keep the two annuli separate.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

private theorem annulus {r t s a e : ℝ}
    (lo : 0.05 ≤ t) (u : a ≤ 0.000314)
    (big : 0.767*r ≤ t) (low : 0.04 ≤ r)
    (sep : t < r → s = r)
    (small : r ≤ 0.08 → t ≤ s+0.09*r ∧ 0.91*r ≤ t ∧ e ≤ 0.003*r^3)
    (large : 0.08 ≤ r → t ≤ s+0.233*r ∧ e ≤ 0.023*r^3) :
    a + e/t < 0.18*s^2 := by
  have tp : 0 < t := by linarith only [lo]
  have rp : 0 < r := by linarith only [low]
  rcases le_total r 0.08 with h|h
  · obtain ⟨toS,toT,bound⟩ := small h
    have st : 0.91*t ≤ s := by
      rcases le_or_gt r t with k|k
      · linarith only [toS,k]
      · linarith only [sep k,k,tp]
    have er : e/t ≤ 0.0034*r^2 := by
      rw [div_le_iff₀ tp]
      linarith only [bound,mul_le_mul_of_nonneg_right toT (sq_nonneg r),pow_nonneg rp.le 3]
    linarith only [u,er,pow_le_pow_left₀ (by norm_num) lo 2,
      pow_le_pow_left₀ (by positivity) st 2,pow_le_pow_left₀ (by positivity) toT 2,sq_nonneg t]
  · obtain ⟨toS,bound⟩ := large h
    have st : 0.767*r ≤ s := by
      rcases le_or_gt r t with k|k
      · linarith only [toS,k]
      · linarith only [sep k,rp]
    have er : e/t ≤ 0.031*r^2 := by
      rw [div_le_iff₀ tp]
      linarith only [bound,mul_le_mul_of_nonneg_right big (sq_nonneg r),pow_nonneg rp.le 3]
    linarith only [u,er,pow_le_pow_left₀ (by norm_num) h 2,pow_le_pow_left₀ (by positivity) st 2]

variable {A : Basis4} {b : ℝ} {z w : State}
namespace Plane
variable (p : Plane)

theorem closer (q : Band A b) (hz : z ∈ p.D A b) (lo : 0.05 ≤ (p.frame A b).size z)
    (e : (p.frame A b).size z = ‖(p.frame A b).Z z‖) :
    (rates q).α + ‖p.remQ A b z‖ < 0.18*‖X A b z 0‖^2 := by
  rw [remQ,norm_div,←e]
  have n := norm_nonneg (X A b z)
  have f := (p.offset_le q z).trans (off_outer n hz.1)
  have w : (p.frame A b).size z ≤ ‖X A b z 0‖+‖p.offset A b z‖ := by
    rw [e,p.ZZ,P]
    exact norm_add_le ..
  have r : 0.04 ≤ ‖X A b z‖ := by linarith only [lo,p.upper A b z,f]
  have g := p.res_val q z
  refine annulus lo (alpha q).2 (p.compare q hz.1) r ?_ ?_ ?_
  · intro l
    have h := p.sizes A b z
    have j := max_le ((p.frame A b).szS 0 z) ((p.frame A b).szS 1 z)
    exact le_antisymm (norm_le_pi_norm _ _) (by
      by_contra! no
      exact (max_lt no (j.trans_lt l)).ne h.symm)
  · intro t
    have d := (p.offset_le q z).trans (off_mid n t)
    exact ⟨by linarith only [d,w],by linarith only [p.low A b z,d],g.trans (error_middle r t)⟩
  · intro t
    exact ⟨by linarith only [f,w],g.trans (error_large t hz.1)⟩

theorem central_shell (q : Band A b) (hz : z ∈ p.D A b) (lo : 0.05 ≤ (p.frame A b).size z)
    (e : (p.frame A b).size z = ‖(p.frame A b).Z z‖) : (p.model q).dr z < 0 := by
  have h : 0 < (p.frame A b).R z := by
    rw [Frame.radius,←e]
    exact sq_pos_of_pos (lt_of_lt_of_le (by norm_num) lo)
  have l := p.closer q hz lo e
  have r := Complex.re_le_norm (p.remQ A b z)
  have d := mul_le_mul_of_nonneg_right (rates q).damping.le (sq_nonneg ‖X A b z 0‖)
  rw [(p.model q).log_dr h]
  apply mul_neg_of_pos_of_neg (mul_pos (by norm_num) h)
  rw [Model.L,p.Q_eq q h]
  change ((⟨(rates q).α,(rates q).ω⟩:ℂ) + (rates q).g*((p.frame A b).R z:ℂ) +
    ((rates q).g*(p.chi A b z:ℂ)+p.remQ A b z)).re < 0
  simp only [chi,Complex.add_re,Complex.re_mul_ofReal]
  linarith only [l,r,d]

end Plane

end
end AGlob.Basin.Spin


/-!
The two stable faces require different coefficient estimates.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {z w : State}
namespace Plane
variable (p : Plane)
theorem stable_cost (q : Band A b) (i : Fin 2) (hz : z ∈ p.D A b) :
    ∃ r : ℝ, (rates q).lam i < -r ∧ |(p.model q).remS i z| ≤ r*(p.frame A b).size z := by
  have n := norm_nonneg (X A b z)
  have h := p.compare q hz.1
  have u := mul_le_mul_of_nonneg_right hz.1 n
  fin_cases i
  · have s := q.h.hs
    norm_num [islow,IB.holds,baseS] at s
    refine ⟨1.73,show A.slow < _ by linarith only [s.2],?_⟩
    refine (Complex.abs_re_le_norm _).trans ((testSlow.val (Jmp_cov q (High.idx 0))
      (le_refl ‖X A b z‖)).trans ?_)
    norm_num [slow,line,Grade.val,Grade.total,unit]
    linarith only [n,h,u]
  · have s := q.h.hf
    norm_num [ifast,IB.holds,baseS] at s
    refine ⟨4,show A.fast < _ by linarith only [s.2],?_⟩
    refine (Complex.abs_re_le_norm _).trans (((testS 1).val (Jmp_cov q (High.idx 1))
      (le_refl ‖X A b z‖)).trans ?_)
    norm_num [stable,line,Grade.val,Grade.total,unit]
    linarith only [n,h,u]

theorem stable_shell (q : Band A b) (j : Fin 2) (hz : z ∈ p.D A b)
    (lo : 0.05 ≤ (p.frame A b).size z) (e : (p.frame A b).size z = |(p.frame A b).s j z|) :
    2*(p.frame A b).s j z*(p.model q).velS j z < 0 := by
  obtain ⟨r,k,u⟩ := p.stable_cost q j hz
  have sp := sq_pos_of_ne_zero (abs_pos.mp (((by norm_num : (0:ℝ) < 0.05).trans_le lo).trans_eq e))
  have g : (p.frame A b).s j z*(p.model q).remS j z ≤ r*((p.frame A b).s j z)^2 := by
    apply le_of_abs_le
    rw [abs_mul]
    refine (mul_le_mul_of_nonneg_left u (abs_nonneg _)).trans ?_
    rw [e,←mul_assoc,mul_comm |(p.frame A b).s j z|,mul_assoc,←pow_two,sq_abs]
  have v : (p.model q).velS j z = (rates q).lam j * (p.frame A b).s j z+(p.model q).remS j z := by
    simp only [Model.velS,Model.nonlinearS,model,rates,zero_mul,zero_add]
  rw [v]
  linarith only [g,mul_lt_mul_of_pos_right k sp]

end Plane

end
end AGlob.Basin.Spin


/-!
Continuity, compactness, and the explicit entry box for the spin coordinates.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

theorem Cov.cont {p : MP} {f : V → ℂ} (h : Cov p f) : Continuous f := by
  induction h with
  | nil => exact continuous_const
  | @cons t p a f ht _ ih =>
    unfold ev
    fun_prop

theorem raw_cont : Continuous raw := by
  apply continuous_pi
  intro i
  fin_cases i
  · have e : ∀ x, raw x 0 = (x 0:ℂ)-Complex.I*x 1 := fun x => by
      apply Complex.ext <;> simp [raw]
    change Continuous (fun x => raw x 0)
    simp_rw [e]
    fun_prop
  · have e : ∀ x, raw x 1 = (x 0:ℂ)+Complex.I*x 1 := fun x => by
      apply Complex.ext <;> simp [raw]
    change Continuous (fun x => raw x 1)
    simp_rw [e]
    fun_prop
  · change Continuous (fun x : Pt => ((2*x 2:ℝ):ℂ))
    fun_prop
  · change Continuous (fun x : Pt => ((2*x 3:ℝ):ℂ))
    fun_prop

theorem X_cont (A : Basis4) (b : ℝ) : Continuous (X A b) := raw_cont.comp (Edge.xi_cont A b)
theorem entry_norm {x : Pt} (h : Window.r2 x < 0.1273^2) (g : Window.s2 x < 0.01^2) :
    ‖raw x‖ ≤ 0.1273 := by
  rw [raw_size]
  refine max_le ?_ (max_le ?_ ?_)
  · apply (sq_le_sq₀ (norm_nonneg _) (by norm_num : (0:ℝ) ≤ 0.1273)).mp
    rw [Complex.sq_norm,Complex.normSq_apply]
    simp only [raw,Matrix.cons_val_zero,neg_mul_neg]
    unfold Window.r2 at h
    linarith only [h]
  · unfold Window.s2 at g
    exact abs_le_of_sq_le_sq (by linarith only [g,sq_nonneg (x 3)]) (by norm_num)
  · unfold Window.s2 at g
    exact abs_le_of_sq_le_sq (by linarith only [g,sq_nonneg (x 2)]) (by norm_num)
variable {A : Basis4} {b : ℝ} {z w : State}
namespace Plane
variable (p : Plane)

theorem Z_cont (q : Band A b) : Continuous (p.frame A b).Z := (p.P_cov q).cont.comp (X_cont A b)
theorem ca (q : Band A b) : Continuous (p.frame A b).a := Complex.continuous_re.comp (p.Z_cont q)
theorem cb (q : Band A b) : Continuous (p.frame A b).b := Complex.continuous_im.comp (p.Z_cont q)
theorem cs (A : Basis4) (b : ℝ) (j : Fin 2) : Continuous ((p.frame A b).s j) :=
  continuous_const.mul ((continuous_apply _).comp (Edge.xi_cont A b))
theorem sz_cont (q : Band A b) : Continuous (p.frame A b).size :=
  (p.Z_cont q).norm.max (((p.cs A b 0).abs).max (p.cs A b 1).abs)
theorem err_cont (q : Band A b) : Continuous (p.model q).err := by
  have v : Continuous (p.resid A b) :=
    ((p.base_cov q.h).cont.add (continuous_const.mul (p.extra_cov q).cont)).comp (X_cont A b)
  have f : Continuous (p.frame A b).R := ((p.ca q).pow 2).add ((p.cb q).pow 2)
  have g : Continuous (p.chi A b) :=
    ((((continuous_apply 0).comp (X_cont A b)).norm).pow 2).sub f
  exact ((continuous_const.mul (Complex.continuous_ofReal.comp g)).mul (p.Z_cont q)).add v

theorem compact (q : Band A b) : IsCompact (p.D A b) := by
  have closed : IsClosed (p.D A b) :=
    (isClosed_le (X_cont A b).norm continuous_const).inter
      (isClosed_le (p.sz_cont q) continuous_const)
  apply ((isCompact_closedBall (0:Pt) 0.19).image (Edge.back_cont A b)).of_isClosed_subset closed
  intro z hz
  exact ⟨_,by rw [Metric.mem_closedBall,dist_zero_right]; exact (raw_bound _).trans hz.1,q.restore z⟩

theorem local_ball (q : Band A b) (hz : z ∈ p.D A b) :
    ∀ᶠ w in 𝓝 z, (p.frame A b).size w ≤ cap → w ∈ p.D A b := by
  have e := hz.2
  unfold cap at e
  have h : ‖X A b z‖ < 0.19 := by linarith only [p.compare q hz.1,e]
  filter_upwards [((X_cont A b).norm.continuousAt.eventually (eventually_lt_nhds h))] with w hw
  exact fun hs => ⟨hw.le,hs⟩

theorem entered (q : Band A b) (h : ‖X A b z‖ ≤ 0.1273) : z ∈ interior (p.D A b) := by
  have u := h.trans_lt (by norm_num : (0.1273:ℝ) < 0.19)
  have v : (p.frame A b).size z < cap :=
    (p.upper A b z).trans_lt ((add_le_add h (testP.val (p.off_cov q) h)).trans_lt close_cost)
  apply mem_interior_iff_mem_nhds.mpr
  filter_upwards [(X_cont A b).norm.continuousAt.eventually (eventually_lt_nhds u),
    (p.sz_cont q).continuousAt.eventually (eventually_lt_nhds v)] with w hw hw'
  exact ⟨hw.le,hw'.le⟩
end Plane

end
end AGlob.Basin.Spin


/-!
An interior nonzero seed and application of the polynomial bounds to the abstract panel.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {z w : State}
namespace Plane
variable (p : Plane)
theorem positive_output (q : Band A b) {x : Pt} (hx : ‖x‖ ≤ 0.001) :
    ∀ i, 0 < High.output b x i := by
  intro i
  have b₀ : 0 ≤ offsetX b i := by
    have d := (div_pos q.param.1 ff_pos).le
    fin_cases i
    · exact le_rfl
    · exact le_rfl
    · exact le_rfl
    · exact d
  exact add_pos_of_pos_of_nonneg (mul_pos (scale_pos q.pos q.lt.le i)
    (show 0 < x i + 1 by linarith only [(abs_le.mp ((High.coord x i).trans hx)).1])) b₀

theorem seed (q : Band A b) : ∃ z ∈ p.small A b, InNonnegOrthant z ∧ 0 < U z ∧
    0 < (p.frame A b).R z ∧ (p.frame A b).tight z (eq4 b) := by
  let e : ℝ := 0.00001
  let y : Pt := ![e,0,0,0]
  have ep : 0 < e := by norm_num [e]
  have yn : ‖y‖ ≤ e := by
    apply (pi_norm_le_iff_of_nonneg ep.le).mpr
    intro i
    fin_cases i <;> norm_num [y,e]
  let z := Edge.back A b y
  have small : ‖mv A.T y‖ ≤ 0.001 := (Frozen.matrix_est q.h y).trans
    ((mul_le_mul_of_nonneg_left yn (by norm_num)).trans (by norm_num [e]))
  have pos := positive_output q small
  have d : ‖X A b z‖ ≤ e := by
    unfold X z
    rw [q.inverse,raw_size]
    refine max_le ?_ (by change max |(2:ℝ)*0| |(2:ℝ)*0| ≤ e; norm_num [e])
    apply (sq_le_sq₀ (norm_nonneg _) ep.le).mp
    norm_num [Complex.sq_norm,Complex.normSq_apply,raw,y,e]
  have low := d.trans (by norm_num [e] : e ≤ 0.19)
  have f := (p.offset_le q z).trans (off_outer (norm_nonneg _) low)
  have h : z ∈ p.small A b := by
    have sm : (p.frame A b).size z ≤ 0.05 := by
      unfold e at d
      linarith only [p.upper A b z,d,f]
    exact ⟨⟨low,sm.trans (by norm_num [cap])⟩,sm⟩
  have base : 0 < (p.frame A b).a z := by
    have b₁ : (p.frame A b).a z = e+(p.offset A b z).re := by
      change ((X A b z 0+p.offset A b z):ℂ).re = _
      rw [Complex.add_re,X]
      unfold z
      rw [q.inverse]
      rfl
    rw [b₁]
    linarith only [ep,d,f,(abs_le.mp (Complex.abs_re_le_norm (p.offset A b z))).1]
  have side (j : Fin 2) : (p.frame A b).s j z = 0 := by
    change 2*Edge.xi A b (Edge.back A b y) (High.idx j) = 0
    rw [q.inverse]
    fin_cases j <;> exact mul_zero _
  have gap : (p.frame A b).tight z (eq4 b) := by
    intro j
    have c := p.obs_zero q
    rw [Frame.gap,side,c.2.2,c.1,c.2.1,sub_zero,sub_zero,sub_zero]
    linarith only [sq_pos_of_pos base,sq_nonneg ((p.frame A b).b z)]
  exact ⟨z,h,fun i => (pos i).le,pos 0,
    (p.frame A b).positive gap ⟨(p.obs_zero q).1,(p.obs_zero q).2.1⟩,gap⟩


def certified (q : Band A b) : Panel (nw b) (eq4 b) where
  m := p.model q
  outer := p.D A b
  compact := p.compact q
  center := (p.center q).1
  zero := p.obs_zero q
  ca := (p.ca q).continuousOn
  cb := (p.cb q).continuousOn
  cs j := (p.cs A b j).continuousOn
  injective _ hz _ hw := p.injective q hz hw
  bound _ hz := hz.2
  local_ball _ hz := p.local_ball q hz
  regular _ _ := (p.sz_cont q).continuousAt
  seed := p.seed q
  cre := (Complex.continuous_re.comp (p.err_cont q)).continuousOn
  cim := (Complex.continuous_im.comp (p.err_cont q)).continuousOn
  deriv hx ht _ := p.deriv q hx ht
  central_diff hz hw := p.central_diff q hz hw
  stable_diff j := p.stable_diff q j
  Q_bound hz := p.Q_bound q hz
  quotient hz hw := p.quotient q hz hw
  central_shell hz := p.central_shell q hz
  stable_shell j := p.stable_shell q j
end Plane

end
end AGlob.Basin.Spin


/-!
The global one-sided interval. The two polynomial arguments overlap at the rational displacement 2/10^16.
-/
namespace AGlob.Basin.Spin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ}

theorem band_cycle (q : Band A b) : UniqueRegime (nw b) := by
  obtain ⟨p⟩ := plane
  refine (p.certified q).regime q.param (eq_pos q.pos q.lt) ?_
  intro x hx h0
  obtain ⟨z,hz,g,f⟩ := Window.close_point q.h q.side.le q.hi (norm_arc q.pos q.top hx h0)
  have phys := MapClusterPt.continuousAt_comp (physical_cont b).continuousAt hz
  have eq : physical b ∘ (fun t => normX b (x t)) = x := funext (fun t =>
    physical_norm q.pos q.lt.le _)
  rw [eq] at phys
  refine ⟨_,phys,p.entered q ?_⟩
  have v : High.input b (physical b z) = center z := by
    have d : physical b z = High.output b (center z) := by simp [High.output,center]
    rw [d,q.encode]
  rw [X,Edge.xi,v]
  exact entry_norm g (by norm_num at f ⊢; exact f)

theorem interval (h : Exact4 A) (lo : A.B < b) (hi : b ≤ Window.top A.B) :
    UniqueRegime (nw b) := by
  rcases le_total (b-A.B) (2/10^16) with a|a
  · exact Edge.near_cycle ⟨h,lo,a.trans (by norm_num)⟩ a
  · exact band_cycle ⟨h,a,hi⟩

/-- Part (b) with the explicit lower endpoint 0.0008164 and the exact
first threshold as upper endpoint. Includes orbital stability and uniqueness
up to time translation. No finite-section hypothesis is needed here. -/
theorem global_cycle {N₀ N : ℝ} (h₀ : IsHopfThreshold N₀) (l : 0.0008164 ≤ N)
    (u : N < N₀) : UniqueRegime N := by
  obtain ⟨A,h,e,_⟩ := threshold_exists
  rw [threshold_unique h₀ (boundary_hopf h e)] at u
  obtain ⟨t,_,g,f,rfl⟩ := Window.cover h l u
  exact interval h g f

theorem nonempty_interval :
    ∃ N₀, IsHopfThreshold N₀ ∧ 0.000819194611143281390411 < N₀ ∧
      N₀ < 0.000819194611143281390412 ∧
      ∀ N ∈ Ico (0.0008164:ℝ) N₀, UniqueRegime N := by
  obtain ⟨A,h,e,l,u⟩ := threshold_exists
  have hh := boundary_hopf h e
  exact ⟨_,hh,by linarith only [l],by linarith only [u],
    fun _ hN => global_cycle hh hN.1 hN.2⟩

end
end AGlob.Basin.Spin

#print axioms AGlob.Basin.Polar.separated
#print axioms AGlob.Basin.Revolving.ray_unique
#print axioms AGlob.Basin.Polar.conclude
#print axioms AGlob.Basin.Edge.Form.cancel
#print axioms AGlob.Basin.Edge.neutral
#print axioms AGlob.Basin.Edge.Good.delta
#print axioms AGlob.Basin.Edge.main_a
#print axioms AGlob.Basin.Edge.main_b
#print axioms AGlob.Basin.Edge.Plane.deriv
#print axioms AGlob.Basin.Edge.Plane.certified
#print axioms AGlob.Basin.Edge.Micro.slower
#print axioms AGlob.Basin.Edge.Micro.regime
#print axioms AGlob.Basin.Edge.strict_loss
#print axioms AGlob.Basin.Edge.close_point
#print axioms AGlob.Basin.Edge.near_cycle
#print axioms AGlob.Basin.Edge.global_cycle
#print axioms AGlob.Basin.Edge.nonempty_interval
#print axioms AGlob.Basin.Window.check0
#print axioms AGlob.Basin.Window.check1
#print axioms AGlob.Basin.Window.check2
#print axioms AGlob.Basin.Window.check3
#print axioms AGlob.Basin.Window.Pass.holds
#print axioms AGlob.Basin.Window.value_mix
#print axioms AGlob.Basin.Window.sum
#print axioms AGlob.Basin.Window.stationary
#print axioms AGlob.Basin.Window.certificate
#print axioms AGlob.Basin.Window.window_entry
#print axioms AGlob.Basin.Spin.testP
#print axioms AGlob.Basin.Spin.testB
#print axioms AGlob.Basin.Spin.testS
#print axioms AGlob.Basin.Spin.testE
#print axioms AGlob.Basin.Spin.Below.val
#print axioms AGlob.Basin.Spin.Below.der
#print axioms AGlob.Basin.Spin.Plane.normal
#print axioms AGlob.Basin.Spin.Plane.deriv
#print axioms AGlob.Basin.Spin.Plane.quotient
#print axioms AGlob.Basin.Spin.Plane.certified
#print axioms AGlob.Basin.Spin.Panel.regime
#print axioms AGlob.Basin.Spin.band_cycle
#print axioms AGlob.Basin.Spin.global_cycle
#print axioms AGlob.Basin.Spin.nonempty_interval
```
