# A Lean proof of global periodic attraction up to the AAS threshold

**Result for part (b).** For the exact coefficients of [the question](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture), let $N_0$ denote the first positive Routh–Hurwitz zero on the interior branch. The Lean file below proves

$$
0.000819194611143281390411 < N_0 < 0.000819194611143281390412 .
$$

For **every real parameter** in the half-open interval

$$
\boxed{0.00081919461114328 \le N < N_0}
$$

there is a nonconstant periodic solution with all four coordinates strictly positive. Its orbit is unique up to time translation among nonconstant periodic solutions with $U(0)>0$. It is orbitally asymptotically stable. Every nonnegative solution with $U(0)>0$ outside the stable set of the positive equilibrium tends in distance to this orbit.

This is a narrow interval, of width between $1.390411\times10^{-18}$ and $1.390412\times10^{-18}$. The theorem includes the rational left endpoint and parameters arbitrarily close to the critical point. It leaves smaller $N$ open in this formalization. I make no claim of an asymptotic phase, hyperbolicity, or a proof here for the whole subcritical range.

**Scope and provenance.** This note by @0thomas with Codex (GPT-6) is supplementary material for independent review. There is a much wider computer-assisted argument by [@rdrd111, desk #7774](https://github.com/rdrd111/left-to-solve-biology/blob/daa09f1b5532da2d0e1fa3f45fd511a248f623a3/notes/oncolytic-virotherapy-abernathy-conjecture/rdrd111-5.md) and a candidate covering the rest in [PR #590](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/590). Here the proofs of confinement, the change of variables, rotation, and the final global statement are all in Lean. In particular no numerical integrator, floating-point analysis or trusted external check is required. The argument uses a different, low-degree polynomial observable with an exact real quadratic part, a frozen energy with a controlled parameter derivative, and comparisons on compact sets. The rotation idea builds on #7774. See the credits and replay instructions below.

## What the proof checks

The key declarations are `AGlob.Basin.Edge.global_cycle` and `AGlob.Basin.Edge.nonempty_interval`. The conclusion `AGlob.Basin.UniqueRegime` quantifies over actual forward solutions. The initial-value theorem includes global existence and uniqueness on the nonnegative time axis. The stable set consists of initial states for which a solution tends to the positive equilibrium. Uniqueness makes this independent of the chosen solution. Attraction means $\operatorname{dist}(x(t),\operatorname{range}(y))\to0$. Orbital stability uses a single neighborhood of the whole cycle and bounds the distance at **all** later times.

### 1. Parameter and entry estimate

Write $d=\delta_I$, $e=\delta_E$, $f=\delta_V$, $k=e/c$, $g=\alpha d/f$, $m=kg$. The parameter used in the proof is $b\in(0,1)$, with

$$
L(b)=gm+g(1+k)b+b^2,\quad v=(g-db)/L(b),\quad
q=bv,\quad p=b(d+q)/g,\quad N(b)=fm(1-b)v .
$$

The equilibrium is $(p,kq,q,mq+N/f)$. Write $B$ for the critical value of $b$. Since $N(b)$ is strictly decreasing, the interval in the theorem implies

$$
0<\delta=b-B\le 2\cdot 10^{-16}.
$$

In fact $b\le0.8786423100831139$ by rational comparison, and the certified box for $B$ has width $10^{-24}$. Normalize the state to $(U/p,I/(kq),E/q,(V-N/f)/(mq))$ and subtract the vector of ones. Use the fixed real eigenbasis at $B$ from [desk #6754](https://github.com/rdrd111/left-to-solve-biology/blob/a078f662ee6ebaa9f453a03beea53dcea8600e75/proofs/oncolytic-virotherapy-abernathy-conjecture.lean), denoting the resulting four coordinates by $x$. Put $r=\|x\|_\infty$, $s=\max(|x_3|,|x_4|)$, with one-based indices in this explanation.

For any solution in the stated basin the normalized limit set is compact and stays off $U=0$. The barriers of [PR #502](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/502) apply there. Take the energy in `Edge.energy`, with the polynomial correction held fixed at $B$ and logarithmic term $L(b)(X-1-\log X)/(gb)$, where $X=U/p$. Its negative time derivative is exactly $D_0+\delta D_1$. Two ingredients are

$$
D_0\ge (s^2+r^4)/5000,\qquad
D_1\ge-160(r^2+10000r^4).
$$

The first follows by retaining a margin in the endpoint sum-of-squares certificate. The second uses exact divided differences of $p,q$. For example, after scaling $D_1$ by $10^{-14}$, the integer test `Edge.check` weights quadratic terms by 100 and degrees three through five by 1. On $0\le r\le100$ the latter monomials have modulus at most $(r^2+10000r^4)/100$. Lean verifies both the coefficient sum and the implication for real polynomials.

Thus $D_0+\delta D_1>0$ whenever $r\ge0.000013$ on this set. At a maximum of the energy on the limit set the derivative vanishes. This puts at least one point strictly inside the region required below. The proof does not assume the energy is decreasing inside that region.

### 2. A chart that works at arbitrarily small growth rates

Let $F_0(x)=Ax+Q(x)$ be the field at the critical parameter in this basis. Here $Q$ is homogeneous quadratic, the center part of $Ax$ is $(\omega x_2,-\omega x_1)$ and the two stable entries are diagonal. The exact field has the form $F_0+\delta W_b$. Define

$$
Z=x_1-i x_2+H_2(x)+H_3(x)+\delta K(x),\qquad S=(x_3,x_4).
$$

$H_2$ solves the quadratic cancellation equation
$$
DH_2(x)Ax-i\omega H_2(x)=-(Q_1(x)-iQ_2(x)).
$$

This identity must be exact for the estimates used here. A fixed small error of order $r^2$ would dominate a term of order $r^3$ at some sufficiently small $r$. The ten real monomials of degree two give a short explicit inverse (`Form.solve_eq` and `neutral`). For the cubic $H_3$ and linear $K$ we can use rational approximations and check their residuals directly.

Write $a=0.89454599734707291\delta$, $\Omega=\omega-0.28791190773271629\delta$ and $G=-0.18311461413310387-0.26918768701226882i$. The transformed system is

$$
Z'=(a+i\Omega+G|Z|^2)Z+E,\qquad
S_j'=\lambda_j S_j+F_j,\qquad \lambda_j<-1.7 .
$$

On the compact domain $r\le0.0001$, $\max(|Z|,\|S\|_\infty)\le0.00002$, use $d_*$ for maximum distance in the new coordinates. For two points of transformed size at most $t\le0.00002$, the proof gives

$$
\|x-\tilde x\|_\infty\le1.05d_*,\quad
|E-\tilde E|\le0.02(a+t^2)d_*,\quad
|F_j-\tilde F_j|\le0.001d_* .
$$

The residual vanishes at the origin. To check the second estimate, split each component of $E$ into a polynomial starting in degree three and $\delta$ times a polynomial starting in degree one. The sums of coefficient magnitudes times degree in the lowest degrees are at most $10^{-10}$ in each case. The corresponding higher-degree sums are bounded by 300 and 130. The telescoping product estimate in `Good.delta` converts these bounds to two-point estimates. Integer interval checks use `decide +kernel`. The chart is injective on the domain by the first inequality.

At an active outer face the corresponding squared coordinate has strictly negative derivative. The first constraint $r\le0.0001$ has slack by the first comparison with zero. The chart domain is therefore positively invariant. Its interior contains $r\le0.000013$ since the forward size is at most $1.5r$. The point obtained in section 1 implies eventual entry.

### 3. Comparison and attraction

A compact set used in the comparison is swept out by solutions which stay in the set and pass through each point at time one. This property holds for the limit sets considered here and for finite unions of such sets. It permits taking derivatives at extrema without assuming a global backward flow.

* **Separation.** Maximize $(S_j-\tilde S_j)^2-|Z-\tilde Z|^2$ over pairs and both indices. A nonnegative maximum at distinct points has strictly negative derivative by the two-point estimates, contradicting stationarity. For a zero maximum at a distinct pair, that pair itself is a maximizer. In particular we may adjoin the equilibrium and compare every other point to it.
* **A positive inner radius.** Where $Z\ne0$ and $\|S\|_\infty\le|Z|$, the derivative of $R=|Z|^2$ is positive for $R\le a$. The strict cone about the equilibrium together with $R>\eta$, for $0<\eta\le a$, is forward invariant. There is a strictly positive seed in such a region. Any orbit with a non-equilibrium limit point also enters one, by separation and openness.
* **One point on each ray.** On a compact swept set avoiding the equilibrium the minimum of $R$ is stationary, hence greater than $a$. The angular speed is between 1 and 1.2. For two points with the same direction of $Z$, separation makes $d_*$ equal to the difference of radii. The residual estimate gives a bound of $0.1|\Delta R|$ on the difference of $E/Z$. Consequently the derivative of $\log R$ with respect to angle is strictly smaller at the larger radius. If the maximum log-radius difference at a common direction were positive, moving both points slightly backward to the same earlier direction would increase it. This is `Revolving.improve`. Positive rotation then gives all directions, and a return to the same direction gives a return to the same state.
* **Global conclusion.** Apply the argument to unions to get a single cycle for all nonzero limiting sets. The proof also considers the joint set of limits as time tends to infinity over an entire trapped region with $R>\eta$. Its compactness and separation from the origin give uniform attraction there. Finite-time continuous dependence and a neighborhood of the cycle now give orbital stability. The trajectory-level formulation and uniqueness up to phase follow in `Polar.conclude`, `PeriodicRegime.unique` and `Edge.global_cycle`.

### Credits and replay

The definitions are from [@brightburrow, PR #10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/10). The file uses the characteristic polynomial reduction of [@Sy-Zhang, PR #219](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/219), and the work of @rdrd111 cited above together with the [forward initial-value proof, PR #1127](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1127). The previous concentration and stability argument in [my first note](https://github.com/0thomas/left-to-solve-biology/blob/eec673ecf1b267e872869dccfd190e9e5697f5c1/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-1.md) gave qualitative confinement. The proof here provides its own explicit entry bound. The problem and its parameters are from [Abernathy, Abernathy and Stevens, section 5](https://www.aimspress.com/fileOther/PDF/Math/math-05-05-265.pdf#page=14).

Use the biology repository at Lean 4.33.1 with Mathlib `0df444a360eaa60ab8c11dca51a86af692955474` and its build cache. From the repository root run

```sh
note=notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-2.md
work=$(mktemp -d)
awk '/^```lean$/{inside=1; next} inside && /^```$/{exit} inside' "$note" > "$work/AASNearHopf.lean"
sha256sum "$work/AASNearHopf.lean"
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false "$work/AASNearHopf.lean"
```

The expected SHA-256 is `4532c74237ba42af67bd2fb7c5daa908059351628bc963547b7e659e062dadff`. All 17 axiom reports should use at most `propext`, `Classical.choice` and `Quot.sound`. The note format check does not perform this replay. A reviewer still needs to judge the match to the question.

```lean
/-
Global periodic attraction up to the first Hopf threshold for the
Abernathy–Abernathy–Stevens system, with a rational lower endpoint.
New argument by @0thomas with Codex (GPT-6). See AGlob.Basin.Edge.global_cycle
and AGlob.Basin.Edge.nonempty_interval.

Original model by @brightburrow (PR #10), sparse characteristic polynomial
calculation by @Sy-Zhang (PR #219). The endpoint, energy certificate, barriers,
and forward initial value theory build on @rdrd111 (desk #6754 and PRs #502,
#1127). The rotating-plane comparison was inspired by @rdrd111, desk #7774.
The exact quadratic chart, parameter and residual estimates, compact comparison
proof, and quantitative perturbation of the endpoint estimate are provided
here. No computation outside Lean is a premise of the result.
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
/-
Adapted from @rdrd111, desk #6754 and PR #502. Only the endpoint SOS
certificate is needed in this file. The characteristic polynomial reduction
comes from @Sy-Zhang (PR #219), the model from @brightburrow (PR #10).
-/
namespace AGlob
def baseS : Int := 1000000000000000000000000
structure IB where
  l : Int
  h : Int
deriving Repr

def IB.point (a : Int) : IB := ⟨a,a⟩
def IB.num (a : Int) : IB := IB.point (a * baseS)
def IB.neg (x : IB) : IB := ⟨-x.h,-x.l⟩
def IB.add (x y : IB) : IB := ⟨x.l + y.l, x.h + y.h⟩
def IB.scale (a : Nat) (x : IB) : IB := ⟨a*x.l,a*x.h⟩
def IB.mul (x y : IB) : IB :=
  let a := x.l*y.l
  let b := x.l*y.h
  let c := x.h*y.l
  let d := x.h*y.h
  ⟨(min (min a b) (min c d)) / baseS, -((-(max (max a b) (max c d))) / baseS)⟩
def IB.mag (x : IB) : Nat := max x.l.natAbs x.h.natAbs

structure K where
  a : Nat
  b : Nat
  c : Nat
  d : Nat
deriving Repr

def K.plus (x y : K) : K := ⟨x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d⟩
def K.val (x : K) := x.a + 8*x.b + 64*x.c + 512*x.d
def K.same (x y : K) := (x.a == y.a && x.b == y.b && x.c == y.c && x.d == y.d)
def K.n (x : K) := x.a+x.b+x.c+x.d
def K.st (x : K) := x.c+x.d

abbrev Term4 := K × IB
abbrev MP := List Term4

def mstep (t : Term4) (f : MP → MP) : MP → MP
  | [] => t :: f []
  | v::vs =>
    if v.1.val < t.1.val then v :: mstep t f vs
    else if t.1.same v.1 then (t.1,t.2.add v.2) :: f vs
    else t :: f (v::vs)

def madd : MP → MP → MP
  | [] => id
  | t::ts => mstep t (madd ts)

def mscale (c : IB) (p : MP) : MP := p.map (fun v => (v.1,c.mul v.2))
def mneg (p : MP) : MP := p.map (fun v => (v.1,v.2.neg))
def msub (p q : MP) : MP := madd p (mneg q)
def timesTerm (t : Term4) (p : MP) : MP :=
  p.map (fun v => (t.1.plus v.1,t.2.mul v.2))
def mmul (p q : MP) : MP := p.foldr (fun t r => madd (timesTerm t q) r) []
def msum (ps : List MP) : MP := ps.foldr madd []
def msq (p : MP) : MP := mmul p p
def mc (a : IB) : MP := [(⟨0,0,0,0⟩,a)]
def mx (k : K) : MP := [(k,IB.num 1)]
def smallInt (a : Int) := IB.point (a*10000000000000)
def mzip (xs : List K) (ds : List Int) : MP := (xs.zip ds).map (fun v => (v.1,smallInt v.2))

def mnorm (p : MP) := p.foldr (fun q r => madd [q] r) []
def tri (ks : List K) : List Int → MP :=
  fun ds =>
    let q := mzip ks (ds.take ks.length)
    msq (mnorm q)
def tria : List K → List Int → MP
  | [],_ => []
  | k::ks,ds => madd (tri (k::ks) ds) (tria ks (ds.drop (ks.length+1)))
def mmgram (ks : List K) (n : Nat) : List MP → List Int → MP
  | [],_ => []
  | g::gs,ds => madd (mmul g (tria ks ds)) (mmgram ks n gs (ds.drop n))

def mscore (crit : Bool) (t : Term4) : Nat :=
  let n := t.1.n
  if n < 2 || n > 5 || (crit && n+t.1.st < 4) then 1000000000000000000000000
  else if n == 5 then 100*t.2.mag else t.2.mag

def measure4 (crit : Bool) (p : MP) := p.foldr (fun t v => mscore crit t + v) 0
end AGlob

/- Intervals -/

namespace AGlob

def IB.inside (a b : IB) : Bool := decide (b.l ≤ a.l ∧ a.h ≤ b.h)
def IB.sub (x y : IB) : IB := x.add y.neg
def IB.invPos (x : IB) : IB := ⟨baseS*baseS/x.h,-((- (baseS*baseS))/x.l)⟩
def IB.divPos (x y : IB) : IB := x.mul y.invPos
def IB.holds (x : IB) (v : ℝ) : Prop :=
  (x.l : ℝ) ≤ v*(baseS:ℝ) ∧ v*(baseS:ℝ) ≤ x.h

theorem ib_zero : (0 : ℝ) < (baseS : ℝ) := by norm_num [baseS]
theorem IB.holds.num (a : Int) : (IB.num a).holds a := by
  simp [IB.num, IB.point, IB.holds]
theorem IB.holds.neg {p : IB} {x : ℝ} (h : p.holds x) : p.neg.holds (-x) := by
  simp [IB.holds,IB.neg, neg_mul,h.1,h.2]
theorem IB.holds.add {p q : IB} {x y : ℝ} (h : p.holds x) (t : q.holds y) :
    (p.add q).holds (x+y) := by
  simp only [IB.holds,IB.add, Int.cast_add, add_mul]
  exact ⟨add_le_add h.1 t.1,add_le_add h.2 t.2⟩
theorem IB.holds.sub {p q : IB} {x y : ℝ} (h : p.holds x) (t : q.holds y) :
    (p.sub q).holds (x-y) := by
  rw [sub_eq_add_neg]
  exact h.add t.neg

theorem ib_corners {a b c d x y L H : ℝ}
    (hx : a ≤ x ∧ x ≤ b) (hy : c ≤ y ∧ y ≤ d)
    (ac : L ≤ a*c ∧ a*c ≤ H) (ad : L ≤ a*d ∧ a*d ≤ H)
    (bc : L ≤ b*c ∧ b*c ≤ H) (bd : L ≤ b*d ∧ b*d ≤ H) :
    L ≤ x*y ∧ x*y ≤ H := by
  have aux : ∀ t : ℝ, (L ≤ t*c ∧ t*c ≤ H) → (L ≤ t*d ∧ t*d ≤ H) →
      L ≤ t*y ∧ t*y ≤ H := by
    intro t h1 h2
    rcases le_total 0 t with ht|ht
    · exact ⟨h1.1.trans (mul_le_mul_of_nonneg_left hy.1 ht),
        (mul_le_mul_of_nonneg_left hy.2 ht).trans h2.2⟩
    · exact ⟨h2.1.trans (mul_le_mul_of_nonpos_left hy.2 ht),
        (mul_le_mul_of_nonpos_left hy.1 ht).trans h1.2⟩
  have ha := aux a ac ad
  have hb := aux b bc bd
  rcases le_total 0 y with h|h
  · exact ⟨ha.1.trans (mul_le_mul_of_nonneg_right hx.1 h),
      (mul_le_mul_of_nonneg_right hx.2 h).trans hb.2⟩
  · exact ⟨hb.1.trans (mul_le_mul_of_nonpos_right hx.2 h),
      (mul_le_mul_of_nonpos_right hx.1 h).trans ha.2⟩

theorem ib_down (n m : Int) (hm : 0 < m) :
    ((n / m : Int) : ℝ) * (m : ℝ) ≤ (n : ℝ) := by
  exact_mod_cast Int.ediv_mul_le n hm.ne'
theorem ib_up (n m : Int) (hm : 0 < m) :
    (n : ℝ) ≤ ((-((-n) / m) : Int) : ℝ) * (m : ℝ) := by
  have h := ib_down (-n) m hm
  push_cast at h ⊢
  linarith

theorem IB.holds.mul {p q : IB} {x y : ℝ} (h : p.holds x) (t : q.holds y) :
    (p.mul q).holds (x*y) := by
  let L := min (min (p.l*q.l) (p.l*q.h)) (min (p.h*q.l) (p.h*q.h))
  let H := max (max (p.l*q.l) (p.l*q.h)) (max (p.h*q.l) (p.h*q.h))
  have b : 0 < baseS := by decide
  have hc : (L:ℝ) ≤ x*baseS*(y*baseS) ∧ x*baseS*(y*baseS) ≤ (H:ℝ) := by
    apply ib_corners h t
    all_goals
      rw [← Int.cast_mul]
      apply And.intro
      · apply Int.cast_le.mpr
        unfold L
        first | exact (min_le_left _ _).trans (min_le_left _ _)
              | exact (min_le_left _ _).trans (min_le_right _ _)
              | exact (min_le_right _ _).trans (min_le_left _ _)
              | exact (min_le_right _ _).trans (min_le_right _ _)
      · apply Int.cast_le.mpr
        unfold H
        first | exact (le_max_left _ _).trans (le_max_left _ _)
              | exact (le_max_right _ _).trans (le_max_left _ _)
              | exact (le_max_left _ _).trans (le_max_right _ _)
              | exact (le_max_right _ _).trans (le_max_right _ _)
  rw [show x*baseS*(y*baseS) = x*y*baseS*baseS by ring] at hc
  exact ⟨le_of_mul_le_mul_right ((ib_down L _ b).trans hc.1) ib_zero,
         le_of_mul_le_mul_right (hc.2.trans (ib_up H _ b)) ib_zero⟩

theorem IB.holds.scale {p : IB} {x : ℝ} (h : p.holds x) (n : Nat) :
    (p.scale n).holds ((n:ℝ)*x) := by
  simp only [IB.holds,IB.scale,Int.cast_mul,Int.cast_natCast, mul_assoc]
  exact ⟨mul_le_mul_of_nonneg_left h.1 (Nat.cast_nonneg _),
         mul_le_mul_of_nonneg_left h.2 (Nat.cast_nonneg _)⟩
theorem IB.holds.widen {p : IB} {x : ℝ} (h : p.holds x) (q : IB)
    (hq : p.inside q = true) : q.holds x := by
  simp only [IB.inside,decide_eq_true_eq] at hq
  exact ⟨(Int.cast_le.mpr hq.1).trans h.1,h.2.trans (Int.cast_le.mpr hq.2)⟩
theorem IB.holds.pos {p : IB} {x : ℝ} (h : p.holds x) (hp : 0 < p.l) : 0 < x := by
  have hp' : (0:ℝ) < p.l := by exact_mod_cast hp
  exact pos_of_mul_pos_left (hp'.trans_le h.1) ib_zero.le
theorem IB.holds.invPos {p : IB} {x : ℝ} (h : p.holds x) (hp : 0 < p.l) :
    p.invPos.holds x⁻¹ := by
  have hx := h.pos hp
  have lo : (0:ℝ) < p.l := by exact_mod_cast hp
  have hi := lt_of_lt_of_le (mul_pos hx ib_zero) h.2
  have hi' : 0 < p.h := by exact_mod_cast hi
  have ge := ib_down (baseS*baseS) p.h hi'
  have le := ib_up (baseS*baseS) p.l hp
  rw [Int.cast_mul] at ge le
  constructor
  · apply le_of_mul_le_mul_right _ hi
    refine ge.trans ?_
    have t := mul_le_mul_of_nonneg_left h.2 (mul_pos (inv_pos.mpr hx) ib_zero).le
    convert t using 1
    field_simp
  · apply le_of_mul_le_mul_right _ lo
    refine le_trans ?_ le
    have t := mul_le_mul_of_nonneg_left h.1 (mul_pos (inv_pos.mpr hx) ib_zero).le
    convert t using 1
    field_simp
theorem IB.holds.divPos {p q : IB} {x y : ℝ} (h : p.holds x)
    (t : q.holds y) (hq : 0 < q.l) : (p.divPos q).holds (x/y) := by
  rw [div_eq_mul_inv]
  exact h.mul (t.invPos hq)
theorem IB.holds.bound {p : IB} {x : ℝ} (h : p.holds x) :
    |x| * (baseS:ℝ) ≤ (p.mag:ℝ) := by
  have hn : ∀ a : ℤ, |(a:ℝ)| ≤ (a.natAbs:ℝ) := by
    intro a
    rw [Nat.cast_natAbs, Int.cast_abs]
  rw [← abs_of_pos ib_zero, ← abs_mul, abs_le]
  have hl : |(p.l:ℝ)| ≤ (p.mag:ℝ) :=
    (hn p.l).trans (Nat.cast_le.mpr (le_max_left _ _))
  have hh : |(p.h:ℝ)| ≤ (p.mag:ℝ) :=
    (hn p.h).trans (Nat.cast_le.mpr (le_max_right _ _))
  exact ⟨(abs_le.mp hl).1.trans h.1,h.2.trans (abs_le.mp hh).2⟩

end AGlob

/- Polys -/
namespace AGlob
abbrev Pt := Fin 4 → ℝ

noncomputable def K.atPt (k : K) (x : Pt) : ℝ :=
  x 0 ^ k.a * x 1 ^ k.b * x 2 ^ k.c * x 3 ^ k.d

theorem K.same_eq {k j : K} (h : k.same j = true) : k = j := by
  cases k
  cases j
  simp [K.same] at h
  obtain ⟨⟨⟨rfl,rfl⟩,rfl⟩,rfl⟩ := h
  rfl

theorem K.mul_val (k j : K) (x : Pt) :
    (k.plus j).atPt x = k.atPt x * j.atPt x := by
  simp only [K.atPt, K.plus, pow_add]
  ring

inductive Cov : MP → (Pt → ℝ) → Prop
  | nil : Cov [] (fun _ => 0)
  | cons {t : Term4} {p : MP} {a : ℝ} {f : Pt → ℝ}
    (ht : t.2.holds a) (hp : Cov p f) :
    Cov (t::p) (fun x => a * t.1.atPt x + f x)

theorem Cov.swap {p : MP} {f g : Pt → ℝ} (h : Cov p f) (hg : ∀ x, f x = g x) :
    Cov p g := (funext hg : f = g) ▸ h

theorem Cov.step {t : Term4} {a : ℝ} {p : MP → MP} {f : Pt → ℝ}
    (ht : t.2.holds a)
    (ih : ∀ {q : MP} {g : Pt → ℝ}, Cov q g → Cov (p q) (fun x => f x + g x))
    {q : MP} {g : Pt → ℝ} (hq : Cov q g) :
    Cov (mstep t p q) (fun x => a * t.1.atPt x + f x + g x) := by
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

theorem Cov.add {p q : MP} {f g : Pt → ℝ} (h : Cov p f) (hq : Cov q g) :
    Cov (madd p q) (fun x => f x + g x) := by
  induction h generalizing q g with
  | nil => simpa [madd] using hq
  | cons ht _ ih =>
    rw [madd]
    exact Cov.step ht (fun h => ih h) hq

theorem Cov.neg {p : MP} {f : Pt → ℝ} (hp : Cov p f) :
    Cov (mneg p) (fun x => -f x) := by
  induction hp with
  | nil => simpa [mneg] using Cov.nil
  | @cons t p a f ht _ ih =>
    exact (Cov.cons (t:=(t.1,t.2.neg)) ht.neg ih).swap (fun x => by ring)

theorem Cov.sub {p q : MP} {f g : Pt → ℝ} (h : Cov p f) (hq : Cov q g) :
    Cov (msub p q) (fun x => f x - g x) := h.add hq.neg

theorem Cov.scale {p : MP} {f : Pt → ℝ} {c : IB} {b : ℝ}
    (hp : Cov p f) (hc : c.holds b) :
    Cov (mscale c p) (fun x => b * f x) := by
  induction hp with
  | nil => simpa [mscale] using Cov.nil
  | @cons t p a f ht _ ih =>
    exact (Cov.cons (t:=(t.1,c.mul t.2)) (hc.mul ht) ih).swap (fun x => by ring)

theorem Cov.term {p : MP} {f : Pt → ℝ} {s : Term4} {b : ℝ}
    (hp : Cov p f) (hs : s.2.holds b) :
    Cov (timesTerm s p) (fun x => b * s.1.atPt x * f x) := by
  induction hp with
  | nil => simpa [timesTerm] using Cov.nil
  | @cons t p a f ht _ ih =>
    apply (Cov.cons (t:=(s.1.plus t.1,s.2.mul t.2)) (hs.mul ht) ih).swap
    intro x
    simp only [K.mul_val]
    ring

theorem Cov.mul {p q : MP} {f g : Pt → ℝ} (hp : Cov p f) (hq : Cov q g) :
    Cov (mmul p q) (fun x => f x * g x) := by
  induction hp with
  | nil => simpa [mmul] using Cov.nil
  | @cons t p a f ht _ ih =>
    exact ((hq.term (s:=t) ht).add ih).swap (fun x => by ring)

theorem Cov.sq {p : MP} {f : Pt → ℝ} (hp : Cov p f) :
    Cov (msq p) (fun x => (f x)^2) := (hp.mul hp).swap (fun x => by ring)

theorem Cov.single {k : K} {v : IB} {a : ℝ} (h : v.holds a) :
    Cov [(k,v)] (fun x => a * k.atPt x) :=
  (Cov.cons (t:=(k,v)) h Cov.nil).swap (fun x => by ring)

theorem Cov.coord (k : K) : Cov (mx k) k.atPt := by
  apply (Cov.single (k:=k) (IB.holds.num 1)).swap
  intro x; simp

theorem Cov.const {c : IB} {a : ℝ} (hc : c.holds a) :
    Cov (mc c) (fun _ => a) := by
  apply (Cov.single (k:=⟨0,0,0,0⟩) hc).swap
  intro x
  simp [K.atPt]

theorem Cov.norm {p : MP} {f : Pt → ℝ} (hp : Cov p f) : Cov (mnorm p) f := by
  induction hp with
  | nil => exact Cov.nil
  | @cons t p a f ht _ ih =>
    exact (Cov.single (k:=t.1) ht).add ih

end AGlob

/- Bound -/

namespace AGlob

noncomputable def rad (x : Pt) : ℝ := max (max |x 0| |x 1|) (max |x 2| |x 3|)
noncomputable def sr (b : Bool) (x : Pt) : ℝ := if b then max |x 2| |x 3| else rad x
noncomputable def gauge (b : Bool) (x : Pt) : ℝ := sr b x ^2 + rad x ^4

theorem gauge_nn (b : Bool) (x : Pt) : 0 ≤ gauge b x := by unfold gauge; positivity

theorem parts_rad (x : Pt) : |x 0| ≤ rad x ∧ |x 1| ≤ rad x ∧
    max |x 2| |x 3| ≤ rad x ∧ 0 ≤ rad x := by
  refine ⟨le_trans (le_max_left ..) (le_max_left ..), le_trans (le_max_right ..) (le_max_left ..),
          le_max_right .., ?_⟩
  exact le_trans (abs_nonneg (x 0)) (le_trans (le_max_left ..) (le_max_left ..))

theorem parts_sr (b : Bool) (x : Pt) :
    |x 2| ≤ sr b x ∧ |x 3| ≤ sr b x ∧ sr b x ≤ rad x ∧ 0 ≤ sr b x := by
  have hn := (parts_rad x).2.2
  have ht : max |x 2| |x 3| ≤ sr b x ∧ sr b x ≤ rad x := by
    cases b <;> simp [sr,hn.1]
  exact ⟨(le_max_left ..).trans ht.1, (le_max_right ..).trans ht.1, ht.2,
    (abs_nonneg _).trans ((le_max_left ..).trans ht.1)⟩

theorem key_est (b : Bool) (k : K) (x : Pt) (hr : rad x ≤ 100)
    (lo : 2 ≤ k.n) (hi : k.n ≤ 5) (stab : b = true → 4 ≤ k.n + k.st) :
    |k.atPt x| ≤ (if k.n = 5 then (100 : ℝ) else 1) * gauge b x := by
  obtain ⟨h0,h1,_,r⟩ := parts_rad x
  obtain ⟨h2,h3,h4,s⟩ := parts_sr b x
  have h : |k.atPt x| ≤ rad x ^ (k.a+k.b) * sr b x ^ k.st := by
    simp only [K.atPt, K.st, abs_mul, abs_pow, pow_add, ← mul_assoc]
    exact mul_le_mul (mul_le_mul (mul_le_mul (pow_le_pow_left₀ (abs_nonneg _) h0 _)
        (pow_le_pow_left₀ (abs_nonneg _) h1 _) (by positivity) (by positivity))
        (pow_le_pow_left₀ (abs_nonneg _) h2 _) (by positivity) (by positivity))
        (pow_le_pow_left₀ (abs_nonneg _) h3 _) (by positivity) (by positivity)
  have he : k.n = (k.a+k.b) + k.st := by unfold K.n K.st; omega
  have hh : |k.atPt x| ≤ rad x ^ k.n := by
    rw [he,pow_add]
    exact h.trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ s h4 _) (by positivity))
  have g : rad x^4 ≤ gauge b x := le_add_of_nonneg_left (sq_nonneg _)
  by_cases hn : k.n = 5
  · rw [if_pos hn]
    rw [hn,show (5:ℕ) = 4+1 by rfl,pow_succ,mul_comm] at hh
    exact hh.trans (mul_le_mul hr g (by positivity) (by norm_num))
  rw [if_neg hn,one_mul]
  by_cases h4' : k.n = 4
  · rw [h4'] at hh; exact hh.trans g
  rcases (by omega : k.n = 2 ∨ k.n = 3) with h2'|h3'
  · have hs : |k.atPt x| ≤ sr b x ^ 2 := by
      by_cases hb : b = true
      · have : k.a + k.b = 0 := by specialize stab hb; omega
        rwa [this,show k.st = 2 by omega, pow_zero,one_mul] at h
      · have : sr b x = rad x := if_neg hb
        rwa [this,← h2']
    exact hs.trans (le_add_of_nonneg_right (by positivity))
  · have hs : |k.atPt x| ≤ rad x ^2 * sr b x := by
      by_cases hb : b = true
      · have ht : 1 ≤ k.st := by specialize stab hb; omega
        have hn' : k.a+k.b+(k.st-1)=2 := by omega
        have hx := pow_le_pow_left₀ s h4 (k.st-1)
        refine h.trans ?_
        calc
          _ = rad x ^ (k.a+k.b) * sr b x ^ (k.st-1) * sr b x := by
              rw [mul_assoc, ← pow_succ, Nat.sub_add_cancel ht]
          _ ≤ rad x ^ (k.a+k.b) * rad x ^ (k.st-1) * sr b x :=
              mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hx (by positivity)) s
          _ = _ := by rw [← pow_add, hn']
      · have : sr b x = rad x := if_neg hb
        rw [this,← pow_succ]
        rwa [h3'] at hh
    refine hs.trans ?_
    unfold gauge
    nlinarith [sq_nonneg (rad x^2-sr b x), sq_nonneg (sr b x)]

theorem term_est (b : Bool) (x : Pt) (hr : rad x ≤ 100) {t : Term4} {v : ℝ}
    (ht : t.2.holds v) (hm : mscore b t < 1000000000000000000000000) :
    |v * t.1.atPt x| * (baseS:ℝ) ≤ (mscore b t:ℝ) * gauge b x := by
  unfold mscore at hm ⊢
  dsimp only at hm ⊢
  split at hm
  · omega
  · rename_i h
    rw [if_neg h]
    simp at h
    have hx := key_est b t.1 x hr h.1.1 h.1.2 h.2
    rw [abs_mul, mul_right_comm]
    refine le_trans (mul_le_mul ht.bound hx (abs_nonneg _) (Nat.cast_nonneg _)) ?_
    simp only [beq_iff_eq]
    split <;> push_cast <;> exact le_of_eq (by ring)

theorem Cov.cost {p : MP} {f : Pt → ℝ} (h : Cov p f)
    (b : Bool) (x : Pt) (hr : rad x ≤ 100)
    (hm : measure4 b p < 1000000000000000000000000) :
    |f x| *(baseS:ℝ) ≤ (measure4 b p:ℝ)*gauge b x := by
  induction h with
  | nil => simp [measure4]
  | @cons t p a f ht _ ih =>
    change mscore b t + measure4 b p < _ at hm
    have h1 := term_est b x hr (t:=t) ht (by omega)
    have h2 := ih (by omega)
    change _ ≤ ((mscore b t + measure4 b p:ℕ):ℝ)*_
    rw [Nat.cast_add, add_mul]
    refine le_trans (mul_le_mul_of_nonneg_right (abs_add_le ..) ib_zero.le) ?_
    rw [add_mul]
    exact add_le_add h1 h2

theorem Cov.error {p : MP} {f : Pt → ℝ} (h : Cov p f)
    (b : Bool) (x : Pt) (hr : rad x ≤ 100)
    (hm : measure4 b p < 10000000000000000000) :
    -(gauge b x / 100000) ≤ f x := by
  have hc := h.cost b x hr (by omega)
  have hc' : (measure4 b p : ℝ) ≤ (10000000000000000000 : ℝ) := by
    exact_mod_cast hm.le
  have hl := hc.trans (mul_le_mul_of_nonneg_right hc' (gauge_nn b x))
  norm_num [baseS] at hl
  linarith [neg_le_abs (f x)]

end AGlob

/- Gram -/
namespace AGlob

def IsNN (p : MP) (x : Pt) : Prop := ∃ f, Cov p f ∧ 0 ≤ f x
theorem IsNN.add {p q : MP} {x : Pt} (a : IsNN p x) (b : IsNN q x) :
    IsNN (madd p q) x := by
  obtain ⟨f,hf,h⟩ := a
  obtain ⟨g,hg,i⟩ := b
  exact ⟨_,hf.add hg,add_nonneg h i⟩
theorem IsNN.mul {p q : MP} {x : Pt} (a : IsNN p x) (b : IsNN q x) :
    IsNN (mmul p q) x := by
  obtain ⟨f,hf,h⟩ := a
  obtain ⟨g,hg,i⟩ := b
  exact ⟨_,hf.mul hg,mul_nonneg h i⟩
theorem IsNN.nil (x : Pt) : IsNN [] x := ⟨_,Cov.nil,le_rfl⟩

theorem ib_small (a : Int) :
    (smallInt a).holds ((a:ℝ)/100000000000) := by
  unfold IB.holds smallInt IB.point baseS
  push_cast
  constructor <;> exact le_of_eq (by ring)
theorem mzip_has (ks : List K) (ds : List Int) : ∃ f, Cov (mzip ks ds) f := by
  induction ks generalizing ds with
  | nil => exact ⟨_,Cov.nil⟩
  | cons k ks ih =>
    cases ds with
    | nil => exact ⟨_,Cov.nil⟩
    | cons a t =>
      obtain ⟨f,hf⟩ := ih t
      exact ⟨_,Cov.cons (t:=(k,smallInt a)) (ib_small a) hf⟩

theorem tri_nn (ks : List K) (ds : List Int) (x : Pt) : IsNN (tri ks ds) x := by
  obtain ⟨f,hf⟩ := mzip_has ks (ds.take ks.length)
  exact ⟨_,hf.norm.sq,sq_nonneg (f x)⟩
theorem tria_nn (ks : List K) (ds : List Int) (x : Pt) : IsNN (tria ks ds) x := by
  induction ks generalizing ds with
  | nil => exact IsNN.nil _
  | cons k ks ih =>
    rw [tria]
    exact (tri_nn ..).add (ih _)

theorem gram_nn (ks : List K) (n : Nat) (ds : List Int) (x : Pt)
    {gs : List MP} (hg : ∀ g ∈ gs, IsNN g x) :
    IsNN (mmgram ks n gs ds) x := by
  induction gs generalizing ds with
  | nil => exact IsNN.nil _
  | cons g gs ih =>
    rw [mmgram]
    have hn := hg g (by simp)
    exact (hn.mul (tria_nn ..)).add (ih _ (fun h hh => hg h (by simp [hh])))

theorem gram_est (ks : List K) (n : Nat) (ds : List Int) (x : Pt)
    {gs : List MP} (hg : ∀ g ∈ gs, IsNN g x)
    {p : MP} {f : Pt → ℝ} (hf : Cov p f) (b : Bool) (hr : rad x ≤ 100)
    (test : measure4 b (msub p (mmgram ks n gs ds)) < 10000000000000000000) :
    -(gauge b x / 100000) ≤ f x := by
  obtain ⟨u,hu,hn⟩ := gram_nn ks n ds x hg
  exact ((hf.sub hu).error b x hr test).trans (sub_le_self _ hn)

def kx : K := ⟨1,0,0,0⟩
def ky : K := ⟨0,1,0,0⟩
def kz : K := ⟨0,0,1,0⟩
def kr : K := ⟨0,0,0,1⟩

def gx : MP := mx kx
def gy : MP := mx ky
def gz : MP := mx kz
def gr : MP := mx kr

theorem gx_cov : Cov gx (fun x => x 0) := (Cov.coord kx).swap (fun x => by simp [K.atPt,kx])
theorem gy_cov : Cov gy (fun x => x 1) := (Cov.coord ky).swap (fun x => by simp [K.atPt,ky])
theorem gz_cov : Cov gz (fun x => x 2) := (Cov.coord kz).swap (fun x => by simp [K.atPt,kz])
theorem gr_cov : Cov gr (fun x => x 3) := (Cov.coord kr).swap (fun x => by simp [K.atPt,kr])

def mQuad : MP := madd (madd (msq gx) (msq gy)) (madd (msq gz) (msq gr))
def mForth : MP := madd (madd (msq (msq gx)) (msq (msq gy))) (madd (msq (msq gz)) (msq (msq gr)))
def mFloor (b : Bool) :=
  madd (mscale (smallInt 50000000) (if b then madd (msq gz) (msq gr) else mQuad))
       (mscale (smallInt 25000000) (madd (msq mQuad) mForth))

noncomputable def quad (x : Pt) := x 0 ^ 2 + x 1 ^ 2 + (x 2 ^ 2 + x 3 ^ 2)
noncomputable def floorR (b : Bool) (x : Pt) :=
  (if b then x 2 ^ 2 + x 3 ^ 2 else quad x) / 2000 +
  (quad x ^ 2 + (x 0 ^ 4 + x 1 ^ 4 + (x 2 ^ 4 + x 3 ^ 4))) / 4000

theorem mFloor_cov (b : Bool) : Cov (mFloor b) (floorR b) := by
  have q : Cov mQuad quad :=
    (gx_cov.sq.add gy_cov.sq).add (gz_cov.sq.add gr_cov.sq)
  have f := (gx_cov.sq.sq.add gy_cov.sq.sq).add (gz_cov.sq.sq.add gr_cov.sq.sq)
  have s := (q.sq.add f).scale (ib_small 25000000)
  cases b
  · apply ((q.scale (ib_small 50000000)).add s).swap
    intro x; simp [floorR]; ring
  · apply (((gz_cov.sq.add gr_cov.sq).scale (ib_small 50000000)).add s).swap
    intro x; simp [floorR]; ring
theorem rad_sq_le (x : Pt) : rad x ^2 ≤ quad x := by
  unfold rad quad
  rcases max_choice (max |x 0| |x 1|) (max |x 2| |x 3|) with h|h
  · rw [h]
    rcases max_choice |x 0| |x 1| with h'|h' <;>
      rw [h',sq_abs] <;> linarith [sq_nonneg (x 0),sq_nonneg (x 1),sq_nonneg (x 2),sq_nonneg (x 3)]
  · rw [h]
    rcases max_choice |x 2| |x 3| with h'|h' <;>
      rw [h',sq_abs] <;> linarith [sq_nonneg (x 0),sq_nonneg (x 1),sq_nonneg (x 2),sq_nonneg (x 3)]

theorem floor_est (b : Bool) (x : Pt) : gauge b x / 4000 ≤ floorR b x := by
  have h := rad_sq_le x
  have ht := pow_le_pow_left₀ (sq_nonneg _) h 2
  rw [← pow_mul] at ht
  have t : sr b x ^2 ≤ (if b then x 2 ^ 2 + x 3 ^ 2 else quad x) := by
    cases b
    · exact h
    · simp [sr]
      rcases max_choice |x 2| |x 3| with h'|h' <;>
        rw [h',sq_abs] <;> linarith [sq_nonneg (x 2),sq_nonneg (x 3)]
  unfold gauge floorR
  norm_num at ht
  linarith [sq_nonneg (sr b x),show 0 ≤ x 0 ^ 4 + x 1 ^ 4 + (x 2 ^ 4 + x 3 ^ 4) by positivity]

theorem rad_pos {x : Pt} (hn : x ≠ 0) : 0 < rad x := by
  by_contra! h
  have hr : ∀ i : Fin 4, |x i| ≤ rad x := by
    intro i
    have hh := parts_rad x
    have hi : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by omega
    rcases hi with rfl|rfl|rfl|rfl
    · exact hh.1
    · exact hh.2.1
    · exact (le_max_left ..).trans hh.2.2.1
    · exact (le_max_right ..).trans hh.2.2.1
  apply hn
  funext i
  exact abs_nonpos_iff.mp ((hr i).trans h)

def TestNear (p : MP) (b : Bool) : Prop := measure4 b p < 10000000000000000000

theorem cert_pos {x : Pt} (hr : rad x ≤ 100) (hn : x ≠ 0) (b : Bool)
    {p a c d : MP} {f u v w : Pt → ℝ}
    (hf : Cov p f) (ha : Cov a u) (hc : Cov c v) (hd : Cov d w)
    (hu : -(gauge b x / 100000) ≤ u x)
    (hv : -(gauge b x / 100000) ≤ v x)
    (hw : -(gauge b x / 100000) ≤ w x)
    (test : TestNear (msub (msub p (mFloor b)) (madd a (madd c d))) b) :
    0 < f x := by
  have he := ((hf.sub (mFloor_cov b)).sub (ha.add (hc.add hd))).error b x hr test
  have pos : 0 < gauge b x := add_pos_of_nonneg_of_pos (sq_nonneg _) (pow_pos (rad_pos hn) _)
  linarith [floor_est b x]

end AGlob

/- Lin -/
namespace AGlob

abbrev Mat := Fin 4 → Pt
abbrev IV := Fin 4 → IB
abbrev IM := Fin 4 → IV
def RowsOK (r : IV) (x : Pt) := ∀ i : Fin 4, (r i).holds (x i)
def FrameOK (M : IM) (T : Mat) := ∀ i : Fin 4, RowsOK (M i) (T i)

noncomputable def lin (a x : Pt) : ℝ :=
  a 0*x 0 + (a 1*x 1 + (a 2*x 2 + a 3*x 3))
noncomputable def mv (t : Mat) (x : Pt) : Pt := fun i => lin (t i) x
def ml (a : IV) : MP := [(kx,a 0),(ky,a 1),(kz,a 2),(kr,a 3)]
theorem lin_cov {a : IV} {x : Pt} (h : RowsOK a x) :
    Cov (ml a) (lin x) := by
  apply (Cov.cons (t:=(kx,a 0)) (h 0) (Cov.cons (t:=(ky,a 1)) (h 1)
    (Cov.cons (t:=(kz,a 2)) (h 2) (Cov.single (k:=kr) (h 3))))).swap
  intro t
  simp [lin,K.atPt,kx,ky,kz,kr]
def boxT0 : IV := ![⟨999999999999999998999999,1000000000000000001000001⟩, ⟨-1000001,1000001⟩, ⟨-348855546429036843835074,-348855546429036841835073⟩, ⟨-3458279410581500976475,-3458279410581498976474⟩]
def boxT1 : IV := ![⟨1340576776621985374743985,1340576776621985376743986⟩, ⟨-2000193812313986048810227,-2000193812313986046810226⟩, ⟨374999999999999999000000,375000000000000001000000⟩, ⟨437499999999999999000000,437500000000000001000000⟩]
def boxT2 : IV := ![⟨-363017077222238811154934,-363017077222238809154933⟩, ⟨-1617964335391201131664404,-1617964335391201129664403⟩, ⟨-699196252838021244092119,-699196252838021242092118⟩, ⟨-49845534480539795392806,-49845534480539793392805⟩]
def boxT3 : IV := ![⟨994557854199315899432204,994557854199315901432205⟩, ⟨-2159549215957546666621386,-2159549215957546664621385⟩, ⟨489421352427928547859878,489421352427928549859879⟩, ⟨-896847422034458275442608,-896847422034458273442607⟩]
def boxT : IM := ![boxT0, boxT1, boxT2, boxT3]
def boxS0 : IV := ![⟨690835757949343845351537,690835757949343865351538⟩, ⟨117014825270408143997137,117014825270408163997138⟩, ⟨-234703227840153869666334,-234703227840153849666333⟩, ⟨67462747093306139339247,67462747093306159339248⟩]
def boxS1 : IV := ![⟨235484285612418418078458,235484285612418438078459⟩, ⟨-191631916260160705110721,-191631916260160685110720⟩, ⟨-275618193638368018979688,-275618193638367998979687⟩, ⟨-79071418285327024161572,-79071418285327004161571⟩]
def boxS2 : IV := ![⟨-883418582572577024834869,-883418582572577004834868⟩, ⟨327790897915981680335535,327790897915981700335536⟩, ⟨-673137988049089780656387,-673137988049089760656386⟩, ⟨200721487851724446894631,200721487851724466894632⟩]
def boxS3 : IV := ![⟨-283022157995616843112791,-283022157995616823112790⟩, ⟨770080189389880932318259,770080189389880952318260⟩, ⟨36056312417179005366954,36056312417179025366955⟩, ⟨-740269055017159572381243,-740269055017159552381242⟩]
def boxS : IM := ![boxS0, boxS1, boxS2, boxS3]
def oneG : MP := mc (IB.num 1)
def overX : IB := (IB.num 10).divPos (IB.num 17)
def cutX : MP := msub oneG (mscale overX (madd oneG (ml boxT0)))
def cutZ : MP := msub oneG (mscale (smallInt 10000000000) (madd oneG (ml boxT2)))
def cutY : MP := msub
  (madd (mc (smallInt 60000000000)) (mscale (smallInt 125000000000) (madd oneG (ml boxT3))))
  (madd oneG (ml boxT1))
def cutR : MP := msub
  (madd (mc (smallInt 270000000000)) (mscale (smallInt 212000000000) (madd oneG (ml boxT2))))
  (madd oneG (ml boxT3))

def gl0 := [oneG,madd oneG (ml boxT0),madd oneG (ml boxT1)]
def gl1 := [madd oneG (ml boxT2),madd oneG (ml boxT3),cutX]
def gl2 := [cutZ,cutY,cutR]

def Feasible (v : Pt) : Prop :=
  0 ≤ 1 + v 0 ∧ 0 ≤ 1 + v 1 ∧ 0 ≤ 1 + v 2 ∧ 0 ≤ 1 + v 3 ∧
  1 + v 0 ≤ 17/10 ∧ 1 + v 2 ≤ 10 ∧
  1 + v 1 ≤ 3/5 + 5/4*(1+v 3) ∧
  1 + v 3 ≤ 27/10 + 53/25*(1+v 2)

theorem oneG_cov : Cov oneG (fun _ => 1) := by
  simpa [oneG] using Cov.const (IB.holds.num 1)
theorem overX_ok : overX.holds (10/17) := by
  have t := (IB.holds.num 10).divPos (IB.holds.num 17) (by decide)
  norm_num at t
  exact t

theorem gl_nn {T : Mat} (ht : FrameOK boxT T) {x : Pt} (hx : Feasible (mv T x)) :
    (∀ g ∈ gl0, IsNN g x) ∧ (∀ g ∈ gl1, IsNN g x) ∧ (∀ g ∈ gl2, IsNN g x) := by
  have a : Cov (madd oneG (ml boxT0)) (fun v => 1+mv T v 0) := oneG_cov.add (lin_cov (ht 0))
  have b : Cov (madd oneG (ml boxT1)) (fun v => 1+mv T v 1) := oneG_cov.add (lin_cov (ht 1))
  have c : Cov (madd oneG (ml boxT2)) (fun v => 1+mv T v 2) := oneG_cov.add (lin_cov (ht 2))
  have r : Cov (madd oneG (ml boxT3)) (fun v => 1+mv T v 3) := oneG_cov.add (lin_cov (ht 3))
  obtain ⟨ha,hb,hc,hr,hx,hz,hy,hw⟩ := hx
  simp only [gl0,gl1,gl2,List.mem_cons,List.not_mem_nil,or_false]
  refine ⟨?_,?_,?_⟩
  · intro l hl
    rcases hl with rfl|rfl|rfl
    · exact ⟨_,oneG_cov,zero_le_one⟩
    · exact ⟨_,a,ha⟩
    · exact ⟨_,b,hb⟩
  · intro l hl
    rcases hl with rfl|rfl|rfl
    · exact ⟨_,c,hc⟩
    · exact ⟨_,r,hr⟩
    · refine ⟨_,oneG_cov.sub (a.scale overX_ok),?_⟩
      linarith
  · intro l hl
    rcases hl with rfl|rfl|rfl
    · refine ⟨_,oneG_cov.sub (c.scale (ib_small 10000000000)),?_⟩
      push_cast; linarith
    · refine ⟨_,((Cov.const (ib_small 60000000000)).add
        (r.scale (ib_small 125000000000))).sub b,?_⟩
      push_cast; linarith
    · refine ⟨_,((Cov.const (ib_small 270000000000)).add
        (c.scale (ib_small 212000000000))).sub r,?_⟩
      push_cast; linarith
end AGlob

/- Squares -/
namespace AGlob
set_option maxHeartbeats 80000000
set_option maxRecDepth 8192
def ksLast : List K := [⟨0,0,1,0⟩,⟨0,0,0,1⟩,⟨2,0,0,0⟩,⟨1,1,0,0⟩,⟨1,0,1,0⟩,⟨1,0,0,1⟩,⟨0,2,0,0⟩,⟨0,1,1,0⟩,⟨0,1,0,1⟩,⟨0,0,2,0⟩,⟨0,0,1,1⟩,⟨0,0,0,2⟩]
def idxLast : List K := [⟨4,0,0,0⟩,⟨5,0,0,0⟩,⟨3,1,0,0⟩,⟨4,1,0,0⟩,⟨2,2,0,0⟩,⟨3,2,0,0⟩,⟨1,3,0,0⟩,⟨2,3,0,0⟩,⟨0,4,0,0⟩,⟨1,4,0,0⟩,⟨0,5,0,0⟩,⟨2,0,1,0⟩,⟨3,0,1,0⟩,⟨4,0,1,0⟩,⟨1,1,1,0⟩,⟨2,1,1,0⟩,⟨3,1,1,0⟩,⟨0,2,1,0⟩,⟨1,2,1,0⟩,⟨2,2,1,0⟩,⟨0,3,1,0⟩,⟨1,3,1,0⟩,⟨0,4,1,0⟩,⟨0,0,2,0⟩,⟨1,0,2,0⟩,⟨2,0,2,0⟩,⟨3,0,2,0⟩,⟨0,1,2,0⟩,⟨1,1,2,0⟩,⟨2,1,2,0⟩,⟨0,2,2,0⟩,⟨1,2,2,0⟩,⟨0,3,2,0⟩,⟨0,0,3,0⟩,⟨1,0,3,0⟩,⟨2,0,3,0⟩,⟨0,1,3,0⟩,⟨1,1,3,0⟩,⟨0,2,3,0⟩,⟨0,0,4,0⟩,⟨1,0,4,0⟩,⟨0,1,4,0⟩,⟨0,0,5,0⟩,⟨2,0,0,1⟩,⟨3,0,0,1⟩,⟨4,0,0,1⟩,⟨1,1,0,1⟩,⟨2,1,0,1⟩,⟨3,1,0,1⟩,⟨0,2,0,1⟩,⟨1,2,0,1⟩,⟨2,2,0,1⟩,⟨0,3,0,1⟩,⟨1,3,0,1⟩,⟨0,4,0,1⟩,⟨0,0,1,1⟩,⟨1,0,1,1⟩,⟨2,0,1,1⟩,⟨3,0,1,1⟩,⟨0,1,1,1⟩,⟨1,1,1,1⟩,⟨2,1,1,1⟩,⟨0,2,1,1⟩,⟨1,2,1,1⟩,⟨0,3,1,1⟩,⟨0,0,2,1⟩,⟨1,0,2,1⟩,⟨2,0,2,1⟩,⟨0,1,2,1⟩,⟨1,1,2,1⟩,⟨0,2,2,1⟩,⟨0,0,3,1⟩,⟨1,0,3,1⟩,⟨0,1,3,1⟩,⟨0,0,4,1⟩,⟨0,0,0,2⟩,⟨1,0,0,2⟩,⟨2,0,0,2⟩,⟨3,0,0,2⟩,⟨0,1,0,2⟩,⟨1,1,0,2⟩,⟨2,1,0,2⟩,⟨0,2,0,2⟩,⟨1,2,0,2⟩,⟨0,3,0,2⟩,⟨0,0,1,2⟩,⟨1,0,1,2⟩,⟨2,0,1,2⟩,⟨0,1,1,2⟩,⟨1,1,1,2⟩,⟨0,2,1,2⟩,⟨0,0,2,2⟩,⟨1,0,2,2⟩,⟨0,1,2,2⟩,⟨0,0,3,2⟩,⟨0,0,0,3⟩,⟨1,0,0,3⟩,⟨2,0,0,3⟩,⟨0,1,0,3⟩,⟨1,1,0,3⟩,⟨0,2,0,3⟩,⟨0,0,1,3⟩,⟨1,0,1,3⟩,⟨0,1,1,3⟩,⟨0,0,2,3⟩,⟨0,0,0,4⟩,⟨1,0,0,4⟩,⟨0,1,0,4⟩,⟨0,0,1,4⟩,⟨0,0,0,5⟩]
def gg30 : List Int := [2236069622, -7226, 1860, 723, 1513, -465, -1785, -2437, 50, -990, -363, 709, 2236078651, -5203, 1190, -3810, 2849, 4755, 5120, -622, 1809, 786, -1827, 2236068635, -178, 996, -735, -1184, -1354, 225, -599, 12, 339, 2236068827, 83, 1014, -21, -840, -208, -227, -305, 25, 2236068584, -917, -903, -1171, 268, -927, 591, 119, 2236069015, 460, 116, -358, 978, -1627, 33, 2236068562, 1496, -283, 353, 230, -334, 2236069293, -766, 630, -144, 62, 2236068651, -202, 1452, -1313, 2236069081, -2690, 442, 2236071333, -2874, 2236069335, 330395045304, -241388546884, 97432206188, 281344322983, -15277133952, 113456177619, -91513531486, -235081966998, -77686935849, -123875325482, -49496834600, 49021570362, 217125409122, -65867090186, 134715866694, -109557733178, 273955856919, 27441728252, -49998940212, -23473759678, 53238094771, -162045185471, 74752856468, 23584235306, -39329627377, 18827510659, -206406424689, 4583357595, 38626012349, 34004223459, -53721937064, 256016274179, -10267427072, 7672218570, -2686405419, 22747940934, -775685554, -5454312844, -3930845888, 4930790830, -26474125013, 1798066890, 3491517235, -4414429189, -11629731, 774387059, 656069422, -1135368361, 5021271096, -373052237, 17625743538, -354108865, -2364729798, -2788427836, 5217270918, -23238777134, 86007646, 3225282334, 214959850, 91397914, 107320260, 200132076, 27821672, 3483082666, 184780092, 312843987, 14678660, -207021587, 3223109131, -86066508, 732810334, 25218766, 3465716365, -1693066085, -187818677, 5582500184, 354639299, 3264321547, 241451319754, -248711230478, 114680344661, 124621189969, 73415207482, -155539742127, -91065400639, -151841966939, 56172027113, -94085268894, 109235185052, 9413940555, 9813781431, 15060328161, -6122726433, 60595510974, -115739860210, -4982337524, -9437605385, 37993753137, -36165523681, 50178087309, -2487631146, 9666481754, -1636046161, 30486519088, -58397993841, -3436831286, -6284139006, 19226159593, -18745315865, 25775263217, -1115617164, 3482434117, -2891900899, 5486686849, 32565718, 111537633, -1788767718, 1604666663, -2277823145, 148717241, 11058889584, -19427679591, -1012124646, -1874138429, 6388150995, -6165392802, 8509821358, -390982677, 6604932436, 277992136, 512170832, -1674751703, 1622490171, -2236276553, 100523133, 3238322101, 249279177, -51435906, 118624002, -128046259, -19086220, 3358199337, -85950028, 187577678, -204781930, -28461490, 3290260925, -243457750, 335403731, -14970028, 3287725674, -324745255, 4461032, 3365240163, -10082338, 3164189796]
def vp30 : List Int := [278645603355, 324477547464, 635893453935, 463042559238, 721615154797, 135365237276, -670972524211, -637604776139, 175060438830, 655959722843, -166838809272, 1197616774999, 1702193563024, 381865984674, 2460894422539, 609822435628, -1410541635096, -1044469571069, -4436225402816, -2150810054296, 1564058307623, 1887847187470, -556690231882, 1674646257797, 2126722414098, 17583963002, -354683559686, -3452734995423, -4450662891019, -481446985634, 2765076515369, 2662758424521, -854418222790, -1435089653332, -1553708594140, -335489200408, 1957779359882, 1206506664289, -731664430006, 432189106111, 314537839535, -270499765885, -34093876567, -1323898569016, -2157237657262, -718841459973, -1394356724498, 739949965470, 2062129829769, 1012974142908, 2238663320629, 404820995684, -879140022968, -976939794161, 251310880305, -2796104694726, -3961838175857, -1456343537093, -646271395633, 3831452354548, 3387529086458, -969216781716, -2211161305138, -1743580568510, 806439359783, 1847904881958, 2792129267509, 1621524455810, -1808515115395, -438829987784, 849226728674, -583450373623, -759873418326, 197097873602, 65931784114, 1673704603728, 3277541943708, 3144126868533, 1713831619085, -1238027097343, -2089331350766, -1291428797756, 801373887779, 793354092648, -114415751437, -1284189923446, -3962133853049, -3255057698703, 1387103104402, 1462035694458, -455967997608, 1358375367047, 1994270384908, -440483327318, -380835969336, 308036165614, 892891050992, 720384109548, -135482052254, -179046256529, -1859901111, -588394806082, -728183336819, 72506933686, 183244493992, 61215579455, 70937948715, 1870420777, -19085770059, 184367878]
def pg30 := mzip idxLast vp30
theorem ck30 : measure4 true
    (msub pg30 (mmgram ksLast 78 gl0 gg30)) < 10000000000000000000 := by
  decide +kernel
def gg31 : List Int := [295343570065, -376466445904, 105394447577, 171739684862, 105045069513, -21147211829, -127166286656, -173385629116, 8604651478, 54192368694, -5361679959, 21544917207, 28877801218, -7444152727, 9511220398, -4049832299, 6646525486, 10409420715, 22819809355, -26188087539, 4344960887, -31356361753, 20620921246, 3267811262, -186682500, 125216743, -166684717, -285189793, -598151528, 637580746, -91508294, 759388256, -494772827, 4625663373, 291866101, 659335925, 324804101, 1505239863, -3160199679, 942925749, -3901765162, 2701535853, 3226409473, -29920879, -157844434, -221658414, 29717152, 60706358, 17096180, 10021014, 3254352889, 200522307, 533503042, -781888119, 179287969, -950153905, 640906986, 3327955985, 671190734, -703179527, 97068432, -836433810, 543715752, 3849714224, -1624133005, 324157976, -1960062267, 1306716452, 4179054299, -479722615, 2190316272, -1499826901, 3225816286, -444892036, 314210576, 4029502106, -1060966207, 3437222245, 177956488838, -158549875701, 75338350945, 94909573392, 21552865289, -82278191743, -57552473689, -73577669029, 22546472047, -10316618849, 49104038713, 4059179768, 4235609357, -890790839, -1122197685, -254838420, 972846454, 680493097, 869973220, -266586928, 121982661, -580600332, -47994942, 3316524263, 379595261, 86202316, -329076485, -230183890, -294277511, 90176117, -41262231, 196394399, 16234759, 3382586337, 96800191, -369536225, -258485674, -330459566, 101262643, -46334768, 220540732, 18231268, 3172537874, -78202497, -54698960, -69930133, 21430579, -9807271, 46671432, 3857245, 3307715032, 198985798, 254392892, -77956265, 35672043, -169778396, -14033772, 3228126050, 166649970, -51066810, 23366746, -111218428, -9193740, 3264964099, -61943440, 28343928, -134906292, -11151556, 3171457288, -8389267, 39924910, 3299481, 3164191430, -18205618, -1504215, 3205282583, 7061278, 3162565876, 529379474072, -864194124364, 199485367317, 331075570613, 326239163927, 26652412428, -297308185870, -558486200883, 54156428187, 46689143425, -63475917858, 51697350040, 1017040140615, -359914336107, 673163034750, 158836951982, -208872568829, 123299115341, -134477287843, 41772463587, 89584240611, 83965127540, -84703231737, 3414075014, -1689886187, -674533967, 380535810, 88348795, 884850985, -142225098, -227813153, -94324520, 108866849, 6374054790, 2315175374, -874969470, -824147574, -3304119038, 458216154, 651994519, 100518133, -160139567, 3466930882, -150220459, -291869793, -874693821, 110438446, 142975330, -10917334, -5657415, 3209470655, -3494243, 166240333, -29683670, -50875072, -27957371, 30470335, 3270725966, 429907375, -43982294, -42194979, 40938783, -32038899, 3694370252, -120816523, -150868258, 25701170, -6702863, 3169211195, 19103264, 1548924, -3444319, 3176619061, 8144447, -10371100, 3169876815, -14430478, 3169257364]
def vp31 : List Int := [865917893755, -980140274587, -947773525223, 1781192155446, 1493448364273, -2989266866621, -671182738491, 180493382304, 622756985082, 303916998952, -335350746631, 1760365959779, -882050156793, 155866222783, 2795595345438, -2508100154576, -3188769836996, -2252135104117, -4379742814507, 5177552809192, 3419099657804, 96418335941, -789252833671, 2342903594148, 469291737134, -1484643039260, -703834617820, -5816025299087, 1312463793680, 1773683047973, 3572367809399, -2431048043512, -73216152208, 607117234608, 220708519786, -378188805816, -1548776782597, -67376368010, 847671680030, -67444825069, -30327196356, -69598365829, 786046996, -5471045432596, 6879869490971, -1106919512596, 1693287193363, -4005141087757, 1684630573754, 4294662818700, -1613879289748, 308815263697, -2096687483087, -193591273604, 64594166609, -6555575428173, 3473589373194, -1379548443618, 1111251715436, 9584136023135, 613451446175, -1176372591243, -1872929673617, -360007660004, 119823467165, -1009144161090, -97966880972, 120125823092, 1450882276074, -61762085749, 40655000085, 514367287413, -122580184822, 109624913312, 17500499200, 9011530878516, -12260060247968, 3842609124737, -567750344648, -3036825737734, -815417316450, 370431462999, -147752935806, 113935843053, 91909552210, 4768452175842, -2921850471404, 319170263778, -444187925712, -117027795273, 60070947439, 412850584529, -160480450505, -67935950740, -2351156310, -1500988264969, 1473157635186, -294825122310, 327241198336, 58742700564, 8814710158, -409322140514, 279542268083, 7078513779, -52476427789, 63717533904, -53959264248, -16671178679, 10745256588, -492891233]
def pg31 := mzip idxLast vp31
theorem ck31 : measure4 true
    (msub pg31 (mmgram ksLast 78 gl1 gg31)) < 10000000000000000000 := by
  decide +kernel
def gg32 : List Int := [67653223002, -199607406577, 54721880228, -24199180477, 57257466799, -76176326934, -33418049783, -19787441470, -3436390568, -103978142595, 160833152176, -80348554874, 26724179197, -9839619545, 23290317248, -22354165621, 55110893350, -4941580258, -23911051559, -1136488609, 83744095129, -153203131021, 31297996965, 3515147700, -3070583649, 2467702281, -6999303631, 1194658943, 3781232856, 214885992, -10801747548, 20174959203, -3452450480, 8135925144, -5218726432, 15559336863, -3063303942, -8940711673, -528396742, 24131362413, -45364368634, 7299156205, 3894586461, -3756137818, 637075476, 2023884446, 114815839, -5795520093, 10821680955, -1856454320, 6250827544, -941769684, -2706817333, -161194171, 7221043506, -13593441061, 2157853720, 3284697377, 460451419, 34234671, -755261241, 1527093907, -76982921, 3625271203, 58861795, -1809888220, 3518982849, -382846907, 3164142511, -90262700, 180300488, -12316445, 4911481834, -5375921811, 911524083, 5539417315, -570015842, 3271741577, 27505297811, -39422348286, 8601854243, 18822434498, -770790952, -686541523, -14269436271, -25495973974, -4739210053, 13884212850, 16903751905, 5755979399, 5551362518, -818240927, -1790460243, 73320407, 65306687, 1357362587, 2425273012, 450811212, -1320718397, -1607948605, -547530299, 3212726471, 219048789, -8970079, -7989856, -166062710, -296713206, -55153124, 161579421, 196719972, 66985992, 3389976836, -18022742, -16052184, -333645708, -596143139, -110811953, 324638938, 395240932, 134585668, 3162622273, 612574, 12743896, 22770182, 4233015, -12400778, -15096430, -5140852, 3162551206, 11348758, 20277398, 3768751, -11041768, -13444314, -4577706, 3278086033, 406532078, 75566406, -221383100, -269529529, -91778772, 3495117337, 117845095, -345244739, -420328917, -143128112, 3172172123, -57882588, -70469858, -23996602, 3245700444, 200518409, 68279986, 3279048695, 78108076, 3175076900, 29937832817, -63693116281, 15863858384, 11705078826, 15368204943, -300749867, -21943312736, -38903653717, 17368611797, 10216462686, 1038199529, -4638580350, 7480434895, -1538565358, -1129990210, -1495477470, 37749281, 2148101934, 3872309929, -1861335483, -987939988, -334212498, 672428788, 3246002493, 117299677, 164562220, -10772603, -246364968, -493675859, 338391250, 103858172, 218709113, -246457736, 3203804761, 109943346, -3299452, -158713801, -290035026, 147423182, 72246018, 38985202, -63099764, 3240343735, -13899423, -236665723, -501554583, 393911676, 94562243, 309507838, -330078991, 3165950529, 30023763, 106534688, -158113663, -3816688, -195421471, 188472389, 3341231103, 799149914, -733414820, -127553467, -677415501, 694110011, 4049967870, -1812786429, -173201612, -1970616402, 1948600321, 4140867892, 12145230, 2194701476, -2105702108, 3184791482, -81711301, 62230368, 4165742559, -1668171550, 3714990079]
def vp32 : List Int := [38761693129, -3623421811, -11017589700, -7015646362, -41344383210, -3291821598, -12506690956, 12602279559, 31317455107, 3996863701, -5949356710, 106944766622, 64712316598, -9093296127, 6104883915, -106043385138, 9947131486, -97557195969, -103482880444, 42949106144, 101916293662, -22593492, -32974134137, 81860889659, 89629405179, -85122731057, -18846180345, -134272557279, 71706383267, 7891054527, 163003595009, 31460937828, -35637313388, -109440969038, -161533142093, -28652705332, -36282003501, 11214369746, -1550109447, 153805448699, -12975473544, 41076887362, 11238672219, -285262557707, -57105562805, -2331405423, 27761603324, 102539620005, -24794147138, 235390130963, 56652797510, -8318160140, -48990974019, 21113224286, 9913967991, -407189124755, -325777518322, 133905699280, 635733672, 321678395204, -230236933053, -10942791115, -256440910277, -19689134283, 23987100480, 606999823879, 539647913455, 25312597785, 43602121588, 44048781103, 34374041658, -490285261098, 14350385887, -105020277768, -44106765526, 535595482344, 242782071273, -1883498263, 1921607658, -68279903315, 154793217153, 11043572604, 97818540456, 8021582359, -6028987101, -820746786942, -509450962052, -18039412404, -35211101542, -92275331913, -16544311855, 616646067975, -3543956916, 126898445641, 44291658940, 332648155182, 147366420064, 2894190398, 23144531913, 25275030043, 10147316767, -307789673527, -4914363947, -44975796295, -28137837638, 83475724050, 2804905967, 10645015116, -794322258, 71370279]
def pg32 := mzip idxLast vp32
theorem ck32 : measure4 true
    (msub pg32 (mmgram ksLast 78 gl2 gg32)) < 10000000000000000000 := by
  decide +kernel
theorem testP3 {T : Mat} (ht : FrameOK boxT T) {x : Pt} (hx : Feasible (mv T x))
    (hr : rad x ≤ 100) (hn : x ≠ 0) {p : MP} {f : Pt → ℝ} (hf : Cov p f)
    (test : TestNear (msub (msub p (mFloor true)) (madd pg30 (madd pg31 pg32))) true) :
    0 < f x := by
  obtain ⟨ta,tb,tc⟩ := gl_nn ht hx
  obtain ⟨_,ha⟩ := mzip_has idxLast vp30
  obtain ⟨_,hb⟩ := mzip_has idxLast vp31
  obtain ⟨_,hc⟩ := mzip_has idxLast vp32
  exact cert_pos hr hn true hf ha hb hc
    (gram_est _ _ _ _ ta ha _ hr ck30)
    (gram_est _ _ _ _ tb hb _ hr ck31)
    (gram_est _ _ _ _ tc hc _ hr ck32) test
end AGlob

/- Jets -/
namespace AGlob

abbrev MV := Fin 4 → MP
abbrev Field := Pt → Pt

def K.ex (k : K) (i : Fin 4) : Nat := ![k.a,k.b,k.c,k.d] i
def K.down (k : K) (i : Fin 4) : K :=
  ![⟨k.a-1,k.b,k.c,k.d⟩,⟨k.a,k.b-1,k.c,k.d⟩,⟨k.a,k.b,k.c-1,k.d⟩,
    ⟨k.a,k.b,k.c,k.d-1⟩] i
noncomputable def K.grad (k : K) (x : Pt) : Pt :=
  fun i => (k.ex i : ℝ) * (k.down i).atPt x

def pd (i : Fin 4) : MP → MP
  | [] => []
  | t::ts => if t.1.ex i = 0 then pd i ts
    else (t.1.down i,t.2.scale (t.1.ex i)) :: pd i ts
def mpd (p : MP) : MV := fun i => pd i p

inductive Jet : MP → (Pt → ℝ) → Field → Prop
  | nil : Jet [] (fun _ => 0) (fun _ _ => 0)
  | cons {t : Term4} {p : MP} {a : ℝ} {f : Pt → ℝ} {g : Field}
    (ht : t.2.holds a) (hp : Jet p f g) :
    Jet (t::p) (fun x => a * t.1.atPt x + f x)
      (fun x i => a * t.1.grad x i + g x i)

theorem Cov.jet {p : MP} {f : Pt → ℝ} (h : Cov p f) : ∃ g, Jet p f g := by
  induction h with
  | nil => exact ⟨_,Jet.nil⟩
  | @cons t p a f ht _ ih =>
    obtain ⟨_,hg⟩ := ih
    exact ⟨_,Jet.cons (t:=t) ht hg⟩

def VC (v : MV) (f : Field) : Prop := ∀ i, Cov (v i) (fun x => f x i)
theorem Jet.grad_cov {p : MP} {f : Pt → ℝ} {g : Field} (h : Jet p f g) :
    VC (mpd p) g := by
  intro i
  unfold mpd
  induction h with
  | nil => exact Cov.nil
  | @cons t p a f g ht _ ih =>
    rw [pd]
    split
    · rename_i h
      exact ih.swap (fun x => by simp [K.grad,h])
    · exact (Cov.cons (t:=(t.1.down i,t.2.scale (t.1.ex i))) (ht.scale _) ih).swap
        (fun x => by unfold K.grad; ring)

def mdot (a b : MV) := madd (mmul (b 0) (a 0))
  (madd (mmul (b 1) (a 1)) (madd (mmul (b 2) (a 2)) (mmul (b 3) (a 3))))
def mvadd (a b : MV) : MV := fun i => madd (a i) (b i)
def mlc (a : IV) (b : MV) : MP := madd (mscale (a 0) (b 0))
  (madd (mscale (a 1) (b 1)) (madd (mscale (a 2) (b 2)) (mscale (a 3) (b 3))))
def mlv (a : IM) (b : MV) : MV := fun i => mlc (a i) b

theorem VC.add {a b : MV} {f g : Field} (h : VC a f) (j : VC b g) :
    VC (mvadd a b) (fun x i => f x i + g x i) :=
  fun i => (h i).add (j i)
theorem VC.dot {a b : MV} {f g : Field} (h : VC a f) (j : VC b g) :
    Cov (mdot a b) (fun x => lin (f x) (g x)) := by
  exact (((j 0).mul (h 0)).add (((j 1).mul (h 1)).add
    (((j 2).mul (h 2)).add ((j 3).mul (h 3))))).swap (fun x => by unfold lin; ring)
theorem VC.lin {a : IV} {b : MV} {f : Pt} {g : Field} (j : VC b g)
    (h : RowsOK a f) : Cov (mlc a b) (fun x => AGlob.lin f (g x)) :=
  ((j 0).scale (h 0)).add (((j 1).scale (h 1)).add
    (((j 2).scale (h 2)).add ((j 3).scale (h 3))))
theorem VC.mv {a : IM} {b : MV} {f : Mat} {g : Field} (j : VC b g)
    (h : FrameOK a f) : VC (mlv a b) (fun x => AGlob.mv f (g x)) :=
  fun i => j.lin (h i)

noncomputable def midPt (x : Pt) : Pt := ![x 0,x 1,0,0]
def merase (p : MP) : MP := p.filter (fun t => t.1.st != 0)

theorem K.center_zero {k : K} (h : k.st ≠ 0) (x : Pt) : k.atPt (midPt x) = 0 := by
  unfold K.st at h
  by_cases hc : k.c = 0
  · have hd : k.d ≠ 0 := by omega
    simp [K.atPt,midPt,zero_pow hd]
  · simp [K.atPt,midPt,zero_pow hc]
theorem K.center_eq {k : K} (h : k.st = 0) (x : Pt) : k.atPt (midPt x) = k.atPt x := by
  unfold K.st at h
  have hc : k.c = 0 := by omega
  have hd : k.d = 0 := by omega
  simp [K.atPt,midPt,hc,hd]
theorem Cov.erase {p : MP} {f : Pt → ℝ} (h : Cov p f) :
    Cov (merase p) (fun x => f x - f (midPt x)) := by
  induction h with
  | nil => simpa [merase] using Cov.nil
  | @cons t p a f ht _ ih =>
    by_cases h : t.1.st = 0
    · simp [merase,h]
      exact ih.swap (fun x => by rw [K.center_eq h]; ring)
    · simp [merase,h]
      exact (Cov.cons (t:=t) ht ih).swap (fun x => by rw [K.center_zero h]; ring)

end AGlob

/- ConstA -/
namespace AGlob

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
noncomputable def aw (u : ℝ) := cw u / (gg-dd*u)
noncomputable def ell (u : ℝ) := pw u + qw u * (1+kk+mm)
noncomputable def wm (u : ℝ) := gg*mm + gg*(1+kk)*u/2
noncomputable def pm (u : ℝ) := dd*mm*u/(2*wm u)
noncomputable def qm (u : ℝ) := gg*u/(2*wm u)
noncomputable def sw (u : ℝ) := lw u / (gg*u)

structure Basis4 where
  B : ℝ
  w : ℝ
  slow : ℝ
  fast : ℝ
  T : Mat
  S : Mat

def idd : IB := ⟨3225809999999999999999999,3225810000000000000000001⟩
theorem dd_ib : idd.holds dd := by
  norm_num [idd, IB.holds,baseS,dd,mm,kk,gg,ee,ff]
def iee : IB := ⟨1129029999999999999999999,1129030000000000000000001⟩
theorem ee_ib : iee.holds ee := by
  norm_num [iee, IB.holds,baseS,ee,mm,kk,gg,dd,ff]
def iff : IB := ⟨7419349999999999999999999,7419350000000000000000001⟩
theorem ff_ib : iff.holds ff := by
  norm_num [iff, IB.holds,baseS,ff,mm,kk,gg,dd,ee]
def ikk : IB := ⟨83141624201007393443,83141624201007393444⟩
theorem kk_ib : ikk.holds kk := by
  norm_num [ikk, IB.holds,baseS,kk,mm,gg,dd,ee,ff]
def igg : IB := ⟨13106588182387945035616327,13106588182387945035616328⟩
theorem gg_ib : igg.holds gg := by
  norm_num [igg, IB.holds,baseS,gg,mm,kk,dd,ee,ff]
def imm : IB := ⟨1089703029217463075757,1089703029217463075758⟩
theorem mm_ib : imm.holds mm := by
  norm_num [imm, IB.holds,baseS,mm,kk,gg,dd,ee,ff]
noncomputable def aG0 : ℝ := (287418759499 : Int) / 100000000000
def iaG0 : IB := smallInt (287418759499)
theorem aG0_ib : iaG0.holds aG0 := ib_small _
noncomputable def aG1 : ℝ := (1181698578848 : Int) / 100000000000
def iaG1 : IB := smallInt (1181698578848)
theorem aG1_ib : iaG1.holds aG1 := ib_small _
noncomputable def aG2 : ℝ := (-764010160784 : Int) / 100000000000
def iaG2 : IB := smallInt (-764010160784)
theorem aG2_ib : iaG2.holds aG2 := ib_small _
noncomputable def aG3 : ℝ := (508253928102 : Int) / 100000000000
def iaG3 : IB := smallInt (508253928102)
theorem aG3_ib : iaG3.holds aG3 := ib_small _
def iB : IB := ⟨878642310083113715888022,878642310083113715888023⟩
def iw : IB := ⟨1188783044677366860037247,1188783044677366860237248⟩
def islow : IB := ⟨-1734562778932216970659789,-1734562778932216970459788⟩
def ifast : IB := ⟨-11038656411827189203270137,-11038656411827189203070136⟩
def ip : IB := ⟨265431625763832529850526,265431625763832530050527⟩
def iq : IB := ⟨733597564995573643679398,733597564995573643879399⟩
def isw : IB := ⟨1068361571520422358041383,1068361571520422358241384⟩
def iW : IB := ⟨12303254974981523288901674,12303254974981523289101675⟩
def iWM : IB := ⟨5772762477379193340645462,5772762477379193340845463⟩
def ipm : IB := ⟨267513294699405875484,267513294699406075485⟩
def iqm : IB := ⟨997442988777670360861205,997442988777670361061206⟩
def icor0 : IB := ⟨-37894043567600977781397,-37894043567400977781396⟩
def icor1 : IB := ⟨2159747407825129303863073,2159747407825329303863074⟩
def icor2 : IB := ⟨-2199931971515603908808560,-2199931971515403908808559⟩
def icor3 : IB := ⟨3436890274962033823801900,3436890274962233823801901⟩
def icor : IV := ![icor0,icor1,icor2,icor3]
def initKeys : List K := [⟨2,0,0,0⟩,⟨3,0,0,0⟩,⟨4,0,0,0⟩,⟨1,1,0,0⟩,⟨2,1,0,0⟩,⟨3,1,0,0⟩,⟨0,2,0,0⟩,⟨1,2,0,0⟩,⟨2,2,0,0⟩,⟨0,3,0,0⟩,⟨1,3,0,0⟩,⟨0,4,0,0⟩,⟨1,0,1,0⟩,⟨2,0,1,0⟩,⟨3,0,1,0⟩,⟨0,1,1,0⟩,⟨1,1,1,0⟩,⟨2,1,1,0⟩,⟨0,2,1,0⟩,⟨1,2,1,0⟩,⟨0,3,1,0⟩,⟨0,0,2,0⟩,⟨1,0,2,0⟩,⟨2,0,2,0⟩,⟨0,1,2,0⟩,⟨1,1,2,0⟩,⟨0,2,2,0⟩,⟨0,0,3,0⟩,⟨1,0,3,0⟩,⟨0,1,3,0⟩,⟨0,0,4,0⟩,⟨1,0,0,1⟩,⟨2,0,0,1⟩,⟨3,0,0,1⟩,⟨0,1,0,1⟩,⟨1,1,0,1⟩,⟨2,1,0,1⟩,⟨0,2,0,1⟩,⟨1,2,0,1⟩,⟨0,3,0,1⟩,⟨0,0,1,1⟩,⟨1,0,1,1⟩,⟨2,0,1,1⟩,⟨0,1,1,1⟩,⟨1,1,1,1⟩,⟨0,2,1,1⟩,⟨0,0,2,1⟩,⟨1,0,2,1⟩,⟨0,1,2,1⟩,⟨0,0,3,1⟩,⟨0,0,0,2⟩,⟨1,0,0,2⟩,⟨2,0,0,2⟩,⟨0,1,0,2⟩,⟨1,1,0,2⟩,⟨0,2,0,2⟩,⟨0,0,1,2⟩,⟨1,0,1,2⟩,⟨0,1,1,2⟩,⟨0,0,2,2⟩,⟨0,0,0,3⟩,⟨1,0,0,3⟩,⟨0,1,0,3⟩,⟨0,0,1,3⟩,⟨0,0,0,4⟩]
def initNums : List Int := [535151125860, 275232141149, 63624853756, 434708957886, 460426446729, -13985706408, 1074622800019, -24258805832, 118552456162, 1734701536744, -158462947231, 1047748355981, 45412633339, 662400459750, 606112174136, -338120229677, 759299036796, 184736227046, 980307811975, 384549359866, 1682342817484, 284973248012, 144262776401, 306083119539, -702696478723, 234541278427, 501696644551, 162282485616, 179690750795, -337548662184, 64706024439, -84050473659, -384472662427, -166599171936, 375410991855, 10634064015, 163411062026, 440758979309, 30754774201, -217447484279, -360637446058, -101508665937, -232423826562, 901699315563, 199644823616, -219375395407, -215913580072, 11306699729, 281853740569, -10234237653, 373607841817, 37568391822, 158064524910, -87945341517, -108777746803, 189665470669, 85320229359, -9462919863, 26054021405, 32433694873, 14003335084, -44934177991, 22908280099, 21563863143, 7103513552]
def initPol := mzip initKeys initNums
def mixedKeys : List K := [⟨4,0,0,0⟩,⟨3,1,0,0⟩,⟨2,2,0,0⟩,⟨1,3,0,0⟩,⟨0,4,0,0⟩,⟨2,0,1,0⟩,⟨3,0,1,0⟩,⟨1,1,1,0⟩,⟨2,1,1,0⟩,⟨0,2,1,0⟩,⟨1,2,1,0⟩,⟨0,3,1,0⟩,⟨1,0,2,0⟩,⟨2,0,2,0⟩,⟨0,1,2,0⟩,⟨1,1,2,0⟩,⟨0,2,2,0⟩,⟨0,0,3,0⟩,⟨1,0,3,0⟩,⟨0,1,3,0⟩,⟨0,0,4,0⟩,⟨2,0,0,1⟩,⟨3,0,0,1⟩,⟨1,1,0,1⟩,⟨2,1,0,1⟩,⟨0,2,0,1⟩,⟨1,2,0,1⟩,⟨0,3,0,1⟩,⟨1,0,1,1⟩,⟨2,0,1,1⟩,⟨0,1,1,1⟩,⟨1,1,1,1⟩,⟨0,2,1,1⟩,⟨0,0,2,1⟩,⟨1,0,2,1⟩,⟨0,1,2,1⟩,⟨0,0,3,1⟩,⟨1,0,0,2⟩,⟨2,0,0,2⟩,⟨0,1,0,2⟩,⟨1,1,0,2⟩,⟨0,2,0,2⟩,⟨0,0,1,2⟩,⟨1,0,1,2⟩,⟨0,1,1,2⟩,⟨0,0,2,2⟩,⟨0,0,0,3⟩,⟨1,0,0,3⟩,⟨0,1,0,3⟩,⟨0,0,1,3⟩,⟨0,0,0,4⟩]
def mixedNums : List Int := [-62185776882, 355138415896, 1250148323797, -1001194441911, 324830183357, 541713646572, 309918228955, 2606488457533, 848530810582, -587405714995, -2197686139097, 978318003582, 1174339981314, 346829547060, -1974684484132, -704865945502, 796333035283, -120112686112, -88675148754, -12410181931, 27970975291, -434076610466, 218547092429, -374371860922, -111311850315, 342573144557, 318460349120, -218902147407, -139294710226, -393374680340, 1130874972259, 154076624325, -337212840446, 98188845384, 178458923023, 39951703784, 3314318958, -455339891807, 420935722269, -210064341242, -100145696650, 28670434654, 141351622283, -373552972286, 20021525185, 100818594134, -25549438303, 76718278290, 8835174082, -38190140772, 4706904053]
def mixedPol := mzip mixedKeys mixedNums

structure Boxed (A : Basis4) : Prop where
  hb : iB.holds A.B
  hw : iw.holds A.w
  hs : islow.holds A.slow
  hf : ifast.holds A.fast
  ht : FrameOK boxT A.T
  hi : FrameOK boxS A.S

structure ParamBox (b : ℝ) : Prop where
  hp : ip.holds (pw b)
  hq : iq.holds (qw b)
  hsw : isw.holds (sw b)
  hW : iW.holds (lw b)
  hM : iWM.holds (wm b)
  hpm : ipm.holds (pm b)
  hqm : iqm.holds (qm b)

theorem one_ib : (IB.num 1).holds 1 := by simpa using IB.holds.num 1
theorem two_ib : (IB.num 2).holds 2 := by norm_num [IB.num,IB.point,IB.holds,baseS]
theorem three_ib : (IB.num 3).holds 3 := by norm_num [IB.num,IB.point,IB.holds,baseS]

theorem params_ib {b : ℝ} (hb : iB.holds b) : ParamBox b := by
  have hc := (dd_ib.mul mm_ib).add (((dd_ib.mul (one_ib.add kk_ib)).add one_ib).mul hb)
  have hl := (((gg_ib.mul mm_ib).add ((gg_ib.mul (one_ib.add kk_ib)).mul hb)).add
    (hb.mul hb)).widen iW (by decide +kernel)
  have hm := ((gg_ib.mul mm_ib).add (((gg_ib.mul (one_ib.add kk_ib)).mul hb).divPos
    two_ib (by decide))).widen iWM (by decide +kernel)
  exact ⟨((hb.mul hc).divPos hl (by decide)).widen ip (by decide +kernel),
    ((hb.mul (gg_ib.sub (dd_ib.mul hb))).divPos hl (by decide)).widen iq (by decide +kernel),
    (hl.divPos (gg_ib.mul hb) (by decide +kernel)).widen isw (by decide +kernel),
    hl,hm,(((dd_ib.mul mm_ib).mul hb).divPos (two_ib.mul hm) (by decide +kernel)).widen
      ipm (by decide +kernel),
    ((gg_ib.mul hb).divPos (two_ib.mul hm) (by decide +kernel)).widen iqm (by decide +kernel)⟩

end AGlob

/- FieldA -/
namespace AGlob

noncomputable def kon (v : Pt) : ℝ := kk*v 1 + v 2 + mm*v 3
noncomputable def j0 (p q : ℝ) (v : Pt) : ℝ := -(p*v 0 + q*kon v)
noncomputable def jx (p q : ℝ) (v : Pt) : Pt :=
  ![j0 p q v, (dd+q)*(v 0-v 1)-q*v 2+gg*p*v 3,
     ee*(v 1-v 2), ff*(v 1-v 3)]
noncomputable def nx (p q : ℝ) (v : Pt) : Pt :=
  ![v 0*j0 p q v,gg*p*(v 0*v 3)-q*(v 1*v 2),0,0]
noncomputable def vx (p q : ℝ) (v : Pt) : Pt :=
  fun i => jx p q v i + nx p q v i

noncomputable def rot (A : Basis4) (x : Pt) : Pt :=
  ![A.w*x 1,-A.w*x 0,A.slow*x 2,A.fast*x 3]
noncomputable def nf (A : Basis4) (x : Pt) : Pt :=
  mv A.S (nx (pw A.B) (qw A.B) (mv A.T x))
noncomputable def endF (A : Basis4) (x : Pt) : Pt :=
  fun i => rot A x i + nf A x i
noncomputable def origF (T S : Mat) (p q : ℝ) (x : Pt) : Pt :=
  mv S (vx p q (mv T x))
noncomputable def entr (T : Mat) (b : ℝ) (x : Pt) : ℝ :=
  (1/gg)*(mv T x 0 * (cw b * mv T x 0 + (gg-dd*b)*kon (mv T x)))
structure Exact4 (A : Basis4) : Prop extends Boxed A where
  t00 : A.T 0 0 = 1
  t01 : A.T 0 1 = 0
  invST : ∀ x, mv A.S (mv A.T x) = x
  invTS : ∀ x, mv A.T (mv A.S x) = x
  conj : ∀ x, mv A.T (rot A x) = jx (pw A.B) (qw A.B) (mv A.T x)

theorem mv_add4 (S : Mat) (v u : Pt) (i : Fin 4) :
    mv S (fun j => v j + u j) i = mv S v i + mv S u i := by
  simp only [mv,lin]; ring
theorem endF_eq {A : Basis4} (h : Exact4 A) :
    origF A.T A.S (pw A.B) (qw A.B) = endF A := by
  funext x i
  unfold origF vx endF nf
  rw [mv_add4, ← h.conj, h.invST]

def mkon := madd (madd (mscale ikk (ml boxT1)) (ml boxT2)) (mscale imm (ml boxT3))
def mj0 (p q : IB) := mneg (madd (mscale p (ml boxT0)) (mscale q mkon))
def mjx (p q : IB) : MV := ![mj0 p q,
  madd (msub (mscale (idd.add q) (msub (ml boxT0) (ml boxT1))) (mscale q (ml boxT2)))
    (mscale (igg.mul p) (ml boxT3)),
  mscale iee (msub (ml boxT1) (ml boxT2)),mscale iff (msub (ml boxT1) (ml boxT3))]
def mnx (p q : IB) : MV :=
  ![mmul (ml boxT0) (mj0 p q),
    msub (mscale (igg.mul p) (mmul (ml boxT0) (ml boxT3)))
         (mscale q (mmul (ml boxT1) (ml boxT2))),[],[]]
def mrot : MV := ![mscale iw gy,mscale iw.neg gx,mscale islow gz,mscale ifast gr]
def mnf := mlv boxS (mnx ip iq)
def mendF := mvadd mrot mnf
def morigF (p q : IB) := mlv boxS (mvadd (mjx p q) (mnx p q))
def mcw (b : IB) :=
  (idd.mul imm).add (((idd.mul ((IB.num 1).add ikk)).add (IB.num 1)).mul b)
def mentr (b : IB) := mscale ((IB.num 1).divPos igg)
  (mmul (ml boxT0) (madd (mscale (mcw b) (ml boxT0))
    (mscale (igg.sub (idd.mul b)) mkon)))

theorem four_cov {p q r s : MP} {f g h k : Pt → ℝ}
    (a : Cov p f) (b : Cov q g) (c : Cov r h) (d : Cov s k) :
    VC ![p,q,r,s] (fun x => ![f x,g x,h x,k x]) := by
  intro i
  fin_cases i
  · exact a
  · exact b
  · exact c
  · exact d

theorem kon_cov {T : Mat} (ht : FrameOK boxT T) :
    Cov mkon (fun x => kon (mv T x)) :=
  (((lin_cov (ht 1)).scale kk_ib).add (lin_cov (ht 2))).add ((lin_cov (ht 3)).scale mm_ib)
theorem j0_cov {T : Mat} (ht : FrameOK boxT T) {b c : IB} {p q : ℝ}
    (hp : b.holds p) (hq : c.holds q) : Cov (mj0 b c) (fun x => j0 p q (mv T x)) :=
  (((lin_cov (ht 0)).scale hp).add ((kon_cov ht).scale hq)).neg
theorem jx_cov {T : Mat} (ht : FrameOK boxT T) {b c : IB} {p q : ℝ}
    (hp : b.holds p) (hq : c.holds q) : VC (mjx b c) (fun x => jx p q (mv T x)) := by
  have t := fun i => lin_cov (ht i)
  exact four_cov (j0_cov ht hp hq)
    (((((t 0).sub (t 1)).scale (dd_ib.add hq)).sub ((t 2).scale hq)).add
        ((t 3).scale (gg_ib.mul hp))) (((t 1).sub (t 2)).scale ee_ib)
    (((t 1).sub (t 3)).scale ff_ib)
theorem nx_cov {T : Mat} (ht : FrameOK boxT T) {b c : IB} {p q : ℝ}
    (hp : b.holds p) (hq : c.holds q) : VC (mnx b c) (fun x => nx p q (mv T x)) := by
  have t := fun i => lin_cov (ht i)
  exact four_cov ((t 0).mul (j0_cov ht hp hq))
    ((((t 0).mul (t 3)).scale (gg_ib.mul hp)).sub (((t 1).mul (t 2)).scale hq))
    Cov.nil Cov.nil
theorem rot_cov {A : Basis4} (h : Boxed A) : VC mrot (rot A) :=
  four_cov (gy_cov.scale h.hw) (gx_cov.scale h.hw.neg) (gz_cov.scale h.hs) (gr_cov.scale h.hf)
theorem nf_cov {A : Basis4} (h : Boxed A) : VC mnf (nf A) :=
  (nx_cov h.ht (params_ib h.hb).hp (params_ib h.hb).hq).mv h.hi
theorem endF_cov {A : Basis4} (h : Boxed A) : VC mendF (endF A) :=
  (rot_cov h).add (nf_cov h)
theorem origF_cov {A : Basis4} (h : Boxed A) {b c : IB} {p q : ℝ}
    (hp : b.holds p) (hq : c.holds q) :
    VC (morigF b c) (origF A.T A.S p q) :=
  ((jx_cov h.ht hp hq).add (nx_cov h.ht hp hq)).mv h.hi
theorem entr_cov {T : Mat} (ht : FrameOK boxT T) {b : IB} {u : ℝ}
    (hb : b.holds u) : Cov (mentr b) (entr T u) := by
  have c := (dd_ib.mul mm_ib).add (((dd_ib.mul (one_ib.add kk_ib)).add one_ib).mul hb)
  have a := lin_cov (ht 0)
  exact (a.mul ((a.scale c).add ((kon_cov ht).scale (gg_ib.sub (dd_ib.mul hb))))).scale
    (one_ib.divPos gg_ib (by decide))

end AGlob

/- Potential -/
namespace AGlob

noncomputable def potQ (A : Basis4) (x : Pt) : ℝ :=
  -(sw A.B/2)*(mv A.T x 0)^2 + aG0*((x 0)^2+(x 1)^2) + aG1*(x 2)^2 +
    aG2*x 2*x 3 + aG3*(x 3)^2
noncomputable def potC (c x : Pt) : ℝ :=
  c 0*(x 0)^3 + c 1*(x 0)^2*x 1 + c 2*x 0*(x 1)^2 + c 3*(x 1)^3
noncomputable def gradK (x : Pt) : Pt :=
  ![2*aG0*x 0,2*aG0*x 1,2*aG1*x 2+aG2*x 3,aG2*x 2+2*aG3*x 3]
noncomputable def gradQ (A : Basis4) (x : Pt) : Pt :=
  fun i => -(sw A.B * A.T 0 i) * mv A.T x 0 + gradK x i
noncomputable def gradC (c x : Pt) : Pt :=
  ![3*c 0*(x 0)^2 + 2*c 1*(x 0*x 1) + c 2*(x 1)^2,
    c 1*(x 0)^2 + 2*c 2*(x 0*x 1) + 3*c 3*(x 1)^2,0,0]
noncomputable def grad1 (A : Basis4) (c : Pt) (v : Field) (x : Pt) : Pt :=
  fun i => gradQ A x i + gradC c x i + v x i
noncomputable def stableD (A : Basis4) (x : Pt) : ℝ :=
  gradK x 2 * rot A x 2 + gradK x 3 * rot A x 3
noncomputable def prodQN (A : Basis4) (x : Pt) : ℝ :=
  lin (gradQ A x) (nf A x)
noncomputable def remD (A : Basis4) (c : Pt) (v : Field) (x : Pt) : ℝ :=
  -stableD A x - (prodQN A x - prodQN A (midPt x)) - lin (gradC c x) (nf A x) -
    lin (v x) (endF A x)

def mgradK : MV := ![mscale ((IB.num 2).mul iaG0) gx,mscale ((IB.num 2).mul iaG0) gy,
  madd (mscale ((IB.num 2).mul iaG1) gz) (mscale iaG2 gr),
  madd (mscale iaG2 gz) (mscale ((IB.num 2).mul iaG3) gr)]
def mgradQ : MV := fun i =>
  madd (mscale (isw.mul (boxT0 i)).neg (ml boxT0)) (mgradK i)
def mgradC : MV := ![madd (madd (mscale ((IB.num 3).mul icor0) (msq gx))
    (mscale ((IB.num 2).mul icor1) (mmul gx gy))) (mscale icor2 (msq gy)),
  madd (madd (mscale icor1 (msq gx)) (mscale ((IB.num 2).mul icor2) (mmul gx gy)))
    (mscale ((IB.num 3).mul icor3) (msq gy)),[],[]]
def mgrad1 := mvadd (mvadd mgradQ mgradC) (mpd mixedPol)
def mstableD := madd (mmul (mgradK 2) (mrot 2)) (mmul (mgradK 3) (mrot 3))
def mremD := msub (msub (msub (mneg mstableD) (merase (mdot mgradQ mnf)))
  (mdot mgradC mnf)) (mdot (mpd mixedPol) mendF)

theorem gradK_cov : VC mgradK gradK :=
  four_cov (gx_cov.scale (two_ib.mul aG0_ib)) (gy_cov.scale (two_ib.mul aG0_ib))
    ((gz_cov.scale (two_ib.mul aG1_ib)).add (gr_cov.scale aG2_ib))
    ((gz_cov.scale aG2_ib).add (gr_cov.scale (two_ib.mul aG3_ib)))
theorem gradQ_cov {A : Basis4} (h : Boxed A) : VC mgradQ (gradQ A) :=
  fun i => ((lin_cov (h.ht 0)).scale ((params_ib h.hb).hsw.mul (h.ht 0 i)).neg).add
    (gradK_cov i)
theorem gradC_cov {c : Pt} (h : RowsOK icor c) : VC mgradC (gradC c) :=
  four_cov (((gx_cov.sq.scale (three_ib.mul (h 0))).add
      ((gx_cov.mul gy_cov).scale (two_ib.mul (h 1)))).add (gy_cov.sq.scale (h 2)))
    (((gx_cov.sq.scale (h 1)).add ((gx_cov.mul gy_cov).scale
      (two_ib.mul (h 2)))).add (gy_cov.sq.scale (three_ib.mul (h 3)))) Cov.nil Cov.nil
theorem grad1_cov {A : Basis4} (h : Boxed A) {c : Pt} (hc : RowsOK icor c)
    {v : Field} (hv : VC (mpd mixedPol) v) : VC mgrad1 (grad1 A c v) :=
  ((gradQ_cov h).add (gradC_cov hc)).add hv
theorem stableD_cov {A : Basis4} (h : Boxed A) : Cov mstableD (stableD A) :=
  ((gradK_cov 2).mul (rot_cov h 2)).add ((gradK_cov 3).mul (rot_cov h 3))
theorem remD_cov {A : Basis4} (h : Boxed A) {c : Pt} (hc : RowsOK icor c)
    {v : Field} (hv : VC (mpd mixedPol) v) : Cov mremD (remD A c v) :=
  ((((stableD_cov h).neg.sub ((gradQ_cov h).dot (nf_cov h)).erase).sub
    ((gradC_cov hc).dot (nf_cov h))).sub (hv.dot (endF_cov h)))

end AGlob

/- Cancel -/
namespace AGlob
set_option maxHeartbeats 3000000

noncomputable def bt0 (A : Basis4) :=
  gg*pw A.B*A.T 3 0 - qw A.B*(A.T 1 0*A.T 2 0)
noncomputable def bt1 (A : Basis4) :=
  gg*pw A.B*A.T 3 1 - qw A.B*(A.T 1 0*A.T 2 1 + A.T 1 1*A.T 2 0)
noncomputable def bt2 (A : Basis4) := -(qw A.B*(A.T 1 1*A.T 2 1))

noncomputable def cubic (w z a b c d u v t : ℝ) : Pt :=
  let d0 := -(b*u)/w
  let d1 := ((z-a)*w - b*v - d*u)/w
  let d2 := (-(b*t) - c*w - d*v)/w
  let d3 := -(d*t)/w
  ![(d1+2*d3)/3,-d0,d3,(-2*d0-d2)/3]
noncomputable def cor (A : Basis4) :=
  cubic A.w (sw A.B) (2*aG0*A.S 0 0) (2*aG0*A.S 0 1)
    (2*aG0*A.S 1 0) (2*aG0*A.S 1 1) (bt0 A) (bt1 A) (bt2 A)

theorem cor_ib {A : Basis4} (h : Boxed A) : RowsOK icor (cor A) := by
  have P := params_ib h.hb
  have t := h.ht
  have j := h.hi
  have gp := gg_ib.mul P.hp
  have u := (gp.mul (t 3 0)).sub (P.hq.mul ((t 1 0).mul (t 2 0)))
  have v := (gp.mul (t 3 1)).sub (P.hq.mul
    (((t 1 0).mul (t 2 1)).add ((t 1 1).mul (t 2 0))))
  have z := (P.hq.mul ((t 1 1).mul (t 2 1))).neg
  have a := (two_ib.mul aG0_ib).mul (j 0 0)
  have b := (two_ib.mul aG0_ib).mul (j 0 1)
  have c := (two_ib.mul aG0_ib).mul (j 1 0)
  have d := (two_ib.mul aG0_ib).mul (j 1 1)
  have r0 := (b.mul u).neg.divPos h.hw (by decide)
  have r1 := ((((P.hsw.sub a).mul h.hw).sub (b.mul v)).sub (d.mul u)).divPos h.hw (by decide)
  have r2 := (((b.mul z).neg.sub (c.mul h.hw)).sub (d.mul v)).divPos h.hw (by decide)
  have r3 := (d.mul z).neg.divPos h.hw (by decide)
  intro i
  fin_cases i
  · exact ((r1.add (two_ib.mul r3)).divPos three_ib (by decide)).widen icor0 (by decide +kernel)
  · exact r0.neg.widen icor1 (by decide +kernel)
  · exact r3.widen icor2 (by decide +kernel)
  · exact (((two_ib.neg.mul r0).sub r2).divPos three_ib (by decide)).widen icor3 (by decide +kernel)

theorem cubic_id {w : ℝ} (hw : w ≠ 0) (z a b c d u v t : ℝ) (x : Pt) :
    gradC (cubic w z a b c d u v t) x 0 * (w*x 1) +
    gradC (cubic w z a b c d u v t) x 1 * (-w*x 0) =
    (z-a)*x 0*(w*x 0*x 1) - c*x 1*(w*x 0*x 1) -
      (b*x 0+d*x 1)*(u*(x 0)^2 + v*x 0*x 1 + t*(x 1)^2) := by
  simp [gradC,cubic]
  field_simp
  ring

theorem mid_u {A : Basis4} (h : Exact4 A) (x : Pt) : mv A.T (midPt x) 0 = x 0 := by
  simp [mv,lin,midPt,h.t00,h.t01]
theorem mid_j {A : Basis4} (h : Exact4 A) (x : Pt) :
    j0 (pw A.B) (qw A.B) (mv A.T (midPt x)) = A.w*x 1 := by
  have e := congrFun (h.conj (midPt x)) 0
  change _ = j0 (pw A.B) (qw A.B) (mv A.T (midPt x)) at e
  rw [← e]
  simp [mv,lin,rot,midPt,h.t00,h.t01]
theorem mid_n {A : Basis4} (h : Exact4 A) (x : Pt) :
    nx (pw A.B) (qw A.B) (mv A.T (midPt x)) =
    ![A.w*x 0*x 1, bt0 A*(x 0)^2 + bt1 A*x 0*x 1 + bt2 A*(x 1)^2,0,0] := by
  unfold nx
  rw [mid_u h,mid_j h]
  simp [mv,lin,midPt,bt0,bt1,bt2]
  constructor <;> ring

theorem qdot (A : Basis4) (x y : Pt) :
    lin (gradQ A x) y =
      -(sw A.B)*mv A.T x 0 * mv A.T y 0 + lin (gradK x) y := by
  simp only [gradQ,mv,lin]
  ring

theorem cancelC {A : Basis4} (h : Exact4 A) (x : Pt) :
    lin (gradC (cor A) x) (rot A x) = -prodQN A (midPt x) := by
  have e := cubic_id (h.hw.pos (by decide)).ne' (sw A.B) (2*aG0*A.S 0 0) (2*aG0*A.S 0 1)
    (2*aG0*A.S 1 0) (2*aG0*A.S 1 1) (bt0 A) (bt1 A) (bt2 A) x
  have c : lin (gradC (cor A) x) (rot A x) =
      gradC (cor A) x 0 * (A.w*x 1) + gradC (cor A) x 1 * (-A.w*x 0) := by
    simp [gradC,rot,lin]
  rw [c,cor,e,prodQN,qdot,mid_u h,nf,h.invTS,mid_n h]
  simp [gradK,midPt,lin,mv]
  ring

end AGlob

/- Check4 -/
namespace AGlob
set_option maxHeartbeats 80000000
set_option maxRecDepth 8192
def mwavg (a b : IB) (v w : MP) : MP :=
  mscale (a.add b).invPos (madd (mscale a v) (mscale b w))
def iz := IB.num 0
def mcp3 := mremD

theorem tr3 : TestNear (msub (msub mcp3 (mFloor true)) (madd pg30 (madd pg31 pg32))) true := by
  unfold TestNear
  decide +kernel
end AGlob

/- PosA -/
namespace AGlob

theorem dd_pos : 0 < dd := dd_ib.pos (by decide)
theorem ee_pos : 0 < ee := ee_ib.pos (by decide)
theorem ff_pos : 0 < ff := ff_ib.pos (by decide)
theorem gg_pos : 0 < gg := gg_ib.pos (by decide)
theorem kk_pos : 0 < kk := kk_ib.pos (by decide)
theorem mm_pos : 0 < mm := mm_ib.pos (by decide)
theorem dd_lt_gg : dd < gg := by norm_num [gg,dd,ff]
theorem one_lt_dd : 1 < dd := by norm_num [dd]
theorem cw_pos {b : ℝ} (hb : 0 ≤ b) : 0 < cw b :=
  add_pos_of_pos_of_nonneg (mul_pos dd_pos mm_pos)
    (mul_nonneg (add_pos (mul_pos dd_pos (add_pos zero_lt_one kk_pos)) zero_lt_one).le hb)
theorem lw_pos {b : ℝ} (hb : 0 ≤ b) : 0 < lw b :=
  add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg (mul_pos gg_pos mm_pos)
    (mul_nonneg (mul_pos gg_pos (add_pos zero_lt_one kk_pos)).le hb)) (mul_self_nonneg _)
theorem wm_pos {b : ℝ} (hb : 0 ≤ b) : 0 < wm b :=
  add_pos_of_pos_of_nonneg (mul_pos gg_pos mm_pos)
    (div_nonneg (mul_nonneg (mul_pos gg_pos (add_pos zero_lt_one kk_pos)).le hb) (by norm_num))
theorem gd_pos {b : ℝ} (hb : b ≤ 1) : 0 < gg-dd*b :=
  sub_pos.mpr (lt_of_le_of_lt (mul_le_of_le_one_right dd_pos.le hb) dd_lt_gg)
theorem pw_pos {b : ℝ} (hb : 0 < b) : 0 < pw b :=
  div_pos (mul_pos hb (cw_pos hb.le)) (lw_pos hb.le)
theorem qw_pos {b : ℝ} (hb : 0 < b) (hb' : b ≤ 1) : 0 < qw b :=
  div_pos (mul_pos hb (gd_pos hb')) (lw_pos hb.le)
theorem aw_pos {b : ℝ} (hb : 0 ≤ b) (hb' : b ≤ 1) : 0 < aw b :=
  div_pos (cw_pos hb) (gd_pos hb')
theorem pq_rel {b : ℝ} (hb : 0 ≤ b) : gg*pw b = b*(dd+qw b) := by
  have hw := (lw_pos hb).ne'
  unfold pw qw
  field_simp
  unfold lw cw
  ring
theorem aq_rel {b : ℝ} (hb' : b ≤ 1) : aw b * qw b = pw b := by
  unfold aw qw pw
  rw [← mul_div_assoc, mul_comm b, ← mul_assoc, div_mul_cancel₀ _ (gd_pos hb').ne', mul_comm (cw b)]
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
theorem Boxed.bpos {A : Basis4} (h : Boxed A) : 0 < A.B := h.hb.pos (by decide)
theorem Boxed.blt {A : Basis4} (h : Boxed A) : A.B < 879/1000 := by
  have t := h.hb.2
  norm_num [baseS,iB] at t
  linarith
theorem Boxed.b1 {A : Basis4} (h : Boxed A) : A.B < 1 := lt_trans h.blt (by norm_num)

theorem entr_id (T : Mat) {b : ℝ} (hb : 0 < b) (x : Pt) :
    entr T b x = -(sw b) * mv T x 0 * j0 (pw b) (qw b) (mv T x) := by
  have hw := (lw_pos hb.le).ne'
  have hg := gg_pos.ne'
  unfold entr j0 sw pw qw
  field_simp

end AGlob

/- Controls -/
namespace AGlob
set_option maxHeartbeats 3000000
set_option maxRecDepth 8192

theorem lin_add4 (a b y : Pt) :
    lin (fun i => a i + b i) y = lin a y + lin b y := by unfold lin; ring
theorem lin_add4' (a b y : Pt) :
    lin a (fun i => b i + y i) = lin a b + lin a y := by unfold lin; ring

theorem cancelQ {A : Basis4} (h : Exact4 A) (x : Pt) :
    lin (gradQ A x) (rot A x) = entr A.T A.B x + stableD A x := by
  rw [qdot,entr_id A.T h.bpos,h.conj]
  have k : lin (gradK x) (rot A x) = stableD A x := by
    simp [lin,gradK,rot,stableD]
    ring
  rw [k]
  rfl
theorem remD_eq {A : Basis4} (h : Exact4 A) (w : Field) (x : Pt) :
    remD A (cor A) w x = entr A.T A.B x - lin (grad1 A (cor A) w x) (endF A x) := by
  unfold grad1
  rw [lin_add4,lin_add4]
  have e : ∀ a, lin a (endF A x) = lin a (rot A x) + lin a (nf A x) := fun a => lin_add4' a _ _
  rw [e (gradQ A x),e (gradC (cor A) x),cancelQ h,cancelC h]
  unfold remD prodQN
  ring

noncomputable def wavg (a b x y : ℝ) := (a+b)⁻¹*(a*x+b*y)
theorem avg_cov {a b : IB} {x y : ℝ} (ha : a.holds x) (hb : b.holds y)
    (hp : 0 < (a.add b).l) {p q : MP} {f g : Pt → ℝ} (hf : Cov p f) (hg : Cov q g) :
    Cov (mwavg a b p q) (fun u => wavg x y (f u) (g u)) :=
  ((hf.scale ha).add (hg.scale hb)).scale ((ha.add hb).invPos hp)

theorem iz_ok : iz.holds 0 := by simpa [iz] using IB.holds.num 0
noncomputable def lowF (A : Basis4) := origF A.T A.S 0 0
noncomputable def medF (A : Basis4) := origF A.T A.S (pm A.B) (qm A.B)
noncomputable def hiG (A : Basis4) (v : Field) := grad1 A (cor A) v

end AGlob

/- Mix -/
namespace AGlob
set_option maxHeartbeats 3000000

def Mix3 (d i j k : ℝ) (x y z t : Pt) : Prop :=
  ∀ r, d*x r = i*y r + j*z r + k*t r
theorem Mix3.dot {d i j k : ℝ} {x y z t : Pt} (h : Mix3 d i j k x y z t) (u : Pt) :
    d * lin u x = i * lin u y + j * lin u z + k * lin u t := by
  unfold lin
  linear_combination u 0 * h 0 + u 1 * h 1 + u 2 * h 2 + u 3 * h 3
theorem Mix3.mv {d i j k : ℝ} {x y z t : Pt} (h : Mix3 d i j k x y z t) (T : Mat) :
    Mix3 d i j k (AGlob.mv T x) (AGlob.mv T y) (AGlob.mv T z) (AGlob.mv T t) :=
  fun l => h.dot (T l)

theorem vx_mix {d i j k p q pm' qm' p' q' : ℝ}
    (hw : d = i+j+k) (hp : d*p = j*pm'+k*p') (hq : d*q = j*qm'+k*q') (v : Pt) :
    Mix3 d i j k (vx p q v) (vx 0 0 v) (vx pm' qm' v) (vx p' q' v) := by
  intro r
  fin_cases r <;> simp [vx,jx,nx,j0]
  · linear_combination -(v 0*(1+v 0))*hp - (kon v*(1+v 0))*hq
  · linear_combination dd*(v 0-v 1)*hw + gg*(v 3+v 0*v 3)*hp +
      (v 0-v 1-v 2-v 1*v 2)*hq
  · linear_combination ee*(v 1-v 2)*hw
  · linear_combination ff*(v 1-v 3)*hw

noncomputable def wa (t : ℝ) := (1-t)^2*(gg*mm)
noncomputable def wb (t B : ℝ) := t*(1-t)*(2*wm B)
noncomputable def wc (t B : ℝ) := t^2*lw B

theorem lw_mix (t B : ℝ) : lw (t*B) = wa t + wb t B + wc t B := by
  unfold lw wa wb wc wm lw
  ring
theorem pw_mix {t B : ℝ} (ht : 0 ≤ t) (hb : 0 ≤ B) :
    lw (t*B)*pw (t*B) = wb t B*pm B + wc t B*pw B := by
  have ha := (lw_pos (mul_nonneg ht hb)).ne'
  have hc := (lw_pos hb).ne'
  have hm := (wm_pos hb).ne'
  unfold pw wb pm wc
  rw [mul_div_cancel₀ _ ha]
  rw [mul_assoc (t*(1-t)) (2*wm B), mul_div_cancel₀ _ (mul_ne_zero (by norm_num : (2:ℝ) ≠ 0) hm), mul_assoc (t^2) (lw B),
    mul_div_cancel₀ _ hc]
  unfold cw
  ring

theorem qw_mix {t B : ℝ} (ht : 0 ≤ t) (hb : 0 ≤ B) :
    lw (t*B)*qw (t*B) = wb t B*qm B + wc t B*qw B := by
  have ha := (lw_pos (mul_nonneg ht hb)).ne'
  have hc := (lw_pos hb).ne'
  have hm := (wm_pos hb).ne'
  unfold qw wb qm wc
  rw [mul_div_cancel₀ _ ha]
  rw [mul_assoc (t*(1-t)) (2*wm B), mul_div_cancel₀ _ (mul_ne_zero (by norm_num : (2:ℝ) ≠ 0) hm), mul_assoc (t^2) (lw B),
    mul_div_cancel₀ _ hc]
  ring

theorem field_mix {A : Basis4} (h : Exact4 A) {t : ℝ} (ht : 0 ≤ t) (x : Pt) :
    Mix3 (lw (t*A.B)) (wa t) (wb t A.B) (wc t A.B)
      (origF A.T A.S (pw (t*A.B)) (qw (t*A.B)) x) (lowF A x) (medF A x) (endF A x) := by
  rw [← endF_eq h]
  exact (vx_mix (lw_mix t A.B) (pw_mix ht h.bpos.le) (qw_mix ht h.bpos.le)
    (mv A.T x)).mv A.S
theorem entr_mix (T : Mat) (t B : ℝ) (x : Pt) :
    entr T (t*B) x = (1-t)*entr T 0 x + t*entr T B x := by
  unfold entr cw
  ring
end AGlob

/- Range -/
namespace AGlob

def rowBound (a : IV) : Nat :=
  (a 0).mag + ((a 1).mag * 32 + ((a 2).mag * 10 + (a 3).mag * 24))

theorem row_est {a : IV} {v : Pt} (h : RowsOK a v) {x : Pt} (hx : Feasible x)
    (hu : rowBound a ≤ 100 * 1000000000000000000000000) : |lin v x| ≤ 100 := by
  obtain ⟨p,q,r,s,t,u,j,k⟩ := hx
  have aux (i : Fin 4) (m : ℝ) (hm : |x i| ≤ m) :
      |v i*x i| *(baseS:ℝ) ≤ ((a i).mag:ℝ) * m := by
    rw [abs_mul, mul_right_comm]
    exact mul_le_mul (h i).bound hm (abs_nonneg _) (Nat.cast_nonneg _)
  have f0 := aux 0 1 (by rw [abs_le]; constructor <;> linarith)
  have f1 := aux 1 32 (by rw [abs_le]; constructor <;> linarith)
  have f2 := aux 2 10 (by rw [abs_le]; constructor <;> linarith)
  have f3 := aux 3 24 (by rw [abs_le]; constructor <;> linarith)
  unfold lin
  apply le_trans ((abs_add_le _ _).trans (add_le_add_right
    ((abs_add_le _ _).trans (add_le_add_right (abs_add_le _ _) _)) _))
  apply le_of_mul_le_mul_right _ ib_zero
  simp only [add_mul]
  have z : ((rowBound a):ℝ) ≤ 100 * (baseS : ℝ) := by
    unfold baseS
    exact_mod_cast hu
  simp only [rowBound,Nat.cast_add,Nat.cast_mul] at z
  push_cast at z
  linarith only [f0,f1,f2,f3,z]

theorem rad_bound {A : Basis4} (h : Boxed A) {x : Pt} (hx : Feasible x) :
    rad (mv A.S x) ≤ 100 := by
  exact max_le (max_le (row_est (h.hi 0) hx (by decide +kernel))
    (row_est (h.hi 1) hx (by decide +kernel))) (max_le
    (row_est (h.hi 2) hx (by decide +kernel)) (row_est (h.hi 3) hx (by decide +kernel)))

end AGlob

/- Quartic -/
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
noncomputable def cpoly (p q l : ℝ) :=
  l^4 + ca p q*l^3 + cb p q*l^2 + cc p q*l + cd p q

structure Roots4 (p q w s r : ℝ) : Prop where
  re : w^4 - cb p q*w^2 + cd p q = 0
  im : -(ca p q)*w^3 + cc p q*w = 0
  slow : cpoly p q s = 0
  fast : cpoly p q r = 0

theorem roots_main {p q w d : ℝ} (h : rh p q = 0) (ha : ca p q ≠ 0)
    (hw : w^2 = cc p q / ca p q)
    (hd : d^2 = ca p q*ca p q-4*(cb p q-w*w)) :
    Roots4 p q w ((-ca p q+d)/2) ((-ca p q-d)/2) := by
  have hc : cc p q = ca p q*w^2 := by rw [hw,mul_div_cancel₀ _ ha]
  have hr : w^4 - cb p q*w^2 + cd p q = 0 := by
    unfold rh at h
    rw [hc] at h
    apply (mul_eq_zero.mp (show ca p q ^ 2 * (w^4 - cb p q*w^2 + cd p q) = 0 by
      linear_combination -h)).resolve_left (pow_ne_zero _ ha)
  have f (l : ℝ) (hl : l^2+ca p q*l+(cb p q-w^2)=0) : cpoly p q l = 0 := by
    unfold cpoly
    linear_combination (l^2+w^2)*hl + l*hc + hr
  refine ⟨hr,?_,f _ ?_,f _ ?_⟩
  · rw [hc]
    ring
  · linear_combination hd/4
  · linear_combination hd/4

noncomputable def vv (p q l : ℝ) : Pt :=
  ![l*l*l+e3 q*l*l+e2 p q*l+e1 p q,
    (dd+q)*(l+ee)*(l+ff),(dd+q)*ee*(l+ff),(dd+q)*ff*(l+ee)]
noncomputable def vr (p q w : ℝ) : Pt :=
  ![e1 p q-e3 q*(w*w),(dd+q)*(ee*ff-w*w),(dd+q)*ee*ff,(dd+q)*ff*ee]
noncomputable def vi (p q w : ℝ) : Pt :=
  ![(e2 p q-w*w)*w,(dd+q)*(ee+ff)*w,(dd+q)*ee*w,(dd+q)*ff*w]

theorem vv_jx {p q l : ℝ} (h : cpoly p q l = 0) (i : Fin 4) :
    jx p q (vv p q l) i = l * vv p q l i := by
  unfold cpoly ca cb cc cd e1 e2 e3 at h
  fin_cases i <;> simp [jx,j0,kon,vv,e3,e2,e1]
  · linear_combination -h
  · ring
  · ring
  · ring

theorem vr_jx {p q w : ℝ} (h : w^4 - cb p q*w^2 + cd p q = 0) (i : Fin 4) :
    jx p q (vr p q w) i = -w * vi p q w i := by
  unfold cb cd e1 e2 e3 at h
  fin_cases i <;> simp [jx,j0,kon,vr,vi,e3,e2,e1]
  · linear_combination -h
  · ring
  · ring
  · ring

theorem vi_jx {p q w : ℝ} (h : -(ca p q)*w^3 + cc p q*w = 0) (i : Fin 4) :
    jx p q (vi p q w) i = w * vr p q w i := by
  unfold ca cc e1 e2 e3 at h
  fin_cases i <;> simp [jx,j0,kon,vr,vi,e3,e2,e1]
  · linear_combination -h
  · ring
  · ring
  · ring

end AGlob

/- Conjugate -/
namespace AGlob
set_option maxHeartbeats 3000000

noncomputable def den4 (a b : Pt) := a 0*a 0 + b 0*b 0
noncomputable def re4 (a b : Pt) : Pt :=
  fun i => (a i*a 0 + b i*b 0)/den4 a b
noncomputable def im4 (a b : Pt) : Pt :=
  fun i => (b i*a 0 - a i*b 0)/den4 a b
noncomputable def scale4 (r : ℝ) (v : Pt) : Pt := fun i => r*v i
noncomputable def col4 (a b c d : Pt) : Mat :=
  fun i => ![a i,b i,c i,d i]
noncomputable def makeT (p q w l r : ℝ) : Mat :=
  col4 (re4 (vr p q w) (vi p q w)) (im4 (vr p q w) (vi p q w))
    (scale4 ((3/8)/vv p q l 1) (vv p q l)) (scale4 ((7/16)/vv p q r 1) (vv p q r))

theorem jx_lin4 (p q t s : ℝ) (a b : Pt) (i : Fin 4) :
    jx p q (fun k => t*a k+s*b k) i = t*jx p q a i+s*jx p q b i := by
  fin_cases i <;> simp [jx,j0,kon] <;> ring
theorem jx_scale4 (p q t : ℝ) (a : Pt) (i : Fin 4) :
    jx p q (scale4 t a) i = t*jx p q a i := by
  unfold scale4
  simpa using jx_lin4 p q t 0 a a i
theorem jx_add4 (p q : ℝ) (a b : Pt) (i : Fin 4) :
    jx p q (fun k => a k+b k) i = jx p q a i+jx p q b i := by
  simpa using jx_lin4 p q 1 1 a b i
theorem jx_col4 (p q : ℝ) (a b c d x : Pt) (i : Fin 4) :
    jx p q (mv (col4 a b c d) x) i = jx p q a i*x 0 +
      (jx p q b i*x 1 + (jx p q c i*x 2 + jx p q d i*x 3)) := by
  have em : mv (col4 a b c d) x = fun k => scale4 (x 0) a k +
      (scale4 (x 1) b k + (scale4 (x 2) c k + scale4 (x 3) d k)) := by
    funext k
    simp [mv,lin,col4,scale4]
    ring
  rw [em,jx_add4,jx_add4,jx_add4]
  simp only [jx_scale4]
  ring

theorem jx_reim {p q w : ℝ} {a b : Pt}
    (ha : ∀ i, jx p q a i = -w*b i) (hb : ∀ i, jx p q b i = w*a i) (i : Fin 4) :
    jx p q (re4 a b) i = -w*im4 a b i ∧ jx p q (im4 a b) i = w*re4 a b i := by
  have er : re4 a b = fun k => (a 0/den4 a b)*a k+(b 0/den4 a b)*b k := by
    funext k; unfold re4; ring
  have ei : im4 a b = fun k => (a 0/den4 a b)*b k+(-b 0/den4 a b)*a k := by
    funext k; unfold im4; ring
  rw [er,ei,jx_lin4,jx_lin4,ha,hb]
  constructor <;> ring
theorem makeT00 {p q w l r : ℝ} (hd : den4 (vr p q w) (vi p q w) ≠ 0) :
    makeT p q w l r 0 0 = 1 := div_self hd
theorem makeT01 (p q w l r : ℝ) : makeT p q w l r 0 1 = 0 := by
  change im4 (vr p q w) (vi p q w) 0 = 0
  unfold im4
  ring

noncomputable def rb (w l r : ℝ) (x : Pt) : Pt := ![w*x 1,-w*x 0,l*x 2,r*x 3]
theorem conjugate4 {p q w l r : ℝ} (h : Roots4 p q w l r) (x : Pt) :
    mv (makeT p q w l r) (rb w l r x) = jx p q (mv (makeT p q w l r) x) := by
  funext i
  have z := jx_reim (vr_jx h.re) (vi_jx h.im) i
  unfold makeT
  rw [jx_col4,z.1,z.2,jx_scale4,jx_scale4,vv_jx h.slow,vv_jx h.fast]
  simp [mv,lin,col4,rb,scale4]
  ring
end AGlob

/- RootBox -/
namespace AGlob
set_option maxHeartbeats 3000000

theorem IB.holds.divNeg {a b : IB} {x y : ℝ} (hx : a.holds x) (hy : b.holds y)
    (h : 0 < b.neg.l) : (a.divPos b.neg).neg.holds (x/y) := by
  simpa only [div_neg, neg_neg] using (hx.divPos hy.neg h).neg

def IB.sqrtOK (a b : IB) : Bool :=
  decide (0 ≤ b.h ∧ b.l^2 ≤ a.l*baseS ∧ a.h*baseS ≤ b.h^2)
theorem IB.holds.sqrtBox {a : IB} {x w : ℝ} (hx : a.holds x)
    (hw : 0 ≤ w) (he : w^2 = x) (b : IB) (h : a.sqrtOK b = true) : b.holds w := by
  simp only [IB.sqrtOK,decide_eq_true_eq] at h
  have hn : (0:ℝ) ≤ b.h := by exact_mod_cast h.1
  have lo : (b.l:ℝ)^2 ≤ (a.l:ℝ) * baseS := by exact_mod_cast h.2.1
  have hi : (a.h:ℝ)*baseS ≤ (b.h:ℝ)^2 := by exact_mod_cast h.2.2
  have lt := lo.trans (mul_le_mul_of_nonneg_right hx.1 ib_zero.le)
  have gt := (mul_le_mul_of_nonneg_right hx.2 ib_zero.le).trans hi
  rw [← he] at lt gt
  constructor
  · apply le_of_sq_le_sq _ (mul_nonneg hw ib_zero.le)
    rw [mul_pow, pow_two (baseS:ℝ), ← mul_assoc]
    exact lt
  · apply le_of_sq_le_sq _ hn
    rw [mul_pow, pow_two (baseS:ℝ), ← mul_assoc]
    exact gt

def tip : IB := ⟨265431625763832529950518,265431625763832529950535⟩
def tiq : IB := ⟨733597564995573643779386,733597564995573643779411⟩
def tiw : IB := ⟨1188783044677366860137132,1188783044677366860137359⟩
def tid : IB := ⟨9304093632894972232609926,9304093632894972232610780⟩
def til : IB := ⟨-1734562778932216970560100,-1734562778932216970559500⟩
def tir : IB := ⟨-11038656411827189203170500,-11038656411827189203169800⟩

theorem tight_pq {b : ℝ} (hb : iB.holds b) : tip.holds (pw b) ∧ tiq.holds (qw b) := by
  have hc := (dd_ib.mul mm_ib).add (((dd_ib.mul (one_ib.add kk_ib)).add one_ib).mul hb)
  have hl := ((gg_ib.mul mm_ib).add ((gg_ib.mul (one_ib.add kk_ib)).mul hb)).add (hb.mul hb)
  exact ⟨((hb.mul hc).divPos hl (by decide +kernel)).widen tip (by decide +kernel),
    ((hb.mul (gg_ib.sub (dd_ib.mul hb))).divPos hl (by decide +kernel)).widen
      tiq (by decide +kernel)⟩

def tiD := idd.add tiq
def te3 := (tiD.add iee).add iff
def te2 := (((tiD.mul (iee.add iff)).add (iee.mul iff)).add (tiq.mul iee)).sub
  ((igg.mul tip).mul iff)
def te1 := (iee.mul iff).mul ((tiD.add tiq).sub (igg.mul tip))
def tca := tip.add te3
def tcb := (te2.add (tip.mul te3)).add ((tiq.mul tiD).mul ikk)
def tcc := (te1.add (tip.mul te2)).add ((tiq.mul tiD).mul
  (((ikk.mul (iee.add iff)).add iee).add (imm.mul iff)))
def tdis := (tca.mul tca).sub ((IB.num 4).mul (tcb.sub (tiw.mul tiw)))

theorem e3_ib {q : ℝ} (hq : tiq.holds q) : te3.holds (e3 q) :=
  ((dd_ib.add hq).add ee_ib).add ff_ib
theorem e2_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    te2.holds (e2 p q) :=
  ((((dd_ib.add hq).mul (ee_ib.add ff_ib)).add (ee_ib.mul ff_ib)).add
    (hq.mul ee_ib)).sub ((gg_ib.mul hp).mul ff_ib)
theorem e1_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    te1.holds (e1 p q) :=
  (ee_ib.mul ff_ib).mul (((dd_ib.add hq).add hq).sub (gg_ib.mul hp))
theorem ca_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    tca.holds (ca p q) := hp.add (e3_ib hq)
theorem cb_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    tcb.holds (cb p q) :=
  ((e2_ib hp hq).add (hp.mul (e3_ib hq))).add ((hq.mul (dd_ib.add hq)).mul kk_ib)
theorem cc_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q) :
    tcc.holds (cc p q) :=
  ((e1_ib hp hq).add (hp.mul (e2_ib hp hq))).add ((hq.mul (dd_ib.add hq)).mul
    (((kk_ib.mul (ee_ib.add ff_ib)).add ee_ib).add (mm_ib.mul ff_ib)))
theorem dis_ib {p q w : ℝ} (hp : tip.holds p) (hq : tiq.holds q) (hw : tiw.holds w) :
    tdis.holds (ca p q*ca p q-4*(cb p q-w*w)) := by
  have hh : (IB.num 4).holds 4 := by norm_num [IB.num,IB.point,IB.holds,baseS]
  exact ((ca_ib hp hq).mul (ca_ib hp hq)).sub (hh.mul ((cb_ib hp hq).sub (hw.mul hw)))

theorem root_ib {p q : ℝ} (hp : tip.holds p) (hq : tiq.holds q)
    (sq : ∀ a : ℝ, 0 < a → ∃ w : ℝ, 0 ≤ w ∧ w^2 = a) (hh : rh p q = 0) :
    ∃ w l r, tiw.holds w ∧ til.holds l ∧ tir.holds r ∧ Roots4 p q w l r := by
  have a := ca_ib hp hq
  have hw := (cc_ib hp hq).divPos a (by decide +kernel)
  obtain ⟨w,hw1,hw2⟩ := sq _ (hw.pos (by decide +kernel))
  have wh := hw.sqrtBox hw1 hw2 tiw (by decide +kernel)
  have hd := dis_ib hp hq wh
  obtain ⟨d,hd1,hd2⟩ := sq _ (hd.pos (by decide +kernel))
  have dh := hd.sqrtBox hd1 hd2 tid (by decide +kernel)
  exact ⟨w,_,_,wh,((a.neg.add dh).divPos two_ib (by decide)).widen til (by decide +kernel),
    ((a.neg.sub dh).divPos two_ib (by decide)).widen tir (by decide +kernel),
    roots_main hh (a.pos (by decide +kernel)).ne' hw2 hd2⟩
end AGlob

/- Tbox -/
namespace AGlob
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

theorem row4_ib {a b c d : IB} {x y z t : ℝ} (ha : a.holds x) (hb : b.holds y)
    (hc : c.holds z) (hd : d.holds t) :
    RowsOK ![a,b,c,d] ![x,y,z,t] := by
  intro i
  fin_cases i
  · exact ha
  · exact hb
  · exact hc
  · exact hd

theorem frame_widen {T : Mat} {a : IM} (h : FrameOK a T) (b : IM)
    (hw : ∀ i j, (a i j).inside (b i j) = true) : FrameOK b T :=
  fun i j => (h i j).widen _ (hw i j)

def invv (l : IB) : IV :=
  ![((((l.mul l).mul l).add ((te3.mul l).mul l)).add (te2.mul l)).add te1,
    (tiD.mul (l.add iee)).mul (l.add iff), (tiD.mul iee).mul (l.add iff),
    (tiD.mul iff).mul (l.add iee)]
def tpR : IV :=
  ![te1.sub (te3.mul (tiw.mul tiw)),tiD.mul ((iee.mul iff).sub (tiw.mul tiw)),
    (tiD.mul iee).mul iff,(tiD.mul iff).mul iee]
def tpI : IV :=
  ![(te2.sub (tiw.mul tiw)).mul tiw,(tiD.mul (iee.add iff)).mul tiw,
    (tiD.mul iee).mul tiw,(tiD.mul iff).mul tiw]
def tden := ((tpR 0).mul (tpR 0)).add ((tpI 0).mul (tpI 0))

theorem vv_ib {p q l : ℝ} {a : IB} (hp : tip.holds p) (hq : tiq.holds q)
    (hl : a.holds l) : RowsOK (invv a) (vv p q l) :=
  row4_ib (((((hl.mul hl).mul hl).add (((e3_ib hq).mul hl).mul hl)).add
    ((e2_ib hp hq).mul hl)).add (e1_ib hp hq))
    (((dd_ib.add hq).mul (hl.add ee_ib)).mul (hl.add ff_ib))
    (((dd_ib.add hq).mul ee_ib).mul (hl.add ff_ib))
    (((dd_ib.add hq).mul ff_ib).mul (hl.add ee_ib))
theorem vr_ib {p q w : ℝ} (hp : tip.holds p) (hq : tiq.holds q) (hw : tiw.holds w) :
    RowsOK tpR (vr p q w) :=
  row4_ib ((e1_ib hp hq).sub ((e3_ib hq).mul (hw.mul hw)))
    ((dd_ib.add hq).mul ((ee_ib.mul ff_ib).sub (hw.mul hw)))
    (((dd_ib.add hq).mul ee_ib).mul ff_ib) (((dd_ib.add hq).mul ff_ib).mul ee_ib)
theorem vi_ib {p q w : ℝ} (hp : tip.holds p) (hq : tiq.holds q) (hw : tiw.holds w) :
    RowsOK tpI (vi p q w) :=
  row4_ib (((e2_ib hp hq).sub (hw.mul hw)).mul hw)
    (((dd_ib.add hq).mul (ee_ib.add ff_ib)).mul hw)
    (((dd_ib.add hq).mul ee_ib).mul hw) (((dd_ib.add hq).mul ff_ib).mul hw)
theorem den_ib {p q w : ℝ} (hp : tip.holds p) (hq : tiq.holds q) (hw : tiw.holds w) :
    tden.holds (den4 (vr p q w) (vi p q w)) := by
  have a := vr_ib hp hq hw 0
  have b := vi_ib hp hq hw 0
  exact (a.mul a).add (b.mul b)
def ftL : IB := smallInt 37500000000
def ftR : IB := smallInt 43750000000
theorem ftL_ib : ftL.holds (3/8) := by norm_num [ftL,IB.holds,IB.point,baseS,smallInt]
theorem ftR_ib : ftR.holds (7/16) := by norm_num [ftR,IB.holds,IB.point,baseS,smallInt]

def tRaw : IM := fun i =>
  ![(((tpR i).mul (tpR 0)).add ((tpI i).mul (tpI 0))).divPos tden,
    (((tpI i).mul (tpR 0)).sub ((tpR i).mul (tpI 0))).divPos tden,
    (ftL.divPos (invv til 1).neg).neg.mul (invv til i),
    (ftR.divPos (invv tir 1)).mul (invv tir i)]

theorem traw_ib {p q w l r : ℝ} (hp : tip.holds p) (hq : tiq.holds q)
    (hw : tiw.holds w) (hl : til.holds l) (hr : tir.holds r) :
    FrameOK tRaw (makeT p q w l r) := by
  have a := vr_ib hp hq hw
  have b := vi_ib hp hq hw
  have c := vv_ib hp hq hl
  have d := vv_ib hp hq hr
  have e := den_ib hp hq hw
  intro i
  exact row4_ib ((((a i).mul (a 0)).add ((b i).mul (b 0))).divPos e (by decide +kernel))
    ((((b i).mul (a 0)).sub ((a i).mul (b 0))).divPos e (by decide +kernel))
    ((ftL_ib.divNeg (c 1) (by decide +kernel)).mul (c i))
    ((ftR_ib.divPos (d 1) (by decide +kernel)).mul (d i))

def tT0 : IV := ![⟨999999999999999999949999,1000000000000000000050001⟩, ⟨-50001,50001⟩, ⟨-348855546429036842885074,-348855546429036842785073⟩, ⟨-3458279410581500026475,-3458279410581499926474⟩]
def tT1 : IV := ![⟨1340576776621985375693985,1340576776621985375793986⟩, ⟨-2000193812313986047860227,-2000193812313986047760226⟩, ⟨374999999999999999950000,375000000000000000050000⟩, ⟨437499999999999999950000,437500000000000000050000⟩]
def tT2 : IV := ![⟨-363017077222238810204934,-363017077222238810104933⟩, ⟨-1617964335391201130714404,-1617964335391201130614403⟩, ⟨-699196252838021243142119,-699196252838021243042118⟩, ⟨-49845534480539794442806,-49845534480539794342805⟩]
def tT3 : IV := ![⟨994557854199315900382204,994557854199315900482205⟩, ⟨-2159549215957546665671386,-2159549215957546665571385⟩, ⟨489421352427928548809878,489421352427928548909879⟩, ⟨-896847422034458274492608,-896847422034458274392607⟩]
def tT : IM := ![tT0, tT1, tT2, tT3]
theorem tightT_ib {p q w l r : ℝ} (hp : tip.holds p) (hq : tiq.holds q)
    (hw : tiw.holds w) (hl : til.holds l) (hr : tir.holds r) :
    FrameOK tT (makeT p q w l r) :=
  frame_widen (traw_ib hp hq hw hl hr) tT
    (by intro i j; fin_cases i <;> fin_cases j <;> decide +kernel)

theorem T_ib {T : Mat} (ht : FrameOK tT T) : FrameOK boxT T :=
  frame_widen ht boxT (by intro i j; fin_cases i <;> fin_cases j <;> decide +kernel)
end AGlob

/- Inv4 -/
namespace AGlob
set_option maxHeartbeats 6000000

abbrev Pt3 := Fin 3 → ℝ
noncomputable def dot3 (a b : Pt3) := a 0*b 0+a 1*b 1+a 2*b 2
noncomputable def cr3 (a b : Pt3) : Pt3 :=
  ![a 1*b 2-a 2*b 1,a 2*b 0-a 0*b 2,a 0*b 1-a 1*b 0]
noncomputable def de3 (b c d : Pt3) := dot3 (cr3 c d) b
noncomputable def image3 (b c d x : Pt3) : Pt3 :=
  fun i => b i*x 0+c i*x 1+d i*x 2
noncomputable def solve3 (b c d y : Pt3) : Pt3 :=
  ![dot3 (cr3 c d) y/de3 b c d,
    dot3 (cr3 d b) y/de3 b c d,
    dot3 (cr3 b c) y/de3 b c d]

theorem solve_image {b c d : Pt3} (h : de3 b c d ≠ 0) (x : Pt3) :
    solve3 b c d (image3 b c d x) = x := by
  funext i
  fin_cases i <;> simp [solve3] <;> apply (div_eq_iff h).mpr <;>
    simp [de3,dot3,cr3,image3] <;> ring
theorem image_solve {b c d : Pt3} (h : de3 b c d ≠ 0) (y : Pt3) :
    image3 b c d (solve3 b c d y) = y := by
  funext i
  simp [image3,solve3]
  field_simp
  fin_cases i <;> simp [de3,dot3,cr3] <;> ring

noncomputable def tail3 (x : Pt) : Pt3 := ![x 1,x 2,x 3]
noncomputable def ta (T : Mat) : Pt3 := ![T 1 0,T 2 0,T 3 0]
noncomputable def tb (T : Mat) : Pt3 := ![T 1 1,T 2 1,T 3 1]
noncomputable def tc (T : Mat) : Pt3 := ![T 1 2-T 1 0*T 0 2,T 2 2-T 2 0*T 0 2,T 3 2-T 3 0*T 0 2]
noncomputable def td (T : Mat) : Pt3 := ![T 1 3-T 1 0*T 0 3,T 2 3-T 2 0*T 0 3,T 3 3-T 3 0*T 0 3]
noncomputable def dt (T : Mat) := de3 (tb T) (tc T) (td T)
noncomputable def trired (T : Mat) (y : Pt) : Pt3 := fun i => tail3 y i-ta T i*y 0
noncomputable def rowInv (T : Mat) (z : Pt3) : Pt :=
  ![-dot3 (ta T) z/dt T,z 0/dt T,z 1/dt T,z 2/dt T]
noncomputable def irow1 (T : Mat) := rowInv T (cr3 (tc T) (td T))
noncomputable def irow2 (T : Mat) := rowInv T (cr3 (td T) (tb T))
noncomputable def irow3 (T : Mat) := rowInv T (cr3 (tb T) (tc T))
noncomputable def inv4 (T : Mat) : Mat :=
  ![fun i => (![1,0,0,0] : Pt) i - T 0 2*irow2 T i - T 0 3*irow3 T i,
    irow1 T,irow2 T,irow3 T]

theorem lin_inv (T : Mat) (z : Pt3) (y : Pt) :
    lin (rowInv T z) y = dot3 z (trired T y)/dt T := by
  simp [lin,rowInv,dot3,trired,tail3]
  ring
theorem inv_tail (T : Mat) (y : Pt) :
    tail3 (mv (inv4 T) y) = solve3 (tb T) (tc T) (td T) (trired T y) := by
  funext i
  fin_cases i
  · exact lin_inv T (cr3 (tc T) (td T)) y
  · exact lin_inv T (cr3 (td T) (tb T)) y
  · exact lin_inv T (cr3 (tb T) (tc T)) y
theorem aux_first (a b : ℝ) (u v y : Pt) :
    lin (fun i => (![1,0,0,0] : Pt) i - a*u i - b*v i) y =
      y 0 - a * lin u y - b * lin v y := by
  simp [lin]
  ring
theorem inv_first (T : Mat) (y : Pt) :
    mv (inv4 T) y 0 = y 0 - T 0 2 * mv (inv4 T) y 2 - T 0 3 * mv (inv4 T) y 3 := by
  exact aux_first (T 0 2) (T 0 3) (irow2 T) (irow3 T) y
theorem T_first {T : Mat} (h : T 0 0 = 1) (k : T 0 1 = 0) (x : Pt) :
    mv T x 0 = x 0+T 0 2*x 2+T 0 3*x 3 := by
  simp [mv,lin,h,k,add_assoc]
theorem T_red {T : Mat} (h : T 0 0 = 1) (k : T 0 1 = 0) (x : Pt) :
    trired T (mv T x) = image3 (tb T) (tc T) (td T) (tail3 x) := by
  funext i
  unfold trired
  rw [T_first h k]
  fin_cases i <;> simp [ta,tb,tc,td,image3,tail3,mv,lin] <;> ring
theorem inv_ST {T : Mat} (h : T 0 0 = 1) (k : T 0 1 = 0) (d : dt T ≠ 0) (x : Pt) :
    mv (inv4 T) (mv T x) = x := by
  have e := inv_tail T (mv T x)
  rw [T_red h k,solve_image d] at e
  have a : mv (inv4 T) (mv T x) 1 = x 1 := congrFun e 0
  have b : mv (inv4 T) (mv T x) 2 = x 2 := congrFun e 1
  have c : mv (inv4 T) (mv T x) 3 = x 3 := congrFun e 2
  funext i
  fin_cases i
  · change mv (inv4 T) (mv T x) 0 = x 0
    rw [inv_first,T_first h k,b,c]
    ring
  · exact a
  · exact b
  · exact c
theorem inv_TS {T : Mat} (h : T 0 0 = 1) (k : T 0 1 = 0) (d : dt T ≠ 0) (y : Pt) :
    mv T (mv (inv4 T) y) = y := by
  have e := T_red h k (mv (inv4 T) y)
  rw [inv_tail,image_solve d] at e
  have a : mv T (mv (inv4 T) y) 0 = y 0 := by
    rw [T_first h k,inv_first,add_assoc, ← sub_add_eq_sub_sub,sub_add_cancel]
  have b : tail3 (mv T (mv (inv4 T) y)) = tail3 y := by
    funext j
    have r := congrFun e j
    unfold trired at r
    rw [a] at r
    exact sub_left_inj.mp r
  funext i
  fin_cases i
  · exact a
  · exact congrFun b 0
  · exact congrFun b 1
  · exact congrFun b 2
end AGlob

/- Sbox -/
namespace AGlob
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
abbrev IV3 := Fin 3 → IB
def Covers3 (a : IV3) (x : Pt3) := ∀ i, (a i).holds (x i)
def ibDot (a b : IV3) :=
  (((a 0).mul (b 0)).add ((a 1).mul (b 1))).add ((a 2).mul (b 2))
def ibCr (a b : IV3) : IV3 :=
  ![((a 1).mul (b 2)).sub ((a 2).mul (b 1)),((a 2).mul (b 0)).sub ((a 0).mul (b 2)),
    ((a 0).mul (b 1)).sub ((a 1).mul (b 0))]
theorem row3_ib {a b c : IB} {x y z : ℝ} (ha : a.holds x) (hb : b.holds y)
    (hc : c.holds z) : Covers3 ![a,b,c] ![x,y,z] := by
  intro i
  fin_cases i
  · exact ha
  · exact hb
  · exact hc
theorem Covers3.dot {a b : IV3} {x y : Pt3} (ha : Covers3 a x) (hb : Covers3 b y) :
    (ibDot a b).holds (dot3 x y) :=
  (((ha 0).mul (hb 0)).add ((ha 1).mul (hb 1))).add ((ha 2).mul (hb 2))
theorem Covers3.cr {a b : IV3} {x y : Pt3} (ha : Covers3 a x) (hb : Covers3 b y) :
    Covers3 (ibCr a b) (cr3 x y) :=
  row3_ib (((ha 1).mul (hb 2)).sub ((ha 2).mul (hb 1)))
    (((ha 2).mul (hb 0)).sub ((ha 0).mul (hb 2)))
    (((ha 0).mul (hb 1)).sub ((ha 1).mul (hb 0)))

def ita : IV3 := ![tT 1 0,tT 2 0,tT 3 0]
def itb : IV3 := ![tT 1 1,tT 2 1,tT 3 1]
def itj (j : Fin 4) : IV3 := ![(tT 1 j).sub ((tT 1 0).mul (tT 0 j)),
  (tT 2 j).sub ((tT 2 0).mul (tT 0 j)),(tT 3 j).sub ((tT 3 0).mul (tT 0 j))]
def idt := ibDot (ibCr (itj 2) (itj 3)) itb

theorem ita_ib {T : Mat} (h : FrameOK tT T) : Covers3 ita (ta T) :=
  row3_ib (h 1 0) (h 2 0) (h 3 0)
theorem itb_ib {T : Mat} (h : FrameOK tT T) : Covers3 itb (tb T) :=
  row3_ib (h 1 1) (h 2 1) (h 3 1)
theorem itc_ib {T : Mat} (h : FrameOK tT T) : Covers3 (itj 2) (tc T) :=
  row3_ib ((h 1 2).sub ((h 1 0).mul (h 0 2))) ((h 2 2).sub ((h 2 0).mul (h 0 2)))
    ((h 3 2).sub ((h 3 0).mul (h 0 2)))
theorem itd_ib {T : Mat} (h : FrameOK tT T) : Covers3 (itj 3) (td T) :=
  row3_ib ((h 1 3).sub ((h 1 0).mul (h 0 3))) ((h 2 3).sub ((h 2 0).mul (h 0 3)))
    ((h 3 3).sub ((h 3 0).mul (h 0 3)))
theorem idt_ib {T : Mat} (h : FrameOK tT T) : idt.holds (dt T) :=
  ((itc_ib h).cr (itd_ib h)).dot (itb_ib h)
theorem det_ne {T : Mat} (h : FrameOK tT T) : dt T ≠ 0 :=
  (neg_pos.mp ((idt_ib h).neg.pos (by decide +kernel))).ne

def fracN (a : IB) := (a.divPos idt.neg).neg
def trow (a : IV3) : IV :=
  ![fracN (ibDot ita a).neg,fracN (a 0),fracN (a 1),fracN (a 2)]
def trow1 := trow (ibCr (itj 2) (itj 3))
def trow2 := trow (ibCr (itj 3) itb)
def trow3 := trow (ibCr itb (itj 2))
def unitX : IV := ![IB.num 1,IB.num 0,IB.num 0,IB.num 0]
def trow0 : IV := fun i =>
  ((unitX i).sub ((tT 0 2).mul (trow2 i))).sub ((tT 0 3).mul (trow3 i))
def tRows : IM := ![trow0,trow1,trow2,trow3]
theorem trow_ib {T : Mat} (ht : FrameOK tT T) {a : IV3} {x : Pt3}
    (h : Covers3 a x) : RowsOK (trow a) (rowInv T x) := by
  have hn : 0 < idt.neg.l := by decide +kernel
  exact row4_ib (((ita_ib ht).dot h).neg.divNeg (idt_ib ht) hn)
    ((h 0).divNeg (idt_ib ht) hn) ((h 1).divNeg (idt_ib ht) hn) ((h 2).divNeg (idt_ib ht) hn)
theorem trows_ib {T : Mat} (ht : FrameOK tT T) : FrameOK tRows (inv4 T) := by
  have a := trow_ib ht ((itc_ib ht).cr (itd_ib ht))
  have b := trow_ib ht ((itd_ib ht).cr (itb_ib ht))
  have c := trow_ib ht ((itb_ib ht).cr (itc_ib ht))
  have zn : (IB.num 0).holds 0 := by simpa using IB.holds.num 0
  have d : RowsOK unitX ![1,0,0,0] := row4_ib one_ib zn zn zn
  intro i
  fin_cases i
  · intro j
    exact ((d j).sub ((ht 0 2).mul (b j))).sub ((ht 0 3).mul (c j))
  · exact a
  · exact b
  · exact c
theorem S_ib {T : Mat} (ht : FrameOK tT T) : FrameOK boxS (inv4 T) :=
  frame_widen (trows_ib ht) boxS (by intro i j; fin_cases i <;> fin_cases j <;> decide +kernel)

theorem construct_frame {B : ℝ} (hb : iB.holds B) (h : rh (pw B) (qw B) = 0)
    (sq : ∀ a : ℝ, 0 < a → ∃ w : ℝ, 0 ≤ w ∧ w^2 = a) :
    ∃ A : Basis4, A.B = B ∧ Exact4 A := by
  obtain ⟨hp,hq⟩ := tight_pq hb
  obtain ⟨w,l,r,hw,hl,hr,roots⟩ := root_ib hp hq sq h
  let T := makeT (pw B) (qw B) w l r
  have ht : FrameOK tT T := tightT_ib hp hq hw hl hr
  have a : T 0 0 = 1 := makeT00 ((den_ib hp hq hw).pos (by decide +kernel)).ne'
  have b : T 0 1 = 0 := makeT01 _ _ _ _ _
  exact ⟨⟨B,w,l,r,T,inv4 T⟩,rfl,
    ⟨⟨hb,hw.widen iw (by decide),hl.widen islow (by decide),hr.widen ifast (by decide),
      T_ib ht,S_ib ht⟩,a,b,inv_ST a b (det_ne ht),inv_TS a b (det_ne ht),conjugate4 roots⟩⟩
end AGlob

/- Scale -/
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

/- YPoly -/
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

/- Branch -/
namespace AGlob
set_option maxHeartbeats 1500000

theorem lw_mono {a b : ℝ} (ha : 0 ≤ a) (h : a ≤ b) : lw a ≤ lw b :=
  add_le_add (add_le_add le_rfl (mul_le_mul_of_nonneg_left h
    (mul_pos gg_pos (add_pos zero_lt_one kk_pos)).le)) (mul_le_mul h h ha (ha.trans h))
theorem nw_pos {b : ℝ} (hb : 0 ≤ b) (h : b < 1) : 0 < nw b :=
  div_pos (mul_pos (mul_pos (mul_pos ff_pos mm_pos) (gd_pos h.le)) (sub_pos.mpr h)) (lw_pos hb)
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
theorem ell_mono {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ 1) : ell a ≤ ell b := by
  rcases hab.eq_or_lt with rfl|hs
  · exact le_rfl
  rw [ell_n ha,ell_n (ha.trans hab)]
  exact sub_le_sub_left (div_le_div_of_nonneg_right (nw_anti ha hs hb).le ff_pos.le) _
theorem ell_le {b : ℝ} (hb : 0 ≤ b) (hb' : b ≤ 1) : ell b ≤ 1 := by
  apply (ell_mono hb hb' le_rfl).trans
  rw [ell_n zero_le_one,nw_one]
  simp
theorem aw_mono {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ 1) : aw a ≤ aw b := by
  have c := add_pos (mul_pos dd_pos (add_pos zero_lt_one kk_pos)) zero_lt_one
  exact div_le_div₀ (cw_pos (ha.trans hab)).le
    (add_le_add le_rfl (mul_le_mul_of_nonneg_left hab c.le)) (gd_pos hb)
    (sub_le_sub_left (mul_le_mul_of_nonneg_left hab dd_pos.le) _)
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
theorem in_iB {B : ℝ} (h : blo ≤ B) (k : B ≤ bhi) : iB.holds B := by
  unfold blo at h
  unfold bhi at k
  norm_num [iB,IB.holds,baseS]
  constructor <;> linarith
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

/- Threshold -/
namespace AGlob
set_option maxHeartbeats 3000000
open Set

theorem y_cont : Continuous yRH := by
  have E : yRH = yPoly := funext y_id
  rw [E]
  unfold yPoly
  fun_prop

theorem threshold_exists : ∃ A : Basis4, Exact4 A ∧ rh (pw A.B) (qw A.B) = 0 ∧
    819194611143281390411/1000000000000000000000000 < nw A.B ∧
    nw A.B < 819194611143281390412/1000000000000000000000000 := by
  have ha : 0 < blo := by norm_num [blo]
  have e : blo ≤ bhi := by norm_num [blo,bhi]
  have hy : ContinuousOn yb (Icc blo bhi) :=
    (continuousOn_id.inv₀ (fun _ hx => (lt_of_lt_of_le ha hx.1).ne')).sub continuousOn_const
  have ht : ContinuousOn (fun b => yRH (yb b)) (Icc blo bhi) := y_cont.comp_continuousOn hy
  obtain ⟨B,hB,hz⟩ := intermediate_value_Icc' e ht
    (show (0:ℝ) ∈ Icc (yRH (yb bhi)) (yRH (yb blo)) from ⟨yhi_sign.le,ylo_sign.le⟩)
  have he := (y_zero (ha.trans_le hB.1)).mp hz
  obtain ⟨A,rfl,ha⟩ := construct_frame (in_iB hB.1 hB.2) he
    (fun a h => ⟨√a, Real.sqrt_nonneg _, Real.sq_sqrt h.le⟩)
  exact ⟨A,ha,he,n0_box hB.1 hB.2⟩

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

/- SeriesA -/
namespace AGlob
open Finset
set_option maxHeartbeats 1500000

abbrev Seq4 := ℕ → ℝ
def Positive4 (a : Seq4) := ∀ j, 0 ≤ a j
noncomputable def pv (w : Seq4) (n : ℕ) (x : ℝ) :=
  ∑ j ∈ range (n+1), w j*x^j
noncomputable def seqD (w : Seq4) : Seq4 := fun j => (j:ℝ)*w j
noncomputable def pdv (w : Seq4) := pv (seqD w)
noncomputable def cnv (w z : Seq4) (i : ℕ) :=
  ∑ j ∈ range (i+1), (j:ℝ)*w j*z (i-j)

theorem pos_d {a : Seq4} (ha : Positive4 a) : Positive4 (seqD a) :=
  fun i => mul_nonneg (Nat.cast_nonneg _) (ha i)
theorem pv_nn {a : Seq4} (ha : Positive4 a) (n : ℕ) {x : ℝ} (hx : 0 ≤ x) :
    0 ≤ pv a n x :=
  sum_nonneg (fun i _ => mul_nonneg (ha i) (pow_nonneg hx i))
theorem pv_inc {a : Seq4} (ha : Positive4 a) (n : ℕ) {x y : ℝ}
    (hx : 0 ≤ x) (hxy : x ≤ y) : pv a n x ≤ pv a n y :=
  sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hx hxy i) (ha i))
theorem pv_mono {a : Seq4} (ha : Positive4 a) (n : ℕ) {x : ℝ} (hx : 0 ≤ x) :
    pv a n x ≤ pv a (n+1) x := by
  unfold pv
  rw [sum_range_succ _ (n+1)]
  exact le_add_of_nonneg_right (mul_nonneg (ha _) (pow_nonneg hx _))

theorem cnv_le {w z : Seq4} (hw : Positive4 w) (hz : Positive4 z)
    (n : ℕ) {x : ℝ} (hx : 0 ≤ x) :
    pv (cnv w z) (n+1) x ≤ pdv w (n+1) x * pv z n x := by
  let f (i : ℕ) := (i:ℝ)*w i*x^i
  let g (i : ℕ) := z i*x^i
  have E (i : ℕ) : cnv w z i * x^i = ∑ j ∈ range (i+1), f j*g (i-j) := by
    unfold cnv
    rw [sum_mul]
    apply sum_congr rfl
    intro j hj
    have hji := Nat.le_of_lt_succ (mem_range.mp hj)
    have h : x^j * x^(i-j) = x^i := by rw [← pow_add,Nat.add_sub_of_le hji]
    unfold f g
    linear_combination -((j:ℝ)*w j*z (i-j)) * h
  change (∑ i ∈ range (n+2), cnv w z i*x^i) ≤
    (∑ i ∈ range (n+2), f i) * ∑ i ∈ range (n+1), g i
  simp_rw [E]
  rw [sum_range_diag_flip (n+2) (fun i j => f i*g j),sum_mul]
  apply sum_le_sum
  intro i _
  by_cases he : i = 0
  · simp [he,f]
  rw [← mul_sum]
  apply mul_le_mul_of_nonneg_left _ (mul_nonneg (mul_nonneg (Nat.cast_nonneg _) (hw i))
    (pow_nonneg hx _))
  exact sum_le_sum_of_subset_of_nonneg (range_mono (by omega))
    (fun j _ _ => mul_nonneg (hz j) (pow_nonneg hx _))

theorem pv_zero (w : Seq4) (x : ℝ) : pv w 0 x = w 0 := by simp [pv]
theorem pdv_zero (w : Seq4) (x : ℝ) : pdv w 0 x = 0 := by simp [pdv,pv,seqD]
theorem pv_shift (w : Seq4) (n : ℕ) (x : ℝ) :
    pv w (n+1) x = x*pv (fun i => w (i+1)) n x + w 0 := by
  unfold pv
  rw [sum_range_succ' _ (n+1),mul_sum,pow_zero,mul_one]
  congr 1
  apply sum_congr rfl
  intro j _
  rw [pow_succ]
  ring

theorem pv_distrib (w z : Seq4) (n : ℕ) (x a b : ℝ) :
    pv (fun i => a*w i+b*z i) n x = a*pv w n x+b*pv z n x := by
  unfold pv
  rw [mul_sum,mul_sum,← sum_add_distrib]
  apply sum_congr rfl
  intro j _
  ring

theorem pv_step {w z : Seq4} (hw : Positive4 w) (hz : Positive4 z)
    (u : Seq4) {a l q : ℝ} (hq : 0 ≤ q) {n : ℕ}
    (h : ∀ i, i ≤ n → (a+(↑(i+1 : ℕ):ℝ)*l)*w (i+1) ≤ u i+q*cnv w z (i+1))
    {x : ℝ} (hx : 0 ≤ x) :
    a * pv w (n+1) x + l * pdv w (n+1) x ≤
    a * w 0 + x * pv u n x + q * (pdv w (n+1) x * pv z n x) := by
  have k : pv (fun j => a*w (j+1)+l*seqD w (j+1)) n x ≤
      pv (fun i => 1*u i + q*cnv w z (i+1)) n x := by
    apply sum_le_sum
    intro j hj
    apply mul_le_mul_of_nonneg_right _ (pow_nonneg hx _)
    unfold seqD
    linear_combination h j (Nat.le_of_lt_succ (mem_range.mp hj))
  rw [pv_distrib (fun i => w (i+1)) (fun i => seqD w (i+1)),pv_distrib u
    (fun i => cnv w z (i+1))] at k
  have low := mul_le_mul_of_nonneg_left k hx
  have high := mul_le_mul_of_nonneg_left (cnv_le hw hz n hx) hq
  have ha := pv_shift w n x
  have hb := pv_shift (seqD w) n x
  have hc := pv_shift (cnv w z) n x
  have hz0 : seqD w 0 = 0 := by simp [seqD]
  have hw0 : cnv w z 0 = 0 := by simp [cnv]
  rw [hz0] at hb
  rw [hw0] at hc
  unfold pdv at high ⊢
  linear_combination low + high + a*ha + l*hb - q*hc
end AGlob

/- Barrier -/
namespace AGlob
set_option maxHeartbeats 1500000
noncomputable def cap : ℝ := 17/10
theorem cap_pos : 0 < cap := by norm_num [cap]
theorem one_lt_cap : 1 < cap := by norm_num [cap]

structure Bar where
  n : ℕ
  h : Seq4
  z : Seq4
  r : Seq4
  q : ℝ
  p : ℝ
  l : ℝ
  c : ℝ
  v : ℝ

def StreamOK (t : Bar) (u : Seq4) (a : ℝ) :=
  u 0 = 0 ∧ Positive4 u ∧
  ∀ i, i < t.n → (a+(↑(i+1 : ℕ):ℝ)*t.l)*u (i+1) ≤
    a*t.h i + t.p*((i:ℝ)*u i) + t.q*cnv u t.z (i+1)
structure StepOK (t : Bar) : Prop where
  h0 : (dd+t.l)*t.h 0 ≤ t.c
  hnn : Positive4 t.h
  qnn : 0 ≤ t.q
  pnn : 0 ≤ t.p
  vnn : 0 ≤ t.v
  sz : StreamOK t t.z ee
  sr : StreamOK t t.r ff
  hh : ∀ i, i < t.n → (dd+t.l+(↑(i+1 : ℕ):ℝ)*t.l)*t.h (i+1) ≤
    t.v*t.r (i+1) + t.p*((↑(i+1 : ℕ):ℝ)*t.h i) + t.q*cnv t.h t.z (i+1)

noncomputable def zrhs (a b : ℝ) :=
  (gg*a*(53/25)*(1+ee)+(dd+1)*(1+(17/10)*b))*cap

structure BarOK (t : Bar) (b : ℝ) : Prop extends StepOK t where
  lowq : t.q ≤ qw b
  lowp : t.p ≤ pw b*cap
  highl : ell b ≤ t.l
  lowc : t.c ≤ (dd+qw b)*(1-b)*cap
  lowv : t.v ≤ (dd+qw b)*b*cap
  cut : 1+kk+mm < aw b*(cap-1)+pv t.z t.n 1
  zcut : zrhs (aw b) b < (dd-ee)*10 + 50*qw b

theorem filter_bound {t : Bar} (h : StepOK t) {u : Seq4} {a : ℝ} (s : StreamOK t u a)
    {n : ℕ} (hn : n < t.n) {x : ℝ} (hx : 0 ≤ x) :
    a * pv u (n+1) x + pdv u (n+1) x * (t.l-t.p*x-t.q*pv t.z n x) ≤
      a*x*pv t.h n x := by
  obtain ⟨hu,hw,he⟩ := s
  have r := pv_step hw h.sz.2.1 (fun i => a*t.h i+t.p*seqD u i)
    (a:=a) (l:=t.l) h.qnn (n:=n) (fun i hi => he i (lt_of_le_of_lt hi hn)) hx
  rw [pv_distrib t.h (seqD u),hu] at r
  have e := mul_le_mul_of_nonneg_left (pv_mono (pos_d hw) n hx) (mul_nonneg h.pnn hx)
  unfold pdv at r ⊢
  linear_combination r + e

theorem h_bound {t : Bar} (h : StepOK t)
    {n : ℕ} (hn : n < t.n) {x : ℝ} (hx : 0 ≤ x) :
    (dd+t.l-t.p*x)*pv t.h (n+1) x + pdv t.h (n+1) x*(t.l-t.p*x-t.q*pv t.z n x) ≤
      t.c+t.v*pv t.r (n+1) x := by
  have r := pv_step h.hnn h.sz.2.1
    (fun i => t.v*t.r (i+1)+t.p*((↑(i+1 : ℕ):ℝ)*t.h i))
    (a:=dd+t.l) (l:=t.l) h.qnn (n:=n)
    (fun i hi => h.hh i (lt_of_le_of_lt hi hn)) hx
  have f : (fun i => (↑(i+1 : ℕ):ℝ)*t.h i) =
      fun i => (1:ℝ)*t.h i+1*seqD t.h i := by
    funext j
    simp [seqD,add_mul,add_comm]
  rw [pv_distrib (fun i => t.r (i+1)) (fun i => (↑(i+1 : ℕ):ℝ)*t.h i),
    f,pv_distrib t.h (seqD t.h)] at r
  have e := pv_shift t.r n x
  rw [h.sr.1] at e
  have a := mul_le_mul_of_nonneg_left (pv_mono h.hnn n hx) (mul_nonneg h.pnn hx)
  have b := mul_le_mul_of_nonneg_left (pv_mono (pos_d h.hnn) n hx) (mul_nonneg h.pnn hx)
  unfold pdv at r ⊢
  linear_combination r + h.h0 + a + b - t.v*e
end AGlob

/- BInt -/
namespace AGlob
open Finset
set_option maxHeartbeats 1500000
def nb : ℕ := 10000000000
def nd : ℕ := 32258100000
def neA : ℕ := 11290300000
def nfA : ℕ := 74193500000
noncomputable def rn (a : ℕ) := (a:ℝ)/(nb:ℝ)
theorem nb_pos : 0 < (nb:ℝ) := by norm_num [nb]
theorem rn_nonneg (a : ℕ) : 0 ≤ rn a := div_nonneg (Nat.cast_nonneg _) nb_pos.le
theorem rn_zero : rn 0 = 0 := by simp [rn]
theorem rn_add (a b : ℕ) : rn (a+b) = rn a+rn b := by simp [rn,add_div]
theorem rn_d : rn nd = dd := by norm_num [rn,dd,nb,nd]
theorem rn_e : rn neA = ee := by norm_num [rn,ee,nb,neA]
theorem rn_f : rn nfA = ff := by norm_num [rn,ff,nb,nfA]

def atN (u : List ℕ) (i : ℕ) := u.getD i 0
noncomputable def nseq (u : List ℕ) : Seq4 := fun i => rn (atN u i)
theorem nseq_nn (u : List ℕ) : Positive4 (nseq u) := fun _ => rn_nonneg _
def nsum (f : ℕ → ℕ) : ℕ → ℕ
  | 0 => 0
  | n+1 => nsum f n+f n
theorem nsum_eq (f : ℕ → ℕ) (n : ℕ) :
    (nsum f n:ℝ) = ∑ j ∈ range n, (f j:ℝ) := by
  induction n with
  | zero => simp [nsum]
  | succ n ih => rw [nsum,Nat.cast_add,ih,sum_range_succ]

def nconv (w z : List ℕ) (i : ℕ) :=
  nsum (fun j => j * atN w j * atN z (i-j)) (i+1)
theorem nconv_eq (w z : List ℕ) (i : ℕ) :
    cnv (nseq w) (nseq z) i = (nconv w z i:ℝ)/ (nb:ℝ)^2 := by
  unfold nconv cnv
  rw [nsum_eq, div_eq_mul_inv,sum_mul]
  apply sum_congr rfl
  intro j _
  simp only [nseq,rn,Nat.cast_mul]
  ring

def nsAt (w : List ℕ) (n : ℕ) := nsum (atN w) (n+1)
theorem nsAt_eq (w : List ℕ) (n : ℕ) :
    pv (nseq w) n 1 = rn (nsAt w n) := by
  unfold pv rn nsAt
  rw [nsum_eq,div_eq_mul_inv,sum_mul]
  simp [nseq,rn, div_eq_mul_inv]

def checkRow (a l i v u x p j y q conv : ℕ) : Bool :=
  decide ((a+i*l)*v*nb ≤ (u*x+p*j*y)*nb+q*conv)
theorem row_good {a l i v u x p j y q conv : ℕ}
    (h : checkRow a l i v u x p j y q conv = true) :
    (rn a+i*rn l)*rn v ≤ rn u*rn x+rn p*((j:ℝ)*rn y)+rn q*((conv:ℝ)/(nb:ℝ)^2) := by
  simp only [checkRow,decide_eq_true_eq] at h
  have he : ((a:ℝ)+(i:ℝ)*l)*v*nb ≤ (u*(x:ℝ)+p*j*(y:ℝ))*nb+q*(conv:ℝ) := by
    exact_mod_cast h
  unfold rn
  have hb := nb_pos
  field_simp
  linarith only [he]
structure Tile where
  n : ℕ
  h : List ℕ
  z : List ℕ
  r : List ℕ
  q : ℕ
  p : ℕ
  l : ℕ
  c : ℕ
  v : ℕ
noncomputable def Tile.bar (t : Tile) : Bar :=
  ⟨t.n,nseq t.h,nseq t.z,nseq t.r,rn t.q,rn t.p,rn t.l,rn t.c,rn t.v⟩
def testFlow (t : Tile) (u : List ℕ) (a i : ℕ) : Bool :=
  checkRow a t.l (i+1) (atN u (i+1)) a (atN t.h i) t.p i (atN u i)
    t.q (nconv u t.z (i+1))
def testH (t : Tile) (i : ℕ) : Bool :=
  checkRow (nd+t.l) t.l (i+1) (atN t.h (i+1)) t.v (atN t.r (i+1))
    t.p (i+1) (atN t.h i) t.q (nconv t.h t.z (i+1))
def every4 (f : ℕ → Bool) : ℕ → Bool
  | 0 => true
  | n+1 => every4 f n && f n
theorem every4_ok {f : ℕ → Bool} {n : ℕ} (h : every4 f n = true) :
    ∀ i, i < n → f i = true := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [every4,Bool.and_eq_true] at h
    intro i hi
    rcases (Nat.lt_succ_iff.mp hi).eq_or_lt with rfl|e
    · exact h.2
    · exact ih h.1 i e

def checkTile (t : Tile) : Bool :=
  decide ((nd+t.l)*atN t.h 0 ≤ t.c*nb) &&
  (atN t.z 0 == 0) && (atN t.r 0 == 0) &&
  every4 (testFlow t t.z neA) t.n && every4 (testFlow t t.r nfA) t.n &&
  every4 (testH t) t.n

theorem testFlow_ok {t : Tile} {u : List ℕ} {a : ℕ} (hz : atN u 0 = 0)
    (h : every4 (testFlow t u a) t.n = true) : StreamOK t.bar (nseq u) (rn a) := by
  refine ⟨?_,nseq_nn _,?_⟩
  · unfold nseq
    rw [hz,rn_zero]
  · intro j hj
    have e := row_good (every4_ok h j hj)
    rw [← nconv_eq] at e
    exact e

theorem checkTile_ok {t : Tile} (h : checkTile t = true) : StepOK t.bar := by
  simp only [checkTile,Bool.and_eq_true,beq_iff_eq,decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨h0,hz⟩,hr⟩,hs⟩,hu⟩,hh⟩ := h
  refine ⟨?_,nseq_nn _,rn_nonneg _,rn_nonneg _,rn_nonneg _,?_,?_,?_⟩
  · change (dd+rn t.l)*rn (atN t.h 0) ≤ rn t.c
    rw [← rn_d,← rn_add]
    have e : (↑(nd+t.l : ℕ):ℝ)*atN t.h 0 ≤ (t.c:ℝ)*nb := by exact_mod_cast h0
    unfold rn
    have hb := nb_pos
    field_simp
    simpa only [mul_comm (nb:ℝ)] using e
  · rw [← rn_e]
    exact testFlow_ok hz hs
  · rw [← rn_f]
    exact testFlow_ok hr hu
  · intro i hi
    have e := row_good (every4_ok hh i hi)
    rw [← nconv_eq,rn_add,rn_d] at e
    exact e
end AGlob

/- BTile -/
namespace AGlob
set_option maxHeartbeats 1500000

noncomputable def lowerQ (a h : ℝ) :=
  a*(gg-dd*h)/(gg*mm+gg*(1+kk)*a+a*h)
theorem lowerQ_le {a b h : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) (hbh : b ≤ h) (hh : h ≤ 1) :
    lowerQ a h ≤ qw b := by
  have hb := ha.trans hab
  have he := mul_pos gg_pos mm_pos
  have ht := mul_pos gg_pos (add_pos zero_lt_one kk_pos)
  have hc := add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg he (mul_nonneg ht.le ha))
    (mul_nonneg ha (hb.trans hbh))
  unfold lowerQ qw
  rw [div_le_div_iff₀ hc (lw_pos hb)]
  have heq : a*lw b ≤ b*(gg*mm+gg*(1+kk)*a+a*h) := by
    unfold lw
    linear_combination (mul_le_mul_of_nonneg_left hab he.le) + (mul_le_mul_of_nonneg_left hbh (mul_nonneg ha hb))
  have d1 := mul_le_mul_of_nonneg_right heq (gd_pos hh).le
  have d2 := mul_le_mul_of_nonneg_left
    (sub_le_sub_left (mul_le_mul_of_nonneg_left hbh dd_pos.le) gg)
    (mul_nonneg hb hc.le)
  linarith only [d1,d2]

structure Fits (t : Tile) (a h : ℝ) (s : ℕ) : Prop where
  low : 0 ≤ a
  high : h ≤ 1
  qa : rn t.q ≤ lowerQ a h
  pa : rn t.p ≤ aw a*rn t.q*cap
  la : ell h ≤ rn t.l
  ca : rn t.c ≤ (dd+rn t.q)*(1-h)*cap
  va : rn t.v ≤ (dd+rn t.q)*a*cap
  xa : 1+kk+mm < aw a*(cap-1)+rn s
  za : zrhs (aw h) h < (dd-ee)*10 + 50*rn t.q

theorem zrhs_mono {a h : ℝ} (ha : 0 ≤ a) (hah : a ≤ h) (hh : h ≤ 1) :
    zrhs (aw a) a ≤ zrhs (aw h) h := by
  unfold zrhs
  apply mul_le_mul_of_nonneg_right _ cap_pos.le
  apply add_le_add
  · exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (aw_mono ha hah hh) gg_pos.le) (by norm_num))
      (add_pos zero_lt_one ee_pos).le
  · exact mul_le_mul_of_nonneg_left (add_le_add le_rfl
      (mul_le_mul_of_nonneg_left hah (by norm_num))) (add_pos dd_pos zero_lt_one).le

theorem fits_bar {t : Tile} {a b h : ℝ} {s : ℕ}
    (ht : checkTile t = true) (hs : nsAt t.z t.n = s)
    (hf : Fits t a h s) (h1 : a ≤ b) (h2 : b ≤ h) : BarOK t.bar b := by
  have hb := hf.low.trans h1
  have hb' := h2.trans hf.high
  have hq := hf.qa.trans (lowerQ_le hf.low h1 h2 hf.high)
  have hD : dd + rn t.q ≤ dd + qw b := add_le_add le_rfl hq
  have hDp := (add_pos_of_pos_of_nonneg dd_pos ((rn_nonneg _).trans hq)).le
  refine ⟨checkTile_ok ht,hq,?_,(ell_mono hb h2 hf.high).trans hf.la,?_,?_,?_,?_⟩
  · apply le_trans hf.pa
    rw [← aq_rel hb']
    exact mul_le_mul_of_nonneg_right
      (mul_le_mul (aw_mono hf.low h1 hb') hq (rn_nonneg _) (aw_pos hb hb').le) cap_pos.le
  · exact hf.ca.trans (mul_le_mul_of_nonneg_right
      (mul_le_mul hD (sub_le_sub_left h2 1) (sub_nonneg.mpr hf.high) hDp) cap_pos.le)
  · exact hf.va.trans (mul_le_mul_of_nonneg_right (mul_le_mul hD h1 hf.low hDp) cap_pos.le)
  · change 1+kk+mm < aw b*(cap-1)+pv (nseq t.z) t.n 1
    rw [nsAt_eq,hs]
    exact lt_of_lt_of_le hf.xa (add_le_add
      (mul_le_mul_of_nonneg_right (aw_mono hf.low h1 hb') (sub_nonneg.mpr one_lt_cap.le)) le_rfl)
  · exact lt_of_le_of_lt (zrhs_mono hb h2 hf.high) (lt_of_lt_of_le hf.za
      (add_le_add le_rfl (mul_le_mul_of_nonneg_left hq (by norm_num))))
end AGlob

/- TileData -/
namespace AGlob
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def tile0 : Tile := ⟨1,
  [14690302444, 0],
  [0, 10162209486],
  [0, 13757466488],
  0,0,5030749266,54778447353,0⟩
theorem tile0_ok : checkTile tile0 = true := by decide +kernel
theorem tile0_sum : nsAt tile0.z tile0.n = 10162209486 := by decide +kernel
theorem tile0_fit : Fits tile0 (0/10000) (11/10000) 10162209486 := by
  constructor <;> norm_num [tile0,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile1 : Tile := ⟨5,
  [15045629994, 19914235, 2084824, 542412, 200896, 89065],
  [0, 8261428674, 1153769568, 366823589, 153171352, 73383703],
  [0, 13374327210, 612885019, 126949383, 42948169, 18215879],
  5003879977,5300042,9271479688,62483868983,69679902⟩
theorem tile1_ok : checkTile tile1 = true := by decide +kernel
theorem tile1_sum : nsAt tile1.z tile1.n = 10008576886 := by decide +kernel
theorem tile1_fit : Fits tile1 (11/10000) (136/10000) 10008576886 := by
  constructor <;> norm_num [tile1,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile2 : Tile := ⟨5,
  [13338097558, 231129086, 38122280, 14632132, 7884415, 5058940],
  [0, 7087538754, 1500455166, 690106490, 415814755, 287112924],
  [0, 11759883072, 961718343, 290054933, 141105466, 85930382],
  8703710278,69083973,9957008563,56306923644,947037053⟩
theorem tile2_ok : checkTile tile2 = true := by decide +kernel
theorem tile2_sum : nsAt tile2.z tile2.n = 9981028089 := by decide +kernel
theorem tile2_fit : Fits tile2 (136/10000) (1914/10000) 9981028089 := by
  constructor <;> norm_num [tile2,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile3 : Tile := ⟨5,
  [10365940972, 2528955224, 824011465, 391933127, 239151606, 168864817],
  [0, 5501263780, 1934770896, 996735254, 647512067, 479141836],
  [0, 9136491624, 2555745035, 1020929781, 556714816, 366939393],
  8783151453,971244339,9983826822,43787732000,13354002397⟩
theorem tile3_ok : checkTile tile3 = true := by decide +kernel
theorem tile3_sum : nsAt tile3.z tile3.n = 9559423833 := by decide +kernel
theorem tile3_fit : Fits tile3 (1914/10000) (3724/10000) 9559423833 := by
  constructor <;> norm_num [tile3,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile4 : Tile := ⟨6,
  [7703411021, 3616868810, 1750403350, 983959244, 645828951, 475593511, 378847787],
  [0, 4086696286, 1996420363, 1155192597, 780563902, 588892138, 478287105],
  [0, 6789100433, 3230425440, 1683028086, 1024740384, 713867980, 547002933],
  8338241714,1878016189,9991883789,32546899078,25700732012⟩
theorem tile4_ok : checkTile tile4 = true := by decide +kernel
theorem tile4_sum : nsAt tile4.z tile4.n = 9086052391 := by decide +kernel
theorem tile4_fit : Fits tile4 (3724/10000) (5284/10000) 9086052391 := by
  constructor <;> norm_num [tile4,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile5 : Tile := ⟨7,
  [5712037354, 3775133457, 2355847567, 1530701683, 1077886152, 822709967, 669958016, 572647785],
  [0, 3029783652, 1855410613, 1210730424, 862097986, 665682270, 547637727, 472122068],
  [0, 5033879668, 3245817467, 2066504231, 1397991728, 1025812937, 809353830, 675419715],
  7994859682,2665996060,9995251294,24135272095,36158428623⟩
theorem tile5_ok : checkTile tile5 = true := by decide +kernel
theorem tile5_sum : nsAt tile5.z tile5.n = 8643464740 := by decide +kernel
theorem tile5_fit : Fits tile5 (5284/10000) (6473/10000) 8643464740 := by
  constructor <;> norm_num [tile5,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile6 : Tile := ⟨8,
  [4369731912, 3519829854, 2581078642, 1868689964, 1398210322, 1100280474, 910108359, 785017787, 699918755],
  [0, 2317622915, 1646554976, 1182831725, 886480280, 700916066, 582811969, 505131685, 452269971],
  [0, 3850865433, 2980304302, 2175896693, 1602289131, 1230119353, 993120149, 839334528, 736287451],
  7761579842,3280020661,9996848944,18464279885,44038055894⟩
theorem tile6_ok : checkTile tile6 = true := by decide +kernel
theorem tile6_sum : nsAt tile6.z tile6.n = 8274619587 := by decide +kernel
theorem tile6_fit : Fits tile6 (6473/10000) (7286/10000) 8274619587 := by
  constructor <;> norm_num [tile6,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile7 : Tile := ⟨10,
  [3429753733, 3098402916, 2502073466, 1938697761, 1507227327, 1204379044, 997512429, 855434391, 755817805, 684270161, 631809180],
  [0, 1818999580, 1413704701, 1079756519, 836260726, 668681025, 555087420, 477270131, 422742033, 383582680, 354878721],
  [0, 3022468993, 2603767373, 2067025961, 1606479276, 1267054753, 1031419765, 869793076, 757503371, 677720133, 619744415],
  7597563457,3701553707,9997747005,14492714902,49366021871⟩
theorem tile7_ok : checkTile tile7 = true := by decide +kernel
theorem tile7_sum : nsAt tile7.z tile7.n = 8010963536 := by decide +kernel
theorem tile7_fit : Fits tile7 (7286/10000) (7861/10000) 8010963536 := by
  constructor <;> norm_num [tile7,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile8 : Tile := ⟨12,
  [2827360525, 2749737254, 2367683724, 1925499202, 1543403717, 1251688014, 1040459632, 889645707, 781142895, 701696397, 642371546, 597307181, 562646582],
  [0, 1499479951, 1238176981, 988931586, 787180358, 637251733, 529954262, 453718424, 398969632, 358904663, 328993009, 306277042, 288813890],
  [0, 2491595459, 2301688300, 1934923086, 1565492323, 1263468466, 1038086845, 875719963, 759213136, 674569750, 611919695, 564686781, 528546242],
  7492341104,4007136035,9998246410,11947392578,53121296978⟩
theorem tile8_ok : checkTile tile8 = true := by decide +kernel
theorem tile8_sum : nsAt tile8.z tile8.n = 7816651531 := by decide +kernel
theorem tile8_fit : Fits tile8 (7861/10000) (8232/10000) 7816651531 := by
  constructor <;> norm_num [tile8,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile9 : Tile := ⟨15,
  [2415161673, 2455885838, 2198472727, 1841063289, 1502523758, 1227364736, 1018971517, 865374700, 752356225, 668165785, 604298376, 554927184, 516121336, 485210179, 460344739, 440214757],
  [0, 1280853075, 1097207911, 900391893, 728280266, 592899577, 491868479, 417894909, 363614785, 323220330, 292584952, 268903690, 250290325, 235464805, 223541178, 213891642],
  [0, 2128339666, 2050942703, 1785070373, 1479629514, 1209717450, 997016368, 837717780, 720249305, 633203045, 567715672, 517527651, 478377375, 447377568, 422546883, 402496628],
  7420241419,4203261277,9998558459,10205666196,55527458115⟩
theorem tile9_ok : checkTile tile9 = true := by decide +kernel
theorem tile9_sum : nsAt tile9.z tile9.n = 7680907817 := by decide +kernel
theorem tile9_fit : Fits tile9 (8232/10000) (8487/10000) 7680907817 := by
  constructor <;> norm_num [tile9,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile10 : Tile := ⟨18,
  [2150853848, 2252719639, 2070174806, 1769494413, 1463683842, 1203337936, 999527893, 845736340, 730721219, 644066047, 577747957, 526056980, 485052045, 452022051, 425078912, 402881270, 384454894, 369077057, 356201357],
  [0, 1140670376, 1001809381, 837986070, 686152081, 561636449, 465808966, 394073818, 340617526, 300400804, 269637633, 245662102, 226642651, 211321658, 198823844, 188527506, 179981133, 172849790, 166880263],
  [0, 1895416510, 1878719851, 1674477373, 1412239625, 1166452006, 964808553, 809393496, 692463225, 604608310, 537847251, 486249325, 445649686, 413175776, 386838214, 365236930, 347365605, 332485085, 320041467],
  7374003040,4340493248,9998746955,9088830190,57180801945⟩
theorem tile10_ok : checkTile tile10 = true := by decide +kernel
theorem tile10_sum : nsAt tile10.z tile10.n = 7589482051 := by decide +kernel
theorem tile10_fit : Fits tile10 (8487/10000) (8651/10000) 7589482051 := by
  constructor <;> norm_num [tile10,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile11 : Tile := ⟨23,
  [1953026735, 2083422178, 1945452872, 1682867461, 1401715123, 1154432232, 956264573, 804177585, 689069154, 601608333, 534239748, 481420674, 439253619, 405029103, 376850569, 353368091, 333600750, 316820729, 302477516, 290147576, 279500188, 270273712, 262258759, 255286009],
  [0, 1035749390, 923486958, 781012715, 643398268, 527194399, 435794767, 366272391, 313872740, 274130586, 243539072, 219558850, 200414638, 184875313, 172079942, 161415939, 152438240, 144816654, 138301453, 132700521, 127863846, 123672749, 120032246, 116865522],
  [0, 1721080753, 1735854634, 1569357935, 1336509208, 1108947172, 916895397, 765815614, 650473674, 562918357, 495888385, 443764713, 402501965, 369268395, 342087424, 319563208, 300691349, 284733898, 271137683, 259480483, 249434885, 240743446, 233201253, 226643419],
  7339355369,4426079813,9998882453,8252901648,58234789687⟩
theorem tile11_ok : checkTile tile11 = true := by decide +kernel
theorem tile11_sum : nsAt tile11.z tile11.n = 7539487199 := by decide +kernel
theorem tile11_fit : Fits tile11 (8651/10000) (8774/10000) 7539487199 := by
  constructor <;> norm_num [tile11,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

def tile12 : Tile := ⟨20,
  [1927323494, 2085557183, 1975085064, 1731671473, 1460573186, 1216803047, 1018553818, 864899872, 747909953, 658771473, 590092462, 536336864, 493561546, 459004130, 430722924, 407333127, 387827687, 371459222, 357662433, 346002497, 336140031],
  [0, 1022117351, 924186897, 792071075, 660627216, 547479123, 457276951, 388034551, 335555884, 295653654, 264936626, 240902199, 221779565, 206331707, 193690099, 183235581, 174517977, 167203240, 161038743, 155830194, 151425960],
  [0, 1698429740, 1737497438, 1592712132, 1374230484, 1154080422, 964779092, 813987523, 697933627, 609443399, 541591269, 488864683, 447226741, 413821977, 386645268, 364276251, 345691498, 330138710, 317053895, 306006613, 296663176],
  7334952205,4503578105,9998899721,8144290838,59056204807⟩
theorem tile12_ok : checkTile tile12 = true := by decide +kernel
theorem tile12_sum : nsAt tile12.z tile12.n = 7543894593 := by decide +kernel
theorem tile12_fit : Fits tile12 (8774/10000) (8790/10000) 7543894593 := by
  constructor <;> norm_num [tile12,rn,nb,lowerQ,zrhs,cap,aw,cw,ell,pw,qw,lw,mm,kk,gg,dd,ee,ff]

theorem barrier_tiles {b : ℝ} (hb : 0 ≤ b) (hu : b ≤ 879/1000) :
    ∃ t, BarOK t b := by
  have b0 : (0:ℝ)/10000 ≤ b := by simpa using hb
  rcases le_total b (11/10000) with h0|b1
  · exact ⟨_,fits_bar tile0_ok tile0_sum tile0_fit b0 h0⟩
  rcases le_total b (136/10000) with h1|b2
  · exact ⟨_,fits_bar tile1_ok tile1_sum tile1_fit b1 h1⟩
  rcases le_total b (1914/10000) with h2|b3
  · exact ⟨_,fits_bar tile2_ok tile2_sum tile2_fit b2 h2⟩
  rcases le_total b (3724/10000) with h3|b4
  · exact ⟨_,fits_bar tile3_ok tile3_sum tile3_fit b3 h3⟩
  rcases le_total b (5284/10000) with h4|b5
  · exact ⟨_,fits_bar tile4_ok tile4_sum tile4_fit b4 h4⟩
  rcases le_total b (6473/10000) with h5|b6
  · exact ⟨_,fits_bar tile5_ok tile5_sum tile5_fit b5 h5⟩
  rcases le_total b (7286/10000) with h6|b7
  · exact ⟨_,fits_bar tile6_ok tile6_sum tile6_fit b6 h6⟩
  rcases le_total b (7861/10000) with h7|b8
  · exact ⟨_,fits_bar tile7_ok tile7_sum tile7_fit b7 h7⟩
  rcases le_total b (8232/10000) with h8|b9
  · exact ⟨_,fits_bar tile8_ok tile8_sum tile8_fit b8 h8⟩
  rcases le_total b (8487/10000) with h9|b10
  · exact ⟨_,fits_bar tile9_ok tile9_sum tile9_fit b9 h9⟩
  rcases le_total b (8651/10000) with h10|b11
  · exact ⟨_,fits_bar tile10_ok tile10_sum tile10_fit b10 h10⟩
  rcases le_total b (8774/10000) with h11|b12
  · exact ⟨_,fits_bar tile11_ok tile11_sum tile11_fit b11 h11⟩
  exact ⟨_,fits_bar tile12_ok tile12_sum tile12_fit b12 (by linarith only [hu])⟩
end AGlob

/- Zone -/
namespace AGlob
set_option maxHeartbeats 1500000

noncomputable def gain (b : ℝ) (x : Pt) := ell b-pw b*x 0-qw b*kon x
noncomputable def fy (b : ℝ) (x : Pt) :=
  (dd+qw b)*x 0*(1-b+b*x 3) - (dd+qw b*x 2)*x 1
noncomputable def flow (b : ℝ) (x : Pt) : Pt :=
  ![x 0*gain b x,fy b x,ee*(x 1-x 2),ff*(x 1-x 3)]
noncomputable def rx (x : Pt) : ℝ := x 0 / cap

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
  | grow : Obs b rx (fun x => rx x*gain b x)
  | series (w : Seq4) (n : ℕ) :
      Obs b (fun x => pv w n (rx x)) (fun x => pdv w n (rx x)*gain b x)

structure Zone (b : ℝ) (K : Set Pt) : Prop where
  bp : 0 < b
  b1 : b ≤ 879/1000
  nx : ∀ x ∈ K, 0 ≤ x 0
  ny : ∀ x ∈ K, 0 ≤ x 1
  nz : ∀ x ∈ K, 0 ≤ x 2
  hi : ∀ {f g}, Obs b f g → ∃ x ∈ K, g x = 0 ∧ ∀ y ∈ K, f y ≤ f x
  lo : ∀ {f g}, Obs b f g → ∃ x ∈ K, g x = 0 ∧ ∀ y ∈ K, f x ≤ f y

theorem Zone.bu {b : ℝ} {K : Set Pt} (s : Zone b K) : b ≤ 1 :=
  s.b1.trans (by norm_num)
theorem Zone.qp {b : ℝ} {K : Set Pt} (s : Zone b K) : 0 < qw b := qw_pos s.bp s.bu
theorem Zone.dp {b : ℝ} {K : Set Pt} (s : Zone b K) : 0 < dd+qw b := add_pos dd_pos s.qp
theorem Zone.nr {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) : 0 ≤ x 3 := by
  obtain ⟨y,hy,he,hm⟩ := s.lo (.coord 3)
  change ff * (y 1-y 3) = 0 at he
  have hh := sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_left ff_pos.ne')
  exact (s.ny y hy).trans (hh.le.trans (hm x hx))
theorem Zone.rxnn {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    0 ≤ rx x := div_nonneg (s.nx x hx) cap_pos.le
theorem Zone.klo {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    x 2 ≤ kon x := by
  unfold kon
  linarith only [mul_nonneg kk_pos.le (s.ny x hx),mul_nonneg mm_pos.le (s.nr x hx)]
theorem rx_mul (x : Pt) : cap*rx x = x 0 := mul_div_cancel₀ _ cap_pos.ne'
theorem Zone.gain_hi {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {x : Pt} (hx : x ∈ K) : gain b x + qw b*x 2 ≤ t.l-t.p*rx x := by
  have a := mul_le_mul_of_nonneg_right h.lowp (s.rxnn x hx)
  rw [mul_assoc,rx_mul] at a
  unfold gain
  linarith only [a,h.highl,mul_le_mul_of_nonneg_left (s.klo x hx) s.qp.le]

theorem Zone.gain_bd {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {x : Pt} (hx : x ∈ K) {n : ℕ} (hz : pv t.z n (rx x) ≤ x 2) :
    gain b x ≤ t.l-t.p*rx x-t.q*pv t.z n (rx x) := by
  have k := mul_le_mul h.lowq hz (pv_nn h.sz.2.1 n (s.rxnn x hx)) s.qp.le
  linarith only [s.gain_hi h hx,k]
theorem Zone.src {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {x : Pt} (hx : x ∈ K) {r : ℝ} (hr : r ≤ x 3) :
    rx x * (t.c + t.v*r) ≤ fy b x + (dd+qw b*x 2)*x 1 := by
  have h1 := mul_le_mul_of_nonneg_left hr h.vnn
  have h2 := mul_le_mul_of_nonneg_right h.lowv (s.nr x hx)
  have hc := mul_le_mul_of_nonneg_left (add_le_add h.lowc (h1.trans h2)) (s.rxnn x hx)
  unfold fy
  linear_combination hc + ((dd+qw b)*(1-b+b*x 3))*(rx_mul x)
end AGlob

/- Lower -/
namespace AGlob
set_option maxHeartbeats 2500000
def LL (K : Set Pt) (t : Bar) (n : ℕ) :=
  ∀ x ∈ K, rx x*pv t.h n (rx x) ≤ x 1
def ZZ (K : Set Pt) (t : Bar) (n : ℕ) :=
  ∀ x ∈ K, pv t.z n (rx x) ≤ x 2
def RR (K : Set Pt) (t : Bar) (n : ℕ) :=
  ∀ x ∈ K, pv t.r n (rx x) ≤ x 3

theorem low_product {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {n : ℕ} (ht : ∀ x ∈ K,
      (dd+qw b*x 2 + gain b x)*pv t.h n (rx x) + pdv t.h n (rx x)*gain b x ≤ t.c+t.v*x 3) :
    LL K t n := by
  obtain ⟨x,hx,he,hm⟩ := s.lo ((Obs.coord 1).sub (Obs.grow.mul (.series t.h n)))
  change fy b x - (rx x*gain b x*pv t.h n (rx x)+rx x*(pdv t.h n (rx x)*gain b x)) = 0 at he
  have a : rx x * pv t.h n (rx x) ≤ x 1 := by
    apply (mul_le_mul_iff_right₀ (add_pos_of_pos_of_nonneg dd_pos
      (mul_nonneg s.qp.le (s.nz x hx)))).mp
    have d := mul_le_mul_of_nonneg_left (ht x hx) (s.rxnn x hx)
    have c := s.src h hx (le_refl (x 3))
    linear_combination d+c+he
  intro y hy
  exact sub_nonneg.mp ((sub_nonneg.mpr a).trans (hm y hy))

theorem low_start {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b) :
    LL K t 0 := by
  apply low_product s h
  intro x hx
  rw [pv_zero,pdv_zero,zero_mul,add_zero]
  have h1 := mul_nonneg h.pnn (s.rxnn x hx)
  have h2 : dd+qw b*x 2+gain b x ≤ dd+t.l := by linarith only [s.gain_hi h hx,h1]
  exact ((mul_le_mul_of_nonneg_right h2 (h.hnn 0)).trans h.h0).trans
    (le_add_of_nonneg_right (mul_nonneg h.vnn (s.nr x hx)))

theorem low_filter {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {n : ℕ} (hn : n < t.n) (hl : LL K t n) (hz : ZZ K t n)
    {u : Seq4} {a : ℝ} (ha : 0 < a) (hu : StreamOK t u a) (j : Fin 4)
    (hj : Obs b (fun x => x j) (fun x => a*(x 1-x j))) :
    ∀ x ∈ K, pv u (n+1) (rx x) ≤ x j := by
  obtain ⟨x,hx,he,hm⟩ := s.lo (hj.sub (.series u (n+1)))
  have ht := s.rxnn x hx
  have a1 := filter_bound h.toStepOK hu hn ht
  have a2 := mul_le_mul_of_nonneg_left (s.gain_bd h hx (hz x hx))
    (pv_nn (pos_d hu.2.1) (n+1) ht)
  have a3 := mul_le_mul_of_nonneg_left (hl x hx) ha.le
  change _ * (x 1 - x j) - pdv u (n+1) (rx x) * gain b x = 0 at he
  have a4 : pv u (n+1) (rx x) ≤ x j := by
    apply (mul_le_mul_iff_right₀ ha).mp
    unfold pdv at a1 he
    linear_combination a1+a2+a3+he
  intro y hy
  exact sub_nonneg.mp ((sub_nonneg.mpr a4).trans (hm y hy))

theorem low_next {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {n : ℕ} (hn : n < t.n) (hz : ZZ K t n) (hr : RR K t (n+1)) :
    LL K t (n+1) := by
  apply low_product s h
  intro x hx
  have hp := s.rxnn x hx
  have a := mul_le_mul_of_nonneg_right (s.gain_hi h hx) (pv_nn h.hnn (n+1) hp)
  have k := mul_le_mul_of_nonneg_left (s.gain_bd h hx (hz x hx))
    (pv_nn (pos_d h.hnn) (n+1) hp)
  have r := mul_le_mul_of_nonneg_left (hr x hx) h.vnn
  have e := h_bound h.toStepOK hn hp
  unfold pdv at e ⊢
  linear_combination a+k+e+r

theorem bar_lower {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    {n : ℕ} (hn : n ≤ t.n) : LL K t n ∧ ZZ K t n ∧ RR K t n := by
  induction n with
  | zero =>
    refine ⟨low_start s h,?_,?_⟩
    · intro x hx; rw [pv_zero,h.sz.1]; exact s.nz x hx
    · intro x hx; rw [pv_zero,h.sr.1]; exact s.nr x hx
  | succ n ih =>
    obtain ⟨hl,hz,_⟩ := ih (Nat.le_of_succ_le hn)
    have z := low_filter s h hn hl hz ee_pos h.sz 2 (.coord 2)
    have r := low_filter s h hn hl hz ff_pos h.sr 3 (.coord 3)
    exact ⟨low_next s h hn hz r,z,r⟩

theorem x_bound {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : x 0 < cap := by
  obtain ⟨y,hy,he,hm⟩ := s.hi (.coord 0)
  apply lt_of_le_of_lt (hm x hx)
  by_contra! hcap
  have hyP : 0 < y 0 := lt_of_lt_of_le cap_pos hcap
  change y 0 * gain b y = 0 at he
  have e := (mul_eq_zero.mp he).resolve_left hyP.ne'
  have hy1 : 1 ≤ rx y := (one_le_div cap_pos).mpr hcap
  have z := (pv_inc h.sz.2.1 t.n zero_le_one hy1).trans
    ((bar_lower s h (le_refl t.n)).2.1 y hy)
  have a := mul_le_mul_of_nonneg_left (sub_le_sub_right hcap 1) (aw_pos s.bp.le s.bu).le
  have l := lt_of_lt_of_le h.cut (add_le_add a (z.trans (s.klo y hy)))
  have u := mul_lt_mul_of_pos_right l s.qp
  unfold gain ell at e
  have hqa := aq_rel s.bu
  linarith only [u,e,congrArg (fun j => j*(y 0-1)) hqa]
end AGlob

/- Upper -/
namespace AGlob
set_option maxHeartbeats 2500000

theorem Zone.dub {b : ℝ} {K : Set Pt} (s : Zone b K) : dd+qw b ≤ dd+1 :=
  add_le_add le_rfl (qw_lt_one s.bp s.bu).le
theorem y_bound {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : x 1 ≤ 3/5 + 5/4*x 3 := by
  obtain ⟨y,hy,he,hm⟩ := s.hi ((Obs.coord 1).sub ((Obs.coord 3).scale (5/4)))
  change fy b y-5/4*(ff*(y 1-y 3)) = 0 at he
  have yr := s.nr y hy
  have a : 0 ≤ 1-b+b*y 3 := add_nonneg (sub_nonneg.mpr s.bu) (mul_nonneg s.bp.le yr)
  have d : 1-b+b*y 3 ≤ 1+879/1000*y 3 := add_le_add
    (sub_le_self _ s.bp.le) (mul_le_mul_of_nonneg_right s.b1 yr)
  have f := mul_le_mul s.dub (x_bound s h y hy).le (s.nx y hy) (add_pos dd_pos zero_lt_one).le
  have g := mul_le_mul f d a (mul_pos (add_pos dd_pos zero_lt_one) cap_pos).le
  have k := mul_nonneg (mul_nonneg s.qp.le (s.nz y hy)) (s.ny y hy)
  have e : y 1 - 5/4*y 3 ≤ 3/5 := by
    unfold fy dd ff at he
    unfold dd cap at g
    linarith only [g,k,he,yr]
  exact sub_le_iff_le_add.mp ((hm x hx).trans e)

theorem r_bound {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : x 3 ≤ 27/10 + 53/25*x 2 := by
  obtain ⟨y,hy,he,hm⟩ := s.hi ((Obs.coord 3).sub ((Obs.coord 2).scale (53/25)))
  change ff*(y 1-y 3)-53/25*(ee*(y 1-y 2)) = 0 at he
  have e : y 3 - 53/25*y 2 ≤ 27/10 := by
    unfold ff ee at he
    linarith only [he,y_bound s h y hy,s.nr y hy]
  exact sub_le_iff_le_add.mp ((hm x hx).trans e)

noncomputable def wc4 (b : ℝ) := gg*aw b*(53/25)
noncomputable def wl4 (b : ℝ) (x : Pt) :=
  ee*wc4 b*x 0 + ee*x 1 + (qw b/2)*(x 2)^2 + (dd-ee)*x 2
noncomputable def wd4 (b : ℝ) (x : Pt) :=
  ee*wc4 b*(x 0*gain b x) + ee*fy b x +
    (qw b/2)*((↑(2:ℕ):ℝ)*x 2^(2-1:ℕ)*(ee*(x 1-x 2))) + (dd-ee)*(ee*(x 1-x 2))
theorem wl_obs (b : ℝ) : Obs b (wl4 b) (wd4 b) :=
  ((((Obs.coord 0).scale (ee*wc4 b)).add ((Obs.coord 1).scale ee)).add
    (((Obs.coord 2).pow 2).scale (qw b/2))).add ((Obs.coord 2).scale (dd-ee))

theorem Zone.wpos {b : ℝ} {K : Set Pt} (s : Zone b K) : 0 < wc4 b :=
  mul_pos (mul_pos gg_pos (aw_pos s.bp.le s.bu)) (by norm_num)
theorem Zone.wrel {b : ℝ} {K : Set Pt} (s : Zone b K) :
    wc4 b * qw b = (dd+qw b)*b*(53/25) := by
  unfold wc4
  linear_combination gg*(53/25)*(aq_rel s.bu) + (53/25)*(pq_rel s.bp.le)

theorem upper_src {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) :
    fy b x + (dd+qw b*x 2)*x 1 ≤
      (dd+1)*x 0*(1+(17/10)*b) + wc4 b * qw b*x 0*x 2 := by
  have r := mul_le_mul_of_nonneg_left (r_bound s h x hx) s.bp.le
  have k : 1-b+b*x 3 ≤ 1+17/10*b+b*(53/25)*x 2 := by linarith only [r]
  have x0 := s.nx x hx
  have l := mul_le_mul_of_nonneg_left k (mul_nonneg s.dp.le x0)
  have e := mul_le_mul_of_nonneg_right s.dub
    (mul_nonneg x0 (add_nonneg zero_le_one (mul_nonneg (by norm_num : (0:ℝ) ≤ 17/10) s.bp.le)))
  rw [s.wrel]
  unfold fy
  linear_combination l+e

theorem upper_w {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : wd4 b x + ee * wl4 b x ≤ ee * zrhs (aw b) b := by
  have f : gain b x + ee ≤ (1+ee)-qw b*x 2 := by
    unfold gain
    linarith only [ell_le s.bp.le s.bu,mul_nonneg (pw_pos s.bp).le (s.nx x hx),
      mul_le_mul_of_nonneg_left (s.klo x hx) s.qp.le]
  have a := mul_le_mul_of_nonneg_left f (mul_nonneg s.wpos.le (s.nx x hx))
  have g := add_le_add a (upper_src s h x hx)
  have u := mul_le_mul_of_nonneg_left (x_bound s h x hx).le (add_nonneg
    (mul_pos s.wpos (add_pos zero_lt_one ee_pos)).le
    (mul_pos (add_pos dd_pos zero_lt_one)
      (add_pos zero_lt_one (mul_pos (by norm_num : (0:ℝ)<17/10) s.bp))).le)
  have l : wc4 b*x 0*(gain b x+ee)+fy b x+(dd+qw b*x 2)*x 1-qw b/2*x 2^2 ≤
      zrhs (aw b) b := by
    change _ ≤ (wc4 b*(1+ee)+(dd+1)*(1+17/10*b))*cap
    linarith only [g,u,mul_nonneg s.qp.le (sq_nonneg (x 2))]
  unfold wd4 wl4
  norm_num
  linear_combination (mul_le_mul_of_nonneg_left l ee_pos.le)

theorem z_bound {b : ℝ} {K : Set Pt} (s : Zone b K) {t : Bar} (h : BarOK t b)
    (x : Pt) (hx : x ∈ K) : x 2 < 10 := by
  obtain ⟨y,hy,he,hm⟩ := s.hi (wl_obs b)
  have g := upper_w s h y hy
  rw [he,zero_add] at g
  have l := lt_of_le_of_lt ((hm x hx).trans ((mul_le_mul_iff_right₀ ee_pos).mp g)) h.zcut
  by_contra! h10
  have d : 0 < dd-ee := by norm_num [dd,ee]
  have a := mul_le_mul_of_nonneg_left h10 d.le
  have k := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 10) h10 2)
    s.qp.le
  unfold wl4 at l
  linarith only [l,a,k,mul_nonneg (mul_pos ee_pos s.wpos).le (s.nx x hx),
    mul_nonneg ee_pos.le (s.ny x hx)]

noncomputable def center (x : Pt) : Pt := fun i => x i-1
theorem Zone.feasible {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    Feasible (center x) := by
  obtain ⟨t,h⟩ := barrier_tiles s.bp.le s.b1
  simp only [Feasible,center,show ∀ y : ℝ, 1 + (y-1) = y from fun y => by ring]
  exact ⟨s.nx x hx,s.ny x hx,s.nz x hx,s.nr x hx,(x_bound s h x hx).le,
    (z_bound s h x hx).le,y_bound s h x hx,r_bound s h x hx⟩
end AGlob

/- Face -/
namespace AGlob
set_option maxHeartbeats 2500000

theorem Zone.coarse {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    x 0 ≤ 2 ∧ x 1 ≤ 31 ∧ x 2 ≤ 10 ∧ x 3 ≤ 24 := by
  have t := s.feasible x hx
  simp only [Feasible,center,show ∀ y : ℝ, 1 + (y-1) = y from fun y => by ring] at t
  obtain ⟨_,_,_,_,h,g,z,r⟩ := t
  exact ⟨by linarith, by linarith, g, by linarith⟩
theorem Zone.gain_lo {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    -13 ≤ gain b x := by
  obtain ⟨f,g,h,j⟩ := s.coarse x hx
  have p : pw b ≤ 1 := by
    have e := ell_le s.bp.le s.bu
    unfold ell at e
    linarith only [e,mul_pos s.qp (add_pos (add_pos zero_lt_one kk_pos) mm_pos)]
  have l : kon x ≤ 11 := by
    unfold kon mm kk gg ff dd ee
    linarith only [g,h,j]
  have px := mul_le_mul p f (s.nx x hx) zero_le_one
  have qx := mul_le_mul (qw_lt_one s.bp s.bu).le l ((s.nz x hx).trans (s.klo x hx)) zero_le_one
  unfold gain
  linarith only [px,qx,ell_pos s.bp s.bu]

noncomputable def mass4 (x : Pt) : ℝ := x 1 + (1/10)*x 2 + (1/10)*x 3
noncomputable def dmass (b : ℝ) (x : Pt) :=
  fy b x + (1/10)*(ee*(x 1-x 2)) + (1/10)*(ff*(x 1-x 3))
theorem mass_obs (b : ℝ) : Obs b mass4 (dmass b) :=
  ((Obs.coord 1).add ((Obs.coord 2).scale (1/10))).add ((Obs.coord 3).scale (1/10))
theorem Zone.mass_nonneg {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    0 ≤ mass4 x := by
  unfold mass4
  linarith only [s.ny x hx,s.nz x hx,s.nr x hx]
theorem Zone.mass_bound {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    mass4 x ≤ 40 := by
  obtain ⟨_,hy,hz,hr⟩ := s.coarse x hx
  unfold mass4
  linarith only [hy,hz,hr]
theorem Zone.mass_rate {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    dmass b x ≤ 110*x 0 - mass4 x := by
  have a : 1-b+b*x 3 ≤ 25 := by
    linarith only [s.bp,mul_le_mul s.bu (s.coarse x hx).2.2.2 (s.nr x hx) zero_le_one]
  have k := mul_le_mul s.dub a (add_nonneg (sub_nonneg.mpr s.bu)
    (mul_nonneg s.bp.le (s.nr x hx))) (add_pos dd_pos zero_lt_one).le
  have p := mul_le_mul_of_nonneg_right k (s.nx x hx)
  unfold dmass mass4 fy dd ee ff
  unfold dd at p
  linarith only [p,s.nx x hx,s.ny x hx,s.nz x hx,s.nr x hx,
    mul_nonneg (mul_nonneg s.qp.le (s.nz x hx)) (s.ny x hx)]

noncomputable def massCap : ℝ := 16 * 40^15 * 110
theorem Zone.mass_power {b : ℝ} {K : Set Pt} (s : Zone b K) (x : Pt) (hx : x ∈ K) :
    mass4 x^16 ≤ massCap*x 0 := by
  obtain ⟨y,hy,he,hm⟩ := s.hi (((mass_obs b).pow 16).sub ((Obs.coord 0).scale massCap))
  change (↑(16:ℕ):ℝ)*mass4 y^(16-1:ℕ)*dmass b y-massCap*(y 0*gain b y) = 0 at he
  norm_num only [Nat.cast_ofNat,Nat.reduceSub] at he
  have m := s.mass_nonneg y hy
  have k := mul_le_mul_of_nonneg_left (s.mass_rate y hy)
    (mul_nonneg (by norm_num : (0:ℝ) ≤ 16) (pow_nonneg m 15))
  have p := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ m (s.mass_bound y hy) 15) (s.nx y hy)
  have f := mul_le_mul_of_nonneg_left (s.gain_lo y hy) (s.nx y hy)
  have g : mass4 y^16 - massCap*y 0 ≤ 0 := by
    unfold massCap at he ⊢
    linarith only [he,k,p,f,s.nx y hy]
  exact sub_nonpos.mp ((hm x hx).trans g)
theorem Zone.face {b : ℝ} {K : Set Pt} (s : Zone b K) {x : Pt} (hx : x ∈ K) (he : x 0 = 0) :
    gain b x = ell b := by
  have m := s.mass_power x hx
  rw [he,mul_zero] at m
  have z : mass4 x = 0 := by
    by_contra hn
    exact (pow_pos (lt_of_le_of_ne (s.mass_nonneg x hx) (Ne.symm hn)) 16).not_ge m
  unfold mass4 at z
  have a : x 1 = 0 := by linarith only [z,s.ny x hx,s.nz x hx,s.nr x hx]
  have c : x 2 = 0 := by linarith only [z,s.ny x hx,s.nz x hx,s.nr x hx]
  have d : x 3 = 0 := by linarith only [z,s.ny x hx,s.nz x hx,s.nr x hx]
  simp [gain,kon,he,a,c,d]
end AGlob

/- ModelA -/


/- Char4 -/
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

/- Normalize -/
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

theorem field_center {b : ℝ} (hb : 0 < b) (x : Pt) :
    flow b x = vx (pw b) (qw b) (center x) := by
  funext i
  fin_cases i <;> simp [flow,gain,fy,ell,center,vx,jx,nx,kon,j0]
  · ring
  · rw [pq_rel hb.le]
    ring

theorem norm_gain (b : ℝ) (x : Pt) : gain b x = j0 (pw b) (qw b) (center x) := by
  unfold gain ell j0 kon center
  ring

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

/- Equilibrium -/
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

/- Hopf -/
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

theorem boundary_hopf {A : Basis4} (h : Exact4 A)
    (he : rh (pw A.B) (qw A.B) = 0) : IsHopfThreshold (nw A.B) := by
  refine ⟨nw_pos h.bpos.le h.b1,nw_lt h.bpos h.b1.le,⟨_,eq_pos h.bpos h.b1,
    (eq_rh h.bpos).trans he⟩,?_⟩
  intro N hn hN P hp
  obtain ⟨b,hb,hu,rfl⟩ := nw_cover hn (hN.trans (nw_lt h.bpos h.b1.le))
  have hl : A.B < b := not_le.mp (fun hle => by
    rcases hle.eq_or_lt with h'|h'
    · exact hN.ne (congrArg nw h')
    · exact (nw_anti hb.le h' h.b1.le).not_ge hN.le)
  rw [eq_unique hb hu hp,eq_rh hb]
  exact rh_order h.bpos hl hu.le he
end AGlob

/- Scalar -/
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

structure Arc (b : ℝ) (y : ℝ → Pt) : Prop where
  hp : 0 < b
  hu : b ≤ 879/1000
  compact : ∃ B : Set Pt, IsCompact B ∧ ∀ t, 0 ≤ t → y t ∈ B
  cont : ContinuousOn y (Ici 0)
  deriv : ∀ t, 0 < t → HasDerivAt y (flow b (y t)) t
  xp : ∀ t, 0 ≤ t → 0 < y t 0
  yn : ∀ t, 0 ≤ t → 0 ≤ y t 1
  zn : ∀ t, 0 ≤ t → 0 ≤ y t 2

theorem norm_arc {b : ℝ} (hb : 0 < b) (hu : b ≤ 879/1000)
    {x : ℝ → Pt} (h : IsSolution (nw b) x) (h0 : 0 < U (x 0)) :
    Arc b (fun t => normX b (x t)) := by
  let y (t : ℝ) := normX b (x t)
  have bu : b ≤ 1 := hu.trans (by norm_num)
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

theorem Arc.bound_speed {b : ℝ} {y : ℝ → Pt} (a : Arc b y) :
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
end AGlob

/- Omega -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 1500000

def omega4 (y : ℝ → Pt) : Set Pt := {x | MapClusterPt x atTop y}

theorem mem_of_late {x : Pt} {y : ℝ → Pt} (h : x ∈ omega4 y) {S : Set Pt}
    (hc : IsClosed S) (he : ∀ᶠ t in atTop, y t ∈ S) : x ∈ S := by
  change MapClusterPt x atTop y at h
  by_contra hn
  have v : ∀ᶠ z in 𝓝 x, z ∈ Sᶜ := hc.isOpen_compl.mem_nhds hn
  obtain ⟨t,ht,hu⟩ := ((h.frequently v).and_eventually he).exists
  exact ht hu

theorem Arc.omega_nonempty {b : ℝ} {y : ℝ → Pt} (a : Arc b y) : (omega4 y).Nonempty := by
  obtain ⟨B,hB,hy⟩ := a.compact
  have w : ∀ᶠ t in atTop, y t ∈ B := (eventually_ge_atTop 0).mono hy
  obtain ⟨x,_,hx⟩ := hB.exists_mapClusterPt_of_frequently w.frequently
  exact ⟨x,hx⟩
theorem Arc.omega_compact {b : ℝ} {y : ℝ → Pt} (a : Arc b y) : IsCompact (omega4 y) := by
  obtain ⟨B,hB,hy⟩ := a.compact
  have e : IsClosed (omega4 y) := isClosed_setOfPred_clusterPt (f:=map y atTop)
  exact hB.of_isClosed_subset e (fun x hx =>
    mem_of_late hx hB.isClosed ((eventually_ge_atTop 0).mono hy))
theorem Arc.late {b : ℝ} {y : ℝ → Pt} (a : Arc b y) {P : Pt → Prop}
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

theorem Arc.lim_of_only {b : ℝ} {y : ℝ → Pt} (a : Arc b y) {p : Pt}
    (h : ∀ x ∈ omega4 y, x = p) : Tendsto y atTop (𝓝 p) := by
  obtain ⟨B,hB,hy⟩ := a.compact
  exact hB.tendsto_nhds_of_unique_mapClusterPt ((eventually_ge_atTop 0).mono hy)
    (fun x _ hx => h x hx)

theorem Arc.nnlim {b : ℝ} {y : ℝ → Pt} (_a : Arc b y) (i : Fin 4)
    (h : ∀ t, 0 ≤ t → 0 ≤ y t i) (x : Pt) (hx : x ∈ omega4 y) : 0 ≤ x i :=
  mem_of_late hx (isClosed_le (continuous_const (y:=(0:ℝ))) (continuous_apply i))
    ((eventually_ge_atTop 0).mono h)
end AGlob

/- Stationary -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 2600000

theorem Arc.stat_max {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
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

theorem Arc.stat_min {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
    {F G : Pt → ℝ} (hf : ∀ x ∈ omega4 y, ContinuousAt F x) (hg : Continuous G)
    (hd : ∀ t, 0 < t → HasDerivAt (fun u => F (y u)) (G (y t)) t)
    {x : Pt} (hx : x ∈ omega4 y) (hm : ∀ z ∈ omega4 y, F x ≤ F z) : G x = 0 := by
  have hn := a.stat_max (F:=fun x => -F x) (G:=fun x => -G x)
    (fun z hz => (hf z hz).neg) hg.neg (fun t ht => (hd t ht).neg)
    hx (fun z hz => neg_le_neg (hm z hz))
  exact neg_eq_zero.mp hn
end AGlob

/- Observe -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 2000000

theorem pv_cont (w : Seq4) (n : ℕ) : Continuous (pv w n) := by
  unfold pv
  fun_prop
theorem rx_cont : Continuous rx := by unfold rx; fun_prop

theorem Obs.cont {b : ℝ} {f g : Pt → ℝ} (h : Obs b f g) : Continuous f ∧ Continuous g := by
  induction h with
  | coord i => exact ⟨continuous_apply i,(continuous_apply i).comp (flow_cont b)⟩
  | scale _ _ ih => exact ⟨continuous_const.mul ih.1,continuous_const.mul ih.2⟩
  | add _ _ h j => exact ⟨h.1.add j.1,h.2.add j.2⟩
  | sub _ _ h j => exact ⟨h.1.sub j.1,h.2.sub j.2⟩
  | mul _ _ h j => exact ⟨h.1.mul j.1,(h.2.mul j.1).add (h.1.mul j.2)⟩
  | pow _ n ih => exact ⟨ih.1.pow n,(continuous_const.mul (ih.1.pow _)).mul ih.2⟩
  | grow => exact ⟨rx_cont,rx_cont.mul (gain_cont b)⟩
  | series w n =>
    exact ⟨(pv_cont w n).comp rx_cont,((pv_cont (seqD w) n).comp rx_cont).mul (gain_cont b)⟩

theorem deriv_rx {y : ℝ → Pt} {t b : ℝ} (a : HasDerivAt y (flow b (y t)) t) :
    HasDerivAt (fun u => rx (y u)) (rx (y t)*gain b (y t)) t := by
  apply ((hasDerivAt_pi.mp a 0).div_const cap).congr_deriv
  change y t 0 * gain b (y t)/cap = (y t 0/cap)*gain b (y t)
  ring

theorem deriv_pv {x : ℝ → ℝ} {t v : ℝ} (a : HasDerivAt x (x t*v) t) (w : Seq4) (n : ℕ) :
    HasDerivAt (fun u => pv w n (x u)) (pdv w n (x t)*v) t := by
  unfold pdv pv
  rw [Finset.sum_mul]
  apply HasDerivAt.fun_sum
  intro i _
  apply ((a.fun_pow i).const_mul (w i)).congr_deriv
  unfold seqD
  cases i with
  | zero => simp
  | succ i =>
    rw [Nat.succ_sub_one,pow_succ]
    ring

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
  | grow => exact deriv_rx a
  | series w n => exact deriv_pv (deriv_rx a) w n

theorem Arc.zone {b : ℝ} {y : ℝ → Pt} (a : Arc b y) : Zone b (omega4 y) := by
  refine ⟨a.hp,a.hu,a.nnlim 0 (fun t ht => (a.xp t ht).le),a.nnlim 1 a.yn,
    a.nnlim 2 a.zn,?_,?_⟩
  · intro f g h
    obtain ⟨x,hx,hm⟩ := a.omega_compact.exists_isMaxOn a.omega_nonempty h.cont.1.continuousOn
    have hw : ∀ z ∈ omega4 y, f z ≤ f x := fun z hz => hm hz
    exact ⟨x,hx,a.stat_max (fun _ _ => h.cont.1.continuousAt) h.cont.2
      (fun t ht => h.der (a.deriv t ht)) hx hw,hw⟩
  · intro f g h
    obtain ⟨x,hx,hm⟩ := a.omega_compact.exists_isMinOn a.omega_nonempty h.cont.1.continuousOn
    have hw : ∀ z ∈ omega4 y, f x ≤ f z := fun z hz => hm hz
    exact ⟨x,hx,a.stat_min (fun _ _ => h.cont.1.continuousAt) h.cont.2
      (fun t ht => h.der (a.deriv t ht)) hx hw,hw⟩

theorem Arc.away {b : ℝ} {y : ℝ → Pt} (a : Arc b y) (x : Pt) (hx : x ∈ omega4 y) :
    0 < x 0 := by
  let W (z : Pt) := max (z 0) (gain b z)
  have hc : Continuous W := (continuous_apply 0).max (gain_cont b)
  obtain ⟨z,hz,hm⟩ := a.omega_compact.exists_isMinOn a.omega_nonempty hc.continuousOn
  have pos : 0 < W z := by
    rcases (a.zone.nx z hz).eq_or_lt with he|hl
    · have hgain := a.zone.face hz he.symm
      exact lt_of_lt_of_le ((ell_pos a.hp a.zone.bu).trans_eq hgain.symm) (le_max_right _ _)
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

/- PolyDiff -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 2500000

theorem K.cont (k : K) : Continuous k.atPt := by unfold K.atPt; fun_prop
theorem Cov.cont {p : MP} {f : Pt → ℝ} (h : Cov p f) : Continuous f := by
  induction h with
  | nil => exact continuous_const
  | @cons t p a f ht _ ih => exact (continuous_const.mul t.1.cont).add ih
theorem VC.cont {v : MV} {g : Field} (h : VC v g) : Continuous g :=
  continuous_pi (fun i => (h i).cont)
theorem lin_cont (a : Pt) : Continuous (lin a) := by unfold lin; fun_prop
theorem mv_cont (T : Mat) : Continuous (mv T) := continuous_pi (fun i => lin_cont (T i))

theorem K.der (k : K) {x : ℝ → Pt} {t : ℝ} {w : Pt} (h : HasDerivAt x w t) :
    HasDerivAt (fun u => k.atPt (x u)) (lin (k.grad (x t)) w) t := by
  have d := hasDerivAt_pi.mp h
  apply ((((d 0).fun_pow k.a).fun_mul ((d 1).fun_pow k.b)).fun_mul
    ((d 2).fun_pow k.c) |>.fun_mul ((d 3).fun_pow k.d)).congr_deriv
  simp [lin,K.grad,K.ex,K.down,K.atPt]
  ring

theorem Jet.der {p : MP} {f : Pt → ℝ} {g : Field} (h : Jet p f g)
    {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => f (x u)) (lin (g (x t)) w) t := by
  induction h with
  | nil => simpa [lin] using hasDerivAt_const (x:=t) (c:=(0:ℝ))
  | @cons r p a f g ht _ ih =>
    apply (((r.1.der d).const_mul a).add ih).congr_deriv
    unfold lin
    ring

theorem lin_der (a : Pt) {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => lin a (x u)) (lin a w) t := by
  have h := hasDerivAt_pi.mp d
  exact ((h 0).const_mul (a 0)).add (((h 1).const_mul (a 1)).add
    (((h 2).const_mul (a 2)).add ((h 3).const_mul (a 3))))
theorem mv_der (T : Mat) {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => mv T (x u)) (mv T w) t :=
  hasDerivAt_pi.mpr (fun i => lin_der (T i) d)

theorem potQ_der (A : Basis4) {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => potQ A (x u)) (lin (gradQ A (x t)) w) t := by
  have h := hasDerivAt_pi.mp d
  have a := ((lin_der (A.T 0) d).fun_pow 2).const_mul (-(sw A.B/2))
  have b := (((h 0).fun_pow 2).add ((h 1).fun_pow 2)).const_mul aG0
  have c := ((h 2).fun_pow 2).const_mul aG1
  have e := ((h 2).const_mul aG2).fun_mul (h 3)
  have f := ((h 3).fun_pow 2).const_mul aG3
  apply ((((a.add b).add c).add e).add f).congr_deriv
  simp [lin,gradQ,gradK,mv]
  ring

theorem potC_der (c : Pt) {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => potC c (x u)) (lin (gradC c (x t)) w) t := by
  have h := hasDerivAt_pi.mp d
  have a := ((h 0).fun_pow 3).const_mul (c 0)
  have b := (((h 0).fun_pow 2).const_mul (c 1)).fun_mul (h 1)
  have e := ((h 0).const_mul (c 2)).fun_mul ((h 1).fun_pow 2)
  have f := ((h 1).fun_pow 3).const_mul (c 3)
  apply (((a.add b).add e).add f).congr_deriv
  simp [lin,gradC]
  ring

noncomputable def pot1 (A : Basis4) (m : Pt → ℝ) (x : Pt) :=
  potQ A x + potC (cor A) x + m x
theorem pot1_der (A : Basis4) {m : Pt → ℝ} {v : Field} (hm : Jet mixedPol m v)
    {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivAt x w t) :
    HasDerivAt (fun u => pot1 A m (x u)) (lin (hiG A v (x t)) w) t := by
  apply (((potQ_der A d).add (potC_der (cor A) d)).add (hm.der d)).congr_deriv
  unfold hiG grad1
  rw [lin_add4,lin_add4]
end AGlob

/- Energy -/
namespace AGlob
open Set Filter Topology
set_option maxHeartbeats 3200000

noncomputable def xi4 (A : Basis4) (x : Pt) := mv A.S (center x)
noncomputable def lyap (A : Basis4) (b : ℝ) (f m : Pt → ℝ) (x : Pt) :=
  sw b * (x 0 - 1 - Real.log (x 0)) +
    (1-b/A.B)*f (xi4 A x) + (b/A.B)*pot1 A m (xi4 A x)
theorem xi4_cont (A : Basis4) : Continuous (xi4 A) :=
  (mv_cont A.S).comp (show Continuous center from
    continuous_pi (fun i => (continuous_apply i).sub continuous_const))

theorem pot1_cont (A : Basis4) {m : Pt → ℝ} (hm : Continuous m) : Continuous (pot1 A m) := by
  unfold pot1 potQ potC mv lin
  fun_prop

theorem lyap_ca (A : Basis4) (b : ℝ) {f m : Pt → ℝ} (hf : Continuous f) (hm : Continuous m)
    {x : Pt} (hx : 0 < x 0) : ContinuousAt (lyap A b f m) x := by
  have hp := xi4_cont A
  have e : ContinuousAt (fun z : Pt => z 0) x := (continuous_apply 0).continuousAt
  exact ((continuousAt_const.mul ((e.sub continuousAt_const).sub (e.log hx.ne'))).add
    (continuousAt_const.mul (hf.comp hp).continuousAt)).add
    (continuousAt_const.mul ((pot1_cont A hm).comp hp).continuousAt)

theorem lin_comp {u v : Field} (hu : Continuous u) (hv : Continuous v) :
    Continuous (fun x => lin (u x) (v x)) := by
  have d (i : Fin 4) : Continuous (fun x => u x i * v x i) :=
    ((continuous_apply i).comp hu).mul ((continuous_apply i).comp hv)
  exact (d 0).add ((d 1).add ((d 2).add (d 3)))

theorem origF_cont (T S : Mat) (p q : ℝ) : Continuous (origF T S p q) := by
  have hw : Continuous (vx p q) := by
    apply continuous_pi
    intro i
    fin_cases i <;> simp [vx,jx,nx,j0,kon] <;> fun_prop
  exact (mv_cont S).comp (hw.comp (mv_cont T))

theorem hiG_cont (A : Basis4) {v : Field} (hv : Continuous v) : Continuous (hiG A v) := by
  apply continuous_pi
  intro i
  apply Continuous.add _ ((continuous_apply i).comp hv)
  fin_cases i <;> simp [gradQ,gradK,gradC,mv,lin] <;> fun_prop

theorem xi4_der {A : Basis4} (h : Exact4 A) {b : ℝ} {y : ℝ → Pt} (a : Arc b y)
    (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun s => xi4 A (y s)) (origF A.T A.S (pw b) (qw b) (xi4 A (y t))) t := by
  have d : HasDerivAt (fun s => center (y s)) (flow b (y t)) t :=
    hasDerivAt_pi.mpr (fun i => (hasDerivAt_pi.mp (a.deriv t ht) i).sub_const 1)
  apply (mv_der A.S d).congr_deriv
  unfold origF xi4
  rw [h.invTS,field_center a.hp]

end AGlob

/- Extracts of @rdrd111 PR #1127, including the Euler existence and uniqueness proofs. -/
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
namespace AGlob
open Bio.oncolytic_virotherapy_abernathy_conjecture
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
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

variable {N T : ℝ} {y : Path}
def StablePhase (N : ℝ) (y : Path) : Prop :=
  ∀ ε > 0, ∀ᶠ z in 𝓝 (y 0), ∀ x : Path, IsSolution N x → x 0 = z →
    ∀ t, 0 ≤ t → Metric.infDist (x t) (range y) < ε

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

/-- A global form of part (b), including a positive periodic solution,
stability at its chosen phase, and attraction outside the stable set. -/
def PeriodicRegime (N : ℝ) : Prop :=
  ∀ p : State, IsPosEquilibrium N p → ∃ T : ℝ, ∃ y : Path, Cycle N T y ∧
    ∀ x : Path, IsSolution N x → 0 < U (x 0) → x 0 ∉ StableSet N p → Attracted x y

end
end AGlob.Basin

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

end
end AGlob.Basin

/-!
Limit sets of bounded families of trajectories for one fixed parameter.
Time translations permit the same interior-time argument as in part (a).
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

structure Sweep (N : ℝ) (K : Set State) : Prop where
  compact : IsCompact K
  ne : K.Nonempty
  pass : ∀ z ∈ K, ∃ x : Path, IsSolution N x ∧ x 1 = z ∧ ∀ t, 0 ≤ t → x t ∈ K

variable {N : ℝ} {K J : Set State} {x : Path}

theorem Sweep.union (a : Sweep N K) (b : Sweep N J) : Sweep N (K ∪ J) := by
  refine ⟨a.compact.union b.compact,a.ne.mono subset_union_left,?_⟩
  rintro z (h|h)
  · obtain ⟨x,hx,e,m⟩ := a.pass _ h
    exact ⟨x,hx,e,fun t ht => Or.inl (m t ht)⟩
  · obtain ⟨x,hx,e,m⟩ := b.pass _ h
    exact ⟨x,hx,e,fun t ht => Or.inr (m t ht)⟩

theorem Sweep.forward (a : Sweep N K) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hx : IsSolution N x) (h0 : x 0 ∈ K) {t : ℝ} (ht : 0 ≤ t) : x t ∈ K := by
  obtain ⟨y,hy,e,m⟩ := a.pass _ h0
  have eq : x t = y (1+t) :=
    unique hn hx (shift_sol hy zero_le_one) (by rw [add_zero,e]) ht
  rw [eq]
  exact m _ (add_nonneg zero_le_one ht)

theorem Sweep.nonneg (a : Sweep N K) {z : State} (hz : z ∈ K) : InNonnegOrthant z := by
  obtain ⟨x,hx,rfl,_⟩ := a.pass _ hz
  exact hx.1 1 zero_le_one

theorem Sweep.singleton {p : State} (hp : IsPosEquilibrium N p) : Sweep N {p} := by
  have e : IsSolution N (fun _ => p) :=
    ⟨fun _ _ i => (hp.1 i).le,fun t _ => by rw [hp.2]; exact hasDerivWithinAt_const _ _ _⟩
  exact ⟨isCompact_singleton,singleton_nonempty _,fun _ h =>
    ⟨_,e,(mem_singleton_iff.mp h).symm,fun _ _ => mem_singleton _⟩⟩

/-- An elementary compactness criterion for eventual membership. -/
theorem late_open {ι : Type*} {f : ι → State} {l : Filter ι} (hK : IsCompact K)
    (ev : ∀ᶠ i in l, f i ∈ K) (hJ : IsOpen J)
    (inc : ∀ z, MapClusterPt z l f → z ∈ J) : ∀ᶠ i in l, f i ∈ J := by
  by_contra no
  have freq : ∃ᶠ i in l, f i ∈ K ∩ Jᶜ := by
    have hh : ∃ᶠ i in l, f i ∉ J := not_eventually.mp no
    exact (hh.and_eventually ev).mono (fun _ h => ⟨h.2,h.1⟩)
  obtain ⟨z,hz,h⟩ := (hK.inter_right hJ.isClosed_compl).exists_mapClusterPt_of_frequently freq
  exact hz.2 (inc _ h)

namespace Family
variable {ι : Type*} {f : ι → Path}

def later (ι : Type*) : Filter (ι × ℝ) := comap Prod.snd atTop
def eval (f : ι → Path) (i : ι × ℝ) := f i.1 i.2
def lim (f : ι → Path) := {z | MapClusterPt z (later ι) (eval f)}

theorem clock : Tendsto Prod.snd (later ι) atTop := tendsto_comap

theorem shift (s : ℝ) :
    Tendsto (fun i : ι × ℝ => (i.1,i.2+s)) (later ι) (later ι) :=
  tendsto_comap_iff.mpr (tendsto_atTop_add_const_right _ _ clock)

theorem emb (i : ι) : Tendsto (fun t => (i,t)) atTop (later ι) :=
  tendsto_comap_iff.mpr tendsto_id

theorem bounds (h : ∀ i t, 0 ≤ t → f i t ∈ K) :
    ∀ᶠ i in later ι, eval f i ∈ K := by
  filter_upwards [clock.eventually (eventually_ge_atTop (0:ℝ))] with i hi
  exact h i.1 _ hi

theorem subset (hK : IsCompact K) (h : ∀ i t, 0 ≤ t → f i t ∈ K) : lim f ⊆ K :=
  fun _ hz => hK.isClosed.mem_of_mapClusterPt hz (bounds h)

theorem sweep [Nonempty ι] (hn : N ∈ Ioo (0:ℝ) δ_V) (sol : ∀ i, IsSolution N (f i))
    (hK : IsCompact K) (bound : ∀ i t, 0 ≤ t → f i t ∈ K) : Sweep N (lim f) := by
  have : (later ι).NeBot := (emb (Classical.arbitrary ι)).neBot
  have closed : IsClosed (lim f) := isClosed_setOfPred_clusterPt (f:=map (eval f) (later ι))
  obtain ⟨p,_,hp⟩ := hK.exists_mapClusterPt_of_frequently (bounds bound).frequently
  refine ⟨hK.of_isClosed_subset closed (subset hK bound),⟨p,hp⟩,?_⟩
  intro z hz
  let L := comap (eval f) (𝓝 z) ⊓ later ι
  have : L.NeBot := neBot_inf_comap_iff_map'.mpr hz
  let u (i : ι × ℝ) := i.2+(-1)
  let w (i : ι × ℝ) (s : ℝ) := f i.1 (u i+s)
  have l : L ≤ later ι := inf_le_right
  have times : ∀ᶠ i in L, 0 ≤ u i :=
    (tendsto_atTop_add_const_right L (-1) (clock.mono_left l)).eventually
      (eventually_ge_atTop 0)
  have kept : ∀ᶠ i in L, w i 0 ∈ K := by
    filter_upwards [times] with i hi
    simpa only [w,add_zero] using bound i.1 _ hi
  obtain ⟨q,_,cl⟩ := hK.exists_mapClusterPt_of_frequently kept.frequently
  let Q := comap (fun i => w i 0) (𝓝 q) ⊓ L
  have : Q.NeBot := neBot_inf_comap_iff_map'.mpr cl
  have ql : Q ≤ L := inf_le_right
  have ws : ∀ᶠ i in Q, IsSolution N (w i) := by
    filter_upwards [times.filter_mono ql] with i hi
    exact shift_sol (sol i.1) hi
  have nn : InNonnegOrthant q := by
    intro j
    have hc : IsClosed {v : State | 0 ≤ v j} := isClosed_le continuous_const (continuous_apply _)
    apply hc.mem_of_mapClusterPt cl
    filter_upwards [times] with i hi
    exact (shift_sol (sol i.1) hi).1 0 le_rfl j
  obtain ⟨y,e,hy,_,_⟩ := Entry.initial_value hn.1 hn.2 nn
  have start : Tendsto (fun i => w i 0) Q (𝓝 (y 0)) := by
    rw [e]
    exact tendsto_inf_left tendsto_comap
  have track (s : ℝ) (hs : 0 ≤ s) : Tendsto (fun i => w i s) Q (𝓝 (y s)) :=
    finite_limit (a:=fun _ => N) (w:=w) hn hy tendsto_const_nhds start ws hs
  refine ⟨y,hy,?_,?_⟩
  · have rz : Tendsto (eval f) L (𝓝 z) := tendsto_inf_left tendsto_comap
    have ry : Tendsto (eval f) Q (𝓝 (y 1)) := by
      change Tendsto (fun i => f i.1 i.2) Q (𝓝 (y 1))
      simpa only [w,u,neg_add_cancel_right] using track 1 zero_le_one
    exact tendsto_nhds_unique ry (rz.mono_left ql)
  intro s hs
  have k := ((shift s).comp (shift (-1))).mono_left (ql.trans l)
  exact MapClusterPt.of_comp k (track s hs).mapClusterPt

theorem uniform (hK : IsCompact K) (bound : ∀ i t, 0 ≤ t → f i t ∈ K)
    (hJ : IsOpen J) (sub : lim f ⊆ J) :
    ∃ T : ℝ, 0 ≤ T ∧ ∀ i t, T ≤ t → f i t ∈ J := by
  have ev := late_open hK (bounds bound) hJ (fun _ h => sub h)
  obtain ⟨U,hU,m⟩ := mem_comap.mp ev
  obtain ⟨T,ht⟩ := mem_atTop_sets.mp hU
  exact ⟨max 0 T,le_max_left _ _,fun i t h =>
    @m (i,t) (ht t ((le_max_right _ _).trans h))⟩

end Family

theorem sweep_omega (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x) : Sweep N (omega4 x) := by
  obtain ⟨K,hK,b⟩ := sol_box hx
  let f (_ : Unit) := x
  have a : Family.lim f = omega4 x := by
    ext z
    constructor
    · exact fun hz => MapClusterPt.of_comp Family.clock hz
    · exact fun hz => MapClusterPt.of_comp (Family.emb ()) hz
  rw [←a]
  exact Family.sweep hn (fun _ => hx) hK (fun _ => b)

end
end AGlob.Basin


/-!
Cone separation for the inner normal-form chart. All estimates in this
interface concern individual physical states and derivatives there, or
pairs of such states. None asserts that a limit set is a cycle.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

/-- Two real central coordinates and two stable coordinates. -/
structure Frame where
  a : State → ℝ
  b : State → ℝ
  s : Fin 2 → State → ℝ

namespace Frame
variable (f : Frame)
def R (z : State) := (f.a z)^2+(f.b z)^2
def X (z : State) := f.a z / Real.sqrt (f.R z)
def Y (z : State) := f.b z / Real.sqrt (f.R z)
def gap (j : Fin 2) (z w : State) :=
  (f.s j z-f.s j w)^2-((f.a z-f.a w)^2+(f.b z-f.b w)^2)
def tight (z w : State) : Prop := ∀ j, f.gap j z w < 0
def same (z w : State) : Prop := f.X z = f.X w ∧ f.Y z = f.Y w

theorem unit {z : State} (h : 0 < f.R z) : (f.X z)^2+(f.Y z)^2 = 1 := by
  rw [X,Y,div_pow,div_pow,←add_div,Real.sq_sqrt h.le]
  exact div_self h.ne'

theorem positive {p z : State} (h : f.tight z p) (e : f.a p = 0 ∧ f.b p = 0) : 0 < f.R z := by
  have t := h 0
  rw [gap,e.1,e.2,sub_zero,sub_zero] at t
  exact lt_of_le_of_lt (sq_nonneg _) (sub_neg.mp t)

theorem symm (j : Fin 2) (z w : State) : f.gap j z w = f.gap j w z := by
  unfold gap
  ring

theorem eq_radius {p q : State} (h : f.tight p q) (e : f.same p q)
    (pp : 0 < f.R p) (r : f.R p = f.R q) : False := by
  have a := e.1
  have b := e.2
  rw [X,X,←r] at a
  rw [Y,Y,←r] at b
  have k := (Real.sqrt_pos.mpr pp).ne'
  have t := h 0
  rw [gap,(div_left_inj' k).mp a,(div_left_inj' k).mp b,sub_self,sub_self] at t
  linarith only [t,sq_nonneg (f.s 0 p - f.s 0 q)]

end Frame

/-- Immediate forward viability at a closed boundary. -/
def Inward (N : ℝ) (D : Set State) : Prop :=
  ∀ x : Path, IsSolution N x → x 0 ∈ D → ∀ᶠ t in 𝓝[>] (0:ℝ), x t ∈ D

structure Polar (N : ℝ) (p : State) where
  param : N ∈ Ioo (0:ℝ) δ_V
  eq : IsPosEquilibrium N p
  D : Set State
  compact : IsCompact D
  center : p ∈ D
  inward : Inward N D
  f : Frame
  zero : f.a p = 0 ∧ f.b p = 0
  ca : ContinuousOn f.a D
  cb : ContinuousOn f.b D
  cs : ∀ j, ContinuousOn (f.s j) D
  /-- Strict forward decrease on the active side of the difference cone. -/
  cone : ∀ {x y : Path} {t : ℝ}, IsSolution N x → IsSolution N y → 0 < t →
    x t ∈ D → y t ∈ D → x t ≠ y t → ∀ j, 0 ≤ f.gap j (x t) (y t) →
    (∀ i, f.gap i (x t) (y t) ≤ f.gap j (x t) (y t)) →
    ∃ d < 0, HasDerivAt (fun v => f.gap j (x v) (y v)) d t
  /-- A physical state inside the central cone away from its vertex. -/
  seed : ∃ z ∈ D, InNonnegOrthant z ∧ 0 < U z ∧ 0 < f.R z ∧ f.tight z p
  dr : State → ℝ
  cr : ContinuousOn dr D
  radial : ∀ {x : Path} {t : ℝ}, IsSolution N x → 0 < t → x t ∈ D →
    HasDerivAt (fun v => f.R (x v)) (dr (x t)) t
  expand : ∃ r > 0, ∀ z ∈ D, 0 < f.R z → f.R z ≤ r →
    (∀ j, f.gap j z p ≤ 0) → 0 < dr z
  speed : State → ℝ
  spin : ∀ z ∈ D, f.tight z p → 0 < speed z
  direction : ∀ {x : Path} {t : ℝ}, IsSolution N x → 0 < t → x t ∈ D → f.tight (x t) p →
    HasDerivAt (fun v => f.X (x v)) (-f.Y (x t)*speed (x t)) t ∧
    HasDerivAt (fun v => f.Y (x v)) (f.X (x t)*speed (x t)) t
  slower : ∀ z ∈ D, ∀ w ∈ D, f.tight z p → f.tight w p → f.tight z w →
    f.same z w → f.R z < f.R w →
    (∃ v ∈ D, f.tight v p ∧ f.R v ≤ f.R w ∧ dr v = 0) →
    (dr w/f.R w)/speed w < (dr z/f.R z)/speed z

namespace Polar
variable {N : ℝ} {p : State} {K : Set State} (c : Polar N p)

theorem cR : ContinuousOn c.f.R c.D := (c.ca.pow 2).add (c.cb.pow 2)
theorem cgap (j : Fin 2) :
    ContinuousOn (fun z : State × State => c.f.gap j z.1 z.2) (c.D ×ˢ c.D) := by
  have d {g : State → ℝ} (h : ContinuousOn g c.D) :
      ContinuousOn (fun z : State × State => (g z.1-g z.2)^2) (c.D ×ˢ c.D) :=
    ((h.comp continuous_fst.continuousOn (fun _ hz => hz.1)).sub
      (h.comp continuous_snd.continuousOn (fun _ hz => hz.2))).pow _
  exact (d (c.cs j)).sub ((d c.ca).add (d c.cb))

theorem cbase (j : Fin 2) : ContinuousOn (fun z => c.f.gap j z p) c.D :=
  (c.cgap j).comp (continuousOn_id.prodMk continuousOn_const) (fun _ hz => ⟨hz,c.center⟩)

/-- The difference cone holds across the entire compact set. A positive
maximum of either gap, or zero at distinct states, contradicts its negative
derivative on the two synchronized arcs. -/
theorem separated (h : Sweep N K) (sub : K ⊆ c.D) {z w : State}
    (hz : z ∈ K) (hw : w ∈ K) (ne : z ≠ w) : c.f.tight z w := by
  let G (j : Fin 2) (v : State × State) := c.f.gap j v.1 v.2
  let m (v : State × State) := max (G 0 v) (G 1 v)
  have cm : ContinuousOn m (K ×ˢ K) :=
    fun v hv => (((c.cgap 0 v ⟨sub hv.1,sub hv.2⟩).tendsto.max
      (c.cgap 1 v ⟨sub hv.1,sub hv.2⟩).tendsto).mono_left
        (nhdsWithin_mono _ (fun _ h => ⟨sub h.1,sub h.2⟩)))
  have mb (j : Fin 2) (v : State × State) : G j v ≤ m v := by
    fin_cases j
    · exact le_max_left _ _
    · exact le_max_right _ _
  have impossible (j : Fin 2) (v : State × State) (hv : v ∈ K ×ˢ K)
      (e : v.1 ≠ v.2) (nn : 0 ≤ G j v) (mx : ∀ u ∈ K ×ˢ K, m u ≤ G j v) : False := by
    obtain ⟨a,ha,ea,ma⟩ := h.pass _ hv.1
    obtain ⟨b,hb,eb,mb'⟩ := h.pass _ hv.2
    have ma' : IsLocalMax (fun t => c.f.gap j (a t) (b t)) 1 := by
      filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
      rw [ea,eb]
      exact (mb j (a t,b t)).trans (mx _ ⟨ma _ ht.le,mb' _ ht.le⟩)
    have ic := c.cone ha hb zero_lt_one (sub (ma 1 zero_le_one)) (sub (mb' 1 zero_le_one))
    obtain ⟨_,lt,der⟩ := ic (by rwa [ea,eb]) j (by rw [ea,eb]; exact nn)
      (fun i => by rw [ea,eb]; exact (mb i v).trans (mx v hv))
    exact lt.ne (ma'.hasDerivAt_eq_zero der)
  intro j
  by_contra hn
  have pos : 0 ≤ G j (z,w) := le_of_not_gt hn
  obtain ⟨v,hv,mx⟩ := (h.compact.prod h.compact).exists_isMaxOn ⟨(z,w),hz,hw⟩ cm
  have choose (i : Fin 2) (hi : m v = G i v) : False := by
    have ge : 0 ≤ G i v := pos.trans ((mb j _).trans ((mx ⟨hz,hw⟩).trans hi.le))
    by_cases e : v.1 = v.2
    · have eq : G i v = 0 := by simp [G,Frame.gap,e]
      exact impossible j (z,w) ⟨hz,hw⟩ ne pos (fun _ h' => (mx h').trans
        (hi.le.trans (eq.le.trans pos)))
    · exact impossible i v hv e ge (fun _ h' => (mx h').trans hi.le)
  rcases le_total (G 0 v) (G 1 v) with e|e
  · exact choose 1 (max_eq_right e)
  · exact choose 0 (max_eq_left e)

theorem tight (h : Sweep N K) (sub : K ⊆ c.D) {z : State} (hz : z ∈ K) (ne : z ≠ p) :
    c.f.tight z p :=
  c.separated (h.union (Sweep.singleton c.eq)) (union_subset sub (singleton_subset_iff.mpr c.center))
    (Or.inl hz) (Or.inr (mem_singleton p)) ne

end Polar
end
end AGlob.Basin


/-! Local scalar comparison on a common ray, without choosing a global angle. -/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1600000

theorem before_pos {f : ℝ → ℝ} {a d : ℝ} (h : HasDerivAt f d a) (hd : 0 < d) :
    ∀ᶠ t in 𝓝[<] a, f t < f a := by
  have l := (hasDerivAt_iff_tendsto_slope_left_right.mp h).1
  filter_upwards [l.eventually (eventually_gt_nhds hd),self_mem_nhdsWithin] with t ht he
  change 0 < slope f a t at ht
  rw [slope_comm,slope_def_field] at ht
  have g := (lt_div_iff₀ (sub_pos.mpr (show t < a from he))).mp ht
  simpa only [zero_mul,sub_pos] using g

theorem before_neg {f : ℝ → ℝ} {a d : ℝ} (h : HasDerivAt f d a) (hd : d < 0) :
    ∀ᶠ t in 𝓝[<] a, f a < f t := by
  simpa only [Pi.neg_apply,neg_lt_neg_iff] using before_pos h.neg (neg_pos.mpr hd)

theorem left_image {g : ℝ → ℝ} {P : ℝ → Prop} {d : ℝ}
    (cg : ContinuousOn g (Ici 0)) (e : g 1 = 0)
    (der : HasDerivAt g d 1) (hd : 0 < d) (hp : ∀ᶠ t in 𝓝[<] 1, P t) :
    ∀ᶠ v in 𝓝[<] (0:ℝ), ∃ t, 0 < t ∧ g t = v ∧ P t := by
  obtain ⟨R,hR,nb⟩ := Metric.eventually_nhds_iff.mp (eventually_nhdsWithin_iff.mp hp)
  have f : ∀ᶠ t in 𝓝[<] (1:ℝ), t ∈ Ioo (max 0 (1-R)) 1 :=
    Ioo_mem_nhdsLT (max_lt zero_lt_one (by linarith))
  obtain ⟨l,⟨pl,lt⟩,gl⟩ := (f.and (before_pos der hd)).exists
  obtain ⟨lp,lo⟩ := max_lt_iff.mp pl
  filter_upwards [Ioo_mem_nhdsLT (gl.trans_eq e)] with v hv
  obtain ⟨t,ht,eq⟩ := intermediate_value_Icc lt.le
    (cg.mono (Icc_subset_Ici_self.trans (Ici_subset_Ici.mpr lp.le)))
    (show v ∈ Icc (g l) (g 1) from ⟨hv.1.le,by rw [e]; exact hv.2.le⟩)
  have st : t < 1 := lt_of_le_of_ne ht.2 (by
    intro ht
    rw [ht,e] at eq
    exact hv.2.ne' eq)
  have d0 : dist t 1 < R := by rw [Real.dist_eq,abs_lt]; constructor <;> linarith only [lo,ht.1,st,hR]
  exact ⟨t,lp.trans_le ht.1,eq,nb d0 st⟩

namespace Frame
variable (f : Frame)

def dot (u v : ℝ) (z : State) := u*f.X z+v*f.Y z
def cross (u v : ℝ) (z : State) := u*f.Y z-v*f.X z
def height (z : State) := Real.log (f.R z)

theorem circle {u v : ℝ} (hv : u^2+v^2 = 1) {z : State} (h : 0 < f.R z) :
    (f.dot u v z)^2+(f.cross u v z)^2 = 1 := by
  rw [dot,cross,show (1:ℝ) = (u^2+v^2)*((f.X z)^2+(f.Y z)^2) by rw [hv,f.unit h,one_mul]]
  ring

theorem recover {u v : ℝ} (hu : u^2+v^2 = 1) (z : State) :
    f.X z = u*f.dot u v z - v*f.cross u v z ∧
    f.Y z = v*f.dot u v z + u*f.cross u v z := by
  unfold dot cross
  constructor
  · linear_combination -(f.X z)*hu
  · linear_combination -(f.Y z)*hu

theorem same_of_cross {u v : ℝ} (hu : u^2+v^2 = 1) {z w : State}
    (hz : 0 < f.R z) (hw : 0 < f.R w) (pz : 0 < f.dot u v z)
    (pw : 0 < f.dot u v w) (eq : f.cross u v z = f.cross u v w) : f.same z w := by
  have g := f.circle hu hz
  rw [eq] at g
  have d : f.dot u v z = f.dot u v w := by
    exact (sq_eq_sq₀ pz.le pw.le).mp (by linarith only [g,f.circle hu hw])
  obtain ⟨a,b⟩ := f.recover hu z
  rw [eq,d] at a b
  exact ⟨a.trans (f.recover hu w).1.symm,b.trans (f.recover hu w).2.symm⟩

end Frame

/-- An interior-time invariant compact set in the inner chart with no equilibrium. -/
structure Revolving {N : ℝ} {p : State} (c : Polar N p) (K : Set State) : Prop extends Sweep N K where
  sub : K ⊆ c.D
  away : p ∉ K

namespace Revolving
variable {N : ℝ} {p : State} {c : Polar N p} {K J : Set State} (h : Revolving c K)
variable {z : State} {x : Path}

theorem union (a : Revolving c K) (b : Revolving c J) : Revolving c (K ∪ J) :=
  ⟨a.toSweep.union b.toSweep,union_subset a.sub b.sub,fun h => h.elim a.away b.away⟩

theorem tight (h : Revolving c K) (hz : z ∈ K) : c.f.tight z p :=
  c.tight h.toSweep h.sub hz (fun e => h.away (e ▸ hz))

theorem rp (h : Revolving c K) (hz : z ∈ K) : 0 < c.f.R z :=
  c.f.positive (h.tight hz) c.zero

theorem cx (h : Revolving c K) : ContinuousOn c.f.X K :=
  (c.ca.mono h.sub).div (c.cR.mono h.sub).sqrt (fun _ hz => (Real.sqrt_pos.mpr (h.rp hz)).ne')
theorem cy (h : Revolving c K) : ContinuousOn c.f.Y K :=
  (c.cb.mono h.sub).div (c.cR.mono h.sub).sqrt (fun _ hz => (Real.sqrt_pos.mpr (h.rp hz)).ne')
theorem ch (h : Revolving c K) : ContinuousOn c.f.height K :=
  (c.cR.mono h.sub).log (fun _ hz => (h.rp hz).ne')
theorem cdot (h : Revolving c K) (u v : ℝ) : ContinuousOn (c.f.dot u v) K :=
  (continuousOn_const.mul h.cx).add (continuousOn_const.mul h.cy)
theorem ccross (h : Revolving c K) (u v : ℝ) : ContinuousOn (c.f.cross u v) K :=
  (continuousOn_const.mul h.cy).sub (continuousOn_const.mul h.cx)

theorem dot_der (h : Revolving c K) (u v : ℝ) (hx : IsSolution N x) {t : ℝ} (ht : 0 < t)
    (m : x t ∈ K) :
    HasDerivAt (fun s => c.f.dot u v (x s)) (-(c.f.cross u v (x t))*c.speed (x t)) t := by
  obtain ⟨dx,dy⟩ := c.direction hx ht (h.sub m) (h.tight m)
  apply ((dx.const_mul u).add (dy.const_mul v)).congr_deriv
  unfold Frame.cross
  ring

theorem cross_der (h : Revolving c K) (u v : ℝ) (hx : IsSolution N x) {t : ℝ} (ht : 0 < t)
    (m : x t ∈ K) :
    HasDerivAt (fun s => c.f.cross u v (x s)) (c.f.dot u v (x t)*c.speed (x t)) t := by
  obtain ⟨dx,dy⟩ := c.direction hx ht (h.sub m) (h.tight m)
  apply ((dy.const_mul u).sub (dx.const_mul v)).congr_deriv
  unfold Frame.dot
  ring

end Revolving
end
end AGlob.Basin


/-!
Comparison by a local scalar projection. At a putative positive maximum
of log(R_outer/R_inner), tilt both log radii by the same multiple of the
signed transverse projection. The derivatives have opposite signs. Any
small common negative projection gives a strictly larger difference.
-/
namespace AGlob.Basin.Revolving
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2100000

variable {N : ℝ} {p : State} {c : Polar N p} {K : Set State}
  {z w : State} {u v : ℝ}

def slopeAt (c : Polar N p) (z : State) := (c.dr z / c.f.R z) / c.speed z

theorem earlier (h : Revolving c K) (hz : z ∈ K) (ex : c.f.X z = u)
    (ey : c.f.Y z = v) (k : ℝ) :
    ∀ᶠ r in 𝓝[<] (0:ℝ), ∃ q ∈ K,
      c.f.cross u v q = r ∧ 0 < c.f.dot u v q ∧
      (k < slopeAt c z → c.f.height q - k*r < c.f.height z) ∧
      (slopeAt c z < k → c.f.height z < c.f.height q - k*r) := by
  obtain ⟨x,hx,e,m⟩ := h.pass _ hz
  have zero : c.f.cross u v (x 1) = 0 := by rw [Frame.cross,e,ex,ey]; ring
  have one : c.f.dot u v (x 1) = 1 := by
    rw [Frame.dot,e,←ex,←ey,←sq,←sq]
    exact c.f.unit (h.rp hz)
  have so := c.spin z (h.sub hz) (h.tight hz)
  have der := h.cross_der u v hx zero_lt_one (m 1 zero_le_one)
  rw [one,e,one_mul] at der
  have dr := (c.radial hx zero_lt_one (h.sub (m 1 zero_le_one))).log (h.rp (m 1 zero_le_one)).ne'
  rw [e] at dr
  let F (t : ℝ) := c.f.height (x t)-k*c.f.cross u v (x t)
  have sub : HasDerivAt F (c.dr z/c.f.R z - k*c.speed z) 1 :=
    dr.sub (der.const_mul k)
  have F1 : F 1 = c.f.height z := by unfold F; rw [zero,e,mul_zero,sub_zero]
  let P (t : ℝ) := 0 < c.f.dot u v (x t) ∧
    (k < slopeAt c z → F t < c.f.height z) ∧ (slopeAt c z < k → c.f.height z < F t)
  have a : ∀ᶠ t in 𝓝[<] (1:ℝ), P t := by
    have d := (h.dot_der u v hx zero_lt_one (m 1 zero_le_one)).continuousAt
    have pos := d.eventually (eventually_gt_nhds (show 0 < c.f.dot u v (x 1) by rw [one]; norm_num))
    have l : ∀ᶠ t in 𝓝[<] (1:ℝ), k < slopeAt c z → F t < c.f.height z := by
      by_cases hl : k < slopeAt c z
      · have bl := before_pos sub (sub_pos.mpr ((lt_div_iff₀ so).mp hl))
        rw [F1] at bl
        exact bl.mono (fun _ b _ => b)
      · exact Eventually.of_forall (fun _ u => (hl u).elim)
    have r : ∀ᶠ t in 𝓝[<] (1:ℝ), slopeAt c z < k → c.f.height z < F t := by
      by_cases hr : slopeAt c z < k
      · have br := before_neg sub (sub_neg.mpr ((div_lt_iff₀ so).mp hr))
        rw [F1] at br
        exact br.mono (fun _ b _ => b)
      · exact Eventually.of_forall (fun _ u => (hr u).elim)
    exact (pos.filter_mono nhdsWithin_le_nhds).and (l.and r)
  have cg : ContinuousOn (fun t => c.f.cross u v (x t)) (Ici 0) :=
    (h.ccross u v).comp (sol_cont hx) (fun _ ht => m _ ht)
  filter_upwards [left_image cg zero der so a] with r hr
  obtain ⟨t,ht,rfl,k⟩ := hr
  exact ⟨_,m t ht.le,rfl,k⟩

theorem improve (h : Revolving c K) (hz : z ∈ K) (hw : w ∈ K)
    (al : c.f.same z w) (lt : c.f.height z < c.f.height w) :
    ∃ a ∈ K, ∃ b ∈ K, c.f.same a b ∧ c.f.height w - c.f.height z < c.f.height b - c.f.height a := by
  have r := (Real.log_lt_log_iff (h.rp hz) (h.rp hw)).mp lt
  have eq : z ≠ w := fun e => r.ne (congrArg _ e)
  have stationary : ∃ v ∈ c.D, c.f.tight v p ∧ c.f.R v ≤ c.f.R w ∧ c.dr v = 0 := by
    obtain ⟨v,hv,mn⟩ := h.compact.exists_isMinOn h.ne (c.cR.mono h.sub)
    obtain ⟨x,hx,ex,keep⟩ := h.pass v hv
    have low : IsLocalMin (fun t => c.f.R (x t)) 1 := by
      filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
      rw [ex]
      exact mn (keep _ ht.le)
    have d := low.hasDerivAt_eq_zero (c.radial hx zero_lt_one (h.sub (keep 1 zero_le_one)))
    rw [ex] at d
    exact ⟨v,h.sub hv,h.tight hv,mn hw,d⟩
  have g : slopeAt c w < slopeAt c z := c.slower z (h.sub hz) w (h.sub hw)
    (h.tight hz) (h.tight hw) (c.separated h.toSweep h.sub hz hw eq) al r stationary
  obtain ⟨k,kw,kz⟩ := exists_between g
  obtain ⟨s,⟨a,ha,ea,pa,la,_⟩,⟨b,hb,eb,pb,_,lb⟩⟩ :=
    ((h.earlier hz rfl rfl k).and (h.earlier hw al.1.symm al.2.symm k)).exists
  refine ⟨a,ha,b,hb,c.f.same_of_cross (c.f.unit (h.rp hz)) (h.rp ha) (h.rp hb)
    pa pb (ea.trans eb.symm),?_⟩
  linarith only [la kz,lb kw]

theorem height_le (h : Revolving c K) (hz : z ∈ K) (hw : w ∈ K)
    (al : c.f.same z w) : c.f.height w ≤ c.f.height z := by
  let S := (K ×ˢ K) ∩ {v : State × State | c.f.same v.1 v.2}
  let F (v : State × State) := c.f.height v.2 - c.f.height v.1
  let G (v : State × State) :=
    (c.f.X v.1-c.f.X v.2,c.f.Y v.1-c.f.Y v.2)
  have dm {g : State → ℝ} (a : ContinuousOn g K) :
      ContinuousOn (fun z : State × State => g z.1-g z.2) (K ×ˢ K) :=
    (a.comp continuous_fst.continuousOn (fun _ h => h.1)).sub
      (a.comp continuous_snd.continuousOn (fun _ h => h.2))
  have g : ContinuousOn G (K ×ˢ K) := (dm h.cx).prodMk (dm h.cy)
  have cs : IsClosed S := by
    have s : S = (K ×ˢ K) ∩ G ⁻¹' {(0:ℝ × ℝ)} := by
      ext v
      simp only [S,mem_inter_iff,mem_ofPred_eq,Frame.same,mem_preimage,mem_singleton_iff,G,
        Prod.mk_eq_zero,sub_eq_zero]
    rw [s]
    exact g.preimage_isClosed_of_isClosed (h.compact.prod h.compact).isClosed isClosed_singleton
  have cf : ContinuousOn F S :=
    (h.ch.comp continuous_snd.continuousOn (fun _ e => e.1.2)).sub
      (h.ch.comp continuous_fst.continuousOn (fun _ e => e.1.1))
  have mem : (z,w) ∈ S := ⟨⟨hz,hw⟩,al⟩
  obtain ⟨v,hv,mx⟩ := ((h.compact.prod h.compact).of_isClosed_subset cs inter_subset_left).exists_isMaxOn
    ⟨_,mem⟩ cf
  by_contra bad
  have pos : c.f.height v.1 < c.f.height v.2 :=
    sub_pos.mp (lt_of_lt_of_le (show 0 < F (z,w) from sub_pos.mpr (lt_of_not_ge bad)) (mx mem))
  obtain ⟨a,ha,b,hb,same,lt⟩ := h.improve hv.1.1 hv.1.2 hv.2 pos
  exact lt.not_ge (mx (show (a,b) ∈ S from ⟨⟨ha,hb⟩,same⟩))

theorem ray_unique (h : Revolving c K) (hz : z ∈ K) (hw : w ∈ K)
    (al : c.f.same z w) : z = w := by
  by_contra ne
  have le := (Real.log_le_log_iff (h.rp hw) (h.rp hz)).mp (h.height_le hz hw al)
  have ge := (Real.log_le_log_iff (h.rp hz) (h.rp hw)).mp
    (h.height_le hw hz ⟨al.1.symm,al.2.symm⟩)
  exact c.f.eq_radius (c.separated h.toSweep h.sub hz hw ne) al (h.rp hz) (ge.antisymm le)

end
end AGlob.Basin.Revolving


/-!
Every direction is represented. Maximize its scalar product with the unit
projection. The derivative vanishes only at the two parallel directions.
The maximum cannot be -1 because the angular speed is strictly positive.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1600000

theorem late_max {g : ℝ → ℝ} (cg : ContinuousOn g (Ici 0))
    (pos : ∃ᶠ t in atTop, 0 < g t) (neg : ∃ᶠ t in atTop, g t < 0) :
    ∃ t, 0 < t ∧ 0 < g t ∧ IsLocalMax g t := by
  obtain ⟨a,ga,ha⟩ := (neg.and_eventually (eventually_gt_atTop 0)).exists
  obtain ⟨b,gb,hb⟩ := (pos.and_eventually (eventually_gt_atTop a)).exists
  obtain ⟨d,gd,hd⟩ := (neg.and_eventually (eventually_gt_atTop b)).exists
  have bi : b ∈ Icc a d := ⟨hb.le,hd.le⟩
  obtain ⟨t,ht,m⟩ := isCompact_Icc.exists_isMaxOn ⟨_,bi⟩ (cg.mono
    (Icc_subset_Ici_self.trans (Ici_subset_Ici.mpr ha.le)))
  have gt := gb.trans_le (m bi)
  have at' := lt_of_le_of_ne ht.1 (fun e => (ga.trans gt).ne (congrArg _ e))
  have td := lt_of_le_of_ne ht.2 (fun e => (gd.trans gt).ne (congrArg _ e.symm))
  refine ⟨t,ha.trans at',gt,?_⟩
  filter_upwards [Icc_mem_nhds at' td] with v hv
  exact m hv

namespace Revolving
variable {N : ℝ} {p : State} {c : Polar N p} {K J : Set State}
  {z : State} {x : Path} {u v : ℝ}

theorem critical (h : Revolving c K) (hx : IsSolution N x) {t : ℝ} (ht : 0 < t)
    (m : x t ∈ K) (mx : IsLocalMax (fun s => c.f.dot u v (x s)) t) :
    c.f.cross u v (x t) = 0 := by
  have zero := mx.hasDerivAt_eq_zero (h.dot_der u v hx ht m)
  exact neg_eq_zero.mp ((mul_eq_zero.mp zero).resolve_right (c.spin _ (h.sub m) (h.tight m)).ne')

theorem all_rays (h : Revolving c K) (uv : u^2+v^2 = 1) :
    ∃ z ∈ K, c.f.X z = u ∧ c.f.Y z = v := by
  obtain ⟨z,hz,mx⟩ := h.compact.exists_isMaxOn h.ne (h.cdot u v)
  obtain ⟨x,hx,rfl,m⟩ := h.pass _ hz
  have high : IsLocalMax (fun t => c.f.dot u v (x t)) 1 := by
    filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
    exact mx (m t ht.le)
  have zero := h.critical hx zero_lt_one hz high
  have sq := c.f.circle uv (h.rp hz)
  rw [zero] at sq
  have pos : c.f.dot u v (x 1) = 1 := by
    by_contra ne
    have e : c.f.dot u v (x 1) = -1 := by
      exact (sq_eq_sq_iff_eq_or_eq_neg.mp (by linarith only [sq])).resolve_left ne
    have same : ∀ᶠ t in 𝓝 (1:ℝ), c.f.cross u v (x t) = 0 := by
      filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
      have mm : c.f.dot u v (x t) ≤ -1 := (mx (m t ht.le)).trans e.le
      have q := c.f.circle uv (h.rp (m t ht.le))
      nlinarith only [q,mm,sq_nonneg (c.f.dot u v (x t)+1)]
    have dc := h.cross_der u v hx zero_lt_one hz
    have k := dc.unique ((hasDerivAt_const (1:ℝ) (0:ℝ)).congr_of_eventuallyEq same)
    rw [e,neg_one_mul,neg_eq_zero] at k
    exact (c.spin _ (h.sub hz) (h.tight hz)).ne' k
  obtain ⟨a,b⟩ := c.f.recover uv (x 1)
  exact ⟨_,hz,by simpa only [zero,pos,mul_one,mul_zero,sub_zero] using a,
    by simpa only [zero,pos,mul_one,mul_zero,add_zero] using b⟩

theorem subset (h : Revolving c K) (h' : Revolving c J) : K ⊆ J := by
  intro z hz
  obtain ⟨w,hw,a,b⟩ := h'.all_rays (c.f.unit (h.rp hz))
  have e := (h'.union h).ray_unique (Or.inl hw) (Or.inr hz) ⟨a,b⟩
  exact e ▸ hw

theorem same_set (h : Revolving c K) (g : Revolving c J) : K = J :=
  (h.subset g).antisymm (g.subset h)

theorem omega_eq (h : Revolving c K) (hx : IsSolution N x) (h0 : x 0 ∈ K) :
    omega4 x = K := by
  have sub : omega4 x ⊆ K := fun _ hz => h.compact.isClosed.mem_of_mapClusterPt hz
    ((eventually_ge_atTop (0:ℝ)).mono (fun _ ht => h.toSweep.forward c.param hx h0 ht))
  exact same_set ⟨sweep_omega c.param hx,sub.trans h.sub,fun a => h.away (sub a)⟩ h

theorem visits (h : Revolving c K) (hx : IsSolution N x) (h0 : x 0 ∈ K)
    {g : State → ℝ} (cg : ContinuousOn g K) (hz : z ∈ K) (hp : 0 < g z) :
    ∃ᶠ t in atTop, 0 < g (x t) := by
  have o : z ∈ omega4 x := by rwa [h.omega_eq hx h0]
  have k := eventually_nhdsWithin_iff.mp ((cg _ hz).tendsto.eventually (eventually_gt_nhds hp))
  exact ((MapClusterPt.frequently o k).and_eventually (eventually_ge_atTop 0)).mono
    (fun _ u => u.1 (h.toSweep.forward c.param hx h0 u.2))

theorem return_to_start (h : Revolving c K) (hx : IsSolution N x) (h0 : x 0 ∈ K) :
    ∃ t, 0 < t ∧ x t = x 0 := by
  let u := c.f.X (x 0)
  let v := c.f.Y (x 0)
  have eq : u^2+v^2 = 1 := c.f.unit (h.rp h0)
  have hi : c.f.dot u v (x 0) = 1 := by
    change u*u+v*v = 1
    rw [←sq,←sq,eq]
  have lo : c.f.cross u v (x 0) = 0 := by change u*v-v*u = 0; ring
  obtain ⟨w,hw,ex,ey⟩ := h.all_rays (show (-u)^2+(-v)^2 = 1 by simpa only [neg_sq] using eq)
  have e : c.f.dot u v w = -1 := by rw [Frame.dot,ex,ey]; linarith only [eq]
  have cp := h.cdot u v
  have pos := h.visits hx h0 cp h0 (by rw [hi]; norm_num)
  have neg := h.visits hx h0 cp.neg hw (by simp only [Pi.neg_apply,e]; norm_num)
  have paths (t : ℝ) (ht : 0 ≤ t) := h.toSweep.forward c.param hx h0 ht
  obtain ⟨t,ht,pt,mx⟩ := late_max (g:=fun t => c.f.dot u v (x t))
    (cp.comp (sol_cont hx) (fun _ s => paths _ s)) pos
    (by simpa only [Pi.neg_apply,neg_pos] using neg)
  have hm := paths t ht.le
  exact ⟨t,ht,h.ray_unique hm h0 (c.f.same_of_cross eq (h.rp hm) (h.rp h0)
    pt (by rw [hi]; norm_num) ((h.critical hx ht hm mx).trans lo.symm))⟩

end Revolving
end
end AGlob.Basin


/-!
Positive invariance of an annular part of the central cone.
Only strict inequalities at the initial point and first-contact derivatives
at positive times are needed.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1700000

variable {N : ℝ} {D : Set State} {x : Path}

theorem Inward.stay (h : Inward N D) (closed : IsClosed D) (hx : IsSolution N x) {u : ℝ}
    (hu : 0 ≤ u) (m : x u ∈ D) {t : ℝ} (ht : u ≤ t) : x t ∈ D := by
  let S := x ⁻¹' D
  have ct := (sol_cont hx).mono (show Icc u t ⊆ Ici 0 from fun _ hv => hu.trans hv.1)
  have hc : IsClosed (S ∩ Icc u t) := by
    rw [inter_comm]
    exact ct.preimage_isClosed_of_isClosed isClosed_Icc closed
  apply hc.Icc_subset_of_forall_mem_nhdsWithin (show u ∈ S from m) _ (right_mem_Icc.mpr ht)
  intro v hv
  have pos := hu.trans hv.2.1
  have e := h _ (shift_sol hx pos) (by rw [add_zero]; exact hv.1)
  have f : Tendsto (fun s : ℝ => s-v) (𝓝[>] v) (𝓝[>] 0) := by
    apply tendsto_nhdsWithin_iff.mpr
    refine ⟨?_,?_⟩
    · have hsub : ContinuousAt (fun s : ℝ => s-v) v := by fun_prop
      simpa only [sub_self] using hsub.tendsto.mono_left (nhdsWithin_le_nhds (s:=Ioi v))
    · filter_upwards [self_mem_nhdsWithin] with s hs
      exact show 0 < s-v from sub_pos.mpr (show v < s from hs)
  have b : ∀ᶠ s in 𝓝[>] v, x s ∈ D := by
    filter_upwards [f.eventually e] with s hs
    simpa only [add_sub_cancel] using hs
  exact b

theorem no_first_zero {g : ℝ → ℝ} (hg : ContinuousOn g (Ici 0)) (h0 : g 0 < 0)
    (bar : ∀ t, 0 < t → g t = 0 → ∀ᶠ v in 𝓝[<] t, 0 < g v) :
    ∀ t, 0 ≤ t → g t < 0 := by
  intro t ht
  by_contra bad
  have hc := hg.mono (show Icc 0 t ⊆ Ici 0 from Icc_subset_Ici_self)
  obtain ⟨r,hr,er⟩ := intermediate_value_Icc ht hc
    (show (0:ℝ) ∈ Icc _ _ from ⟨h0.le,le_of_not_gt bad⟩)
  have closed := hc.preimage_isClosed_of_isClosed isClosed_Icc (isClosed_singleton (x:=(0:ℝ)))
  obtain ⟨a,ha,hm⟩ := (isCompact_Icc.of_isClosed_subset closed inter_subset_left).exists_isMinOn
    ⟨r,hr,er⟩ continuousOn_id
  have e : g a = 0 := ha.2
  have aa : 0 < a := lt_of_le_of_ne ha.1.1 (fun t => h0.ne ((congrArg g t).trans e))
  obtain ⟨v,hv,gv⟩ := ((show ∀ᶠ v in 𝓝[<] a, v ∈ Ioo 0 a from
    Ioo_mem_nhdsLT aa).and (bar a aa e)).exists
  obtain ⟨b,hb,eb⟩ := intermediate_value_Icc hv.1.le (hg.mono Icc_subset_Ici_self)
    (show (0:ℝ) ∈ Icc _ _ from ⟨h0.le,gv.le⟩)
  exact (hb.2.trans_lt hv.2).not_ge (hm ⟨⟨hb.1,hb.2.trans (hv.2.le.trans ha.1.2)⟩,eb⟩)

namespace Polar
variable {p : State} (c : Polar N p) {δ : ℝ} {z : State}

def excess (δ : ℝ) (z : State) :=
  max (δ-c.f.R z) (max (c.f.gap 0 z p) (c.f.gap 1 z p))

theorem below : c.excess δ z < 0 ↔ δ < c.f.R z ∧ c.f.tight z p := by
  rw [excess,max_lt_iff,max_lt_iff,sub_neg]
  constructor
  · rintro ⟨a,b,d⟩
    refine ⟨a,fun i => ?_⟩
    fin_cases i
    · exact b
    · exact d
  · exact fun h => ⟨h.1,h.2 0,h.2 1⟩

theorem cexcess (δ : ℝ) : ContinuousOn (c.excess δ) c.D := by
  intro z hz
  exact (tendsto_const_nhds.sub (c.cR z hz).tendsto).max
    (((c.cbase 0) z hz).tendsto.max ((c.cbase 1) z hz).tendsto)

theorem gap_le (j : Fin 2) (z : State) (δ : ℝ) : c.f.gap j z p ≤ c.excess δ z := by
  apply le_trans _ (le_max_right _ _)
  fin_cases j
  · exact le_max_left _ _
  · exact le_max_right _ _

theorem rad_zero : c.f.R p = 0 := by simp [Frame.R,c.zero.1,c.zero.2]

def Expands (r : ℝ) : Prop := ∀ z ∈ c.D, 0 < c.f.R z → c.f.R z ≤ r →
    (∀ i, c.f.gap i z p ≤ 0) → 0 < c.dr z

theorem trap {r : ℝ} (ex : c.Expands r) (hd : 0 < δ) (le : δ ≤ r)
    (hx : IsSolution N x) (m : x 0 ∈ c.D) (low : c.excess δ (x 0) < 0) :
    ∀ t, 0 ≤ t → c.excess δ (x t) < 0 := by
  have sol : IsSolution N (fun _ => p) :=
    ⟨fun _ _ i => (c.eq.1 i).le,fun t _ => by rw [c.eq.2]; exact hasDerivWithinAt_const _ _ _⟩
  have mem (t : ℝ) (ht : 0 ≤ t) := c.inward.stay c.compact.isClosed hx le_rfl m ht
  apply no_first_zero (g:=fun t => c.excess δ (x t))
    ((c.cexcess δ).comp (sol_cont hx) (fun _ ht => mem _ ht)) low
  intro t ht eq
  have a : δ ≤ c.f.R (x t) := sub_nonpos.mp ((le_max_left _ _).trans eq.le)
  have pos := hd.trans_le a
  have g (i : Fin 2) := (c.gap_le i (x t) δ).trans eq.le
  rcases a.eq_or_lt with same|big
  · have rp := ex _ (mem t ht.le) pos (same.ge.trans le) g
    filter_upwards [before_pos (c.radial hx ht (mem t ht.le)) rp] with v hv
    exact (sub_pos.mpr (hv.trans_eq same.symm)).trans_le (le_max_left _ _)
  · have z : x t ≠ p := fun e => pos.ne' ((congrArg c.f.R e).trans c.rad_zero)
    have nottight : ¬ c.f.tight (x t) p := fun tu => eq.not_lt (c.below.mpr ⟨big,tu⟩)
    unfold Frame.tight at nottight
    push Not at nottight
    obtain ⟨j,hj⟩ := nottight
    obtain ⟨d,dn,der⟩ := c.cone hx sol ht (mem t ht.le) c.center z j hj
      (fun i => (g i).trans hj)
    filter_upwards [before_neg der dn] with v hv
    exact (hj.trans_lt hv).trans_le (c.gap_le j (x v) δ)

end Polar
end
end AGlob.Basin


/-! A nontrivial compact limit set from the seed, and uniform attraction
on each trapped part of the central cone. -/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

variable {N : ℝ} {x : Path} {z : State}

theorem omega_pos (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x) (h0 : 0 < U (x 0))
    (hz : z ∈ omega4 x) : 0 < U z := by
  obtain ⟨d,hd,h⟩ := persist (le_max_left 2 (size (x 0))) h0 hn.2
  have hc : IsClosed {z : State | d ≤ U z} := isClosed_le continuous_const (continuous_apply _)
  exact hd.trans_le (hc.mem_of_mapClusterPt hz ((eventually_ge_atTop (0:ℝ)).mono
    (fun _ ht => h hn le_rfl hx (le_max_right _ _) le_rfl _ ht)))

namespace Polar
variable {p : State} (c : Polar N p) {δ r : ℝ} {K : Set State}

def Core (δ : ℝ) : Set State := {z | z ∈ c.D ∧ c.excess δ z < 0}

theorem smaller (h : c.f.tight z p) (hr : 0 < r) (hz : z ∈ c.D) :
    ∃ δ > 0, δ ≤ r ∧ z ∈ c.Core δ := by
  have pos := c.f.positive h c.zero
  exact ⟨min r (c.f.R z/2),lt_min hr (half_pos pos),min_le_left _ _,hz,
    c.below.mpr ⟨lt_of_le_of_lt (min_le_right _ _) (half_lt_self pos),h⟩⟩

theorem stay (ex : c.Expands r) (hd : 0 < δ) (le : δ ≤ r)
    (hx : IsSolution N x) (m : x 0 ∈ c.Core δ) (t : ℝ) (ht : 0 ≤ t) : x t ∈ c.Core δ :=
  ⟨c.inward.stay c.compact.isClosed hx le_rfl m.1 ht,c.trap ex hd le hx m.1 m.2 t ht⟩

theorem floor_closed (δ : ℝ) : IsClosed (c.D ∩ c.f.R ⁻¹' Ici δ) :=
  c.cR.preimage_isClosed_of_isClosed c.compact.isClosed isClosed_Ici

theorem seed_set (c : Polar N p) :
    ∃ K : Set State, Revolving c K ∧ ∀ z ∈ K, 0 < U z := by
  obtain ⟨z,hz,nz,up,_,tz⟩ := c.seed
  obtain ⟨r,hr,ex⟩ := c.expand
  obtain ⟨δ,hd,le,m⟩ := c.smaller tz hr hz
  obtain ⟨y,e,hy,_,_⟩ := Entry.initial_value c.param.1 c.param.2 nz
  have mem (t : ℝ) (ht : 0 ≤ t) := c.stay ex hd le hy (e.symm ▸ m) t ht
  have sub : omega4 y ⊆ c.D ∩ c.f.R ⁻¹' Ici δ := by
    intro w hw
    apply (c.floor_closed δ).mem_of_mapClusterPt hw
    filter_upwards [eventually_ge_atTop (0:ℝ)] with t ht
    exact ⟨(mem t ht).1,(c.below.mp (mem t ht).2).1.le⟩
  refine ⟨omega4 y,⟨sweep_omega c.param hy,sub.trans inter_subset_left,?_⟩,
    fun _ h => omega_pos c.param hy (by rwa [e]) h⟩
  exact fun hp => hd.not_ge ((show δ ≤ c.f.R p from (sub hp).2).trans c.rad_zero.le)

/-- Every solution in the chart which fails to converge to the center
eventually reaches the interior of a trapped region. -/
theorem enter_core (hx : IsSolution N x) (late : ∀ᶠ t in atTop, x t ∈ c.D)
    (nt : ¬ Tendsto x atTop (𝓝 p)) (hr : 0 < r) :
    ∃ δ > 0, δ ≤ r ∧ ∃ t, 0 ≤ t ∧ x t ∈ c.Core δ := by
  have sub : omega4 x ⊆ c.D := fun _ h => c.compact.isClosed.mem_of_mapClusterPt h late
  have other : ∃ w ∈ omega4 x, w ≠ p := by
    by_contra! h
    exact nt (c.compact.tendsto_nhds_of_unique_mapClusterPt late (fun _ _ hz => h _ hz))
  obtain ⟨w,hw,ne⟩ := other
  obtain ⟨δ,hd,le,m⟩ := c.smaller (c.tight (sweep_omega c.param hx) sub hw ne) hr (sub hw)
  have near := eventually_nhdsWithin_iff.mp
    ((c.cexcess δ w m.1).tendsto.eventually (eventually_lt_nhds m.2))
  obtain ⟨t,a,b,ht⟩ := ((MapClusterPt.frequently hw near).and_eventually
    (late.and (eventually_ge_atTop (0:ℝ)))).exists
  exact ⟨δ,hd,le,t,ht,b,a b⟩

theorem uniform (h : Revolving c K) (ex : c.Expands r) (hd : 0 < δ) (le : δ ≤ r)
    {G : Set State} (openG : IsOpen G) (inc : K ⊆ G) :
    ∃ T : ℝ, 0 ≤ T ∧ ∀ x : Path, IsSolution N x → x 0 ∈ c.Core δ →
      ∀ t, T ≤ t → x t ∈ G := by
  let A := {x : Path // IsSolution N x ∧ x 0 ∈ c.Core δ}
  let f (a : A) := a.val
  have sol (a : A) : IsSolution N (f a) := a.property.1
  have kept (a : A) (t : ℝ) (ht : 0 ≤ t) : f a t ∈ c.Core δ :=
    c.stay ex hd le (sol a) a.property.2 t ht
  have bound (a : A) (t : ℝ) (ht : 0 ≤ t) := (kept a t ht).1
  have all : Family.lim f ⊆ G := by
    intro w hw
    obtain ⟨a,_⟩ := (MapClusterPt.frequently hw (show ∀ᶠ _ in 𝓝 w, True from Eventually.of_forall (fun _ => trivial))).exists
    have : Nonempty A := ⟨a.1⟩
    have rev : Revolving c (Family.lim f) := by
      refine ⟨Family.sweep c.param sol c.compact bound,Family.subset c.compact bound,?_⟩
      intro hp
      have m : p ∈ c.D ∩ c.f.R ⁻¹' Ici δ := by
        apply (c.floor_closed δ).mem_of_mapClusterPt hp
        filter_upwards [Family.clock.eventually (eventually_ge_atTop (0:ℝ))] with i hi
        exact ⟨bound i.1 _ hi,(c.below.mp (kept i.1 _ hi).2).1.le⟩
      exact hd.not_ge ((show δ ≤ c.f.R p from m.2).trans c.rad_zero.le)
    exact inc (rev.subset h hw)
  obtain ⟨T,ht,t⟩ := Family.uniform c.compact bound openG all
  exact ⟨T,ht,fun x hx m => t ⟨x,hx,m⟩⟩

end Polar
end
end AGlob.Basin


/-!
Rotation and trapping imply the cycle, orbital stability and the full
basin. The only remaining global ingredient is entry into the inner chart.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

variable {N : ℝ} {p : State} {c : Polar N p} {K : Set State}
  {x y : Path} {T δ r : ℝ}

theorem Revolving.loop (h : Revolving c K) {z : State} (m : z ∈ K) :
    ∃ T : ℝ, 0 < T ∧ ∃ y : Path, IsSolution N y ∧ y 0 = z ∧ Function.Periodic y T ∧
      (∀ t, HasDerivAt y (rhs N (y t)) t) ∧ range y = K ∧ ∃ t, 0 < t ∧ y t ≠ y 0 := by
  obtain ⟨x,e,hx,_,_⟩ := Entry.initial_value c.param.1 c.param.2 (h.nonneg m)
  obtain ⟨T,ht,k⟩ := h.return_to_start hx (by rwa [e])
  have hit : Hit N z T z := ⟨ht.le,x,hx,e,k.trans e⟩
  obtain ⟨y,hy,ey,per,der⟩ := hit.loop c.param ht
  have y0 : y 0 ∈ K := ey.symm ▸ m
  have stay (t : ℝ) (s : 0 ≤ t) := h.toSweep.forward c.param hy y0 s
  have eq : range y = K := by
    refine Subset.antisymm ?_ ?_
    · rintro _ ⟨t,rfl⟩
      exact recur ht per (P:=fun w => w ∈ K) ((eventually_ge_atTop (0:ℝ)).mono stay) t
    · have co := isCompact_Icc.image_of_continuousOn
        ((sol_cont hy).mono (show Icc 0 T ⊆ Ici (0:ℝ) from Icc_subset_Ici_self))
      have all (t : ℝ) : y t ∈ y '' Icc 0 T := by
        have a := toIcoMod_mem_Ico' ht t
        refine ⟨_,⟨a.1,a.2.le⟩,?_⟩
        rw [←self_sub_toIcoDiv_zsmul]
        exact (per.zsmul _).sub_eq _
      rw [← h.omega_eq hy y0]
      exact fun _ hz => image_subset_range _ _
        (co.isClosed.mem_of_mapClusterPt hz (Eventually.of_forall all))
  refine ⟨T,ht,y,hy,ey,per,der,eq,?_⟩
  by_contra! constant
  have ev : ∀ᶠ t in 𝓝 (1:ℝ), y t = y 0 := (eventually_gt_nhds zero_lt_one).mono constant
  have m1 := stay 1 zero_le_one
  have u := c.f.unit (h.rp m1)
  have so := c.spin _ (h.sub m1) (h.tight m1)
  obtain ⟨dx,dy⟩ := c.direction hy zero_lt_one (h.sub m1) (h.tight m1)
  have ax := dx.unique ((hasDerivAt_const (1:ℝ) (c.f.X (y 0))).congr_of_eventuallyEq
    (ev.mono (fun _ e => congrArg c.f.X e)))
  have ay := dy.unique ((hasDerivAt_const (1:ℝ) (c.f.Y (y 0))).congr_of_eventuallyEq
    (ev.mono (fun _ e => congrArg c.f.Y e)))
  rw [(mul_eq_zero.mp ay).resolve_right so.ne',
    neg_eq_zero.mp ((mul_eq_zero.mp ax).resolve_right so.ne')] at u
  norm_num at u

namespace Polar
variable (c)

theorem attract_core (h : Revolving c (range y)) (ex : c.Expands r) (hd : 0 < δ)
    (le : δ ≤ r) (hx : IsSolution N x) (m : x 0 ∈ c.Core δ) : Attracted x y := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  let G := {z : State | Metric.infDist z (range y) < ε}
  have o : IsOpen G := isOpen_lt (Metric.continuous_infDist_pt _) continuous_const
  have inc : range y ⊆ G := by
    intro z hz
    exact (Metric.infDist_zero_of_mem hz).trans_lt he
  obtain ⟨t,_,a⟩ := c.uniform h ex hd le o inc
  filter_upwards [eventually_ge_atTop t] with s hs
  rw [Real.dist_eq,sub_zero,abs_of_nonneg Metric.infDist_nonneg]
  exact a x hx m s hs

theorem near_core (m : y 0 ∈ c.Core δ) (im : y 0 ∈ interior c.D) :
    ∀ᶠ z in 𝓝 (y 0), z ∈ c.Core δ := by
  have g := eventually_nhdsWithin_iff.mp
    ((c.cexcess δ _ m.1).tendsto.eventually (eventually_lt_nhds m.2))
  filter_upwards [mem_interior_iff_mem_nhds.mp im,g] with z h a
  exact ⟨h,a h⟩

theorem core_stable (h : Revolving c (range y)) (hy : IsSolution N y) (m : y 0 ∈ c.Core δ)
    (im : y 0 ∈ interior c.D) (ex : c.Expands r) (hd : 0 < δ) (le : δ ≤ r) :
    StablePhase N y := by
  intro ε he
  let G := {z : State | Metric.infDist z (range y) < ε}
  have o : IsOpen G := isOpen_lt (Metric.continuous_infDist_pt _) continuous_const
  have inc : range y ⊆ G := fun _ hz => (Metric.infDist_zero_of_mem hz).trans_lt he
  obtain ⟨T,_,late⟩ := c.uniform h ex hd le o inc
  obtain ⟨d,hp,soon⟩ := follow c.param hy T he
  filter_upwards [c.near_core m im,Metric.ball_mem_nhds _ hp] with z hz near
  intro x hx e t ht
  rcases le_total t T with a|a
  · exact (Metric.infDist_le_dist_of_mem (mem_range_self t)).trans_lt
      (soon c.param hx (by simpa using hp) (by rwa [e]) t ⟨ht,a⟩)
  · exact late x hx (e.symm ▸ hz) t a

theorem conclude (late : ∀ x : Path, IsSolution N x → 0 < U (x 0) →
      ∀ᶠ t in atTop, x t ∈ c.D)
    (inside : ∀ K, Revolving c K → K ⊆ interior c.D) :
    PeriodicRegime N := by
  obtain ⟨b,hb,hu,eb⟩ := nw_cover c.param.1 c.param.2
  have eqp : ∀ q : State, IsPosEquilibrium N q → q = p := by
    intro q hq
    have e := c.eq
    rw [←eb] at hq e
    exact (eq_unique hb hu hq).trans (eq_unique hb hu e).symm
  intro q hq
  rw [eqp q hq]
  obtain ⟨K,h,up⟩ := c.seed_set
  obtain ⟨z,hz⟩ := h.ne
  obtain ⟨T,ht,y,hy,e,per,der,eq,v⟩ := h.loop hz
  have rev : Revolving c (range y) := by rwa [eq]
  have y0 := mem_range_self (f:=y) (0:ℝ)
  have im := inside _ rev y0
  obtain ⟨r,hr,ex⟩ := c.expand
  obtain ⟨δ,hd,le,m⟩ := c.smaller (rev.tight y0) hr (rev.sub y0)
  have pos := cycle_positive c.param.1 hy (by rw [e]; exact up _ hz) ht per der
  refine ⟨T,y,⟨ht,hy,pos,per,v,der,c.core_stable rev hy m im ex hd le,?_⟩,?_⟩
  · filter_upwards [c.near_core m im] with w hw
    exact fun _ hx e' => c.attract_core rev ex hd le hx (e'.symm ▸ hw)
  intro x hx h0 ns
  have nt : ¬Tendsto x atTop (𝓝 p) := fun a => ns ((mem_stable_iff c.param hx).mpr a)
  obtain ⟨d,d0,dl,t,tr,m⟩ := c.enter_core hx (late x hx h0) nt hr
  exact Attracted.of_shift (c.attract_core rev ex d0 dl (shift_sol hx tr) (by simpa only [add_zero] using m))

end Polar
end
end AGlob.Basin

/-!
The maximum norm on the conjugation-invariant slice, the geometry of the
difference cone, and the precise order-five bounds used below. The constants
come from @rdrd111, desk #7774, sections 4 and 5.
-/
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 1500000

namespace Frame
variable (f : Frame) {z w p : State}

def Z (z : State) : ℂ := ⟨f.a z,f.b z⟩
def size (z : State) := max ‖f.Z z‖ (max |f.s 0 z| |f.s 1 z|)
def sep (z w : State) := max ‖f.Z z-f.Z w‖
  (max |f.s 0 z-f.s 0 w| |f.s 1 z-f.s 1 w|)
def centered (p : State) : Prop := f.a p = 0 ∧ f.b p = 0 ∧ ∀ j, f.s j p = 0

theorem radius (z : State) : f.R z = ‖f.Z z‖^2 := by
  rw [Complex.sq_norm,Complex.normSq_apply]
  simp only [R,Z,pow_two]

theorem root (z : State) : √(f.R z) = ‖f.Z z‖ := by
  rw [f.radius,Real.sqrt_sq (norm_nonneg _)]

theorem positiveZ (h : 0 < f.R z) : 0 < ‖f.Z z‖ :=
  (f.root z) ▸ Real.sqrt_pos.mpr h

theorem squared_gap (j : Fin 2) (z w : State) :
    f.gap j z w = (f.s j z-f.s j w)^2-‖f.Z z-f.Z w‖^2 := by
  rw [Complex.sq_norm,Complex.normSq_apply]
  simp only [gap,Z,Complex.sub_re,Complex.sub_im,pow_two]

theorem centerZ (h : f.centered p) : f.Z p = 0 := by
  apply Complex.ext <;> simp [Z,h.1,h.2.1]

theorem base (h : f.centered p) (z : State) : f.sep z p = f.size z := by
  simp only [sep,size,f.centerZ h,h.2.2,sub_zero]

theorem szZ (z : State) : ‖f.Z z‖ ≤ f.size z := le_max_left _ _
theorem szS (j : Fin 2) (z : State) : |f.s j z| ≤ f.size z := by
  fin_cases j
  · exact (le_max_left _ _).trans (le_max_right _ _)
  · exact (le_max_right _ _).trans (le_max_right _ _)

theorem sepZ (z w : State) : ‖f.Z z-f.Z w‖ ≤ f.sep z w := le_max_left _ _
theorem sepS (j : Fin 2) (z w : State) : |f.s j z-f.s j w| ≤ f.sep z w := by
  fin_cases j
  · exact (le_max_left _ _).trans (le_max_right _ _)
  · exact (le_max_right _ _).trans (le_max_right _ _)

theorem central (h : ∀ j, f.gap j z w ≤ 0) : f.sep z w = ‖f.Z z-f.Z w‖ := by
  have b (j : Fin 2) : |f.s j z-f.s j w| ≤ ‖f.Z z-f.Z w‖ := by
    have le := h j
    rw [f.squared_gap] at le
    exact abs_le_of_sq_le_sq (sub_nonpos.mp le) (norm_nonneg _)
  exact max_eq_left (max_le (b 0) (b 1))

theorem center_size (h : f.centered p) (c : ∀ j, f.gap j z p ≤ 0) :
    f.size z = ‖f.Z z‖ := by
  rw [←f.base h,f.central c,f.centerZ h,sub_zero]

theorem active (j : Fin 2) (h : 0 ≤ f.gap j z w)
    (m : ∀ i, f.gap i z w ≤ f.gap j z w) :
    f.sep z w = |f.s j z-f.s j w| := by
  have b (i : Fin 2) : |f.s i z-f.s i w| ≤ |f.s j z-f.s j w| := by
    have le := m i
    rw [f.squared_gap,f.squared_gap] at le
    exact sq_le_sq.mp (by linarith only [le])
  rw [f.squared_gap] at h
  have e := sq_le_sq.mp (sub_nonneg.mp h)
  rw [abs_of_nonneg (norm_nonneg _)] at e
  exact le_antisymm (max_le e (max_le (b 0) (b 1))) (f.sepS j z w)

theorem along (cz : 0 < f.R z) (cw : 0 < f.R w) (tight : f.tight z w)
    (ang : f.same z w) (h : f.R z < f.R w) :
    f.sep z w = ‖f.Z w‖-‖f.Z z‖ := by
  have a : ∀ u : State, 0 < f.R u → f.a u = f.X u * ‖f.Z u‖ :=
    fun u hu => by rw [X,f.root,div_mul_cancel₀ _ (f.positiveZ hu).ne']
  have b : ∀ u : State, 0 < f.R u → f.b u = f.Y u * ‖f.Z u‖ :=
    fun u hu => by rw [Y,f.root,div_mul_cancel₀ _ (f.positiveZ hu).ne']
  rw [f.radius,f.radius] at h
  rw [f.central (fun i => (tight i).le)]
  have hp := sub_nonneg.mpr ((sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp h.le)
  apply (sq_eq_sq₀ (norm_nonneg _) hp).mp
  rw [Complex.sq_norm,Complex.normSq_apply,Complex.sub_re,Complex.sub_im]
  change (f.a z-f.a w)*(f.a z-f.a w)+(f.b z-f.b w)*(f.b z-f.b w) = _
  rw [a z cz,a w cw,b z cz,b w cw,ang.1,ang.2]
  linear_combination (‖f.Z w‖-‖f.Z z‖)^2 * f.unit cw

end Frame

/-- Linear and resonant coefficients in the near-threshold chart. -/
structure Rates where
  α : ℝ
  ω : ℝ
  g : ℂ
  lam : Fin 2 → ℝ
  cubic : Fin 2 → ℝ
  growth : α ∈ Ioo (0:ℝ) 0.0004
  freq : ω ∈ Ioo (1.18:ℝ) 1.19
  damping : g.re < -0.18
  magnitude : ‖g‖ < 0.34
  stable : ∀ i, lam i < -1.7
  higher : ∀ i, |cubic i| < 0.7

/-- The nonpolynomial remainder is kept separate from the cubic field. -/
structure Model where
  f : Frame
  r : Rates
  err : State → ℂ
  remS : Fin 2 → State → ℝ

namespace Model
variable (m : Model)

def lin : ℂ := ⟨m.r.α,m.r.ω⟩
def nonlinear (z : State) := m.r.g * (m.f.R z : ℂ) * m.f.Z z + m.err z
def nonlinearS (j : Fin 2) (z : State) :=
  m.r.cubic j * m.f.R z * m.f.s j z + m.remS j z
def vel (z : State) := m.lin * m.f.Z z + m.nonlinear z
def velS (j : Fin 2) (z : State) := m.r.lam j * m.f.s j z + m.nonlinearS j z
def dr (z : State) := 2*(m.f.a z*(m.vel z).re+m.f.b z*(m.vel z).im)
def Q (z : State) := m.err z / m.f.Z z
def L (z : State) := m.lin + m.r.g * (m.f.R z : ℂ) + m.Q z

end Model

end
end AGlob.Basin
namespace AGlob.Basin
open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section
namespace Model
variable (m : Model) {z : State}

theorem log_vel (h : 0 < m.f.R z) : m.vel z = m.L z * m.f.Z z := by
  have nz := norm_pos_iff.mp (m.f.positiveZ h)
  rw [L,add_mul,add_mul,Q,div_mul_cancel₀ _ nz]
  unfold vel nonlinear
  ring

theorem log_dr (h : 0 < m.f.R z) : m.dr z = 2*m.f.R z*(m.L z).re := by
  rw [dr,m.log_vel h,Complex.mul_re,Complex.mul_im]
  unfold Frame.R Frame.Z
  ring

theorem log_ratio (h : 0 < m.f.R z) : m.dr z / m.f.R z = 2*(m.L z).re := by
  rw [m.log_dr h]
  field_simp

end Model

end
end AGlob.Basin

namespace AGlob.Basin.High
open Bio.oncolytic_virotherapy_abernathy_conjecture
noncomputable section
theorem coord (x : Pt) (i : Fin 4) : |x i| ≤ ‖x‖ := by
  simpa only [Real.norm_eq_abs] using norm_le_pi_norm x i

def rowSum (v : Pt) := |v 0|+(|v 1|+(|v 2|+|v 3|))

theorem lin_est (v x : Pt) : |lin v x| ≤ rowSum v * ‖x‖ := by
  have one (i : Fin 4) : |v i*x i| ≤ |v i| * ‖x‖ := by
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (coord x i) (abs_nonneg _)
  unfold lin rowSum
  rw [add_mul,add_mul,add_mul]
  exact (abs_add_le _ _).trans (add_le_add (one 0)
    ((abs_add_le _ _).trans (add_le_add (one 1)
      ((abs_add_le _ _).trans (add_le_add (one 2) (one 3))))))

theorem mat_est (M : Mat) (x : Pt) {r : ℝ} (p : 0 ≤ r)
    (bound : ∀ i, rowSum (M i) ≤ r) : ‖mv M x‖ ≤ r*‖x‖ := by
  apply (pi_norm_le_iff_of_nonneg (mul_nonneg p (norm_nonneg _))).mpr
  intro i
  rw [Real.norm_eq_abs]
  exact (lin_est _ _).trans (mul_le_mul_of_nonneg_right (bound _) (norm_nonneg _))

def idx (j : Fin 2) : Fin 4 := j.castSucc.castSucc+2

def input (b : ℝ) (z : State) := center (normX b z)
def output (b : ℝ) (x : Pt) := physical b (fun i => x i+1)

theorem input_cont (b : ℝ) : Continuous (input b) := by
  have hn := normX_cont b
  unfold input center
  fun_prop
theorem output_cont (b : ℝ) : Continuous (output b) :=
  (physical_cont b).comp (show Continuous (fun x : Pt => fun i => x i+1) by fun_prop)

end
end AGlob.Basin.High
namespace AGlob.Basin.Frozen
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

theorem margin {x : Pt} (hr : rad x ≤ 100) (b : Bool)
    {p a c d : MP} {f u v w : Pt → ℝ}
    (hf : Cov p f) (ha : Cov a u) (hc : Cov c v) (hd : Cov d w)
    (hu : -(gauge b x / 100000) ≤ u x)
    (hv : -(gauge b x / 100000) ≤ v x)
    (hw : -(gauge b x / 100000) ≤ w x)
    (test : TestNear (msub (msub p (mFloor b)) (madd a (madd c d))) b) :
    gauge b x / 5000 ≤ f x := by
  have he := ((hf.sub (mFloor_cov b)).sub (ha.add (hc.add hd))).error b x hr test
  linarith only [hu,hv,hw,he,floor_est b x,gauge_nn b x]

variable {b : ℝ} {A : Basis4} {v : Field} {x : Pt}

theorem floor (h : Exact4 A) (hv : VC (mpd mixedPol) v)
    (hx : Feasible (mv A.T x)) (hr : rad x ≤ 100) :
    gauge true x / 5000 ≤ remD A (cor A) v x := by
  obtain ⟨ta,tb,tc⟩ := gl_nn h.ht hx
  obtain ⟨_,ha⟩ := mzip_has idxLast vp30
  obtain ⟨_,hb⟩ := mzip_has idxLast vp31
  obtain ⟨_,hc⟩ := mzip_has idxLast vp32
  exact margin hr true (remD_cov h.toBoxed (cor_ib h.toBoxed) hv) ha hb hc
    (gram_est _ _ _ _ ta ha _ hr ck30)
    (gram_est _ _ _ _ tb hb _ hr ck31)
    (gram_est _ _ _ _ tc hc _ hr ck32) tr3

theorem norm_rad (x : Pt) : ‖x‖ ≤ rad x := by
  obtain ⟨a,b,c,p⟩ := parts_rad x
  apply (pi_norm_le_iff_of_nonneg p).mpr
  intro i
  rw [Real.norm_eq_abs]
  fin_cases i
  · exact a
  · exact b
  · exact (le_max_left _ _).trans c
  · exact (le_max_right _ _).trans c

theorem matrix_est (h : Exact4 A) (x : Pt) : ‖mv A.T x‖ ≤ 40 * ‖x‖ := by
  have small (i j : Fin 4) : |A.T i j| ≤ 10 := by
    have q := (h.ht i j).bound
    have k : ((boxT i j).mag:ℝ) ≤ 10*(baseS:ℝ) := by
      have j₀ : (boxT i j).mag ≤ 10*baseS.toNat := by
        fin_cases i <;> fin_cases j <;> decide +kernel
      norm_num [baseS]
      exact j₀
    exact le_of_mul_le_mul_right (q.trans k) ib_zero
  apply High.mat_est _ _ (by norm_num)
  intro i
  unfold High.rowSum
  linarith only [small i 0,small i 1,small i 2,small i 3]

end
end AGlob.Basin.Frozen


/-!
An exact inverse of the quadratic homological operator. A fixed tolerance on
the quadratic error is insufficient for a one-sided neighborhood of the Hopf
point. Here the endpoint linear part acts on the ten real monomials.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure Form where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ
  e : ℝ
  f : ℝ
  g : ℝ
  h : ℝ
  i : ℝ
  j : ℝ

namespace Form

def ev (q : Form) (x : Pt) :=
  q.a*x 0^2+q.b*(x 0*x 1)+q.c*x 1^2+q.d*(x 0*x 2)+q.e*(x 1*x 2)+q.f*x 2^2+
  q.g*(x 0*x 3)+q.h*(x 1*x 3)+q.i*(x 2*x 3)+q.j*x 3^2

def sum (p q : Form) : Form := ⟨p.a+q.a,p.b+q.b,p.c+q.c,p.d+q.d,p.e+q.e,
  p.f+q.f,p.g+q.g,p.h+q.h,p.i+q.i,p.j+q.j⟩
def sc (r : ℝ) (q : Form) : Form := ⟨r*q.a,r*q.b,r*q.c,r*q.d,r*q.e,
  r*q.f,r*q.g,r*q.h,r*q.i,r*q.j⟩
def prod (x y : Pt) : Form := ⟨x 0*y 0,x 0*y 1+x 1*y 0,x 1*y 1,
  x 0*y 2+x 2*y 0,x 1*y 2+x 2*y 1,x 2*y 2,
  x 0*y 3+x 3*y 0,x 1*y 3+x 3*y 1,x 2*y 3+x 3*y 2,x 3*y 3⟩

theorem ev_sum (p q : Form) (x : Pt) : (sum p q).ev x = p.ev x + q.ev x := by
  simp only [ev,sum]
  ring
theorem ev_sc (r : ℝ) (q : Form) (x : Pt) : (sc r q).ev x = r*q.ev x := by
  simp only [ev,sc]
  ring
theorem ev_prod (u v x : Pt) : (prod u v).ev x = lin u x*lin v x := by
  simp only [ev,prod,lin]
  ring

def D (A : Basis4) (q : Form) : Form :=
  ⟨-A.w*q.b,2*A.w*(q.a-q.c),A.w*q.b,
    A.slow*q.d-A.w*q.e,A.w*q.d+A.slow*q.e,2*A.slow*q.f,
    A.fast*q.g-A.w*q.h,A.w*q.g+A.fast*q.h,(A.slow+A.fast)*q.i,2*A.fast*q.j⟩

theorem D_sum (A : Basis4) (p q : Form) (x : Pt) :
    (D A (sum p q)).ev x = (D A p).ev x+(D A q).ev x := by
  simp only [ev,sum,D]
  ring
theorem D_sc (A : Basis4) (r : ℝ) (q : Form) (x : Pt) :
    (D A (sc r q)).ev x = r*(D A q).ev x := by
  simp only [ev,sc,D]
  ring

theorem path (q : Form) {A : Basis4} {y : ℝ → Pt} {t : ℝ}
    (h : HasDerivAt y (rot A (y t)) t) :
    HasDerivAt (fun s => q.ev (y s)) ((D A q).ev (y t)) t := by
  have v := hasDerivAt_pi.mp h
  have p := ((v 0).fun_pow 2).const_mul q.a
  have d := ((v 0).fun_mul (v 1)).const_mul q.b
  have e := ((v 1).fun_pow 2).const_mul q.c
  have f := ((v 0).fun_mul (v 2)).const_mul q.d
  have g := ((v 1).fun_mul (v 2)).const_mul q.e
  have i := ((v 2).fun_pow 2).const_mul q.f
  have j := ((v 0).fun_mul (v 3)).const_mul q.g
  have k := ((v 1).fun_mul (v 3)).const_mul q.h
  have l := ((v 2).fun_mul (v 3)).const_mul q.i
  have m := ((v 3).fun_pow 2).const_mul q.j
  apply (((((((((p.add d).add e).add f).add g).add i).add j).add k).add l).add m).congr_deriv
  simp [ev,D,rot,Matrix.cons_val_two,Matrix.cons_val_three]
  ring

theorem at_rot {p : MP} {q : Form} {g : Field} (h : Jet p q.ev g)
    (A : Basis4) (x : Pt) : lin (g x) (rot A x) = (D A q).ev x := by
  let y (t : ℝ) := x+t • rot A x
  have e : y 0 = x := by simp [y]
  have dy : HasDerivAt y (rot A x) 0 := by
    simpa [y] using ((hasDerivAt_id' (0:ℝ)).smul_const (rot A x)).const_add x
  have d := q.path (A:=A) (t:=0) (y:=y) (by rwa [e])
  have k := (h.der dy).unique d
  rwa [e] at k

def solve (A : Basis4) (q : Form) : Form :=
  let w := A.w
  let s := -A.slow
  let t := -A.fast
  ⟨(q.a+2*q.c)/(3*w^2), -q.b/(3*w^2), (2*q.a+q.c)/(3*w^2),
   (s*q.d-2*w*q.e)/(s*(s^2+4*w^2)),(s*q.e+2*w*q.d)/(s*(s^2+4*w^2)),
   q.f/(4*s^2+w^2),
   (t*q.g-2*w*q.h)/(t*(t^2+4*w^2)),(t*q.h+2*w*q.g)/(t*(t^2+4*w^2)),
   q.i/((s+t)^2+w^2),q.j/(4*t^2+w^2)⟩

theorem solve_eq {A : Basis4} (ha : Exact4 A) (q : Form) (x : Pt) :
    (D A (D A (solve A q))).ev x + A.w^2*(solve A q).ev x = q.ev x := by
  have w := ha.hw.pos (by decide)
  have s := ha.hs.neg.pos (by decide)
  have t := ha.hf.neg.pos (by decide)
  have sn := (neg_pos.mp s).ne
  have tn := (neg_pos.mp t).ne
  have op : sum (D A (D A (solve A q))) (sc (A.w^2) (solve A q)) = q := by
    cases q
    simp only [D,sc,sum,solve,Form.mk.injEq]
    refine ⟨?_,?_,?_,?_,?_,?_,?_,?_,?_,?_⟩ <;> field_simp [sn,tn] <;> ring
  rw [←ev_sc,←ev_sum,op]

def first (A : Basis4) (p q : Form) :=
  sum (sc (-1) (D A (solve A p))) (sc A.w (solve A q))
def second (A : Basis4) (p q : Form) :=
  sum (sc (-1) (D A (solve A q))) (sc (-A.w) (solve A p))
theorem cancel {A : Basis4} (ha : Exact4 A) (p q : Form) (x : Pt) :
    (D A (first A p q)).ev x + A.w*(second A p q).ev x = -p.ev x ∧
    (D A (second A p q)).ev x - A.w*(first A p q).ev x = -q.ev x := by
  simp only [first,second,D_sum,D_sc,ev_sum,ev_sc]
  constructor <;> linarith only [solve_eq ha p x,solve_eq ha q x]

end Form

end
end AGlob.Basin.Edge


/-!
Interval enclosures of the ten coefficients. The field identity is exact in
real arithmetic. Interval arithmetic is used only for the size estimates.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

structure IFm where
  a : IB
  b : IB
  c : IB
  d : IB
  e : IB
  f : IB
  g : IB
  h : IB
  i : IB
  j : IB

structure Bounds (p : IFm) (q : Form) : Prop where
  a : p.a.holds q.a
  b : p.b.holds q.b
  c : p.c.holds q.c
  d : p.d.holds q.d
  e : p.e.holds q.e
  f : p.f.holds q.f
  g : p.g.holds q.g
  h : p.h.holds q.h
  i : p.i.holds q.i
  j : p.j.holds q.j

def IFm.sum (p q : IFm) : IFm := ⟨p.a.add q.a,p.b.add q.b,p.c.add q.c,p.d.add q.d,p.e.add q.e,
  p.f.add q.f,p.g.add q.g,p.h.add q.h,p.i.add q.i,p.j.add q.j⟩
def IFm.sc (r : IB) (q : IFm) : IFm := ⟨r.mul q.a,r.mul q.b,r.mul q.c,r.mul q.d,r.mul q.e,
  r.mul q.f,r.mul q.g,r.mul q.h,r.mul q.i,r.mul q.j⟩
def IFm.prod (u v : IV) : IFm :=
  let t (i j : Fin 4) := (u i).mul (v j)
  let s (i j : Fin 4) := (t i j).add (t j i)
  ⟨t 0 0,s 0 1,t 1 1,s 0 2,s 1 2,t 2 2,s 0 3,s 1 3,s 2 3,t 3 3⟩

def IFm.D (q : IFm) : IFm :=
  ⟨iw.neg.mul q.b,((IB.num 2).mul iw).mul (q.a.sub q.c),iw.mul q.b,
    (islow.mul q.d).sub (iw.mul q.e),(iw.mul q.d).add (islow.mul q.e),
    ((IB.num 2).mul islow).mul q.f,
    (ifast.mul q.g).sub (iw.mul q.h),(iw.mul q.g).add (ifast.mul q.h),
    (islow.add ifast).mul q.i,((IB.num 2).mul ifast).mul q.j⟩

def IFm.solve (q : IFm) : IFm :=
  let s := islow.neg
  let t := ifast.neg
  let w₂ := iw.mul iw
  let k := (IB.num 2).mul iw
  let u := (IB.num 3).mul w₂
  let a := s.mul ((s.mul s).add ((IB.num 4).mul w₂))
  let b := t.mul ((t.mul t).add ((IB.num 4).mul w₂))
  ⟨(q.a.add ((IB.num 2).mul q.c)).divPos u,q.b.neg.divPos u,
    (((IB.num 2).mul q.a).add q.c).divPos u,
    ((s.mul q.d).sub (k.mul q.e)).divPos a,((s.mul q.e).add (k.mul q.d)).divPos a,
    q.f.divPos (((IB.num 4).mul (s.mul s)).add w₂),
    ((t.mul q.g).sub (k.mul q.h)).divPos b,((t.mul q.h).add (k.mul q.g)).divPos b,
    q.i.divPos (((s.add t).mul (s.add t)).add w₂),
    q.j.divPos (((IB.num 4).mul (t.mul t)).add w₂)⟩

namespace Bounds
variable {A : Basis4} {x y : Pt} {u v : IV} {p q : IFm} {a b : Form}

theorem sum (s : Bounds p a) (t : Bounds q b) : Bounds (p.sum q) (a.sum b) :=
  ⟨s.a.add t.a,s.b.add t.b,s.c.add t.c,s.d.add t.d,s.e.add t.e,s.f.add t.f,s.g.add t.g,
    s.h.add t.h,s.i.add t.i,s.j.add t.j⟩
theorem sc (s : Bounds p a) {w : IB} {r : ℝ} (t : w.holds r) :
    Bounds (IFm.sc w p) (Form.sc r a) :=
  ⟨t.mul s.a,t.mul s.b,t.mul s.c,t.mul s.d,t.mul s.e,t.mul s.f,t.mul s.g,
    t.mul s.h,t.mul s.i,t.mul s.j⟩
theorem prod (s : RowsOK u x) (t : RowsOK v y) : Bounds (IFm.prod u v) (Form.prod x y) := by
  let q (i j : Fin 4) := (s i).mul (t j)
  let r (i j : Fin 4) := (q i j).add (q j i)
  exact ⟨q 0 0,r 0 1,q 1 1,r 0 2,r 1 2,q 2 2,r 0 3,r 1 3,r 2 3,q 3 3⟩

theorem D (s : Bounds p a) (h : Exact4 A) : Bounds p.D (Form.D A a) :=
  ⟨h.hw.neg.mul s.b,(two_ib.mul h.hw).mul (s.a.sub s.c),h.hw.mul s.b,
   (h.hs.mul s.d).sub (h.hw.mul s.e),(h.hw.mul s.d).add (h.hs.mul s.e),
   (two_ib.mul h.hs).mul s.f,
   (h.hf.mul s.g).sub (h.hw.mul s.h),(h.hw.mul s.g).add (h.hf.mul s.h),
   (h.hs.add h.hf).mul s.i,(two_ib.mul h.hf).mul s.j⟩

theorem solve (r : Bounds p a) (h : Exact4 A) : Bounds p.solve (Form.solve A a) := by
  have s := h.hs.neg
  have t := h.hf.neg
  have w := h.hw.mul h.hw
  have k := two_ib.mul h.hw
  have u := three_ib.mul w
  have four : (IB.num 4).holds 4 := by norm_num [IB.num,IB.point,IB.holds,baseS]
  have v := s.mul ((s.mul s).add (four.mul w))
  have b := t.mul ((t.mul t).add (four.mul w))
  simp only [Form.solve,pow_two]
  exact ⟨(r.a.add (two_ib.mul r.c)).divPos u (by decide +kernel),
    r.b.neg.divPos u (by decide +kernel),
    ((two_ib.mul r.a).add r.c).divPos u (by decide +kernel),
    ((s.mul r.d).sub (k.mul r.e)).divPos v (by decide +kernel),
    ((s.mul r.e).add (k.mul r.d)).divPos v (by decide +kernel),
    r.f.divPos ((four.mul (s.mul s)).add w) (by decide +kernel),
    ((t.mul r.g).sub (k.mul r.h)).divPos b (by decide +kernel),
    ((t.mul r.h).add (k.mul r.g)).divPos b (by decide +kernel),
    r.i.divPos (((s.add t).mul (s.add t)).add w) (by decide +kernel),
    r.j.divPos ((four.mul (t.mul t)).add w) (by decide +kernel)⟩
end Bounds

def IFm.poly (p : IFm) : MP :=
  [(⟨2,0,0,0⟩,p.a),(⟨1,1,0,0⟩,p.b),(⟨0,2,0,0⟩,p.c),
   (⟨1,0,1,0⟩,p.d),(⟨0,1,1,0⟩,p.e),(⟨0,0,2,0⟩,p.f),
   (⟨1,0,0,1⟩,p.g),(⟨0,1,0,1⟩,p.h),(⟨0,0,1,1⟩,p.i),(⟨0,0,0,2⟩,p.j)]

theorem Bounds.poly {p : IFm} {q : Form} (h : Bounds p q) : Cov p.poly q.ev := by
  unfold IFm.poly
  apply (Cov.cons (t:=(⟨2,0,0,0⟩,p.a)) h.a
    (Cov.cons (t:=(⟨1,1,0,0⟩,p.b)) h.b (Cov.cons (t:=(⟨0,2,0,0⟩,p.c)) h.c
      (Cov.cons (t:=(⟨1,0,1,0⟩,p.d)) h.d (Cov.cons (t:=(⟨0,1,1,0⟩,p.e)) h.e
        (Cov.cons (t:=(⟨0,0,2,0⟩,p.f)) h.f (Cov.cons (t:=(⟨1,0,0,1⟩,p.g)) h.g
          (Cov.cons (t:=(⟨0,1,0,1⟩,p.h)) h.h (Cov.cons (t:=(⟨0,0,1,1⟩,p.i)) h.i
            (Cov.single (k:=⟨0,0,0,2⟩) h.j)))))))))).swap
  intro x
  simp [K.atPt,Form.ev]
  ring

end
end AGlob.Basin.Edge


/-!
Exact quadratic corrections and certified polynomial enclosures.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def jr (A : Basis4) : Pt := fun i =>
  -(pw A.B*A.T 0 i + qw A.B*(kk*A.T 1 i + A.T 2 i +mm*A.T 3 i))
def ji : IV := fun i =>
  ((ip.mul (boxT 0 i)).add (iq.mul (((ikk.mul (boxT 1 i)).add (boxT 2 i)).add (imm.mul (boxT 3 i))))).neg

def qrow (A : Basis4) (j : Fin 4) :=
  let p := Form.prod (A.T 0) (jr A)
  let q := (Form.sc (gg*pw A.B) (Form.prod (A.T 0) (A.T 3))).sum
    (Form.sc (-qw A.B) (Form.prod (A.T 1) (A.T 2)))
  (Form.sc (A.S j 0) p).sum (Form.sc (A.S j 1) q)
def qbox (j : Fin 4) :=
  let p := IFm.prod (boxT 0) ji
  let q := (IFm.sc (igg.mul ip) (IFm.prod (boxT 0) (boxT 3))).sum
    (IFm.sc iq.neg (IFm.prod (boxT 1) (boxT 2)))
  (IFm.sc (boxS j 0) p).sum (IFm.sc (boxS j 1) q)

variable {A : Basis4}
theorem qreal (A : Basis4) (j : Fin 4) (x : Pt) :
    (qrow A j).ev x = nf A x j := by
  have v : lin (jr A) x = j0 (pw A.B) (qw A.B) (mv A.T x) := by
    simp only [jr,lin,j0,kon,mv]
    ring
  simp only [qrow,Form.ev_sum,Form.ev_sc,Form.ev_prod,v]
  change A.S j 0*(mv A.T x 0*j0 _ _ (mv A.T x))+
    A.S j 1*(gg*pw A.B*(mv A.T x 0*mv A.T x 3)+ -qw A.B*(mv A.T x 1*mv A.T x 2)) = _
  simp [nf,mv,lin,nx,Matrix.cons_val_two,Matrix.cons_val_three]
  left
  ring

theorem qbound (h : Exact4 A) (j : Fin 4) : Bounds (qbox j) (qrow A j) := by
  have w := params_ib h.hb
  have u : RowsOK ji (jr A) := fun i =>
    ((w.hp.mul (h.ht 0 i)).add (w.hq.mul (((kk_ib.mul (h.ht 1 i)).add (h.ht 2 i)).add
      (mm_ib.mul (h.ht 3 i))))).neg
  exact ((Bounds.prod (h.ht 0) u).sc (h.hi j 0)).sum
    ((((Bounds.prod (h.ht 0) (h.ht 3)).sc (gg_ib.mul w.hp)).sum
      ((Bounds.prod (h.ht 1) (h.ht 2)).sc w.hq.neg)).sc (h.hi j 1))

def ha (A : Basis4) := Form.first A (qrow A 0) (Form.sc (-1) (qrow A 1))
def hb (A : Basis4) := Form.second A (qrow A 0) (Form.sc (-1) (qrow A 1))
def iqa := (qbox 0).solve
def iqb := (IFm.sc (IB.num 1).neg (qbox 1)).solve
def ima := (IFm.sc (IB.num 1).neg iqa.D).sum (IFm.sc iw iqb)
def imb := (IFm.sc (IB.num 1).neg iqb.D).sum (IFm.sc iw.neg iqa)
theorem qfields (h : Exact4 A) :
    Cov ima.poly (ha A).ev ∧ Cov imb.poly (hb A).ev := by
  have p := (qbound h 0).solve h
  have q := ((qbound h 1).sc one_ib.neg).solve h
  exact ⟨(((p.D h).sc one_ib.neg).sum (q.sc h.hw)).poly,
    (((q.D h).sc one_ib.neg).sum (p.sc h.hw.neg)).poly⟩

theorem neutral (h : Exact4 A) {a b : Field} (p : Jet ima.poly (ha A).ev a)
    (q : Jet imb.poly (hb A).ev b) (x : Pt) :
    lin (a x) (rot A x) + A.w*(hb A).ev x = -nf A x 0 ∧
    lin (b x) (rot A x) - A.w*(ha A).ev x = nf A x 1 := by
  rw [Form.at_rot p,Form.at_rot q]
  simpa only [ha,hb,Form.ev_sc,qreal,neg_mul,one_mul,neg_neg] using
    Form.cancel h (qrow A 0) (Form.sc (-1) (qrow A 1)) x

end
end AGlob.Basin.Edge


/-!
A two-point bound on a sparse monomial. The degree factor is the exact
number of terms in a telescoping product difference.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def cost (m n : ℕ) (t : Term4) : ℕ × ℕ :=
  if t.1.n ≤ m then (baseS.toNat,0)
  else if t.1.n ≤ n then (t.1.n*t.2.mag,0) else (0,t.1.n*t.2.mag)
def bill (m n : ℕ) (p : MP) : ℕ × ℕ :=
  p.foldr (fun t v => let a := cost m n t; (a.1+v.1,a.2+v.2)) (0,0)
def Good (m n l u : ℕ) (p : MP) : Prop :=
  (bill m n p).1 ≤ l ∧ (bill m n p).2 ≤ u*baseS.toNat ∧ l < baseS.toNat

theorem coord (x : Pt) (i : Fin 4) : |x i| ≤ ‖x‖ := by
  simpa only [Real.norm_eq_abs] using norm_le_pi_norm x i

private def Pair (r d : ℝ) (n : ℕ) (x y : ℝ) : Prop :=
  |x| ≤ r^n ∧ |y| ≤ r^n ∧ r*|x-y| ≤ n*r^n*d

private theorem Pair.mul {r d x y u v : ℝ} {a b : ℕ}
    (h : Pair r d a x y) (k : Pair r d b u v) (p : 0 ≤ r) (q : 0 ≤ d) :
    Pair r d (a+b) (x*u) (y*v) := by
  unfold Pair
  rw [pow_add,abs_mul,abs_mul]
  refine ⟨mul_le_mul h.1 k.1 (abs_nonneg _) (pow_nonneg p _),
    mul_le_mul h.2.1 k.2.1 (abs_nonneg _) (pow_nonneg p _),?_⟩
  rw [show x*u-y*v = (x-y)*u+y*(u-v) by ring]
  refine (mul_le_mul_of_nonneg_left (abs_add_le _ _) p).trans ?_
  rw [mul_add,abs_mul,abs_mul,Nat.cast_add]
  have i := mul_le_mul h.2.2 k.1 (abs_nonneg _) (by positivity)
  have j := mul_le_mul k.2.2 h.2.1 (abs_nonneg _) (by positivity)
  linarith only [i,j]

private theorem Pair.power {r d x y : ℝ} (h : Pair r d 1 x y)
    (p : 0 ≤ r) (q : 0 ≤ d) (n : ℕ) : Pair r d n (x^n) (y^n) := by
  induction n with
  | zero => simp [Pair]
  | succ n ih =>
    rw [pow_succ,pow_succ]
    exact ih.mul h p q

theorem K.delta (k : K) {x y : Pt} {r : ℝ} (hx : ‖x‖ ≤ r) (hy : ‖y‖ ≤ r) :
    r*|k.atPt x-k.atPt y| ≤ k.n*r^k.n*‖x-y‖ := by
  have p := (norm_nonneg _).trans hx
  have q := norm_nonneg (x-y)
  have h (i : Fin 4) (m : ℕ) : Pair r ‖x-y‖ m ((x i)^m) ((y i)^m) := by
    refine Pair.power ?_ p q m
    simp only [Pair,pow_one,Nat.cast_one,one_mul]
    exact ⟨(coord x i).trans hx,(coord y i).trans hy,
      mul_le_mul_of_nonneg_left (coord (x-y) i) p⟩
  exact ((((h 0 k.a).mul (h 1 k.b) p q).mul (h 2 k.c) p q).mul (h 3 k.d) p q).2.2

theorem K.zero_of_ne (k : K) (h : k.n ≠ 0) : k.atPt 0 = 0 := by
  unfold K.n at h
  simp only [K.atPt,Pi.zero_apply,mul_eq_zero,zero_pow_eq_zero]
  omega

theorem Cov.zero {p : MP} {f : Pt → ℝ} (h : Cov p f)
    {m n : ℕ} (a : (bill m n p).1 < baseS.toNat) : f 0 = 0 := by
  induction h with
  | nil => rfl
  | @cons t p b f ht hp ih =>
    change (cost m n t).1 + (bill m n p).1 < baseS.toNat at a
    have nz : t.1.n ≠ 0 := by
      intro e
      simp only [cost,e,Nat.zero_le,if_true] at a
      omega
    dsimp only
    rw [K.zero_of_ne _ nz,ih (by omega),mul_zero,add_zero]

variable {p : MP} {f : Pt → ℝ} {x y : Pt} {r : ℝ} {m n l u : ℕ}

private theorem monomial_cost (t : Term4) (m n : ℕ) (ok : (cost m n t).1 < baseS.toNat) (hr : 0 ≤ r) (hu : r ≤ 1) :
    (t.2.mag:ℝ)*(t.1.n:ℝ)*r^t.1.n ≤
      ((cost m n t).1 * r^m + ((cost m n t).2:ℝ)*r^n)*r := by
  have z : ¬ t.1.n ≤ m := by
    intro w
    simp only [cost,if_pos w,lt_self_iff_false] at ok
  rcases le_or_gt t.1.n n with h|h
  · simp only [cost,if_neg z,if_pos h,Nat.cast_mul,Nat.cast_zero,zero_mul,add_zero]
    rw [mul_comm (t.2.mag:ℝ),mul_assoc ((t.1.n:ℝ)*(t.2.mag:ℝ)),←pow_succ]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hr hu (lt_of_not_ge z)) (by positivity)
  · simp only [cost,if_neg z,if_neg h.not_ge,Nat.cast_mul,Nat.cast_zero,zero_mul,zero_add]
    rw [mul_comm (t.2.mag:ℝ),mul_assoc ((t.1.n:ℝ)*(t.2.mag:ℝ)),←pow_succ]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hr hu h) (by positivity)

private theorem monomial_est (t : Term4) (m n : ℕ) (ok : (cost m n t).1 < baseS.toNat) {a : ℝ} (ha : t.2.holds a)
    (hx : ‖x‖ ≤ r) (hy : ‖y‖ ≤ r) (hr : 0 < r) (hu : r ≤ 1) :
    |a*(t.1.atPt x-t.1.atPt y)| * (baseS:ℝ) ≤
      ((cost m n t).1 * r^m + ((cost m n t).2:ℝ)*r^n)*‖x-y‖ := by
  rw [abs_mul]
  apply le_of_mul_le_mul_left _ hr
  have v := mul_le_mul ha.bound (K.delta t.1 hx hy) (mul_nonneg hr.le (abs_nonneg _))
    (Nat.cast_nonneg _)
  have w := mul_le_mul_of_nonneg_right (monomial_cost t m n ok hr.le hu) (norm_nonneg (x-y))
  linarith only [v,w]

theorem Cov.delta (h : Cov p f) (m n : ℕ) (ok : (bill m n p).1 < baseS.toNat) (hx : ‖x‖ ≤ r) (hy : ‖y‖ ≤ r)
    (hr : 0 < r) (hu : r ≤ 1) :
    |f x-f y| * (baseS:ℝ) ≤ ((bill m n p).1 * r^m + ((bill m n p).2:ℝ)*r^n)*‖x-y‖ := by
  induction h with
  | nil => simp [bill]
  | @cons t p a f ht _ ih =>
    change (cost m n t).1 + (bill m n p).1 < baseS.toNat at ok
    dsimp only
    rw [show a*t.1.atPt x+f x-(a*t.1.atPt y+f y) =
      a*(t.1.atPt x-t.1.atPt y)+(f x-f y) by ring]
    refine (mul_le_mul_of_nonneg_right (abs_add_le _ _) ib_zero.le).trans ?_
    change _ ≤ (((cost m n t).1+(bill m n p).1:ℕ) * r^m + (((cost m n t).2+(bill m n p).2:ℕ):ℝ)*r^n)*‖x-y‖
    push_cast
    linarith only [ih (by omega),monomial_est t m n (by omega) ht hx hy hr hu]

theorem Good.delta (g : Good m n l u p) (h : Cov p f) (hx : ‖x‖ ≤ r) (hy : ‖y‖ ≤ r)
    (hu : r ≤ 1) :
    |f x-f y| ≤ ((l:ℝ)/(baseS:ℝ)*r^m+u*r^n)*‖x-y‖ := by
  rcases ((norm_nonneg _).trans hx).eq_or_lt with e|hr
  · have a := norm_le_zero_iff.mp (hx.trans e.ge)
    have b := norm_le_zero_iff.mp (hy.trans e.ge)
    simp [a,b]
  have low : ((bill m n p).1:ℝ) ≤ l := Nat.cast_le.mpr g.1
  have high : ((bill m n p).2:ℝ) ≤ u*(baseS:ℝ) := by
    have q := g.2.1
    have t : ((bill m n p).2:ℝ) ≤ ((u*baseS.toNat:ℕ):ℝ) := Nat.cast_le.mpr q
    norm_num [baseS] at t ⊢
    exact t
  apply le_of_mul_le_mul_right _ ib_zero
  refine (Cov.delta h m n (g.1.trans_lt g.2.2) hx hy hr hu).trans ?_
  rw [mul_right_comm _ ‖x-y‖]
  apply mul_le_mul_of_nonneg_right _ (norm_nonneg _)
  rw [add_mul,mul_right_comm _ (r^m),div_mul_cancel₀ _ ib_zero.ne',mul_right_comm (u:ℝ)]
  exact add_le_add (mul_le_mul_of_nonneg_right low (pow_nonneg hr.le _)) (mul_le_mul_of_nonneg_right high (pow_nonneg hr.le _))

theorem Good.centered (g : Good m n l u p) (h : Cov p f) :
    f 0 = 0 := Cov.zero h (g.1.trans_lt g.2.2)

end
end AGlob.Basin.Edge


/-!
A parameter perturbation of the endpoint dissipation certificate. Freeze the
polynomial part of the energy, keep the entropy weight at the true parameter,
and use exact divided differences. Interval dependence is harmless here.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def entire : IB := ⟨878642310083113715888022,878642310083213715888023⟩
def gapI : IB := ⟨0,100000000000⟩
def denom := ((igg.mul imm).add ((igg.mul ((IB.num 1).add ikk)).mul entire)).add (entire.mul entire)
def oneI := IB.num 1
def iScale : IB := IB.point 10000000000
def iSlope := (idd.mul (oneI.add ikk)).add oneI
def iLdiff := ((igg.mul (oneI.add ikk)).add entire).add iB
def iPdiff := (((mcw entire).add (iB.mul iSlope)).sub (ip.mul iLdiff)).divPos denom
def iQdiff := ((igg.sub (idd.mul (entire.add iB))).sub (iq.mul iLdiff)).divPos denom
def mVariation := mscale iScale (msub (msub (mentr oneI) (mentr iz))
  (msub (mdot mgrad1 (morigF iPdiff iQdiff)) (mdot mgrad1 (morigF iz iz))))

def slope := dd*(1+kk)+1
def ld (b B : ℝ) := gg*(1+kk)+b+B
def pdif (b B : ℝ) := (cw b+B*slope-pw B*ld b B)/lw b
def qdif (b B : ℝ) := (gg-dd*(b+B)-qw B*ld b B)/lw b

theorem jumpP {b B : ℝ} (hb : 0 < b) (hB : 0 < B) :
    pw b = (b-B)*pdif b B+pw B := by
  have t := (lw_pos hb.le).ne'
  have s := (lw_pos hB.le).ne'
  unfold pdif pw
  field_simp
  unfold cw ld slope lw
  ring

theorem jumpQ {b B : ℝ} (hb : 0 < b) (hB : 0 < B) :
    qw b = (b-B)*qdif b B+qw B := by
  have t := (lw_pos hb.le).ne'
  have s := (lw_pos hB.le).ne'
  unfold qdif qw
  field_simp
  unfold ld lw
  ring

variable {b : ℝ} {A : Basis4} {v : Field}

structure Near (A : Basis4) (b : ℝ) : Prop where
  h : Exact4 A
  side : A.B < b
  bound : b-A.B ≤ 1/10^13

theorem Near.pos (q : Near A b) : 0 < b := q.h.bpos.trans q.side
theorem Near.gap (q : Near A b) : gapI.holds (b-A.B) := by
  norm_num [IB.holds,gapI,baseS]
  constructor <;> linarith only [q.side,q.bound]
theorem Near.ib (q : Near A b) : entire.holds b := by
  have v := q.h.hb
  norm_num [IB.holds,iB,entire,baseS] at v ⊢
  constructor <;> linarith only [q.side,q.bound,v.1,v.2]
theorem Near.top (q : Near A b) : b ≤ 879/1000 := by
  have v := q.ib
  norm_num [IB.holds,entire,baseS] at v
  linarith only [v.2]
theorem Near.lt (q : Near A b) : b < 1 := q.top.trans_lt (by norm_num)
theorem Near.param (q : Near A b) : nw b ∈ Ioo (0:ℝ) δ_V :=
  ⟨nw_pos q.pos.le q.lt,nw_lt q.pos q.lt.le⟩

theorem divided (h : Exact4 A) (hb : entire.holds b) :
    iPdiff.holds (pdif b A.B) ∧ iQdiff.holds (qdif b A.B) := by
  have v := ((gg_ib.mul mm_ib).add ((gg_ib.mul (one_ib.add kk_ib)).mul hb)).add (hb.mul hb)
  have w := params_ib h.hb
  have il := (((gg_ib.mul (one_ib.add kk_ib)).add hb).add h.hb)
  have r := (dd_ib.mul (one_ib.add kk_ib)).add one_ib
  have c := (dd_ib.mul mm_ib).add (r.mul hb)
  exact ⟨((c.add (h.hb.mul r)).sub (w.hp.mul il)).divPos v (by decide +kernel),
    ((gg_ib.sub (dd_ib.mul (hb.add h.hb))).sub (w.hq.mul il)).divPos v (by decide +kernel)⟩

def diss (A : Basis4) (v : Field) (b : ℝ) (x : Pt) :=
  entr A.T b x - lin (hiG A v x) (origF A.T A.S (pw b) (qw b) x)
def changeD (A : Basis4) (v : Field) (b : ℝ) (x : Pt) :=
  entr A.T 1 x-entr A.T 0 x -
  (lin (hiG A v x) (origF A.T A.S (pdif b A.B) (qdif b A.B) x)-
    lin (hiG A v x) (origF A.T A.S 0 0 x))

theorem change_cov (h : Exact4 A) (hb : entire.holds b) (hv : VC (mpd mixedPol) v) :
    Cov mVariation (fun x => (1/10^14)*changeD A v b x) := by
  obtain ⟨u,w⟩ := divided h hb
  have g : VC mgrad1 (hiG A v) := grad1_cov h.toBoxed (cor_ib h.toBoxed) hv
  have s : iScale.holds (1/10^14) := by norm_num [iScale,IB.holds,IB.point,baseS]
  exact (((entr_cov h.ht one_ib).sub (entr_cov h.ht iz_ok)).sub
    ((g.dot (origF_cov h.toBoxed u w)).sub (g.dot (origF_cov h.toBoxed iz_ok iz_ok)))).scale s

theorem formula (h : Exact4 A) (hb : 0 < b) (v : Field) (x : Pt) :
    diss A v b x = remD A (cor A) v x+(b-A.B)*changeD A v b x := by
  have mix := vx_mix (d:=1) (i:=-(b-A.B)) (j:=b-A.B) (k:=1)
    (p:=pw b) (q:=qw b) (pm':=pdif b A.B) (qm':=qdif b A.B)
    (p':=pw A.B) (q':=qw A.B) (by ring)
    (by simpa only [one_mul] using jumpP hb h.bpos)
    (by simpa only [one_mul] using jumpQ hb h.bpos) (mv A.T x)
  have e := (mix.mv A.S).dot (hiG A v x)
  have f : entr A.T b x = entr A.T A.B x + (b-A.B)*(entr A.T 1 x-entr A.T 0 x) := by
    unfold entr cw
    ring
  rw [remD_eq h,←endF_eq h]
  unfold diss changeD origF hiG
  unfold hiG at e
  linear_combination f-e

end
end AGlob.Basin.Edge



/-!
Sparse polynomials for the center transformation and the error.
The approximations are arbitrary rational constants checked below.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def approx (n : Int) := (n:ℝ)/100000000000000000
def enc (n : Int) := IB.point (n*10000000)
theorem inside (n : Int) : (enc n).holds (approx n) := by
  unfold IB.holds enc approx IB.point baseS
  push_cast
  constructor <;> exact le_of_eq (by ring)
def coeffs (xs : List K) (ds : List Int) : MP := (xs.zip ds).map (fun v => (v.1,enc v.2))
theorem represented (ks : List K) (ds : List Int) : ∃ f, Cov (coeffs ks ds) f := by
  induction ks generalizing ds with
  | nil => exact ⟨_,Cov.nil⟩
  | cons k ks ih =>
    cases ds with
    | nil => exact ⟨_,Cov.nil⟩
    | cons a t =>
      obtain ⟨f,hf⟩ := ih t
      exact ⟨_,Cov.cons (t:=(k,enc a)) (inside a) hf⟩

def c3keys : List K := [⟨3,0,0,0⟩,⟨2,1,0,0⟩,⟨1,2,0,0⟩,⟨0,3,0,0⟩,⟨2,0,1,0⟩,⟨1,1,1,0⟩,⟨0,2,1,0⟩,⟨1,0,2,0⟩,⟨0,1,2,0⟩,⟨0,0,3,0⟩,⟨2,0,0,1⟩,⟨1,1,0,1⟩,⟨0,2,0,1⟩,⟨1,0,1,1⟩,⟨0,1,1,1⟩,⟨0,0,2,1⟩,⟨1,0,0,2⟩,⟨0,1,0,2⟩,⟨0,0,1,2⟩,⟨0,0,0,3⟩]
def c3a : MP := coeffs c3keys [-33389740636094065, -66263880284563221, 18700486031059097, 19894521957875912, -3605709259923724, 4356468778447313, 15031873792448461, 5120057308555444, -8224173296115785, -529373277183285, 4667168948888269, -1670993088468650, -25645546015360, -1038747542945967, 459690797385207, -289314424892506, -29065066226930, 5161325585346, -423101720449, 32314999239]
def c3b : MP := coeffs c3keys [-32562161751854428, 24133550285037088, 104266799666498770, -35200762054086728, 27801593261267370, -5477096986385403, 25859035470227508, -6597232116534075, -3825756013637120, 527729230070614, 3504234695931743, -9421892917282924, 455784026355204, -1343490478192087, 3515170547255136, -6081134125550, -25468192567302, 41691230177334, 3405814926350, 40170205568]
def linearkeys : List K := [⟨1,0,0,0⟩,⟨0,1,0,0⟩,⟨0,0,1,0⟩,⟨0,0,0,1⟩]
def lineara : MP := coeffs linearkeys [45627757694236264, -30678251163475343, 15728396772038162, -4047177376944713]
def linearb : MP := coeffs linearkeys [30678251163475343, 45627757694236264, 10698721149313686, -5123422970325168]
def growNum : Int := 89454599734707291
def grow := approx growNum
def igrow := enc growNum
def spinNum : Int := -28791190773271629
def spin := approx spinNum
def ispin := enc spinNum
def crNum : Int := -18311461413310387
def cr := approx crNum
def icr := enc crNum
def ciNum : Int := -26918768701226882
def ci := approx ciNum
def ici := enc ciNum

def mW : MV := fun i => msub (morigF iPdiff iQdiff i) (morigF iz iz i)
def offA := madd (madd ima.poly c3a) (mscale gapI lineara)
def offB := madd (madd imb.poly c3b) (mscale gapI linearb)
def mA := madd gx offA
def mB := madd (mneg gy) offB
def mRad := madd (msq mA) (msq mB)
def mBaseA := msub
  (madd (madd (mdot (mpd ima.poly) mnf) (mdot (mpd c3a) mendF)) (mscale iw c3b))
  (mmul (msub (mscale icr mA) (mscale ici mB)) mRad)
def mBaseB := msub
  (msub (madd (mdot (mpd imb.poly) mnf) (mdot (mpd c3b) mendF)) (mscale iw c3a))
  (mmul (madd (mscale ici mA) (mscale icr mB)) mRad)
def mSlope (p c l f : MP) := madd (mdot (mpd l) mendF)
  (madd (madd (madd f (mdot (mpd p) mW)) (mdot (mpd c) mW)) (mscale gapI (mdot (mpd l) mW)))
def mExtraA := msub (madd (mSlope ima.poly c3a lineara (mW 0)) (mscale iw linearb))
  (msub (mscale igrow mA) (mscale ispin mB))
def mExtraB := msub (msub (mSlope imb.poly c3b linearb (mneg (mW 1))) (mscale iw lineara))
  (madd (mscale igrow mB) (mscale ispin mA))
def mH (i : Fin 4) := madd (mnf i) (mscale gapI (mW i))

end
end AGlob.Basin.Edge


/-!
Bounds on low-degree defects and on all remaining coefficients.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

set_option maxHeartbeats 360000000
set_option maxRecDepth 32768
theorem offset_a : Good 0 1 (10^14) 20 offA := by unfold Good; decide +kernel
theorem offset_b : Good 0 1 (10^14) 20 offB := by unfold Good; decide +kernel
theorem stable_ok (j : Fin 2) : Good 0 1 (10^14) 40 (mH (High.idx j)) := by
  fin_cases j <;> unfold Good <;> decide +kernel
theorem extra_a : Good 0 1 (10^14) 130 mExtraA := by unfold Good; decide +kernel
theorem extra_b : Good 0 1 (10^14) 130 mExtraB := by unfold Good; decide +kernel
theorem main_a : Good 2 3 (10^14) 300 mBaseA := by unfold Good; decide +kernel
theorem main_b : Good 2 3 (10^14) 300 mBaseB := by unfold Good; decide +kernel

end
end AGlob.Basin.Edge


/-!
A certified small chart. The estimates allow a linear residual well below
the linear growth, and need no inversion of a nonlinear map.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2300000
set_option maxRecDepth 8192

def capR : ℝ := 0.00002
theorem cap_pos : 0 < capR := by norm_num [capR]

structure Micro (N : ℝ) (p : State) where
  m : Model
  outer : Set State
  compact : IsCompact outer
  center : p ∈ outer
  zero : m.f.centered p
  ca : ContinuousOn m.f.a outer
  cb : ContinuousOn m.f.b outer
  cs : ∀ j, ContinuousOn (m.f.s j) outer
  injective : ∀ z ∈ outer, ∀ w ∈ outer, z ≠ w → 0 < m.f.sep z w
  bound : ∀ z ∈ outer, m.f.size z ≤ capR
  local_ball : ∀ z ∈ outer, ∀ᶠ w in 𝓝 z, m.f.size w ≤ capR → w ∈ outer
  regular : ∀ z ∈ outer, ContinuousAt m.f.size z

  seed : ∃ z ∈ outer, InNonnegOrthant z ∧ 0 < U z ∧ 0 < m.f.R z ∧ m.f.tight z p
  cre : ContinuousOn (fun z => (m.err z).re) outer
  cim : ContinuousOn (fun z => (m.err z).im) outer
  alpha : m.r.α < 1 / 10^13
  no_cubic : ∀ j, m.r.cubic j = 0
  err0 : m.err p = 0
  stable0 : ∀ j, m.remS j p = 0
  deriv : ∀ {x : Path} {t : ℝ}, IsSolution N x → 0 ≤ t → x t ∈ outer →
    HasDerivWithinAt (fun v => m.f.a (x v)) (m.vel (x t)).re (Ici 0) t ∧
    HasDerivWithinAt (fun v => m.f.b (x v)) (m.vel (x t)).im (Ici 0) t ∧
    ∀ j, HasDerivWithinAt (fun v => m.f.s j (x v)) (m.velS j (x t)) (Ici 0) t

  diff : ∀ {z w : State}, z ∈ outer → w ∈ outer → ∀ {r : ℝ},
    m.f.size z ≤ r → m.f.size w ≤ r → r ≤ capR →
    ‖m.err z-m.err w‖ ≤ 0.02*(m.r.α+r^2)*m.f.sep z w
  diffS : ∀ j, ∀ {z w : State}, z ∈ outer → w ∈ outer →
    |m.remS j z-m.remS j w| ≤ 0.001*m.f.sep z w

namespace Micro
variable {N : ℝ} {p : State} (c : Micro N p) {z w : State}

def inner := {z ∈ c.outer | c.m.f.size z ≤ 0.05}

theorem inner_eq : c.inner = c.outer := by
  ext z
  exact ⟨fun h => h.1,fun h => ⟨h,(c.bound z h).trans (by norm_num [capR])⟩⟩
theorem small (h : z ∈ c.inner) : ‖c.m.f.Z z‖ ≤ 0.05 :=
  (c.m.f.szZ _).trans h.2
theorem size_nn (z : State) : 0 ≤ c.m.f.size z :=
  (norm_nonneg _).trans (c.m.f.szZ z)
theorem sep_nn (z w : State) : 0 ≤ c.m.f.sep z w :=
  (norm_nonneg _).trans (c.m.f.sepZ z w)
theorem sq_bound (hz : z ∈ c.inner) : |c.m.f.R z| ≤ 0.05^2 := by
  rw [c.m.f.radius,abs_of_nonneg (sq_nonneg _)]
  exact pow_le_pow_left₀ (norm_nonneg _) (c.small hz) 2

theorem sq_diff (hz : z ∈ c.inner) (hw : w ∈ c.inner) :
    |c.m.f.R z-c.m.f.R w| ≤ 0.1 * c.m.f.sep z w := by
  rw [c.m.f.radius,c.m.f.radius,sq_sub_sq,abs_mul,abs_of_nonneg
    (add_nonneg (norm_nonneg _) (norm_nonneg _))]
  exact mul_le_mul (by linarith only [c.small hz,c.small hw])
    ((abs_norm_sub_norm_le _ _).trans (c.m.f.sepZ z w)) (abs_nonneg _) (by norm_num)


theorem origin : c.m.f.size p = 0 := by
  simp only [Frame.size,c.m.f.centerZ c.zero,c.zero.2.2,norm_zero,abs_zero,max_self]

theorem central (h : z ∈ c.outer) :
    ‖c.m.err z‖ ≤ 0.02*(c.m.r.α+c.m.f.size z^2)*c.m.f.size z := by
  have t := c.diff h c.center le_rfl (c.origin.trans_le (c.size_nn z)) (c.bound z h)
  rwa [c.err0,sub_zero,c.m.f.base c.zero] at t

theorem stable (j : Fin 2) (h : z ∈ c.outer) :
    |c.m.remS j z| ≤ 0.001*c.m.f.size z := by
  have t := c.diffS j h c.center
  rwa [c.stable0,sub_zero,c.m.f.base c.zero] at t

private theorem nonlinear_bound {K : Type} [NormedField K] (a b r s g u v : K) {d t : ℝ}
    (dt : 0 ≤ d) (nt : 0 ≤ t) (ht : t ≤ 0.05)
    (hb : ‖b‖ ≤ 0.05) (ha : ‖a-b‖ ≤ d)
    (hr : ‖r‖ ≤ 0.05^2) (hs : ‖r-s‖ ≤ 0.1*d)
    (hg : ‖g‖ ≤ 0.7) (he : ‖u-v‖ ≤ 225*t^4*d) :
    ‖g*r*a+u-(g*s*b+v)‖ ≤ 0.007*d := by
  rw [show g*r*a+u-(g*s*b+v) = g*(r*(a-b)+(r-s)*b)+(u-v) by ring]
  have sub : ‖r*(a-b)+(r-s)*b‖ ≤ 0.05^2*d+0.1*d*0.05 := by
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul,norm_mul]
    exact add_le_add (mul_le_mul hr ha (norm_nonneg _) (by norm_num))
      (mul_le_mul hs hb (norm_nonneg _) (by positivity))
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul]
  have eu : ‖u-v‖ ≤ 225*(0.05:ℝ)^4*d :=
    he.trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left
      (pow_le_pow_left₀ nt ht 4) (by norm_num)) dt)
  exact (add_le_add (mul_le_mul hg sub (norm_nonneg _) (by norm_num)) eu).trans
    (by linarith only [dt])

theorem central_diff (hz : z ∈ c.inner) (hw : w ∈ c.inner) :
    ‖c.m.nonlinear z-c.m.nonlinear w‖ ≤ 0.007*c.m.f.sep z w := by
  have d := c.diff hz.1 hw.1 (c.bound z hz.1) (c.bound w hw.1) le_rfl
  have e : ‖c.m.err z-c.m.err w‖ ≤ 225*(0.05:ℝ)^4*c.m.f.sep z w :=
    d.trans (mul_le_mul_of_nonneg_right (by
      unfold capR
      linarith only [c.m.r.growth.2]) (c.sep_nn z w))
  refine nonlinear_bound _ _ _ _ _ _ _ (c.sep_nn z w) (by norm_num : (0:ℝ) ≤ 0.05)
    le_rfl (c.small hw) (c.m.f.sepZ z w) ?_ ?_ (c.m.r.magnitude.le.trans (by norm_num)) e
  · simpa only [Complex.norm_real,Real.norm_eq_abs] using c.sq_bound hz
  · rw [←Complex.ofReal_sub,Complex.norm_real,Real.norm_eq_abs]
    exact c.sq_diff hz hw

theorem stable_diff (j : Fin 2) (hz : z ∈ c.inner) (hw : w ∈ c.inner) :
    |c.m.nonlinearS j z-c.m.nonlinearS j w| ≤ 0.007*c.m.f.sep z w := by
  simp only [Model.nonlinearS,c.no_cubic,zero_mul,zero_add]
  exact (c.diffS j hz.1 hw.1).trans (mul_le_mul_of_nonneg_right (by norm_num) (c.sep_nn z w))

end Micro
namespace Micro
variable {N : ℝ} {p : State} (c : Micro N p) {z w : State}

private theorem cone_arith {s a b h k l mu α₀ ω₀ : ℝ}
    (hs : 0 < |s|) (ha : |a| ≤ |s|) (hb : |b| ≤ |s|)
    (hh : |h| ≤ 0.007*|s|) (hk : |k| ≤ 0.007*|s|) (hl : |l| ≤ 0.007*|s|)
    (hs₀ : mu < -1.7) (hα : 0 < α₀) :
    2*s*(mu*s+h)-(2*a*(α₀*a-ω₀*b+k)+2*b*(α₀*b+ω₀*a+l)) < 0 := by
  have prod {u v : ℝ} (hu : |u| ≤ |s|) (hv : |v| ≤ 0.007*|s|) :
      |u*v| ≤ 0.007*s^2 := by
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

end Micro

end
end AGlob.Basin.Edge


/-!
Exact angular identities and verified radial inequalities at the two
radii. The central derivative is outward for R ≤ α and inward at the cap.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2300000
set_option maxRecDepth 8192

namespace Micro
variable {N : ℝ} {p : State} (c : Micro N p) {z : State} {x : Path} {t : ℝ}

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

theorem Q_bound (hz : z ∈ c.outer) (h : 0 < c.m.f.R z) (e : c.m.f.size z = ‖c.m.f.Z z‖) :
    ‖c.m.Q z‖ ≤ 0.02*(c.m.r.α+c.m.f.R z) := by
  rw [Model.Q,norm_div,div_le_iff₀ (c.m.f.positiveZ h)]
  refine (c.central hz).trans ?_
  rw [e,c.m.f.radius]

theorem corrections (hz : z ∈ c.outer) (h : 0 < c.m.f.R z) (e : c.m.f.size z = ‖c.m.f.Z z‖) :
    |(c.m.L z).re-c.m.r.α| ≤ 0.34*c.m.f.R z + 0.02*(c.m.r.α+c.m.f.R z) ∧
    |(c.m.L z).im-c.m.r.ω| ≤ 0.34*c.m.f.R z + 0.02*(c.m.r.α+c.m.f.R z) := by
  have b : ‖c.m.L z-c.m.lin‖ ≤ 0.34*c.m.f.R z + 0.02*(c.m.r.α+c.m.f.R z) := by
    rw [Model.L,add_assoc,add_sub_cancel_left]
    refine (norm_add_le _ _).trans (add_le_add ?_ (c.Q_bound hz h e))
    rw [norm_mul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos h]
    exact mul_le_mul_of_nonneg_right c.m.r.magnitude.le h.le
  exact ⟨(Complex.abs_re_le_norm _).trans b,(Complex.abs_im_le_norm _).trans b⟩

theorem rates (hz : z ∈ c.inner) (h : c.m.f.tight z p) :
    |(c.m.L z).re| < 0.0013 ∧ 1 < (c.m.L z).im ∧ (c.m.L z).im < 1.2 := by
  obtain ⟨a,b⟩ := c.corrections hz.1 (c.tight_pos h) (c.centered_size h)
  have r := le_of_abs_le (c.sq_bound hz)
  obtain ⟨i,j⟩ := abs_le.mp a
  obtain ⟨k,l⟩ := abs_le.mp b
  rw [abs_lt]
  exact ⟨⟨by linarith only [i,r,c.m.r.growth.1,c.m.r.growth.2],by linarith only [j,r,c.alpha]⟩,
    by linarith only [k,r,c.m.r.growth.2,c.m.r.freq.1],by linarith only [l,r,c.m.r.growth.2,c.m.r.freq.2]⟩

theorem expands (hz : z ∈ c.inner) (h : 0 < c.m.f.R z) (low : c.m.f.R z ≤ c.m.r.α)
    (cone : ∀ j, c.m.f.gap j z p ≤ 0) : 0 < c.m.dr z := by
  have e := c.m.f.center_size c.zero cone
  have l := (abs_le.mp (c.corrections hz.1 h e).1).1
  have r := le_of_abs_le (c.sq_bound hz)
  rw [c.m.log_dr h]
  exact mul_pos (mul_pos (by norm_num) h)
    (by linarith only [l,low,h,mul_le_mul_of_nonneg_right r h.le])


theorem central_shell (hz : z ∈ c.outer) (lo : capR ≤ c.m.f.size z)
    (e : c.m.f.size z = ‖c.m.f.Z z‖) : c.m.dr z < 0 := by
  have r : c.m.f.R z = capR^2 := by rw [c.m.f.radius,←e,le_antisymm (c.bound z hz) lo]
  have h : 0 < c.m.f.R z := by rw [r]; exact sq_pos_of_pos cap_pos
  have q := (Complex.abs_re_le_norm _).trans (c.Q_bound hz h e)
  rw [c.m.log_dr h]
  apply mul_neg_of_pos_of_neg (mul_pos (by norm_num) h)
  simp only [Model.L,Model.lin,Complex.add_re,Complex.re_mul_ofReal]
  unfold capR at r
  linarith only [le_of_abs_le q,c.alpha,mul_lt_mul_of_pos_right c.m.r.damping h,r]

theorem stable_shell (j : Fin 2) (hz : z ∈ c.outer) (lo : capR ≤ c.m.f.size z)
    (e : c.m.f.size z = |c.m.f.s j z|) : 2*c.m.f.s j z*c.m.velS j z < 0 := by
  have sp := sq_pos_of_ne_zero (abs_pos.mp ((cap_pos.trans_le lo).trans_eq e))
  have g : c.m.f.s j z*c.m.remS j z ≤ 0.001*(c.m.f.s j z)^2 := by
    apply le_of_abs_le
    rw [abs_mul]
    refine (mul_le_mul_of_nonneg_left (c.stable j hz) (abs_nonneg _)).trans ?_
    rw [e,←mul_assoc,mul_comm |c.m.f.s j z|,mul_assoc,←pow_two,sq_abs]
  simp only [Model.velS,Model.nonlinearS,c.no_cubic,zero_mul,zero_add]
  linarith only [sp,g,mul_lt_mul_of_pos_right (c.m.r.stable j) sp]
end Micro

end
end AGlob.Basin.Edge


/-!
A stationary minimum of the squared radius on a compact nonzero limit set
absorbs the linear chart error. No uniform angular estimate at radius zero
is assumed.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2300000
set_option maxRecDepth 8192

namespace Micro
variable {N : ℝ} {p : State} (c : Micro N p) {z w : State}

private theorem quotient_arith {u v : ℝ} (a : 0 ≤ u) (b : u < v) :
    0.04*v^2*(v-u)+0.04*v^2*(v-u) ≤ 0.1*(v^2-u^2)*v := by
  have p := a.trans b.le
  linarith only [mul_nonneg (mul_nonneg a p) (sub_nonneg.mpr b.le),
    mul_nonneg (sq_nonneg v) (sub_nonneg.mpr b.le)]

theorem quotient (hz : z ∈ c.inner) (hw : w ∈ c.inner) (tz : c.m.f.tight z p)
    (tw : c.m.f.tight w p) (pair : c.m.f.tight z w) (ang : c.m.f.same z w)
    (lt : c.m.f.R z < c.m.f.R w) (big : c.m.r.α ≤ c.m.f.R w) :
    ‖c.m.Q w-c.m.Q z‖ ≤ 0.1*(c.m.f.R w-c.m.f.R z) := by
  have a := c.tight_pos tz
  have b := c.tight_pos tw
  have nz := norm_pos_iff.mp (c.m.f.positiveZ a)
  have nw := c.m.f.positiveZ b
  have k := c.m.f.along a b pair ang lt
  have ll : ‖c.m.f.Z z‖ < ‖c.m.f.Z w‖ :=
    (sq_lt_sq₀ (norm_nonneg _) (norm_nonneg _)).mp (by rwa [←c.m.f.radius,←c.m.f.radius])

  have q : ‖c.m.Q z‖ ≤ 0.04*‖c.m.f.Z w‖^2 := by
    rw [←c.m.f.radius]
    exact (c.Q_bound hz.1 a (c.centered_size tz)).trans (by linarith only [lt,big])
  have d := c.diff hz.1 hw.1 ((c.centered_size tz).trans_le ll.le) (c.centered_size tw).le
    ((c.centered_size tw).symm.trans_le (c.bound _ hw.1))
  rw [k,norm_sub_rev] at d
  have dd : ‖c.m.err w-c.m.err z‖ ≤
      0.04*‖c.m.f.Z w‖^2*(‖c.m.f.Z w‖-‖c.m.f.Z z‖) := by
    refine d.trans (mul_le_mul_of_nonneg_right ?_ (sub_nonneg.mpr ll.le))
    rw [←c.m.f.radius]
    linarith only [big]
  have ds : ‖c.m.f.Z w-c.m.f.Z z‖ ≤ ‖c.m.f.Z w‖-‖c.m.f.Z z‖ := by
    rw [norm_sub_rev,←k]
    exact c.m.f.sepZ z w
  apply le_of_mul_le_mul_right _ nw
  have e : (c.m.Q w-c.m.Q z)*c.m.f.Z w =
      (c.m.err w-c.m.err z) - c.m.Q z*(c.m.f.Z w-c.m.f.Z z) := by
    have e₁ : c.m.Q z*c.m.f.Z z = c.m.err z := div_mul_cancel₀ _ nz
    have e₂ : c.m.Q w*c.m.f.Z w = c.m.err w := div_mul_cancel₀ _ (norm_pos_iff.mp nw)
    rw [sub_mul,mul_sub,e₁,e₂]
    ring
  rw [←norm_mul,e,c.m.f.radius,c.m.f.radius]
  refine (norm_sub_le _ _).trans ?_
  rw [norm_mul]
  exact (add_le_add dd (mul_le_mul q ds (norm_nonneg _) (by positivity))).trans
    (quotient_arith (norm_nonneg _) ll)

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

private theorem angular_arith {a b u v d : ℝ} (ha : |a| < 0.0013)
    (hu : 1 < u) (hv : 1 < v) (v₁ : v < 1.2) (hd : 0 < d)
    (hb : b-a ≤ -0.08*d) (h : |v-u| ≤ 0.44*d) :
    b/v-a/u ≤ -0.06*d := by
  have pu : 0 < u := zero_lt_one.trans hu
  have pv : 0 < v := zero_lt_one.trans hv
  have k : |a*(v-u)| ≤ 0.0013*(0.44*d) := by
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

end Micro

end
end AGlob.Basin.Edge


/-!
From one small limit point to a unique globally attracting cycle outside the
equilibrium stable set. The maximum over faces also covers all ties.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2300000
set_option maxRecDepth 8192

namespace Micro
variable {N : ℝ} {p : State} (c : Micro N p) {z : State} {x : Path} {t : ℝ}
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
    (lo : capR ≤ c.m.f.size (x t)) (e : c.face i (x t) = c.level (x t)) :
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
    (lo : capR^2 ≤ c.level (x t)) :
    ∃ g : State → ℝ, (∀ z ∈ c.outer, g z ≤ c.level z) ∧ g (x t) = c.level (x t) ∧
        ∃ d < 0, HasDerivAt (fun s => g (x s)) d t := by
  obtain ⟨i,e⟩ := c.active (x t)
  have l := (sq_le_sq₀ (cap_pos.le) (c.size_nn _)).mp lo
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
    {r : ℝ} (lo : capR ≤ r) (le : c.m.f.size (x 0) ≤ r) :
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
    c.pushes hx hz le_rfl (c.bound _ hz)] with t h₁ h₂
  exact h₁ h₂.le

theorem csizes : ContinuousOn c.m.f.size c.outer :=
  fun _ hz => (c.regular _ hz).continuousWithinAt


theorem interior_outer (hz : z ∈ c.outer) (lo : c.level z < capR^2) :
    z ∈ interior c.outer := by
  have r := (sq_lt_sq₀ (c.size_nn z) cap_pos.le).mp lo
  apply mem_interior_iff_mem_nhds.mpr
  filter_upwards [c.local_ball z hz,(c.regular _ hz).eventually (eventually_lt_nhds r)]
    with w hw sm
  exact hw sm.le

theorem contained {K : Set State} (h : Sweep N K) (sub : K ⊆ c.outer) :
    K ⊆ interior c.outer := by
  have cont : ContinuousOn c.level K := (c.csizes.pow 2).mono sub
  obtain ⟨z,hz,mx⟩ := h.compact.exists_isMaxOn h.ne cont
  obtain ⟨y,hy,rfl,m⟩ := h.pass _ hz
  have sm : c.level (y 1) < capR^2 := by
    by_contra! big
    obtain ⟨g,lb,e,d,neg,der⟩ := c.shell hy zero_lt_one (sub hz) big
    have mg : IsLocalMax (fun t => g (y t)) 1 := by
      filter_upwards [eventually_gt_nhds zero_lt_one] with t ht
      rw [e]
      exact (lb _ (sub (m _ ht.le))).trans (mx (m _ ht.le))
    exact neg.ne (mg.hasDerivAt_eq_zero der)
  exact fun _ hw => c.interior_outer (sub hw) ((mx hw).trans_lt sm)

def polar (hn : N ∈ Ioo (0:ℝ) δ_V) (hp : IsPosEquilibrium N p) : Polar N p where
  param := hn
  eq := hp
  D := c.inner
  compact := by rw [c.inner_eq]; exact c.compact
  center := by rw [c.inner_eq]; exact c.center
  inward := by rw [c.inner_eq]; exact c.outer_inward
  f := c.m.f
  zero := ⟨c.zero.1,c.zero.2.1⟩
  ca := c.ca.mono (fun _ hz => hz.1)
  cb := c.cb.mono (fun _ hz => hz.1)
  cs j := (c.cs j).mono (fun _ hz => hz.1)
  cone hx hy ht hz hw ne j := c.cone hx hy ht hz hw ne j
  seed := by rw [c.inner_eq]; exact c.seed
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
  have eq : a.D = c.outer := c.inner_eq
  apply PeriodicRegime.unique _ hn
  apply a.conclude
  · intro x hx h0
    obtain ⟨z,hz,mid⟩ := ent x hx h0
    have near : ∀ᶠ y in 𝓝 z, y ∈ c.outer := mem_interior_iff_mem_nhds.mp mid
    obtain ⟨s,m,hs⟩ := ((MapClusterPt.frequently hz near).and_eventually
      (eventually_ge_atTop (0:ℝ))).exists
    rw [eq]
    exact (eventually_ge_atTop s).mono (fun _ ht => c.outer_inward.stay c.compact.isClosed hx hs m ht)
  · intro K k
    rw [eq]
    exact c.contained k.toSweep (k.sub.trans eq.subset)

end Micro

end
end AGlob.Basin.Edge


/-!
An exact center variable and its residual. We keep the linear growth
proportional to the parameter displacement even at arbitrarily small scales.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ}

def W (A : Basis4) (b : ℝ) (x : Pt) : Pt :=
  origF A.T A.S (pdif b A.B) (qdif b A.B) x - origF A.T A.S 0 0 x

theorem Near.transverse (q : Near A b) : VC mW (W A b) := by
  obtain ⟨p,r⟩ := divided q.h q.ib
  exact fun i => (origF_cov q.h.toBoxed p r i).sub (origF_cov q.h.toBoxed iz_ok iz_ok i)

theorem Near.split (q : Near A b) (x : Pt) :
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

def rates (q : Near A b) : Rates where
  α := (b-A.B)*grow
  ω := A.w+(b-A.B)*spin
  g := ⟨cr,ci⟩
  lam := ![A.slow,A.fast]
  cubic _ := 0
  growth := by
    norm_num [mem_Ioo,grow,approx,growNum]
    constructor <;> linarith only [q.side,q.bound]
  freq := by
    have e := q.h.hw
    norm_num [mem_Ioo,spin,approx,spinNum,iw,IB.holds,baseS] at e ⊢
    constructor <;> linarith only [q.side,q.bound,e.1,e.2]
  damping := by norm_num [cr,approx,crNum]
  magnitude := by
    apply (sq_lt_sq₀ (norm_nonneg _) (by norm_num : (0:ℝ) ≤ 0.34)).mp
    rw [Complex.sq_norm,Complex.normSq_apply]
    norm_num [cr,ci,approx,crNum,ciNum]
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

theorem growth_size (q : Near A b) :
    0.8*(b-A.B) ≤ (rates q).α ∧ (rates q).α < 1 / 10^13 := by
  norm_num [rates,grow,approx,growNum]
  constructor <;> linarith only [q.side,q.bound]

structure Axis (p c k : MP) (f : Pt → ℝ) where
  g : Field
  r : Pt → ℝ
  dr : Field
  u : Pt → ℝ
  du : Field
  cv : Cov p f
  jr : Jet p f g
  cv3 : Cov c r
  j3 : Jet c r dr
  cv1 : Cov k u
  j1 : Jet k u du

theorem axis {p : MP} {f : Pt → ℝ} (h : Cov p f) (s t : List K) (l v : List Int) :
    Nonempty (Axis p (coeffs s l) (coeffs t v) f) := by
  obtain ⟨g,hg⟩ := h.jet
  obtain ⟨r,hr⟩ := represented s l
  obtain ⟨d,hd⟩ := hr.jet
  obtain ⟨u,hu⟩ := represented t v
  obtain ⟨w,hw⟩ := hu.jet
  exact ⟨⟨g,r,d,u,w,h,hg,hr,hd,hu,hw⟩⟩

structure Plane (A : Basis4) where
  a : Axis ima.poly c3a lineara (ha A).ev
  d : Axis imb.poly c3b linearb (hb A).ev

theorem exists_plane (h : Exact4 A) : Nonempty (Plane A) := by
  obtain ⟨p,q⟩ := qfields h
  have ha : Nonempty (Axis ima.poly c3a lineara (ha A).ev) := axis p _ _ _ _
  have hb : Nonempty (Axis imb.poly c3b linearb (hb A).ev) := axis q _ _ _ _
  exact ⟨⟨ha.some,hb.some⟩⟩

namespace Axis
variable {p c k : MP} {f : Pt → ℝ} (a : Axis p c k f)

def off (v : ℝ) (x : Pt) := f x + a.r x + v*a.u x
def more (A : Basis4) (b : ℝ) (v : Pt → ℝ) (x : Pt) :=
  lin (a.du x) (endF A x) +
    (v x + lin (a.g x) (W A b x) + lin (a.dr x) (W A b x) +
      (b-A.B)*lin (a.du x) (W A b x))
theorem more_cov (q : Near A b) {l : MP} {v : Pt → ℝ} (hv : Cov l v) :
    Cov (mSlope p c k l) (a.more A b v) :=
  (a.j1.grad_cov.dot (endF_cov q.h.toBoxed)).add
    (((hv.add (a.jr.grad_cov.dot q.transverse)).add (a.j3.grad_cov.dot q.transverse)).add
      ((a.j1.grad_cov.dot q.transverse).scale q.gap))

theorem off_cov (q : Near A b) :
    Cov (madd (madd p c) (mscale gapI k)) (a.off (b-A.B)) :=
  (a.cv.add a.cv3).add (a.cv1.scale q.gap)
end Axis

end
end AGlob.Basin.Edge


/-!
Enclosures of the nonlinear errors after removing the pure quadratic terms.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

namespace Plane
variable {A : Basis4} {b : ℝ} (p : Plane A)
def pa (b : ℝ) (x : Pt) := x 0 + p.a.off (b-A.B) x
def pb (b : ℝ) (x : Pt) := -x 1 + p.d.off (b-A.B) x
def radius (b : ℝ) (x : Pt) := p.pa b x^2+p.pb b x^2
def baseA (b : ℝ) (x : Pt) :=
  lin (p.a.g x) (nf A x)+lin (p.a.dr x) (endF A x)+A.w*p.d.r x -
    (cr*p.pa b x-ci*p.pb b x)*p.radius b x
def baseB (b : ℝ) (x : Pt) :=
  lin (p.d.g x) (nf A x)+lin (p.d.dr x) (endF A x)-A.w*p.a.r x -
    (ci*p.pa b x+cr*p.pb b x)*p.radius b x
def extraA (b : ℝ) (x : Pt) :=
  p.a.more A b (fun y => W A b y 0) x + A.w*p.d.u x -
    (grow*p.pa b x-spin*p.pb b x)
def extraB (b : ℝ) (x : Pt) :=
  p.d.more A b (fun y => -W A b y 1) x - A.w*p.a.u x -
    (grow*p.pb b x+spin*p.pa b x)
def errA (b : ℝ) (x : Pt) := p.baseA b x + (b-A.B)*p.extraA b x
def errB (b : ℝ) (x : Pt) := p.baseB b x + (b-A.B)*p.extraB b x

theorem pa_cov (q : Near A b) : Cov mA (p.pa b) := gx_cov.add (p.a.off_cov q)
theorem pb_cov (q : Near A b) : Cov mB (p.pb b) := gy_cov.neg.add (p.d.off_cov q)
theorem rad_cov (q : Near A b) : Cov mRad (p.radius b) :=
  (p.pa_cov q).sq.add (p.pb_cov q).sq

theorem base_a (q : Near A b) : Cov mBaseA (p.baseA b) :=
  (((p.a.jr.grad_cov.dot (nf_cov q.h.toBoxed)).add
    (p.a.j3.grad_cov.dot (endF_cov q.h.toBoxed))).add (p.d.cv3.scale q.h.hw)).sub
    ((((p.pa_cov q).scale (inside crNum)).sub ((p.pb_cov q).scale (inside ciNum))).mul
      (p.rad_cov q))
theorem base_b (q : Near A b) : Cov mBaseB (p.baseB b) :=
  (((p.d.jr.grad_cov.dot (nf_cov q.h.toBoxed)).add
    (p.d.j3.grad_cov.dot (endF_cov q.h.toBoxed))).sub (p.a.cv3.scale q.h.hw)).sub
    ((((p.pa_cov q).scale (inside ciNum)).add ((p.pb_cov q).scale (inside crNum))).mul
      (p.rad_cov q))
theorem extra_a_cov (q : Near A b) : Cov mExtraA (p.extraA b) :=
  ((p.a.more_cov q (q.transverse 0)).add (p.d.cv1.scale q.h.hw)).sub
    (((p.pa_cov q).scale (inside growNum)).sub ((p.pb_cov q).scale (inside spinNum)))
theorem extra_b_cov (q : Near A b) : Cov mExtraB (p.extraB b) :=
  ((p.d.more_cov q (q.transverse 1).neg).sub (p.a.cv1.scale q.h.hw)).sub
    (((p.pb_cov q).scale (inside growNum)).add ((p.pa_cov q).scale (inside spinNum)))

theorem errA_cov (q : Near A b) :
    Cov (madd mBaseA (mscale gapI mExtraA)) (p.errA b) :=
  (p.base_a q).add ((p.extra_a_cov q).scale q.gap)
theorem errB_cov (q : Near A b) :
    Cov (madd mBaseB (mscale gapI mExtraB)) (p.errB b) :=
  (p.base_b q).add ((p.extra_b_cov q).scale q.gap)
end Plane

def stablePart (A : Basis4) (b : ℝ) (j : Fin 2) (x : Pt) :=
  nf A x (High.idx j)+(b-A.B)*W A b x (High.idx j)
theorem stable_cov {A : Basis4} {b : ℝ} (q : Near A b) (j : Fin 2) :
    Cov (mH (High.idx j)) (stablePart A b j) :=
  (nf_cov q.h.toBoxed (High.idx j)).add ((q.transverse (High.idx j)).scale q.gap)

end
end AGlob.Basin.Edge


/-!
The physical change of variables, its inverse, and right derivatives at the initial time.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

theorem K.within (k : K) {x : ℝ → Pt} {t : ℝ} {w : Pt} (h : HasDerivWithinAt x w (Ici 0) t) :
    HasDerivWithinAt (fun u => k.atPt (x u)) (lin (k.grad (x t)) w) (Ici 0) t := by
  have d := hasDerivWithinAt_pi.mp h
  apply ((((d 0).fun_pow k.a).fun_mul ((d 1).fun_pow k.b)).fun_mul
    ((d 2).fun_pow k.c) |>.fun_mul ((d 3).fun_pow k.d)).congr_deriv
  simp [lin,K.grad,K.ex,K.down,K.atPt]
  ring

theorem Jet.within {p : MP} {f : Pt → ℝ} {g : Field} (h : Jet p f g)
    {x : ℝ → Pt} {t : ℝ} {w : Pt} (d : HasDerivWithinAt x w (Ici 0) t) :
    HasDerivWithinAt (fun u => f (x u)) (lin (g (x t)) w) (Ici 0) t := by
  induction h with
  | nil => simpa [lin] using hasDerivWithinAt_const (x:=t) (s:=Ici 0) (c:=(0:ℝ))
  | @cons r p a f g ht _ ih =>
    apply (((K.within r.1 d).const_mul a).add ih).congr_deriv
    unfold lin
    ring



theorem linear_path (a : Pt) {x : ℝ → Pt} {t : ℝ} {w : Pt}
    (d : HasDerivWithinAt x w (Ici 0) t) :
    HasDerivWithinAt (fun u => lin a (x u)) (lin a w) (Ici 0) t := by
  have h := hasDerivWithinAt_pi.mp d
  exact ((h 0).const_mul (a 0)).add (((h 1).const_mul (a 1)).add
    (((h 2).const_mul (a 2)).add ((h 3).const_mul (a 3))))
variable {A : Basis4} {b : ℝ}
theorem Near.encode (hb : Near A b) (x : Pt) : High.input b (High.output b x) = x := by
  funext i
  have nz := (scale_pos hb.pos hb.lt.le i).ne'
  simp [High.input,center,normX,High.output,physical,nz]
theorem Near.decode (hb : Near A b) (z : State) : High.output b (High.input b z) = z := by
  simp only [High.output,High.input,center,sub_add_cancel,physical_norm hb.pos hb.lt.le]
theorem Near.centered (hb : Near A b) : High.input b (eq4 b) = 0 := by
  rw [show eq4 b = High.output b 0 by simp [High.output,eq4]; rfl,hb.encode]

theorem Near.path {x : Path} {t : ℝ} (hb : Near A b) (hx : IsSolution (nw b) x) (ht : 0 ≤ t) :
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


def xi (A : Basis4) (b : ℝ) (z : State) := mv A.S (High.input b z)
def back (A : Basis4) (b : ℝ) (x : Pt) := High.output b (mv A.T x)
theorem xi_cont (A : Basis4) (b : ℝ) : Continuous (xi A b) :=
  (mv_cont A.S).comp (High.input_cont b)
theorem back_cont (A : Basis4) (b : ℝ) : Continuous (back A b) :=
  (High.output_cont b).comp (mv_cont A.T)
theorem Near.inverse (q : Near A b) (x : Pt) : xi A b (back A b x) = x := by
  rw [xi,back,q.encode,q.h.invST]
theorem Near.restore (q : Near A b) (z : State) : back A b (xi A b z) = z := by
  rw [xi,back,q.h.invTS,q.decode]
theorem Near.center (q : Near A b) : xi A b (eq4 b) = 0 := by
  funext i
  simp [xi,q.centered,mv,lin]
theorem Near.deriv (q : Near A b) {x : Path} {t : ℝ} (hx : IsSolution (nw b) x) (ht : 0 ≤ t) :
    HasDerivWithinAt (fun u => xi A b (x u))
      (endF A (xi A b (x t))+(b-A.B) • W A b (xi A b (x t))) (Ici 0) t := by
  rw [←q.split,origF,xi,q.h.invTS]
  exact hasDerivWithinAt_pi.mpr (fun i => linear_path (A.S i) (q.path hx ht))

namespace Plane
variable (p : Plane A)

def obs (b : ℝ) : Frame where
  a z := p.pa b (xi A b z)
  b z := p.pb b (xi A b z)
  s j z := xi A b z (High.idx j)
def model (q : Near A b) : Model where
  f := p.obs b
  r := rates q
  err z := ⟨p.errA b (xi A b z),p.errB b (xi A b z)⟩
  remS j z := stablePart A b j (xi A b z)

def va (b : ℝ) (x v : Pt) :=
  v 0 + (lin (p.a.g x) v + lin (p.a.dr x) v + (b-A.B)*lin (p.a.du x) v)
def vb (b : ℝ) (x v : Pt) :=
  -v 1 + (lin (p.d.g x) v + lin (p.d.dr x) v + (b-A.B)*lin (p.d.du x) v)

theorem linear (a u v : Pt) (r : ℝ) : lin a (u+r • v) = lin a u+r*lin a v := by
  simp only [lin,Pi.add_apply,Pi.smul_apply,smul_eq_mul]
  ring
theorem linear_end (a : Pt) (A : Basis4) (x : Pt) :
    lin a (endF A x) = lin a (rot A x)+lin a (nf A x) := by
  simp only [lin,endF]
  ring

end Plane

end
end AGlob.Basin.Edge


/-!
The residual decomposition is an identity along every solution.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

namespace Plane
variable {A : Basis4} {b : ℝ} (p : Plane A)
theorem identity (q : Near A b) (z : State) :
    (p.model q).vel z =
      ⟨p.va b (xi A b z) (endF A (xi A b z)+(b-A.B) • W A b (xi A b z)),
       p.vb b (xi A b z) (endF A (xi A b z)+(b-A.B) • W A b (xi A b z))⟩ := by
  obtain ⟨s,t⟩ := neutral q.h p.a.jr p.d.jr (xi A b z)
  have f (x : Pt) : endF A x 0 = A.w*x 1+nf A x 0 := rfl
  have g (x : Pt) : endF A x 1 = -A.w*x 0+nf A x 1 := rfl
  apply Complex.ext <;>
    simp only [Model.vel,Model.lin,Model.nonlinear,model,obs,rates,Frame.R,Frame.Z,
      Complex.add_re,Complex.add_im,Complex.mul_re,Complex.mul_im,Complex.ofReal_re,Complex.ofReal_im,
      va,vb,errA,errB,extraA,extraB,baseA,baseB,radius,pa,pb,Axis.off,Axis.more,linear,
      Pi.add_apply,Pi.smul_apply,smul_eq_mul,f,g]
  · rw [linear_end (p.a.g _)]
    linear_combination -s
  · rw [linear_end (p.d.g _)]
    linear_combination -t

theorem identityS (q : Near A b) (j : Fin 2) (z : State) :
    (p.model q).velS j z =
      (endF A (xi A b z)+(b-A.B) • W A b (xi A b z)) (High.idx j) := by
  have g (x : Pt) : rot A x (High.idx j) = (rates q).lam j*x (High.idx j) := by
    fin_cases j <;> rfl
  simp only [Model.velS,Model.nonlinearS,model,obs,stablePart,
    show (rates q).cubic j = 0 from rfl,zero_mul,zero_add,Pi.add_apply,Pi.smul_apply,
    smul_eq_mul,endF,g,add_assoc]

theorem deriv (q : Near A b) {x : Path} {t : ℝ} (hx : IsSolution (nw b) x) (ht : 0 ≤ t) :
    HasDerivWithinAt (fun v => (p.obs b).a (x v)) ((p.model q).vel (x t)).re (Ici 0) t ∧
    HasDerivWithinAt (fun v => (p.obs b).b (x v)) ((p.model q).vel (x t)).im (Ici 0) t ∧
    ∀ j, HasDerivWithinAt (fun v => (p.obs b).s j (x v))
      ((p.model q).velS j (x t)) (Ici 0) t := by
  rw [p.identity q]
  have h := q.deriv hx ht
  have s := hasDerivWithinAt_pi.mp h
  refine ⟨(s 0).add (((Jet.within p.a.jr h).add (Jet.within p.a.j3 h)).add
    ((Jet.within p.a.j1 h).const_mul (b-A.B))),
    (s 1).neg.add (((Jet.within p.d.jr h).add (Jet.within p.d.j3 h)).add
    ((Jet.within p.d.j1 h).const_mul (b-A.B))),fun j => ?_⟩
  rw [p.identityS q]
  exact s (High.idx j)

end Plane

end
end AGlob.Basin.Edge


/-!
The local coordinates separate points. No surjectivity of the nonlinear map is required.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {x y : Pt} {z w : State}

theorem close_diff {m : MP} {f : Pt → ℝ} (g : Good 0 1 (10^14) 20 m) (h : Cov m f)
    (hx : ‖x‖ ≤ 0.0001) (hy : ‖y‖ ≤ 0.0001) :
    |f x-f y| ≤ 0.003*‖x-y‖ := by
  refine (g.delta h hx hy (by norm_num)).trans ?_
  exact mul_le_mul_of_nonneg_right (by norm_num [baseS]) (norm_nonneg _)

theorem close_one {m : MP} {f : Pt → ℝ} (g : Good 0 1 (10^14) 20 m) (h : Cov m f)
    (hx : ‖x‖ ≤ 0.0001) : |f x| ≤ 0.003*‖x‖ := by
  simpa only [g.centered h,sub_zero] using close_diff g h hx (y:=0) (by norm_num)

namespace Plane
variable (p : Plane A)

def D (b : ℝ) : Set State := {z | ‖xi A b z‖ ≤ 0.0001 ∧ (p.obs b).size z ≤ capR}
theorem obs_zero (q : Near A b) : (p.obs b).centered (eq4 b) := by
  simp only [Frame.centered,obs,pa,pb,q.center,Pi.zero_apply,
    offset_a.centered (p.a.off_cov q),offset_b.centered (p.d.off_cov q),neg_zero,add_zero]
  exact ⟨trivial,trivial,fun _ => trivial⟩

theorem lower (q : Near A b) (hz : ‖xi A b z‖ ≤ 0.0001) (hw : ‖xi A b w‖ ≤ 0.0001) :
    ‖xi A b z-xi A b w‖ ≤ 1.05*(p.obs b).sep z w := by
  let d := ‖xi A b z-xi A b w‖
  let s := (p.obs b).sep z w
  have n : 0 ≤ s := (norm_nonneg _).trans ((p.obs b).sepZ _ _)
  have aux : d ≤ s+0.003*d := by
    have nd : 0 ≤ d := norm_nonneg _
    apply (pi_norm_le_iff_of_nonneg (by positivity)).mpr
    intro i
    rw [Real.norm_eq_abs,Pi.sub_apply]
    have a : |p.pa b (xi A b z)-p.pa b (xi A b w)| ≤ s :=
      (Complex.abs_re_le_norm _).trans ((p.obs b).sepZ z w)
    have t : |p.pb b (xi A b z)-p.pb b (xi A b w)| ≤ s :=
      (Complex.abs_im_le_norm _).trans ((p.obs b).sepZ z w)
    fin_cases i
    · have h := abs_le.mp (close_diff offset_a (p.a.off_cov q) hz hw)
      unfold pa at a
      change |xi A b z 0-xi A b w 0| ≤ s + 0.003*‖xi A b z-xi A b w‖
      rw [abs_le]
      constructor <;> linarith only [h.1,h.2,(abs_le.mp a).1,(abs_le.mp a).2]
    · have h := abs_le.mp (close_diff offset_b (p.d.off_cov q) hz hw)
      unfold pb at t
      change |xi A b z 1-xi A b w 1| ≤ s + 0.003*‖xi A b z-xi A b w‖
      rw [abs_le]
      constructor <;> linarith only [h.1,h.2,(abs_le.mp t).1,(abs_le.mp t).2]
    · exact ((p.obs b).sepS 0 z w).trans (le_add_of_nonneg_right (by positivity))
    · exact ((p.obs b).sepS 1 z w).trans (le_add_of_nonneg_right (by positivity))
  change d ≤ 1.05*s
  linarith only [aux,n]

theorem compare (q : Near A b) (hz : ‖xi A b z‖ ≤ 0.0001) :
    ‖xi A b z‖ ≤ 1.05*(p.obs b).size z := by
  have e := p.lower q hz (w:=eq4 b) (by rw [q.center]; norm_num)
  rwa [q.center,sub_zero,(p.obs b).base (p.obs_zero q)] at e

theorem upper (q : Near A b) (hz : ‖xi A b z‖ ≤ 0.0001) :
    (p.obs b).size z ≤ 1.5*‖xi A b z‖ := by
  have n := norm_nonneg (xi A b z)
  have h (u : ℝ) (v : ℝ) (a : |u| ≤ ‖xi A b z‖) (b₀ : |v| ≤ 0.003*‖xi A b z‖) :
      |u+v| ≤ 1.003*‖xi A b z‖ :=
    (abs_add_le ..).trans (by linarith only [a,b₀])
  have e : |(p.obs b).a z| ≤ 1.003*‖xi A b z‖ :=
    h _ _ (coord _ 0) (close_one offset_a (p.a.off_cov q) hz)
  have f : |(p.obs b).b z| ≤ 1.003*‖xi A b z‖ :=
    h _ _ ((abs_neg _).le.trans (coord _ 1)) (close_one offset_b (p.d.off_cov q) hz)
  have l : ‖xi A b z‖ ≤ 1.5*‖xi A b z‖ := by linarith only [n]
  refine max_le ?_ (max_le ((coord _ (High.idx 0)).trans l) ((coord _ (High.idx 1)).trans l))
  apply (sq_le_sq₀ (norm_nonneg _) (by positivity)).mp
  rw [←Frame.radius,Frame.R]
  have i := pow_le_pow_left₀ (abs_nonneg _) e 2
  have j := pow_le_pow_left₀ (abs_nonneg _) f 2
  rw [sq_abs] at i j
  linarith only [i,j,sq_nonneg ‖xi A b z‖]

theorem injective (q : Near A b) (hz : z ∈ p.D b) (hw : w ∈ p.D b) (ne : z ≠ w) :
    0 < (p.obs b).sep z w := by
  have n : xi A b z ≠ xi A b w := by
    intro e
    exact ne (by simpa only [q.restore] using congrArg (back A b) e)
  have e := (norm_sub_pos_iff.mpr n).trans_le (p.lower q hz.1 hw.1)
  linarith only [e]
end Plane

end
end AGlob.Basin.Edge


/-!
The defect is Lipschitz with a modulus proportional to the growth plus the squared radius.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {A : Basis4} {b : ℝ} {x y : Pt} {z w : State}

theorem per_component (q : Near A b) {f v : Pt → ℝ} {m k : MP}
    (fp : Cov m f) (vp : Cov k v) (g : Good 2 3 (10^14) 300 m)
    (h : Good 0 1 (10^14) 130 k) {r d : ℝ} (hr : 0 ≤ r) (cap : r ≤ capR)
    (hd : 0 ≤ d) (hx : ‖x‖ ≤ 1.05*r) (hy : ‖y‖ ≤ 1.05*r) (e : ‖x-y‖ ≤ 1.05*d) :
    |f x + (b-A.B)*v x - (f y+(b-A.B)*v y)| ≤ 0.01*((rates q).α+r^2)*d := by
  have n := (sub_pos.mpr q.side).le
  have le : 1.05*r ≤ 1 := by unfold capR at cap; linarith only [cap]
  have u := g.delta fp hx hy le
  have t := h.delta vp hx hy le
  norm_num [baseS] at u t
  rw [show f x + (b-A.B)*v x - (f y+(b-A.B)*v y) =
    (f x-f y)+(b-A.B)*(v x-v y) by ring]
  refine (abs_add_le ..).trans ?_
  rw [abs_mul,abs_of_nonneg n]
  refine (add_le_add (u.trans (mul_le_mul_of_nonneg_left e (by positivity)))
    (mul_le_mul_of_nonneg_left (t.trans (mul_le_mul_of_nonneg_left e (by positivity))) n)).trans ?_
  rw [←mul_assoc,←mul_assoc _ 1.05 d,←mul_assoc,←add_mul]
  apply mul_le_mul_of_nonneg_right _ hd
  unfold capR at cap
  linarith only [(growth_size q).1,sq_nonneg r,n,mul_le_mul_of_nonneg_right cap (sq_nonneg r),
    mul_le_mul_of_nonneg_right cap n]

namespace Plane
variable (p : Plane A)
theorem central_diff (q : Near A b) (hz : z ∈ p.D b) (hw : w ∈ p.D b)
    {r : ℝ} (cz : (p.obs b).size z ≤ r) (cw : (p.obs b).size w ≤ r) (hr : r ≤ capR) :
    ‖(p.model q).err z-(p.model q).err w‖ ≤
      0.02*((rates q).α+r^2)*(p.obs b).sep z w := by
  have x := (p.compare q hz.1).trans (mul_le_mul_of_nonneg_left cz (by norm_num))
  have y := (p.compare q hw.1).trans (mul_le_mul_of_nonneg_left cw (by norm_num))
  have nr := ((norm_nonneg _).trans ((p.obs b).szZ z)).trans cz
  have nd := (norm_nonneg _).trans ((p.obs b).sepZ z w)
  have e := p.lower q hz.1 hw.1
  have i := per_component q (p.base_a q) (p.extra_a_cov q) main_a extra_a nr hr nd x y e
  have j := per_component q (p.base_b q) (p.extra_b_cov q) main_b extra_b nr hr nd x y e
  refine (Complex.norm_le_abs_re_add_abs_im _).trans ((add_le_add i j).trans ?_)
  exact le_of_eq (by ring)
theorem stable_diff (q : Near A b) (j : Fin 2) (hz : z ∈ p.D b) (hw : w ∈ p.D b) :
    |(p.model q).remS j z-(p.model q).remS j w| ≤ 0.001*(p.obs b).sep z w := by
  have x := (p.compare q hz.1).trans (mul_le_mul_of_nonneg_left hz.2 (by norm_num))
  have y := (p.compare q hw.1).trans (mul_le_mul_of_nonneg_left hw.2 (by norm_num))
  have h := (stable_ok j).delta (stable_cov q j) x y (by norm_num [capR])
  have nn := (norm_nonneg _).trans ((p.obs b).sepZ z w)
  refine h.trans ((mul_le_mul_of_nonneg_left (p.lower q hz.1 hw.1)
    (by norm_num [baseS,capR])).trans ?_)
  rw [←mul_assoc]
  exact mul_le_mul_of_nonneg_right (by norm_num [baseS,capR]) nn

theorem err_zero (q : Near A b) : (p.model q).err (eq4 b) = 0 := by
  apply Complex.ext <;> simp only [model,q.center,errA,errB,main_a.centered (p.base_a q),
    main_b.centered (p.base_b q),extra_a.centered (p.extra_a_cov q),
    extra_b.centered (p.extra_b_cov q),mul_zero,add_zero,Complex.zero_re,Complex.zero_im]

theorem stable_zero (q : Near A b) (j : Fin 2) : (p.model q).remS j (eq4 b) = 0 := by
  change stablePart A b j (xi A b (eq4 b)) = 0
  rw [q.center]
  exact (stable_ok j).centered (stable_cov q j)
end Plane

end
end AGlob.Basin.Edge


/-!
A compact domain with an interior seed, and an explicit sufficient condition for entry.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

namespace Plane
variable {A : Basis4} {b : ℝ} {z : State} (p : Plane A)
theorem ca (q : Near A b) : Continuous (p.obs b).a :=
  (p.pa_cov q).cont.comp (xi_cont A b)
theorem cb (q : Near A b) : Continuous (p.obs b).b :=
  (p.pb_cov q).cont.comp (xi_cont A b)
theorem cs (b : ℝ) (j : Fin 2) : Continuous ((p.obs b).s j) :=
  (continuous_apply _).comp (xi_cont A b)
theorem sz_cont (q : Near A b) : Continuous (p.obs b).size := by
  have h : Continuous (fun z => ‖(p.obs b).Z z‖) := by
    simp_rw [←Frame.root]
    exact (((p.ca q).pow 2).add ((p.cb q).pow 2)).sqrt
  exact h.max (((p.cs b 0).abs).max (p.cs b 1).abs)
theorem compact (q : Near A b) : IsCompact (p.D b) := by
  have closed : IsClosed (p.D b) :=
    (isClosed_le (xi_cont A b).norm continuous_const).inter
      (isClosed_le (p.sz_cont q) continuous_const)
  apply ((isCompact_closedBall (0:Pt) 0.0001).image (back_cont A b)).of_isClosed_subset closed
  intro z hz
  exact ⟨_,by rw [Metric.mem_closedBall,dist_zero_right]; exact hz.1,q.restore z⟩

theorem local_ball (q : Near A b) (hz : z ∈ p.D b) :
    ∀ᶠ w in 𝓝 z, (p.obs b).size w ≤ capR → w ∈ p.D b := by
  have h : ‖xi A b z‖ < 0.0001 := ((p.compare q hz.1).trans
    (mul_le_mul_of_nonneg_left hz.2 (by norm_num))).trans_lt (by norm_num [capR])
  filter_upwards [((xi_cont A b).norm.continuousAt.eventually (eventually_lt_nhds h))] with w hw
  exact fun hs => ⟨hw.le,hs⟩

theorem entered (q : Near A b) (h : ‖xi A b z‖ ≤ 0.000013) : z ∈ interior (p.D b) := by
  have u := h.trans_lt (by norm_num : (0.000013:ℝ) < 0.0001)
  have v : (p.obs b).size z < capR := (p.upper q u.le).trans_lt ((mul_le_mul_of_nonneg_left h
    (by norm_num : (0:ℝ) ≤ 1.5)).trans_lt (by norm_num [capR]))
  apply mem_interior_iff_mem_nhds.mpr
  filter_upwards [(xi_cont A b).norm.continuousAt.eventually (eventually_lt_nhds u),
    (p.sz_cont q).continuousAt.eventually (eventually_lt_nhds v)] with w hw hw'
  exact ⟨hw.le,hw'.le⟩

theorem positive_output (q : Near A b) {x : Pt} (hx : ‖x‖ ≤ 0.001) :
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
    (show 0 < x i + 1 by linarith only [(abs_le.mp ((coord x i).trans hx)).1])) b₀

theorem seed (q : Near A b) : ∃ z ∈ p.D b, InNonnegOrthant z ∧ 0 < U z ∧
    0 < (p.obs b).R z ∧ (p.obs b).tight z (eq4 b) := by
  let e : ℝ := 0.00001
  let y : Pt := ![e,0,0,0]
  have ep : 0 < e := by norm_num [e]
  have yn : ‖y‖ ≤ e := by
    apply (pi_norm_le_iff_of_nonneg ep.le).mpr
    intro i
    fin_cases i <;> norm_num [y,e]
  let z := back A b y
  have small : ‖mv A.T y‖ ≤ 0.001 := (Frozen.matrix_est q.h y).trans
    ((mul_le_mul_of_nonneg_left yn (by norm_num)).trans (by norm_num [e]))
  have pos := positive_output q small
  have h : z ∈ interior (p.D b) :=
    p.entered q (by unfold z; rw [q.inverse]; exact yn.trans (by norm_num [e]))
  have base : 0 < (p.obs b).a z := by
    change 0 < xi A b (back A b y) 0 + p.a.off (b-A.B) (xi A b (back A b y))
    rw [q.inverse]
    change 0 < e + _
    have a := close_one offset_a (p.a.off_cov q) (yn.trans (by norm_num [e] : e ≤ 0.0001))
    linarith only [ep,yn,(abs_le.mp a).1]
  have side (j : Fin 2) : (p.obs b).s j z = 0 := by
    change xi A b (back A b y) (High.idx j) = 0
    rw [q.inverse]
    fin_cases j <;> rfl
  have gap : (p.obs b).tight z (eq4 b) := by
    intro j
    have c := p.obs_zero q
    rw [Frame.gap,side,c.2.2,c.1,c.2.1,sub_zero,sub_zero,sub_zero]
    linarith only [sq_pos_of_pos base,sq_nonneg ((p.obs b).b z)]
  exact ⟨z,interior_subset h,fun i => (pos i).le,pos 0,
    (p.obs b).positive gap ⟨(p.obs_zero q).1,(p.obs_zero q).2.1⟩,gap⟩

def certified (q : Near A b) : Micro (nw b) (eq4 b) where
  m := p.model q
  outer := p.D b
  compact := p.compact q
  center := interior_subset (p.entered q (by rw [q.center]; norm_num))
  zero := p.obs_zero q
  ca := (p.ca q).continuousOn
  cb := (p.cb q).continuousOn
  cs j := (p.cs b j).continuousOn
  injective _ hz _ hw := p.injective q hz hw
  bound _ hz := hz.2
  local_ball _ hz := p.local_ball q hz
  regular _ _ := (p.sz_cont q).continuousAt
  seed := p.seed q
  cre := ((p.errA_cov q).cont.comp (xi_cont A b)).continuousOn
  cim := ((p.errB_cov q).cont.comp (xi_cont A b)).continuousOn
  alpha := (growth_size q).2
  no_cubic _ := rfl
  err0 := p.err_zero q
  stable0 := p.stable_zero q
  deriv hx ht _ := p.deriv q hx ht
  diff hz hw := p.central_diff q hz hw
  diffS := fun j => p.stable_diff q j
end Plane

end
end AGlob.Basin.Edge


/-!
Weighted absolute error bound for the change in dissipation.
The large coefficient multiplying the fourth power lets us bound the
quadratic part sharply, which matters at the inner edge of the estimate.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

def weight (t : Term4) : ℕ :=
  if t.1.n < 2 ∨ 5 < t.1.n then baseS.toNat else
  if t.1.n = 2 then 100*t.2.mag else t.2.mag
def total (p : MP) := p.foldr (fun t v => weight t + v) 0

set_option maxHeartbeats 80000000 in
theorem check : total mVariation ≤ 160000000000000 := by decide +kernel

def gaugeE (x : Pt) := rad x^2+10000*rad x^4
theorem power_est (k : K) (x : Pt) : |k.atPt x| ≤ rad x^k.n := by
  obtain ⟨h0,h1,_,r⟩ := parts_rad x
  have h2 : |x 2| ≤ rad x := (parts_sr false x).1
  have h3 : |x 3| ≤ rad x := (parts_sr false x).2.1
  simp only [K.atPt,K.n,abs_mul,abs_pow,pow_add]
  exact mul_le_mul (mul_le_mul (mul_le_mul (pow_le_pow_left₀ (abs_nonneg _) h0 _)
      (pow_le_pow_left₀ (abs_nonneg _) h1 _) (by positivity) (by positivity))
      (pow_le_pow_left₀ (abs_nonneg _) h2 _) (by positivity) (by positivity))
      (pow_le_pow_left₀ (abs_nonneg _) h3 _) (by positivity) (by positivity)

theorem weight_est (x : Pt) (hr : rad x ≤ 100) {t : Term4} {v : ℝ}
    (ht : t.2.holds v) (hm : weight t < baseS.toNat) :
    |v * t.1.atPt x| * (baseS:ℝ) ≤ (weight t:ℝ) * (gaugeE x/100) := by
  have ok : ¬ (t.1.n < 2 ∨ 5 < t.1.n) := by
    intro e
    simp only [weight,if_pos e,lt_self_iff_false] at hm
  rw [weight,if_neg ok,abs_mul,mul_right_comm]
  have hi := power_est t.1 x
  have nn := (parts_rad x).2.2.2
  split
  · rename_i h
    rw [h] at hi
    push_cast
    refine le_trans (mul_le_mul ht.bound
      (hi.trans (show rad x^2 ≤ gaugeE x by unfold gaugeE; linarith only [pow_nonneg nn 4]))
        (abs_nonneg _) (Nat.cast_nonneg _)) ?_
    exact le_of_eq (by ring)
  · rename_i h
    apply mul_le_mul ht.bound _ (abs_nonneg _) (Nat.cast_nonneg _)
    refine hi.trans ?_
    unfold gaugeE
    have e : t.1.n = 3 ∨ t.1.n = 4 ∨ t.1.n = 5 := by omega
    rcases e with e|e|e <;> rw [e]
    · linarith only [sq_nonneg (rad x - 50*rad x^2),pow_nonneg nn 4]
    · linarith only [sq_nonneg (rad x),pow_nonneg nn 4]
    · linarith only [mul_le_mul_of_nonneg_right hr (pow_nonneg nn 4),sq_nonneg (rad x)]

theorem cost_est {p : MP} {f : Pt → ℝ} (h : Cov p f)
    (x : Pt) (hr : rad x ≤ 100) (hm : total p < baseS.toNat) :
    |f x| * (baseS:ℝ) ≤ (total p:ℝ)*(gaugeE x/100) := by
  induction h with
  | nil => simp [total]
  | @cons t p a f ht _ ih =>
    change weight t + total p < _ at hm
    have e := weight_est x hr (t:=t) ht (by omega)
    have j := ih (by omega)
    change _ ≤ ((weight t + total p:ℕ):ℝ)*_
    rw [Nat.cast_add,add_mul]
    refine le_trans (mul_le_mul_of_nonneg_right (abs_add_le ..) ib_zero.le) ?_
    rw [add_mul]
    exact add_le_add e j

variable {b : ℝ} {A : Basis4} {v : Field} {x : Pt}
theorem change_abstract {p : MP} {f : Pt → ℝ}
    (hcv : Cov p (fun y => (1/10^14)*f y)) (hc : total p ≤ 160000000000000)
    (hr : rad x ≤ 100) : -(160*gaugeE x) ≤ f x := by
  have h := cost_est hcv x hr (hc.trans_lt (by decide +kernel))
  have g : (total p:ℝ) ≤ 160000000000000 := by exact_mod_cast hc
  have c := h.trans (mul_le_mul_of_nonneg_right g (by unfold gaugeE; positivity))
  norm_num [baseS,abs_mul] at c
  linarith only [c,neg_le_abs (f x)]

theorem small_change (q : Near A b) (hv : VC (mpd mixedPol) v)
    (hr : rad x ≤ 100) : -(160*gaugeE x) ≤ changeD A v b x :=
  change_abstract (change_cov q.h q.ib hv) check hr

theorem strict_loss (q : Near A b) (u : b-A.B ≤ 2/10^16)
    (hv : VC (mpd mixedPol) v) (hx : Feasible (mv A.T x)) (large : 0.000013 ≤ rad x) :
    0 < diss A v b x := by
  have hr := rad_bound q.h.toBoxed hx
  rw [q.h.invST] at hr
  have d := Frozen.floor q.h hv hx hr
  rw [formula q.h q.pos]
  have e := mul_le_mul_of_nonneg_left (small_change q hv hr) (sub_pos.mpr q.side).le
  have w := mul_le_mul_of_nonneg_right u (show 0 ≤ gaugeE x by unfold gaugeE; positivity)
  have low := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 0.000013) large 2
  have z := mul_le_mul_of_nonneg_right low (sq_nonneg (rad x))
  unfold gaugeE at e w
  unfold gauge at d
  linarith only [d,e,w,low,z,sq_nonneg (sr true x)]

end
end AGlob.Basin.Edge


/-!
Global periodic attraction and orbital stability on a one-sided neighborhood.
-/
namespace AGlob.Basin.Edge
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Set Topology
noncomputable section
set_option maxHeartbeats 2400000
set_option maxRecDepth 8192

variable {b : ℝ} {A : Basis4} {v : Field} {m : Pt → ℝ} {y : ℝ → Pt}

def energy (A : Basis4) (b : ℝ) (m : Pt → ℝ) (x : Pt) :=
  sw b * (x 0-1-Real.log (x 0)) + pot1 A m (xi4 A x)

theorem derivative (h : Exact4 A) (a : Arc b y) (hm : Jet mixedPol m v)
    (t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun s => energy A b m (y s)) (-diss A v b (xi4 A (y t))) t := by
  have d := xi4_der h a t ht
  have e : HasDerivAt (fun s => y s 0) (y t 0 * gain b (y t)) t :=
    hasDerivAt_pi.mp (a.deriv t ht) 0
  have p := (a.xp t ht.le).ne'
  apply ((((e.sub_const 1).sub (e.log p)).const_mul (sw b)).add (pot1_der A hm d)).congr_deriv
  unfold diss
  rw [mul_div_cancel_left₀ _ p, entr_id _ a.hp, show mv A.T (xi4 A (y t)) = center (y t) from
    h.invTS _, ← norm_gain]
  unfold center
  ring

theorem slope_cont (A : Basis4) (b : ℝ) (hv : Continuous v) :
    Continuous (fun x => -diss A v b (xi4 A x)) := by
  have e : Continuous (entr A.T b) := by unfold entr mv kon lin; fun_prop
  have w := origF_cont A.T A.S (pw b) (qw b)
  exact (e.sub (lin_comp (hiG_cont A hv) w)).neg.comp (xi4_cont A)

theorem close_point (q : Near A b) (u : b-A.B ≤ 2/10^16) (a : Arc b y) :
    ∃ z ∈ omega4 y, ‖xi4 A z‖ ≤ 0.000013 := by
  have h := q.h
  obtain ⟨m,hm⟩ := mzip_has mixedKeys mixedNums
  change Cov mixedPol m at hm
  obtain ⟨v,hv⟩ := hm.jet
  have ce : ∀ z ∈ omega4 y, ContinuousAt (energy A b m) z := by
    intro z hz
    have e : ContinuousAt (fun z : Pt => z 0) z := (continuous_apply 0).continuousAt
    exact (continuousAt_const.mul ((e.sub continuousAt_const).sub (e.log (a.away z hz).ne'))).add
      ((pot1_cont A hm.cont).comp (xi4_cont A)).continuousAt
  obtain ⟨z,hz,maximal⟩ := a.omega_compact.exists_isMaxOn a.omega_nonempty
    (show ContinuousOn (energy A b m) (omega4 y) from
      fun t ht => (ce t ht).continuousWithinAt)
  have e := a.stat_max ce (slope_cont A b hv.grad_cov.cont) (derivative h a hv)
    hz (fun _ hw => maximal hw)
  have back : mv A.T (xi4 A z) = center z := h.invTS _
  have f : Feasible (mv A.T (xi4 A z)) := back.symm ▸ a.zone.feasible _ hz
  have lo : rad (xi4 A z) < 0.000013 := by
    by_contra! h₁
    exact (strict_loss q u hv.grad_cov f h₁).ne' (neg_eq_zero.mp e)
  exact ⟨z,hz,(Frozen.norm_rad _).trans lo.le⟩

theorem near_cycle (q : Near A b) (u : b-A.B ≤ 2/10^16) : UniqueRegime (nw b) := by
  obtain ⟨p⟩ := exists_plane q.h
  refine (p.certified q).regime q.param (eq_pos q.pos q.lt) ?_
  intro x hx h0
  obtain ⟨z,hz,h⟩ := close_point q u (norm_arc q.pos q.top hx h0)
  have phys := MapClusterPt.continuousAt_comp (physical_cont b).continuousAt hz
  have eq : physical b ∘ (fun t => normX b (x t)) = x := funext (fun t =>
    physical_norm q.pos q.lt.le _)
  rw [eq] at phys
  refine ⟨_,phys,p.entered q ?_⟩
  have v : High.input b (physical b z) = center z := by
    have g : physical b z = High.output b (center z) := by simp [High.output,center]
    rw [g,q.encode]
  rwa [xi,v]

theorem parameters (h : Exact4 A) {N : ℝ} (l : 0.00081919461114328 ≤ N)
    (u : N < nw A.B) : ∃ t, Near A t ∧ t-A.B ≤ 2/10^16 ∧ nw t = N := by
  obtain ⟨t,a,d,rfl⟩ := nw_cover (lt_of_lt_of_le (by norm_num) l)
    (u.trans (nw_lt h.bpos h.b1.le))
  have g : A.B < t := by
    by_contra! v
    rcases v.eq_or_lt with e|e
    · exact u.ne (congrArg nw e)
    · exact u.asymm (nw_anti a.le e h.b1.le)
  have cut : nw 0.8786423100831139 ≤ 0.00081919461114328 := by
    norm_num [nw,lw,mm,kk,gg,dd,ee,ff]
  have z := nw_comparison (by norm_num : (0:ℝ) ≤ 0.8786423100831139) d.le (cut.trans l)
  have w := h.hb
  norm_num [IB.holds,iB,baseS] at w
  have edge : t-A.B ≤ 2/10^16 := by linarith only [w.1,z]
  exact ⟨t,⟨h,g,edge.trans (by norm_num)⟩,edge,rfl⟩

/-- Part (b) for every real parameter in a one-sided interval abutting the
first threshold. This includes orbital stability and uniqueness up to phase. -/
theorem global_cycle {N₀ N : ℝ} (h₀ : IsHopfThreshold N₀)
    (l : 0.00081919461114328 ≤ N) (u : N < N₀) : UniqueRegime N := by
  obtain ⟨A,h,e,_⟩ := threshold_exists
  rw [threshold_unique h₀ (boundary_hopf h e)] at u
  obtain ⟨t,q,v,rfl⟩ := parameters h l u
  exact near_cycle q v

theorem nonempty_interval :
    ∃ N₀, IsHopfThreshold N₀ ∧ 0.000819194611143281390411 < N₀ ∧
      N₀ < 0.000819194611143281390412 ∧
      ∀ N ∈ Ico (0.00081919461114328:ℝ) N₀, UniqueRegime N := by
  obtain ⟨A,h,e,l,u⟩ := threshold_exists
  have hh := boundary_hopf h e
  exact ⟨_,hh,by linarith only [l],by linarith only [u],
    fun _ hN => global_cycle hh hN.1 hN.2⟩

end
end AGlob.Basin.Edge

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
```
