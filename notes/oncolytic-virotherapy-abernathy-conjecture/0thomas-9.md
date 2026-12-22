# The exceptional initial conditions in the AAS periodic regime

@0thomas with Codex (GPT-6) · 22 December 2026

For the [Abernathy–Abernathy–Stevens problem](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture), let $p$ be the positive equilibrium and $M=N_0$ the first positive Routh–Hurwitz zero. I use the exact coefficients and the solution convention of [PR #10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/10). Define $W^s(p)$ as the initial conditions of nonnegative forward solutions converging to $p$.

**For every fixed $0<N<M$, the Hausdorff dimension of $W^s(p)$ is exactly two.** Its four-dimensional Lebesgue measure is zero. Both facts hold independently of the part (b) return-map computation. Every neighborhood of $p$ contains positive starting points outside $W^s(p)$ whose paths leave a fixed ball around $p$.

## What the proof says about the stable manifold

* Inside every neighborhood of $p$ one can choose a smaller neighborhood $V$ such that the points whose forward orbits stay in $V$ form a Lipschitz graph over a subset of the two stable coordinates. The projection of this graph contains an open disk around zero.
* In real spectral coordinates centered at $p$, its parametrization has Lipschitz constant at most two for the maximum norm. It is strictly differentiable at zero with derivative $(u,v)\mapsto(u,v,0,0)$. Thus the tangent plane there is the span of the two negative real eigendirections.
* All paths that stay in $V$ converge to $p$, with an estimate $\|x(t)-p\|\le B e^{-ct}$ for every $t\ge0$. Every converging solution satisfies such an estimate eventually with the same $c>0$ and a path-dependent prefactor. The constants can depend on $N$.
* This is a local graph of points that **stay** nearby. Points that leave and return are covered by the global dimension argument. There is no assertion here that the whole global set intersected with $V$ is a single graph, or that its parametrization has been proved smooth everywhere.

As a consequence, **for every $0.0008164\le N<M$ the unique attracting cycle attracts almost every nonnegative initial state with $U>0$**. In fact the global theorem of [#17792](https://github.com/0thomas/left-to-solve-biology/blob/8a5832d4665ca2b2df658d508df5a3720c5e86fd/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-3.md) identifies precisely the exception. In the rest of the lower interval the new proof establishes the size of the exception unconditionally. The corresponding attraction conclusion still requires the separate cycle theorem. A computer-assisted candidate for it appears in [#18259](https://github.com/0thomas/left-to-solve-biology/blob/3cb7cb4c0698041d6fe8fa82d5cf8302eb89dd27/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-8.md).

## Proof of the upper bound

Write $J$ for the original Jacobian at $p$. The previously checked spectral factorization gives four distinct roots $-s,-t,a+i\omega,a-i\omega$, with $0<s<t$, $a>0$, $\omega>0$. Choose two real eigenvectors and the real and imaginary parts of a complex eigenvector. The four real columns are independent by complex linear independence after adjoining the conjugate column. Write $C$ for the inverse of this real column matrix. Then
$$
CJC^{-1}z=(-sz_0,-tz_1,az_2+\omega z_3,az_3-\omega z_2).
$$

For two paths $x,y$ use $z=C(x-y)$ and put $Q(z)=z_2^2+z_3^2-z_0^2-z_1^2$. The linear part of $\dot Q$ is at least $2m\sum_i z_i^2$ where $m=\min(s,t,a)$. Strict differentiability of the transformed field makes the error in the velocity difference at most $(m/4)\|z\|_\infty$ when both points stay near $p$. This costs at most $2m\|z\|_\infty^2$ in $\dot Q$. Thus $Q$ is nondecreasing. For a pair of converging paths its limit is zero. Consequently
$$
\|z\|_\infty\le 2\|(z_0,z_1)\|_\infty
$$
throughout any common tail lying in this neighborhood.

Cover $W^s(p)$ by countably many sets indexed by the integer $n\ge2$. Require the weighted initial size to be at most $n$ and the whole path from $n$ onwards to lie in the prescribed neighborhood. On each set the initial point is a Lipschitz function of the two stable coordinates at time $n$. Indeed the estimate above controls the full difference at $n$, and a backward Grönwall estimate on the compact absorbing box controls the difference at zero. Hausdorff dimension therefore cannot exceed two on each set or on the union. Absolute continuity with respect to the four-dimensional Hausdorff measure gives the volume conclusion.

## Why the dimension is attained

Use a sampling time $T>0$ for one full linear turn. In the coordinates $z=C(x-p)$ the linear time map is diagonal with entries
$$
L=(e^{-sT},e^{-tT},e^{aT},e^{aT}).
$$
For the actual time map $F$, the remainder $R(z)=F(z)-Lz$ has arbitrarily small Lipschitz constant $\varepsilon$ on a sufficiently small ball. The proof compares differences of nonlinear paths to the explicit linear orbit over $[0,T]$. Continuous dependence keeps the paths within the two-point differentiability estimate. Grönwall then bounds the error by a fixed constant times the chosen velocity tolerance and the initial separation.

Fix a small pair of stable coordinates at time zero. On bounded sequences $X=(X_n)_{n\ge0}$ with values in the ball, use the update
$$
(\Phi X)_{n,j}=
\begin{cases}
u_j & j<2,\ n=0,\\
F_j(X_{n-1}) & j<2,\ n>0,\\
(X_{n+1,j}-R_j(X_n))/L_j & j\ge2 .
\end{cases}
$$
The first two entries propagate forward, while the last two solve backward from the next index. Choose $\varepsilon$ so that all $|L_j|+\varepsilon$ for $j<2$ and all $(1+\varepsilon)/L_j$ for $j\ge2$ are bounded by one $k<1$. This gives a self-map and a contraction in the supremum distance. Its fixed point satisfies $F(X_n)=X_{n+1}$. On successive tails the norm bound improves by the factor $k$. Uniqueness for the original ODE places the sequence on a single positive-time solution, with the bounds between samples supplied by finite-time tracking.

This realizes every sufficiently small stable pair in the projection of the local set. A Lipschitz projection cannot raise Hausdorff dimension. The projection contains a two-dimensional disk, which proves the matching lower bound even for paths required to stay in an arbitrarily small neighborhood.

For the tangent, multiply the unstable coordinates by an arbitrary factor $H>0$. This commutes with the linear block. Repeating the cone estimate in those coordinates bounds the change in unstable coordinates by $2/H$ times the stable separation on a smaller neighborhood. The two graphs agree there by uniqueness at a fixed projection. Letting $H$ increase gives the two-point definition of the strict derivative.

## Lean entry points

All names below have prefix `AGlob.Basin.Saddle` in `AASSaddle.lean`.

| Declaration | Result |
|---|---|
| `splitting` and `Splitting.forces` | Real spectral coordinates and the sign of the quadratic form on converging tails |
| `patch_bound`, `dimension`, `null` | Countable cover, dimension upper bound and nullity |
| `Graph.Model.solve`, `Graph.Model.trajectory` | Contraction, fixed sequence and geometric decay |
| `Graph.near_return` and `Graph.sampler` | Actual nonlinear time map and its Lipschitz error |
| `Graph.local_dimension` and `Graph.exact_dimension` | Dimension two in every neighborhood and globally |
| `Graph.stable_graph`, `Graph.tangent` | The local graph, its tangent at the equilibrium, and the set of trapped paths |
| `Graph.exponential` and `Graph.unstable` | Common exponential rate for converging tails and instability at fixed parameter |
| `almost_everywhere` and `upper_window` | Almost-everywhere attraction from `PartB` and its unconditional window |

The local dependency is `AAS.lean` as reconstructed in [#18198](https://github.com/0thomas/left-to-solve-biology/blob/79d627e7ac015bb34f9a168ed53fcdd5e2a037f8/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-6.md). The earlier flow results use @rdrd111 [PR #1127](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1127) and desk #6754. The real splitting uses the exact factorization `Spectral.crossing`. The proofs above are constructed directly in Lean using Mathlib.

The short appendix `AASBoard.lean` records the remaining part (a) board statements `conv_mid` and `conv_near_hopf` as specializations of the earlier stability result [#17544](https://github.com/0thomas/left-to-solve-biology/blob/eec673ecf1b267e872869dccfd190e9e5697f5c1/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-1.md). They are included to make the exact statements easy to check.

## Reproduction

Save this note as `note9.md` in a fresh directory, with a prepared biology checkout at `biology/` or a symlink to one. Use Lean 4.33.1 and Mathlib `0df444a360eaa60ab8c11dca51a86af692955474` from [the pinned checkout](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5). The three downloads below are earlier immutable notes. The reconstruction uses the earlier proofs as recorded in #18198. It verifies each source hash before writing the corresponding file. Read all code before running it.

```sh
set -eu
curl -fLsS 'https://raw.githubusercontent.com/0thomas/left-to-solve-biology/9503d61c3025e866e58ddb72b919dc48ac51b216/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-2.md' -o note2.md
curl -fLsS 'https://raw.githubusercontent.com/0thomas/left-to-solve-biology/8a5832d4665ca2b2df658d508df5a3720c5e86fd/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-3.md' -o note3.md
curl -fLsS 'https://raw.githubusercontent.com/0thomas/left-to-solve-biology/79d627e7ac015bb34f9a168ed53fcdd5e2a037f8/notes/oncolytic-virotherapy-abernathy-conjecture/0thomas-6.md' -o note6.md
python3 -I - <<'PY'
from pathlib import Path
from hashlib import sha256
import re
if not __debug__: raise RuntimeError("Enable assertions.")
fence=chr(96)*3
def digest(name,data,h):
    if sha256(data).hexdigest()!=h:raise RuntimeError('Hash mismatch in '+name)
    return data
def lean(n,h):
    name='note'+str(n)+'.md'
    data=Path(name).read_bytes().split(b"\n"+fence.encode()+b"lean\n",1)[1]
    return digest(name,data.split(b"\n"+fence.encode()+b"\n",1)[0]+b"\n",h)
part=lean(2,'4532c74237ba42af67bd2fb7c5daa908059351628bc963547b7e659e062dadff')
ext=lean(3,'0d21d371d2c3c699b0983e598489ecea8fdd88768b9c27d84eba3f2007c64589')
base=ext.replace(b'import AASNearHopf\n',
                 part[part.index(b'namespace Bio.'):part.index(b'#print axioms')])
digest('AASGlobal.lean',base,'80fd0e66d075ba103ff09b0c44441308316bddb5a479d18b794d744ca81cc026')
rows=base.splitlines(keepends=True)
note=Path('note6.md').read_bytes()
def block(k):
    head=('### File '+chr(96)+k+chr(96)+'\n\n'+fence).encode()
    return note.split(head,1)[1].split(b"\n",1)[1].split(
        b"\n"+fence.encode()+b"\n",1)[0]+b"\n"
def insert(match):
    lo,hi=map(int,match.groups())
    assert 1<=lo<=hi<=len(rows)
    return b''.join(rows[lo-1:hi])
sums={'AAS.lean': 'bb8313b2c2e141804bb231de24eb1f3498160f48b6fbe24584265acfce113d2c', 'AASBoard.lean': '4c1d4d8b5cc50a5645d3695b716bd07ad4d70f943aa2f6f30c442748e44fbbb2', 'AASSaddle.lean': '1d6c4171ed6cb0e6d9980e4455ff5cd763ed04f45425a78a6b753b72da1e5999'}
out=Path('onset')
out.mkdir()
for name,expected in sums.items():
    if name=='AASBoard.lean':
        note=Path('note9.md').read_bytes()
    data=block(name)
    if name=='AAS.lean':
        data=re.sub(br'(?m)^-- Reuse AASGlobal lines (\d+) through (\d+)\n',insert,data)
    digest(name,data,expected)
    target=out/name
    with target.open('xb') as f:f.write(data)
    print(expected,name)
print('All source hashes match.')
PY
```

Run the following in Bash with the Mathlib cache prepared.

```bash
set -eu
src="$PWD/onset"
build=$(mktemp -d)
(
  cd biology
  export LEAN_PATH="$build${LEAN_PATH:+:$LEAN_PATH}"
  for m in AAS AASBoard AASSaddle
  do
    lake env lean -t0 -j2 -DautoImplicit=false -DrelaxedAutoImplicit=false \
      -R "$src" -o "$build/$m.olean" "$src/$m.lean"
  done
  LEAN_NUM_THREADS=1 lake env leanchecker --fresh --verbose AASSaddle
)
```

There should be 75, 2 and 101 axiom reports respectively, using only `propext`, `Classical.choice` and `Quot.sound` or fewer. Independent review of the statements and replay is requested.


### File `AASBoard.lean`

```lean
import AAS

/-!
Two specializations to the exact remaining subgoals of the AAS desk board.
Both also work after the standalone AASStability.lean source from #17544.
By @0thomas with Codex (GPT-6), building on @rdrd111 #6754 and PR #1127.
-/
namespace Bio.oncolytic_virotherapy_abernathy_conjecture
open Filter Topology
set_option format.width 180

lemma conv_mid (N : ℝ) (h1 : 1/500 ≤ N) (h2 : N ≤ 1184/10000) :
    ∃ P : State, IsPosEquilibrium N P ∧ ∀ x, IsSolution N x → 0 < U (x 0) →
      Tendsto x atTop (𝓝 P) := by
  obtain ⟨_,_,_,_,u,sol⟩ := AGlob.Basin.global_stability
  have v := sol N (by linarith only [h1,u]) (by unfold δ_V; linarith only [h2])
  obtain ⟨p,hp,_,attr,_⟩ := v.2
  exact ⟨p,hp,attr⟩

lemma conv_near_hopf (N₀ N : ℝ) (h0 : IsHopfThreshold N₀) (h1 : N₀ < N)
    (h2 : N ≤ 1/500) : ∃ P : State, IsPosEquilibrium N P ∧
    ∀ x, IsSolution N x → 0 < U (x 0) → Tendsto x atTop (𝓝 P) := by
  have v := AGlob.Basin.stability_of_threshold h0 h1.le (by unfold δ_V; linarith only [h2])
  obtain ⟨p,hp,_,attr,_⟩ := v.2
  exact ⟨p,hp,attr⟩

#print axioms Bio.oncolytic_virotherapy_abernathy_conjecture.conv_mid
#print axioms Bio.oncolytic_virotherapy_abernathy_conjecture.conv_near_hopf

end Bio.oncolytic_virotherapy_abernathy_conjecture
```

### File `AASSaddle.lean`

```lean
import AAS
import Mathlib.LinearAlgebra.Eigenspace.Basic
import Mathlib.LinearAlgebra.Matrix.ToLinearEquiv
import Mathlib.Topology.MetricSpace.HausdorffDimension
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.MeasureTheory.Measure.Haar.Unique
import Mathlib.Topology.ContinuousMap.Bounded.Normed
import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

/-!
# The exceptional initial states in the AAS periodic regime

By @0thomas with Codex (GPT-6). Uses spectral and flow results from AAS.lean.
The results about the stable set are unconditional on the whole open interval
below the first threshold. No numerical enclosure of return maps is needed.

In AGlob.Basin.Saddle.Graph see exact_dimension, stable_graph, exponential,
unstable. The tangent statement is strict differentiability at the equilibrium
in the real spectral coordinates. In AGlob.Basin.Saddle see null and upper_window.
-/

set_option format.width 180

/-! Right eigenvectors and a real invariant splitting for the two stable and two unstable directions. -/
namespace AGlob.Basin.Saddle
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

abbrev VecC := Fin 4 → ℂ
abbrev MatR := Matrix (Fin 4) (Fin 4) ℝ

theorem vector {K : Type} [_root_.Field K] (J : Matrix (Fin 4) (Fin 4) K) (l : K)
    (h : J.charpoly.eval l = 0) : ∃ v, v ≠ 0 ∧ J.mulVec v = l • v := by
  rw [Matrix.eval_charpoly, ←Matrix.exists_mulVec_eq_zero_iff] at h
  obtain ⟨v,n,e⟩ := h
  rw [Matrix.sub_mulVec,sub_eq_zero,Matrix.scalar_apply,←Matrix.smul_one_eq_diagonal,
    Matrix.smul_mulVec,Matrix.one_mulVec] at e
  exact ⟨v,n,e.symm⟩

def up (x : State) : VecC := fun i => x i
def liftJ (J : MatR) := J.map Complex.ofRealHom

variable {J : MatR} {s t a w : ℝ} {x y : State} {v : VecC}

theorem real_ev (h : x ≠ 0) (e : J.mulVec x = s • x) :
    Module.End.HasEigenvector (liftJ J).mulVecLin (s:ℂ) (up x) := by
  rw [Module.End.hasEigenvector_iff, Module.End.mem_eigenspace_iff]
  constructor
  · funext i
    have d := congrArg (fun z : State => (z i : ℂ)) e
    simpa [up,liftJ,Matrix.mulVec,dotProduct] using d
  · intro eq
    exact h (funext fun i => Complex.ofReal_injective
      (by simpa only [up,Pi.zero_apply,Complex.ofReal_zero] using congrFun eq i))

theorem conj_ev (h : v ≠ 0) (e : (liftJ J).mulVec v = ((a:ℂ)+w*Complex.I) • v) :
    Module.End.HasEigenvector (liftJ J).mulVecLin ((a:ℂ)-w*Complex.I) (fun i => conj (v i)) := by
  rw [Module.End.hasEigenvector_iff, Module.End.mem_eigenspace_iff]
  constructor
  · funext i
    have d := congrArg (fun z : VecC => conj (z i)) e
    simpa [liftJ,Matrix.mulVec,dotProduct,sub_eq_add_neg] using d
  · intro eq
    apply h
    funext i
    simpa using congrArg (fun z : VecC => conj (z i)) eq

def modes (s t a w : ℝ) : Fin 4 → ℂ :=
  ![(-s:ℝ),(-t:ℝ),(a:ℂ)+w*Complex.I,(a:ℂ)-w*Complex.I]

theorem modes_inj (st : s < t) (hw : 0 < w) : Function.Injective (modes s t a w) := by
  intro i j e
  have re := congrArg Complex.re e
  have im := congrArg Complex.im e
  fin_cases i <;> fin_cases j <;> first | rfl | (simp [modes] at re im; linarith)

theorem independent (st : s < t) (hw : 0 < w)
    (hx : x ≠ 0) (ex : J.mulVec x = -s • x)
    (hy : y ≠ 0) (ey : J.mulVec y = -t • y)
    (hv : v ≠ 0) (ev : (liftJ J).mulVec v = ((a:ℂ)+w*Complex.I) • v) :
    LinearIndependent ℂ (![up x,up y,v,fun i => conj (v i)] : Fin 4 → VecC) := by
  apply Module.End.eigenvectors_linearIndependent' (liftJ J).mulVecLin (modes s t a w)
    (modes_inj st hw)
  intro i
  fin_cases i
  · exact real_ev hx ex
  · exact real_ev hy ey
  · exact Module.End.hasEigenvector_iff.mpr ⟨Module.End.mem_eigenspace_iff.mpr ev,hv⟩
  · exact conj_ev hv ev

end
end AGlob.Basin.Saddle

/-! The change of basis is invertible over the reals. -/
namespace AGlob.Basin.Saddle
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {J : MatR} {s t a w : ℝ} {x y : State} {v : VecC}

def columns (x y : State) (v : VecC) : State →ₗ[ℝ] State where
  toFun z i := z 0*x i + z 1*y i + z 2*(v i).re + z 3*(v i).im
  map_add' u z := by funext i; simp only [Pi.add_apply]; ring
  map_smul' k u := by funext i; simp only [Pi.smul_apply,smul_eq_mul,RingHom.id_apply]; ring

theorem injective (h : LinearIndependent ℂ (![up x,up y,v,fun i => conj (v i)] : Fin 4 → VecC)) :
    Function.Injective (columns x y v) := by
  apply LinearMap.ker_eq_bot.mp
  apply LinearMap.ker_eq_bot'.mpr
  intro u e
  let c : Fin 4 → ℂ := ![u 0,u 1,((u 2:ℂ)-u 3*Complex.I)/2,((u 2:ℂ)+u 3*Complex.I)/2]
  have z : ∑ j : Fin 4, c j • (![up x,up y,v,fun i => conj (v i)] : Fin 4 → VecC) j = 0 := by
    funext i
    have d := congrFun e i
    change u 0*x i + u 1*y i + u 2*(v i).re + u 3*(v i).im = 0 at d
    apply Complex.ext <;>
      simp [Fin.sum_univ_four,c,up,div_eq_mul_inv] <;> linarith only [d]
  have k := Fintype.linearIndependent_iff.mp h c z
  have z0 := congrArg Complex.re (k 0)
  have z1 := congrArg Complex.re (k 1)
  have z2 := congrArg Complex.re (k 2)
  have z3 := congrArg Complex.im (k 2)
  simp [c,div_eq_mul_inv] at z0 z1 z2 z3
  funext i
  fin_cases i <;> simp only [Fin.isValue,Fin.reduceFinMk,Pi.zero_apply] <;> linarith

def block (s t a w : ℝ) (u : State) : State :=
  ![-s*u 0,-t*u 1,a*u 2+w*u 3,a*u 3-w*u 2]

theorem column_eq (ex : J.mulVec x = -s • x) (ey : J.mulVec y = -t • y)
    (ev : (liftJ J).mulVec v = ((a:ℂ)+w*Complex.I) • v) (u : State) :
    J.mulVec (columns x y v u) = columns x y v (block s t a w u) := by
  funext i
  have f := congrFun ex i
  have g := congrFun ey i
  have r := congrArg Complex.re (congrFun ev i)
  have b := congrArg Complex.im (congrFun ev i)
  simp [liftJ,Matrix.mulVec,dotProduct,Fin.sum_univ_four] at f g r b
  simp [columns,Matrix.mulVec,dotProduct,Fin.sum_univ_four,block]
  linear_combination u 0 * f + u 1 * g + u 2 * r + u 3 * b

structure Splitting (J : MatR) where
  C : State ≃L[ℝ] State
  s : ℝ
  t : ℝ
  a : ℝ
  w : ℝ
  slow : 0 < s
  fast : 0 < t
  unstable : 0 < a
  eq : ∀ z, C (J.mulVec z) = block s t a w (C z)

theorem split_of_roots (hs : 0 < s) (st : s < t) (ha : 0 < a) (hw : 0 < w)
    (r₁ : J.charpoly.eval (-s) = 0) (r₂ : J.charpoly.eval (-t) = 0)
    (r₃ : (liftJ J).charpoly.eval ((a:ℂ)+w*Complex.I) = 0) : Nonempty (Splitting J) := by
  obtain ⟨x,hx,ex⟩ := vector J _ r₁
  obtain ⟨y,hy,ey⟩ := vector J _ r₂
  obtain ⟨v,hv,ev⟩ := vector (liftJ J) _ r₃
  have li := independent st hw hx ex hy ey hv ev
  let E := (LinearEquiv.ofInjectiveEndo (columns x y v) (injective li)).toContinuousLinearEquiv
  refine ⟨⟨E.symm,s,t,a,w,hs,hs.trans st,ha,?_⟩⟩
  intro z
  apply E.injective
  rw [E.apply_symm_apply]
  have p := column_eq ex ey ev (E.symm z)
  change J.mulVec (E (E.symm z)) = E (block s t a w (E.symm z)) at p
  rwa [E.apply_symm_apply] at p

theorem splitting {N M : ℝ} {p : State} (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) : Nonempty (Splitting (jacobian p)) := by
  obtain ⟨s,t,a,w,hs,e,f,hw,ha,_,r⟩ := Spectral.crossing m l u.le hp
  have real (b : ℝ) (h : Spectral.root p (-(b:ℂ))) : (jacobian p).charpoly.eval (-b) = 0 := by
    apply Complex.ofReal_injective
    change Complex.ofRealHom _ = Complex.ofRealHom 0
    rw [←Polynomial.eval₂_at_apply,map_zero,map_neg]
    exact h
  refine split_of_roots ((show 0 < δ_E by norm_num [δ_E]).trans hs) (e.trans f) (ha u) hw
    (real s ((r _).mpr (.inl rfl))) (real t ((r _).mpr (.inr (.inl rfl)))) ?_
  rw [liftJ,Matrix.charpoly_map,Polynomial.eval_map]
  exact (r _).mpr (.inr (.inr (.inl rfl)))

end
end AGlob.Basin.Saddle

/-! A quadratic form on differences of nearby trajectories. -/
namespace AGlob.Basin.Saddle
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {J : MatR}

def Q (z : State) : ℝ := z 2 ^ 2 + z 3 ^ 2 - (z 0 ^ 2 + z 1 ^ 2)
def slope (z v : State) : ℝ :=
  2 * (z 2 * v 2 + z 3 * v 3 - z 0 * v 0 - z 1 * v 1)

theorem contQ : Continuous Q := by unfold Q; fun_prop

theorem dQ {x : Path} {v : State} {t : ℝ} (h : HasDerivAt x v t) :
    HasDerivAt (fun t => Q (x t)) (slope (x t) v) t := by
  have a (i : Fin 4) := (hasDerivAt_pi.mp h i).fun_pow 2
  convert ((a 2).add (a 3)).sub ((a 0).add (a 1)) using 1 <;> try rfl
  unfold slope
  norm_num
  ring

def mass (z : State) := z 0^2 + z 1^2 + z 2^2 + z 3^2

theorem norm_sq (z : State) : ‖z‖^2 ≤ mass z := by
  have n : 0 ≤ mass z := by unfold mass; positivity
  rw [←Real.le_sqrt (norm_nonneg z) n]
  apply (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).mpr
  intro i
  rw [Real.le_sqrt (norm_nonneg _) n,Real.norm_eq_abs,sq_abs]
  unfold mass
  fin_cases i <;> simp only [Fin.isValue,Fin.reduceFinMk] <;> nlinarith [sq_nonneg (z 0),
    sq_nonneg (z 1),sq_nonneg (z 2),sq_nonneg (z 3)]

def planar (z : State) := (z 0,z 1)
theorem locked (z : State) (h : Q z ≤ 0) : ‖z‖ ≤ 2*‖planar z‖ := by
  have a : |z 0| ≤ ‖planar z‖ := le_max_left _ _
  have b : |z 1| ≤ ‖planar z‖ := le_max_right _ _
  have c := pow_le_pow_left₀ (abs_nonneg _) a 2
  have d := pow_le_pow_left₀ (abs_nonneg _) b 2
  rw [sq_abs] at c d
  apply le_of_sq_le_sq _ (by positivity)
  have f := norm_sq z
  unfold mass at f
  unfold Q at h
  nlinarith only [c,d,h,f]

namespace Splitting
def tol (r : Splitting J) := min (min r.s r.t) r.a / 4

theorem positive (r : Splitting J) : 0 < r.tol :=
  div_pos (lt_min (lt_min r.slow r.fast) r.unstable) (by norm_num)

theorem linear_lower (r : Splitting J) (z : State) :
    8 * r.tol * mass z ≤ slope z (block r.s r.t r.a r.w z) := by
  have q : 4*r.tol = min (min r.s r.t) r.a := by unfold tol; ring
  have l := le_min_iff.mp q.le
  obtain ⟨a,b⟩ := le_min_iff.mp l.1
  simp [slope,block,mass]
  linarith only [mul_le_mul_of_nonneg_right a (sq_nonneg (z 0)),
    mul_le_mul_of_nonneg_right b (sq_nonneg (z 1)),
    mul_le_mul_of_nonneg_right l.2 (sq_nonneg (z 2)),
    mul_le_mul_of_nonneg_right l.2 (sq_nonneg (z 3))]

theorem step (r : Splitting J) (z v : State)
    (h : ‖v-block r.s r.t r.a r.w z‖ ≤ r.tol * ‖z‖) : 0 ≤ slope z v := by
  let b := block r.s r.t r.a r.w z
  have each (i : Fin 4) : |z i*(v i-b i)| ≤ r.tol * ‖z‖^2 := by
    rw [abs_mul]
    have g : |v i-b i| ≤ r.tol * ‖z‖ := (norm_le_pi_norm (v-b) i).trans h
    calc
      _ ≤ ‖z‖ * (r.tol * ‖z‖) := mul_le_mul (norm_le_pi_norm z i) g
        (abs_nonneg _) (norm_nonneg _)
      _ = _ := by ring
  have main : 8 * r.tol * ‖z‖^2 ≤ slope z b :=
    (mul_le_mul_of_nonneg_left (norm_sq z) (mul_nonneg (by norm_num) r.positive.le)).trans
      (r.linear_lower z)
  unfold slope at main ⊢
  linarith only [main,(abs_le.mp (each 0)).2,(abs_le.mp (each 1)).2,
    (abs_le.mp (each 2)).1,(abs_le.mp (each 3)).1]

end Splitting

end
end AGlob.Basin.Saddle

/-! Two convergent paths staying in the same small neighborhood satisfy a common cone inequality. -/
namespace AGlob.Basin.Saddle
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {p : State} {x y : Path} {k : ℝ}

namespace Splitting
variable (r : Splitting (jacobian p))

theorem neighborhood (N : ℝ) :
    ∃ V ∈ 𝓝 p, ∀ z ∈ V, ∀ y ∈ V,
      0 ≤ slope (r.C z - r.C y) (r.C (rhs N z) - r.C (rhs N y)) := by
  have ds := (Spectral.smooth N).hasStrictFDerivAt (x:=r.C.symm (r.C p)) (by simp)
  have f := r.C.hasStrictFDerivAt.comp (r.C p)
    (ds.comp (r.C p) r.C.symm.hasStrictFDerivAt)
  have d := f.isLittleO.def r.positive
  obtain ⟨e,he,h⟩ := Metric.eventually_nhds_iff.mp d
  refine ⟨r.C ⁻¹' Metric.ball (r.C p) e,r.C.continuous.continuousAt.preimage_mem_nhds
    (Metric.ball_mem_nhds _ he),?_⟩
  intro z hz y hy
  have q := h (y:=(r.C z,r.C y)) (max_lt hz hy)
  apply r.step
  simp only [ContinuousLinearMap.comp_apply,ContinuousLinearEquiv.coe_coe,
    ContinuousLinearEquiv.symm_apply_apply, Spectral.jacobian_deriv, r.eq,
    ContinuousLinearEquiv.apply_symm_apply] at q
  exact q

def drift (N : ℝ) (x y : Path) (t : ℝ) :=
  slope (r.C (x t)-r.C (y t)) (r.C (rhs N (x t))-r.C (rhs N (y t)))

def height (x y : Path) (t : ℝ) := Q (r.C (x t)-r.C (y t))

theorem along (hx : IsSolution N x) (hy : IsSolution N y) {t : ℝ} (ht : 0 < t) :
    HasDerivAt (r.height x y) (r.drift N x y t) t := by
  have dx := (hx.2 t ht.le).hasDerivAt (Ici_mem_nhds ht)
  have dy := (hy.2 t ht.le).hasDerivAt (Ici_mem_nhds ht)
  exact dQ ((r.C.hasFDerivAt.comp_hasDerivAt t dx).sub
    (r.C.hasFDerivAt.comp_hasDerivAt t dy))

theorem forces (hx : IsSolution N x) (hy : IsSolution N y)
    (tx : Tendsto x atTop (𝓝 p)) (ty : Tendsto y atTop (𝓝 p))
    (hk : 0 ≤ k) (h : ∀ t ≥ k, 0 ≤ r.drift N x y t) :
    r.height x y k ≤ 0 := by
  have c : ContinuousOn (r.height x y) (Ici k) :=
    contQ.comp_continuousOn ((r.C.continuous.comp_continuousOn ((sol_cont hx).mono
      (Ici_subset_Ici.mpr hk))).sub (r.C.continuous.comp_continuousOn
      ((sol_cont hy).mono (Ici_subset_Ici.mpr hk))))
  have a {t : ℝ} (ht : t ∈ interior (Ici k)) : 0 < t := by
    rw [interior_Ici] at ht
    exact hk.trans_lt ht
  have mo : MonotoneOn (r.height x y) (Ici k) :=
    monotoneOn_of_deriv_nonneg (convex_Ici k) c
      (fun t ht => (r.along hx hy (a ht)).differentiableAt.differentiableWithinAt)
      (fun t ht => by rw [(r.along hx hy (a ht)).deriv]; exact h t (interior_subset ht))
  have g : Tendsto (r.height x y) atTop (𝓝 (Q (r.C p-r.C p))) :=
    (contQ.tendsto _).comp (((r.C.continuous.tendsto p).comp tx).sub
      ((r.C.continuous.tendsto p).comp ty))
  rw [sub_self,show Q 0 = 0 by norm_num [Q]] at g
  exact ge_of_tendsto g ((eventually_ge_atTop k).mono (fun t ht => mo (mem_Ici.mpr le_rfl) ht ht))

end Splitting

end
end AGlob.Basin.Saddle

/-! The flow on bounded starting states has a Lipschitz inverse on its image over each finite time interval. -/
namespace AGlob.Basin.Saddle
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N k : ℝ} {x y : Path}

theorem reversed (hx : IsSolution N x) (t : ℝ) (ht : t < k) :
    HasDerivWithinAt (fun s => x (k-s)) (-rhs N (x (k-t))) (Ici t) t := by
  have ht' := sub_pos.mpr ht
  have d := (hx.2 _ ht'.le).hasDerivAt (Ici_mem_nhds ht')
  have e := d.scomp t ((hasDerivAt_id' t).const_sub k)
  simpa only [neg_smul,one_smul,Function.comp_def] using e.hasDerivWithinAt (s:=Ici t)

theorem rev_cont (hx : IsSolution N x) (k : ℝ) :
    ContinuousOn (fun s => x (k-s)) (Icc 0 k) :=
  (sol_cont hx).comp (continuous_const.sub continuous_id).continuousOn
    (fun _ hs => sub_nonneg.mpr hs.2)

theorem inverse_flow (hn : N ∈ Ioo (0:ℝ) δ_V) (hk : 2 ≤ k) :
    ∃ B > (0:ℝ), ∀ x y, IsSolution N x → IsSolution N y →
      size (x 0) ≤ k → size (y 0) ≤ k → dist (x 0) (y 0) ≤ B*dist (x k) (y k) := by
  have smooth : ContDiff ℝ 1 (fun z => -(rhs N z)) :=
    (Spectral.smooth N).neg.of_le (by simp)
  obtain ⟨K,d⟩ := LocallyLipschitzOn.exists_lipschitzOnWith_of_compact (box_compact k)
    smooth.locallyLipschitz.locallyLipschitzOn
  refine ⟨Real.exp (K*k),Real.exp_pos _,?_⟩
  intro u v hu hv a b
  have g := dist_le_of_trajectories_ODE_of_mem
    (f:=fun s => u (k-s)) (g:=fun s => v (k-s)) (a:=0) (b:=k)
    (s:=fun _ => box k) (v:=fun _ z => -(rhs N z))
    (fun _ _ => d) (rev_cont hu k) (fun _ ht => reversed hu _ ht.2)
    (fun _ ht => stays hn hu hk a (sub_nonneg.mpr ht.2.le))
    (rev_cont hv k) (fun _ ht => reversed hv _ ht.2)
    (fun _ ht => stays hn hv hk b (sub_nonneg.mpr ht.2.le))
    le_rfl k ⟨by linarith only [hk],le_rfl⟩
  simpa only [sub_self,sub_zero,mul_comm] using g

theorem planar_sub (u v : State) : planar (u-v) = planar u - planar v := rfl

theorem projection (h : Q (x k-y k) ≤ 0) :
    dist (x k) (y k) ≤ 2*dist (planar (x k)) (planar (y k)) := by
  rw [dist_eq_norm,dist_eq_norm,←planar_sub]
  exact locked _ h

end
end AGlob.Basin.Saddle

/-! Hausdorff dimension of the entire global stable set, including initial data on orthant faces. -/
namespace AGlob.Basin.Saddle
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N M : ℝ} {p : State}

theorem image_le_two (S : Set State) (f : S → ℝ × ℝ)
    (K : ℝ≥0) (h : ∀ a b, dist a b ≤ K*dist (f a) (f b)) : dimH S ≤ 2 := by
  have i : Isometry (fun x : S => (x : State)) := fun _ _ => rfl
  have e := i.dimH_image univ
  rw [image_univ,Subtype.range_coe] at e
  rw [e]
  have v : AntilipschitzWith K f := antilipschitzWith_iff_le_mul_dist.mpr h
  refine (v.le_dimH_image univ).trans ((dimH_mono (subset_univ _)).trans ?_)
  rw [Real.dimH_univ_eq_finrank]
  norm_num [Module.finrank_prod]

def patch (N : ℝ) (p : State) (V : Set State) (n : ℕ) : Set State :=
  {z | 2 ≤ (n:ℝ) ∧ size z ≤ n ∧ ∃ x, IsSolution N x ∧ x 0 = z ∧
    Tendsto x atTop (𝓝 p) ∧ ∀ t ≥ (n:ℝ), x t ∈ V}

theorem cover {V : Set State} (h : V ∈ 𝓝 p) :
    StableSet N p = ⋃ n : ℕ, patch N p V n := by
  ext z
  rw [mem_iUnion]
  constructor
  · rintro ⟨x,hx,e,c⟩
    obtain ⟨t,a⟩ := eventually_atTop.mp (c.eventually h)
    obtain ⟨n,d⟩ := exists_nat_gt (max (max 2 (size z)) t)
    obtain ⟨b,g⟩ := max_lt_iff.mp d
    obtain ⟨j,l⟩ := max_lt_iff.mp b
    exact ⟨n,j.le,l.le,x,hx,e,c,fun _ hu => a _ (g.le.trans hu)⟩
  · rintro ⟨n,_,_,x,hx,e,c,_⟩
    exact ⟨x,hx,e,c⟩

theorem patch_bound (r : Splitting (jacobian p)) (hn : N ∈ Ioo (0:ℝ) δ_V)
    {V : Set State} (d : ∀ z ∈ V, ∀ y ∈ V,
      0 ≤ slope (r.C z - r.C y) (r.C (rhs N z) - r.C (rhs N y))) (n : ℕ) :
    dimH (patch N p V n) ≤ 2 := by
  let S := patch N p V n
  by_cases b : S.Nonempty
  · obtain ⟨a,ha⟩ := b
    have big : 2 ≤ (n:ℝ) := ha.1
    obtain ⟨B,hB,g⟩ := inverse_flow hn big
    choose x hx e c l using fun z : S => z.2.2.2
    have h (z : S) : size (x z 0) ≤ n := by rw [e z]; exact z.2.2.1
    let A : ℝ≥0 := ‖(r.C.symm : State →L[ℝ] State)‖₊
    let f : S → ℝ × ℝ := fun z => planar (r.C (x z n))
    refine image_le_two _ f (⟨B,hB.le⟩*A*2) ?_
    intro z y
    have cone := r.forces (hx z) (hx y) (c z) (c y) (Nat.cast_nonneg n)
      (fun t ht => d _ (l z t ht) _ (l y t ht))
    have q := projection (x:=fun s => r.C (x z s)) (y:=fun s => r.C (x y s)) (k:=n) cone
    have u : dist (x z n) (x y n) ≤ (A:ℝ) * dist (r.C (x z n)) (r.C (x y n)) := by
      simpa only [ContinuousLinearEquiv.symm_apply_apply] using
        r.C.symm.lipschitz.dist_le_mul (r.C (x z n)) (r.C (x y n))
    change dist (z:State) (y:State) ≤ _
    rw [←e z,←e y]
    refine (g _ _ (hx z) (hx y) (h z) (h y)).trans ?_
    refine (mul_le_mul_of_nonneg_left (u.trans (mul_le_mul_of_nonneg_left q A.coe_nonneg)) hB.le).trans ?_
    simp only [NNReal.coe_mul,NNReal.coe_ofNat,f,mul_assoc]
    rw [←mul_assoc B]
    exact le_rfl
  · have e := Set.not_nonempty_iff_eq_empty.mp b
    change dimH S ≤ 2
    rw [e,dimH_empty]
    exact bot_le

theorem bound (r : Splitting (jacobian p)) (hn : N ∈ Ioo (0:ℝ) δ_V) :
    dimH (StableSet N p) ≤ 2 := by
  obtain ⟨V,h,d⟩ := r.neighborhood N
  rw [cover h,dimH_iUnion]
  exact iSup_le (patch_bound r hn d)

theorem dimension (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) : dimH (StableSet N p) ≤ 2 := by
  obtain ⟨r⟩ := splitting m l u hp
  exact bound r ⟨l,u.trans m.2.1⟩

end
end AGlob.Basin.Saddle

/-! The global stable set is null for every lower parameter. Almost-everywhere attraction follows wherever the cycle theorem holds. -/
namespace AGlob.Basin.Saddle
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N M : ℝ} {p : State}

theorem null (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) : volume (StableSet N p) = 0 := by
  let d : ℝ≥0 := (Module.finrank ℝ State : ℕ)
  have he : d = 4 := by norm_num [d,State,Module.finrank_pi]
  have h : (volume : Measure State) ≪ Measure.hausdorffMeasure (d:ℝ) := by
    simp only [d,NNReal.coe_natCast]
    exact Measure.absolutelyContinuous_isAddHaarMeasure _ _
  apply measure_zero_of_dimH_lt h
  exact (dimension m l u hp).trans_lt (by norm_num [he])

theorem empty_interior (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) : interior (StableSet N p) = ∅ := by
  by_contra e
  exact isOpen_interior.measure_ne_zero volume (nonempty_iff_ne_empty.mpr e)
    (measure_mono_null interior_subset (null m l u hp))

def FullBasin (N : ℝ) :=
  ∃ y : Path, IsSolution N y ∧ (∀ t, InPosOrthant (y t)) ∧
    (∃ t > 0, y t ≠ y 0) ∧ (∃ T > 0, Function.Periodic y T) ∧ Orbital N y ∧
    ∀ᵐ z : State ∂volume, InNonnegOrthant z → 0 < U z →
      ∀ x : Path, IsSolution N x → x 0 = z → Attracted x y

theorem almost_everywhere (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (h : PartB N) : FullBasin N := by
  obtain ⟨q,hq,_,y,T,ht,s,g,per,v,o,attract,_⟩ := h
  refine ⟨y,s,g,v,⟨T,ht,per⟩,o,?_⟩
  have a : ∀ᵐ z : State ∂volume, z ∉ StableSet N q := by
    rw [ae_iff]
    simpa only [not_not,ofPred_mem_eq] using null m l u hq
  filter_upwards [a] with z hz
  intro _ hu x hx e
  exact attract x hx (e.symm ▸ hu) (fun d => hz ⟨x,hx,e,d⟩)

theorem upper_window (m : IsHopfThreshold M) (l : 0.0008164 ≤ N) (u : N < M) :
    FullBasin N := by
  have a : 0 < N := lt_of_lt_of_le (by norm_num) l
  exact almost_everywhere m a u ((Spin.global_cycle m l u).part_b m a u)

end
end AGlob.Basin.Saddle

/-! A nonlinear time map close in Lipschitz norm to a diagonal saddle map. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

def diag (L z : State) : State := fun i => L i*z i

structure Gap (L : State) where
  ε : ℝ
  k : ℝ
  pos : 0 < ε
  nonneg : 0 ≤ k
  strict : k < 1
  past : ∀ i : Fin 4, i.val < 2 → |L i| + ε ≤ k
  growth : ∀ i : Fin 4, 2 ≤ i.val → 0 < L i
  future : ∀ i : Fin 4, 2 ≤ i.val → 1+ε ≤ k*L i

theorem gaps {b c a : ℝ} (hb : |b| < 1) (hc : |c| < 1) (ha : 1 < a) :
    Nonempty (Gap ![b,c,a,a]) := by
  let d := min (min (1-|b|) (1-|c|)) (a-1)/2
  have pos : 0 < d :=
    half_pos (lt_min (lt_min (sub_pos.mpr hb) (sub_pos.mpr hc)) (sub_pos.mpr ha))
  have p := le_min_iff.mp (show 2*d ≤ min (min (1-|b|) (1-|c|)) (a-1) by unfold d; linarith)
  obtain ⟨i,j⟩ := le_min_iff.mp p.1
  have t := p.2
  have pa : 0 < a := by linarith
  let k := max (max (|b|+d) (|c|+d)) ((1+d)/a)
  have bd : max (|b|+d) (|c|+d) ≤ k := le_max_left _ _
  have g : 1+d ≤ k*a := (div_le_iff₀ pa).mp (le_max_right _ _)
  refine ⟨⟨d,k,pos,(show 0 ≤ |b|+d by positivity).trans ((le_max_left _ _).trans bd),
    max_lt (max_lt (by linarith) (by linarith)) ((div_lt_iff₀ pa).mpr (by linarith)),?_,?_,?_⟩⟩
  · intro l hl
    fin_cases l <;> simp at hl ⊢
    · exact (le_max_left _ _).trans bd
    · exact (le_max_right _ _).trans bd
  · intro l hl
    fin_cases l <;> simp at hl ⊢ <;> exact pa
  · intro l hl
    fin_cases l <;> simp at hl ⊢ <;> exact g

structure Model (L : State) extends Gap L where
  R : ℝ
  radius : 0 < R
  F : State → State
  fixes : F 0 = 0
  close : ∀ x y, ‖x‖ ≤ R → ‖y‖ ≤ R →
    ‖F x - F y - diag L (x-y)‖ ≤ ε*‖x-y‖

namespace Model
variable {L : State} (d : Model L)

def rem (x : State) (i : Fin 4) := d.F x i - L i*x i
def next (x y : State) (i : Fin 4) := (y i - d.rem x i)/L i

theorem error {x y : State} (hx : ‖x‖ ≤ d.R) (hy : ‖y‖ ≤ d.R) (i : Fin 4) :
    |d.rem x i - d.rem y i| ≤ d.ε*dist x y := by
  rw [dist_eq_norm]
  have h := (norm_le_pi_norm _ i).trans (d.close x y hx hy)
  rw [Real.norm_eq_abs] at h
  rw [show d.rem x i - d.rem y i = (d.F x - d.F y - diag L (x-y)) i by
    simp only [rem,diag,Pi.sub_apply]; ring]
  exact h

theorem forward {x y : State} {D : ℝ} (hx : ‖x‖ ≤ d.R) (hy : ‖y‖ ≤ d.R)
    (h : dist x y ≤ D) {i : Fin 4} (hi : i.val < 2) : |d.F x i - d.F y i| ≤ d.k*D := by
  have v : |x i-y i| ≤ D := by rw [dist_eq_norm] at h; exact (norm_le_pi_norm (x-y) i).trans h
  have f := (d.error hx hy i).trans (mul_le_mul_of_nonneg_left h d.pos.le)
  rw [show d.F x i-d.F y i=L i*(x i-y i)+(d.rem x i-d.rem y i) by unfold rem; ring]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul]
  refine (add_le_add (mul_le_mul_of_nonneg_left v (abs_nonneg _)) f).trans ?_
  rw [←add_mul]
  exact mul_le_mul_of_nonneg_right (d.past i hi) (dist_nonneg.trans h)

theorem backward {x y z w : State} {D : ℝ} (hx : ‖x‖ ≤ d.R) (hy : ‖y‖ ≤ d.R)
    (h : dist x y ≤ D) (u : dist z w ≤ D) {i : Fin 4} (hi : 2 ≤ i.val) :
    |d.next x z i - d.next y w i| ≤ d.k*D := by
  have v : |z i-w i| ≤ D := by rw [dist_eq_norm] at u; exact (norm_le_pi_norm (z-w) i).trans u
  have f := (d.error hx hy i).trans (mul_le_mul_of_nonneg_left h d.pos.le)
  have a := d.growth i hi
  rw [next,next,←sub_div,abs_div,abs_of_pos a,div_le_iff₀ a]
  rw [show z i-d.rem x i-(w i-d.rem y i)=z i-w i-(d.rem x i-d.rem y i) by ring]
  refine (abs_sub _ _).trans ((add_le_add v f).trans ?_)
  linarith only [mul_le_mul_of_nonneg_right (d.future i hi) (dist_nonneg.trans h)]
end Model

end
end AGlob.Basin.Saddle.Graph

/-! A contraction on bounded sequences solves the mixed boundary conditions. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

namespace Model
variable {L : State} (d : Model L)

def update (u : State) (X : ℕ → State) (n : ℕ) (i : Fin 4) :=
  if i.val < 2 then if n = 0 then u i else d.F (X (n-1)) i
  else d.next (X n) (X (n+1)) i

theorem update_zero (n : ℕ) : d.update 0 0 n = 0 := by
  funext i
  simp [update,next,rem,d.fixes]

theorem update_est {u v : State} {X Y : ℕ → State} (hx : ∀ n, ‖X n‖ ≤ d.R)
    (hy : ∀ n, ‖Y n‖ ≤ d.R) (n : ℕ) {D B : ℝ} (hb : 0 ≤ B)
    (l : dist (X (n-1)) (Y (n-1)) ≤ D) (a : dist (X n) (Y n) ≤ D)
    (b : dist (X (n+1)) (Y (n+1)) ≤ D)
    (h : d.k*D ≤ B) (h0 : n = 0 → dist u v ≤ B) :
    dist (d.update u X n) (d.update v Y n) ≤ B := by
  rw [dist_eq_norm]
  apply (pi_norm_le_iff_of_nonneg hb).mpr
  intro i
  rw [Real.norm_eq_abs,Pi.sub_apply,update,update]
  split
  next hi =>
    split
    next hn =>
      have q := h0 hn
      rw [dist_eq_norm] at q
      exact (norm_le_pi_norm (u-v) i).trans q
    next => exact (d.forward (hx _) (hy _) l hi).trans h
  next hi => exact (d.backward (hx _) (hy _) a b (le_of_not_gt hi)).trans h

theorem update_bound {u : State} {X : ℕ → State} (hu : ‖u‖ ≤ d.R)
    (h : ∀ n, ‖X n‖ ≤ d.R) (n : ℕ) : ‖d.update u X n‖ ≤ d.R := by
  have z (m : ℕ) : ‖(0 : ℕ → State) m‖ ≤ d.R := by simpa using d.radius.le
  have l (m : ℕ) : dist (X m) ((0 : ℕ → State) m) ≤ d.R := by simpa using h m
  have p := d.update_est (u:=u) (v:=0) h z n d.radius.le (l _) (l _) (l _)
    (mul_le_of_le_one_left d.radius.le d.strict.le) (by simp [hu])
  simpa only [d.update_zero,dist_zero_right] using p

abbrev Seq := BoundedContinuousFunction ℕ State
abbrev Pool := Metric.closedBall (0 : Seq) d.R

theorem small (X : d.Pool) (n : ℕ) : ‖X.val n‖ ≤ d.R := by
  have h : ‖X.val‖ ≤ d.R := by simpa only [Metric.mem_closedBall,dist_zero_right] using X.property
  exact (BoundedContinuousFunction.norm_coe_le_norm X.val n).trans h

def improve (u : State) (hu : ‖u‖ ≤ d.R) (X : d.Pool) : d.Pool := by
  have b := d.update_bound hu (d.small X)
  let Y : Seq := BoundedContinuousFunction.mkOfBound
    ⟨d.update u X.val,continuous_of_discreteTopology⟩ (d.R+d.R)
    (fun m n => (dist_le_norm_add_norm _ _).trans (add_le_add (b m) (b n)))
  refine ⟨Y,?_⟩
  rw [Metric.mem_closedBall,dist_zero_right]
  exact (BoundedContinuousFunction.norm_le d.radius.le).mpr b

theorem contracts (u : State) (hu : ‖u‖ ≤ d.R) :
    ContractingWith ⟨d.k,d.nonneg⟩ (d.improve u hu) := by
  refine ⟨d.strict,lipschitzWith_iff_dist_le_mul.mpr ?_⟩
  intro X Y
  have h (n : ℕ) : dist (X.val n) (Y.val n) ≤ dist X Y :=
    BoundedContinuousFunction.dist_coe_le_dist n
  have p : 0 ≤ d.k*dist X Y := mul_nonneg d.nonneg dist_nonneg
  apply (BoundedContinuousFunction.dist_le p).mpr
  intro n
  exact d.update_est (d.small X) (d.small Y) n p (h _) (h _) (h _) le_rfl
    (by simpa only [dist_self] using fun _ : n=0 => p)

theorem solve (u : State) (hu : ‖u‖ ≤ d.R) :
    ∃ X : ℕ → State, (∀ n, ‖X n‖ ≤ d.R) ∧ d.update u X = X := by
  let _ : Nonempty d.Pool := ⟨⟨0,Metric.mem_closedBall_self d.radius.le⟩⟩
  let _ : CompleteSpace d.Pool := Metric.isClosed_closedBall.completeSpace_coe
  let X := ContractingWith.fixedPoint _ (d.contracts u hu)
  have f : d.improve u hu X = X := (d.contracts u hu).fixedPoint_isFixedPt
  refine ⟨X.val,d.small X,?_⟩
  exact congrArg (fun Z : d.Pool => (Z.val : ℕ → State)) f

end Model

end
end AGlob.Basin.Saddle.Graph

/-! Fixed points follow the actual map and their tails decay geometrically. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

namespace Model
variable {L : State} (d : Model L) {X : ℕ → State} {u : State}

theorem init (h : d.update u X = X) : planar (X 0) = planar u := by
  have a := congrFun (congrFun h 0) (0:Fin 4)
  have b := congrFun (congrFun h 0) (1:Fin 4)
  simp [update] at a b
  simp [planar,a,b]

theorem follows (h : d.update u X = X) (n : ℕ) : d.F (X n) = X (n+1) := by
  funext i
  by_cases a : i.val < 2
  · have g := congrFun (congrFun h (n+1)) i
    simpa [update,a] using g
  · have g := congrFun (congrFun h n) i
    simp only [update,if_neg a,next,rem,div_eq_iff (d.growth i (le_of_not_gt a)).ne'] at g
    linarith only [g]

theorem decay (s : ∀ n, ‖X n‖ ≤ d.R) (h : d.update u X = X) (m : ℕ) :
    ∀ n ≥ m, ‖X n‖ ≤ d.k^m*d.R := by
  have z (n : ℕ) : ‖(0 : ℕ → State) n‖ ≤ d.R := by simpa using d.radius.le
  induction m with
  | zero => intro n _; simpa using s n
  | succ m ih =>
    intro n hn
    have q (j : ℕ) (hj : m ≤ j) : dist (X j) ((0 : ℕ → State) j) ≤ d.k^m*d.R :=
      by simpa using ih j hj
    have b : 0 ≤ d.k^(m+1)*d.R := mul_nonneg (pow_nonneg d.nonneg _) d.radius.le
    have g := d.update_est (u:=u) (v:=0) s z n b (q _ (by omega)) (q _ (by omega))
      (q _ (by omega)) (by rw [pow_succ',mul_assoc]) (fun a => by omega)
    simpa only [h,d.update_zero,dist_zero_right] using g

theorem trajectory (u : State) (hu : ‖u‖ ≤ d.R) :
    ∃ X : ℕ → State, planar (X 0) = planar u ∧ (∀ n, ‖X n‖ ≤ d.R) ∧
      (∀ n, d.F (X n) = X (n+1)) ∧ Tendsto X atTop (𝓝 0) := by
  obtain ⟨X,s,h⟩ := d.solve u hu
  refine ⟨X,d.init h,s,d.follows h,?_⟩
  apply tendsto_zero_iff_norm_tendsto_zero.mpr
  have t := (tendsto_pow_atTop_nhds_zero_of_lt_one d.nonneg d.strict).mul_const d.R
  rw [zero_mul] at t
  exact squeeze_zero (fun _ => norm_nonneg _) (fun n => d.decay s h n n le_rfl) t

end Model

end
end AGlob.Basin.Saddle.Graph

/-! Taking one complete linear turn makes the time map diagonal in the chosen coordinates. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

open Real
variable {J : MatR}

theorem rotation (w : ℝ) : ∃ T > (0:ℝ), cos (w*T) = 1 ∧ sin (w*T) = 0 := by
  rcases lt_trichotomy w 0 with l|e|g
  · refine ⟨-(2*π)/w,div_pos_of_neg_of_neg (by have := pi_pos; linarith) l,?_⟩
    rw [mul_div_cancel₀ _ l.ne,cos_neg,sin_neg,cos_two_pi,sin_two_pi,neg_zero]
    exact ⟨rfl,rfl⟩
  · exact ⟨1,by norm_num,by simp [e]⟩
  · refine ⟨(2*π)/w,div_pos (by positivity) g,?_⟩
    rw [mul_div_cancel₀ _ g.ne',cos_two_pi,sin_two_pi]
    exact ⟨rfl,rfl⟩

def B (r : Splitting J) : State →ₗ[ℝ] State where
  toFun := block r.s r.t r.a r.w
  map_add' x y := by funext i; fin_cases i <;> simp [block] <;> ring
  map_smul' c x := by funext i; fin_cases i <;> simp [block] <;> ring

def orbit (r : Splitting J) (z : State) (t : ℝ) : State :=
  ![exp (-r.s*t)*z 0,exp (-r.t*t)*z 1,
    exp (r.a*t)*(cos (r.w*t)*z 2+sin (r.w*t)*z 3),
    exp (r.a*t)*(cos (r.w*t)*z 3-sin (r.w*t)*z 2)]

theorem orbit_zero (r : Splitting J) (z : State) : orbit r z 0 = z := by
  funext i
  fin_cases i <;> simp [orbit]

theorem orbit_d (r : Splitting J) (z : State) (t : ℝ) :
    HasDerivAt (orbit r z) (B r (orbit r z t)) t := by
  have E (a : ℝ) := ((hasDerivAt_id' t).const_mul a).exp
  have c := ((hasDerivAt_id' t).const_mul r.w).cos
  have s := ((hasDerivAt_id' t).const_mul r.w).sin
  apply hasDerivAt_pi.mpr
  intro i
  fin_cases i
  · convert (E (-r.s)).mul_const (z 0) using 1 <;> try rfl
    simp [B,orbit,block]; ring
  · convert (E (-r.t)).mul_const (z 1) using 1 <;> try rfl
    simp [B,orbit,block]; ring
  · convert (E r.a).mul ((c.mul_const (z 2)).add (s.mul_const (z 3))) using 1 <;> try rfl
    simp [B,orbit,block]; ring
  · convert (E r.a).mul ((c.mul_const (z 3)).sub (s.mul_const (z 2))) using 1 <;> try rfl
    simp [B,orbit,block]; ring

theorem returns (r : Splitting J) :
    ∃ T > (0:ℝ), ∃ L, Nonempty (Gap L) ∧ ∀ z, orbit r z T = diag L z := by
  obtain ⟨T,ht,c,s⟩ := rotation r.w
  have e {b : ℝ} (h : 0 < b) : |exp (-b*T)| < 1 := by
    rw [abs_of_pos (exp_pos _),exp_lt_one_iff]
    exact mul_neg_of_neg_of_pos (neg_neg_of_pos h) ht
  have g : 1 < exp (r.a*T) := one_lt_exp_iff.mpr (mul_pos r.unstable ht)
  refine ⟨T,ht,_,gaps (e r.slow) (e r.fast) g,?_⟩
  intro z
  funext i
  fin_cases i <;> simp [orbit,diag,c,s]

end
end AGlob.Basin.Saddle.Graph

/-! A uniform linear approximation of differences on a prescribed bounded time interval. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N T : ℝ} {p : State} {x y : Path}

def gap (r : Splitting (jacobian p)) (x y : Path) (t : ℝ) :=
  r.C (x t)-r.C (y t)
def gapD (r : Splitting (jacobian p)) (N : ℝ) (x y : Path) (t : ℝ) :=
  r.C (rhs N (x t))-r.C (rhs N (y t))

theorem rhs_bound (r : Splitting (jacobian p)) (N : ℝ) {ε : ℝ} (he : 0 < ε) :
    ∃ V ∈ 𝓝 p, ∀ z ∈ V, ∀ y ∈ V, dist (r.C (rhs N z) - r.C (rhs N y))
      (B r (r.C z - r.C y)) ≤ ε*‖r.C z - r.C y‖ := by
  have ds := (Spectral.smooth N).hasStrictFDerivAt (x:=r.C.symm (r.C p)) (by simp)
  have f := r.C.hasStrictFDerivAt.comp (r.C p)
    (ds.comp (r.C p) r.C.symm.hasStrictFDerivAt)
  obtain ⟨e,he,h⟩ := Metric.eventually_nhds_iff.mp (f.isLittleO.def he)
  refine ⟨r.C ⁻¹' Metric.ball (r.C p) e,r.C.continuous.continuousAt.preimage_mem_nhds
    (Metric.ball_mem_nhds _ he),?_⟩
  intro z hz y hy
  have q := h (y:=(r.C z,r.C y)) (max_lt hz hy)
  rw [dist_eq_norm]
  simp only [ContinuousLinearMap.comp_apply,ContinuousLinearEquiv.coe_coe,
    ContinuousLinearEquiv.symm_apply_apply,Spectral.jacobian_deriv,r.eq,
    ContinuousLinearEquiv.apply_symm_apply] at q
  exact q

theorem finite (r : Splitting (jacobian p)) (T R : ℝ) (hr : 2 ≤ R) :
    ∃ C > (0:ℝ), ∀ {N : ℝ} {x y : Path}, N ∈ Ioo (0:ℝ) δ_V → IsSolution N x → IsSolution N y →
      size (x 0) ≤ R → size (y 0) ≤ R → ∀ t ∈ Icc (0:ℝ) T, ‖gap r x y t‖ ≤ C*‖gap r x y 0‖ := by
  obtain ⟨D,pD,f⟩ := finite_time hr T
  let c : ℝ≥0 := ‖(r.C : State →L[ℝ] State)‖₊
  let b : ℝ≥0 := ‖(r.C.symm : State →L[ℝ] State)‖₊
  refine ⟨(c:ℝ)*b*D + 1,by positivity,?_⟩
  intro P u v hn hu hv lu lv t ht
  have a := f hn hn hu hv lu lv t ht
  rw [dist_self,max_eq_right dist_nonneg] at a
  have g : dist (u 0) (v 0) ≤ (b:ℝ)*‖gap r u v 0‖ := by
    simpa only [ContinuousLinearEquiv.symm_apply_apply,
      dist_eq_norm,gap] using r.C.symm.lipschitz.dist_le_mul (r.C (u 0)) (r.C (v 0))
  calc
    ‖gap r u v t‖ ≤ (c:ℝ)*dist (u t) (v t) := by
      rw [gap,←dist_eq_norm]; exact r.C.lipschitz.dist_le_mul _ _
    _ ≤ (c:ℝ)*((b*‖gap r u v 0‖)*D) :=
      mul_le_mul_of_nonneg_left (a.trans (mul_le_mul_of_nonneg_right g pD.le)) c.coe_nonneg
    _ ≤ _ := by linarith only [norm_nonneg (gap r u v 0)]

theorem scales (K a T : ℝ) : gronwallBound 0 K a T = a*gronwallBound 0 K 1 T := by
  by_cases k : K = 0
  · rw [k,gronwallBound_K0,gronwallBound_K0]; ring
  · rw [gronwallBound_of_K_ne_0 k,gronwallBound_of_K_ne_0 k]; ring

theorem estimate (r : Splitting (jacobian p)) (ht : 0 < T) :
    ∃ D > (0:ℝ), ∀ {N : ℝ} {x y : Path} {a : ℝ}, IsSolution N x → IsSolution N y → 0 ≤ a →
      (∀ t ∈ Ico (0:ℝ) T, dist (gapD r N x y t) (B r (gap r x y t)) ≤ a) →
      dist (gap r x y T) (orbit r (gap r x y 0) T) ≤ a*D := by
  let K := ‖(B r).toContinuousLinearMap‖₊
  let D := max 1 (gronwallBound 0 K 1 T)
  refine ⟨D,lt_of_lt_of_le zero_lt_one (le_max_left _ _),?_⟩
  intro P u v a hu hv ha e
  let z := gap r u v 0
  have g : ContinuousOn (gap r u v) (Icc 0 T) :=
    (r.C.continuous.comp_continuousOn ((sol_cont hu).mono Icc_subset_Ici_self)).sub
      (r.C.continuous.comp_continuousOn ((sol_cont hv).mono Icc_subset_Ici_self))
  have dg (t : ℝ) (h : t ∈ Ico 0 T) :
      HasDerivWithinAt (gap r u v) (gapD r P u v t) (Ici t) t := by
    have du := (hu.2 _ h.1).mono (Ici_subset_Ici.mpr h.1)
    have dv := (hv.2 _ h.1).mono (Ici_subset_Ici.mpr h.1)
    exact (r.C.hasFDerivAt.comp_hasDerivWithinAt t du).sub
      (r.C.hasFDerivAt.comp_hasDerivWithinAt t dv)
  have c : Continuous (orbit r z) := continuous_iff_continuousAt.mpr
    (fun t => (orbit_d r z t).continuousAt)
  have l : LipschitzWith K (B r) := (B r).toContinuousLinearMap.lipschitz
  have b := dist_le_of_approx_trajectories_ODE (v:=fun _ => B r) (εg:=0) (δ:=0) (g:=orbit r z)
    (g':=fun t => B r (orbit r z t)) (fun _ => l) g dg e c.continuousOn
    (fun t _ => (orbit_d r z t).hasDerivWithinAt)
    (fun _ _ => le_of_eq (dist_self _)) (by rw [orbit_zero]; exact le_of_eq (dist_self _))
    T ⟨ht.le,le_rfl⟩
  rw [sub_zero,add_zero,scales] at b
  exact b.trans (mul_le_mul_of_nonneg_left (le_max_right _ _) ha)

end
end AGlob.Basin.Saddle.Graph

/-! Sampling the actual nonlinear flow inside an arbitrary neighborhood of the equilibrium. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N T : ℝ} {p : State} {x y : Path}

def fromZero (r : Splitting (jacobian p)) (z : State) := p + r.C.symm z
def localPath (N : ℝ) (r : Splitting (jacobian p)) (z : State) : Path :=
  Classical.epsilon (fun x : Path => IsSolution N x ∧ x 0 = fromZero r z)

theorem origin (r : Splitting (jacobian p)) : fromZero r 0 = p := by simp [fromZero]
theorem origin_cont (r : Splitting (jacobian p)) : Continuous (fromZero r) :=
  continuous_const.add r.C.symm.continuous

theorem starts (r : Splitting (jacobian p)) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : IsPosEquilibrium N p) {V : Set State} (hv : V ∈ 𝓝 p) {L : ℝ} (hl : size p < L) (T : ℝ) :
    ∃ R > (0:ℝ), ∀ z, ‖z‖ ≤ R →
      IsSolution N (localPath N r z) ∧ localPath N r z 0 = fromZero r z ∧
      size (localPath N r z 0) ≤ L ∧ ∀ t ∈ Icc 0 T, localPath N r z t ∈ V := by
  obtain ⟨e,he,b⟩ := Metric.mem_nhds_iff.mp hv
  obtain ⟨d,hd,f⟩ := follow hn (equilibrium_sol hp) T he
  have pos : ∀ᶠ z : State in 𝓝 p, InPosOrthant z :=
    eventually_all.mpr (fun i => (continuous_apply i).continuousAt.eventually (eventually_gt_nhds (hp.1 i)))
  have g : ∀ᶠ z in 𝓝 p, InPosOrthant z ∧ size z < L ∧ dist z p < d :=
    pos.and ((size_cont.continuousAt.eventually (eventually_lt_nhds hl)).and
      (Metric.ball_mem_nhds _ hd))
  have j : Tendsto (fromZero r) (𝓝 0) (𝓝 p) := by
    simpa only [origin] using (origin_cont r).tendsto 0
  obtain ⟨a,ha,w⟩ := Metric.eventually_nhds_iff.mp (j.eventually g)
  refine ⟨a/2,half_pos ha,?_⟩
  intro z hz
  obtain ⟨u,v,k⟩ := w (y:=z) (by rw [dist_zero_right]; exact hz.trans_lt (half_lt_self ha))
  obtain ⟨y,ey,hy,_,_⟩ := Entry.initial_value hn.1 hn.2 (show InNonnegOrthant (fromZero r z) from
    fun i => (u i).le)
  have ex : ∃ x : Path, IsSolution N x ∧ x 0 = fromZero r z := ⟨y,hy,ey⟩
  have l : IsSolution N (localPath N r z) ∧ localPath N r z 0 = fromZero r z :=
    Classical.epsilon_spec ex
  exact ⟨l.1,l.2,by rw [l.2]; exact v.le,fun t ht =>
    b (f hn l.1 (by simpa using hd) (by rw [l.2]; exact k) t ht)⟩

def sample (N T : ℝ) (r : Splitting (jacobian p)) (z : State) :=
  r.C (localPath N r z T)-r.C p

theorem zero_gap (N : ℝ) (r : Splitting (jacobian p)) {z w : State}
    (a : localPath N r z 0 = fromZero r z) (b : localPath N r w 0 = fromZero r w) :
    gap r (localPath N r z) (localPath N r w) 0 = z-w := by
  simp [gap,a,b,fromZero]

theorem near_return (r : Splitting (jacobian p)) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : IsPosEquilibrium N p) {V : Set State} (hv : V ∈ 𝓝 p) (ht : 0 < T)
    {ε : ℝ} (he : 0 < ε) :
    ∃ R > (0:ℝ), (∀ z, ‖z‖ ≤ R → IsSolution N (localPath N r z) ∧
      localPath N r z 0 = fromZero r z ∧ ∀ t ∈ Icc 0 T, localPath N r z t ∈ V) ∧
      ∀ z w, ‖z‖ ≤ R → ‖w‖ ≤ R →
        dist (sample N T r z - sample N T r w) (orbit r (z-w) T) ≤ ε * ‖z-w‖ := by
  let L := max 2 (size p+1)
  have hl : size p < L := (lt_add_one _).trans_le (le_max_right _ _)
  obtain ⟨C,hC,f⟩ := finite r T L (le_max_left _ _)
  obtain ⟨D,hD,g⟩ := estimate r ht
  let b := ε/(C*D)
  have hb : 0 < b := div_pos he (mul_pos hC hD)
  obtain ⟨W,hw,d⟩ := rhs_bound r N hb
  obtain ⟨R,hR,j⟩ := starts r hn hp (inter_mem hv hw) hl T
  refine ⟨R,hR,?_,?_⟩
  · intro z hz
    obtain ⟨x,a,_,q⟩ := j z hz
    exact ⟨x,a,fun t h => (q t h).1⟩
  intro z w hz hw'
  obtain ⟨x,a,i,u⟩ := j z hz
  obtain ⟨y,c,k,v⟩ := j w hw'
  have p0 := zero_gap N r a c
  have r0 := g x y (show 0 ≤ b*(C*‖z-w‖) by positivity) (fun t h => by
    have e := Ico_subset_Icc_self h
    have l := f hn x y i k t e
    rw [p0] at l
    exact (d _ (u _ e).2 _ (v _ e).2).trans (mul_le_mul_of_nonneg_left l hb.le))
  rw [p0,show b*(C*‖z-w‖)*D = ε*‖z-w‖ by unfold b; field_simp] at r0
  rw [sample,sample,sub_sub_sub_cancel_right]
  exact r0

end
end AGlob.Basin.Saddle.Graph

/-! The sequence returned by the contraction is a sequence of values of one continuous-time orbit. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N T : ℝ} {p : State} {V : Set State} {L : State} {r : Splitting (jacobian p)}

structure Sampled (N : ℝ) (r : Splitting (jacobian p)) (V : Set State) (L : State)
    extends Model L where
  T : ℝ
  duration : 0 < T
  eq : F = sample N T r
  starts : ∀ z, ‖z‖ ≤ R → IsSolution N (localPath N r z) ∧ localPath N r z 0 = fromZero r z ∧
    ∀ t ∈ Icc 0 T, localPath N r z t ∈ V

theorem sampler (r : Splitting (jacobian p)) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : IsPosEquilibrium N p) (hv : V ∈ 𝓝 p) : ∃ L, Nonempty (Sampled N r V L) := by
  obtain ⟨T,ht,L,⟨g⟩,s⟩ := returns r
  obtain ⟨R,hR,a,b⟩ := near_return r hn hp hv ht g.pos
  have fixes : sample N T r 0 = 0 := by
    obtain ⟨x,e,_⟩ := a 0 (by simpa using hR.le)
    have d := unique hn x (equilibrium_sol hp) (e.trans (origin r)) (show T ∈ Ici (0:ℝ) from ht.le)
    rw [sample,d,sub_self]
  refine ⟨L,⟨⟨⟨g,R,hR,sample N T r,fixes,?_⟩,T,ht,rfl,a⟩⟩⟩
  intro z w hz hw
  simpa only [s,dist_eq_norm] using b z w hz hw

theorem divide (ht : 0 < T) {t : ℝ} (a : 0 ≤ t) :
    ∃ n : ℕ, ∃ u ∈ Icc (0:ℝ) T, t = n*T+u := by
  let n := ⌊t/T⌋₊
  have l : (n:ℝ)*T ≤ t := (le_div_iff₀ ht).mp (Nat.floor_le (div_nonneg a ht.le))
  have g : t < ((n:ℝ)+1)*T := (div_lt_iff₀ ht).mp (Nat.lt_floor_add_one (t/T))
  exact ⟨n,t-n*T,⟨sub_nonneg.mpr l,by linarith⟩,by ring⟩

theorem depart (ht : 0 < T) {t : ℝ} {m : ℕ} (a : ((m:ℝ)+1)*T ≤ t) :
    ∃ n : ℕ, m ≤ n ∧ ∃ u ∈ Icc (0:ℝ) T, t = n*T+u := by
  obtain ⟨n,u,h,rfl⟩ := divide ht ((by positivity : 0 ≤ ((m:ℝ)+1)*T).trans a)
  have f : (m:ℝ)*T ≤ n*T := by linarith only [a,h.2]
  exact ⟨n,by exact_mod_cast (le_of_mul_le_mul_right f ht),u,h,rfl⟩

namespace Sampled
variable (d : Sampled N r V L) {X : ℕ → State} {x : Path}

theorem reset (hn : N ∈ Ioo (0:ℝ) δ_V) (f : ∀ n, ‖X n‖ ≤ d.R)
    (hx : IsSolution N x) (n : ℕ) (e : x (n*d.T) = fromZero r (X n)) (u : ℝ) (hu : 0 ≤ u) :
    x (n*d.T+u) = localPath N r (X n) u := by
  obtain ⟨y,a,_⟩ := d.starts _ (f n)
  exact unique hn (shift_sol hx (mul_nonneg (Nat.cast_nonneg n) d.duration.le))
    y (by rw [add_zero,e,a]) (show u ∈ Ici (0:ℝ) from hu)

theorem marked (hn : N ∈ Ioo (0:ℝ) δ_V) (f : ∀ n, ‖X n‖ ≤ d.R)
    (g : ∀ n, d.F (X n) = X (n+1)) (hx : IsSolution N x) (e : x 0 = fromZero r (X 0))
    (n : ℕ) : x (n*d.T) = fromZero r (X n) := by
  induction n with
  | zero => simpa using e
  | succ n ih =>
    rw [Nat.cast_succ,add_mul,one_mul,d.reset hn f hx n ih _ d.duration.le,←g,d.eq]
    apply r.C.injective
    simp [sample,fromZero]

theorem real_limit (hn : N ∈ Ioo (0:ℝ) δ_V) (hp : IsPosEquilibrium N p)
    (hx : IsSolution N x) (h : Tendsto (fun n : ℕ => x (n*d.T)) atTop (𝓝 p)) :
    Tendsto x atTop (𝓝 p) := by
  apply Metric.tendsto_nhds.mpr
  intro e he
  obtain ⟨δ,hδ,g⟩ := follow hn (equilibrium_sol hp) d.T he
  obtain ⟨m,b⟩ := eventually_atTop.mp (Metric.tendsto_nhds.mp h _ hδ)
  filter_upwards [eventually_ge_atTop (((m:ℝ)+1)*d.T)] with t ht
  obtain ⟨n,l,u,hu,rfl⟩ := depart d.duration ht
  exact g hn (shift_sol hx (mul_nonneg (Nat.cast_nonneg n) d.duration.le))
    (by simpa using hδ) (by rw [add_zero]; exact b n l) u hu

end Sampled

end
end AGlob.Basin.Saddle.Graph

/-! Every small stable pair is realized by a solution that stays in the chosen neighborhood and tends to the equilibrium. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {p : State} {V : Set State} {L : State} {r : Splitting (jacobian p)}

def localSet (N : ℝ) (p : State) (V : Set State) :=
  {z | ∃ x : Path, IsSolution N x ∧ x 0 = z ∧ Tendsto x atTop (𝓝 p) ∧ ∀ t ≥ 0, x t ∈ V}

def proj (r : Splitting (jacobian p)) (z : State) := planar (r.C z - r.C p)

theorem subset (N : ℝ) (p : State) (V : Set State) :
    localSet N p V ⊆ StableSet N p ∩ V := by
  rintro _ ⟨x,h,rfl,t,u⟩
  exact ⟨⟨x,h,rfl,t⟩,u 0 le_rfl⟩

theorem proj_from (r : Splitting (jacobian p)) (z : State) :
    proj r (fromZero r z) = planar z := by simp [proj,fromZero]

theorem proj_lipschitz (r : Splitting (jacobian p)) :
    LipschitzWith ‖(r.C : State →L[ℝ] State)‖₊ (proj r) := by
  apply lipschitzWith_iff_dist_le_mul.mpr
  intro x y
  refine le_trans ?_ (r.C.lipschitz.dist_le_mul x y)
  rw [dist_eq_norm,dist_eq_norm,proj,proj,←planar_sub,sub_sub_sub_cancel_right]
  exact max_le (norm_le_pi_norm (r.C x-r.C y) 0) (norm_le_pi_norm (r.C x-r.C y) 1)

theorem Sampled.image (d : Sampled N r V L) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : IsPosEquilibrium N p) {z : State} (hz : ‖z‖ ≤ d.R) :
    planar z ∈ proj r '' localSet N p V := by
  obtain ⟨X,i,f,g,t⟩ := d.trajectory z hz
  obtain ⟨s,e,_⟩ := d.starts _ (f 0)
  have w := d.marked hn f g s e
  have b : Tendsto (fun n : ℕ => localPath N r (X 0) (n*d.T)) atTop (𝓝 p) := by
    have q := ((origin_cont r).tendsto 0).comp t
    rw [origin] at q
    exact q.congr' (Eventually.of_forall fun n => (w n).symm)
  refine ⟨fromZero r (X 0),⟨_,s,e,d.real_limit hn hp s b,?_⟩,(proj_from _ _).trans i⟩
  intro u hu
  obtain ⟨n,v,hv,rfl⟩ := divide d.duration hu
  rw [d.reset hn f s n (w n) _ hv.1]
  exact (d.starts _ (f n)).2.2 _ hv

theorem covers (r : Splitting (jacobian p)) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : IsPosEquilibrium N p) (hv : V ∈ 𝓝 p) :
    proj r '' localSet N p V ∈ 𝓝 (0 : ℝ × ℝ) := by
  obtain ⟨_,⟨d⟩⟩ := sampler r hn hp hv
  apply Metric.mem_nhds_iff.mpr
  refine ⟨d.R,d.radius,?_⟩
  rintro ⟨a,b⟩ h
  rw [Metric.mem_ball,dist_zero_right,Prod.norm_def] at h
  obtain ⟨i,j⟩ := max_lt_iff.mp h
  have w : ‖(![a,b,0,0] : State)‖ ≤ d.R := by
    apply (pi_norm_le_iff_of_nonneg d.radius.le).mpr
    intro k
    fin_cases k
    · exact i.le
    · exact j.le
    · exact (show ‖(0:ℝ)‖ = 0 by simp).le.trans d.radius.le
    · exact (show ‖(0:ℝ)‖ = 0 by simp).le.trans d.radius.le
  exact d.image hn hp w

theorem local_dimension (r : Splitting (jacobian p)) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : IsPosEquilibrium N p) (hv : V ∈ 𝓝 p) : dimH (localSet N p V) = 2 := by
  have e := (proj_lipschitz r).dimH_image_le (localSet N p V)
  rw [Real.dimH_of_mem_nhds (covers r hn hp hv)] at e
  refine le_antisymm ((dimH_mono ((subset N p V).trans inter_subset_left)).trans (bound r hn)) ?_
  simpa [Module.finrank_prod] using e

theorem exact_dimension {M : ℝ} (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) : dimH (StableSet N p) = 2 := by
  obtain ⟨f⟩ := splitting m l u hp
  have hn : N ∈ Ioo (0:ℝ) δ_V := ⟨l,u.trans m.2.1⟩
  apply le_antisymm (bound f hn)
  have h := local_dimension f hn hp (univ_mem (f:=𝓝 p))
  rw [←h]
  exact dimH_mono ((subset N p univ).trans inter_subset_left)

end
end AGlob.Basin.Saddle.Graph

/-! A Lipschitz graph over the stable plane. Rescaling the unstable plane narrows the cone arbitrarily. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {p x y : State} {V W : Set State} {J : MatR}

theorem restrict (h : W ⊆ V) : localSet N p W ⊆ localSet N p V := by
  rintro _ ⟨z,a,e,t,u⟩
  exact ⟨z,a,e,t,fun i hi => h (u i hi)⟩

theorem proj_sub (r : Splitting (jacobian p)) (x y : State) :
    planar (r.C x - r.C y) = proj r x-proj r y := by
  rw [proj,proj,←planar_sub,sub_sub_sub_cancel_right]

def Thin (N : ℝ) (r : Splitting (jacobian p)) (V : Set State) :=
  ∀ x ∈ localSet N p V, ∀ y ∈ localSet N p V, ‖r.C x-r.C y‖ ≤ 2*‖proj r x-proj r y‖

theorem thin (N : ℝ) (r : Splitting (jacobian p)) : ∃ V ∈ 𝓝 p, Thin N r V := by
  obtain ⟨V,h,d⟩ := r.neighborhood N
  refine ⟨V,h,?_⟩
  rintro _ ⟨z,a,rfl,t,j⟩ _ ⟨w,b,rfl,u,k⟩
  rw [←proj_sub]
  exact locked _ (r.forces a b t u le_rfl (fun s hs => d _ (j s hs) _ (k s hs)))

theorem Thin.injective {r : Splitting (jacobian p)} (h : Thin N r V) :
    InjOn (proj r) (localSet N p V) := by
  intro x hx y hy e
  have b := h x hx y hy
  rw [e,sub_self,norm_zero,mul_zero] at b
  exact r.C.injective (sub_eq_zero.mp (norm_le_zero_iff.mp b))

def boost (k : ℝ) : State →ₗ[ℝ] State where
  toFun z := ![z 0,z 1,k*z 2,k*z 3]
  map_add' x y := by funext i; fin_cases i <;> simp [mul_add]
  map_smul' c x := by funext i; fin_cases i <;> simp <;> ring

theorem boost_injective {k : ℝ} (hk : 0 < k) : Function.Injective (boost k) := by
  apply LinearMap.ker_eq_bot.mp
  apply LinearMap.ker_eq_bot'.mpr
  intro x e
  funext i
  have u := congrFun e i
  fin_cases i <;> simpa [boost,hk.ne'] using u

def sharper (r : Splitting J) (k : ℝ) (hk : 0 < k) : Splitting J where
  C := r.C.trans (LinearEquiv.ofInjectiveEndo (boost k) (boost_injective hk)).toContinuousLinearEquiv
  s := r.s
  t := r.t
  a := r.a
  w := r.w
  slow := r.slow
  fast := r.fast
  unstable := r.unstable
  eq z := by
    change boost k (r.C (J.mulVec z)) = block _ _ _ _ (boost k (r.C z))
    rw [r.eq]
    funext i
    fin_cases i <;> simp [boost,block] <;> ring

def embed : (ℝ × ℝ) →ₗ[ℝ] State where
  toFun z := ![z.1,z.2,0,0]
  map_add' x y := by funext i; fin_cases i <;> simp
  map_smul' c x := by funext i; fin_cases i <;> simp

theorem scale {k : ℝ} (hk : 0 < k) (z : State) :
    k*‖z-embed (planar z)‖ ≤ ‖boost k z‖ := by
  rw [mul_comm,←le_div_iff₀ hk]
  apply (pi_norm_le_iff_of_nonneg (div_nonneg (norm_nonneg _) hk.le)).mpr
  intro i
  apply (le_div_iff₀ hk).mpr
  have d := norm_le_pi_norm (boost k z) i
  fin_cases i <;> simp [boost,planar,embed,abs_of_pos hk,mul_comm] at d ⊢ <;> exact d

end
end AGlob.Basin.Saddle.Graph

/-! Stable directions are tangent to the Lipschitz graph at the origin. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {p : State} {V W : Set State} {r : Splitting (jacobian p)}

def chart (N : ℝ) (r : Splitting (jacobian p)) (V : Set State) (u : ℝ × ℝ) :=
  Classical.epsilon (fun z => z ∈ localSet N p V ∧ proj r z = u)

def coordinates (N : ℝ) (r : Splitting (jacobian p)) (V : Set State) (u : ℝ × ℝ) :=
  r.C (chart N r V u) - r.C p

theorem attained {u : ℝ × ℝ} (h : u ∈ proj r '' localSet N p V) :
    chart N r V u ∈ localSet N p V ∧ proj r (chart N r V u) = u :=
  Classical.epsilon_spec h

theorem restricted (h : Thin N r V) (w : W ⊆ V) {u : ℝ × ℝ} (a : u ∈ proj r '' localSet N p W) :
    chart N r V u ∈ localSet N p W ∧ proj r (chart N r V u) = u := by
  obtain ⟨z,hz,rfl⟩ := a
  have b := attained (N:=N) (V:=V) (r:=r) (mem_image_of_mem _ (restrict w hz))
  rw [h.injective b.1 (restrict w hz) b.2]
  exact ⟨hz,rfl⟩

theorem chart_zero (hp : IsPosEquilibrium N p) (hv : V ∈ 𝓝 p) (h : Thin N r V) :
    chart N r V 0 = p := by
  have a : p ∈ localSet N p V :=
    ⟨_,equilibrium_sol hp,rfl,tendsto_const_nhds,fun _ _ => mem_of_mem_nhds hv⟩
  have e : proj r p = 0 := by rw [proj,sub_self]; rfl
  have b := attained (N:=N) (V:=V) (r:=r) (u:=0) ⟨p,a,e⟩
  exact h.injective b.1 a (b.2.trans e.symm)

theorem graph_lip (h : Thin N r V) :
    LipschitzOnWith 2 (coordinates N r V) (proj r '' localSet N p V) := by
  apply lipschitzOnWith_iff_dist_le_mul.mpr
  intro u hu v hv
  obtain ⟨a,b⟩ := attained hu
  obtain ⟨c,d⟩ := attained hv
  have q := h _ a _ c
  rw [b,d] at q
  simpa only [dist_eq_norm,coordinates,sub_sub_sub_cancel_right,NNReal.coe_ofNat] using q

theorem narrowing {k : ℝ} (hk : 0 < k) {x y : State}
    (h : Thin N (sharper r k hk) W)
    (hx : x ∈ localSet N p W) (hy : y ∈ localSet N p W) :
    k*‖r.C x-r.C y-embed (proj r x-proj r y)‖ ≤ 2*‖proj r x-proj r y‖ := by
  have b := scale hk (r.C x-r.C y)
  rw [proj_sub r,map_sub (boost k)] at b
  exact b.trans (h x hx y hy)

theorem tangent (hn : N ∈ Ioo (0:ℝ) δ_V) (hp : IsPosEquilibrium N p)
    (hv : V ∈ 𝓝 p) (h : Thin N r V) :
    HasStrictFDerivAt (coordinates N r V) embed.toContinuousLinearMap 0 := by
  apply HasStrictFDerivAt.of_isLittleO
  apply Asymptotics.IsLittleO.of_bound
  intro c hc
  have k : 0 < 2/c := by positivity
  obtain ⟨W,hw,d⟩ := thin N (sharper r (2/c) k)
  have st := covers r hn hp (inter_mem hv hw)
  have a : (proj r '' localSet N p (V ∩ W)) ×ˢ (proj r '' localSet N p (V ∩ W)) ∈
      𝓝 ((0:ℝ × ℝ),0) := prod_mem_nhds st st
  filter_upwards [a] with q b
  obtain ⟨f,e⟩ := restricted h inter_subset_left b.1
  obtain ⟨g,i⟩ := restricted h inter_subset_left b.2
  have j := narrowing k d (restrict inter_subset_right f) (restrict inter_subset_right g)
  rw [e,i,div_mul_eq_mul_div,div_le_iff₀ hc] at j
  change ‖coordinates N r V q.1 - coordinates N r V q.2 - embed (q.1-q.2)‖ ≤ c*‖q.1-q.2‖
  rw [coordinates,coordinates,sub_sub_sub_cancel_right]
  linarith only [j]

theorem tangent_basis (r : Splitting (jacobian p)) (u : ℝ × ℝ) :
    (jacobian p).mulVec (r.C.symm (embed u)) = r.C.symm (embed (-r.s*u.1,-r.t*u.2)) := by
  apply r.C.injective
  rw [r.eq,r.C.apply_symm_apply,r.C.apply_symm_apply]
  funext i
  fin_cases i <;> simp [block,embed]

end
end AGlob.Basin.Saddle.Graph

/-! Every path that stays near the saddle converges with a geometric estimate at equally spaced times. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {p : State} {V : Set State} {r : Splitting (jacobian p)} {L : State} {x : Path}

theorem update_of_follows (d : Model L) {X : ℕ → State} (h : ∀ n, d.F (X n) = X (n+1)) :
    d.update (X 0) X = X := by
  funext n i
  rw [Model.update]
  split
  · cases n with
    | zero => simp
    | succ n => simp [h]
  next hi =>
    rw [Model.next,Model.rem,div_eq_iff (d.growth i (le_of_not_gt hi)).ne',h]
    ring

def off (r : Splitting (jacobian p)) (z : State) := r.C z - r.C p

theorem off_cont (r : Splitting (jacobian p)) : Continuous (off r) :=
  r.C.continuous.sub continuous_const

theorem to_origin (r : Splitting (jacobian p)) (z : State) : fromZero r (off r z) = z := by
  simp [off,fromZero]

namespace Sampled
variable (d : Sampled N r V L)

def tube := {z | ‖off r z‖ ≤ d.R}

theorem nhds : d.tube ∈ 𝓝 p := by
  have g : ‖off r p‖ < d.R := by simpa [off] using d.radius
  exact ((off_cont r).norm.continuousAt.eventually (eventually_lt_nhds g)).mono (fun _ h => h.le)

theorem true_step (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x) (h : ∀ t ≥ 0, x t ∈ d.tube)
    (n : ℕ) : d.F (off r (x (n*d.T))) = off r (x ((n+1:ℕ)*d.T)) := by
  have t := mul_nonneg (Nat.cast_nonneg (α:=ℝ) n) d.duration.le
  obtain ⟨s,e,_⟩ := d.starts _ (h _ t)
  rw [to_origin] at e
  have b := unique hn s (shift_sol hx t) (by rwa [add_zero]) (show d.T ∈ Ici (0:ℝ) from d.duration.le)
  rw [d.eq,sample,b,Nat.cast_succ,add_mul,one_mul]
  rfl

theorem trapped (hn : N ∈ Ioo (0:ℝ) δ_V) (hx : IsSolution N x) (h : ∀ t ≥ 0, x t ∈ d.tube) :
    ∀ n : ℕ, ‖off r (x (n*d.T))‖ ≤ d.k^n*d.R := by
  let X : ℕ → State := fun n => off r (x (n*d.T))
  have g : ∀ n, ‖X n‖ ≤ d.R := fun n => h _ (mul_nonneg (Nat.cast_nonneg n) d.duration.le)
  have f : ∀ n, d.F (X n) = X (n+1) := d.true_step hn hx h
  exact fun n => d.decay g (update_of_follows d.toModel f) n n le_rfl

theorem attracted (hn : N ∈ Ioo (0:ℝ) δ_V) (hp : IsPosEquilibrium N p)
    (hx : IsSolution N x) (h : ∀ t ≥ 0, x t ∈ d.tube) : Tendsto x atTop (𝓝 p) := by
  have a : Tendsto (fun n : ℕ => off r (x (n*d.T))) atTop (𝓝 0) := by
    apply tendsto_zero_iff_norm_tendsto_zero.mpr
    have t := (tendsto_pow_atTop_nhds_zero_of_lt_one d.nonneg d.strict).mul_const d.R
    rw [zero_mul] at t
    exact squeeze_zero (fun _ => norm_nonneg _) (d.trapped hn hx h) t
  apply d.real_limit hn hp hx
  simpa only [Function.comp_def,origin,to_origin] using ((origin_cont r).tendsto 0).comp a
end Sampled

end
end AGlob.Basin.Saddle.Graph

/-! The decay is exponential in continuous time, with an exponent independent of the converging path. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {N : ℝ} {p : State} {V : Set State} {r : Splitting (jacobian p)} {L : State} {x : Path}

open Real

theorem geometric {T k : ℝ} (ht : 0 < T) (hk : 0 < k) (u : k < 1) :
    ∃ c > (0:ℝ), ∀ (n : ℕ) (s : ℝ), s ≤ T → k^n ≤ exp (-c*(n*T+s))/k := by
  let c := -(log k)/T
  have b : 0 < c := div_pos (neg_pos.mpr (log_neg hk u)) ht
  have a : -c*T = log k := by unfold c; field_simp
  refine ⟨c,b,?_⟩
  intro n s hs
  rw [le_div_iff₀ hk,←pow_succ,←exp_log hk,←Real.exp_nat_mul,Real.exp_le_exp,Nat.cast_succ]
  rw [←a]
  linarith only [mul_le_mul_of_nonneg_left hs b.le]

theorem from_sample (r : Splitting (jacobian p)) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : IsPosEquilibrium N p) (L T : ℝ) (hl : 2 ≤ L) (sp : size p ≤ L) :
    ∃ C > (0:ℝ), ∀ x, IsSolution N x → size (x 0) ≤ L →
      ∀ t ≥ 0, ∀ u ∈ Icc 0 T, dist (x (t+u)) p ≤ C*‖off r (x t)‖ := by
  obtain ⟨D,hD,f⟩ := finite_time hl T
  let b : ℝ≥0 := ‖(r.C.symm : State →L[ℝ] State)‖₊
  refine ⟨(b:ℝ)*D+1,by positivity,?_⟩
  intro y hy sy t ht u hu
  have a : size (y (t+0)) ≤ L := by rw [add_zero]; exact (stays hn hy hl sy ht).2
  have j := f hn hn (shift_sol hy ht) (equilibrium_sol hp) a sp u hu
  rw [dist_self,max_eq_right dist_nonneg,add_zero] at j
  have k : dist (y t) p ≤ (b:ℝ)*‖off r (y t)‖ := by
    simpa only [ContinuousLinearEquiv.symm_apply_apply,dist_eq_norm,off] using
      r.C.symm.lipschitz.dist_le_mul (r.C (y t)) (r.C p)
  refine j.trans ((mul_le_mul_of_nonneg_right k hD.le).trans ?_)
  linarith only [norm_nonneg (off r (y t))]

def UniformDecay (N : ℝ) (p : State) (S : Set State) (c B : ℝ) :=
  ∀ x, IsSolution N x → (∀ t ≥ 0, x t ∈ S) → ∀ t ≥ 0, dist (x t) p ≤ B*exp (-c*t)

theorem shrink (p : State) {S : Set State} (h : S ∈ 𝓝 p) :
    ∃ W ∈ 𝓝 p, W ⊆ S ∧ ∃ L, 2 ≤ L ∧ size p ≤ L ∧ ∀ z ∈ W, size z ≤ L := by
  let R := max 2 (size p+1)
  have a : size p < R := (lt_add_one _).trans_le (le_max_right _ _)
  have b := size_cont.continuousAt.eventually (eventually_lt_nhds a)
  exact ⟨S ∩ {z | size z < R},inter_mem h b,inter_subset_left,R,le_max_left _ _,a.le,
    fun _ hz => hz.2.le⟩

theorem uniform_decay (d : Sampled N r V L) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : IsPosEquilibrium N p) :
    ∃ S ∈ 𝓝 p, S ⊆ d.tube ∧ ∃ c > (0:ℝ), ∃ B > (0:ℝ), UniformDecay N p S c B := by
  obtain ⟨S,hS,v,K,b,q,e⟩ := shrink p d.nhds
  obtain ⟨C,hC,j⟩ := from_sample r hn hp K d.T b q
  have k : 0 < d.k := (add_pos_of_nonneg_of_pos (abs_nonneg _) d.pos).trans_le (d.past 0 (by decide))
  obtain ⟨c,hc,g⟩ := geometric d.duration k d.strict
  have hR := d.radius
  refine ⟨S,hS,v,c,hc,C*d.R/d.k,by positivity,?_⟩
  intro y hy w t ht
  obtain ⟨n,u,hu,rfl⟩ := divide d.duration ht
  have l := d.trapped hn hy (fun s hs => v (w s hs)) n
  have i := j y hy (e _ (w 0 le_rfl)) (n*d.T) (mul_nonneg (Nat.cast_nonneg n) d.duration.le) u hu
  refine i.trans ((mul_le_mul_of_nonneg_left
    (l.trans (mul_le_mul_of_nonneg_right (g n u hu.2) hR.le)) hC.le).trans ?_)
  exact le_of_eq (by ring)

theorem exponential {M : ℝ} (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) :
    ∃ c > (0:ℝ), ∀ x, IsSolution N x → Tendsto x atTop (𝓝 p) →
      ∃ B > (0:ℝ), ∀ᶠ t : ℝ in atTop, dist (x t) p ≤ B*exp (-c*t) := by
  obtain ⟨a⟩ := splitting m l u hp
  have hn : N ∈ Ioo (0:ℝ) δ_V := ⟨l,u.trans m.2.1⟩
  obtain ⟨_,⟨d⟩⟩ := sampler a hn hp univ_mem
  obtain ⟨S,hS,_,c,hc,B,hB,h⟩ := uniform_decay d hn hp
  refine ⟨c,hc,?_⟩
  intro y hy w
  obtain ⟨T,g⟩ := eventually_atTop.mp ((w.eventually hS).and (eventually_ge_atTop (0:ℝ)))
  have j := h _ (shift_sol hy (g T le_rfl).2) (fun s hs => (g _ (le_add_of_nonneg_right hs)).1)
  refine ⟨B*exp (c*T),by positivity,?_⟩
  filter_upwards [eventually_ge_atTop T] with t ht
  have b := j (t-T) (sub_nonneg.mpr ht)
  rwa [add_sub_cancel,show -c*(t-T)=c*T+(-c*t) by ring,exp_add,←mul_assoc] at b

end
end AGlob.Basin.Saddle.Graph

/-! Local stable graph, tangent plane, exponential approach and nonlinear instability. -/
namespace AGlob.Basin.Saddle.Graph
open Bio.oncolytic_virotherapy_abernathy_conjecture
open Set Filter Topology MeasureTheory
noncomputable section
open scoped NNReal ComplexConjugate
set_option maxHeartbeats 1800000
set_option maxRecDepth 8192

variable {M N : ℝ} {p : State} {V : Set State} {r : Splitting (jacobian p)}

def Trapped (N : ℝ) (V : Set State) :=
  {z | ∃ x : Path, IsSolution N x ∧ x 0 = z ∧ ∀ t ≥ 0, x t ∈ V}

def Disk (N : ℝ) (r : Splitting (jacobian p)) (V : Set State) : Prop :=
  V ∈ 𝓝 p ∧ Trapped N V = localSet N p V ∧
  proj r '' Trapped N V ∈ 𝓝 (0 : ℝ × ℝ) ∧ InjOn (proj r) (Trapped N V) ∧
  (∀ u ∈ proj r '' Trapped N V, chart N r V u ∈ Trapped N V ∧ proj r (chart N r V u) = u) ∧
  chart N r V 0 = p ∧ LipschitzOnWith 2 (coordinates N r V) (proj r '' Trapped N V) ∧
  HasStrictFDerivAt (coordinates N r V) embed.toContinuousLinearMap 0 ∧
  (∀ u : ℝ × ℝ, (jacobian p).mulVec (r.C.symm (embed u)) =
    r.C.symm (embed (-r.s*u.1,-r.t*u.2))) ∧ dimH (Trapped N V) = 2 ∧
  ∃ c > (0:ℝ), ∃ B > (0:ℝ), UniformDecay N p V c B

theorem disk (r : Splitting (jacobian p)) (hn : N ∈ Ioo (0:ℝ) δ_V)
    (hp : IsPosEquilibrium N p) {W : Set State} (hw : W ∈ 𝓝 p) :
    ∃ V ⊆ W, Disk N r V := by
  obtain ⟨A,hA,h⟩ := thin N r
  obtain ⟨_,⟨d⟩⟩ := sampler r hn hp hw
  obtain ⟨S,hS,v,c,hc,B,hB,j⟩ := uniform_decay d hn hp
  let V := (W ∩ A) ∩ S
  have hv : V ∈ 𝓝 p := inter_mem (inter_mem hw hA) hS
  have l : V ⊆ A := fun _ hz => hz.1.2
  have g : Thin N r V := fun x hx y hy => h x (restrict l hx) y (restrict l hy)
  have e : Trapped N V = localSet N p V := by
    ext z
    constructor
    · rintro ⟨x,a,b,k⟩
      exact ⟨x,a,b,d.attracted hn hp a (fun t ht => v (k t ht).2),k⟩
    · rintro ⟨x,a,b,_,k⟩
      exact ⟨x,a,b,k⟩
  refine ⟨V,fun _ hz => hz.1.1,?_⟩
  unfold Disk
  rw [e]
  exact ⟨hv,rfl,covers r hn hp hv,g.injective,fun _ a => attained a,chart_zero hp hv g,
    graph_lip g,tangent hn hp hv g,tangent_basis r,local_dimension r hn hp hv,
    c,hc,B,hB,fun x a b => j x a (fun t ht => (b t ht).2)⟩

theorem stable_graph (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) :
    ∃ r : Splitting (jacobian p), ∀ W ∈ 𝓝 p, ∃ V ⊆ W, Disk N r V := by
  obtain ⟨a⟩ := splitting m l u hp
  exact ⟨a,fun _ h => disk a ⟨l,u.trans m.2.1⟩ hp h⟩

theorem unstable (m : IsHopfThreshold M) (l : 0 < N) (u : N < M)
    (hp : IsPosEquilibrium N p) :
    ∃ ε > (0:ℝ), ∀ δ > (0:ℝ), ∃ x, IsSolution N x ∧ InPosOrthant (x 0) ∧
      dist (x 0) p < δ ∧ x 0 ∉ StableSet N p ∧ ∃ t ≥ 0, ε ≤ dist (x t) p := by
  obtain ⟨a,b⟩ := stable_graph m l u hp
  obtain ⟨V,_,h,d,_⟩ := b univ univ_mem
  obtain ⟨ε,he,k⟩ := Metric.mem_nhds_iff.mp h
  refine ⟨ε,he,?_⟩
  intro δ hd
  have j : ∀ᶠ z : State in 𝓝 p, InPosOrthant z :=
    eventually_all.mpr (fun i => (continuous_apply i).continuousAt.eventually (eventually_gt_nhds (hp.1 i)))
  have g : ∃ z, InPosOrthant z ∧ dist z p < δ ∧ z ∉ StableSet N p := by
    by_contra! e
    have r : p ∈ interior (StableSet N p) := mem_interior_iff_mem_nhds.mpr
      ((j.and (Metric.ball_mem_nhds _ hd)).mono (fun z hz => e z hz.1 hz.2))
    rw [empty_interior m l u hp] at r
    exact r
  obtain ⟨z,hz,sz,ns⟩ := g
  obtain ⟨x,e,s,_⟩ := Entry.initial_value l (u.trans m.2.1) (show InNonnegOrthant z from fun i => (hz i).le)
  refine ⟨x,s,by rw [e];exact hz,by rw [e];exact sz,by rw [e];exact ns,?_⟩
  by_contra! stay
  have f : z ∈ Trapped N V := ⟨x,s,e,fun t ht => k (stay t ht)⟩
  rw [d] at f
  exact ns ((subset N p V f).1)

end
end AGlob.Basin.Saddle.Graph

#print axioms AGlob.Basin.Saddle.vector
#print axioms AGlob.Basin.Saddle.real_ev
#print axioms AGlob.Basin.Saddle.conj_ev
#print axioms AGlob.Basin.Saddle.modes_inj
#print axioms AGlob.Basin.Saddle.independent
#print axioms AGlob.Basin.Saddle.injective
#print axioms AGlob.Basin.Saddle.column_eq
#print axioms AGlob.Basin.Saddle.split_of_roots
#print axioms AGlob.Basin.Saddle.splitting
#print axioms AGlob.Basin.Saddle.contQ
#print axioms AGlob.Basin.Saddle.dQ
#print axioms AGlob.Basin.Saddle.norm_sq
#print axioms AGlob.Basin.Saddle.locked
#print axioms AGlob.Basin.Saddle.Splitting.positive
#print axioms AGlob.Basin.Saddle.Splitting.linear_lower
#print axioms AGlob.Basin.Saddle.Splitting.step
#print axioms AGlob.Basin.Saddle.Splitting.neighborhood
#print axioms AGlob.Basin.Saddle.Splitting.along
#print axioms AGlob.Basin.Saddle.Splitting.forces
#print axioms AGlob.Basin.Saddle.reversed
#print axioms AGlob.Basin.Saddle.rev_cont
#print axioms AGlob.Basin.Saddle.inverse_flow
#print axioms AGlob.Basin.Saddle.planar_sub
#print axioms AGlob.Basin.Saddle.projection
#print axioms AGlob.Basin.Saddle.image_le_two
#print axioms AGlob.Basin.Saddle.cover
#print axioms AGlob.Basin.Saddle.patch_bound
#print axioms AGlob.Basin.Saddle.bound
#print axioms AGlob.Basin.Saddle.dimension
#print axioms AGlob.Basin.Saddle.null
#print axioms AGlob.Basin.Saddle.empty_interior
#print axioms AGlob.Basin.Saddle.almost_everywhere
#print axioms AGlob.Basin.Saddle.upper_window
#print axioms AGlob.Basin.Saddle.Graph.gaps
#print axioms AGlob.Basin.Saddle.Graph.Model.error
#print axioms AGlob.Basin.Saddle.Graph.Model.forward
#print axioms AGlob.Basin.Saddle.Graph.Model.backward
#print axioms AGlob.Basin.Saddle.Graph.Model.update_zero
#print axioms AGlob.Basin.Saddle.Graph.Model.update_est
#print axioms AGlob.Basin.Saddle.Graph.Model.update_bound
#print axioms AGlob.Basin.Saddle.Graph.Model.small
#print axioms AGlob.Basin.Saddle.Graph.Model.contracts
#print axioms AGlob.Basin.Saddle.Graph.Model.solve
#print axioms AGlob.Basin.Saddle.Graph.Model.init
#print axioms AGlob.Basin.Saddle.Graph.Model.follows
#print axioms AGlob.Basin.Saddle.Graph.Model.decay
#print axioms AGlob.Basin.Saddle.Graph.Model.trajectory
#print axioms AGlob.Basin.Saddle.Graph.rotation
#print axioms AGlob.Basin.Saddle.Graph.orbit_zero
#print axioms AGlob.Basin.Saddle.Graph.orbit_d
#print axioms AGlob.Basin.Saddle.Graph.returns
#print axioms AGlob.Basin.Saddle.Graph.rhs_bound
#print axioms AGlob.Basin.Saddle.Graph.finite
#print axioms AGlob.Basin.Saddle.Graph.scales
#print axioms AGlob.Basin.Saddle.Graph.estimate
#print axioms AGlob.Basin.Saddle.Graph.origin
#print axioms AGlob.Basin.Saddle.Graph.origin_cont
#print axioms AGlob.Basin.Saddle.Graph.starts
#print axioms AGlob.Basin.Saddle.Graph.zero_gap
#print axioms AGlob.Basin.Saddle.Graph.near_return
#print axioms AGlob.Basin.Saddle.Graph.sampler
#print axioms AGlob.Basin.Saddle.Graph.divide
#print axioms AGlob.Basin.Saddle.Graph.depart
#print axioms AGlob.Basin.Saddle.Graph.Sampled.reset
#print axioms AGlob.Basin.Saddle.Graph.Sampled.marked
#print axioms AGlob.Basin.Saddle.Graph.Sampled.real_limit
#print axioms AGlob.Basin.Saddle.Graph.subset
#print axioms AGlob.Basin.Saddle.Graph.proj_from
#print axioms AGlob.Basin.Saddle.Graph.proj_lipschitz
#print axioms AGlob.Basin.Saddle.Graph.Sampled.image
#print axioms AGlob.Basin.Saddle.Graph.covers
#print axioms AGlob.Basin.Saddle.Graph.local_dimension
#print axioms AGlob.Basin.Saddle.Graph.exact_dimension
#print axioms AGlob.Basin.Saddle.Graph.restrict
#print axioms AGlob.Basin.Saddle.Graph.proj_sub
#print axioms AGlob.Basin.Saddle.Graph.thin
#print axioms AGlob.Basin.Saddle.Graph.Thin.injective
#print axioms AGlob.Basin.Saddle.Graph.boost_injective
#print axioms AGlob.Basin.Saddle.Graph.scale
#print axioms AGlob.Basin.Saddle.Graph.attained
#print axioms AGlob.Basin.Saddle.Graph.restricted
#print axioms AGlob.Basin.Saddle.Graph.chart_zero
#print axioms AGlob.Basin.Saddle.Graph.graph_lip
#print axioms AGlob.Basin.Saddle.Graph.narrowing
#print axioms AGlob.Basin.Saddle.Graph.tangent
#print axioms AGlob.Basin.Saddle.Graph.tangent_basis
#print axioms AGlob.Basin.Saddle.Graph.update_of_follows
#print axioms AGlob.Basin.Saddle.Graph.off_cont
#print axioms AGlob.Basin.Saddle.Graph.to_origin
#print axioms AGlob.Basin.Saddle.Graph.Sampled.nhds
#print axioms AGlob.Basin.Saddle.Graph.Sampled.true_step
#print axioms AGlob.Basin.Saddle.Graph.Sampled.trapped
#print axioms AGlob.Basin.Saddle.Graph.Sampled.attracted
#print axioms AGlob.Basin.Saddle.Graph.geometric
#print axioms AGlob.Basin.Saddle.Graph.from_sample
#print axioms AGlob.Basin.Saddle.Graph.shrink
#print axioms AGlob.Basin.Saddle.Graph.uniform_decay
#print axioms AGlob.Basin.Saddle.Graph.exponential
#print axioms AGlob.Basin.Saddle.Graph.disk
#print axioms AGlob.Basin.Saddle.Graph.stable_graph
#print axioms AGlob.Basin.Saddle.Graph.unstable
```
